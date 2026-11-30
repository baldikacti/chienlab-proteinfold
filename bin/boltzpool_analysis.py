#!/usr/bin/env python3
"""
Script to explode pooled Boltz predictions into per-pair confidence scores and output a single ranked TSV file.

Reads the confidence_<pool>_model_<k>.json file Boltz writes for each diffusion sample of a pool, and
uses the pools.tsv written by afpool.py to recover the protein id of every chain in the pool. This is
the Boltz counterpart of afpool_analysis.py, and keeps its calculations wherever Boltz reports the same
score.

Boltz reports pair_chains_iptm as a nested dict keyed by chain index ("0", "1", ...), in the order the
chains were declared in the input YAML. afpool.py declares those chains A, B, C, ... in the same order
it lists them in the protein_ids column of pools.tsv, so chain i belongs to the i-th protein id of that
pool. Unlike Alphafold3's chain_pair_iptm, Boltz's pair_chains_iptm is not symmetric, so each pair takes
the higher of its two directions before anything else is done with it.

pair_iptm is the mean over every sample of the pool, as in afpool_analysis.py. Boltz ranks its samples
by confidence_score, which weights pLDDT four times more than ipTM, so model_0 is the most confidently
folded sample rather than the one with the strongest interface. Wherever afpool_analysis.py reads the
best-ranked Alphafold3 model, this script therefore uses the sample with the highest ipTM instead:
pair_iptm_best, pae_min and min_chain_ptm come from the sample with the highest pair ipTM for that pair,
and pool_iptm is the highest whole-pool ipTM over the samples.

pae_min is the lowest predicted aligned error between the two chains, in either direction, in that same
sample. Boltz only writes the PAE matrices with --write_full_pae; without them pae_min is left empty. The
matrices are token by token, and every residue of a protein is one token, so the chain boundaries are
the residue counts of each chain in the sample's structure file.

Boltz does not report clashes, so there is no has_clash column and no inconclusive_pairs.tsv.

Potential pairs must pass both the pair_iptm and the pair_iptm_z threshold, except in pools of three
or fewer proteins. Those have three pairs or fewer, too few to score a pair against the rest of its
pool, so pair_iptm alone decides.

Output is one row per protein pair, sorted by pair_iptm in descending order. With --bait, only pairs
that include the bait protein (the first protein id of the first pool in pools.tsv) are kept.
"""

import csv
import glob
import itertools
import json
import os
import re
import statistics
import string
import sys
from pathlib import Path

import numpy as np

CONFIDENCE_PATTERN = re.compile(r"^confidence_(?P<pool>.+)_model_(?P<model>\d+)\.json$")

HEADERS = [
    "pool_name",
    "n_proteins",
    "protein_a",
    "protein_b",
    "chain_a",
    "chain_b",
    "pair_iptm",
    "pair_iptm_best",
    "pair_iptm_z",
    "pool_iptm",
    "pae_min",
    "min_chain_ptm",
]

# Smallest pool, in proteins, whose pairs must also pass the pair_iptm_z threshold
MIN_PROTEINS_FOR_Z = 4

# A value of an mmCIF row: a quoted string, which only closes at a quote followed by whitespace, or a
# run of non-whitespace characters
CIF_VALUE = re.compile(r"'(?:[^']|'(?=\S))*'|\"(?:[^\"]|\"(?=\S))*\"|\S+")


def enumerate_chains() -> list[str]:
    """Generate the chain labels A to ZZ that afpool.py assigns to pooled proteins, in order."""
    # Copied from export_pool in afpool.py so the labels stay in step with the exported pools
    return list(string.ascii_uppercase) + [
        a + b for a in string.ascii_uppercase for b in string.ascii_uppercase
    ]


def read_pools(pools_tsv: str) -> tuple[dict[str, list[str]], str]:
    """Read afpool.py's pools.tsv and return a lookup of pool name to list of protein ids.

    Args:
        pools_tsv: Path to the pools.tsv written by afpool.py.

    Pools are keyed both by their bare pool_id ("0") and by the input file name afpool.py gives them
    ("pool0"), which Boltz uses to name its output. Also returns the first protein id of the first
    pool, which is the bait in bait vs all runs.
    """
    # Copied from afpool_analysis.py
    pools = {}
    first_protein = None
    with open(pools_tsv, newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            pool_id = row["pool_id"].strip()
            protein_ids = row["protein_ids"].split("_")
            pools[pool_id] = protein_ids
            pools["pool" + pool_id] = protein_ids
            if first_protein is None:
                first_protein = protein_ids[0]

    if not pools:
        raise ValueError(f"Pool file {pools_tsv} contains no pools.")

    return pools, first_protein


def collect_confidences(input_dir: str) -> dict[str, dict]:
    """Group every confidence file under input_dir by the pool it belongs to.

    Args:
        input_dir: Directory to search recursively for Boltz confidence files.

    Boltz writes one confidence_<pool>_model_<k>.json per diffusion sample into predictions/<pool>/,
    with model_0 the sample it ranks highest. Returns, for each pool, the directory holding its output
    and a mapping of sample number to confidence file.
    """
    pattern = os.path.join(input_dir, "**", "confidence_*_model_*.json")
    confidence_files = sorted(glob.glob(pattern, recursive=True))

    pools = {}
    for confidence_file in confidence_files:
        match = CONFIDENCE_PATTERN.match(Path(confidence_file).name)
        if match is None:
            continue

        pool = pools.setdefault(
            match["pool"], {"dir": os.path.dirname(confidence_file), "samples": {}}
        )
        pool["samples"][int(match["model"])] = confidence_file

    return pools


def load_json(path: str) -> dict:
    with open(path, "r") as f:
        return json.load(f)


def mean_matrix(matrices: list[list[list[float]]]) -> list[list[float]]:
    """Average a list of equally shaped n x n matrices elementwise."""
    # Copied from afpool_analysis.py
    return [
        [sum(values) / len(matrices) for values in zip(*rows)]
        for rows in zip(*matrices)
    ]


def robust_z(values: list[float]) -> list:
    """Score each value against the median and median absolute deviation of the whole list.

    Args:
        values: Scores to compare against one another.

    The median and MAD are used instead of the mean and standard deviation so that a genuine hit
    does not inflate the spread it is being measured against. Returns empty strings when the MAD is
    zero, which happens when more than half the values are identical and no spread can be estimated.
    """
    # Copied from afpool_analysis.py
    median = statistics.median(values)
    mad = statistics.median(abs(value - median) for value in values)

    if mad == 0:
        return [""] * len(values)

    # 0.6745 rescales the MAD so the score reads on the same scale as a standard deviation
    return [round(0.6745 * (value - median) / mad, 2) for value in values]


def pair_iptm_matrix(confidence: dict, n_chains: int) -> list[list[float]]:
    """Read a sample's pair_chains_iptm as a symmetric n x n matrix.

    Args:
        confidence: One sample's confidence JSON.
        n_chains: Number of chains in the pool.

    Each pair takes the higher of its two directions, which is the closest match to Alphafold3's
    symmetric chain_pair_iptm. The diagonal holds each chain's pTM.
    """
    pair_chains_iptm = confidence["pair_chains_iptm"]
    if len(pair_chains_iptm) != n_chains:
        raise ValueError(
            f"pair_chains_iptm has {len(pair_chains_iptm)} chains, expected {n_chains}."
        )

    return [
        [
            max(pair_chains_iptm[str(i)][str(j)], pair_chains_iptm[str(j)][str(i)])
            for j in range(n_chains)
        ]
        for i in range(n_chains)
    ]


def read_chain_lengths(structure_file: str) -> list[int]:
    """Count the residues of every chain in a Boltz structure file, in the order the chains appear.

    Args:
        structure_file: A <pool>_model_<k>.cif or .pdb file written by Boltz.

    Residues are counted as distinct residue numbers per chain, so the atoms of a residue need not be
    contiguous. Boltz writes its chains in the order they were declared, which is the order of the
    tokens in its PAE matrices.
    """
    residues = {}

    if structure_file.endswith(".pdb"):
        with open(structure_file) as f:
            for line in f:
                if line.startswith(("ATOM", "HETATM")):
                    # Chain id in column 22, residue number and insertion code in columns 23-27
                    residues.setdefault(line[21], set()).add(line[22:27])
                elif line.startswith("ENDMDL"):
                    break
        return [len(chain) for chain in residues.values()]

    columns = []
    chain_column = residue_column = None
    with open(structure_file) as f:
        for line in f:
            if line.startswith("_atom_site."):
                columns.append(line.split()[0].removeprefix("_atom_site."))
                continue
            if not columns:
                continue
            # The rows of the atom_site loop follow its column names and end at the next item or block
            if not line.strip() or line.startswith(("#", "_", "loop_", "data_")):
                break

            if chain_column is None:
                chain_column = columns.index(
                    "label_asym_id" if "label_asym_id" in columns else "auth_asym_id"
                )
                residue_column = columns.index(
                    "label_seq_id" if "label_seq_id" in columns else "auth_seq_id"
                )

            values = CIF_VALUE.findall(line)
            residues.setdefault(values[chain_column], set()).add(values[residue_column])

    if not residues:
        raise ValueError(f"No atoms found in {structure_file}.")

    return [len(chain) for chain in residues.values()]


def find_structure(pool_dir: str, pool_name: str, model: int) -> str:
    """Return the structure file of one sample, in whichever format Boltz wrote it."""
    for extension in (".cif", ".pdb"):
        path = os.path.join(pool_dir, f"{pool_name}_model_{model}{extension}")
        if os.path.isfile(path):
            return path
    raise FileNotFoundError(f"No structure file for {pool_name} model {model} in {pool_dir}.")


def chain_pair_pae_min(pae_file: str, chain_lengths: list[int]) -> list[list[float]]:
    """Compute Alphafold3's chain_pair_pae_min from one sample's full PAE matrix.

    Args:
        pae_file: A pae_<pool>_model_<k>.npz file written by Boltz with --write_full_pae.
        chain_lengths: Number of tokens in each chain, in order.

    Entry (i, j) is the lowest PAE over the rows of chain i and the columns of chain j, as Alphafold3
    defines it. Like Alphafold3's, the matrix is not symmetric.
    """
    with np.load(pae_file) as data:
        pae = data["pae"]

    total = sum(chain_lengths)
    if pae.ndim != 2 or min(pae.shape) < total:
        raise ValueError(
            f"PAE matrix in {pae_file} has shape {pae.shape}, expected {total} x {total} tokens."
        )

    # Any padding tokens Boltz adds sit after the last chain, so they are dropped here
    pae = pae[:total, :total]
    starts = np.cumsum([0] + chain_lengths[:-1])
    block_min = np.minimum.reduceat(np.minimum.reduceat(pae, starts, axis=0), starts, axis=1)

    return block_min.tolist()


def pool_rows(pool_name: str, pool: dict, protein_ids: list[str]) -> list[dict]:
    """Explode one pool's confidence files into one row per protein pair.

    Args:
        pool_name: Boltz name of the pool, e.g. "pool0".
        pool: The pool's output directory and its per-sample confidence files.
        protein_ids: Protein ids of the pool, in the chain order used by Boltz.
    """
    # Sample numbers follow Boltz's ranking, so ties below resolve to the sample Boltz ranks higher
    models = sorted(pool["samples"])
    samples = {model: load_json(pool["samples"][model]) for model in models}

    n_chains = len(samples[models[0]]["pair_chains_iptm"])
    if len(protein_ids) != n_chains:
        raise ValueError(
            f"Pool {pool_name} has {n_chains} chains in the Boltz output but "
            f"{len(protein_ids)} protein ids in the pool file."
        )

    iptm_matrices = {model: pair_iptm_matrix(samples[model], n_chains) for model in models}
    # Averaged over every sample, as in agg_chain_pair_iptms in the afpool paper
    chain_pair_iptm_mean = mean_matrix(list(iptm_matrices.values()))

    pairs = list(
        zip(
            itertools.combinations(range(n_chains), 2),
            itertools.combinations(protein_ids, 2),
            itertools.combinations(enumerate_chains()[:n_chains], 2),
        )
    )

    # The sample with the highest ipTM for each pair stands in for Alphafold3's best-ranked model
    best_models = {
        (i, j): max(models, key=lambda model: iptm_matrices[model][i][j])
        for (i, j), _, _ in pairs
    }

    # PAE is only read for the samples some pair uses, one matrix at a time
    pae_mins = {}
    pae_models = {
        model
        for model in set(best_models.values())
        if os.path.isfile(os.path.join(pool["dir"], f"pae_{pool_name}_model_{model}.npz"))
    }
    if len(pae_models) < len(set(best_models.values())):
        print(f"Warning: {pool_name} is missing PAE files, pae_min left empty for some pairs")
    if pae_models:
        # Chain lengths are the same in every sample, so one structure is enough
        chain_lengths = read_chain_lengths(find_structure(pool["dir"], pool_name, models[0]))
        if len(chain_lengths) != n_chains:
            raise ValueError(
                f"Pool {pool_name} has {len(chain_lengths)} chains in its structure file but "
                f"{n_chains} in its confidence files."
            )
        for model in sorted(pae_models):
            pae_file = os.path.join(pool["dir"], f"pae_{pool_name}_model_{model}.npz")
            pae_mins[model] = chain_pair_pae_min(pae_file, chain_lengths)

    # The pool's ipTM in the sample that Alphafold3's ranking, which is led by ipTM, would put first
    pool_iptm = max(samples[model]["iptm"] for model in models)

    rows = []
    for (i, j), (protein_a, protein_b), (chain_a, chain_b) in pairs:
        best_model = best_models[(i, j)]
        best = samples[best_model]
        chains_ptm = best.get("chains_ptm", {})
        pae_min = pae_mins.get(best_model)

        rows.append(
            {
                "pool_name": pool_name,
                "n_proteins": n_chains,
                "protein_a": protein_a,
                "protein_b": protein_b,
                "chain_a": chain_a,
                "chain_b": chain_b,
                # Rounded to drop the float noise the averages pick up
                "pair_iptm": round(chain_pair_iptm_mean[i][j], 4),
                "pair_iptm_best": round(iptm_matrices[best_model][i][j], 4),
                # Filled in below, once every pair of the pool is known
                "pair_iptm_z": "",
                "pool_iptm": round(pool_iptm, 4),
                # The closest approach between the two chains in the pair's best sample. PAE is not
                # symmetric, so both directions are considered
                "pae_min": round(min(pae_min[i][j], pae_min[j][i]), 2)
                if pae_min is not None
                else "",
                # The weaker of the two chains: a pair score cannot be trusted past the confidence
                # Boltz has in the individual folds it is scoring
                "min_chain_ptm": round(min(chains_ptm[str(i)], chains_ptm[str(j)]), 4)
                if str(i) in chains_ptm and str(j) in chains_ptm
                else "",
            }
        )

    # Rank each pair against the other pairs of its own pool, so that pools of different size and
    # composition stay comparable to one another
    for row, z in zip(rows, robust_z([row["pair_iptm"] for row in rows])):
        row["pair_iptm_z"] = z

    return rows


def write_thresholded_pairs(
    data_rows: list[dict],
    output_file: str,
    iptm_threshold: float = 0.5,
    z_threshold: float = 1.5,
) -> None:
    """Write potential_pairs.tsv next to output_file.

    Args:
        data_rows: Per-pair rows, already sorted.
        output_file: Path of the full results TSV.
        iptm_threshold: pair_iptm a potential pair must exceed.
        z_threshold: pair_iptm_z a potential pair must exceed.

    Rows are thresholded first. Pairs from pools of fewer than MIN_PROTEINS_FOR_Z proteins need only
    pass iptm_threshold; other pairs without a pair_iptm_z are dropped. A pair found in several pools
    is then reduced to its row with the highest pair_iptm. Boltz does not report clashes, so unlike
    afpool_analysis.py no pairs are set aside as inconclusive.
    """

    def pair_key(row: dict) -> tuple:
        return tuple(sorted((row["protein_a"], row["protein_b"])))

    def best_per_pair(rows: list[dict]) -> list[dict]:
        best = {}
        for row in rows:
            key = pair_key(row)
            if key not in best or row["pair_iptm"] > best[key]["pair_iptm"]:
                best[key] = row
        return sorted(best.values(), key=lambda row: row["pair_iptm"], reverse=True)

    potential = best_per_pair(
        [
            row
            for row in data_rows
            if row["pair_iptm"] > iptm_threshold
            and (
                row["n_proteins"] < MIN_PROTEINS_FOR_Z
                or (row["pair_iptm_z"] != "" and row["pair_iptm_z"] > z_threshold)
            )
        ]
    )

    path = os.path.join(os.path.dirname(output_file), "potential_pairs.tsv")
    with open(path, "w") as f:
        f.write("\t".join(HEADERS) + "\n")
        f.writelines(
            "\t".join(str(row[header]) for header in HEADERS) + "\n" for row in potential
        )
    print(f"Successfully wrote {len(potential)} pairs to {path}")


def process_pools(
    input_dir: str,
    pools_tsv: str,
    output_file: str,
    bait: bool = False,
    iptm_threshold: float = 0.5,
    z_threshold: float = 1.5,
) -> None:
    """Explode every pool under input_dir into per-pair scores and write them to a TSV file.

    Args:
        input_dir: Directory holding the Boltz predictions for one or more pools.
        pools_tsv: pools.tsv written by afpool.py, used to name the chains of each pool.
        output_file: Output TSV filename, without the .tsv extension.
        bait: Only keep pairs including the bait, taken as the first protein id of the first pool.
        iptm_threshold: pair_iptm a potential pair must exceed.
        z_threshold: pair_iptm_z a potential pair must exceed.
    """
    output_file = output_file + ".tsv"
    pools, bait_id = read_pools(pools_tsv)
    confidences = collect_confidences(input_dir)

    if not confidences:
        print(f"No confidence_*_model_*.json files found in {input_dir}")
        return

    print(f"Found {len(confidences)} pools in {input_dir}")

    data_rows = []
    for pool_name, pool in sorted(confidences.items()):
        protein_ids = pools.get(pool_name)
        if protein_ids is None:
            print(f"Skipping {pool_name}: no matching pool in {pools_tsv}")
            continue

        try:
            data_rows.extend(pool_rows(pool_name, pool, protein_ids))
        except (OSError, KeyError, ValueError, json.JSONDecodeError) as e:
            print(f"Error processing {pool_name}: {e}")
            continue

    if bait:
        print(f"Keeping only pairs including bait {bait_id}")
        data_rows = [
            row for row in data_rows if bait_id in (row["protein_a"], row["protein_b"])
        ]

    if not data_rows:
        print("No valid pools processed")
        return

    data_rows.sort(key=lambda row: row["pair_iptm"], reverse=True)

    try:
        with open(output_file, "w") as f:
            # Write header
            f.write("\t".join(HEADERS) + "\n")

            # Write data rows
            f.writelines(
                "\t".join(str(row[header]) for header in HEADERS) + "\n"
                for row in data_rows
            )

        print(f"Successfully wrote {len(data_rows)} pairs to {output_file}")
        print("Results sorted by pair_iptm (highest to lowest)")

        write_thresholded_pairs(data_rows, output_file, iptm_threshold, z_threshold)

    except OSError as e:
        print(f"Error writing output file {output_file}: {e}")


def main():
    import argparse

    parser = argparse.ArgumentParser(
        description="Explode pooled Boltz predictions into per-pair confidence scores"
    )
    parser.add_argument(
        "--input-dir",
        "-i",
        default=".",
        help="Directory holding the Boltz pool predictions (default: current directory)",
    )
    parser.add_argument(
        "--pools",
        "-p",
        default="pools.tsv",
        help="Location of pools.tsv file written by afpool.py (default: pools.tsv)",
    )
    parser.add_argument(
        "--output",
        "-o",
        default="pair_results",
        help="Output TSV filename without the .tsv extension (default: pair_results)",
    )
    # Optional argument for JUST bait vs. all mode
    parser.add_argument(
        "--bait",
        action="store_true",
        help="Only keep pairs including bait protein (the first protein id of the first pool)",
    )
    parser.add_argument(
        "--iptm-threshold",
        "-t",
        type=float,
        default=0.5,
        help="pair_iptm a pair must exceed to count as a potential interaction (default: %(default)s)",
    )
    parser.add_argument(
        "--z-threshold",
        "-z",
        type=float,
        default=1.5,
        help="pair_iptm_z a pair must exceed to count as a potential interaction (default: %(default)s)",
    )

    args = parser.parse_args()

    # Check if input directory exists
    if not os.path.isdir(args.input_dir):
        print(f"Error: Input directory '{args.input_dir}' does not exist")
        sys.exit(1)
    # Check if pools.tsv exists
    if not os.path.isfile(args.pools):
        print(f"Error: Pool file '{args.pools}' does not exist")
        sys.exit(1)
    # Check that every pool has its top-ranked (model_0) confidence file
    for pool_name, pool in collect_confidences(args.input_dir).items():
        if 0 not in pool["samples"]:
            print(f"Error: Pool {pool_name} has no confidence_{pool_name}_model_0.json file")
            sys.exit(1)

    process_pools(
        args.input_dir,
        args.pools,
        args.output,
        args.bait,
        args.iptm_threshold,
        args.z_threshold,
    )


if __name__ == "__main__":
    main()
