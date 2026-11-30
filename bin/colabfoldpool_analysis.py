#!/usr/bin/env python3
"""
Script to explode pooled ColabFold predictions into per-pair confidence scores and output a single ranked TSV file.

Reads the <job>_scores_rank_<NNN>_*.json file ColabFold writes for each model of a pool, and uses the
pools.tsv written by afpool.py to recover the protein id of every chain in the pool. This is the
ColabFold counterpart of afpool_analysis.py, and keeps its calculations wherever ColabFold reports the
same score.

ColabFold names a job after the header of its input FASTA. afpool.py writes that header as the pool's
protein ids joined by "_", which is the protein_ids column of pools.tsv, so a job is matched to its
pool by that string. afpool.py joins the pool's sequences with ":" in the same order, and ColabFold
folds each ":"-separated sequence as its own chain, labelled A, B, C, ..., so chain i belongs to the
i-th protein id of that pool.

The pair ipTM is ColabFold's pairwise_iptm, which it only writes when run with --calc-extra-ptm. It is
keyed by "A-B" for every pair and is symmetric, like Alphafold3's chain_pair_iptm. pair_iptm is the mean
over every model of the pool, as in afpool_analysis.py. ColabFold ranks multimer models mostly on ipTM,
as Alphafold3 does, so wherever afpool_analysis.py reads the best-ranked Alphafold3 model this script
reads the rank_001 model.

ipSAE is reported alongside pair_iptm but not used to call potential pairs. ColabFold writes it for
every complex, keyed "A-B" and "B-A" because it differs by direction; each pair takes the higher of the
two, as in the ipSAE paper. pair_ipsae is its mean over the models and pair_ipsae_best its value in the
rank_001 model. ipSAE stands in for afpool_analysis.py's pae_min, which is therefore not reported.

ColabFold does not report clashes, so there is no has_clash column and no inconclusive_pairs.tsv.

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
import sys
from pathlib import Path

SCORES_PATTERN = re.compile(r"^(?P<job>.+?)_scores_rank_(?P<rank>\d+)_.+\.json$")

# The order ColabFold labels the chains of a complex in, taken from PDB_CHAIN_IDS in its AlphaFold code
CHAIN_LABELS = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789"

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
    "pair_ipsae",
    "pair_ipsae_best",
    "pool_iptm",
    "min_chain_ptm",
]

# Smallest pool, in proteins, whose pairs must also pass the pair_iptm_z threshold
MIN_PROTEINS_FOR_Z = 4


def safe_filename(name: str) -> str:
    """Apply the substitution ColabFold makes to a FASTA header to turn it into its job name."""
    # Copied from safe_filename in colabfold/input.py so job names match the ones ColabFold writes
    return "".join([c if c.isalnum() or c in ["_", ".", "-"] else "_" for c in name])


def read_pools(pools_tsv: str) -> tuple[dict[str, tuple[str, list[str]]], str]:
    """Read afpool.py's pools.tsv and return a lookup of job name to pool name and protein ids.

    Args:
        pools_tsv: Path to the pools.tsv written by afpool.py.

    Pools are keyed by the job name ColabFold gives them, which comes from the protein ids in the
    FASTA header, and also by their bare pool_id ("0") and by the file name afpool.py gives them
    ("pool0"), so either naming of the ColabFold output resolves. Every key leads to the pool's name,
    "pool0", which is the name reported in the output. Also returns the first protein id of the first
    pool, which is the bait in bait vs all runs.
    """
    pools = {}
    first_protein = None
    with open(pools_tsv, newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            pool_id = row["pool_id"].strip()
            protein_ids = row["protein_ids"].split("_")
            pool = ("pool" + pool_id, protein_ids)
            pools[pool_id] = pool
            pools["pool" + pool_id] = pool
            pools[safe_filename(row["protein_ids"].strip())] = pool
            if first_protein is None:
                first_protein = protein_ids[0]

    if not pools:
        raise ValueError(f"Pool file {pools_tsv} contains no pools.")

    return pools, first_protein


def collect_scores(input_dir: str) -> dict[str, dict[int, str]]:
    """Group every scores file under input_dir by the job it belongs to.

    Args:
        input_dir: Directory to search recursively for ColabFold scores files.

    ColabFold writes one <job>_scores_rank_<NNN>_<model>.json per model, with rank_001 the model it
    ranks highest. Returns, for each job, a mapping of rank to scores file.
    """
    pattern = os.path.join(input_dir, "**", "*_scores_rank_*.json")
    scores_files = sorted(glob.glob(pattern, recursive=True))

    jobs = {}
    for scores_file in scores_files:
        match = SCORES_PATTERN.match(Path(scores_file).name)
        if match is None:
            continue

        jobs.setdefault(match["job"], {})[int(match["rank"])] = scores_file

    return jobs


def load_json(path: str) -> dict:
    with open(path, "r") as f:
        return json.load(f)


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


def pair_ipsae(scores: dict, chain_a: str, chain_b: str):
    """Return one model's ipSAE for a pair, the higher of its two directions, or None without one."""
    ipsae = scores.get("ipsae") or {}
    values = [ipsae.get(f"{chain_a}-{chain_b}"), ipsae.get(f"{chain_b}-{chain_a}")]
    values = [value for value in values if value is not None]
    return max(values) if values else None


def pool_rows(pool_name: str, scores_files: dict[int, str], protein_ids: list[str]) -> list[dict]:
    """Explode one pool's scores files into one row per protein pair.

    Args:
        pool_name: Name of the pool, e.g. "pool0".
        scores_files: Mapping of rank to the pool's scores file for that model.
        protein_ids: Protein ids of the pool, in the chain order used by ColabFold.
    """
    models = [load_json(scores_files[rank]) for rank in sorted(scores_files)]
    best = models[0]

    n_chains = len(protein_ids)
    if n_chains > len(CHAIN_LABELS):
        raise ValueError(
            f"Pool {pool_name} has {n_chains} chains, more than the {len(CHAIN_LABELS)} ColabFold labels."
        )

    for model in models:
        if not model.get("pairwise_iptm"):
            raise ValueError(
                f"Pool {pool_name} has no pairwise_iptm in its scores files. "
                "Run ColabFold with --calc-extra-ptm to write it."
            )

    n_pairs = len(best["pairwise_iptm"])
    if n_pairs != n_chains * (n_chains - 1) // 2:
        raise ValueError(
            f"Pool {pool_name} has {n_pairs} chain pairs in the ColabFold output but "
            f"{len(protein_ids)} protein ids in the pool file."
        )

    chain_ptm = best.get("per_chain_ptm") or {}

    rows = []
    # combinations() walks every pair once, in the same order for protein ids and chain labels, so the
    # two stay in step
    pairs = zip(
        itertools.combinations(protein_ids, 2),
        itertools.combinations(CHAIN_LABELS[:n_chains], 2),
    )
    for (protein_a, protein_b), (chain_a, chain_b) in pairs:
        key = f"{chain_a}-{chain_b}"
        pair_iptms = [model["pairwise_iptm"][key] for model in models]

        # ipSAE is missing from a model when ColabFold failed to compute it, which it only warns about
        pair_ipsaes = [pair_ipsae(model, chain_a, chain_b) for model in models]
        pair_ipsaes = [value for value in pair_ipsaes if value is not None]
        pair_ipsae_best = pair_ipsae(best, chain_a, chain_b)

        rows.append(
            {
                "pool_name": pool_name,
                "n_proteins": n_chains,
                "protein_a": protein_a,
                "protein_b": protein_b,
                "chain_a": chain_a,
                "chain_b": chain_b,
                # Averaged over every model, as in agg_chain_pair_iptms in the afpool paper. Rounded to
                # drop the float noise the average picks up
                "pair_iptm": round(sum(pair_iptms) / len(pair_iptms), 4),
                "pair_iptm_best": best["pairwise_iptm"][key],
                # Filled in below, once every pair of the pool is known
                "pair_iptm_z": "",
                "pair_ipsae": round(sum(pair_ipsaes) / len(pair_ipsaes), 4)
                if pair_ipsaes
                else "",
                "pair_ipsae_best": round(pair_ipsae_best, 4)
                if pair_ipsae_best is not None
                else "",
                "pool_iptm": best.get("iptm", ""),
                # The weaker of the two chains: a pair score cannot be trusted past the confidence
                # ColabFold has in the individual folds it is scoring
                "min_chain_ptm": min(chain_ptm[chain_a], chain_ptm[chain_b])
                if chain_a in chain_ptm and chain_b in chain_ptm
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
    is then reduced to its row with the highest pair_iptm. ColabFold does not report clashes, so unlike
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
        input_dir: Directory holding the ColabFold output for one or more pools.
        pools_tsv: pools.tsv written by afpool.py, used to name the chains of each pool.
        output_file: Output TSV filename, without the .tsv extension.
        bait: Only keep pairs including the bait, taken as the first protein id of the first pool.
        iptm_threshold: pair_iptm a potential pair must exceed.
        z_threshold: pair_iptm_z a potential pair must exceed.
    """
    output_file = output_file + ".tsv"
    pools, bait_id = read_pools(pools_tsv)
    jobs = collect_scores(input_dir)

    if not jobs:
        print(f"No *_scores_rank_*.json files found in {input_dir}")
        return

    print(f"Found {len(jobs)} pools in {input_dir}")

    data_rows = []
    for job, scores_files in sorted(jobs.items()):
        pool = pools.get(job)
        if pool is None:
            print(f"Skipping {job}: no matching pool in {pools_tsv}")
            continue
        pool_name, protein_ids = pool

        try:
            data_rows.extend(pool_rows(pool_name, scores_files, protein_ids))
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
        description="Explode pooled ColabFold predictions into per-pair confidence scores"
    )
    parser.add_argument(
        "--input-dir",
        "-i",
        default=".",
        help="Directory holding the ColabFold pool output (default: current directory)",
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
    # Check that every pool has its top-ranked (rank_001) scores file
    for job, scores_files in collect_scores(args.input_dir).items():
        if 1 not in scores_files:
            print(f"Error: Pool {job} has no {job}_scores_rank_001_*.json file")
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
