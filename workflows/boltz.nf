/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / WORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { PROCESS_TSV           } from '../modules/process_tsv'
include { POOL; POOL_ANALYSIS; poolInput   } from '../modules/pool'
include { PREPARE_BOLTZ_CACHE   } from '../modules/prepare_boltz_cache'
include { BOLTZ_PREDICT         } from '../modules/boltz_predict'
include { RANK_AF               } from '../modules/rank_af'
include { batchByInput          } from '../modules/utils'

workflow BOLTZ {
    take:
    accession_file
    boltz_model
    inf_batch

    main:

    ch_pools_tsv = channel.empty()

    if (params.pool) {
        POOL (poolInput(accession_file), 'boltz')
        ch_input_raw = POOL.out.pools.flatten()
        ch_pools_tsv = POOL.out.pools_tsv
    } else {
        PROCESS_TSV (accession_file, 'boltz')
        ch_input_raw = PROCESS_TSV.out.processed_tsv_output.flatten()
    }

    PREPARE_BOLTZ_CACHE(boltz_model)
    boltz_cache = PREPARE_BOLTZ_CACHE.out.cache
    
    BOLTZ_PREDICT (
        batchByInput(ch_input_raw, ch_input_raw, inf_batch, ''),
        boltz_cache
    )

    if (params.pool) {
        POOL_ANALYSIS (
            BOLTZ_PREDICT.out.predictions.collect(),
            ch_pools_tsv
        )
        boltz_results = POOL_ANALYSIS.out.analysis_results
    } else {
        RANK_AF (
            BOLTZ_PREDICT.out.confidence_json.collect(),
            'boltz'
        )
        boltz_results = RANK_AF.out.tsv
    }

    emit:
    preprocessed        = ch_input_raw
    pools_tsv           = ch_pools_tsv
    msa                 = BOLTZ_PREDICT.out.msa
    predictions         = BOLTZ_PREDICT.out.predictions
    ranked              = boltz_results
}