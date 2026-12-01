//
// Phase 3 - merging: combine all growth results, export the tables and draw the plots
//
nextflow.enable.types = true

include { MICOM_MES      } from '../../../modules/local/micom/mes/main'
include { MICOM_MERGE    } from '../../../modules/local/micom/merge/main'

workflow MERGE {

    take:
    growth_zips: Channel<Path>        // growth results (zips) of this run or of earlier runs
    build_manifests: Channel<Path>    // optional: found fractions of these results (may be empty)

    main:
    // the Metabolic Exchange Score of every growth result (also the zips of earlier runs), merged into <name>.mes.csv
    mes = MICOM_MES(growth_zips).map { r -> r.mes }
    merged = MICOM_MERGE(growth_zips.collect(), build_manifests.collect(), mes.collect())

    emit:
    plots: Channel<Path> = merged.flatMap { r -> r.plots }   // static PNGs for MultiQC
}
