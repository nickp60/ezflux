//
// Phase 2 - growth: simulate every sample on every diet that applies to it, at every tradeoff
//
nextflow.enable.types = true

include { MICOM_GROW } from '../../../modules/local/micom/grow/main'
include { Growth     } from '../../../workflows/types'
include { Taxonomy   } from '../../../workflows/types'

workflow GROW {

    take:
    taxonomy: Channel<Taxonomy>
    diet_rows: Channel<Map>          // [ id, medium, diet ] per sample and diet
    micom_db: Value<Path>
    tradeoffs: List<String>          // cooperative tradeoffs (--micom_tradeoff): every sample and diet is grown at each of them

    main:
    diets = diet_rows.map { row -> record(id: row.id as String, medium: row.medium as String, diet: row.diet as Path) }
    // one growth run per sample, diet and tradeoff; with several tradeoffs the result label gets a __<tradeoff> suffix
    runs = taxonomy.join(diets, by: 'id').flatMap { r ->
        tradeoffs.collect { t ->
            record(id: r.id, medium: r.medium, tradeoff: t, key: "${r.id}__${r.medium}${tradeoffs.size() > 1 ? '__' + t : ''}".toString(), taxonomy: r.taxonomy, diet: r.diet)
        }
    }
    growth = MICOM_GROW(runs, micom_db)

    emit:
    growth: Channel<Growth> = growth
}
