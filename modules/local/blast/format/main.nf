nextflow.enable.types = true

process BLAST_FORMAT {
    tag "${id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/r-tidyverse:2.0.0'
        : 'quay.io/biocontainers/r-tidyverse:2.0.0'}"

    input:
    record(id: String, counts: Path, blast: Path)   // counts of all samples (ASV_TOFASTA) + tabular BLAST output
    model_metadata: Path

    output:
    record(
        id: id,
        abundances: file("${id}.annotated_abundances.csv"),   // placeholder,sample_id,species,abundance
        detailed: file("${id}.blast_detailed.tsv"),           // the chosen best hit per ASV of this sample
    )

    topic:
    tuple(task.process, 'R', eval("Rscript -e 'cat(as.character(getRversion()))'")) >> 'versions'

    script:
    // task.ext.args is the tie mode of --blast_ties: winner (one hit per ASV) or distribute (split over the best hits), see conf/modules.config
    def mode = task.ext.args ?: 'winner'
    """
    format_blast.R ${counts} ${blast} ${model_metadata} ${id} ${id} ${mode}
    """

    stub:
    """
    echo "placeholder,sample_id,species,abundance" > ${id}.annotated_abundances.csv
    touch ${id}.blast_detailed.tsv
    """
}
