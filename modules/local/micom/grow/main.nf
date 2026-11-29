nextflow.enable.types = true

process MICOM_GROW {
    tag "${id}__${medium}"
    label 'process_medium'

    // No container: Gurobi/CPLEX need a license that the host usually provides (module load,
    // GRB_LICENSE_FILE, token server). Pin micom to the version you validated in environment.yml.
    conda "${moduleDir}/environment.yml"

    input:
    record(id: String, medium: String, taxonomy: Path, diet: Path)   // taxonomy CSV + medium (.qza, or CSV/TSV with reaction, flux)
    model_db: Path                                                   // micom model database, e.g. AGORA

    output:
    record(
        id: id,
        medium: medium,
        zip: file("${id}__${medium}.zip"),
        build_manifest: file("${id}__${medium}.build_manifest.csv"),
        models: file("${id}__${medium}.models"),     // the built community model(s), one pickle per sample
    )

    topic:
    tuple(task.process, 'micom', eval("python3 -c 'import micom; print(micom.__version__)'")) >> 'versions'

    script:
    // task.ext.args holds the micom_grow.py options (see conf/modules.config)
    // --threads is the number of samples micom solves in parallel (not Gurobi's threads): one sample per task, so 1
    def args = task.ext.args ?: ''
    """
    micom_grow.py \\
        --taxonomy ${taxonomy} \\
        --medium ${diet} \\
        --model-db ${model_db} \\
        --label ${id}__${medium} \\
        --out ${id}__${medium} \\
        --models-dir ${id}__${medium}.models \\
        --threads 1 \\
        ${args}
    """

    stub:
    """
    touch ${id}__${medium}.zip
    mkdir ${id}__${medium}.models
    echo 'sample_id,found_taxa,total_taxa,found_fraction,found_abundance_fraction' > ${id}__${medium}.build_manifest.csv
    """
}
