nextflow.enable.types = true

process MICOM_GROW {
    tag "${key}"
    label 'process_medium'

    // No container: Gurobi/CPLEX need a license that the host usually provides (module load,
    // GRB_LICENSE_FILE, token server). Pin micom to the version you validated in environment.yml.
    conda "${moduleDir}/environment.yml"

    input:
    // taxonomy CSV + medium (.qza, or CSV/TSV with reaction, flux); key = <id>__<medium>, with __<tradeoff> appended when several tradeoffs are run
    record(id: String, medium: String, tradeoff: String, key: String, taxonomy: Path, diet: Path)
    model_db: Path                                                   // micom model database, e.g. AGORA

    output:
    record(
        id: id,
        medium: medium,
        tradeoff: tradeoff,
        key: key,
        zip: file("${key}.zip"),
        build_manifest: file("${key}.build_manifest.csv"),
        models: file("${key}.models"),     // the built community model(s), one pickle per sample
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
        --label ${key} \\
        --tradeoff ${tradeoff} \\
        --out ${key} \\
        --models-dir ${key}.models \\
        --threads 1 \\
        ${args}
    """

    stub:
    """
    touch ${key}.zip
    mkdir ${key}.models
    echo 'sample_id,found_taxa,total_taxa,found_fraction,found_abundance_fraction' > ${key}.build_manifest.csv
    """
}
