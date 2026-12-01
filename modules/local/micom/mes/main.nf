nextflow.enable.types = true

process MICOM_MES {
    tag "${growth_zip.baseName}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    growth_zip: Path        // GrowthResults zip: one sample and medium, or the merged zip of an earlier run

    output:
    record(mes: file("${growth_zip.baseName}.mes.csv"))

    topic:
    tuple(task.process, 'micom', eval("python3 -c 'import micom; print(micom.__version__)'")) >> 'versions'

    script:
    // task.ext.args holds the micom_mes.py options (see conf/modules.config)
    def args = task.ext.args ?: ''
    """
    micom_mes.py --zip ${growth_zip} --out ${growth_zip.baseName}.mes.csv ${args}
    """

    stub:
    """
    echo 'metabolite,name,sample_id,MES' > ${growth_zip.baseName}.mes.csv
    """
}
