nextflow.enable.types = true

process MICOM_MERGE {
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    growth_zips: Bag<Path>        // GrowthResults zips (sample_id = <sample>__<medium>): per sample and medium, or merged
    build_manifests: Bag<Path>    // optional: the matching micom build manifests or found_fraction.csv files
    mes_tables: Bag<Path>         // the MICOM_MES tables of these zips (may be empty)

    stage:
    stageAs(growth_zips, 'zips*/*')           // results of different runs may share file names
    stageAs(build_manifests, 'manifests*/*')
    stageAs(mes_tables, 'mes*/*')

    output:
    record(
        growth: file("*.growth.zip"),
        exchanges: file("*.exchanges.csv"),
        growth_rates: file("*.growth_rates.csv"),
        production_rates: file("*.production_rates.csv"),
        consumption_rates: file("*.consumption_rates.csv"),
        mes: file("*.mes.csv"),
        tradeoff_html: files("*.tradeoff.html"),   // empty unless the samples were grown at several tradeoffs
        found_fraction: file("*.found_fraction.csv"),
        import_niche: file("*.import_niche.html"),
        export_niche: file("*.export_niche.html"),
        growth_rates_html: file("*.growth_rates.html"),
        plots: files("*_mqc.png"),       // static plots for MultiQC
    )

    topic:
    tuple(task.process, 'micom', eval("python3 -c 'import micom; print(micom.__version__)'")) >> 'versions'

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: 'ezflux'
    """
    micom_merge.py --prefix ${prefix} ${args}
    """

    stub:
    def prefix = task.ext.prefix ?: 'ezflux'
    """
    touch ${prefix}.growth.zip ${prefix}.exchanges.csv ${prefix}.growth_rates.csv \\
        ${prefix}.production_rates.csv ${prefix}.consumption_rates.csv ${prefix}.mes.csv ${prefix}.tradeoff.html ${prefix}.found_fraction.csv \\
        ${prefix}.import_niche.html ${prefix}.export_niche.html ${prefix}.growth_rates.html \\
        growth_rates_mqc.png found_fraction_mqc.png import_niche_mqc.png export_niche_mqc.png
    """
}
