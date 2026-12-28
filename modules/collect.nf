nextflow.enable.types = true

// Per-sample tables, BIC mapping files, and the list of warnings, in the
// layout of the output folder.
process COLLECT {
    input:
    units: Path
    counts: Bag<Path>
    collect_r: Path
    outdir: String
    project: String
    genome: String
    version: String
    allow_warnings: Boolean

    stage:
    stageAs counts, 'counts/*'

    output:
    record(
        tables: files('FASTQ/**'),
        mapping: files('meta/*'),
        warnings: file('runlog/warnings.txt')
    )

    script:
    def allow = allow_warnings ? '--allow-warnings' : ''
    """
    Rscript --no-init-file ${collect_r} \\
        --units ${units} \\
        --outdir '${outdir}' \\
        --project '${project}' \\
        --genome '${genome}' \\
        --version '${version}' \\
        ${allow} \\
        counts/*
    """
}
