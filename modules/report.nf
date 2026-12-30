nextflow.enable.types = true

// The two QC tables and the PDF report.
process REPORT {
    input:
    counts: Bag<Path>
    stats: Bag<Path>
    report_r: Path
    project: String
    genome: String
    version: String

    stage:
    stageAs counts, 'pairs/*'
    stageAs stats, 'pairs/*'

    output:
    files('qc/*')

    script:
    """
    Rscript --no-init-file ${report_r} \\
        --project '${project}' \\
        --genome '${genome}' \\
        --version '${version}' \\
        --out qc \\
        pairs
    """
}
