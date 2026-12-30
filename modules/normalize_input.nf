nextflow.enable.types = true

// Check the sample sheet, the FASTQ files, and the genome, and list the
// FASTQ pairs. Never cached: the content of a FASTQ directory can change
// while the sheet stays the same.
process NORMALIZE_INPUT {
    cache false

    input:
    sheet: Path
    normalize_r: Path
    base: String
    fai: String
    bwa_index: String
    mouse_prefix: String

    stage:
    stageAs sheet, 'sample_sheet'

    output:
    file('units.csv')

    script:
    """
    Rscript --no-init-file ${normalize_r} \\
        --input sample_sheet \\
        --base '${base}' \\
        --fai '${fai}' \\
        --bwa-index '${bwa_index}' \\
        --mouse-prefix '${mouse_prefix}' \\
        --out units.csv
    """
}
