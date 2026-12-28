nextflow.enable.types = true

// Map one FASTQ pair and write its human reads, the species counts, and
// samtools stats. See scripts/sievePair.sh.
//
// The output FASTQ have the names of the input FASTQ, so the inputs must be
// staged in folders of their own: a link with the name of an output would
// make the task write into the input file.
//
// -w is always given: a pair whose reads do not add up gets a warning in its
// counts table, and COLLECT decides whether that stops the run. If the
// decision were made here, resuming with -w would map every pair again.
process SIEVE_PAIR {
    tag "${out_1}"

    input:
    record(
        id: String,
        sample: String,
        fastq_1: Path,
        fastq_2: Path,
        out_1: String,
        out_2: String,
        mib: Integer
    )
    sieve_sh: Path
    bwa_index: String
    mouse_prefix: String
    drop_unmapped: Boolean

    stage:
    stageAs fastq_1, 'in_1/*'
    stageAs fastq_2, 'in_2/*'

    output:
    record(
        sample: sample,
        fastq_1: file(out_1),
        fastq_2: file(out_2),
        counts: file("${id}.counts.tsv"),
        stats: file("${id}.stats.txt")
    )

    script:
    def drop = drop_unmapped ? '-u' : ''
    """
    bash ${sieve_sh} \\
        -i '${bwa_index}' \\
        -m '${mouse_prefix}' \\
        -s '${sample}' \\
        -1 ${fastq_1} \\
        -2 ${fastq_2} \\
        -a '${out_1}' \\
        -b '${out_2}' \\
        -c '${id}.counts.tsv' \\
        -q '${id}.stats.txt' \\
        -w ${drop}
    """
}
