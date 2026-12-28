#!/usr/bin/env nextflow
//
// hSieve: human-only FASTQ from PDX paired-end FASTQ
//
//   sample sheet --> NORMALIZE_INPUT --> SIEVE_PAIR, one task per FASTQ pair
//                                          |--> COLLECT   per-sample tables
//                                          '--> REPORT    QC tables and PDF
//
// Run it with hSieve.sh, which sets the environment and the config files.
//

nextflow.enable.types = true

include { NORMALIZE_INPUT } from './modules/normalize_input'
include { SIEVE_PAIR } from './modules/sieve_pair'
include { COLLECT } from './modules/collect'
include { REPORT } from './modules/report'

params {
    // Sample sheet: BIC mapping file, directory sheet, or file sheet
    input: Path

    // Tag of the output folder Project_<tag>
    project: String = 'NNNN'

    // Publish pairs whose written reads do not agree with the species counts
    allow_warnings: Boolean = false

    // Output folder
    outdir: String

    // Drop read pairs with both ends unmapped
    drop_unmapped: Boolean = false

    // Pair size, in GiB, above which SIEVE_PAIR asks for the long time limit.
    // Read by conf/iris.config.
    long_pair_gb: Float = 6

    // Hybrid genome, from conf/genome_<genome>.config
    genome: String
    genome_fai: String
    bwa_index: String
    mouse_prefix: String
}

// True when sievePair.sh put a warning in the counts table of a pair
def has_warning(counts: Path) -> Boolean {
    return counts.splitCsv(header: true, sep: '\t').any { row -> row.warning != 'none' }
}

workflow {
    main:
    scripts = "${projectDir}/scripts"
    outdir = "${launchDir.resolve(params.outdir)}"

    units_csv = NORMALIZE_INPUT(
        params.input,
        file("${scripts}/normalizeInput.R"),
        "${launchDir}",
        params.genome_fai,
        params.bwa_index,
        params.mouse_prefix
    )

    units = units_csv
        .flatMap { csv -> csv.splitCsv(header: true, quote: '"') }
        .map { row ->
            record(
                id: "${row.sample}___${row.out_1.replace('.gz', '')}",
                sample: row.sample,
                fastq_1: file(row.fastq_1),
                fastq_2: file(row.fastq_2),
                out_1: row.out_1,
                out_2: row.out_2,
                // Integer is 32 bits at run time, so the size is in MiB
                mib: (row.bytes.toLong() / 1024 ** 2).toInteger()
            )
        }

    sieved = SIEVE_PAIR(
        units,
        file("${scripts}/sievePair.sh"),
        params.bwa_index,
        params.mouse_prefix,
        params.drop_unmapped
    )
    counts = sieved.map { r -> r.counts }.collect()
    stats = sieved.map { r -> r.stats }.collect()

    collected = COLLECT(
        units_csv,
        counts,
        file("${scripts}/collectSamples.R"),
        outdir,
        params.project,
        params.genome,
        workflow.manifest.version,
        params.allow_warnings
    )

    qc = REPORT(
        counts,
        stats,
        file("${scripts}/hSieveReport.R"),
        params.project,
        params.genome,
        workflow.manifest.version
    )

    publish:
    fastq = sieved.filter { r -> params.allow_warnings || !has_warning(r.counts) }
    tables = collected.map { r -> r.tables }
    mapping = collected.map { r -> r.mapping }
    warnings = collected.map { r -> r.warnings }
    units = units_csv
    qc = qc
}

output {
    fastq {
        path { r ->
            r.fastq_1 >> "FASTQ/Project_${params.project}/Sample_${r.sample}/"
            r.fastq_2 >> "FASTQ/Project_${params.project}/Sample_${r.sample}/"
        }
    }
    tables {
        path '.'
    }
    mapping {
        path '.'
    }
    warnings {
        path '.'
    }
    units {
        path 'runlog'
    }
    qc {
        path '.'
    }
}
