#
# Unit tests of scripts/collectSamples.R on made-up counts. Run them with
# tests/run.sh. Files go to R's own temporary folder in TMPDIR.
#

suppressPackageStartupMessages({
    library(tidyverse)
    library(fs)
    library(glue)
})

script <- path_abs("../scripts/collectSamples.R")
rscript <- path(R.home("bin"), "Rscript")

units <- tribble(
    ~sample, ~fastq_1, ~fastq_2, ~out_1, ~out_2, ~bytes,
    "s2", "/in/b_R1.fastq.gz", "/in/b_R2.fastq.gz", "b_R1.fastq.gz", "b_R2.fastq.gz", 1e10,
    "S1", "/in/x/a_R1.fastq.gz", "/in/x/a_R2.fastq.gz", "x__a_R1.fastq.gz", "x__a_R2.fastq.gz", 20,
    "S1", "/in/y/a_R1.fastq.gz", "/in/y/a_R2.fastq.gz", "y__a_R1.fastq.gz", "y__a_R2.fastq.gz", 30
)
counts <- units |>
    select(sample, out_1) |>
    mutate(reads = c(100, 200, 4e9), human = reads * 0.9, mouse = reads * 0.1,
        ambiguous = 0, unmapped = 0, kept = human, written = human,
        singletons = 0, mouse_prefix = "MM39_", warning = "none")

# Run the script in a new folder; returns the folder, status, and messages
collect <- function(units, counts, ...) {
    d <- dir_create(tempfile("case_"))
    write_csv(units, path(d, "units.csv"))
    files <- glue("c{seq_len(nrow(counts))}.counts.tsv")
    walk(seq_len(nrow(counts)), \(i) write_tsv(counts[i, ], path(d, files[i])))
    err <- path(d, "err")
    old <- setwd(d)
    on.exit(setwd(old))
    status <- system2(rscript, c("--no-init-file", script, "--units", "units.csv",
        "--outdir", "/proj/out", "--project", "P1", "--genome", "hg_mm",
        "--version", "9.9", c(...), files), stdout = err, stderr = err)
    list(dir = d, status = status, err = str_c(read_lines(err), collapse = "\n"))
}
table_of <- function(run, s) {
    read_tsv(path(run$dir, "FASTQ", "Project_P1", glue("Sample_{s}"),
        glue("{s}___hSieve.tsv")), show_col_types = FALSE)
}

test_that("tables and mapping files are written", {
    run <- collect(units, counts)
    expect_equal(run$status, 0)
    s1 <- table_of(run, "S1")
    expect_equal(s1$fastq_1, c("/in/x/a_R1.fastq.gz", "/in/y/a_R1.fastq.gz"))
    expect_equal(s1$reads, c(200, 4e9))
    expect_equal(unique(s1$genome), "hg_mm")
    expect_equal(nrow(table_of(run, "s2")), 1)
    # large counts are written in full
    expect_match(read_lines(path(run$dir, "FASTQ/Project_P1/Sample_S1/S1___hSieve.tsv"))[3],
        "\t4000000000\t")

    lines <- read_lines(path(run$dir, "meta/hSieve_sample_mapping.txt"))
    expect_equal(lines, c(
        "_1\tS1\thSieve_9.9\t/proj/out/FASTQ/Project_P1/Sample_S1\tPE",
        "_1\ts2\thSieve_9.9\t/proj/out/FASTQ/Project_P1/Sample_s2\tPE"))
    expect_equal(read_lines(path(run$dir, "meta/s2___hSieve_sample_mapping.txt")), lines[2])
    expect_equal(as.numeric(file_size(path(run$dir, "runlog/warnings.txt"))), 0)
})

test_that("a warning stops the run, unless warnings are allowed", {
    bad <- counts |> mutate(warning = replace(warning, 3, "1 reads lost their mate"))
    run <- collect(units, bad)
    expect_gt(run$status, 0)
    expect_match(run$err, "S1  y__a_R1.fastq.gz: 1 reads lost their mate")
    expect_match(run$err, "resume the run with -w")
    expect_false(dir_exists(path(run$dir, "meta")))

    run <- collect(units, bad, "--allow-warnings")
    expect_equal(run$status, 0)
    expect_equal(read_lines(path(run$dir, "runlog/warnings.txt")),
        "S1  y__a_R1.fastq.gz: 1 reads lost their mate")
})

test_that("missing, unknown, and repeated pairs stop the run", {
    run <- collect(units, counts[1:2, ])
    expect_gt(run$status, 0)
    expect_match(run$err, "no counts for S1 y__a_R1.fastq.gz")
    expect_match(collect(units[1:2, ], counts)$err, "not in units.csv: S1 y__a_R1")
    expect_match(collect(units, counts[c(1:3, 3), ])$err, "counted more than once: S1 y__a")
})
