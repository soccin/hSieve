#
# Unit tests of scripts/hSieveReport.R on made-up counts and alignments. Run
# them with tests/run.sh. Files go to R's own temporary folder in TMPDIR.
#

suppressPackageStartupMessages({
    library(tidyverse)
    library(fs)
    library(glue)
})

script <- path_abs("../scripts/hSieveReport.R")
rscript <- path(R.home("bin"), "Rscript")
report <- new.env()
sys.source(script, envir = report)

# The SAM lines of n read pairs. A share of them is unmapped, and one in 50
# has a very large insert, which the 99% rule must leave out.
sam_pairs <- function(n, seed, unmapped = 0.1) {
    set.seed(seed)
    size <- round(rnorm(n, 350, 60))
    far <- runif(n) < 0.02
    size[far] <- round(runif(sum(far), 2000, 6000))
    none <- runif(n) < unmapped
    miss <- rbinom(n, 1, 0.3)
    s <- strrep("A", 10)
    q <- strrep("I", 10)
    one <- if_else(none,
        glue("p{seed}_{1:n}\t77\t*\t0\t0\t*\t*\t0\t0\t{s}\t{q}"),
        glue("p{seed}_{1:n}\t99\tchr1\t1000\t60\t10M\t=\t{990 + size}\t{size}",
            "\t{s}\t{q}\tNM:i:{miss}"))
    two <- if_else(none,
        glue("p{seed}_{1:n}\t141\t*\t0\t0\t*\t*\t0\t0\t{s}\t{q}"),
        glue("p{seed}_{1:n}\t147\tchr1\t{990 + size}\t60\t10M\t=\t1000\t-{size}",
            "\t{s}\t{q}\tNM:i:0"))
    c(rbind(one, two))
}
header <- c("@HD\tVN:1.5\tSO:unsorted", "@SQ\tSN:chr1\tLN:100000")

samtools_stats <- function(lines, file, ...) {
    sam <- tempfile(fileext = ".sam")
    write_lines(c(header, lines), sam)
    expect_equal(system2("samtools", c("stats", ..., sam), stdout = file), 0)
    file
}

counts_row <- function(sample, id, reads, mouse = 0.1) {
    tibble(sample = sample, out_1 = glue("{id}.fastq.gz"), reads = reads,
        human = reads * (1 - mouse), mouse = reads * mouse, ambiguous = 0,
        unmapped = 0, kept = human, written = human, singletons = 0,
        mouse_prefix = "MM39_", warning = "none")
}

run_report <- function(dir, out = path(dir, "qc")) {
    err <- path(dir, "err")
    status <- system2(rscript, c("--no-init-file", script, "--project", "P1",
        "--genome", "hg_mm", "--version", "9.9", "--out", out,
        path(dir, "pairs")), stdout = err, stderr = err)
    list(status = status, out = out,
        err = str_c(read_lines(err), collapse = "\n"))
}

# R writes the page objects of a PDF as plain text
pdf_pages <- function(file) {
    file |>
        read_file_raw() |>
        rawToChar(multiple = TRUE) |>
        str_c(collapse = "") |>
        str_count("/Type /Page ")
}

test_that("two halves add up to one samtools stats run", {
    halves <- list(sam_pairs(3000, 1), sam_pairs(5000, 2))
    d <- dir_create(tempfile("sum_"))
    files <- imap_chr(halves, \(x, i) {
        samtools_stats(x, path(d, glue("h{i}.stats.txt")), "-m", "1")
    })
    # the 99% rule is the default of samtools
    whole <- samtools_stats(list_c(halves), path(d, "whole.txt")) |>
        read_lines() |>
        str_subset("^SN\t") |>
        str_split("\t")
    whole <- set_names(map_dbl(whole, \(x) parse_number(x[3])),
        map_chr(whole, \(x) str_remove(x[2], ":$")))

    stats <- report$read_stats(files)
    ids <- tibble(id = c("h1", "h2"), sample = "S1")
    main <- stats$inserts |>
        inner_join(ids, by = "id") |>
        report$main_inserts()
    got <- stats$summary |>
        inner_join(ids, by = "id") |>
        report$mapping_table(main)

    expect_equal(got$reads, 16000)
    expect_equal(got$reads_mapped, unname(whole["reads mapped"]))
    # samtools prints these with one decimal
    expect_equal(round(got$insert_mean, 1), unname(whole["insert size average"]))
    expect_equal(round(got$insert_sd, 1),
        unname(whole["insert size standard deviation"]))
    expect_equal(round(got$pct_properly_paired, 1),
        unname(whole["percentage of properly paired reads (%)"]))
    expect_equal(got$error_rate, unname(whole["error rate"]), tolerance = 1e-5)
    expect_equal(got$mean_read_length, unname(whole["average length"]))
    # the rule did leave something out
    expect_lt(max(main$size), 6000)
})

test_that("rates are not averages over the pairs", {
    species <- report$species_table(bind_rows(
        counts_row("S1", "a", 900, 0), counts_row("S1", "b", 100, 1)))
    expect_equal(species$pairs, 2)
    expect_equal(species$pct_mouse, 10)
    expect_equal(species$est_pct_human, 90)
})

test_that("the script writes both tables and five pages", {
    d <- path(tempfile("run_"))
    pairs <- dir_create(path(d, "pairs"))
    todo <- tribble(
        ~sample, ~id, ~n, ~unmapped,
        "b1", "b1___x", 500, 0.1,
        "A1", "A1___x", 400, 0.1,
        "A1", "A1___y", 300, 0.1,
        "none", "none___x", 200, 1
    )
    pwalk(todo, \(sample, id, n, unmapped) {
        write_tsv(counts_row(sample, id, 2 * n), path(pairs, glue("{id}.counts.tsv")))
        samtools_stats(sam_pairs(n, n, unmapped), path(pairs, glue("{id}.stats.txt")),
            "-m", "1")
    })
    run <- run_report(d)
    expect_equal(run$status, 0)
    expect_equal(as.character(path_file(dir_ls(run$out))),
        c("hSieve_mapping.tsv", "hSieve_report.pdf", "hSieve_species.tsv"))

    species <- read_tsv(path(run$out, "hSieve_species.tsv"), show_col_types = FALSE)
    mapping <- read_tsv(path(run$out, "hSieve_mapping.tsv"), show_col_types = FALSE)
    # C-locale order, the same in both
    expect_equal(species$sample, c("A1", "b1", "none"))
    expect_equal(mapping$sample, species$sample)
    expect_equal(species$reads, c(1400, 1000, 400))
    expect_equal(mapping$pairs, c(2, 1, 1))
    expect_equal(unique(species$genome), "hg_mm")
    # a sample with no mapped reads has no rates
    expect_equal(mapping$pct_mapped[3], 0)
    expect_true(is.na(mapping$insert_mean[3]))
    expect_true(is.na(mapping$error_rate[3]))
    expect_equal(pdf_pages(path(run$out, "hSieve_report.pdf")), 5)

    file_delete(path(pairs, "b1___x.stats.txt"))
    run <- run_report(d, path(d, "qc2"))
    expect_equal(run$status, 1)
    expect_match(run$err, "no samtools stats file: .*b1___x.stats.txt")
})

test_that("many samples go on further pages", {
    d <- path(tempfile("many_"))
    pairs <- dir_create(path(d, "pairs"))
    stats <- samtools_stats(sam_pairs(200, 7), path(d, "one.txt"), "-m", "1")
    walk(sprintf("s%02d", 1:25), \(s) {
        write_tsv(counts_row(s, s, 400), path(pairs, glue("{s}.counts.tsv")))
        file_copy(stats, path(pairs, glue("{s}.stats.txt")))
    })
    run <- run_report(d)
    expect_equal(run$status, 0)
    expect_equal(pdf_pages(path(run$out, "hSieve_report.pdf")), 10)
})
