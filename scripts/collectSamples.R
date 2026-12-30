#!/usr/bin/env Rscript
#
# collectSamples.R -- per-sample tables and BIC mapping files
#
# Reads units.csv (normalizeInput.R) and the counts table of every FASTQ pair
# (sievePair.sh), and writes, in the layout of the output folder:
#
#   FASTQ/Project_<tag>/Sample_<sample>/<sample>___hSieve.tsv
#   meta/<sample>___hSieve_sample_mapping.txt
#   meta/hSieve_sample_mapping.txt
#   runlog/warnings.txt
#
# Stops when a pair of units.csv has no counts. A pair with a warning also
# stops it, unless --allow-warnings is given; then the pair is listed in
# warnings.txt, which is empty when there is nothing to report.
#
# usage: Rscript collectSamples.R --units units.csv --outdir DIR --project TAG
#            --genome NAME --version V [--allow-warnings] COUNTS [COUNTS ...]
#

suppressPackageStartupMessages({
    library(optparse)
    library(tidyverse)
    library(fs)
    library(glue)
})

parser <- OptionParser(usage = "%prog [options] COUNTS [COUNTS ...]") |>
    add_option("--units", help = "units.csv of normalizeInput.R") |>
    add_option("--outdir", help = "absolute path of the output folder") |>
    add_option("--project", help = "project tag") |>
    add_option("--genome", help = "name of the hybrid genome") |>
    add_option("--version", help = "hSieve version") |>
    add_option("--allow-warnings", dest = "allow_warnings", default = FALSE,
        action = "store_true", help = "report pairs with a warning and go on")
args <- parse_args(parser, positional_arguments = c(1, Inf))
opts <- args$options

if (!is_absolute_path(opts$outdir)) {
    stop(glue("--outdir is not an absolute path: {opts$outdir}"), call. = FALSE)
}

units <- read_csv(opts$units, show_col_types = FALSE,
    col_types = cols(bytes = col_double(), .default = col_character())) |>
    select(sample, fastq_1, out_1)

counts <- args$args |>
    map(\(f) {
        read_tsv(f, show_col_types = FALSE, col_types = cols(
            sample = col_character(), out_1 = col_character(),
            mouse_prefix = col_character(), warning = col_character(),
            .default = col_double()))
    }) |>
    list_rbind()

#
# One counts table per FASTQ pair, no more and no less
#
key <- c("sample", "out_1")
problems <- bind_rows(
    anti_join(units, counts, by = key) |> mutate(what = "no counts for"),
    anti_join(counts, units, by = key) |> mutate(what = "not in units.csv:"),
    counts |>
        filter(n() > 1, .by = all_of(key)) |>
        distinct(sample, out_1) |>
        mutate(what = "counted more than once:")
)
if (nrow(problems) > 0) {
    stop(str_c(glue_data(problems, "{what} {sample} {out_1}"), collapse = "\n"),
        call. = FALSE)
}

pairs <- units |>
    inner_join(counts, by = key) |>
    mutate(genome = opts$genome, version = opts$version) |>
    select(sample, fastq_1, out_1, reads, human, mouse, ambiguous, unmapped,
        kept, written, singletons, warning, mouse_prefix, genome, version) |>
    arrange(sample, out_1)

warned <- pairs |>
    filter(warning != "none") |>
    glue_data("{sample}  {out_1}: {warning}")
if (length(warned) > 0 && !opts$allow_warnings) {
    stop(str_c(c(
        "the reads written do not agree with the species counts:",
        str_c("  ", warned),
        "To publish these pairs anyway, resume the run with -w and its WORK_DIR."),
        collapse = "\n"), call. = FALSE)
}
dir_create("runlog")
write_lines(warned, "runlog/warnings.txt")

#
# Tables and mapping files. arrange() sorts in the C locale, so the order does
# not depend on where this runs.
#
project_dir <- path("FASTQ", glue("Project_{opts$project}"))
pairs |>
    group_split(sample) |>
    walk(\(tbl) {
        name <- tbl$sample[1]
        dir <- dir_create(path(project_dir, glue("Sample_{name}")))
        write_tsv(tbl, path(dir, glue("{name}___hSieve.tsv")))
    })

mapping <- pairs |>
    distinct(sample) |>
    arrange(sample) |>
    mutate(line = str_c("_1", sample, glue("hSieve_{opts$version}"),
        path(opts$outdir, project_dir, glue("Sample_{sample}")), "PE", sep = "\t"))

dir_create("meta")
write_lines(mapping$line, "meta/hSieve_sample_mapping.txt")
pwalk(mapping, \(sample, line) {
    write_lines(line, path("meta", glue("{sample}___hSieve_sample_mapping.txt")))
})

message(glue("{nrow(mapping)} samples, {nrow(pairs)} FASTQ pairs, ",
    "{length(warned)} with a warning"))
