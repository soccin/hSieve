#!/usr/bin/env Rscript
#
# normalizeInput.R -- check an hSieve sample sheet and list its FASTQ pairs
#
# Reads any of the three sample sheet formats, finds the FASTQ files, checks
# them and the genome, and writes one row per FASTQ pair:
#
#   sample,fastq_1,fastq_2,out_1,out_2,bytes
#
# out_1 and out_2 are the names of the output files. They are the input names,
# unless two pairs of a sample have the same name; then each gets a tag in
# front. bytes is the gzipped size of the pair.
#
# Every problem found in a step is reported, not only the first.
#
# usage: Rscript normalizeInput.R --input SHEET --base DIR --out units.csv
#            --fai FASTA.fai --bwa-index PREFIX --mouse-prefix MM39_
#

suppressPackageStartupMessages({
    library(tidyverse)
    library(fs)
    library(glue)
})

FORMATS <- str_c(
    "The sample sheet must be one of:\n",
    "  BIC mapping      5 tab-separated columns, no header:\n",
    "                   library, sample, run, FASTQ directory, PE\n",
    "  directory sheet  CSV with the header  sample,fastq_dir\n",
    "  file sheet       CSV with the header  sample,fastq  or\n",
    "                   sample,fastq,fastq_2"
)

GZ <- "\\.f(?:ast)?q\\.gz$"

# Stop with every message in msgs. Nothing happens when there are none.
fail_if_any <- function(msgs) {
    if (length(msgs) > 0) {
        shown <- head(msgs, 20)
        more <- length(msgs) - length(shown)
        if (more > 0) shown <- c(shown, glue("... and {more} more"))
        stop(str_c(shown, collapse = "\n"), call. = FALSE)
    }
}

#
# Which read a FASTQ name is, and the name of the other read of the pair.
#
# The read is told by, in this order: _R1_<digits> or .R1_<digits> at the end
# of the name, _R1 or .R1 at the end, or the rightmost .R1. in it. An R1
# anywhere else, for example in a sample name, is not touched.
#
READ_PATTERNS <- c(
    glue("^(.*[_.]R)([12])(_[0-9]+{GZ})"),
    glue("^(.*[_.]R)([12])({GZ})"),
    glue("^(.*\\.R)([12])(\\..*{GZ})")
)

split_read <- function(name) {
    hit <- READ_PATTERNS |>
        map(\(p) str_match(name, p)) |>
        detect(\(m) !is.na(m[1, 1]))
    if (is.null(hit)) return(NULL)
    list(before = hit[1, 2], read = hit[1, 3], after = hit[1, 4])
}

read_of <- function(names) {
    map_chr(names, \(n) split_read(n)$read %||% NA_character_)
}

r2_name <- function(names) {
    map_chr(names, \(n) {
        s <- split_read(n)
        if (is.null(s) || s$read != "1") return(NA_character_)
        str_c(s$before, "2", s$after)
    })
}

#
# Sample sheets. All give the columns row, sample, run, dir, fastq_1, fastq_2,
# with NA where a format has no such column.
#
read_bic <- function(lines) {
    fields <- str_split(lines, "\t")
    n_fields <- lengths(fields)
    wrong <- which(n_fields != 5)
    fail_if_any(glue("row {wrong}: {n_fields[wrong]} columns, expected 5"))
    tbl <- tibble(
        row = seq_along(fields),
        sample = map_chr(fields, 2),
        run = map_chr(fields, 3),
        dir = map_chr(fields, 4),
        type = map_chr(fields, 5)
    )
    bad <- tbl |> filter(type != "PE")
    fail_if_any(glue_data(bad,
        "row {row}, sample {sample}: type is '{type}'. ",
        "hSieve maps paired-end reads (PE) only"))
    tbl |>
        select(-type) |>
        mutate(fastq_1 = NA_character_, fastq_2 = NA_character_)
}

read_csv_sheet <- function(lines) {
    tbl <- read_csv(I(str_c(lines, "\n", collapse = "")),
        col_types = cols(.default = col_character()), na = "",
        name_repair = "minimal", show_col_types = FALSE, progress = FALSE)
    bad <- problems(tbl)
    fail_if_any(glue_data(bad,
        "line {row} of the sample sheet: expected {expected}, got {actual}"))
    cols <- names(tbl)

    known <- list(
        c("sample", "fastq_dir"),
        c("sample", "fastq"),
        c("sample", "fastq", "fastq_2")
    )
    if (!any(map_lgl(known, \(k) setequal(k, cols) && !anyDuplicated(cols)))) {
        stop(glue("unknown header: {str_c(cols, collapse = ',')}\n{FORMATS}"),
            call. = FALSE)
    }

    missing <- c(fastq_dir = NA_character_, fastq = NA_character_,
        fastq_2 = NA_character_)
    tbl |>
        add_column(!!!missing[setdiff(names(missing), cols)]) |>
        transmute(row = row_number(), sample, run = NA_character_,
            dir = fastq_dir, fastq_1 = fastq, fastq_2)
}

read_sheet <- function(path) {
    lines <- read_lines(path) |>
        str_remove("^\ufeff") |>
        str_remove("\r$") |>
        keep(\(l) str_detect(l, "[^\\s,]"))
    if (length(lines) == 0) stop(glue("empty sample sheet: {path}"), call. = FALSE)

    if (str_detect(lines[1], "\t")) {
        sheet <- read_bic(lines)
    } else if (str_detect(lines[1], ",")) {
        sheet <- read_csv_sheet(lines)
    } else {
        stop(glue("unknown sample sheet format: {path}\n{FORMATS}"), call. = FALSE)
    }
    if (nrow(sheet) == 0) stop(glue("no samples in {path}"), call. = FALSE)

    sheet <- sheet |> mutate(across(where(is.character), str_trim))
    fail_if_any(sheet |>
        filter(is.na(sample) |
            !str_detect(sample, "^[A-Za-z0-9][A-Za-z0-9_.-]*$")) |>
        glue_data("row {row}: bad sample name '{sample}'. Use letters, digits, ",
            "'_', '.', and '-', starting with a letter or digit"))
    fail_if_any(sheet |>
        filter(is.na(coalesce(dir, fastq_1)) | coalesce(dir, fastq_1) == "") |>
        glue_data("row {row}, sample {sample}: no FASTQ given"))
    sheet
}

#
# R1 files of one FASTQ directory. list.files() is used instead of
# fs::dir_ls() because it follows links to directories.
#
find_r1 <- function(dir, row, sample) {
    where <- glue("row {row}, sample {sample}")
    if (!dir_exists(dir)) stop(glue("{where}: no such directory: {dir}"), call. = FALSE)

    files <- list.files(dir, pattern = GZ, recursive = TRUE, full.names = TRUE)
    name <- path_file(files)
    read <- read_of(name)
    loose_r1 <- str_detect(name, "[_.]R1[_.]")

    fail_if_any(glue("{where}: cannot tell which read this file is: {f}",
        f = files[is.na(read) & loose_r1]))
    r1 <- files[!is.na(read) & read == "1"]
    if (length(r1) == 0) stop(glue("{where}: no R1 FASTQ in {dir}"), call. = FALSE)

    # An R2 without its R1 would be left out without a word.
    r2 <- files[!is.na(read) & read == "2"]
    expected <- path(path_dir(r1), r2_name(path_file(r1)))
    fail_if_any(glue("{where}: R2 without an R1: {f}",
        f = r2[!path(r2) %in% expected]))
    sort(r1, method = "radix")
}

#
# Tag for pairs of one sample whose files have the same name: the run, if the
# runs differ, otherwise the nearest parent folder that differs. When no
# single folder level tells all of them apart, every level that differs.
# paths are the files with the same name: R1, or R2 when only those are.
#
collision_tags <- function(runs, paths) {
    clean <- \(x) str_replace_all(x, "[^A-Za-z0-9_.-]", "_")
    if (!anyNA(runs) && !anyDuplicated(runs)) return(clean(runs))

    parents <- path_split(path_dir(paths)) |> map(rev)
    depth <- max(lengths(parents))
    levels <- map(seq_len(depth), \(k) map_chr(parents, \(p) coalesce(p[k], "")))
    single <- detect(levels, \(l) !anyDuplicated(l) && all(l != ""))
    if (!is.null(single)) return(clean(single))

    differ <- keep(levels, \(l) n_distinct(l) > 1)
    clean(reduce(rev(differ), \(a, b) str_c(a, "_", b)))
}

name_outputs <- function(units) {
    units <- units |>
        mutate(out_1 = path_file(fastq_1), out_2 = path_file(fastq_2)) |>
        add_count(sample, out_1, name = "n_1") |>
        add_count(sample, out_2, name = "n_2") |>
        mutate(group = case_when(n_1 > 1 ~ out_1, n_2 > 1 ~ str_c("2 ", out_2)))
    units |>
        mutate(tag = if (is.na(group[1])) NA_character_ else
            collision_tags(run, if (n_1[1] > 1) fastq_1 else fastq_2),
            .by = c(sample, group)) |>
        mutate(
            out_1 = if_else(is.na(tag), out_1, str_c(tag, "__", out_1)),
            out_2 = if_else(is.na(tag), out_2, str_c(tag, "__", out_2))
        ) |>
        select(-n_1, -n_2, -group, -tag)
}

#
# Checks of the FASTQ files
#
first_record_ok <- function(path) {
    con <- gzfile(path, "rt")
    on.exit(close(con))
    rec <- tryCatch(suppressWarnings(readLines(con, n = 4)),
        error = \(e) character())
    length(rec) == 4 && str_starts(rec[1], "@") && str_starts(rec[3], "\\+")
}

check_files <- function(units) {
    files <- units |>
        pivot_longer(c(fastq_1, fastq_2), names_to = "read", values_to = "path") |>
        mutate(where = glue("row {row}, sample {sample}"))

    fail_if_any(files |>
        filter(!file_exists(path) | dir_exists(path)) |>
        glue_data("{where}: no such file: {path}"))
    fail_if_any(files |>
        filter(!file_access(path, "read")) |>
        glue_data("{where}: cannot read {path}"))
    fail_if_any(files |>
        filter(!str_detect(path_file(path),
            glue("^[A-Za-z0-9_][A-Za-z0-9_.+-]*{GZ}"))) |>
        glue_data("{where}: bad file name, need letters, digits, '_.+-', and ",
            ".fastq.gz or .fq.gz at the end: {path}"))

    # The same file under two names (a link) counts as the same file.
    files <- files |> mutate(real = as.character(path_real(path)))
    fail_if_any(files |>
        filter(n() > 1, .by = real) |>
        summarize(rows = str_c(unique(where), collapse = "; "), .by = real) |>
        glue_data("FASTQ used more than once: {real} ({rows})"))
    fail_if_any(files |>
        filter(!map_lgl(real, first_record_ok)) |>
        glue_data("{where}: empty, or not a gzipped FASTQ: {path}"))

    size <- file_info(files$real)$size |> as.numeric()
    files |>
        mutate(size = size) |>
        summarize(bytes = sum(size), .by = id) |>
        right_join(units, by = "id")
}

#
# Check of the genome. The contigs bwa reports are those of its own index, so
# they must be the contigs of the FASTA index.
#
check_genome <- function(fai, bwa_index, mouse_prefix) {
    index <- str_c(bwa_index, c(".amb", ".ann", ".bwt", ".pac", ".sa"))
    needed <- c(fai, index)
    fail_if_any(glue("genome file not found: {f}", f = needed[!file_exists(needed)]))

    contigs <- read_lines(fai) |> str_extract("^[^\t]+")
    ann <- read_lines(index[2])
    indexed <- ann[seq(2, length(ann), by = 2)] |> str_split_i(" ", 2)
    if (!setequal(contigs, indexed)) {
        stop(glue("{fai} and {bwa_index} do not have the same contigs"), call. = FALSE)
    }
    is_mouse <- str_starts(contigs, fixed(mouse_prefix))
    if (!any(is_mouse)) {
        stop(glue("not a hybrid genome: no contig of {fai} starts with ",
            "{mouse_prefix}"), call. = FALSE)
    }
    if (all(is_mouse)) {
        stop(glue("not a hybrid genome: every contig of {fai} starts with ",
            "{mouse_prefix}"), call. = FALSE)
    }
}

normalize_input <- function(input, base) {
    sheet <- read_sheet(input) |>
        mutate(across(c(dir, fastq_1, fastq_2),
            \(p) if_else(is.na(p) | p == "", NA_character_,
                as.character(path_abs(p, start = base)))))

    from_dirs <- sheet |> filter(!is.na(dir))
    if (nrow(from_dirs) > 0) {
        found <- from_dirs |>
            select(dir, row, sample) |>
            pmap(\(dir, row, sample) {
                tryCatch(list(ok = find_r1(dir, row, sample)),
                    error = \(e) list(error = conditionMessage(e)))
            })
        fail_if_any(map(found, "error") |> compact() |> list_c())
        sheet <- from_dirs |>
            mutate(fastq_1 = map(found, "ok")) |>
            unnest(fastq_1)
    }

    fail_if_any(sheet |>
        filter(is.na(fastq_2), is.na(r2_name(path_file(fastq_1)))) |>
        glue_data("row {row}, sample {sample}: cannot work out the R2 name of ",
            "{fastq_1}. Give it in a fastq_2 column"))

    units <- sheet |>
        mutate(
            fastq_2 = if_else(is.na(fastq_2),
                as.character(path(path_dir(fastq_1), r2_name(path_file(fastq_1)))),
                fastq_2),
            id = row_number()
        ) |>
        check_files() |>
        name_outputs()

    outputs <- units |>
        pivot_longer(c(out_1, out_2), names_to = "read", values_to = "out")
    fail_if_any(outputs |>
        count(sample, out) |>
        filter(n > 1) |>
        glue_data("sample {sample}: {n} output files would be named {out}. ",
            "Rename the input files"))

    units |>
        arrange(sample, fastq_1) |>
        select(sample, fastq_1, fastq_2, out_1, out_2, bytes)
}

main <- function() {
    library(optparse)
    opts <- OptionParser(usage = "%prog [options]") |>
        add_option("--input", help = "sample sheet") |>
        add_option("--base", help = "folder that relative paths start from") |>
        add_option("--fai", help = "FASTA index of the hybrid genome") |>
        add_option("--bwa-index", dest = "bwa_index", help = "bwa index prefix") |>
        add_option("--mouse-prefix", dest = "mouse_prefix",
            help = "prefix of the mouse contigs") |>
        add_option("--out", default = "units.csv", help = "output file [%default]") |>
        parse_args()
    needed <- c("input", "base", "fai", "bwa_index", "mouse_prefix")
    fail_if_any(glue("missing option --{o}",
        o = str_replace(setdiff(needed, names(opts)), "_", "-")))

    check_genome(opts$fai, opts$bwa_index, opts$mouse_prefix)
    units <- normalize_input(opts$input, opts$base)
    # Full digits: Nextflow reads this number, so never 1e+10
    units |>
        mutate(bytes = format(bytes, scientific = FALSE, trim = TRUE)) |>
        write_csv(opts$out)
    message(glue("{n_distinct(units$sample)} samples, {nrow(units)} FASTQ pairs, ",
        "{round(sum(units$bytes) / 1024^3, 1)} GiB"))
}

if (sys.nframe() == 0) main()
