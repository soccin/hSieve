#!/usr/bin/env Rscript
#
# hSieveReport.R -- QC tables and PDF report of an hSieve run
#
# Reads the counts table and the samtools stats file of every FASTQ pair
# (<id>.counts.tsv and <id>.stats.txt, from sievePair.sh), sums them by
# sample, and writes
#
#   hSieve_species.tsv   species counts, one row per sample
#   hSieve_mapping.tsv   mapping metrics, one row per sample
#   hSieve_report.pdf    run summary, species content, mapping QC
#
# usage: Rscript hSieveReport.R --project TAG --genome NAME --version V
#            [--out DIR] DIR
#

suppressPackageStartupMessages({
    library(tidyverse)
    library(fs)
    library(glue)
    library(patchwork)
})

# ---------------------------------------------------------------------------
# Numbers
# ---------------------------------------------------------------------------

read_counts <- function(files) {
    files |>
        map(\(f) {
            read_tsv(f, show_col_types = FALSE, col_types = cols(
                sample = col_character(), out_1 = col_character(),
                mouse_prefix = col_character(), warning = col_character(),
                .default = col_double())) |>
                mutate(id = str_remove(path_file(f), "\\.counts\\.tsv$"))
        }) |>
        list_rbind()
}

# NA, not NaN, for a sample with nothing to divide by
ratio <- function(a, b) if_else(b == 0, NA, a / b)

species_table <- function(counts) {
    counts |>
        summarize(
            pairs = n(),
            across(c(reads, human, mouse, ambiguous, unmapped, kept, written), sum),
            mouse_prefix = str_c(unique(mouse_prefix), collapse = ","),
            .by = sample
        ) |>
        mutate(
            pct_human = 100 * ratio(human, reads),
            pct_mouse = 100 * ratio(mouse, reads),
            pct_ambiguous = 100 * ratio(ambiguous, reads),
            pct_unmapped = 100 * ratio(unmapped, reads),
            pct_kept = 100 * ratio(kept, reads),
            est_pct_human = 100 * ratio(human, human + mouse),
            est_pct_mouse = 100 * ratio(mouse, human + mouse)
        ) |>
        arrange(sample)
}

# The SN (summary) and IS (insert size) lines of samtools stats files
read_stats <- function(files) {
    lines <- files |>
        map(\(f) {
            tibble(
                id = str_remove(path_file(f), "\\.stats\\.txt$"),
                line = read_lines(f)
            )
        }) |>
        list_rbind()
    fields <- \(tag) {
        lines |>
            filter(str_starts(line, glue("{tag}\t"))) |>
            separate_wider_delim(line, "\t", names = c("tag", "key", "value"),
                too_many = "drop") |>
            mutate(value = as.numeric(value)) |>
            select(-tag)
    }
    list(
        summary = fields("SN") |> mutate(key = str_remove(key, ":$")),
        inserts = fields("IS") |>
            transmute(id, size = as.integer(key), n = value)
    )
}

#
# Mean and standard deviation of the insert size, by the rule of samtools
# stats: only the smallest 99% of the pairs count, because a few very large
# values would dominate both numbers. sievePair.sh asks samtools for the whole
# histogram, so that the rule can be applied here, after summing.
#
main_inserts <- function(inserts, bulk = 0.99) {
    inserts |>
        summarize(n = sum(n), .by = c(sample, size)) |>
        arrange(sample, size) |>
        mutate(before = lag(cumsum(n), default = 0) / sum(n), .by = sample) |>
        filter(before <= bulk) |>
        select(-before)
}

insert_summary <- function(main) {
    main |>
        summarize(
            insert_mean = sum(size * n) / sum(n),
            # samtools leaves size 0 out of the sum of squares
            insert_sd = sqrt(sum(((size - insert_mean)^2 * n)[size > 0]) / sum(n)),
            .by = sample
        )
}

# Rates are worked out from the summed counts, not averaged over the pairs.
mapping_table <- function(summary, main) {
    summary |>
        summarize(value = sum(value), .by = c(sample, key)) |>
        pivot_wider(names_from = key, values_from = value) |>
        transmute(
            sample,
            reads = `raw total sequences`,
            reads_mapped = `reads mapped`,
            pct_mapped = 100 * ratio(`reads mapped`, `raw total sequences`),
            pct_properly_paired =
                100 * ratio(`reads properly paired`, `raw total sequences`),
            error_rate = ratio(mismatches, `bases mapped (cigar)`),
            mean_read_length = ratio(`total length`, `raw total sequences`)
        ) |>
        left_join(insert_summary(main), by = "sample") |>
        arrange(sample)
}

# ---------------------------------------------------------------------------
# Look. Colors follow the read class on every page; values are printed on the
# marks, so no color carries a number alone.
# ---------------------------------------------------------------------------

class_colors <- c(
    human = "#257de0",
    mouse = "#f47230",
    ambiguous = "#00b894",
    unmapped = "#f2a600"
)
class_labels <- c(
    human = "human",
    mouse = "mouse",
    ambiguous = "ambiguous (one end on each genome)",
    unmapped = "unmapped"
)
ink <- "#191919"
ink2 <- "#666666"
grid <- "#e7e7e7"
plain <- "#5a6472"

ROW_IN <- 0.25          # height of one sample row
MAX_ROWS <- 24          # samples per page; more go on further pages
PAGE_WIDTH <- 11
INSERT_COLS <- 4
INSERT_ROW_IN <- 1.25
INSERT_BIN <- 5         # bases per point of the insert-size curves

theme_report <- theme_minimal(base_size = 9) +
    theme(
        text = element_text(color = ink),
        axis.text = element_text(color = ink2),
        axis.title = element_text(color = ink2),
        panel.grid.major.y = element_blank(),
        panel.grid.minor = element_blank(),
        panel.grid.major.x = element_line(color = grid, linewidth = 0.3),
        strip.text = element_text(hjust = 0, face = "bold", color = ink),
        legend.position = "top",
        legend.justification = "left",
        legend.title = element_blank(),
        plot.title = element_text(face = "bold"),
        plot.title.position = "plot",
        plot.caption = element_text(color = ink2, hjust = 0),
        plot.caption.position = "plot"
    )

full <- scales::label_comma(accuracy = 1)
# 193.9K, 41.2M; whole numbers below 1000
compact <- function(x) {
    short <- scales::label_number(scale_cut = scales::cut_short_scale(),
        accuracy = 0.1)
    if_else(x < 1000, full(x), short(x))
}

# Put plots of fixed height at the top of a page. The caption goes under the
# title, so that it stays next to the plots on a page that is not full.
page <- function(plots, heights, title, caption) {
    wrap_plots(c(plots, list(plot_spacer())), ncol = 1) +
        plot_layout(heights = unit(c(heights, 1),
            c(rep("in", length(heights)), "null"))) +
        plot_annotation(title = title, subtitle = caption, theme = theme(
            plot.title = element_text(face = "bold", size = 12, color = ink),
            plot.subtitle = element_text(color = ink2, size = 8),
            plot.margin = margin(14, 16, 12, 16)
        ))
}

# Samples as a factor, first sample at the top
top_down <- function(tbl) mutate(tbl, sample = fct_rev(fct_inorder(sample)))

page_title <- function(title, part) {
    if (part$of > 1) glue("{title} ({part$i} of {part$of})") else title
}

# ---------------------------------------------------------------------------
# Pages. Each function draws one page for the samples of one part.
# ---------------------------------------------------------------------------

page_summary <- function(species, mapping, info, part) {
    facts <- tibble(
        name = c("Project", "Genome", "hSieve", "Date", "Samples",
            "FASTQ pairs", "Reads in", "Reads kept"),
        value = c(glue("Project_{info$project}"), info$genome, info$version,
            info$date, full(info$samples), full(info$pairs), full(info$reads),
            glue("{full(info$kept)}  ({sprintf('%.2f', 100 * info$kept / info$reads)}%)")),
        col = rep(c(0, 0.5), each = 4),
        row = rep(4:1, 2)
    )
    p_facts <- ggplot(facts, aes(y = row)) +
        geom_text(aes(x = col, label = name), hjust = 0, size = 3.1, color = ink2) +
        geom_text(aes(x = col + 0.12, label = value), hjust = 0, size = 3.1,
            color = ink) +
        scale_x_continuous(limits = c(0, 1), expand = expansion(0)) +
        scale_y_continuous(limits = c(0.5, 4.5), expand = expansion(0)) +
        theme_void()

    columns <- c(reads = "reads", human = "human %", mouse = "mouse %",
        kept = "kept %", mapped = "mapped %")
    place <- c(reads = 0.5, human = 0.62, mouse = 0.74, kept = 0.86, mapped = 0.98)
    pct <- \(x) sprintf("%.2f", x)
    cells <- species |>
        left_join(select(mapping, sample, pct_mapped), by = "sample") |>
        transmute(sample, reads = full(reads), human = pct(pct_human),
            mouse = pct(pct_mouse), kept = pct(pct_kept), mapped = pct(pct_mapped)) |>
        top_down()
    long <- cells |>
        pivot_longer(-sample, names_to = "column", values_to = "label")
    n <- nrow(species)
    head <- enframe(columns, name = "column", value = "label")

    p_table <- ggplot(long, aes(y = as.integer(sample))) +
        geom_hline(yintercept = seq_len(n + 1) - 0.5, color = grid, linewidth = 0.3) +
        geom_hline(yintercept = n + 0.5, color = ink2, linewidth = 0.4) +
        geom_text(data = cells, aes(x = 0, label = sample), hjust = 0, size = 3,
            color = ink) +
        geom_text(aes(x = place[column], label = label), hjust = 1, size = 3,
            color = ink) +
        geom_text(data = head, aes(x = place[column], y = n + 1, label = label),
            hjust = 1, size = 3, color = ink2) +
        annotate("text", x = 0, y = n + 1, label = "sample", hjust = 0, size = 3,
            color = ink2) +
        scale_x_continuous(limits = c(0, 1), expand = expansion(0)) +
        scale_y_continuous(limits = c(0.5, n + 1.5), expand = expansion(0)) +
        theme_void()

    page(list(p_facts, plot_spacer(), p_table), c(1, 0.2, ROW_IN * (n + 1)),
        page_title("hSieve run summary", part),
        str_c("human, mouse, kept: percent of all reads, by the hSieve filter ",
            "rule. mapped: percent of all reads that map to the hybrid genome, ",
            "human or mouse."))
}

page_species <- function(species, part) {
    samples <- top_down(species)
    est <- samples |>
        select(sample, human = est_pct_human, mouse = est_pct_mouse) |>
        pivot_longer(-sample, names_to = "species", values_to = "pct") |>
        mutate(species = fct_relevel(species, "human", "mouse"))
    # The human share is printed inside its segment when there is room, the
    # mouse share just past the end of the bar.
    est_human <- est |> filter(species == "human", pct >= 12)
    est_mouse <- est |> filter(species == "mouse")

    p_est <- ggplot(est, aes(x = pct, y = sample, fill = species)) +
        geom_col(width = 0.7, color = "white", linewidth = 0.5,
            position = position_stack(reverse = TRUE)) +
        geom_text(data = est_human, aes(x = 1.5, label = sprintf("%.2f%%", pct)),
            hjust = 0, size = 2.8, color = "white") +
        geom_text(data = est_mouse,
            aes(x = 101.5, label = sprintf("mouse %.2f%%", pct)),
            hjust = 0, size = 2.8, color = ink) +
        scale_fill_manual(values = class_colors, labels = class_labels) +
        scale_x_continuous(breaks = seq(0, 100, 25), limits = c(0, 122),
            expand = expansion(mult = c(0, 0))) +
        labs(title = "Species estimate", y = NULL,
            x = "% of reads assigned to a species (human + mouse = 100)") +
        theme_report

    classes <- samples |>
        select(sample, human = pct_human, mouse = pct_mouse,
            ambiguous = pct_ambiguous, unmapped = pct_unmapped) |>
        pivot_longer(-sample, names_to = "class", values_to = "pct") |>
        mutate(class = fct_relevel(class, names(class_colors)))
    p_classes <- ggplot(classes, aes(x = pct, y = sample, fill = class)) +
        geom_col(width = 0.7) +
        geom_text(aes(label = sprintf("%.2f", pct)), hjust = -0.15, size = 2.6,
            color = ink) +
        facet_wrap(~class, nrow = 1, scales = "free_x",
            labeller = as_labeller(class_labels)) +
        scale_fill_manual(values = class_colors, guide = "none") +
        scale_x_continuous(breaks = scales::breaks_pretty(n = 3),
            expand = expansion(mult = c(0, 0.35))) +
        labs(title = "Reads by class", y = NULL,
            x = "% of all reads (each panel has its own scale)") +
        theme_report +
        theme(panel.spacing.x = unit(2, "lines"))

    page(list(p_est, p_classes), rep(ROW_IN * nrow(species), 2),
        page_title("Species content of PDX reads, by the hSieve filter rule", part),
        str_c(
            "Each read pair is judged by the contig each end maps to, as the ",
            "hSieve filter does; MAPQ is not used. Primary reads, duplicates ",
            "included.\n",
            "Ambiguous: one end on a human contig and the other on a mouse ",
            "contig; the filter drops these. Species estimate: human and mouse ",
            "reads only."))
}

page_kept <- function(species, most_reads, part) {
    samples <- top_down(species) |>
        mutate(unmapped_dropped = reads - kept - mouse - ambiguous)
    long <- samples |>
        select(sample, human = kept, mouse, ambiguous, unmapped = unmapped_dropped) |>
        pivot_longer(-sample, names_to = "class", values_to = "n") |>
        mutate(class = fct_relevel(class, names(class_colors)))
    fate <- c(human = "kept", mouse = "dropped, mouse",
        ambiguous = "dropped, ambiguous", unmapped = "dropped, unmapped")
    # Unmapped pairs are dropped only when the run asks for it.
    shown <- if (sum(samples$unmapped_dropped) > 0) names(fate) else names(fate)[1:3]
    long <- long |> filter(class %in% shown)

    p <- ggplot(long, aes(x = n, y = sample, fill = class)) +
        geom_col(width = 0.7, color = "white", linewidth = 0.5,
            position = position_stack(reverse = TRUE)) +
        geom_text(data = samples |> filter(kept >= 0.15 * most_reads),
            inherit.aes = FALSE,
            mapping = aes(y = sample, x = 0.012 * most_reads, label = compact(kept)),
            hjust = 0, size = 2.8, color = "white") +
        geom_text(data = samples, inherit.aes = FALSE,
            mapping = aes(y = sample, x = reads + 0.012 * most_reads,
                label = glue("dropped {compact(reads - kept)}")),
            hjust = 0, size = 2.8, color = ink) +
        scale_fill_manual(values = class_colors, labels = fate[shown], breaks = shown) +
        scale_x_continuous(labels = scales::label_number(
            scale_cut = scales::cut_short_scale()),
            limits = c(0, 1.18 * most_reads), expand = expansion(0)) +
        labs(y = NULL, x = "reads") +
        theme_report

    page(list(p), ROW_IN * nrow(species),
        page_title("Reads kept and dropped", part),
        str_c("Kept: read pairs with no end on a mouse contig. These are human ",
            "pairs and, unless the run drops them, pairs with both ends unmapped."))
}

page_mapping <- function(mapping, limits, part) {
    metrics <- c(
        pct_mapped = "mapped, % of reads",
        pct_properly_paired = "properly paired, % of reads",
        error_rate = "error rate, % of mapped bases"
    )
    long_form <- \(tbl) {
        tbl |>
            mutate(error_rate = 100 * error_rate) |>
            select(sample, all_of(names(metrics))) |>
            pivot_longer(-sample, names_to = "metric", values_to = "value") |>
            mutate(metric = fct_relevel(metric, names(metrics)))
    }
    long <- top_down(mapping) |> long_form()

    p <- ggplot(long, aes(x = value, y = sample)) +
        geom_blank(data = mutate(long_form(limits), sample = long$sample[1])) +
        geom_point(size = 2.4, color = plain) +
        geom_text(aes(label = sprintf("%.2f", value)), hjust = -0.35, size = 2.6,
            color = ink) +
        facet_wrap(~metric, nrow = 1, scales = "free_x",
            labeller = as_labeller(metrics)) +
        scale_x_continuous(breaks = scales::breaks_pretty(n = 3),
            expand = expansion(mult = c(0.08, 0.3))) +
        # The invisible layer names one sample; without this it sets the order
        scale_y_discrete(limits = levels(long$sample)) +
        labs(y = NULL, x = "each panel has its own scale, which does not start at 0") +
        theme_report +
        theme(panel.grid.major.y = element_line(color = grid, linewidth = 0.3),
            panel.spacing.x = unit(2, "lines"))

    page(list(p), ROW_IN * nrow(mapping),
        page_title("Mapping to the hybrid genome", part),
        str_c("From samtools stats, summed over the FASTQ pairs of a sample. ",
            "Human and mouse reads together, before the filter.\n",
            "Error rate: mismatches (NM) over mapped bases (CIGAR)."))
}

page_inserts <- function(main, mapping, limits, part) {
    curves <- main |>
        filter(size > 0) |>
        mutate(bin = size %/% INSERT_BIN) |>
        summarize(n = sum(n), .by = c(sample, bin)) |>
        complete(sample, bin = seq(0, limits$size %/% INSERT_BIN),
            fill = list(n = 0)) |>
        mutate(size = INSERT_BIN * (bin + 0.5)) |>
        mutate(pct = 100 * n / sum(n), .by = sample) |>
        mutate(sample = factor(sample, levels = mapping$sample))
    notes <- mapping |>
        mutate(
            sample = factor(sample, levels = mapping$sample),
            label = if_else(is.na(insert_mean), "no mapped pairs",
                glue("mean {round(insert_mean)}, SD {round(insert_sd)}"))
        )
    n_rows <- ceiling(nrow(mapping) / INSERT_COLS)

    p <- ggplot(curves, aes(x = size, y = pct)) +
        geom_area(fill = plain, alpha = 0.15) +
        geom_line(color = plain, linewidth = 0.5) +
        geom_text(data = notes, aes(x = Inf, y = Inf, label = label),
            hjust = 1.05, vjust = 1.4, size = 2.6, color = ink2) +
        facet_wrap(~sample, ncol = INSERT_COLS, drop = FALSE) +
        scale_x_continuous(expand = expansion(0)) +
        scale_y_continuous(limits = c(0, 1.15 * limits$pct),
            breaks = scales::breaks_pretty(n = 3), expand = expansion(0)) +
        labs(x = "insert size, bases", y = glue("% of pairs\nper {INSERT_BIN} bases")) +
        theme_report +
        theme(panel.spacing.x = unit(1.5, "lines"),
            panel.grid.major.y = element_line(color = grid, linewidth = 0.3))

    page(list(p), INSERT_ROW_IN * n_rows + 0.3 * (n_rows - 1),
        page_title("Insert size", part),
        str_c("Read pairs with both ends mapped to the same contig, human and ",
            "mouse together. The largest 1% of insert sizes of each sample are ",
            "left out, as samtools stats does."))
}

# ---------------------------------------------------------------------------

# The height of the page that needs the most room. A PDF made by R has one
# page size, so every page gets it.
page_height <- function(n) {
    rows <- min(n, MAX_ROWS)
    insert_rows <- ceiling(rows / INSERT_COLS)
    max(
        1.4 + 2 * (0.95 + ROW_IN * rows),           # species
        3.2 + ROW_IN * rows,                        # summary
        1.9 + (INSERT_ROW_IN + 0.3) * insert_rows   # insert size
    )
}

write_report <- function(file, species, mapping, main, info) {
    parts <- species |>
        mutate(part = (row_number() - 1) %/% MAX_ROWS + 1) |>
        pull(sample, name = part) |>
        (\(s) split(unname(s), as.integer(names(s))))()
    each_part <- \(draw) {
        iwalk(unname(parts), \(samples, i) {
            print(draw(\(tbl) filter(tbl, sample %in% samples),
                list(i = i, of = length(parts))))
        })
    }
    # Scales shared by all parts of a page, so that parts can be compared
    most_reads <- max(species$reads)
    insert_limits <- list(
        size = max(main$size, 1),
        pct = main |>
            filter(size > 0) |>
            mutate(bin = size %/% INSERT_BIN) |>
            summarize(n = sum(n), .by = c(sample, bin)) |>
            mutate(pct = 100 * n / sum(n), .by = sample) |>
            pull(pct) |>
            max(1)
    )

    pdf(file, width = PAGE_WIDTH, height = page_height(nrow(species)),
        title = glue("hSieve report, Project_{info$project}"))
    on.exit(dev.off())
    each_part(\(of, part) page_summary(of(species), of(mapping), info, part))
    each_part(\(of, part) page_species(of(species), part))
    each_part(\(of, part) page_kept(of(species), most_reads, part))
    each_part(\(of, part) page_mapping(of(mapping), mapping, part))
    each_part(\(of, part) page_inserts(of(main), of(mapping), insert_limits, part))
}

main <- function() {
    library(optparse)
    args <- OptionParser(usage = "%prog [options] DIR") |>
        add_option("--project", help = "project tag") |>
        add_option("--genome", help = "name of the hybrid genome") |>
        add_option("--version", help = "hSieve version") |>
        add_option("--out", default = ".", help = "output folder [%default]") |>
        parse_args(positional_arguments = 1)
    opts <- args$options

    count_files <- dir_ls(args$args, glob = "*.counts.tsv")
    if (length(count_files) == 0) {
        stop(glue("no *.counts.tsv in {args$args}"), call. = FALSE)
    }
    stats_files <- str_replace(count_files, "\\.counts\\.tsv$", ".stats.txt")
    missing <- stats_files[!file_exists(stats_files)]
    if (length(missing) > 0) {
        stop(glue("no samtools stats file: {str_c(missing, collapse = ', ')}"),
            call. = FALSE)
    }

    counts <- read_counts(count_files)
    stats <- read_stats(stats_files)
    by_id <- counts |> select(id, sample)
    species <- species_table(counts) |>
        mutate(genome = opts$genome, version = opts$version)
    main_part <- stats$inserts |>
        inner_join(by_id, by = "id") |>
        main_inserts()
    mapping <- stats$summary |>
        inner_join(by_id, by = "id") |>
        mapping_table(main_part)

    dir_create(opts$out)
    species |>
        mutate(across(contains("pct_"), \(x) round(x, 2))) |>
        relocate(mouse_prefix, .before = genome) |>
        write_tsv(path(opts$out, "hSieve_species.tsv"), na = "NA")
    mapping |>
        left_join(select(species, sample, pairs), by = "sample") |>
        relocate(pairs, .after = sample) |>
        mutate(
            across(starts_with("pct_"), \(x) round(x, 2)),
            error_rate = signif(error_rate, 4),
            across(c(mean_read_length, insert_mean, insert_sd), \(x) round(x, 1))
        ) |>
        write_tsv(path(opts$out, "hSieve_mapping.tsv"), na = "NA")

    write_report(path(opts$out, "hSieve_report.pdf"), species, mapping, main_part,
        list(project = opts$project, genome = opts$genome, version = opts$version,
            date = format(Sys.Date()), samples = nrow(species),
            pairs = nrow(counts), reads = sum(species$reads),
            kept = sum(species$kept)))
    message(glue("{nrow(species)} samples, {nrow(counts)} FASTQ pairs"))
}

if (sys.nframe() == 0) main()
