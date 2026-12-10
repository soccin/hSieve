#!/usr/bin/env Rscript
#
# hSieveReport.R -- one table and one plot of the hSieve species counts
#
# Collects every <sample>___hSieve.species.tsv under the given directories
# (hSieve.sh writes one per conversion, or with -e) and writes
#
#   <prefix>.tsv   one row per sample: read counts, percentages, estimate
#   <prefix>.pdf   the species estimate and the read classes, per sample
#
# usage: Rscript hSieveReport.R [-o PREFIX] DIR [DIR ...]
#

suppressPackageStartupMessages({
    library(optparse)
    library(tidyverse)
    library(fs)
    library(glue)
    library(patchwork)
})

parser <- OptionParser(usage = "%prog [-o PREFIX] DIR [DIR ...]") |>
    add_option(c("-o", "--out"), default = "hSieve_species",
        help = "prefix of the output files [%default]")
opts <- parse_args(parser, positional_arguments = c(1, Inf))
roots <- opts$args
prefix <- opts$options$out

missing <- discard(roots, dir_exists)
if (length(missing) > 0) {
    stop(glue("no such directory: {str_c(missing, collapse = ', ')}"))
}

files <- dir_ls(roots, recurse = TRUE, glob = "*___hSieve.species.tsv")
if (length(files) == 0) {
    stop(glue("no *___hSieve.species.tsv under {str_c(roots, collapse = ', ')}"))
}

species_cols <- cols(
    sample = col_character(),
    mouse_prefix = col_character(),
    version = col_character(),
    input = col_character(),
    .default = col_double()
)

tbl <- files |>
    map(\(f) {
        read_tsv(f, col_types = species_cols, show_col_types = FALSE) |>
            mutate(file = as.character(f))
    }) |>
    list_rbind()

dups <- tbl |> count(sample) |> filter(n > 1) |> pull(sample)
if (length(dups) > 0) {
    tbl |> filter(sample %in% dups) |> select(sample, file) |> print(n = Inf)
    stop("some samples have more than one species table; pass narrower directories")
}

#
# Percentages again from the counts, rather than the rounded ones in the files.
#
tbl <- tbl |>
    mutate(
        pct_human = 100 * human / reads,
        pct_mouse = 100 * mouse / reads,
        pct_ambiguous = 100 * ambiguous / reads,
        pct_unmapped = 100 * unmapped / reads,
        est_pct_human = 100 * human / (human + mouse),
        est_pct_mouse = 100 * mouse / (human + mouse)
    ) |>
    arrange(sample)

pct_cols <- c("pct_human", "pct_mouse", "pct_ambiguous", "pct_unmapped",
    "est_pct_human", "est_pct_mouse")

tbl |>
    select(sample, reads, human, mouse, ambiguous, unmapped,
        all_of(pct_cols), kept, mouse_prefix, version, input) |>
    mutate(across(all_of(pct_cols), \(x) round(x, 2))) |>
    write_tsv(glue("{prefix}.tsv"), na = "NA")

tbl |>
    select(sample, reads, all_of(pct_cols)) |>
    mutate(across(all_of(pct_cols), \(x) round(x, 2))) |>
    print(n = Inf, width = Inf)

#
# Plot. Colors follow the class on both panels; values are printed on the
# bars, so no color carries a number alone.
#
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

theme_report <- theme_minimal(base_size = 9) +
    theme(
        text = element_text(color = ink),
        axis.text = element_text(color = ink2),
        axis.title = element_text(color = ink2),
        panel.grid.major.y = element_blank(),
        panel.grid.minor = element_blank(),
        panel.grid.major.x = element_line(color = "#e7e7e7", linewidth = 0.3),
        strip.text = element_text(hjust = 0, face = "bold", color = ink),
        legend.position = "top",
        legend.justification = "left",
        legend.title = element_blank(),
        plot.title = element_text(face = "bold"),
        plot.title.position = "plot",
        plot.caption = element_text(color = ink2, hjust = 0),
        plot.caption.position = "plot"
    )

samples <- tbl |> mutate(sample = fct_rev(fct_inorder(sample)))

est <- samples |>
    select(sample, human = est_pct_human, mouse = est_pct_mouse) |>
    pivot_longer(-sample, names_to = "species", values_to = "pct") |>
    mutate(species = fct_relevel(species, "human", "mouse"))

#
# The human share is printed inside its segment when there is room, the mouse
# share just past the end of the bar.
#
est_human <- est |> filter(species == "human", pct >= 12)
est_mouse <- est |> filter(species == "mouse")

p_est <- ggplot(est, aes(x = pct, y = sample, fill = species)) +
    geom_col(width = 0.7, color = "white", linewidth = 0.5,
        position = position_stack(reverse = TRUE)) +
    geom_text(data = est_human, aes(x = 1.5, label = sprintf("%.2f%%", pct)),
        hjust = 0, size = 2.8, color = "white") +
    geom_text(data = est_mouse, aes(x = 101.5, label = sprintf("mouse %.2f%%", pct)),
        hjust = 0, size = 2.8, color = ink) +
    scale_fill_manual(values = class_colors, labels = class_labels) +
    scale_x_continuous(breaks = seq(0, 100, 25), limits = c(0, 122),
        expand = expansion(mult = c(0, 0))) +
    labs(
        title = "Species estimate",
        x = "% of reads assigned to a species (human + mouse = 100)",
        y = NULL
    ) +
    theme_report

classes <- samples |>
    select(sample, human = pct_human, mouse = pct_mouse,
        ambiguous = pct_ambiguous, unmapped = pct_unmapped) |>
    pivot_longer(-sample, names_to = "class", values_to = "pct") |>
    mutate(class = fct_relevel(class, names(class_colors)))

p_classes <- ggplot(classes, aes(x = pct, y = sample, fill = class)) +
    geom_col(width = 0.7) +
    geom_text(aes(label = sprintf("%.2f", pct)),
        hjust = -0.15, size = 2.6, color = ink) +
    facet_wrap(~class, nrow = 1, scales = "free_x",
        labeller = as_labeller(class_labels)) +
    scale_fill_manual(values = class_colors, guide = "none") +
    scale_x_continuous(breaks = scales::breaks_pretty(n = 3),
        expand = expansion(mult = c(0, 0.35))) +
    labs(
        title = "Reads by class",
        x = "% of all reads (each panel has its own scale)",
        y = NULL
    ) +
    theme_report +
    theme(panel.spacing.x = unit(2, "lines"))

n_samples <- nrow(tbl)
panel_in <- 0.9 + 0.25 * n_samples

p <- p_est / p_classes +
    plot_annotation(
        title = "Species content of PDX reads, by the hSieve filter rule",
        caption = str_c(
            "Each read pair is judged by the contig each end maps to, as the hSieve filter ",
            "does; MAPQ is not used. Primary reads, duplicates included.\n",
            "Ambiguous: one end on a human contig and the other on a mouse contig; ",
            "the filter drops these. ",
            "Species estimate: human and mouse reads only."
        ),
        theme = theme(
            plot.title = element_text(face = "bold", size = 12, color = ink),
            plot.caption = element_text(color = ink2, hjust = 0, size = 8)
        )
    )

ggsave(glue("{prefix}.pdf"), p, width = 11, height = 1.4 + 2 * panel_in)

message(glue("wrote {prefix}.tsv and {prefix}.pdf ({n_samples} samples)"))
