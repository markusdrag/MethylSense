#!/usr/bin/env Rscript

# ================================================================================
#                    METHYLSENSE DATA PREPROCESSING PIPELINE
# ================================================================================
# Purpose: Read modkit bedMethyl files (13 or 18 columns) directly into methylKit
#          methylRaw objects for downstream DMR and ML analysis, then verify the
#          saved object against the raw files site by site.
#
# Author: Markus Hodal Drag
# Version: 6.1.8
# Release Date: 2026-12-15
# GitHub: https://github.com/markusdrag/MethylSense
#
# Citation:
#   Drag MH, Hvilsom C, Poulsen LL, Jensen HE, Tahas SA, Leineweber C,
#   Cray C, Bertelsen MF, Bojesen AM.
#   MethylSense: high accuracy machine learning-based diagnostics for
#   Aspergillus fumigatus infection in chickens using host cell-free DNA
#   methylation and Nanopore sequencing. J Clin Microbiol 0:e01054-25.
#   https://doi.org/10.1128/jcm.01054-25
#
# ================================================================================

SCRIPT_VERSION <- "6.1.8"
SCRIPT_DATE <- "2026-12-15"

suppressPackageStartupMessages({
  library(optparse)
  library(readxl)
  library(methylKit)
  library(data.table)
  library(qs2)
  library(parallel)
})

cmd_args_qs <- commandArgs(trailingOnly = FALSE)
file_arg_qs <- grep("^--file=", cmd_args_qs, value = TRUE)
script_dir_qs <- if (length(file_arg_qs)) {
  # Rscript writes spaces in the script path as "~+~".
  script_path_qs <- gsub("~+~", " ", sub("^--file=", "", file_arg_qs[1]), fixed = TRUE)
  dirname(normalizePath(script_path_qs, mustWork = FALSE))
} else {
  getwd()
}
qs_io_candidates <- c(
  file.path(script_dir_qs, "MethylSense_qs_io.R"),
  file.path(script_dir_qs, "..", "MethylSense_qs_io.R")
)
qs_io_hit <- qs_io_candidates[file.exists(qs_io_candidates)]
if (length(qs_io_hit) == 0L) {
  stop("Cannot find MethylSense_qs_io.R next to this script or in the parent directory.")
}
source(normalizePath(qs_io_hit[1]))

ver_candidates <- c(
  file.path(script_dir_qs, "MethylSense_version.R"),
  file.path(script_dir_qs, "..", "MethylSense_version.R")
)
ver_hit <- ver_candidates[file.exists(ver_candidates)]
if (length(ver_hit) == 0L) {
  stop("Cannot find MethylSense_version.R next to this script or in the parent directory.")
}
source(normalizePath(ver_hit[1]))

theme_candidates <- c(
  file.path(script_dir_qs, "MethylSense_theme.R"),
  file.path(script_dir_qs, "..", "MethylSense_theme.R")
)
theme_hit <- theme_candidates[file.exists(theme_candidates)]
if (length(theme_hit) == 0L) {
  stop("Cannot find MethylSense_theme.R next to this script or in the parent directory.")
}
source(normalizePath(theme_hit[1]))

# ================================================================================
# COMMAND LINE INTERFACE
# ================================================================================

option_list <- list(
  make_option(c("-s", "--species"),
    type = "character",
    help = "Species name (must match Sample Sheet)",
    metavar = "CHARACTER"
  ),
  make_option(c("-i", "--sample_sheet"),
    type = "character",
    help = "Path to sample sheet (Excel or CSV). Needs Species, ID, bedFileOrg and treatMethylkit columns",
    metavar = "FILE"
  ),
  make_option(c("-b", "--bed_dir"),
    type = "character",
    help = "Directory containing the modkit bedMethyl files named in bedFileOrg",
    metavar = "DIRECTORY"
  ),
  make_option(c("-o", "--output_dir"),
    type = "character",
    help = "Output directory for processed objects and QC files",
    metavar = "DIRECTORY"
  ),
  make_option(c("-a", "--assembly"),
    type = "character",
    default = "",
    help = "Genome assembly name (default: auto-generated from species)",
    metavar = "CHARACTER"
  ),
  make_option(c("-c", "--cores"),
    type = "integer",
    default = 20,
    help = "Number of CPU cores [default: %default]",
    metavar = "INTEGER"
  ),
  make_option(c("-m", "--min_coverage"),
    type = "integer",
    default = 1,
    help = "Minimum coverage (Nmod + Ncanonical) per CpG. 0 keeps sites with no reads [default: %default]",
    metavar = "INTEGER"
  ),
  make_option("--mod_code",
    type = "character",
    default = "auto",
    help = paste(
      "Modification code in bedMethyl column 4 to load. 'auto' uses the only code",
      "in the file, or 'm' (5mC) when several codes are present. Use 'C' for files",
      "made with --combine-mods. [default: %default]"
    ),
    metavar = "CHARACTER"
  ),
  make_option("--mapq_column",
    type = "character",
    default = NULL,
    help = paste(
      "Name of the sample-sheet column holding each sample's mean mapping",
      "quality (MAPQ). Combined with --min_mapq, samples below the threshold",
      "are dropped before any file is read. [default: no MAPQ filtering]"
    ),
    metavar = "CHARACTER"
  ),
  make_option("--min_mapq",
    type = "double",
    default = NULL,
    help = paste(
      "Minimum mean mapping quality to retain a sample (keeps samples with",
      "MAPQ >= this value, i.e. equal or better). Requires --mapq_column.",
      "[default: no MAPQ filtering]"
    ),
    metavar = "NUMERIC"
  ),
  make_option("--allow_missing",
    action = "store_true",
    default = FALSE,
    help = "Continue without samples whose bedMethyl file is missing (they are listed in the QC report)"
  ),
  make_option("--force_convert",
    action = "store_true",
    default = FALSE,
    help = "Ignored since 6.1.0, which writes no converted files. Kept so older job scripts still run"
  ),
  make_option("--write_nond",
    action = "store_true",
    default = FALSE,
    help = paste(
      "Also write one legacy 8-column nonD file per sample into --output_dir.",
      "freqC is the methylated percent (column 12) and freqT is the unmethylated",
      "percent (column 13). If the same chromosome and start appears more than once,",
      "the first row is kept and later rows are dropped. The qs2 object is unchanged.",
      "These nonD files are not read back."
    )
  ),
  make_option("--keep_first",
    action = "store_true",
    default = FALSE,
    help = paste(
      "Build the qs2 object the way version 6.0.3 did when a site is repeated:",
      "keep the first count for a chromosome and start, and drop later rows.",
      "Also writes the legacy nonD files. Without this flag, differing counts are added."
    )
  ),
  make_option("--no_parallel",
    action = "store_true",
    default = FALSE,
    help = "Disable parallel processing"
  ),
  make_option("--split_qs2",
    action = "store_true",
    default = FALSE,
    help = paste(
      "Write one small .qs2 per sample plus a manifest.rds folder instead of one",
      "combined .qs2. Keep the single .qs2 as the default on HPC. Use this when",
      "analysis will run on a laptop or a Slurm job with about 8 to 16 GB RAM,",
      "so MethylSense can stream one sample at a time. [default: %default]"
    )
  ),
  make_option("--split_existing",
    type = "character",
    default = NULL,
    help = paste(
      "Convert an existing combined .qs2 (or .qs) into a per-sample split folder",
      "without re-reading bedMethyl files. Writes <stem>_split/ next to the file",
      "unless --output_dir is set. Other load flags are ignored in this mode."
    ),
    metavar = "FILE"
  ),
  make_option("--produce_plots",
    action = "store_true",
    default = FALSE,
    help = paste(
      "While reading bedMethyl files, also write sample, chromosome, and",
      "methylation-histogram tables and plots. Off by default."
    )
  ),
  make_option("--plot_style",
    type = "character",
    default = "nature",
    help = paste(
      "Figure layout for both ggplot and Python: nature (default), paper, clean,",
      "prism, bmj, or minimal. Legends sit under the plot."
    )
  ),
  make_option("--palette",
    type = "character",
    default = "methylsense",
    help = paste(
      "Group colours for both ggplot and Python. methylsense is the default.",
      "Other choices: journal, okabe-ito, nord, viridis, scarus, trigger, surgeon,",
      "flame, picasso, emperor, garibaldi, trimma, cardinalfish, or a fishualize species name.",
      "Hypermethylation stays red and hypomethylation stays blue."
    )
  ),
  make_option("--plots_from_qs2_file",
    type = "character",
    default = NULL,
    help = paste(
      "Read an existing combined .qs2, split folder, or manifest.rds and write",
      "the same overview tables and plots. Does not re-read bedMethyl files.",
      "A combined file is unpacked whole. A split folder is read one sample at a time.",
      "Pass --output_dir for the tables. --sample_sheet is optional and is used",
      "only to name the groups."
    ),
    metavar = "FILE"
  )
)

parser <- OptionParser(
  usage = "%prog [options]",
  option_list = option_list,
  description = paste(
    "\nMethylSense Data Preprocessing Pipeline\n",
    "Reads modkit bedMethyl files into a methylRawList and verifies it against the raw files.\n",
    "By default one combined .qs2 is written. Pass --split_qs2 for a per-sample folder",
    " that analysis can stream on a low-RAM machine."
  ),
  epilogue = paste(
    "Examples:\n",
    "  Rscript MethylSense_load_data.R --species 'Minipig' --sample_sheet samples.xlsx --bed_dir ./beds --output_dir ./processed\n",
    "  Rscript MethylSense_load_data.R --species 'Chicken' --sample_sheet samples.xlsx --bed_dir ./beds --output_dir ./processed --split_qs2\n",
    "  Rscript MethylSense_load_data.R --split_existing ./processed/cohort_methylRaw.qs2\n",
    "  Rscript MethylSense_load_data.R --plots_from_qs2_file ./processed/cohort_methylRaw.qs2 --output_dir ./overview --sample_sheet samples.csv\n",
    "  Rscript MethylSense_load_data.R --species Chicken --sample_sheet samples.csv --bed_dir ./beds --output_dir ./processed --produce_plots"
  )
)

opt <- parse_args(parser)
set_methylsense_plot_style(opt$plot_style)
set_methylsense_palette(opt$palette)
methylsense_configure_plots(script_dir_qs, "auto")
if (isTRUE(opt$keep_first)) opt$write_nond <- TRUE
if (is.null(opt$split_qs2)) opt$split_qs2 <- FALSE
plots_from_saved <- !is.null(opt$plots_from_qs2_file) && nzchar(opt$plots_from_qs2_file)
if (is.null(opt$produce_plots)) opt$produce_plots <- FALSE

# Standalone conversion of an existing combined qs2 into a split folder.
if (!is.null(opt$split_existing) && nzchar(opt$split_existing)) {
  if (plots_from_saved) {
    stop("\nError: use either --plots_from_qs2_file or --split_existing.\n", call. = FALSE)
  }
  qs_path <- opt$split_existing
  if (!file.exists(qs_path)) {
    stop("\nError: --split_existing file not found: ", qs_path, "\n", call. = FALSE)
  }
  out_dir <- NULL
  if (!is.null(opt$output_dir) && nzchar(opt$output_dir)) {
    stem <- sub("\\.(qs2|qs)$", "", basename(qs_path), ignore.case = TRUE)
    out_dir <- file.path(opt$output_dir, paste0(stem, "_split"))
  }
  cat("Converting combined methylation object to a per-sample split folder...\n")
  cat("  Input:  ", qs_path, "\n")
  split_dir <- split_existing_methylsense_qs(qs_path, out_dir)
  cat("  Output: ", split_dir, "\n")
  cat("  Pass this folder (or its manifest.rds) to MethylSense_analysis.R --qs_file\n")
  cat("  when you want analysis to stream one sample at a time on a low-RAM machine.\n")
  quit(save = "no", status = 0)
}

if (!plots_from_saved && (is.null(opt$species) || is.null(opt$sample_sheet) ||
  is.null(opt$bed_dir) || is.null(opt$output_dir))) {
  print_help(parser)
  stop("\nError: Missing required arguments.\n", call. = FALSE)
}

if (!is.null(opt$min_mapq) && is.null(opt$mapq_column)) {
  stop("\nError: --min_mapq requires --mapq_column so the script knows which sample-sheet column to read.\n", call. = FALSE)
}
if (!is.null(opt$mapq_column) && is.null(opt$min_mapq)) {
  stop("\nError: --mapq_column requires --min_mapq (the minimum mean mapping quality to keep).\n", call. = FALSE)
}
if (is.na(opt$min_coverage) || opt$min_coverage < 0) {
  stop("\nError: --min_coverage must be 0 or higher.\n", call. = FALSE)
}

# ================================================================================
# HELPER: SAMPLE-LEVEL MAPQ FILTERING
# ================================================================================
# Drops samples whose per-sample mean mapping quality (read from a user-named
# column in the sample sheet) is below `min_mapq`. Retains samples with
# MAPQ >= min_mapq (equal or better). Returns the sheet unchanged when either
# argument is not supplied.

filter_samples_by_mapq <- function(sheet, mapq_column = NULL, min_mapq = NULL) {
  if (is.null(mapq_column) || is.null(min_mapq)) {
    return(sheet)
  }

  if (!mapq_column %in% colnames(sheet)) {
    stop(
      "MAPQ column '", mapq_column, "' not found in sample sheet.\n",
      "  Available columns: ", paste(colnames(sheet), collapse = ", "),
      call. = FALSE
    )
  }

  mapq_values <- suppressWarnings(as.numeric(sheet[[mapq_column]]))
  n_before <- nrow(sheet)
  n_missing <- sum(is.na(mapq_values))

  keep <- !is.na(mapq_values) & mapq_values >= min_mapq
  dropped <- sheet[!keep, , drop = FALSE]
  sheet_filtered <- sheet[keep, , drop = FALSE]

  cat("MAPQ filtering:\n")
  cat("  Column:            ", mapq_column, "\n")
  cat("  Threshold:          MAPQ >=", min_mapq, "\n")
  cat("  Samples before:    ", n_before, "\n")
  cat("  Samples retained:  ", nrow(sheet_filtered), "\n")
  cat("  Samples dropped:   ", n_before - nrow(sheet_filtered), "\n")
  if (n_missing > 0) {
    cat("  Note: ", n_missing, "sample(s) had missing/non-numeric MAPQ and were dropped\n")
  }
  if (nrow(dropped) > 0) {
    drop_ids <- if ("ID" %in% colnames(dropped)) dropped$ID else as.character(seq_len(nrow(dropped)))
    cat("  Dropped samples:   ", paste(head(drop_ids, 10), collapse = ", "))
    if (length(drop_ids) > 10) cat(", ... and", length(drop_ids) - 10, "more")
    cat("\n")
  }
  cat("\n")

  if (nrow(sheet_filtered) == 0) {
    stop("No samples remain after MAPQ filtering (threshold MAPQ >= ", min_mapq, ").", call. = FALSE)
  }

  sheet_filtered
}

# One sample in memory becomes three small summaries. CpGs are not stacked
# across samples. The histogram is 101 bins, one count per methylation percent.
summarise_loaded_cpgs <- function(df) {
  if (is.null(df) || nrow(df) < 1L) {
    stop("summarise_loaded_cpgs: sample has no CpG rows")
  }
  chr <- as.character(df$chr)
  cov <- as.numeric(df$coverage)
  num_cs <- as.numeric(df$numCs)
  plus <- df$strand == "+"
  cov_sum <- sum(cov)
  meth <- ifelse(cov > 0, 100 * num_cs / cov, NA_real_)
  bin <- floor(meth)
  bin[!is.finite(bin)] <- NA_real_
  bin <- pmin(100, pmax(0, bin))
  hist <- tabulate(bin[!is.na(bin)] + 1L, nbins = 101L)
  sample <- data.table(
    n_sites = length(cov),
    median_coverage = median(cov),
    pct_sites_cov5 = round(100 * mean(cov >= 5), 3),
    pct_plus_strand = round(100 * mean(plus), 3),
    sum_coverage = cov_sum,
    sum_numCs = sum(num_cs),
    mean_meth_pct = if (cov_sum > 0) round(100 * sum(num_cs) / cov_sum, 3) else NA_real_
  )
  by_chr <- data.table(chr = chr, coverage = cov, numCs = num_cs)[, .(
    n_sites = .N,
    median_coverage = median(coverage),
    sum_coverage = sum(coverage),
    sum_numCs = sum(numCs)
  ), by = chr]
  by_chr[, mean_meth_pct := ifelse(sum_coverage > 0, round(100 * sum_numCs / sum_coverage, 3), NA_real_)]
  list(sample = sample, chr = by_chr, hist = as.integer(hist))
}

overview_group_labels <- function(sample_ids, treatment, sheet) {
  treatment <- suppressWarnings(as.integer(treatment))
  group <- ifelse(is.na(treatment), "NA", paste0("treatment ", treatment))
  if (is.null(sheet) || !"ID" %in% names(sheet)) {
    return(group)
  }
  idx <- match(as.character(sample_ids), as.character(sheet$ID))
  label_col <- if ("Infection" %in% names(sheet)) "Infection" else NULL
  if (is.null(label_col)) {
    return(group)
  }
  lab <- trimws(as.character(sheet[[label_col]][idx]))
  use <- !is.na(idx) & !is.na(lab) & nzchar(lab) & !toupper(lab) %in% "NA"
  group[use] <- lab[use]
  unmatched <- sum(is.na(idx))
  if (unmatched > 0L) {
    cat("  Note:", unmatched, "sample ID(s) are not in the sample sheet. Those keep the treatment code as the group name.\n")
  }
  group
}

order_chromosomes <- function(x) {
  key <- gsub("^chr", "", as.character(x), ignore.case = TRUE)
  num <- suppressWarnings(as.numeric(gsub("[^0-9].*$", "", key)))
  x[order(is.na(num), num, key)]
}

read_optional_sample_sheet <- function(path, species = NULL) {
  if (is.null(path) || !nzchar(path)) {
    return(NULL)
  }
  if (!file.exists(path)) {
    stop("Sample sheet not found: ", path, call. = FALSE)
  }
  sheet <- if (grepl("\\.csv$", path, ignore.case = TRUE)) {
    read.csv(path, stringsAsFactors = FALSE, check.names = FALSE, colClasses = "character")
  } else {
    as.data.frame(readxl::read_xlsx(path, col_types = "text"))
  }
  if (!is.null(species) && nzchar(species) && "Species" %in% names(sheet)) {
    sheet <- sheet[!is.na(sheet$Species) & sheet$Species == species, , drop = FALSE]
  }
  sheet
}

write_qs2_overview <- function(pieces, sample_ids, treatment, sheet, output_dir, file_prefix) {
  if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
  groups <- overview_group_labels(sample_ids, treatment, sheet)
  sample_dt <- rbindlist(lapply(seq_along(pieces), function(i) {
    row <- data.table::copy(pieces[[i]]$sample)
    row[, sample := sample_ids[[i]]]
    row[, group := groups[[i]]]
    row[, treatment := suppressWarnings(as.integer(treatment[[i]]))]
    row
  }))
  data.table::setcolorder(sample_dt, c("sample", "group", "treatment", "n_sites", "median_coverage", "pct_sites_cov5", "pct_plus_strand", "mean_meth_pct", "sum_coverage", "sum_numCs"))
  chr_dt <- rbindlist(lapply(seq_along(pieces), function(i) {
    rows <- data.table::copy(pieces[[i]]$chr)
    rows[, sample := sample_ids[[i]]]
    rows[, group := groups[[i]]]
    rows
  }))
  data.table::setcolorder(chr_dt, c("sample", "group", "chr", "n_sites", "median_coverage", "mean_meth_pct", "sum_coverage", "sum_numCs"))
  hist_dt <- rbindlist(lapply(seq_along(pieces), function(i) {
    data.table(
      sample = sample_ids[[i]],
      group = groups[[i]],
      methylation_pct = 0:100,
      n_sites = pieces[[i]]$hist
    )
  }))
  sample_file <- file.path(output_dir, paste0(file_prefix, "_sample_summary.csv"))
  chr_file <- file.path(output_dir, paste0(file_prefix, "_chromosome_summary.csv"))
  hist_file <- file.path(output_dir, paste0(file_prefix, "_methylation_hist.csv"))
  note_file <- file.path(output_dir, paste0(file_prefix, "_overview.txt"))
  fwrite(sample_dt, sample_file)
  fwrite(chr_dt, chr_file)
  fwrite(hist_dt, hist_file)
  writeLines(c(
    "MethylSense overview of a saved methylation object",
    "",
    "These tables were summarised from the methylation object, one sample at a time.",
    "CpGs are not stacked across samples.",
    "Mean methylation is coverage-weighted: 100 * sum of methylated reads / sum of coverage.",
    "The histogram counts CpG sites in each integer methylation percent from 0 to 100.",
    "This is not the bedMethyl load QC. Column 11, swapped counts, and duplicate-row checks need the original bedMethyl files.",
    "",
    paste0("Sample table:     ", basename(sample_file)),
    paste0("Chromosome table: ", basename(chr_file)),
    paste0("Histogram table:  ", basename(hist_file))
  ), note_file)
  plot_dir <- file.path(output_dir, paste0(file_prefix, "_plots"))
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop(
      "Overview tables are written in ", output_dir,
      ". Install ggplot2 to draw the plots.",
      call. = FALSE
    )
  }
  dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
  write_qs2_overview_plots(sample_dt, chr_dt, hist_dt, plot_dir)
  cat("Sample table:      ", basename(sample_file), "\n")
  cat("Chromosome table:  ", basename(chr_file), "\n")
  cat("Histogram table:   ", basename(hist_file), "\n")
  cat("Overview note:     ", basename(note_file), "\n")
  cat("Plots:             ", plot_dir, "\n")
  invisible(list(sample = sample_dt, chr = chr_dt, hist = hist_dt, plot_dir = plot_dir))
}

write_qs2_overview_plots <- function(sample_dt, chr_dt, hist_dt, plot_dir) {
  sample_dt <- data.table::copy(sample_dt)
  sample_dt[, sample := factor(sample, levels = unique(as.character(sample)))]
  group_levels <- unique(as.character(sample_dt$group))
  group_rank <- function(name) {
    low <- tolower(name)
    if (grepl("control|healthy|ctrl", low)) 1L
    else if (grepl("suspect", low)) 2L
    else if (grepl("infect|case|asper", low)) 3L
    else 4L
  }
  group_levels <- group_levels[order(vapply(group_levels, group_rank, integer(1)), group_levels)]
  group_cols <- methylsense_group_colours(group_levels)
  methylsense_remember_groups(group_levels, group_cols)
  page_bg <- if (identical(methylsense_plot_style(), "paper")) "#FAFAF8" else "white"
  save_rain <- function(y, ylab, title, filename) {
    plot_df <- sample_dt[, c("sample", "group", y), with = FALSE]
    data.table::setnames(plot_df, y, "value")
    plot_df[, group := factor(as.character(group), levels = group_levels)]
    kw_p <- stats::kruskal.test(plot_df$value, plot_df$group)$p.value
    pair_mat <- stats::pairwise.wilcox.test(
      plot_df$value, plot_df$group, p.adjust.method = "BH", exact = FALSE
    )$p.value
    y_max <- max(plot_df$value, na.rm = TRUE)
    y_span <- max(diff(range(plot_df$value, na.rm = TRUE)), 1)
    gnames <- levels(plot_df$group)
    brackets <- data.frame(x = numeric(), xend = numeric(), y = numeric(), label = character())
    if (!is.null(pair_mat)) {
      level <- 0L
      for (i in seq_len(nrow(pair_mat))) {
        for (j in seq_len(ncol(pair_mat))) {
          q <- pair_mat[i, j]
          if (is.na(q) || q >= 0.05) next
          a <- match(colnames(pair_mat)[j], gnames)
          b <- match(rownames(pair_mat)[i], gnames)
          if (is.na(a) || is.na(b)) next
          yb <- y_max + (0.18 + 0.28 * level) * y_span
          brackets <- rbind(brackets, data.frame(
            x = a, xend = b, y = yb, label = sprintf("FDR = %.3f", q)
          ))
          level <- level + 1L
        }
      }
    }
    rain_subtitle <- sprintf("Kruskal–Wallis P = %.3g", kw_p)
    p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = group, y = value, fill = group)) +
      ggplot2::geom_violin(scale = "width", trim = TRUE, alpha = 0.55, colour = NA) +
      ggplot2::geom_jitter(ggplot2::aes(colour = group), width = 0.08, height = 0, size = 2.1, alpha = 0.9) +
      ggplot2::stat_summary(fun = mean, geom = "point", shape = 18, size = 3.4, colour = "#161618") +
      ggplot2::scale_fill_manual(values = group_cols, drop = FALSE) +
      ggplot2::scale_colour_manual(values = group_cols, drop = FALSE, guide = "none") +
      ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.08, 0.22))) +
      ggplot2::labs(
        title = title,
        subtitle = rain_subtitle,
        x = NULL, y = ylab, fill = "Group"
      ) +
      theme_methylsense()
    if (nrow(brackets) > 0) {
      p <- p +
        ggplot2::geom_segment(
          data = brackets,
          ggplot2::aes(x = x, xend = x, y = y - 0.05 * y_span, yend = y),
          inherit.aes = FALSE, linewidth = 0.4
        ) +
        ggplot2::geom_segment(
          data = brackets,
          ggplot2::aes(x = x, xend = xend, y = y, yend = y),
          inherit.aes = FALSE, linewidth = 0.4
        ) +
        ggplot2::geom_segment(
          data = brackets,
          ggplot2::aes(x = xend, xend = xend, y = y, yend = y - 0.05 * y_span),
          inherit.aes = FALSE, linewidth = 0.4
        ) +
        ggplot2::geom_text(
          data = brackets,
          ggplot2::aes(x = (x + xend) / 2, y = y, label = label),
          inherit.aes = FALSE, vjust = -0.4, size = 3
        )
    }
    ggplot2::ggsave(file.path(plot_dir, filename), p, width = 7.2, height = 5.8, dpi = 300, bg = page_bg)
  }
  save_rain("mean_meth_pct", "Methylation (%)", "Mean methylation per sample", "mean_methylation.png")
  save_rain("median_coverage", "Median coverage", "Median coverage per sample", "median_coverage.png")
  save_rain("n_sites", "CpG sites", "CpG sites kept per sample", "sites_loaded.png")
  p_hist <- ggplot2::ggplot(sample_dt, ggplot2::aes(x = median_coverage, y = mean_meth_pct)) +
    ggplot2::geom_bin2d(bins = 5) +
    ggplot2::scale_fill_gradient(low = "#DEE7F2", high = "#1F4E79", na.value = NA) +
    ggplot2::labs(
      title = "Coverage and methylation",
      x = "Median coverage", y = "Mean methylation (%)", fill = "Samples"
    ) +
    theme_methylsense()
  ggplot2::ggsave(file.path(plot_dir, "coverage_vs_methylation.png"), p_hist, width = 7.4, height = 5.6, dpi = 300, bg = page_bg)

  chr_group <- chr_dt[, .(
    n_sites = sum(n_sites),
    sum_coverage = sum(sum_coverage),
    sum_numCs = sum(sum_numCs),
    median_coverage = median(median_coverage)
  ), by = .(group, chr)]
  chr_group[, mean_meth_pct := ifelse(sum_coverage > 0, round(100 * sum_numCs / sum_coverage, 3), NA_real_)]
  chr_keep <- unique(chr_group$chr)
  chr_note <- "Every chromosome."
  if (length(chr_keep) > 40L) {
    totals <- chr_dt[, .(n = sum(n_sites)), by = chr][order(-n)]
    chr_keep <- totals$chr[seq_len(min(24L, nrow(totals)))]
    chr_note <- "24 chromosomes with the most CpGs. The table has every chromosome."
  }
  chr_keep <- order_chromosomes(chr_keep)
  chr_group <- chr_group[chr %in% chr_keep]
  chr_sample <- chr_dt[chr %in% chr_keep]
  chr_sample[, chr := factor(chr, levels = chr_keep)]
  chr_sample[, group := factor(as.character(group), levels = group_levels)]
  p_chr_meth <- ggplot2::ggplot(chr_sample, ggplot2::aes(x = chr, y = mean_meth_pct, fill = group)) +
    ggplot2::geom_violin(position = ggplot2::position_dodge(width = 0.8), scale = "width", trim = FALSE, alpha = 0.55, colour = NA) +
    ggplot2::geom_jitter(ggplot2::aes(colour = group), position = ggplot2::position_jitterdodge(dodge.width = 0.8, jitter.width = 0.12), size = 1.3, alpha = 0.75) +
    ggplot2::scale_fill_manual(values = group_cols, drop = FALSE) +
    ggplot2::scale_colour_manual(values = group_cols, drop = FALSE, guide = "none") +
    ggplot2::labs(
      title = "Methylation by chromosome",
      subtitle = chr_note,
      x = "Chromosome", y = "Methylation (%)", fill = "Group"
    ) +
    theme_methylsense()
  ggplot2::ggsave(file.path(plot_dir, "chromosome_methylation.png"), p_chr_meth, width = max(8, 0.7 * length(chr_keep) + 2), height = 5.8, dpi = 300, bg = page_bg)
  p_chr_cov <- ggplot2::ggplot(chr_sample, ggplot2::aes(x = chr, y = median_coverage, fill = group)) +
    ggplot2::geom_violin(position = ggplot2::position_dodge(width = 0.8), scale = "width", trim = FALSE, alpha = 0.55, colour = NA) +
    ggplot2::geom_jitter(ggplot2::aes(colour = group), position = ggplot2::position_jitterdodge(dodge.width = 0.8, jitter.width = 0.12), size = 1.3, alpha = 0.75) +
    ggplot2::scale_fill_manual(values = group_cols, drop = FALSE) +
    ggplot2::scale_colour_manual(values = group_cols, drop = FALSE, guide = "none") +
    ggplot2::labs(
      title = "Coverage by chromosome",
      subtitle = chr_note,
      x = "Chromosome", y = "Median coverage", fill = "Group"
    ) +
    theme_methylsense()
  ggplot2::ggsave(file.path(plot_dir, "chromosome_coverage.png"), p_chr_cov, width = max(8, 0.7 * length(chr_keep) + 2), height = 5.8, dpi = 300, bg = page_bg)

  hist_dt[, group := factor(as.character(group), levels = group_levels)]
  hist_mean <- hist_dt[, .(n_sites = mean(n_sites)), by = .(group, methylation_pct)]
  p_hist <- ggplot2::ggplot(hist_dt, ggplot2::aes(x = methylation_pct, y = n_sites, group = sample, colour = group)) +
    ggplot2::geom_line(linewidth = 0.3, alpha = 0.28) +
    ggplot2::geom_line(data = hist_mean, ggplot2::aes(group = group), linewidth = 1.0, alpha = 1) +
    ggplot2::scale_colour_manual(values = group_cols, drop = FALSE) +
    ggplot2::labs(title = "Methylation across CpG sites", x = "Methylation (%)", y = "CpG sites", colour = "Group") +
    theme_methylsense()
  ggplot2::ggsave(file.path(plot_dir, "methylation_histogram.png"), p_hist, width = 8, height = 5.6, dpi = 300, bg = page_bg)
  overview_dir <- dirname(plot_dir)
  if (methylsense_refresh_plots(overview_dir, only = "overview")) {
    cat("Python redraw:    ", plot_dir, "\n")
  }
  invisible(plot_dir)
}

run_plots_from_qs2_file <- function(path, output_dir, sample_sheet_path = NULL, species = NULL) {
  if (is.null(output_dir) || !nzchar(output_dir)) {
    stop("--plots_from_qs2_file needs --output_dir.", call. = FALSE)
  }
  if (!file.exists(path) && !dir.exists(path)) {
    stop("--plots_from_qs2_file path not found: ", path, call. = FALSE)
  }
  sheet <- read_optional_sample_sheet(sample_sheet_path, species)
  cat("\nMethylSense overview from a saved methylation object\n")
  cat("Loader ", SCRIPT_VERSION, " (", SCRIPT_DATE, ")\n", sep = "")
  cat("Input:  ", path, "\n")
  cat("Output: ", output_dir, "\n\n")
  if (is_methylsense_split_manifest(path)) {
    cat("Reading one sample at a time from the split folder.\n")
    man <- read_methylsense_manifest(path)
    n <- length(man$sample_id)
    pieces <- vector("list", n)
    for (i in seq_len(n)) {
      if (i %% 20L == 0L || i == n) cat("  Sample", i, "of", n, "\n")
      obj <- read_methylsense_sample(man, i)
      pieces[[i]] <- summarise_loaded_cpgs(getData(obj))
      rm(obj)
      if (i %% 5L == 0L) invisible(gc(verbose = FALSE))
    }
    ids <- as.character(man$sample_id)
    treatment <- man$treatment
    stem <- basename(normalizePath(if (dir.exists(path)) path else dirname(path), mustWork = TRUE))
  } else {
    cat("This is a combined methylation file. The whole object is unpacked first.\n")
    cat("When that does not fit in memory, convert it with --split_existing and pass the split folder to --plots_from_qs2_file.\n\n")
    meth <- read_methylsense_qs(path)
    if (methods::is(meth, "methylRaw")) {
      ids <- as.character(getSampleID(meth))
      treatment <- NA_integer_
      pieces <- list(summarise_loaded_cpgs(getData(meth)))
    } else if (methods::is(meth, "methylRawList")) {
      n <- length(meth)
      ids <- as.character(getSampleID(meth))
      treatment <- getTreatment(meth)
      pieces <- vector("list", n)
      for (i in seq_len(n)) {
        if (i %% 20L == 0L || i == n) cat("  Sample", i, "of", n, "\n")
        pieces[[i]] <- summarise_loaded_cpgs(getData(meth[[i]]))
      }
    } else {
      stop("--plots_from_qs2_file expected a methylRawList in ", path, call. = FALSE)
    }
    rm(meth)
    invisible(gc(verbose = FALSE))
    stem <- sub("\\.(qs2|qs)$", "", basename(path), ignore.case = TRUE)
  }
  write_qs2_overview(pieces, ids, treatment, sheet, output_dir, stem)
  cat("\nOverview complete.\n")
}

if (plots_from_saved) {
  run_plots_from_qs2_file(
    opt$plots_from_qs2_file,
    opt$output_dir,
    opt$sample_sheet,
    opt$species
  )
  quit(save = "no", status = 0)
}

# ================================================================================
# HELPERS: BEDMETHYL READING
# ================================================================================
# modkit bedMethyl columns (https://github.com/nanoporetech/modkit#description-of-bedmethyl-output):
#   1 chrom, 2 start (0-based), 3 end, 4 modification code, 5 score, 6 strand,
#   7-9 display fields, 10 Nvalid_cov, 11 fraction modified (Nmod / Nvalid_cov,
#   written as 0-100 by older modkit and 0-1 by newer modkit), 12 Nmod,
#   13 Ncanonical, 14 Nother_mod, 15 Ndelete, 16 Nfail, 17 Ndiff, 18 Nnocall.

bed_stream_cmd <- function(path) {
  src <- if (grepl("\\.gz$", path, ignore.case = TRUE)) {
    paste("gzip -dc", shQuote(path))
  } else {
    paste("cat", shQuote(path))
  }
  paste(src, "| tr ' ' '\\t'")
}

read_bedmethyl <- function(path) {
  probe <- fread(path, nrows = 1, header = FALSE, sep = "\t", showProgress = FALSE)
  space_separated <- FALSE
  # modkit before 0.2 separated columns 10 to 18 with spaces.
  if (ncol(probe) == 10L && is.character(probe[[10]]) && grepl(" ", probe[[10]][1])) {
    space_separated <- TRUE
    probe <- fread(cmd = paste(bed_stream_cmd(path), "| head -n 1"), header = FALSE, sep = "\t", showProgress = FALSE)
  }

  n_col <- ncol(probe)
  if (!n_col %in% c(13L, 18L)) {
    stop(sprintf("expected a modkit bedMethyl file with 13 or 18 columns, found %d", n_col))
  }
  if (!is.numeric(probe[[2]]) || !is.numeric(probe[[10]]) || !is.numeric(probe[[12]]) || !is.numeric(probe[[13]])) {
    stop("columns 2, 10, 12 and 13 are not numeric. The first row may be a header, which modkit does not write")
  }

  sel <- c(1, 2, 3, 4, 6, 10, 11, 12, 13, if (n_col == 18L) 14)
  nms <- c("chr", "start", "end", "code", "strand", "n_valid", "col11", "n_mod", "n_canonical", if (n_col == 18L) "n_other")

  bed <- if (space_separated) {
    fread(cmd = bed_stream_cmd(path), header = FALSE, sep = "\t", select = sel, col.names = nms, showProgress = FALSE)
  } else {
    fread(path, header = FALSE, sep = "\t", select = sel, col.names = nms, showProgress = FALSE)
  }
  if (n_col == 13L) bed[, n_other := NA_integer_]

  bed[, chr := as.character(chr)]
  bed[, code := as.character(code)]
  bed[, strand := as.character(strand)]
  for (col in c("start", "end", "n_valid", "n_mod", "n_canonical")) {
    if (anyNA(bed[[col]])) stop(sprintf("column %s has missing or non-numeric values", col))
  }

  list(bed = bed, n_col = n_col, space_separated = space_separated)
}

choose_mod_code <- function(codes, requested) {
  codes <- sort(unique(codes))
  if (!identical(requested, "auto")) {
    if (!requested %in% codes) {
      stop(sprintf("--mod_code %s is not in column 4. Codes in file: %s", requested, paste(codes, collapse = ", ")))
    }
    return(requested)
  }
  if (length(codes) == 1L) return(codes)
  if ("m" %in% codes) return("m")
  stop(sprintf(
    "column 4 holds several modification codes (%s). Set --mod_code, for example m for 5mC",
    paste(codes, collapse = ", ")
  ))
}

# Column 11 is modkit's own statement of the modified fraction. In modkit output it
# equals column 12 / column 10 exactly, which proves column 12 is the modified count.
# Simulated files may store a true level in column 11 instead. These are accepted
# with a warning when column 11 is still closer to the modified than to the
# unmodified fraction at nearly every site. A swapped file is closer at almost none.
DIRECTION_EXACT_MIN <- 0.99
DIRECTION_CLOSER_MIN <- 0.95

check_direction <- function(bed) {
  scale <- if (max(bed$col11, na.rm = TRUE) > 1 + 1e-9) 100 else 1
  informative <- bed[n_valid > 0 & n_mod != n_canonical]
  if (nrow(informative) == 0L) {
    return(list(scale = scale, agree_mod = NA_real_, agree_can = NA_real_, closer_mod = NA_real_, n_informative = 0L))
  }
  tol <- 0.0051 * scale
  dist_mod <- abs(informative$col11 - scale * informative$n_mod / informative$n_valid)
  dist_can <- abs(informative$col11 - scale * informative$n_canonical / informative$n_valid)
  list(
    scale = scale,
    agree_mod = mean(dist_mod <= tol),
    agree_can = mean(dist_can <= tol),
    closer_mod = mean(dist_mod < dist_can),
    n_informative = nrow(informative)
  )
}

direction_confirmed <- function(agree_mod, closer_mod) {
  is.na(agree_mod) || agree_mod >= DIRECTION_EXACT_MIN || closer_mod >= DIRECTION_CLOSER_MIN
}

methylkit_strand <- function(strand) {
  fifelse(strand == "-", "-", "+")
}

# A merged or concatenated bedMethyl file can list the same CpG more than once.
# An exact copy must not be counted twice. Two rows with different counts are
# separate pileups of the same site, so their counts are added.
collapse_bed_sites <- function(bed) {
  keys <- c("chr", "start", "strand")
  n_rows <- nrow(bed)
  bed <- unique(bed, by = c(keys, "n_mod", "n_canonical", "n_valid", "n_other"))
  rows_exact_duplicate <- n_rows - nrow(bed)
  sites_summed <- nrow(bed[, .N, by = keys][N > 1L])
  if (sites_summed > 0L) {
    bed <- bed[, .(
      end = as.integer(end[1L]),
      n_valid = sum(as.numeric(n_valid)),
      n_mod = sum(as.numeric(n_mod)),
      n_canonical = sum(as.numeric(n_canonical)),
      n_other = if (all(is.na(n_other))) NA_real_ else sum(as.numeric(n_other), na.rm = TRUE)
    ), by = keys]
    too_big <- bed$n_mod > .Machine$integer.max |
      bed$n_canonical > .Machine$integer.max |
      bed$n_valid > .Machine$integer.max
    if (any(too_big, na.rm = TRUE)) stop("collapsed read counts exceed the integer limit")
  }
  list(bed = bed, rows_exact_duplicate = rows_exact_duplicate, sites_summed = sites_summed)
}

# Legacy 8-column file: chrBase, chr, start, stop, strand, coverage, freqC, freqT.
# freqC is the methylated percent from column 12. Coverage is column 10.
# chrBase is chromosome.start. The first row for that key is kept.
write_nond_file <- function(bed, path, min_coverage) {
  use <- bed[n_valid >= min_coverage & n_valid > 0]
  out <- data.table(
    chrBase = paste(use$chr, use$start, sep = "."),
    chr = use$chr,
    start = as.integer(use$start),
    stop = as.integer(use$start) + 1L,
    strand = use$strand,
    coverage = as.integer(use$n_valid),
    freqC = round(pmin(100, use$n_mod / use$n_valid * 100), 3),
    freqT = round(pmin(100, use$n_canonical / use$n_valid * 100), 3)
  )
  out <- out[freqC >= 0 & freqC <= 100 & freqT >= 0 & freqT <= 100]
  n_before <- nrow(out)
  out <- out[!duplicated(chrBase)]
  fwrite(out, path, sep = "\t", col.names = TRUE, quote = FALSE)
  list(
    sites = nrow(out),
    zero_coverage_dropped = sum(bed$n_valid == 0),
    chrbase_dropped = n_before - nrow(out)
  )
}

# Same rule as the legacy nonD file: one row per chromosome and start.
# The first row in the file is kept. Later rows, including the other strand, are dropped.
keep_first_chr_start <- function(bed, min_coverage) {
  use <- bed[n_valid >= min_coverage & n_valid > 0]
  n_before <- nrow(use)
  use <- use[!duplicated(use, by = c("chr", "start"))]
  list(bed = use, rows_dropped = n_before - nrow(use))
}

# ================================================================================
# SETUP
# ================================================================================

if (!dir.exists(opt$output_dir)) {
  dir.create(opt$output_dir, recursive = TRUE)
}

today <- format(Sys.Date(), "%Y%m%d")

if (is.null(opt$assembly) || opt$assembly == "") {
  species_clean <- gsub(" ", "_", opt$species)
  species_clean <- gsub("[^A-Za-z0-9_]", "", species_clean)
  assembly_name <- paste0(species_clean, "_assembly")
} else {
  assembly_name <- opt$assembly
}

use_cores <- if (opt$no_parallel) 1L else max(1L, opt$cores)
run_parallel <- function(x, fun) {
  if (use_cores == 1L) lapply(x, fun) else mclapply(x, fun, mc.cores = use_cores, mc.preschedule = FALSE)
}

# ================================================================================
# HEADER DISPLAY
# ================================================================================

cat("\n")
cat("================================================================================\n")
cat("                                                                                \n")
cat("        M   M  EEEEE  TTTTT  H   H  Y   Y  L      SSSS  EEEEE  N   N  SSSS  EEEEE\n")
cat("        MM MM  E        T    H   H   Y Y   L      S     E      NN  N  S     E    \n")
cat("        M M M  EEEE     T    HHHHH    Y    L       SSS  EEEE   N N N   SSS  EEEE \n")
cat("        M   M  E        T    H   H    Y    L          S E      N  NN      S E    \n")
cat("        M   M  EEEEE    T    H   H    Y    LLLLL  SSSS  EEEEE  N   N  SSSS  EEEEE\n")
cat("                                                                                \n")
cat("================================================================================\n")
cat("                      Data preprocessing pipeline                              \n")
cat("================================================================================\n")
cat(paste0("MethylSense ", METHYLSENSE_VERSION, " (", METHYLSENSE_VERSION_DATE, ")\n"))
cat(paste0("MethylSense_load_data.R ", SCRIPT_VERSION, " (", SCRIPT_DATE, ")\n"))
cat(paste("Start Time:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n"))
cat(paste("Working Directory:", getwd(), "\n"))
cat(paste("R Version:", R.version.string, "\n"))
cat(paste("methylKit Version:", as.character(packageVersion("methylKit")), "\n"))
cat("\n")
cat("Please cite:\n")
cat("  Drag MH, Hvilsom C, Poulsen LL, Jensen HE, Tahas SA, Leineweber C,\n")
cat("  Cray C, Bertelsen MF, Bojesen AM.\n")
cat("  MethylSense: high accuracy machine learning-based diagnostics for\n")
cat("  Aspergillus fumigatus infection in chickens using host cell-free DNA\n")
cat("  methylation and Nanopore sequencing. J Clin Microbiol 0:e01054-25.\n")
cat("  https://doi.org/10.1128/jcm.01054-25\n")
cat("================================================================================\n\n")

cat("Configuration:\n")
cat("  Species:            ", opt$species, "\n")
cat("  Assembly:           ", assembly_name, "\n")
cat("  Sample Sheet:       ", basename(opt$sample_sheet), "\n")
cat("  BED Directory:      ", opt$bed_dir, "\n")
cat("  Output Directory:   ", opt$output_dir, "\n")
cat("  CPU Cores:          ", use_cores, "\n")
cat("  Min Coverage:       ", opt$min_coverage, " reads per CpG (Nmod + Ncanonical)\n")
cat("  Modification code:  ", opt$mod_code, "\n")
if (!is.null(opt$mapq_column) && !is.null(opt$min_mapq)) {
  cat("  MAPQ Filter:         keep", opt$mapq_column, ">=", opt$min_mapq, "\n")
} else {
  cat("  MAPQ Filter:         Disabled\n")
}
cat("  Missing files:      ", ifelse(opt$allow_missing, "Skipped and reported", "Stop the run"), "\n")
cat(
  "  Output format:      ",
  ifelse(
    isTRUE(opt$split_qs2),
    "Per-sample .qs2 folder + manifest.rds (--split_qs2)",
    "One combined .qs2 (default)"
  ),
  "\n"
)
cat(
  "  Overview plots:     ",
  ifelse(isTRUE(opt$produce_plots), "On (--produce_plots)", "Off"),
  "\n"
)
if (opt$force_convert) {
  cat("  Note: --force_convert is ignored. Version 6.1.0 reads bedMethyl files directly.\n")
}
cat("\n")

# ================================================================================
# STEP 1: LOAD AND VALIDATE SAMPLE SHEET
# ================================================================================

cat("================================================================================\n")
cat("Step 1: Loading sample sheet\n")
cat("================================================================================\n\n")

sheet_all <- tryCatch(
  {
    if (grepl("\\.csv$", opt$sample_sheet, ignore.case = TRUE)) {
      read.csv(opt$sample_sheet, stringsAsFactors = FALSE, check.names = FALSE, colClasses = "character")
    } else {
      as.data.frame(read_xlsx(opt$sample_sheet, col_types = "text"))
    }
  },
  error = function(e) {
    stop("Failed to read sample sheet: ", e$message, call. = FALSE)
  }
)

required_cols <- c("Species", "ID", "bedFileOrg", "treatMethylkit")
missing_cols <- setdiff(required_cols, colnames(sheet_all))
if (length(missing_cols) > 0) {
  stop("Sample sheet is missing column(s): ", paste(missing_cols, collapse = ", "), call. = FALSE)
}

sheet <- sheet_all[!is.na(sheet_all$Species) & sheet_all$Species == opt$species, , drop = FALSE]

if (nrow(sheet) == 0) {
  stop("No samples found for species: ", opt$species, "\n",
    "Available species: ", paste(unique(sheet_all$Species), collapse = ", "),
    call. = FALSE
  )
}

cat("Sample Sheet Summary:\n")
cat("  Total samples in sheet: ", nrow(sheet_all), "\n")
cat("  Samples for", opt$species, ":", nrow(sheet), "\n")
cat("  Input column:            bedFileOrg (modkit bedMethyl)\n")
if ("bedFile" %in% colnames(sheet)) {
  cat("  Note: the bedFile column is not read. The object is built from bedFileOrg.\n")
}
if (isTRUE(opt$write_nond)) {
  cat("  Legacy nonD files:   one 8-column file per sample in the output directory\n")
}
cat("\n")

n_samples_pre_mapq <- nrow(sheet)
sheet <- filter_samples_by_mapq(sheet, opt$mapq_column, opt$min_mapq)

sheet$ID <- as.character(sheet$ID)
dup_ids <- unique(sheet$ID[duplicated(sheet$ID)])
if (length(dup_ids) > 0) {
  stop("Duplicate sample IDs in sample sheet: ", paste(dup_ids, collapse = ", "), call. = FALSE)
}
treat_raw <- trimws(as.character(sheet$treatMethylkit))
treat_blank <- is.na(treat_raw) | treat_raw == "" | toupper(treat_raw) == "NA"
treat_num <- suppressWarnings(as.numeric(treat_raw))
treat_bad <- !treat_blank & (is.na(treat_num) | treat_num != round(treat_num))
if (any(treat_bad)) {
  stop("treatMethylkit must be a whole number, or NA for unknown samples. Check: ",
    paste(sheet$ID[treat_bad], collapse = ", "),
    call. = FALSE
  )
}
treat_num[treat_blank] <- NA
sheet$treatMethylkit <- as.integer(treat_num)
if (any(treat_blank)) {
  cat("  Note:", sum(treat_blank), "sample(s) have no treatMethylkit value and are stored with NA treatment\n\n")
}

bed_paths <- file.path(opt$bed_dir, sheet$bedFileOrg)
file_found <- file.exists(bed_paths)
missing_samples <- sheet$ID[!file_found]

cat("File Status:\n")
cat("  Found:   ", sum(file_found), "bedMethyl files\n")
cat("  Missing: ", sum(!file_found), "bedMethyl files\n")
if (any(!file_found)) {
  for (k in head(which(!file_found), 10)) cat("    -", sheet$ID[k], ":", bed_paths[k], "\n")
  if (sum(!file_found) > 10) cat("    - ... and", sum(!file_found) - 10, "more\n")
  if (!opt$allow_missing) {
    stop("Missing bedMethyl file(s). Fix the sample sheet or rerun with --allow_missing.", call. = FALSE)
  }
}
cat("\n")

sheet <- sheet[file_found, , drop = FALSE]
bed_paths <- bed_paths[file_found]
if (nrow(sheet) == 0) stop("No bedMethyl files found.", call. = FALSE)

# ================================================================================
# STEP 2: READ BEDMETHYL FILES INTO METHYLRAW OBJECTS
# ================================================================================

cat("================================================================================\n")
cat("Step 2: Reading bedMethyl files into methylKit objects\n")
cat("================================================================================\n\n")
cat("Methylated reads = column 12 (Nmod), unmethylated reads = column 13 (Ncanonical)\n")
cat("Reading", nrow(sheet), "files...\n\n")

build_sample <- function(i) {
  path <- bed_paths[i]
  sample_id <- sheet$ID[i]
  tryCatch(
    {
      rd <- read_bedmethyl(path)
      bed <- rd$bed
      rows_in_file <- nrow(bed)

      code_used <- choose_mod_code(bed$code, opt$mod_code)
      rows_other_code <- sum(bed$code != code_used)
      bed <- bed[code == code_used]

      dirn <- check_direction(bed)
      if (!direction_confirmed(dirn$agree_mod, dirn$closer_mod)) {
        stop(sprintf(
          paste(
            "column 11 does not match Nmod / Nvalid_cov (exact on %.2f%% of informative sites,",
            "closer to Nmod than to Ncanonical on %.2f%%). Column 12 may not be the modified count,",
            "so the methylation direction cannot be confirmed"
          ),
          100 * dirn$agree_mod, 100 * dirn$closer_mod
        ))
      }

      if (rd$n_col == 18L) {
        count_identity <- mean(bed$n_mod + bed$n_canonical + bed$n_other == bed$n_valid)
        n_other_total <- sum(as.numeric(bed$n_other))
      } else {
        count_identity <- mean(bed$n_mod + bed$n_canonical <= bed$n_valid)
        n_other_total <- NA_real_
      }
      if (count_identity < 0.999) {
        stop(sprintf("Nmod + Ncanonical + Nother_mod equals Nvalid_cov on only %.2f%% of rows", 100 * count_identity))
      }

      rows_unstranded <- sum(!bed$strand %in% c("+", "-"))
      bed[, strand := methylkit_strand(strand)]

      nond_sites <- NA_integer_
      nond_chrbase_dropped <- NA_integer_
      nond_zero_dropped <- NA_integer_
      if (isTRUE(opt$write_nond)) {
        nond_path <- file.path(opt$output_dir, paste0(basename(path), "_CpG_nonD.txt"))
        nond <- write_nond_file(bed, nond_path, opt$min_coverage)
        nond_sites <- nond$sites
        nond_chrbase_dropped <- nond$chrbase_dropped
        nond_zero_dropped <- nond$zero_coverage_dropped
      }

      if (isTRUE(opt$keep_first)) {
        kept <- keep_first_chr_start(bed, opt$min_coverage)
        bed <- kept$bed
        first_row_dropped <- kept$rows_dropped
        bed[, coverage := n_mod + n_canonical]
        rows_zero_coverage <- nond_zero_dropped
        if (is.na(rows_zero_coverage)) rows_zero_coverage <- sum(bed$coverage == 0)
        rows_below_min <- 0L
        collapsed <- list(rows_exact_duplicate = 0L, sites_summed = 0L)
      } else {
        first_row_dropped <- 0L
        collapsed <- collapse_bed_sites(bed)
        bed <- collapsed$bed
        bed[, coverage := n_mod + n_canonical]
        rows_zero_coverage <- sum(bed$coverage == 0)
        rows_below_min <- sum(bed$coverage > 0 & bed$coverage < opt$min_coverage)
        bed <- bed[coverage >= opt$min_coverage]
      }
      if (nrow(bed) == 0L) stop("no sites left after the coverage filter")

      # bedMethyl start is 0-based and end is exclusive. methylRaw and the
      # BED windows are 1-based and closed, so a single modified base is
      # stored with start and end equal to the 1-based position.
      start_1based <- as.integer(bed$start) + 1L
      end_1based <- if ("end" %in% names(bed)) as.integer(bed[["end"]]) else integer(0)
      if (length(end_1based) != length(start_1based)) {
        end_1based <- rep(NA_integer_, length(start_1based))
      }
      bad_end <- is.na(end_1based) | end_1based < start_1based
      end_1based[bad_end] <- start_1based[bad_end]
      df <- data.frame(
        chr = bed$chr,
        start = start_1based,
        end = end_1based,
        strand = bed$strand,
        coverage = as.integer(bed$coverage),
        numCs = as.integer(bed$n_mod),
        numTs = as.integer(bed$n_canonical),
        stringsAsFactors = FALSE
      )
      df <- df[order(df$chr, df$start, df$end, df$strand), ]
      row.names(df) <- NULL

      obj <- new("methylRaw", df,
        sample.id = sample_id,
        assembly = assembly_name,
        context = "CpG",
        resolution = "base"
      )

      qc <- data.table(
        sample = sample_id,
        bed_file = basename(path),
        n_columns = rd$n_col,
        space_separated = rd$space_separated,
        rows_in_file = rows_in_file,
        mod_code = code_used,
        rows_other_code = rows_other_code,
        col11_scale = ifelse(dirn$scale == 100, "percent", "fraction"),
        informative_sites = dirn$n_informative,
        col11_agrees_with_Nmod = round(dirn$agree_mod, 6),
        col11_agrees_with_Ncanonical = round(dirn$agree_can, 6),
        col11_closer_to_Nmod = round(dirn$closer_mod, 6),
        count_identity = round(count_identity, 6),
        n_other_mod_total = n_other_total,
        rows_unstranded = rows_unstranded,
        rows_zero_coverage = rows_zero_coverage,
        rows_below_min_coverage = rows_below_min,
        rows_exact_duplicate = collapsed$rows_exact_duplicate,
        sites_summed = collapsed$sites_summed,
        first_row_dropped = first_row_dropped,
        nond_sites = nond_sites,
        nond_chrbase_dropped = nond_chrbase_dropped,
        nond_zero_dropped = nond_zero_dropped,
        sites_loaded = nrow(df),
        median_coverage = median(df$coverage),
        pct_sites_cov5 = round(100 * mean(df$coverage >= 5), 3),
        pct_plus_strand = round(100 * mean(df$strand == "+"), 3),
        mean_meth_pct = {
          cov_sum <- sum(as.numeric(df$coverage))
          if (cov_sum > 0) round(100 * sum(as.numeric(df$numCs)) / cov_sum, 3) else NA_real_
        }
      )
      list(status = "OK", obj = obj, qc = qc, overview = if (isTRUE(opt$produce_plots)) summarise_loaded_cpgs(df) else NULL)
    },
    error = function(e) list(status = "ERROR", sample = sample_id, file = path, msg = conditionMessage(e))
  )
}

built <- run_parallel(seq_len(nrow(sheet)), build_sample)

failed <- vapply(built, function(x) !is.list(x) || !identical(x$status, "OK"), logical(1))
if (any(failed)) {
  cat("Failed to read", sum(failed), "file(s):\n")
  for (k in which(failed)) {
    x <- built[[k]]
    msg <- if (is.list(x)) x$msg else as.character(x)
    cat("  ", sheet$ID[k], ":", msg, "\n")
  }
  stop("bedMethyl reading failed. No object was written.", call. = FALSE)
}

build_qc <- rbindlist(lapply(built, `[[`, "qc"))
overview_pieces <- if (isTRUE(opt$produce_plots)) lapply(built, `[[`, "overview") else NULL
objs <- lapply(built, `[[`, "obj")
rm(built)
invisible(gc())

meth_obj <- new("methylRawList", objs, treatment = as.integer(sheet$treatMethylkit))
rm(objs)
invisible(gc())

for (k in seq_len(nrow(build_qc))) {
  cat(sprintf(
    "  %-24s %12s CpG sites   code %s   mean methylation %6.2f%%\n",
    build_qc$sample[k], format(build_qc$sites_loaded[k], big.mark = ","),
    build_qc$mod_code[k], build_qc$mean_meth_pct[k]
  ))
  if (build_qc$rows_exact_duplicate[k] > 0 || build_qc$sites_summed[k] > 0) {
    cat(sprintf(
      "    repeated rows collapsed: %s identical extra %s dropped, %s %s summed\n",
      format(build_qc$rows_exact_duplicate[k], big.mark = ","),
      ifelse(build_qc$rows_exact_duplicate[k] == 1, "row", "rows"),
      format(build_qc$sites_summed[k], big.mark = ","),
      ifelse(build_qc$sites_summed[k] == 1, "site", "sites")
    ))
  }
}
cat("\nObject created successfully!\n\n")

# ================================================================================
# STEP 3: SUMMARY STATISTICS
# ================================================================================

cat("================================================================================\n")
cat("Step 3: Summary statistics\n")
cat("================================================================================\n\n")

actual_treatment <- getTreatment(meth_obj)
sample_sizes <- sapply(meth_obj, nrow)
treatment_table <- table(actual_treatment, useNA = "ifany")
treatment_text <- paste(ifelse(is.na(names(treatment_table)), "NA", names(treatment_table)), "=",
  as.integer(treatment_table),
  collapse = ", "
)

cat("Dataset Overview:\n")
cat("  Total samples:     ", length(meth_obj), "\n")
cat("  Treatment groups:  ", treatment_text, "\n\n")

cat("CpG Sites per Sample:\n")
cat("  Minimum:           ", format(min(sample_sizes), big.mark = ","), "\n")
cat("  Maximum:           ", format(max(sample_sizes), big.mark = ","), "\n")
cat("  Mean:              ", format(round(mean(sample_sizes)), big.mark = ","), "\n")
cat("  Median:            ", format(round(median(sample_sizes)), big.mark = ","), "\n\n")

# ================================================================================
# STEP 4: SAVE OUTPUTS
# ================================================================================

cat("================================================================================\n")
cat("Step 4: Saving processed data\n")
cat("================================================================================\n\n")

file_prefix <- paste0(today, "_", gsub(" ", "_", opt$species))
expected_ids <- sheet$ID
expected_treatment <- as.integer(sheet$treatMethylkit)
split_mode <- isTRUE(opt$split_qs2)
overview_written <- FALSE
if (isTRUE(opt$produce_plots)) {
  cat("Writing overview tables and plots from the loaded samples...\n")
  write_qs2_overview(
    pieces = overview_pieces,
    sample_ids = as.character(sheet$ID),
    treatment = sheet$treatMethylkit,
    sheet = sheet,
    output_dir = opt$output_dir,
    file_prefix = file_prefix
  )
  overview_written <- TRUE
  cat("\n")
}

if (split_mode) {
  outfile <- file.path(
    opt$output_dir,
    paste0(file_prefix, "_n", length(meth_obj), "_methylRaw_split")
  )
  cat("Writing per-sample .qs2 files (stream-friendly for low-RAM analysis)...\n")
  outfile <- write_methylsense_split_dataset(
    meth_obj,
    outfile,
    assembly = assembly_name
  )
  cat("Split dataset folder: ", outfile, "\n")
  cat("  Pass this folder (or its manifest.rds) to --qs_file for low-RAM analysis.\n\n")
} else {
  outfile <- file.path(opt$output_dir, paste0(file_prefix, "_n", length(meth_obj), "_methylRaw.qs2"))
  qs2::qs_save(meth_obj, outfile)
  cat("methylRaw object: ", basename(outfile), "\n\n")
}

rm(meth_obj)
invisible(gc())

# ================================================================================
# STEP 5: QC OF THE SAVED OBJECT AGAINST THE RAW BEDMETHYL FILES
# ================================================================================

cat("================================================================================\n")
cat("Step 5: QC of the saved object against the raw bedMethyl files\n")
cat("================================================================================\n\n")

split_manifest <- NULL
if (split_mode) {
  split_manifest <- read_methylsense_manifest(outfile)
  object_checks <- c(
    is_split_manifest = identical(as.character(split_manifest$format), "methylsense_split_qs2"),
    sample_count = length(split_manifest$sample_id) == length(expected_ids),
    sample_ids_in_order = identical(as.character(split_manifest$sample_id), expected_ids),
    treatment_in_order = identical(as.integer(split_manifest$treatment), expected_treatment)
  )
} else {
  reloaded <- read_methylsense_qs(outfile)
  object_checks <- c(
    is_methylRawList = methods::is(reloaded, "methylRawList"),
    sample_count = length(reloaded) == length(expected_ids),
    sample_ids_in_order = identical(as.character(getSampleID(reloaded)), expected_ids),
    treatment_in_order = identical(as.integer(getTreatment(reloaded)), expected_treatment)
  )
}

verify_sample <- function(k) {
  tryCatch(
    {
      if (split_mode) {
        sample_obj <- read_methylsense_sample(split_manifest, k)
        got <- as.data.table(getData(sample_obj))
        sample_id_ok <- identical(
          as.character(tryCatch(sample_obj@sample.id, error = function(e) split_manifest$sample_id[[k]])),
          build_qc$sample[k]
        ) || identical(as.character(split_manifest$sample_id[[k]]), build_qc$sample[k])
        rm(sample_obj)
      } else {
        got <- as.data.table(getData(reloaded[[k]]))
        sample_id_ok <- identical(getSampleID(reloaded[[k]]), build_qc$sample[k])
      }
      got[, chr := as.character(chr)]
      want_code <- build_qc$mod_code[k]

      raw <- read_bedmethyl(bed_paths[k])$bed
      raw <- raw[code == want_code]
      raw[, strand := methylkit_strand(strand)]
      if (isTRUE(opt$keep_first)) {
        raw <- keep_first_chr_start(raw, opt$min_coverage)$bed
      } else {
        raw <- collapse_bed_sites(raw)$bed
        raw <- raw[(n_mod + n_canonical) >= opt$min_coverage]
      }
      raw <- raw[, .(chr, start, strand, n_mod, n_canonical)]
      raw[, start := as.integer(start) + 1L]

      m <- merge(got, raw, by = c("chr", "start", "strand"), all = TRUE)
      in_both <- m[!is.na(numCs) & !is.na(n_mod)]
      informative <- in_both[n_mod != n_canonical]

      data.table(
        sample = build_qc$sample[k],
        qc_sample_id_matches = isTRUE(sample_id_ok),
        qc_sites_in_object = nrow(got),
        qc_sites_expected_from_bed = nrow(raw),
        qc_sites_only_in_object = sum(is.na(m$n_mod)),
        qc_sites_only_in_bed = sum(is.na(m$numCs)),
        qc_cpg_is_1based = mean(got$start == got$end),
        qc_coverage_is_numCs_plus_numTs = mean(got$coverage == got$numCs + got$numTs),
        qc_numCs_equals_Nmod = mean(in_both$numCs == in_both$n_mod),
        qc_numTs_equals_Ncanonical = mean(in_both$numTs == in_both$n_canonical),
        qc_informative_sites = nrow(informative),
        qc_informative_swapped = sum(informative$numCs == informative$n_canonical & informative$numTs == informative$n_mod),
        qc_mean_meth_bed_pct = {
          den <- sum(as.numeric(raw$n_mod + raw$n_canonical))
          if (den > 0) round(100 * sum(as.numeric(raw$n_mod)) / den, 3) else NA_real_
        },
        qc_mean_meth_object_pct = {
          den <- sum(as.numeric(got$coverage))
          if (den > 0) round(100 * sum(as.numeric(got$numCs)) / den, 3) else NA_real_
        },
        qc_error = NA_character_
      )
    },
    error = function(e) data.table(sample = build_qc$sample[k], qc_error = conditionMessage(e))
  )
}

verify_qc <- rbindlist(run_parallel(seq_len(nrow(build_qc)), verify_sample), fill = TRUE)
qc <- merge(build_qc, verify_qc, by = "sample", sort = FALSE)
qc <- qc[match(build_qc$sample, qc$sample)]

fail_reason <- function(r) {
  why <- character(0)
  if (!is.na(r$qc_error)) return(paste("QC error:", r$qc_error))
  if (!isTRUE(r$qc_sample_id_matches)) why <- c(why, "sample ID differs in saved object")
  if (!direction_confirmed(r$col11_agrees_with_Nmod, r$col11_closer_to_Nmod)) why <- c(why, "column 11 does not confirm column 12 as modified")
  if (r$count_identity < 0.999) why <- c(why, "count columns do not add up to Nvalid_cov")
  if (r$qc_sites_only_in_object > 0) why <- c(why, "sites in object that are not in the bedMethyl file")
  if (r$qc_sites_only_in_bed > 0) why <- c(why, "bedMethyl sites missing from object")
  if (r$qc_sites_in_object != r$sites_loaded) why <- c(why, "site count changed after saving")
  if (r$qc_cpg_is_1based < 1) why <- c(why, "CpG is not stored on its 1-based position")
  if (r$qc_coverage_is_numCs_plus_numTs < 1) why <- c(why, "coverage is not numCs + numTs")
  if (r$qc_numCs_equals_Nmod < 1) why <- c(why, "numCs differs from Nmod")
  if (r$qc_numTs_equals_Ncanonical < 1) why <- c(why, "numTs differs from Ncanonical")
  if (r$qc_informative_swapped > 0) why <- c(why, "methylated and unmethylated counts swapped")
  paste(why, collapse = "; ")
}

warn_reason <- function(r, cohort_median, cohort_mad) {
  why <- character(0)
  if (!r$mod_code %in% c("C", "m")) why <- c(why, sprintf("code %s is not 5mC (m) or combined C", r$mod_code))
  if (r$rows_other_code > 0) why <- c(why, sprintf("%s rows with other codes skipped", format(r$rows_other_code, big.mark = ",")))
  if (!is.na(r$n_other_mod_total) && r$n_other_mod_total > 0) why <- c(why, "Nother_mod > 0, so other modifications were left out of coverage")
  if (r$rows_unstranded > 0) why <- c(why, "unstranded rows were stored as + strand")
  if (r$rows_exact_duplicate > 0) {
    why <- c(why, sprintf(
      "%s identical extra %s dropped",
      format(r$rows_exact_duplicate, big.mark = ","),
      ifelse(r$rows_exact_duplicate == 1, "row was", "rows were")
    ))
  }
  if (r$sites_summed > 0) {
    why <- c(why, sprintf(
      "%s %s different counts and those counts were added",
      format(r$sites_summed, big.mark = ","),
      ifelse(r$sites_summed == 1, "site had", "sites had")
    ))
  }
  if (!is.na(r$first_row_dropped) && r$first_row_dropped > 0) {
    why <- c(why, sprintf(
      "%s later rows with the same chromosome and start were dropped. The first count was kept",
      format(r$first_row_dropped, big.mark = ",")
    ))
  }
  if (!is.na(r$nond_chrbase_dropped) && r$nond_chrbase_dropped > 0) {
    why <- c(why, sprintf(
      "%s later nonD rows with the same chromosome and start were dropped. The first row was kept",
      format(r$nond_chrbase_dropped, big.mark = ",")
    ))
  }
  if (is.na(r$col11_agrees_with_Nmod)) why <- c(why, "no informative sites to confirm direction")
  if (!is.na(r$col11_agrees_with_Nmod) && r$col11_agrees_with_Nmod < DIRECTION_EXACT_MIN) {
    why <- c(why, sprintf(
      "column 11 is not exactly Nmod / Nvalid_cov (exact on %.1f%% of sites) but is closer to Nmod on %.2f%%, as in simulated files",
      100 * r$col11_agrees_with_Nmod, 100 * r$col11_closer_to_Nmod
    ))
  }
  if (!is.na(cohort_mad) && cohort_mad > 0 && !is.na(r$mean_meth_pct) &&
    abs(r$mean_meth_pct - cohort_median) > 4 * cohort_mad) {
    why <- c(why, sprintf("mean methylation %.2f%% is far from the cohort median %.2f%%", r$mean_meth_pct, cohort_median))
  }
  paste(why, collapse = "; ")
}

cohort_median <- median(qc$mean_meth_pct)
cohort_mad <- if (nrow(qc) >= 5) mad(qc$mean_meth_pct) else NA_real_
qc[, qc_fail_reason := vapply(seq_len(.N), function(k) fail_reason(qc[k]), character(1))]
qc[, qc_warning := vapply(seq_len(.N), function(k) warn_reason(qc[k], cohort_median, cohort_mad), character(1))]
qc[, qc_status := fifelse(nzchar(qc_fail_reason), "FAIL", fifelse(nzchar(qc_warning), "WARN", "PASS"))]

all_pass <- all(object_checks) && !any(qc$qc_status == "FAIL")
qc_csv <- file.path(opt$output_dir, paste0(file_prefix, "_load_QC.csv"))
qc_txt <- file.path(opt$output_dir, paste0(file_prefix, "_load_QC_report.txt"))
fwrite(qc, qc_csv)

final_outfile <- outfile
if (!all_pass) {
  if (split_mode) {
    final_outfile <- paste0(outfile, "_QC_FAILED")
  } else {
    final_outfile <- sub("\\.qs2$", "_QC_FAILED.qs2", outfile)
  }
  invisible(file.rename(outfile, final_outfile))
}

report <- c(
  "================================================================================",
  "MethylSense load QC report",
  "================================================================================",
  paste0("Generated:        ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  paste0("MethylSense:       ", METHYLSENSE_VERSION),
  paste0("Loader version:   ", SCRIPT_VERSION),
  paste0("Object:           ", basename(final_outfile)),
  paste0("Overall result:   ", ifelse(all_pass, "PASS", "FAIL")),
  "",
  "What is checked:",
  "  Column 11 of every bedMethyl file is modkit's own modified fraction. It must",
  "  equal column 12 / column 10, which confirms column 12 as the methylated count.",
  "  Files where column 11 is only closer to column 12 than to column 13 (simulated",
  "  data) pass with a warning.",
  "  Repeated rows for the same chromosome, start and strand are collapsed first.",
  "  Identical copies are kept once, and rows with different counts are added.",
  if (split_mode) {
    "  Each per-sample .qs2 in the split folder is read back from disk."
  } else {
    "  The saved .qs2 is read back from disk."
  },
  "  Every site is matched to that collapsed file by chromosome, start and strand.",
  "  numCs must equal the collapsed column 12 and numTs must equal the collapsed",
  "  column 13 at every site.",
  "",
  "Object checks:",
  paste0("  ", names(object_checks), ": ", ifelse(object_checks, "OK", "FAILED")),
  "",
  "Samples:",
  sprintf(
    "  %-24s %-4s %12s sites  meth %6.2f%%  col11 = Nmod on %7.3f%%  swapped %d",
    qc$sample, qc$qc_status, format(qc$sites_loaded, big.mark = ","),
    qc$mean_meth_pct, 100 * qc$col11_agrees_with_Nmod, as.integer(qc$qc_informative_swapped)
  ),
  ""
)
if (any(qc$qc_status == "FAIL")) {
  report <- c(report, "Failures:", paste0("  ", qc$sample[qc$qc_status == "FAIL"], ": ", qc$qc_fail_reason[qc$qc_status == "FAIL"]), "")
}
if (any(nzchar(qc$qc_warning))) {
  report <- c(report, "Warnings:", paste0("  ", qc$sample[nzchar(qc$qc_warning)], ": ", qc$qc_warning[nzchar(qc$qc_warning)]), "")
}
if (length(missing_samples) > 0) {
  report <- c(report, "Samples skipped because the bedMethyl file was missing:", paste0("  ", missing_samples), "")
}
report <- c(report, "================================================================================")
writeLines(report, qc_txt)

cat(paste(report[-(1:3)], collapse = "\n"), "\n\n")
cat("QC table:          ", basename(qc_csv), "\n")
cat("QC report:         ", basename(qc_txt), "\n\n")

if (!all_pass) {
  stop("Load QC failed. The object was renamed to ", basename(final_outfile),
    ". See ", basename(qc_txt), ".",
    call. = FALSE
  )
}

summary_file <- file.path(opt$output_dir, paste0(file_prefix, "_preprocessing_summary.txt"))
writeLines(c(
  "================================================================================",
  "MethylSense data preprocessing summary",
  "================================================================================",
  paste0("Generated:              ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  paste0("MethylSense:            ", METHYLSENSE_VERSION),
  paste0("Loader script:          ", SCRIPT_VERSION),
  paste0("Species:                ", opt$species),
  paste0("Assembly:               ", assembly_name),
  paste0("Total samples:          ", length(expected_ids)),
  paste0("Treatment groups:       ", treatment_text),
  paste0("Min CpG sites:          ", format(min(sample_sizes), big.mark = ",")),
  paste0("Max CpG sites:          ", format(max(sample_sizes), big.mark = ",")),
  paste0("Mean CpG sites:         ", format(round(mean(sample_sizes)), big.mark = ",")),
  paste0("Median CpG sites:       ", format(round(median(sample_sizes)), big.mark = ",")),
  paste0("Min coverage filter:    ", opt$min_coverage),
  paste0("Modification code:      ", paste(unique(qc$mod_code), collapse = ", ")),
  paste0(
    "MAPQ filter:            ",
    if (!is.null(opt$mapq_column) && !is.null(opt$min_mapq)) {
      paste0(
        opt$mapq_column, " >= ", opt$min_mapq,
        " (", n_samples_pre_mapq, " -> ", length(expected_ids), " samples)"
      )
    } else {
      "none"
    }
  ),
  paste0("Load QC:                ", ifelse(any(qc$qc_status == "WARN"), "PASS with warnings", "PASS")),
  paste0("Overview plots:         ", ifelse(overview_written, "written", "not requested")),
  paste0("Output file:            ", basename(final_outfile)),
  paste0("QC report:              ", basename(qc_txt)),
  "================================================================================",
  "",
  "Ready for downstream analysis:",
  "  - DMR identification with methylKit",
  "  - Machine learning classification",
  "  - Epigenetic biomarker discovery",
  "================================================================================"
), summary_file)
cat("Summary report:    ", basename(summary_file), "\n\n")

# ================================================================================
# COMPLETION
# ================================================================================

cat("================================================================================\n")
cat("Preprocessing complete\n")
cat("================================================================================\n\n")
cat("Status:            SUCCESS\n")
cat("Output directory:  ", opt$output_dir, "\n")
cat("Next step:         Run MethylSense analysis pipeline\n")
cat("\n")
cat("================================================================================\n\n")
