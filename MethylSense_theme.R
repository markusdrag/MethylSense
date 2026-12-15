# ============================================================================
# MethylSense shared theme and colour configuration
# ============================================================================
# Provides one visual identity for the ggplot figures and the Python figures.
# --plot_style chooses the frame. The default is nature.
# --palette chooses group colours. Hypermethylation stays red and
# hypomethylation stays blue on every palette.
#
# Usage: source this file at the top of any MethylSense script:
#   source(file.path(script_dir, "MethylSense_theme.R"))
#
# Version: 6.0.5
# Date: 2026-12-15
# ============================================================================

# Family used by a few text geoms. The layouts use the system sans font.
.methylsense_base_font <- "sans"

if (is.null(getOption("methylsense.plot_style"))) {
  options(methylsense.plot_style = "nature")
}
if (is.null(getOption("methylsense.palette"))) {
  options(methylsense.palette = "methylsense")
}

METHYLSENSE_PLOT_STYLES <- c("paper", "nature", "clean", "prism", "bmj", "minimal")

# ============================================================================
# METHYLSENSE COLOUR PALETTE
# ============================================================================
# These hex values are the palette. MethylSense_plots.py uses the same ones.
# Hypermethylation is red. Hypomethylation is blue. A methylation percentage
# runs from hypo blue at 0% through white at 50% to hyper red at 100%.
# A positive difference (positive class minus reference class) is hyper red.
# A negative difference is hypo blue.

METHYLSENSE_COLOURS <- list(
  Control = "#2A7B4C",
  Suspected = "#1B7F8E",
  Infected = "#6D288C",
  Case = "#6D288C",

  Extended = c("#2A7B4C", "#1B7F8E", "#6D288C", "#B4532A", "#3D5A80", "#8C4A6F"),
  Extended_light = c("#D7EFE0", "#D3ECEF", "#E7D5F0", "#F6E3D4", "#D9E3F0", "#F0DCE6"),

  Hyper = "#C84B31",
  Hypo = "#2E6F9E",
  Neutral = "#B7B7B2",
  White = "#FFFFFF",

  Control_light = "#D7EFE0",
  Suspected_light = "#D3ECEF",
  Infected_light = "#E7D5F0",
  Hyper_light = "#F9E5DF",
  Hypo_light = "#DFECF6"
)

# Backwards-compatible alias
METHYLSENSE_COLORS <- METHYLSENSE_COLOURS

# Group palettes. methylsense matches Control, Suspected and Infected by name.
# Every other palette follows the order of the group names.
# The fish palettes are the first eight colours from fishualize 0.2.3.
# A fishualize species name that is not in this list is read from that package.
METHYLSENSE_PALETTES <- list(
  journal = c("#4C78A8", "#9C6A9E", "#59A5A5", "#D4A72C", "#7A8A99", "#8E6C8A", "#6B8E85", "#B07AA1"),
  "okabe-ito" = c("#0072B2", "#CC79A7", "#009E73", "#E69F00", "#56B4E9", "#D55E00", "#F0E442", "#000000"),
  nord = c("#5E81AC", "#B48EAD", "#8FBCBB", "#D08770", "#81A1C1", "#A3BE8C", "#EBCB8B", "#88C0D0"),
  viridis = c("#440154", "#46337E", "#365C8D", "#277F8E", "#1FA187", "#4AC16D", "#9FDA3A", "#FDE725"),
  scarus_quoyi = c("#D53288", "#FA4D60", "#CA8E3D", "#66AE36", "#00AD6C", "#0093B4", "#246CD4", "#3F459B"),
  balistoides_conspicillum = c("#CE9E01", "#FFE917", "#E4E400", "#A9BC17", "#87A75E", "#69A4A9", "#297CA8", "#06101B"),
  acanthurus_leucosternon = c("#071140", "#161D86", "#063DBE", "#0066E6", "#4392FF", "#8CBEFF", "#D0E3D7", "#FBFB53"),
  centropyge_loricula = c("#8F1D1E", "#BF002A", "#F75524", "#FFB710", "#DEB864", "#6A679E", "#002386", "#000000"),
  rhinecanthus_aculeatus = c("#FFBF0F", "#FFD800", "#F1E25B", "#B5D9AA", "#6ABCE1", "#1E8FEB", "#005CBD", "#223052"),
  pomacanthus_imperator = c("#04093A", "#2B1D78", "#002BC8", "#0044FF", "#A386E0", "#F3E664", "#F5FF00", "#B8980F"),
  hypsypops_rubicundus = c("#0C59FE", "#00C2FF", "#73E4DE", "#E7D85B", "#FFB100", "#FE7F00", "#F44B1F", "#FC0F00"),
  trimma_lantana = c("#4AB2B8", "#CFC062", "#F2B62B", "#F69A1C", "#F77022", "#F23324", "#CD0021", "#791214"),
  ostorhinchus_angustatus = c("#FBFCEB", "#EFF993", "#F1E196", "#EBB7B1", "#C17F90", "#7D4B3F", "#422803", "#291E15")
)

METHYLSENSE_PALETTE_ALIASES <- c(
  "okabe" = "okabe-ito",
  "okabeito" = "okabe-ito",
  "viridis-discrete" = "viridis",
  "journal-blue-plum-teal" = "journal",
  "default" = "methylsense",
  "scarus" = "scarus_quoyi",
  "trigger" = "balistoides_conspicillum",
  "surgeon" = "acanthurus_leucosternon",
  "flame" = "centropyge_loricula",
  "picasso" = "rhinecanthus_aculeatus",
  "emperor" = "pomacanthus_imperator",
  "garibaldi" = "hypsypops_rubicundus",
  "trimma" = "trimma_lantana",
  "cardinalfish" = "ostorhinchus_angustatus"
)

normalise_methylsense_palette <- function(name) {
  if (is.null(name) || length(name) != 1L || is.na(name) || !nzchar(as.character(name))) {
    return("methylsense")
  }
  raw <- trimws(as.character(name))
  key <- tolower(gsub("[_ ]", "-", raw))
  key_us <- tolower(gsub("[- ]", "_", raw))
  if (key %in% names(METHYLSENSE_PALETTE_ALIASES)) {
    return(unname(METHYLSENSE_PALETTE_ALIASES[[key]]))
  }
  if (key_us %in% names(METHYLSENSE_PALETTE_ALIASES)) {
    return(unname(METHYLSENSE_PALETTE_ALIASES[[key_us]]))
  }
  if (identical(key, "methylsense") || identical(key_us, "methylsense")) {
    return("methylsense")
  }
  if (key %in% names(METHYLSENSE_PALETTES)) {
    return(key)
  }
  if (key_us %in% names(METHYLSENSE_PALETTES)) {
    return(key_us)
  }
  raw
}

methylsense_fish_palette <- function(species, n = 8L) {
  if (!requireNamespace("fishualize", quietly = TRUE)) {
    stop(
      "Unknown --palette '", species, "'. ",
      "Choose methylsense, journal, okabe-ito, nord, viridis, scarus, trigger, surgeon, flame, picasso, emperor, garibaldi, trimma or cardinalfish. ",
      "Any other fishualize species name needs the fishualize package.",
      call. = FALSE
    )
  }
  opts <- fishualize::fish_palettes()
  hit <- opts[tolower(opts) == tolower(species)]
  if (length(hit) != 1L) {
    stop(
      "Unknown --palette '", species, "'. ",
      "It is not one of the built-in palettes and not a fishualize species name.",
      call. = FALSE
    )
  }
  cols <- substr(fishualize::fish_pal(option = hit)(max(8L, as.integer(n))), 1L, 7L)
  cols
}

#' Colours from the selected group palette, in palette order.
methylsense_palette_values <- function(name = NULL, n = 8L) {
  name <- normalise_methylsense_palette(if (is.null(name)) methylsense_palette() else name)
  n <- max(1L, as.integer(n))
  if (identical(name, "methylsense")) {
    base <- METHYLSENSE_COLOURS$Extended
  } else if (name %in% names(METHYLSENSE_PALETTES)) {
    base <- METHYLSENSE_PALETTES[[name]]
  } else {
    base <- methylsense_fish_palette(name, max(8L, n))
  }
  if (length(base) < n) grDevices::colorRampPalette(base)(n) else base[seq_len(n)]
}

methylsense_palette <- function() {
  normalise_methylsense_palette(getOption("methylsense.palette", "methylsense"))
}

set_methylsense_palette <- function(name) {
  name <- normalise_methylsense_palette(name)
  if (!identical(name, "methylsense") && !name %in% names(METHYLSENSE_PALETTES)) {
    methylsense_fish_palette(name, 8L)
  }
  options(methylsense.palette = name)
  invisible(name)
}

#' One group colour.
#' The methylsense palette matches control, suspected, infected and case by name.
#' Any other palette uses position in the group list.
methylsense_group_colour <- function(name, index = 0L) {
  if (!identical(methylsense_palette(), "methylsense")) {
    vals <- methylsense_palette_values(methylsense_palette(), as.integer(index) + 1L)
    return(vals[[length(vals)]])
  }
  key <- tolower(trimws(as.character(name)))
  if (grepl("control|healthy", key)) {
    return(METHYLSENSE_COLORS$Control)
  }
  if (grepl("suspect", key)) {
    return(METHYLSENSE_COLORS$Suspected)
  }
  if (grepl("infect|case|asper", key)) {
    return(METHYLSENSE_COLORS$Infected)
  }
  ext <- METHYLSENSE_COLORS$Extended
  ext[[(as.integer(index) %% length(ext)) + 1L]]
}

#' Named colours for a vector of group labels, in the order given.
methylsense_group_colours <- function(names) {
  names <- as.character(names)
  if (!length(names)) {
    return(stats::setNames(character(0), character(0)))
  }
  if (identical(methylsense_palette(), "methylsense")) {
    cols <- vapply(seq_along(names), function(i) {
      methylsense_group_colour(names[[i]], i - 1L)
    }, character(1))
  } else {
    cols <- methylsense_palette_values(methylsense_palette(), length(names))
  }
  stats::setNames(cols, names)
}

#' Remember the exact group colours so the Python figures use the same hexes.
methylsense_remember_groups <- function(names, colours) {
  names <- as.character(names)
  colours <- as.character(unname(colours))
  options(
    methylsense.group_names = paste(names, collapse = ","),
    methylsense.group_colors = paste(colours, collapse = ",")
  )
  invisible(stats::setNames(colours, names))
}

#' Colours from 0% hypomethylation (blue) through white to 100% hypermethylation (red).
methylsense_methylation_ramp <- function(n = 100L) {
  grDevices::colorRampPalette(c(
    METHYLSENSE_COLORS$Hypo,
    METHYLSENSE_COLORS$White,
    METHYLSENSE_COLORS$Hyper
  ))(n)
}

# ============================================================================
# PLOT STYLE
# ============================================================================

#' Normalise a --plot_style value to one of the five layouts.
normalise_methylsense_plot_style <- function(style) {
  if (is.null(style) || length(style) != 1L || is.na(style) || !nzchar(as.character(style))) {
    return("nature")
  }
  style <- tolower(trimws(as.character(style)))
  style <- gsub("_", "-", style, fixed = TRUE)
  aliases <- c(
    "readme" = "paper",
    "publication" = "paper",
    "nature-style" = "nature",
    "clean-journal" = "clean",
    "clean journal" = "clean",
    "graphpad" = "prism",
    "graphpad-prism-like" = "prism",
    "prism-like" = "prism",
    "bmj-style" = "bmj",
    "minimal-style" = "minimal"
  )
  if (style %in% names(aliases)) {
    style <- unname(aliases[[style]])
  }
  if (!style %in% METHYLSENSE_PLOT_STYLES) {
    stop(
      "Unknown --plot_style '", style, "'. Choose paper, nature, clean, prism, bmj, or minimal.",
      call. = FALSE
    )
  }
  style
}

#' Store the layout used by later calls to theme_methylsense().
set_methylsense_plot_style <- function(style) {
  style <- normalise_methylsense_plot_style(style)
  options(methylsense.plot_style = style)
  invisible(style)
}

methylsense_plot_style <- function() {
  normalise_methylsense_plot_style(getOption("methylsense.plot_style", "nature"))
}

#' One of the five MethylSense figure layouts.
#'
#' @param style paper, nature, clean, prism, bmj, or minimal
#' @param base_size Base font size
plot_style_theme <- function(style = "nature", base_size = 12,
                             show_vertical_grid = FALSE, show_horizontal_grid = TRUE) {
  style <- normalise_methylsense_plot_style(style)
  grid_x <- if (isTRUE(show_vertical_grid)) {
    ggplot2::element_line(colour = "#D7DCE1", linewidth = 0.35)
  } else {
    ggplot2::element_blank()
  }
  grid_y <- if (isTRUE(show_horizontal_grid)) {
    ggplot2::element_line(colour = "#D7DCE1", linewidth = 0.35)
  } else {
    ggplot2::element_blank()
  }

  th <- switch(style,
    paper = ggplot2::theme_classic(base_size = base_size) +
      ggplot2::theme(
        text = ggplot2::element_text(colour = "#161618"),
        axis.text = ggplot2::element_text(colour = "#161618"),
        axis.title = ggplot2::element_text(face = "bold", colour = "#161618"),
        axis.line = ggplot2::element_line(colour = "#222428", linewidth = 0.6),
        axis.ticks = ggplot2::element_line(colour = "#222428", linewidth = 0.6),
        plot.background = ggplot2::element_rect(fill = "#FAFAF8", colour = NA),
        panel.background = ggplot2::element_rect(fill = "#FFFFFF", colour = NA),
        panel.grid.major.x = ggplot2::element_blank(),
        panel.grid.major.y = ggplot2::element_blank(),
        plot.title = ggplot2::element_text(face = "bold", colour = "#161618", hjust = 0, size = base_size + 3),
        plot.subtitle = ggplot2::element_text(colour = "#5A5D64", hjust = 0),
        legend.position = "bottom",
        legend.direction = "horizontal",
        legend.key = ggplot2::element_blank()
      ),
    prism = ggplot2::theme_classic(base_size = base_size) +
      ggplot2::theme(
        text = ggplot2::element_text(colour = "black"),
        axis.text = ggplot2::element_text(colour = "black"),
        axis.title = ggplot2::element_text(face = "plain"),
        axis.line = ggplot2::element_line(colour = "black", linewidth = 0.8),
        axis.ticks = ggplot2::element_line(colour = "black", linewidth = 0.65),
        axis.ticks.length = grid::unit(2.5, "mm"),
        plot.title = ggplot2::element_text(face = "plain", size = base_size + 2, hjust = 0.5),
        plot.subtitle = ggplot2::element_text(hjust = 0.5, colour = "#444444"),
        legend.position = "bottom",
        legend.direction = "horizontal",
        legend.key = ggplot2::element_blank(),
        panel.grid.major.x = grid_x,
        panel.grid.major.y = grid_y
      ),
    nature = ggplot2::theme_classic(base_size = base_size) +
      ggplot2::theme(
        text = ggplot2::element_text(colour = "#111111", family = "sans"),
        axis.text = ggplot2::element_text(colour = "#111111", size = base_size - 1),
        axis.title = ggplot2::element_text(face = "plain", size = base_size),
        axis.line = ggplot2::element_line(colour = "#111111", linewidth = 0.45),
        axis.ticks = ggplot2::element_line(colour = "#111111", linewidth = 0.45),
        plot.title = ggplot2::element_text(face = "bold", size = base_size + 1, hjust = 0),
        plot.subtitle = ggplot2::element_text(size = base_size - 1, colour = "#333333"),
        legend.position = "bottom",
        legend.direction = "horizontal",
        panel.grid.major.x = ggplot2::element_blank(),
        panel.grid.major.y = ggplot2::element_blank()
      ),
    bmj = ggplot2::theme_minimal(base_size = base_size) +
      ggplot2::theme(
        text = ggplot2::element_text(colour = "#222222"),
        panel.background = ggplot2::element_rect(fill = "#F3F5F7", colour = NA),
        plot.background = ggplot2::element_rect(fill = "white", colour = NA),
        panel.grid.major.x = if (isTRUE(show_vertical_grid)) {
          ggplot2::element_line(colour = "white", linewidth = 0.8)
        } else {
          ggplot2::element_blank()
        },
        panel.grid.major.y = if (isTRUE(show_horizontal_grid)) {
          ggplot2::element_line(colour = "white", linewidth = 0.8)
        } else {
          ggplot2::element_blank()
        },
        axis.line = ggplot2::element_blank(),
        axis.ticks = ggplot2::element_blank(),
        plot.title = ggplot2::element_text(face = "bold", colour = "#006AB3", size = base_size + 2),
        plot.subtitle = ggplot2::element_text(colour = "#4D4D4D"),
        legend.position = "bottom",
        legend.box = "horizontal"
      ),
    minimal = ggplot2::theme_void(base_size = base_size) +
      ggplot2::theme(
        axis.text = ggplot2::element_text(colour = "#444444"),
        axis.title = ggplot2::element_text(colour = "#222222", face = "bold"),
        axis.title.y = ggplot2::element_text(angle = 90, vjust = 0.5),
        axis.title.x = ggplot2::element_text(angle = 0),
        axis.ticks = ggplot2::element_line(colour = "#777777", linewidth = 0.35),
        axis.ticks.length = grid::unit(1.5, "mm"),
        plot.title = ggplot2::element_text(face = "bold", size = base_size + 2),
        plot.subtitle = ggplot2::element_text(colour = "#666666"),
        legend.position = "none",
        panel.grid.major.x = ggplot2::element_blank(),
        panel.grid.major.y = ggplot2::element_blank()
      ),
    ggplot2::theme_minimal(base_size = base_size) +
      ggplot2::theme(
        text = ggplot2::element_text(colour = "#263238"),
        axis.text = ggplot2::element_text(colour = "#263238"),
        axis.title = ggplot2::element_text(face = "bold"),
        plot.title = ggplot2::element_text(face = "bold", size = base_size + 2),
        plot.subtitle = ggplot2::element_text(colour = "#5B6573", size = base_size - 1),
        legend.position = "bottom",
        legend.direction = "horizontal",
        panel.grid.major.x = grid_x,
        panel.grid.major.y = grid_y
      )
  )

  th + ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    plot.title.position = "plot",
    plot.caption.position = "plot",
    plot.caption = ggplot2::element_text(colour = "#5B6573", hjust = 0, size = base_size - 2),
    plot.margin = ggplot2::margin(10, 14, 18, 10)
  )
}

#' Publication-ready ggplot2 theme for MethylSense
#'
#' Draws the layout selected with --plot_style. The default is nature.
#' base_size still applies. grid and axis are accepted so older plot calls
#' keep working, and the selected layout decides the guides.
#'
#' @param base_size Base font size (default 12)
#' @param grid Kept for older calls. The selected layout decides the guides.
#' @param axis Kept for older calls. The selected layout decides the axes.
#' @param ... Kept for older calls.
#' @return A ggplot2 theme object
theme_methylsense <- function(base_size = 12, grid = "XY", axis = "xy", ...) {
  plot_style_theme(methylsense_plot_style(), base_size = base_size)
}

# ============================================================================
# SHARED PLOT HELPERS
# ============================================================================

#' Order ROC points for geom_path().
#'
#' geom_line() sorts by x, so several points at the same false positive rate
#' are joined in the wrong order. Sorting by false positive rate and then by
#' sensitivity gives the usual staircase.
#'
#' @param df Data frame with sensitivity and specificity columns
#' @param group Optional column that separates curves (class or fold)
methylsense_roc_order <- function(df, group = NULL) {
  if (is.null(df) || nrow(df) == 0) {
    return(df)
  }
  key <- if (!is.null(group) && group %in% names(df)) as.character(df[[group]]) else rep("", nrow(df))
  df[order(key, 1 - df$specificity, df$sensitivity), , drop = FALSE]
}

#' Marker size as "5 kb" or "500 bp".
#'
#' @param x Marker widths in bp, or a label such as "windows_5kb"
#' @return A single string, or "unknown size"
methylsense_size_label <- function(x) {
  if (is.character(x)) {
    hit <- regmatches(x, regexpr("[0-9.]+ ?(bp|kb|Mb)", x, ignore.case = TRUE))
    if (length(hit) >= 1) {
      return(sub("([0-9.]+) ?(bp|kb|Mb)", "\\1 \\2", hit[1], ignore.case = TRUE))
    }
    x <- suppressWarnings(as.numeric(x))
  }
  w <- stats::median(as.numeric(x), na.rm = TRUE)
  if (!is.finite(w) || w <= 0) {
    return("unknown size")
  }
  if (w >= 1e6) {
    sprintf("%s Mb", format(round(w / 1e6, 1)))
  } else if (w >= 1000) {
    sprintf("%s kb", format(round(w / 1000, 1)))
  } else {
    sprintf("%d bp", as.integer(round(w)))
  }
}

#' Accuracy and macro-averaged one-vs-rest sensitivity and specificity.
#'
#' @param a,p Factors of actual and predicted groups with the same levels
#' @return Named numeric vector: accuracy, sensitivity, specificity
methylsense_class_metrics <- function(a, p) {
  tab <- table(a, p)
  n <- sum(tab)
  se <- sp <- rep(NA_real_, nrow(tab))
  for (k in seq_len(nrow(tab))) {
    tp <- tab[k, k]
    fn <- sum(tab[k, ]) - tp
    fp <- sum(tab[, k]) - tp
    tn <- n - tp - fn - fp
    if (tp + fn > 0) se[k] <- tp / (tp + fn)
    if (tn + fp > 0) sp[k] <- tn / (tn + fp)
  }
  c(
    accuracy = if (n > 0) sum(diag(tab)) / n else NA_real_,
    sensitivity = mean(se, na.rm = TRUE),
    specificity = mean(sp, na.rm = TRUE)
  )
}

#' Confusion matrices side by side, one panel per evaluation.
#'
#' Panel titles give accuracy and macro-averaged sensitivity and specificity
#' as mean +/- SD. The SD runs across CV folds when fold_num (and cv_repeat)
#' columns are present, and across bootstrap resamples otherwise.
#'
#' @param panels Named list of data frames with actual and predicted columns.
#'   Empty or NULL entries are skipped. Names become panel titles.
#' @param group_names Group order for both axes
#' @param title,subtitle Plot labels
#' @param n_boot Bootstrap resamples for panels without folds
#' @return A ggplot object, or NULL if no panel has predictions
methylsense_confusion_panels <- function(panels, group_names,
                                         title = "Confusion matrices",
                                         subtitle = NULL,
                                         n_boot = 1000) {
  rows <- list()
  for (nm in names(panels)) {
    d <- panels[[nm]]
    if (is.null(d) || nrow(d) == 0 || !all(c("actual", "predicted") %in% names(d))) next
    a <- factor(as.character(d$actual), levels = group_names)
    p <- factor(as.character(d$predicted), levels = group_names)
    keep <- !is.na(a) & !is.na(p)
    if (!any(keep)) next
    d <- d[keep, , drop = FALSE]
    a <- a[keep]
    p <- p[keep]
    tab <- table(actual = a, predicted = p)

    fold_cols <- intersect(c("cv_repeat", "fold_num"), names(d))
    if (length(fold_cols) > 0) {
      fold_id <- interaction(d[fold_cols], drop = TRUE)
      reps <- lapply(split(seq_along(a), fold_id), function(i) methylsense_class_metrics(a[i], p[i]))
    } else {
      set.seed(42)
      reps <- lapply(seq_len(n_boot), function(b) {
        i <- sample(seq_along(a), replace = TRUE)
        methylsense_class_metrics(a[i], p[i])
      })
    }
    reps <- do.call(rbind, reps)
    m <- colMeans(reps, na.rm = TRUE)
    s <- apply(reps, 2, stats::sd, na.rm = TRUE)
    s[!is.finite(s)] <- 0
    pct <- function(k) sprintf("%.0f \u00B1 %.0f%%", 100 * m[[k]], 100 * s[[k]])

    long <- as.data.frame(tab, stringsAsFactors = FALSE)
    row_tot <- ave(long$Freq, long$actual, FUN = sum)
    long$prop <- ifelse(row_tot > 0, long$Freq / row_tot, NA_real_)
    long$panel <- sprintf(
      "%s (n = %d)\nAccuracy %s\nSe %s, Sp %s",
      nm, sum(tab), pct("accuracy"), pct("sensitivity"), pct("specificity")
    )
    rows[[length(rows) + 1L]] <- long
  }
  if (length(rows) == 0) {
    return(NULL)
  }
  df <- do.call(rbind, rows)
  df$panel <- factor(df$panel, levels = unique(df$panel))
  df$label <- ifelse(is.na(df$prop), "0", sprintf("%d\n%.0f%%", df$Freq, 100 * df$prop))
  df$text_col <- ifelse(!is.na(df$prop) & df$prop > 0.5, "white", "#111111")

  ggplot2::ggplot(df, ggplot2::aes(x = predicted, y = actual, fill = prop)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.8) +
    ggplot2::geom_text(ggplot2::aes(label = label, colour = text_col), size = 3.6, lineheight = 0.9) +
    ggplot2::scale_colour_identity() +
    ggplot2::scale_fill_gradient(
      low = "#F3EEF7", high = METHYLSENSE_COLOURS$Infected,
      limits = c(0, 1), na.value = "#F5F5F5",
      labels = function(x) paste0(round(100 * x), "%"),
      name = "Share of the actual group"
    ) +
    ggplot2::guides(fill = ggplot2::guide_colourbar(title.position = "top", title.hjust = 0.5)) +
    ggplot2::scale_x_discrete(limits = group_names) +
    ggplot2::scale_y_discrete(limits = rev(group_names)) +
    ggplot2::facet_wrap(~panel, nrow = 1) +
    ggplot2::coord_equal() +
    ggplot2::labs(title = title, subtitle = subtitle, x = "Predicted group", y = "Actual group") +
    theme_methylsense() +
    ggplot2::theme(
      legend.position = "bottom",
      legend.direction = "horizontal",
      legend.justification = "center",
      legend.key.width = grid::unit(1.2, "cm"),
      axis.line = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = 30, hjust = 1),
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "bold", size = 10)
    )
}

# ============================================================================
# PYTHON PUBLICATION FIGURES
# ============================================================================
# MethylSense_plots.py redraws the finished PNG files when Python is present.
# The R figures stay in place when it is not.

methylsense_configure_plots <- function(script_dir, engine = "auto", python_bin = NULL) {
  engine <- tolower(trimws(as.character(engine)))
  if (!engine %in% c("auto", "python", "r")) {
    engine <- "auto"
  }
  options(
    methylsense.plot_engine = engine,
    methylsense.plots_py = file.path(script_dir, "MethylSense_plots.py")
  )
  if (!is.null(python_bin) && length(python_bin) == 1L && !is.na(python_bin) && nzchar(python_bin)) {
    options(methylsense.python_bin = python_bin)
  }
  invisible(engine)
}

#' Limit OpenMP and give matplotlib a config directory before it is started.
#' The child process inherits the session, so values with spaces stay intact.
methylsense_python_env <- function() {
  if (!nzchar(Sys.getenv("OMP_NUM_THREADS", unset = ""))) {
    Sys.setenv(OMP_NUM_THREADS = "1")
  }
  if (!nzchar(Sys.getenv("MPLCONFIGDIR", unset = ""))) {
    Sys.setenv(MPLCONFIGDIR = tempdir())
  }
  invisible(NULL)
}

# Run Python without letting a shell split a path that contains spaces.
# A launcher with no spaces of its own holds the quoted command.
methylsense_python_exec <- function(py, args, stdout = FALSE, stderr = FALSE) {
  launcher <- tempfile(fileext = ".sh")
  on.exit(unlink(launcher), add = TRUE)
  quoted <- c(shQuote(py, type = "sh"), vapply(args, function(x) shQuote(x, type = "sh"), character(1)))
  writeLines(c("#!/bin/sh", paste(c("exec", quoted), collapse = " ")), launcher)
  Sys.chmod(launcher, "0755")
  system2(launcher, stdout = stdout, stderr = stderr)
}

methylsense_python_can_plot <- function(py) {
  if (length(py) != 1L || is.na(py) || !nzchar(py) || !file.exists(py)) {
    return(FALSE)
  }
  methylsense_python_env()
  identical(tryCatch(
    methylsense_python_exec(py, c("-c", "import matplotlib,numpy,pandas,scipy"), stdout = FALSE, stderr = FALSE),
    error = function(e) 1L
  ), 0L)
}

#' Python that can import matplotlib, numpy, pandas and scipy.
#' A path set with options(methylsense.python_bin) wins when it can plot.
methylsense_python_bin <- function() {
  chosen <- getOption("methylsense.python_bin", "")
  if (methylsense_python_can_plot(chosen)) {
    return(chosen)
  }
  cached <- getOption("methylsense.python_bin_found", NULL)
  if (!is.null(cached)) {
    return(cached)
  }
  candidates <- unique(c(
    Sys.which("python3"),
    Sys.which("python"),
    "/usr/local/anaconda3/bin/python",
    "/opt/anaconda3/bin/python",
    path.expand("~/anaconda3/bin/python"),
    path.expand("~/miniconda3/bin/python"),
    path.expand("~/miniforge3/bin/python")
  ))
  found <- ""
  for (py in candidates) {
    if (methylsense_python_can_plot(py)) {
      found <- py
      break
    }
  }
  if (!nzchar(found)) {
    found <- Sys.which("python3")
  }
  options(methylsense.python_bin_found = found)
  found
}

methylsense_python_ready <- function() {
  engine <- getOption("methylsense.plot_engine", "auto")
  if (identical(engine, "r")) {
    return(FALSE)
  }
  script <- getOption("methylsense.plots_py", "")
  py <- methylsense_python_bin()
  if (!nzchar(script) || !file.exists(script) || !nzchar(py)) {
    return(FALSE)
  }
  if (identical(engine, "python")) {
    return(TRUE)
  }
  cached <- getOption("methylsense.python_ok", NULL)
  if (!is.null(cached)) {
    return(isTRUE(cached))
  }
  ok <- methylsense_python_can_plot(py)
  options(methylsense.python_ok = ok)
  ok
}

#' Redraw publication PNGs for a finished analysis, reviewer or overview folder.
methylsense_refresh_plots <- function(run_dir, sheet = NULL, bed_dir = NULL, gtf = NULL,
                                      reviewer_dir = NULL, overview_dir = NULL,
                                      only = "all") {
  engine <- getOption("methylsense.plot_engine", "auto")
  if (!dir.exists(run_dir) || identical(engine, "r")) {
    return(invisible(FALSE))
  }
  if (!methylsense_python_ready()) {
    message("[PLOT] Reverts to the ggplot figures. Python plotting needs matplotlib, numpy, pandas and scipy.")
    return(invisible(FALSE))
  }
  py <- methylsense_python_bin()
  args <- c(
    getOption("methylsense.plots_py"), "refresh",
    "--run", run_dir,
    "--only", only,
    "--dpi", "300"
  )
  add <- function(flag, value) {
    if (!is.null(value) && length(value) == 1L && !is.na(value) && nzchar(value)) {
      args <<- c(args, flag, value)
    }
  }
  add("--sheet", sheet)
  add("--bed-dir", bed_dir)
  add("--gtf", gtf)
  add("--reviewer", reviewer_dir)
  add("--overview", overview_dir)
  add("--plot-style", methylsense_plot_style())
  add("--palette", methylsense_palette())
  add("--groups", getOption("methylsense.group_names", NULL))
  add("--group-colors", getOption("methylsense.group_colors", NULL))
  err <- tempfile(fileext = ".txt")
  on.exit(unlink(err), add = TRUE)
  methylsense_python_env()
  status <- tryCatch(
    methylsense_python_exec(py, args, stdout = FALSE, stderr = err),
    error = function(e) 1L
  )
  if (!identical(status, 0L)) {
    detail <- if (file.exists(err)) paste(readLines(err, warn = FALSE), collapse = " ") else ""
    message("[PLOT] Reverts to the ggplot figures. ", detail)
  }
  invisible(identical(status, 0L))
}
