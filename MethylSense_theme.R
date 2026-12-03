# ============================================================================
# MethylSense shared theme and colour configuration
# ============================================================================
# Provides a consistent visual identity for MethylSense plots.
# The figure frame is chosen with --plot_style. The default is nature.
#
# Usage: source this file at the top of any MethylSense script:
#   source(file.path(script_dir, "MethylSense_theme.R"))
#
# Version: 6.0.4
# Date: 2026-11-30
# ============================================================================

# Family used by a few text geoms. The five layouts use the system sans font.
.methylsense_base_font <- "sans"

if (is.null(getOption("methylsense.plot_style"))) {
  options(methylsense.plot_style = "nature")
}

METHYLSENSE_PLOT_STYLES <- c("nature", "clean", "prism", "bmj", "minimal")

# ============================================================================
# METHYLSENSE COLOUR PALETTE
# ============================================================================

METHYLSENSE_COLOURS <- list(
  # Primary group colours
  Control = "#1B5E20",
  Suspected = "#006064",
  Infected = "#4A148C",
  Case = "#4A148C",

  # Extended palette for multi-group designs
  Extended = c("#1B5E20", "#006064", "#4A148C", "#B71C1C", "#E65100"),

  # Accent colours for specific plot elements
  Hyper = "#D32F2F",
  Hypo = "#1976D2",
  Neutral = "#757575",

  # Ribbon/fill colours (lighter versions)
  Control_light = "#A5D6A7",
  Suspected_light = "#80DEEA",
  Infected_light = "#CE93D8"
)

# Backwards-compatible alias
METHYLSENSE_COLORS <- METHYLSENSE_COLOURS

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
      "Unknown --plot_style '", style, "'. Choose nature, clean, prism, bmj, or minimal.",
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
#' @param style nature, clean, prism, bmj, or minimal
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
        legend.position = "right",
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
        legend.position = "top",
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
        legend.position = "top",
        panel.grid.major.x = grid_x,
        panel.grid.major.y = grid_y
      )
  )

  th + ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    plot.title.position = "plot",
    plot.caption.position = "plot",
    plot.caption = ggplot2::element_text(colour = "#5B6573", hjust = 0, size = base_size - 2),
    plot.margin = ggplot2::margin(10, 14, 10, 10),
    plot.background = ggplot2::element_rect(fill = "white", colour = NA)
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

methylsense_python_ready <- function() {
  engine <- getOption("methylsense.plot_engine", "auto")
  if (identical(engine, "r")) {
    return(FALSE)
  }
  script <- getOption("methylsense.plots_py", "")
  py <- getOption("methylsense.python_bin", Sys.which("python3"))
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
  ok <- identical(tryCatch(
    system2(py, c("-c", shQuote("import matplotlib,numpy,pandas,scipy")), stdout = FALSE, stderr = FALSE),
    error = function(e) 1L
  ), 0L)
  options(methylsense.python_ok = ok)
  ok
}

#' Redraw publication PNGs for a finished analysis, reviewer or overview folder.
methylsense_refresh_plots <- function(run_dir, sheet = NULL, bed_dir = NULL, gtf = NULL,
                                      reviewer_dir = NULL, overview_dir = NULL,
                                      only = "all") {
  if (!methylsense_python_ready() || !dir.exists(run_dir)) {
    return(invisible(FALSE))
  }
  py <- getOption("methylsense.python_bin", Sys.which("python3"))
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
  status <- tryCatch(system2(py, args, stdout = FALSE, stderr = FALSE), error = function(e) 1L)
  invisible(identical(status, 0L))
}
