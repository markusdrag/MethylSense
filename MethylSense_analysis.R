#!/usr/bin/env Rscript

# ================================================================================
# MethylSense: DMR Detection and Machine Learning Classification Pipeline
# ================================================================================
#
# Script Name: MethylSense_analysis.R
# Version: 6.3.11
# Date: 2026-12-15
# GitHub: https://github.com/markusdrag/MethylSense
# Authors: Markus Hodal Drag, Christina Hvilsom, Louise Ladefoged Poulsen,
#          Henrik Elvang Jensen, Stamatios Alan Tahas, Christoph Leineweber,
#          Carolyn Cray, Mads Frost Bertelsen, Anders Miki Bojesen
#
# Description:
#   MethylSense is a comprehensive pipeline for detecting differentially
#   methylated regions (DMRs) from Nanopore methylation counts and building
#   machine learning classifiers to distinguish between treatment groups. Originally developed for high-accuracy diagnostics of
#   avian Aspergillus fumigatus infection using host cell-free DNA methylation.
#
# Key Features:
#   - User-provided BED files for genomic window analysis
#   - Ten machine learning algorithms (RF, SVM, glmnet, nnet, kNN, LDA, NB, etc.)
#   - Cross-validation with 95% confidence intervals
#   - Nested cross-validation retunes the model inside each training set
#   - Predefined train/test splits for reproducibility
#   - Comprehensive visualization suite
#   - Caching system for faster re-runs
#   - Multi-class and binary classification support
#
# Citation:
#   If you use MethylSense, please cite:
#
#   Drag MH, Hvilsom C, Poulsen LL, Jensen HE, Tahas SA, Leineweber C,
#   Cray C, Bertelsen MF, Bojesen AM.
#   MethylSense: high accuracy machine learning-based diagnostics for
#   Aspergillus fumigatus infection in chickens using host cell-free DNA
#   methylation and Nanopore sequencing.
#   J Clin Microbiol 0:e01054-25.
#   https://doi.org/10.1128/jcm.01054-25
#
# Contact: Markus Hodal Drag (first author)
# License: Academic Free License 3.0 (AFL-3.0)
# ================================================================================

# Script version for logging. The package version lives in MethylSense_version.R.
SCRIPT_VERSION <- "6.3.11"
SCRIPT_DATE <- "2026-12-15"

cmd_args_ver <- commandArgs(trailingOnly = FALSE)
file_arg_ver <- grep("^--file=", cmd_args_ver, value = TRUE)
script_dir_ver <- if (length(file_arg_ver)) {
  script_path_ver <- gsub("~+~", " ", sub("^--file=", "", file_arg_ver[1]), fixed = TRUE)
  dirname(normalizePath(script_path_ver, mustWork = FALSE))
} else {
  getwd()
}
ver_candidates <- c(
  file.path(script_dir_ver, "MethylSense_version.R"),
  file.path(script_dir_ver, "..", "MethylSense_version.R")
)
ver_hit <- ver_candidates[file.exists(ver_candidates)]
if (length(ver_hit) == 0L) {
  stop("Cannot find MethylSense_version.R next to this script or in the parent directory.")
}
source(normalizePath(ver_hit[1]))

# Early status goes to stderr so HPC log files show progress even when stdout is
# fully buffered (common with batch redirects). The LC_* lines are also stderr,
# which is why a silent stdout load looked "stuck" on those warnings.
# After console_mute_start(), sink(type="message") captures stderr(), so boot
# lines must use a direct /dev/stderr (or /dev/tty) connection instead.
boot_err_con <- NULL
boot_msg <- function(...) {
  text <- gsub("[\r\n]+", " ", paste0(...))
  # Once the Settings box is on screen, stage text belongs on its status line.
  # This does not wait for the output mute. If the mute never starts, the old
  # path kept printing these lines on the error stream, outside the box.
  in_box <- exists("console_live") && isTRUE(console_live) &&
    exists("console_status_set", mode = "function") &&
    (!exists("opt") || (!isTRUE(opt$verbose) && !isTRUE(opt$debug) && !isTRUE(opt$quiet)))
  if (isTRUE(in_box)) {
    if (exists("log_msg", mode = "function") && exists("log_file_path") && !is.null(log_file_path)) {
      try(log_msg(paste("[STAGE]", text)), silent = TRUE)
    }
    status <- sub("^[0-9]{2}:[0-9]{2}:[0-9]{2}[[:space:]]+", "", text)
    console_status_set(trimws(status), paint = TRUE)
    return(invisible(NULL))
  }
  if (is.null(boot_err_con) || !isOpen(boot_err_con)) {
    boot_err_con <<- tryCatch(
      file("/dev/stderr", open = "a", raw = TRUE),
      error = function(e) {
        tryCatch(file("/dev/tty", open = "w", raw = TRUE), error = function(e2) stderr())
      }
    )
  }
  cat(text, "\n", file = boot_err_con, sep = "")
  flush(boot_err_con)
  invisible(NULL)
}
boot_msg(
  format(Sys.time(), "%H:%M:%S"),
  "  MethylSense ", METHYLSENSE_VERSION,
  " | analysis ", SCRIPT_VERSION,
  ": script started (printing splash, then loading packages)"
)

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
cat("    High-Accuracy Epigenetic Diagnostics via Nanopore Methylation Sequencing   \n")
cat("================================================================================\n")
cat(paste0("MethylSense ", METHYLSENSE_VERSION, " (", METHYLSENSE_VERSION_DATE, ")\n"))
cat(paste0("MethylSense_analysis.R ", SCRIPT_VERSION, " (", SCRIPT_DATE, ")\n"))
cat(paste("Start Time:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n"))
cat(paste("Working Directory:", getwd(), "\n"))
cat(paste("R Version:", R.version.string, "\n"))
cat("\n")
cat("Features:\n")
cat("  * 10 machine learning algorithms (RF, SVM, XGBoost, etc.)\n")
cat("  * Cross-validation with 95% confidence intervals\n")
cat("  * Nested CV retunes the model inside each training set\n")
cat("  * Custom group names and publication-ready colors\n")
cat("  * Comprehensive visualisation suite\n")
cat("  * Species-agnostic methylation biomarker discovery\n")
cat("\n")
cat("Please cite:\n")
cat("  Drag MH, Hvilsom C, Poulsen LL, Jensen HE, Tahas SA, Leineweber C,\n")
cat("  Cray C, Bertelsen MF, Bojesen AM.\n")
cat("  MethylSense: high accuracy machine learning-based diagnostics for\n")
cat("  Aspergillus fumigatus infection in chickens using host cell-free DNA\n")
cat("  methylation and Nanopore sequencing. J Clin Microbiol 0:e01054-25.\n")
cat("  https://doi.org/10.1128/jcm.01054-25\n")
cat("================================================================================\n")
cat("Progress view on screen. Full log: run_log.txt. Use --verbose for the full screen log.\n\n")
flush(stdout())
boot_msg(format(Sys.time(), "%H:%M:%S"), "  Splash ready. Loading R packages next...")

# ================================================================================
# HELP AND DOCUMENTATION FUNCTIONS
# ================================================================================
show_help <- function() {
  cat("\n")
  cat("================================================================================\n")
  cat(paste0("                      METHYLSENSE ", METHYLSENSE_VERSION, " - HELP GUIDE                          \n"))
  cat("================================================================================\n")
  cat(paste0("  Package ", METHYLSENSE_VERSION, " | MethylSense_analysis.R ", SCRIPT_VERSION, " (", SCRIPT_DATE, ")\n"))
  cat("\n")
  cat("Description:\n")
  cat("  MethylSense finds differentially methylated regions from Nanopore\n")
  cat("  methylation counts and trains classifiers for diagnostic markers.\n")
  cat("\n")
  cat("Usage:\n")
  cat("  Rscript MethylSense_analysis.R --qs_file <file> --output_dir <dir> [OPTIONS]\n")
  cat("\n")
  cat("================================================================================\n")
  cat("Required arguments:\n")
  cat("================================================================================\n")
  cat("  --qs_file FILE        Path to methylRawList .qs2 file (legacy .qs also accepted)\n")
  cat("  --output_dir DIR      Output directory for results\n")
  cat("\n")
  cat("================================================================================\n")
  cat("Core analysis options:\n")
  cat("================================================================================\n")
  cat("  --bed_files FILE1,FILE2,...\n")
  cat("                        Comma-separated BED files for genomic windows\n")
  cat("  --models MODEL1,MODEL2,...\n")
  cat("                        ML models: rf,glmnet,knn,lda,svm,xgboost,nb,ranger,logreg,nnet\n")
  cat("                        Or use categories: all, fast, biomarker, interpretable\n")
  cat("                        [default: rf,glmnet,xgboost]\n")
  cat("  --min_accuracy N      Minimum accuracy to save models [default: 0.7]\n")
  cat("\n")
  cat("================================================================================\n")
  cat("Treatment group options:\n")
  cat("================================================================================\n")
  cat("  --group_names NAME1,NAME2,...\n")
  cat("                        Custom group names (comma-separated, sets plot order)\n")
  cat("                        Example: --group_names Control,Infected\n")
  cat("                        Example: --group_names Healthy,Disease,Severe\n")
  cat("\n")
  cat("  --group_colors COLOR1,COLOR2,...\n")
  cat("                        Custom colors matching --group_names (comma-separated)\n")
  cat("                        Accepts hex codes (#RRGGBB) or R color names\n")
  cat("                        Example: --group_colors '#4575b4,#d73027'\n")
  cat("                        Example: --group_colors blue,red,orange\n")
  cat("                        Common palettes:\n")
  cat("                          Control vs Treatment: '#4575b4,#d73027' (blue,red)\n")
  cat("                          Healthy vs Disease:   '#1b9e77,#d95f02' (teal,orange)\n")
  cat("                          Three groups:         '#4575b4,#fee090,#d73027'\n")
  cat("\n")
  cat("  --positive_class NAME Required. The case group. The differential test,\n")
  cat("                        the sign, and the marker file all use this group\n")
  cat("                        minus --reference_class.\n")
  cat("                        Other groups stay in the classifier and are not\n")
  cat("                        pooled into the case. Hyper means higher in this\n")
  cat("                        group than in the reference group.\n")
  cat("                        Must match one of --group_names\n")
  cat("                        Example: --positive_class Infected\n")
  cat("\n")
  cat("  --reference_class NAME Required. The control group. The difference is\n")
  cat("                        --positive_class minus this group, and the q-value\n")
  cat("                        is that same pair. The marker file stores this\n")
  cat("                        name in negative_class. The run stops if this is\n")
  cat("                        omitted or if it is the same group as the case.\n")
  cat("                        Example: --reference_class Control\n")
  cat("\n")
  cat("  --omnibus             Select DMRs by an any-group test instead of the\n")
  cat("                        case-versus-control test. A window passes when any\n")
  cat("                        group differs and its q-value is below the threshold.\n")
  cat("                        The methylation difference is the spread across groups,\n")
  cat("                        so --hyper_threshold is the minimum spread. The hypo\n")
  cat("                        cutoff does not add windows. The classifier still uses\n")
  cat("                        --positive_class. Off by default.\n")
  cat("\n")
  cat("  --treatment_mapping CODE=NAME,...\n")
  cat("                        Map numeric treatment codes to group names\n")
  cat("                        Example: --treatment_mapping 0=Control,1=Infected\n")
  cat("                        Multiple codes can map to the same group (auto-collapse):\n")
  cat("                        Example: --treatment_mapping 0=Healthy,1=Disease,2=Disease\n")
  cat("\n")
  cat("  --min_group_size N    Minimum samples per group [default: 4]\n")
  cat("  --allow_small_groups  Allow groups with fewer samples (risky)\n")
  cat("\n")
  cat("================================================================================\n")
  cat("Validation options:\n")
  cat("================================================================================\n")
  cat("  --cv_repeats N        Regular cross-validation repeats [default: 10]\n")
  cat("                        0 turns cross-validation off\n")
  cat("                        Each repeat reports a mean and a 95% interval\n")
  cat("\n")
  cat("  --nested_cv           ALSO retune the model inside each training set\n")
  cat("                        Requires --cv_repeats > 0\n")
  cat("                        Runs BOTH regular and nested CV\n")
  cat("                        Markers are still chosen once, from every animal\n")
  cat("                        Slower, because each outer training set retunes the model\n")
  cat("                        Use --no_leakage to repeat marker selection as well\n")
  cat("\n")
  cat("  --no_leakage          Also repeat marker selection inside each training set\n")
  cat("                        The usual cross-validation still runs and is still reported\n")
  cat("                        Requires --cv_repeats > 0 and a fresh differential test\n")
  cat("                        Adds about one differential test per outer training set\n")
  cat("                        Writes both accuracies and the marker overlap to the report\n")
  cat("\n")
  cat("  --low_memory          One chromosome at a time, for a machine under about 100 GB,\n")
  cat("                        including a laptop. Same DMR test. Longer run.\n")
  cat("                        Uses 2 cores unless you also set --cores.\n")
  cat("\n")
  cat("  Cross-Validation Types Explained:\n")
  cat("    Regular CV:  Fast, good for development\n")
  cat("    Nested CV:   Slower, retunes the model on each training set\n")
  cat("    Both saved:  Compare to estimate the model-tuning gap\n")
  cat("\n")
  cat("================================================================================\n")
  cat("DMR filtering options:\n")
  cat("================================================================================\n")
  cat("  --qvalue_threshold N  Q-value threshold for DMR significance [default: 0.05]\n")
  cat("                        --qval sets the same threshold\n")
  cat("                        A region is kept when its q-value is below N\n")
  cat("  --overdispersion METHOD\n")
  cat("                        DMR overdispersion correction: none, MN, or shrinkMN\n")
  cat("                        none keeps the binomial test [default: none]\n")
  cat("  --min_coverage N      Minimum covered bases inside a window [default: 10]\n")
  cat("  --hyper_threshold N   Min % for hypermethylated DMRs [default: 5.0]\n")
  cat("  --hypo_threshold N    Max % for hypomethylated DMRs [default: -2.0]\n")
  cat("  --disable_meth_filter Disable methylation filtering (q-value only)\n")
  cat("  --min_group_size N    Min samples per group [default: 4]\n")
  cat("  --exclude_sex_chroms  Exclude sex chromosomes (X, Y, Z, W) from markers\n")
  cat("                        Recommended for safety to avoid sex-linked markers\n")
  cat("  --filter_standard_chroms\n")
  cat("                        Filter to standard chromosomes only (1-99 + sex)\n")
  cat("\n")
  cat("================================================================================\n")
  cat("Feature selection options:\n")
  cat("================================================================================\n")
  cat("  --marker_range MIN:MAX\n")
  cat("                        Marker set sizes to train, inclusive [default: 2:50]\n")
  cat("                        Example: --marker_range 2:40\n")
  cat("\n")
  cat("================================================================================\n")
  cat("Output options:\n")
  cat("================================================================================\n")
  cat("  --create_plots        Generate visualisations [default: TRUE]\n")
  cat("  --no_plots            Disable plot generation\n")
  cat("  --plot_format FORMAT  Output format: png, jpeg, svg, or 'all'\n")
  cat("                        Multiple formats: 'png,svg' [default: png]\n")
  cat("                        SVG recommended for Nature journals (vector graphics)\n")
  cat("  --plot_dpi N          Plot resolution in DPI [default: 300]\n")
  cat("                        Recommended: 300 (standard), 600 (high-res), 150 (draft)\n")
  cat("\n")
  cat("================================================================================\n")
  cat("Other options:\n")
  cat("================================================================================\n")
  cat("  --reproducible        Fixed seeds for reproducibility [default: FALSE]\n")
  cat("  --force_ml            Force re-run even if cached results exist\n")
  cat("  --verbose             Print the full log on screen\n")
  cat("                        The default screen is a short progress view\n")
  cat("                        The full text is always written to run_log.txt\n")
  cat("  -h, --help            Show this help message\n")
  cat("  --show_output         Show detailed output directory structure\n")
  cat("  --version             Show version information\n")
  cat("  --list-models         Show available ML models and categories\n")
  cat("\n")
  cat("================================================================================\n")
  cat("Quick start examples:\n")
  cat("================================================================================\n")
  cat("\n")
  cat("1. Basic analysis:\n")
  cat("   Rscript MethylSense_analysis.R --qs_file data.qs2 --output_dir results/\n")
  cat("\n")
  cat("2. With custom group names and colors (publication-ready):\n")
  cat("   Rscript MethylSense_analysis.R --qs_file data.qs2 --output_dir results/ \\\n")
  cat("     --group_names Control,Infected \\\n")
  cat("     --group_colors '#4575b4,#d73027' \\\n")
  cat("     --positive_class Infected \\\n")
  cat("     --reference_class Control\n")
  cat("\n")
  cat("3. With 5-fold cross-validation:\n")
  cat("   Rscript MethylSense_analysis.R --qs_file data.qs2 --output_dir results/ \\\n")
  cat("     --cv_repeats 5 --group_names Control,Disease\n")
  cat("\n")
  cat("4. Nested CV for model tuning:\n")
  cat("   Rscript MethylSense_analysis.R --qs_file data.qs2 --output_dir results/ \\\n")
  cat("     --cv_repeats 5 --nested_cv \\\n")
  cat("     --group_names Control,Infected \\\n")
  cat("     --group_colors blue,red\n")
  cat("\n")
  cat("5. With predefined train/test split:\n")
  cat("   Rscript MethylSense_analysis.R --qs_file data.qs2 --output_dir results/ \\\n")
  cat("     --train_test_file splits.xlsx --cv_repeats 5\n")
  cat("\n")
  cat("6. Three-group comparison with custom colors:\n")
  cat("   Rscript MethylSense_analysis.R --qs_file data.qs2 --output_dir results/ \\\n")
  cat("     --group_names Control,Mild,Severe \\\n")
  cat("     --group_colors '#4575b4,#fee090,#d73027'\n")
  cat("\n")
  cat("7. Fast biomarker models only:\n")
  cat("   Rscript MethylSense_analysis.R --qs_file data.qs2 --output_dir results/ \\\n")
  cat("     --models biomarker --cv_repeats 5\n")
  cat("\n")
  cat("For detailed output structure: Rscript MethylSense_analysis.R --show_output\n")
  cat("For available models: Rscript MethylSense_analysis.R --list-models\n")
  cat("\n")
  cat("8. High-resolution PNG for publication:\n")
  cat("   Rscript MethylSense_analysis.R --qs_file data.qs2 --output_dir results/ \\\n")
  cat("     --plot_format png --plot_dpi 600\n")
  cat("\n")
  cat("9. Vector graphics (SVG) for Nature journals:\n")
  cat("   Rscript MethylSense_analysis.R --qs_file data.qs2 --output_dir results/ \\\n")
  cat("     --plot_format svg --plot_dpi 300\n")
  cat("\n")
  cat("10. All formats (PNG + JPEG + SVG):\n")
  cat("    Rscript MethylSense_analysis.R --qs_file data.qs2 --output_dir results/ \\\n")
  cat("      --plot_format all --plot_dpi 300\n")
  cat("\n")
  cat("11. Multiple specific formats:\n")
  cat("    Rscript MethylSense_analysis.R --qs_file data.qs2 --output_dir results/ \\\n")
  cat("      --plot_format 'png,svg' --plot_dpi 600\n")
  cat("\n")
  cat("12. Excluding sex chromosomes (recommended for safety):\n")
  cat("    Rscript MethylSense_analysis.R --qs_file data.qs2 --output_dir results/ \\\n")
  cat("      --exclude_sex_chroms --group_names Control,Disease\n")
  cat("\n")
  cat("================================================================================\n")
  cat("Colour recommendations for publications:\n")
  cat("================================================================================\n")
  cat("  Two groups (colorblind-safe):\n")
  cat("    Control vs Disease:  --group_colors '#4575b4,#d73027' (blue/red)\n")
  cat("    Healthy vs Infected: --group_colors '#1b9e77,#d95f02' (teal/orange)\n")
  cat("    Wild-type vs Mutant: --group_colors '#7570b3,#e7298a' (purple/pink)\n")
  cat("\n")
  cat("  Three groups (sequential):\n")
  cat("    Low/Med/High:        --group_colors '#4575b4,#fee090,#d73027'\n")
  cat("    Control/Mild/Severe: --group_colors '#1b9e77,#7570b3,#d95f02'\n")
  cat("\n")
  cat("  Color names (simple):\n")
  cat("    --group_colors blue,red\n")
  cat("    --group_colors steelblue,coral\n")
  cat("    --group_colors darkgreen,orange\n")
  cat("\n")
  cat("================================================================================\n")
  cat("CITATION:\n")
  cat("================================================================================\n")
  cat("  Drag MH, Hvilsom C, Poulsen LL, Jensen HE, Tahas SA, Leineweber C,\n")
  cat("  Cray C, Bertelsen MF, Bojesen AM.\n")
  cat("  MethylSense: high accuracy machine learning-based diagnostics for\n")
  cat("  Aspergillus fumigatus infection in chickens using host cell-free DNA\n")
  cat("  methylation and Nanopore sequencing. J Clin Microbiol 0:e01054-25.\n")
  cat("  https://doi.org/10.1128/jcm.01054-25\n")
  cat("================================================================================\n\n")
}

show_output_structure <- function() {
  cat("================================================================================\n")
  cat("Output directory structure:\n")
  cat("================================================================================\n")
  cat("\n")
  cat("output_dir/\n")
  cat("|\n")
  cat("+-- 00_how_to_read.txt                 # Read this first\n")
  cat("|\n")
  cat("+-- report/                            # Ranked models, open the HTML\n")
  cat("|   +-- ANALYSIS_REPORT.html\n")
  cat("|   +-- ANALYSIS_REPORT.md\n")
  cat("|   +-- analysis_summary.csv\n")
  cat("|   +-- analysis_settings.txt\n")
  cat("|\n")
  cat("+-- log/\n")
  cat("|   +-- run_log.txt\n")
  cat("|\n")
  cat("+-- [window_size]/                    # One folder per genomic window size\n")
  cat("|   |\n")
  cat("|   +-- differential_methylation/\n")
  cat("|   |   +-- tables/                  # Which regions differ, and by how much\n")
  cat("|   |   +-- plots/                   # Manhattan plot\n")
  cat("|   |\n")
  cat("|   +-- [model_name]/                # svm, rf, and the other models\n")
  cat("|       |\n")
  cat("|       +-- markers_[N]/             # This model, using N windows\n")
  cat("|           |\n")
  cat("|           +-- model.rds\n")
  cat("|           +-- feature_medians.csv\n")
  cat("|           +-- model_summary.txt\n")
  cat("|           |\n")
  cat("|           +-- windows_in_this_model/\n")
  cat("|           |   +-- tables/          # Coordinates and methylation values\n")
  cat("|           |   +-- plots/           # Bar plot, heatmap, group summary\n")
  cat("|           |\n")
  cat("|           +-- predictions/\n")
  cat("|           |   +-- tables/          # Calls for animals the model did not train on\n")
  cat("|           |   +-- plots/           # ROC, precision-recall, confusion matrix\n")
  cat("|           |\n")
  cat("|           +-- repeated_splits/\n")
  cat("|           |   +-- tables/          # Accuracy on each split, and the call for every animal\n")
  cat("|           |   +-- plots/           # Monte Carlo and nested figures. --no_leakage also compares the two marker lists\n")
  cat("|           |       +-- monte_carlo/ # Accuracy, sensitivity, specificity and AUC on each repeat\n")
  cat("|           |       +-- nested/      # Nested cross-validation beside Monte Carlo\n")
  cat("|           |\n")
  cat("|           +-- random_forest/       # Only when the model is a random forest\n")
  cat("|               +-- plots/\n")
  cat("|\n")
  cat("+-- train_and_test_animals/          # Which animals were used to train, and which were held out\n")
  cat("+-- marker_selection_check/          # Only with --no_leakage\n")
  cat("+-- methylation_at_each_cpg/         # Only with --cpg_report\n")
  cat("\n")
  cat("Key files for publication:\n")
  cat("  - report/ANALYSIS_REPORT.html\n")
  cat("  - predictions/tables/metrics.csv\n")
  cat("  - repeated_splits/tables/\n")
  cat("  - marker_selection_check/\n")
  cat("  - feature_medians.csv\n")
  cat("\n")
}

# Check if --help, --show_output, or --version was requested BEFORE full parsing
args <- commandArgs(trailingOnly = TRUE)

if ("--help" %in% args || "-h" %in% args) {
  suppressPackageStartupMessages({
    library(optparse)
  })
  show_help()
  quit(save = "no", status = 0)
}

if ("--show_output" %in% args) {
  suppressPackageStartupMessages({
    library(optparse)
  })
  show_output_structure()
  quit(save = "no", status = 0)
}

if ("--version" %in% args) {
  cat("\n")
  cat("================================================================================\n")
  cat("MethylSense: Interpretable ML for Epigenetic Diagnostics\n")
  cat("================================================================================\n")
  cat(paste0("MethylSense ", METHYLSENSE_VERSION, " (", METHYLSENSE_VERSION_DATE, ")\n"))
  cat(paste0("MethylSense_analysis.R ", SCRIPT_VERSION, " (", SCRIPT_DATE, ")\n"))
  cat("\n")
  cat("Citation:\n")
  cat("  Drag MH, Hvilsom C, Poulsen LL, Jensen HE, Tahas SA, Leineweber C,\n")
  cat("  Cray C, Bertelsen MF, Bojesen AM.\n")
  cat("  J Clin Microbiol 0:e01054-25 | doi: 10.1128/jcm.01054-25\n")
  cat("\n")
  cat("For full help: Rscript MethylSense_analysis.R --help\n")
  cat("For output structure: Rscript MethylSense_analysis.R --show_output\n")
  cat("================================================================================\n")
  quit(save = "no", status = 0)
}

.ms_boot_packages <- c(
  "jsonlite", "optparse", "methylKit", "GenomicRanges", "caret", "randomForest",
  "pROC", "PRROC", "dplyr", "data.table", "ggplot2", "reshape2", "qs2",
  "parallel", "doParallel", "foreach", "genomation", "regioneR", "pheatmap",
  "RColorBrewer", "viridis", "xgboost", "naivebayes", "ranger", "MASS", "e1071",
  "tree", "rpart", "rpart.plot", "factoextra", "cluster", "corrplot", "readxl"
)
boot_msg(
  format(Sys.time(), "%H:%M:%S"),
  "  Loading ", length(.ms_boot_packages), " R packages (this can take a minute)..."
)
for (.ms_i in seq_along(.ms_boot_packages)) {
  .ms_pkg <- .ms_boot_packages[[.ms_i]]
  boot_msg(sprintf(
    "%s  [%2d/%d] %s",
    format(Sys.time(), "%H:%M:%S"),
    .ms_i, length(.ms_boot_packages), .ms_pkg
  ))
  suppressMessages(suppressPackageStartupMessages(
    library(.ms_pkg, character.only = TRUE)
  ))
}
boot_msg(format(Sys.time(), "%H:%M:%S"), "  Packages ready.")
rm(.ms_boot_packages, .ms_i, .ms_pkg)

# ================================================================================
# METHYLSENSE GLOBAL THEME CONFIGURATION
# ================================================================================

# Source shared MethylSense theme and colour palette (Rscript-safe path)
cmd_args_theme <- commandArgs(trailingOnly = FALSE)
file_arg_theme <- grep("^--file=", cmd_args_theme, value = TRUE)
script_dir_theme <- if (length(file_arg_theme)) {
  dirname(normalizePath(sub("^--file=", "", file_arg_theme[1]), mustWork = FALSE))
} else {
  getwd()
}
source(file.path(script_dir_theme, "MethylSense_theme.R"))
qs_io_candidates <- c(
  file.path(script_dir_theme, "MethylSense_qs_io.R"),
  file.path(script_dir_theme, "..", "MethylSense_qs_io.R")
)
qs_io_hit <- qs_io_candidates[file.exists(qs_io_candidates)]
if (length(qs_io_hit) == 0L) {
  stop("Cannot find MethylSense_qs_io.R next to this script or in the parent directory.")
}
source(normalizePath(qs_io_hit[1]))

# NOTE: Reproducibility settings moved to after option parsing
# so they can be controlled by --reproducible flag

# ---------------------------
# INTEGRATED MODEL SUMMARY GENERATION
# ---------------------------

# Platform-specific null device
nullfile <- function() {
  if (.Platform$OS.type == "windows") {
    return("NUL")
  } else {
    return("/dev/null")
  }
}

run_quietly <- function(expr) {
  if (exists("opt") && isTRUE(opt$verbose)) {
    return(force(expr))
  }
  value <- NULL
  capture.output(
    value <- suppressMessages(suppressWarnings(force(expr))),
    file = nullfile()
  )
  value
}

train_quietly <- function(...) {
  if (exists("opt") && isTRUE(opt$verbose)) {
    return(train(...))
  }
  fit <- NULL
  capture.output(
    fit <- suppressMessages(suppressWarnings(train(...))),
    file = nullfile()
  )
  fit
}

train_svm_radial <- function(train_data, svm_ctrl, svm_grid, svm_metric) {
  fit <- tryCatch(
    train_quietly(label ~ .,
      data = train_data, method = "svmRadial",
      trControl = svm_ctrl, tuneGrid = svm_grid,
      preProcess = c("center", "scale"), metric = svm_metric
    ),
    error = function(e) e
  )
  if (!inherits(fit, "error")) {
    return(fit)
  }
  # kernlab fits its probability model with its own 3-fold CV. In a small
  # training fold one class can be missing there, and every setting then fails.
  # Tune without probabilities, then fit once on all training animals.
  tune_ctrl <- svm_ctrl
  tune_ctrl$classProbs <- FALSE
  tune_ctrl$summaryFunction <- defaultSummary
  tune_ctrl$savePredictions <- "none"
  tuned <- train_quietly(label ~ .,
    data = train_data, method = "svmRadial",
    trControl = tune_ctrl, tuneGrid = svm_grid,
    preProcess = c("center", "scale"), metric = "Accuracy"
  )
  final <- train_quietly(label ~ .,
    data = train_data, method = "svmRadial",
    trControl = trainControl(method = "none", classProbs = TRUE),
    tuneGrid = tuned$bestTune, preProcess = c("center", "scale")
  )
  final$results <- tuned$results
  final$resample <- tuned$resample
  final
}


# Folders inside one markers_N directory. The trained model stays at the top
# because later steps look for model.rds there.
prepare_marker_dirs <- function(model_dir) {
  dirs <- list(
    root = model_dir,
    markers = file.path(model_dir, "windows_in_this_model", "tables"),
    marker_plots = file.path(model_dir, "windows_in_this_model", "plots"),
    test = file.path(model_dir, "predictions", "tables"),
    test_plots = file.path(model_dir, "predictions", "plots"),
    cv = file.path(model_dir, "repeated_splits", "tables"),
    cv_plots = file.path(model_dir, "repeated_splits", "plots"),
    forest_plots = file.path(model_dir, "random_forest", "plots")
  )
  always <- dirs[c("markers", "marker_plots", "test", "test_plots")]
  lapply(always, dir.create, recursive = TRUE, showWarnings = FALSE)
  dirs
}

# Function to generate model summary (integrated from your summary script)
generate_model_summary <- function(model_rds_path, output_dir) {
  tryCatch(
    {
      summary_file <- file.path(output_dir, "model_summary.txt")

      # Load model
      m <- readRDS(model_rds_path)

      # Helper functions
      safe <- function(expr, default = NULL) tryCatch(expr, error = function(e) default)
      line <- function(char = "-", n = 80) paste(rep(char, n), collapse = "")

      # Extract information
      method <- safe(m$method)
      metric <- safe(m$metric)
      maximize <- safe(m$maximize)
      outcome <- safe(names(m$trainingData)[ncol(m$trainingData)])
      n_obs <- safe(nrow(m$trainingData))
      n_feat <- safe(ncol(m$trainingData) - 1)

      tc <- safe(m$control)
      best_tune <- safe(m$bestTune)
      results_tbl <- safe(m$results)
      train_perf <- safe(caret::getTrainPerf(m))

      # Variable importance
      vi_tbl <- safe({
        vi <- caret::varImp(m)
        if (!is.null(vi$importance)) {
          imp <- vi$importance
          imp$Feature <- rownames(imp)
          rownames(imp) <- NULL
          ord <- order(-apply(
            imp[, setdiff(names(imp), "Feature"), drop = FALSE], 1,
            function(r) suppressWarnings(max(as.numeric(r), na.rm = TRUE))
          ))
          imp[ord, , drop = FALSE]
        } else {
          NULL
        }
      })

      # Coefficients extraction (handles glmnet properly)
      extract_coefs_df <- function(m) {
        cf <- safe(coef(m$finalModel))
        if (inherits(m$finalModel, "glmnet")) {
          lam <- safe(m$bestTune$lambda)
          cf <- safe(if (!is.null(lam)) coef(m$finalModel, s = lam) else coef(m$finalModel))
        }
        if (inherits(cf, "dgCMatrix") || is.matrix(cf)) {
          mat <- as.matrix(cf)
          if (ncol(mat) < 1 || nrow(mat) < 1) {
            return(NULL)
          }
          if (ncol(mat) > 1) {
            sel <- 1L
            lam <- safe(as.numeric(m$bestTune$lambda))
            if (length(lam) == 1 && !is.null(colnames(mat))) {
              diffs <- suppressWarnings(abs(as.numeric(colnames(mat)) - lam))
              if (length(diffs) > 0 && all(is.finite(diffs))) sel <- which.min(diffs)
            }
            mat <- mat[, sel, drop = FALSE]
          }
          df <- data.frame(Term = rownames(mat), Estimate = as.numeric(mat[, 1]), row.names = NULL)
          df[!is.na(df$Estimate) & df$Estimate != 0, , drop = FALSE]
        } else {
          NULL
        }
      }

      coefs_df <- safe(extract_coefs_df(m))

      # Timing
      times_list <- safe({
        t <- m$times
        if (inherits(t, "proc_time")) {
          v <- as.numeric(t)
          nms <- c("user", "system", "elapsed", "user.child", "system.child")[seq_along(v)]
          names(v) <- nms
          as.list(v)
        } else {
          t
        }
      })

      # Write summary
      con <- file(summary_file, open = "wt")
      sink(con)
      on.exit(
        {
          sink()
          close(con)
        },
        add = TRUE
      )

      cat("Caret Model Summary\n", line(), "\n\n")

      # Overview
      cat(line("="), "\nOVERVIEW\n", line("="), "\n")
      cat(sprintf("File:      %s\n", model_rds_path))
      cat(sprintf("Method:    %s\n", method))
      cat(sprintf("Metric:    %s (maximize: %s)\n", metric, maximize))
      cat(sprintf("Outcome:   %s\n", outcome))
      cat(sprintf("Data:      %s rows, %s predictors\n", n_obs, n_feat))

      # Resampling
      cat("\n", line("="), "\nRESAMPLING (TRAINCONTROL)\n", line("="), "\n")
      cat(sprintf("Method:        %s\n", safe(tc$method)))
      cat(sprintf("Number:        %s\n", safe(tc$number)))
      cat(sprintf("Repeats:       %s\n", safe(tc$repeats)))
      cat(sprintf("Class Probs:   %s\n", safe(tc$classProbs)))
      cat(sprintf("Save Preds:    %s\n", safe(tc$savePredictions)))
      resampling_summaryFn <- safe(if (!is.null(tc$summaryFunction)) deparse(body(tc$summaryFunction))[1])
      if (!is.null(resampling_summaryFn)) {
        cat("Summary Fn:    ")
        cat(resampling_summaryFn, "\n")
      }

      # Best parameters
      cat("\n", line("="), "\nBEST HYPERPARAMETERS\n", line("="), "\n")
      if (!is.null(best_tune)) {
        print(best_tune)
      } else {
        cat("(none recorded)\n")
      }

      # Tuning results
      cat("\n", line("="), "\nTUNING RESULTS (HEAD)\n", line("="), "\n")
      if (!is.null(results_tbl)) {
        print(utils::head(results_tbl, 20))
      } else {
        cat("(none recorded)\n")
      }

      # Training performance
      cat("\n", line("="), "\nTRAINING PERFORMANCE\n", line("="), "\n")
      if (!is.null(train_perf)) {
        print(train_perf)
      } else {
        cat("(not available)\n")
      }

      # Variable importance
      cat("\n", line("="), "\nVARIABLE IMPORTANCE (TOP 30)\n", line("="), "\n")
      if (!is.null(vi_tbl) && nrow(vi_tbl) > 0) {
        print(utils::head(vi_tbl, 30), row.names = FALSE)
      } else {
        cat("(not available for this model)\n")
      }

      # Final model details
      cat("\n", line("="), "\nFINAL MODEL DETAILS\n", line("="), "\n")
      cat(sprintf("Class: %s\n", paste(class(m$finalModel), collapse = ", ")))

      cat("\nCoefficients (non-zero, selected lambda if glmnet)\n", line("-", 45), "\n")
      if (!is.null(coefs_df) && nrow(coefs_df) > 0) {
        ord <- order(-abs(coefs_df$Estimate))
        print(utils::head(coefs_df[ord, , drop = FALSE], 50), row.names = FALSE)
        if (nrow(coefs_df) > 50) {
          cat(sprintf("... %d more coefficients omitted ...\n", nrow(coefs_df) - 50))
        }
      } else {
        cat("(not available for this model type)\n")
      }

      # Preprocessing
      cat("\n", line("="), "\nPREPROCESSING\n", line("="), "\n")
      pp_txt <- safe(paste(capture.output(str(m$preProcess)), collapse = "\n"))
      cat(ifelse(is.null(pp_txt), "(none or not recorded)\n", paste0(pp_txt, "\n")))

      # Timing
      cat("\n", line("="), "\nTIMING\n", line("="), "\n")
      if (!is.null(times_list)) {
        print(times_list)
      } else {
        cat("(not recorded)\n")
      }

      cat("\n", line(), "\nEnd of report\n")

      return(summary_file)
    },
    error = function(e) {
      log_warning(paste("Failed to generate model summary:", e$message), "Summary generation")
      return(NULL)
    }
  )
}

# ---------------------------
# ENHANCED LOGGING SYSTEM
# ---------------------------

# Global logging variables
log_file_path <- NULL
log_buffer <- character(0)
log_start_time <- Sys.time()

# Initialize logging system
initialize_logging <- function(output_dir) {
  log_dir <- file.path(output_dir, "log")
  dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
  log_file_path <<- file.path(log_dir, "run_log.txt")

  # Create log header
  header_lines <- c(
    paste(rep("=", 80), collapse = ""),
    "DMR + MACHINE LEARNING ANALYSIS - COMPLETE RUN LOG",
    paste("MethylSense:", METHYLSENSE_VERSION),
    paste("Script Version:", SCRIPT_VERSION),
    paste("Start Time:", format(log_start_time, "%Y-%m-%d %H:%M:%S")),
    paste("Working Directory:", getwd()),
    paste("Output Directory:", output_dir),
    paste("R Version:", R.version.string),
    paste(rep("=", 80), collapse = ""),
    ""
  )

  # Write header immediately
  writeLines(header_lines, log_file_path)

  if (!is.null(log_file_path) && is.character(log_file_path)) {
    if (exists("opt") && isTRUE(opt$verbose)) {
      cat("[LOG] Logging initialized:", basename(log_file_path), "\n")
    }
  } else if (exists("opt") && isTRUE(opt$verbose)) {
    cat("[LOG] Logging initialized: run_log.txt\n")
  }
}

# Screen output is a short progress view. The full text always goes to run_log.txt.
# --verbose prints the log on screen as well. --debug adds the [DEBUG] lines.
# --quiet keeps errors, warnings, and the final completion line.
console_bar_open <- FALSE

console_con <- stdout()
console_msg_con <- NULL
console_muted <- FALSE
console_live <- FALSE
console_tty <- isTRUE(tryCatch(isatty(stdout()), error = function(e) FALSE))

console_write <- function(...) {
  cat(..., file = console_con, sep = "")
  flush(console_con)
  invisible(NULL)
}

# Plot code, caret, methylKit and ggplot2 print straight to the screen and push
# the progress block around. While muted, R output and messages go to the null
# device, and the progress view writes to the terminal through its own connection.
console_mute_start <- function() {
  if (.Platform$OS.type == "windows" || isTRUE(opt$verbose) || isTRUE(opt$debug)) {
    return(invisible(FALSE))
  }
  con <- tryCatch(file("/dev/stdout", open = "a", raw = TRUE), error = function(e) NULL)
  if (is.null(con)) {
    return(invisible(FALSE))
  }
  flush(stdout())
  flush.console()
  console_con <<- con
  # Keep a direct stderr handle before message-sink mutes stderr().
  boot_err_con <<- tryCatch(
    file("/dev/stderr", open = "a", raw = TRUE),
    error = function(e) {
      tryCatch(file("/dev/tty", open = "w", raw = TRUE), error = function(e2) NULL)
    }
  )
  sink(nullfile(), type = "output")
  console_msg_sink_on()
  console_muted <<- TRUE
  # R 4.6 keeps running the next expression when a custom error handler returns.
  # A real stop (bad split, missing file, and so on) has to end the process.
  # R would otherwise print the stop on stderr first. Those extra lines land
  # inside the logo, because the handler then moves the cursor by the old count.
  options(show.error.messages = FALSE)
  options(error = function() {
    em <- geterrmessage()
    try(console_notice_add(paste("[ERROR]", em)), silent = TRUE)
    if (exists("log_file_path") && !is.null(log_file_path)) {
      try(cat("[ERROR]", em, "\n", file = log_file_path, append = TRUE), silent = TRUE)
    }
    if (!interactive()) {
      quit(save = "no", status = 1)
    }
  })
  invisible(TRUE)
}

console_block_lines <- 0L
console_notices <- character(0)
console_notice_seen <- character(0)
console_banner_lines <- character(0)
console_banner_n <- 0L
console_region_lines <- 0L
console_notices_above <- 0L
console_status <- "waiting"
console_width <- 78L
console_spin_tick <- 0L
console_run_start <- NULL
console_hb_wanted <- FALSE
console_hb_dir <- NULL
console_hb_pid <- NULL
console_stages <- list(
  windows = list(current = 0L, total = 0L, note = ""),
  markers = list(current = 0L, total = 0L, note = ""),
  models = list(current = 0L, total = 0L, note = "")
)
console_results <- list(
  saved = 0L,
  tested = 0L,
  best_acc = NA_real_,
  best_text = "none yet"
)

console_fit <- function(text, width = console_width) {
  text <- gsub("[\r\n]", " ", as.character(text)[1])
  if (is.na(text)) text <- ""
  if (nchar(text) > width) substr(text, 1, width) else sprintf("%-*s", width, text)
}

console_rule <- function(ch = "-", width = console_width) {
  paste(rep(ch, width), collapse = "")
}

console_box_line <- function(text = "", width = console_width) {
  inner <- width - 4L
  body <- gsub("[\r\n]", " ", as.character(text)[1])
  if (is.na(body)) body <- ""
  if (nchar(body) > inner) body <- substr(body, 1, inner)
  paste0("| ", sprintf("%-*s", inner, body), " |")
}

console_bar_text <- function(current, total, width = 22L) {
  if (total < 1L) {
    return(paste(rep(".", width), collapse = ""))
  }
  filled <- min(width, round(width * min(1, current / total)))
  paste0(
    paste(rep("#", filled), collapse = ""),
    paste(rep(".", width - filled), collapse = "")
  )
}

console_spinner <- function() {
  frames <- c("|", "/", "-", "\\")
  console_spin_tick <<- console_spin_tick + 1L
  frames[((console_spin_tick - 1L) %% 4L) + 1L]
}

console_fmt_secs <- function(secs) {
  secs <- max(0L, as.integer(round(secs)))
  if (secs < 60L) {
    return(paste0(secs, "s"))
  }
  mins <- secs %/% 60L
  rem <- secs %% 60L
  if (mins < 60L) {
    return(sprintf("%dm %02ds", mins, rem))
  }
  hours <- mins %/% 60L
  mins <- mins %% 60L
  sprintf("%dh %02dm", hours, mins)
}

console_progress_frac <- function() {
  w <- console_stages$windows
  mk <- console_stages$markers
  md <- console_stages$models
  if (is.null(w) || w$total < 1L) {
    return(NA_real_)
  }
  done_windows <- max(0, w$current - 1L) / w$total
  within <- 0.12
  if (mk$total < 1L) {
    if (isTRUE(grepl("count|unit|diff|DMR|methyl", console_status, ignore.case = TRUE))) {
      within <- 0.35
    }
  } else {
    model_part <- if (md$total > 0L) md$current / md$total else 0
    marker_part <- (max(0, mk$current - 1L) + model_part) / mk$total
    within <- 0.25 + 0.75 * min(1, marker_part)
  }
  min(0.99, done_windows + within / w$total)
}

console_timing_line <- function() {
  if (is.null(console_run_start)) {
    return("Elapsed  --  |  ETA  calculating...")
  }
  elapsed <- as.numeric(difftime(Sys.time(), console_run_start, units = "secs"))
  if (identical(console_status, "analysis complete")) {
    return(sprintf("Elapsed %s  |  finished", console_fmt_secs(elapsed)))
  }
  frac <- console_progress_frac()
  if (!is.finite(frac) || frac < 0.03 || elapsed < 8) {
    return(sprintf("Elapsed %s  |  ETA  calculating...", console_fmt_secs(elapsed)))
  }
  eta <- elapsed * (1 - frac) / frac
  sprintf("Elapsed %s  |  ETA ~%s", console_fmt_secs(elapsed), console_fmt_secs(eta))
}

console_results_lines <- function() {
  best <- if (is.na(console_results$best_acc)) {
    "Best      none yet"
  } else {
    sprintf("Best      %s", console_results$best_text)
  }
  tallies <- sprintf(
    "Tallies   tested %d  |  saved %d",
    console_results$tested, console_results$saved
  )
  c(console_box_line("Results"), console_box_line(best), console_box_line(tallies))
}

console_build_lines <- function(spin) {
  stage_line <- function(title, stage) {
    if (stage$total < 1L) {
      return(console_box_line(sprintf(
        "%-8s [%s]  %s",
        title,
        console_bar_text(0, 0),
        if (nzchar(stage$note)) stage$note else "waiting"
      )))
    }
    console_box_line(sprintf(
      "%-8s [%s]  %d/%d  %s",
      title,
      console_bar_text(stage$current, stage$total),
      stage$current,
      stage$total,
      stage$note
    ))
  }
  lines <- c(
    console_rule("="),
    console_box_line(paste0(spin, "  ", console_status)),
    console_box_line(console_timing_line()),
    console_box_line(""),
    stage_line("Windows", console_stages$windows),
    stage_line("Markers", console_stages$markers),
    stage_line("Models", console_stages$models),
    console_rule("-"),
    console_results_lines(),
    console_rule("=")
  )
  lines
}

console_state_path <- function() {
  if (is.null(console_hb_dir)) {
    return(NULL)
  }
  file.path(console_hb_dir, "state.rds")
}

console_state_save <- function() {
  path <- console_state_path()
  if (is.null(path)) {
    return(invisible(NULL))
  }
  tryCatch(
    saveRDS(
      list(
        status = console_status,
        stages = console_stages,
        notices = console_notices,
        results = console_results,
        run_start = console_run_start,
        block_lines = console_block_lines,
        width = console_width,
        tick = console_spin_tick
      ),
      path
    ),
    error = function(e) NULL
  )
  invisible(NULL)
}

console_heartbeat_stop <- function() {
  if (!is.null(console_hb_dir)) {
    lock <- file.path(console_hb_dir, "alive")
    if (file.exists(lock)) {
      try(unlink(lock), silent = TRUE)
    }
  }
  pid <- console_hb_pid
  console_hb_pid <<- NULL
  if (!is.null(pid) && is.finite(pid)) {
    try(tools::pskill(pid), silent = TRUE)
    for (i in 1:20) {
      alive <- tryCatch({
        # NA means process not found / already gone
        isTRUE(tools::pskill(pid, signal = 0))
      }, error = function(e) FALSE)
      if (!isTRUE(alive)) break
      Sys.sleep(0.05)
    }
  }
  Sys.sleep(0.05)
  invisible(NULL)
}

console_heartbeat_start <- function() {
  if (.Platform$OS.type == "windows" || !isTRUE(console_tty)) {
    return(invisible(FALSE))
  }
  if (!isTRUE(console_muted) || !isTRUE(console_hb_wanted)) {
    return(invisible(FALSE))
  }
  if (exists("opt") && (isTRUE(opt$quiet) || isTRUE(opt$verbose) || isTRUE(opt$debug))) {
    return(invisible(FALSE))
  }
  if (console_block_lines < 1L) {
    return(invisible(FALSE))
  }
  console_heartbeat_stop()
  if (is.null(console_hb_dir)) {
    console_hb_dir <<- tempfile("ms_console_hb_")
    dir.create(console_hb_dir, showWarnings = FALSE, recursive = TRUE)
  }
  lock <- file.path(console_hb_dir, "alive")
  writeLines("1", lock)
  console_state_save()
  spin_r <- file.path(console_hb_dir, "spin.R")
  writeLines(c(
    "lock <- commandArgs(TRUE)[1]",
    "statef <- commandArgs(TRUE)[2]",
    "frames <- c('|', '/', '-', '\\\\')",
    "old_n <- 0L",
    "tick <- 0L",
    "con <- tryCatch(file('/dev/stdout', open = 'a', raw = TRUE), error = function(e) file('/dev/tty', open = 'w', raw = TRUE))",
    "fit <- function(text, width) {",
    "  text <- gsub('[\\r\\n]', ' ', as.character(text)[1])",
    "  if (is.na(text)) text <- ''",
    "  if (nchar(text) > width) substr(text, 1, width) else sprintf('%-*s', width, text)",
    "}",
    "rule <- function(ch, width) paste(rep(ch, width), collapse = '')",
    "box <- function(text, width) {",
    "  inner <- width - 4L",
    "  body <- gsub('[\\r\\n]', ' ', as.character(text)[1])",
    "  if (is.na(body)) body <- ''",
    "  if (nchar(body) > inner) body <- substr(body, 1, inner)",
    "  paste0('| ', sprintf('%-*s', inner, body), ' |')",
    "}",
    "bar <- function(current, total, width = 22L) {",
    "  if (total < 1L) return(paste(rep('.', width), collapse = ''))",
    "  filled <- min(width, round(width * min(1, current / total)))",
    "  paste0(paste(rep('#', filled), collapse = ''), paste(rep('.', width - filled), collapse = ''))",
    "}",
    "fmt <- function(secs) {",
    "  secs <- max(0L, as.integer(round(secs)))",
    "  if (secs < 60L) return(paste0(secs, 's'))",
    "  m <- secs %/% 60L; r <- secs %% 60L",
    "  if (m < 60L) return(sprintf('%dm %02ds', m, r))",
    "  sprintf('%dh %02dm', m %/% 60L, m %% 60L)",
    "}",
    "Sys.sleep(0.05)",
    "while (file.exists(lock)) {",
    "  st <- tryCatch(readRDS(statef), error = function(e) NULL)",
    "  if (is.null(st)) { Sys.sleep(0.2); next }",
    "  # First paint must overwrite the parent box, never append below it.",
    "  if (old_n < 1L) old_n <- as.integer(st$block_lines)",
    "  if (old_n < 1L) { Sys.sleep(0.2); next }",
    "  tick <- tick + 1L",
    "  width <- st$width",
    "  spin <- if (identical(st$status, 'analysis complete')) '+' else frames[((tick - 1L) %% 4L) + 1L]",
    "  w <- st$stages$windows; mk <- st$stages$markers; md <- st$stages$models",
    "  elapsed <- if (is.null(st$run_start)) NA_real_ else as.numeric(difftime(Sys.time(), st$run_start, units = 'secs'))",
    "  timing <- if (!is.finite(elapsed)) 'Elapsed  --  |  ETA  calculating...' else if (identical(st$status, 'analysis complete')) sprintf('Elapsed %s  |  finished', fmt(elapsed)) else sprintf('Elapsed %s  |  ETA  updating...', fmt(elapsed))",
    "  stage_line <- function(title, stage) {",
    "    if (stage$total < 1L) return(box(sprintf('%-8s [%s]  %s', title, bar(0, 0), if (nzchar(stage$note)) stage$note else 'waiting'), width))",
    "    box(sprintf('%-8s [%s]  %d/%d  %s', title, bar(stage$current, stage$total), stage$current, stage$total, stage$note), width)",
    "  }",
    "  best <- if (is.na(st$results$best_acc)) 'Best      none yet' else sprintf('Best      %s', st$results$best_text)",
    "  tallies <- sprintf('Tallies   tested %d  |  saved %d', st$results$tested, st$results$saved)",
    "  lines <- c(rule('=', width), box(paste0(spin, '  ', st$status), width), box(timing, width), box('', width),",
    "    stage_line('Windows', w), stage_line('Markers', mk), stage_line('Models', md),",
    "    rule('-', width), box('Results', width), box(best, width), box(tallies, width), rule('=', width))",
    "  out <- c(sprintf('\\033[%dA', old_n), paste0('\\r\\033[2K', lines, collapse = '\\n'), '\\n')",
    "  extra <- old_n - length(lines)",
    "  if (extra > 0L) out <- c(out, paste(rep('\\r\\033[2K\\n', extra), collapse = ''), sprintf('\\033[%dA', extra))",
    "  cat(paste(out, collapse = ''), file = con); flush(con)",
    "  old_n <- length(lines)",
    "  Sys.sleep(0.18)",
    "}"
  ), spin_r)
  console_hb_pid <<- system2(
    "Rscript",
    c("--vanilla", spin_r, lock, console_state_path()),
    stdout = FALSE,
    stderr = FALSE,
    wait = FALSE
  )
  invisible(TRUE)
}

console_paint <- function(force = FALSE) {
  if (exists("opt") && (isTRUE(opt$quiet) || isTRUE(opt$verbose))) {
    return(invisible(NULL))
  }
  # While the heartbeat owns the screen, only refresh shared state.
  if (!isTRUE(force) && isTRUE(console_hb_wanted) && !is.null(console_hb_pid)) {
    console_state_save()
    return(invisible(NULL))
  }
  console_heartbeat_stop()
  spin <- if (identical(console_status, "analysis complete")) "+" else console_spinner()
  lines <- console_build_lines(spin)
  old_n <- console_block_lines
  out <- character(0)
  if (old_n > 0L) {
    out <- c(out, sprintf("\033[%dA", old_n))
  }
  out <- c(out, paste0("\r\033[2K", lines, collapse = "\n"), "\n")
  extra <- old_n - length(lines)
  if (extra > 0L) {
    out <- c(out, paste(rep("\r\033[2K\n", extra), collapse = ""), sprintf("\033[%dA", extra))
  }
  console_write(paste(out, collapse = ""))
  new_n <- length(lines)
  if (old_n == 0L) {
    console_region_lines <<- console_region_lines + new_n
  } else {
    console_region_lines <<- console_region_lines - old_n + new_n
  }
  console_block_lines <<- new_n
  console_bar_open <<- TRUE
  console_state_save()
  invisible(NULL)
}

console_busy <- function(expr, status = NULL) {
  if (!is.null(status)) {
    console_status <<- paste(as.character(status), collapse = " ")
    console_status <<- gsub("[\r\n]", " ", console_status)
  }
  # Draw one stable box, then let the heartbeat animate only that box.
  console_hb_wanted <<- FALSE
  console_paint(force = TRUE)
  console_hb_wanted <<- TRUE
  console_heartbeat_start()
  on.exit({
    console_heartbeat_stop()
    console_hb_wanted <<- FALSE
    console_paint(force = TRUE)
  }, add = TRUE)
  force(expr)
}

# methylKit forks for a multi-group differential test. A forked worker that
# inherits sink() connections can stall, so the mute is lifted for that call.
# The heartbeat keeps drawing the same box, so the spinner stays inside it.
console_pause_mute <- function() {
  if (!isTRUE(console_muted)) {
    return(invisible(FALSE))
  }
  if (sink.number() > 0L) {
    sink()
  }
  if (sink.number(type = "message") > 2L) {
    sink(type = "message")
  }
  invisible(TRUE)
}

# One message connection for the whole run. A new file() on every leakage
# test leaves the old one open, and a long nested CV run hits R's limit.
console_msg_sink_on <- function() {
  if (sink.number(type = "message") > 2L) {
    return(invisible(TRUE))
  }
  if (is.null(console_msg_con) || !isOpen(console_msg_con)) {
    if (!is.null(console_msg_con)) {
      try(close(console_msg_con), silent = TRUE)
    }
    console_msg_con <<- file(nullfile(), open = "w")
  }
  sink(console_msg_con, type = "message")
  invisible(TRUE)
}

console_resume_mute <- function() {
  if (!isTRUE(console_muted)) {
    return(invisible(FALSE))
  }
  if (sink.number() == 0L) {
    sink(nullfile(), type = "output")
  }
  console_msg_sink_on()
  invisible(TRUE)
}

console_notice_add <- function(text) {
  text <- paste(as.character(text), collapse = " ")
  text <- gsub("[\r\n]", " ", text)
  text <- trimws(gsub("\\s*\\[Context: [^]]*\\]", "", text))
  if (!nzchar(text) || text %in% console_notice_seen) {
    return(invisible(NULL))
  }
  console_notice_seen <<- c(console_notice_seen, text)
  line <- console_fit(paste(format(Sys.time(), "[%H:%M:%S]"), text))
  console_notices <<- c(console_notices, line)
  console_notice_place(line)
  invisible(NULL)
}

# Warnings stay above the logo. Each new one is counted, because the old count
# stopped at the logo and the next warning was drawn inside it.
console_notice_place <- function(line) {
  if (!isTRUE(console_live) || console_banner_n < 1L || !isTRUE(console_tty)) {
    console_write(line, "\n")
    return(invisible(NULL))
  }
  wanted <- isTRUE(console_hb_wanted) && !is.null(console_hb_pid)
  console_heartbeat_stop()
  live_notices <- character(0)
  if (length(console_notices) > console_notices_above) {
    live_notices <- console_notices[(console_notices_above + 1L):length(console_notices)]
  }
  box <- character(0)
  if (console_block_lines > 0L) {
    spin <- if (identical(console_status, "analysis complete")) "+" else console_spinner()
    box <- console_build_lines(spin)
    console_block_lines <<- length(box)
  }
  lines <- c(live_notices, console_banner_lines, box)
  up <- console_region_lines
  out <- character(0)
  if (up > 0L) {
    out <- c(out, sprintf("\033[%dA", up))
  }
  out <- c(out, paste0("\r\033[2K", lines, collapse = "\n"), "\n")
  extra <- up - length(lines)
  if (extra > 0L) {
    out <- c(out, paste(rep("\r\033[2K\n", extra), collapse = ""), sprintf("\033[%dA", extra))
  }
  console_write(paste(out, collapse = ""))
  console_region_lines <<- length(lines)
  console_state_save()
  if (isTRUE(wanted) && console_block_lines > 0L) {
    console_hb_wanted <<- TRUE
    console_heartbeat_start()
  }
  invisible(NULL)
}

console_status_set <- function(text, paint = TRUE) {
  console_status <<- paste(as.character(text), collapse = " ")
  console_status <<- gsub("[\r\n]", " ", console_status)
  if (isTRUE(paint)) console_paint()
  invisible(NULL)
}

console_stage_set <- function(stage, current, total, note = "", paint = TRUE) {
  console_stages[[stage]] <<- list(
    current = as.integer(current),
    total = as.integer(max(0, total)),
    note = as.character(note)[1]
  )
  if (isTRUE(paint)) console_paint()
  invisible(NULL)
}

console_window_size <- function(label) {
  hit <- regmatches(as.character(label)[1], regexpr("[0-9]+bp", as.character(label)[1]))
  if (length(hit) != 1L || !nzchar(hit)) {
    return("")
  }
  bp <- suppressWarnings(as.integer(sub("bp$", "", hit)))
  if (is.na(bp)) {
    return(hit)
  }
  if (bp >= 1000L && bp %% 1000L == 0L) {
    sprintf("%d kb", bp / 1000L)
  } else {
    sprintf("%d bp", bp)
  }
}

console_results_update <- function(model, markers, accuracy, window = "", saved = FALSE) {
  if (isTRUE(saved)) {
    console_results$saved <<- console_results$saved + 1L
  } else {
    console_results$tested <<- console_results$tested + 1L
  }
  if (is.na(console_results$best_acc) || accuracy > console_results$best_acc) {
    console_results$best_acc <<- accuracy
    window_bit <- console_window_size(window)
    console_results$best_text <<- if (nzchar(window_bit)) {
      sprintf("%s, %s markers, %s, Acc %.2f", model, markers, window_bit, accuracy)
    } else {
      sprintf("%s, %s markers, Acc %.2f", model, markers, accuracy)
    }
  }
  console_paint()
  invisible(NULL)
}

console_window_note <- function(label) {
  sized <- console_window_size(label)
  if (nzchar(sized)) sized else console_fit(label, 24L)
}

console_close_bar <- function() {
  console_heartbeat_stop()
  console_hb_wanted <<- FALSE
  console_block_lines <<- 0L
  console_banner_n <<- 0L
  console_banner_lines <<- character(0)
  console_region_lines <<- 0L
  console_notices_above <<- 0L
  console_notices <<- character(0)
  console_status <<- "waiting"
  console_bar_open <<- FALSE
}

console_show_message <- function(msg) {
  msg <- paste(as.character(msg), collapse = " ")
  is_debug <- exists("opt") && isTRUE(opt$debug)
  is_verbose <- exists("opt") && isTRUE(opt$verbose)
  is_quiet <- exists("opt") && isTRUE(opt$quiet)
  if (isTRUE(grepl("\\[DEBUG\\]", msg))) {
    return(is_debug)
  }
  if (is_debug) {
    return(TRUE)
  }
  if (is_quiet) {
    return(isTRUE(grepl("^\\[(ERROR|WARN|FAIL)\\]", msg) || grepl("Analysis complete", msg)))
  }
  if (is_verbose) {
    return(TRUE)
  }
  isTRUE(grepl(
    paste(c(
      "^\\[(ERROR|WARN|FAIL)\\]",
      "^\\[NOLEAK\\].*(failed|Failed)",
      "Analysis complete"
    ), collapse = "|"),
    msg
  ))
}

log_msg <- function(msg, level = "INFO", write_immediately = TRUE, force_console = FALSE) {
  msg <- paste(as.character(msg), collapse = " ")
  timestamp <- format(Sys.time(), "[%Y-%m-%d %H:%M:%S]")
  elapsed_time <- as.numeric(Sys.time() - log_start_time, units = "secs")
  elapsed_str <- sprintf("[+%.1fs]", elapsed_time)
  log_entry <- paste(timestamp, elapsed_str, paste0("[", level, "]"), msg)

  show_on_screen <- isTRUE(force_console) || isTRUE(console_show_message(msg))
  if (show_on_screen) {
    keep_block <- exists("opt") && !isTRUE(opt$quiet) && !isTRUE(opt$verbose)
    if (keep_block) {
      console_notice_add(msg)
      if (isTRUE(console_live) && is.null(console_hb_pid)) {
        console_paint()
      }
    } else {
      console_close_bar()
      console_write(paste(format(Sys.time(), "[%H:%M:%S]"), msg), "\n")
    }
  }

  if (!is.null(log_file_path)) {
    if (write_immediately) {
      cat(log_entry, "\n", file = log_file_path, append = TRUE)
    } else {
      log_buffer <<- c(log_buffer, log_entry)
      if (length(log_buffer) >= 50) {
        flush_log_buffer()
      }
    }
  }
}

# Flush buffered log entries
flush_log_buffer <- function() {
  if (!is.null(log_file_path) && length(log_buffer) > 0) {
    cat(paste(log_buffer, collapse = "\n"), "\n", file = log_file_path, append = TRUE)
    log_buffer <<- character(0)
  }
}

# Enhanced verbose and debug messaging
verbose_msg <- function(msg) {
  # Suppress verbose messages in quiet mode
  if (exists("opt") && !is.null(opt$verbose) && opt$verbose && !isTRUE(opt$quiet)) {
    log_msg(paste("   [VERBOSE]", msg), level = "VERBOSE", write_immediately = FALSE)
  }
}

debug_msg <- function(msg) {
  if (exists("opt") && !is.null(opt$debug) && opt$debug) {
    log_msg(paste("   [DEBUG]", msg), level = "DEBUG", write_immediately = FALSE)
  }
}

log_file_operation <- function(operation, file_path, details = NULL) {
  file_info <- if (!is.null(details)) paste0(" (", details, ")") else ""
  safe_basename <- if (!is.null(file_path) && is.character(file_path)) basename(file_path) else "unknown_file"
  log_msg(paste("[DIR]", operation, ":", safe_basename, file_info), level = "FILE")
}

# Function to log analysis steps
log_analysis_step <- function(step_name, details = NULL) {
  detail_info <- if (!is.null(details)) paste0(" | ", details) else ""
  log_msg(paste("[ANALYSIS]", step_name, detail_info), level = "ANALYSIS")
}

# Function to log errors and warnings
log_error <- function(error_msg, context = NULL) {
  context_info <- if (!is.null(context)) paste0(" [Context: ", context, "]") else ""
  log_msg(paste("[ERROR]", error_msg, context_info), level = "ERROR")
}

log_warning <- function(warning_msg, context = NULL) {
  context_info <- if (!is.null(context)) paste0(" [Context: ", context, "]") else ""
  log_msg(paste("[WARN]", warning_msg, context_info), level = "WARNING")
}
# ================================================================================
# UNIVERSAL PLOT SAVING FUNCTION
# ================================================================================
save_plot_universal <- function(plot_obj, file_path, width = 10, height = 8,
                                formats = NULL, dpi = NULL) {
  # Get formats and DPI from global opt if not specified
  if (is.null(formats)) {
    if (exists("opt", envir = .GlobalEnv)) {
      opt_global <- get("opt", envir = .GlobalEnv)
      formats <- opt_global$plot_format
    } else {
      formats <- "png"
    }
  }

  if (is.null(dpi)) {
    if (exists("opt", envir = .GlobalEnv)) {
      opt_global <- get("opt", envir = .GlobalEnv)
      dpi <- opt_global$plot_dpi
    } else {
      dpi <- 300
    }
  }

  # Parse formats. A vector must not be compared as a single value.
  formats <- as.character(formats)
  if (length(formats) == 1L && !is.na(formats) && formats == "all") {
    formats <- c("png", "jpeg", "svg")
  } else {
    formats <- trimws(unlist(strsplit(formats, ",")))
  }

  saved_files <- list()
  base_path <- tools::file_path_sans_ext(file_path)

  for (format in formats) {
    format <- tolower(format)
    output_file <- paste0(base_path, ".", format)

    tryCatch(
      {
        if (format == "svg") {
          ggsave(output_file, plot_obj,
            width = width, height = height,
            device = "svg", dpi = dpi, bg = "white"
          )
          verbose_msg(paste("  Saved SVG (vector):", basename(output_file)))
        } else if (format == "png") {
          ggsave(output_file, plot_obj,
            width = width, height = height,
            device = "png", dpi = dpi, bg = "white"
          )
          verbose_msg(paste("  Saved PNG", paste0(dpi, "dpi:"), basename(output_file)))
        } else if (format == "jpeg" || format == "jpg") {
          output_file <- paste0(base_path, ".jpeg") # Normalize to .jpeg
          ggsave(output_file, plot_obj,
            width = width, height = height,
            device = "jpeg", dpi = dpi, quality = 95, bg = "white"
          )
          verbose_msg(paste("  Saved JPEG", paste0(dpi, "dpi:"), basename(output_file)))
        } else {
          log_warning(paste("Unknown plot format:", format, "- skipping"), "Plotting")
          next
        }
        saved_files[[format]] <- output_file
      },
      error = function(e) {
        log_warning(paste("Failed to save plot as", format, ":", e$message), "Plotting")
      }
    )
  }

  return(saved_files)
}

# ---------------------------
# MISSING HELPER FUNCTIONS - ADD THESE
# ---------------------------

# Function to check for completed analyses and filter region list
check_completed_analyses <- function(region_data, output_dir) {
  log_msg("[DEBUG] Checking for previously completed analyses...")

  completed_regions <- character(0)
  remaining_regions <- list()

  for (region_name in names(region_data)) {
    region_info <- region_data[[region_name]]
    reg_label <- region_info$label

    # Define expected output files for this region
    precomputed_matrix_file <- find_region_file(
      output_dir, reg_label, paste0("precomputed_methylation_matrix_", reg_label, ".rds")
    )
    dmr_summary_file <- find_region_file(
      output_dir, reg_label, paste0("dmr_summary_", reg_label, ".csv")
    )

    # Check if both critical files exist
    matrix_exists <- file.exists(precomputed_matrix_file)
    summary_exists <- file.exists(dmr_summary_file)

    if (matrix_exists && summary_exists) {
      completed_regions <- c(completed_regions, reg_label)
      verbose_msg(paste("[OK] Found completed analysis:", reg_label))
    } else {
      remaining_regions[[region_name]] <- region_info
      verbose_msg(paste("[NEXT] No previous analysis found for:", reg_label, "- will process"))
    }
  }

  return(list(
    completed = completed_regions,
    remaining = remaining_regions,
    total = length(region_data),
    completed_count = length(completed_regions),
    remaining_count = length(remaining_regions)
  ))
}

# Function to load and merge completed results
load_completed_results <- function(completed_regions, output_dir) {
  if (length(completed_regions) == 0) {
    return(data.frame())
  }

  log_msg("[DIR] Loading results from completed analyses...")
  all_results <- data.frame()

  # Look for existing results summary files
  possible_files <- c(
    file.path(output_dir, "report", "analysis_summary.csv"),
    file.path(output_dir, "analysis_summary.csv")
  )

  for (results_file in possible_files) {
    if (file.exists(results_file)) {
      tryCatch(
        {
          existing_results <- read.csv(results_file)
          region_results <- existing_results[existing_results$region %in% completed_regions, ]

          if (nrow(region_results) > 0) {
            all_results <- rbind(all_results, region_results)
          }
        },
        error = function(e) {
          verbose_msg(paste("[WARN] Could not load results from:", basename(results_file)))
        }
      )
    }
  }

  return(all_results)
}

# ---------------------------
# ORGANIZED OUTPUT DIRECTORY STRUCTURE
# ---------------------------

# Function to create organized directory structure
# Function to create organized directory structure
# Methylation tables for one window size live next to that window's models.
region_store <- function(output_dir, reg_label) {
  d <- file.path(output_dir, reg_label, "differential_methylation", "tables")
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  d
}

region_plots <- function(output_dir, reg_label) {
  d <- file.path(output_dir, reg_label, "differential_methylation", "plots")
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  d
}

# A table lives in tables/. Its figure belongs in the plots/ folder beside that tables/ folder.
region_plot_dir_for_table <- function(table_file) {
  home <- dirname(table_file)
  d <- if (basename(home) %in% c("tables", "results", "methylation")) {
    file.path(dirname(home), "plots")
  } else {
    home
  }
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  d
}

# A resumed run can still see files written by an older script.
find_region_file <- function(output_dir, reg_label, filename) {
  candidates <- c(
    file.path(output_dir, reg_label, "differential_methylation", "tables", filename),
    file.path(output_dir, reg_label, "results", filename),
    file.path(output_dir, reg_label, "methylation", filename),
    file.path(output_dir, "precomputed_data", filename),
    file.path(output_dir, "complete_dmr_datasets", filename),
    file.path(output_dir, filename)
  )
  hit <- candidates[file.exists(candidates)]
  if (length(hit) > 0L) hit[[1]] else candidates[[1]]
}

create_output_structure <- function(base_output_dir) {
  directories <- list(
    report = file.path(base_output_dir, "report"),
    log = file.path(base_output_dir, "log"),
    train_test_splits = file.path(base_output_dir, "train_and_test_animals")
  )

  log_msg("[DIR] Creating organized output directory structure...")

  for (dir_name in names(directories)) {
    dir_path <- directories[[dir_name]]
    dir.create(dir_path, recursive = TRUE, showWarnings = FALSE)
  }

  directories$unmatched_samples <- file.path(base_output_dir, "train_and_test_animals", "unmatched")

  writeLines(c(
    "How to read this folder",
    "",
    "Start with report/ANALYSIS_REPORT.html. It ranks every model.",
    "",
    "log/run_log.txt is the full record of the run.",
    "",
    "Each window size has its own folder.",
    "  differential_methylation/tables   which regions differ, and by how much",
    "  differential_methylation/plots    the Manhattan plot for that test",
    "",
    "Under a model, markers_40 means that model used 40 windows.",
    "model.rds is the trained model.",
    "  windows_in_this_model/tables   coordinates of those windows, and the methylation values",
    "  windows_in_this_model/plots    bar plot, heatmap, and group summary",
    "  predictions/tables             what the model said about animals it did not train on",
    "  predictions/plots              ROC curves, precision-recall curves, and the confusion matrix",
    "  repeated_splits/tables         accuracy on each split, and the call for every animal",
    "  repeated_splits/plots          Monte Carlo and nested figures. --no_leakage also compares the two marker lists",
    "    plots/monte_carlo            accuracy, sensitivity, specificity and AUC on each repeat",
    "    plots/nested                 nested cross-validation beside Monte Carlo, with a ROC curve per outer fold",
    "  random_forest/plots            only when the model is a random forest",
    "",
    "train_and_test_animals/ names the animals in each split.",
    "marker_selection_check/ appears when the windows were chosen again inside each training set.",
    "methylation_at_each_cpg/ appears when a profile of every CpG was requested."
  ), file.path(base_output_dir, "00_how_to_read.txt"))

  return(directories)
}

# =============================================================================
# CPG-LEVEL REPORT FUNCTIONS
# =============================================================================
# Extract individual CpG positions within DMRs for PCR primer design
# =============================================================================

# Above this many sample-by-CpG rows inside DMRs, the report keeps per-CpG
# means and leaves the exact AUC blank. It does not stack the whole genome.
CPG_REPORT_ROW_CAP <- 50000000

cpg_group_sums <- function(hits) {
  if (is.null(hits) || nrow(hits) < 1L) {
    return(NULL)
  }
  hits[, .(
    n = .N,
    n_ok = sum(!is.na(meth_pct)),
    sum_m = sum(meth_pct, na.rm = TRUE),
    sumsq = sum(meth_pct * meth_pct, na.rm = TRUE)
  ), by = .(dmr_number, dmr_id, dmr_start, dmr_end, chr, start, group)]
}

fold_cpg_group_sums <- function(acc, part) {
  if (is.null(part) || nrow(part) < 1L) {
    return(acc)
  }
  if (is.null(acc) || nrow(acc) < 1L) {
    return(part)
  }
  both <- data.table::rbindlist(list(acc, part), use.names = TRUE)
  both[, .(
    n = sum(as.numeric(n)),
    n_ok = sum(as.numeric(n_ok)),
    sum_m = sum(sum_m),
    sumsq = sum(sumsq)
  ), by = .(dmr_number, dmr_id, dmr_start, dmr_end, chr, start, group)]
}

new_cpg_collect_state <- function(row_cap = CPG_REPORT_ROW_CAP) {
  list(
    row_cap = as.numeric(row_cap),
    running_rows = 0,
    summary_only = FALSE,
    pieces = list(),
    sums = NULL,
    noticed = FALSE
  )
}

add_cpg_hits <- function(state, hits) {
  if (is.null(hits) || nrow(hits) < 1L) {
    return(state)
  }
  hit_n <- as.numeric(nrow(hits))
  if (!isTRUE(state$summary_only) && (state$running_rows + hit_n) > state$row_cap) {
    state$summary_only <- TRUE
    if (!isTRUE(state$noticed)) {
      log_msg(paste0(
        "[CPG REPORT] A table of every sample at every CpG inside these DMRs would pass ",
        format(state$row_cap, big.mark = ",", scientific = FALSE),
        " rows."
      ))
      log_msg("[CPG REPORT] The report will still be written from per-CpG means, with exact per-CpG AUC left blank.")
      log_msg("[CPG REPORT] Pass --cpg_report FALSE to skip this step. DMR tables and models are already saved.")
      state$noticed <- TRUE
    }
    if (length(state$pieces) > 0L) {
      state$sums <- fold_cpg_group_sums(
        state$sums,
        cpg_group_sums(data.table::rbindlist(state$pieces, use.names = TRUE))
      )
      state$pieces <- list()
      invisible(gc(verbose = FALSE))
    }
  }
  if (isTRUE(state$summary_only)) {
    state$sums <- fold_cpg_group_sums(state$sums, cpg_group_sums(hits))
  } else {
    state$pieces[[length(state$pieces) + 1L]] <- hits
    state$running_rows <- state$running_rows + hit_n
  }
  state
}

finish_cpg_collect <- function(state) {
  if (isTRUE(state$summary_only)) {
    if (is.null(state$sums) || nrow(state$sums) < 1L) {
      return(NULL)
    }
    return(list(summary_only = TRUE, rows = NULL, sums = state$sums))
  }
  if (length(state$pieces) < 1L) {
    return(NULL)
  }
  n_rows <- sum(vapply(state$pieces, function(x) as.numeric(nrow(x)), numeric(1)))
  if (!is.finite(n_rows) || n_rows > .Machine$integer.max) {
    stop(paste0(
      "[CPG REPORT] Stopped. The CpG table inside the DMRs has ",
      format(n_rows, big.mark = ",", scientific = FALSE),
      " rows, and R cannot bind a table that large. ",
      "Pass --cpg_report FALSE to skip this step. DMR tables and models are already saved."
    ))
  }
  list(
    summary_only = FALSE,
    rows = data.table::rbindlist(state$pieces, use.names = TRUE),
    sums = NULL
  )
}

welch_p_from_summaries <- function(n1, m1, s1, n2, m2, s2) {
  n1 <- as.numeric(n1)
  n2 <- as.numeric(n2)
  p <- rep(NA_real_, length(n1))
  ok <- n1 >= 2 & n2 >= 2 & is.finite(m1) & is.finite(m2) & is.finite(s1) & is.finite(s2)
  if (!any(ok)) {
    return(p)
  }
  v1 <- s1[ok]^2
  v2 <- s2[ok]^2
  se2 <- v1 / n1[ok] + v2 / n2[ok]
  good <- is.finite(se2) & se2 > 0
  p_ok <- rep(NA_real_, sum(ok))
  if (any(good)) {
    tstat <- (m1[ok][good] - m2[ok][good]) / sqrt(se2[good])
    df <- se2[good]^2 / (
      (v1[good] / n1[ok][good])^2 / (n1[ok][good] - 1) +
        (v2[good] / n2[ok][good])^2 / (n2[ok][good] - 1)
    )
    p_ok[good] <- 2 * stats::pt(-abs(tstat), df)
  }
  p[ok] <- p_ok
  p
}

cpg_stats_from_group_sums <- function(sums, group_names, positive_class, reference_class) {
  sums <- data.table::as.data.table(data.table::copy(sums))
  n_ok <- as.numeric(sums$n_ok)
  sum_m <- as.numeric(sums$sum_m)
  sumsq <- as.numeric(sums$sumsq)
  mean_g <- rep(NA_real_, length(n_ok))
  sd_g <- rep(NA_real_, length(n_ok))
  has_mean <- is.finite(n_ok) & n_ok > 0
  mean_g[has_mean] <- sum_m[has_mean] / n_ok[has_mean]
  has_sd <- is.finite(n_ok) & n_ok > 1
  var_g <- (sumsq[has_sd] - (sum_m[has_sd]^2) / n_ok[has_sd]) / (n_ok[has_sd] - 1)
  var_g[is.finite(var_g) & var_g < 0] <- 0
  sd_g[has_sd] <- sqrt(var_g)
  sums[, `:=`(mean_g = mean_g, sd_g = sd_g)]

  keys <- c("dmr_number", "dmr_id", "dmr_start", "dmr_end", "chr", "start")
  out <- unique(sums[, keys, with = FALSE])
  for (gn in group_names) {
    g <- sums[group == gn, c(keys, "n", "n_ok", "mean_g", "sd_g"), with = FALSE]
    if (nrow(g) < 1L) {
      next
    }
    data.table::setnames(
      g,
      c("n", "n_ok", "mean_g", "sd_g"),
      c(paste0("n__", gn), paste0("ok__", gn), paste0("meth_mean_", gn), paste0("meth_sd_", gn))
    )
    out <- g[out, on = keys]
  }
  for (gn in group_names) {
    n_col <- paste0("n__", gn)
    ok_col <- paste0("ok__", gn)
    mean_col <- paste0("meth_mean_", gn)
    sd_col <- paste0("meth_sd_", gn)
    if (!n_col %in% names(out)) {
      out[, (n_col) := 0]
      out[, (ok_col) := 0]
      out[, (mean_col) := NA_real_]
      out[, (sd_col) := NA_real_]
    }
    out[is.na(get(n_col)), (n_col) := 0]
    out[is.na(get(ok_col)), (ok_col) := 0]
    out[, (paste0("n_samples_", gn)) := as.integer(get(n_col))]
  }

  n_ref <- as.numeric(out[[paste0("n__", reference_class)]])
  n_pos <- as.numeric(out[[paste0("n__", positive_class)]])
  n_ok_ref <- as.numeric(out[[paste0("ok__", reference_class)]])
  n_ok_pos <- as.numeric(out[[paste0("ok__", positive_class)]])
  mean_ref <- out[[paste0("meth_mean_", reference_class)]]
  mean_pos <- out[[paste0("meth_mean_", positive_class)]]
  sd_ref <- out[[paste0("meth_sd_", reference_class)]]
  sd_pos <- out[[paste0("meth_sd_", positive_class)]]
  effect <- ifelse(!is.na(mean_ref) & !is.na(mean_pos), mean_pos - mean_ref, NA_real_)
  pooled <- sqrt(((n_ref - 1) * sd_ref^2 + (n_pos - 1) * sd_pos^2) / (n_ref + n_pos - 2))
  cohens <- ifelse(
    n_ref > 1 & n_pos > 1 & is.finite(sd_ref) & is.finite(sd_pos) &
      is.finite(pooled) & pooled > 0,
    effect / pooled,
    NA_real_
  )
  pvalue <- welch_p_from_summaries(n_ok_pos, mean_pos, sd_pos, n_ok_ref, mean_ref, sd_ref)
  out[, effect_size := effect]
  out[, cohens_d := cohens]
  out[, pvalue := pvalue]
  out[, single_cpg_auc := NA_real_]
  group_cols <- unlist(lapply(group_names, function(gn) {
    c(paste0("n_samples_", gn), paste0("meth_mean_", gn), paste0("meth_sd_", gn))
  }), use.names = FALSE)
  out[, c(keys, "effect_size", "cohens_d", "pvalue", "single_cpg_auc", group_cols), with = FALSE]
}

# Keep CpGs whose start sits inside a DMR. One sample is read at a time so
# the report does not hold every CpG from every sample at once.
# sample_source may be a methylRawList or a split manifest list.
low_memory_cpgs_in_dmrs <- function(sample_source, dmr_dt, sample_groups,
                                    scale_factors = NULL,
                                    keep_chroms = NULL,
                                    drop_chroms = NULL) {
  log_msg("[CPG REPORT] Reading one sample at a time and keeping CpGs inside DMRs")
  dmr_key <- data.table::data.table(
    chr = as.character(dmr_dt$chr),
    start = as.numeric(dmr_dt$start),
    end = as.numeric(dmr_dt$end),
    dmr_number = seq_len(nrow(dmr_dt)),
    dmr_id = as.character(dmr_dt$dmr_id),
    dmr_start = as.numeric(dmr_dt$start),
    dmr_end = as.numeric(dmr_dt$end)
  )
  data.table::setkey(dmr_key, chr, start, end)
  dmr_chrs <- unique(dmr_key$chr)
  is_split <- is.list(sample_source) && !is.null(sample_source$rel_path) &&
    !is.null(sample_source$sample_id)
  n <- if (is_split) length(sample_source$sample_id) else length(sample_source)
  if (is.null(scale_factors) || length(scale_factors) != n) {
    scale_factors <- rep(1, n)
  }
  state <- new_cpg_collect_state()
  for (i in seq_len(n)) {
    if (i %% 20 == 0 || i == n) {
      log_msg(paste("  Processing sample", i, "/", n))
    }
    if (is_split) {
      sample_obj <- read_methylsense_sample(sample_source, i)
      sample_obj <- scale_and_filter_sample_df(
        sample_obj,
        scale_factor = scale_factors[[i]],
        keep_chroms = keep_chroms,
        drop_chroms = drop_chroms
      )
      sample_data <- getData(sample_obj)
      rm(sample_obj)
    } else {
      sample_data <- getData(sample_source[[i]])
    }
    if (nrow(sample_data) < 1L) next
    cpg <- data.table::data.table(
      chr = as.character(sample_data$chr),
      start = as.numeric(sample_data$start),
      end = as.numeric(sample_data$start),
      cpg_end = as.numeric(sample_data$end),
      numCs = as.numeric(sample_data$numCs),
      numTs = as.numeric(sample_data$numTs)
    )
    cpg <- cpg[chr %in% dmr_chrs]
    if (nrow(cpg) < 1L) next
    data.table::setkey(cpg, chr, start, end)
    hits <- data.table::foverlaps(cpg, dmr_key, type = "within", nomatch = NULL)
    if (nrow(hits) < 1L) next
    hits[, meth_pct := numCs / (numCs + numTs) * 100]
    # foverlaps keeps the DMR start in `start` and the CpG start in `i.start`.
    state <- add_cpg_hits(state, hits[, .(
      chr,
      start = i.start,
      end = cpg_end,
      meth_pct,
      sample_id = i,
      group = sample_groups[[i]],
      dmr_number,
      dmr_id,
      dmr_start,
      dmr_end
    )])
    rm(sample_data, cpg, hits)
    if (i %% 5L == 0L) invisible(gc(verbose = FALSE))
  }
  finish_cpg_collect(state)
}

#' Extract CpG-level details from DMRs
#'
#' For each DMR, extract individual CpG positions and calculate per-CpG statistics
#' including methylation by group, effect size, and individual AUC.
#'
#' @param meth_list methylRawList object or list of methylRaw objects
#' @param dmr_df Data frame with DMR information (must have chr, start, end columns)
#' @param treatment_vector Numeric vector of treatment labels (0/1)
#' @param group_names Character vector of group names (length 2)
#' @return data.table with CpG-level statistics
extract_cpg_details <- function(meth_list, dmr_df, treatment_vector,
                                group_names = c("Control", "Case"),
                                positive_class = NULL, reference_class = NULL) {
  # Deduplicate DMRs if present (same chr, start, end)
  if (!inherits(dmr_df, "data.frame")) dmr_df <- as.data.frame(dmr_df)
  # Standardize column names if needed
  if ("seqnames" %in% colnames(dmr_df) && !"chr" %in% colnames(dmr_df)) {
    dmr_df$chr <- dmr_df$seqnames
  }

  if (all(c("chr", "start", "end") %in% names(dmr_df))) {
    dup_idx <- duplicated(dmr_df[, c("chr", "start", "end")])
    if (any(dup_idx)) {
      log_msg(paste("[RUN] Merged", sum(dup_idx), "DMRs chosen by more than one model"))
      dmr_df <- dmr_df[!dup_idx, ]
    }
  }
  rank_col <- intersect(c("qvalue", "pvalue"), names(dmr_df))
  if (length(rank_col) > 0) {
    effect_col <- intersect(c("abs_meth_difference", "meth_difference", "meth.diff"), names(dmr_df))
    tie_break <- if (length(effect_col) > 0) -abs(as.numeric(dmr_df[[effect_col[1]]])) else seq_len(nrow(dmr_df))
    dmr_df <- dmr_df[order(as.numeric(dmr_df[[rank_col[1]]]), tie_break), , drop = FALSE]
  }
  log_msg("================================================================================")
  log_msg("CPG-LEVEL REPORT")
  log_msg("CpGs are read one sample at a time, and only positions inside DMRs are kept.")
  log_msg("Pass --cpg_report FALSE to skip this step. DMR tables and models do not need it.")
  log_msg("================================================================================")

  start_time <- Sys.time()
  n_samples <- length(meth_list)
  n_dmrs <- nrow(dmr_df)

  log_msg(paste("  DMRs to analyse:", n_dmrs))
  log_msg(paste("  Samples:", n_samples))
  log_msg(paste("  Groups:", paste(group_names, collapse = " vs ")))

  log_msg("")
  log_msg("[STEP 1/4] Reading each sample and keeping CpGs that sit inside a DMR...")

  # Group labels travel with the samples. Numeric codes are accepted only
  # when they are already 0, 1, 2 in --group_names order.
  if (is.factor(treatment_vector)) {
    treatment_vector <- as.character(treatment_vector)
  }
  if (length(treatment_vector) != n_samples) {
    stop("[ERROR] The CpG report group labels do not match the number of samples")
  }
  if (is.character(treatment_vector)) {
    sample_groups <- treatment_vector
  } else {
    codes <- suppressWarnings(as.integer(treatment_vector))
    expected <- seq.int(0L, length(group_names) - 1L)
    if (any(is.na(codes)) || !all(unique(codes) %in% expected)) {
      stop("[ERROR] CpG report treatment codes are not 0, 1, 2 in --group_names order")
    }
    sample_groups <- group_names[codes + 1L]
  }
  if (is.null(positive_class) || is.null(reference_class) ||
    !positive_class %in% group_names || !reference_class %in% group_names ||
    identical(positive_class, reference_class)) {
    stop("[ERROR] The CpG report needs --positive_class and a different --reference_class")
  }
  unknown_groups <- setdiff(unique(sample_groups), group_names)
  if (length(unknown_groups) > 0L) {
    stop(paste("[ERROR] CpG report found groups that are not in --group_names:", paste(unknown_groups, collapse = ", ")))
  }

  dmr_dt <- data.table::as.data.table(dmr_df)
  dmr_dt$dmr_id <- paste0("chr", dmr_dt$chr, ":", dmr_dt$start, "-", dmr_dt$end)

  cpg_source <- meth_list
  cpg_scales <- NULL
  cpg_keep <- NULL
  cpg_drop <- NULL
  if (exists("MS_SPLIT_MODE") && isTRUE(MS_SPLIT_MODE) &&
      exists("MS_SPLIT_MANIFEST") && !is.null(MS_SPLIT_MANIFEST)) {
    cpg_source <- MS_SPLIT_MANIFEST
    cpg_scales <- if (exists("MS_SCALE_FACTORS")) MS_SCALE_FACTORS else NULL
    cpg_keep <- if (exists("MS_KEEP_CHROMS")) MS_KEEP_CHROMS else NULL
    cpg_drop <- if (exists("MS_DROP_CHROMS")) MS_DROP_CHROMS else NULL
  }
  collected <- low_memory_cpgs_in_dmrs(
    cpg_source, dmr_dt, sample_groups,
    scale_factors = cpg_scales,
    keep_chroms = cpg_keep,
    drop_chroms = cpg_drop
  )
  if (is.null(collected)) {
    log_msg("[WARN] No CpGs found within DMR regions!")
    return(NULL)
  }

  log_msg("")
  log_msg("[STEP 3/4] Calculating per-CpG statistics...")

  if (isTRUE(collected$summary_only)) {
    log_msg(paste(
      "  CpG group rows summarised:",
      format(nrow(collected$sums), big.mark = ",", scientific = FALSE)
    ))
    cpg_stats <- cpg_stats_from_group_sums(
      collected$sums, group_names, positive_class, reference_class
    )
  } else {
  cpgs_filtered <- collected$rows
  log_msg(paste("  CpGs within DMRs:", format(nrow(cpgs_filtered), big.mark = ",")))

  cpg_stats <- cpgs_filtered[,
    {
      # Calculate stats for each group dynamically
      group_stats <- lapply(group_names, function(gn) {
        meth_vals <- meth_pct[group == gn]
        list(
          n = length(meth_vals),
          mean = if (length(meth_vals) > 0) mean(meth_vals, na.rm = TRUE) else NA_real_,
          sd = if (length(meth_vals) > 1) sd(meth_vals, na.rm = TRUE) else NA_real_
        )
      })
      names(group_stats) <- group_names

      # The CpG difference is the positive class minus the reference class.
      # Other groups stay in the profile and are not part of this contrast.
      meth_ref <- meth_pct[group == reference_class]
      meth_pos <- meth_pct[group == positive_class]
      mean_ref <- group_stats[[reference_class]]$mean
      mean_pos <- group_stats[[positive_class]]$mean
      sd_ref <- group_stats[[reference_class]]$sd
      sd_pos <- group_stats[[positive_class]]$sd

      effect_size <- if (!is.na(mean_ref) && !is.na(mean_pos)) mean_pos - mean_ref else NA_real_

      cohens_d <- tryCatch(
        {
          if (length(meth_ref) > 1 && length(meth_pos) > 1 && !is.na(sd_ref) && !is.na(sd_pos)) {
            pooled_sd <- sqrt(((length(meth_ref) - 1) * sd_ref^2 + (length(meth_pos) - 1) * sd_pos^2) /
              (length(meth_ref) + length(meth_pos) - 2))
            if (!is.na(pooled_sd) && pooled_sd > 0) effect_size / pooled_sd else NA_real_
          } else {
            NA_real_
          }
        },
        error = function(e) NA_real_
      )

      pvalue <- tryCatch(
        {
          if (length(meth_ref) >= 2 && length(meth_pos) >= 2) {
            as.numeric(t.test(meth_pos, meth_ref)$p.value)
          } else {
            NA_real_
          }
        },
        error = function(e) NA_real_
      )

      # Directed AUC. Values above 0.5 mean the positive class is higher.
      auc <- tryCatch(
        {
          if (length(meth_ref) >= 2 && length(meth_pos) >= 2) {
            n1 <- length(meth_pos)
            n0 <- length(meth_ref)
            greater_count <- sum(outer(meth_pos, meth_ref, function(a, b) {
              ifelse(a > b, 1, ifelse(a == b, 0.5, 0))
            }))
            as.numeric(greater_count / (n1 * n0))
          } else {
            NA_real_
          }
        },
        error = function(e) NA_real_
      )

      # Build output dynamically for all groups
      result <- list(
        effect_size = as.numeric(effect_size),
        cohens_d = as.numeric(cohens_d),
        pvalue = as.numeric(pvalue),
        single_cpg_auc = as.numeric(auc)
      )

      # Add per-group stats
      for (gn in group_names) {
        result[[paste0("n_samples_", gn)]] <- as.integer(group_stats[[gn]]$n)
        result[[paste0("meth_mean_", gn)]] <- as.numeric(group_stats[[gn]]$mean)
        result[[paste0("meth_sd_", gn)]] <- as.numeric(group_stats[[gn]]$sd)
      }

      result
    },
    by = .(dmr_number, dmr_id, dmr_start, dmr_end, chr, start)
  ]
  }


  # Step 4: Calculate distance to next CpG
  log_msg("")
  log_msg("[STEP 4/4] Calculating inter-CpG distances...")

  data.table::setorder(cpg_stats, dmr_id, chr, start)
  cpg_stats[, cpg_index := seq_len(.N), by = dmr_id]
  cpg_stats[, dist_to_next := c(diff(start), NA), by = dmr_id]

  end_time <- Sys.time()
  elapsed <- round(as.numeric(end_time - start_time, units = "mins"), 1)

  log_msg("")
  log_msg("================================================================================")
  log_msg("CpG-level extraction complete")
  log_msg(paste("  Unique CpG positions:", nrow(cpg_stats)))
  log_msg(paste("  DMRs with CpG data:", length(unique(cpg_stats$dmr_id))))
  log_msg(paste("  Elapsed time:", elapsed, "minutes"))
  log_msg("================================================================================")

  return(cpg_stats)
}


#' Generate CpG-level TSV report
generate_cpg_tsv <- function(cpg_stats, output_dir) {
  if (is.null(cpg_stats) || nrow(cpg_stats) == 0) {
    log_msg("[WARN] No CpG data to write")
    return(NULL)
  }

  output_file <- file.path(output_dir, "cpg_level_dmr_report.tsv")
  data.table::fwrite(cpg_stats, output_file, sep = "\t")
  log_msg(paste("[CpG] Saved TSV report:", basename(output_file)))

  return(output_file)
}


#' Generate Manhattan-style plot for CpG data
generate_cpg_manhattan <- function(cpg_stats, output_dir, plot_formats = c("jpeg")) {
  if (is.null(cpg_stats) || nrow(cpg_stats) == 0) {
    log_msg("[WARN] No CpG data for Manhattan plot")
    return(NULL)
  }

  log_msg("[CpG] Generating Manhattan plot...")

  plot_data <- data.table::copy(cpg_stats)
  
  # Use signed effect size (methylation difference) - shows both hyper and hypo
  plot_data[, meth_diff := effect_size]
  plot_data[is.na(meth_diff), meth_diff := 0]
  
  # Add direction for coloring
  plot_data[, direction := ifelse(meth_diff >= 0, "Hypermethylated", "Hypomethylated")]

  chr_order <- gtools::mixedsort(unique(plot_data$chr))
  plot_data$chr <- factor(plot_data$chr, levels = chr_order)

  chr_lengths <- plot_data[, .(chr_len = max(start)), by = chr]
  chr_lengths <- chr_lengths[match(chr_order, chr_lengths$chr)]
  chr_lengths[, cum_len := cumsum(as.numeric(chr_len)) - chr_len]

  plot_data <- merge(plot_data, chr_lengths[, .(chr, cum_len)], by = "chr")
  plot_data[, bp_cum := start + cum_len]

  # Color by direction (hyper = red, hypo = blue)
  direction_colors <- c("Hypermethylated" = METHYLSENSE_COLORS$Hyper, "Hypomethylated" = METHYLSENSE_COLORS$Hypo)

  p <- ggplot2::ggplot(plot_data, ggplot2::aes(x = bp_cum, y = meth_diff, color = direction)) +
    ggplot2::geom_point(alpha = 0.7, size = 1.5) +
    ggplot2::scale_color_manual(values = direction_colors, name = "Direction") +
    ggplot2::scale_x_continuous(
      breaks = chr_lengths$cum_len + chr_lengths$chr_len / 2,
      labels = chr_order, expand = c(0.01, 0)
    ) +
    ggplot2::geom_hline(yintercept = 0, color = "black", linetype = "solid", linewidth = 0.5) +
    ggplot2::geom_hline(yintercept = c(-10, 10), color = "gray50", linetype = "dashed", alpha = 0.7) +
    ggplot2::geom_hline(yintercept = c(-20, 20), color = "gray30", linetype = "dashed", alpha = 0.7) +
    ggplot2::labs(
      title = "CpG-level methylation difference",
      subtitle = paste("DMR CpGs:", nrow(plot_data), "| Dashed lines: ±10%, ±20% methylation difference"),
      x = "Chromosome", y = "Methylation difference (%)"
    ) +
    theme_methylsense() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, size = 8),
      plot.title = ggplot2::element_text(hjust = 0.5, face = "bold"),
      plot.subtitle = ggplot2::element_text(hjust = 0.5, size = 9),
      legend.position = "top"
    )

  for (fmt in plot_formats) {
    output_file <- file.path(output_dir, paste0("cpg_manhattan_plot.", fmt))
    ggplot2::ggsave(output_file, p, width = 14, height = 6, dpi = 300, bg = "white")
  }

  log_msg(paste("[CpG] Saved Manhattan plot in formats:", paste(plot_formats, collapse = ", ")))
  return(invisible(NULL))
}


#' Generate Genome-Wide Manhattan Plot for ALL DMRs
#'
#' Plots -log10(q-value) for all DMRs identified from the supplied windows.
#'
#' @param all_dmrs_path Path to ALL_DMRs.csv file
#' @param output_dir Directory to save the plot
#' @param plot_formats Vector of formats to save (png, svg)
generate_dmr_manhattan <- function(all_dmrs_path, output_dir, plot_formats = c("png")) {
  if (!file.exists(all_dmrs_path)) {
    log_msg("[WARN] ALL_DMRs.csv not found, skipping DMR Manhattan plot")
    return(NULL)
  }

  log_msg("================================================================================")
  log_msg("Generating genome-wide DMR Manhattan plot")

  dmrs <- read.csv(all_dmrs_path, stringsAsFactors = FALSE)

  if (nrow(dmrs) == 0) {
    log_msg("[WARN] ALL_DMRs.csv is empty")
    return(NULL)
  }

  # Identify p/q value column
  # Prioritize: qvalue > q-value > adj.P.Val > pvalue > p-value
  col_map <- c("qvalue", "q-value", "adj.P.Val", "pvalue", "p-value", "MWU_p_val", "p_val")
  p_col <- NULL
  for (cname in col_map) {
    if (cname %in% colnames(dmrs)) {
      p_col <- cname
      break
    }
  }

  if (is.null(p_col)) {
    log_msg("[WARN] No p-value/q-value column found in ALL_DMRs.csv")
    return(NULL)
  }

  log_msg(paste0("[Plot] Using column '", p_col, "' for Manhattan plot"))

  # Detect chromosome column name (could be 'chr' or 'scaffold')
  chr_col <- NULL
  if ("chr" %in% colnames(dmrs)) {
    chr_col <- "chr"
  } else if ("scaffold" %in% colnames(dmrs)) {
    chr_col <- "scaffold"
  } else {
    log_msg("[WARN] No chr/scaffold column found in ALL_DMRs.csv")
    return(NULL)
  }

  log_msg(paste0("[Plot] Using chromosome column: '", chr_col, "'"))

  # Prepare plot data
  plot_data <- dmrs[, c(chr_col, "start", p_col)]
  colnames(plot_data) <- c("chr", "start", "p_raw")

  # Clean p-values
  plot_data$p_raw <- as.numeric(as.character(plot_data$p_raw))
  plot_data <- plot_data[!is.na(plot_data$p_raw), ]

  plot_data$neglog10p <- -log10(plot_data$p_raw + 1e-300)
  plot_data$neglog10p[is.infinite(plot_data$neglog10p)] <- 300 # Cap at 300

  # Sort chromosomes
  # Handle "chr" prefix if mixed
  plot_data$chr_num <- gsub("chr", "", plot_data$chr)
  # Try to convert to numeric for sorting
  chr_order <- unique(plot_data$chr)
  tryCatch({
    suppressWarnings(
      chr_order <- chr_order[order(as.numeric(gsub("[^0-9]", "", chr_order)))]
    )
  })

  plot_data$chr <- factor(plot_data$chr, levels = chr_order)

  # Calculate cumulative position
  # Infer chromosome lengths from max end position per chr
  chr_lengths <- aggregate(start ~ chr, data = plot_data, max)
  colnames(chr_lengths)[2] <- "chr_len"
  chr_lengths <- chr_lengths[match(chr_order, chr_lengths$chr), ]

  # Add buffer to length to separate chromosomes visually
  chr_lengths$chr_len <- chr_lengths$chr_len * 1.05

  chr_lengths$cum_len <- cumsum(as.numeric(chr_lengths$chr_len)) - chr_lengths$chr_len

  plot_data <- merge(plot_data, chr_lengths[, c("chr", "cum_len")], by = "chr")
  plot_data$bp_cum <- plot_data$start + plot_data$cum_len

  # Colors
  chr_colors <- rep(c("#1f77b4", "#aec7e8"), length.out = length(chr_order))
  names(chr_colors) <- chr_order

  # Plot
  p <- ggplot2::ggplot(plot_data, ggplot2::aes(x = bp_cum, y = neglog10p, color = chr)) +
    ggplot2::geom_point(alpha = 0.8, size = 1.8) +
    ggplot2::scale_color_manual(values = chr_colors, guide = "none") +
    ggplot2::scale_x_continuous(
      breaks = chr_lengths$cum_len + chr_lengths$chr_len / 2,
      labels = chr_order, expand = c(0.01, 0)
    ) +
    ggplot2::geom_hline(yintercept = -log10(0.05), color = "red", linetype = "dashed", alpha = 0.7) +
    ggplot2::geom_hline(yintercept = -log10(0.01), color = "darkred", linetype = "dashed", alpha = 0.7) +
    ggplot2::labs(
      title = "Genome-wide DMR significance",
      subtitle = paste("Total DMRs:", nrow(plot_data), "| Red lines: FDR 0.05, 0.01"),
      x = "Chromosome",
      y = ifelse(p_col %in% c("qvalue", "q-value", "adj.P.Val"), expression(-log[10](FDR)), expression(-log[10](p - value)))
    ) +
    theme_methylsense() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, size = 8),
      plot.title = ggplot2::element_text(hjust = 0.5, face = "bold"),
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.minor.x = ggplot2::element_blank()
    )

  for (fmt in plot_formats) {
    output_file <- file.path(output_dir, paste0("all_dmrs_manhattan.", fmt))
    ggplot2::ggsave(output_file, p, width = 14, height = 7, dpi = 300)
  }

  log_msg("[Plot] Saved Genome-Wide DMR Manhattan plot")
  log_msg("================================================================================")
  return(invisible(NULL))
}

#' Resolve group colours for CpG profile plots (same logic as the rest of the pipeline).
#'
#' Order matches \code{group_names}. Uses, in order: \code{--group_colors};
#' \code{treatment_processed$group_colors}; global \code{group_colors_list};
#' \code{analysis_settings.txt} line \code{Group colors:}; else MethylSense palette
#' (Control / Suspected / Infected keywords).
#'
#' @param group_names Character vector in display order (e.g. from \code{--group_names}).
#' @param output_dir Analysis output directory containing \code{analysis_settings.txt}.
#' @param opt_group_colors Raw \code{--group_colors} string or NULL.
#' @return Character vector of hex colours, length \code{length(group_names)}.
resolve_cpg_group_colors <- function(group_names, output_dir, opt_group_colors = NULL) {
  group_names <- trimws(as.character(group_names))
  n <- length(group_names)
  if (n < 1) {
    return(NULL)
  }

  fill_methylsense_by_name <- function(gnames) {
    unname(methylsense_group_colours(gnames))
  }

  if (!is.null(opt_group_colors) && nzchar(as.character(opt_group_colors))) {
    cols <- trimws(strsplit(as.character(opt_group_colors), ",")[[1]])
    if (length(cols) >= n) {
      return(cols[seq_len(n)])
    }
  }

  if (exists("treatment_processed", envir = .GlobalEnv)) {
    tp <- get("treatment_processed", envir = .GlobalEnv)
    if (!is.null(tp$group_colors) && length(tp$group_colors) > 0) {
      gc <- tp$group_colors
      if (!is.null(names(gc)) && any(nzchar(names(gc)))) {
        resolved <- unname(gc[group_names])
        if (any(is.na(resolved))) {
          fb <- fill_methylsense_by_name(group_names[is.na(resolved)])
          resolved[is.na(resolved)] <- fb
        }
        return(resolved)
      }
      if (is.null(names(gc)) && length(gc) >= n) {
        return(as.character(gc[seq_len(n)]))
      }
    }
  }

  if (exists("group_colors_list", envir = .GlobalEnv)) {
    gcl <- get("group_colors_list", envir = .GlobalEnv)
    if (!is.null(gcl) && length(gcl) > 0 && !is.null(names(gcl)) && all(group_names %in% names(gcl))) {
      return(unname(gcl[group_names]))
    }
  }

  settings_path <- file.path(output_dir, "report", "analysis_settings.txt")
  if (!file.exists(settings_path)) settings_path <- file.path(output_dir, "analysis_settings.txt")
  if (file.exists(settings_path)) {
    lines <- readLines(settings_path, warn = FALSE)
    idx <- grep("Group colors:", lines, fixed = TRUE)
    if (length(idx) > 0) {
      val <- trimws(sub("^[^:]*:\\s*", "", lines[idx[1]]))
      if (nzchar(val) && !grepl("^\\(", val)) {
        cols <- trimws(strsplit(val, ",")[[1]])
        cols <- cols[nzchar(cols)]
        if (length(cols) >= n) {
          return(cols[seq_len(n)])
        }
      }
    }
  }

  fill_methylsense_by_name(group_names)
}


#' Generate paired bar chart for CpG methylation in a DMR
#' Shows side-by-side bars for each CpG with error bars, plus difference inset
#' Now supports any number of groups (2+)
#' @param cpg_stats Data frame with CpG statistics
#' @param target_dmr_id DMR identifier to plot
#' @param dmr_number Numeric rank of DMR (for labeling)
#' @param output_dir Output directory
#' @param group_names Character vector of group names (any length >= 2)
#' @param group_colors Character vector of group colors (optional)
#' @param plot_formats Vector of output formats
generate_cpg_barplot <- function(cpg_stats, target_dmr_id, dmr_number, output_dir, group_names,
                                 group_colors = NULL, plot_formats = c("jpeg"), gtf_file = NULL,
                                 max_cpgs = 200, positive_class = NULL, reference_class = NULL) {
  # Filter data for this specific DMR - use which() for reliable filtering
  filter_idx <- which(cpg_stats$dmr_id == target_dmr_id)
  dmr_data <- cpg_stats[filter_idx, ]

  if (nrow(dmr_data) == 0) {
    return(NULL)
  }

  # Sort by position first (needed for subsampling)
  dmr_data <- dmr_data[order(dmr_data$start), ]
  original_n_cpgs <- nrow(dmr_data)
  
  # SUBSAMPLE FOR LARGE DMRs: Pick evenly-spaced CpGs to preserve spatial distribution
  if (nrow(dmr_data) > max_cpgs) {
    subsample_idx <- round(seq(1, nrow(dmr_data), length.out = max_cpgs))
    dmr_data <- dmr_data[subsample_idx, ]
    log_msg(paste("[INFO] Subsampled DMR", target_dmr_id, "from", original_n_cpgs, "to", nrow(dmr_data), "CpGs for plotting"))
  }
  
  # Assign sequential indices after potential subsampling
  dmr_data$cpg_num <- seq_len(nrow(dmr_data))
  n_cpgs <- nrow(dmr_data)

  n_groups <- length(group_names)

  # Default colours: MethylSense palette (not generic ColorBrewer blue/red/green)
  if (is.null(group_colors) || length(group_colors) < n_groups) {
    group_colors <- unname(methylsense_group_colours(group_names))
  }

  # Create long-format data for all groups dynamically
  bar_data_list <- lapply(seq_along(group_names), function(g) {
    gn <- group_names[g]
    mean_col <- paste0("meth_mean_", gn)
    sd_col <- paste0("meth_sd_", gn)

    data.frame(
      cpg_num = dmr_data$cpg_num,
      cpg_label = paste0("CpG", dmr_data$cpg_num),
      group = gn,
      meth = if (mean_col %in% names(dmr_data)) dmr_data[[mean_col]] else rep(NA, n_cpgs),
      sd = if (sd_col %in% names(dmr_data)) dmr_data[[sd_col]] else rep(0, n_cpgs)
    )
  })
  bar_data <- do.call(rbind, bar_data_list)
  bar_data$sd[is.na(bar_data$sd)] <- 0
  bar_data$group <- factor(bar_data$group, levels = group_names)
  bar_data$ymin <- pmax(0, bar_data$meth - bar_data$sd)
  bar_data$ymax <- pmin(100, bar_data$meth + bar_data$sd)
  bad_ribbon <- !is.na(bar_data$ymin) & !is.na(bar_data$ymax) & bar_data$ymin > bar_data$ymax
  bar_data$ymin[bad_ribbon] <- bar_data$ymax[bad_ribbon]

  if (is.null(positive_class) || is.null(reference_class) ||
    !positive_class %in% group_names || !reference_class %in% group_names) {
    stop("[ERROR] The CpG profile difference needs --positive_class and --reference_class")
  }
  mean_col_pos <- paste0("meth_mean_", positive_class)
  mean_col_ref <- paste0("meth_mean_", reference_class)
  if (!mean_col_pos %in% names(dmr_data) || !mean_col_ref %in% names(dmr_data)) {
    stop(paste("[ERROR] CpG table is missing the mean for", positive_class, "or", reference_class))
  }
  diff_values <- dmr_data[[mean_col_pos]] - dmr_data[[mean_col_ref]]
  if (length(diff_values) != nrow(dmr_data)) {
    stop("[ERROR] The CpG difference does not have one value per CpG")
  }
  diff_data <- data.frame(
    cpg_num = dmr_data$cpg_num,
    cpg_label = paste0("CpG", dmr_data$cpg_num),
    diff = diff_values,
    direction = ifelse(is.na(diff_values), NA_character_,
      ifelse(diff_values > 0, "Hyper", ifelse(diff_values < 0, "Hypo", "No difference"))
    )
  )
  diff_data <- diff_data[!is.na(diff_data$diff), ]

  chr <- unique(dmr_data$chr)[1]
  dmr_start <- unique(dmr_data$dmr_start)[1]
  dmr_end <- unique(dmr_data$dmr_end)[1]
  n_cpgs <- nrow(dmr_data)
  mean_effect <- round(mean(dmr_data$effect_size, na.rm = TRUE), 1)
  mean_auc <- if (all(is.na(dmr_data$single_cpg_auc))) {
    "not calculated"
  } else {
    round(mean(dmr_data$single_cpg_auc, na.rm = TRUE), 2)
  }

  # Main line plot (MethylArtist style)
  # Use color for lines/points and fill for ribbons
  p_lines <- ggplot2::ggplot(bar_data, ggplot2::aes(x = cpg_num, y = meth, color = group, fill = group)) +
    # Ribbon for confidence interval (SD)
    ggplot2::geom_ribbon(
      ggplot2::aes(ymin = ymin, ymax = ymax),
      alpha = 0.25, color = NA
    ) +
    # Connecting lines between CpGs
    ggplot2::geom_line(linewidth = 1.2) +
    # Points at each CpG
    ggplot2::geom_point(size = 1.5, shape = 21, stroke = 0.6) +
    ggplot2::scale_color_manual(values = setNames(group_colors, group_names)) +
    ggplot2::scale_fill_manual(values = setNames(group_colors, group_names)) +
    ggplot2::scale_x_continuous(
      breaks = seq_len(n_cpgs), labels = seq_len(n_cpgs),
      limits = c(0.5, n_cpgs + 0.5), expand = c(0.02, 0)
    ) +
    ggplot2::scale_y_continuous(limits = c(0, 105), breaks = seq(0, 100, 25)) +
    ggplot2::labs(
      x = "CpG number", y = "Methylation (%) \u00B1 SD", colour = "Group", fill = "Group"
    ) +
    theme_methylsense() +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.background = ggplot2::element_rect(fill = "white", color = NA),
      plot.background = ggplot2::element_rect(fill = "white", color = NA),
      axis.text.x = ggplot2::element_text(size = 8)
    )

  # Difference plot (inset)
  p_diff <- ggplot2::ggplot(diff_data, ggplot2::aes(x = cpg_num, y = diff, fill = direction)) +
    ggplot2::geom_bar(stat = "identity", width = 0.6) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
    ggplot2::scale_fill_manual(
      values = c("Hyper" = METHYLSENSE_COLORS$Hyper, "Hypo" = METHYLSENSE_COLORS$Hypo, "No difference" = METHYLSENSE_COLORS$Neutral)
    ) +
    ggplot2::scale_x_continuous(
      breaks = seq_len(n_cpgs), labels = paste0("", seq_len(n_cpgs)),
      limits = c(0.5, n_cpgs + 0.5), expand = c(0.02, 0)
    ) +
    ggplot2::labs(
      x = NULL, y = "Meth diff (%)",
      fill = paste(positive_class, "minus", reference_class)
    ) +
    theme_methylsense() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_blank(),
      axis.title.y = ggplot2::element_text(size = 9),
      panel.grid.minor = ggplot2::element_blank(),
      panel.background = ggplot2::element_rect(fill = "white", color = NA),
      plot.background = ggplot2::element_rect(fill = "white", color = NA)
    )

  legend_top <- ggplot2::theme(
    legend.position = "top",
    legend.direction = "horizontal",
    legend.key.size = ggplot2::unit(0.45, "cm")
  )
  p_lines <- p_lines + legend_top
  p_diff <- p_diff + legend_top
  p_links <- create_genomic_ruler_plot(chr, dmr_start, dmr_end, dmr_data$start, n_cpgs, part = "links")
  p_ruler <- create_genomic_ruler_plot(chr, dmr_start, dmr_end, dmr_data$start, n_cpgs, part = "axis")

  # Combine plots - optionally add gene annotation panel
  if (!is.null(gtf_file) && file.exists(gtf_file)) {
    # Parse GTF for this region
    gtf_data <- parse_gtf_region(gtf_file, chr, dmr_start, dmr_end)
    p_genes <- create_gene_track_plot(gtf_data, dmr_start, dmr_end, n_cpgs, gtf_file)
    combined <- patchwork::wrap_plots(p_lines, p_diff, p_links, p_genes, p_ruler,
      ncol = 1, heights = c(3, 1, 0.35, 0.8, 0.3)
    )
    plot_height <- 9
  } else {
    combined <- patchwork::wrap_plots(p_lines, p_diff, p_links, p_ruler,
      ncol = 1, heights = c(3, 1, 0.35, 0.3)
    )
    plot_height <- 7.5
  }
  # patchwork before 1.3.0 fails while collecting guides with current ggplot2.
  # Those runs keep each legend on its own panel.
  if (utils::packageVersion("patchwork") >= "1.3.0") {
    combined <- combined + patchwork::plot_layout(guides = "collect")
  }
  combined <- combined +
    patchwork::plot_annotation(
      title = paste0("DMR #", dmr_number, ": CpG methylation profile"),
      subtitle = paste0(
        "chr", chr, ":", format(dmr_start, big.mark = ","), "-", format(dmr_end, big.mark = ","),
        " | ", n_cpgs, " CpGs | ", positive_class, " minus ", reference_class, ": ",
        mean_effect, "% | AUC: ", mean_auc
      )
    )

  # Save
  safe_dmr_id <- gsub(":", "_", target_dmr_id)
  filename_base <- sprintf("DMR_%03d_%s_cpg_profile", dmr_number, safe_dmr_id)

  for (fmt in plot_formats) {
    output_file <- file.path(output_dir, paste0(filename_base, ".", fmt))
    plot_width <- min(20, max(8, n_cpgs * 0.4 + 2)) # Cap at 20 inches
    ggplot2::ggsave(output_file, combined, width = plot_width, height = plot_height, dpi = 300, bg = "white")
  }

  return(combined)
}

# Keep old function name as alias for backwards compatibility
generate_cpg_lollipop <- generate_cpg_barplot


#' Export DMRs as UCSC browser-compatible BED file
export_ucsc_bed <- function(dmr_df, output_file,
                            track_name = "MethylSense_DMRs",
                            track_description = "Differentially Methylated Regions") {
  log_msg("[BED] Exporting DMRs to UCSC browser format...")
  log_msg(paste("  Output:", output_file))

  # Handle effect_size column - may be called meth.diff or effect_size
  if ("effect_size" %in% names(dmr_df)) {
    effect_vals <- as.numeric(dmr_df$effect_size)
  } else if ("meth.diff" %in% names(dmr_df)) {
    effect_vals <- as.numeric(dmr_df$meth.diff)
  } else if ("meth_difference" %in% names(dmr_df)) {
    effect_vals <- as.numeric(dmr_df$meth_difference)
  } else {
    effect_vals <- rep(0, nrow(dmr_df))
    log_msg("  [WARN] No effect_size column found, using 0")
  }
  effect_vals[is.na(effect_vals)] <- 0 # Replace NAs

  bed_data <- data.frame(
    chrom = paste0("chr", gsub("^chr", "", dmr_df$chr)),
    chromStart = as.integer(dmr_df$start - 1),
    chromEnd = as.integer(dmr_df$end),
    name = if ("dmr_id" %in% names(dmr_df)) dmr_df$dmr_id else paste0("DMR_", seq_len(nrow(dmr_df))),
    score = pmin(1000, pmax(0, round(abs(effect_vals) * 10))),
    strand = ".",
    thickStart = as.integer(dmr_df$start - 1),
    thickEnd = as.integer(dmr_df$end),
    itemRgb = ifelse(effect_vals > 0, "255,0,0", "0,0,255")
  )

  track_header <- paste0(
    "track name=\"", track_name, "\" ",
    "description=\"", track_description, "\" ",
    "visibility=2 itemRgb=\"On\""
  )

  writeLines(track_header, output_file)
  write.table(bed_data, output_file,
    sep = "\t", quote = FALSE,
    row.names = FALSE, col.names = FALSE, append = TRUE
  )

  log_msg(paste("  Exported", nrow(bed_data), "DMRs to BED format"))
  return(output_file)
}


#' Parse GTF file and extract features overlapping a region
parse_gtf_region <- function(gtf_file, chr, start, end) {
  if (!file.exists(gtf_file)) {
    warning(paste("GTF file not found:", gtf_file))
    return(NULL)
  }

  gtf <- tryCatch(
    {
      gtf_lines <- readLines(gtf_file)
      gtf_lines <- gtf_lines[!grepl("^#", gtf_lines)]

      gtf_data <- data.table::fread(
        text = gtf_lines, sep = "\t", header = FALSE,
        col.names = c(
          "chr", "source", "feature", "start", "end",
          "score", "strand", "frame", "attribute"
        )
      )
      # Keep ALL features from GTF (removed filtering to gene/exon/CDS/transcript only)
      # This allows regulatory elements, EMARs, etc. to be displayed
      gtf_data
    },
    error = function(e) {
      warning(paste("Error reading GTF:", e$message))
      return(NULL)
    }
  )

  if (is.null(gtf) || nrow(gtf) == 0) {
    return(NULL)
  }

  target_chr <- gsub("^chr", "", as.character(chr))
  gtf$chr_norm <- gsub("^chr", "", as.character(gtf$chr))

  ov <- function(g, tchr, s, e) {
    g[ g$chr_norm == tchr &
      as.numeric(g$start) <= e &
      as.numeric(g$end) >= s, , drop = FALSE]
  }

  gtf_overlap <- ov(gtf, target_chr, start, end)
  # Alternate naming (e.g. DMR "1" vs GTF "chr1" already normalised; try chrM/MT)
  if (nrow(gtf_overlap) == 0 && target_chr %in% c("M", "MT")) {
    gtf_overlap <- ov(gtf, ifelse(target_chr == "M", "MT", "M"), start, end)
  }
  if (nrow(gtf_overlap) == 0) {
    return(NULL)
  }

  # Extract gene names from attributes (supports both GTF and GFF3 formats)
  gtf_overlap$gene_name <- sapply(gtf_overlap$attribute, function(attr) {
    # Try GTF format: gene_name "value"
    match <- regmatches(attr, regexpr('gene_name "([^"]+)"', attr))
    if (length(match) > 0) {
      return(gsub('gene_name "|"', "", match))
    }
    # Try GFF3 format: Name=value
    match2 <- regmatches(attr, regexpr("Name=([^;]+)", attr))
    if (length(match2) > 0) {
      return(gsub("Name=", "", match2))
    }
    # Try gene_id as fallback
    match3 <- regmatches(attr, regexpr('gene_id "([^"]+)"', attr))
    if (length(match3) > 0) {
      return(gsub('gene_id "|"', "", match3))
    }
    # Try ID= for GFF3
    match4 <- regmatches(attr, regexpr("ID=([^;]+)", attr))
    if (length(match4) > 0) {
      return(gsub("ID=", "", match4))
    }
    return("Unknown")
  })

  return(as.data.frame(gtf_overlap))
}


#' Genome browser style coordinate ruler for a DMR region
#'
#' part = "links" draws thin lines from each CpG number in the panels above
#' to its genomic position. part = "axis" draws the chromosome ruler with a
#' tick at each CpG and coordinates below.
#'
#' @param chr Chromosome name
#' @param dmr_start,dmr_end DMR coordinates
#' @param cpg_pos Genomic position of each plotted CpG, in plotting order
#' @param n_cpgs Number of plotted CpGs (x axis of the panels above)
#' @param part "links" or "axis"
create_genomic_ruler_plot <- function(chr, dmr_start, dmr_end, cpg_pos, n_cpgs, part = c("axis", "links")) {
  part <- match.arg(part)
  dmr_start <- as.numeric(dmr_start)
  dmr_end <- as.numeric(dmr_end)
  span <- dmr_end - dmr_start
  if (!is.finite(span) || span <= 0) span <- 1
  to_x <- function(pos) (pos - dmr_start) / span * n_cpgs + 0.5

  breaks_bp <- pretty(c(dmr_start, dmr_end), n = 6)
  breaks_bp <- breaks_bp[breaks_bp >= dmr_start & breaks_bp <= dmr_end]
  unit_div <- if (span >= 1e6) 1e6 else if (span >= 2000) 1e3 else 1
  unit_name <- c("1e+06" = "Mb", "1000" = "kb", "1" = "bp")[as.character(unit_div)]
  label_digits <- max(0, ceiling(-log10(diff(breaks_bp[1:2]) / unit_div)))
  if (length(breaks_bp) < 2) label_digits <- 0
  break_labels <- formatC(breaks_bp / unit_div, format = "f", digits = label_digits, big.mark = ",")

  links <- data.frame(
    x_top = seq_len(n_cpgs),
    x_bottom = to_x(as.numeric(cpg_pos))
  )

  blank_panel <- ggplot2::theme(
    axis.line = ggplot2::element_blank(),
    axis.text.y = ggplot2::element_blank(),
    axis.ticks.y = ggplot2::element_blank(),
    panel.grid = ggplot2::element_blank(),
    panel.background = ggplot2::element_rect(fill = "white", colour = NA),
    plot.background = ggplot2::element_rect(fill = "white", colour = NA)
  )

  if (part == "links") {
    return(
      ggplot2::ggplot(links) +
        ggplot2::geom_segment(
          ggplot2::aes(x = x_top, xend = x_bottom, y = 1, yend = 0),
          colour = "grey65", linewidth = 0.3
        ) +
        ggplot2::scale_x_continuous(limits = c(0.5, n_cpgs + 0.5), expand = c(0.02, 0)) +
        ggplot2::scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
        ggplot2::labs(x = NULL, y = NULL) +
        theme_methylsense() +
        blank_panel +
        ggplot2::theme(
          axis.text.x = ggplot2::element_blank(),
          axis.ticks.x = ggplot2::element_blank(),
          plot.margin = ggplot2::margin(0, 5.5, 0, 5.5)
        )
    )
  }

  ggplot2::ggplot(links) +
    ggplot2::geom_segment(
      ggplot2::aes(x = x_bottom, xend = x_bottom, y = 0.35, yend = 1),
      colour = "grey35", linewidth = 0.4
    ) +
    ggplot2::annotate("rect", xmin = 0.5, xmax = n_cpgs + 0.5, ymin = 0.35, ymax = 0.65, fill = "grey92", colour = "#111111", linewidth = 0.3) +
    ggplot2::scale_x_continuous(
      breaks = to_x(breaks_bp), labels = break_labels,
      limits = c(0.5, n_cpgs + 0.5), expand = c(0.02, 0)
    ) +
    ggplot2::scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
    ggplot2::labs(
      x = sprintf("Chromosome %s position (%s)", gsub("^chr", "", as.character(chr)), unit_name),
      y = NULL
    ) +
    theme_methylsense() +
    blank_panel +
    ggplot2::theme(
      axis.ticks.x = ggplot2::element_line(colour = "#111111"),
      axis.text.x = ggplot2::element_text(size = 8),
      axis.title.x = ggplot2::element_text(size = 9)
    )
}


#' Create gene annotation track plot for a DMR region (Genome Browser Style)
#'
#' Draws a genome browser-like visualization with:
#' - Thin lines for gene body/introns
#' - Thick rectangles for exons
#' - Strand direction arrows
#' - Overlapping features stacked on separate Y rows
#' - Gene names overlaid on structure
#'
#' @param gtf_data Data frame from parse_gtf_region
#' @param dmr_start Start coordinate of DMR region
#' @param dmr_end End coordinate of DMR region
#' @param n_cpgs Number of CpGs (for x-axis scaling)
#' @param gtf_file Path to GTF file (for display)
create_gene_track_plot <- function(gtf_data, dmr_start, dmr_end, n_cpgs, gtf_file = NULL) {
  # Create label showing GTF source file
  gtf_label <- if (!is.null(gtf_file)) paste0("Annotations: ", basename(gtf_file)) else ""

  # Empty / no-overlap handler — x limits MUST match CpG panels above (patchwork aligns widths)
  empty_gene_panel <- function(msg) {
    xc <- (n_cpgs + 1) / 2
    ggplot2::ggplot() +
      ggplot2::annotate("text",
        x = xc, y = 0.5,
        label = msg,
        color = "gray60", size = 3.2, fontface = "italic"
      ) +
      ggplot2::scale_x_continuous(limits = c(0.5, n_cpgs + 0.5), expand = c(0.02, 0)) +
      ggplot2::scale_y_continuous(limits = c(0, 1), expand = c(0.08, 0.08)) +
      ggplot2::labs(x = NULL, y = NULL) +
      ggplot2::theme_void() +
      ggplot2::theme(
        panel.background = ggplot2::element_rect(fill = "white", color = NA),
        plot.background = ggplot2::element_rect(fill = "white", color = NA)
      )
  }

  if (is.null(gtf_data) || nrow(gtf_data) == 0) {
    no_annot_msg <- if (gtf_label != "") {
      paste0("No GTF features overlap this DMR\n(", gtf_label, ")")
    } else {
      "No GTF features overlap this DMR"
    }
    return(empty_gene_panel(no_annot_msg))
  }

  # Coordinate scaling function (genomic coords -> CpG plot coords)
  scale_pos <- function(pos) {
    span <- as.numeric(dmr_end) - as.numeric(dmr_start)
    if (!is.finite(span) || span == 0) span <- 1
    (pos - dmr_start) / span * n_cpgs + 0.5
  }

  # Ensure required columns exist
  if (!"gene_name" %in% colnames(gtf_data)) gtf_data$gene_name <- NA
  if (!"strand" %in% colnames(gtf_data)) gtf_data$strand <- "."

  # Extract gene names from attributes if not already parsed
  gtf_data$display_label <- dplyr::coalesce(
    gtf_data$gene_name,
    sapply(gtf_data$attribute, function(attr) {
      match <- regmatches(attr, regexpr('gene_name "([^"]+)"', attr))
      if (length(match) > 0) {
        return(gsub('gene_name "|"', "", match))
      }
      match2 <- regmatches(attr, regexpr('gene_id "([^"]+)"', attr))
      if (length(match2) > 0) {
        return(gsub('gene_id "|"', "", match2))
      }
      return("Unknown")
    })
  )

  # Identify unique genes/transcripts for the gene body lines
  genes <- gtf_data[gtf_data$feature %in% c("gene", "transcript"), ]

  # Identify exons and CDS for thick boxes
  exons <- gtf_data[gtf_data$feature == "exon", ]
  cds <- gtf_data[gtf_data$feature == "CDS", ]

  # Identify regulatory elements
  regulatory <- gtf_data[gtf_data$feature %in% c("CpG_island", "enhancer", "promoter"), ]

  # Fall back: if no gene/transcript features, group exons by gene_name
  if (nrow(genes) == 0 && nrow(exons) > 0) {
    gene_groups <- unique(exons$display_label)
    genes <- do.call(rbind, lapply(gene_groups, function(gn) {
      g_exons <- exons[exons$display_label == gn, ]
      data.frame(
        start = min(as.numeric(g_exons$start)),
        end = max(as.numeric(g_exons$end)),
        strand = g_exons$strand[1],
        display_label = gn,
        feature = "gene",
        stringsAsFactors = FALSE
      )
    }))
  }

  # GTF can overlap the DMR with only UTR / intron / etc. — then nothing is drawn and axes look broken
  has_drawable <- (nrow(genes) > 0) || (nrow(exons) > 0) || (nrow(cds) > 0) || (nrow(regulatory) > 0)
  if (!has_drawable) {
    msg <- paste0(
      "GTF overlaps this DMR but has no drawable features here\n",
      "(gene, transcript, exon, CDS, CpG_island, enhancer, promoter — ",
      nrow(gtf_data), " other row(s) in overlap",
      if (nzchar(gtf_label)) paste0(" | ", gtf_label) else "",
      ")"
    )
    return(empty_gene_panel(msg))
  }

  # Assign Y-levels to genes to handle overlapping features
  # Use a greedy interval scheduling algorithm
  assign_y_levels <- function(features) {
    if (nrow(features) == 0) {
      return(features)
    }
    features$xmin <- scale_pos(as.numeric(features$start))
    features$xmax <- scale_pos(as.numeric(features$end))
    features$xmin <- pmax(0.5, features$xmin)
    features$xmax <- pmin(n_cpgs + 0.5, features$xmax)

    # Sort by start position
    features <- features[order(features$xmin), ]

    # Greedy Y-level assignment
    y_ends <- numeric(0) # Tracks the end position of each Y level
    features$y_level <- NA

    for (i in seq_len(nrow(features))) {
      placed <- FALSE
      for (y in seq_along(y_ends)) {
        if (features$xmin[i] > y_ends[y] + 0.1) { # Small gap for visual separation
          features$y_level[i] <- y
          y_ends[y] <- features$xmax[i]
          placed <- TRUE
          break
        }
      }
      if (!placed) {
        y_ends <- c(y_ends, features$xmax[i])
        features$y_level[i] <- length(y_ends)
      }
    }
    return(features)
  }

  # Process genes with Y-level assignment
  if (nrow(genes) > 0) {
    genes <- assign_y_levels(genes)
    genes$y <- genes$y_level
  }

  # Process regulatory elements with their own Y-levels (below genes)
  if (nrow(regulatory) > 0) {
    regulatory$xmin <- scale_pos(as.numeric(regulatory$start))
    regulatory$xmax <- scale_pos(as.numeric(regulatory$end))
    regulatory$xmin <- pmax(0.5, regulatory$xmin)
    regulatory$xmax <- pmin(n_cpgs + 0.5, regulatory$xmax)
    max_gene_y <- if (nrow(genes) > 0) max(genes$y, na.rm = TRUE) else 0
    regulatory$y <- max_gene_y + 1 # Place regulatory below genes
  }

  # Map exon Y-levels from their parent genes
  if (nrow(exons) > 0 && nrow(genes) > 0) {
    exon_y_map <- setNames(genes$y, genes$display_label)
    exons$y <- exon_y_map[exons$display_label]
    exons$xmin <- scale_pos(as.numeric(exons$start))
    exons$xmax <- scale_pos(as.numeric(exons$end))
    exons$xmin <- pmax(0.5, exons$xmin)
    exons$xmax <- pmin(n_cpgs + 0.5, exons$xmax)
    exons <- exons[!is.na(exons$y), ]
  }

  # Map CDS Y-levels from their parent genes
  if (nrow(cds) > 0 && nrow(genes) > 0) {
    cds_y_map <- setNames(genes$y, genes$display_label)
    cds$y <- cds_y_map[cds$display_label]
    cds$xmin <- scale_pos(as.numeric(cds$start))
    cds$xmax <- scale_pos(as.numeric(cds$end))
    cds$xmin <- pmax(0.5, cds$xmin)
    cds$xmax <- pmin(n_cpgs + 0.5, cds$xmax)
    cds <- cds[!is.na(cds$y), ]
  }

  # Calculate plot Y range
  max_y <- 1
  if (nrow(genes) > 0) max_y <- max(max_y, max(genes$y, na.rm = TRUE))
  if (nrow(regulatory) > 0) max_y <- max(max_y, max(regulatory$y, na.rm = TRUE))

  # Color palette for different genes
  gene_colors <- c("#1E88E5", "#D81B60", "#FFC107", "#004D40", "#8E24AA", "#FF6D00")
  if (nrow(genes) > 0) {
    unique_genes <- unique(genes$display_label)
    gene_color_map <- setNames(
      gene_colors[((seq_along(unique_genes) - 1) %% length(gene_colors)) + 1],
      unique_genes
    )
  }

  # Build the plot
  p <- ggplot2::ggplot() +
    ggplot2::scale_x_continuous(limits = c(0.5, n_cpgs + 0.5), expand = c(0.02, 0)) +
    ggplot2::scale_y_continuous(limits = c(0.3, max_y + 0.7), expand = c(0, 0)) +
    ggplot2::labs(x = NULL, y = NULL, subtitle = gtf_label) +
    theme_methylsense() +
    ggplot2::theme(
      axis.text = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      axis.line = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank(),
      plot.subtitle = ggplot2::element_text(size = 7, color = "gray50", hjust = 0),
      panel.background = ggplot2::element_rect(fill = "white", color = NA),
      plot.background = ggplot2::element_rect(fill = "white", color = NA)
    )

  # Draw gene body lines (thin line for introns)
  if (nrow(genes) > 0) {
    for (i in seq_len(nrow(genes))) {
      g <- genes[i, ]
      gene_color <- gene_color_map[g$display_label]

      # Gene body line (thin)
      p <- p + ggplot2::annotate(
        "segment",
        x = g$xmin, xend = g$xmax,
        y = g$y, yend = g$y,
        color = gene_color, linewidth = 0.8
      )

      # Strand direction arrows along the intron line
      strand_char <- if (is.na(g$strand) || g$strand == ".") "+" else g$strand
      arrow_spacing <- (g$xmax - g$xmin) / 6
      if (arrow_spacing > 0.3) {
        arrow_positions <- seq(g$xmin + arrow_spacing, g$xmax - arrow_spacing, by = arrow_spacing)
        for (arrow_x in arrow_positions) {
          if (strand_char == "+") {
            p <- p + ggplot2::annotate(
              "text",
              x = arrow_x, y = g$y, label = "\u25B6",
              color = gene_color, size = 2, vjust = 0.5
            )
          } else {
            p <- p + ggplot2::annotate(
              "text",
              x = arrow_x, y = g$y, label = "\u25C0",
              color = gene_color, size = 2, vjust = 0.5
            )
          }
        }
      }
    }
  }

  # Draw exons (thick rectangles)
  if (nrow(exons) > 0) {
    for (i in seq_len(nrow(exons))) {
      e <- exons[i, ]
      exon_color <- gene_color_map[e$display_label]
      p <- p + ggplot2::annotate(
        "rect",
        xmin = e$xmin, xmax = e$xmax,
        ymin = e$y - 0.15, ymax = e$y + 0.15,
        fill = exon_color, color = NA, alpha = 0.9
      )
    }
  }

  # Draw CDS (thicker/darker rectangles on top of exons)
  if (nrow(cds) > 0) {
    for (i in seq_len(nrow(cds))) {
      c <- cds[i, ]
      cds_color <- gene_color_map[c$display_label]
      p <- p + ggplot2::annotate(
        "rect",
        xmin = c$xmin, xmax = c$xmax,
        ymin = c$y - 0.2, ymax = c$y + 0.2,
        fill = cds_color, color = "black", linewidth = 0.3, alpha = 1
      )
    }
  }

  # Draw regulatory elements (different style)
  if (nrow(regulatory) > 0) {
    reg_colors <- c("CpG_island" = "#43A047", "enhancer" = "#FFA000", "promoter" = "#E53935")
    for (i in seq_len(nrow(regulatory))) {
      r <- regulatory[i, ]
      reg_color <- reg_colors[r$feature]
      if (is.na(reg_color)) reg_color <- "#9E9E9E"

      p <- p + ggplot2::annotate(
        "rect",
        xmin = r$xmin, xmax = r$xmax,
        ymin = r$y - 0.12, ymax = r$y + 0.12,
        fill = reg_color, color = NA, alpha = 0.7
      )

      # Label for regulatory element
      p <- p + ggplot2::annotate(
        "text",
        x = (r$xmin + r$xmax) / 2, y = r$y,
        label = r$display_label,
        size = 2.2, fontface = "italic", color = "#111111"
      )
    }
  }

  # Draw gene name labels LAST so they appear on top of all geometry
  if (nrow(genes) > 0) {
    genes_labelled <- genes[!duplicated(genes$display_label), , drop = FALSE]
    for (i in seq_len(nrow(genes_labelled))) {
      g <- genes_labelled[i, ]
      label_x <- (g$xmin + g$xmax) / 2
      p <- p + ggplot2::annotate(
        "label",
        x = label_x, y = g$y + 0.35,
        label = g$display_label,
        size = 2.8, fontface = "bold.italic",
        fill = "white", alpha = 0.85,
        label.padding = ggplot2::unit(0.1, "lines")
      )
    }
  }

  return(p)
}


#' Generate complete CpG-level report
generate_cpg_report <- function(meth_list, dmr_df, treatment_vector, output_dir,
                                group_names = c("Control", "Case"),
                                group_colors = NULL,
                                top_n_dmrs = 20,
                                plot_formats = c("jpeg"),
                                gtf_file = NULL,
                                positive_class = NULL,
                                reference_class = NULL) {
  log_msg("[DEBUG] Inside generate_cpg_report")
  cpg_dir <- file.path(output_dir, "methylation_at_each_cpg")
  if (!dir.exists(cpg_dir)) dir.create(cpg_dir, recursive = TRUE)

  dmr_plots_dir <- file.path(cpg_dir, "dmr_cpg_plots")
  if (!dir.exists(dmr_plots_dir)) dir.create(dmr_plots_dir, recursive = TRUE)

  cpg_stats <- extract_cpg_details(
    meth_list, dmr_df, treatment_vector, group_names,
    positive_class = positive_class, reference_class = reference_class
  )

  if (is.null(cpg_stats)) {
    log_msg("[ERROR] Failed to extract CpG details")
    return(NULL)
  }

  tsv_path <- generate_cpg_tsv(cpg_stats, cpg_dir)
  generate_cpg_manhattan(cpg_stats, cpg_dir, plot_formats)

  # Get unique DMR IDs
  unique_dmr_ids <- unique(cpg_stats$dmr_id[order(cpg_stats$dmr_number)])
  log_msg(paste("[CpG] Found", length(unique_dmr_ids), "unique DMRs with CpG data"))
  log_msg(paste("[CpG] Generating methylation plots for top", min(top_n_dmrs, length(unique_dmr_ids)), "DMRs..."))

  dmr_ids <- unique_dmr_ids[1:min(top_n_dmrs, length(unique_dmr_ids))]

  for (i in seq_along(dmr_ids)) {
    if (i %% 5 == 0 || i == length(dmr_ids)) {
      log_msg(paste("[PROGRESS] Generating plot", i, "/", length(dmr_ids)))
    }
    tryCatch(
      {
        generate_cpg_barplot(
          cpg_stats, dmr_ids[i], i, dmr_plots_dir, group_names, group_colors,
          plot_formats, gtf_file, positive_class = positive_class,
          reference_class = reference_class
        )
      },
      error = function(e) {
        log_msg(paste(
          "[WARN] CpG plot", i, "failed:", conditionMessage(e),
          "| DMR", dmr_ids[i]
        ))
        log_msg("[INFO] Continuing with remaining DMRs...")
      }
    )
  }

  log_msg("")
  log_msg("================================================================================")
  log_msg("CpG-level report complete")
  log_msg(paste("  Output directory:", cpg_dir))
  log_msg(paste("  TSV report:", basename(tsv_path)))
  log_msg(paste("  DMR CpG plots:", length(dmr_ids)))
  log_msg("================================================================================")

  return(list(cpg_stats = cpg_stats, tsv_path = tsv_path, cpg_dir = cpg_dir))
}


# ==============================================================================
# FINAL ANALYSIS REPORT GENERATION
# ==============================================================================

fmt_pct_ci <- function(mean_val, lo, hi) {
  if (length(mean_val) != 1 || is.na(mean_val)) {
    return("NA")
  }
  if (length(lo) != 1 || length(hi) != 1 || is.na(lo) || is.na(hi)) {
    return(sprintf("%.1f%%", mean_val * 100))
  }
  sprintf("%.1f%% (%.1f–%.1f)", mean_val * 100, max(0, lo) * 100, min(1, hi) * 100)
}

report_metric <- function(row, name) {
  if (!name %in% names(row)) {
    return(NA_real_)
  }
  value <- row[[name]]
  if (length(value) != 1 || is.na(value)) {
    return(NA_real_)
  }
  as.numeric(value)
}

headline_metrics <- function(row, use_nested) {
  if (use_nested) {
    sens <- report_metric(row, "nested_cv_mean_pos_class_sensitivity")
    if (!is.na(sens)) {
      return(list(
        case = TRUE,
        sens = sens,
        spec = report_metric(row, "nested_cv_mean_pos_class_specificity"),
        sens_lo = report_metric(row, "nested_cv_pos_class_sensitivity_95ci_lower"),
        sens_hi = report_metric(row, "nested_cv_pos_class_sensitivity_95ci_upper"),
        spec_lo = report_metric(row, "nested_cv_pos_class_specificity_95ci_lower"),
        spec_hi = report_metric(row, "nested_cv_pos_class_specificity_95ci_upper"),
        acc = report_metric(row, "nested_cv_mean_accuracy"),
        acc_lo = report_metric(row, "nested_cv_95ci_lower"),
        acc_hi = report_metric(row, "nested_cv_95ci_upper"),
        auc = report_metric(row, "nested_cv_mean_auc")
      ))
    }
    return(list(
      case = FALSE,
      sens = report_metric(row, "nested_cv_mean_sensitivity"),
      spec = report_metric(row, "nested_cv_mean_specificity"),
      sens_lo = NA_real_, sens_hi = NA_real_, spec_lo = NA_real_, spec_hi = NA_real_,
      acc = report_metric(row, "nested_cv_mean_accuracy"),
      acc_lo = report_metric(row, "nested_cv_95ci_lower"),
      acc_hi = report_metric(row, "nested_cv_95ci_upper"),
      auc = report_metric(row, "nested_cv_mean_auc")
    ))
  }
  sens <- report_metric(row, "cv_mean_pos_class_sensitivity")
  if (!is.na(sens)) {
    return(list(
      case = TRUE,
      sens = sens,
      spec = report_metric(row, "cv_mean_pos_class_specificity"),
      sens_lo = report_metric(row, "cv_pos_class_sensitivity_95ci_lower"),
      sens_hi = report_metric(row, "cv_pos_class_sensitivity_95ci_upper"),
      spec_lo = report_metric(row, "cv_pos_class_specificity_95ci_lower"),
      spec_hi = report_metric(row, "cv_pos_class_specificity_95ci_upper"),
      acc = report_metric(row, "cv_mean_accuracy"),
      acc_lo = report_metric(row, "cv_95ci_lower"),
      acc_hi = report_metric(row, "cv_95ci_upper"),
      auc = report_metric(row, "cv_mean_auc")
    ))
  }
  list(
    case = FALSE,
    sens = report_metric(row, "mean_sensitivity"),
    spec = report_metric(row, "mean_specificity"),
    sens_lo = NA_real_, sens_hi = NA_real_, spec_lo = NA_real_, spec_hi = NA_real_,
    acc = report_metric(row, "accuracy"),
    acc_lo = NA_real_, acc_hi = NA_real_,
    auc = report_metric(row, "auc")
  )
}

generate_final_analysis_report <- function(summary_csv_path, output_dir) {
  if (!file.exists(summary_csv_path)) {
    log_msg("[WARN] Cannot generate report: analysis_summary.csv not found")
    return(NULL)
  }

  log_msg("[REPORT] Generating final analysis report...")

  # Load data
  results <- read.csv(summary_csv_path, stringsAsFactors = FALSE)

  if (nrow(results) == 0) {
    log_msg("[WARN] Cannot generate report: no results in analysis_summary.csv")
    return(NULL)
  }

  # ===========================================================================
  # ANALYSIS AND MODEL SELECTION
  # ===========================================================================

  # Filter to models with nested CV results
  nested_results <- results[!is.na(results$nested_cv_mean_accuracy), ]

  if (nrow(nested_results) == 0) {
    log_msg("[WARN] No nested CV results found - using regular CV for report")
    nested_results <- results
    use_nested <- FALSE
  } else {
    use_nested <- TRUE
  }

  # Rank on case sensitivity and case specificity when a positive class was set.
  # Otherwise rank on the mean of the class-wise values.
  use_case <- use_nested &&
    "nested_cv_mean_pos_class_sensitivity" %in% names(nested_results) &&
    any(!is.na(nested_results$nested_cv_mean_pos_class_sensitivity))
  use_case_cv <- !use_nested &&
    "cv_mean_pos_class_sensitivity" %in% names(nested_results) &&
    any(!is.na(nested_results$cv_mean_pos_class_sensitivity))
  if (use_nested && use_case) {
    sens_for_rank <- nested_results$nested_cv_mean_pos_class_sensitivity
    spec_for_rank <- nested_results$nested_cv_mean_pos_class_specificity
    missing_sens <- is.na(sens_for_rank)
    missing_spec <- is.na(spec_for_rank)
    sens_for_rank[missing_sens] <- nested_results$nested_cv_mean_sensitivity[missing_sens]
    spec_for_rank[missing_spec] <- nested_results$nested_cv_mean_specificity[missing_spec]
    nested_results$composite_score <- (
      0.4 * sens_for_rank +
        0.4 * spec_for_rank +
        0.2 * nested_results$nested_cv_mean_accuracy
    )
    nested_results <- nested_results[order(-nested_results$composite_score), ]
  } else if (use_nested) {
    nested_results$composite_score <- (
      0.4 * nested_results$nested_cv_mean_sensitivity +
        0.4 * nested_results$nested_cv_mean_specificity +
        0.2 * nested_results$nested_cv_mean_accuracy
    )
    nested_results <- nested_results[order(-nested_results$composite_score), ]
  } else if (use_case_cv) {
    nested_results$composite_score <- (
      0.4 * nested_results$cv_mean_pos_class_sensitivity +
        0.4 * nested_results$cv_mean_pos_class_specificity +
        0.2 * nested_results$cv_mean_accuracy
    )
    nested_results <- nested_results[order(-nested_results$composite_score), ]
  } else {
    nested_results$composite_score <- nested_results$accuracy
    nested_results <- nested_results[order(-nested_results$composite_score), ]
  }

  # Get top 10 and best model
  top10 <- head(nested_results, 10)
  best <- nested_results[1, ]

  multi_region <- "region" %in% names(results) && length(unique(results$region)) > 1
  window_label <- function(region) {
    w <- regmatches(region, regexpr("[0-9]+bp", region))
    if (length(w) == 1) w else as.character(region)
  }
  window_cell <- function(r) if (multi_region) paste0(" ", window_label(r$region), " |") else ""
  window_head <- if (multi_region) " Window |" else ""
  window_rule <- if (multi_region) "--------|" else ""
  best_label <- if (multi_region) sprintf("%s with %d markers, %s windows", best$model, best$markers, window_label(best$region)) else sprintf("%s with %d markers", best$model, best$markers)

  # ===========================================================================
  # GENERATE MARKDOWN REPORT
  # ===========================================================================

  md_file <- file.path(output_dir, "ANALYSIS_REPORT.md")
  if (basename(output_dir) != "report") {
    md_file <- file.path(output_dir, "report", "ANALYSIS_REPORT.md")
  }
  md <- c()

  # Header
  md <- c(md, "# MethylSense Analysis Report")
  md <- c(md, "")
  md <- c(md, paste0("**MethylSense:** ", METHYLSENSE_VERSION, " (", METHYLSENSE_VERSION_DATE, ")"))
  md <- c(md, paste0("**Analysis script:** ", SCRIPT_VERSION, " (", SCRIPT_DATE, ")"))
  md <- c(md, paste0("**Generated:** ", format(Sys.time(), "%d %B %Y at %H:%M %Z")))
  md <- c(md, "")
  md <- c(md, "---")
  md <- c(md, "")

  # Executive Summary
  md <- c(md, "## Executive Summary")
  md <- c(md, "")
  md <- c(md, sprintf("- **Total models tested:** %d", nrow(results)))
  if (multi_region) {
    md <- c(md, sprintf("- **Window sets:** %s", paste(unique(results$region), collapse = ", ")))
  } else {
    md <- c(md, sprintf("- **Genomic region:** %s", unique(results$region)[1]))
  }
  if (use_nested) {
    md <- c(md, sprintf("- **Models with nested CV:** %d", sum(!is.na(results$nested_cv_mean_accuracy))))
  }
  md <- c(md, sprintf("- **Best performing model:** %s", best_label))
  if ("noleak_nested_cv_mean_accuracy" %in% names(best) && !is.na(best$noleak_nested_cv_mean_accuracy)) {
    md <- c(md, sprintf(
      "- **Marker-selection check:** %.1f%% nested CV accuracy when markers are chosen inside each training set, against %.1f%% when markers are chosen from all animals",
      best$noleak_nested_cv_mean_accuracy * 100,
      best$nested_cv_mean_accuracy * 100
    ))
  } else if ("noleak_cv_mean_accuracy" %in% names(best) && !is.na(best$noleak_cv_mean_accuracy)) {
    md <- c(md, sprintf(
      "- **Marker-selection check:** %.1f%% cross-validation accuracy when markers are chosen inside each training set, against %.1f%% when markers are chosen from all animals",
      best$noleak_cv_mean_accuracy * 100,
      best$cv_mean_accuracy * 100
    ))
  }
  md <- c(md, "")

  # Recommended Model
  md <- c(md, "## Recommended Model")
  md <- c(md, "")
  md <- c(md, if (multi_region) {
    sprintf("### %s (%d markers, %s windows)", best$model, best$markers, window_label(best$region))
  } else {
    sprintf("### %s (%d markers)", best$model, best$markers)
  })
  md <- c(md, "")

  best_metrics <- headline_metrics(best, use_nested)
  pos_label <- if ("positive_class" %in% names(best) && !is.na(best$positive_class[1]) && nzchar(as.character(best$positive_class[1]))) {
    as.character(best$positive_class[1])
  } else {
    "the positive class"
  }
  has_marker_check <- ("noleak_nested_cv_mean_accuracy" %in% names(results) && any(!is.na(results$noleak_nested_cv_mean_accuracy))) ||
    ("noleak_cv_mean_accuracy" %in% names(results) && any(!is.na(results$noleak_cv_mean_accuracy)))

  if (use_nested) {
    md <- c(md, "**Nested cross-validation:**")
    md <- c(md, "")
    if (has_marker_check) {
      md <- c(md, "The folds tune the model and then score the held-out animals. Markers were selected once, from every animal, before those folds were made. The marker-selection check below repeats the differential test inside each training set.")
    } else {
      md <- c(md, "The folds tune the model and then score the held-out animals. Markers were selected once, from every animal, before those folds were made.")
    }
    md <- c(md, "")
  } else {
    md <- c(md, "**Cross-validation:**")
    md <- c(md, "")
  }
  if (best_metrics$case) {
    md <- c(md, sprintf("- **Case sensitivity (%s):** %s", pos_label, fmt_pct_ci(best_metrics$sens, best_metrics$sens_lo, best_metrics$sens_hi)))
    md <- c(md, sprintf("- **Case specificity (%s):** %s", pos_label, fmt_pct_ci(best_metrics$spec, best_metrics$spec_lo, best_metrics$spec_hi)))
  } else {
    md <- c(md, sprintf("- **Mean class sensitivity:** %s", fmt_pct_ci(best_metrics$sens, best_metrics$sens_lo, best_metrics$sens_hi)))
    md <- c(md, sprintf("- **Mean class specificity:** %s", fmt_pct_ci(best_metrics$spec, best_metrics$spec_lo, best_metrics$spec_hi)))
    md <- c(md, "- Case sensitivity is the recall of one named group. Set `--positive_class` to make that the headline number.")
  }
  md <- c(md, sprintf("- **Accuracy:** %s", fmt_pct_ci(best_metrics$acc, best_metrics$acc_lo, best_metrics$acc_hi)))
  if (!is.na(best_metrics$acc_lo)) {
    md <- c(md, "The confidence interval treats each repeat as a separate draw. The repeats share animals, so the interval is narrow.")
  }
  if (!is.na(best_metrics$auc)) {
    md <- c(md, sprintf("- **AUC:** %.3f", best_metrics$auc))
  }
  md <- c(md, "")

  # Justification
  md <- c(md, "**Justification:**")
  md <- c(md, "")
  if (best_metrics$case) {
    md <- c(md, sprintf(
      "This model was selected on case sensitivity (%.1f%%) and case specificity (%.1f%%) for %s, ",
      best_metrics$sens * 100,
      best_metrics$spec * 100,
      pos_label
    ))
  } else {
    md <- c(md, sprintf(
      "This model was selected on the mean of the class recalls (%.1f%%) and the mean of the class specificities (%.1f%%), ",
      best_metrics$sens * 100,
      best_metrics$spec * 100
    ))
  }
  md <- c(md, sprintf(
    "with overall accuracy %.1f%%. ",
    best_metrics$acc * 100
  ))

  if (use_nested && !is.na(best$cv_optimism_bias)) {
    if (abs(best$cv_optimism_bias) < 0.02) {
      md <- c(md, "Regular and nested accuracy differ by less than 2 percentage points.")
    } else if (abs(best$cv_optimism_bias) < 0.05) {
      md <- c(md, "Regular and nested accuracy differ by less than 5 percentage points.")
    } else {
      md <- c(md, "Regular and nested accuracy differ by more than 5 percentage points. Nested CV is the model-tuning estimate.")
    }
  }

  md <- c(md, "")
  md <- c(md, "---")
  md <- c(md, "")

  # Top 10 Models
  md <- c(md, "## Top 10 Models by Performance")
  md <- c(md, "")
  sens_header <- if (best_metrics$case) "Case sensitivity" else "Mean class sensitivity"
  spec_header <- if (best_metrics$case) "Case specificity" else "Mean class specificity"
  md <- c(md, sprintf("| Rank | Model |%s Markers | %s | %s | Accuracy | AUC |", window_head, sens_header, spec_header))
  md <- c(md, paste0("|------|-------|", window_rule, "---------|-------------|-------------|----------|-----|"))

  for (i in seq_len(nrow(top10))) {
    r <- top10[i, ]
    m <- headline_metrics(r, use_nested)
    md <- c(md, sprintf(
      "| %d | %s |%s %d | %s | %s | %s | %.3f |",
      i,
      r$model,
      window_cell(r),
      r$markers,
      fmt_pct_ci(m$sens, m$sens_lo, m$sens_hi),
      fmt_pct_ci(m$spec, m$spec_lo, m$spec_hi),
      fmt_pct_ci(m$acc, m$acc_lo, m$acc_hi),
      if (is.na(m$auc)) 0 else m$auc
    ))
  }

  md <- c(md, "")
  if (best_metrics$case) {
    md <- c(md, sprintf(
      "*Case sensitivity and case specificity are the recall and specificity of %s. Intervals are the t interval of the fold scores.*",
      pos_label
    ))
  } else {
    md <- c(md, "*Sensitivity and specificity here are the mean of the class-wise values. Intervals are shown when the fold scores were saved.*")
  }
  md <- c(md, "")
  md <- c(md, "---")
  md <- c(md, "")

  noleak_nested <- "noleak_nested_cv_mean_accuracy" %in% names(results) &&
    any(!is.na(results$noleak_nested_cv_mean_accuracy))
  noleak_regular <- "noleak_cv_mean_accuracy" %in% names(results) &&
    any(!is.na(results$noleak_cv_mean_accuracy))
  if (noleak_nested || noleak_regular) {
    md <- c(md, "## Marker-selection check")
    md <- c(md, "")
    md <- c(md, "The cross-validation above chooses the markers once, from every animal. This check repeats the differential methylation test inside each training set and scores only the animals left out of that set. The saved model still uses the all-animal marker list. A gap above zero means the all-animal accuracy is higher. Shared markers is the share of each training-set panel that also appears in the all-animal panel of the same size.")
    md <- c(md, "")
    md <- c(md, "The marker coordinates for every training set are in `../marker_selection_check/`.")
    md <- c(md, "")
    md <- c(md, sprintf("| Model |%s Markers | All-animal accuracy | Training-set markers | Gap | Shared markers |", window_head))
    md <- c(md, paste0("|------|", window_rule, "---------|---------------------|----------------------|-----|----------------|"))
    check_rows <- if (noleak_nested) {
      top10[!is.na(top10$noleak_nested_cv_mean_accuracy), , drop = FALSE]
    } else {
      top10[!is.na(top10$noleak_cv_mean_accuracy), , drop = FALSE]
    }
    if (nrow(check_rows) == 0) {
      check_rows <- if (noleak_nested) {
        results[!is.na(results$noleak_nested_cv_mean_accuracy), , drop = FALSE]
      } else {
        results[!is.na(results$noleak_cv_mean_accuracy), , drop = FALSE]
      }
      check_rows <- head(check_rows, 10)
    }
    for (i in seq_len(nrow(check_rows))) {
      r <- check_rows[i, ]
      if (noleak_nested) {
        all_acc <- r$nested_cv_mean_accuracy
        check_acc <- r$noleak_nested_cv_mean_accuracy
        gap <- r$noleak_nested_cv_gap
        shared <- r$noleak_nested_marker_overlap
      } else {
        all_acc <- r$cv_mean_accuracy
        check_acc <- r$noleak_cv_mean_accuracy
        gap <- r$noleak_cv_gap
        shared <- r$noleak_cv_marker_overlap
      }
      md <- c(md, sprintf(
        "| %s |%s %d | %.1f%% | %.1f%% | %+.1f | %.1f%% |",
        r$model,
        window_cell(r),
        r$markers,
        all_acc * 100,
        check_acc * 100,
        gap * 100,
        shared * 100
      ))
    }
    md <- c(md, "")
    md <- c(md, "Gap is in percentage points. Shared markers is a percent of the training-set panel.")
    md <- c(md, "")
    md <- c(md, "---")
    md <- c(md, "")
  }

  # Complete Results Table
  md <- c(md, "## Complete Model Comparison")
  md <- c(md, "")
  md <- c(md, sprintf("Full results for all %d models tested are in `analysis_summary.csv` beside this report.", nrow(results)))
  md <- c(md, "")

  # Model Selection Rationale
  md <- c(md, "## Model Selection Rationale")
  md <- c(md, "")
  md <- c(md, "Models were ranked using a composite score:")
  md <- c(md, "")
  if (best_metrics$case) {
    md <- c(md, sprintf("1. **Case sensitivity** for %s (40%% weight)", pos_label))
    md <- c(md, sprintf("2. **Case specificity** for %s (40%% weight)", pos_label))
  } else {
    md <- c(md, "1. **Mean class sensitivity** (40% weight)")
    md <- c(md, "2. **Mean class specificity** (40% weight)")
  }
  md <- c(md, "3. **Accuracy** (20% weight)")
  md <- c(md, "")

  if (use_nested) {
    md <- c(md, "**Cross-validation:**")
    md <- c(md, "")
    md <- c(md, "- Nested CV retunes the model inside each training set and scores the held-out animals")
    md <- c(md, "- The marker list in the saved model was chosen from every animal")
    md <- c(md, "- The difference between regular and nested accuracy is reported as the optimism gap for model tuning")
    md <- c(md, "")
  }

  md <- c(md, "For models with similar performance, preference was given to those with:")
  md <- c(md, "- Tighter confidence intervals (more stable)")
  md <- c(md, "- Fewer markers (greater parsimony)")
  md <- c(md, "")

  # Technical Details
  md <- c(md, "## Technical Details")
  md <- c(md, "")
  md <- c(md, sprintf("- **DMR Detection Method:** methylKit differential methylation"))
  md <- c(md, sprintf("- **Training Samples:** %d", best$train_samples))
  md <- c(md, sprintf("- **Test Samples:** %d", best$test_samples))
  if (use_nested) {
    md <- c(md, sprintf(
      "- **Cross-validation:** nested CV with %s outer folds, repeated %s time(s). Markers were chosen once, from every animal.",
      if (exists("opt") && !is.null(opt$cv_repeats)) opt$cv_repeats else "the chosen",
      if (exists("opt") && !is.null(opt$nested_cv_repeats)) opt$nested_cv_repeats else "the chosen"
    ))
  } else if (exists("opt") && !is.null(opt$cv_repeats) && opt$cv_repeats > 0) {
    md <- c(md, sprintf(
      "- **Cross-validation:** %s repeats. Markers were chosen once, from every animal.",
      opt$cv_repeats
    ))
  }
  if ("noleak_nested_cv_mean_accuracy" %in% names(results) || "noleak_cv_mean_accuracy" %in% names(results)) {
    md <- c(md, "- **Marker-selection check:** differential test repeated inside each training set")
  }
  md <- c(md, sprintf("- **Analysis Date:** %s", format(Sys.time(), "%d %B %Y")))
  md <- c(md, "")
  md <- c(md, "---")
  md <- c(md, "")
  md <- c(md, paste0("*Report generated by MethylSense ", METHYLSENSE_VERSION, ", analysis script ", SCRIPT_VERSION, "*"))
  md <- c(md, "")

  # Write Markdown
  writeLines(md, md_file)
  log_msg(paste("[REPORT] Markdown report saved to:", basename(md_file)))

  # ===========================================================================
  # GENERATE HTML REPORT
  # ===========================================================================

  html_file <- file.path(dirname(md_file), "ANALYSIS_REPORT.html")

  # Convert markdown to HTML with professional styling
  html <- c("<!DOCTYPE html>")
  html <- c(html, '<html lang="en-GB">')
  html <- c(html, "<head>")
  html <- c(html, '  <meta charset="UTF-8">')
  html <- c(html, '  <meta name="viewport" content="width=device-width, initial-scale=1.0">')
  html <- c(html, "  <title>MethylSense Analysis Report</title>")
  html <- c(html, "  <style>")
  html <- c(html, '    body { font-family: "Helvetica Neue", Arial, sans-serif; line-height: 1.6; max-width: 1200px; margin: 40px auto; padding: 20px; background: #f5f5f5; }')
  html <- c(html, "    .container { background: white; padding: 40px; border-radius: 8px; box-shadow: 0 2px 4px rgba(0,0,0,0.1); }")
  html <- c(html, "    h1 { color: #2c3e50; border-bottom: 3px solid #3498db; padding-bottom: 10px; }")
  html <- c(html, "    h2 { color: #34495e; margin-top: 30px; border-bottom: 2px solid #ecf0f1; padding-bottom: 8px; }")
  html <- c(html, "    h3 { color: #16a085; }")
  html <- c(html, "    table { border-collapse: collapse; width: 100%; margin: 20px 0; box-shadow: 0 1px 3px rgba(0,0,0,0.1); }")
  html <- c(html, "    th { background: #34495e; color: white; padding: 12px; text-align: left; font-weight: 600; }")
  html <- c(html, "    td { padding: 10px; border-bottom: 1px solid #ecf0f1; }")
  html <- c(html, "    tr:hover { background: #f8f9fa; }")
  html <- c(html, "    tr:first-child td { background: #e8f5e9; font-weight: 600; }")
  html <- c(html, "    .metric { background: #ecf0f1; padding: 10px; border-radius: 4px; margin: 5px 0; }")
  html <- c(html, "    .highlight { background: #fff3cd; padding: 2px 6px; border-radius: 3px; }")
  html <- c(html, "    hr { border: none; border-top: 1px solid #dee2e6; margin: 30px 0; }")
  html <- c(html, "    ul { line-height: 1.8; }")
  html <- c(html, "    .timestamp { color: #6c757d; font-size: 0.9em; }")
  html <- c(html, "  </style>")
  html <- c(html, "</head>")
  html <- c(html, "<body>")
  html <- c(html, '<div class="container">')

  # Convert markdown to HTML (simple conversion)
  for (line in md) {
    if (grepl("^# ", line)) {
      html <- c(html, paste0("<h1>", gsub("^# ", "", line), "</h1>"))
    } else if (grepl("^## ", line)) {
      html <- c(html, paste0("<h2>", gsub("^## ", "", line), "</h2>"))
    } else if (grepl("^### ", line)) {
      html <- c(html, paste0("<h3>", gsub("^### ", "", line), "</h3>"))
    } else if (grepl("^\\*\\*.*:\\*\\*$", line)) {
      html <- c(html, paste0("<h4>", gsub("\\*\\*", "", line), "</h4>"))
    } else if (grepl("^- ", line)) {
      if (length(html) == 0 || !grepl("</ul>$", tail(html, 1))) {
        html <- c(html, "<ul>")
      }
      html <- c(html, paste0("<li>", gsub("^- ", "", line), "</li>"))
    } else if (grepl("^\\| ", line) && grepl("\\|$", line)) {
      # Table rows
      if (!any(grepl("<table>", tail(html, 3)))) {
        html <- c(html, "<table>")
      }
      cells <- strsplit(line, "\\|")[[1]]
      cells <- cells[cells != ""]
      cells <- trimws(cells)

      if (grepl("^---", cells[1])) {
        next # Skip separator row
      } else if (grepl("Rank|Model", line)) {
        html <- c(html, "<tr>")
        for (cell in cells) {
          html <- c(html, paste0("<th>", cell, "</th>"))
        }
        html <- c(html, "</tr>")
      } else {
        html <- c(html, "<tr>")
        for (cell in cells) {
          html <- c(html, paste0("<td>", cell, "</td>"))
        }
        html <- c(html, "</tr>")
      }
    } else if (grepl("^---$", line)) {
      if (grepl("</ul>$", tail(html, 1))) {
        # Already closed
      } else if (any(grepl("<table>", tail(html, 20)))) {
        html <- c(html, "</table>")
      }
      html <- c(html, "<hr>")
    } else if (line == "") {
      if (grepl("</ul>$", tail(html, 1))) {
        # Keep ul open
      } else if (grepl("<li>", tail(html, 1))) {
        html <- c(html, "</ul>")
      }
    } else {
      # Regular paragraph
      if (grepl("</ul>$", tail(html, 1))) {
        # ul already closed
      } else if (grepl("<li>", tail(html, 1))) {
        html <- c(html, "</ul>")
      }
      if (any(grepl("<table>", tail(html, 20))) && !any(grepl("</table>", tail(html, 1)))) {
        html <- c(html, "</table>")
      }
      if (nchar(line) > 0) {
        # Handle bold text
        line <- gsub("\\*\\*(.*?)\\*\\*", "<strong>\\1</strong>", line)
        html <- c(html, paste0("<p>", line, "</p>"))
      }
    }
  }

  html <- c(html, "</div>")
  html <- c(html, "</body>")
  html <- c(html, "</html>")

  # Write HTML
  writeLines(html, html_file)
  log_msg(paste("[REPORT] HTML report saved to:", basename(html_file)))

  return(list(md_file = md_file, html_file = html_file))
}

# Enhanced option_list (keeping existing options)
option_list <- list(
  # Output verbosity control
  make_option(c("-q", "--quiet"),
    action = "store_true", default = FALSE,
    help = "Suppress detailed progress messages (less verbose output) [default: %default]"
  ),
  make_option(c("--qs_file"), type = "character", help = "Path to a .qs2 methylRawList, or a legacy .qs file"),
  make_option(c("--sample_sheet"),
    type = "character", default = NULL,
    help = "Path to sample metadata file (Excel or CSV) for covariate adjustment"
  ),

  # Predefined train/test split option
  make_option(c("--train_test_file"),
    type = "character", default = NULL,
    help = "Excel file with predefined train/test assignments (columns: ID, trainTestOverride)"
  ),

  # BED FILE INPUT OPTIONS
  make_option(c("--region_dir"),
    type = "character", default = NULL,
    help = "Directory with windowed BED files for analysis"
  ),
  make_option(c("--window_file"),
    type = "character", default = NULL,
    help = "Single BED file to use for analysis (alternative to --region_dir)"
  ),
  make_option(c("--reproducible"),
    action = "store_true", default = FALSE,
    help = "Enable strict reproducibility mode (disables parallelization) [default: %default]"
  ),
  make_option(c("--filter_standard_chroms"),
    action = "store_true", default = FALSE,
    help = "Filter to standard chromosomes only (1-99, Z, W, X, and Y) [default: %default]"
  ),
  make_option(c("--exclude_sex_chroms"),
    action = "store_true", default = FALSE,
    help = "Exclude sex chromosomes (X, Y, Z, W) from marker selection [default: %default]"
  ),

  # CLUSTERING OPTIONS
  make_option(c("--perform_clustering"),
    action = "store_true", default = TRUE,
    help = "Perform PCA and clustering analysis of DMRs [default: %default]"
  ),
  make_option(c("--n_clusters"),
    type = "integer", default = 0,
    help = "Number of clusters for k-means (0 = auto-determine) [default: %default]"
  ),

  # ANALYSIS PARAMETERS
  make_option(c("--min_accuracy"),
    type = "double", default = 0.7,
    help = "Minimum accuracy threshold to save results [default: %default]"
  ),
  make_option(c("--output_dir"),
    type = "character",
    help = "Output directory for models"
  ),
  make_option(c("--qval"),
    type = "double", default = 0.05, dest = "qval",
    help = "Q-value threshold for DMR significance. --qvalue_threshold sets the same value. A region is kept when q-value < threshold [default: %default]"
  ),
  make_option(c("--qvalue_threshold"),
    type = "double", default = 0.05, dest = "qvalue_threshold",
    help = "Same q-value threshold as --qval. If both are set, the later one is used [default: %default]"
  ),
  make_option(c("--marker_range"),
    type = "character", default = "2:50",
    help = "Range of marker set sizes"
  ),
  make_option(c("--models"),
    type = "character", default = "rf,glmnet,xgboost",
    help = "Models: 'all', categories (fast,biomarker,interpretable,etc), or specific models [default: %default]"
  ),
  make_option(c("--list-models"),
    action = "store_true", default = FALSE,
    help = "Display available models and categories, then exit"
  ),
  make_option(c("--min_cpg"),
    type = "integer", default = 1000,
    help = "Min CpGs per sample [default: %default]"
  ),
  make_option(c("--cores"),
    type = "integer", default = 8,
    help = "Number of cores"
  ),
  make_option(c("--low_memory"),
    action = "store_true", default = FALSE,
    help = "One chromosome at a time, for a machine under about 100 GB, including a laptop. Same DMR test. Longer run. Uses 2 cores unless --cores is set [default: %default]"
  ),
  make_option(c("--min_coverage"),
    type = "integer", default = 10,
    help = "Minimum number of covered bases required inside a window [default: %default]"
  ),
  make_option(c("--min_samples_per_region"),
    type = "double", default = 1.0,
    help = "Min fraction of samples per region"
  ),
  make_option(c("--test_ratio"),
    type = "double", default = 0.3,
    help = "Fraction of data for testing (ignored if --train_test_file specified) [default: %default]"
  ),
  make_option(c("--min_group_size"),
    type = "integer", default = 4,
    help = "Minimum samples required per group for ML analysis [default: %default]"
  ),

  # PLOTTING OPTIONS
  make_option(c("--create_plots"),
    action = "store_true", default = TRUE,
    help = "Create DMR bar plots and heatmaps [default: %default]"
  ),
  make_option(c("--plot_top_n"),
    type = "integer", default = 20,
    help = "Number of top DMRs to plot [default: %default]"
  ),
  make_option(c("--plot_format"),
    type = "character", default = "png",
    help = "Plot output format: png, jpeg, svg, or 'all' for all formats [default: png]"
  ),
  make_option(c("--plot_dpi"),
    type = "integer", default = 300,
    help = "Plot resolution in DPI (dots per inch) [default: 300]"
  ),
  make_option(c("--plot_style"),
    type = "character", default = "nature",
    help = "Figure layout for both ggplot and Python: nature (default), paper, clean, prism, bmj, or minimal. Legends sit under the plot"
  ),
  make_option(c("--palette"),
    type = "character", default = "methylsense",
    help = "Group colours for both ggplot and Python. methylsense matches Control, Suspected and Infected by name. Other choices follow --group_names order: journal, okabe-ito, nord, viridis, scarus, trigger, surgeon, flame, picasso, emperor, garibaldi, trimma, cardinalfish, or a fishualize species name. Hypermethylation stays red and hypomethylation stays blue. --group_colors overrides the group colours"
  ),
  make_option(c("--plot_engine"),
    type = "character", default = "auto",
    help = "Figure drawing: auto (Python when matplotlib is available, otherwise R), python, or r [default: auto]"
  ),

  # OTHER OPTIONS
  make_option(c("--dryrun"),
    action = "store_true", default = FALSE,
    help = "Preview only"
  ),
  make_option(c("--verbose"),
    action = "store_true", default = FALSE,
    help = "Print the full log on screen. The default screen is a short progress view, and the full text is always written to run_log.txt [default: %default]"
  ),
  make_option(c("--debug"),
    action = "store_true", default = FALSE,
    help = "Enable debug output"
  ),
  make_option(c("--force_ml"),
    action = "store_true", default = FALSE,
    help = "Force machine learning analysis even if precomputed files exist"
  ),

  # CV OPTIONS
  make_option(c("--cv_repeats"),
    type = "integer", default = 10,
    help = "Number of cross-validation repeats (0 = disabled) [default: %default]"
  ),
  make_option(c("--nested_cv"),
    action = "store_true", default = FALSE,
    help = "Use nested cross-validation (more rigorous, slower) [default: %default]"
  ),
  make_option(c("--nested_cv_repeats"),
    type = "integer", default = 1,
    help = "Number of times to repeat the entire nested k-fold CV (default: 1). Each repetition uses a different seed for fold partitioning. For publication: use 5."
  ),
  make_option(c("--no_leakage"),
    action = "store_true", default = FALSE,
    help = "Also score each CV fold with markers chosen from that fold's training animals only. The usual all-animal marker list is still reported [default: %default]"
  ),

  # CPG-LEVEL REPORT OPTIONS
  make_option(c("--cpg_report"),
    action = "store_true", default = FALSE,
    help = "Write the CpG table and plots for positions inside DMRs. TRUE or FALSE. FALSE skips this step. DMR tables and models are saved either way [default: %default]"
  ),
  make_option(c("--cpg_top_dmrs"),
    type = "integer", default = 20,
    help = "Number of top DMRs to generate lollipop plots for [default: %default]"
  ),
  make_option(c("--force_cpg"),
    action = "store_true", default = FALSE,
    help = "Force regeneration of CpG report even if already exists"
  ),
  make_option(c("--gtf_file"),
    type = "character", default = NULL,
    help = "GTF annotation file for gene overlay in CpG plots [optional]"
  ),
  make_option(c("--export_bed"),
    action = "store_true", default = TRUE,
    help = "Export DMRs as UCSC browser-compatible BED file [default: TRUE]"
  ),

  # ADD THESE LINES AFTER THE EXISTING make_option() ENTRIES:
  make_option(c("--overdispersion"),
    type = "character", default = "none",
    help = "DMR overdispersion correction passed to calculateDiffMeth: none, MN, or shrinkMN. none is the binomial test [default: %default]"
  ),
  make_option(c("--hyper_threshold"),
    type = "double", default = 5.0,
    help = "Minimum methylation difference for hypermethylation (%) [default: %default]"
  ),
  make_option(c("--hypo_threshold"),
    type = "double", default = -2.0,
    help = "Maximum percent methylation difference for a hypomethylated region. A region passes when meth.diff is at or below this value [default: %default]"
  ),
  make_option(c("--disable_meth_filter"),
    action = "store_true", default = FALSE,
    help = "Disable methylation difference filtering (use only q-value) [default: %default]"
  ),
  make_option(c("--covariate_cols"),
    type = "character", default = NULL,
    help = "Comma-separated column names from sample sheet to use as DMR covariates (e.g., 'Batch,Storage_Days') [default: none]"
  ),

  ## Group names, pos class and treat mapping!
  make_option(c("--group_names"),
    type = "character", default = NULL,
    help = "Comma-separated group names (e.g., 'Control,Infected' or 'Healthy,Disease')"
  ),
  make_option(c("--group_colors"),
    type = "character", default = NULL,
    help = "Comma-separated color codes matching group names (e.g., '#4575b4,#d73027' or 'blue,red')"
  ),
  make_option(c("--positive_class"),
    type = "character", default = NULL,
    help = "Required. The case group. The difference is this group minus --reference_class. The run stops if this is omitted"
  ),
  make_option(c("--reference_class"),
    type = "character", default = NULL,
    help = "Required. The control group. The q-value and the sign both use --positive_class minus this group. Stored as negative_class in the marker file. The run stops if this is omitted"
  ),
  make_option(c("--omnibus"),
    action = "store_true", default = FALSE,
    help = "Select DMRs with an any-group test. The q-value asks whether any group differs, with degrees of freedom equal to the number of groups minus one. The methylation difference is the highest group mean minus the lowest. The classifier still uses --positive_class. Off by default"
  ),
  make_option(c("--treatment_mapping"),
    type = "character", default = NULL,
    help = "Treatment code mapping (e.g., '0=Control,1=Infected' maps numeric codes to names)"
  ),
  # GROUP SIZE OPTIONS
  make_option(c("--allow_small_groups"),
    action = "store_true", default = FALSE,
    help = "Allow groups with fewer samples (risky for train/test split) [default: %default]"
  ),


  ## Software helper functions
  make_option(c("--version"),
    action = "store_true", default = FALSE,
    help = "Show version information and exit"
  ),
  make_option(c("--show_output"),
    action = "store_true", default = FALSE,
    help = "Show detailed output directory structure and exit"
  )
)

# On/off switches are stored as logical values so a launcher can pass
# --verbose FALSE and --filter_standard_chroms TRUE. A bare switch still means TRUE.
for (i in seq_along(option_list)) {
  if (identical(option_list[[i]]@action, "store_true")) {
    option_list[[i]]@action <- "store"
    option_list[[i]]@type <- "logical"
    if (length(option_list[[i]]@metavar) == 0L) {
      option_list[[i]]@metavar <- "TRUE/FALSE"
    }
  }
}
switch_tokens <- unlist(lapply(option_list, function(opti) {
  if (identical(opti@type, "logical")) c(opti@short_flag, opti@long_flag) else character()
}), use.names = FALSE)
switch_tokens <- switch_tokens[!is.na(switch_tokens) & nzchar(switch_tokens)]

normalize_switch_args <- function(args, flags) {
  if (length(args) == 0L) return(args)
  is_bool <- function(x) tolower(x) %in% c("true", "false", "t", "f")
  as_bool <- function(x) if (tolower(x) %in% c("true", "t")) "TRUE" else "FALSE"
  out <- character()
  i <- 1L
  while (i <= length(args)) {
    token <- args[[i]]
    name <- token
    inline <- NULL
    if (grepl("=", token, fixed = TRUE)) {
      name <- sub("=.*", "", token)
      inline <- sub("^[^=]*=", "", token)
    }
    if (name %in% flags) {
      if (!is.null(inline)) {
        out <- c(out, name, as_bool(inline))
        i <- i + 1L
      } else if (i < length(args) && is_bool(args[[i + 1L]])) {
        out <- c(out, name, as_bool(args[[i + 1L]]))
        i <- i + 2L
      } else {
        out <- c(out, name, "TRUE")
        i <- i + 1L
      }
    } else {
      out <- c(out, token)
      i <- i + 1L
    }
  }
  out
}

cli_args <- normalize_switch_args(commandArgs(trailingOnly = TRUE), switch_tokens)

# Parse command line options
opt_parser <- OptionParser(
  option_list = option_list,
  usage = "usage: %prog [options]",
  description = "\nMethylSense: Interpretable ML for Epigenetic Diagnostics"
)
opt <- parse_args(opt_parser, args = cli_args)
set_methylsense_plot_style(opt$plot_style)
set_methylsense_palette(opt$palette)
methylsense_configure_plots(script_dir_theme, opt$plot_engine)

# --qval and --qvalue_threshold are separate options. The later flag wins.
q_flags <- c("--qval", "--qvalue_threshold")
last_q <- NULL
i <- 1L
while (i <= length(cli_args)) {
  token <- cli_args[[i]]
  name <- if (grepl("=", token, fixed = TRUE)) sub("=.*", "", token) else token
  if (name %in% q_flags) {
    if (grepl("=", token, fixed = TRUE)) {
      last_q <- sub("^[^=]*=", "", token)
      i <- i + 1L
    } else if (i < length(cli_args)) {
      last_q <- cli_args[[i + 1L]]
      i <- i + 2L
    } else {
      i <- i + 1L
    }
  } else {
    i <- i + 1L
  }
}
if (!is.null(last_q) && nzchar(last_q)) opt$qval <- as.double(last_q)

# Handle help flag
if (!is.null(opt$help) && opt$help) {
  show_help()
  quit(save = "no", status = 0)
}

# Handle version flag
if (!is.null(opt$version) && opt$version) {
  cat("\n")
  cat("================================================================================\n")
  cat("MethylSense: Interpretable ML for Epigenetic Diagnostics\n")
  cat("================================================================================\n")
  cat(paste0("MethylSense ", METHYLSENSE_VERSION, " (", METHYLSENSE_VERSION_DATE, ")\n"))
  cat(paste0("MethylSense_analysis.R ", SCRIPT_VERSION, " (", SCRIPT_DATE, ")\n"))
  cat("\n")
  cat("For full help: Rscript MethylSense_analysis.R --help\n")
  cat("================================================================================\n")
  quit(save = "no", status = 0)
}

# ===== IMMEDIATE CHECK FOR --list-models (must be first) =====
if (!is.null(opt$`list-models`) && opt$`list-models`) {
  cat("\n[MODEL] Available Machine Learning Models (10 total):\n\n")

  cat("Individual Models:\n")
  cat("  rf         : Random Forest - Ensemble method using decision trees (Speed: medium)\n")
  cat("  glmnet     : Elastic Net - Regularized linear regression (Speed: fast)\n")
  cat("  knn        : k-Nearest Neighbors - Instance-based learning (Speed: fast)\n")
  cat("  lda        : Linear Discriminant Analysis - Linear classification (Speed: fast)\n")
  cat("  svm        : Support Vector Machine - SVM with RBF kernel (Speed: slow)\n")
  cat("  xgboost    : XGBoost - Gradient boosting trees (Speed: slow)\n")
  cat("  nb         : Naive Bayes - Probabilistic classifier, good for genomic data (Speed: fast)\n")
  cat("  ranger     : Ranger RF - Fast Random Forest implementation (Speed: medium)\n")
  cat("  logreg     : Logistic Regression - Linear logistic regression (Speed: fast)\n")
  cat("  nnet       : Neural Network - Feedforward neural network (Speed: medium)\n")

  cat("\n[DATA] Model Categories:\n")
  cat("  all                  : All 10 models\n")
  cat("  fast                 : knn, lda, glmnet, nb, logreg\n")
  cat("  biomarker           : xgboost, rf, glmnet, ranger, svm\n")
  cat("  interpretable       : glmnet, lda, nb, logreg\n")
  cat("  high_performance    : xgboost, rf, ranger\n")
  cat("  ensemble            : rf, xgboost, ranger\n")
  cat("  linear              : glmnet, lda, logreg\n")
  cat("  nonlinear           : rf, svm, knn, xgboost, ranger, nnet\n")

  cat("\n[INFO] Usage Examples:\n")
  cat("  --models all                  # All 10 models\n")
  cat("  --models biomarker           # Biomarker-optimised models\n")
  cat("  --models fast                # Fast models for quick testing\n")
  cat("  --models xgboost,rf,ranger   # Specific models\n")
  cat("\n")

  quit(save = "no", status = 0)
}
# ===== END immediate check =====
# ===== END --list-models check =====

# Windows are read from the BED file. The label is only used in the output folder name.
bed_label <- "bed"

# Parse options:
# Parse the new group options

# Parse group names
if (!is.null(opt$group_names)) {
  group_names_list <- trimws(strsplit(opt$group_names, ",")[[1]])
  log_msg(paste("[DATA] Custom group names:", paste(group_names_list, collapse = " vs ")))
} else {
  group_names_list <- NULL
}

# Parse and validate group colors
group_colors_list <- NULL
if (!is.null(opt$group_colors)) {
  group_colors_list <- trimws(strsplit(opt$group_colors, ",")[[1]])

  # Validate color count matches group count
  if (!is.null(group_names_list) && length(group_colors_list) != length(group_names_list)) {
    stop(paste(
      "[ERROR] Number of colors (", length(group_colors_list),
      ") must match number of groups (", length(group_names_list), ")"
    ))
  }

  # Validate color codes
  invalid_colors <- character()
  for (i in seq_along(group_colors_list)) {
    color <- group_colors_list[i]
    # Try to validate color (R will error if invalid)
    test_color <- tryCatch(
      {
        col2rgb(color)
        TRUE
      },
      error = function(e) {
        FALSE
      }
    )

    if (!test_color) {
      invalid_colors <- c(invalid_colors, color)
    }
  }

  if (length(invalid_colors) > 0) {
    stop(paste(
      "[ERROR] Invalid color codes:", paste(invalid_colors, collapse = ", "),
      "\n[INFO] Use hex codes (#RRGGBB) or R color names (e.g., 'blue', 'red')"
    ))
  }
} else if (!is.null(group_names_list)) {
  group_colors_list <- unname(methylsense_group_colours(group_names_list))
  log_msg(paste("[COLORS] Group colours from palette", methylsense_palette(), ":", paste(group_colors_list, collapse = ", ")))
}

# Create named color vector
if (!is.null(group_colors_list) && !is.null(group_names_list)) {
  names(group_colors_list) <- group_names_list
  methylsense_remember_groups(group_names_list, group_colors_list)
  log_msg(paste("[COLORS] Final group colors:"))
  for (i in seq_along(group_names_list)) {
    log_msg(paste("   ", group_names_list[i], "=", group_colors_list[i]))
  }
}

if (is.null(opt$positive_class) || !nzchar(trimws(opt$positive_class))) {
  stop(paste(
    "[ERROR] --positive_class is required.",
    "Name the case group and include it in --group_names.",
    "Example: --group_names Control,Infected --positive_class Infected"
  ))
}
opt$positive_class <- trimws(opt$positive_class)
if (is.null(group_names_list)) {
  stop("[ERROR] --positive_class requires --group_names to be specified")
}
if (!opt$positive_class %in% group_names_list) {
  stop(paste("[ERROR] --positive_class must be one of:", paste(group_names_list, collapse = ", ")))
}
log_msg(paste("[TARGET] Positive class:", opt$positive_class))
if (is.null(opt$reference_class) || !nzchar(trimws(opt$reference_class))) {
  stop(paste(
    "[ERROR] --reference_class is required.",
    "Name the control group. The difference is --positive_class minus this group.",
    "Example: --group_names Control,Suspected,Infected --positive_class Infected --reference_class Control"
  ))
}
opt$reference_class <- trimws(opt$reference_class)
if (!opt$reference_class %in% group_names_list) {
  stop(paste("[ERROR] --reference_class must be one of:", paste(group_names_list, collapse = ", ")))
}
if (identical(opt$reference_class, opt$positive_class)) {
  stop("[ERROR] --reference_class must be a different group from --positive_class")
}
log_msg(paste("[TARGET] Reference class:", opt$reference_class))

# Validate methylation thresholds
if (opt$hyper_threshold <= 0) {
  stop("[ERROR] --hyper_threshold must be positive (e.g., 5.0 for 5% hypermethylation)")
}

if (opt$hypo_threshold >= 0) {
  stop("[ERROR] --hypo_threshold must be negative (e.g., -2.0 for 2% hypomethylation)")
}

overdispersion_choices <- c(none = "none", mn = "MN", shrinkmn = "shrinkMN")
overdispersion_key <- tolower(trimws(opt$overdispersion))
if (overdispersion_key %in% c("chisq", "chi-square", "chi_square")) {
  stop("[ERROR] --overdispersion Chisq is not an overdispersion method. calculateDiffMeth accepts none, MN, or shrinkMN.")
}
if (!overdispersion_key %in% names(overdispersion_choices)) {
  stop("[ERROR] --overdispersion must be none, MN, or shrinkMN")
}
opt$overdispersion <- overdispersion_choices[[overdispersion_key]]

if (abs(opt$hypo_threshold) > opt$hyper_threshold) {
  log_warning(
    "Hypomethylation threshold has larger absolute value than hypermethylation threshold",
    "This may result in more hypomethylated than hypermethylated DMRs"
  )
}

# Initialize the missing logical variable
if (is.null(opt$disable_meth_filter)) opt$disable_meth_filter <- FALSE

# Initialize any missing logical variables
if (is.null(opt$list_models)) opt$list_models <- FALSE
if (is.null(opt$dryrun)) opt$dryrun <- FALSE
if (is.null(opt$verbose)) opt$verbose <- FALSE
if (is.null(opt$debug)) opt$debug <- FALSE
if (is.null(opt$create_plots)) opt$create_plots <- TRUE
if (is.null(opt$perform_clustering)) opt$perform_clustering <- TRUE
if (is.null(opt$force_ml)) opt$force_ml <- FALSE

# ADD RIGHT AFTER:
if (is.null(opt$cv_repeats)) opt$cv_repeats <- 0
if (is.null(opt$nested_cv)) opt$nested_cv <- FALSE
if (is.null(opt$nested_cv_repeats)) opt$nested_cv_repeats <- 1
if (is.null(opt$no_leakage)) opt$no_leakage <- FALSE
if (is.null(opt$omnibus)) opt$omnibus <- FALSE
noleakage_state <- NULL

if (opt$cv_repeats > 0) {
  log_msg(paste("[CV] Cross-validation enabled:", opt$cv_repeats, "repeats"))
  if (opt$nested_cv) {
    log_msg(paste("[CV] Using nested cross-validation |",
                  opt$cv_repeats, "folds x", opt$nested_cv_repeats, "repetitions =",
                  opt$cv_repeats * opt$nested_cv_repeats, "total evaluations"))
  }
  if (isTRUE(opt$no_leakage)) {
    log_msg("[NOLEAK] Training-set marker check enabled. The usual cross-validation is still reported.")
  }
} else {
  log_msg("[CV] Cross-validation disabled (use --cv_repeats N to enable)")
  if (isTRUE(opt$no_leakage)) {
    log_msg("[NOLEAK] --no_leakage needs --cv_repeats greater than 0. The check will not run.")
  }
}

if (is.null(opt$reproducible)) opt$reproducible <- FALSE
if (is.null(opt$low_memory)) opt$low_memory <- FALSE

# ================================================================================
# SLURM ENVIRONMENT DETECTION AND CORE ALLOCATION
# ================================================================================
# Detect SLURM allocation and adjust cores if running on cluster
if (Sys.getenv("SLURM_CPUS_PER_TASK") != "") {
  slurm_cores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK"))
  log_msg(paste("[SLURM] Detected SLURM_CPUS_PER_TASK:", slurm_cores))
  if (opt$cores > slurm_cores) {
    log_msg(paste("[SLURM] Reducing --cores from", opt$cores, "to", slurm_cores, "to match SLURM allocation"))
    opt$cores <- slurm_cores
  }
} else if (Sys.getenv("SLURM_JOB_CPUS_PER_NODE") != "") {
  slurm_cores <- as.integer(Sys.getenv("SLURM_JOB_CPUS_PER_NODE"))
  log_msg(paste("[SLURM] Detected SLURM_JOB_CPUS_PER_NODE:", slurm_cores))
  if (opt$cores > slurm_cores) {
    log_msg(paste("[SLURM] Reducing --cores from", opt$cores, "to", slurm_cores, "to match SLURM allocation"))
    opt$cores <- slurm_cores
  }
}

# A low-memory run keeps the parallel workers off the CpG object.
# Two cores is the default unless the command already set --cores.
if (isTRUE(opt$low_memory)) {
  log_msg("[LOWMEM] One chromosome at a time. The DMR test is unchanged and the run takes longer.")
  user_set_cores <- any(grepl("^--cores($|=)", cli_args))
  if (!isTRUE(opt$reproducible) && !user_set_cores && opt$cores > 2L) {
    log_msg("[LOWMEM] Using 2 cores. Pass --cores to use more.")
    opt$cores <- 2L
  }
}

# REPRODUCIBILITY SETTINGS - CONDITIONAL BASED ON FLAG
if (opt$reproducible) {
  log_msg("[LOCKED] REPRODUCIBILITY MODE ENABLED - Disabling parallelization")
  Sys.setenv(OMP_NUM_THREADS = 1)
  options(mc.cores = 1)
  set.seed(123)
  RNGkind(sample.kind = "Rounding")
  log_msg("   * Single-core mode enforced")
  log_msg("   * RNG seed fixed at 123")
  log_msg("   * All parallel operations disabled")
} else {
  log_msg("[FAST] PERFORMANCE MODE ENABLED - Using parallel processing")
  log_msg(paste("   * Available cores:", opt$cores))

  # Register parallel backend for caret/foreach
  cl <- makeCluster(opt$cores, outfile = if (.Platform$OS.type == "windows") "NUL" else "/dev/null")
  registerDoParallel(cl)

  # SECURITY FIX: Guarantee cluster cleanup even on errors
  on.exit(
    {
      if (exists("cl")) {
        try(stopCluster(cl), silent = TRUE)
        log_msg("[CLEANUP] Parallel cluster stopped")
      }
    },
    add = TRUE
  )

  # Keep OpenMP at 1 inside each PSOCK worker. Setting this to opt$cores
  # lets every worker spawn that many threads and stalls forests on the node.
  Sys.setenv(OMP_NUM_THREADS = 1)
  Sys.setenv(OPENBLAS_NUM_THREADS = 1)
  Sys.setenv(MKL_NUM_THREADS = 1)
  options(mc.cores = opt$cores)
  set.seed(123)
  log_msg("   * Parallel backend registered with doParallel")
  log_msg("   * OpenMP threads limited to 1 per process (avoids nested oversubscription)")
  log_msg("   * Note: Results may vary slightly due to parallel execution order")

  # RAM usage warning for high core counts
  if (opt$cores > 4) {
    estimated_ram_gb <- opt$cores * 2
    log_msg(paste0(
      "   * WARNING: Using ", opt$cores, " cores may require approximately ",
      estimated_ram_gb, " GB RAM"
    ))
    log_msg("   * Parallel processing creates multiple dataset copies in memory")
    log_msg("   * Consider reducing --cores if system runs out of memory")
  }
}

# ================================================================================
# ADAPTIVE CV FOLD CALCULATION
# ================================================================================
# Calculate optimal CV folds based on available cores
# Caret parallelises across CV folds, so folds = parallel workers
# Range: 5-10 folds (standard practice, scaled to cores)
cv_folds <- min(10, max(5, opt$cores))

# A stratified fold needs one animal from the smallest class. The requested
# fold count is only a ceiling.
cv_fold_count <- function(labels, requested = cv_folds) {
  labels <- labels[!is.na(labels)]
  counts <- as.integer(table(labels))
  smallest <- if (length(counts) == 0L) 2L else min(counts)
  capped <- min(as.integer(requested), as.integer(smallest), length(labels))
  if (!is.finite(capped) || capped < 2L) 2L else as.integer(capped)
}

log_msg(paste("[CV] Adaptive CV folds set to:", cv_folds, "based on", opt$cores, "available cores"))
log_msg("   * Caret parallelises across CV folds (not repeats)")
log_msg(paste("   * With", cv_folds, "folds, up to", cv_folds, "cores will be utilised simultaneously"))
log_msg("   * A training split with a smaller class uses fewer folds")

if (cv_folds < opt$cores) {
  log_msg(paste("   * NOTE:", opt$cores - cv_folds, "cores may be underutilised (capped at 10-fold CV)"))
}

# ---------------------------
# UPDATED TRAIN/TEST SPLIT FUNCTIONS WITH ORGANISED OUTPUT
# ---------------------------

# Function to load and validate train/test assignments from Excel
load_train_test_assignments <- function(file_path) {
  log_analysis_step("Loading train/test assignments", basename(file_path))

  # Check if file exists
  if (!file.exists(file_path)) {
    log_error(paste("Train/test file not found:", file_path))
    stop(paste("[ERROR] Train/test file not found:", file_path))
  }

  # Try to read Excel file
  tryCatch(
    {
      # Read Excel file
      assignments <- read_excel(file_path)
      log_file_operation("Loaded Excel file", file_path, paste(nrow(assignments), "rows"))

      # Check required columns
      required_cols <- c("ID", "trainTestOverride")
      missing_cols <- setdiff(required_cols, colnames(assignments))

      if (length(missing_cols) > 0) {
        error_msg <- paste("Missing required columns in Excel file:", paste(missing_cols, collapse = ", "))
        log_error(error_msg, "Excel file validation")
        stop(paste("[ERROR]", error_msg, "\n[INFO] Excel file must have columns: ID, trainTestOverride"))
      }

      # Clean and validate data
      assignments <- assignments %>%
        filter(!is.na(ID) & !is.na(trainTestOverride)) %>%
        mutate(
          ID = as.character(ID),
          trainTestOverride = tolower(trimws(as.character(trainTestOverride)))
        )

      # Validate trainTestOverride values
      valid_values <- c("train", "test")
      invalid_assignments <- assignments[!assignments$trainTestOverride %in% valid_values, ]

      if (nrow(invalid_assignments) > 0) {
        log_warning("Invalid trainTestOverride values found", "Data validation")
        for (i in 1:min(5, nrow(invalid_assignments))) {
          log_msg(paste("   Invalid entry - ID:", invalid_assignments$ID[i], "-> Value:", invalid_assignments$trainTestOverride[i]))
        }
        error_msg <- paste("trainTestOverride must be 'train' or 'test' only. Found invalid values in", nrow(invalid_assignments), "rows")
        log_error(error_msg, "Data validation")
        stop(paste("[ERROR]", error_msg))
      }

      # Check for duplicates
      duplicate_ids <- assignments$ID[duplicated(assignments$ID)]
      if (length(duplicate_ids) > 0) {
        error_msg <- paste("Duplicate sample IDs found:", paste(head(duplicate_ids, 5), collapse = ", "))
        log_error(error_msg, "Data validation")
        stop(paste("[ERROR]", error_msg))
      }

      # Summary
      assignment_table <- table(assignments$trainTestOverride)
      log_analysis_step(
        "Train/test assignments validated",
        paste("Train:", assignment_table["train"], "| Test:", assignment_table["test"])
      )

      return(assignments)
    },
    error = function(e) {
      log_error(paste("Error reading Excel file:", e$message), "File I/O")
      stop(paste(
        "[ERROR] Error reading Excel file:", e$message,
        "\n[INFO] Ensure file is a valid Excel (.xlsx) file with columns: ID, trainTestOverride"
      ))
    }
  )
}
# Function to apply predefined train/test split (FIXED)
apply_predefined_split <- function(input_data, assignments, sample_names, output_dirs) {
  log_analysis_step("Applying predefined train/test split")

  # Create sample ID mapping
  sample_mapping <- data.frame(
    methylkit_id = sample_names,
    sample_number = as.character(1:length(sample_names)),
    stringsAsFactors = FALSE
  )

  # Try to match assignments with different ID formats
  matched_assignments <- assignments
  matched_count <- 0

  # Direct ID matching
  direct_matches <- assignments$ID %in% sample_mapping$methylkit_id
  if (sum(direct_matches) > 0) {
    log_msg(paste("[OK] Direct ID matches:", sum(direct_matches)))
    matched_count <- matched_count + sum(direct_matches)
  }

  # Sample number matching
  number_matches <- assignments$ID %in% sample_mapping$sample_number
  if (sum(number_matches) > 0) {
    log_msg(paste("[OK] Sample number matches:", sum(number_matches)))
    matched_count <- matched_count + sum(number_matches)
  }

  # Match again with a sample_ prefix
  sample_prefix_ids <- paste0("sample_", assignments$ID)
  prefix_matches <- sample_prefix_ids %in% sample_mapping$methylkit_id
  if (sum(prefix_matches) > 0) {
    log_msg(paste("[OK] Sample prefix matches:", sum(prefix_matches)))
    assignments$ID[prefix_matches] <- sample_prefix_ids[prefix_matches]
    matched_count <- matched_count + sum(prefix_matches)
  }

  if (matched_count == 0) {
    log_error("No sample ID matches found", "ID matching")
    debug_msg("Available methylKit sample IDs:")
    for (i in 1:min(10, length(sample_names))) {
      debug_msg(paste("   ", i, ":", sample_names[i]))
    }
    debug_msg("Assignment file sample IDs (first 10):")
    for (i in 1:min(10, nrow(assignments))) {
      debug_msg(paste("   ", i, ":", assignments$ID[i]))
    }
    stop(paste(
      "[ERROR] Could not match any sample IDs between methylKit data and assignment file.",
      "\n[INFO] Check that sample IDs in Excel file match methylKit sample names"
    ))
  }

  # Create final train/test indices
  train_indices <- c()
  test_indices <- c()
  unmatched_samples <- c()

  for (i in 1:length(sample_names)) {
    sample_id <- sample_names[i]
    sample_num <- as.character(i)

    # Find assignment for this sample
    assignment_row <- assignments[assignments$ID == sample_id |
      assignments$ID == sample_num |
      assignments$ID == paste0("sample_", sample_num), ]

    if (nrow(assignment_row) == 1) {
      if (assignment_row$trainTestOverride == "train") {
        train_indices <- c(train_indices, i)
      } else {
        test_indices <- c(test_indices, i)
      }
    } else {
      unmatched_samples <- c(unmatched_samples, sample_id)
    }
  }

  # Validate results
  if (length(unmatched_samples) > 0) {
    log_warning(paste("Unmatched samples (will be excluded):", length(unmatched_samples)), "Split validation")

    # SAVE UNMATCHED SAMPLES TO ORGANIZED DIRECTORY (create on-demand)
    if (length(unmatched_samples) > 0) {
      dir.create(output_dirs$unmatched_samples, recursive = TRUE, showWarnings = FALSE)
      unmatched_file <- file.path(output_dirs$unmatched_samples, "unmatched_samples.csv")
      write.csv(data.frame(unmatched_sample_id = unmatched_samples),
        unmatched_file,
        row.names = FALSE
      )
      log_file_operation("Saved unmatched samples", unmatched_file, paste(length(unmatched_samples), "samples"))
    }
  }

  if (length(train_indices) == 0 || length(test_indices) == 0) {
    log_error("Train/test split resulted in empty train or test set", "Split validation")
    stop("[ERROR] Train/test split resulted in empty train or test set")
  }

  # Use input_data parameter
  train_labels <- input_data$label[train_indices]
  test_labels <- input_data$label[test_indices]

  train_table <- table(train_labels)
  test_table <- table(test_labels)

  log_analysis_step(
    "Predefined split results",
    paste("Train:", length(train_indices), "| Test:", length(test_indices))
  )

  # Return data from input_data parameter
  return(list(
    train_indices = train_indices,
    test_indices = test_indices,
    train_data = input_data[train_indices, ], #
    test_data = input_data[test_indices, ], #
    matched_samples = length(train_indices) + length(test_indices),
    unmatched_samples = unmatched_samples
  ))
}

# ---------------------------
# HELPER FUNCTIONS
# ---------------------------

# Helper functions:

# Simple cache key generator
generate_regioncounts_cache_key <- function(meth, gr, min_coverage) {
  # Generate a simple hash-based cache key for regionCounts operations
  # Generate a hash-based cache key from the input parameters

  # Get sample IDs and region count
  n_samples <- length(meth)
  n_regions <- length(gr)

  # Create a simple key based on parameters
  key_string <- paste(
    "samples", n_samples,
    "regions", n_regions,
    "mincov", min_coverage,
    sep = "_"
  )

  # Add a hash of the genomic ranges
  if (requireNamespace("digest", quietly = TRUE)) {
    gr_hash <- digest::digest(paste(seqnames(gr), start(gr), end(gr), collapse = ""))
    key_string <- paste(key_string, substr(gr_hash, 1, 8), sep = "_")
  }

  return(key_string)
}

process_treatment_groups <- function(treatment_info, group_names = NULL, treatment_mapping = NULL) {
  log_analysis_step("Processing treatment groups")

  original_treatment <- treatment_info
  # Always sort numeric treatment codes so --group_names binds deterministically
  # (e.g. 0 -> first name, 1 -> second name) regardless of sample-sheet row order
  # and matches methylKit / extract_cpg_details().
  unique_treatments <- sort(unique(original_treatment))

  log_msg(paste("[DATA] Original treatment codes:", paste(unique_treatments, collapse = ", ")))

  # Apply treatment mapping if provided
  if (!is.null(treatment_mapping)) {
    log_msg("[PROCESS] Applying treatment code mapping...")

    # Parse mapping (format: "0=Control,1=Aspergillus_Infected")
    mapping_pairs <- strsplit(treatment_mapping, ",")[[1]]
    mapping_dict <- list()
    mapped_names_in_order <- character(length(mapping_pairs))

    for (i in seq_along(mapping_pairs)) {
      pair <- mapping_pairs[i]
      parts <- strsplit(trimws(pair), "=")[[1]]
      if (length(parts) == 2) {
        code <- trimws(parts[1])
        name <- trimws(parts[2])
        mapping_dict[[code]] <- name
        mapped_names_in_order[i] <- name
        log_msg(paste("   Code", code, "->", name))
      }
    }

    # Apply mapping
    mapped_treatment <- sapply(original_treatment, function(x) {
      key <- as.character(x)
      if (key %in% names(mapping_dict)) {
        return(mapping_dict[[key]])
      } else {
        return(paste0("Group_", x)) # Fallback
      }
    })

    # De-duplicate levels while preserving first-seen order
    # This handles cases like 1=Aspergillosis,2=Aspergillosis (group collapsing)
    unique_levels <- unique(mapped_names_in_order)

    if (length(unique_levels) < length(mapped_names_in_order)) {
      collapsed_codes <- list()
      for (name in unique_levels) {
        codes <- names(mapping_dict)[sapply(mapping_dict, function(x) x == name)]
        if (length(codes) > 1) {
          collapsed_codes[[name]] <- codes
        }
      }
      log_msg("[COLLAPSE] Detected duplicate group names in treatment mapping - collapsing:")
      for (name in names(collapsed_codes)) {
        log_msg(paste("   Codes", paste(collapsed_codes[[name]], collapse = " + "), "->", name))
      }
      log_msg(paste("[COLLAPSE] Reduced from", length(mapped_names_in_order), "to", length(unique_levels), "unique groups"))
    }

    treatment_labels <- factor(mapped_treatment, levels = unique_levels)
  } else if (!is.null(group_names)) {
    # Use provided group names
    if (length(group_names) != length(unique_treatments)) {
      stop(paste(
        "[ERROR] Number of group names (", length(group_names),
        ") doesn't match number of treatment groups (", length(unique_treatments), ")"
      ))
    }

    log_msg("[PROCESS] Applying custom group names...")
    name_mapping <- setNames(group_names, unique_treatments)

    for (i in seq_along(unique_treatments)) {
      log_msg(paste("   Code", unique_treatments[i], "->", group_names[i]))
    }

    mapped_treatment <- sapply(original_treatment, function(x) name_mapping[[as.character(x)]])
    treatment_labels <- factor(mapped_treatment, levels = group_names)
  } else {
    # Default: use generic Group_ labels
    log_msg("[DATA] Using default group labels...")
    treatment_labels <- factor(paste0("Group_", original_treatment))
  }

  # Log final group distribution
  group_table <- table(treatment_labels)
  log_msg("[DATA] Final treatment groups:")
  for (i in 1:length(group_table)) {
    log_msg(paste("   ", names(group_table)[i], ":", group_table[i], "samples"))
  }

  # Store group colors if provided
  group_colors <- NULL
  if (exists("group_colors_list", envir = .GlobalEnv) && !is.null(group_colors_list)) {
    group_colors <- group_colors_list
  }

  return(list(
    labels = treatment_labels,
    original_codes = original_treatment,
    group_names = levels(treatment_labels),
    group_colors = group_colors
  ))
}

# Name each row of a marker matrix with the methylKit sample id, then look up
# its label by that id. A positional slice is used only when the two vectors
# already have the same length and no sample ids are available.
stamp_sample_ids <- function(x) {
  uid <- character(0)
  if (exists("united", inherits = TRUE)) {
    uid <- tryCatch(methylKit::getSampleID(get("united", inherits = TRUE)), error = function(e) character(0))
  }
  if (length(uid) != nrow(x) && exists("meth", inherits = TRUE)) {
    uid <- tryCatch(methylKit::getSampleID(get("meth", inherits = TRUE)), error = function(e) character(0))
  }
  if (length(uid) == nrow(x)) {
    rownames(x) <- uid
  }
  x
}

labels_for_samples <- function(sample_ids, n_samples) {
  named <- NULL
  if (exists("sample_labels_vec", inherits = TRUE)) {
    candidate <- get("sample_labels_vec", inherits = TRUE)
    if (!is.null(candidate) && length(candidate) > 0 && !is.null(names(candidate))) {
      named <- candidate
    }
  }
  if (is.null(named) && exists("treatment_info", inherits = TRUE) && exists("meth", inherits = TRUE)) {
    lab <- get("treatment_info", inherits = TRUE)
    meth_ids <- tryCatch(methylKit::getSampleID(get("meth", inherits = TRUE)), error = function(e) character(0))
    if (length(lab) == length(meth_ids) && length(meth_ids) > 0) {
      named <- stats::setNames(as.character(lab), meth_ids)
    }
  }
  if (!is.null(sample_ids) && !is.null(named) && length(sample_ids) == n_samples && all(sample_ids %in% names(named))) {
    values <- as.character(named[sample_ids])
    lv <- if (exists("treatment_info", inherits = TRUE) && is.factor(get("treatment_info", inherits = TRUE))) {
      levels(get("treatment_info", inherits = TRUE))
    } else {
      unique(values)
    }
    return(factor(values, levels = lv))
  }
  lab <- if (exists("treatment_processed", inherits = TRUE) && !is.null(get("treatment_processed", inherits = TRUE))) {
    get("treatment_processed", inherits = TRUE)$labels
  } else if (exists("treatment_info", inherits = TRUE)) {
    get("treatment_info", inherits = TRUE)
  } else {
    NULL
  }
  if (is.null(lab) || length(lab) != n_samples) {
    stop(paste(
      "[ERROR] The marker matrix has", n_samples,
      "samples and the treatment labels have", length(lab),
      ". Sample ids could not be matched."
    ))
  }
  factor(lab)
}

finite_or_na <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0L) {
    NA_real_
  } else if (length(x) == 1L) {
    x
  } else {
    mean(x)
  }
}

# ---------------------------
# WINDOW GENERATION FUNCTIONS - NOT INCLUDED
# ---------------------------
# Window generation is handled by external tools (e.g., GenomeToWindows).
# Users must provide their own BED files for genomic window analysis.
# ---------------------------

# Placeholder function for removed window generation
# ---------------------------
# DMR clustering function
# ---------------------------
perform_dmr_clustering <- function(methylation_matrix, dmrs, treatment_groups, output_dir, region_label) {
  if (!is.null(output_dir) && nzchar(output_dir)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  }
  log_msg("Performing PCA and clustering analysis of DMRs")

  tryCatch(
    {
      if (ncol(methylation_matrix) < 3 || nrow(methylation_matrix) < 3) {
        verbose_msg("Insufficient data for clustering analysis")
        return(NULL)
      }

      # Ensure dmrs matches the methylation matrix dimensions
      n_dmrs_to_use <- min(nrow(dmrs), ncol(methylation_matrix))
      dmrs_subset <- dmrs[1:n_dmrs_to_use, ]

      # Handle missing values
      meth_matrix_clean <- methylation_matrix[, 1:n_dmrs_to_use, drop = FALSE]

      for (col in 1:ncol(meth_matrix_clean)) {
        col_data <- meth_matrix_clean[, col]
        if (any(is.na(col_data))) {
          median_val <- median(col_data, na.rm = TRUE)
          if (is.na(median_val)) median_val <- 50
          meth_matrix_clean[is.na(meth_matrix_clean[, col]), col] <- median_val
        }
      }

      # Add cluster info
      dmrs_subset$cluster <- 1 # Simple default clustering

      return(list(
        dmrs_with_clusters = dmrs_subset,
        n_clusters = 1
      ))
    },
    error = function(e) {
      log_msg(paste("Error in clustering analysis:", e$message))
      return(NULL)
    }
  )
}

# ---------------------------
# Progress bar functions
# ---------------------------

create_progress_bar <- function(total, prefix = "", width = 50) {
  list(
    total = total,
    current = 0,
    prefix = prefix,
    width = width,
    start_time = Sys.time()
  )
}

update_progress_bar <- function(pb, current = NULL, suffix = "") {
  if (is.null(current)) {
    pb$current <- pb$current + 1
  } else {
    pb$current <- current
  }
  if (pb$total < 1) {
    return(pb)
  }

  if (exists("opt") && (isTRUE(opt$quiet) || isTRUE(opt$verbose))) {
    return(pb)
  }
  pb
}

# ---------------------------
# CONFIDENCE INTERVAL CALCULATION
# ---------------------------
pooled_prediction_auc <- function(pred_df, classes) {
  actual <- as.character(pred_df$actual)
  prob_col <- function(cl) paste0("prob_", cl)
  if (length(classes) == 2) {
    if (is.null(opt$positive_class) || is.null(opt$reference_class) ||
      !opt$positive_class %in% classes || !opt$reference_class %in% classes) {
      return(NA_real_)
    }
    pos <- opt$positive_class
    neg <- opt$reference_class
    if (!prob_col(pos) %in% names(pred_df) || length(unique(actual)) < 2) {
      return(NA_real_)
    }
    return(tryCatch(
      as.numeric(pROC::auc(pROC::roc(
        response = actual, predictor = pred_df[[prob_col(pos)]],
        levels = c(neg, pos), direction = "<", quiet = TRUE
      ))),
      error = function(e) NA_real_
    ))
  }
  vals <- vapply(classes, function(cl) {
    y <- as.integer(actual == cl)
    if (!prob_col(cl) %in% names(pred_df) || length(unique(y)) < 2) {
      return(NA_real_)
    }
    tryCatch(
      as.numeric(pROC::auc(pROC::roc(
        response = y, predictor = pred_df[[prob_col(cl)]],
        levels = c(0, 1), direction = "<", quiet = TRUE
      ))),
      error = function(e) NA_real_
    )
  }, numeric(1))
  if (any(is.finite(vals))) mean(vals, na.rm = TRUE) else NA_real_
}

calculate_confidence_intervals <- function(values, confidence = 0.95) {
  # t interval over the folds where the metric is defined
  values <- values[is.finite(values)]
  n <- length(values)
  if (n == 0) {
    return(list(mean = NA_real_, lower = NA_real_, upper = NA_real_, sd = NA_real_))
  }
  if (n < 2) {
    return(list(mean = mean(values), lower = NA, upper = NA, sd = 0))
  }

  mean_val <- mean(values, na.rm = TRUE)
  sd_val <- sd(values, na.rm = TRUE)
  se_val <- sd_val / sqrt(n)

  # Use t-distribution for small samples
  t_crit <- qt((1 + confidence) / 2, df = n - 1)
  margin <- t_crit * se_val

  # Every caller passes a proportion, so the interval is kept inside 0 to 1
  list(
    mean = mean_val,
    lower = max(0, mean_val - margin),
    upper = min(1, mean_val + margin),
    sd = sd_val
  )
}

# ---------------------------
# MODEL TRAINING HELPER FOR CV
# ---------------------------
perform_model_training <- function(model_name, train_data, ctrl, model_specs, tune_length = 3) {
  # The grids match the saved model. The caller supplies the resampling scheme.
  sink(nullfile())

  model_fit <- NULL
  fold_n <- cv_fold_count(train_data$label)
  nb_metric <- if (exists("metric", inherits = TRUE)) get("metric", inherits = TRUE) else "Accuracy"

  tryCatch(
    {
      if (model_name == "svm") {
        n_classes <- length(levels(train_data$label))

        if (n_classes == 2) {
          svm_ctrl <- trainControl(
            method = "cv", number = fold_n,
            classProbs = TRUE, summaryFunction = twoClassSummary,
            savePredictions = "final", allowParallel = FALSE, verboseIter = FALSE
          )
          svm_metric <- "ROC"
        } else {
          svm_ctrl <- trainControl(
            method = "cv", number = fold_n,
            classProbs = TRUE, summaryFunction = multiClassSummary,
            savePredictions = "final", allowParallel = FALSE, verboseIter = FALSE
          )
          svm_metric <- "Accuracy"
        }

        svm_grid <- expand.grid(sigma = c(0.01, 0.1), C = c(0.1, 1))
        model_fit <- train_svm_radial(train_data, svm_ctrl, svm_grid, svm_metric)
      } else if (model_name == "xgboost") {
        xgb_ctrl <- trainControl(
          method = "cv", number = fold_n,
          classProbs = TRUE, summaryFunction = multiClassSummary,
          savePredictions = "final", allowParallel = FALSE,
          verboseIter = FALSE
        )
        xgb_grid <- expand.grid(
          nrounds = c(50, 100), max_depth = c(3, 6),
          eta = 0.1, gamma = 0, colsample_bytree = 1,
          min_child_weight = 1, subsample = 1
        )
        model_fit <- train_quietly(label ~ .,
          data = train_data, method = model_specs[[model_name]],
          trControl = xgb_ctrl, tuneGrid = xgb_grid,
          metric = "Accuracy", verbose = 0, nthread = 1
        )
      } else if (model_name == "nb") {
        if (isTRUE(opt$reproducible)) set.seed(7)
        nb_grid <- expand.grid(usekernel = TRUE, adjust = 1, fL = c(0.2, 0.5, 0.8))
        model_fit <- train_quietly(label ~ .,
          data = train_data, method = "nb", metric = nb_metric,
          trControl = ctrl, tuneGrid = nb_grid
        )
      } else if (model_name == "logreg") {
        model_fit <- train_quietly(label ~ .,
          data = train_data, method = model_specs[[model_name]],
          trControl = ctrl, family = "binomial",
          metric = "Accuracy", verbose = FALSE
        )
      } else if (model_name == "nnet") {
        nnet_grid <- expand.grid(size = c(3, 5), decay = c(0, 0.1))
        nnet_ctrl <- trainControl(
          method = "cv", number = fold_n,
          classProbs = TRUE, allowParallel = FALSE,
          verboseIter = FALSE
        )
        model_fit <- train_quietly(label ~ .,
          data = train_data, method = "nnet",
          trControl = nnet_ctrl, tuneGrid = nnet_grid,
          preProcess = c("center", "scale"),
          metric = "Accuracy", trace = FALSE, linout = FALSE, maxit = 100
        )
      } else if (model_name == "glmnet") {
        model_fit <- train_quietly(label ~ .,
          data = train_data, method = "glmnet",
          trControl = ctrl, preProcess = c("center", "scale"),
          metric = "Accuracy", tuneLength = 10, verbose = FALSE
        )
      } else if (model_name == "ranger") {
        n_features <- ncol(train_data) - 1
        mtry_values <- unique(sort(c(
          max(1, floor(sqrt(n_features))),
          max(1, floor(n_features / 3)),
          max(1, floor(n_features / 2))
        )))
        mtry_values <- mtry_values[mtry_values <= n_features & mtry_values > 0]

        ranger_grid <- expand.grid(
          mtry = mtry_values,
          splitrule = c("gini", "extratrees"),
          min.node.size = c(1, 5)
        )

        model_fit <- train_quietly(label ~ .,
          data = train_data, method = "ranger",
          trControl = ctrl, tuneGrid = ranger_grid,
          metric = "Accuracy", verbose = FALSE, importance = "impurity",
          num.threads = 1
        )
      } else if (model_name %in% c("knn", "lda")) {
        model_fit <- train_quietly(label ~ .,
          data = train_data,
          method = model_specs[[model_name]],
          trControl = ctrl,
          preProcess = c("center", "scale", "zv"),
          metric = "Accuracy", tuneLength = 3
        )
      } else {
        model_fit <- train_quietly(label ~ .,
          data = train_data,
          method = model_specs[[model_name]],
          trControl = ctrl,
          preProcess = c("center", "scale"),
          metric = "Accuracy",
          tuneLength = tune_length
        )
      }
    },
    error = function(e) {
      sink()
      stop(paste("Model training failed:", e$message))
    }
  )

  sink()
  return(model_fit)
}

# ---------------------------
# CROSS-VALIDATION WITH NESTED CV SUPPORT
# ---------------------------
perform_cross_validation <- function(ml_data_subset, model_name, model_specs,
                                     ctrl, metric, n_repeats, output_dir,
                                     reg_label, n_markers, nested = FALSE,
                                     n_cv_repeats = 1, result_tag = "",
                                     feature_split = NULL) {
  log_msg("========== CV INFO START ==========")
  log_msg(paste("Region:", reg_label))
  log_msg(paste("Model:", model_name))
  log_msg(paste("Markers:", n_markers))
  log_msg(paste("Data dimensions:", nrow(ml_data_subset), "rows x", ncol(ml_data_subset), "cols"))
  log_msg(paste("Classes:", paste(levels(ml_data_subset$label), collapse = ", ")))
  log_msg(paste("Class counts:", paste(table(ml_data_subset$label), collapse = ", ")))
  log_msg(paste("N folds/repeats:", n_repeats))
  log_msg(paste("Nested:", nested))
  if (nested) log_msg(paste("Nested CV repetitions:", n_cv_repeats))
  if (nzchar(result_tag)) {
    log_msg("[NOLEAK] Markers for this pass come from the training animals only")
  }
  feature_only <- ml_data_subset[, setdiff(names(ml_data_subset), "label"), drop = FALSE]
  if (anyNA(feature_only)) {
    log_msg("[DATA] Missing marker values are filled inside each fold from that fold's training animals")
  }
  log_msg("====================================")
  flush.console()

  # Initialize storage
  fold_roc_data <- list()
  all_predictions <- list()

  if (nested) {
    total_evaluations <- n_repeats * n_cv_repeats
    log_msg(paste("[NESTED CV] Starting", n_repeats, "outer folds x", n_cv_repeats,
                  "repetitions =", total_evaluations, "total evaluations for", model_name))
  } else {
    log_msg(paste("[CV] Starting", n_repeats, "repeats for", model_name))
  }

  # Initialize results storage
  cv_results <- data.frame(
    fold_num = integer(),
    accuracy = numeric(),
    auc = numeric(),
    mean_sensitivity = numeric(),
    mean_specificity = numeric(),
    pos_class_sensitivity = numeric(),
    pos_class_specificity = numeric(),
    mean_f1 = numeric(),
    train_samples = integer(),
    test_samples = integer(),
    stringsAsFactors = FALSE
  )

  # Additional storage for nested CV
  if (nested) {
    hyperparameter_results <- data.frame(
      fold_num = integer(),
      best_params = character(),
      inner_cv_score = numeric(),
      stringsAsFactors = FALSE
    )
  }

  # Determine loop structure based on CV type
  if (nested) {
    # Nested CV: repeat the entire k-fold procedure n_cv_repeats times
    eval_counter <- 0
    for (rep_idx in 1:n_cv_repeats) {
      # Create non-overlapping stratified folds for this repetition
      set.seed(123 + (rep_idx - 1) * 10)
      nested_folds <- createFolds(ml_data_subset$label, k = n_repeats, list = TRUE)

      if (n_cv_repeats > 1) {
        log_msg(paste("  [NESTED CV] Repetition", rep_idx, "of", n_cv_repeats))
      }

      # Small classes do not fill every requested fold. Only folds that exist are evaluated.
      for (fold_idx in seq_along(nested_folds)) {
        if (length(nested_folds[[fold_idx]]) < 1L) next
        eval_counter <- eval_counter + 1
        verbose_msg(paste("  Outer fold", fold_idx, "of", n_repeats,
                          if (n_cv_repeats > 1) paste0("(rep ", rep_idx, ")") else ""))

        suppressWarnings({
          capture.output(
            {
              tryCatch(
                {
                  # Nested CV: use pre-created non-overlapping stratified folds
                  test_indices <- nested_folds[[fold_idx]]
                  train_indices <- setdiff(1:nrow(ml_data_subset), test_indices)

                  train_data_outer <- ml_data_subset[train_indices, ]
                  test_data_outer <- ml_data_subset[test_indices, ]
                  if (is.function(feature_split)) {
                    split_data <- feature_split(train_indices, test_indices)
                    train_data_outer <- split_data$train
                    test_data_outer <- split_data$test
                  }
                  imputed_fold <- impute_from_training(train_data_outer, test_data_outer)
                  train_data_outer <- imputed_fold$train
                  test_data_outer <- imputed_fold$test

                  # Inner CV for hyperparameter tuning
                  verbose_msg(paste("    Inner CV for hyperparameter tuning..."))

                  inner_ctrl <- trainControl(
                    method = "cv",
                    number = cv_fold_count(train_data_outer$label),
                    classProbs = TRUE,
                    savePredictions = "none",
                    allowParallel = FALSE,
                    verboseIter = FALSE
                  )

                  model_fit_cv <- perform_model_training(
                    model_name = model_name,
                    train_data = train_data_outer,
                    ctrl = inner_ctrl,
                    model_specs = model_specs,
                    tune_length = 5
                  )

                  best_params <- as.character(jsonlite::toJSON(model_fit_cv$bestTune))
                  score_col <- model_fit_cv$metric
                  if (is.null(score_col) || !score_col %in% names(model_fit_cv$results)) {
                    score_col <- metric
                  }
                  inner_vals <- model_fit_cv$results[[score_col]]
                  inner_score <- if (is.null(inner_vals)) NA_real_ else finite_or_na(max(inner_vals, na.rm = TRUE))

                  hyperparameter_results <- rbind(hyperparameter_results, data.frame(
                    fold_num = eval_counter,
                    best_params = best_params,
                    inner_cv_score = inner_score,
                    stringsAsFactors = FALSE
                  ))

                  verbose_msg(paste("    Best params:", best_params))

              # Make predictions on outer test set
              pred_class_cv <- predict(model_fit_cv, test_data_outer)
              pred_prob_cv <- predict(model_fit_cv, test_data_outer, type = "prob")
              actual_labels_cv <- test_data_outer$label

              # Calculate metrics
              accuracy_cv <- sum(pred_class_cv == actual_labels_cv) / length(actual_labels_cv)

              classes <- levels(actual_labels_cv)
              n_classes <- length(classes)

              sensitivity <- numeric(n_classes)
              specificity <- numeric(n_classes)
              f1_score <- numeric(n_classes)
              names(sensitivity) <- names(specificity) <- names(f1_score) <- classes

              for (i in seq_along(classes)) {
                class_name <- classes[i]
                tp <- sum(pred_class_cv == class_name & actual_labels_cv == class_name)
                tn <- sum(pred_class_cv != class_name & actual_labels_cv != class_name)
                fp <- sum(pred_class_cv == class_name & actual_labels_cv != class_name)
                fn <- sum(pred_class_cv != class_name & actual_labels_cv == class_name)

                # A held-out fold can miss a group. Its recall is then undefined, not zero.
                sensitivity[i] <- if ((tp + fn) > 0) tp / (tp + fn) else NA_real_
                specificity[i] <- if ((tn + fp) > 0) tn / (tn + fp) else NA_real_
                precision <- if ((tp + fp) > 0) tp / (tp + fp) else 0

                if (is.na(sensitivity[i])) {
                  f1_score[i] <- NA_real_
                } else if (sensitivity[i] + precision > 0) {
                  f1_score[i] <- 2 * (precision * sensitivity[i]) / (precision + sensitivity[i])
                } else {
                  f1_score[i] <- 0
                }
              }

              # Per-fold positive-class metrics (NA when --positive_class not set or not present)
              pos_sens_cv <- NA_real_
              pos_spec_cv <- NA_real_
              if (!is.null(opt$positive_class) && opt$positive_class %in% classes) {
                pos_sens_cv <- as.numeric(sensitivity[opt$positive_class])
                pos_spec_cv <- as.numeric(specificity[opt$positive_class])
              }

              # Calculate AUC with proper positive class handling (MATCHES MAIN MODEL)
              # AUC is undefined when the held-out fold has only one class.
              auc_cv <- NA_real_
              if (n_classes == 2 && ncol(pred_prob_cv) >= 2) {
                tryCatch(
                  {
                    # Determine positive class (SAME logic as main model)
                    if (!is.null(opt$positive_class) && !is.null(opt$reference_class) &&
                      opt$positive_class %in% classes && opt$reference_class %in% classes) {
                      pos_class <- opt$positive_class
                      neg_class <- opt$reference_class
                    } else {
                      auc_cv <- NA_real_
                      pos_class <- NULL
                      neg_class <- NULL
                    }

                    # Find the positive class column
                    if (!is.null(pos_class) && pos_class %in% colnames(pred_prob_cv)) {
                      roc_obj <- pROC::roc(
                        response = actual_labels_cv,
                        predictor = pred_prob_cv[, pos_class],
                        levels = c(neg_class, pos_class),
                        direction = "<",
                        quiet = TRUE
                      )
                      auc_cv <- as.numeric(pROC::auc(roc_obj))

                      if (!is.finite(auc_cv)) {
                        auc_cv <- NA_real_
                      }

                      # Store ROC data for nested CV visualisation
                      fold_roc_data[[eval_counter]] <- data.frame(
                          sensitivity = roc_obj$sensitivities,
                          specificity = roc_obj$specificities,
                          stringsAsFactors = FALSE
                      )
                    }
                  },
                  error = function(e) NULL
                )
              } else if (n_classes > 2) {
                # Multi-class: calculate one-vs-rest AUC for each class present with other classes
                auc_values <- rep(NA_real_, n_classes)
                for (i in 1:n_classes) {
                  class_name <- classes[i]
                  binary_labels <- ifelse(actual_labels_cv == class_name, 1, 0)
                  if (class_name %in% colnames(pred_prob_cv) && length(unique(binary_labels)) == 2) {
                    auc_values[i] <- tryCatch(
                      as.numeric(pROC::auc(pROC::roc(
                        response = binary_labels,
                        predictor = pred_prob_cv[, class_name],
                        levels = c(0, 1), direction = "<", quiet = TRUE
                      ))),
                      error = function(e) NA_real_
                    )
                  }
                }
                auc_cv <- if (any(is.finite(auc_values))) mean(auc_values, na.rm = TRUE) else NA_real_
              }


              cv_results <- rbind(cv_results, data.frame(
                fold_num = eval_counter,
                cv_repeat = rep_idx,
                accuracy = accuracy_cv,
                auc = if (is.finite(auc_cv)) auc_cv else NA_real_,
                mean_sensitivity = mean(sensitivity, na.rm = TRUE),
                mean_specificity = mean(specificity, na.rm = TRUE),
                pos_class_sensitivity = pos_sens_cv,
                pos_class_specificity = pos_spec_cv,
                mean_f1 = mean(f1_score, na.rm = TRUE),
                train_samples = nrow(train_data_outer),
                test_samples = nrow(test_data_outer),
                stringsAsFactors = FALSE
              ))

              # Append per-sample class probabilities for post-hoc collapsed-group AUC
              prob_cols_nested <- pred_prob_cv
              colnames(prob_cols_nested) <- paste0("prob_", colnames(prob_cols_nested))
              all_predictions[[eval_counter]] <- cbind(
                data.frame(
                  fold_num = eval_counter,
                  cv_repeat = rep_idx,
                  sample_id = rownames(test_data_outer),
                  actual = actual_labels_cv,
                  predicted = pred_class_cv,
                  stringsAsFactors = FALSE
                ),
                prob_cols_nested
              )
            },
            error = function(e) {
              if (!grepl("unused argument|verbose", e$message)) {
                log_warning(paste("Fold", fold_idx, "failed:", e$message), "CV")
              }
            }
          )
        },
        file = nullfile()
      )
    })
      } # end fold_idx loop
    } # end rep_idx loop
  } else {
    # Regular CV: Monte Carlo random sub-sampling
    for (fold_idx in 1:n_repeats) {
      verbose_msg(paste("  CV repeat", fold_idx, "of", n_repeats))

      suppressWarnings({
        capture.output(
          {
            tryCatch(
              {
                set.seed(123 + fold_idx * 10)
                train_indices <- createDataPartition(
                  ml_data_subset$label,
                  p = 0.6,
                  list = FALSE,
                  times = 1
                )
                test_indices <- setdiff(1:nrow(ml_data_subset), train_indices)

                train_data_outer <- ml_data_subset[train_indices, ]
                test_data_outer <- ml_data_subset[test_indices, ]
                if (is.function(feature_split)) {
                  split_data <- feature_split(train_indices, test_indices)
                  train_data_outer <- split_data$train
                  test_data_outer <- split_data$test
                }
                imputed_fold <- impute_from_training(train_data_outer, test_data_outer)
                train_data_outer <- imputed_fold$train
                test_data_outer <- imputed_fold$test

                model_fit_cv <- perform_model_training(
                  model_name = model_name,
                  train_data = train_data_outer,
                  ctrl = ctrl,
                  model_specs = model_specs,
                  tune_length = 3
                )

                pred_class_cv <- predict(model_fit_cv, test_data_outer)
                pred_prob_cv <- predict(model_fit_cv, test_data_outer, type = "prob")
                actual_labels_cv <- test_data_outer$label

                accuracy_cv <- sum(pred_class_cv == actual_labels_cv) / length(actual_labels_cv)

                classes <- levels(actual_labels_cv)
                n_classes <- length(classes)
                sensitivity <- numeric(n_classes)
                specificity <- numeric(n_classes)
                f1_score <- numeric(n_classes)
                names(sensitivity) <- names(specificity) <- names(f1_score) <- classes

                for (i in seq_along(classes)) {
                  class_name <- classes[i]
                  tp <- sum(pred_class_cv == class_name & actual_labels_cv == class_name)
                  tn <- sum(pred_class_cv != class_name & actual_labels_cv != class_name)
                  fp <- sum(pred_class_cv == class_name & actual_labels_cv != class_name)
                  fn <- sum(pred_class_cv != class_name & actual_labels_cv == class_name)

                  sensitivity[i] <- if ((tp + fn) > 0) tp / (tp + fn) else NA_real_
                  specificity[i] <- if ((tn + fp) > 0) tn / (tn + fp) else NA_real_
                  precision <- if ((tp + fp) > 0) tp / (tp + fp) else 0

                  if (is.na(sensitivity[i])) {
                    f1_score[i] <- NA_real_
                  } else if (sensitivity[i] + precision > 0) {
                    f1_score[i] <- 2 * (precision * sensitivity[i]) / (precision + sensitivity[i])
                  } else {
                    f1_score[i] <- 0
                  }
                }

                # Per-fold positive-class metrics (NA when --positive_class not set or not present)
                pos_sens_cv <- NA_real_
                pos_spec_cv <- NA_real_
                if (!is.null(opt$positive_class) && opt$positive_class %in% classes) {
                  pos_sens_cv <- as.numeric(sensitivity[opt$positive_class])
                  pos_spec_cv <- as.numeric(specificity[opt$positive_class])
                }

                auc_cv <- NA_real_
                if (n_classes == 2 && ncol(pred_prob_cv) >= 2) {
                  tryCatch(
                    {
                      if (!is.null(opt$positive_class) && !is.null(opt$reference_class) &&
                        opt$positive_class %in% classes && opt$reference_class %in% classes) {
                        pos_class <- opt$positive_class
                        neg_class <- opt$reference_class
                      } else {
                        auc_cv <- NA_real_
                        pos_class <- NULL
                        neg_class <- NULL
                      }

                      if (!is.null(pos_class) && pos_class %in% colnames(pred_prob_cv)) {
                        roc_obj <- pROC::roc(
                          response = actual_labels_cv,
                          predictor = pred_prob_cv[, pos_class],
                          levels = c(neg_class, pos_class),
                          direction = "<",
                          quiet = TRUE
                        )
                        auc_cv <- as.numeric(pROC::auc(roc_obj))
                        if (!is.finite(auc_cv)) auc_cv <- NA_real_
                      }
                    },
                    error = function(e) NULL
                  )
                } else if (n_classes > 2) {
                  auc_values <- rep(NA_real_, n_classes)
                  for (i in 1:n_classes) {
                    class_name <- classes[i]
                    binary_labels <- ifelse(actual_labels_cv == class_name, 1, 0)
                    if (class_name %in% colnames(pred_prob_cv) && length(unique(binary_labels)) == 2) {
                      auc_values[i] <- tryCatch(
                        as.numeric(pROC::auc(pROC::roc(
                          response = binary_labels,
                          predictor = pred_prob_cv[, class_name],
                          levels = c(0, 1), direction = "<", quiet = TRUE
                        ))),
                        error = function(e) NA_real_
                      )
                    }
                  }
                  auc_cv <- if (any(is.finite(auc_values))) mean(auc_values, na.rm = TRUE) else NA_real_
                }

                cv_results <- rbind(cv_results, data.frame(
                  fold_num = fold_idx,
                  cv_repeat = fold_idx,
                  accuracy = accuracy_cv,
                  auc = if (is.finite(auc_cv)) auc_cv else NA_real_,
                  mean_sensitivity = mean(sensitivity, na.rm = TRUE),
                  mean_specificity = mean(specificity, na.rm = TRUE),
                  pos_class_sensitivity = pos_sens_cv,
                  pos_class_specificity = pos_spec_cv,
                  mean_f1 = mean(f1_score, na.rm = TRUE),
                  train_samples = nrow(train_data_outer),
                  test_samples = nrow(test_data_outer),
                  stringsAsFactors = FALSE
                ))

                # Append per-sample class probabilities for post-hoc collapsed-group AUC
                prob_cols_cv <- pred_prob_cv
                colnames(prob_cols_cv) <- paste0("prob_", colnames(prob_cols_cv))
                all_predictions[[fold_idx]] <- cbind(
                  data.frame(
                    fold_num = fold_idx,
                    sample_id = rownames(test_data_outer),
                    actual = actual_labels_cv,
                    predicted = pred_class_cv,
                    stringsAsFactors = FALSE
                  ),
                  prob_cols_cv
                )
              },
              error = function(e) {
                if (!grepl("unused argument|verbose", e$message)) {
                  log_warning(paste("Fold", fold_idx, "failed:", e$message), "CV")
                }
              }
            )
          },
          file = nullfile()
        )
      })
    } # end regular CV loop
  } # end if(nested)/else

  # ===== CALCULATE SUMMARY STATISTICS =====
  if (nrow(cv_results) == 0) {
    log_error("No CV results collected - all folds failed", "CV")
    return(NULL)
  }
  n_asked <- if (isTRUE(nested)) as.integer(n_repeats) * as.integer(n_cv_repeats) else as.integer(n_repeats)
  n_done <- nrow(cv_results)
  if (n_done < n_asked) {
    log_msg(paste(
      "[CV]", n_asked - n_done, "of", n_asked,
      "splits failed and are left out of the mean. The fold count below is the number that finished."
    ))
  }

  # Nested folds hold only a few animals, so AUC is taken from each repetition's
  # pooled held-out predictions, where every animal is predicted once.
  nested_repeat_auc <- NULL
  if (nested && length(all_predictions) > 0) {
    pooled_pred <- do.call(rbind, all_predictions)
    if ("cv_repeat" %in% names(pooled_pred)) {
      nested_repeat_auc <- vapply(
        split(pooled_pred, pooled_pred$cv_repeat),
        pooled_prediction_auc,
        numeric(1),
        classes = levels(ml_data_subset$label)
      )
      nested_repeat_auc <- nested_repeat_auc[is.finite(nested_repeat_auc)]
      if (length(nested_repeat_auc) == 0) nested_repeat_auc <- NULL
    }
  }

  # Calculate mean and confidence intervals
  summary_stats <- data.frame(
    mean_accuracy = mean(cv_results$accuracy, na.rm = TRUE),
    sd_accuracy = sd(cv_results$accuracy, na.rm = TRUE),
    accuracy_95ci_lower = mean(cv_results$accuracy, na.rm = TRUE) -
      1.96 * sd(cv_results$accuracy, na.rm = TRUE) / sqrt(nrow(cv_results)),
    accuracy_95ci_upper = mean(cv_results$accuracy, na.rm = TRUE) +
      1.96 * sd(cv_results$accuracy, na.rm = TRUE) / sqrt(nrow(cv_results)),
    mean_auc = mean(cv_results$auc, na.rm = TRUE),
    sd_auc = sd(cv_results$auc, na.rm = TRUE),
    auc_95ci_lower = mean(cv_results$auc, na.rm = TRUE) -
      1.96 * sd(cv_results$auc, na.rm = TRUE) / sqrt(nrow(cv_results)),
    auc_95ci_upper = mean(cv_results$auc, na.rm = TRUE) +
      1.96 * sd(cv_results$auc, na.rm = TRUE) / sqrt(nrow(cv_results)),
    mean_sensitivity = mean(cv_results$mean_sensitivity, na.rm = TRUE),
    sd_sensitivity = sd(cv_results$mean_sensitivity, na.rm = TRUE),
    mean_specificity = mean(cv_results$mean_specificity, na.rm = TRUE),
    sd_specificity = sd(cv_results$mean_specificity, na.rm = TRUE),
    mean_pos_class_sensitivity = if (!is.null(cv_results$pos_class_sensitivity)) {
      mean(cv_results$pos_class_sensitivity, na.rm = TRUE)
    } else {
      NA_real_
    },
    sd_pos_class_sensitivity = if (!is.null(cv_results$pos_class_sensitivity)) {
      sd(cv_results$pos_class_sensitivity, na.rm = TRUE)
    } else {
      NA_real_
    },
    mean_pos_class_specificity = if (!is.null(cv_results$pos_class_specificity)) {
      mean(cv_results$pos_class_specificity, na.rm = TRUE)
    } else {
      NA_real_
    },
    sd_pos_class_specificity = if (!is.null(cv_results$pos_class_specificity)) {
      sd(cv_results$pos_class_specificity, na.rm = TRUE)
    } else {
      NA_real_
    },
    pos_class_sensitivity_95ci_lower = {
      vals <- cv_results$pos_class_sensitivity[is.finite(cv_results$pos_class_sensitivity)]
      if (length(vals) < 2) NA_real_ else calculate_confidence_intervals(vals)$lower
    },
    pos_class_sensitivity_95ci_upper = {
      vals <- cv_results$pos_class_sensitivity[is.finite(cv_results$pos_class_sensitivity)]
      if (length(vals) < 2) NA_real_ else calculate_confidence_intervals(vals)$upper
    },
    pos_class_specificity_95ci_lower = {
      vals <- cv_results$pos_class_specificity[is.finite(cv_results$pos_class_specificity)]
      if (length(vals) < 2) NA_real_ else calculate_confidence_intervals(vals)$lower
    },
    pos_class_specificity_95ci_upper = {
      vals <- cv_results$pos_class_specificity[is.finite(cv_results$pos_class_specificity)]
      if (length(vals) < 2) NA_real_ else calculate_confidence_intervals(vals)$upper
    },
    mean_f1 = mean(cv_results$mean_f1, na.rm = TRUE),
    sd_f1 = sd(cv_results$mean_f1, na.rm = TRUE),
    stringsAsFactors = FALSE
  )

  # ===== SAVE RESULTS =====
  cv_dir <- file.path(output_dir, "repeated_splits", "tables")
  dir.create(cv_dir, recursive = TRUE, showWarnings = FALSE)

  # One number per repeat. Nested folds share the same animals, so a
  # t interval across those folds is too narrow.
  repeat_id <- if ("cv_repeat" %in% names(cv_results)) cv_results$cv_repeat else seq_len(nrow(cv_results))
  repeat_metric <- function(col) {
    vals <- cv_results[[col]]
    ok <- is.finite(vals) & !is.na(repeat_id)
    if (!any(ok)) return(numeric(0))
    as.numeric(tapply(vals[ok], repeat_id[ok], mean))
  }
  acc_ci <- calculate_confidence_intervals(repeat_metric("accuracy"))
  auc_ci <- calculate_confidence_intervals(repeat_metric("auc"))
  if (!is.null(nested_repeat_auc)) {
    auc_ci <- calculate_confidence_intervals(nested_repeat_auc)
  }
  sens_ci <- calculate_confidence_intervals(repeat_metric("mean_sensitivity"))
  spec_ci <- calculate_confidence_intervals(repeat_metric("mean_specificity"))
  summary_stats$mean_accuracy <- acc_ci$mean
  summary_stats$sd_accuracy <- acc_ci$sd
  summary_stats$accuracy_95ci_lower <- acc_ci$lower
  summary_stats$accuracy_95ci_upper <- acc_ci$upper
  summary_stats$mean_auc <- auc_ci$mean
  summary_stats$sd_auc <- auc_ci$sd
  summary_stats$auc_95ci_lower <- auc_ci$lower
  summary_stats$auc_95ci_upper <- auc_ci$upper
  summary_stats$mean_sensitivity <- sens_ci$mean
  summary_stats$sd_sensitivity <- sens_ci$sd
  summary_stats$mean_specificity <- spec_ci$mean
  summary_stats$sd_specificity <- spec_ci$sd
  summary_stats$sensitivity_95ci_lower <- sens_ci$lower
  summary_stats$sensitivity_95ci_upper <- sens_ci$upper
  summary_stats$specificity_95ci_lower <- spec_ci$lower
  summary_stats$specificity_95ci_upper <- spec_ci$upper

  # Positive-class CIs (NA-safe: only compute if any non-NA values exist)
  has_pos_sens <- !is.null(cv_results$pos_class_sensitivity) &&
    any(!is.na(cv_results$pos_class_sensitivity))
  has_pos_spec <- !is.null(cv_results$pos_class_specificity) &&
    any(!is.na(cv_results$pos_class_specificity))
  pos_sens_ci <- if (has_pos_sens) {
    calculate_confidence_intervals(repeat_metric("pos_class_sensitivity"))
  } else {
    list(mean = NA_real_, lower = NA_real_, upper = NA_real_, sd = NA_real_)
  }
  pos_spec_ci <- if (has_pos_spec) {
    calculate_confidence_intervals(repeat_metric("pos_class_specificity"))
  } else {
    list(mean = NA_real_, lower = NA_real_, upper = NA_real_, sd = NA_real_)
  }
  summary_stats$mean_pos_class_sensitivity <- pos_sens_ci$mean
  summary_stats$sd_pos_class_sensitivity <- pos_sens_ci$sd
  summary_stats$pos_class_sensitivity_95ci_lower <- pos_sens_ci$lower
  summary_stats$pos_class_sensitivity_95ci_upper <- pos_sens_ci$upper
  summary_stats$mean_pos_class_specificity <- pos_spec_ci$mean
  summary_stats$sd_pos_class_specificity <- pos_spec_ci$sd
  summary_stats$pos_class_specificity_95ci_lower <- pos_spec_ci$lower
  summary_stats$pos_class_specificity_95ci_upper <- pos_spec_ci$upper

  # Create summary with CIs
  cv_summary <- data.frame(
    model = model_name,
    region = reg_label,
    markers = n_markers,
    cv_type = ifelse(nested, "nested", "regular"),
    n_folds = n_done,
    mean_accuracy = acc_ci$mean,
    accuracy_95ci_lower = acc_ci$lower,
    accuracy_95ci_upper = acc_ci$upper,
    sd_accuracy = acc_ci$sd,
    mean_auc = auc_ci$mean,
    auc_95ci_lower = auc_ci$lower,
    auc_95ci_upper = auc_ci$upper,
    sd_auc = auc_ci$sd,
    mean_sensitivity = sens_ci$mean,
    sensitivity_95ci_lower = sens_ci$lower,
    sensitivity_95ci_upper = sens_ci$upper,
    mean_specificity = spec_ci$mean,
    specificity_95ci_lower = spec_ci$lower,
    specificity_95ci_upper = spec_ci$upper,
    mean_pos_class_sensitivity = pos_sens_ci$mean,
    pos_class_sensitivity_95ci_lower = pos_sens_ci$lower,
    pos_class_sensitivity_95ci_upper = pos_sens_ci$upper,
    mean_pos_class_specificity = pos_spec_ci$mean,
    pos_class_specificity_95ci_lower = pos_spec_ci$lower,
    pos_class_specificity_95ci_upper = pos_spec_ci$upper,
    positive_class = if (!is.null(opt$positive_class)) opt$positive_class else NA_character_,
    mean_f1 = mean(cv_results$mean_f1, na.rm = TRUE),
    stringsAsFactors = FALSE
  )

  # Save results

  # File naming based on CV type
  prefix <- paste0(result_tag, ifelse(nested, "nested_cv", "cv"))

  write.csv(cv_results,
    file.path(cv_dir, paste0(prefix, "_detailed_", model_name, "_", n_markers, "markers.csv")),
    row.names = FALSE
  )

  write.csv(cv_summary,
    file.path(cv_dir, paste0(prefix, "_summary_", model_name, "_", n_markers, "markers.csv")),
    row.names = FALSE
  )

  # Save hyperparameters for nested CV
  if (nested && exists("hyperparameter_results") && nrow(hyperparameter_results) > 0) {
    write.csv(hyperparameter_results,
      file.path(cv_dir, paste0(result_tag, "nested_cv_hyperparameters_", model_name, "_", n_markers, "markers.csv")),
      row.names = FALSE
    )
  }

  if (length(all_predictions) > 0) {
    write.csv(do.call(rbind, all_predictions),
      file.path(cv_dir, paste0(prefix, "_predictions_", model_name, "_", n_markers, "markers.csv")),
      row.names = FALSE
    )
  }

  if (nested) {
    log_msg(paste(
      "[NESTED CV]", model_name, "| Acc:", round(acc_ci$mean, 3),
      "95% CI [", round(acc_ci$lower, 3), "-", round(acc_ci$upper, 3), "]"
    ))
  } else {
    log_msg(paste(
      "[CV]", model_name, "| Acc:", round(acc_ci$mean, 3),
      "95% CI [", round(acc_ci$lower, 3), "-", round(acc_ci$upper, 3), "]"
    ))
  }

  return(list(
    fold_results = cv_results,
    summary = summary_stats,
    fold_roc_data = if (nested) fold_roc_data else NULL
  ))
}


# One contrast for the whole differential engine.
# The positive class is the case. The reference class is the named control.
# Extra groups are not used to choose a different reference.
signed_contrast_groups <- function(group_names, positive_class, reference_class) {
  lvls <- as.character(group_names)
  lvls <- lvls[!is.na(lvls) & nzchar(lvls)]
  if (length(unique(lvls)) < 2L) {
    stop("[ERROR] The signed contrast needs the positive class and one reference group")
  }
  pos <- as.character(positive_class)[1]
  ref <- as.character(reference_class)[1]
  if (is.null(pos) || is.na(pos) || !nzchar(pos) || !pos %in% lvls) {
    stop("[ERROR] --positive_class is not among the groups used for this contrast")
  }
  if (is.null(ref) || is.na(ref) || !nzchar(ref) || !ref %in% lvls) {
    stop("[ERROR] --reference_class is not among the groups used for this contrast")
  }
  if (identical(pos, ref)) {
    stop("[ERROR] --reference_class must be a different group from --positive_class")
  }
  list(positive = pos, reference = ref, levels = lvls)
}

# Two-group ROC and PR curves use the named case and the named control.
binary_contrast_classes <- function(classes, positive_class = opt$positive_class, reference_class = opt$reference_class) {
  classes <- unique(as.character(classes))
  classes <- classes[!is.na(classes) & nzchar(classes)]
  pos <- as.character(positive_class)[1]
  ref <- as.character(reference_class)[1]
  if (is.null(pos) || is.na(pos) || !nzchar(pos) || !pos %in% classes) {
    stop(paste(
      "[ERROR] --positive_class", pos,
      "is not in this two-group comparison:", paste(classes, collapse = ", ")
    ))
  }
  if (is.null(ref) || is.na(ref) || !nzchar(ref) || !ref %in% classes) {
    stop(paste(
      "[ERROR] --reference_class", ref,
      "is not in this two-group comparison:", paste(classes, collapse = ", ")
    ))
  }
  list(positive = pos, reference = ref)
}

# Compute coverage-weighted signed group methylation difference (pos_group - ref_group)
# directly from a methylBase united object.
# Why this is needed:
#   1. For 3+ groups, methylKit::calculateDiffMeth() sets meth.diff = max - min >= 0
#      (always non-negative), which breaks --hypo_threshold filtering and labels
#      every hypomethylated region as "Hypermethylated".
#   2. For 2 groups, methylKit always computes higher_code - lower_code even when
#      --positive_class is the lower numeric code.
# Using the exact coverage-weighted pooled formula 100 * sum(numCs) / sum(coverage)
# matches methylKit's 2-group meth.diff to machine precision while guaranteeing
# consistent sign polarity across 2-group and multi-group analyses.
apply_signed_meth_diff <- function(united, diff_obj, sample_labels = NULL,
                                   group_names = NULL, positive_class = NULL,
                                   reference_class = NULL) {
  if (is.null(diff_obj) || nrow(diff_obj) == 0L) {
    return(diff_obj)
  }
  raw_meth_diff <- as.numeric(diff_obj$meth.diff)

  u_dat <- methylKit::getData(united)
  sids <- methylKit::getSampleID(united)

  if (!is.null(sample_labels) && all(sids %in% names(sample_labels))) {
    grp <- as.character(sample_labels[sids])
  } else {
    trt <- methylKit::getTreatment(united)
    u_codes <- sort(unique(trt))
    if (!is.null(group_names) && length(group_names) == length(u_codes)) {
      code_map <- stats::setNames(as.character(group_names), as.character(u_codes))
      grp <- unname(code_map[as.character(trt)])
    } else {
      grp <- as.character(trt)
    }
  }

  if (!is.null(positive_class) && nzchar(as.character(positive_class)[1]) &&
    !is.null(reference_class) && nzchar(as.character(reference_class)[1]) &&
    !is.null(group_names)) {
    pair <- signed_contrast_groups(group_names, positive_class, reference_class)
    pos_grp <- pair$positive
    ref_grp <- pair$reference
  } else {
    stop("[ERROR] The signed difference needs --positive_class and --reference_class")
  }
  if (!pos_grp %in% grp || !ref_grp %in% grp) {
    stop(paste(
      "[ERROR] The contrast", pos_grp, "minus", ref_grp,
      "is missing a group in this sample set"
    ))
  }

  pos_idx <- which(grp == pos_grp)
  ref_idx <- which(grp == ref_grp)
  if (length(pos_idx) == 0L || length(ref_idx) == 0L) {
    attr(diff_obj, "meth_diff_methylkit_raw") <- raw_meth_diff
    return(diff_obj)
  }

  numCs_mat <- as.matrix(u_dat[, united@numCs.index, drop = FALSE])
  cov_mat <- as.matrix(u_dat[, united@coverage.index, drop = FALSE])
  pos_cov <- rowSums(cov_mat[, pos_idx, drop = FALSE], na.rm = TRUE)
  ref_cov <- rowSums(cov_mat[, ref_idx, drop = FALSE], na.rm = TRUE)
  pos_meth <- ifelse(pos_cov > 0, 100 * rowSums(numCs_mat[, pos_idx, drop = FALSE], na.rm = TRUE) / pos_cov, NA_real_)
  ref_meth <- ifelse(ref_cov > 0, 100 * rowSums(numCs_mat[, ref_idx, drop = FALSE], na.rm = TRUE) / ref_cov, NA_real_)
  u_signed <- pos_meth - ref_meth

  u_key <- paste(u_dat$chr, u_dat$start, u_dat$end, u_dat$strand, sep = "|")
  d_dat <- if (is.data.frame(diff_obj)) diff_obj else methylKit::getData(diff_obj)
  d_key <- paste(d_dat$chr, d_dat$start, d_dat$end, d_dat$strand, sep = "|")
  idx <- match(d_key, u_key)
  signed_vals <- ifelse(!is.na(idx) & is.finite(u_signed[idx]), u_signed[idx], raw_meth_diff)

  diff_obj$meth.diff <- signed_vals
  attr(diff_obj, "meth_diff_methylkit_raw") <- raw_meth_diff
  attr(diff_obj, "meth_diff_comparison") <- paste0(pos_grp, " - ", ref_grp)
  diff_obj
}

# One window of the any-group test. Group is a category, not a numeric code.
# The p-value is the likelihood ratio against the covariate-only model, on
# degrees of freedom equal to the number of groups present in the window minus one.
omnibus_one_window <- function(y, w, group, cov_rows, overdispersion) {
  missing <- c(pvalue = NA_real_, spread = NA_real_, df = NA_real_, n_groups = NA_real_)
  ok <- is.finite(y) & is.finite(w) & w > 0
  if (!is.null(cov_rows) && nrow(cov_rows) == length(y)) {
    ok <- ok & stats::complete.cases(cov_rows)
  }
  if (sum(ok) < 4L) {
    return(missing)
  }
  y <- y[ok]
  w <- w[ok]
  group <- factor(group[ok])
  n_g <- nlevels(group)
  if (n_g < 2L) {
    missing["n_groups"] <- n_g
    return(missing)
  }
  means <- tapply(y, group, sum) / tapply(w, group, sum)
  spread <- 100 * (max(means) - min(means))
  prop <- pmin(1, pmax(0, y / w))
  cov_ok <- if (is.null(cov_rows)) NULL else cov_rows[ok, , drop = FALSE]
  if (!is.null(cov_ok) && ncol(cov_ok) > 0L) {
    for (j in seq_len(ncol(cov_ok))) {
      if (is.factor(cov_ok[[j]])) cov_ok[[j]] <- droplevels(cov_ok[[j]])
    }
  }
  full_df <- data.frame(group = group, check.names = FALSE)
  if (!is.null(cov_ok) && ncol(cov_ok) > 0L) {
    full_df <- cbind(full_df, cov_ok)
  } else {
    cov_ok <- NULL
  }
  full_mm <- tryCatch(stats::model.matrix(~ ., data = full_df), error = function(e) NULL)
  red_mm <- if (is.null(cov_ok)) {
    matrix(1, nrow = length(y), ncol = 1)
  } else {
    tryCatch(stats::model.matrix(~ ., data = cov_ok), error = function(e) NULL)
  }
  if (is.null(full_mm) || is.null(red_mm) || qr(full_mm)$rank <= qr(red_mm)$rank) {
    return(c(pvalue = NA_real_, spread = spread, df = NA_real_, n_groups = n_g))
  }
  full_fit <- tryCatch(
    suppressWarnings(stats::glm.fit(full_mm, prop, weights = w, family = stats::binomial(link = "logit"))),
    error = function(e) NULL
  )
  red_fit <- tryCatch(
    suppressWarnings(stats::glm.fit(red_mm, prop, weights = w, family = stats::binomial(link = "logit"))),
    error = function(e) NULL
  )
  if (is.null(full_fit) || is.null(red_fit)) {
    return(c(pvalue = NA_real_, spread = spread, df = NA_real_, n_groups = n_g))
  }
  deviance <- red_fit$deviance - full_fit$deviance
  ddf <- red_fit$df.residual - full_fit$df.residual
  if (!is.finite(deviance) || deviance < 0 || !is.finite(ddf) || ddf < 1) {
    return(c(pvalue = NA_real_, spread = spread, df = NA_real_, n_groups = n_g))
  }
  nprm <- full_fit$rank
  phi <- 1
  if (identical(overdispersion, "MN")) {
    mu <- full_fit$fitted.values
    denom <- mu * (w - w * mu)
    ures <- ifelse(is.finite(denom) & denom > 0, (y - w * mu) / sqrt(denom), 0)
    phi <- sum(ures^2) / max(length(w) - nprm, 1)
    if (!is.finite(phi) || phi < 1) phi <- 1
  }
  p <- if (identical(overdispersion, "MN") && phi > 1) {
    # Extra-sum-of-squares F. deviance / phi without / ddf inflates the
    # statistic once a window has three or more groups.
    stats::pf((deviance / ddf) / phi, ddf, max(length(w) - nprm, 1), lower.tail = FALSE)
  } else {
    stats::pchisq(deviance / phi, ddf, lower.tail = FALSE)
  }
  if (!is.finite(p)) p <- NA_real_
  c(pvalue = unname(p), spread = unname(spread), df = unname(ddf), n_groups = unname(n_g))
}

# Any-group DMR test. This does not call calculateDiffMeth, because that
# function fits a slope along the numeric group codes when more than two
# groups are present. The classifier is unchanged. Only the DMR list changes.
run_omnibus_diffmeth <- function(united, cov_df, sample_labels, overdispersion = "none",
                                 cores = 1L, announce = TRUE) {
  if (identical(overdispersion, "shrinkMN")) {
    log_msg("[WARN] The omnibus test uses the MN dispersion. shrinkMN is applied only by calculateDiffMeth.")
    overdispersion <- "MN"
  }
  if (is.null(sample_labels) || is.null(names(sample_labels))) {
    stop("[ERROR] Sample labels with sample ids are required for the omnibus test")
  }
  dat <- methylKit::getData(united)
  sids <- methylKit::getSampleID(united)
  if (!all(sids %in% names(sample_labels))) {
    stop("[ERROR] United sample ids are not in the treatment labels")
  }
  grp <- as.character(sample_labels[sids])
  if (length(unique(grp)) < 2L) {
    stop("[ERROR] The omnibus test needs at least two groups in this sample set")
  }
  numCs <- as.matrix(dat[, united@numCs.index, drop = FALSE])
  coverage <- as.matrix(dat[, united@coverage.index, drop = FALSE])
  storage.mode(numCs) <- "double"
  storage.mode(coverage) <- "double"
  if (!is.null(cov_df) && nrow(as.data.frame(cov_df)) != length(sids)) {
    log_msg("[WARN] Covariate rows do not match the sample ids, so the omnibus test ignores covariates")
    cov_df <- NULL
  }
  if (!is.null(cov_df)) {
    cov_df <- as.data.frame(cov_df, stringsAsFactors = FALSE)
  }
  n <- nrow(dat)
  cores <- max(1L, as.integer(cores)[1])
  if (!is.finite(cores)) cores <- 1L
  one <- function(i) {
    tryCatch(
      omnibus_one_window(
        numCs[i, ], coverage[i, ], grp,
        if (is.null(cov_df)) NULL else cov_df,
        overdispersion
      ),
      error = function(e) c(pvalue = NA_real_, spread = NA_real_, df = NA_real_, n_groups = NA_real_)
    )
  }
  res <- if (cores > 1L && n > 1L) {
    parallel::mclapply(seq_len(n), one, mc.cores = cores, mc.preschedule = TRUE)
  } else {
    lapply(seq_len(n), one)
  }
  mat <- do.call(rbind, res)
  p <- as.numeric(mat[, "pvalue"])
  q <- rep(NA_real_, length(p))
  ok_p <- is.finite(p)
  if (any(ok_p)) {
    q[ok_p] <- stats::p.adjust(p[ok_p], method = "fdr")
  }
  out <- data.frame(
    chr = dat$chr,
    start = dat$start,
    end = dat$end,
    strand = dat$strand,
    pvalue = p,
    qvalue = q,
    meth.diff = as.numeric(mat[, "spread"]),
    omnibus_df = as.numeric(mat[, "df"]),
    n_groups_tested = as.numeric(mat[, "n_groups"]),
    stringsAsFactors = FALSE
  )
  attr(out, "meth_diff_comparison") <- "highest group mean minus lowest group mean"
  attr(out, "dmr_test") <- "omnibus"
  if (isTRUE(announce)) {
    log_msg(paste(
      "[DATA] Omnibus DMR test across", length(unique(grp)),
      "groups. A window is a DMR when any group differs and the q-value passes.",
      "The methylation difference is the spread across groups.",
      "The hypo cutoff does not add windows, because that spread is never negative."
    ))
  }
  out
}

methylation_direction <- function(diff) {
  omnibus <- FALSE
  if (exists("opt", inherits = TRUE)) {
    omnibus <- isTRUE(get("opt", inherits = TRUE)$omnibus)
  }
  if (omnibus) {
    return(ifelse(
      is.na(diff), NA_character_,
      ifelse(diff > 0, "Any_group_difference", "No difference")
    ))
  }
  ifelse(
    is.na(diff), NA_character_,
    ifelse(diff > 0, "Hypermethylated", ifelse(diff < 0, "Hypomethylated", "No difference"))
  )
}

noleakage_region_key <- function(df) {
  strand <- if ("strand" %in% names(df)) as.character(df$strand) else rep(".", nrow(df))
  paste(df$chr, df$start, df$end, strand)
}

noleakage_subset_united <- function(united, sample_ids) {
  all_ids <- methylKit::getSampleID(united)
  if (!all(sample_ids %in% all_ids)) {
    stop("Training sample ids are not in the united object")
  }
  treat <- methylKit::getTreatment(united)
  names(treat) <- all_ids
  train_treat <- as.integer(treat[sample_ids])
  tryCatch(
    methylKit::reorganize(
      methylObj = united,
      sample.ids = sample_ids,
      treatment = train_treat,
      save.db = FALSE
    ),
    error = function(e) {
      if (!grepl("unused argument", e$message, fixed = TRUE)) {
        stop(e)
      }
      methylKit::reorganize(
        methylObj = united,
        sample.ids = sample_ids,
        treatment = train_treat
      )
    }
  )
}

noleakage_covariates_for <- function(cov_df, all_ids, sample_ids) {
  if (is.null(cov_df) || ncol(cov_df) == 0) {
    return(NULL)
  }
  idx <- match(sample_ids, all_ids)
  if (anyNA(idx)) {
    return(NULL)
  }
  sub <- cov_df[idx, , drop = FALSE]
  keep <- character()
  for (col in names(sub)) {
    vals <- sub[[col]]
    if (anyNA(vals)) {
      next
    }
    if (is.factor(vals)) {
      vals <- droplevels(vals)
    }
    if (length(unique(vals)) < 2) {
      next
    }
    sub[[col]] <- vals
    keep <- c(keep, col)
  }
  if (length(keep) == 0) {
    return(NULL)
  }
  sub[, keep, drop = FALSE]
}

noleakage_align_covariates <- function(cov_sub, sample_ids) {
  if (is.null(cov_sub) || length(sample_ids) < 1L) {
    return(NULL)
  }
  cov_sub <- as.data.frame(cov_sub, stringsAsFactors = FALSE)
  if (nrow(cov_sub) != length(sample_ids) || ncol(cov_sub) < 1L) {
    return(NULL)
  }
  keep <- character(0)
  for (col in names(cov_sub)) {
    vals <- cov_sub[[col]]
    if (is.list(vals) || length(vals) != nrow(cov_sub)) {
      next
    }
    if (anyNA(vals)) {
      next
    }
    if (is.character(vals)) {
      vals <- as.factor(vals)
    }
    if (is.factor(vals)) {
      vals <- droplevels(vals)
    }
    if (length(unique(vals)) < 2L) {
      next
    }
    cov_sub[[col]] <- vals
    keep <- c(keep, col)
  }
  if (length(keep) < 1L) {
    return(NULL)
  }
  out <- cov_sub[, keep, drop = FALSE]
  rownames(out) <- sample_ids
  out
}

# Differential test for one contrast: positive class minus the reference group.
# With three or more groups the q-value comes from that pair, not from an
# omnibus test. The reference is coded 0 and the positive class is coded 1,
# so methylKit's own two-group difference has the same direction.
run_signed_diffmeth <- function(united, cov_df, sample_labels, group_names,
                                positive_class, reference_class, overdispersion = "none",
                                cores = 1L, announce = TRUE, covariate_ids = NULL) {
  if (is.null(sample_labels) || is.null(names(sample_labels))) {
    stop("[ERROR] Sample labels with sample ids are required for the signed contrast")
  }
  pair <- signed_contrast_groups(group_names, positive_class, reference_class)
  sids <- methylKit::getSampleID(united)
  if (!all(sids %in% names(sample_labels))) {
    stop("[ERROR] United sample ids are not in the treatment labels")
  }
  labels_here <- as.character(sample_labels[sids])
  present <- unique(labels_here)
  if (!all(c(pair$positive, pair$reference) %in% present)) {
    stop(paste(
      "[ERROR] The contrast", pair$positive, "minus", pair$reference,
      "is missing a group in this sample set.",
      "Groups present:", paste(present, collapse = ", ")
    ))
  }
  if (!is.null(cov_df) && !is.null(covariate_ids) && nrow(cov_df) != length(covariate_ids)) {
    log_msg("[WARN] Covariate rows do not match the sample ids, so this differential test ignores covariates")
    cov_df <- NULL
  }
  if (length(setdiff(present, c(pair$positive, pair$reference))) > 0L) {
    keep_ids <- sids[labels_here %in% c(pair$positive, pair$reference)]
    if (isTRUE(announce)) {
      log_msg(paste(
        "[DATA] DMR test uses", pair$positive, "minus", pair$reference,
        paste0("(", length(keep_ids), " samples)."),
        "Other groups stay in the classifier and are not in this test."
      ))
    }
    united <- noleakage_subset_united(united, keep_ids)
    sids <- methylKit::getSampleID(united)
    if (!is.null(cov_df)) {
      id_order <- if (!is.null(covariate_ids)) covariate_ids else names(sample_labels)
      cov_df <- noleakage_align_covariates(
        noleakage_covariates_for(cov_df, id_order, sids),
        sids
      )
    }
  } else if (isTRUE(announce)) {
    log_msg(paste(
      "[DATA] DMR test uses", pair$positive, "minus", pair$reference,
      paste0("(", length(sids), " samples).")
    ))
  }

  labels_here <- as.character(sample_labels[sids])
  new_treat <- unname(ifelse(labels_here == pair$positive, 1L, 0L))
  united <- tryCatch(
    methylKit::reorganize(
      methylObj = united,
      sample.ids = sids,
      treatment = new_treat,
      save.db = FALSE
    ),
    error = function(e) {
      if (!grepl("unused argument", e$message, fixed = TRUE)) {
        stop(e)
      }
      methylKit::reorganize(
        methylObj = united,
        sample.ids = sids,
        treatment = new_treat
      )
    }
  )

  dat <- methylKit::getData(united)
  trt <- methylKit::getTreatment(united)
  cov_mat <- as.matrix(dat[, united@coverage.index, drop = FALSE])
  covered <- !is.na(cov_mat) & cov_mat > 0
  keep_win <- rep(TRUE, nrow(dat))
  for (g in unique(trt)) {
    keep_win <- keep_win & rowSums(covered[, trt == g, drop = FALSE]) >= 1L
  }
  if (!any(keep_win)) {
    stop("[ERROR] No window has coverage in both the positive class and the reference group")
  }
  n_drop <- sum(!keep_win)
  if (n_drop > 0L) {
    log_msg(paste(
      if (isTRUE(announce)) "[DATA]" else "[NOLEAK]",
      "Dropped", n_drop, "of", length(keep_win),
      "windows with no coverage in", pair$positive, "or", pair$reference
    ))
    united <- united[which(keep_win), ]
  }

  diff_obj <- suppressMessages(methylKit::calculateDiffMeth(
    united,
    overdispersion = overdispersion,
    adjust = "fdr",
    covariates = cov_df,
    mc.cores = cores
  ))
  apply_signed_meth_diff(
    united, diff_obj,
    sample_labels = sample_labels,
    group_names = group_names,
    positive_class = pair$positive,
    reference_class = pair$reference
  )
}

noleakage_diff_train <- function(united, sample_ids, cov_df, all_ids) {
  sub <- noleakage_subset_united(united, sample_ids)
  cov_sub <- noleakage_align_covariates(
    noleakage_covariates_for(cov_df, all_ids, sample_ids),
    methylKit::getSampleID(sub)
  )
  s_labels <- if (!is.null(noleakage_state) && !is.null(noleakage_state$sample_labels)) {
    noleakage_state$sample_labels
  } else {
    NULL
  }
  g_names <- if (exists("group_names_final", envir = .GlobalEnv)) {
    get("group_names_final", envir = .GlobalEnv)
  } else {
    NULL
  }
  pos_cls <- if (exists("opt") && !is.null(opt$positive_class)) opt$positive_class else NULL
  ref_cls <- if (exists("opt") && !is.null(opt$reference_class)) opt$reference_class else NULL
  diff_cores <- if (exists("opt") && isTRUE(opt$reproducible)) 1L else if (exists("opt")) as.integer(opt$cores) else 1L
  console_pause_mute()
  on.exit(console_resume_mute(), add = TRUE)
  if (exists("opt") && isTRUE(opt$omnibus)) {
    return(run_omnibus_diffmeth(
      united = sub,
      cov_df = cov_sub,
      sample_labels = s_labels,
      overdispersion = if (exists("opt")) opt$overdispersion else "none",
      cores = diff_cores,
      announce = FALSE
    ))
  }
  run_signed_diffmeth(
    united = sub,
    cov_df = cov_sub,
    sample_labels = s_labels,
    group_names = g_names,
    positive_class = pos_cls,
    reference_class = ref_cls,
    overdispersion = if (exists("opt")) opt$overdispersion else "none",
    cores = diff_cores,
    announce = FALSE,
    covariate_ids = methylKit::getSampleID(sub)
  )
}

noleakage_rank_dmrs <- function(diff, n_keep) {
  diff_df <- if (is.data.frame(diff)) diff else methylKit::getData(diff)
  if (is.null(diff_df) || nrow(diff_df) == 0) {
    stop("Differential test returned no regions")
  }
  if (!"qvalue" %in% names(diff_df)) {
    stop("Differential test did not return q-values")
  }
  diff_df <- diff_df[order(diff_df$qvalue, -abs(diff_df$meth.diff)), , drop = FALSE]
  q_ok <- diff_df[!is.na(diff_df$qvalue) & diff_df$qvalue < opt$qval, , drop = FALSE]
  if (nrow(q_ok) == 0) {
    stop("No regions passed the q-value filter in this training set")
  }
  if (!isTRUE(opt$disable_meth_filter)) {
    meth_ok <- q_ok[
      !is.na(q_ok$meth.diff) &
        (q_ok$meth.diff >= opt$hyper_threshold | q_ok$meth.diff <= opt$hypo_threshold),
      ,
      drop = FALSE
    ]
    # The all-animal list uses this same cutoff. Padding a short training-set
    # list with regions that miss it makes the check score a different marker set.
    if (nrow(meth_ok) == 0) {
      stop("No regions passed the methylation-difference filter in this training set")
    }
    chosen <- meth_ok
  } else {
    chosen <- q_ok
  }
  n_use <- min(as.integer(n_keep), nrow(chosen))
  chosen <- chosen[seq_len(n_use), , drop = FALSE]
  chosen$DMR_ID <- paste0("DMR_", seq_len(nrow(chosen)))
  chosen
}

noleakage_methylation <- function(united, chosen) {
  united_data <- methylKit::getData(united)
  united_pos <- paste(united_data$chr, united_data$start, united_data$end, sep = ".")
  sig_pos <- paste(chosen$chr, chosen$start, chosen$end, sep = ".")
  match_idx <- match(sig_pos, united_pos)
  if (anyNA(match_idx)) {
    keep <- !is.na(match_idx)
    if (!any(keep)) {
      stop("Selected regions were not found in the united object")
    }
    chosen <- chosen[keep, , drop = FALSE]
    match_idx <- match_idx[keep]
    chosen$DMR_ID <- paste0("DMR_", seq_len(nrow(chosen)))
  }
  perc <- t(methylKit::percMethylation(united[match_idx, ], rowids = TRUE))
  colnames(perc) <- chosen$DMR_ID
  rownames(perc) <- methylKit::getSampleID(united)
  list(regions = chosen, perc = perc)
}

noleakage_prepare <- function(ml_data_subset, n_markers, global_dmrs) {
  if (is.null(noleakage_state) || is.null(noleakage_state$united)) {
    log_msg("[NOLEAK] Skipped. The united methylation object is not available, so this region was loaded from a saved marker matrix.")
    return(FALSE)
  }
  if (!all(c("chr", "start", "end") %in% names(global_dmrs))) {
    log_msg("[NOLEAK] Skipped. The DMR table has no genomic coordinates.")
    return(FALSE)
  }
  ids <- rownames(ml_data_subset)
  if (is.null(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
    log_msg("[NOLEAK] Skipped. Sample ids on the methylation matrix are missing.")
    return(FALSE)
  }
  if (!all(ids %in% noleakage_state$sample_ids)) {
    log_msg("[NOLEAK] Skipped. Sample ids do not match the united object.")
    return(FALSE)
  }

  rng_old <- if (exists(".Random.seed", envir = .GlobalEnv)) {
    get(".Random.seed", envir = .GlobalEnv)
  } else {
    NULL
  }
  on.exit({
    if (is.null(rng_old)) {
      if (exists(".Random.seed", envir = .GlobalEnv)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    } else {
      assign(".Random.seed", rng_old, envir = .GlobalEnv)
    }
  }, add = TRUE)

  splits <- list()
  labels <- ml_data_subset$label
  if (opt$cv_repeats > 0) {
    for (fold_idx in seq_len(opt$cv_repeats)) {
      set.seed(123 + fold_idx * 10)
      train_idx <- as.integer(createDataPartition(labels, p = 0.6, list = FALSE, times = 1))
      test_idx <- setdiff(seq_len(nrow(ml_data_subset)), train_idx)
      splits[[length(splits) + 1]] <- list(
        cv = "regular", rep = 1L, fold = fold_idx, train = train_idx, test = test_idx
      )
    }
    if (isTRUE(opt$nested_cv)) {
      n_rep <- opt$nested_cv_repeats
      if (is.null(n_rep) || n_rep < 1) n_rep <- 1L
      fold_note <- FALSE
      for (rep_idx in seq_len(n_rep)) {
        set.seed(123 + (rep_idx - 1) * 10)
        n_fold_req <- min(as.integer(opt$cv_repeats), length(labels))
        folds <- createFolds(labels, k = n_fold_req, list = TRUE)
        # Small classes do not fill every requested fold. Indexing past
        # the folds that exist is a subscript error and drops the whole check.
        if (!fold_note && length(folds) < opt$cv_repeats) {
          log_msg(paste(
            "[NOLEAK] Nested CV requested", opt$cv_repeats,
            "folds. This group size produced", length(folds), "non-empty folds."
          ))
          fold_note <- TRUE
        }
        for (fold_idx in seq_along(folds)) {
          test_idx <- as.integer(folds[[fold_idx]])
          if (length(test_idx) < 1L) next
          train_idx <- setdiff(seq_len(nrow(ml_data_subset)), test_idx)
          if (length(train_idx) < 2L) next
          splits[[length(splits) + 1]] <- list(
            cv = "nested", rep = rep_idx, fold = fold_idx, train = train_idx, test = test_idx
          )
        }
      }
    }
  }
  if (length(splits) == 0) {
    log_msg("[NOLEAK] Skipped. There are no cross-validation splits.")
    return(FALSE)
  }

  n_cache <- n_markers
  if (exists("marker_seq_region") && length(marker_seq_region) > 0) {
    n_cache <- max(n_cache, max(marker_seq_region))
  }

  log_msg(paste(
    "[NOLEAK] Differential tests for", length(splits),
    "training sets, keeping up to", n_cache, "markers. Calls run one after another."
  ))
  t0 <- Sys.time()
  n_called <- 0L
  n_reused <- 0L
  marker_log <- list()
  g_n <- min(n_markers, nrow(global_dmrs))
  gkey <- noleakage_region_key(global_dmrs[seq_len(g_n), , drop = FALSE])

  for (sp in splits) {
    train_ids <- ids[sp$train]
    key <- paste(sort(train_ids), collapse = "\t")
    cached <- if (exists(key, envir = noleakage_state$cache, inherits = FALSE)) {
      get(key, envir = noleakage_state$cache, inherits = FALSE)
    } else {
      NULL
    }
    needs_rank <- is.null(cached) || (
      isTRUE(cached$ok) &&
        ncol(cached$perc) < n_cache &&
        (is.null(cached$asked) || cached$asked < n_cache)
    )
    if (needs_rank) {
      n_called <- n_called + 1L
      one <- tryCatch(
        {
          diff <- noleakage_diff_train(
            noleakage_state$united, train_ids,
            noleakage_state$cov_df, noleakage_state$sample_ids
          )
          chosen <- noleakage_rank_dmrs(diff, n_cache)
          extracted <- noleakage_methylation(noleakage_state$united, chosen)
          list(ok = TRUE, regions = extracted$regions, perc = extracted$perc, asked = n_cache)
        },
        error = function(e) {
          log_msg(paste("[NOLEAK] Training set failed:", e$message))
          list(ok = FALSE, reason = e$message)
        }
      )
      assign(key, one, envir = noleakage_state$cache)
      cached <- one
    } else if (isTRUE(cached$ok)) {
      n_reused <- n_reused + 1L
    }
    if (!isTRUE(cached$ok)) {
      next
    }
    n_use <- min(n_markers, nrow(cached$regions))
    regs <- cached$regions[seq_len(n_use), , drop = FALSE]
    in_global <- noleakage_region_key(regs) %in% gkey
    marker_log[[length(marker_log) + 1]] <- data.frame(
      cv_type = sp$cv,
      repetition = sp$rep,
      fold = sp$fold,
      train_samples = length(sp$train),
      test_samples = length(sp$test),
      dmr_rank = seq_len(n_use),
      chr = regs$chr,
      start = regs$start,
      end = regs$end,
      strand = if ("strand" %in% names(regs)) regs$strand else NA,
      meth_diff = regs$meth.diff,
      qvalue = regs$qvalue,
      in_all_animal_top = in_global,
      stringsAsFactors = FALSE
    )
  }

  elapsed <- round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)
  log_msg(paste(
    "[NOLEAK] Differential tests finished in", elapsed, "minutes.",
    n_called, "new calls,", n_reused, "reused from an earlier marker count."
  ))
  n_failed <- length(splits) - length(marker_log)
  if (n_failed > 0) {
    log_msg(paste(
      "[NOLEAK]", n_failed, "of", length(splits),
      "training sets had no region passing the q-value and methylation-difference filters.",
      "Those folds are left out of the no-leakage accuracy."
    ))
  }
  if (length(marker_log) == 0) {
    log_msg("[NOLEAK] No training set produced markers. This marker count will not have a check.")
    return(FALSE)
  }

  marker_df <- do.call(rbind, marker_log)
  fold_id <- paste(marker_df$cv_type, marker_df$repetition, marker_df$fold)
  n_per_fold <- tapply(marker_df$dmr_rank, fold_id, max)
  n_short <- sum(n_per_fold < n_markers)
  if (n_short > 0) {
    log_msg(paste(
      "[NOLEAK]", n_short, "of", length(n_per_fold),
      "training sets had fewer than", n_markers,
      "regions passing both filters. Those folds use only the regions that passed."
    ))
  }
  out_dir <- file.path(opt$output_dir, "marker_selection_check")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  out_file <- file.path(out_dir, paste0("noleakage_markers_", reg_label, "_", n_markers, "markers.csv"))
  write.csv(marker_df, out_file, row.names = FALSE)
  log_msg(paste("[NOLEAK] Saved marker lists:", basename(out_file)))

  for (cv_name in unique(marker_df$cv_type)) {
    sub <- marker_df[marker_df$cv_type == cv_name, , drop = FALSE]
    fold_key <- paste(sub$repetition, sub$fold)
    ov <- tapply(sub$in_all_animal_top, fold_key, mean)
    assign(paste(n_markers, cv_name), mean(as.numeric(ov)), envir = noleakage_state$overlap)
    log_msg(paste(
      "[NOLEAK]", cv_name, "CV, mean share of training-set markers also in the all-animal list:",
      round(100 * mean(as.numeric(ov)), 1), "%"
    ))
  }
  TRUE
}

noleakage_feature_split <- function(ml_data_subset, n_markers) {
  force(ml_data_subset)
  force(n_markers)
  function(train_indices, test_indices) {
    train_indices <- as.integer(train_indices)
    test_indices <- as.integer(test_indices)
    train_ids <- rownames(ml_data_subset)[train_indices]
    test_ids <- rownames(ml_data_subset)[test_indices]
    key <- paste(sort(train_ids), collapse = "\t")
    if (!exists(key, envir = noleakage_state$cache, inherits = FALSE)) {
      stop("No cached differential test for this training set")
    }
    cached <- get(key, envir = noleakage_state$cache, inherits = FALSE)
    if (!isTRUE(cached$ok)) {
      stop(cached$reason)
    }
    n_use <- min(n_markers, ncol(cached$perc))
    if (n_use < 1) {
      stop("No markers available for this training set")
    }
    cols <- colnames(cached$perc)[seq_len(n_use)]
    take <- function(sample_ids, idx) {
      missing <- sample_ids[!sample_ids %in% rownames(cached$perc)]
      if (length(missing) > 0) {
        stop("A sample in this fold is missing from the methylation matrix")
      }
      x <- as.data.frame(cached$perc[sample_ids, cols, drop = FALSE])
      rownames(x) <- sample_ids
      x$label <- factor(ml_data_subset$label[idx], levels = levels(ml_data_subset$label))
      x
    }
    train_df <- take(train_ids, train_indices)
    test_df <- take(test_ids, test_indices)
    for (j in seq_len(n_use)) {
      med <- stats::median(train_df[[j]], na.rm = TRUE)
      if (!is.finite(med)) med <- 50
      train_na <- is.na(train_df[[j]])
      test_na <- is.na(test_df[[j]])
      if (any(train_na)) train_df[[j]][train_na] <- med
      if (any(test_na)) test_df[[j]][test_na] <- med
    }
    list(train = train_df, test = test_df)
  }
}

noleak_summary_value <- function(cvres, field) {
  if (is.null(cvres) || is.null(cvres$summary)) {
    return(NA_real_)
  }
  value <- cvres$summary[[field]]
  if (is.null(value) || length(value) == 0) {
    return(NA_real_)
  }
  as.numeric(value)
}

noleak_overlap <- function(n_markers, cv_name) {
  if (is.null(noleakage_state) || is.null(noleakage_state$overlap)) {
    return(NA_real_)
  }
  key <- paste(n_markers, cv_name)
  if (!exists(key, envir = noleakage_state$overlap, inherits = FALSE)) {
    return(NA_real_)
  }
  as.numeric(get(key, envir = noleakage_state$overlap, inherits = FALSE))
}

bind_result_row <- function(existing, row) {
  if (is.null(existing) || nrow(existing) == 0) {
    return(row)
  }
  for (nm in setdiff(names(row), names(existing))) {
    existing[[nm]] <- NA
  }
  for (nm in setdiff(names(existing), names(row))) {
    row[[nm]] <- NA
  }
  rbind(existing[, names(row), drop = FALSE], row[, names(row), drop = FALSE])
}

impute_from_training <- function(train_df, test_df = NULL) {
  train_df <- as.data.frame(train_df)
  if (!is.null(test_df)) {
    test_df <- as.data.frame(test_df)
  }
  skip <- c("label", "INTERNAL_ROW_ID")
  feature_cols <- setdiff(names(train_df), skip)
  medians <- setNames(rep(NA_real_, length(feature_cols)), feature_cols)
  for (col in feature_cols) {
    if (!is.numeric(train_df[[col]])) {
      next
    }
    med <- stats::median(train_df[[col]], na.rm = TRUE)
    if (!is.finite(med)) {
      med <- 50
    }
    medians[[col]] <- med
    train_miss <- is.na(train_df[[col]])
    if (any(train_miss)) {
      train_df[[col]][train_miss] <- med
    }
    if (!is.null(test_df) && col %in% names(test_df) && is.numeric(test_df[[col]])) {
      test_miss <- is.na(test_df[[col]])
      if (any(test_miss)) {
        test_df[[col]][test_miss] <- med
      }
    }
  }
  list(train = train_df, test = test_df, medians = medians)
}


# ---------------------------
# Plotting functions
# ---------------------------
plot_dmr_barplot <- function(dmrs, treatment_groups, output_dir, region_label, n_markers) {
  tryCatch(
    {
      # ===== GET GROUP ORDER AND COLORS (for consistency, but not used in this plot) =====
      group_names_ordered <- NULL
      group_colors <- NULL

      # Priority 1: Check global environment for treatment_processed
      if (exists("treatment_processed", envir = .GlobalEnv)) {
        tp <- get("treatment_processed", envir = .GlobalEnv)
        if (!is.null(tp) && !is.null(tp$group_names)) {
          group_names_ordered <- tp$group_names
          group_colors <- tp$group_colors
        }
      }

      # Priority 2: Check global environment for opt
      if (is.null(group_names_ordered) && exists("opt", envir = .GlobalEnv)) {
        opt_global <- get("opt", envir = .GlobalEnv)
        if (!is.null(opt_global$group_names)) {
          group_names_ordered <- trimws(strsplit(opt_global$group_names, ",")[[1]])
          if (!is.null(opt_global$group_colors)) {
            group_colors <- trimws(strsplit(opt_global$group_colors, ",")[[1]])
            names(group_colors) <- group_names_ordered
          }
        }
      }

      # Priority 3: Fallback to factor levels
      if (is.null(group_names_ordered)) {
        group_names_ordered <- levels(treatment_groups)
      }

      # Set default colors if needed
      if (is.null(group_colors)) {
        n_groups <- length(group_names_ordered)
        group_colors <- METHYLSENSE_COLORS$Extended[1:n_groups]
        for (i in seq_along(group_names_ordered)) {
          nm <- group_names_ordered[i]
          if (grepl("Control", nm, ignore.case = TRUE)) {
            group_colors[i] <- METHYLSENSE_COLORS$Control
          } else if (grepl("Infect|Asper", nm, ignore.case = TRUE)) {
            group_colors[i] <- METHYLSENSE_COLORS$Infected
          } else if (grepl("Suspect", nm, ignore.case = TRUE)) group_colors[i] <- METHYLSENSE_COLORS$Suspected
        }
        names(group_colors) <- group_names_ordered
      }

      log_msg(paste("[PLOT] DMR barplot (individual DMRs, not grouped)"))

      # Validate inputs
      if (is.null(dmrs) || nrow(dmrs) < 1) {
        log_warning("No DMRs provided for bar plot", "Plotting")
        return(NULL)
      }

      if (n_markers > nrow(dmrs)) {
        log_warning(paste("Requested", n_markers, "markers but only", nrow(dmrs), "available"), "Plotting")
        n_markers <- nrow(dmrs)
      }

      # Check required columns exist
      required_cols <- c("DMR_ID", "meth.diff", "qvalue")
      missing_cols <- setdiff(required_cols, colnames(dmrs))

      if (length(missing_cols) > 0) {
        log_warning(paste("Missing columns for bar plot:", paste(missing_cols, collapse = ", ")), "Plotting")
        return(NULL)
      }

      # Prepare data for plotting (use top N markers)
      plot_data <- dmrs[1:n_markers, ]

      dmr_plot_data <- data.frame(
        DMR_ID = plot_data$DMR_ID,
        meth_diff = plot_data$meth.diff,
        qvalue = plot_data$qvalue,
        significance = ifelse(plot_data$qvalue < 0.001, "***",
          ifelse(plot_data$qvalue < 0.01, "**",
            ifelse(plot_data$qvalue < 0.05, "*", "ns")
          )
        ),
        direction = methylation_direction(plot_data$meth.diff),
        stringsAsFactors = FALSE
      )

      # Create bar plot
      p1 <- ggplot(dmr_plot_data, aes(
        x = reorder(DMR_ID, abs(meth_diff)),
        y = meth_diff,
        fill = direction
      )) +
        geom_bar(stat = "identity", alpha = 0.8) +
        geom_text(aes(label = significance),
          hjust = ifelse(dmr_plot_data$meth_diff > 0, -0.1, 1.1),
          vjust = 0.5, size = 3
        ) +
        scale_fill_manual(values = c(
          "Hypermethylated" = METHYLSENSE_COLORS$Hyper,
          "Hypomethylated" = METHYLSENSE_COLORS$Hypo
        )) +
        # REMOVED: scale_x_discrete (not needed, x-axis is DMR_ID not Group)
        coord_flip() +
        labs(
          title = paste("Top", n_markers, "DMRs -", region_label),
          subtitle = paste("Significance: *** p<0.001, ** p<0.01, * p<0.05"),
          x = "DMR ID",
          y = "Methylation difference (%)",
          fill = "Direction"
        ) +
        theme_methylsense() +
        theme(
          plot.title = element_text(size = 14, face = "bold"),
          plot.subtitle = element_text(size = 10),
          axis.text.y = element_text(size = 8),
          legend.position = "bottom"
        )

      # Save plot
      plot_file <- file.path(output_dir, paste0("dmr_barplot_", n_markers, "markers.png"))
      save_plot_universal(p1, plot_file, width = 10, height = max(6, n_markers * 0.3))

      log_msg(paste("[PLOT] DMR barplot saved:", basename(plot_file)))
      return(plot_file)
    },
    error = function(e) {
      log_error(paste("Bar plot failed:", e$message), "Plotting")
      log_error(paste("Call:", paste(deparse(e$call), collapse = " ")), "Plotting")
      return(NULL)
    }
  )
}

plot_group_methylation_summary <- function(methylation_matrix, treatment_groups,
                                           dmrs, output_dir, region_label, n_markers,
                                           group_names = NULL, group_colors = NULL,
                                           data_dir = NULL) {
  tryCatch(
    {
      # Validate inputs
      if (length(treatment_groups) != nrow(methylation_matrix)) {
        log_warning("Treatment length mismatch in group summary", "Plotting")
        return(NULL)
      }

      # ===== GET GROUP ORDER AND COLORS =====
      group_names_ordered <- NULL
      group_colors_to_use <- NULL

      # Priority 1: Use explicitly passed parameters
      if (!is.null(group_names)) {
        group_names_ordered <- group_names
        group_colors_to_use <- group_colors
      }

      # Priority 2: Check global environment for treatment_processed
      if (is.null(group_names_ordered) && exists("treatment_processed", envir = .GlobalEnv)) {
        tp <- get("treatment_processed", envir = .GlobalEnv)
        if (!is.null(tp) && !is.null(tp$group_names)) {
          group_names_ordered <- tp$group_names
          group_colors_to_use <- tp$group_colors
        }
      }

      # Priority 3: Check global environment for opt
      if (is.null(group_names_ordered) && exists("opt", envir = .GlobalEnv)) {
        opt_global <- get("opt", envir = .GlobalEnv)
        if (!is.null(opt_global$group_names)) {
          group_names_ordered <- trimws(strsplit(opt_global$group_names, ",")[[1]])
          if (!is.null(opt_global$group_colors)) {
            group_colors_to_use <- trimws(strsplit(opt_global$group_colors, ",")[[1]])
            names(group_colors_to_use) <- group_names_ordered
          }
        }
      }

      # Priority 4: Fallback to factor levels
      if (is.null(group_names_ordered)) {
        group_names_ordered <- levels(treatment_groups)
      }

      # Set default colors if needed
      if (is.null(group_colors_to_use)) {
        n_groups <- length(group_names_ordered)
        # Use MethylSense extended palette
        group_colors_to_use <- METHYLSENSE_COLORS$Extended[1:n_groups]
        for (i in seq_along(group_names_ordered)) {
          nm <- group_names_ordered[i]
          if (grepl("Control", nm, ignore.case = TRUE)) {
            group_colors_to_use[i] <- METHYLSENSE_COLORS$Control
          } else if (grepl("Infect|Asper", nm, ignore.case = TRUE)) {
            group_colors_to_use[i] <- METHYLSENSE_COLORS$Infected
          } else if (grepl("Suspect", nm, ignore.case = TRUE)) group_colors_to_use[i] <- METHYLSENSE_COLORS$Suspected
        }
        names(group_colors_to_use) <- group_names_ordered
      }

      log_msg(paste("[PLOT] Group methylation summary order:", paste(group_names_ordered, collapse = " -> ")))
      log_msg(paste("[PLOT] Using colors:", paste(names(group_colors_to_use), "=",
        group_colors_to_use,
        collapse = ", "
      )))

      # CRITICAL: Convert to character first, then to ordered factor
      treatment_groups <- factor(as.character(treatment_groups), levels = group_names_ordered)

      # DEBUG: Comprehensive group matching diagnostics
      log_msg(paste("[DEBUG] treatment_groups class:", class(treatment_groups)))
      log_msg(paste("[DEBUG] treatment_groups levels:", paste(levels(treatment_groups), collapse = ", ")))
      log_msg(paste("[DEBUG] treatment_groups first 10 values:", paste(head(as.character(treatment_groups), 10), collapse = ", ")))
      log_msg(paste("[DEBUG] group_names_ordered:", paste(group_names_ordered, collapse = ", ")))
      log_msg(paste("[DEBUG] methylation_matrix dimensions:", nrow(methylation_matrix), "rows x", ncol(methylation_matrix), "columns"))
      log_msg(paste("[DEBUG] treatment_groups length:", length(treatment_groups)))

      # Get colors
      if (!is.null(group_colors)) {
        # Use explicitly passed colors
        group_colors_to_use <- group_colors
      } else if (exists("treatment_processed", envir = .GlobalEnv) &&
        !is.null(treatment_processed) &&
        !is.null(treatment_processed$group_colors)) {
        # Use from treatment_processed
        group_colors_to_use <- treatment_processed$group_colors
      } else {
        # Generate default colors - Use MethylSense extended palette
        n_groups <- length(group_names_ordered)
        group_colors_to_use <- METHYLSENSE_COLORS$Extended[1:n_groups]
        for (i in seq_along(group_names_ordered)) {
          nm <- group_names_ordered[i]
          if (grepl("Control", nm, ignore.case = TRUE)) {
            group_colors_to_use[i] <- METHYLSENSE_COLORS$Control
          } else if (grepl("Infect|Asper", nm, ignore.case = TRUE)) {
            group_colors_to_use[i] <- METHYLSENSE_COLORS$Infected
          } else if (grepl("Suspect", nm, ignore.case = TRUE)) group_colors_to_use[i] <- METHYLSENSE_COLORS$Suspected
        }
        names(group_colors_to_use) <- group_names_ordered
      }

      log_msg(paste("[PLOT] Using colors:", paste(names(group_colors_to_use), "=",
        group_colors_to_use,
        collapse = ", "
      )))

      # Rest of function...

      # Calculate mean and SD methylation for each group
      summary_data <- data.frame()

      for (group in group_names_ordered) {
        # ROBUST: Try as.character conversion for matching
        log_msg(paste("[DEBUG] Searching for group:", group))
        log_msg(paste("[DEBUG] treatment_groups unique values:", paste(unique(as.character(treatment_groups)), collapse = ", ")))
        log_msg(paste("[DEBUG] Exact comparison:", as.character(group), "==", paste(head(as.character(treatment_groups), 3), collapse = ", ")))

        group_indices <- which(as.character(treatment_groups) == as.character(group))

        log_msg(paste("[DEBUG] Group:", group, "| Matched indices:", length(group_indices), "| Sample IDs:", paste(head(group_indices, 5), collapse = ", ")))

        if (length(group_indices) == 0) {
          log_warning(paste("No samples found for group:", group, "- adding placeholder with NA"), "Plotting")
          # Add placeholder to maintain structure and prevent complete NA propagation
          summary_data <- rbind(summary_data, data.frame(
            Group = group,
            Mean_Methylation = NA_real_,
            SD = NA_real_,
            SE = NA_real_,
            N = 0,
            stringsAsFactors = FALSE
          ))
          next
        }

        group_matrix <- methylation_matrix[group_indices, , drop = FALSE]
        sample_means <- rowMeans(group_matrix, na.rm = TRUE)

        group_mean <- mean(sample_means, na.rm = TRUE)
        group_sd <- sd(sample_means, na.rm = TRUE)
        group_n <- length(sample_means)
        group_se <- group_sd / sqrt(group_n)

        log_msg(paste("[DEBUG] Group:", group, "| N:", group_n, "| Mean:", round(group_mean, 2), "| SD:", round(group_sd, 2)))

        summary_data <- rbind(summary_data, data.frame(
          Group = group,
          Mean_Methylation = group_mean,
          SD = group_sd,
          SE = group_se,
          N = group_n,
          stringsAsFactors = FALSE
        ))
      }

      # CRITICAL: Ensure Group column maintains order
      summary_data$Group <- factor(summary_data$Group, levels = group_names_ordered)

      # UPDATED: Get colors from treatment_processed or use defaults
      n_groups <- nrow(summary_data)

      if (exists("treatment_processed") && !is.null(treatment_processed) &&
        !is.null(treatment_processed$group_colors)) {
        # Use custom colors
        group_colors <- treatment_processed$group_colors
        log_msg(paste("[PLOT] Using custom colors:", paste(names(group_colors), "=", group_colors, collapse = ", ")))
      } else {
        # Default colors - Use MethylSense extended palette
        group_colors <- METHYLSENSE_COLORS$Extended[1:n_groups]
        for (i in seq_along(group_names_ordered)) {
          nm <- group_names_ordered[i]
          if (grepl("Control", nm, ignore.case = TRUE)) {
            group_colors[i] <- METHYLSENSE_COLORS$Control
          } else if (grepl("Infect|Asper", nm, ignore.case = TRUE)) {
            group_colors[i] <- METHYLSENSE_COLORS$Infected
          } else if (grepl("Suspect", nm, ignore.case = TRUE)) group_colors[i] <- METHYLSENSE_COLORS$Suspected
        }
        names(group_colors) <- group_names_ordered
      }

      # Create plot with custom colors
      # CRITICAL: Ensure summary_data Group is an ordered factor
      summary_data$Group <- factor(summary_data$Group, levels = group_names_ordered)

      # DEBUG: Verify order
      log_msg(paste("[DEBUG] Summary data groups:", paste(levels(summary_data$Group), collapse = ", ")))
      log_msg(paste("[DEBUG] Summary data rows:", nrow(summary_data)))

      # Create individual sample data for violin plot
      violin_data <- data.frame()
      for (group in group_names_ordered) {
        group_indices <- which(as.character(treatment_groups) == as.character(group))
        if (length(group_indices) > 0) {
          group_matrix <- methylation_matrix[group_indices, , drop = FALSE]
          sample_means <- rowMeans(group_matrix, na.rm = TRUE)
          violin_data <- rbind(violin_data, data.frame(
            Group = group,
            Methylation = sample_means,
            stringsAsFactors = FALSE
          ))
        }
      }
      violin_data$Group <- factor(violin_data$Group, levels = group_names_ordered)

      # Create plot with violin + boxplot + points
      p_summary <- ggplot(violin_data, aes(x = Group, y = Methylation, fill = Group)) +
        geom_violin(alpha = 0.6, scale = "width", trim = FALSE) +
        geom_boxplot(width = 0.15, alpha = 0.8, outlier.shape = NA) +
        geom_jitter(aes(color = Group), width = 0.1, alpha = 0.7, size = 2) +
        stat_summary(fun = mean, geom = "point", shape = 18, size = 4, color = "black") +
        scale_fill_manual(
          values = group_colors_to_use,
          limits = group_names_ordered, # CRITICAL
          breaks = group_names_ordered, # CRITICAL
          drop = FALSE
        ) +
        scale_color_manual(
          values = group_colors_to_use,
          limits = group_names_ordered,
          breaks = group_names_ordered,
          drop = FALSE,
          guide = "none"
        ) +
        scale_x_discrete(
          limits = group_names_ordered, # CRITICAL: Force x-axis order
          breaks = group_names_ordered, # CRITICAL
          drop = FALSE
        ) +
        labs(
          title = paste("Methylation distribution across", n_markers, "significant DMRs"),
          subtitle = paste("Region:", region_label, "| Diamond = group mean"),
          x = "Treatment groups",
          y = "Mean methylation level (%)",
          caption = paste("Based on", n_markers, "top DMRs | n =", table(violin_data$Group)[1], "per group")
        ) +
        theme_methylsense() +
        theme(
          plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
          plot.subtitle = element_text(size = 12, hjust = 0.5),
          axis.title = element_text(size = 12),
          axis.text.x = element_text(size = 11, angle = 45, hjust = 1),
          axis.text.y = element_text(size = 11),
          legend.position = "none",
          panel.grid.major.x = element_blank(),
          panel.grid.minor = element_blank()
        )

      # Save plot
      summary_plot_file <- file.path(output_dir, paste0(
        "group_methylation_summary_",
        n_markers, "markers.png"
      ))

      save_plot_universal(p_summary, summary_plot_file, width = 10, height = 8)

      # Save stats beside the other marker tables, not beside the figure
      stats_home <- if (is.null(data_dir) || !nzchar(data_dir)) output_dir else data_dir
      dir.create(stats_home, recursive = TRUE, showWarnings = FALSE)
      summary_stats_file <- file.path(stats_home, paste0(
        "group_methylation_stats_",
        n_markers, "markers.csv"
      ))
      write.csv(summary_data, summary_stats_file, row.names = FALSE)

      log_msg(paste("[PLOT] Group summary saved:", basename(summary_plot_file)))
      return(list(plot = summary_plot_file, stats = summary_stats_file))
    },
    error = function(e) {
      log_error(paste("Group summary failed:", e$message), "Plotting")
      return(NULL)
    }
  )
}

# Enhanced ROC curve plotting function with proper binary/multiclass handling
plot_roc_curves <- function(pred_prob, actual_labels, model_name, output_dir,
                            region_label, n_markers, positive_class = NULL) {
  tryCatch(
    {
      # ===== STEP 1: GET GROUP ORDER AND COLORS =====
      # Try multiple sources in priority order
      group_names_ordered <- NULL
      color_palette <- NULL

      # Priority 1: Check global environment for treatment_processed
      if (exists("treatment_processed", envir = .GlobalEnv)) {
        tp <- get("treatment_processed", envir = .GlobalEnv)
        if (!is.null(tp) && !is.null(tp$group_names)) {
          group_names_ordered <- tp$group_names
          color_palette <- tp$group_colors
        }
      }

      # Priority 2: Check global environment for opt
      if (is.null(group_names_ordered) && exists("opt", envir = .GlobalEnv)) {
        opt_global <- get("opt", envir = .GlobalEnv)
        if (!is.null(opt_global$group_names)) {
          group_names_ordered <- trimws(strsplit(opt_global$group_names, ",")[[1]])
          if (!is.null(opt_global$group_colors)) {
            color_palette <- trimws(strsplit(opt_global$group_colors, ",")[[1]])
            names(color_palette) <- group_names_ordered
          }
        }
      }

      # Priority 3: Use actual_labels factor levels as fallback
      if (is.null(group_names_ordered)) {
        group_names_ordered <- levels(actual_labels)
      }

      # Force evaluation of group_names_ordered to prevent lazy evaluation issues
      # This must happen immediately after setting group_names_ordered
      group_names_ordered <- as.character(group_names_ordered)

      # Set default colors if not found
      n_classes <- length(group_names_ordered)
      if (is.null(color_palette)) {
        color_palette <- methylsense_group_colours(group_names_ordered)
      }

      log_msg(paste("[ROC] Group order:", paste(group_names_ordered, collapse = " -> ")))
      log_msg(paste("[ROC] Colors:", paste(names(color_palette), "=", color_palette, collapse = ", ")))

      # ===== STEP 2: ENSURE ACTUAL_LABELS IS CORRECTLY ORDERED =====
      actual_labels <- factor(as.character(actual_labels), levels = group_names_ordered)

      classes <- levels(actual_labels)
      n_classes <- length(classes)

      if (n_classes == 2) {
        # ===== BINARY CLASSIFICATION =====
        log_msg(paste("[ROC] Binary classification:", paste(group_names_ordered, collapse = " vs ")))

        # Determine positive and negative classes
        pair_bin <- binary_contrast_classes(classes)
        pos_class <- pair_bin$positive
        neg_class <- pair_bin$reference

        log_msg(paste("[ROC] Reference (negative):", neg_class))
        log_msg(paste("[ROC] Target (positive):", pos_class))
        log_msg(paste("[ROC] Using positive class from CLI:", positive_class))

        # Verify pred_prob has the positive class column
        if (!pos_class %in% colnames(pred_prob)) {
          log_error(paste("Positive class", pos_class, "not found in prediction probabilities"), "ROC")
          log_msg(paste("[DEBUG] Available columns:", paste(colnames(pred_prob), collapse = ", ")))
          return(list(auc = 0))
        }

        # CRITICAL: Create ROC with POSITIVE CLASS as SECOND level
        # pROC expects: levels = c(control/negative, case/positive)
        roc_obj <- pROC::roc(
          response = actual_labels,
          predictor = pred_prob[, pos_class],
          levels = c(neg_class, pos_class), # CRITICAL: negative first, positive second
          direction = "<",
          quiet = TRUE
        )

        auc_value <- as.numeric(pROC::auc(roc_obj))

        # Validate AUC
        if (is.na(auc_value) || !is.finite(auc_value)) {
          log_warning("Invalid AUC value", "ROC")
          auc_value <- NA_real_
        }

        log_msg(paste("[OK] Binary ROC AUC:", round(auc_value, 3)))

        # Get color for positive class
        roc_color <- if (pos_class %in% names(color_palette)) {
          color_palette[pos_class]
        } else {
          METHYLSENSE_COLORS$Hyper
        }

        # Create binary ROC plot
        roc_data <- data.frame(
          sensitivity = roc_obj$sensitivities,
          specificity = roc_obj$specificities
        )

        roc_data <- methylsense_roc_order(roc_data)

        p_binary <- ggplot(roc_data, aes(x = 1 - specificity, y = sensitivity)) +
          geom_path(color = roc_color, linewidth = 1.2) +
          geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray50") +
          annotate("text",
            x = 0.7, y = 0.3,
            label = paste0("AUC = ", round(auc_value, 3)),
            size = 5, fontface = "bold"
          ) +
          annotate("text",
            x = 0.7, y = 0.2,
            label = paste0("Positive: ", pos_class),
            size = 4, color = roc_color, fontface = "bold"
          ) +
          annotate("text",
            x = 0.7, y = 0.15,
            label = paste0("Reference: ", neg_class),
            size = 3.5, color = "gray40"
          ) +
          labs(
            title = paste("Binary ROC curve:", model_name),
            subtitle = paste(pos_class, "(target) vs", neg_class, "(reference) |", n_markers, "markers"),
            x = "1 - Specificity (FPR)",
            y = "Sensitivity (TPR)"
          ) +
          theme_methylsense() +
          theme(
            plot.title = element_text(size = 14, face = "bold"),
            legend.position = "none"
          ) +
          coord_equal() +
          xlim(0, 1) +
          ylim(0, 1)

        binary_roc_file <- file.path(output_dir, "roc_curve_binary.png")
        save_plot_universal(p_binary, binary_roc_file, width = 8, height = 8)

        log_msg(paste("[PLOT] Binary ROC curve saved:", basename(binary_roc_file)))

        return(list(
          binary_roc = binary_roc_file,
          auc = auc_value,
          roc_obj = roc_obj
        ))
      } else {
        # ===== MULTI-CLASS CLASSIFICATION =====
        log_msg(paste("[ROC] Multi-class classification:", n_classes, "classes"))
        log_msg(paste("[ROC] Multi-class order:", paste(group_names_ordered, collapse = " -> ")))

        all_roc_data <- list()
        auc_values <- numeric(n_classes)
        names(auc_values) <- group_names_ordered

        # Calculate one-vs-rest ROC for each class IN YOUR ORDER
          for (i in seq_along(group_names_ordered)) {
            class_name <- group_names_ordered[i]

            # Create binary labels: current class vs all others
            binary_labels <- factor(
              ifelse(actual_labels == class_name, class_name, "Other"),
              levels = c("Other", class_name)
            )

            # Get predicted probabilities for this class
            if (class_name %in% colnames(pred_prob)) {
              class_probs <- pred_prob[, class_name]

              roc_obj <- pROC::roc(
                response = binary_labels,
                predictor = class_probs,
                levels = c("Other", class_name),
                direction = "<",
                quiet = TRUE
              )

            auc_values[class_name] <- as.numeric(pROC::auc(roc_obj))

            all_roc_data[[class_name]] <- data.frame(
              sensitivity = roc_obj$sensitivities,
              specificity = roc_obj$specificities,
              class = class_name,
              auc = auc_values[class_name],
              stringsAsFactors = FALSE
            )
          }
        }

        # Combine all ROC data with ORDERED factor
        roc_data_combined <- do.call(rbind, all_roc_data)
        roc_data_combined$class <- factor(roc_data_combined$class, levels = group_names_ordered)
        roc_data_combined <- methylsense_roc_order(roc_data_combined, group = "class")

        # Create multi-class ROC plot
          p_multiclass <- ggplot(
            roc_data_combined,
            aes(
              x = 1 - specificity, y = sensitivity,
              color = class, linetype = class
            )
          ) +
            geom_path(linewidth = 1.2) +
            geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray") +
            scale_color_manual(
              values = color_palette,
              limits = group_names_ordered,
              breaks = group_names_ordered,
              labels = paste0(group_names_ordered, " (AUC=", round(auc_values[group_names_ordered], 3), ")"),
              drop = FALSE
            ) +
            scale_linetype_manual(
              values = rep("solid", n_classes),
              limits = group_names_ordered,
              breaks = group_names_ordered,
              labels = paste0(group_names_ordered, " (AUC=", round(auc_values[group_names_ordered], 3), ")"),
              drop = FALSE
            ) +
            labs(
              title = paste("Multi-class ROC curves:", model_name),
              subtitle = paste(
                "One-vs-Rest |", n_markers, "markers | Mean AUC =",
                round(mean(auc_values), 3)
              ),
              x = "1 - Specificity (FPR)",
              y = "Sensitivity (TPR)",
              colour = "Class (one-vs-rest)",
              linetype = "Class (one-vs-rest)"
            ) +
            theme_methylsense() +
            theme(
              plot.title = element_text(size = 14, face = "bold"),
              legend.position = "bottom",
              legend.justification = "center",
              legend.text = element_text(size = 10)
            ) +
            guides(colour = guide_legend(nrow = 1), linetype = guide_legend(nrow = 1)) +
            coord_equal() +
            xlim(0, 1) +
            ylim(0, 1)

        # Remove the .png extension from multiclass_roc_file definition first:
        multiclass_roc_file <- file.path(output_dir, "roc_curves_multiclass") # No .png!
        save_plot_universal(p_multiclass, multiclass_roc_file, width = 10, height = 8)

        mean_auc <- mean(auc_values, na.rm = TRUE)

        log_msg(paste(
          "[OK] Multi-class AUC values (in order):",
          paste(group_names_ordered, "=", round(auc_values[group_names_ordered], 3), collapse = ", ")
        ))
        log_msg(paste("[PLOT] Multi-class ROC curves saved:", basename(multiclass_roc_file)))

        return(list(
          multiclass_roc = multiclass_roc_file,
          auc = mean_auc,
          auc_per_class = auc_values
        ))
      }
    },
    error = function(e) {
      log_error(paste("ROC curve creation failed:", e$message), "ROC plotting")
      return(list(auc = 0))
    }
  )
}

# ================================================================================
# PRECISION-RECALL CURVES - PUBLICATION QUALITY
# ================================================================================

plot_pr_curves <- function(pred_prob, actual_labels, model_name, output_dir,
                           region_label, n_markers, positive_class = NULL) {
  tryCatch(
    {
      # Get group order and colors (same as ROC)
      group_names_ordered <- NULL
      color_palette <- NULL

      if (exists("treatment_processed", envir = .GlobalEnv)) {
        tp <- get("treatment_processed", envir = .GlobalEnv)
        if (!is.null(tp) && !is.null(tp$group_names)) {
          group_names_ordered <- tp$group_names
          color_palette <- tp$group_colors
        }
      }

      if (is.null(group_names_ordered) && exists("opt", envir = .GlobalEnv)) {
        opt_global <- get("opt", envir = .GlobalEnv)
        if (!is.null(opt_global$group_names)) {
          group_names_ordered <- trimws(strsplit(opt_global$group_names, ",")[[1]])
          if (!is.null(opt_global$group_colors)) {
            color_palette <- trimws(strsplit(opt_global$group_colors, ",")[[1]])
            names(color_palette) <- group_names_ordered
          }
        }
      }

      if (is.null(group_names_ordered)) {
        group_names_ordered <- levels(actual_labels)
      }

      n_classes <- length(group_names_ordered)
      if (is.null(color_palette)) {
        color_palette <- methylsense_group_colours(group_names_ordered)
      }

      log_msg(paste("[PR] Group order:", paste(group_names_ordered, collapse = " -> ")))
      log_msg(paste("[PR] Colors:", paste(names(color_palette), "=", color_palette, collapse = ", ")))

      actual_labels <- factor(as.character(actual_labels), levels = group_names_ordered)

      if (n_classes == 2) {
        # Binary PR curve
        pair_bin <- binary_contrast_classes(group_names_ordered)
        pos_class <- pair_bin$positive
        neg_class <- pair_bin$reference

        log_msg(paste("[PR] Binary - Positive class:", pos_class))

        if (!pos_class %in% colnames(pred_prob)) {
          log_error(paste("Positive class", pos_class, "not found in predictions"), "PR")
          return(list(pr_auc = 0))
        }

        binary_labels <- ifelse(actual_labels == pos_class, 1, 0)
        pr_curve <- PRROC::pr.curve(
          scores.class0 = pred_prob[, pos_class],
          weights.class0 = binary_labels,
          curve = TRUE
        )

        pr_auc <- pr_curve$auc.integral
        log_msg(paste("[OK] Binary PR-AUC:", round(pr_auc, 3)))

        pr_color <- if (pos_class %in% names(color_palette)) {
          color_palette[pos_class]
        } else {
          METHYLSENSE_COLORS$Hyper
        }

        pr_data <- data.frame(
          recall = pr_curve$curve[, 1],
          precision = pr_curve$curve[, 2]
        )

        p_binary <- ggplot(pr_data, aes(x = recall, y = precision)) +
          geom_line(color = pr_color, size = 1.2) +
          geom_hline(
            yintercept = sum(binary_labels) / length(binary_labels),
            linetype = "dashed", color = "gray50"
          ) +
          annotate("text",
            x = 0.3, y = 0.3,
            label = paste0("PR-AUC = ", round(pr_auc, 3)),
            size = 5, fontface = "bold"
          ) +
          annotate("text",
            x = 0.3, y = 0.2,
            label = paste0("Positive: ", pos_class),
            size = 4, color = pr_color, fontface = "bold"
          ) +
          labs(
            title = paste("Precision-recall curve:", model_name),
            subtitle = paste(region_label, "|", n_markers, "markers |", pos_class, "vs", neg_class),
            x = "Recall (sensitivity)",
            y = "Precision (PPV)"
          ) +
          scale_x_continuous(limits = c(0, 1), expand = c(0.01, 0.01)) +
          scale_y_continuous(limits = c(0, 1), expand = c(0.01, 0.01)) +
          theme_methylsense() +
          theme(
            plot.title = element_text(size = 14, face = "bold"),
            plot.subtitle = element_text(size = 10),
            axis.title = element_text(size = 12, face = "bold"),
            axis.text = element_text(size = 10)
          )

        pr_file <- file.path(output_dir, paste0("pr_curve_", pos_class))
        save_plot_universal(p_binary, pr_file, width = 8, height = 7)
        log_msg(paste("[PLOT] Binary PR curve saved:", basename(pr_file)))

        return(list(binary_pr = pr_file, pr_auc = pr_auc))
      } else {
        # Multi-class PR curves
        log_msg(paste("[PR] Multi-class:", n_classes, "classes"))

        pr_auc_values <- numeric(n_classes)
        names(pr_auc_values) <- group_names_ordered
        pr_curves_list <- list()

        for (i in seq_along(group_names_ordered)) {
          class_name <- group_names_ordered[i]
          binary_labels <- ifelse(actual_labels == class_name, 1, 0)

          if (class_name %in% colnames(pred_prob)) {
            pr_curve <- PRROC::pr.curve(
              scores.class0 = pred_prob[, class_name],
              weights.class0 = binary_labels,
              curve = TRUE
            )
            pr_auc_values[i] <- pr_curve$auc.integral
            pr_curves_list[[class_name]] <- pr_curve
          } else {
            pr_auc_values[i] <- 0
          }
        }

        mean_pr_auc <- mean(pr_auc_values, na.rm = TRUE)
        log_msg(paste("[OK] Multi-class mean PR-AUC:", round(mean_pr_auc, 3)))

        # Create multi-class plot
        pr_data_list <- list()
        for (class_name in group_names_ordered) {
          if (class_name %in% names(pr_curves_list)) {
            pr_data_list[[class_name]] <- data.frame(
              recall = pr_curves_list[[class_name]]$curve[, 1],
              precision = pr_curves_list[[class_name]]$curve[, 2],
              class = class_name
            )
          }
        }

        pr_data_combined <- do.call(rbind, pr_data_list)
        pr_data_combined$class <- factor(pr_data_combined$class, levels = group_names_ordered)

        p_multi <- ggplot(pr_data_combined, aes(x = recall, y = precision, color = class)) +
          geom_line(size = 1.2) +
          scale_color_manual(
            values = color_palette,
            labels = paste0(group_names_ordered, " (PR-AUC=", round(pr_auc_values[group_names_ordered], 3), ")"),
            name = "Class (one-vs-rest)"
          ) +
          labs(
            title = paste("Precision-recall curves:", model_name),
            subtitle = paste(
              "One-vs-Rest |", n_markers, "markers | Mean PR-AUC =",
              round(mean_pr_auc, 3)
            ),
            x = "Recall (sensitivity)",
            y = "Precision (PPV)"
          ) +
          scale_x_continuous(limits = c(0, 1), expand = c(0.01, 0.01)) +
          scale_y_continuous(limits = c(0, 1), expand = c(0.01, 0.01)) +
          theme_methylsense() +
          theme(
            plot.title = element_text(size = 14, face = "bold"),
            plot.subtitle = element_text(size = 10),
            axis.title = element_text(size = 12, face = "bold"),
            legend.position = "right"
          )

        multiclass_pr_file <- file.path(output_dir, "pr_curves_multiclass")
        save_plot_universal(p_multi, multiclass_pr_file, width = 10, height = 7)
        log_msg(paste("[PLOT] Multi-class PR curves saved:", basename(multiclass_pr_file)))

        return(list(
          multiclass_pr = multiclass_pr_file,
          pr_auc = mean_pr_auc,
          pr_auc_per_class = pr_auc_values
        ))
      }
    },
    error = function(e) {
      log_error(paste("PR curve creation failed:", e$message), "PR plotting")
      return(list(pr_auc = 0))
    }
  )
}

# ================================================================================
# PREDICTION PROBABILITY RIDGE PLOTS
# ================================================================================

plot_prediction_probabilities <- function(pred_prob, actual_labels, model_name,
                                          output_dir, region_label, n_markers) {
  tryCatch(
    {
      # ===== STEP 1: GET GROUP ORDER AND COLORS =====
      group_names_ordered <- NULL
      group_colors <- NULL

      # Priority 1: Check global environment for treatment_processed
      if (exists("treatment_processed", envir = .GlobalEnv)) {
        tp <- get("treatment_processed", envir = .GlobalEnv)
        if (!is.null(tp) && !is.null(tp$group_names)) {
          group_names_ordered <- tp$group_names
          group_colors <- tp$group_colors
        }
      }

      # Priority 2: Check global environment for opt
      if (is.null(group_names_ordered) && exists("opt", envir = .GlobalEnv)) {
        opt_global <- get("opt", envir = .GlobalEnv)
        if (!is.null(opt_global$group_names)) {
          group_names_ordered <- trimws(strsplit(opt_global$group_names, ",")[[1]])
          if (!is.null(opt_global$group_colors)) {
            group_colors <- trimws(strsplit(opt_global$group_colors, ",")[[1]])
            names(group_colors) <- group_names_ordered
          }
        }
      }

      # Priority 3: Fallback to factor levels
      if (is.null(group_names_ordered)) {
        group_names_ordered <- levels(actual_labels)
      }

      # Set default colors if needed
      if (is.null(group_colors)) {
        n_groups <- length(group_names_ordered)
        group_colors <- METHYLSENSE_COLORS$Extended[1:n_groups]
        for (i in seq_along(group_names_ordered)) {
          nm <- group_names_ordered[i]
          if (grepl("Control", nm, ignore.case = TRUE)) {
            group_colors[i] <- METHYLSENSE_COLORS$Control
          } else if (grepl("Infect|Asper", nm, ignore.case = TRUE)) {
            group_colors[i] <- METHYLSENSE_COLORS$Infected
          } else if (grepl("Suspect", nm, ignore.case = TRUE)) group_colors[i] <- METHYLSENSE_COLORS$Suspected
        }
        names(group_colors) <- group_names_ordered
      }

      log_msg(paste("[PLOT] Ridge plot order:", paste(group_names_ordered, collapse = " -> ")))
      log_msg(paste(
        "[PLOT] Ridge plot colors:",
        paste(names(group_colors), "=", group_colors, collapse = ", ")
      ))

      # CRITICAL: Ensure actual_labels is correctly ordered
      actual_labels <- factor(as.character(actual_labels), levels = group_names_ordered)

      # ===== STEP 2: PREPARE DATA FOR PLOTTING =====
      prob_data <- data.frame(
        sample_id = rownames(pred_prob),
        actual = actual_labels,
        pred_prob,
        stringsAsFactors = FALSE
      )

      # Reshape for plotting
      prob_long <- reshape2::melt(prob_data,
        id.vars = c("sample_id", "actual"),
        variable.name = "predicted_class",
        value.name = "probability"
      )

      # CRITICAL: Convert to character first, then ordered factor
      prob_long$predicted_class <- as.character(prob_long$predicted_class)
      prob_long$actual <- as.character(prob_long$actual)

      prob_long$predicted_class <- factor(prob_long$predicted_class,
        levels = group_names_ordered
      )
      prob_long$actual <- factor(prob_long$actual, levels = group_names_ordered)

      # ===== STEP 3: DIAGNOSTIC CHECKS =====
      log_msg("[DEBUG] Ridge plot data diagnostics:")
      log_msg(paste("  Total rows:", format(nrow(prob_long), big.mark = ",")))
      log_msg(paste(
        "  Predicted class levels:",
        paste(levels(prob_long$predicted_class), collapse = ", ")
      ))
      log_msg(paste(
        "  Actual class levels:",
        paste(levels(prob_long$actual), collapse = ", ")
      ))

      # Check data availability per predicted class
      pred_class_table <- table(prob_long$predicted_class, useNA = "ifany")
      log_msg("  Predictions per class:")
      for (class_name in names(pred_class_table)) {
        log_msg(paste("    ", class_name, ":", pred_class_table[class_name], "rows"))
      }

      # Check for missing classes
      missing_classes <- character()
      for (class_name in group_names_ordered) {
        n_predictions <- sum(prob_long$predicted_class == class_name, na.rm = TRUE)
        if (n_predictions == 0) {
          missing_classes <- c(missing_classes, class_name)
          log_msg(paste("  [WARN] Zero predictions for class:", class_name))
        } else {
          class_data <- prob_long[prob_long$predicted_class == class_name, ]
          prob_range <- range(class_data$probability, na.rm = TRUE)
          log_msg(paste(
            "  [OK]", class_name, ":", n_predictions, "predictions |",
            "Prob range:", round(prob_range[1], 3), "-", round(prob_range[2], 3)
          ))
        }
      }

      if (length(missing_classes) > 0) {
        log_msg(paste(
          "[WARN] Model never predicts these classes:",
          paste(missing_classes, collapse = ", ")
        ))
        log_msg("       Ridge plot will show empty rows for these classes")
      }

      # Check actual class distribution in prob_long
      actual_class_table <- table(prob_long$actual, useNA = "ifany")
      log_msg("  Actual class distribution in plot data:")
      for (class_name in names(actual_class_table)) {
        log_msg(paste("    ", class_name, ":", actual_class_table[class_name], "rows"))
      }

      # ===== PLOT 1: SIMPLE RIDGE PLOT =====
      if (requireNamespace("ggridges", quietly = TRUE)) {
        tryCatch(
          {
            log_msg("[PLOT] Creating simple ridge plot...")

            # Check if we have any data at all
            if (nrow(prob_long) == 0) {
              log_msg("[ERROR] No data available for ridge plot")
              return(NULL)
            }

            # Create plot with defensive settings (suppress bandwidth messages)
            p_prob_ridge_simple <- suppressMessages(ggplot(
              prob_long,
              aes(
                x = probability,
                y = predicted_class,
                fill = actual
              )
            ) +
              ggridges::geom_density_ridges(
                alpha = 0.7,
                scale = 0.9,
                rel_min_height = 0.001 # Show even very small densities
              ) +
              scale_fill_manual(
                values = group_colors,
                limits = group_names_ordered,
                breaks = group_names_ordered,
                drop = FALSE, # Keep all levels even if no data
                na.value = "gray50" # Color for any NA values
              ) +
              scale_y_discrete(
                limits = rev(group_names_ordered), # Reverse for top-to-bottom
                breaks = rev(group_names_ordered),
                drop = FALSE # Keep all levels even if no data
              ) +
              scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
              labs(
                title = paste("Prediction probability distributions:", model_name),
                subtitle = paste(
                  n_markers, "markers |", region_label,
                  if (length(missing_classes) > 0) {
                    paste(
                      "\nNote: Model never predicts:",
                      paste(missing_classes, collapse = ", ")
                    )
                  } else {
                    ""
                  }
                ),
                x = "Prediction probability",
                y = "Predicted class",
                fill = "Actual class"
              ) +
              theme_methylsense() +
              theme(
                plot.title = element_text(size = 14, face = "bold"),
                plot.subtitle = element_text(size = 10),
                legend.position = "bottom",
                legend.title = element_text(size = 11, face = "bold")
              ))

            # Save plot
            prob_ridge_simple_file <- file.path(
              output_dir,
              "prediction_probabilities_ridge_simple"
            )
            save_plot_universal(p_prob_ridge_simple, prob_ridge_simple_file,
              width = 10, height = 6
            )
            log_msg(paste(
              "[OK] Simple ridge plot saved:",
              basename(prob_ridge_simple_file)
            ))
          },
          error = function(e) {
            log_msg(paste("[ERROR] Simple ridge plot failed:", e$message))
            log_msg(paste("       Error details:", toString(e)))
          }
        )
      } else {
        log_msg("[WARN] ggridges package not available - skipping ridge plots")
      }

      # ===== PLOT 2: RIDGE PLOT WITH JITTERED POINTS =====
      if (requireNamespace("ggridges", quietly = TRUE)) {
        tryCatch(
          {
            log_msg("[PLOT] Creating ridge plot with points...")

            # Check ggridges version for compatibility
            ggridges_version <- packageVersion("ggridges")
            has_jitter_position <- ggridges_version >= "0.5.0"

            if (has_jitter_position) {
              # NEWER VERSION: Use built-in jittered points (suppress bandwidth messages)
              p_prob_ridge_jitter <- suppressMessages(ggplot(
                prob_long,
                aes(
                  x = probability,
                  y = predicted_class,
                  fill = actual
                )
              ) +
                ggridges::geom_density_ridges(
                  alpha = 0.6,
                  scale = 0.9,
                  jittered_points = TRUE,
                  point_shape = "|",
                  point_size = 2,
                  point_alpha = 0.5,
                  position = ggridges::position_points_jitter(width = 0.01, height = 0),
                  rel_min_height = 0.001
                ) +
                scale_fill_manual(
                  values = group_colors,
                  limits = group_names_ordered,
                  breaks = group_names_ordered,
                  drop = FALSE,
                  na.value = "gray50"
                ) +
                scale_y_discrete(
                  limits = rev(group_names_ordered),
                  breaks = rev(group_names_ordered),
                  drop = FALSE
                ) +
                scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
                labs(
                  title = paste(
                    "Prediction probability distributions (with points):",
                    model_name
                  ),
                  subtitle = paste(
                    n_markers, "markers |", region_label,
                    "| Vertical lines show individual samples",
                    if (length(missing_classes) > 0) {
                      paste(
                        "\nNote: Model never predicts:",
                        paste(missing_classes, collapse = ", ")
                      )
                    } else {
                      ""
                    }
                  ),
                  x = "Prediction probability",
                  y = "Predicted class",
                  fill = "Actual class"
                ) +
                theme_methylsense() +
                theme(
                  plot.title = element_text(size = 14, face = "bold"),
                  plot.subtitle = element_text(size = 9),
                  legend.position = "bottom"
                ))
            } else {
              # OLDER VERSION: Manual overlay with geom_point (suppress bandwidth messages)
              # Create numeric y-positions for points
              y_positions <- setNames(
                1:length(group_names_ordered),
                rev(group_names_ordered)
              )

              prob_long$y_numeric <- y_positions[as.character(prob_long$predicted_class)]

              p_prob_ridge_jitter <- suppressMessages(ggplot(
                prob_long,
                aes(
                  x = probability,
                  y = predicted_class,
                  fill = actual,
                  color = actual
                )
              ) +
                # First: density ridges
                ggridges::geom_density_ridges(
                  alpha = 0.5,
                  scale = 0.9,
                  rel_min_height = 0.001
                ) +
                # Second: points at the BASE of each ridge
                geom_point(
                  aes(y = y_numeric),
                  position = position_jitter(width = 0, height = 0.08),
                  alpha = 0.7,
                  size = 2.5,
                  shape = 16
                ) +
                scale_fill_manual(
                  values = group_colors,
                  limits = group_names_ordered,
                  breaks = group_names_ordered,
                  drop = FALSE,
                  na.value = "gray50"
                ) +
                scale_color_manual(
                  values = group_colors,
                  limits = group_names_ordered,
                  breaks = group_names_ordered,
                  drop = FALSE,
                  na.value = "gray50"
                ) +
                scale_y_continuous(
                  breaks = 1:length(group_names_ordered),
                  labels = rev(group_names_ordered),
                  limits = c(0.5, length(group_names_ordered) + 0.5)
                ) +
                scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
                labs(
                  title = paste(
                    "Prediction probability distributions (with points):",
                    model_name
                  ),
                  subtitle = paste(
                    n_markers, "markers |", region_label,
                    "| Points show individual samples"
                  ),
                  x = "Prediction probability",
                  y = "Predicted class",
                  fill = "Actual class",
                  colour = "Actual class"
                ) +
                theme_methylsense() +
                theme(
                  plot.title = element_text(size = 14, face = "bold"),
                  legend.position = "bottom"
                ) +
                guides(
                  fill = guide_legend(override.aes = list(alpha = 0.7)),
                  color = guide_legend(override.aes = list(alpha = 0.9, size = 4))
                ))
            }

            prob_ridge_jitter_file <- file.path(
              output_dir,
              "prediction_probabilities_ridge_with_points"
            )
            save_plot_universal(p_prob_ridge_jitter, prob_ridge_jitter_file,
              width = 10, height = 6
            )
            log_msg(paste(
              "[OK] Ridge plot with points saved:",
              basename(prob_ridge_jitter_file)
            ))
          },
          error = function(e) {
            log_msg(paste("[ERROR] Ridge plot with points failed:", e$message))
            log_msg(paste("       Error details:", toString(e)))
          }
        )
      }

      # ===== PLOT 3: VIOLIN PLOT (YOUR WORKING VERSION) =====
      tryCatch(
        {
          log_msg("[PLOT] Creating violin plot...")

          p_prob_violin <- ggplot(
            prob_long,
            aes(
              x = predicted_class,
              y = probability,
              fill = actual
            )
          ) +
            geom_violin(alpha = 0.7, trim = FALSE, scale = "width") +
            geom_boxplot(width = 0.1, alpha = 0.5, outlier.alpha = 0.3) +
            scale_fill_manual(
              values = group_colors,
              limits = group_names_ordered,
              breaks = group_names_ordered,
              drop = FALSE
            ) +
            scale_x_discrete(
              limits = group_names_ordered,
              breaks = group_names_ordered,
              drop = FALSE
            ) +
            labs(
              title = paste("Prediction probability distributions:", model_name),
              subtitle = paste(n_markers, "markers |", region_label),
              x = "Predicted class",
              y = "Prediction probability",
              fill = "Actual class"
            ) +
            theme_methylsense() +
            theme(
              plot.title = element_text(size = 14, face = "bold"),
              axis.text.x = element_text(angle = 45, hjust = 1),
              legend.position = "bottom"
            ) +
            ylim(0, 1)

          prob_violin_file <- file.path(output_dir, "prediction_probabilities_violin")
          save_plot_universal(p_prob_violin, prob_violin_file, width = 10, height = 8)
          log_msg(paste("[OK] Violin plot saved:", basename(prob_violin_file)))
        },
        error = function(e) {
          log_msg(paste("[ERROR] Violin plot failed:", e$message))
        }
      )

      # ===== PLOT 3B: BAR PLOT WITH ERROR BARS (ALTERNATIVE) =====
      tryCatch(
        {
          log_msg("[PLOT] Creating bar plot with error bars...")

          # Calculate summary statistics
          bar_summary <- prob_long %>%
            group_by(predicted_class, actual) %>%
            summarise(
              mean_prob = mean(probability, na.rm = TRUE),
              sd_prob = sd(probability, na.rm = TRUE),
              n = n(),
              se_prob = sd_prob / sqrt(n),
              .groups = "drop"
            )

          # Ensure factors are ordered
          bar_summary$predicted_class <- factor(bar_summary$predicted_class,
            levels = group_names_ordered
          )
          bar_summary$actual <- factor(bar_summary$actual,
            levels = group_names_ordered
          )

          # Create bar plot with error bars
          p_prob_bar <- ggplot(
            bar_summary,
            aes(
              x = predicted_class,
              y = mean_prob,
              fill = actual
            )
          ) +
            geom_bar(
              stat = "identity",
              position = position_dodge(width = 0.9),
              alpha = 0.8,
              width = 0.8
            ) +
            geom_errorbar(
              aes(
                ymin = pmax(0, mean_prob - se_prob),
                ymax = pmin(1, mean_prob + se_prob)
              ),
              position = position_dodge(width = 0.9),
              width = 0.25,
              linewidth = 0.6
            ) +
            geom_text(aes(label = paste0("n=", n)),
              position = position_dodge(width = 0.9),
              vjust = -1.5,
              size = 3
            ) +
            scale_fill_manual(
              values = group_colors,
              limits = group_names_ordered,
              breaks = group_names_ordered,
              drop = FALSE
            ) +
            scale_x_discrete(
              limits = group_names_ordered,
              breaks = group_names_ordered,
              drop = FALSE
            ) +
            scale_y_continuous(
              limits = c(0, 1.2),
              expand = c(0, 0),
              breaks = seq(0, 1, 0.2)
            ) +
            geom_hline(
              yintercept = 0.5,
              linetype = "dashed",
              color = "gray40",
              alpha = 0.7
            ) +
            labs(
              title = paste("Mean prediction probability by class:", model_name),
              subtitle = paste(
                n_markers, "markers |", region_label,
                "| Error bars show \u00B1 SE | Dashed line at 0.5"
              ),
              x = "Predicted class",
              y = "Mean prediction probability",
              fill = "Actual class"
            ) +
            theme_methylsense() +
            theme(
              plot.title = element_text(size = 14, face = "bold"),
              plot.subtitle = element_text(size = 9),
              axis.text.x = element_text(angle = 45, hjust = 1, size = 11),
              axis.text.y = element_text(size = 11),
              legend.position = "bottom",
              legend.title = element_text(size = 11, face = "bold"),
              panel.grid.major.x = element_blank(),
              panel.grid.minor = element_blank()
            )

          prob_bar_file <- file.path(output_dir, "prediction_probabilities_barplot")
          save_plot_universal(p_prob_bar, prob_bar_file, width = 10, height = 8)
          log_msg(paste("[OK] Bar plot with error bars saved:", basename(prob_bar_file)))
        },
        error = function(e) {
          log_msg(paste("[ERROR] Bar plot failed:", e$message))
        }
      )

      # ===== PLOT 4: CONFIDENCE PLOT =====
      tryCatch(
        {
          log_msg("[PLOT] Creating confidence plot...")

          # Calculate max probability and predicted class for each sample
          prob_cols <- setdiff(colnames(prob_data), c("sample_id", "actual"))
          prob_data$max_prob <- apply(prob_data[, prob_cols], 1, max)
          prob_data$predicted <- prob_cols[apply(prob_data[, prob_cols], 1, which.max)]
          prob_data$correct <- (as.character(prob_data$actual) == prob_data$predicted)

          # Ensure actual is ordered factor
          prob_data$actual <- factor(as.character(prob_data$actual),
            levels = group_names_ordered
          )

          p_confidence <- ggplot(prob_data, aes(x = actual, y = max_prob, color = correct)) +
            geom_jitter(width = 0.2, size = 3, alpha = 0.7) +
            geom_hline(yintercept = 0.5, linetype = "dashed", color = "gray50") +
            scale_color_manual(
              values = c("FALSE" = METHYLSENSE_COLORS$Hyper, "TRUE" = METHYLSENSE_COLORS$Control),
              labels = c("FALSE" = "Incorrect", "TRUE" = "Correct")
            ) +
            scale_x_discrete(
              limits = group_names_ordered,
              breaks = group_names_ordered,
              drop = FALSE
            ) +
            labs(
              title = paste("Prediction confidence:", model_name),
              subtitle = paste(n_markers, "markers |", region_label),
              x = "Actual class",
              y = "Maximum prediction probability",
              colour = "Prediction"
            ) +
            theme_methylsense() +
            theme(
              plot.title = element_text(size = 14, face = "bold"),
              axis.text.x = element_text(angle = 45, hjust = 1),
              legend.position = "bottom"
            ) +
            ylim(0, 1)

          confidence_file <- file.path(output_dir, "prediction_confidence")
          save_plot_universal(p_confidence, confidence_file, width = 10, height = 8)
          log_msg(paste("[OK] Confidence plot saved:", basename(confidence_file)))
        },
        error = function(e) {
          log_msg(paste("[ERROR] Confidence plot failed:", e$message))
        }
      )

      # ===== RETURN SUMMARY =====
      return(list(
        ridge_simple = if (exists("prob_ridge_simple_file")) prob_ridge_simple_file else NULL,
        ridge_jitter = if (exists("prob_ridge_jitter_file")) prob_ridge_jitter_file else NULL,
        violin = if (exists("prob_violin_file")) prob_violin_file else NULL,
        confidence = if (exists("confidence_file")) confidence_file else NULL
      ))
    },
    error = function(e) {
      log_error(paste("Prediction probability plots failed:", e$message), "Plotting")
      log_error(paste("Error details:", toString(e)), "Plotting")
      return(NULL)
    }
  )
}

# ================================================================================
# STANDARD CV VISUALIZATION SUITE
# ================================================================================

plot_noleak_comparison <- function(cv_regular, cv_regular_noleak, cv_nested, cv_nested_noleak,
                                   model_name, output_dir, n_markers) {
  pairs <- list(
    list(cv = "Monte Carlo", all = cv_regular, train = cv_regular_noleak),
    list(cv = "Nested", all = cv_nested, train = cv_nested_noleak)
  )
  pairs <- Filter(function(p) {
    !is.null(p$all) && !is.null(p$all$summary) &&
      !is.null(p$train) && !is.null(p$train$summary)
  }, pairs)
  if (length(pairs) == 0L) {
    return(NULL)
  }

  metric_row <- function(pair, source, res, metric, mean_field, lo_field, hi_field) {
    sm <- res$summary
    mean_val <- sm[[mean_field]]
    lo <- sm[[lo_field]]
    hi <- sm[[hi_field]]
    if (is.null(mean_val) || length(mean_val) == 0L || !is.finite(mean_val)) {
      return(NULL)
    }
    if (is.null(lo) || !is.finite(lo)) lo <- mean_val
    if (is.null(hi) || !is.finite(hi)) hi <- mean_val
    data.frame(
      cv = pair$cv, markers = source, metric = metric,
      mean = mean_val, lo = lo, hi = hi,
      stringsAsFactors = FALSE
    )
  }

  rows <- list()
  for (pair in pairs) {
    rows[[length(rows) + 1L]] <- metric_row(pair, "All animals", pair$all, "Accuracy", "mean_accuracy", "accuracy_95ci_lower", "accuracy_95ci_upper")
    rows[[length(rows) + 1L]] <- metric_row(pair, "Training set", pair$train, "Accuracy", "mean_accuracy", "accuracy_95ci_lower", "accuracy_95ci_upper")
    rows[[length(rows) + 1L]] <- metric_row(pair, "All animals", pair$all, "AUC", "mean_auc", "auc_95ci_lower", "auc_95ci_upper")
    rows[[length(rows) + 1L]] <- metric_row(pair, "Training set", pair$train, "AUC", "mean_auc", "auc_95ci_lower", "auc_95ci_upper")
  }
  rows <- rows[!vapply(rows, is.null, logical(1))]
  if (length(rows) == 0L) {
    return(NULL)
  }
  summary_df <- do.call(rbind, rows)
  summary_df$markers <- factor(summary_df$markers, levels = c("All animals", "Training set"))
  summary_df$cv <- factor(summary_df$cv, levels = c("Monte Carlo", "Nested"))

  cv_dir <- file.path(output_dir, "repeated_splits", "plots")
  dir.create(cv_dir, recursive = TRUE, showWarnings = FALSE)
  ms_theme <- if (exists("theme_methylsense", mode = "function")) theme_methylsense() else ggplot2::theme_bw(base_size = 12)
  plot_files <- list()

  summary_plot <- ggplot2::ggplot(summary_df, ggplot2::aes(x = cv, y = mean, colour = markers)) +
    ggplot2::geom_pointrange(
      ggplot2::aes(ymin = lo, ymax = hi),
      position = ggplot2::position_dodge(width = 0.4),
      size = 0.7
    ) +
    ggplot2::facet_wrap(~metric, nrow = 1) +
    ggplot2::scale_colour_manual(values = c("All animals" = "#1b4f72", "Training set" = "#b9770e")) +
    ggplot2::coord_cartesian(ylim = c(0, 1)) +
    ggplot2::labs(
      title = paste("Leakage check:", model_name, "with", n_markers, "markers"),
      subtitle = "Mean and 95% interval. Training-set markers were chosen without the held-out animals.",
      x = NULL, y = NULL, colour = "Markers"
    ) +
    ms_theme
  summary_path <- file.path(cv_dir, paste0("noleak_comparison_", model_name, "_", n_markers, "markers"))
  save_plot_universal(summary_plot, summary_path, width = 8, height = 4.5)
  plot_files$summary <- summary_path

  fold_rows <- list()
  for (pair in pairs) {
    all_folds <- pair$all$fold_results
    train_folds <- pair$train$fold_results
    if (is.null(all_folds) || is.null(train_folds)) next
    n <- min(nrow(all_folds), nrow(train_folds))
    if (n < 1L) next
    fold_rows[[length(fold_rows) + 1L]] <- data.frame(
      cv = pair$cv,
      fold = seq_len(n),
      all_animals = all_folds$accuracy[seq_len(n)],
      training_set = train_folds$accuracy[seq_len(n)],
      stringsAsFactors = FALSE
    )
  }
  if (length(fold_rows) > 0L) {
    fold_df <- do.call(rbind, fold_rows)
    fold_long <- rbind(
      data.frame(cv = fold_df$cv, fold = fold_df$fold, markers = "All animals", accuracy = fold_df$all_animals),
      data.frame(cv = fold_df$cv, fold = fold_df$fold, markers = "Training set", accuracy = fold_df$training_set)
    )
    fold_long$markers <- factor(fold_long$markers, levels = c("All animals", "Training set"))
    fold_plot <- ggplot2::ggplot(fold_long, ggplot2::aes(x = fold, y = accuracy, colour = markers, group = markers)) +
      ggplot2::geom_line(size = 0.6) +
      ggplot2::geom_point(size = 2) +
      ggplot2::facet_wrap(~cv, nrow = 1) +
      ggplot2::scale_colour_manual(values = c("All animals" = "#1b4f72", "Training set" = "#b9770e")) +
      ggplot2::coord_cartesian(ylim = c(0, 1)) +
      ggplot2::labs(
        title = paste("Accuracy by repeat:", model_name, "with", n_markers, "markers"),
        x = "Repeat", y = "Accuracy", colour = "Markers"
      ) +
      ms_theme
    fold_path <- file.path(cv_dir, paste0("noleak_folds_", model_name, "_", n_markers, "markers"))
    save_plot_universal(fold_plot, fold_path, width = 8, height = 4.5)
    plot_files$folds <- fold_path
  }

  log_msg(paste("[PLOT] Leakage comparison saved in repeated_splits/plots for", model_name))
  plot_files
}

plot_standard_cv_results <- function(cv_result_regular,
                                     model_name, output_dir, region_label, n_markers) {
  if (is.null(cv_result_regular)) {
    log_msg("[PLOT] No standard CV results to plot")
    return(NULL)
  }

  log_msg("[PLOT] Creating standard CV visualisation suite...")

  # Create standard CV output directory
  standard_dir <- file.path(output_dir, "repeated_splits", "plots", "monte_carlo")
  dir.create(standard_dir, showWarnings = FALSE, recursive = TRUE)

  plot_files <- list()

  # ===== PLOT 1: Fold-by-Fold Performance =====
  tryCatch(
    {
      fold_data <- cv_result_regular$fold_results
      fold_data$fold <- 1:nrow(fold_data)

      fold_long <- reshape2::melt(fold_data,
        id.vars = "fold",
        measure.vars = c("accuracy", "mean_sensitivity", "mean_specificity", "auc"),
        variable.name = "metric",
        value.name = "value"
      )

      fold_long$metric <- factor(fold_long$metric,
        levels = c("accuracy", "mean_sensitivity", "mean_specificity", "auc"),
        labels = c("Accuracy", "Sensitivity", "Specificity", "AUC")
      )

      n_folds <- nrow(fold_data)
      ci_data <- data.frame(
        metric = factor(c("Accuracy", "Sensitivity", "Specificity", "AUC"),
          levels = c("Accuracy", "Sensitivity", "Specificity", "AUC")
        ),
        mean_val = c(
          cv_result_regular$summary$mean_accuracy,
          cv_result_regular$summary$mean_sensitivity,
          cv_result_regular$summary$mean_specificity,
          cv_result_regular$summary$mean_auc
        ),
        sd_val = c(
          cv_result_regular$summary$sd_accuracy,
          cv_result_regular$summary$sd_sensitivity,
          cv_result_regular$summary$sd_specificity,
          cv_result_regular$summary$sd_auc
        )
      )
      ci_data$ci_lower <- c(
        cv_result_regular$summary$accuracy_95ci_lower,
        cv_result_regular$summary$sensitivity_95ci_lower,
        cv_result_regular$summary$specificity_95ci_lower,
        cv_result_regular$summary$auc_95ci_lower
      )
      ci_data$ci_upper <- c(
        cv_result_regular$summary$accuracy_95ci_upper,
        cv_result_regular$summary$sensitivity_95ci_upper,
        cv_result_regular$summary$specificity_95ci_upper,
        cv_result_regular$summary$auc_95ci_upper
      )
      ci_data$label <- sprintf(
        "Mean: %.2f [%.2f-%.2f]",
        ci_data$mean_val, ci_data$ci_lower, ci_data$ci_upper
      )

      p_fold_performance <- ggplot(fold_long, aes(x = fold, y = value, color = metric, group = metric)) +
        geom_line(size = 1) +
        geom_point(size = 3) +
        geom_hline(data = data.frame(
          metric = c("Accuracy", "Sensitivity", "Specificity", "AUC"),
          mean_val = c(
            cv_result_regular$summary$mean_accuracy,
            cv_result_regular$summary$mean_sensitivity,
            cv_result_regular$summary$mean_specificity,
            cv_result_regular$summary$mean_auc
          )
        ), aes(yintercept = mean_val, color = metric), linetype = "dashed", alpha = 0.5) +
        # Add Mean [95% CI] annotation in bottom-right corner of each facet
        geom_text(
          data = ci_data,
          aes(x = Inf, y = 0.05, label = label),
          hjust = 1.1, vjust = 0, size = 3.5, color = "black", fontface = "bold",
          inherit.aes = FALSE
        ) +
        facet_wrap(~metric, scales = "free_y", nrow = 2) +
        scale_color_brewer(palette = "Set1") +
        labs(
          title = paste("Standard CV performance by fold:", model_name),
          subtitle = paste(
            n_markers, "markers |", region_label,
            "| Dashed lines show mean across folds"
          ),
          x = "CV fold",
          y = "Value",
          colour = "Metric"
        ) +
        theme_methylsense() +
        theme(
          plot.title = element_text(size = 14, face = "bold"),
          legend.position = "none",
          strip.text = element_text(size = 12, face = "bold"),
          plot.background = element_rect(fill = "white", color = NA),
          panel.background = element_rect(fill = "white", color = NA)
        ) +
        ylim(0, 1)

      fold_performance_file <- file.path(standard_dir, "standard_cv_fold_performance.png")
      save_plot_universal(p_fold_performance, fold_performance_file, width = 12, height = 8)
      plot_files$fold_performance <- fold_performance_file

      log_msg("[PLOT] Standard CV fold performance plot created")
    },
    error = function(e) {
      log_error(paste("Standard CV fold plots failed:", e$message), "Plotting")
    }
  )

  # ===== PLOT 2: Metric Distributions (Raincloud Plot) =====
  tryCatch(
    {
      fold_data <- cv_result_regular$fold_results
      fold_data$fold <- 1:nrow(fold_data)

      fold_long <- reshape2::melt(fold_data,
        id.vars = "fold",
        measure.vars = c("accuracy", "mean_sensitivity", "mean_specificity", "auc"),
        variable.name = "metric",
        value.name = "value"
      )

      fold_long$metric <- factor(fold_long$metric,
        levels = c("accuracy", "mean_sensitivity", "mean_specificity", "auc"),
        labels = c("Accuracy", "Sensitivity", "Specificity", "AUC")
      )

      p_raincloud <- ggplot(fold_long, aes(x = metric, y = value, fill = metric)) +
        geom_violin(alpha = 0.5, trim = FALSE) +
        geom_boxplot(width = 0.2, alpha = 0.7, outlier.alpha = 0) +
        geom_jitter(width = 0.1, alpha = 0.6, size = 2) +
        stat_summary(
          fun = mean, geom = "point", shape = 23, size = 4,
          fill = "white", color = "black"
        ) +
        scale_fill_manual(values = METHYLSENSE_COLORS$Extended) +
        labs(
          title = paste("Standard CV performance distribution:", model_name),
          subtitle = paste(
            n_markers, "markers |", region_label,
            "| Diamond = mean, box = IQR, dots = individual folds"
          ),
          x = "",
          y = "Value",
          fill = "Metric"
        ) +
        theme_methylsense() +
        theme(
          plot.title = element_text(size = 14, face = "bold"),
          axis.text.x = element_text(size = 12, face = "bold"),
          legend.position = "none",
          plot.background = element_rect(fill = "white", color = NA),
          panel.background = element_rect(fill = "white", color = NA)
        ) +
        ylim(0, 1)

      raincloud_file <- file.path(standard_dir, "standard_cv_distributions.png")
      save_plot_universal(p_raincloud, raincloud_file, width = 10, height = 8)
      plot_files$distributions <- raincloud_file

      log_msg("[PLOT] Standard CV distribution plot created")
    },
    error = function(e) {
      log_error(paste("Standard CV distribution plot failed:", e$message), "Plotting")
    }
  )

  return(plot_files)
}

# ================================================================================
# NESTED CV VISUALIZATION SUITE
# ================================================================================

plot_nested_cv_results <- function(cv_result_regular, cv_result_nested,
                                   model_name, output_dir, region_label, n_markers) {
  if (is.null(cv_result_nested)) {
    log_msg("[PLOT] No nested CV results to plot")
    return(NULL)
  }

  log_msg("[PLOT] Creating nested CV visualisation suite...")

  # Create nested CV output directory
  nested_dir <- file.path(output_dir, "repeated_splits", "plots", "nested")
  dir.create(nested_dir, showWarnings = FALSE, recursive = TRUE)

  plot_files <- list()

  # ===== PLOT 1: Comparison Forest Plot =====
  tryCatch(
    {
      if (!is.null(cv_result_regular)) {
        # Prepare data for all metrics
        comparison_data <- data.frame(
          Method = rep(c("Regular CV", "Nested CV"), 3),
          Metric = rep(c("Accuracy", "Sensitivity", "Specificity"), each = 2),
          Mean = c(
            cv_result_regular$summary$mean_accuracy, cv_result_nested$summary$mean_accuracy,
            cv_result_regular$summary$mean_sensitivity, cv_result_nested$summary$mean_sensitivity,
            cv_result_regular$summary$mean_specificity, cv_result_nested$summary$mean_specificity
          ),
          Lower = c(
            cv_result_regular$summary$accuracy_95ci_lower, cv_result_nested$summary$accuracy_95ci_lower,
            cv_result_regular$summary$sensitivity_95ci_lower, cv_result_nested$summary$sensitivity_95ci_lower,
            cv_result_regular$summary$specificity_95ci_lower, cv_result_nested$summary$specificity_95ci_lower
          ),
          Upper = c(
            cv_result_regular$summary$accuracy_95ci_upper, cv_result_nested$summary$accuracy_95ci_upper,
            cv_result_regular$summary$sensitivity_95ci_upper, cv_result_nested$summary$sensitivity_95ci_upper,
            cv_result_regular$summary$specificity_95ci_upper, cv_result_nested$summary$specificity_95ci_upper
          ),
          CV_Type = factor(rep(c("Regular CV", "Nested CV"), 3),
            levels = c("Regular CV", "Nested CV")
          )
        )

        # Order metrics
        comparison_data$Metric <- factor(comparison_data$Metric,
          levels = c("Accuracy", "Sensitivity", "Specificity")
        )

        # Calculate optimism bias
        bias_accuracy <- cv_result_regular$summary$mean_accuracy - cv_result_nested$summary$mean_accuracy
        bias_sensitivity <- cv_result_regular$summary$mean_sensitivity - cv_result_nested$summary$mean_sensitivity
        bias_specificity <- cv_result_regular$summary$mean_specificity - cv_result_nested$summary$mean_specificity

        p_comparison <- ggplot(comparison_data, aes(x = Mean, y = Metric, color = CV_Type, shape = CV_Type)) +
          geom_point(size = 4, position = position_dodge(width = 0.5)) +
          geom_errorbarh(aes(xmin = Lower, xmax = Upper),
            height = 0.3, size = 1,
            position = position_dodge(width = 0.5)
          ) +
          geom_vline(xintercept = 0.5, linetype = "dotted", color = "gray70", alpha = 0.5) +
          scale_color_manual(
            values = c("Regular CV" = METHYLSENSE_COLORS$Suspected, "Nested CV" = METHYLSENSE_COLORS$Infected),
            labels = c(
              "Regular CV" = "Regular CV (may be optimistic)",
              "Nested CV" = "Nested CV (model retuned per fold)"
            )
          ) +
          scale_shape_manual(
            values = c("Regular CV" = 16, "Nested CV" = 17),
            labels = c(
              "Regular CV" = "Regular CV (may be optimistic)",
              "Nested CV" = "Nested CV (model retuned per fold)"
            )
          ) +
          labs(
            title = paste("Cross-validation performance comparison:", model_name),
            subtitle = paste(
              n_markers, "markers |", region_label,
              "\nOptimism bias: Accuracy =", sprintf("%+.3f", bias_accuracy),
              "| Sensitivity =", sprintf("%+.3f", bias_sensitivity),
              "| Specificity =", sprintf("%+.3f", bias_specificity)
            ),
            x = "Performance metric (95% CI)",
            y = "",
            colour = "Method",
            shape = "Method"
          ) +
          theme_methylsense() +
          theme(
            plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
            plot.subtitle = element_text(size = 10, hjust = 0.5),
            axis.text.y = element_text(size = 12, face = "bold"),
            legend.position = "bottom",
            legend.title = element_blank(),
            panel.grid.major.y = element_line(color = "gray90"),
            panel.grid.minor = element_blank()
          ) +
          xlim(0, 1)

        comparison_file <- file.path(nested_dir, "cv_comparison_forest.png")
        save_plot_universal(p_comparison, comparison_file, width = 10, height = 6)
        plot_files$comparison <- comparison_file

        log_msg("[PLOT] Forest plot created with Accuracy, Sensitivity, and Specificity")
      }
    },
    error = function(e) {
      log_error(paste("Forest plot failed:", e$message), "Plotting")
    }
  )
  # ===== PLOT 2: Nested CV ROC Curves (all outer folds) =====
  tryCatch(
    {
      # Binary nested CV stores per-fold ROC points. Multi-class runs leave
      # this list empty. 1:length(list()) is c(1, 0) in R, so skip before rbind.
      if (!is.null(cv_result_nested$fold_roc_data) &&
          length(cv_result_nested$fold_roc_data) > 0) {
        roc_list <- lapply(seq_along(cv_result_nested$fold_roc_data), function(i) {
          fold_data <- cv_result_nested$fold_roc_data[[i]]
          if (!is.null(fold_data)) {
            fold_data$fold <- paste("Fold", i)
            n_auc <- length(cv_result_nested$fold_results$auc)
            if (n_auc >= i) {
              fold_data$auc <- cv_result_nested$fold_results$auc[i]
            }
            return(fold_data)
          }
          return(NULL)
        })
        roc_list <- Filter(Negate(is.null), roc_list)

        if (length(roc_list) > 0) {
          all_roc_data <- do.call(rbind, roc_list)

          if (!is.null(all_roc_data) && nrow(all_roc_data) > 0) {
          all_roc_data <- methylsense_roc_order(all_roc_data, group = "fold")
          p_nested_roc <- ggplot(
            all_roc_data,
            aes(
              x = 1 - specificity, y = sensitivity,
              group = fold, color = fold
            )
          ) +
            geom_path(alpha = 0.6, linewidth = 1) +
            geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray50") +
            annotate("text",
              x = 0.7, y = 0.3,
              label = paste0(
                "Mean AUC = ",
                round(cv_result_nested$summary$mean_auc, 3),
                "\n95% CI [",
                round(cv_result_nested$summary$auc_95ci_lower, 3), "-",
                round(cv_result_nested$summary$auc_95ci_upper, 3), "]"
              ),
              size = 4, fontface = "bold"
            ) +
            labs(
              title = paste("Nested CV ROC curves:", model_name),
              subtitle = paste(
                n_markers, "markers |", region_label,
                "| Each curve is an independent outer fold"
              ),
              x = "1 - Specificity (false positive rate)",
              y = "Sensitivity (true positive rate)",
              colour = "Outer fold"
            ) +
            theme_methylsense() +
            theme(
              plot.title = element_text(size = 14, face = "bold"),
              legend.position = "bottom",
              legend.justification = "center"
            ) +
            coord_equal() +
            xlim(0, 1) +
            ylim(0, 1)

          nested_roc_file <- file.path(nested_dir, "nested_cv_roc_all_folds.png")
          save_plot_universal(p_nested_roc, nested_roc_file, width = 10, height = 8)
          plot_files$nested_roc <- nested_roc_file

          log_msg("[PLOT] Nested ROC curves created")
          }
        }
      }
    },
    error = function(e) {
      log_error(paste("Nested ROC plot failed:", e$message), "Plotting")
    }
  )
  # ===== PREPARE DATA FOR PLOTS 3 & 4 =====
  tryCatch(
    {
      fold_data <- cv_result_nested$fold_results
      fold_data$fold <- 1:nrow(fold_data)

      # DEBUG: Show what columns actually exist
      log_msg(paste("[DEBUG] Available columns in fold_results:", paste(colnames(fold_data), collapse = ", ")))
      log_msg(paste("[DEBUG] Looking for: accuracy, mean_sensitivity, mean_specificity, auc"))

      fold_long <- reshape2::melt(fold_data,
        id.vars = "fold",
        measure.vars = c("accuracy", "mean_sensitivity", "mean_specificity", "auc"),
        variable.name = "metric",
        value.name = "value"
      )

      fold_long$metric <- factor(fold_long$metric,
        levels = c("accuracy", "mean_sensitivity", "mean_specificity", "auc"),
        labels = c("Accuracy", "Sensitivity", "Specificity", "AUC")
      )

      # ===== PLOT 3: Fold-by-Fold Performance =====
      n_folds <- nrow(fold_data)
      ci_data <- data.frame(
        metric = factor(c("Accuracy", "Sensitivity", "Specificity", "AUC"),
          levels = c("Accuracy", "Sensitivity", "Specificity", "AUC")
        ),
        mean_val = c(
          cv_result_nested$summary$mean_accuracy,
          cv_result_nested$summary$mean_sensitivity,
          cv_result_nested$summary$mean_specificity,
          cv_result_nested$summary$mean_auc
        ),
        sd_val = c(
          cv_result_nested$summary$sd_accuracy,
          cv_result_nested$summary$sd_sensitivity,
          cv_result_nested$summary$sd_specificity,
          cv_result_nested$summary$sd_auc
        )
      )
      ci_data$ci_lower <- c(
        cv_result_nested$summary$accuracy_95ci_lower,
        cv_result_nested$summary$sensitivity_95ci_lower,
        cv_result_nested$summary$specificity_95ci_lower,
        cv_result_nested$summary$auc_95ci_lower
      )
      ci_data$ci_upper <- c(
        cv_result_nested$summary$accuracy_95ci_upper,
        cv_result_nested$summary$sensitivity_95ci_upper,
        cv_result_nested$summary$specificity_95ci_upper,
        cv_result_nested$summary$auc_95ci_upper
      )
      ci_data$label <- sprintf(
        "Mean: %.2f [%.2f-%.2f]",
        ci_data$mean_val, ci_data$ci_lower, ci_data$ci_upper
      )

      p_fold_performance <- ggplot(fold_long, aes(x = fold, y = value, color = metric, group = metric)) +
        geom_line(size = 1) +
        geom_point(size = 3) +
        geom_hline(data = data.frame(
          metric = c("Accuracy", "Sensitivity", "Specificity", "AUC"),
          mean_val = c(
            cv_result_nested$summary$mean_accuracy,
            cv_result_nested$summary$mean_sensitivity,
            cv_result_nested$summary$mean_specificity,
            cv_result_nested$summary$mean_auc
          )
        ), aes(yintercept = mean_val, color = metric), linetype = "dashed", alpha = 0.5) +
        # Add Mean [95% CI] annotation in bottom-right corner of each facet
        geom_text(
          data = ci_data,
          aes(x = Inf, y = 0.05, label = label),
          hjust = 1.1, vjust = 0, size = 3.5, color = "black", fontface = "bold",
          inherit.aes = FALSE
        ) +
        facet_wrap(~metric, scales = "free_y", nrow = 2) +
        scale_color_brewer(palette = "Set1") +
        labs(
          title = paste("Nested CV performance by outer fold:", model_name),
          subtitle = paste(
            n_markers, "markers |", region_label,
            "| Dashed lines show mean across folds"
          ),
          x = "Outer fold",
          y = "Value",
          colour = "Metric"
        ) +
        theme_methylsense() +
        theme(
          plot.title = element_text(size = 14, face = "bold"),
          legend.position = "none",
          strip.text = element_text(size = 12, face = "bold"),
          plot.background = element_rect(fill = "white", color = NA),
          panel.background = element_rect(fill = "white", color = NA)
        ) +
        ylim(0, 1)

      fold_performance_file <- file.path(nested_dir, "nested_cv_fold_performance.png")
      save_plot_universal(p_fold_performance, fold_performance_file, width = 12, height = 8)
      plot_files$fold_performance <- fold_performance_file

      log_msg("[PLOT] Nested CV fold performance plot created")

      # ===== PLOT 4: Metric Distributions (Raincloud Plot) =====
      p_raincloud <- ggplot(fold_long, aes(x = metric, y = value, fill = metric)) +
        geom_violin(alpha = 0.5, trim = FALSE) +
        geom_boxplot(width = 0.2, alpha = 0.7, outlier.alpha = 0) +
        geom_jitter(width = 0.1, alpha = 0.6, size = 2) +
        stat_summary(
          fun = mean, geom = "point", shape = 23, size = 4,
          fill = "white", color = "black"
        ) +
        scale_fill_manual(values = METHYLSENSE_COLORS$Extended) +
        labs(
          title = paste("Nested CV performance distribution:", model_name),
          subtitle = paste(
            n_markers, "markers |", region_label,
            "| Diamond = mean, box = IQR, dots = individual folds"
          ),
          x = "",
          y = "Value",
          fill = "Metric"
        ) +
        theme_methylsense() +
        theme(
          plot.title = element_text(size = 14, face = "bold"),
          axis.text.x = element_text(size = 12, face = "bold"),
          legend.position = "none"
        ) +
        ylim(0, 1)

      raincloud_file <- file.path(nested_dir, "nested_cv_distributions.png")
      save_plot_universal(p_raincloud, raincloud_file, width = 10, height = 8)
      plot_files$distributions <- raincloud_file

      log_msg("[PLOT] Distribution plot created")
    },
    error = function(e) {
      log_error(paste("Fold plots failed:", e$message), "Plotting")
    }
  )
  # ===== PLOT 5: Optimism Bias Analysis =====
  tryCatch(
    {
      if (!is.null(cv_result_regular)) {
        bias_data <- data.frame(
          Metric = c("Accuracy", "Sensitivity", "Specificity", "AUC"),
          Regular = c(
            cv_result_regular$summary$mean_accuracy,
            cv_result_regular$summary$mean_sensitivity,
            cv_result_regular$summary$mean_specificity,
            cv_result_regular$summary$mean_auc
          ),
          Nested = c(
            cv_result_nested$summary$mean_accuracy,
            cv_result_nested$summary$mean_sensitivity,
            cv_result_nested$summary$mean_specificity,
            cv_result_nested$summary$mean_auc
          )
        )

        bias_data$Bias <- bias_data$Regular - bias_data$Nested
        bias_data$Metric <- factor(bias_data$Metric,
          levels = c("Accuracy", "Sensitivity", "Specificity", "AUC")
        )

        p_bias <- ggplot(bias_data, aes(x = Metric, y = Bias, fill = Metric)) +
          geom_bar(stat = "identity", alpha = 0.8) +
          geom_hline(yintercept = 0, linetype = "solid", color = "black") +
          geom_hline(
            yintercept = c(-0.05, 0.05), linetype = "dashed",
            color = "red", alpha = 0.5
          ) +
          geom_text(aes(label = sprintf("%.3f", Bias)),
            vjust = ifelse(bias_data$Bias > 0, -0.5, 1.5), size = 4
          ) +
          scale_fill_brewer(palette = "Set2") +
          labs(
            title = paste("Optimism bias analysis:", model_name),
            subtitle = paste(
              n_markers, "markers |", region_label,
              "| Positive = Regular CV overestimates | Red lines = \u00B15% threshold"
            ),
            x = "",
            y = "Optimism bias (regular CV \u2212 nested CV)",
            fill = "Metric"
          ) +
          theme_methylsense() +
          theme(
            plot.title = element_text(size = 14, face = "bold"),
            axis.text.x = element_text(size = 12, face = "bold"),
            legend.position = "none"
          ) +
          ylim(min(c(bias_data$Bias, -0.1)), max(c(bias_data$Bias, 0.1)))

        bias_file <- file.path(nested_dir, "optimism_bias_analysis.png")
        save_plot_universal(p_bias, bias_file, width = 10, height = 6)
        plot_files$bias_analysis <- bias_file

        log_msg("[PLOT] Bias analysis plot created")
      }
    },
    error = function(e) {
      log_error(paste("Bias plot failed:", e$message), "Plotting")
    }
  )

  log_msg(paste("[PLOT] Created", length(plot_files), "nested CV visualisations"))
  log_msg(paste("[DIR] Saved to:", basename(nested_dir)))

  return(plot_files)
}

# ================================================================================
# RANDOM FOREST VISUALIZATION SUITE
# ================================================================================
plot_random_forest_viz <- function(model_fit, train_data, dmrs, output_dir, region_label, n_markers) {
  tryCatch(
    {
      if (model_fit$method != "rf" && model_fit$method != "ranger") {
        return(NULL) # Only works for Random Forest
      }

      log_msg("[PLOT] Creating Random Forest visualisation suite...")

      # Extract the actual randomForest object
      if (model_fit$method == "rf") {
        rf_model <- model_fit$finalModel
      } else if (model_fit$method == "ranger") {
        rf_model <- model_fit$finalModel
        if (!is.null(rf_model$variable.importance)) {
          importance_vals <- rf_model$variable.importance
        } else {
          log_msg("[WARN] Ranger model doesn't have importance scores")
          return(NULL)
        }
      } else {
        return(NULL)
      }

      saved_plots <- list()

      # ===== PLOT 1: Feature Importance =====
      tryCatch(
        {
          if (model_fit$method == "rf") {
            # Use randomForest package function explicitly
            if (!requireNamespace("randomForest", quietly = TRUE)) {
              log_warning("randomForest package not available", "Plotting")
              return(NULL)
            }
            importance_vals <- randomForest::importance(rf_model)
            if (is.matrix(importance_vals)) {
              importance_vals <- importance_vals[, 1]
            }
          } else if (model_fit$method == "ranger") {
            # Already extracted above - just verify it exists
            if (is.null(importance_vals)) {
              log_warning("Ranger importance values not found", "Plotting")
              return(NULL)
            }
          }

          importance_data <- data.frame(
            Feature = names(importance_vals),
            Importance = as.numeric(importance_vals),
            stringsAsFactors = FALSE
          )

          importance_data <- importance_data[order(-importance_data$Importance), ]

          if (nrow(importance_data) > 20) {
            importance_data <- head(importance_data, 20)
          }

          if (!is.null(dmrs) && nrow(importance_data) <= nrow(dmrs)) {
            for (i in 1:nrow(importance_data)) {
              feat_name <- importance_data$Feature[i]
              dmr_idx <- which(dmrs$DMR_ID == feat_name)
              if (length(dmr_idx) > 0) {
                importance_data$Meth_Diff[i] <- dmrs$meth.diff[dmr_idx[1]]
                importance_data$Direction[i] <- methylation_direction(dmrs$meth.diff[dmr_idx[1]])
                if (!isTRUE(opt$omnibus)) {
                  importance_data$Direction[i] <- ifelse(dmrs$meth.diff[dmr_idx[1]] > 0, "Hyper", "Hypo")
                }
              }
            }
          }

          if (!"Direction" %in% colnames(importance_data)) {
            importance_data$Direction <- "Unknown"
          }
          importance_data$Direction[is.na(importance_data$Direction)] <- "Unknown"

          p_importance <- ggplot(importance_data, aes(x = reorder(Feature, Importance), y = Importance)) +
            geom_bar(stat = "identity", aes(fill = Direction), alpha = 0.8) +
            coord_flip() +
            scale_fill_manual(values = c("Hyper" = METHYLSENSE_COLORS$Hyper, "Hypo" = METHYLSENSE_COLORS$Hypo, "Unknown" = METHYLSENSE_COLORS$Neutral)) +
            labs(
              title = "Random forest feature importance",
              subtitle = paste("Top DMRs | Region:", region_label),
              x = "DMR features",
              y = "Mean decrease in Gini",
              fill = "Methylation"
            ) +
            theme_methylsense() +
            theme(
              plot.title = element_text(size = 14, face = "bold"),
              axis.text.y = element_text(size = 8)
            )

          importance_file <- file.path(output_dir, "rf_feature_importance")
          save_plot_universal(p_importance, importance_file, width = 10, height = max(6, nrow(importance_data) * 0.3))
          saved_plots$importance <- importance_file
          log_msg("[PLOT] RF feature importance created")
        },
        error = function(e) {
          log_warning(paste("RF importance plot failed:", e$message), "Plotting")
        }
      )

      # ===== PLOT 2: Decision Tree Example =====
      tryCatch(
        {
          if (requireNamespace("rpart", quietly = TRUE) && requireNamespace("rpart.plot", quietly = TRUE)) {
            tree_model <- rpart::rpart(label ~ .,
              data = train_data, method = "class",
              control = rpart::rpart.control(maxdepth = 4, minsplit = 5)
            )

            # Get plot settings
            if (exists("opt", envir = .GlobalEnv)) {
              opt_global <- get("opt", envir = .GlobalEnv)
              plot_formats <- opt_global$plot_format
              plot_dpi <- opt_global$plot_dpi
            } else {
              plot_formats <- "png"
              plot_dpi <- 300
            }

            plot_formats <- as.character(plot_formats)
            if (length(plot_formats) == 1L && !is.na(plot_formats) && plot_formats == "all") {
              formats_to_save <- c("png", "jpeg", "svg")
            } else {
              formats_to_save <- trimws(unlist(strsplit(plot_formats, ",")))
              formats_to_save <- trimws(formats_to_save)
            }

            tree_file_base <- file.path(output_dir, "rf_decision_tree_example")

            # Build custom palette matching group levels (outside loop — same for every format)
            tree_classes <- levels(train_data$label)
            tree_palette <- vapply(tree_classes, function(cls) {
              cls_lower <- tolower(cls)
              if (grepl("control|healthy|neg|ctrl|wt|wildtype", cls_lower)) {
                METHYLSENSE_COLORS$Control
              } else if (grepl("infect|case|pos|pathogen|diseas", cls_lower)) {
                METHYLSENSE_COLORS$Infected
              } else if (grepl("suspect|intermed|border", cls_lower)) {
                METHYLSENSE_COLORS$Suspected
              } else {
                # Fallback to Extended palette
                idx <- which(tree_classes == cls)
                METHYLSENSE_COLORS$Extended[((idx - 1) %% length(METHYLSENSE_COLORS$Extended)) + 1]
              }
            }, character(1))
            # CRITICAL: rpart.plot requires an UNNAMED vector for multiclass box.palette
            tree_palette <- unname(tree_palette)

            log_msg(paste("[PLOT] Decision tree classes:", paste(tree_classes, collapse = ", ")))
            log_msg(paste("[PLOT] Decision tree palette:", paste(tree_palette, collapse = ", ")))

            for (format in formats_to_save) {
              format <- tolower(format)
              tree_file <- paste0(tree_file_base, ".", format)

              if (format == "png") {
                png(tree_file, width = 12, height = 8, units = "in", res = plot_dpi)
              } else if (format == "jpeg") {
                jpeg(tree_file, width = 12, height = 8, units = "in", res = plot_dpi, quality = 95)
              } else if (format == "svg") {
                svg(tree_file, width = 12, height = 8)
              }

              rpart.plot::rpart.plot(tree_model,
                main = paste("Example Decision Tree\n", region_label, "-", n_markers, "markers"),
                type = 3,
                extra = 104,
                fallen.leaves = TRUE,
                roundint = FALSE,
                box.palette = as.list(tree_palette),
                shadow.col = "gray40",
                branch.lty = 3,
                split.font = 2,
                split.cex = 1.2,
                cex = 1.2
              )

              dev.off()
            }

            saved_plots$tree <- tree_file_base
            log_msg("[PLOT] RF decision tree created")
          }
        },
        error = function(e) {
          log_warning(paste("Decision tree plot failed:", e$message), "Plotting")
        }
      )

      # ===== PLOT 3: Feature Interactions =====
      tryCatch(
        {
          if (n_markers >= 4 && nrow(importance_data) >= 4) {
            top_features <- head(importance_data[order(-importance_data$Importance), ], 4)$Feature

            interaction_matrix <- matrix(0, nrow = length(top_features), ncol = length(top_features))
            rownames(interaction_matrix) <- top_features
            colnames(interaction_matrix) <- top_features

            for (i in 1:length(top_features)) {
              for (j in 1:length(top_features)) {
                if (i != j && top_features[i] %in% colnames(train_data) && top_features[j] %in% colnames(train_data)) {
                  feat1 <- train_data[[top_features[i]]]
                  feat2 <- train_data[[top_features[j]]]
                  if (is.numeric(feat1) && is.numeric(feat2)) {
                    interaction_matrix[i, j] <- abs(cor(feat1, feat2, use = "complete.obs"))
                  }
                }
              }
            }

            # Get plot settings
            if (exists("opt", envir = .GlobalEnv)) {
              opt_global <- get("opt", envir = .GlobalEnv)
              plot_formats <- opt_global$plot_format
              plot_dpi <- opt_global$plot_dpi
            } else {
              plot_formats <- "png"
              plot_dpi <- 300
            }

            plot_formats <- as.character(plot_formats)
            if (length(plot_formats) == 1L && !is.na(plot_formats) && plot_formats == "all") {
              formats_to_save <- c("png", "jpeg", "svg")
            } else {
              formats_to_save <- trimws(unlist(strsplit(plot_formats, ",")))
              formats_to_save <- trimws(formats_to_save)
            }

            interaction_file_base <- file.path(output_dir, "rf_feature_interactions")

            for (format in formats_to_save) {
              format <- tolower(format)

              if (format == "png") {
                interaction_file <- paste0(interaction_file_base, ".png")
                pheatmap::pheatmap(
                  interaction_matrix,
                  main = paste("Top Feature Interactions\n", region_label),
                  color = colorRampPalette(c("white", "red"))(100),
                  display_numbers = TRUE,
                  number_format = "%.2f",
                  cluster_rows = TRUE,
                  cluster_cols = TRUE,
                  filename = interaction_file,
                  width = 8,
                  height = 6
                )
              } else if (format == "jpeg") {
                interaction_file <- paste0(interaction_file_base, ".jpeg")
                jpeg(interaction_file, width = 8, height = 6, units = "in", res = plot_dpi, quality = 95)
                print(pheatmap::pheatmap(
                  interaction_matrix,
                  main = paste("Top Feature Interactions\n", region_label),
                  color = colorRampPalette(c("white", "red"))(100),
                  display_numbers = TRUE,
                  number_format = "%.2f",
                  cluster_rows = TRUE,
                  cluster_cols = TRUE
                ))
                dev.off()
              } else if (format == "svg") {
                interaction_file <- paste0(interaction_file_base, ".svg")
                svg(interaction_file, width = 8, height = 6)
                print(pheatmap::pheatmap(
                  interaction_matrix,
                  main = paste("Top Feature Interactions\n", region_label),
                  color = colorRampPalette(c("white", "red"))(100),
                  display_numbers = TRUE,
                  number_format = "%.2f",
                  cluster_rows = TRUE,
                  cluster_cols = TRUE
                ))
                dev.off()
              }
            }

            saved_plots$interactions <- interaction_file_base
            log_msg("[PLOT] RF feature interactions created")
          }
        },
        error = function(e) {
          log_warning(paste("Interaction plot failed:", e$message), "Plotting")
        }
      )

      # ===== PLOT 4: Partial Dependence =====
      tryCatch(
        {
          if (nrow(importance_data) > 0) {
            top_feature <- importance_data[which.max(importance_data$Importance), "Feature"]

            if (top_feature %in% colnames(train_data)) {
              feature_values <- train_data[[top_feature]]
              feature_range <- seq(min(feature_values, na.rm = TRUE),
                max(feature_values, na.rm = TRUE),
                length.out = 20
              )

              partial_pred <- data.frame()
              for (val in feature_range) {
                temp_data <- train_data
                temp_data[[top_feature]] <- val

                pred_probs <- predict(rf_model, temp_data, type = "prob")
                avg_prob <- colMeans(pred_probs, na.rm = TRUE)

                partial_pred <- rbind(partial_pred, data.frame(
                  Feature_Value = val,
                  Class = names(avg_prob),
                  Probability = as.numeric(avg_prob),
                  stringsAsFactors = FALSE
                ))
              }

              p_partial <- ggplot(partial_pred, aes(x = Feature_Value, y = Probability, color = Class)) +
                geom_line(linewidth = 1.2) +
                geom_point(size = 2) +
                scale_color_brewer(type = "qual", palette = "Set1") +
                labs(
                  title = paste("Partial dependence plot"),
                  subtitle = paste("Most important feature:", top_feature),
                  x = paste("Methylation level (%) -", top_feature),
                  y = "Predicted probability",
                  colour = "Class"
                ) +
                theme_methylsense() +
                theme(
                  plot.title = element_text(size = 14, face = "bold"),
                  legend.position = "bottom"
                )

              partial_file <- file.path(output_dir, "rf_partial_dependence")
              save_plot_universal(p_partial, partial_file, width = 10, height = 6)
              saved_plots$partial <- partial_file
              log_msg("[PLOT] RF partial dependence created")
            }
          }
        },
        error = function(e) {
          log_warning(paste("Partial dependence plot failed:", e$message), "Plotting")
        }
      )

      log_msg(paste("[PLOT] Created", length(saved_plots), "Random Forest visualisations"))
      return(saved_plots)
    },
    error = function(e) {
      log_warning(paste("Random Forest visualisation suite failed:", e$message), "Plotting")
      return(NULL)
    }
  )
}

plot_methylation_heatmap <- function(methylation_matrix, treatment_groups, dmrs,
                                     output_dir, region_label, n_markers, data_dir = NULL) {
  tryCatch(
    {
      # ===== GET GROUP ORDER AND COLORS =====
      group_names_ordered <- NULL
      group_colors <- NULL

      # Priority 1: Check global environment for treatment_processed
      if (exists("treatment_processed", envir = .GlobalEnv)) {
        tp <- get("treatment_processed", envir = .GlobalEnv)
        if (!is.null(tp) && !is.null(tp$group_names)) {
          group_names_ordered <- tp$group_names
          group_colors <- tp$group_colors
        }
      }

      # Priority 2: Check global environment for opt
      if (is.null(group_names_ordered) && exists("opt", envir = .GlobalEnv)) {
        opt_global <- get("opt", envir = .GlobalEnv)
        if (!is.null(opt_global$group_names)) {
          group_names_ordered <- trimws(strsplit(opt_global$group_names, ",")[[1]])
          if (!is.null(opt_global$group_colors)) {
            group_colors <- trimws(strsplit(opt_global$group_colors, ",")[[1]])
            names(group_colors) <- group_names_ordered
          }
        }
      }

      # Priority 3: Fallback to factor levels
      if (is.null(group_names_ordered)) {
        group_names_ordered <- levels(treatment_groups)
      }

      # Set default colors if needed
      if (is.null(group_colors)) {
        n_groups <- length(group_names_ordered)
        group_colors <- METHYLSENSE_COLORS$Extended[1:n_groups]
        for (i in seq_along(group_names_ordered)) {
          nm <- group_names_ordered[i]
          if (grepl("Control", nm, ignore.case = TRUE)) {
            group_colors[i] <- METHYLSENSE_COLORS$Control
          } else if (grepl("Infect|Asper", nm, ignore.case = TRUE)) {
            group_colors[i] <- METHYLSENSE_COLORS$Infected
          } else if (grepl("Suspect", nm, ignore.case = TRUE)) group_colors[i] <- METHYLSENSE_COLORS$Suspected
        }
        names(group_colors) <- group_names_ordered
      }

      log_msg(paste("[PLOT] Heatmap order:", paste(group_names_ordered, collapse = " -> ")))

      # CRITICAL: Ensure treatment_groups is correctly ordered
      treatment_groups <- factor(as.character(treatment_groups), levels = group_names_ordered)

      # DEBUG: Heatmap group matching diagnostics
      log_msg(paste("[HEATMAP DEBUG] treatment_groups levels:", paste(levels(treatment_groups), collapse = ", ")))
      log_msg(paste("[HEATMAP DEBUG] group_names_ordered:", paste(group_names_ordered, collapse = ", ")))
      log_msg(paste("[HEATMAP DEBUG] treatment_groups length:", length(treatment_groups)))
      log_msg(paste("[HEATMAP DEBUG] methylation_matrix rows:", nrow(methylation_matrix)))

      # Validate inputs
      if (is.null(methylation_matrix) || nrow(methylation_matrix) < 2) {
        log_warning("Insufficient samples for heatmap", "Plotting")
        return(NULL)
      }

      if (ncol(methylation_matrix) < 2) {
        log_warning("Insufficient markers for heatmap", "Plotting")
        return(NULL)
      }

      if (length(treatment_groups) != nrow(methylation_matrix)) {
        log_warning(paste(
          "Treatment length mismatch:", length(treatment_groups),
          "vs matrix rows:", nrow(methylation_matrix)
        ), "Plotting")
        return(NULL)
      }

      # Ensure rownames exist
      if (is.null(rownames(methylation_matrix))) {
        rownames(methylation_matrix) <- paste0("Sample_", 1:nrow(methylation_matrix))
      }

      # Prepare annotation for samples with ORDERED factor
      # CRITICAL: Ensure treatment_groups matches methylation_matrix dimensions
      if (length(treatment_groups) != nrow(methylation_matrix)) {
        log_warning(
          paste(
            "Treatment groups length mismatch:",
            length(treatment_groups), "vs", nrow(methylation_matrix), "samples"
          ),
          "Heatmap annotation"
        )
        # Truncate or pad as needed
        if (length(treatment_groups) > nrow(methylation_matrix)) {
          treatment_groups_matched <- treatment_groups[1:nrow(methylation_matrix)]
        } else {
          treatment_groups_matched <- rep(treatment_groups, length.out = nrow(methylation_matrix))
        }
      } else {
        treatment_groups_matched <- treatment_groups
      }

      # Create annotation with matched groups
      annotation_col <- data.frame(
        Group = factor(as.character(treatment_groups_matched), levels = group_names_ordered),
        row.names = rownames(methylation_matrix),
        stringsAsFactors = FALSE
      )

      # DEBUG: Verify annotation_col was created correctly
      log_msg(paste("[DEBUG] annotation_col created with", nrow(annotation_col), "rows"))
      log_msg(paste("[DEBUG] Group levels:", paste(levels(annotation_col$Group), collapse = ", ")))
      log_msg(paste("[DEBUG] First 3 groups:", paste(head(as.character(annotation_col$Group), 3), collapse = ", ")))

      # UPDATED: Get colors
      n_groups <- length(group_names_ordered)

      if (exists("treatment_processed") && !is.null(treatment_processed) &&
        !is.null(treatment_processed$group_colors)) {
        # Use custom colors
        group_colors <- treatment_processed$group_colors
        log_msg(paste("[PLOT] Heatmap using custom colors"))
      } else {
        # Default colors - Use MethylSense extended palette
        group_colors <- METHYLSENSE_COLORS$Extended[1:n_groups]
        for (i in seq_along(group_names_ordered)) {
          nm <- group_names_ordered[i]
          if (grepl("Control", nm, ignore.case = TRUE)) {
            group_colors[i] <- METHYLSENSE_COLORS$Control
          } else if (grepl("Infect|Asper", nm, ignore.case = TRUE)) {
            group_colors[i] <- METHYLSENSE_COLORS$Infected
          } else if (grepl("Suspect", nm, ignore.case = TRUE)) group_colors[i] <- METHYLSENSE_COLORS$Suspected
        }
        names(group_colors) <- group_names_ordered
      }

      annotation_colors <- list(Group = group_colors)

      # Prepare row annotations (DMR info) - CORRECTED TO MATCH BAR PLOT
      if (!is.null(dmrs) && nrow(dmrs) >= ncol(methylation_matrix)) {
        # Get the corrected direction from dmrs (which should have been fixed earlier)
        if ("direction" %in% colnames(dmrs)) {
          # Use the already-corrected direction column
          dmr_directions <- dmrs$direction[1:ncol(methylation_matrix)]

          # Simplify the labels for heatmap (remove the "_in_ClassName" part)
          simplified_directions <- ifelse(
            grepl("^Any_group", dmr_directions),
            "Any",
            ifelse(grepl("^Hypermethylated", dmr_directions), "Hyper", "Hypo")
          )

          annotation_row <- data.frame(
            Direction = simplified_directions,
            row.names = colnames(methylation_matrix)
          )

          log_msg(paste("[HEATMAP] Using corrected DMR directions from dmrs$direction"))
          log_msg(paste(
            "          Hyper:", sum(simplified_directions == "Hyper"),
            "| Hypo:", sum(simplified_directions == "Hypo"),
            "| Any:", sum(simplified_directions == "Any")
          ))
        } else {
          # Fallback: use raw meth.diff (but warn user)
          log_warning("dmrs$direction column not found - using raw meth.diff", "Heatmap")
          annotation_row <- data.frame(
            Direction = ifelse(dmrs$meth.diff[1:ncol(methylation_matrix)] > 0,
              "Hyper", "Hypo"
            ),
            row.names = colnames(methylation_matrix)
          )
        }

        annotation_colors$Direction <- c("Hyper" = METHYLSENSE_COLORS$Hyper, "Hypo" = METHYLSENSE_COLORS$Hypo)
      } else {
        annotation_row <- NULL
      }

      # Transpose matrix: samples as rows, DMRs as columns
      heatmap_matrix <- t(methylation_matrix)

      # Handle missing values
      if (any(is.na(heatmap_matrix))) {
        median_val <- median(heatmap_matrix, na.rm = TRUE)
        if (is.na(median_val)) median_val <- 50
        heatmap_matrix[is.na(heatmap_matrix)] <- median_val
      }

      # One legend, under the plot. Group names are the column strips,
      # and Hyper or Hypo is written on the row label.
      plot_file_base <- file.path(output_dir, paste0("methylation_heatmap_", n_markers, "markers"))
      z_mat <- heatmap_matrix
      for (i in seq_len(nrow(z_mat))) {
        row_sd <- stats::sd(z_mat[i, ], na.rm = TRUE)
        row_mean <- mean(z_mat[i, ], na.rm = TRUE)
        z_mat[i, ] <- if (is.na(row_sd) || row_sd == 0) 0 else (z_mat[i, ] - row_mean) / row_sd
      }
      if (nrow(z_mat) > 1L) {
        z_mat <- z_mat[hclust(dist(z_mat), method = "ward.D2")$order, , drop = FALSE]
      }
      sample_ids <- colnames(z_mat)
      group_of <- setNames(as.character(annotation_col[sample_ids, "Group"]), sample_ids)
      sample_order <- character()
      for (g in group_names_ordered) {
        ids <- sample_ids[group_of[sample_ids] == g]
        if (length(ids) > 1L) {
          ids <- ids[hclust(dist(t(z_mat[, ids, drop = FALSE])), method = "ward.D2")$order]
        }
        sample_order <- c(sample_order, ids)
      }
      dir_prefix <- if (!is.null(annotation_row)) {
        as.character(annotation_row[rownames(z_mat), "Direction"])
      } else {
        rep("", nrow(z_mat))
      }
      marker_label <- ifelse(
        !is.na(dir_prefix) & nzchar(dir_prefix),
        paste(dir_prefix, rownames(z_mat)),
        rownames(z_mat)
      )
      heat_long <- data.frame(
        Marker = factor(rep(marker_label, times = length(sample_order)), levels = rev(marker_label)),
        Sample = factor(rep(sample_order, each = nrow(z_mat)), levels = sample_order),
        Group = factor(group_of[rep(sample_order, each = nrow(z_mat))], levels = group_names_ordered),
        Z = as.vector(z_mat[, sample_order, drop = FALSE]),
        stringsAsFactors = FALSE
      )
      window_bit <- console_window_size(region_label)
      heat_title <- if (nzchar(window_bit)) {
        sprintf("Methylation, %s markers, %s", n_markers, window_bit)
      } else {
        sprintf("Methylation, %s markers", n_markers)
      }
      heat_plot <- ggplot2::ggplot(heat_long, ggplot2::aes(Sample, Marker, fill = Z)) +
        ggplot2::geom_tile() +
        ggplot2::facet_grid(~Group, scales = "free_x", space = "free_x") +
        ggplot2::scale_fill_gradient2(
          low = METHYLSENSE_COLORS$Hypo, mid = "white", high = METHYLSENSE_COLORS$Hyper, midpoint = 0,
          name = "Row z-score"
        ) +
        ggplot2::labs(title = heat_title, x = NULL, y = NULL) +
        ggplot2::theme_bw(base_size = 11) +
        ggplot2::theme(
          axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7),
          axis.text.y = ggplot2::element_text(size = 7),
          strip.text = ggplot2::element_text(size = 9, face = "bold"),
          legend.position = "bottom",
          panel.grid = ggplot2::element_blank(),
          panel.spacing = grid::unit(0.45, "lines"),
          plot.title = ggplot2::element_text(size = 12)
        )
      saved_files <- save_plot_universal(
        heat_plot, paste0(plot_file_base, ".png"),
        width = max(8, length(sample_order) * 0.28 + 2),
        height = max(6, nrow(z_mat) * 0.32 + 1.6)
      )

      tryCatch(
        {
          # Transpose back: samples as rows, DMRs as columns
          heatmap_export_data <- as.data.frame(t(heatmap_matrix))

          # Add sample metadata
          heatmap_export_data$Sample_ID <- rownames(heatmap_export_data)

          # DEBUG: Check dimensions and rownames
          log_msg(paste("[DEBUG] heatmap_export_data rows:", nrow(heatmap_export_data)))
          log_msg(paste("[DEBUG] annotation_col rows:", nrow(annotation_col)))
          log_msg(paste(
            "[DEBUG] heatmap_export_data first 3 rownames:",
            paste(head(rownames(heatmap_export_data), 3), collapse = ", ")
          ))
          log_msg(paste(
            "[DEBUG] annotation_col first 3 rownames:",
            paste(head(rownames(annotation_col), 3), collapse = ", ")
          ))
          log_msg(paste("[DEBUG] annotation_col$Group class:", class(annotation_col$Group)))
          log_msg(paste(
            "[DEBUG] annotation_col$Group first 3 values:",
            paste(head(annotation_col$Group, 3), collapse = ", ")
          ))

          # Find common rownames
          common_samples <- intersect(rownames(heatmap_export_data), rownames(annotation_col))
          log_msg(paste("[DEBUG] Common samples:", length(common_samples)))

          if (length(common_samples) > 0 && length(common_samples) == nrow(heatmap_export_data)) {
            # Convert factor to character FIRST, then subset
            group_vector <- as.character(annotation_col$Group)
            names(group_vector) <- rownames(annotation_col)

            # Now subset by rownames
            heatmap_export_data$Group <- group_vector[rownames(heatmap_export_data)]

            log_msg(paste(
              "[DEBUG] After assignment - first 3 groups:",
              paste(head(heatmap_export_data$Group, 3), collapse = ", ")
            ))
          } else if (nrow(heatmap_export_data) == nrow(annotation_col)) {
            # Fallback: match by position (assumes same order)
            log_msg("[DEBUG] Using position-based matching")
            heatmap_export_data$Group <- as.character(annotation_col$Group)
          } else {
            log_warning("Cannot assign groups - dimension mismatch", "Data export")
            heatmap_export_data$Group <- "Unknown"
          }

          # DEBUG: Check what we got
          log_msg(paste(
            "[DEBUG] Export - unique groups:",
            paste(unique(heatmap_export_data$Group), collapse = ", ")
          ))
          log_msg(paste("[DEBUG] Export - any NA?", any(is.na(heatmap_export_data$Group))))

          # Reorder columns: metadata first, then DMRs
          metadata_cols <- c("Sample_ID", "Group")
          dmr_cols <- setdiff(colnames(heatmap_export_data), metadata_cols)
          heatmap_export_data <- heatmap_export_data[, c(metadata_cols, dmr_cols)]

          # Save to CSV
          data_home <- if (is.null(data_dir) || !nzchar(data_dir)) dirname(plot_file_base) else data_dir
          dir.create(data_home, recursive = TRUE, showWarnings = FALSE)
          heatmap_data_file <- file.path(
            data_home,
            paste0(basename(tools::file_path_sans_ext(plot_file_base)), "_DATA.csv")
          )
          write.csv(heatmap_export_data, heatmap_data_file, row.names = FALSE)

          log_msg(paste("[DATA] Heatmap data exported:", basename(heatmap_data_file)))
          log_msg(paste(
            "       Dimensions:", nrow(heatmap_export_data), "samples x",
            length(dmr_cols), "DMRs"
          ))

          # Show group distribution
          group_counts <- table(heatmap_export_data$Group, useNA = "always")
          log_msg(paste("       Groups:", paste(names(group_counts), "=",
            group_counts,
            collapse = ", "
          )))

          saved_files$data <- heatmap_data_file
        },
        error = function(e) {
          log_warning(paste("Failed to export heatmap data:", e$message), "Data export")
        }
      )
      # ===== END HEATMAP DATA EXPORT =====

      log_msg(paste("[PLOT] Heatmap saved in", length(saved_files), "format(s)"))
      return(saved_files)
    },
    error = function(e) {
      log_error(paste("Heatmap failed:", e$message), "Plotting")
      log_error(paste("Error class:", class(e)), "Plotting")
      return(NULL)
    }
  )
}

# Make sure this function exists in your script:

regionStats <- function(methylRawList_obj, regions_gr, column = "perc.meth") {
  regions_df <- data.frame(
    chr = as.character(seqnames(regions_gr)),
    start = start(regions_gr),
    end = end(regions_gr),
    stringsAsFactors = FALSE
  )

  n_samples <- length(methylRawList_obj)
  n_regions <- nrow(regions_df)
  result_matrix <- matrix(NA, nrow = n_samples, ncol = n_regions)

  for (i in 1:n_samples) {
    sample_data <- methylRawList_obj[[i]]
    for (j in 1:n_regions) {
      region <- regions_df[j, ]
      region_cpgs <- sample_data[
        sample_data$chr == region$chr &
          sample_data$start >= region$start &
          sample_data$end <= region$end,
      ]

      if (nrow(region_cpgs) > 0) {
        if (column == "perc.meth") {
          total_cs <- sum(region_cpgs$numCs, na.rm = TRUE)
          total_coverage <- sum(region_cpgs$coverage, na.rm = TRUE)
          if (total_coverage > 0) {
            result_matrix[i, j] <- (total_cs / total_coverage) * 100
          }
        }
      }
    }
  }

  rownames(result_matrix) <- paste0("sample_", 1:n_samples)
  colnames(result_matrix) <- paste0("region_", 1:n_regions)
  return(result_matrix)
}

# Genomic windows are read from the BED file given with --window_file or --region_dir.

# Function to create detailed cache metadata
create_cache_metadata <- function(meth, gr, min_coverage, cache_key, rc_object = NULL) {
  metadata <- list(
    cache_key = cache_key,
    created_timestamp = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    methylsense_version = METHYLSENSE_VERSION,
    script_version = SCRIPT_VERSION,

    # Methylation data info
    n_samples = length(meth),
    treatment_groups = as.numeric(getTreatment(meth)),

    # Regions info
    n_regions = length(gr),
    unique_scaffolds = length(unique(as.character(seqnames(gr)))),
    total_bp_covered = sum(width(gr)),
    min_region_size = if (length(gr) > 0) min(width(gr)) else 0,
    max_region_size = if (length(gr) > 0) max(width(gr)) else 0,

    # Analysis parameters
    min_coverage = min_coverage,
    strand_aware = TRUE, # Fixed parameter in your script

    # System info
    r_version = R.version.string,
    methylkit_version = packageVersion("methylKit")
  )

  # Add post-processing info if rc_object is provided
  if (!is.null(rc_object)) {
    metadata$result_info <- list(
      n_result_samples = length(rc_object),
      total_regions_after_processing = sum(sapply(rc_object, nrow)),
      sample_region_counts = sapply(rc_object, nrow)
    )
  }

  return(metadata)
}

# Function to save regionCounts results with metadata
save_regioncounts_cache <- function(rc_object, meth, gr, min_coverage, cache_key, cache_dir) {
  log_analysis_step("Saving regionCounts to cache", cache_key)

  # Create cache files
  cache_file_rc <- file.path(cache_dir, paste0("regionCounts_", cache_key, ".rds"))
  cache_file_metadata <- file.path(cache_dir, paste0("regionCounts_", cache_key, "_metadata.json"))

  # Save the regionCounts object
  tryCatch(
    {
      saveRDS(rc_object, cache_file_rc)
      log_file_operation(
        "Saved regionCounts cache", cache_file_rc,
        paste(length(rc_object), "samples")
      )

      # Create and save metadata
      metadata <- create_cache_metadata(meth, gr, min_coverage, cache_key, rc_object)

      # Save metadata as JSON-like text file (since we don't have jsonlite)
      metadata_text <- capture.output({
        cat("{\n")
        for (i in seq_along(metadata)) {
          name <- names(metadata)[i]
          value <- metadata[[i]]

          if (is.list(value)) {
            cat(paste0('  "', name, '": {\n'))
            for (j in seq_along(value)) {
              subname <- names(value)[j]
              subvalue <- value[[j]]
              comma <- if (j < length(value)) "," else ""
              if (is.character(subvalue)) {
                cat(paste0('    "', subname, '": "', subvalue, '"', comma, "\n"))
              } else {
                cat(paste0('    "', subname, '": ', subvalue, comma, "\n"))
              }
            }
            comma <- if (i < length(metadata)) "," else ""
            cat(paste0("  }", comma, "\n"))
          } else {
            comma <- if (i < length(metadata)) "," else ""
            if (is.character(value)) {
              cat(paste0('  "', name, '": "', value, '"', comma, "\n"))
            } else if (is.numeric(value) && length(value) > 1) {
              cat(paste0('  "', name, '": [', paste(value, collapse = ", "), "]", comma, "\n"))
            } else {
              cat(paste0('  "', name, '": ', value, comma, "\n"))
            }
          }
        }
        cat("}\n")
      })

      writeLines(metadata_text, cache_file_metadata)
      log_file_operation("Saved cache metadata", cache_file_metadata)

      return(list(
        cache_file = cache_file_rc,
        metadata_file = cache_file_metadata,
        success = TRUE
      ))
    },
    error = function(e) {
      log_error(paste("Failed to save regionCounts cache:", e$message), "Cache saving")
      return(list(success = FALSE, error = e$message))
    }
  )
}

# Function to load regionCounts from cache with validation
load_regioncounts_cache <- function(cache_key, cache_dir, meth, gr, min_coverage) {
  log_analysis_step("Attempting to load regionCounts from cache", cache_key)

  cache_file_rc <- file.path(cache_dir, paste0("regionCounts_", cache_key, ".rds"))
  cache_file_metadata <- file.path(cache_dir, paste0("regionCounts_", cache_key, "_metadata.json"))

  # Check if cache files exist
  if (!file.exists(cache_file_rc)) {
    verbose_msg("Cache file not found")
    return(NULL)
  }

  if (!file.exists(cache_file_metadata)) {
    log_warning("Cache metadata not found - cache may be incomplete", "Cache validation")
    return(NULL)
  }

  # Validate cache against current parameters
  tryCatch(
    {
      # Read and parse metadata (simple parsing since we don't have jsonlite)
      metadata_lines <- readLines(cache_file_metadata)

      # Extract key validation parameters using simple regex
      cached_n_samples <- as.numeric(gsub(
        '.*"n_samples": ([0-9]+).*', "\\1",
        grep('"n_samples":', metadata_lines, value = TRUE)
      ))
      cached_n_regions <- as.numeric(gsub(
        '.*"n_regions": ([0-9]+).*', "\\1",
        grep('"n_regions":', metadata_lines, value = TRUE)
      ))
      cached_min_coverage <- as.numeric(gsub(
        '.*"min_coverage": ([0-9]+).*', "\\1",
        grep('"min_coverage":', metadata_lines, value = TRUE)
      ))

      # Validate parameters
      current_n_samples <- length(meth)
      current_n_regions <- length(gr)
      current_min_coverage <- min_coverage

      if (length(cached_n_samples) == 0 || cached_n_samples != current_n_samples) {
        log_warning("Cache invalid: sample count mismatch", "Cache validation")
        return(NULL)
      }

      if (length(cached_n_regions) == 0 || cached_n_regions != current_n_regions) {
        log_warning("Cache invalid: region count mismatch", "Cache validation")
        return(NULL)
      }

      if (length(cached_min_coverage) == 0 || cached_min_coverage != current_min_coverage) {
        log_warning("Cache invalid: coverage threshold mismatch", "Cache validation")
        return(NULL)
      }

      # Load the cached object
      log_analysis_step("Loading validated regionCounts cache")
      rc_cached <- readRDS(cache_file_rc)

      # Basic validation of loaded object
      if (!is.list(rc_cached) || length(rc_cached) != current_n_samples) {
        log_warning("Cache invalid: loaded object structure mismatch", "Cache validation")
        return(NULL)
      }

      log_analysis_step(
        "Successfully loaded regionCounts from cache",
        paste(length(rc_cached), "samples")
      )

      return(rc_cached)
    },
    error = function(e) {
      log_warning(paste("Failed to load/validate cache:", e$message), "Cache loading")
      return(NULL)
    }
  )
}

# Function to clean old cache files (optional maintenance)
clean_old_regioncounts_cache <- function(cache_dir, max_age_days = 30) {
  log_analysis_step(
    "Cleaning old regionCounts cache files",
    paste("older than", max_age_days, "days")
  )

  if (!dir.exists(cache_dir)) {
    return()
  }

  cache_files <- list.files(cache_dir, pattern = "^regionCounts_.*\\.rds$", full.names = TRUE)

  if (length(cache_files) == 0) {
    verbose_msg("No cache files found to clean")
    return()
  }

  current_time <- Sys.time()
  cleaned_count <- 0

  for (cache_file in cache_files) {
    file_age <- as.numeric(current_time - file.info(cache_file)$mtime, units = "days")

    if (file_age > max_age_days) {
      # Also remove corresponding metadata file
      metadata_file <- gsub("\\.rds$", "_metadata.json", cache_file)

      unlink(cache_file)
      if (file.exists(metadata_file)) unlink(metadata_file)

      cleaned_count <- cleaned_count + 1
      verbose_msg(paste("Removed old cache file:", basename(cache_file)))
    }
  }

  if (cleaned_count > 0) {
    log_analysis_step("Cache cleanup complete", paste("removed", cleaned_count, "old files"))
  } else {
    verbose_msg("No old cache files to remove")
  }
}

# Keep one chromosome of CpG rows. The median coverage was already taken on
# the whole genome, so this subset does not change the normalised counts.
subset_meth_to_chr <- function(meth, chr) {
  chr <- as.character(chr)
  pieces <- vector("list", length(meth))
  for (i in seq_along(meth)) {
    obj <- meth[[i]]
    df <- as(obj, "data.frame")
    keep <- as.character(df$chr) == chr
    df <- df[keep, , drop = FALSE]
    rownames(df) <- NULL
    pieces[[i]] <- methods::new(
      "methylRaw",
      df,
      sample.id = obj@sample.id,
      assembly = obj@assembly,
      context = obj@context,
      resolution = obj@resolution
    )
  }
  if (!is.null(names(meth))) names(pieces) <- names(meth)
  methods::new("methylRawList", pieces, treatment = as.numeric(meth@treatment))
}

# Stack per-chromosome window counts back into one methylRawList.
# Row order follows the original window file, which is the order a single
# regionCounts() call uses, so the later q-values match that call.
combine_region_counts <- function(per_chr, gr) {
  n_samples <- length(per_chr[[1]])
  gr_key <- paste(as.character(seqnames(gr)), start(gr), end(gr), sep = "|")
  combined <- vector("list", n_samples)
  for (i in seq_len(n_samples)) {
    parts <- lapply(per_chr, function(rc) {
      df <- as(rc[[i]], "data.frame")
      if (nrow(df) < 1L) return(df)
      df$chr <- as.character(df$chr)
      df$strand <- as.character(df$strand)
      df
    })
    df <- do.call(rbind, parts)
    rownames(df) <- NULL
    if (nrow(df) > 0L) {
      row_key <- paste(df$chr, df$start, df$end, sep = "|")
      idx <- match(row_key, gr_key)
      if (!anyNA(idx)) df <- df[order(idx), , drop = FALSE]
    }
    template <- per_chr[[1]][[i]]
    combined[[i]] <- methods::new(
      "methylRaw",
      df,
      sample.id = template@sample.id,
      assembly = template@assembly,
      context = template@context,
      resolution = template@resolution
    )
  }
  if (!is.null(names(per_chr[[1]]))) names(combined) <- names(per_chr[[1]])
  methods::new("methylRawList", combined, treatment = as.numeric(per_chr[[1]]@treatment))
}

# Exact methylKit median scaling, one sample at a time, so the unnormalised
# copy is never held beside the normalised one.
normalize_coverage_inplace <- function(meth) {
  # Match methylKit::normalizeCoverage(method = "median"):
  # scale each sample so its coverage median equals max(sample medians).
  n <- length(meth)
  meds <- vapply(seq_len(n), function(i) {
    cov <- as.numeric(getData(meth[[i]])$coverage)
    if (length(cov) < 1L) return(NA_real_)
    as.numeric(stats::median(cov, na.rm = TRUE))
  }, numeric(1))
  target <- max(meds, na.rm = TRUE)
  if (!is.finite(target) || target <= 0) {
    log_msg("[WARN] Could not compute a global coverage target. Leaving counts unchanged.")
    return(meth)
  }
  for (i in seq_len(n)) {
    if (!is.finite(meds[[i]]) || meds[[i]] <= 0) next
    scale <- target / meds[[i]]
    if (!is.finite(scale) || abs(scale - 1) < 1e-12) next
    df <- getData(meth[[i]])
    all_cov <- as.numeric(df$coverage)
    fCs <- as.numeric(df$numCs) / all_cov
    fTs <- as.numeric(df$numTs) / all_cov
    fCs[!is.finite(fCs)] <- 0
    fTs[!is.finite(fTs)] <- 0
    df$coverage <- as.integer(round(all_cov * scale))
    df$numCs <- as.integer(round(as.numeric(df$coverage) * fCs))
    df$numTs <- as.integer(round(as.numeric(df$coverage) * fTs))
    meth[[i]] <- methods::new(
      "methylRaw",
      df,
      sample.id = meth[[i]]@sample.id,
      assembly = meth[[i]]@assembly,
      context = meth[[i]]@context,
      resolution = meth[[i]]@resolution
    )
  }
  meth
}

# Keep or drop chromosomes in place, one sample at a time.
filter_meth_chromosomes_inplace <- function(meth, keep_chroms = NULL, drop_chroms = NULL) {
  keep_chroms <- if (is.null(keep_chroms)) NULL else as.character(keep_chroms)
  drop_chroms <- if (is.null(drop_chroms)) character(0) else as.character(drop_chroms)
  for (i in seq_along(meth)) {
    df <- getData(meth[[i]])
    chr <- as.character(df$chr)
    keep <- rep(TRUE, nrow(df))
    if (!is.null(keep_chroms)) keep <- keep & (chr %in% keep_chroms)
    if (length(drop_chroms) > 0L) keep <- keep & !(chr %in% drop_chroms)
    if (!all(keep)) {
      df <- df[keep, , drop = FALSE]
      rownames(df) <- NULL
      meth[[i]] <- methods::new(
        "methylRaw",
        df,
        sample.id = meth[[i]]@sample.id,
        assembly = meth[[i]]@assembly,
        context = meth[[i]]@context,
        resolution = meth[[i]]@resolution
      )
    }
  }
  meth
}

# Apply the same median scale and chromosome filter used for an in-memory object.
scale_and_filter_sample_df <- function(sample_obj, scale_factor = 1, keep_chroms = NULL, drop_chroms = NULL) {
  df <- getData(sample_obj)
  if (!is.null(keep_chroms) || (length(drop_chroms) > 0L)) {
    chr <- as.character(df$chr)
    keep <- rep(TRUE, nrow(df))
    if (!is.null(keep_chroms)) keep <- keep & (chr %in% as.character(keep_chroms))
    if (length(drop_chroms) > 0L) keep <- keep & !(chr %in% as.character(drop_chroms))
    df <- df[keep, , drop = FALSE]
    rownames(df) <- NULL
  }
  if (is.finite(scale_factor) && abs(scale_factor - 1) >= 1e-12 && nrow(df) > 0L) {
    all_cov <- as.numeric(df$coverage)
    fCs <- as.numeric(df$numCs) / all_cov
    fTs <- as.numeric(df$numTs) / all_cov
    fCs[!is.finite(fCs)] <- 0
    fTs[!is.finite(fTs)] <- 0
    df$coverage <- as.integer(round(all_cov * scale_factor))
    df$numCs <- as.integer(round(as.numeric(df$coverage) * fCs))
    df$numTs <- as.integer(round(as.numeric(df$coverage) * fTs))
  }
  methods::new(
    "methylRaw",
    df,
    sample.id = sample_obj@sample.id,
    assembly = sample_obj@assembly,
    context = sample_obj@context,
    resolution = sample_obj@resolution
  )
}

# Count windows one chromosome at a time. The united object and the
# differential test still see every window, so the q-values stay global.
regionCounts_low_memory <- function(meth, gr, min_coverage, cache_dir) {
  chrs <- unique(as.character(seqnames(gr)))
  log_msg(paste(
    "[LOWMEM] Counting", length(gr), "windows across", length(chrs),
    "chromosomes, one chromosome at a time"
  ))
  per_chr <- vector("list", length(chrs))
  names(per_chr) <- chrs
  for (i in seq_along(chrs)) {
    chr <- chrs[[i]]
    gr_chr <- gr[as.character(seqnames(gr)) == chr]
    boot_msg(
      format(Sys.time(), "%H:%M:%S"),
      "  Low memory: chromosome ", i, " of ", length(chrs),
      " (", chr, ", ", length(gr_chr), " windows)"
    )
    log_msg(paste(
      "[LOWMEM] Chromosome", i, "of", length(chrs), ":", chr,
      "with", length(gr_chr), "windows"
    ))
    meth_chr <- subset_meth_to_chr(meth, chr)
    n_cpg <- sum(vapply(meth_chr, nrow, 0L))
    if (n_cpg < 1L) {
      log_msg(paste("[LOWMEM]", chr, "has windows but no CpGs. Those windows are left out."))
      per_chr[[i]] <- meth_chr
    } else {
      per_chr[[i]] <- regionCounts_with_cache(
        meth = meth_chr,
        gr = gr_chr,
        min_coverage = min_coverage,
        cache_dir = cache_dir
      )
    }
    rm(meth_chr, gr_chr)
    invisible(gc(verbose = FALSE))
  }
  combine_region_counts(per_chr, gr)
}

# Keep the split manifest aligned with meth after a sample filter.
subset_methylsense_split_keep <- function(manifest, scale_factors, keep) {
  if (is.null(manifest)) {
    return(list(manifest = NULL, scale_factors = scale_factors))
  }
  n <- length(manifest$sample_id)
  if (is.logical(keep)) {
    if (length(keep) != n) {
      stop(
        "subset_methylsense_split_keep: logical keep has length ", length(keep),
        " but the manifest has ", n, " samples"
      )
    }
  } else {
    keep <- as.integer(keep)
    if (length(keep) < 1L || any(is.na(keep)) || any(keep < 1L) || any(keep > n)) {
      stop("subset_methylsense_split_keep: sample index is outside 1..", n)
    }
  }
  manifest$sample_id <- manifest$sample_id[keep]
  manifest$rel_path <- manifest$rel_path[keep]
  manifest$treatment <- manifest$treatment[keep]
  manifest$n_cpg <- manifest$n_cpg[keep]
  manifest$coverage_median <- manifest$coverage_median[keep]
  if (!is.null(scale_factors)) {
    if (length(scale_factors) != n) {
      stop(
        "subset_methylsense_split_keep: scale factors have length ",
        length(scale_factors), " but the manifest has ", n, " samples"
      )
    }
    scale_factors <- scale_factors[keep]
  }
  list(manifest = manifest, scale_factors = scale_factors)
}

# Stream a split dataset: one sample .qs2 at a time into window counts.
regionCounts_from_split <- function(manifest, scale_factors, gr, min_coverage,
                                    keep_chroms = NULL, drop_chroms = NULL,
                                    treatment = NULL) {
  n <- length(manifest$sample_id)
  log_msg(paste(
    "[LOWMEM] Streaming regionCounts for", n, "samples across",
    length(gr), "windows"
  ))
  if (is.null(treatment)) treatment <- as.numeric(manifest$treatment)
  if (is.null(scale_factors) || length(scale_factors) != n) {
    scale_factors <- rep(1, n)
  }
  pieces <- vector("list", n)
  for (i in seq_len(n)) {
    if (i %% 10L == 0L || i == n) {
      log_msg(paste("  [LOWMEM] Counting sample", i, "/", n, ":", manifest$sample_id[[i]]))
    }
    sample_obj <- read_methylsense_sample(manifest, i)
    sample_obj <- scale_and_filter_sample_df(
      sample_obj,
      scale_factor = scale_factors[[i]],
      keep_chroms = keep_chroms,
      drop_chroms = drop_chroms
    )
    one <- methods::new("methylRawList", list(sample_obj), treatment = as.numeric(treatment[[i]]))
    rc_one <- methylKit::regionCounts(one, gr, cov.bases = min_coverage, strand.aware = TRUE)
    pieces[[i]] <- rc_one[[1]]
    rm(sample_obj, one, rc_one)
    if (i %% 5L == 0L) invisible(gc(verbose = FALSE))
  }
  out <- methods::new("methylRawList", pieces, treatment = as.numeric(treatment))
  names(out) <- as.character(manifest$sample_id)
  out
}

# Main function: Enhanced regionCounts with caching
regionCounts_with_cache <- function(meth, gr, min_coverage, cache_dir) {
  log_analysis_step("Starting regionCounts with caching system")

  # Create cache directory if it doesn't exist
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)

  # Generate cache key
  cache_key <- generate_regioncounts_cache_key(meth, gr, min_coverage)

  # Try to load from cache first
  rc_cached <- load_regioncounts_cache(cache_key, cache_dir, meth, gr, min_coverage)

  if (!is.null(rc_cached)) {
    log_analysis_step("Using cached regionCounts", "cache hit - saved 6-7 minutes!")
    boot_msg(format(Sys.time(), "%H:%M:%S"), "  Using saved CpG counts for this window set.")
    return(rc_cached)
  }

  # Cache miss - compute regionCounts
  log_analysis_step(
    "Cache miss - computing regionCounts",
    "this will take 6-7 minutes but will be cached for future runs"
  )
  boot_msg(
    format(Sys.time(), "%H:%M:%S"),
    "  Counting CpGs in ", length(gr), " windows across ", length(meth),
    " samples. No saved counts for this window set."
  )

  rc_start <- Sys.time()

  # Perform the actual regionCounts computation
  rc <- regionCounts(object = meth, regions = gr, cov.bases = min_coverage, strand.aware = TRUE)

  rc_end <- Sys.time()
  rc_time <- round(as.numeric(rc_end - rc_start, units = "mins"), 1)

  log_analysis_step(
    "regionCounts computation complete",
    paste(length(rc), "samples processed in", rc_time, "minutes")
  )
  boot_msg(
    format(Sys.time(), "%H:%M:%S"),
    "  CpG counts finished in ", rc_time, " min."
  )

  # Save to cache for future use
  cache_result <- save_regioncounts_cache(rc, meth, gr, min_coverage, cache_key, cache_dir)

  if (cache_result$success) {
    log_analysis_step("regionCounts cached successfully", "future runs will be much faster")
  } else {
    log_warning("Failed to cache regionCounts - future runs will recompute", "Cache saving")
  }

  return(rc)
}

# ---------------------------
# Validation and setup
# ---------------------------
# ---------------------------
# Enhanced option validation with new train/test file checks
# ---------------------------

# Validate train/test file if provided
predefined_assignments <- NULL
if (!is.null(opt$train_test_file)) {
  log_msg("[TARGET] Predefined train/test split mode enabled")
  predefined_assignments <- load_train_test_assignments(opt$train_test_file)

  # Override test_ratio is ignored when predefined file is used
  if (opt$test_ratio != 0.3) { # 0.3 is the default (70:30 split)
    log_msg("[WARN] --test_ratio is ignored when --train_test_file is specified")
  }

  log_msg("[OK] Train/test assignments loaded successfully")
} else {
  log_msg(paste("[RANDOM] Random train/test split mode: test_ratio =", opt$test_ratio))
}

# ============================================================================
# BED WINDOWS
# ============================================================================
# MethylSense analyses genomic regions from a BED file. This requires:
#   --window_file <path/to/regions.bed>  OR
#   --region_dir <path/to/bed_directory>
#
# Tools for generating input files:
#   • GenomeToWindows: Generate windowed genomic regions from reference genomes
#     https://github.com/markusdrag/GenomeToWindows
#
#   • NanoporeToBED-Pipeline: Convert Nanopore modBAM files to BED format
#     https://github.com/markusdrag/NanoporeToBED-Pipeline
# ============================================================================

# Windows come from the BED file supplied for this run.
if (bed_label != "bed") {
  stop(
    "\n",
    "═══════════════════════════════════════════════════════════════════════════\n",
    "  ERROR: A BED file is required\n",
    "═══════════════════════════════════════════════════════════════════════════\n",
    "\n",
    "  MethylSense reads the genomic windows from a BED file.\n",
    "\n",
    "  Required input (choose one):\n",
    "    --window_file <path/to/regions.bed>\n",
    "        Single BED file with genomic regions to analyse\n",
    "\n",
    "    --region_dir <path/to/bed_directory>\n",
    "        Directory containing multiple BED files (one per region set)\n",
    "\n",
    "  Tools for generating BED files:\n",
    "    • GenomeToWindows - Generate windowed genomic regions\n",
    "      https://github.com/markusdrag/GenomeToWindows\n",
    "\n",
    "    • NanoporeToBED-Pipeline - Convert Nanopore modBAM to BED\n",
    "      https://github.com/markusdrag/NanoporeToBED-Pipeline\n",
    "═══════════════════════════════════════════════════════════════════════════\n"
  )
}

# Confirm the BED-window label used in the output folder name
bed_label <- "bed"

# Validate test_ratio
if (opt$test_ratio <= 0 || opt$test_ratio >= 1) {
  stop("[ERROR] --test_ratio must be between 0 and 1 (exclusive)")
}

if (opt$min_accuracy < 0 || opt$min_accuracy > 1) {
  stop("[ERROR] --min_accuracy must be between 0 and 1")
}

train_ratio <- 1 - opt$test_ratio

# NOW continue with directory setup...

# REMOVE ALL OTHER DIRECTORY CREATION CODE AND USE ONLY THIS:

# Clean the base directory path - remove any trailing subdirectories
if (is.null(opt$output_dir)) {
  stop("[ERROR] --output_dir is required")
}
base_dir <- dirname(opt$output_dir)
if (basename(base_dir) == ".") {
  base_dir <- opt$output_dir
}

## REPLACE the entire directory creation section (around line 600-700) with this:

# Extract species name from output_dir FIRST
species_name <- basename(opt$output_dir) # Get "Chicken_" from the path
species_name <- gsub("_$", "", species_name) # Remove trailing underscore if present

# Clean the base directory path
base_dir <- dirname(opt$output_dir) # Get the parent directory
if (basename(base_dir) == ".") {
  base_dir <- opt$output_dir
}

# Build the output-folder suffix from the run settings
param_pattern <- paste0(
  "_", bed_label, # bed windows
  "_q", gsub("\\.", "", sprintf("%.3f", opt$qval)),
  "_cov", opt$min_coverage,
  "_test", gsub("\\.", "", sprintf("%.2f", opt$test_ratio)),
  if (!opt$disable_meth_filter) {
    paste0(
      "_hyper", gsub("\\.", "", sprintf("%.1f", opt$hyper_threshold)),
      "_hypo", gsub("\\.", "", sprintf("%.1f", abs(opt$hypo_threshold)))
    )
  } else {
    "_nomethfilt"
  },
  if (!identical(opt$overdispersion, "none")) paste0("_od", opt$overdispersion) else "",
  if (isTRUE(opt$no_leakage)) "_noleakcheck" else "",
  if (isTRUE(opt$low_memory)) "_lowmem" else ""
)

# Add the CpG filter used for these BED windows
if (bed_label == "bed") {
  # Add the CpG filter to the output folder name
  param_pattern <- paste0(param_pattern, "_cpg", opt$min_cpg)
}

# Get only top-level directories from the clean base path
all_dirs <- list.dirs(base_dir, full.names = TRUE, recursive = FALSE)
  # ... (rest of original logic matches replacement target)
  log_msg("No matching directories found, creating new one")

  # List what directories ARE available for debugging
  log_msg("Available directories:")
  for (dir in all_dirs) {
    log_msg(paste("  ", basename(dir)))
  }

  # Create new directory with species-specific naming
  timestamp <- format(Sys.time(), "%Y%m%d_%H%M")
  new_dir_name <- paste0(species_name, param_pattern, "_", timestamp)
  unique_output_dir <- file.path(base_dir, new_dir_name)

  dir.create(unique_output_dir, showWarnings = FALSE, recursive = TRUE)
  log_msg(paste("Created new directory:", basename(unique_output_dir)))

# Set the final output directory
opt$output_dir <- unique_output_dir
# ONLY initialize these ONCE
if (!exists("logging_initialized") || !logging_initialized) {
  initialize_logging(unique_output_dir)
  output_dirs <- create_output_structure(unique_output_dir)

  # Save analysis settings for reproducibility
  settings_file <- file.path(output_dirs$report, "analysis_settings.txt")

  # Get original command line arguments
  args <- commandArgs(trailingOnly = TRUE)

  # Reconstruct the Rscript command
  script_name <- sub("--file=", "", grep("--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
  if (length(script_name) == 0) script_name <- "MethylSense_analysis.R"

  rscript_command <- paste0(
    "Rscript ", basename(script_name), " \\\n"
  )

  # Add all arguments
  if (length(args) > 0) {
    arg_lines <- character()
    i <- 1
    while (i <= length(args)) {
      if (startsWith(args[i], "--")) {
        if (i < length(args) && !startsWith(args[i + 1], "--")) {
          # Flag with value
          arg_lines <- c(arg_lines, paste0("  ", args[i], " ", shQuote(args[i + 1], type = "sh")))
          i <- i + 2
        } else {
          # Flag without value (boolean)
          arg_lines <- c(arg_lines, paste0("  ", args[i]))
          i <- i + 1
        }
      } else {
        i <- i + 1
      }
    }
    rscript_command <- paste0(rscript_command, paste(arg_lines, collapse = " \\\n"))
  }

  writeLines(c(
    paste(rep("=", 80), collapse = ""),
    "METHYLSENSE ANALYSIS SETTINGS",
    paste(rep("=", 80), collapse = ""),
    paste("Date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
    paste("MethylSense:", METHYLSENSE_VERSION),
    paste("Script Version:", SCRIPT_VERSION),
    paste("Output Directory:", unique_output_dir),
    "",
    "WINDOWS:",
    "  Windows: BED file",
    paste("  Region directory:", opt$region_dir),
    "",
    "DATA FILTERING:",
    paste("  Q-value threshold:", opt$qval),
    paste("  Overdispersion:", opt$overdispersion),
    paste("  Min coverage:", opt$min_coverage),
    paste("  Min CpG per sample:", opt$min_cpg),
    paste("  Min samples per region:", opt$min_samples_per_region),
    paste("  Methylation difference filter:", ifelse(opt$disable_meth_filter, "DISABLED", "ENABLED")),
    if (!opt$disable_meth_filter) {
      c(
        paste("    Hypermethylation threshold:", opt$hyper_threshold, "%"),
        paste("    Hypomethylation threshold:", opt$hypo_threshold, "%")
      )
    } else {
      NULL
    },
    "",
    "TREATMENT GROUPS:",
    if (!is.null(opt$group_names)) paste("  Group names:", opt$group_names) else "  Group names: (auto-detected)",
    if (!is.null(opt$group_colors)) paste("  Group colors:", opt$group_colors) else NULL,
    if (!is.null(opt$positive_class)) paste("  Positive class:", opt$positive_class) else NULL,
    if (!is.null(opt$reference_class)) paste("  Reference class:", opt$reference_class) else NULL,
    if (!is.null(opt$treatment_mapping)) paste("  Treatment mapping:", opt$treatment_mapping) else NULL,
    paste("  Min group size:", opt$min_group_size),
    "",
    "MACHINE LEARNING:",
    paste("  Models:", opt$models),
    paste("  Marker range:", opt$marker_range),
    paste("  Test ratio:", opt$test_ratio),
    paste("  Min accuracy threshold:", opt$min_accuracy),
    paste("  Cross-validation repeats:", opt$cv_repeats),
    paste("  Nested CV:", opt$nested_cv),
    paste("  Training-set marker check:", isTRUE(opt$no_leakage)),
    if (!is.null(opt$train_test_file)) paste("  Predefined split file:", opt$train_test_file) else NULL,
    "",
    "COMPUTATIONAL SETTINGS:",
    paste("  Cores:", opt$cores),
    paste("  Low memory:", isTRUE(opt$low_memory)),
    paste("  Reproducible mode:", opt$reproducible),
    paste("  Force ML rerun:", opt$force_ml),
    "",
    "OUTPUT OPTIONS:",
    paste("  Create plots:", opt$create_plots),
    if (opt$create_plots) paste("  Plot format:", opt$plot_format) else NULL,
    if (opt$create_plots) paste("  Plot DPI:", opt$plot_dpi) else NULL,
    if (opt$create_plots) paste("  Plot top N DMRs:", opt$plot_top_n) else NULL,
    paste("  Perform clustering:", opt$perform_clustering),
    if (opt$perform_clustering && !is.null(opt$n_clusters)) paste("  Number of clusters:", opt$n_clusters) else NULL,
    "",
    paste(rep("=", 80), collapse = ""),
    "COMMAND TO REPRODUCE THIS ANALYSIS:",
    paste(rep("=", 80), collapse = ""),
    "",
    rscript_command,
    "",
    paste(rep("=", 80), collapse = ""),
    "END OF SETTINGS",
    paste(rep("=", 80), collapse = "")
  ), settings_file)

  log_file_operation("Saved analysis settings", settings_file)

  logging_initialized <- TRUE
}

# Run configuration

if (bed_label == "bed") {
  log_msg(paste("[DIR] BED files from:", opt$region_dir))
} else {
  stop("[ERROR] A BED file is required. Provide genomic windows with --window_file or --region_dir.")
}

log_msg(paste(
  "[RUN]", length(strsplit(opt$models, ",")[[1]]), "models | markers", opt$marker_range,
  "| q <", opt$qval, "| coverage >=", opt$min_coverage,
  "|", opt$cores, "cores"
))
log_msg(paste("[CONFIG] Cores:", opt$cores, "| Reproducible:", opt$reproducible, "| Models:", opt$models, "| Markers:", opt$marker_range))
log_msg(paste("[DATA] Parameters: Q-val <", opt$qval, "| Overdispersion:", opt$overdispersion, "| Min coverage >=", opt$min_coverage, "| Min CpG >=", opt$min_cpg))

if (!opt$disable_meth_filter) {
  log_msg(paste("[DNA] Methylation filter: Hyper >=", opt$hyper_threshold, "% | Hypo <=", opt$hypo_threshold, "%"))
} else {
  log_msg("[DNA] Methylation filter: DISABLED (q-value only)")
}

log_msg(paste("[TARGET] Train/Test split:", paste0(round(train_ratio * 100), "%/", round(opt$test_ratio * 100), "%")))

if (!is.null(opt$group_names)) {
  log_msg(paste("[GROUPS] Treatment groups:", paste(trimws(strsplit(opt$group_names, ",")[[1]]), collapse = " -> ")))

  if (!is.null(opt$group_colors)) {
    colors <- trimws(strsplit(opt$group_colors, ",")[[1]])
    names <- trimws(strsplit(opt$group_names, ",")[[1]])
    log_msg("[COLORS] Group colors:")
    for (i in seq_along(names)) {
      log_msg(sprintf("         %s = %s", names[i], colors[i]))
    }
  }
}

if (!is.null(opt$positive_class)) {
  log_msg(paste("[TARGET] Positive class for ROC:", opt$positive_class))
}

log_msg(paste("[PLOT] Plotting:", ifelse(opt$create_plots, paste("Enabled (top", opt$plot_top_n, "DMRs + CV analysis)"), "Disabled")))
if (opt$create_plots) {
  log_msg(paste("[PLOT] Format:", opt$plot_format, "| DPI:", opt$plot_dpi))
}
log_msg(paste("[TARGET] Accuracy threshold:", opt$min_accuracy, "(models below this won't be saved)"))
if (opt$min_accuracy > 0) {
  log_msg("[TARGET] Those models are also left out of analysis_summary.csv. Use --min_accuracy 0 when every model should stay in the comparison.")
}

if (opt$cv_repeats > 0) {
  log_msg(paste("[CV] Cross-validation:", opt$cv_repeats, "repeats", ifelse(opt$nested_cv, "(nested CV enabled)", "")))
}

if (opt$debug) log_msg("[DEBUG] DEBUG MODE ENABLED")
if (opt$verbose && !isTRUE(opt$quiet)) log_msg("[VERBOSE] VERBOSE MODE ENABLED")

if (opt$reproducible) {
  log_msg("[LOCKED] STRICT REPRODUCIBILITY: Fixed seeds, single-core, deterministic CV")
} else {
  log_msg("[FAST] PERFORMANCE MODE: Parallel processing enabled, results may vary slightly")
}

if (!isTRUE(opt$quiet) && !isTRUE(opt$verbose)) {
  groups <- if (!is.null(opt$group_names)) opt$group_names else "from the sample file"
  case_name <- if (!is.null(opt$positive_class)) opt$positive_class else "not set"
  ref_name <- if (!is.null(opt$reference_class)) opt$reference_class else "not set"
  meth_line <- if (isTRUE(opt$omnibus) && !isTRUE(opt$disable_meth_filter)) {
    sprintf("spread >= %s", opt$hyper_threshold)
  } else if (isTRUE(opt$disable_meth_filter)) {
    "methylation-difference filter off"
  } else {
    sprintf("meth.diff >= %s or <= %s", opt$hyper_threshold, opt$hypo_threshold)
  }
  leak <- if (isTRUE(opt$no_leakage)) "on" else "off"
  nested <- if (isTRUE(opt$nested_cv)) paste(opt$nested_cv_repeats, "repeats") else "off"
  contrast_lines <- if (isTRUE(opt$omnibus)) {
    c(
      console_box_line("DMR test   any group difference"),
      console_box_line(sprintf("Classifier %s", case_name))
    )
  } else {
    console_box_line(sprintf("Case       %s minus %s", case_name, ref_name))
  }
  console_banner_lines <<- c(
    "",
    ". * . * . * . * . * . * . * . * . * . * . * . * . * . * . * . * . * . * . * .",
    sprintf("      *  *  *   MethylSense %s   *  *  *", METHYLSENSE_VERSION),
    ". * . * . * . * . * . * . * . * . * . * . * . * . * . * . * . * . * . * . * .",
    console_rule("="),
    console_box_line("Settings"),
    console_box_line(sprintf("Groups     %s", groups)),
    contrast_lines,
    console_box_line(sprintf("Markers    %s", opt$marker_range)),
    console_box_line(sprintf("Models     %s", opt$models)),
    console_box_line(sprintf("Q-value    < %s | %s", opt$qval, meth_line)),
    console_box_line(sprintf(
      "Coverage   >= %s bases in a window | CpGs >= %s",
      opt$min_coverage, opt$min_cpg
    )),
    console_box_line(sprintf(
      "Split      %d/%d train/test | CV %s | nested %s | leakage %s",
      round((1 - opt$test_ratio) * 100), round(opt$test_ratio * 100),
      opt$cv_repeats, nested, leak
    )),
    console_box_line(sprintf(
      "Save at    accuracy >= %s | %s cores",
      opt$min_accuracy, opt$cores
    )),
    console_rule("="),
    ""
  )
  console_banner_n <<- length(console_banner_lines)
  console_region_lines <<- console_banner_n
  console_notices_above <<- length(console_notices)
  cat(paste0(console_banner_lines, collapse = "\n"), "\n", sep = "")
  console_live <<- TRUE
}

console_mute_start()
console_run_start <<- Sys.time()
console_status_set("loading methylation data")

# ---------------------------
# Load methylation data (combined .qs2 or per-sample split folder)
# ---------------------------
MS_SPLIT_MODE <- is_methylsense_split_manifest(opt$qs_file)
MS_SPLIT_MANIFEST <- NULL
MS_SCALE_FACTORS <- NULL
MS_KEEP_CHROMS <- NULL
MS_DROP_CHROMS <- NULL

log_msg(paste(
  "[SYSTEM] Loading methylation from:",
  if (MS_SPLIT_MODE) opt$qs_file else basename(opt$qs_file),
  if (MS_SPLIT_MODE) "(per-sample split)" else "(combined object)"
))
verbose_msg("Reading methylation object...")

start_load <- Sys.time()

if (MS_SPLIT_MODE) {
  MS_SPLIT_MANIFEST <- read_methylsense_manifest(opt$qs_file)
  n_split <- length(MS_SPLIT_MANIFEST$sample_id)
  log_msg(paste("[LOWMEM] Split dataset with", n_split, "per-sample .qs2 files"))
  boot_msg(
    format(Sys.time(), "%H:%M:%S"),
    "  Streaming ", n_split, " samples from the split folder. Peak RAM stays near one sample."
  )
  # Build a shell methylRawList (zero CpG rows) that carries sample IDs and treatment.
  shell_pieces <- vector("list", n_split)
  for (i in seq_len(n_split)) {
    sample_obj <- read_methylsense_sample(MS_SPLIT_MANIFEST, i)
    empty <- getData(sample_obj)[0, , drop = FALSE]
    shell_pieces[[i]] <- methods::new(
      "methylRaw",
      empty,
      sample.id = sample_obj@sample.id,
      assembly = sample_obj@assembly,
      context = sample_obj@context,
      resolution = sample_obj@resolution
    )
    rm(sample_obj, empty)
    if (i %% 20L == 0L) invisible(gc(verbose = FALSE))
  }
  meth <- methods::new(
    "methylRawList",
    shell_pieces,
    treatment = as.numeric(MS_SPLIT_MANIFEST$treatment)
  )
  names(meth) <- as.character(MS_SPLIT_MANIFEST$sample_id)
  # Scale factors from the manifest (same formula as methylKit median normalize).
  meds <- as.numeric(MS_SPLIT_MANIFEST$coverage_median)
  target_med <- max(meds, na.rm = TRUE)
  MS_SCALE_FACTORS <- ifelse(
    is.finite(meds) & meds > 0 & is.finite(target_med) & target_med > 0,
    target_med / meds,
    1
  )
  rm(shell_pieces)
  invisible(gc(verbose = FALSE))
  log_msg("[LOWMEM] Sample shells ready. Raw CpGs stay on disk until counted.")
} else {
  .ms_qs_bytes <- tryCatch(file.info(opt$qs_file)$size, error = function(e) NA_real_)
  .ms_qs_label <- if (is.finite(.ms_qs_bytes)) {
    if (.ms_qs_bytes >= 1e9) sprintf("%.1f GB", .ms_qs_bytes / 1e9)
    else if (.ms_qs_bytes >= 1e6) sprintf("%.1f MB", .ms_qs_bytes / 1e6)
    else sprintf("%.0f KB", .ms_qs_bytes / 1e3)
  } else {
    "size unknown"
  }
  boot_msg(
    format(Sys.time(), "%H:%M:%S"),
    "  Loading methylation object ", basename(opt$qs_file),
    " (", .ms_qs_label, "). Large files can take several minutes..."
  )
  meth <- read_methylsense_qs(opt$qs_file)
  boot_msg(
    format(Sys.time(), "%H:%M:%S"),
    "  Object loaded in ",
    round(as.numeric(difftime(Sys.time(), start_load, units = "mins")), 1),
    " min. Normalising coverage in place (median)..."
  )
  console_status_set("normalising coverage")
  verbose_msg("[NORMALIZING] Normalising coverage using median method (in place)...")
  meth <- normalize_coverage_inplace(meth)
  if (isTRUE(opt$low_memory)) {
    log_msg("[LOWMEM] Coverage normalised in place (no second full copy)")
  }
  verbose_msg("[TARGET] Methylation data normalised!")
  rm(.ms_qs_bytes, .ms_qs_label)
}

end_load <- Sys.time()
boot_msg(
  format(Sys.time(), "%H:%M:%S"),
  "  Methylation data ready in ",
  round(as.numeric(difftime(end_load, start_load, units = "mins")), 1),
  " min total."
)

# ---------------------------
# Load sample metadata for covariate adjustment (optional)
# ---------------------------
sample_metadata <- NULL
if (!is.null(opt$sample_sheet) && nchar(opt$sample_sheet) > 0) {
  log_msg(paste("[DATA] Loading sample metadata from:", basename(opt$sample_sheet)))
  if (grepl("\\.xlsx$", opt$sample_sheet, ignore.case = TRUE)) {
    sample_metadata <- readxl::read_excel(opt$sample_sheet)
  } else {
    sample_metadata <- read.csv(opt$sample_sheet, stringsAsFactors = FALSE)
  }
  sample_metadata <- as.data.frame(sample_metadata)
  log_msg(paste("[OK] Loaded metadata for", nrow(sample_metadata), "samples with", ncol(sample_metadata), "columns"))
  log_msg(paste("[DATA] Available columns:", paste(colnames(sample_metadata), collapse = ", ")))
} else if (!is.null(opt$covariate_cols) && nchar(opt$covariate_cols) > 0) {
  log_msg("[WARN] --covariate_cols specified but --sample_sheet not provided")
  log_msg("[WARN] Covariates will be ignored. Provide --sample_sheet to enable covariate adjustment.")
}

# =========================================================================
# INTELLIGENT SPECIES DETECTION FROM QS FILE
# =========================================================================
log_msg("[DATA] Detecting species from methylation data...")

# Extract species name from QS filename
qs_basename <- basename(opt$qs_file)
species_from_filename <- gsub("_n\\d+.*", "", gsub("^\\d{8}_", "", qs_basename))
log_msg(paste("[DATA] Species from filename:", species_from_filename))

# Get actual chromosomes/scaffolds present in the methylation data
boot_msg(
  format(Sys.time(), "%H:%M:%S"),
  "  Reading chromosome names from ", length(meth), " samples..."
)
if (MS_SPLIT_MODE) {
  meth_scaffolds <- character(0)
  for (i in seq_along(MS_SPLIT_MANIFEST$sample_id)) {
    sample_obj <- read_methylsense_sample(MS_SPLIT_MANIFEST, i)
    meth_scaffolds <- union(meth_scaffolds, unique(as.character(getData(sample_obj)$chr)))
    rm(sample_obj)
    if (i %% 10L == 0L) invisible(gc(verbose = FALSE))
  }
} else {
  meth_scaffolds <- unique(unlist(lapply(meth, function(x) {
    if (is(x, "methylRaw")) {
      return(unique(as.character(x$chr)))
    } else {
      return(character(0))
    }
  })))
}
boot_msg(
  format(Sys.time(), "%H:%M:%S"),
  "  Found ", length(meth_scaffolds), " chromosomes."
)

log_msg(paste("[DATA] Found", length(meth_scaffolds), "unique chromosomes/scaffolds in methylation data"))
log_msg(paste("[DATA] Example chromosomes:", paste(head(meth_scaffolds, 10), collapse = ", ")))

# Detect chromosome naming pattern
if (any(grepl("^chr", meth_scaffolds, ignore.case = TRUE))) {
  chr_pattern <- "chr_prefix"
} else if (any(grepl("^[0-9]+$", meth_scaffolds))) {
  chr_pattern <- "numeric"
} else if (any(grepl("^NC_", meth_scaffolds))) {
  chr_pattern <- "ncbi"
} else {
  chr_pattern <- "custom"
}

log_msg(paste("[DATA] Detected chromosome pattern:", chr_pattern))

# Store for later use
DETECTED_SPECIES <- species_from_filename
DETECTED_CHROMOSOMES <- meth_scaffolds
CHROMOSOME_PATTERN <- chr_pattern

log_msg(paste("[DATA] Loaded", length(meth), "samples in", round(as.numeric(end_load - start_load, units = "secs")), "seconds"))

if (length(meth) > 0) {
  first_obj <- meth[[1]]
  verbose_msg(paste("Object class:", paste(class(first_obj), collapse = ", ")))
  verbose_msg(paste("First sample columns:", paste(colnames(first_obj), collapse = ", ")))
  verbose_msg(paste("First sample rows:", nrow(first_obj)))
}

# Filter samples with enough CpGs
sample_sizes <- if (MS_SPLIT_MODE) {
  as.integer(MS_SPLIT_MANIFEST$n_cpg)
} else {
  sapply(meth, nrow)
}
verbose_msg(paste("Sample sizes range:", min(sample_sizes), "to", max(sample_sizes), "CpGs"))

valid_samples <- which(sample_sizes >= opt$min_cpg)

if (length(valid_samples) < length(meth)) {
  excluded_count <- length(meth) - length(valid_samples)
  excluded_samples <- names(meth)[sample_sizes < opt$min_cpg]
  log_msg(paste("[QC] Filtering:", excluded_count, "samples with <", format(opt$min_cpg, big.mark = ","), "CpGs"))
  if (length(excluded_samples) <= 10) {
    log_msg(paste("[QC] Excluded samples:", paste(excluded_samples, collapse = ", ")))
  } else {
    log_msg(paste("[QC] Excluded samples (first 10):", paste(head(excluded_samples, 10), collapse = ", "), "..."))
  }

  if (length(valid_samples) == 0) {
    stop(paste("[ERROR] No samples passed min_cpg filter (", opt$min_cpg, "). Lower --min_cpg or check your data."))
  }

  filtered_data <- meth[valid_samples]
  filtered_treatment <- getTreatment(meth)[valid_samples]

  verbose_msg("Recreating methylRawList with filtered samples...")
  meth_new <- new("methylRawList", filtered_data)
  meth_new@treatment <- as.integer(filtered_treatment)
  meth <- meth_new
  if (MS_SPLIT_MODE) {
    kept_split <- subset_methylsense_split_keep(
      MS_SPLIT_MANIFEST, MS_SCALE_FACTORS, valid_samples
    )
    MS_SPLIT_MANIFEST <- kept_split$manifest
    MS_SCALE_FACTORS <- kept_split$scale_factors
  }
  rm(filtered_data, meth_new)
  invisible(gc(verbose = FALSE))
}
log_msg(paste("[OK] Using", length(meth), "samples for analysis (min CpG threshold:", format(opt$min_cpg, big.mark = ","), ")"))

# Chromosome filters (combined into one in-place pass for combined objects)
do_std <- isTRUE(opt$filter_standard_chroms)
do_sex <- isTRUE(opt$exclude_sex_chroms)
standard_chroms <- c(
  as.character(1:99),
  "Z", "W", "z", "w",
  "X", "Y", "x", "y"
)
sex_chroms <- c("X", "Y", "Z", "W", "x", "y", "z", "w")

if (do_std) {
  log_msg("[DNA] Filtering to standard chromosomes (numeric + sex chromosomes)")
  MS_KEEP_CHROMS <- standard_chroms
}
if (do_sex) {
  log_msg("[SAFETY] Excluding sex chromosomes (X, Y, Z, W) from analysis")
  MS_DROP_CHROMS <- sex_chroms
  if (!is.null(MS_KEEP_CHROMS)) {
    MS_KEEP_CHROMS <- setdiff(MS_KEEP_CHROMS, sex_chroms)
  }
}

if (!MS_SPLIT_MODE && (do_std || do_sex)) {
  meth <- filter_meth_chromosomes_inplace(
    meth,
    keep_chroms = MS_KEEP_CHROMS,
    drop_chroms = MS_DROP_CHROMS
  )
  invisible(gc(verbose = FALSE))
  if (do_std) log_msg("[OK] Retained standard chromosomes only (numeric 1-99 + sex chromosomes)")
  if (do_sex) log_msg("[OK] Sex chromosomes excluded from marker discovery")
} else if (MS_SPLIT_MODE && (do_std || do_sex)) {
  if (do_std) log_msg("[OK] Standard chromosome filter will be applied while streaming each sample")
  if (do_sex) log_msg("[OK] Sex chromosome exclusion will be applied while streaming each sample")
}

# =========================================================================
# TREATMENT GROUP VALIDATION AND FILTERING
# =========================================================================

# Extract treatment info BEFORE processing treatment groups
treatment_info <- getTreatment(meth)

# Enhanced treatment group processing with custom names/mapping
treatment_processed <- process_treatment_groups(
  treatment_info = treatment_info,
  group_names = group_names_list,
  treatment_mapping = opt$treatment_mapping
)

# Update treatment_info to use the processed labels
treatment_info <- treatment_processed$labels
group_names_final <- treatment_processed$group_names

# If treatment mapping collapsed groups, update the methylKit object's
# treatment vector so downstream methylKit operations see the correct groups
if (length(unique(getTreatment(meth))) != length(levels(treatment_info))) {
  log_msg("[COLLAPSE] Updating methylKit treatment vector to reflect collapsed groups")
  new_treatment_codes <- as.integer(treatment_info) - 1L  # 0-indexed like methylKit expects
  meth_new <- new("methylRawList", meth[1:length(meth)])
  meth_new@treatment <- new_treatment_codes
  meth <- meth_new
  log_msg(paste("[COLLAPSE] New treatment codes:", paste(unique(sort(new_treatment_codes)), collapse = ", ")))
  log_msg(paste("[COLLAPSE] Samples per collapsed group:"))
  collapsed_table <- table(treatment_info)
  for (i in seq_along(collapsed_table)) {
    log_msg(paste("   ", names(collapsed_table)[i], ":", collapsed_table[i], "samples"))
  }
}

# Show initial group distribution
treatment_table <- table(treatment_info)
log_msg("[DATA] Initial treatment groups:")
for (i in 1:length(treatment_table)) {
  log_msg(paste("   ", names(treatment_table)[i], ":", treatment_table[i], "samples"))
}

# Determine effective minimum based on flags
if (is.null(opt$min_group_size)) {
  opt$min_group_size <- 4
}

if (opt$allow_small_groups) {
  effective_min <- 2 # Absolute minimum for any ML
  log_msg(paste("[WARN] --allow_small_groups enabled: Using absolute minimum of", effective_min, "samples per group"))
  log_msg("[WARN] This may result in poor train/test splits and overfitting!")
} else {
  effective_min <- opt$min_group_size
  log_msg(paste("[INFO] Minimum group size:", effective_min, "samples (--min_group_size)"))
}

# Filter out groups with fewer than effective minimum
small_groups <- names(treatment_table[treatment_table < effective_min])

if (length(small_groups) > 0) {
  reference_group <- opt$reference_class
  if (opt$positive_class %in% small_groups) {
    stop(paste(
      "[ERROR] --positive_class", opt$positive_class,
      "has fewer than", effective_min, "samples, so it would be removed.",
      "The case group cannot be guessed from the groups that remain.",
      "Add samples, or lower --min_group_size if that group should stay."
    ))
  }
  if (!is.na(reference_group) && reference_group %in% small_groups) {
    stop(paste(
      "[ERROR] The reference group", reference_group,
      "has fewer than", effective_min, "samples, so it would be removed.",
      "The signed difference is", opt$positive_class, "minus", reference_group,
      "and that contrast would silently change.",
      "Add samples, or lower --min_group_size if that group should stay."
    ))
  }
  if (opt$allow_small_groups) {
    log_msg(paste(
      "[WARN] Removing", length(small_groups), "group(s) with <", effective_min,
      "samples:", paste(small_groups, collapse = ", ")
    ))
    log_msg("[WARN] Even with --allow_small_groups, groups need at least 2 samples")
  } else {
    log_msg(paste(
      "[FILTER] Removing", length(small_groups), "group(s) with <", effective_min,
      "samples:", paste(small_groups, collapse = ", ")
    ))
    log_msg(paste("[INFO] Reason: Minimum", effective_min, "samples needed for meaningful train/test split"))
    log_msg(paste("[TIP] Use --min_group_size 3 or --allow_small_groups to include smaller groups (risky)"))
  }

  # Create mask for samples to keep
  samples_to_keep <- !treatment_info %in% small_groups

  # Filter methylation data
  meth_filtered <- meth[samples_to_keep]
  treatment_info <- treatment_info[samples_to_keep]
  treatment_info <- droplevels(treatment_info)

  # Update group names
  group_names_final <- levels(treatment_info)

  # Recreate methylRawList (keep 0-indexed treatment codes as methylKit expects)
  meth_new <- new("methylRawList", meth_filtered)
  meth_new@treatment <- as.integer(treatment_info) - 1L
  meth <- meth_new
  if (exists("MS_SPLIT_MODE") && isTRUE(MS_SPLIT_MODE)) {
    kept_split <- subset_methylsense_split_keep(
      MS_SPLIT_MANIFEST, MS_SCALE_FACTORS, samples_to_keep
    )
    MS_SPLIT_MANIFEST <- kept_split$manifest
    MS_SCALE_FACTORS <- kept_split$scale_factors
  }

  # Update treatment_processed to match filtered data
  treatment_processed$labels <- treatment_info
  treatment_processed$group_names <- group_names_final

  # CRITICAL: Update opt$group_names so plot functions that read from opt
  # (e.g., heatmap annotation, bar plots) use only the filtered groups
  opt$group_names <- paste(group_names_final, collapse = ",")
  log_msg(paste("[FILTER] Updated --group_names to:", opt$group_names))

  # Update group colors to match filtered groups only
  if (!is.null(treatment_processed$group_colors)) {
    # Keep only colors for groups that survived filtering
    surviving_colors <- treatment_processed$group_colors[names(treatment_processed$group_colors) %in% group_names_final]
    if (length(surviving_colors) == length(group_names_final)) {
      treatment_processed$group_colors <- surviving_colors
    } else {
      # Regenerate colors for filtered groups
      n_filtered <- length(group_names_final)
      new_colors <- RColorBrewer::brewer.pal(max(3, n_filtered), "Set2")[1:n_filtered]
      names(new_colors) <- group_names_final
      treatment_processed$group_colors <- new_colors
    }
    log_msg(paste("[FILTER] Updated group colors:", paste(names(treatment_processed$group_colors), "=", treatment_processed$group_colors, collapse = ", ")))
  } else {
    # No custom colors were set — generate fresh palette for filtered groups
    n_filtered <- length(group_names_final)
    new_colors <- RColorBrewer::brewer.pal(max(3, n_filtered), "Set2")[1:n_filtered]
    names(new_colors) <- group_names_final
    treatment_processed$group_colors <- new_colors
    log_msg(paste("[FILTER] Generated group colors:", paste(names(new_colors), "=", new_colors, collapse = ", ")))
  }

  # Also update global group_colors_list if it exists
  if (exists("group_colors_list", envir = .GlobalEnv)) {
    assign("group_colors_list", treatment_processed$group_colors, envir = .GlobalEnv)
  }

  log_msg(paste("[OK] Filtered to", length(meth), "samples in", length(group_names_final), "groups"))

  # Show updated distribution
  treatment_table <- table(treatment_info)
  log_msg("[DATA] Updated treatment groups:")
  for (i in 1:length(treatment_table)) {
    log_msg(paste("   ", names(treatment_table)[i], ":", treatment_table[i], "samples"))
  }
} else {
  log_msg(paste("[OK] All groups have >=", effective_min, "samples"))
}

# Recalculate treatment_table
treatment_table <- table(treatment_info)

# The case group has to be one of the groups that remain. Never substitute another.
if (!opt$positive_class %in% levels(treatment_info)) {
  stop(paste(
    "[ERROR] --positive_class", opt$positive_class,
    "is not among the groups that remain.",
    "Available groups:", paste(levels(treatment_info), collapse = ", ")
  ))
}

if (!opt$reference_class %in% levels(treatment_info)) {
  stop(paste(
    "[ERROR] --reference_class", opt$reference_class,
    "is not among the groups that remain.",
    "Available groups:", paste(levels(treatment_info), collapse = ", ")
  ))
}

# Final validation
min_group_size <- min(treatment_table)

if (min_group_size < effective_min) {
  stop(paste(
    "[ERROR] After filtering, minimum group size is", min_group_size,
    "but effective minimum requires", effective_min,
    "\n[INFO] Either reduce --min_group_size or provide more balanced data"
  ))
}

log_msg(paste("[OK] Final dataset:", length(meth), "samples across", length(levels(treatment_info)), "groups"))
log_msg(paste("[OK] Minimum group size:", min_group_size, "samples"))

# Check if we have enough samples for the specified test ratio
min_test_samples <- ceiling(min_group_size * opt$test_ratio)
min_train_samples <- min_group_size - min_test_samples

if (min_train_samples < 2 || min_test_samples < 1) {
  # Calculate maximum safe test ratio
  max_safe_ratio <- (min_group_size - 2) / min_group_size
  stop(paste(
    "[ERROR] Test ratio", opt$test_ratio, "leaves insufficient samples for training/testing.",
    "\n   With minimum group size", min_group_size, ":",
    "\n   - Training samples per group:", min_train_samples,
    "\n   - Test samples per group:", min_test_samples,
    "\n[INFO] Solution: Use --test_ratio <=", round(max_safe_ratio, 2),
    "\n[INFO] Or use --min_group_size to increase minimum required samples"
  ))
}

log_msg(paste("[OK] Train/test validation passed"))
log_msg(paste(
  "   Expected split per group: ~", min_train_samples, "train /",
  min_test_samples, "test"
))

# Species name from the qs2 filename
species_string <- tolower(gsub(".*\\d{8}_(.*?)_n\\d+.*\\.qs2?$", "\\1", basename(opt$qs_file)))
log_msg(paste("[DATA] Species detected:", species_string))

# Initialize results summary data frame
results_summary <- data.frame(
  region = character(0),
  model = character(0),
  markers = integer(0),
  accuracy = numeric(0),
  auc = numeric(0),
  pr_auc = numeric(0),
  mean_sensitivity = numeric(0),
  mean_specificity = numeric(0),
  mean_f1 = numeric(0),
  train_time_sec = numeric(0),
  test_ratio = numeric(0),
  train_samples = integer(0),
  test_samples = integer(0),
  stringsAsFactors = FALSE
)

# Also initialize the total start time for timing
total_start_time <- Sys.time()

# Find the BED files for this run
if (bed_label == "bed") {
  region_files <- NULL

  if (!is.null(opt$window_file)) {
    # Single file mode
    if (!file.exists(opt$window_file)) {
      stop(paste("[ERROR] Window file does not exist:", opt$window_file))
    }
    region_files <- opt$window_file
    log_msg(paste("[DIR] Using single window file:", basename(opt$window_file)))
  } else if (!is.null(opt$region_dir)) {
    # Directory mode with intelligent filtering
    if (!dir.exists(opt$region_dir)) {
      stop(paste("[ERROR] Region directory does not exist:", opt$region_dir))
    }

    all_bed_files <- list.files(opt$region_dir, pattern = "\\.bed$", full.names = TRUE)

    if (length(all_bed_files) == 0) {
      stop(paste("[ERROR] No .bed files found in:", opt$region_dir))
    }

    log_msg(paste("[FOLDER] Found", length(all_bed_files), "total BED files in directory"))

    # ===== INTELLIGENT SPECIES-BASED FILTERING =====
    if (exists("DETECTED_SPECIES") && !is.null(DETECTED_SPECIES)) {
      # Filter BED files by species name
      species_pattern <- gsub("_", "[_-]?", DETECTED_SPECIES) # Handle _ or - variations
      matching_files <- grep(species_pattern, basename(all_bed_files),
        ignore.case = TRUE, value = FALSE
      )

      if (length(matching_files) > 0) {
        region_files <- all_bed_files[matching_files]
        log_msg(paste(
          "[SMART FILTER] Matched", length(region_files),
          "BED files for species:", DETECTED_SPECIES
        ))
        log_msg(paste(
          "[FAST] Skipping", length(all_bed_files) - length(region_files),
          "BED files from other species"
        ))
      } else {
        log_msg(paste(
          "[RUN] Species name", DETECTED_SPECIES,
          "is not in the BED file names. Using every BED file in the folder."
        ))
        region_files <- all_bed_files
      }
    } else {
      log_msg("[RUN] Species name was not detected. Using every BED file in the folder.")
      region_files <- all_bed_files
    }

    log_msg(paste("[FOLDER] Processing", length(region_files), "species-matched BED file(s)"))
    for (rf in region_files) {
      verbose_msg(paste("  - ", basename(rf)))
    }
  } else {
    # Auto-detect (existing code)
    possible_dirs <- c(
      "BED_files",
      "regions",
      "windows",
      paste0(dirname(opt$qs_file), "/BED_files"),
      paste0(dirname(opt$qs_file), "/regions"),
      paste0(dirname(opt$qs_file), "/windows")
    )

    found_dir <- NULL
    for (dir_path in possible_dirs) {
      if (dir.exists(dir_path) && length(list.files(dir_path, pattern = "\\.bed$")) > 0) {
        found_dir <- dir_path
        break
      }
    }

    if (is.null(found_dir)) {
      stop(paste(
        "[ERROR] A BED file is required. Use --region_dir or --window_file, or place BED files in a standard location.",
        "\n   Searched:", paste(possible_dirs, collapse = ", ")
      ))
    } else {
      opt$region_dir <- found_dir
      all_bed_files <- list.files(opt$region_dir, pattern = "\\.bed$", full.names = TRUE)

      # Apply species filtering even for auto-detected directories
      if (exists("DETECTED_SPECIES") && !is.null(DETECTED_SPECIES)) {
        species_pattern <- gsub("_", "[_-]?", DETECTED_SPECIES)
        matching_files <- grep(species_pattern, basename(all_bed_files),
          ignore.case = TRUE, value = FALSE
        )

        if (length(matching_files) > 0) {
          region_files <- all_bed_files[matching_files]
          log_msg(paste(
            "[AUTO-DETECT] Found", length(region_files),
            "matching BED files in:", found_dir
          ))
        } else {
          region_files <- all_bed_files
          log_msg(paste("[AUTO-DETECT] Using all BED files from:", found_dir))
        }
      } else {
        region_files <- all_bed_files
      }
    }
  }

  # Validate that we have files to process
  if (is.null(region_files) || length(region_files) == 0) {
    stop("[ERROR] No BED files found to process after species filtering")
  }

  # ===== LOAD AND VALIDATE BED FILES =====
  # CORRECTED TO MATCH v44 EXACTLY
  region_data <- list()

  for (i in seq_along(region_files)) {
    region_file <- region_files[i]
    reg_label <- tools::file_path_sans_ext(basename(region_file))

    log_msg(paste("[LOADING]", basename(region_file), "..."))

    # Read BED file
    bed_data <- fread(region_file, header = FALSE)
    colnames(bed_data)[1:3] <- c("chr", "start", "end")

    # Apply species-agnostic filtering if requested
    if (!is.null(opt$filter_standard_chroms) && opt$filter_standard_chroms) {
      # Universal filter: 1-99 + single-letter sex chromosomes
      valid_chroms <- c(
        as.character(1:99), # Covers all vertebrates
        "Z", "W", "z", "w", # Birds
        "X", "Y", "x", "y" # Mammals
      )
      bed_filtered <- bed_data[bed_data$chr %in% valid_chroms, ]
      log_msg(paste("[PACKAGE] Chromosome filtering:", nrow(bed_data), "->", nrow(bed_filtered), "regions"))
    } else {
      # No filtering - use all chromosomes from BED file
      bed_filtered <- bed_data
      log_msg(paste("[PACKAGE] Using all chromosomes:", nrow(bed_data), "regions"))
    }

    # Exclude sex chromosomes if requested (safety feature)
    if (!is.null(opt$exclude_sex_chroms) && opt$exclude_sex_chroms) {
      sex_chroms <- c("X", "Y", "Z", "W", "x", "y", "z", "w")
      bed_before <- bed_filtered
      bed_filtered <- bed_filtered[!(bed_filtered$chr %in% sex_chroms), ]
      log_msg(paste("[SAFETY] Sex chromosome exclusion:", nrow(bed_before), "->", nrow(bed_filtered), "regions"))
    }

    if (nrow(bed_filtered) == 0) {
      log_msg(paste("[WARN] No valid chromosomes found in", basename(region_file), "- skipping"))
      next
    }

    # Create GRanges and store
    gr <- toGRanges(bed_filtered[, 1:3], format = "BED")
    region_data[[reg_label]] <- list(
      gr = gr,
      label = reg_label,
      file_path = region_file
    )

    log_msg(paste("[OK] Loaded:", reg_label, "-", length(gr), "regions"))
  }

  if (length(region_data) == 0) {
    stop("[ERROR] No valid BED files loaded after species and chromosome filtering")
  }

  log_msg(paste("[SUCCESS] Loaded", length(region_data), "region sets for analysis"))
} else {
  stop(
    "[ERROR] A BED file is required.\n",
    "       Provide genomic windows with --window_file or --region_dir."
  )
}

# ---------------------------
# Enhanced Model Selection System
# ---------------------------

# REQUIRED PACKAGES for all models:
# Standard: randomForest, glmnet, class (knn), MASS (lda), e1071 (svm), nnet
# Additional: xgboost, naivebayes, extraTrees
# Install missing packages with: install.packages(c("xgboost", "naivebayes", "extraTrees"))

# Updated model specs (9 models instead of 10):
model_specs <- list(
  rf = "rf",
  glmnet = "glmnet",
  knn = "knn",
  lda = "lda",
  svm = "svmRadial",
  xgboost = "xgbTree",
  nb = "nb",
  ranger = "ranger", # REPLACEMENT: Fast Random Forest
  logreg = "glm",
  nnet = "nnet"
)

# Model metadata for categorization and descriptions
model_info <- list(
  rf = list(
    method = "rf",
    name = "Random Forest",
    description = "Ensemble method using decision trees",
    speed = "medium",
    interpretability = "medium",
    categories = c("ensemble", "nonlinear", "robust")
  ),
  glmnet = list(
    method = "glmnet",
    name = "Elastic Net",
    description = "Regularized linear regression (Lasso/Ridge)",
    speed = "fast",
    interpretability = "high",
    categories = c("linear", "regularized", "fast", "interpretable")
  ),
  knn = list(
    method = "knn",
    name = "k-Nearest Neighbors",
    description = "Instance-based learning algorithm",
    speed = "fast",
    interpretability = "low",
    categories = c("fast", "nonlinear", "instance_based", "simple")
  ),
  lda = list(
    method = "lda",
    name = "Linear Discriminant Analysis",
    description = "Linear classification method",
    speed = "fast",
    interpretability = "high",
    categories = c("fast", "linear", "classical", "interpretable")
  ),
  svm = list(
    method = "svmRadial",
    name = "Support Vector Machine",
    description = "SVM with radial basis function kernel",
    speed = "slow",
    interpretability = "low",
    categories = c("nonlinear", "kernel_based", "robust")
  ),
  xgboost = list(
    method = "xgbTree",
    name = "XGBoost",
    description = "Gradient boosting trees",
    speed = "slow",
    interpretability = "medium",
    categories = c("ensemble", "boosting", "nonlinear", "high_performance")
  ),
  nb = list(
    method = "nb",
    name = "Naive Bayes",
    description = "Probabilistic classifier, good for genomic data",
    speed = "fast",
    interpretability = "high",
    categories = c("fast", "probabilistic", "simple", "genomic_friendly")
  ),
  extratrees = list(
    method = "extraTrees",
    name = "Extra Trees",
    description = "Extremely randomized trees, often better than RF",
    speed = "medium",
    interpretability = "medium",
    categories = c("ensemble", "nonlinear", "fast_ensemble")
  ),
  logreg = list(
    method = "glm",
    name = "Logistic Regression",
    description = "Linear logistic regression - interpretable baseline",
    speed = "fast",
    interpretability = "high",
    categories = c("linear", "fast", "classical", "interpretable", "baseline")
  ),
  nnet = list(
    method = "nnet",
    name = "Neural Network",
    description = "Feedforward neural network for complex patterns",
    speed = "medium",
    interpretability = "low",
    categories = c("nonlinear", "neural", "complex_patterns")
  )
)

# Updated model categories:
model_categories <- list(
  # Speed-based categories
  fast = c("knn", "lda", "glmnet", "nb", "logreg"),
  medium = c("rf", "ranger", "nnet"), # CHANGED: ranger instead of extratrees
  slow = c("svm", "xgboost"),

  # Algorithm type categories
  linear = c("glmnet", "lda", "logreg"),
  nonlinear = c("rf", "svm", "knn", "xgboost", "ranger", "nnet"), # CHANGED

  # Ensemble methods
  ensemble = c("rf", "xgboost", "ranger"), # CHANGED: ranger instead of extratrees
  boosting = c("xgboost"),

  # Performance categories
  high_performance = c("xgboost", "rf", "ranger"), # CHANGED: ranger instead of extratrees
  baseline = c("logreg", "nb"),
  robust = c("rf", "svm", "ranger"), # CHANGED

  # Domain-specific categories
  biomarker = c("xgboost", "rf", "glmnet", "ranger", "svm"), # CHANGED: ranger instead of extratrees

  # Special groupings
  tree_based = c("rf", "xgboost", "ranger"), # CHANGED: ranger instead of extratrees
  fast_ensemble = c("ranger"), # CHANGED: ranger instead of extratrees
  all_except_xgb = c("rf", "glmnet", "knn", "lda", "svm", "nb", "ranger", "logreg", "nnet")
)

# Enhanced model selection parser
parse_model_selection <- function(models_string, available_models = model_specs, categories = model_categories) {
  # Clean up the input
  models_string <- tolower(trimws(models_string))

  # Parse comma-separated list
  requested_items <- strsplit(models_string, ",")[[1]]
  requested_items <- trimws(requested_items) # Remove whitespace

  selected_models <- character(0)
  processed_items <- character(0)
  invalid_items <- character(0)

  for (item in requested_items) {
    if (item == "all") {
      # Add all available models
      selected_models <- c(selected_models, names(available_models))
      processed_items <- c(processed_items, paste0(item, " (", length(names(available_models)), " models)"))
    } else if (item %in% names(categories)) {
      # Add models from category
      category_models <- categories[[item]]
      selected_models <- c(selected_models, category_models)
      processed_items <- c(processed_items, paste0(item, " (", paste(category_models, collapse = ","), ")"))
    } else if (item %in% names(available_models)) {
      # Add individual model
      selected_models <- c(selected_models, item)
      processed_items <- c(processed_items, item)
    } else {
      # Invalid item
      invalid_items <- c(invalid_items, item)
    }
  }

  # Remove duplicates while preserving order
  selected_models <- unique(selected_models)

  # Report results
  if (length(invalid_items) > 0) {
    log_msg(paste("[WARN] Invalid items ignored:", paste(invalid_items, collapse = ", ")))
    log_msg("[INFO] Use --list-models to see available options")
  }

  if (length(selected_models) == 0) {
    stop(paste(
      "[ERROR] No valid models specified.",
      "\n[INFO] Use --list-models to see available models and categories",
      "\n[INFO] Examples: --models all, --models fast, --models rf,svm"
    ))
  }

  log_msg(paste("[TARGET] Processed:", paste(processed_items, collapse = ", ")))
  log_msg(paste("[MODEL] Final model selection:", paste(selected_models, collapse = ", ")))

  return(selected_models)
}

# Parse models and setup
model_list <- parse_model_selection(opt$models)

# SECURITY FIX: Safe parsing of marker_range (no eval/parse)
marker_seq <- tryCatch(
  {
    parts <- strsplit(opt$marker_range, ":")[[1]]
    if (length(parts) != 2) stop("Invalid marker_range format")
    start <- as.integer(parts[1])
    end <- as.integer(parts[2])
    if (is.na(start) || is.na(end) || start > end) stop("Invalid marker range values")
    seq(start, end)
  },
  error = function(e) {
    stop(paste0(
      "[ERROR] Invalid --marker_range: ", e$message,
      ". Use format: 'start:end' (e.g., '2:50')"
    ))
  }
)

# ADD THESE MISSING VARIABLES:
current_model_list <- model_list
verbose_msg(paste("Models to train:", paste(model_list, collapse = ", ")))
verbose_msg(paste("Marker range:", min(marker_seq), "to", max(marker_seq)))

# ---------------------------
# ADD RESUME CHECK HERE - RIGHT BEFORE MAIN PROCESSING LOOP
# ---------------------------

region_data_original <- region_data

# Skip completed analysis check if using cached precomputed data
if (length(region_data) > 0 &&
  !is.null(region_data[[1]]$has_precomputed) &&
  region_data[[1]]$has_precomputed) {
  log_msg("[START] Using precomputed data - skipping completion check")
  analysis_status <- list(
    completed = character(0),
    remaining = region_data,
    total = length(region_data),
    completed_count = 0,
    remaining_count = length(region_data)
  )
} else {
  # Check for completed analyses and filter region list
  analysis_status <- check_completed_analyses(region_data, opt$output_dir)
}

if (opt$force_ml) {
  log_msg("[PROCESS] Force ML mode enabled - will use precomputed files but redo ML analysis")

  # Keep completed regions that have precomputed files but force ML rerun
  force_ml_regions <- list()
  for (region_name in names(region_data)) {
    region_info <- region_data[[region_name]]
    reg_label <- region_info$label

    # Check if precomputed files exist
    precomputed_matrix_file <- find_region_file(
      opt$output_dir, reg_label, paste0("precomputed_methylation_matrix_", reg_label, ".rds")
    )
    dmr_summary_file <- find_region_file(
      opt$output_dir, reg_label, paste0("dmr_summary_", reg_label, ".csv")
    )

    if (file.exists(precomputed_matrix_file) && file.exists(dmr_summary_file)) {
      log_msg(paste("[DIR] Will reuse precomputed files for:", reg_label))
      force_ml_regions[[region_name]] <- region_info
      force_ml_regions[[region_name]]$has_precomputed <- TRUE
      force_ml_regions[[region_name]]$precomputed_matrix_file <- precomputed_matrix_file
      force_ml_regions[[region_name]]$dmr_summary_file <- dmr_summary_file
    } else {
      log_msg(paste("[RUN] No saved methylation matrix for", reg_label, ". Running the differential test."))
      force_ml_regions[[region_name]] <- region_info
      force_ml_regions[[region_name]]$has_precomputed <- FALSE
    }
  }

  region_data <- force_ml_regions
  existing_results <- data.frame() # Don't load existing ML results
} else {
  # Normal mode - load existing results and skip completed regions
  existing_results <- load_completed_results(analysis_status$completed, opt$output_dir)
  if (nrow(existing_results) > 0) {
    results_summary <- rbind(results_summary, existing_results)
  }
  region_data <- analysis_status$remaining
}

if (length(region_data) == 0 && !opt$force_ml) {
  log_msg("[SUCCESS] All analyses already completed!")

  # Still generate final summary
  if (nrow(results_summary) > 0) {
    summary_file <- file.path(opt$output_dir, "report", "analysis_summary.csv")
    write.csv(results_summary, summary_file, row.names = FALSE)
    log_msg(paste("[DATA] Complete results summary saved to:", basename(summary_file)))

    best_results <- results_summary[order(-results_summary$accuracy), ]
    log_msg("[DATA] Best results from all analyses:")

    for (i in 1:min(5, nrow(best_results))) {
      result <- best_results[i, ]
      log_msg(sprintf(
        "   %s: %s | %d markers | Acc=%.3f | AUC=%.3f | Split=%d/%d",
        result$region, result$model, result$markers, result$accuracy, result$auc,
        result$train_samples, result$test_samples
      ))
    }
  } else if (length(region_data) == 0 && opt$force_ml) {
    # Restore region_data from original list since we want to force ML
    region_data <- region_data_original # We need to save this earlier
    log_msg("[PROCESS] Force ML mode: Restoring all regions for ML analysis")
  }


  total_end_time <- Sys.time()
  total_time <- round(as.numeric(total_end_time - total_start_time, units = "mins"), 1)
  log_msg(paste("[FAST] Analysis completed using cached results in", total_time, "minutes"))
  log_msg(paste("[DIR] All outputs available in:", opt$output_dir))

  # Run CpG report even from cached exit (if requested)
  if (isTRUE(opt$cpg_report)) {
    log_msg("")
    log_msg("[CPG REPORT] Running CpG-level report from cached results...")
    log_msg("[CPG REPORT] Pass --cpg_report FALSE to skip this step. DMR tables and models are already saved.")

    cpg_tsv_path <- file.path(opt$output_dir, "methylation_at_each_cpg", "cpg_level_dmr_report.tsv")
    if (!file.exists(cpg_tsv_path)) {
      cpg_tsv_path <- file.path(opt$output_dir, "cpg_report", "cpg_level_dmr_report.tsv")
    }
    if (!file.exists(cpg_tsv_path)) {
      cpg_tsv_path <- file.path(opt$output_dir, "cpg_level_report", "cpg_level_dmr_report.tsv")
    }
    if (file.exists(cpg_tsv_path) && !isTRUE(opt$force_cpg)) {
      log_msg(paste("[CPG REPORT] Found existing report:", cpg_tsv_path))
      log_msg("[CPG REPORT] Skipping (use --force_cpg to regenerate)")
    } else {
      all_dmr_files <- list.files(opt$output_dir,
        pattern = "dmr_summary_.*\\.csv$",
        full.names = TRUE, recursive = TRUE
      )
      if (length(all_dmr_files) > 0) {
        all_dmrs <- data.table::rbindlist(lapply(all_dmr_files, function(f) {
          df <- read.csv(f, stringsAsFactors = FALSE)
          df$source_file <- basename(f)
          df
        }), fill = TRUE)

        if ("scaffold" %in% names(all_dmrs) && !"chr" %in% names(all_dmrs)) {
          all_dmrs$chr <- all_dmrs$scaffold
        }

        if (all(c("chr", "start", "end") %in% names(all_dmrs))) {
          log_msg(paste("[CPG REPORT] Found", nrow(all_dmrs), "DMRs"))
          group_names_parsed <- trimws(strsplit(opt$group_names, ",")[[1]])
          group_colors_parsed <- resolve_cpg_group_colors(
            group_names_parsed, opt$output_dir, opt$group_colors
          )
          log_msg(paste(
            "[CPG REPORT] Group colours for profiles:",
            paste(group_names_parsed, "=", group_colors_parsed, collapse = ", ")
          ))

          tryCatch(
            {
              cpg_result <- generate_cpg_report(
                meth_list = meth,
                dmr_df = all_dmrs,
                treatment_vector = as.character(treatment_info),
                output_dir = opt$output_dir,
                group_names = group_names_parsed,
                group_colors = group_colors_parsed,
                top_n_dmrs = opt$cpg_top_dmrs,
                plot_formats = c("png", "svg"),
                gtf_file = opt$gtf_file,
                positive_class = opt$positive_class,
                reference_class = opt$reference_class
              )
              if (!is.null(cpg_result)) {
                log_msg("[CPG REPORT] Successfully generated CpG-level report")
              }

              # Export BED file if requested
              if (isTRUE(opt$export_bed)) {
                bed_file <- file.path(opt$output_dir, "methylation_at_each_cpg", "dmr_regions.bed")
                dir.create(dirname(bed_file), recursive = TRUE, showWarnings = FALSE)
                export_ucsc_bed(all_dmrs, bed_file)

                # ===== REGENERATE PER-MODEL BED FILES FROM CACHED DATA =====
                # Find existing model directories with dmr_details_with_coordinates.csv
                log_msg("[BED] Regenerating per-model BED files from cached data...")
                model_detail_files <- list.files(opt$output_dir,
                  pattern = "dmr_details_with_coordinates\\.csv$",
                  full.names = TRUE, recursive = TRUE
                )
                if (length(model_detail_files) > 0) {
                  log_msg(paste("[BED] Found", length(model_detail_files), "model result files"))
                  for (detail_file in model_detail_files) {
                    tryCatch(
                      {
                        detailed_dmr_info <- read.csv(detail_file, stringsAsFactors = FALSE)
                        if (nrow(detailed_dmr_info) > 0 && "scaffold" %in% names(detailed_dmr_info)) {
                          detail_dir <- dirname(detail_file)
                          model_dir <- detail_dir
                          repeat {
                            if (file.exists(file.path(model_dir, "model.rds"))) break
                            parent <- dirname(model_dir)
                            if (parent == model_dir) break
                            model_dir <- parent
                          }
                          n_markers <- nrow(detailed_dmr_info)
                          model_name <- basename(dirname(model_dir)) # Parent dir is model name

                          # Get positive class from data if available
                          pos_class <- if ("positive_class" %in% names(detailed_dmr_info)) {
                            detailed_dmr_info$positive_class[1]
                          } else {
                            "Unknown"
                          }

                          # Get accuracy if available
                          accuracy <- if ("accuracy" %in% names(detailed_dmr_info)) {
                            round(detailed_dmr_info$accuracy[1], 3)
                          } else {
                            "N/A"
                          }

                          bed_file_model <- file.path(detail_dir, paste0("dmr_regions_", n_markers, "markers.bed"))
                          track_name <- paste0("MethylSense_", model_name, "_", n_markers, "markers")
                          track_desc <- paste0(
                            "DMRs for ", model_name, " | Accuracy: ", accuracy,
                            " | Positive: ", pos_class, " | Red=Hyper Blue=Hypo"
                          )

                          # Create BED data
                          bed_data <- data.frame(
                            chrom = paste0("chr", gsub("^chr", "", detailed_dmr_info$scaffold)),
                            chromStart = as.integer(detailed_dmr_info$start - 1),
                            chromEnd = as.integer(detailed_dmr_info$end),
                            name = if ("DMR_ID" %in% names(detailed_dmr_info)) {
                              paste0(
                                detailed_dmr_info$DMR_ID, "_rank", seq_len(nrow(detailed_dmr_info)),
                                "_", ifelse(grepl("Hyper", detailed_dmr_info$direction, ignore.case = TRUE), "HYPER", "HYPO")
                              )
                            } else {
                              paste0("DMR_", seq_len(nrow(detailed_dmr_info)))
                            },
                            score = if ("meth_difference_actual" %in% names(detailed_dmr_info)) {
                              pmin(1000, pmax(0, round(abs(detailed_dmr_info$meth_difference_actual) * 100)))
                            } else {
                              500
                            },
                            strand = ".",
                            thickStart = as.integer(detailed_dmr_info$start - 1),
                            thickEnd = as.integer(detailed_dmr_info$end),
                            itemRgb = ifelse(grepl("Hyper", detailed_dmr_info$direction, ignore.case = TRUE), "255,0,0", "0,0,255"),
                            stringsAsFactors = FALSE
                          )

                          # Write BED file with track header
                          track_header <- paste0(
                            "track name=\"", track_name, "\" description=\"", track_desc,
                            "\" visibility=2 itemRgb=\"On\" useScore=1"
                          )
                          dir.create(dirname(bed_file_model), recursive = TRUE, showWarnings = FALSE)
                          writeLines(track_header, bed_file_model)
                          write.table(bed_data[complete.cases(bed_data), ], bed_file_model,
                            sep = "\t",
                            quote = FALSE, row.names = FALSE, col.names = FALSE, append = TRUE
                          )
                          log_msg(paste0("[BED] Regenerated: ", basename(bed_file_model)))
                        }
                      },
                      error = function(e) {
                        log_msg(paste("[WARN] Could not regenerate BED for:", detail_file, "-", e$message))
                      }
                    )
                  }
                  log_msg("[BED] Per-model BED regeneration complete")
                } else {
                  log_msg("[WARN] No model result files found for BED regeneration")
                }
                # ===== END PER-MODEL BED REGENERATION =====
              }

              # Generate Genome-Wide Manhattan Plot on Rerun
              dmr_files <- list.files(opt$output_dir, pattern = "ALL_DMRs_complete_dataset_.*\\.csv", full.names = TRUE, recursive = TRUE)
              if (length(dmr_files) > 0) {
                log_msg(paste("[Plot] Found DMR file for Manhattan plot:", basename(dmr_files[1])))
                tryCatch(
                  {
                    generate_dmr_manhattan(dmr_files[1], region_plot_dir_for_table(dmr_files[1]))
                  },
                  error = function(e) {
                    log_msg(paste("[WARN] Manhattan plot failed:", e$message))
                    log_msg("[WARN] Continuing without Manhattan plot...")
                  }
                )
              } else {
                log_msg("[WARN] No ALL_DMRs.csv found for Manhattan plot")
              }
            },
            error = function(e) {
              error_msg <- if (is.null(e$message) || e$message == "") conditionMessage(e) else e$message
              log_msg("[ERROR] CPG REPORT GENERATION FAILED")
              log_msg(paste("  Error:", error_msg))
              log_msg("[CPG REPORT] DMR tables and model results are already saved.")
              log_msg("[CPG REPORT] Pass --cpg_report FALSE to skip this step.")
            }
          )
        }
      } else {
        log_msg("[CPG REPORT] No DMR files found")
      }
    }
  }

  console_write(paste0("[COMPLETE] Analysis complete (resumed from cache)! | MethylSense ", METHYLSENSE_VERSION, " | analysis script ", SCRIPT_VERSION, "\n"))
  quit(save = "no", status = 0)
}

log_msg(paste("[START] Proceeding with", length(region_data), "remaining regions..."))


# ---------------------------
# Main processing loop
# ---------------------------

for (region_idx in seq_along(region_data)) {
  region_info <- region_data[[region_idx]]
  reg_label <- region_info$label

  boot_msg(
    format(Sys.time(), "%H:%M:%S"),
    "  Window set ", region_idx, " of ", length(region_data), ": ", reg_label
  )
  console_status_set(paste("starting window set", console_window_note(reg_label)), paint = FALSE)
  console_stage_set("windows", region_idx, length(region_data), console_window_note(reg_label), paint = FALSE)
  console_stage_set("markers", 0, 0, "", paint = FALSE)
  console_stage_set("models", 0, 0, "", paint = TRUE)
  log_msg("================================================================================")
  log_msg(paste("[REGION START]", reg_label, "-", region_idx, "of", length(region_data)))
  log_msg(paste("[REGION] Processing:", reg_label))
  noleakage_state <- NULL

  log_msg(paste("[FOLDER] Processing region", region_idx, "of", length(region_data), ":", reg_label))

  if (opt$dryrun) {
    log_msg("[TEST] Dry-run mode - skipping actual processing")
    next
  }
  region_start_time <- Sys.time()

  tryCatch(
    {
      # Check if we have precomputed data (cached or force_ml)
      if (!is.null(region_info$has_precomputed) && region_info$has_precomputed) {
        log_msg(paste("[DIR] Loading precomputed files for", reg_label))

        # Load precomputed methylation matrix
        precomputed_matrix_file <- region_info$precomputed_matrix_file
        dmr_summary_file <- region_info$dmr_summary_file

        log_msg(paste("[DATA] Loading precomputed matrix:", basename(precomputed_matrix_file)))
        X_all_dmrs <- readRDS(precomputed_matrix_file)

        log_msg(paste("[DATA] Loading DMR summary:", basename(dmr_summary_file)))
        dmrs <- read.csv(dmr_summary_file, stringsAsFactors = FALSE)

        # Rename columns to match expected format
        if ("scaffold" %in% colnames(dmrs)) {
          colnames(dmrs)[colnames(dmrs) == "scaffold"] <- "chr"
        }
        if ("meth_difference" %in% colnames(dmrs)) {
          colnames(dmrs)[colnames(dmrs) == "meth_difference"] <- "meth.diff"
        }
        if ("width_bp" %in% colnames(dmrs)) {
          colnames(dmrs)[colnames(dmrs) == "width_bp"] <- "width"
        }

        log_msg(paste("[OK] Loaded and standardized", nrow(dmrs), "DMR records"))

        # Validate and transpose if needed
        expected_samples <- length(meth)
        expected_dmrs <- nrow(dmrs)

        if (ncol(X_all_dmrs) == expected_samples && nrow(X_all_dmrs) == expected_dmrs) {
          X_all_dmrs <- t(X_all_dmrs)
          log_msg(paste("[OK] Transposed to:", nrow(X_all_dmrs), "samples x", ncol(X_all_dmrs), "DMRs"))
        }

        log_msg(paste("[OK] Loaded precomputed data:", nrow(X_all_dmrs), "samples x", ncol(X_all_dmrs), "DMRs"))
        # Reconstruct ml_data from precomputed matrix
        log_msg("[PROCESS] Reconstructing ml_data from precomputed matrix...")

        X_all_dmrs <- stamp_sample_ids(as.data.frame(X_all_dmrs))
        y <- labels_for_samples(rownames(X_all_dmrs), nrow(X_all_dmrs))

        # Create ml_data from precomputed matrix
        precomputed_ids <- rownames(X_all_dmrs)
        ml_data <- as.data.frame(bind_cols(X_all_dmrs, label = y))
        if (!is.null(precomputed_ids) && length(precomputed_ids) == nrow(ml_data)) {
          rownames(ml_data) <- precomputed_ids
        }

        # Verify
        log_msg(paste("[OK] Reconstructed ml_data:", nrow(ml_data), "samples x", ncol(ml_data), "columns"))
        log_msg(paste("[DATA] Class distribution:", paste(table(ml_data$label), collapse = ", ")))

        # Ensure DMR_ID column exists
        if (!"DMR_ID" %in% colnames(dmrs)) {
          dmrs$DMR_ID <- paste0("DMR_", 1:nrow(dmrs))
          # BED windows are used as supplied
          if (!"n_merged" %in% colnames(dmrs)) dmrs$n_merged <- 1
          if (!"merge_span" %in% colnames(dmrs)) dmrs$merge_span <- dmrs$end - dmrs$start + 1
        }

        # Set marker range
        if (nrow(dmrs) < max(marker_seq)) {
          marker_seq_region <- marker_seq[marker_seq <= nrow(dmrs)]
        } else {
          marker_seq_region <- marker_seq
        }

        # Skip directly to ML training
        goto_ml_training <- TRUE
      } else {
        goto_ml_training <- FALSE

        # ONLY NOW load gr and do genomic processing
        gr <- region_info$gr
        log_msg(paste("[PACKAGE] Loaded", length(gr), "regions"))
      }

      # Windows are already loaded in gr
      log_msg(paste("[PACKAGE] Loaded", length(gr), "regions"))

      # Extract window size and filter by size (for generated windows, this might be mixed sizes)
      if (!goto_ml_training) {
        # Extract window size and filter by size (for generated windows, this might be mixed sizes)
        if (grepl("_(\\d+)bp", reg_label)) {
          window_size <- as.numeric(gsub(".*_(\\d+)bp.*", "\\1", reg_label))
          if (!is.na(window_size)) {
            verbose_msg(paste("Filtering regions by window size:", window_size, "bp"))
            # size_filtered <- gr[width(gr) >= window_size]
            size_filtered <- gr ## no filtering at all!!
            log_msg(paste("[PACKAGE] Size filtered:", length(gr), "->", length(size_filtered), "regions"))
            gr <- size_filtered
          }
        }

        if (length(gr) == 0) {
          log_msg("[WARN] No regions left after size filtering")
          next
        }

        # Check scaffold overlap
        verbose_msg("Checking scaffold overlap...")
        if (exists("DETECTED_CHROMOSOMES") && length(DETECTED_CHROMOSOMES) > 0L) {
          meth_scaffolds <- DETECTED_CHROMOSOMES
        } else {
          meth_scaffolds <- unique(unlist(lapply(meth, function(x) {
            if (is(x, "methylRaw")) {
              return(unique(as.character(x$chr)))
            } else {
              return(character(0))
            }
          })))
        }
        bed_scaffolds <- unique(as.character(seqnames(gr)))
        common_scaffolds <- intersect(bed_scaffolds, meth_scaffolds)

        log_msg(paste("[PACKAGE] Scaffold overlap:", length(common_scaffolds), "common of", length(bed_scaffolds), "total"))
        if (opt$debug) {
          debug_msg(paste("Methylation scaffolds count:", length(meth_scaffolds)))
          debug_msg(paste("BED scaffolds count:", length(bed_scaffolds)))
          debug_msg(paste("First 5 methylation scaffolds:", paste(head(meth_scaffolds, 5), collapse = ", ")))
          debug_msg(paste("First 5 BED scaffolds:", paste(head(bed_scaffolds, 5), collapse = ", ")))
          if (length(common_scaffolds) > 0) {
            debug_msg(paste("First 5 common scaffolds:", paste(head(common_scaffolds, 5), collapse = ", ")))
          }
        }
        verbose_msg(paste("Methylation scaffolds:", length(meth_scaffolds)))
        verbose_msg(paste("BED scaffolds:", length(bed_scaffolds)))

        if (length(common_scaffolds) == 0) {
          log_msg("[ERROR] No scaffold overlap - skipping region")
          next
        }

        # Filter to common scaffolds
        gr <- gr[seqnames(gr) %in% common_scaffolds]
        log_msg(paste("[PACKAGE] After scaffold filtering:", length(gr), "regions"))


        # ---------------------------
        # CACHED REGIONCOUNTS WITH SMART CACHING
        # ---------------------------

        # Create regionCounts cache directory in organized structure
        regioncounts_cache_dir <- file.path(region_store(opt$output_dir, reg_label), "region_counts")
        dir.create(regioncounts_cache_dir, recursive = TRUE, showWarnings = FALSE)

        # Clean old cache files (optional - keeps cache directory manageable)
        if (region_idx == 1) { # Only clean on first region to avoid repeated cleaning
          clean_old_regioncounts_cache(regioncounts_cache_dir, max_age_days = 30)
        }

        # Use cached regionCounts - this will save/load automatically
        verbose_msg("Calculating region counts with coverage filtering (cached)...")
        rc <- console_busy(
          if (isTRUE(MS_SPLIT_MODE)) {
            regionCounts_from_split(
              manifest = MS_SPLIT_MANIFEST,
              scale_factors = MS_SCALE_FACTORS,
              gr = gr,
              min_coverage = opt$min_coverage,
              keep_chroms = MS_KEEP_CHROMS,
              drop_chroms = MS_DROP_CHROMS,
              treatment = getTreatment(meth)
            )
          } else if (isTRUE(opt$low_memory)) {
            regionCounts_low_memory(
              meth = meth,
              gr = gr,
              min_coverage = opt$min_coverage,
              cache_dir = regioncounts_cache_dir
            )
          } else {
            regionCounts_with_cache(
              meth = meth,
              gr = gr,
              min_coverage = opt$min_coverage,
              cache_dir = regioncounts_cache_dir
            )
          },
          status = paste("counting CpGs in", console_window_note(reg_label), "windows")
        )

        # Log the results (same as before)
        total_regions_before <- sum(sapply(rc, nrow))
        log_msg(paste("[PACKAGE] Region counts completed:", length(rc), "samples,", total_regions_before, "total regions"))

        cache_files <- list.files(regioncounts_cache_dir, pattern = "regionCounts_.*\\.rds$")
        if (length(cache_files) > 0) {
          log_msg(paste("[DIR] regionCounts cache directory contains", length(cache_files), "cached files"))

          # Show cache file info for debugging
          if (opt$debug) {
            for (i in seq_along(cache_files)) {
              cache_file_path <- file.path(regioncounts_cache_dir, cache_files[i])
              cache_size_mb <- round(file.size(cache_file_path) / 1024^2, 1)
              cache_age_hours <- round(as.numeric(Sys.time() - file.info(cache_file_path)$mtime, units = "hours"), 1)
              debug_msg(paste("Cache", i, ":", cache_files[i], "(", cache_size_mb, "MB,", cache_age_hours, "hours old)"))
            }
          }
        }

        # No additional coverage filtering needed - already done in regionCounts
        rc_filt <- rc

        total_regions_before <- sum(sapply(rc, nrow))
        total_regions_after <- sum(sapply(rc_filt, nrow))

        log_msg(paste("[PACKAGE] After coverage filtering:", total_regions_after, "total regions across", length(rc_filt), "samples"))

        if (total_regions_after == 0) {
          log_msg("[WARN] No regions left after coverage filtering")
          next
        }

        # =========================================================================
        # SIMPLE UNITE THRESHOLD - DIRECT PERCENTAGE
        # =========================================================================
        #    log_msg(paste("[UNITE] Requiring data in", opt$min_samples_per_region * 100,
        #                  "% of samples per group"))
        #
        #    verbose_msg(paste("Uniting regions (destrand=FALSE, min.per.group =",
        #                     opt$min_samples_per_region, "as fraction)..."))

        # ===== DIAGNOSTIC =====
        log_msg("[DEBUG] Checking regionCounts before unite...")
        log_msg(paste("[DEBUG] Number of samples in rc_filt:", length(rc_filt)))

        # Check how many regions each sample has
        sample_region_counts <- sapply(rc_filt, nrow)
        log_msg(paste(
          "[DEBUG] Regions per sample - min:", min(sample_region_counts),
          "max:", max(sample_region_counts),
          "median:", median(sample_region_counts)
        ))

        # Check treatment distribution
        if (!is.null(rc_filt@treatment)) {
          treatment_dist <- table(rc_filt@treatment)
          log_msg(paste("[DEBUG] Treatment distribution:", paste(names(treatment_dist), "=", treatment_dist, collapse = ", ")))
        }

        # ===== CALCULATE min.per.group FROM FLAG =====
        # Convert fraction to integer samples per group (with R's L suffix requirement)
        treatment_table <- table(rc_filt@treatment)
        min_samples_per_group_raw <- floor(min(treatment_table) * opt$min_samples_per_region)
        min_samples_per_group <- as.integer(min_samples_per_group_raw)

        # Ensure it's a proper R integer
        if (!is.integer(min_samples_per_group)) {
          min_samples_per_group <- as.integer(min_samples_per_group)
        }

        # Safety check: ensure at least 1 sample per group
        if (min_samples_per_group < 1) {
          min_samples_per_group <- 1L
          log_msg(paste("[WARN] Calculated min.per.group < 1, setting to 1L"))
        }

        # CRITICAL: Determine if we should use NULL or the calculated value
        # When flag is 1.0, use NULL (methylKit's default behavior)
        # When flag is anything else, use the calculated value
        if (opt$min_samples_per_region == 1.0) {
          unite_min_per_group <- NULL
          log_msg(paste("[UNITE] Using min.per.group = NULL (flag = 1.0, methylKit default)"))
          log_msg(paste("  Group sizes:", paste(names(treatment_table), "=", treatment_table, collapse = ", ")))
          log_msg(paste("  Smallest group:", min(treatment_table), "samples"))
          log_msg(paste("  This will require regions present in ALL samples per group"))
        } else {
          unite_min_per_group <- as.integer(min_samples_per_group)
          log_msg(paste(
            "[UNITE] Using min.per.group =", min_samples_per_group,
            "samples (", round(opt$min_samples_per_region * 100, 1), "% of smallest group)"
          ))
          log_msg(paste("  Group sizes:", paste(names(treatment_table), "=", treatment_table, collapse = ", ")))
          log_msg(paste("  Smallest group:", min(treatment_table), "samples"))
          log_msg(paste(
            "  Requiring regions present in >=", min_samples_per_group,
            "samples per group"
          ))
        }
        # ===== END DIAGNOSTIC =====

        unite_start <- Sys.time()
        boot_msg(
          format(Sys.time(), "%H:%M:%S"),
          "  Uniting ", console_window_note(reg_label), " windows across ", length(rc_filt), " samples..."
        )

        # Use the determined value (either NULL or calculated)
        console_stage_set(
          "windows", region_idx, length(region_data),
          paste(console_window_note(reg_label), "uniting"), paint = FALSE
        )
        united <- console_busy(
          run_quietly(methylKit::unite(rc_filt, destrand = FALSE, min.per.group = unite_min_per_group)),
          status = paste("uniting methylation for", console_window_note(reg_label))
        )

        log_msg(paste("[UNITE] Complete -", nrow(united), "united regions"))
        boot_msg(
          format(Sys.time(), "%H:%M:%S"),
          "  United ", nrow(united), " windows in ",
          round(as.numeric(difftime(Sys.time(), unite_start, units = "mins")), 1), " min."
        )
        flush.console()

        unite_end <- Sys.time()
        log_msg(paste(
          "[PACKAGE] United regions:", nrow(united), "in",
          round(as.numeric(unite_end - unite_start, units = "secs")), "seconds"
        ))

        if (nrow(united) < 1) {
          log_msg("[WARN] Too few united regions for meaningful analysis")
          log_msg(paste("   Try lowering --min_samples_per_region (currently", opt$min_samples_per_region, ")"))
          if (!is.null(unite_min_per_group)) {
            log_msg(paste("   Current requirement:", unite_min_per_group, "samples per group"))
          }
          next
        }

        # =========================================================================

        # Export the united methylation object to QS file (preserves raw count format)
        # Add this code after the united object is created (around line ~1400)

        # Create export filename based on region label and timestamp
        export_timestamp <- format(Sys.time(), "%Y%m%d_%H%M")
        united_export_file <- file.path(region_store(opt$output_dir, reg_label), paste0("united_meth_object_", reg_label, "_", export_timestamp, ".qs2"))

        # Save the united object (this preserves the methylBase S4 object with raw counts).
        # compress_level 1 is the qs2 equivalent of the old qs preset "fast".
        log_msg(paste("[SAVE] Exporting united methylation object to:", basename(united_export_file)))
        qs2::qs_save(united, united_export_file, compress_level = 1L)

        # Verify the export and show column structure
        export_size_mb <- round(file.size(united_export_file) / 1024^2, 1)
        log_msg(paste("[OK] United object exported:", export_size_mb, "MB"))

        # Get the actual data to show structure
        united_data <- getData(united)
        log_msg(paste("[DATA] Object contains:", nrow(united_data), "regions x", length(united@treatment), "samples"))
        log_msg(paste("[DATA] Column structure: chr, start, end, strand, then coverage/numCs/numTs triplets for each sample"))
        log_msg(paste("[DATA] First few columns:", paste(colnames(united_data)[1:min(10, ncol(united_data))], collapse = ", ")))

        # Verify the expected column pattern (coverage, numCs, numTs repeating)
        sample_cols <- colnames(united_data)[5:ncol(united_data)] # Skip chr, start, end, strand
        coverage_cols <- sample_cols[seq(1, length(sample_cols), 3)]
        numCs_cols <- sample_cols[seq(2, length(sample_cols), 3)]
        numTs_cols <- sample_cols[seq(3, length(sample_cols), 3)]

        log_msg(paste("[DATA] Coverage columns:", length(coverage_cols), "samples"))
        log_msg(paste("[DATA] First coverage columns:", paste(head(coverage_cols, 3), collapse = ", ")))

        # Save metadata including treatment information
        united_metadata <- list(
          export_timestamp = export_timestamp,
          region_file = reg_label,
          n_regions = nrow(united_data),
          n_samples = length(united@treatment),
          treatment_groups = as.vector(table(united@treatment)),
          treatment_vector = united@treatment,
          column_structure = list(
            genomic_columns = c("chr", "start", "end", "strand"),
            sample_triplet_pattern = c("coverage", "numCs", "numTs"),
            total_columns = ncol(united_data)
          ),
          analysis_parameters = list(
            qval_threshold = opt$qval,
            min_coverage = opt$min_coverage,
            min_cpg = opt$min_cpg,
            window_source = bed_label
          )
        )

        # Save metadata as R object (more reliable than JSON for complex structures)
        metadata_file <- file.path(region_store(opt$output_dir, reg_label), paste0("united_meth_metadata_", reg_label, "_", export_timestamp, ".rds"))
        saveRDS(united_metadata, metadata_file)
        log_msg(paste("[SUMMARY] Metadata saved to:", basename(metadata_file)))

        # ===== CRITICAL CORRECTIONS FOR DMR REPRODUCIBILITY =====
        # Replace the entire DMR calculation section in your new script with this:

        # Calculate differential methylation (EXACT REPRODUCTION OF OLD SCRIPT)
        verbose_msg("Calculating differential methylation (this will take time)...")
        diff_start <- Sys.time()

        # Prepare covariates if specified
        cov_df <- NULL
        if (!is.null(opt$covariate_cols) && nchar(opt$covariate_cols) > 0) {
          cov_names <- trimws(strsplit(opt$covariate_cols, ",")[[1]])
          log_msg(paste("[COVA] Adjusting DMR calling for covariates:", paste(cov_names, collapse = ", ")))

          # Get sample IDs from united object in same order
          sample_ids <- getSampleID(united)

          # Check if sample_metadata is available (should be loaded earlier)
          if (exists("sample_metadata") && !is.null(sample_metadata)) {
            # Match sample order
            sample_order <- match(sample_ids, sample_metadata$ID)
            if (any(is.na(sample_order))) {
              log_msg("[WARN] Some samples not found in metadata, skipping covariates")
            } else {
              # Check if all covariate columns exist
              missing_cols <- cov_names[!cov_names %in% colnames(sample_metadata)]
              if (length(missing_cols) > 0) {
                log_msg(paste("[WARN] Missing covariate columns:", paste(missing_cols, collapse = ", ")))
                cov_names <- cov_names[cov_names %in% colnames(sample_metadata)]
              }

              if (length(cov_names) > 0) {
                cov_df <- sample_metadata[sample_order, cov_names, drop = FALSE]
                # Convert character columns to factors
                for (col in names(cov_df)) {
                  if (is.character(cov_df[[col]])) {
                    cov_df[[col]] <- as.factor(cov_df[[col]])
                  }
                }
                
                # Filter out covariates with missing values (NAs)
                # methylKit will drop any sample row with an NA, creating an irreversible matrix mismatch
                valid_covs <- character()
                for (col in names(cov_df)) {
                  if (any(is.na(cov_df[[col]]))) {
                    log_msg(paste("[WARN] Dropping covariate", col, "because it contains missing (NA) data. methylKit requires complete data."))
                  } else {
                    valid_covs <- c(valid_covs, col)
                  }
                }
                
                # Apply NA filter
                if (length(valid_covs) == 0) {
                  cov_df <- NULL
                } else if (length(valid_covs) < ncol(cov_df)) {
                  cov_df <- cov_df[, valid_covs, drop = FALSE]
                }
                
                # Filter out single-level (zero-variance) covariates
                if (!is.null(cov_df)) {
                  valid_covs_var <- character()
                  for (col in names(cov_df)) {
                    unique_vals <- unique(cov_df[[col]])
                    if (length(unique_vals) > 1) {
                      valid_covs_var <- c(valid_covs_var, col)
                    } else {
                      log_msg(paste("[WARN] Dropping covariate", col, "because it has < 2 unique values. This would cause contrast errors."))
                    }
                  }
                  
                  if (length(valid_covs_var) == 0) {
                    log_msg("[WARN] No valid covariates remaining after NA and variance filtering. Proceeding without covariates.")
                    cov_df <- NULL
                  } else {
                    cov_df <- cov_df[, valid_covs_var, drop = FALSE]
                    log_msg(paste("[COVA] Using", ncol(cov_df), "covariates for", nrow(cov_df), "samples"))
                  }
                } else {
                  log_msg("[WARN] No valid covariates remaining. Proceeding without covariates.")
                }
              }
            }
          } else {
            log_msg("[WARN] sample_metadata not found, skipping covariates")
          }
        }

        # Default test: the positive class minus the reference group.
        # With --omnibus the q-value instead asks whether any group differs.
        # Use the requested cores, and do it outside the output sink: a forked
        # worker that inherits sink() can stall.
        log_msg(paste("[DATA] DMR test overdispersion:", opt$overdispersion))
        diff_cores <- if (isTRUE(opt$reproducible)) 1L else as.integer(opt$cores)
        sample_labels_vec <- stats::setNames(as.character(treatment_info), methylKit::getSampleID(meth))
        uid <- methylKit::getSampleID(united)
        if (!all(uid %in% names(sample_labels_vec))) {
          stop("[ERROR] United sample ids are not in the treatment labels")
        }
        sample_labels_vec <- sample_labels_vec[uid]
        diff_note <- if (isTRUE(opt$omnibus)) {
          paste("omnibus across", length(unique(sample_labels_vec)), "groups")
        } else {
          paste(opt$positive_class, "minus", opt$reference_class)
        }
        boot_msg(
          format(Sys.time(), "%H:%M:%S"),
          "  Differential test for ", console_window_note(reg_label),
          ": ", nrow(united), " windows, ",
          diff_note, ", ",
          diff_cores, if (diff_cores == 1L) " core." else " cores.",
          " This is the slow step."
        )
        console_stage_set(
          "windows", region_idx, length(region_data),
          console_window_note(reg_label), paint = FALSE
        )
        console_hb_wanted <<- TRUE
        console_heartbeat_start()
        console_pause_mute()
        diff <- tryCatch(
          if (isTRUE(opt$omnibus)) {
            run_omnibus_diffmeth(
              united = united,
              cov_df = cov_df,
              sample_labels = sample_labels_vec,
              overdispersion = opt$overdispersion,
              cores = diff_cores,
              announce = TRUE
            )
          } else {
            run_signed_diffmeth(
              united = united,
              cov_df = cov_df,
              sample_labels = sample_labels_vec,
              group_names = group_names_final,
              positive_class = opt$positive_class,
              reference_class = opt$reference_class,
              overdispersion = opt$overdispersion,
              cores = diff_cores,
              announce = TRUE,
              covariate_ids = uid
            )
          },
          finally = {
            console_resume_mute()
            console_heartbeat_stop()
            console_hb_wanted <<- FALSE
          }
        )
        boot_msg(
          format(Sys.time(), "%H:%M:%S"),
          "  Differential test finished for ", console_window_note(reg_label),
          " (", nrow(diff), " windows)."
        )

        diff_end <- Sys.time()
        log_msg(paste("[DATA] Differential methylation:", nrow(diff), "results in", round(as.numeric(diff_end - diff_start, units = "mins"), 1), "minutes"))

        signed_cmp <- attr(diff, "meth_diff_comparison")
        if (!is.null(signed_cmp) && nzchar(signed_cmp)) {
          log_msg(paste("[DATA] Signed meth.diff direction:", signed_cmp))
        }

        if (isTRUE(opt$no_leakage)) {
          noleakage_state <- list(
            united = united,
            sample_ids = methylKit::getSampleID(united),
            sample_labels = sample_labels_vec,
            cov_df = cov_df,
            cache = new.env(parent = emptyenv()),
            overlap = new.env(parent = emptyenv())
          )
          log_msg("[NOLEAK] United object kept for the training-set marker check")
        }

        # DEBUG: Check original DMR sizes from calculateDiffMeth
        if (nrow(diff) > 0) {
          original_sizes <- diff$end - diff$start + 1
          log_msg(paste(
            "[DATA] ORIGINAL DMR sizes from calculateDiffMeth:",
            "min=", min(original_sizes),
            "median=", median(original_sizes),
            "max=", max(original_sizes)
          ))
        }

        if (nrow(diff) > 0) {
          meth_diff_range <- range(diff$meth.diff, na.rm = TRUE)
          qval_range <- range(diff$qvalue, na.rm = TRUE)
          log_msg(paste("[DATA] Methylation difference range:", round(meth_diff_range[1], 2), "to", round(meth_diff_range[2], 2), "%"))
          log_msg(paste("[DATA] Q-value range:", signif(qval_range[1], 3), "to", signif(qval_range[2], 3)))
        }

        # Get DMRs
        # Sort by q-value first
        diff_sorted <- diff[order(diff$qvalue), ]

        # CRITICAL: Filter by qvalue threshold FIRST
        dmrs_qval_filtered <- diff_sorted[diff_sorted$qvalue < opt$qval, ]
        log_msg(paste("[DATA] DMRs passing q-value filter (<", opt$qval, "):", nrow(dmrs_qval_filtered)))

        # CRITICAL: Apply methylation difference filter AFTER q-value filter
        # Apply methylation difference filter AFTER q-value filter (if enabled)
        if (!opt$disable_meth_filter) {
          verbose_msg(paste("Applying methylation difference filter: >=", opt$hyper_threshold, "% hyper OR <=", opt$hypo_threshold, "% hypo"))

          dmrs_meth_filtered <- dmrs_qval_filtered[
            dmrs_qval_filtered$meth.diff >= opt$hyper_threshold | dmrs_qval_filtered$meth.diff <= opt$hypo_threshold,
          ]

          log_msg(paste("[DATA] DMRs after meth.diff filter (>=", opt$hyper_threshold, "% hyper OR <=", opt$hypo_threshold, "% hypo):", nrow(dmrs_meth_filtered)))
          log_msg(paste("[DATA] Hypermethylated DMRs (>=", opt$hyper_threshold, "%):", sum(dmrs_meth_filtered$meth.diff >= opt$hyper_threshold)))
          log_msg(paste("[DATA] Hypomethylated DMRs (<=", opt$hypo_threshold, "%):", sum(dmrs_meth_filtered$meth.diff <= opt$hypo_threshold)))

          # Handle case where filtering is too strict
          if (nrow(dmrs_meth_filtered) < 10) {
            n_take <- min(10L, nrow(dmrs_qval_filtered))
            if (n_take < 1L) {
              log_msg("[WARN] No windows passed the q-value filter. Skipping this region.")
              next
            }
            log_msg("[WARN] Meth difference filter too strict, taking the top windows by q-value that did pass")
            dmrs <- dmrs_qval_filtered[seq_len(n_take), , drop = FALSE]
          } else {
            log_msg("[OK] Methylation difference filtering successful")
            dmrs <- dmrs_meth_filtered
          }
        } else {
          log_msg("[DATA] Methylation difference filtering DISABLED - using only q-value threshold")
          dmrs <- dmrs_qval_filtered
        }

        # BED windows are used as supplied
        dmrs$n_merged <- 1
        dmrs$merge_span <- dmrs$end - dmrs$start + 1

        if (nrow(dmrs) < 1L) {
          log_msg("[WARN] No windows left for this region. Skipping it.")
          next
        }
        # Add DMR IDs
        dmrs <- dmrs[order(dmrs$qvalue, -abs(dmrs$meth.diff)), ]
        dmrs$DMR_ID <- paste0("DMR_", seq_len(nrow(dmrs)))

        # Check DMR sizes
        log_msg(paste(
          "[DATA] DMR sizes:",
          "min=", min(dmrs$end - dmrs$start + 1),
          "median=", median(dmrs$end - dmrs$start + 1),
          "max=", max(dmrs$end - dmrs$start + 1)
        ))

        log_msg(paste("[DATA] Final DMRs for analysis:", nrow(dmrs)))

        if (nrow(dmrs) < max(marker_seq)) {
          log_msg(paste("[WARN] Only", nrow(dmrs), "DMRs found, adjusting marker range"))
          marker_seq_adj <- marker_seq[marker_seq <= nrow(dmrs)]
          if (length(marker_seq_adj) == 0) {
            log_msg("[WARN] No valid marker sets - skipping region")
            next
          }
          marker_seq_region <- marker_seq_adj
          log_msg(paste("[DATA] Adjusted marker range:", min(marker_seq_region), "to", max(marker_seq_region)))
        } else {
          marker_seq_region <- marker_seq
        }

        # Pre-compute methylation matrix ONLY for significant DMRs that pass q-value threshold
        log_analysis_step(
          "Pre-computing methylation matrix for significant DMRs",
          paste("q <", opt$qval)
        )
        precompute_start <- Sys.time()

        # Determine maximum number of markers we might need
        max_markers_needed <- max(marker_seq_region)
        verbose_msg(paste("Maximum markers needed:", max_markers_needed, "of", nrow(dmrs), "available DMRs"))

        # Only process the top DMRs up to the maximum we'll actually use
        dmrs_to_process <- min(max_markers_needed, nrow(dmrs))
        verbose_msg(paste("Processing top", dmrs_to_process, "DMRs instead of all", nrow(dmrs)))

        # Create GRanges for only the DMRs we'll actually use
        if (is.data.frame(dmrs)) {
          # DMRs is already a data frame (from enhanced processing or regular processing)
          subset_dmrs <- dmrs[1:dmrs_to_process, ]
          all_dmrs_gr <- GRanges(
            seqnames = subset_dmrs$chr,
            ranges = IRanges(start = subset_dmrs$start, end = subset_dmrs$end)
          )
        } else {
          # DMRs is still a methylDiff object (shouldn't happen but safety check)
          subset_dmrs <- dmrs[1:dmrs_to_process, ]
          all_dmrs_gr <- as(subset_dmrs, "GRanges")
        }

        # Update dmrs to only contain the subset we're processing
        dmrs <- subset_dmrs

        # OPTIMIZED: Extract methylation ONLY for significant DMRs (not all 100k+ regions)
        verbose_msg("Extracting methylation for significant DMRs from united object...")

        # Get positions from united object
        united_data <- getData(united)
        united_positions <- paste(united_data$chr, united_data$start, united_data$end, sep = ".")

        # Get positions from significant DMRs (subset_dmrs)
        sig_positions <- paste(subset_dmrs$chr, subset_dmrs$start, subset_dmrs$end, sep = ".")

        # Find which rows in united match our significant DMRs
        match_indices <- match(sig_positions, united_positions)
        valid_matches <- !is.na(match_indices)

        if (sum(valid_matches) < length(sig_positions)) {
          log_msg(paste("[WARN]", sum(!valid_matches), "DMRs not found in united object"))
          subset_dmrs <- subset_dmrs[valid_matches, ]
          sig_positions <- sig_positions[valid_matches]
          match_indices <- match_indices[valid_matches]
        }

        log_msg(paste(
          "[DATA] Subsetting united object to significant DMRs only:",
          length(match_indices), "of", format(nrow(united_data), big.mark = ","),
          "total regions (",
          round(100 * length(match_indices) / nrow(united_data), 2), "%)"
        ))

        # Create a subset of united containing ONLY the significant DMRs
        # This avoids processing all 126k regions
        united_subset <- united[match_indices, ]

        # Extract methylation from the MUCH smaller subset
        perc_meth_subset <- percMethylation(united_subset, rowids = TRUE)

        # Transpose to get samples as rows, DMRs as columns
        perc_meth_all <- t(perc_meth_subset)

        log_msg(paste(
          "[OK] Fast extraction complete:", nrow(perc_meth_all), "samples x",
          ncol(perc_meth_all), "significant DMRs"
        ))

        # Verify sample count matches
        if (nrow(perc_meth_all) != length(meth)) {
          stop(paste("ERROR: Sample mismatch. Matrix:", nrow(perc_meth_all), "vs methylKit:", length(meth)))
        }

        # Extract methylation data for matched DMRs
        X_all_dmrs <- perc_meth_all[, 1:ncol(perc_meth_all), drop = FALSE]

        if (is.null(X_all_dmrs) || nrow(X_all_dmrs) == 0) {
          log_warning("Failed to extract methylation data", reg_label)
          next
        }
        X_all_dmrs <- stamp_sample_ids(X_all_dmrs)

        # Update dmrs to match what we extracted
        dmrs <- subset_dmrs

        na_cells <- sum(is.na(X_all_dmrs))
        if (na_cells > 0) {
          log_msg(paste(
            "[DATA]", na_cells,
            "missing marker values are left empty until each training split. The training median is then applied to the held-out animals."
          ))
        }

        # Convert to data frame and set proper column names
        X_all_dmrs <- as.data.frame(X_all_dmrs)
        colnames(X_all_dmrs) <- dmrs$DMR_ID

        # Final verification
        log_msg(paste("Final matrix dimensions:", nrow(X_all_dmrs), "samples x", ncol(X_all_dmrs), "DMRs"))
        if (nrow(X_all_dmrs) != length(meth) || ncol(X_all_dmrs) != nrow(dmrs)) {
          stop(paste("ERROR: Dimension mismatch. Expected:", length(meth), "samples x", nrow(dmrs), "DMRs"))
        }
        # Convert to data frame and set proper column names
        X_all_dmrs <- as.data.frame(X_all_dmrs)
        colnames(X_all_dmrs) <- dmrs$DMR_ID

        precompute_end <- Sys.time()
        precompute_time <- round(as.numeric(precompute_end - precompute_start, units = "secs"), 1)

        log_analysis_step(
          "Pre-computed methylation matrix",
          paste(nrow(X_all_dmrs), "samples x", ncol(X_all_dmrs), "DMRs in", precompute_time, "seconds")
        )

        # Save the pre-computed matrix to organized directory
        precomputed_matrix_file <- file.path(
          region_store(opt$output_dir, reg_label),
          paste0("precomputed_methylation_matrix_", reg_label, ".rds")
        )
        saveRDS(X_all_dmrs, precomputed_matrix_file)
        log_file_operation(
          "Saved precomputed matrix", precomputed_matrix_file,
          paste(nrow(X_all_dmrs), "samples x", ncol(X_all_dmrs), "DMRs")
        )

        # Create and save DMR summary
        dmr_summary <- data.frame(
          DMR_ID = dmrs$DMR_ID,
          rank = 1:nrow(dmrs),
          scaffold = dmrs$chr,
          start = dmrs$start,
          end = dmrs$end,
          strand = dmrs$strand,
          width_bp = dmrs$end - dmrs$start + 1,
          meth_difference = dmrs$meth.diff,
          qvalue = dmrs$qvalue,
          pvalue = dmrs$pvalue,
          direction = methylation_direction(dmrs$meth.diff),
          stringsAsFactors = FALSE
        )

        dmr_summary_file <- file.path(
          region_store(opt$output_dir, reg_label),
          paste0("dmr_summary_", reg_label, ".csv")
        )
        write.csv(dmr_summary, dmr_summary_file, row.names = FALSE)
        log_file_operation("Saved DMR summary", dmr_summary_file)

        # Create complete DMR dataset (all DMRs regardless of significance)
        log_analysis_step("Saving complete DMR dataset", "All detected DMRs")

        # Get all differential methylation results (before q-value filtering)
        raw_md_attr <- attr(diff, "meth_diff_methylkit_raw")
        if (is.data.frame(diff)) {
          all_dmrs_complete <- diff
        } else {
          all_dmrs_complete <- getData(diff) # This gets ALL results from calculateDiffMeth
        }
        all_dmrs_complete$meth.diff_raw <- if (!is.null(raw_md_attr) && length(raw_md_attr) == nrow(all_dmrs_complete)) {
          raw_md_attr
        } else {
          all_dmrs_complete$meth.diff
        }

        all_dmrs_complete$DMR_ID <- paste0("ALL_DMR_", 1:nrow(all_dmrs_complete))
        all_dmrs_complete$rank_by_qvalue <- rank(all_dmrs_complete$qvalue, ties.method = "min")
        all_dmrs_complete$rank_by_pvalue <- rank(all_dmrs_complete$pvalue, ties.method = "min")
        all_dmrs_complete$rank_by_abs_meth_diff <- rank(-abs(all_dmrs_complete$meth.diff), ties.method = "min")

        # Add significance categories
        all_dmrs_complete$significance_category <- ifelse(
          all_dmrs_complete$qvalue <= 0.001, "Highly Significant (q<=0.001)",
          ifelse(all_dmrs_complete$qvalue <= 0.01, "Significant (q<=0.01)",
            ifelse(all_dmrs_complete$qvalue <= 0.05, "Moderately Significant (q<=0.05)",
              ifelse(all_dmrs_complete$qvalue <= 0.1, "Marginally Significant (q<=0.1)",
                "Not Significant (q>0.1)"
              )
            )
          )
        )

        all_dmrs_complete$passes_current_threshold <- all_dmrs_complete$qvalue < opt$qval
        all_dmrs_complete$passes_meth_diff_threshold <- all_dmrs_complete$meth.diff >= opt$hyper_threshold |
          all_dmrs_complete$meth.diff <= opt$hypo_threshold

        # Create comprehensive summary
        all_dmrs_summary <- data.frame(
          region_file = reg_label,
          analysis_date = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
          qvalue_threshold_used = opt$qval,
          DMR_ID = all_dmrs_complete$DMR_ID,
          rank_by_qvalue = all_dmrs_complete$rank_by_qvalue,
          rank_by_pvalue = all_dmrs_complete$rank_by_pvalue,
          rank_by_abs_meth_diff = all_dmrs_complete$rank_by_abs_meth_diff,
          scaffold = all_dmrs_complete$chr,
          start = all_dmrs_complete$start,
          end = all_dmrs_complete$end,
          strand = all_dmrs_complete$strand,
          width_bp = all_dmrs_complete$end - all_dmrs_complete$start + 1,
          meth_difference = all_dmrs_complete$meth.diff,
          meth_difference_methylkit_raw = all_dmrs_complete$meth.diff_raw,
          pvalue = all_dmrs_complete$pvalue,
          qvalue = all_dmrs_complete$qvalue,
          significance_category = all_dmrs_complete$significance_category,
          passes_current_qvalue_threshold = all_dmrs_complete$passes_current_threshold,
          passes_meth_diff_threshold = all_dmrs_complete$passes_meth_diff_threshold,
          direction = methylation_direction(all_dmrs_complete$meth.diff),
          positive_class = opt$positive_class,
          reference_class = opt$reference_class,
          abs_meth_difference = abs(all_dmrs_complete$meth.diff),
          stringsAsFactors = FALSE
        )
        if (isTRUE(opt$omnibus)) {
          all_dmrs_summary$dmr_test <- "omnibus"
          all_dmrs_summary$omnibus_df <- all_dmrs_complete$omnibus_df
          all_dmrs_summary$n_groups_tested <- all_dmrs_complete$n_groups_tested
        }

        # Sort by q-value (most significant first)
        all_dmrs_summary <- all_dmrs_summary[order(all_dmrs_summary$qvalue, -all_dmrs_summary$abs_meth_difference), ]

        # Save complete DMR dataset to organized directory
        all_dmrs_file <- file.path(
          region_store(opt$output_dir, reg_label),
          paste0("ALL_DMRs_complete_dataset_", reg_label, ".csv")
        )
        write.csv(all_dmrs_summary, all_dmrs_file, row.names = FALSE)

        # Generate Genome-Wide Manhattan Plot (wrapped in tryCatch to prevent crashes)
        tryCatch(
          {
            manhattan_formats <- as.character(opt$plot_format)
            if (length(manhattan_formats) == 1L && !is.na(manhattan_formats) && manhattan_formats == "all") {
              manhattan_formats <- c("png", "jpeg", "svg")
            } else {
              manhattan_formats <- trimws(unlist(strsplit(manhattan_formats, ",")))
            }
            generate_dmr_manhattan(all_dmrs_file, region_plots(opt$output_dir, reg_label), plot_formats = manhattan_formats)
          },
          error = function(e) {
            log_msg(paste("[WARN] Manhattan plot generation failed:", e$message))
            log_msg("[WARN] Continuing with ML training despite plot error...")
          }
        )

        log_file_operation(
          "Saved complete DMR dataset", all_dmrs_file,
          paste(nrow(all_dmrs_summary), "total DMRs")
        )

        log_analysis_step(
          "DMR dataset statistics",
          paste(
            "Total:", nrow(all_dmrs_summary),
            "| Pass q-val:", sum(all_dmrs_summary$passes_current_qvalue_threshold),
            "| Pass meth-diff:", sum(all_dmrs_summary$passes_meth_diff_threshold)
          )
        )

        # Clustering analysis (if enabled)
        clustering_results <- NULL
        if (opt$perform_clustering && nrow(dmrs) >= 3) {
          clustering_results <- perform_dmr_clustering(
            X_all_dmrs, dmrs, treatment_info,
            file.path(region_plots(opt$output_dir, reg_label), "clustering"), reg_label
          )

          if (!is.null(clustering_results)) {
            dmrs <- clustering_results$dmrs_with_clusters
            log_analysis_step("DMR clustering complete", "Cluster assignments added")
          }
        }
      } # End of if (!goto_ml_training) block

      # Machine learning for each marker set - TRAIN FIRST, CHECK ACCURACY, THEN SAVE/PLOT

      # Either we just loaded precomputed data (force_ml) or we calculated it fresh
      # In both cases, we now have X_all_dmrs and dmrs ready for ML

      if (goto_ml_training) {
        log_msg("[START] Skipping to ML training using precomputed data")
      } else {
        log_msg("[START] Proceeding to ML training using freshly calculated data")
      }

      # Create ml_data before the marker loop
      log_msg("[SETUP] Creating ml_data object for machine learning...")

      X_all_dmrs <- stamp_sample_ids(as.data.frame(X_all_dmrs))
      y <- labels_for_samples(rownames(X_all_dmrs), nrow(X_all_dmrs))

      # ===== FILTER TO KEEP ONLY SELECTED GROUPS =====
      log_msg(paste("[FILTER] Initial sample count:", length(y)))
      log_msg(paste("[FILTER] Class distribution:", paste(table(y), collapse = ", ")))

      # If user specified specific groups via --group_names, filter to those
      if (!is.null(opt$group_names) && opt$group_names != "") {
        selected_groups <- trimws(strsplit(opt$group_names, ",")[[1]])
        log_msg(paste("[FILTER] Filtering to selected groups:", paste(selected_groups, collapse = ", ")))

        keep_indices <- y %in% selected_groups
        X_all_dmrs <- X_all_dmrs[keep_indices, , drop = FALSE]
        y <- y[keep_indices]
        y <- droplevels(y)

        log_msg(paste("[OK] After group filtering:", length(y), "samples"))
        log_msg(paste("[OK] Groups:", paste(levels(y), collapse = ", ")))
        log_msg(paste("[OK] Distribution:", paste(table(y), collapse = ", ")))
      }

      # CRITICAL: Remove filtered classes from ml_data BEFORE entering marker loop
      if (exists("insufficient_classes") && length(insufficient_classes) > 0) {
        log_msg(paste("[FIX] Removing filtered classes from ml_data:", paste(insufficient_classes, collapse = ", ")))

        # Filter X_all_dmrs to match
        keep_indices <- !y %in% insufficient_classes
        X_all_dmrs <- X_all_dmrs[keep_indices, , drop = FALSE]
        y <- y[keep_indices]
        y <- droplevels(y) # Remove unused factor levels

        log_msg(paste("[OK] Final ml_data after filtering:", length(y), "samples in", length(levels(y)), "classes"))
      }

      if (length(y) != nrow(X_all_dmrs)) {
        log_error(paste(
          "Treatment length mismatch - X_all_dmrs has", nrow(X_all_dmrs),
          "samples but y has", length(y), "labels"
        ))
        next # Skip this region
      }

      sample_ids <- rownames(X_all_dmrs)
      ml_data <- as.data.frame(bind_cols(X_all_dmrs, label = y))
      if (!is.null(sample_ids) && length(sample_ids) == nrow(ml_data)) {
        rownames(ml_data) <- sample_ids
      }

      log_msg("===== DEBUG: ml_data after creation =====")
      log_msg(paste("Dimensions:", nrow(ml_data), "x", ncol(ml_data)))
      log_msg(paste("Classes:", paste(table(ml_data$label), collapse = ", ")))

      # Check for NA rows
      na_per_row <- rowSums(is.na(ml_data[, -ncol(ml_data)]))
      log_msg(paste("Samples with ANY NAs:", sum(na_per_row > 0)))

      # Check NA distribution by class
      for (class_name in levels(ml_data$label)) {
        class_rows <- ml_data$label == class_name
        class_na_rows <- na_per_row[class_rows]
        log_msg(paste(
          "  Class", class_name, "- Total:", sum(class_rows),
          "| With NAs:", sum(class_na_rows > 0)
        ))
      }
      log_msg("=========================================")

      # Verify it was created
      if (!exists("ml_data") || is.null(ml_data) || nrow(ml_data) == 0) {
        log_error("Failed to create ml_data object - skipping this region")
        next
      }

      log_msg(paste("[OK] Created ml_data:", nrow(ml_data), "samples x", ncol(ml_data), "columns"))
      log_msg(paste("[DATA] Class distribution:", paste(table(ml_data$label), collapse = ", ")))

      # Remove rows with NA labels
      ml_data <- ml_data[!is.na(ml_data$label), ]
      ml_data$label <- droplevels(ml_data$label)

      log_msg(paste("[OK] ml_data ready for ML training"))

      # Machine learning for each marker set - TRAIN FIRST, CHECK ACCURACY, THEN SAVE/PLOT
      model_results_for_region <- list()

      for (marker_idx in seq_along(marker_seq_region)) {
        n_markers <- marker_seq_region[marker_idx]
        console_status_set(paste("preparing", n_markers, "markers for", console_window_note(reg_label)), paint = FALSE)
        console_stage_set(
          "markers", marker_idx, length(marker_seq_region),
          paste(n_markers, "DMRs"), paint = FALSE
        )
        console_stage_set("models", 0, 0, "preparing")

        top_dmrs <- dmrs[1:n_markers, ]

        # Extract features for this marker set from the pre-existing ml_data
        verbose_msg("Extracting feature subset from ml_data...")
        dmr_indices <- 1:n_markers

        # Select only the DMR columns we need (ml_data has all DMRs + label column)
        feature_cols <- colnames(ml_data)[dmr_indices]
        ml_data_subset <- ml_data[, c(feature_cols, "label")]

        # ===== DEBUG: Check ml_data_subset =====
        log_msg(paste("[DEBUG] Marker", n_markers, "- ml_data_subset created"))
        log_msg(paste("  Dimensions:", nrow(ml_data_subset), "x", ncol(ml_data_subset)))
        log_msg(paste("  Classes:", paste(table(ml_data_subset$label), collapse = ", ")))

        # Check for NAs in this subset
        na_check <- sapply(1:nrow(ml_data_subset), function(i) {
          any(is.na(ml_data_subset[i, -ncol(ml_data_subset)]))
        })
        if (any(na_check)) {
          log_msg(paste("  [WARN] Samples with NAs:", sum(na_check)))
          # Show which classes have NAs
          for (class_name in levels(ml_data_subset$label)) {
            class_na <- sum(na_check[ml_data_subset$label == class_name])
            if (class_na > 0) {
              log_msg(paste("    Class", class_name, ":", class_na, "samples with NAs"))
            }
          }
        } else {
          log_msg("  No NAs detected")
        }
        # ===== END DEBUG =====

        # Missing marker values stay in the table. Each training split fills them
        # from its own training animals, and that same value is written onto the held-out animals.
        na_rows <- apply(ml_data_subset[, -ncol(ml_data_subset), drop = FALSE], 1, function(x) any(is.na(x)))
        if (any(na_rows)) {
          log_msg(paste(
            "[DATA]", sum(na_rows), "samples have a missing value among", n_markers,
            "markers. The gap is filled from the training animals after the split."
          ))
        }

        verbose_msg(paste(
          "Feature subset:", nrow(ml_data_subset), "samples x",
          (ncol(ml_data_subset) - 1), "features"
        ))
        verbose_msg(paste("Class distribution:", paste(table(ml_data_subset$label), collapse = ", ")))

        # Create X matrix for this marker set
        X <- ml_data_subset[, -ncol(ml_data_subset)]

        verbose_msg(paste("Dataset created:", nrow(ml_data_subset), "samples x", ncol(ml_data_subset), "columns"))

        # Get current treatment labels
        current_treatment <- ml_data_subset$label

        # CRITICAL: Create train/test split HERE for this specific marker set
        verbose_msg(paste("Applying stratified train/test split: test_ratio =", opt$test_ratio))

        set.seed(123)

        # Check for very small classes (< 4 samples)
        class_counts <- table(ml_data_subset$label)

        # ============== ADDITIONAL MARKER PROCESSING ==============
        insufficient_classes <- character(0)
        for (class_name in names(class_counts)) {
          n_samples <- class_counts[class_name]
          expected_train <- floor(n_samples * (1 - opt$test_ratio))
          expected_test <- ceiling(n_samples * opt$test_ratio)

          if (expected_train < 1 || expected_test < 1) {
            insufficient_classes <- c(insufficient_classes, class_name)
            log_msg(paste(
              "[WARN] Class", class_name, ":", n_samples, "samples ->",
              expected_train, "train +", expected_test, "test (insufficient)"
            ))
          } else {
            log_msg(paste(
              "[OK] Class", class_name, ":", n_samples, "samples ->",
              expected_train, "train +", expected_test, "test"
            ))
          }
        }

        if (length(insufficient_classes) > 0) {
          log_msg(paste(
            "[WARN] Removing classes with insufficient samples for train/test split:",
            paste(insufficient_classes, collapse = ", ")
          ))

          # Filter ml_data_subset, not ml_data!
          ml_data_subset <- ml_data_subset[!ml_data_subset$label %in% insufficient_classes, ]
          ml_data_subset$label <- droplevels(ml_data_subset$label)

          # Verify we still have enough classes
          remaining_classes <- levels(ml_data_subset$label)
          if (length(remaining_classes) < 2) {
            log_msg("[ERROR] Not enough classes remaining after filtering - skipping this marker count")
            next # Skip to next marker count
          }

          log_msg(paste(
            "[OK] Proceeding with", length(remaining_classes), "classes:",
            paste(remaining_classes, collapse = ", ")
          ))
          log_msg(paste("   Class distribution:", paste(table(ml_data_subset$label), collapse = " / ")))
        }

        class_counts <- table(ml_data_subset$label)
        small_classes <- names(class_counts[class_counts < 4])

        if (length(small_classes) > 0) {
          log_msg(paste("[WARN] Small classes detected:", paste(small_classes, "=", class_counts[small_classes], collapse = ", ")))
          log_msg("   Using manual stratified split to ensure all classes in both sets")

          # Manual stratified split for small classes
          train_indices <- c()
          test_indices <- c()

          for (class_name in levels(ml_data_subset$label)) {
            class_idx <- which(ml_data_subset$label == class_name)
            n_class <- length(class_idx)

            n_train <- max(1, floor(n_class * train_ratio))
            n_test <- n_class - n_train

            # Ensure at least 1 in each split
            if (n_train < 1) n_train <- 1
            if (n_test < 1) n_test <- 1

            # Randomly sample within class
            set.seed(123 + match(class_name, levels(ml_data_subset$label)))
            train_class_idx <- sample(class_idx, n_train)
            test_class_idx <- setdiff(class_idx, train_class_idx)

            train_indices <- c(train_indices, train_class_idx)
            test_indices <- c(test_indices, test_class_idx)

            log_msg(paste(
              "   ", class_name, ":", length(train_class_idx), "train +",
              length(test_class_idx), "test"
            ))
          }

          train_data <- ml_data_subset[train_indices, ]
          test_data <- ml_data_subset[test_indices, ]
        } else {
          # Standard createDataPartition for larger classes
          train_indices <- createDataPartition(
            ml_data_subset$label,
            p = train_ratio,
            list = FALSE,
            times = 1
          )

          train_data <- ml_data_subset[train_indices, ]
          test_data <- ml_data_subset[-train_indices, ]
        }

        imputed_split <- impute_from_training(train_data, test_data)
        train_data <- imputed_split$train
        test_data <- imputed_split$test
        train_feature_medians <- imputed_split$medians
        split_unmatched <- character(0)

        if (!is.null(predefined_assignments)) {
          verbose_msg("Applying predefined train/test split from Excel file...")
          sample_names <- rownames(ml_data_subset)
          if (is.null(sample_names)) {
            sample_names <- paste0("sample_", 1:nrow(ml_data_subset))
            rownames(ml_data_subset) <- sample_names
          }
          split_result <- apply_predefined_split(ml_data_subset, predefined_assignments, sample_names, output_dirs)
          train_data <- split_result$train_data
          test_data <- split_result$test_data
          imputed_predef <- impute_from_training(train_data, test_data)
          train_data <- imputed_predef$train
          test_data <- imputed_predef$test
          train_feature_medians <- imputed_predef$medians
          split_unmatched <- split_result$unmatched_samples
          log_msg("[DATA] Predefined split applied before the train and test files are written:")
          log_msg(paste("   Matched samples:", split_result$matched_samples, "of", nrow(ml_data_subset)))
          log_msg(paste("   Training set:", nrow(train_data), "samples"))
          log_msg(paste("   Test set:", nrow(test_data), "samples"))
          if (length(split_result$unmatched_samples) > 0) {
            log_msg(paste("   Unmatched samples:", length(split_result$unmatched_samples), "(excluded)"))
          }
        }

        verbose_msg(paste("Training set:", nrow(train_data), "samples (", round(train_ratio * 100), "%)", sep = ""))
        verbose_msg(paste("Test set:", nrow(test_data), "samples (", round(opt$test_ratio * 100), "%)", sep = ""))


        # =========================================================================
        # BULLETPROOF TRAIN/TEST DATASET EXPORT WITH VALIDATION
        # =========================================================================
        log_msg("[VALIDATION] Exporting and validating train/test datasets...")

        # Create export directory
        traintest_export_dir <- file.path(output_dirs$train_test_splits)
        dir.create(traintest_export_dir, recursive = TRUE, showWarnings = FALSE)

        # STEP 1: Add unique identifiers to track samples
        train_data$INTERNAL_ROW_ID <- paste0("TRAIN_", rownames(train_data))
        test_data$INTERNAL_ROW_ID <- paste0("TEST_", rownames(test_data))

        # STEP 2: Export COMPLETE datasets (all features + labels + IDs)
        train_export_file <- file.path(
          traintest_export_dir,
          paste0("TRAIN_dataset_", reg_label, "_", n_markers, "markers.csv")
        )
        test_export_file <- file.path(
          traintest_export_dir,
          paste0("TEST_dataset_", reg_label, "_", n_markers, "markers.csv")
        )

        # Export with all information
        write.csv(train_data, train_export_file, row.names = TRUE)
        write.csv(test_data, test_export_file, row.names = TRUE)

        log_file_operation(
          "Exported TRAIN dataset", train_export_file,
          paste(nrow(train_data), "samples x", ncol(train_data), "features")
        )
        log_file_operation(
          "Exported TEST dataset", test_export_file,
          paste(nrow(test_data), "samples x", ncol(test_data), "features")
        )

        # STEP 3: CRITICAL VALIDATION CHECKS
        validation_passed <- TRUE
        validation_log <- character()

        # Check 1: No sample overlap between train and test (compare raw sample rownames)
        train_ids <- rownames(train_data)
        test_ids <- rownames(test_data)
        overlapping_ids <- intersect(train_ids, test_ids)

        if (length(overlapping_ids) > 0) {
          validation_passed <- FALSE
          error_msg <- paste(
            "CRITICAL ERROR: Found", length(overlapping_ids),
            "samples in BOTH train and test sets!"
          )
          log_error(error_msg, "DATA LEAKAGE DETECTED")
          validation_log <- c(validation_log, error_msg)
          validation_log <- c(validation_log, paste(
            "Overlapping IDs:",
            paste(head(overlapping_ids, 10), collapse = ", ")
          ))
        } else {
          success_msg <- paste("[PASS] VALIDATION PASSED: Zero overlap between train and test sets")
          log_msg(success_msg)
          validation_log <- c(validation_log, success_msg)
        }

        # Check 2: All samples accounted for
        total_samples <- nrow(ml_data_subset)
        train_count <- nrow(train_data)
        test_count <- nrow(test_data)

        n_unmatched <- if (exists("split_unmatched")) length(split_unmatched) else 0L
        if ((train_count + test_count + n_unmatched) != total_samples) {
          validation_passed <- FALSE
          error_msg <- paste(
            "CRITICAL ERROR: Sample count mismatch!",
            "Original:", total_samples,
            "Train:", train_count,
            "Test:", test_count,
            "Unmatched:", n_unmatched,
            "Total:", train_count + test_count + n_unmatched
          )
          log_error(error_msg, "SAMPLE COUNT MISMATCH")
          validation_log <- c(validation_log, error_msg)
        } else if (n_unmatched > 0) {
          success_msg <- paste(
            "[PASS] VALIDATION PASSED:", train_count, "train +", test_count, "test.",
            n_unmatched, "unmatched samples stay out of both sets."
          )
          log_msg(success_msg)
          validation_log <- c(validation_log, success_msg)
        } else {
          success_msg <- paste(
            "[PASS] VALIDATION PASSED: All", total_samples, "samples accounted for",
            "(", train_count, "train +", test_count, "test )"
          )
          log_msg(success_msg)
          validation_log <- c(validation_log, success_msg)
        }

        # Check 3: Feature consistency
        train_features <- setdiff(colnames(train_data), c("label", "INTERNAL_ROW_ID"))
        test_features <- setdiff(colnames(test_data), c("label", "INTERNAL_ROW_ID"))

        if (!identical(train_features, test_features)) {
          validation_passed <- FALSE
          error_msg <- "CRITICAL ERROR: Train and test have different features!"
          log_error(error_msg, "FEATURE MISMATCH")
          validation_log <- c(validation_log, error_msg)
        } else {
          success_msg <- paste(
            "[PASS] VALIDATION PASSED: Train and test have identical",
            length(train_features), "features"
          )
          log_msg(success_msg)
          validation_log <- c(validation_log, success_msg)
        }

        # Check 4: Class distribution
        train_class_dist <- table(train_data$label)
        test_class_dist <- table(test_data$label)

        class_check_msg <- paste("[PASS] Train classes:", paste(names(train_class_dist), "=",
          train_class_dist,
          collapse = ", "
        ))
        log_msg(class_check_msg)
        validation_log <- c(validation_log, class_check_msg)

        class_check_msg <- paste("[PASS] Test classes:", paste(names(test_class_dist), "=",
          test_class_dist,
          collapse = ", "
        ))
        log_msg(class_check_msg)
        validation_log <- c(validation_log, class_check_msg)

        # Check 5: No duplicate rows within each set
        train_duplicates <- sum(duplicated(train_data[, train_features]))
        test_duplicates <- sum(duplicated(test_data[, test_features]))

        if (train_duplicates > 0 || test_duplicates > 0) {
          warning_msg <- paste(
            "[NOTE] Identical marker values, not repeated animals. Train:",
            train_duplicates, "Test:", test_duplicates,
            ". With few markers two samples can share the same percentages."
          )
          log_msg(warning_msg)
          validation_log <- c(validation_log, warning_msg)
        } else {
          success_msg <- "[PASS] VALIDATION PASSED: No duplicate samples in train or test"
          log_msg(success_msg)
          validation_log <- c(validation_log, success_msg)
        }

        # STEP 4: Save validation report
        validation_report_file <- file.path(
          traintest_export_dir,
          paste0("VALIDATION_", reg_label, "_", n_markers, "markers.txt")
        )

        validation_report <- c(
          paste(rep("=", 80), collapse = ""),
          "TRAIN/TEST SPLIT VALIDATION REPORT",
          paste(rep("=", 80), collapse = ""),
          paste("Region:", reg_label),
          paste("Markers:", n_markers),
          paste("Timestamp:", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
          "",
          "DATASET SUMMARY:",
          paste("  Original samples:", total_samples),
          paste("  Training samples:", train_count, paste0("(", round(100 * train_count / total_samples, 1), "%)")),
          paste("  Test samples:", test_count, paste0("(", round(100 * test_count / total_samples, 1), "%)")),
          paste("  Features per sample:", length(train_features)),
          "",
          "SAMPLE IDENTIFIERS:",
          "  Training set IDs:",
          paste("   ", head(train_ids, 10)),
          if (length(train_ids) > 10) paste("    ... and", length(train_ids) - 10, "more"),
          "",
          "  Test set IDs:",
          paste("   ", head(test_ids, 10)),
          if (length(test_ids) > 10) paste("    ... and", length(test_ids) - 10, "more"),
          "",
          "VALIDATION RESULTS:",
          validation_log,
          "",
          if (validation_passed) {
            c(
              "", paste(rep("=", 80), collapse = ""),
              "[PASS][PASS][PASS] ALL VALIDATION CHECKS PASSED [PASS][PASS][PASS]",
              "This split is SAFE to use for model training.",
              paste(rep("=", 80), collapse = "")
            )
          } else {
            c(
              "", paste(rep("=", 80), collapse = ""),
              "[FAIL][FAIL][FAIL] VALIDATION FAILED - DATA LEAKAGE DETECTED [FAIL][FAIL][FAIL]",
              "DO NOT USE THIS SPLIT FOR MODEL TRAINING!",
              paste(rep("=", 80), collapse = "")
            )
          },
          "",
          "FILES EXPORTED:",
          paste("  Training data:", basename(train_export_file)),
          paste("  Test data:", basename(test_export_file)),
          paste("  Validation report:", basename(validation_report_file)),
          "",
          paste(rep("=", 80), collapse = "")
        )

        writeLines(validation_report, validation_report_file)
        log_file_operation("Saved validation report", validation_report_file)

        # STEP 5: STOP EXECUTION IF VALIDATION FAILED
        if (!validation_passed) {
          stop(paste(
            "CRITICAL ERROR: Train/test split validation FAILED for", reg_label,
            "with", n_markers, "markers. Check validation report:",
            validation_report_file
          ))
        }

        # STEP 6: Remove INTERNAL_ROW_ID before training (but keep in exported files)
        train_data$INTERNAL_ROW_ID <- NULL
        test_data$INTERNAL_ROW_ID <- NULL

        log_msg("[OK] Train/test datasets exported and validated successfully!")

        # Simple sanity check - just verify we have data
        if (nrow(train_data) < 2 || nrow(test_data) < 1) {
          log_msg("[ERROR] Invalid train/test split - insufficient samples")
          next
        }

        log_msg(paste(
          "[OK] Ready for ML training:",
          nrow(train_data), "train +", nrow(test_data), "test"
        ))

        # =========================================================================

        # CRITICAL: Verify positive class is valid for ROC curves
        if (!opt$positive_class %in% levels(ml_data$label) || !opt$reference_class %in% levels(ml_data$label)) {
          stop(paste(
            "[ERROR] --positive_class", opt$positive_class, "or --reference_class", opt$reference_class,
            "is not among the groups used for the models.",
            "Available:", paste(levels(ml_data$label), collapse = ", ")
          ))
        }
        log_msg(paste("[TARGET] Positive class for ROC curves:", opt$positive_class))
        log_msg(paste("[TARGET] Reference class for ROC curves:", opt$reference_class))

        # Note: ML on small sample sizes (< 10) may result in instability
        if (nrow(ml_data) < 10) {
          log_msg("[WARN] Proceeding with ML on < 10 total samples. Results may be unstable.")
        }

        # Missing marker values stay. Each training split fills them from its own
        # training animals. Dropping the row here would remove that animal from
        # every later marker count as well.
        feature_only <- ml_data[, setdiff(names(ml_data), "label"), drop = FALSE]
        na_feature_rows <- apply(feature_only, 1, function(x) any(is.na(x)))
        if (any(na_feature_rows)) {
          log_msg(paste(
            "[DATA]", sum(na_feature_rows),
            "samples have a missing marker somewhere in the full matrix. They stay in the data."
          ))
        }

        # Ensure label is a factor with no NAs
        ml_data$label <- droplevels(ml_data$label)
        if (any(is.na(ml_data$label))) {
          log_msg("[WARN] Removing samples with NA labels")
          ml_data <- ml_data[!is.na(ml_data$label), ]

          # Verify again
          if (length(levels(ml_data$label)) < 2) {
            log_msg("[ERROR] Lost classes after NA label removal")
            next
          }
        }

        # Verify we still have enough samples
        if (nrow(ml_data) < 10) {
          log_msg("[WARN] Proceeding with ML on < 10 samples.")
        }

        class_table <- table(ml_data_subset$label)
        # Class balance validation
        log_msg(paste("DEBUG: Class table details:"))
        for (i in 1:length(class_table)) {
          log_msg(paste("   Class", names(class_table)[i], ":", class_table[i], "samples"))
        }
        min_class_size <- min(class_table)

        log_msg(paste("DEBUG: Min class size calculated as:", min_class_size))
        log_msg(paste("DEBUG: ml_data dimensions:", nrow(ml_data), "rows x", ncol(ml_data), "columns"))
        log_msg(paste("DEBUG: Label levels:", paste(levels(ml_data$label), collapse = ", ")))
        min_class_size <- min(class_table)
        if (min_class_size < 2) {
          log_msg("[WARN] Some classes have fewer than 2 samples - skipping")
          next
        }

        # Check if we have enough samples for SVM (needs at least 4 per class)
        current_model_list <- model_list
        if ("svm" %in% current_model_list && min_class_size < 4) {
          log_msg("[WARN] Removing SVM from model list - needs at least 4 samples per class")
          current_model_list <- current_model_list[current_model_list != "svm"]
          if (length(current_model_list) == 0) {
            log_msg("[WARN] No suitable models for this dataset size")
            next
          }
        }

        # Save train/test split for validation
        split_record_file <- file.path(
          output_dirs$train_test_splits,
          paste0("split_", reg_label, "_", n_markers, "markers.csv")
        )

        in_train <- rownames(ml_data_subset) %in% rownames(train_data)
        in_test <- rownames(ml_data_subset) %in% rownames(test_data)
        split_assignment <- ifelse(in_train, "train", ifelse(in_test, "test", "unmatched"))
        if (exists("split_unmatched") && length(split_unmatched) > 0) {
          split_assignment[rownames(ml_data_subset) %in% split_unmatched] <- "unmatched"
        }
        split_record <- data.frame(
          sample_id = rownames(ml_data_subset),
          actual_class = ml_data_subset$label,
          split_assignment = split_assignment,
          marker_count = n_markers,
          stringsAsFactors = FALSE
        )

        write.csv(split_record, split_record_file, row.names = FALSE)
        log_file_operation(
          "Saved train/test split", split_record_file,
          paste(nrow(train_data), "train /", nrow(test_data), "test")
        )

        imputed_holdout <- impute_from_training(train_data, test_data)
        train_data <- imputed_holdout$train
        test_data <- imputed_holdout$test
        train_feature_medians <- imputed_holdout$medians
        log_msg("[DATA] Missing marker values in the saved model were filled from the training animals only")

        # Set up cross-validation with reproducibility control
        train_cv_folds <- cv_fold_count(train_data$label)
        if (train_cv_folds < cv_folds) {
          log_msg(paste(
            "[CV] This training split uses", train_cv_folds, "folds.",
            "The smallest class has", min(table(train_data$label)), "animals."
          ))
        }
        if (opt$reproducible) {
          ctrl <- trainControl(
            method = "repeatedcv",
            number = train_cv_folds,
            repeats = 3,
            verboseIter = FALSE,
            classProbs = TRUE,
            allowParallel = FALSE
          )
        } else {
          ctrl <- trainControl(
            method = "repeatedcv",
            number = train_cv_folds,
            repeats = 3,
            verboseIter = FALSE,
            classProbs = TRUE,
            allowParallel = FALSE
          )
        }
        metric <- "Accuracy"

        noleak_ready <- FALSE
        if (isTRUE(opt$no_leakage) && opt$cv_repeats > 0) {
          console_stage_set("models", 0, length(current_model_list), "leakage check", paint = FALSE)
          noleak_ready <- isTRUE(tryCatch(
            console_busy(
              noleakage_prepare(ml_data_subset, n_markers, dmrs),
              status = paste("leakage check for", n_markers, "markers")
            ),
            error = function(e) {
              log_msg(paste("[NOLEAK] Check setup failed:", e$message))
              FALSE
            }
          ))
        }

        marker_results <- list()
        max_accuracy <- 0

        for (model_idx in seq_along(current_model_list)) {
          model_name <- current_model_list[model_idx]
          console_stage_set(
            "models", model_idx, length(current_model_list),
            paste("training", model_name), paint = FALSE
          )
          console_status <<- paste("training", model_name, "with", n_markers, "markers")
          console_hb_wanted <<- FALSE
          console_paint(force = TRUE)
          console_hb_wanted <<- TRUE
          console_heartbeat_start()

          if (!(model_name %in% names(model_specs))) {
            console_heartbeat_stop()
            console_hb_wanted <<- FALSE
            log_msg(paste("[ERROR] Unknown model:", model_name))
            next
          }

          model_start <- Sys.time()

          tryCatch(
            {
              on.exit({
                console_heartbeat_stop()
                console_hb_wanted <<- FALSE
              }, add = TRUE)
              # SUPPRESS ALL MODEL OUTPUT to prevent progress bar breaks

              # Model-specific configurations
              if (model_name == "svm") {
                # SVM-specific setup - adaptive for 2 or 3+ classes
                n_classes <- length(levels(train_data$label))

                if (n_classes == 2) {
                  svm_ctrl <- trainControl(
                    method = "cv", number = train_cv_folds,
                    classProbs = TRUE, summaryFunction = twoClassSummary,
                    savePredictions = "final", allowParallel = FALSE,
                    verboseIter = FALSE # CRITICAL: Suppress verbose output
                  )
                  svm_metric <- "ROC"
                } else {
                  svm_ctrl <- trainControl(
                    method = "cv", number = train_cv_folds,
                    classProbs = TRUE, summaryFunction = multiClassSummary,
                    savePredictions = "final", allowParallel = FALSE,
                    verboseIter = FALSE # CRITICAL: Suppress verbose output
                  )
                  svm_metric <- "Accuracy"
                }

                svm_grid <- expand.grid(sigma = c(0.01, 0.1), C = c(0.1, 1))

                model_fit <- train_svm_radial(train_data, svm_ctrl, svm_grid, svm_metric)
              } else if (model_name == "xgboost") {
                # XGBoost - suppress output
                xgb_ctrl <- trainControl(
                  method = "cv", number = train_cv_folds,
                  classProbs = TRUE, summaryFunction = multiClassSummary,
                  savePredictions = "final", allowParallel = FALSE,
                  verboseIter = FALSE # CRITICAL
                )

                xgb_grid <- expand.grid(
                  nrounds = c(50, 100), max_depth = c(3, 6),
                  eta = 0.1, gamma = 0, colsample_bytree = 1,
                  min_child_weight = 1, subsample = 1
                )

                model_fit <- train_quietly(
                  label ~ .,
                  data = train_data,
                  method = model_specs[[model_name]],
                  trControl = xgb_ctrl, tuneGrid = xgb_grid,
                  metric = "Accuracy", verbose = 0, nthread = 1
                )
              } else if (model_name == "nb") {
                # Naive Bayes
                if (isTRUE(opt$reproducible)) set.seed(7)
                Grid <- expand.grid(usekernel = TRUE, adjust = 1, fL = c(0.2, 0.5, 0.8))
                model_fit <- train_quietly(
                  label ~ .,
                  data = train_data,
                  method = "nb", metric = metric,
                  trControl = ctrl, tuneGrid = Grid
                )
              } else if (model_name == "logreg") {
                # Logistic Regression
                model_fit <- train_quietly(
                  label ~ .,
                  data = train_data,
                  method = model_specs[[model_name]],
                  trControl = ctrl, family = "binomial",
                  metric = "Accuracy", verbose = FALSE
                )
              } else if (model_name == "nnet") {
                # Neural Network - special handling for trace parameter
                nnet_grid <- expand.grid(size = c(3, 5), decay = c(0, 0.1))

                # Create a special control that passes trace = FALSE through to nnet
                ctrl_nnet <- trainControl(
                  method = "cv",
                  number = train_cv_folds,
                  classProbs = TRUE,
                  allowParallel = FALSE,
                  verboseIter = FALSE
                )

                model_fit <- train_quietly(
                  label ~ .,
                  data = train_data,
                  method = "nnet",
                  trControl = ctrl_nnet,
                  tuneGrid = nnet_grid,
                  preProcess = c("center", "scale"),
                  metric = "Accuracy",
                  trace = FALSE,
                  linout = FALSE,
                  maxit = 100
                )
              } else if (model_name == "ranger") {
                # Ranger (Fast Random Forest)
                n_features <- ncol(train_data) - 1
                max_mtry <- n_features
                mtry_values <- unique(sort(c(
                  max(1, floor(sqrt(n_features))),
                  max(1, floor(n_features / 3)),
                  max(1, floor(n_features / 2))
                )))
                mtry_values <- mtry_values[mtry_values <= max_mtry]

                ranger_grid <- expand.grid(
                  mtry = mtry_values,
                  splitrule = c("gini", "extratrees"),
                  min.node.size = c(1, 5)
                )

                model_fit <- train_quietly(
                  label ~ .,
                  data = train_data,
                  method = "ranger", trControl = ctrl,
                  tuneGrid = ranger_grid, metric = "Accuracy",
                  verbose = FALSE, importance = "impurity",
                  num.threads = 1
                )
              } else if (model_name == "glmnet") {
                # Glmnet
                if (opt$reproducible) {
                  set.seed(123)
                  n_seeds <- as.integer(train_cv_folds) * 3L + 1L
                  seeds <- vector(mode = "list", length = n_seeds)
                  for (i in seq_len(n_seeds - 1L)) seeds[[i]] <- sample.int(1000, 100)
                  seeds[[n_seeds]] <- sample.int(1000, 1)

                  ctrl_reproducible <- trainControl(
                    method = "repeatedcv", number = train_cv_folds, repeats = 3,
                    classProbs = TRUE, summaryFunction = defaultSummary,
                    savePredictions = "none", seeds = seeds,
                    allowParallel = FALSE, verboseIter = FALSE # CRITICAL
                  )

                  set.seed(123)
                  model_fit <- train_quietly(
                    label ~ .,
                    data = train_data,
                    method = "glmnet", trControl = ctrl_reproducible,
                    preProcess = c("center", "scale"),
                    metric = "Accuracy", tuneLength = 10,
                    verbose = FALSE, allowParallel = FALSE
                  )
                } else {
                  set.seed(123)
                  ctrl_fast <- trainControl(
                    method = "repeatedcv", number = train_cv_folds, repeats = 3,
                    classProbs = TRUE, allowParallel = FALSE,
                    verboseIter = FALSE # CRITICAL
                  )

                  model_fit <- train_quietly(
                    label ~ .,
                    data = train_data,
                    method = "glmnet", trControl = ctrl_fast,
                    preProcess = c("center", "scale"),
                    metric = "Accuracy", tuneLength = 10,
                    verbose = FALSE
                  )
                }
              } else {
                # Default training for other models
                if (model_name %in% c("knn", "lda")) {
                  model_fit <- train_quietly(
                    label ~ .,
                    data = train_data,
                    method = model_specs[[model_name]],
                    trControl = ctrl,
                    preProcess = c("center", "scale", "zv"),
                    metric = "Accuracy", tuneLength = 3
                  )
                } else {
                  model_fit <- train_quietly(
                    label ~ .,
                    data = train_data,
                    method = model_specs[[model_name]],
                    trControl = ctrl,
                    preProcess = c("center", "scale", "zv"),
                    metric = "Accuracy", tuneLength = 3,
                    verbose = FALSE
                  )
                }
              }

              # Make predictions
              pred_class <- predict(model_fit, test_data)
              pred_prob <- predict(model_fit, test_data, type = "prob")
              actual_labels <- test_data$label

              # ADD THESE LINES:
              classes <- levels(actual_labels)
              n_classes <- length(classes)

              # Calculate basic accuracy
              accuracy <- sum(pred_class == actual_labels) / length(actual_labels)

              model_end <- Sys.time()
              model_time <- round(as.numeric(model_end - model_start, units = "secs"))

              # Store results
              marker_results[[model_name]] <- list(
                model_fit = model_fit,
                pred_class = pred_class,
                pred_prob = pred_prob,
                actual_labels = actual_labels,
                accuracy = accuracy,
                model_time = model_time,
                current_dmrs = top_dmrs,
                current_methylation_matrix = X
              )

              max_accuracy <- max(max_accuracy, accuracy)

              # LOG COMPLETION
              log_msg(paste("[COMPLETE]", model_name, "finished in", model_time, "seconds | Acc:", round(accuracy, 3)))
              console_heartbeat_stop()
              console_hb_wanted <<- FALSE
              console_results_update(model_name, n_markers, accuracy, window = reg_label, saved = FALSE)
              console_stage_set(
                "models", model_idx, length(current_model_list),
                paste(model_name, sprintf("%.2f", accuracy))
              )
            },
            error = function(e) {
              console_heartbeat_stop()
              console_hb_wanted <<- FALSE
              log_msg(paste0("[ERROR] ", model_name, " with ", n_markers, " markers failed to train: ", conditionMessage(e)))
              console_stage_set(
                "models", model_idx, length(current_model_list),
                paste(model_name, "failed")
              )
            }
          )
        }

        if (length(marker_results) > 0) {
          run_bits <- vapply(names(marker_results), function(nm) {
            sprintf("%s %.3f", nm, marker_results[[nm]]$accuracy)
          }, character(1))
          log_msg(paste0("[RUN] ", n_markers, " markers | ", paste(run_bits, collapse = ", ")))
          log_msg(paste("[DATA] Results for", n_markers, "markers:"))
          for (model_name in names(marker_results)) {
            result <- marker_results[[model_name]]
            status_icon <- if (result$accuracy >= opt$min_accuracy) "[OK]" else "[BELOW]"
            log_msg(sprintf(
              "   %s %s: Acc=%.3f (Time=%ds)",
              status_icon, model_name, result$accuracy, result$model_time
            ))
          }
        }

        # STEP 2: Check if ANY model meets accuracy threshold
        if (max_accuracy >= opt$min_accuracy) {
          log_msg(paste(
            "[SUCCESS] At least one model achieved accuracy >=", opt$min_accuracy,
            "(best:", round(max_accuracy, 3), ") - saving results and creating plots"
          ))

          # Save results for models that meet threshold
          for (model_name in names(marker_results)) {
            result <- marker_results[[model_name]]

            if (isTRUE(result$accuracy >= opt$min_accuracy)) {
              tryCatch({
              console_status_set(paste("saving", model_name, "with", n_markers, "markers"))
              console_results_update(model_name, n_markers, result$accuracy, window = reg_label, saved = TRUE)
              log_msg(paste("[SAVE] Saving", model_name, "model (accuracy:", round(result$accuracy, 3), ")"))

              # Create model directory first
              model_dir <- file.path(opt$output_dir, reg_label, model_name, paste0("markers_", n_markers))
              dir.create(model_dir, recursive = TRUE, showWarnings = FALSE)
              marker_dirs <- prepare_marker_dirs(model_dir)


              # Safety check: ensure metrics vectors exist and have correct length
              if (!exists("sensitivity") || length(sensitivity) == 0) {
                sensitivity <- rep(0, n_classes)
              }
              if (!exists("specificity") || length(specificity) == 0) {
                specificity <- rep(0, n_classes)
              }
              if (!exists("f1_score") || length(f1_score) == 0) {
                f1_score <- rep(0, n_classes)
              }

              # REPLACE THE ENTIRE METRICS CALCULATION SECTION:
              # Create detailed DMR information FIRST (outside tryCatch)
              # Use actual column names from current_dmrs
              # Create detailed DMR information with error checking
              # Direction and meth_difference_actual copy the signed discovery
              # difference. That is the positive class minus the reference
              # group, the same contrast as the q-value. Other groups are
              # not pooled into a second average.
              group_names_ordered <- if (exists("group_names_final")) {
                group_names_final
              } else if (exists("treatment_processed") && !is.null(treatment_processed$group_names)) {
                treatment_processed$group_names
              } else if (!is.null(opt$group_names)) {
                trimws(strsplit(opt$group_names, ",")[[1]])
              } else {
                levels(ml_data_subset$label)
              }
              pair <- signed_contrast_groups(group_names_ordered, opt$positive_class, opt$reference_class)
              pos_class <- pair$positive
              ref_class <- pair$reference
              signed_diff <- as.numeric(result$current_dmrs$meth.diff[seq_len(n_markers)])
              if (isTRUE(opt$omnibus)) {
                log_msg("[DMR] Marker list uses the omnibus q-value. The difference is the spread across groups, the highest mean minus the lowest.")
                log_msg(paste("[DMR] The classifier case remains", pos_class, "and the named control remains", ref_class))
              } else {
                log_msg(paste("[DMR] Direction and marker difference use", pos_class, "minus", ref_class))
              }
              dir_base <- methylation_direction(signed_diff)
              dmr_directions <- ifelse(
                dir_base %in% c("Hypermethylated", "Hypomethylated"),
                paste0(dir_base, "_in_", pos_class),
                ifelse(is.na(dir_base), "Unknown", dir_base)
              )
              actual_meth_diffs <- signed_diff

              hyper_count <- sum(dmr_directions == paste0("Hypermethylated_in_", pos_class), na.rm = TRUE)
              hypo_count <- sum(dmr_directions == paste0("Hypomethylated_in_", pos_class), na.rm = TRUE)
              any_count <- sum(dmr_directions == "Any_group_difference", na.rm = TRUE)
              if (isTRUE(opt$omnibus)) {
                log_msg(paste("      Any-group windows:", any_count, "DMRs"))
              } else {
                log_msg(paste("      Hypermethylated in", pos_class, ":", hyper_count, "DMRs"))
                log_msg(paste("      Hypomethylated in", pos_class, ":", hypo_count, "DMRs"))
              }

              # Create detailed DMR information FIRST (outside tryCatch)
              detailed_dmr_info <- tryCatch(
                {
                  data.frame(
                    region_file = rep(reg_label, n_markers),
                    model = rep(model_name, n_markers),
                    n_markers = rep(n_markers, n_markers),
                    accuracy = rep(result$accuracy, n_markers),
                    auc = rep(0, n_markers),
                    DMR_rank = 1:n_markers,
                    DMR_ID = result$current_dmrs$DMR_ID[1:n_markers],
                    scaffold = result$current_dmrs$chr[1:n_markers],
                    start = result$current_dmrs$start[1:n_markers],
                    end = result$current_dmrs$end[1:n_markers],
                    width_bp = result$current_dmrs$end[1:n_markers] - result$current_dmrs$start[1:n_markers] + 1,

                    # Both columns are the signed discovery difference:
                    # positive class minus the reference group.
                    meth_difference_raw = signed_diff,
                    meth_difference_actual = actual_meth_diffs,

                    qvalue = result$current_dmrs$qvalue[1:n_markers],
                    pvalue = result$current_dmrs$pvalue[1:n_markers],

                    # Direction from the test that selected the window.
                    direction = dmr_directions,

                    # Add comparison info for transparency
                    positive_class = rep(pos_class, n_markers),
                    negative_class = rep(ref_class, n_markers),
                    dmr_test = rep(if (isTRUE(opt$omnibus)) "omnibus" else "case_versus_reference", n_markers),
                    stringsAsFactors = FALSE
                  )
                },
                error = function(e) {
                  log_warning(paste("Could not create detailed DMR info:", e$message), "DMR info creation")
                  # Return minimal dataframe
                  data.frame(
                    region_file = reg_label,
                    model = model_name,
                    n_markers = n_markers,
                    accuracy = result$accuracy,
                    auc = 0,
                    stringsAsFactors = FALSE
                  )
                }
              )

              # Reset per-iteration positive-class held-out metrics so a tryCatch
              # error below cannot leak stale values from a previous model/region.
              pos_sens_main <- NA_real_
              pos_spec_main <- NA_real_

              # THEN do metrics calculation in tryCatch
              tryCatch(
                {
                  # Calculate additional metrics - WRAPPED IN ERROR HANDLING
                  classes <- levels(result$actual_labels)
                  n_classes <- length(classes)

                  sensitivity <- rep(0, n_classes)
                  specificity <- rep(0, n_classes)
                  precision <- rep(0, n_classes)
                  f1_score <- rep(0, n_classes)
                  names(sensitivity) <- names(specificity) <- names(precision) <- names(f1_score) <- classes

                  for (i in seq_along(classes)) {
                    class_name <- classes[i]

                    tp <- sum(result$pred_class == class_name & result$actual_labels == class_name)
                    tn <- sum(result$pred_class != class_name & result$actual_labels != class_name)
                    fp <- sum(result$pred_class == class_name & result$actual_labels != class_name)
                    fn <- sum(result$pred_class != class_name & result$actual_labels == class_name)

                    sensitivity[i] <- if ((tp + fn) > 0) tp / (tp + fn) else 0
                    specificity[i] <- if ((tn + fp) > 0) tn / (tn + fp) else 0
                    precision[i] <- if ((tp + fp) > 0) tp / (tp + fp) else 0

                    if (sensitivity[i] + precision[i] > 0) {
                      f1_score[i] <- 2 * (precision[i] * sensitivity[i]) / (precision[i] + sensitivity[i])
                    } else {
                      f1_score[i] <- 0
                    }
                  }

                  # Held-out positive-class metrics (NA when --positive_class not set or absent)
                  pos_sens_main <- NA_real_
                  pos_spec_main <- NA_real_
                  if (!is.null(opt$positive_class) && opt$positive_class %in% classes) {
                    pos_sens_main <- as.numeric(sensitivity[opt$positive_class])
                    pos_spec_main <- as.numeric(specificity[opt$positive_class])
                  }

                  # Calculate AUC with proper error handling and multi-class support
                  auc <- NA_real_
                  tryCatch(
                    {
                      n_classes <- length(levels(result$actual_labels))

                      # Get ordered group names
                      group_names_ordered <- NULL
                      if (exists("treatment_processed", envir = .GlobalEnv)) {
                        tp <- get("treatment_processed", envir = .GlobalEnv)
                        group_names_ordered <- tp$group_names
                      } else if (!is.null(opt$group_names)) {
                        group_names_ordered <- trimws(strsplit(opt$group_names, ",")[[1]])
                      } else {
                        group_names_ordered <- levels(result$actual_labels)
                      }

                      if (n_classes == 2) {
                        # ===== BINARY CLASSIFICATION =====
                        # Determine positive and negative class
                        pair_bin <- binary_contrast_classes(levels(result$actual_labels))
                        pos_class <- pair_bin$positive
                        neg_class <- pair_bin$reference

                        log_msg(paste("[AUC] Binary - Positive class:", pos_class, "| Negative class:", neg_class))

                        # Verify positive class column exists
                        if (pos_class %in% colnames(result$pred_prob)) {
                          roc_obj <- pROC::roc(
                            response = result$actual_labels,
                            predictor = result$pred_prob[, pos_class], # Use positive class column
                            levels = c(neg_class, pos_class), # CRITICAL: negative first, positive second
                            direction = "<",
                            quiet = TRUE
                          )
                          auc <- as.numeric(pROC::auc(roc_obj))
                          log_msg(paste("[OK] Binary AUC:", round(auc, 3)))
                        } else {
                          log_warning(paste("Positive class column", pos_class, "not found in predictions"))
                          auc <- NA_real_
                        }
                      } else {
                        # ===== MULTI-CLASS CLASSIFICATION =====
                        # Calculate one-vs-rest AUC for each class IN ORDER
                        log_msg(paste("[AUC] Multi-class: calculating one-vs-rest AUC"))

                        auc_values <- numeric(n_classes)
                        names(auc_values) <- group_names_ordered

                        for (i in seq_along(group_names_ordered)) {
                          class_name <- group_names_ordered[i]
                          binary_labels <- ifelse(result$actual_labels == class_name, 1, 0)

                          if (class_name %in% colnames(result$pred_prob) && length(unique(binary_labels)) == 2) {
                            roc_obj <- pROC::roc(
                              response = binary_labels,
                              predictor = result$pred_prob[, class_name],
                              levels = c(0, 1),
                              direction = "<",
                              quiet = TRUE
                            )
                            auc_values[i] <- as.numeric(pROC::auc(roc_obj))
                          } else {
                            auc_values[i] <- NA_real_
                          }
                        }

                        auc <- mean(auc_values, na.rm = TRUE)
                        log_msg(paste("[OK] Multi-class mean AUC:", round(auc, 3)))
                        log_msg(paste(
                          "     Per-class AUCs:",
                          paste(group_names_ordered, "=", round(auc_values, 3), collapse = ", ")
                        ))
                      }

                      # Sanity check
                      if (is.na(auc) || !is.finite(auc)) {
                        log_warning("AUC calculation returned an invalid value")
                        auc <- NA_real_
                      }
                    },
                    error = function(e) {
                      log_warning(paste("AUC calculation failed:", e$message), "AUC calculation")
                      auc <- NA_real_
                    }
                  )

                  # ===== PR-AUC CALCULATION (FRIDAY EDITION!) =====
                  pr_auc <- NA_real_
                  tryCatch(
                    {
                      n_classes <- length(levels(result$actual_labels))

                      if (n_classes == 2) {
                        # Binary classification PR-AUC
                        pair_bin <- binary_contrast_classes(levels(result$actual_labels))
                        pos_class <- pair_bin$positive
                        neg_class <- pair_bin$reference

                        if (pos_class %in% colnames(result$pred_prob)) {
                          # Binary labels: 1 = positive, 0 = negative
                          binary_labels <- ifelse(result$actual_labels == pos_class, 1, 0)
                          pr_curve <- PRROC::pr.curve(
                            scores.class0 = result$pred_prob[, pos_class],
                            weights.class0 = binary_labels,
                            curve = FALSE
                          )
                          pr_auc <- pr_curve$auc.integral
                          log_msg(paste("[OK] Binary PR-AUC:", round(pr_auc, 3)))
                        }
                      } else {
                        # Multi-class: calculate one-vs-rest PR-AUC for each class
                        pr_auc_values <- numeric(n_classes)
                        names(pr_auc_values) <- group_names_ordered

                        for (i in seq_along(group_names_ordered)) {
                          class_name <- group_names_ordered[i]
                          binary_labels <- ifelse(result$actual_labels == class_name, 1, 0)

                          if (class_name %in% colnames(result$pred_prob)) {
                            pr_curve <- PRROC::pr.curve(
                              scores.class0 = result$pred_prob[, class_name],
                              weights.class0 = binary_labels,
                              curve = FALSE
                            )
                            pr_auc_values[i] <- pr_curve$auc.integral
                          } else {
                            pr_auc_values[i] <- 0
                          }
                        }

                        pr_auc <- mean(pr_auc_values, na.rm = TRUE)
                        log_msg(paste("[OK] Multi-class mean PR-AUC:", round(pr_auc, 3)))
                        log_msg(paste(
                          "     Per-class PR-AUCs:",
                          paste(group_names_ordered, "=", round(pr_auc_values, 3), collapse = ", ")
                        ))
                      }

                      if (is.na(pr_auc) || !is.finite(pr_auc)) {
                        log_warning("PR-AUC calculation returned an invalid value")
                        pr_auc <- NA_real_
                      }
                    },
                    error = function(e) {
                      log_warning(paste("PR-AUC calculation failed:", e$message), "PR-AUC calculation")
                      pr_auc <- NA_real_
                    }
                  )

                  # Update detailed_dmr_info with calculated AUC and PR-AUC
                  detailed_dmr_info$auc <- auc
                  detailed_dmr_info$pr_auc <- pr_auc
                },
                error = function(e) {
                  log_msg(paste("Warning: Error in metrics calculation:", e$message))
                  log_msg("Continuing with basic results...")

                  # A failed metric stays blank so a later table does not treat it as a real zero.
                  sensitivity <- c(NA_real_)
                  specificity <- c(NA_real_)
                  f1_score <- c(NA_real_)
                  auc <- NA_real_
                  pr_auc <- NA_real_
                }
              )

              dmr_details_file <- file.path(marker_dirs$markers, "dmr_details_with_coordinates.csv")
              write.csv(detailed_dmr_info, dmr_details_file, row.names = FALSE)

              model_rds_file <- file.path(model_dir, "model.rds")
              saveRDS(result$model_fit, model_rds_file)
              if (exists("train_feature_medians") && length(train_feature_medians) > 0) {
                medians_file <- file.path(model_dir, "feature_medians.csv")
                write.csv(
                  data.frame(
                    DMR_ID = names(train_feature_medians),
                    training_median = as.numeric(train_feature_medians),
                    stringsAsFactors = FALSE
                  ),
                  medians_file,
                  row.names = FALSE
                )
                log_file_operation("Saved training medians", medians_file)
              }

              # ===== EXPORT PER-MODEL BED FILE FOR UCSC BROWSER =====
              # Export BED file with DMRs used by this specific model for UCSC visualization
              if (isTRUE(opt$export_bed) && nrow(detailed_dmr_info) > 0) {
                tryCatch(
                  {
                    bed_file <- file.path(marker_dirs$markers, paste0("dmr_regions_", n_markers, "markers.bed"))

                    # Create informative track name and description
                    track_name <- paste0("MethylSense_", model_name, "_", n_markers, "markers")
                    track_desc <- paste0(
                      "DMRs for ", model_name, " model with ", n_markers, " markers | ",
                      "Accuracy: ", round(result$accuracy, 3), " | ",
                      "Positive class: ", pos_class, " | ",
                      "Red=Hyper Blue=Hypo in ", pos_class
                    )

                    # Prepare BED data with all metadata
                    # BED format: chrom, chromStart (0-based), chromEnd, name, score, strand, thickStart, thickEnd, itemRgb
                    bed_data <- data.frame(
                      chrom = paste0("chr", gsub("^chr", "", detailed_dmr_info$scaffold)),
                      chromStart = as.integer(detailed_dmr_info$start - 1), # Convert to 0-based
                      chromEnd = as.integer(detailed_dmr_info$end),
                      # Name: DMR_ID with rank and direction
                      name = paste0(
                        detailed_dmr_info$DMR_ID,
                        "_rank", detailed_dmr_info$DMR_rank,
                        "_", ifelse(grepl("Hyper", detailed_dmr_info$direction), "HYPER", "HYPO")
                      ),
                      # Score: Scale meth difference (0-1000 range for UCSC)
                      score = pmin(1000, pmax(0, round(abs(detailed_dmr_info$meth_difference_actual) * 100))),
                      strand = ".",
                      thickStart = as.integer(detailed_dmr_info$start - 1),
                      thickEnd = as.integer(detailed_dmr_info$end),
                      # Color: Red for hyper, Blue for hypo (relative to positive class)
                      itemRgb = ifelse(grepl("Hyper", detailed_dmr_info$direction), "255,0,0", "0,0,255"),
                      stringsAsFactors = FALSE
                    )

                    # Remove NAs
                    bed_data <- bed_data[complete.cases(bed_data), ]

                    if (nrow(bed_data) > 0) {
                      # Write track header with detailed description
                      track_header <- paste0(
                        "track name=\"", track_name, "\" ",
                        "description=\"", track_desc, "\" ",
                        "visibility=2 itemRgb=\"On\" useScore=1"
                      )

                      # Write file
                      writeLines(track_header, bed_file)
                      write.table(bed_data, bed_file,
                        sep = "\t", quote = FALSE,
                        row.names = FALSE, col.names = FALSE, append = TRUE
                      )

                      log_msg(paste0("[BED] Exported ", nrow(bed_data), " DMRs to: ", basename(bed_file)))
                      log_msg(paste0("      Track: ", track_name))
                      log_msg(paste0(
                        "      Hyper (red): ", sum(grepl("Hyper", detailed_dmr_info$direction)),
                        " | Hypo (blue): ", sum(grepl("Hypo", detailed_dmr_info$direction))
                      ))
                    }
                  },
                  error = function(e) {
                    log_msg(paste("[WARN] Per-model BED export failed:", e$message))
                  }
                )
              }
              # ===== END BED EXPORT =====

              # Generate automatic model summary
              summary_file <- generate_model_summary(model_rds_file, model_dir)
              # ... continue with the rest

              # Store results summary
              # Ensure all vectors have the same length

              # DEBUG SECTION
              if (length(sensitivity) > 0) {
                log_msg(paste("DEBUG: Sensitivity values:", paste(round(sensitivity, 3), collapse = ", ")))
              }
              if (length(specificity) > 0) {
                log_msg(paste("DEBUG: Specificity values:", paste(round(specificity, 3), collapse = ", ")))
              }

              # ===== PERFORM CROSS-VALIDATION - BOTH REGULAR AND NESTED =====
              cv_result_regular <- NULL
              cv_result_nested <- NULL
              cv_result_regular_noleak <- NULL
              cv_result_nested_noleak <- NULL

              if (opt$cv_repeats > 0) {
                # STEP 1: ALWAYS run regular CV (fast validation)
                log_msg(paste("[CV] Running REGULAR cross-validation:", opt$cv_repeats, "repeats for", model_name))

                cv_result_regular <- console_busy(
                  perform_cross_validation(
                    ml_data_subset = ml_data_subset,
                    model_name = model_name,
                    model_specs = model_specs,
                    ctrl = ctrl,
                    metric = metric,
                    n_repeats = opt$cv_repeats,
                    output_dir = model_dir,
                    reg_label = reg_label,
                    n_markers = n_markers,
                    nested = FALSE
                  ),
                  status = paste("regular CV for", model_name, "with", n_markers, "markers")
                )

                log_msg(paste("[CV] Regular CV complete for", model_name))
                log_msg(paste(
                  "    Mean Accuracy:", round(cv_result_regular$summary$mean_accuracy, 3),
                  "95% CI [", round(cv_result_regular$summary$accuracy_95ci_lower, 3),
                  "-", round(cv_result_regular$summary$accuracy_95ci_upper, 3), "]"
                ))

                # ===== CREATE STANDARD CV VISUALISATIONS =====
                if (opt$create_plots) {
                  log_msg("[PLOT] Creating standard CV visualisation suite...")

                  standard_cv_plots <- plot_standard_cv_results(
                    cv_result_regular = cv_result_regular,
                    model_name = model_name,
                    output_dir = model_dir,
                    region_label = reg_label,
                    n_markers = n_markers
                  )

                  if (!is.null(standard_cv_plots)) {
                    log_msg(paste("[OK] Created", length(standard_cv_plots), "standard CV plots"))
                    for (plot_name in names(standard_cv_plots)) {
                      log_msg(paste("    -", plot_name, ":", basename(standard_cv_plots[[plot_name]])))
                    }
                  }
                }
                # ===== END STANDARD CV VISUALISATIONS =====

                # STEP 2: Optionally run nested CV (slower, retunes the model)
                if (opt$nested_cv) {
                  log_msg("[CV] Running NESTED cross-validation (model retuned inside each training set)...")
                  log_msg("    Note: This will take 5-10x longer...")

                  cv_result_nested <- console_busy(
                    perform_cross_validation(
                      ml_data_subset = ml_data_subset,
                      model_name = model_name,
                      model_specs = model_specs,
                      ctrl = ctrl,
                      metric = metric,
                      n_repeats = opt$cv_repeats,
                      output_dir = model_dir,
                      reg_label = reg_label,
                      n_markers = n_markers,
                      nested = TRUE,
                      n_cv_repeats = opt$nested_cv_repeats
                    ),
                    status = paste("nested CV for", model_name, "with", n_markers, "markers")
                  )

                  log_msg(paste("[CV] Nested CV complete for", model_name))
                  log_msg(paste(
                    "    Mean Accuracy:", round(cv_result_nested$summary$mean_accuracy, 3),
                    "95% CI [", round(cv_result_nested$summary$accuracy_95ci_lower, 3),
                    "-", round(cv_result_nested$summary$accuracy_95ci_upper, 3), "]"
                  ))

                  # Calculate and report optimism bias
                  bias_estimate <- cv_result_regular$summary$mean_accuracy - cv_result_nested$summary$mean_accuracy
                  log_msg(paste("[ANALYSIS] Optimism bias estimate:", round(bias_estimate, 3)))

                  if (abs(bias_estimate) > 0.05) {
                    log_msg("    [WARN] Regular CV shows >5% optimism - use nested CV for publication")
                  } else {
                    log_msg("    [OK] Minimal optimism detected - both CV methods agree")
                  }
                }
              }
              if (isTRUE(noleak_ready)) {
                log_msg(paste("[NOLEAK] Repeating regular CV with training-set markers for", model_name))
                cv_result_regular_noleak <- tryCatch(
                  perform_cross_validation(
                    ml_data_subset = ml_data_subset,
                    model_name = model_name,
                    model_specs = model_specs,
                    ctrl = ctrl,
                    metric = metric,
                    n_repeats = opt$cv_repeats,
                    output_dir = model_dir,
                    reg_label = reg_label,
                    n_markers = n_markers,
                    nested = FALSE,
                    result_tag = "noleak_",
                    feature_split = noleakage_feature_split(ml_data_subset, n_markers)
                  ),
                  error = function(e) {
                    log_msg(paste("[NOLEAK] Regular CV check failed:", e$message))
                    NULL
                  }
                )
                if (!is.null(cv_result_regular_noleak) && !is.null(cv_result_regular)) {
                  log_msg(paste(
                    "[NOLEAK] Regular CV accuracy",
                    round(cv_result_regular$summary$mean_accuracy, 3),
                    "with all-animal markers and",
                    round(cv_result_regular_noleak$summary$mean_accuracy, 3),
                    "with training-set markers"
                  ))
                }
                if (isTRUE(opt$nested_cv)) {
                  log_msg(paste("[NOLEAK] Repeating nested CV with training-set markers for", model_name))
                  cv_result_nested_noleak <- tryCatch(
                    perform_cross_validation(
                      ml_data_subset = ml_data_subset,
                      model_name = model_name,
                      model_specs = model_specs,
                      ctrl = ctrl,
                      metric = metric,
                      n_repeats = opt$cv_repeats,
                      output_dir = model_dir,
                      reg_label = reg_label,
                      n_markers = n_markers,
                      nested = TRUE,
                      n_cv_repeats = opt$nested_cv_repeats,
                      result_tag = "noleak_",
                      feature_split = noleakage_feature_split(ml_data_subset, n_markers)
                    ),
                    error = function(e) {
                      log_msg(paste("[NOLEAK] Nested CV check failed:", e$message))
                      NULL
                    }
                  )
                  if (!is.null(cv_result_nested_noleak) && !is.null(cv_result_nested)) {
                    log_msg(paste(
                      "[NOLEAK] Nested CV accuracy",
                      round(cv_result_nested$summary$mean_accuracy, 3),
                      "with all-animal markers and",
                      round(cv_result_nested_noleak$summary$mean_accuracy, 3),
                      "with training-set markers"
                    ))
                  }
                }
                if (isTRUE(opt$create_plots)) {
                  tryCatch(
                    plot_noleak_comparison(
                      cv_regular = cv_result_regular,
                      cv_regular_noleak = cv_result_regular_noleak,
                      cv_nested = if (exists("cv_result_nested")) cv_result_nested else NULL,
                      cv_nested_noleak = if (exists("cv_result_nested_noleak")) cv_result_nested_noleak else NULL,
                      model_name = model_name,
                      output_dir = model_dir,
                      n_markers = n_markers
                    ),
                    error = function(e) log_msg(paste("[NOLEAK] Comparison plot failed:", e$message))
                  )
                }
              }
              # ===== END CV BLOCK =====

              # ===== CREATE NESTED CV VISUALISATIONS =====
              if (!is.null(cv_result_nested) && opt$create_plots) {
                log_msg("[PLOT] Creating nested CV visualisation suite...")

                nested_cv_plots <- plot_nested_cv_results(
                  cv_result_regular = cv_result_regular,
                  cv_result_nested = cv_result_nested,
                  model_name = model_name,
                  output_dir = model_dir,
                  region_label = reg_label,
                  n_markers = n_markers
                )

                if (!is.null(nested_cv_plots)) {
                  log_msg(paste("[OK] Created", length(nested_cv_plots), "nested CV plots"))
                  for (plot_name in names(nested_cv_plots)) {
                    log_msg(paste("    -", plot_name, ":", basename(nested_cv_plots[[plot_name]])))
                  }
                }
              }
              # ===== END NESTED CV VISUALISATIONS =====

              # NOW CREATE results_row WITH BOTH REGULAR AND NESTED CV METRICS
              results_row <- data.frame(
                region = reg_label,
                model = model_name,
                markers = n_markers,
                accuracy = result$accuracy,
                auc = finite_or_na(auc),
                pr_auc = finite_or_na(if (exists("pr_auc")) pr_auc else NA_real_),
                mean_sensitivity = finite_or_na(sensitivity),
                mean_specificity = finite_or_na(specificity),
                pos_class_sensitivity = pos_sens_main,
                pos_class_specificity = pos_spec_main,
                positive_class = if (!is.null(opt$positive_class)) opt$positive_class else NA_character_,
                mean_f1 = finite_or_na(f1_score),
                train_time_sec = result$model_time,
                test_ratio = opt$test_ratio,
                train_samples = nrow(train_data),
                test_samples = nrow(test_data),

                # REGULAR CV METRICS (for development, slightly optimistic)
                cv_mean_accuracy = if (!is.null(cv_result_regular)) cv_result_regular$summary$mean_accuracy else NA,
                cv_mean_sensitivity = if (!is.null(cv_result_regular)) cv_result_regular$summary$mean_sensitivity else NA,
                cv_mean_specificity = if (!is.null(cv_result_regular)) cv_result_regular$summary$mean_specificity else NA,
                cv_mean_pos_class_sensitivity = if (!is.null(cv_result_regular)) cv_result_regular$summary$mean_pos_class_sensitivity else NA,
                cv_mean_pos_class_specificity = if (!is.null(cv_result_regular)) cv_result_regular$summary$mean_pos_class_specificity else NA,
                cv_pos_class_sensitivity_95ci_lower = if (!is.null(cv_result_regular)) cv_result_regular$summary$pos_class_sensitivity_95ci_lower else NA,
                cv_pos_class_sensitivity_95ci_upper = if (!is.null(cv_result_regular)) cv_result_regular$summary$pos_class_sensitivity_95ci_upper else NA,
                cv_pos_class_specificity_95ci_lower = if (!is.null(cv_result_regular)) cv_result_regular$summary$pos_class_specificity_95ci_lower else NA,
                cv_pos_class_specificity_95ci_upper = if (!is.null(cv_result_regular)) cv_result_regular$summary$pos_class_specificity_95ci_upper else NA,
                cv_mean_auc = if (!is.null(cv_result_regular)) cv_result_regular$summary$mean_auc else NA,
                cv_95ci_lower = if (!is.null(cv_result_regular)) cv_result_regular$summary$accuracy_95ci_lower else NA,
                cv_95ci_upper = if (!is.null(cv_result_regular)) cv_result_regular$summary$accuracy_95ci_upper else NA,
                cv_sd_accuracy = if (!is.null(cv_result_regular)) cv_result_regular$summary$sd_accuracy else NA,

                # NESTED CV METRICS (model retuned inside each training set)
                nested_cv_mean_accuracy = if (!is.null(cv_result_nested)) cv_result_nested$summary$mean_accuracy else NA,
                nested_cv_mean_sensitivity = if (!is.null(cv_result_nested)) cv_result_nested$summary$mean_sensitivity else NA,
                nested_cv_mean_specificity = if (!is.null(cv_result_nested)) cv_result_nested$summary$mean_specificity else NA,
                nested_cv_mean_pos_class_sensitivity = if (!is.null(cv_result_nested)) cv_result_nested$summary$mean_pos_class_sensitivity else NA,
                nested_cv_mean_pos_class_specificity = if (!is.null(cv_result_nested)) cv_result_nested$summary$mean_pos_class_specificity else NA,
                nested_cv_pos_class_sensitivity_95ci_lower = if (!is.null(cv_result_nested)) cv_result_nested$summary$pos_class_sensitivity_95ci_lower else NA,
                nested_cv_pos_class_sensitivity_95ci_upper = if (!is.null(cv_result_nested)) cv_result_nested$summary$pos_class_sensitivity_95ci_upper else NA,
                nested_cv_pos_class_specificity_95ci_lower = if (!is.null(cv_result_nested)) cv_result_nested$summary$pos_class_specificity_95ci_lower else NA,
                nested_cv_pos_class_specificity_95ci_upper = if (!is.null(cv_result_nested)) cv_result_nested$summary$pos_class_specificity_95ci_upper else NA,
                nested_cv_mean_auc = if (!is.null(cv_result_nested)) cv_result_nested$summary$mean_auc else NA,
                nested_cv_95ci_lower = if (!is.null(cv_result_nested)) cv_result_nested$summary$accuracy_95ci_lower else NA,
                nested_cv_95ci_upper = if (!is.null(cv_result_nested)) cv_result_nested$summary$accuracy_95ci_upper else NA,
                nested_cv_sd_accuracy = if (!is.null(cv_result_nested)) cv_result_nested$summary$sd_accuracy else NA,

                # OPTIMISM BIAS ESTIMATE (difference between regular and nested)
                cv_optimism_bias = if (!is.null(cv_result_regular) && !is.null(cv_result_nested)) {
                  cv_result_regular$summary$mean_accuracy - cv_result_nested$summary$mean_accuracy
                } else {
                  NA
                },
                stringsAsFactors = FALSE
              )

              if (isTRUE(opt$no_leakage)) {
                results_row$noleak_cv_mean_accuracy <- noleak_summary_value(cv_result_regular_noleak, "mean_accuracy")
                results_row$noleak_cv_mean_sensitivity <- noleak_summary_value(cv_result_regular_noleak, "mean_sensitivity")
                results_row$noleak_cv_mean_specificity <- noleak_summary_value(cv_result_regular_noleak, "mean_specificity")
                results_row$noleak_cv_mean_auc <- noleak_summary_value(cv_result_regular_noleak, "mean_auc")
                results_row$noleak_cv_95ci_lower <- noleak_summary_value(cv_result_regular_noleak, "accuracy_95ci_lower")
                results_row$noleak_cv_95ci_upper <- noleak_summary_value(cv_result_regular_noleak, "accuracy_95ci_upper")
                results_row$noleak_cv_gap <- noleak_summary_value(cv_result_regular, "mean_accuracy") - results_row$noleak_cv_mean_accuracy
                results_row$noleak_cv_marker_overlap <- noleak_overlap(n_markers, "regular")
                results_row$noleak_nested_cv_mean_accuracy <- noleak_summary_value(cv_result_nested_noleak, "mean_accuracy")
                results_row$noleak_nested_cv_mean_sensitivity <- noleak_summary_value(cv_result_nested_noleak, "mean_sensitivity")
                results_row$noleak_nested_cv_mean_specificity <- noleak_summary_value(cv_result_nested_noleak, "mean_specificity")
                results_row$noleak_nested_cv_mean_auc <- noleak_summary_value(cv_result_nested_noleak, "mean_auc")
                results_row$noleak_nested_cv_95ci_lower <- noleak_summary_value(cv_result_nested_noleak, "accuracy_95ci_lower")
                results_row$noleak_nested_cv_95ci_upper <- noleak_summary_value(cv_result_nested_noleak, "accuracy_95ci_upper")
                results_row$noleak_nested_cv_gap <- noleak_summary_value(cv_result_nested, "mean_accuracy") - results_row$noleak_nested_cv_mean_accuracy
                results_row$noleak_nested_marker_overlap <- noleak_overlap(n_markers, "nested")
              }

              results_summary <- bind_result_row(results_summary, results_row)

              # Save predictions and metrics to CSV files
              tryCatch(
                {
                  # Save predictions
                  predictions_df <- data.frame(
                    sample_id = rownames(test_data),
                    actual = result$actual_labels,
                    predicted = result$pred_class,
                    result$pred_prob,
                    stringsAsFactors = FALSE
                  )
                  predictions_file <- file.path(marker_dirs$test, "predictions.csv")
                  write.csv(predictions_df, predictions_file, row.names = FALSE)
                  log_file_operation("Saved predictions", predictions_file)

                  # Save metrics
                  metrics_df <- data.frame(
                    metric = c("Accuracy", "AUC", "PR_AUC", "Mean_Sensitivity", "Mean_Specificity", "Mean_F1"),
                    value = c(
                      result$accuracy,
                      finite_or_na(if (exists("auc")) auc else NA_real_),
                      finite_or_na(if (exists("pr_auc")) pr_auc else NA_real_),
                      finite_or_na(if (exists("sensitivity")) sensitivity else NA_real_),
                      finite_or_na(if (exists("specificity")) specificity else NA_real_),
                      finite_or_na(if (exists("f1_score")) f1_score else NA_real_)
                    ),
                    stringsAsFactors = FALSE
                  )

                  # Add per-class metrics if available
                  if (exists("sensitivity") && length(sensitivity) > 0) {
                    for (i in seq_along(sensitivity)) {
                      class_name <- names(sensitivity)[i]
                      metrics_df <- rbind(metrics_df, data.frame(
                        metric = c(
                          paste0("Sensitivity_", class_name),
                          paste0("Specificity_", class_name),
                          paste0("Precision_", class_name),
                          paste0("F1_", class_name)
                        ),
                        value = c(sensitivity[i], specificity[i], precision[i], f1_score[i]),
                        stringsAsFactors = FALSE
                      ))
                    }
                  }

                  metrics_file <- file.path(marker_dirs$test, "metrics.csv")
                  write.csv(metrics_df, metrics_file, row.names = FALSE)
                  log_file_operation("Saved metrics", metrics_file)
                },
                error = function(e) {
                  log_warning(paste("Failed to save predictions/metrics:", e$message))
                }
              )

              # NOW CREATE PLOTS (only for saved models)

              # Plotting section
              # DEBUG: Verify group order is preserved
              cat("\n=== PLOTTING DIAGNOSTIC ===\n")
              cat("treatment_processed exists:", exists("treatment_processed"), "\n")
              if (exists("treatment_processed")) {
                cat("Group names in treatment_processed:", paste(treatment_processed$group_names, collapse = ", "), "\n")
                cat("Group colors in treatment_processed:", paste(names(treatment_processed$group_colors), "=",
                  treatment_processed$group_colors,
                  collapse = ", "
                ), "\n")
              }
              cat("current_treatment levels:", paste(levels(current_treatment), collapse = ", "), "\n")
              cat("opt$group_names:", opt$group_names, "\n")
              cat("opt$group_colors:", opt$group_colors, "\n")
              cat("========================\n\n")


              if (opt$create_plots) {
                verbose_msg(paste("Creating plots for", n_markers, "markers in", model_name, "model"))

                # STEP 1: Prepare data for plotting
                current_methylation_matrix <- result$current_methylation_matrix
                n_samples_in_matrix <- nrow(current_methylation_matrix)

                # STEP 2: Get proper treatment labels WITH PRESERVED ORDER
                if (exists("treatment_processed") && !is.null(treatment_processed)) {
                  # Match by rownames instead of positional indexing
                  matrix_sample_names <- rownames(current_methylation_matrix)

                  # Get full treatment labels with sample IDs as names
                  full_treatment_with_names <- treatment_processed$labels
                  # Use getSampleID from methylKit object to get sample names
                  if (exists("meth") && !is.null(meth)) {
                    meth_sample_ids <- getSampleID(meth)
                    names(full_treatment_with_names) <- meth_sample_ids

                    # Subset to match current matrix samples by name
                    current_treatment <- full_treatment_with_names[matrix_sample_names]

                    # Convert to factor with proper levels
                    current_treatment <- factor(current_treatment, levels = treatment_processed$group_names)

                    log_msg(paste("[DEBUG] Sample name matching:", sum(!is.na(current_treatment)), "of", length(current_treatment), "matched"))
                    log_msg(paste("[DEBUG] Matrix sample names (first 3):", paste(head(matrix_sample_names, 3), collapse = ", ")))
                    log_msg(paste("[DEBUG] Meth sample IDs (first 3):", paste(head(meth_sample_ids, 3), collapse = ", ")))
                  } else {
                    # Fallback to positional matching if meth object not available
                    log_warning("meth object not available - using positional matching", "Plotting")
                    current_treatment <- factor(
                      treatment_processed$labels[1:n_samples_in_matrix],
                      levels = treatment_processed$group_names
                    )
                  }
                  group_names_for_plots <- treatment_processed$group_names
                  group_colors_for_plots <- treatment_processed$group_colors

                  log_msg(paste("[PLOT] Using group order:", paste(group_names_for_plots, collapse = " -> ")))
                  if (!is.null(group_colors_for_plots)) {
                    log_msg(paste("[PLOT] Using custom colors:", paste(names(group_colors_for_plots), "=", group_colors_for_plots, collapse = ", ")))
                  }
                } else if (!is.null(opt$group_names)) {
                  # Use CLI-specified order
                  group_names_for_plots <- trimws(strsplit(opt$group_names, ",")[[1]])
                  current_treatment <- factor(treatment_info[1:n_samples_in_matrix], levels = group_names_for_plots)

                  if (!is.null(opt$group_colors)) {
                    group_colors_for_plots <- trimws(strsplit(opt$group_colors, ",")[[1]])
                    names(group_colors_for_plots) <- group_names_for_plots
                  } else {
                    group_colors_for_plots <- NULL
                  }
                } else {
                  # Fallback
                  current_treatment <- factor(treatment_info[1:n_samples_in_matrix])
                  group_names_for_plots <- levels(current_treatment)
                  group_colors_for_plots <- NULL
                }

                # STEP 3: Store these in a plotting context object for consistency
                plotting_context <- list(
                  treatment_groups = current_treatment,
                  group_names = group_names_for_plots,
                  group_colors = group_colors_for_plots
                )

                # STEP 3: Validate dimensions
                if (length(current_treatment) != n_samples_in_matrix) {
                  log_warning("Treatment length mismatch - using generic labels", "Plotting")
                  current_treatment <- factor(rep(paste0("Group_", 1:3), length.out = n_samples_in_matrix))
                }

                verbose_msg(paste("Plot treatment labels:", length(current_treatment), "samples"))
                log_msg(paste(
                  "Plotting:", nrow(current_methylation_matrix), "samples x",
                  ncol(current_methylation_matrix), "markers"
                ))

                # STEP 4: Handle missing values in methylation matrix
                for (col in 1:ncol(current_methylation_matrix)) {
                  if (any(is.na(current_methylation_matrix[, col]))) {
                    median_val <- median(current_methylation_matrix[, col], na.rm = TRUE)
                    if (is.na(median_val)) median_val <- 50
                    current_methylation_matrix[is.na(current_methylation_matrix[, col]), col] <- median_val
                  }
                }

                # STEP 5: Create DMR bar plot
                tryCatch(
                  {
                    log_msg("[PLOT] Creating DMR bar plot...")
                    bar_plot_file <- plot_dmr_barplot(
                      dmrs = result$current_dmrs,
                      treatment_groups = plotting_context$treatment_groups,
                      output_dir = marker_dirs$marker_plots,
                      region_label = paste(reg_label, model_name),
                      n_markers = n_markers
                    )

                    if (!is.null(bar_plot_file)) {
                      verbose_msg(paste("Bar plot saved:", basename(bar_plot_file)))
                    } else {
                      log_warning("Bar plot returned NULL", "Plotting")
                    }
                  },
                  error = function(e) {
                    log_error(paste("Bar plot failed:", e$message), "Plotting")
                  }
                )

                # STEP 6: Create group methylation summary WITH EXPLICIT PARAMS
                tryCatch(
                  {
                    log_msg("[PLOT] Creating group methylation summary...")
                    group_summary_files <- plot_group_methylation_summary(
                      methylation_matrix = current_methylation_matrix,
                      treatment_groups = plotting_context$treatment_groups,
                      dmrs = result$current_dmrs,
                      output_dir = marker_dirs$marker_plots,
                      region_label = paste(reg_label, model_name),
                      n_markers = n_markers,
                      group_names = plotting_context$group_names, # EXPLICIT
                      group_colors = plotting_context$group_colors, # EXPLICIT
                      data_dir = marker_dirs$markers
                    )

                    if (!is.null(group_summary_files) && "plot" %in% names(group_summary_files)) {
                      verbose_msg(paste("Group summary saved:", basename(group_summary_files$plot)))
                    } else {
                      log_warning("Group summary returned NULL", "Plotting")
                    }
                  },
                  error = function(e) {
                    log_error(paste("Group summary failed:", e$message), "Plotting")
                  }
                )


                # Create corrected DMRs for heatmap (with proper direction)
                dmrs_for_heatmap <- result$current_dmrs

                # Add corrected direction if we have detailed_dmr_info
                if (exists("detailed_dmr_info") && "direction" %in% colnames(detailed_dmr_info)) {
                  # Match DMR_IDs and update direction
                  for (i in 1:nrow(dmrs_for_heatmap)) {
                    dmr_id <- dmrs_for_heatmap$DMR_ID[i]
                    matching_row <- detailed_dmr_info[detailed_dmr_info$DMR_ID == dmr_id, ]
                    if (nrow(matching_row) > 0) {
                      dmrs_for_heatmap$direction[i] <- matching_row$direction[1]
                    }
                  }
                  log_msg(paste("[PLOT] Updated", nrow(dmrs_for_heatmap), "DMRs with corrected direction"))
                } else {
                  log_warning("detailed_dmr_info not available - heatmap will use raw direction", "Plotting")
                }

                # NOW call heatmap with corrected DMRs
                tryCatch(
                  {
                    log_msg("[PLOT] Creating methylation heatmap...")
                    heatmap_files <- plot_methylation_heatmap(
                      methylation_matrix = current_methylation_matrix,
                      treatment_groups = current_treatment,
                      dmrs = dmrs_for_heatmap,
                      output_dir = marker_dirs$marker_plots,
                      region_label = paste(reg_label, model_name),
                      n_markers = n_markers,
                      data_dir = marker_dirs$markers
                    )

                    if (!is.null(heatmap_files)) {
                      if ("heatmap" %in% names(heatmap_files)) {
                        verbose_msg(paste("Heatmap saved:", basename(heatmap_files$heatmap)))
                      }
                      if ("kmeans_heatmap" %in% names(heatmap_files)) {
                        verbose_msg(paste("K-means heatmap saved:", basename(heatmap_files$kmeans_heatmap)))
                      }
                    } else {
                      log_warning("Heatmap returned NULL", "Plotting")
                    }
                  },
                  error = function(e) {
                    log_error(paste("Heatmap failed:", e$message), "Plotting")
                  }
                )

                # STEP 8: Create ROC curves
                tryCatch(
                  {
                    log_msg("[PLOT] Creating ROC curves...")
                    roc_files <- plot_roc_curves(
                      pred_prob = result$pred_prob,
                      actual_labels = result$actual_labels,
                      model_name = model_name,
                      output_dir = marker_dirs$test_plots,
                      region_label = paste(reg_label, model_name),
                      n_markers = n_markers,
                      positive_class = opt$positive_class
                    )

                    if (!is.null(roc_files)) {
                      if (!is.null(roc_files$binary_roc)) {
                        verbose_msg(paste("Binary ROC saved:", basename(roc_files$binary_roc)))
                      }
                      if (!is.null(roc_files$multiclass_roc)) {
                        verbose_msg(paste("Multi-class ROC saved:", basename(roc_files$multiclass_roc)))
                      }
                    }
                  },
                  error = function(e) {
                    log_error(paste("ROC curves failed:", e$message), "Plotting")
                  }
                )

                # STEP 8.5: Create PR curves
                tryCatch(
                  {
                    log_msg("[PLOT] Creating PR curves...")
                    pr_files <- plot_pr_curves(
                      pred_prob = result$pred_prob,
                      actual_labels = result$actual_labels,
                      model_name = model_name,
                      output_dir = marker_dirs$test_plots,
                      region_label = paste(reg_label, model_name),
                      n_markers = n_markers,
                      positive_class = opt$positive_class
                    )

                    if (!is.null(pr_files)) {
                      if (!is.null(pr_files$binary_pr)) {
                        verbose_msg(paste("Binary PR curve saved:", basename(pr_files$binary_pr)))
                      }
                      if (!is.null(pr_files$multiclass_pr)) {
                        verbose_msg(paste("Multi-class PR curves saved:", basename(pr_files$multiclass_pr)))
                      }
                    }
                  },
                  error = function(e) {
                    log_error(paste("PR curves failed:", e$message), "Plotting")
                  }
                )

                # STEP 9: Create prediction probability plots
                tryCatch(
                  {
                    log_msg("[PLOT] Creating prediction probability plots...")
                    prob_files <- plot_prediction_probabilities(
                      result$pred_prob,
                      result$actual_labels,
                      model_name,
                      marker_dirs$test_plots,
                      paste(reg_label, model_name),
                      n_markers
                    )
                  },
                  error = function(e) {
                    log_error(paste("Probability plots failed:", e$message), "Plotting")
                  }
                )

                # STEP 10: Random Forest specific visualisations
                if (model_name == "rf" || model_name == "ranger") {
                  tryCatch(
                    {
                      log_msg("[PLOT] Creating Random Forest visualisations...")
                      dir.create(marker_dirs$forest_plots, recursive = TRUE, showWarnings = FALSE)
                      rf_viz_files <- plot_random_forest_viz(
                        result$model_fit,
                        train_data,
                        result$current_dmrs,
                        marker_dirs$forest_plots,
                        paste(reg_label, model_name),
                        n_markers
                      )
                      if (!is.null(rf_viz_files)) {
                        verbose_msg(paste("Random Forest visualisations created:", length(rf_viz_files), "plots"))
                      }
                    },
                    error = function(e) {
                      log_error(paste("RF visualisations failed:", e$message), "Plotting")
                    }
                  )
                }

                # STEP 11: Confusion matrix plot
                tryCatch(
                  {
                    log_msg("[PLOT] Creating confusion matrix...")

                    # ===== GET GROUP ORDER AND COLORS =====
                    group_names_ordered <- NULL
                    point_colors <- NULL

                    # Priority 1: Check global environment for treatment_processed
                    if (exists("treatment_processed", envir = .GlobalEnv)) {
                      tp <- get("treatment_processed", envir = .GlobalEnv)
                      if (!is.null(tp) && !is.null(tp$group_names)) {
                        group_names_ordered <- tp$group_names
                        point_colors <- tp$group_colors
                      }
                    }

                    # Priority 2: Check global environment for opt
                    if (is.null(group_names_ordered) && exists("opt", envir = .GlobalEnv)) {
                      opt_global <- get("opt", envir = .GlobalEnv)
                      if (!is.null(opt_global$group_names)) {
                        group_names_ordered <- trimws(strsplit(opt_global$group_names, ",")[[1]])
                        if (!is.null(opt_global$group_colors)) {
                          point_colors <- trimws(strsplit(opt_global$group_colors, ",")[[1]])
                          names(point_colors) <- group_names_ordered
                        }
                      }
                    }

                    # Priority 3: Fallback to factor levels
                    if (is.null(group_names_ordered)) {
                      group_names_ordered <- levels(result$actual_labels)
                    }

                    # Set default colors if needed
                    if (is.null(point_colors)) {
                      n_groups <- length(group_names_ordered)
                      # Fallback to MethylSense palette
                      point_colors <- METHYLSENSE_COLORS$Extended[1:n_groups]
                      for (i in seq_along(group_names_ordered)) {
                        nm <- group_names_ordered[i]
                        if (grepl("Control", nm, ignore.case = TRUE)) {
                          point_colors[i] <- METHYLSENSE_COLORS$Control
                        } else if (grepl("Infect|Asper", nm, ignore.case = TRUE)) {
                          point_colors[i] <- METHYLSENSE_COLORS$Infected
                        } else if (grepl("Suspect", nm, ignore.case = TRUE)) point_colors[i] <- METHYLSENSE_COLORS$Suspected
                      }
                      names(point_colors) <- group_names_ordered
                    }

                    log_msg(paste("[PLOT] Confusion matrix order:", paste(group_names_ordered, collapse = " -> ")))
                    log_msg(paste("[PLOT] Confusion matrix colors:", paste(names(point_colors), "=", point_colors, collapse = ", ")))

                    # Convert to character FIRST, then ordered factor
                    pred_results <- data.frame(
                      actual = as.character(result$actual_labels),
                      predicted = as.character(result$pred_class),
                      stringsAsFactors = FALSE
                    )

                    # NOW convert to ordered factors - CRITICAL ORDER
                    pred_results$actual <- factor(pred_results$actual, levels = group_names_ordered)
                    pred_results$predicted <- factor(pred_results$predicted, levels = group_names_ordered)

                    # DEBUG: Verify the order
                    log_msg(paste("[DEBUG] Confusion matrix actual levels:", paste(levels(pred_results$actual), collapse = ", ")))
                    log_msg(paste("[DEBUG] Confusion matrix predicted levels:", paste(levels(pred_results$predicted), collapse = ", ")))
                    log_msg(paste("[DEBUG] Sample data - actual:", paste(head(pred_results$actual), collapse = ", ")))
                    log_msg(paste("[DEBUG] Sample data - predicted:", paste(head(pred_results$predicted), collapse = ", ")))

                    # DEBUG: Verify factor levels
                    log_msg(paste("[DEBUG] Actual levels:", paste(levels(pred_results$actual), collapse = ", ")))
                    log_msg(paste("[DEBUG] Predicted levels:", paste(levels(pred_results$predicted), collapse = ", ")))

                    conf_matrix_plot <- ggplot(pred_results, aes(x = actual, y = predicted, color = actual)) +
                      geom_jitter(alpha = 0.6, width = 0.2, height = 0.2, size = 3) +
                      geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "red", linewidth = 1) +
                      scale_color_manual(
                        values = point_colors,
                        limits = group_names_ordered,
                        breaks = group_names_ordered,
                        drop = FALSE
                      ) +
                      scale_x_discrete(
                        limits = group_names_ordered,
                        breaks = group_names_ordered,
                        drop = FALSE
                      ) +
                      scale_y_discrete(
                        limits = group_names_ordered,
                        breaks = group_names_ordered,
                        drop = FALSE
                      ) +
                      labs(
                        title = paste("Predictions:", model_name, "with", n_markers, "markers"),
                        subtitle = paste("Accuracy:", round(result$accuracy, 3), "| Region:", reg_label),
                        x = "Actual group",
                        y = "Predicted group",
                        colour = "Actual group"
                      ) +
                      theme_methylsense() +
                      theme(
                        plot.title = element_text(size = 14, face = "bold"),
                        axis.text.x = element_text(angle = 45, hjust = 1, size = 11),
                        axis.text.y = element_text(size = 11),
                        legend.position = "bottom",
                        legend.justification = "center",
                        legend.title = element_text(size = 12, face = "bold")
                      )

                    conf_plot_file <- file.path(marker_dirs$test_plots, "confusion_matrix_plot.png")
                    save_plot_universal(conf_matrix_plot, conf_plot_file, width = 8, height = 8)
                    log_msg(paste("[PLOT] Confusion matrix saved:", basename(conf_plot_file)))

                    cv_pred_dir <- file.path(model_dir, "repeated_splits", "tables")
                    read_cv_pred <- function(prefix) {
                      f <- file.path(cv_pred_dir, paste0(prefix, "_predictions_", model_name, "_", n_markers, "markers.csv"))
                      if (file.exists(f)) read.csv(f, stringsAsFactors = FALSE) else NULL
                    }
                    conf_panels <- list(
                      "Independent test set" = pred_results,
                      "Monte Carlo CV" = read_cv_pred("cv"),
                      "Nested CV" = read_cv_pred("nested_cv")
                    )
                    conf_marker_size <- methylsense_size_label(reg_label)
                    if (conf_marker_size == "unknown size") conf_marker_size <- reg_label
                    p_conf_panels <- methylsense_confusion_panels(
                      conf_panels, group_names_ordered,
                      title = sprintf(
                        "Confusion matrices: %s, %d markers of %s", model_name, n_markers, conf_marker_size
                      )
                    )
                    if (!is.null(p_conf_panels)) {
                      n_conf_panels <- length(unique(p_conf_panels$data$panel))
                      conf_panels_file <- file.path(marker_dirs$test_plots, "confusion_matrix_panels.png")
                      save_plot_universal(p_conf_panels, conf_panels_file, width = 1.5 + 4 * n_conf_panels, height = 6.3)
                      log_msg(paste("[PLOT] Confusion matrix panels saved:", basename(conf_panels_file)))
                    }
                  },
                  error = function(e) {
                    log_error(paste("Confusion matrix failed:", e$message), "Plotting")
                    log_error(paste("Error details:", e$message), "Plotting")
                  }
                )

                # STEP 12: Metrics bar plot
                tryCatch(
                  {
                    log_msg("[PLOT] Creating metrics bar plot...")

                    metrics_plot_df <- data.frame(
                      metric = c("Accuracy", "AUC", "Mean_Sensitivity", "Mean_Specificity", "Mean_F1"),
                      value = c(
                        result$accuracy,
                        ifelse(exists("auc") && !is.na(auc), auc, 0),
                        ifelse(exists("sensitivity") && length(sensitivity) > 0, mean(sensitivity, na.rm = TRUE), 0),
                        ifelse(exists("specificity") && length(specificity) > 0, mean(specificity, na.rm = TRUE), 0),
                        ifelse(exists("f1_score") && length(f1_score) > 0, mean(f1_score, na.rm = TRUE), 0)
                      ),
                      stringsAsFactors = FALSE
                    )

                    metrics_plot <- ggplot(metrics_plot_df, aes(x = metric, y = value, fill = metric)) +
                      geom_bar(stat = "identity", alpha = 0.8) +
                      geom_text(aes(label = round(value, 3)), vjust = -0.3) +
                      ylim(0, 1.1) +
                      labs(
                        title = paste("Model performance:", model_name),
                        subtitle = paste(n_markers, "markers | Region:", reg_label),
                        x = "Metric",
                        y = "Score"
                      ) +
                      theme_methylsense() +
                      theme(legend.position = "none")

                    metrics_plot_file <- file.path(marker_dirs$test_plots, "performance_metrics")
                    save_plot_universal(metrics_plot, metrics_plot_file, width = 8, height = 6)
                    verbose_msg(paste("Metrics plot saved:", basename(metrics_plot_file)))
                  },
                  error = function(e) {
                    log_error(paste("Metrics plot failed:", e$message), "Plotting")
                  }
                )

                log_msg(paste("[PLOT] Completed all plots for", model_name, "with", n_markers, "markers"))
              } # END if (opt$create_plots)
              # ===== END PLOTTING SECTION =====
              }, error = function(e) {
                log_msg(paste(
                  "[ERROR] Could not save", model_name, "with", n_markers, "markers:",
                  e$message, "| call:", paste(deparse(e$call), collapse = " ")
                ))
              })
            } else {
              verbose_msg(paste(
                "[SKIP] Skipping", model_name, "model (accuracy:", round(result$accuracy, 3),
                "< threshold:", opt$min_accuracy, ")"
              ))
            }
          }
        } else {
          log_msg(paste(
            "[RUN] No models achieved accuracy >=", opt$min_accuracy,
            "(best:", round(max_accuracy, 3), ") - skipping plots and file saving for", n_markers, "markers"
          ))
        }
      }

      region_end <- Sys.time()
      region_time <- round(as.numeric(region_end - region_start_time, units = "mins"), 1)
      log_msg(paste("[OK] Region", reg_label, "completed in", region_time, "minutes"))
    },
    error = function(e) {
      log_msg(paste(
        "[ERROR] Error processing", reg_label, ":", e$message,
        "| call:", paste(deparse(e$call), collapse = " ")
      ))
      log_msg(paste("Error details:", toString(e)))
      log_msg(paste("Call stack:", paste(deparse(e$call), collapse = " ")))
      traceback()
    }
  )
}

# Final summary
total_end_time <- Sys.time()
total_time <- round(as.numeric(total_end_time - total_start_time, units = "mins"), 1)

log_msg(paste("[SUCCESS] DMR + ML ANALYSIS", SCRIPT_VERSION, "COMPLETE!"))
log_msg(paste("[DATA] Total processing time:", total_time, "minutes"))

if (nrow(results_summary) > 0) {
  log_msg(paste("[DATA] Total models trained:", nrow(results_summary)))

  summary_file <- file.path(opt$output_dir, "report", "analysis_summary.csv")
  dir.create(dirname(summary_file), recursive = TRUE, showWarnings = FALSE)
  write.csv(results_summary, summary_file, row.names = FALSE)
  log_msg(paste("[DATA] Results summary saved to:", basename(summary_file)))

  best_results <- results_summary[order(-results_summary$accuracy), ]
  log_msg("[RUN] Best hold-out results:")

  for (i in 1:min(5, nrow(best_results))) {
    result <- best_results[i, ]
    log_msg(sprintf(
      "[RUN] %s | %s | %d markers | acc %.3f | AUC %.3f",
      result$region, result$model, result$markers, result$accuracy, result$auc
    ))
  }
} else {
  log_msg("[WARN] No models were successfully trained")
}

# ===== CV COMPARISON SUMMARY =====
if (nrow(results_summary) > 0) {
  has_nested <- any(!is.na(results_summary$nested_cv_mean_accuracy))

  if (has_nested) {
    cat("\n")
    log_msg("[RUN] Cross-validation numbers are in run_log.txt and ANALYSIS_REPORT.md")

    cv_comparison <- results_summary[
      !is.na(results_summary$nested_cv_mean_accuracy),
      c(
        "region", "model", "markers",
        "cv_mean_accuracy", "nested_cv_mean_accuracy",
        "cv_optimism_bias"
      )
    ]

    if (nrow(cv_comparison) > 0) {
      for (i in 1:nrow(cv_comparison)) {
        log_msg(sprintf(
          "\n%s - %s (%d markers):",
          cv_comparison$region[i],
          cv_comparison$model[i],
          cv_comparison$markers[i]
        ))
        log_msg(sprintf(
          "  Regular CV:  %.3f (development/comparison)",
          cv_comparison$cv_mean_accuracy[i]
        ))
        log_msg(sprintf(
          "  Nested CV:   %.3f (model retuned per training set)",
          cv_comparison$nested_cv_mean_accuracy[i]
        ))
        log_msg(sprintf(
          "  Bias:        %+.3f",
          cv_comparison$cv_optimism_bias[i]
        ))

        if (abs(cv_comparison$cv_optimism_bias[i]) > 0.05) {
          log_msg("  [WARN] Optimism >5% detected - report nested CV in publications")
        } else if (abs(cv_comparison$cv_optimism_bias[i]) < 0.02) {
          log_msg("  [OK] Minimal bias - both methods agree well")
        } else {
          log_msg("  [INFO] Moderate bias - prefer nested CV for formal reporting")
        }
      }

      log_msg("\n================================================================================")
      log_msg("RECOMMENDATION:")
      log_msg("  * Use REGULAR CV for: Model comparison, feature selection, development")
      log_msg("  * Use NESTED CV for:  Publication, clinical validation, formal claims")
      log_msg("  * Report both in papers to demonstrate robustness")
      log_msg("================================================================================\n")
    }
  }
}
# ===== END CV COMPARISON =====

# ================================================================================
# CPG-LEVEL REPORT (if requested)
# ================================================================================
if (isTRUE(opt$cpg_report)) {
  log_msg("")
  log_msg("================================================================================")
  log_msg("[CPG REPORT] CpG-level report requested")
  log_msg("[CPG REPORT] Pass --cpg_report FALSE to skip this step. DMR tables and models do not need it.")
  log_msg("================================================================================")

  # Check if already completed (caching) - respect --force_cpg
  cpg_tsv_path <- file.path(opt$output_dir, "methylation_at_each_cpg", "cpg_level_dmr_report.tsv")
  if (!file.exists(cpg_tsv_path)) {
    cpg_tsv_path <- file.path(opt$output_dir, "cpg_report", "cpg_level_dmr_report.tsv")
  }
  if (!file.exists(cpg_tsv_path)) {
    cpg_tsv_path <- file.path(opt$output_dir, "cpg_level_report", "cpg_level_dmr_report.tsv")
  }
  if (file.exists(cpg_tsv_path) && !isTRUE(opt$force_cpg)) {
    log_msg(paste("[CPG REPORT] Found existing report:", cpg_tsv_path))
    log_msg("[CPG REPORT] Skipping generation (use --force_cpg to regenerate)")
  } else {
    if (isTRUE(opt$force_cpg) && file.exists(cpg_tsv_path)) {
      log_msg("[CPG REPORT] --force_cpg set, regenerating report...")
    }

    # Collect all DMR summaries from the analysis
    all_dmr_files <- list.files(opt$output_dir,
      pattern = "dmr_summary_.*\\.csv$",
      full.names = TRUE, recursive = TRUE
    )

    if (length(all_dmr_files) > 0) {
      # Read and combine DMR summaries
      all_dmrs <- data.table::rbindlist(lapply(all_dmr_files, function(f) {
        df <- read.csv(f, stringsAsFactors = FALSE)
        df$source_file <- basename(f)
        df
      }), fill = TRUE)

      # Rename columns to match expected format (scaffold -> chr, etc.)
      if ("scaffold" %in% names(all_dmrs) && !"chr" %in% names(all_dmrs)) {
        all_dmrs$chr <- all_dmrs$scaffold
      }

      # Make sure we have required columns
      if (all(c("chr", "start", "end") %in% names(all_dmrs))) {
        log_msg(paste("[CPG REPORT] Found", nrow(all_dmrs), "DMRs from", length(all_dmr_files), "files"))

        # Group colours: same as training plots (treatment_processed / settings / MethylSense palette)
        group_names_parsed <- trimws(strsplit(opt$group_names, ",")[[1]])
        group_colors_parsed <- resolve_cpg_group_colors(
          group_names_parsed, opt$output_dir, opt$group_colors
        )
        log_msg(paste(
          "[CPG REPORT] Group colours for profiles:",
          paste(group_names_parsed, "=", group_colors_parsed, collapse = ", ")
        ))

        # Generate the CpG report
        tryCatch(
          {
            cpg_result <- generate_cpg_report(
              meth_list = meth,
              dmr_df = all_dmrs,
              treatment_vector = as.character(treatment_info),
              output_dir = opt$output_dir,
              group_names = group_names_parsed,
              group_colors = group_colors_parsed,
              top_n_dmrs = opt$cpg_top_dmrs,
              plot_formats = c("png"),
              gtf_file = opt$gtf_file,
              positive_class = opt$positive_class,
              reference_class = opt$reference_class
            )

            if (!is.null(cpg_result)) {
              log_msg("[CPG REPORT] Successfully generated CpG-level report")
            }

            # Export BED file if requested
            if (isTRUE(opt$export_bed)) {
              bed_file <- file.path(opt$output_dir, "methylation_at_each_cpg", "dmr_regions.bed")
              dir.create(dirname(bed_file), recursive = TRUE, showWarnings = FALSE)
              export_ucsc_bed(all_dmrs, bed_file)
            }

            # Generate Genome-Wide Manhattan Plot on Rerun
            # Look for ALL_DMRs file in both main dir and complete_dmr_datasets subdir
            dmr_files <- list.files(opt$output_dir, pattern = "ALL_DMRs_complete_dataset_.*\\.csv", full.names = TRUE, recursive = TRUE)
            if (length(dmr_files) > 0) {
              log_msg(paste("[Plot] Found DMR file for Manhattan plot:", basename(dmr_files[1])))
              generate_dmr_manhattan(dmr_files[1], region_plot_dir_for_table(dmr_files[1]))
            } else {
              log_msg("[WARN] No ALL_DMRs.csv found for Manhattan plot")
            }
          },
          error = function(e) {
            error_msg <- if (is.null(e$message) || e$message == "") conditionMessage(e) else e$message
            log_msg("[ERROR] CPG REPORT GENERATION FAILED")
            log_msg(paste("  Error:", error_msg))
            log_msg("[CPG REPORT] DMR tables and model results are already saved.")
            log_msg("[CPG REPORT] Pass --cpg_report FALSE to skip this step.")
          }
        )
      } else {
        log_msg("[CPG REPORT] DMR files missing required columns (chr, start, end)")
      }
    } else {
      log_msg("[CPG REPORT] No DMR summary files found - skipping CpG report")
    }
  } # End else for cache check
}

# ================================================================================
# GENERATE FINAL ANALYSIS REPORT
# ================================================================================
if (nrow(results_summary) > 0) {
  summary_file <- file.path(opt$output_dir, "report", "analysis_summary.csv")
  if (!file.exists(summary_file)) summary_file <- file.path(opt$output_dir, "analysis_summary.csv")
  if (file.exists(summary_file)) {
    tryCatch(
      {
        generate_final_analysis_report(summary_file, opt$output_dir)
      },
      error = function(e) {
        log_msg(paste("[WARN] Report generation failed:", e$message))
      }
    )
  }
}

log_msg(paste("[DIR] All outputs saved to:", unique_output_dir))
if (methylsense_refresh_plots(
  unique_output_dir,
  sheet = opt$sample_sheet,
  gtf = opt$gtf_file
)) {
  log_msg("[PLOT] Publication figures redrawn with MethylSense_plots.py")
}

# ================================================================================
# OUTPUT DIRECTORY VALIDATION
# ================================================================================
log_msg("")
log_msg("================================================================================")
log_msg("Output directory summary")
log_msg("================================================================================")

# Check for key output files
key_files <- c(
  "report/analysis_summary.csv",
  "report/ANALYSIS_REPORT.md",
  "report/ANALYSIS_REPORT.html"
)

log_msg("[VALIDATION] Checking for key output files...")
for (file_name in key_files) {
  file_path <- file.path(opt$output_dir, file_name)
  if (file.exists(file_path)) {
    file_size <- file.info(file_path)$size
    log_msg(sprintf("  ✓ %s (%s bytes)", file_name, format(file_size, big.mark = ",")))
  } else {
    log_msg(sprintf("  ✗ %s (MISSING)", file_name))
  }
}

# Check subdirectories
subdirs <- c("report", "log", "train_and_test_animals")
if (isTRUE(opt$no_leakage)) subdirs <- c(subdirs, "marker_selection_check")
if (isTRUE(opt$cpg_report)) subdirs <- c(subdirs, "methylation_at_each_cpg")

log_msg("")
log_msg("[VALIDATION] Checking subdirectories...")
for (subdir_name in subdirs) {
  subdir_path <- file.path(opt$output_dir, subdir_name)
  if (dir.exists(subdir_path)) {
    n_files <- length(list.files(subdir_path, recursive = TRUE))
    log_msg(sprintf("  ✓ %s/ (%d files)", subdir_name, n_files))
  } else {
    log_msg(sprintf("  ✗ %s/ (MISSING)", subdir_name))
  }
}

log_msg("================================================================================")

# ================================================================================
# CLEANUP
# ================================================================================
if (!opt$reproducible && exists("cl")) {
  stopCluster(cl)
  log_msg("[CLEANUP] Parallel cluster stopped")
}

console_status_set("analysis complete")
console_write(paste0("[COMPLETE] Analysis complete! | MethylSense ", METHYLSENSE_VERSION, " | analysis script ", SCRIPT_VERSION, "\n"))
