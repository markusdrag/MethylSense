# MethylSense shared methylation-object reader. Version: 6.1.1. Date: 2026-12-14.
# New files are qs2 (.qs2). Files written by the old qs package (.qs) still open
# when the legacy qs package is installed. The two formats are not interchangeable.
#
# Split datasets (optional, for low-RAM analysis) are a folder with one small
# .qs2 per sample under samples/ plus a manifest.rds. Pass the folder or the
# manifest.rds path to analysis --qs_file. The default loader still writes one
# combined .qs2 unless --split_qs2 is set.

read_methylsense_qs <- function(path) {
  if (!is.character(path) || length(path) != 1L || is.na(path) || !nzchar(path)) {
    stop("read_methylsense_qs: path must be a single non-empty file path")
  }
  if (!file.exists(path)) {
    stop("read_methylsense_qs: file not found: ", path)
  }

  ext <- tolower(tools::file_ext(path))
  if (ext == "qs2") {
    if (!requireNamespace("qs2", quietly = TRUE)) {
      stop(
        "read_methylsense_qs: package 'qs2' is required to read .qs2 files. ",
        "Install it with install.packages('qs2')."
      )
    }
    return(qs2::qs_read(path))
  }

  if (ext == "qs") {
    if (!requireNamespace("qs", quietly = TRUE)) {
      stop(
        "read_methylsense_qs: package 'qs' is required to read legacy .qs files. ",
        "Install it with install.packages('qs'), or convert the file with qs2::qs_save()."
      )
    }
    return(qs::qread(path))
  }

  stop("read_methylsense_qs: expected a .qs2 or .qs file, got: ", path)
}

# Resolve a folder or a manifest.rds path to the absolute manifest.rds path.
# Returns NULL when the path is a normal .qs2 / .qs file.
resolve_methylsense_manifest_path <- function(path) {
  if (!is.character(path) || length(path) != 1L || is.na(path) || !nzchar(path)) {
    return(NULL)
  }
  if (!file.exists(path) && !dir.exists(path)) {
    return(NULL)
  }
  if (dir.exists(path)) {
    candidate <- file.path(path, "manifest.rds")
    if (file.exists(candidate)) return(normalizePath(candidate, mustWork = TRUE))
    return(NULL)
  }
  base <- basename(path)
  if (identical(base, "manifest.rds")) {
    return(normalizePath(path, mustWork = TRUE))
  }
  NULL
}

is_methylsense_split_manifest <- function(path) {
  !is.null(resolve_methylsense_manifest_path(path))
}

read_methylsense_manifest <- function(path) {
  manifest_path <- resolve_methylsense_manifest_path(path)
  if (is.null(manifest_path)) {
    stop(
      "read_methylsense_manifest: expected a split dataset folder or its manifest.rds, got: ",
      path
    )
  }
  man <- readRDS(manifest_path)
  required <- c(
    "format", "version", "root_dir", "sample_id", "rel_path",
    "treatment", "n_cpg", "coverage_median"
  )
  missing <- setdiff(required, names(man))
  if (length(missing) > 0L) {
    stop(
      "read_methylsense_manifest: manifest is missing field(s): ",
      paste(missing, collapse = ", ")
    )
  }
  if (!identical(as.character(man$format), "methylsense_split_qs2")) {
    stop("read_methylsense_manifest: unknown format: ", man$format)
  }
  man$root_dir <- dirname(manifest_path)
  man$manifest_path <- manifest_path
  man
}

read_methylsense_sample <- function(manifest, index) {
  if (!is.list(manifest) || is.null(manifest$rel_path)) {
    stop("read_methylsense_sample: pass a manifest from read_methylsense_manifest()")
  }
  n <- length(manifest$sample_id)
  if (!is.numeric(index) || length(index) != 1L || is.na(index) ||
      index < 1L || index > n) {
    stop("read_methylsense_sample: index must be between 1 and ", n)
  }
  sample_path <- file.path(manifest$root_dir, manifest$rel_path[[index]])
  if (!file.exists(sample_path)) {
    stop("read_methylsense_sample: missing sample file: ", sample_path)
  }
  read_methylsense_qs(sample_path)
}

# Write a methylRawList as a split dataset folder. Returns the folder path.
write_methylsense_split_dataset <- function(meth_list, out_dir,
                                           assembly = NULL,
                                           context = "CpG",
                                           resolution = "base") {
  if (!methods::is(meth_list, "methylRawList") && !is.list(meth_list)) {
    stop("write_methylsense_split_dataset: expected a methylRawList")
  }
  if (!requireNamespace("qs2", quietly = TRUE)) {
    stop("write_methylsense_split_dataset: package 'qs2' is required")
  }
  n <- length(meth_list)
  if (n < 1L) stop("write_methylsense_split_dataset: no samples to write")

  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  samples_dir <- file.path(out_dir, "samples")
  dir.create(samples_dir, recursive = TRUE, showWarnings = FALSE)

  sample_ids <- as.character(methylKit::getSampleID(meth_list))
  treatment <- as.integer(methylKit::getTreatment(meth_list))
  if (length(sample_ids) != n) {
    sample_ids <- vapply(seq_len(n), function(i) {
      sid <- tryCatch(as.character(meth_list[[i]]@sample.id), error = function(e) NA_character_)
      if (is.na(sid) || !nzchar(sid)) paste0("sample_", i) else sid
    }, character(1))
  }
  if (length(treatment) != n) {
    treatment <- rep(0L, n)
  }

  if (is.null(assembly) || !nzchar(as.character(assembly)[1])) {
    assembly <- tryCatch(
      as.character(meth_list[[1]]@assembly),
      error = function(e) "unknown"
    )
  }

  rel_paths <- character(n)
  n_cpg <- integer(n)
  coverage_median <- numeric(n)
  used_names <- character(0)

  for (i in seq_len(n)) {
    safe_id <- gsub("[^A-Za-z0-9._-]+", "_", sample_ids[[i]])
    if (!nzchar(safe_id)) safe_id <- paste0("sample_", i)
    base_id <- safe_id
    suffix <- 2L
    while (safe_id %in% used_names) {
      safe_id <- paste0(base_id, "_", suffix)
      suffix <- suffix + 1L
    }
    used_names <- c(used_names, safe_id)
    rel <- file.path("samples", paste0(safe_id, ".qs2"))
    abs_path <- file.path(out_dir, rel)
    qs2::qs_save(meth_list[[i]], abs_path)
    rel_paths[[i]] <- rel
    df <- tryCatch(methylKit::getData(meth_list[[i]]), error = function(e) NULL)
    if (is.null(df)) {
      n_cpg[[i]] <- 0L
      coverage_median[[i]] <- NA_real_
    } else {
      n_cpg[[i]] <- as.integer(nrow(df))
      coverage_median[[i]] <- if (n_cpg[[i]] > 0L) {
        as.numeric(stats::median(as.numeric(df$coverage), na.rm = TRUE))
      } else {
        NA_real_
      }
    }
  }

  man <- list(
    format = "methylsense_split_qs2",
    version = "1.0",
    root_dir = normalizePath(out_dir, mustWork = TRUE),
    sample_id = sample_ids,
    rel_path = rel_paths,
    treatment = treatment,
    n_cpg = n_cpg,
    coverage_median = coverage_median,
    assembly = as.character(assembly)[1],
    context = as.character(context)[1],
    resolution = as.character(resolution)[1],
    created = format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  )
  saveRDS(man, file.path(out_dir, "manifest.rds"))
  normalizePath(out_dir, mustWork = TRUE)
}

# Convert a monolithic .qs2 / .qs into a split dataset folder.
split_existing_methylsense_qs <- function(qs_path, out_dir = NULL) {
  if (!file.exists(qs_path)) {
    stop("split_existing_methylsense_qs: file not found: ", qs_path)
  }
  meth <- read_methylsense_qs(qs_path)
  if (is.null(out_dir) || !nzchar(out_dir)) {
    stem <- sub("\\.(qs2|qs)$", "", basename(qs_path), ignore.case = TRUE)
    out_dir <- file.path(dirname(qs_path), paste0(stem, "_split"))
  }
  write_methylsense_split_dataset(meth, out_dir)
}
