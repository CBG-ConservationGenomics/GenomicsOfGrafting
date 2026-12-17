#!/usr/bin/env Rscript
# Cross-species WGCNA module preservation via WGCNA::modulePreservation.
# Reads a plan TSV prepared by expression_wgcna_compare.py, where each row
# names one ordered (ref_dataset, test_dataset, og_mode) comparison and the
# matching ref/test expression matrices (rows = orthogroups, cols = samples)
# and reference module color vector.

args <- commandArgs(trailingOnly = TRUE)
plan_path <- NULL
out_path <- NULL
threads <- 1L
permutations <- 100L
i <- 1L
while (i <= length(args)) {
  key <- args[[i]]
  if (i == length(args)) {
    stop("Missing value for ", key)
  }
  value <- args[[i + 1L]]
  if (key == "--plan") {
    plan_path <- value
  } else if (key == "--out") {
    out_path <- value
  } else if (key == "--threads") {
    threads <- as.integer(value)
  } else if (key == "--permutations") {
    permutations <- as.integer(value)
  } else {
    stop("Unknown argument: ", key)
  }
  i <- i + 2L
}
if (is.null(plan_path) || is.null(out_path)) {
  stop("--plan and --out are required")
}
if (is.na(threads) || threads < 1L) {
  threads <- 1L
}
if (is.na(permutations) || permutations < 0L) {
  permutations <- 100L
}

OUT_COLS <- c(
  "ref_dataset", "ref_species", "test_dataset", "test_species", "og_mode",
  "module", "module_size", "n_shared_features", "n_ref_samples", "n_test_samples",
  "z_summary", "z_density", "z_connectivity", "median_rank", "interpretation", "note"
)

write_empty <- function(path) {
  df <- as.data.frame(setNames(replicate(length(OUT_COLS), character(0), simplify = FALSE), OUT_COLS))
  write.table(df, path, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
}

if (!file.exists(plan_path) || file.info(plan_path)$size == 0) {
  write_empty(out_path)
  quit(save = "no", status = 0)
}

plan <- tryCatch(
  read.delim(plan_path, stringsAsFactors = FALSE, check.names = FALSE,
             colClasses = "character", na.strings = character(0)),
  error = function(e) NULL
)
if (is.null(plan) || nrow(plan) == 0L) {
  write_empty(out_path)
  quit(save = "no", status = 0)
}

num_fmt <- function(x) {
  if (length(x) != 1L || is.na(x) || !is.finite(x)) {
    return("")
  }
  sprintf("%.6g", as.numeric(x))
}

interpret_z <- function(mod, z) {
  if (mod == "gold") {
    return("baseline_gold")
  }
  if (mod %in% c("grey", "gray")) {
    return("unassigned_grey")
  }
  if (is.na(z) || !is.finite(z)) {
    return("skipped")
  }
  if (z > 10) {
    return("strong")
  }
  if (z > 2) {
    return("moderate_weak")
  }
  "not_preserved"
}

rows_out <- list()
add_row <- function(...) {
  rows_out[[length(rows_out) + 1L]] <<- list(...)
}

if (permutations == 0L) {
  for (idx in seq_len(nrow(plan))) {
    r <- plan[idx, , drop = FALSE]
    add_row(
      ref_dataset = r$ref_dataset, ref_species = r$ref_species,
      test_dataset = r$test_dataset, test_species = r$test_species,
      og_mode = r$og_mode, module = "", module_size = "",
      n_shared_features = r$n_shared_features,
      n_ref_samples = r$n_ref_samples, n_test_samples = r$n_test_samples,
      z_summary = "", z_density = "", z_connectivity = "", median_rank = "",
      interpretation = "skipped",
      note = "skipped (--wgcna_preservation_permutations 0)"
    )
  }
  df <- do.call(rbind, lapply(rows_out, as.data.frame, stringsAsFactors = FALSE))
  write.table(df[, OUT_COLS, drop = FALSE], out_path, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
  quit(save = "no", status = 0)
}

suppressPackageStartupMessages(library(WGCNA))
if (threads > 1L) {
  allowWGCNAThreads(threads)
} else {
  disableWGCNAThreads()
}

read_matrix <- function(path) {
  raw <- read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
  feats <- as.character(raw[[1]])
  mat <- as.matrix(raw[, -1, drop = FALSE])
  storage.mode(mat) <- "numeric"
  dat <- as.data.frame(t(mat))
  colnames(dat) <- feats
  dat
}

for (idx in seq_len(nrow(plan))) {
  r <- plan[idx, , drop = FALSE]
  ref_ds <- as.character(r$ref_dataset)
  ref_sp <- as.character(r$ref_species)
  test_ds <- as.character(r$test_dataset)
  test_sp <- as.character(r$test_species)
  mode <- as.character(r$og_mode)
  plan_dir <- dirname(plan_path)
  ref_file <- file.path(plan_dir, as.character(r$ref_matrix))
  test_file <- file.path(plan_dir, as.character(r$test_matrix))
  col_file <- file.path(plan_dir, as.character(r$ref_colors))

  if (nzchar(as.character(r$skip_reason))) {
    add_row(
      ref_dataset = ref_ds, ref_species = ref_sp,
      test_dataset = test_ds, test_species = test_sp,
      og_mode = mode, module = "", module_size = "",
      n_shared_features = as.character(r$n_shared_features),
      n_ref_samples = as.character(r$n_ref_samples),
      n_test_samples = as.character(r$n_test_samples),
      z_summary = "", z_density = "", z_connectivity = "", median_rank = "",
      interpretation = "skipped",
      note = as.character(r$skip_reason)
    )
    next
  }

  message(sprintf("[wgcna-compare] modulePreservation %s -> %s (%s, %d perms)", ref_ds, test_ds, mode, permutations))
  res <- tryCatch({
    ref_dat <- read_matrix(ref_file)
    test_dat <- read_matrix(test_file)
    col_df <- read.delim(col_file, stringsAsFactors = FALSE)
    colors <- as.character(col_df$module[match(colnames(ref_dat), col_df$orthogroup_id)])
    colors[is.na(colors)] <- "grey"

    # Keep only finite-variance features present in both datasets
    ref_sd <- vapply(ref_dat, function(x) sd(x, na.rm = TRUE), numeric(1))
    test_sd <- vapply(test_dat, function(x) sd(x, na.rm = TRUE), numeric(1))
    keep <- is.finite(ref_sd) & ref_sd > 0 & is.finite(test_sd) & test_sd > 0 &
      colnames(ref_dat) == colnames(test_dat)
    ref_dat <- ref_dat[, keep, drop = FALSE]
    test_dat <- test_dat[, keep, drop = FALSE]
    colors <- colors[keep]

    non_grey <- table(colors[!colors %in% c("grey", "gray")])
    if (ncol(ref_dat) < 20L || sum(non_grey >= 2L) < 1L) {
      stop("fewer than 20 shared variable features or no non-grey module with >= 2 features")
    }

    multi_expr <- list(ref = list(data = ref_dat), test = list(data = test_dat))
    multi_color <- list(ref = colors)
    mp <- modulePreservation(
      multi_expr,
      multi_color,
      referenceNetworks = 1,
      nPermutations = permutations,
      networkType = "signed",
      corFnc = "cor",
      quickCor = 0,
      maxModuleSize = 5000,
      maxGoldModuleSize = 1000,
      randomSeed = 42,
      verbose = 0
    )
    z_tab <- mp$preservation$Z$ref.ref$inColumnsAlsoPresentIn.test
    rank_tab <- mp$preservation$observed$ref.ref$inColumnsAlsoPresentIn.test
    list(
      z = z_tab,
      rank = rank_tab,
      n_feat = ncol(ref_dat),
      n_ref = nrow(ref_dat),
      n_test = nrow(test_dat)
    )
  }, error = function(e) e)

  if (inherits(res, "error")) {
    add_row(
      ref_dataset = ref_ds, ref_species = ref_sp,
      test_dataset = test_ds, test_species = test_sp,
      og_mode = mode, module = "", module_size = "",
      n_shared_features = as.character(r$n_shared_features),
      n_ref_samples = as.character(r$n_ref_samples),
      n_test_samples = as.character(r$n_test_samples),
      z_summary = "", z_density = "", z_connectivity = "", median_rank = "",
      interpretation = "skipped",
      note = conditionMessage(res)
    )
    next
  }

  z_tab <- res$z
  rank_tab <- res$rank
  mods <- rownames(z_tab)
  for (mod in mods) {
    z_sum <- if ("Zsummary.pres" %in% colnames(z_tab)) as.numeric(z_tab[mod, "Zsummary.pres"]) else NA_real_
    z_den <- if ("Zdensity.pres" %in% colnames(z_tab)) as.numeric(z_tab[mod, "Zdensity.pres"]) else NA_real_
    z_con <- if ("Zconnectivity.pres" %in% colnames(z_tab)) as.numeric(z_tab[mod, "Zconnectivity.pres"]) else NA_real_
    m_size <- if ("moduleSize" %in% colnames(z_tab)) as.character(z_tab[mod, "moduleSize"]) else ""
    m_rank <- if (!is.null(rank_tab) && mod %in% rownames(rank_tab) && "medianRank.pres" %in% colnames(rank_tab)) {
      as.numeric(rank_tab[mod, "medianRank.pres"])
    } else {
      NA_real_
    }
    add_row(
      ref_dataset = ref_ds, ref_species = ref_sp,
      test_dataset = test_ds, test_species = test_sp,
      og_mode = mode, module = mod, module_size = m_size,
      n_shared_features = as.character(res$n_feat),
      n_ref_samples = as.character(res$n_ref),
      n_test_samples = as.character(res$n_test),
      z_summary = num_fmt(z_sum),
      z_density = num_fmt(z_den),
      z_connectivity = num_fmt(z_con),
      median_rank = num_fmt(m_rank),
      interpretation = interpret_z(mod, z_sum),
      note = ""
    )
  }
}

if (length(rows_out) == 0L) {
  write_empty(out_path)
} else {
  df <- do.call(rbind, lapply(rows_out, as.data.frame, stringsAsFactors = FALSE))
  write.table(df[, OUT_COLS, drop = FALSE], out_path, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
}
