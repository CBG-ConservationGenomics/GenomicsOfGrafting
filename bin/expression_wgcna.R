#!/usr/bin/env Rscript
# WGCNA for one (study_id, species_id) directory prepared by expression_wgcna.py.
# The matrix is already log2(median-of-ratios count + 1). This script chooses
# the soft-threshold power, writes module membership and kME, eigengenes, and
# the eigengene correlation with graft classes when control_class is filled.

args <- commandArgs(trailingOnly = TRUE)
input <- NULL
threads <- 1L
i <- 1L
while (i <= length(args)) {
  key <- args[[i]]
  if (i == length(args)) {
    stop("Missing value for ", key)
  }
  value <- args[[i + 1L]]
  if (key == "--input") {
    input <- value
  } else if (key == "--threads") {
    threads <- as.integer(value)
  } else {
    stop("Unknown argument: ", key)
  }
  i <- i + 2L
}
if (is.null(input) || !dir.exists(input)) {
  stop("--input must be a prepared group directory")
}
if (is.na(threads) || threads < 1L) {
  threads <- 1L
}

suppressPackageStartupMessages(library(WGCNA))
if (threads > 1L) {
  allowWGCNAThreads(threads)
} else {
  disableWGCNAThreads()
}

WAIT_NOTE <- "class correlation waited for the sample sheet"
ONE_CLASS_NOTE <- "only one graft class is filled, so the eigengene correlation was not estimated"

num <- function(x) {
  if (length(x) != 1L || is.na(x)) {
    return("")
  }
  sprintf("%.6g", as.numeric(x))
}

write_tsv <- function(path, frame) {
  write.table(frame, path, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
}

meta <- read.delim(file.path(input, "meta.tsv"), stringsAsFactors = FALSE)
study_id <- meta$study_id[[1]]
species_id <- meta$species_id[[1]]
message(sprintf("[wgcna] %s %s", study_id, species_id))

raw <- read.delim(file.path(input, "matrix.tsv"), check.names = FALSE, stringsAsFactors = FALSE)
genes <- as.character(raw[[1]])
expr <- as.matrix(raw[, -1, drop = FALSE])
storage.mode(expr) <- "numeric"
datExpr <- as.data.frame(t(expr))
colnames(datExpr) <- genes

sample_sheet <- read.delim(file.path(input, "samples.tsv"), stringsAsFactors = FALSE)
classes <- sample_sheet$control_class[match(rownames(datExpr), sample_sheet$sample)]
classes[is.na(classes)] <- ""
classes <- as.character(classes)

gsg <- goodSamplesGenes(datExpr, verbose = 0)
datExpr <- datExpr[gsg$goodSamples, gsg$goodGenes, drop = FALSE]
classes <- classes[gsg$goodSamples]
if (ncol(datExpr) < 4L || nrow(datExpr) < 4L) {
  stop("Too few genes or samples remain after WGCNA sample and gene checks")
}

choose_power <- function(datExpr) {
  powers <- 1:20
  sft <- tryCatch(
    pickSoftThreshold(
      datExpr,
      powerVector = powers,
      networkType = "signed",
      RsquaredCut = 0.80,
      verbose = 0
    ),
    error = function(e) e
  )
  if (inherits(sft, "error")) {
    return(list(
      power = 6L,
      r2 = NA_real_,
      meank = NA_real_,
      note = paste("pickSoftThreshold failed; power 6 was used.", conditionMessage(sft))
    ))
  }
  fit <- sft$fitIndices
  estimate <- sft$powerEstimate
  if (!is.null(estimate) && length(estimate) == 1L && is.finite(estimate)) {
    power <- as.integer(estimate)
    note <- "smallest power with signed scale-free R^2 at least 0.80"
  } else {
    ok <- which(is.finite(fit$SFT.R.sq))
    if (length(ok) == 0L) {
      return(list(
        power = 6L,
        r2 = NA_real_,
        meank = NA_real_,
        note = "no scale-free fit; power 6 was used"
      ))
    }
    power <- as.integer(fit$Power[ok[which.max(fit$SFT.R.sq[ok])]])
    note <- "no power reached R^2 0.80; the highest scale-free fit was used"
  }
  row <- fit[fit$Power == power, , drop = FALSE]
  list(
    power = power,
    r2 = row$SFT.R.sq[[1]],
    meank = row[["mean.k."]][[1]],
    note = note
  )
}

chosen <- choose_power(datExpr)
n_genes <- ncol(datExpr)
min_module <- min(30L, max(4L, as.integer(floor(n_genes / 5))))
message(sprintf(
  "[wgcna] %s %s power %s (%s)",
  study_id, species_id, chosen$power, chosen$note
))

net <- blockwiseModules(
  datExpr,
  power = chosen$power,
  networkType = "signed",
  TOMType = "signed",
  minModuleSize = min_module,
  reassignThreshold = 0,
  mergeCutHeight = 0.25,
  numericLabels = FALSE,
  pamRespectsDendro = FALSE,
  saveTOMs = FALSE,
  verbose = 0
)

colors <- net$colors
if (is.null(names(colors))) {
  names(colors) <- colnames(datExpr)
}
kme <- signedKME(datExpr, net$MEs, outputColumnName = "kME")
gene_ids <- colnames(datExpr)
kme_value <- vapply(gene_ids, function(gene) {
  column <- paste0("kME", colors[[gene]])
  if (is.na(colors[[gene]]) || !column %in% colnames(kme) || !gene %in% rownames(kme)) {
    return(NA_real_)
  }
  as.numeric(kme[gene, column])
}, numeric(1))

write_tsv(
  file.path(input, "membership.tsv"),
  data.frame(
    gene_id = gene_ids,
    module = as.character(colors[gene_ids]),
    kME = vapply(kme_value, num, character(1)),
    stringsAsFactors = FALSE
  )
)

# Gene dendrogram per block with the Dynamic Tree Cut and merged module colors,
# so the report can draw the WGCNA dendrogram-and-colors figure.
col_hex <- function(x) {
  x <- as.character(x)
  x[is.na(x) | !nzchar(x)] <- "grey"
  vapply(x, function(one) {
    tryCatch(grDevices::rgb(t(grDevices::col2rgb(one)), maxColorValue = 255), error = function(e) "#999999")
  }, character(1), USE.NAMES = FALSE)
}
dendro_written <- tryCatch({
  unmerged <- net$unmergedColors
  if (is.null(unmerged)) unmerged <- colors
  unmerged <- as.character(unmerged)
  merged_all <- as.character(colors)
  merge_frames <- list()
  leaf_frames <- list()
  for (b in seq_along(net$dendrograms)) {
    tree <- net$dendrograms[[b]]
    idx <- net$blockGenes[[b]]
    if (is.null(tree) || length(idx) < 2L || length(tree$order) != length(idx)) {
      next
    }
    merge_frames[[length(merge_frames) + 1L]] <- data.frame(
      block = b,
      step = seq_len(nrow(tree$merge)),
      left = tree$merge[, 1],
      right = tree$merge[, 2],
      height = vapply(tree$height, num, character(1)),
      stringsAsFactors = FALSE
    )
    leaf_frames[[length(leaf_frames) + 1L]] <- data.frame(
      block = b,
      leaf = seq_along(idx),
      gene_id = colnames(datExpr)[idx],
      position = match(seq_along(idx), tree$order),
      dynamic = unmerged[idx],
      merged = merged_all[idx],
      dynamic_hex = col_hex(unmerged[idx]),
      merged_hex = col_hex(merged_all[idx]),
      stringsAsFactors = FALSE
    )
  }
  if (length(merge_frames) > 0L) {
    write_tsv(file.path(input, "dendrogram.tsv"), do.call(rbind, merge_frames))
    write_tsv(file.path(input, "dendrogram_leaves.tsv"), do.call(rbind, leaf_frames))
  }
  TRUE
}, error = function(e) {
  message("[wgcna] dendrogram export skipped: ", conditionMessage(e))
  FALSE
})

me <- net$MEs
eigen_sample <- character(0)
eigen_module <- character(0)
eigen_value <- character(0)
for (column in colnames(me)) {
  module <- sub("^ME", "", column)
  eigen_sample <- c(eigen_sample, rownames(me))
  eigen_module <- c(eigen_module, rep(module, nrow(me)))
  eigen_value <- c(eigen_value, vapply(me[[column]], num, character(1)))
}
write_tsv(
  file.path(input, "eigengenes.tsv"),
  data.frame(
    sample = eigen_sample,
    module = eigen_module,
    eigengene = eigen_value,
    stringsAsFactors = FALSE
  )
)

write_tsv(
  file.path(input, "power.tsv"),
  data.frame(
    n_samples = nrow(datExpr),
    n_genes = n_genes,
    power = chosen$power,
    scale_free_r2 = num(chosen$r2),
    mean_connectivity = num(chosen$meank),
    power_note = chosen$note,
    stringsAsFactors = FALSE
  )
)

filled <- nzchar(classes)
trait_module <- character(0)
trait_class <- character(0)
trait_cor <- character(0)
trait_p <- character(0)
trait_n <- character(0)
trait_note <- character(0)
add_trait <- function(module, class_name, correlation, pvalue, n_used, note) {
  trait_module <<- c(trait_module, module)
  trait_class <<- c(trait_class, class_name)
  trait_cor <<- c(trait_cor, correlation)
  trait_p <<- c(trait_p, pvalue)
  trait_n <<- c(trait_n, as.character(n_used))
  trait_note <<- c(trait_note, note)
}

if (!any(filled)) {
  add_trait("", "", "", "", nrow(datExpr), WAIT_NOTE)
} else {
  present <- unique(classes[filled])
  if (length(present) < 2L) {
    add_trait("", present[[1]], "", "", sum(filled), ONE_CLASS_NOTE)
  } else {
    use <- which(filled)
    for (class_name in present) {
      trait <- as.numeric(classes[use] == class_name)
      for (column in colnames(me)) {
        module <- sub("^ME", "", column)
        values <- me[use, column]
        if (isTRUE(sd(values) == 0) || isTRUE(sd(trait) == 0)) {
          add_trait(module, class_name, "", "", length(use), "no variance for this class contrast")
          next
        }
        tested <- tryCatch(
          cor.test(values, trait, method = "pearson"),
          error = function(e) e
        )
        if (inherits(tested, "error")) {
          add_trait(module, class_name, "", "", length(use), conditionMessage(tested))
        } else {
          add_trait(module, class_name, num(unname(tested$estimate)), num(tested$p.value), length(use), "")
        }
      }
    }
  }
}

write_tsv(
  file.path(input, "traits.tsv"),
  data.frame(
    module = trait_module,
    control_class = trait_class,
    correlation = trait_cor,
    pvalue = trait_p,
    n_samples = trait_n,
    note = trait_note,
    stringsAsFactors = FALSE
  )
)
