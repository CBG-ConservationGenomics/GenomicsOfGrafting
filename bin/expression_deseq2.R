#!/usr/bin/env Rscript
# DESeq2 for the contrasts in deseq_plan.tsv (written by expression_de.py plan).
# One model (~ condition) per study and species, fitted on every gene with enough
# reads; each planned contrast is a Wald test from that model.

suppressPackageStartupMessages({
  library(DESeq2)
  library(BiocParallel)
})

args <- commandArgs(trailingOnly = TRUE)
opt <- list(counts = NULL, plan = NULL, out = "deseq_raw.tsv", threads = "1", min_count = "10")
i <- 1
while (i <= length(args)) {
  key <- sub("^--", "", args[i])
  key <- gsub("-", "_", key)
  opt[[key]] <- args[i + 1]
  i <- i + 2
}
threads <- max(1L, as.integer(opt$threads))
min_count <- as.integer(opt$min_count)
register(if (threads > 1) MulticoreParam(threads) else SerialParam())

fields <- c("gene_id", "study_id", "species_id", "contrast", "reference", "condition",
            "base_mean", "log2_fold_change", "lfc_se", "stat", "pvalue", "padj",
            "n_reference", "n_condition")

write_rows <- function(rows) {
  if (length(rows) == 0) {
    writeLines(paste(fields, collapse = "\t"), opt$out)
    return(invisible())
  }
  out <- do.call(rbind, rows)
  write.table(out[, fields], opt$out, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}

plan <- if (file.exists(opt$plan) && file.info(opt$plan)$size > 0) {
  read.delim(opt$plan, colClasses = "character", na.strings = character(0), check.names = FALSE)
} else {
  data.frame()
}
if (nrow(plan) == 0) {
  message("[deseq2] no contrast has two samples on each side")
  write_rows(list())
  quit(save = "no")
}

counts <- read.delim(opt$counts, check.names = FALSE, colClasses = "character")
id_col <- intersect(c("gene_id", "gene", "locus_id"), names(counts))[1]
genes <- counts[[id_col]]
sample_cols <- setdiff(names(counts), c("gene_id", "gene", "locus_id"))
mat <- vapply(sample_cols, function(col) suppressWarnings(as.numeric(counts[[col]])), numeric(length(genes)))
mat <- matrix(mat, nrow = length(genes), dimnames = list(genes, sample_cols))
mat[is.na(mat) | mat < 0] <- 0
# featureCounts gives integers; EAGLE-RC partner assignment can split reads.
mat <- round(mat)
storage.mode(mat) <- "integer"
mat <- mat[!duplicated(rownames(mat)) & nzchar(rownames(mat)), , drop = FALSE]

split_semi <- function(x) strsplit(x, ";", fixed = TRUE)[[1]]
rows <- list()
groups <- unique(plan[, c("study_id", "species_id")])
for (g in seq_len(nrow(groups))) {
  study <- groups$study_id[g]
  species <- groups$species_id[g]
  sub <- plan[plan$study_id == study & plan$species_id == species, , drop = FALSE]
  samples <- split_semi(sub$model_samples[1])
  conditions <- split_semi(sub$model_conditions[1])
  keep_s <- samples %in% colnames(mat)
  samples <- samples[keep_s]
  conditions <- conditions[keep_s]
  # Condition names can hold characters DESeq2 rejects as factor levels.
  levels_raw <- unique(conditions)
  codes <- setNames(paste0("c", seq_along(levels_raw)), levels_raw)
  coldata <- data.frame(row.names = samples, condition = factor(codes[conditions], levels = codes))
  m <- mat[, samples, drop = FALSE]
  smallest <- max(2L, min(table(coldata$condition)))
  m <- m[rowSums(m >= min_count) >= smallest, , drop = FALSE]
  label <- paste(study, species)
  if (nrow(m) < 100) {
    message(sprintf("[deseq2] %s: %d genes pass the read filter; skipped", label, nrow(m)))
    next
  }
  fit <- tryCatch({
    dds <- DESeqDataSetFromMatrix(m, coldata, design = ~ condition)
    DESeq(dds, parallel = threads > 1, quiet = TRUE)
  }, error = function(e) {
    message(sprintf("[deseq2] %s: parametric fit failed (%s); retrying with a local dispersion fit", label, conditionMessage(e)))
    tryCatch({
      dds <- DESeqDataSetFromMatrix(m, coldata, design = ~ condition)
      DESeq(dds, fitType = "local", parallel = threads > 1, quiet = TRUE)
    }, error = function(e2) {
      message(sprintf("[deseq2] %s: %s", label, conditionMessage(e2)))
      NULL
    })
  })
  if (is.null(fit)) next
  for (k in seq_len(nrow(sub))) {
    res <- results(fit, contrast = c("condition", codes[[sub$condition[k]]], codes[[sub$reference[k]]]),
                   alpha = 0.05, parallel = threads > 1)
    rows[[length(rows) + 1]] <- data.frame(
      gene_id = rownames(res),
      study_id = study,
      species_id = species,
      contrast = sub$contrast[k],
      reference = sub$reference[k],
      condition = sub$condition[k],
      base_mean = signif(res$baseMean, 6),
      log2_fold_change = signif(res$log2FoldChange, 6),
      lfc_se = signif(res$lfcSE, 6),
      stat = signif(res$stat, 6),
      pvalue = signif(res$pvalue, 6),
      padj = signif(res$padj, 6),
      n_reference = length(split_semi(sub$reference_samples[k])),
      n_condition = length(split_semi(sub$condition_samples[k])),
      stringsAsFactors = FALSE
    )
    message(sprintf("[deseq2] %s %s: %d genes tested, %d with padj < 0.05",
                    label, sub$contrast[k], sum(!is.na(res$padj)), sum(res$padj < 0.05, na.rm = TRUE)))
  }
}
write_rows(rows)
