#!/usr/bin/env Rscript
# Step 01b -- export each cohort's native gene order.
#
# Writes, per cohort, the gene symbols in the order they appear in the
# ORCESTRA MultiAssayExperiment (after dropping rows without a symbol) to
# data/roworder/<cohort>.txt, and a summary of duplicate-symbol counts to
# results/cohort_row_order.csv.
#
# Only the as-published ssGSEA reconstruction needs this: its tie-breaking
# among genes at the detection floor depends on row order.
#
# Usage:  Rscript R/01b_export_row_order.R

suppressPackageStartupMessages({
  library(MultiAssayExperiment)
  library(SummarizedExperiment)
})

raw <- file.path("data", "raw")
out <- file.path("data", "roworder")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
dir.create("results", showWarnings = FALSE)

res <- list()
for (f in sort(list.files(raw, pattern = "\\.rds$", full.names = TRUE))) {
  cohort <- sub("^ICB_", "", sub("\\.rds$", "", basename(f)))
  mae <- suppressWarnings(readRDS(f))
  exps <- names(experiments(mae))
  w <- c("expr_gene_tpm", "expr", "expr_gene_counts")
  w <- w[w %in% exps]
  if (!length(w)) next
  se <- experiments(mae)[[w[1]]]
  rd <- rowData(se)
  sym <- if ("gene_name" %in% colnames(rd)) as.character(rd$gene_name) else rownames(se)
  keep <- !is.na(sym) & nzchar(sym)
  sym <- sym[keep]
  writeLines(sym, file.path(out, paste0(cohort, ".txt")))
  res[[cohort]] <- data.frame(
    cohort = cohort, n_rows = length(sym), n_dup_rows = sum(duplicated(sym)),
    symbols_sorted = !is.unsorted(sym),
    rownames_are_symbols = identical(rownames(se)[keep], sym),
    first_rowname = rownames(se)[1], stringsAsFactors = FALSE
  )
}
r <- do.call(rbind, res)
write.csv(r, file.path("results", "cohort_row_order.csv"), row.names = FALSE)
print(r, row.names = FALSE)
