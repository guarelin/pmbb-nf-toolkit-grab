#!/usr/bin/env Rscript
# Sparse GRM with GRAB (getTempFilesFullGRM for each part, then getSparseGRM). GRAB calls GCTA for this, so the
# image has gcta64 on PATH. The two calls must use the same minMafGRM / maxMissingGRM / nPartsGRM.
suppressPackageStartupMessages({ library(optparse); library(GRAB) })
opt <- parse_args(OptionParser(option_list = list(
  make_option("--plink", help = "PLINK 1 prefix (no extension)"),
  make_option("--n-parts", dest = "n_parts", type = "integer", default = 10),
  make_option("--min-maf", dest = "min_maf", type = "double", default = 0.01),
  make_option("--max-missing", dest = "max_missing", type = "double", default = 0.1),
  make_option("--cutoff", type = "double", default = 0.05),
  make_option("--threads", type = "integer", default = 1),
  make_option("--out", default = "SparseGRM.txt")
)))
cat("GRAB", as.character(packageVersion("GRAB")), "\n")
tmp <- file.path(getwd(), "grm_tmp"); dir.create(tmp, showWarnings = FALSE)
plink <- opt$plink    # GRAB's GRM functions take the PLINK prefix without extension
nf_t <- names(formals(getTempFilesFullGRM)); nf_s <- names(formals(getSparseGRM))
common <- list(PlinkFile = plink, nPartsGRM = opt$n_parts, tempDir = tmp, minMafGRM = opt$min_maf,
               maxMissingGRM = opt$max_missing)
for (part in seq_len(opt$n_parts)) {
  a <- c(common, list(partParallel = part, threadNum = opt$threads))
  cat("part", part, "of", opt$n_parts, "\n")
  do.call(getTempFilesFullGRM, a[names(a) %in% nf_t])
}
a <- c(common, list(SparseGRMFile = opt$out, relatednessCutoff = opt$cutoff))
do.call(getSparseGRM, a[names(a) %in% nf_s])
g <- read.table(opt$out, header = TRUE)
cat(sprintf("sparse GRM: %d entries, %d off-diagonal pairs above %.3f\n", nrow(g), sum(g[[1]] != g[[2]]), opt$cutoff))
