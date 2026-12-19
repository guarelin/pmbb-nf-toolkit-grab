#!/usr/bin/env Rscript
# Pairwise IBD probabilities for the related pairs in the sparse GRM (GRAB getPairwiseIBD), needed by SPAGRM.
# GRAB takes the PLINK prefix without extension (PlinkPrefix in 0.2.5, PlinkFile in older docs). The call is built
# from formals() and logged.
suppressPackageStartupMessages({ library(optparse); library(GRAB) })
opt <- parse_args(OptionParser(option_list = list(
  make_option("--plink", help = "PLINK 1 prefix (no extension)"), make_option("--sparse-grm", dest = "sparse_grm"),
  make_option("--min-maf", dest = "min_maf", type = "double", default = 0.01), make_option("--out")
)))
cat("GRAB", as.character(packageVersion("GRAB")), "\n")
cat("getPairwiseIBD formals:", paste(names(formals(getPairwiseIBD)), collapse = ", "), "\n")
tmp <- file.path(getwd(), "ibd_tmp"); dir.create(tmp, showWarnings = FALSE)
# GRAB 0.2.5 reads allele frequencies from a PLINK 1.9 --freq file (default <PlinkPrefix>.frq); make it if missing.
frq <- paste0(opt$plink, ".frq")
if (!file.exists(frq)) {
  rc <- system2("plink", c("--bfile", opt$plink, "--freq", "--allow-no-sex", "--out", opt$plink), stdout = FALSE)
  if (rc != 0 || !file.exists(frq)) stop("plink --freq failed for ", opt$plink)
}
nf <- names(formals(getPairwiseIBD))
# output argument: PairwiseIBDOutput in 0.2.5 (PairwiseIBDFile in older docs)
args <- list(PlinkPrefix = opt$plink, PlinkFile = opt$plink, SparseGRMFile = opt$sparse_grm,
             PairwiseIBDOutput = opt$out, PairwiseIBDFile = opt$out, frqFile = frq,
             tempDir = tmp, minMafIBD = opt$min_maf)
args <- args[names(args) %in% nf | "..." %in% nf]
cat("getPairwiseIBD arguments:", paste(names(args), collapse = ", "), "\n")
do.call(getPairwiseIBD, args)
cat("pairs:", nrow(read.table(opt$out, header = TRUE)), "\n")
