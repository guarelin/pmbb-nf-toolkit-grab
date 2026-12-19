#!/usr/bin/env Rscript
# SPAGRM null model object from residuals, the sparse GRM and pairwise IBD probabilities; saved with saveRDS for the
# per-chromosome marker tests. The call is built from formals() (GRAB's layout changes between versions) and logged.
suppressPackageStartupMessages({ library(optparse); library(GRAB) })
opt <- parse_args(OptionParser(option_list = list(
  make_option("--resid"), make_option("--sparse-grm", dest = "sparse_grm"),
  make_option("--pairwise-ibd", dest = "pairwise_ibd"), make_option("--out")
)))
cat("GRAB", as.character(packageVersion("GRAB")), "\n")
cat("SPAGRM.NullModel formals:", paste(names(formals(SPAGRM.NullModel)), collapse = ", "), "\n")
nf <- names(formals(SPAGRM.NullModel))
args <- list(ResidMatFile = opt$resid, SparseGRMFile = opt$sparse_grm, PairwiseIBDFile = opt$pairwise_ibd)
args <- args[names(args) %in% nf | "..." %in% nf]
cat("SPAGRM.NullModel arguments:", paste(names(args), collapse = ", "), "\n")
obj <- do.call(SPAGRM.NullModel, args)
saveRDS(obj, opt$out)
cat("null model class:", paste(class(obj), collapse = ", "), "\n")
