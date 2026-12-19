#!/usr/bin/env Rscript
# Copy GRAB's bundled simulated example (extdata) into the task dir under fixed names, for -profile test:
#   example_pheno.txt, example_geno1.{bed,bim,fam}, example_sparseGRM.txt, example_refaf.txt, example_pairwiseIBD.txt
# File names as in GRAB 0.2.5's extdata.
ext <- system.file("extdata", package = "GRAB")
f <- list.files(ext)
cat("GRAB", as.character(packageVersion("GRAB")), "extdata:", paste(f, collapse = ", "), "\n")
one <- function(pattern, what) {
  hit <- grep(pattern, f, ignore.case = TRUE, value = TRUE)
  if (!length(hit)) stop("no ", what, " in GRAB extdata matching ", pattern)
  file.path(ext, hit[1])
}
# Exact names: GRAB 0.2.5 also ships simuPLINK_RV (rare variants, other IDs), which list.files() can sort first
file.copy(one("^simuPHENO\\.txt$", "phenotype file"), "example_pheno.txt")
file.copy(one("^SparseGRM\\.txt$", "sparse GRM"), "example_sparseGRM.txt")
file.copy(one("^simuRefAf\\.txt$", "reference allele frequencies"), "example_refaf.txt")
file.copy(one("^PairwiseIBD\\.txt$", "pairwise IBD"), "example_pairwiseIBD.txt")
bed <- one("^simuPLINK\\.bed$", "PLINK .bed")
for (e in c("bed", "bim", "fam")) file.copy(sub("\\.bed$", paste0(".", e), bed), paste0("example_geno1.", e))
cat("phenotype columns:", paste(names(read.table("example_pheno.txt", header = TRUE, nrows = 1)), collapse = ", "), "\n")
