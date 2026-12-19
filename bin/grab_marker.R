#!/usr/bin/env Rscript
# GRAB.Marker for one chromosome (or one genotype file) from a saved null model object (SPAGRM; GRAB picks the method
# from the object's class). Writes <out>.grab.txt and <out>.n.txt (samples in the residual file with genotypes).
suppressPackageStartupMessages({ library(optparse); library(data.table); library(GRAB) })
opt <- parse_args(OptionParser(option_list = list(
  make_option("--obj"), make_option("--geno", help = "PLINK 1 prefix (no extension)"),
  make_option("--resid"), make_option("--out")
)))
cat("GRAB", as.character(packageVersion("GRAB")), "\n")
obj <- readRDS(opt$obj)
fam <- fread(paste0(opt$geno, ".fam"), header = FALSE, colClasses = "character")
res <- fread(opt$resid, colClasses = list(character = 1))
n <- sum(res[[1]] %in% fam$V2)
cat(sprintf("samples with residuals: %d; with genotypes: %d\n", nrow(res), n))
writeLines(as.character(n), paste0(opt$out, ".n.txt"))
raw <- paste0(opt$out, ".grab.txt")
GRAB.Marker(obj, GenoFile = paste0(opt$geno, ".bed"), OutputFile = raw)
out <- fread(raw, data.table = FALSE)
cat(sprintf("markers tested: %d; output columns: %s\n", nrow(out), paste(names(out), collapse = ", ")))
