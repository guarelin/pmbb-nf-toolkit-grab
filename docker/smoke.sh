#!/bin/sh
# Image smoke test (CONVENTIONS.md, Image rule). Runs at build time and again in CI without the entrypoint, as a
# non-root user, the way Singularity runs tasks. Checks every tool the pipeline calls, prints the GRAB version, the
# arguments of the GRAB functions bin/ calls (their layout has changed between versions) and the example data.
set -eu
ps --version >/dev/null
plink --version
gcta64 --version 2>&1 | head -3 || true
command -v gcta64
Rscript -e '
suppressPackageStartupMessages({ library(GRAB); library(survival); library(data.table); library(optparse) })
cat("GRAB", as.character(packageVersion("GRAB")), "\n")
for (f in c("GRAB.NullModel", "GRAB.Marker", "getTempFilesFullGRM", "getSparseGRM"))
  cat(f, ":", paste(names(formals(get(f))), collapse = ", "), "\n")
ext <- system.file("extdata", package = "GRAB"); cat("extdata:", paste(list.files(ext), collapse = ", "), "\n")
ph <- list.files(ext, pattern = "^simuPHENO.*txt$", full.names = TRUE)[1]
cat("example phenotype columns:", paste(names(read.table(ph, header = TRUE, nrows = 1)), collapse = ", "), "\n")'
echo "smoke ok"
