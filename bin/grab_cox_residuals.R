#!/usr/bin/env Rscript
# Null model for SPAGRM on a time-to-event trait: an ordinary Cox model (no random effect; relatedness is handled in
# the marker test), written as martingale residuals in GRAB's residual-file format (SubjID, Resid).
suppressPackageStartupMessages({ library(optparse); library(data.table); library(survival) })
opt <- parse_args(OptionParser(option_list = list(
  make_option("--pheno"), make_option("--id"), make_option("--time"), make_option("--event"),
  make_option("--covariates", default = ""), make_option("--out")
)))
ph <- fread(opt$pheno, data.table = FALSE)
covs <- if (nzchar(opt$covariates)) strsplit(opt$covariates, ",")[[1]] else character(0)
need <- c(opt$id, opt$time, opt$event, covs)
miss <- setdiff(need, names(ph)); if (length(miss)) stop("columns not in the phenotype file: ", paste(miss, collapse = ", "))
ph <- ph[complete.cases(ph[, need]), , drop = FALSE]
form <- as.formula(sprintf("Surv(%s, %s) ~ %s", opt$time, opt$event, if (length(covs)) paste(covs, collapse = " + ") else "1"))
fit <- coxph(form, data = ph)
cat(sprintf("samples: %d (events %d); %s\n", nrow(ph), sum(ph[[opt$event]] == 1), deparse(form, width.cutoff = 500)))
print(round(summary(fit)$coefficients, 4))
fwrite(data.table(SubjID = as.character(ph[[opt$id]]), Resid = residuals(fit, type = "martingale")), opt$out, sep = "\t")
