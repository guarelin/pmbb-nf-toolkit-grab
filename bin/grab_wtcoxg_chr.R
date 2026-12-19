#!/usr/bin/env Rscript
# WtCoxG for one chromosome (or one genotype file): null model + marker tests with GRAB.
#
# The null model is fitted per file because WtCoxG's batch-effect step (internal vs external allele frequencies)
# uses that file's markers. The Cox fit itself is cheap next to the marker tests.
#
# GRAB's argument layout has moved between versions (RefPrevalence as a top-level argument or inside control);
# the call below is built from formals(GRAB.NullModel), and what was passed is printed to the log.
suppressPackageStartupMessages({ library(optparse); library(data.table); library(survival); library(GRAB) })

opt <- parse_args(OptionParser(option_list = list(
  make_option("--pheno"), make_option("--id"), make_option("--time"), make_option("--event"),
  make_option("--covariates", default = ""),
  make_option("--geno", help = "PLINK 1 prefix (no extension)"),
  make_option("--sparse-grm", dest = "sparse_grm"),
  make_option("--ref-af", dest = "ref_af"),
  make_option("--ref-prevalence", dest = "ref_prevalence", type = "double"),
  make_option("--cutoff", type = "double", default = 0.1),
  make_option("--out")
)))
cat("GRAB", as.character(packageVersion("GRAB")), "\n")
if (!(opt$ref_prevalence > 0 && opt$ref_prevalence < 0.5))
  stop("ref_prevalence must be in (0, 0.5) for WtCoxG; got ", opt$ref_prevalence)

ph <- fread(opt$pheno, data.table = FALSE)
covs <- if (nzchar(opt$covariates)) strsplit(opt$covariates, ",")[[1]] else character(0)
need <- c(opt$id, opt$time, opt$event, covs)
miss <- setdiff(need, names(ph)); if (length(miss)) stop("columns not in the phenotype file: ", paste(miss, collapse = ", "))
fam <- fread(paste0(opt$geno, ".fam"), header = FALSE, colClasses = "character")
ph[[opt$id]] <- as.character(ph[[opt$id]])
ph <- ph[complete.cases(ph[, need]) & ph[[opt$id]] %in% fam$V2, , drop = FALSE]
cat(sprintf("samples analysed: %d (events %d, censored %d); event rate %.3f; RefPrevalence %.3f\n",
            nrow(ph), sum(ph[[opt$event]] == 1), sum(ph[[opt$event]] == 0), mean(ph[[opt$event]] == 1), opt$ref_prevalence))

# The reference allele frequencies must describe these markers: without overlap, WtCoxG's batch-effect step fails
# with an unhelpful optim() error ("function cannot be evaluated at initial parameters").
bim <- fread(paste0(opt$geno, ".bim"), header = FALSE, colClasses = list(character = c(1, 2)))
ref <- fread(opt$ref_af, data.table = FALSE)
by_id <- mean(bim$V2 %in% as.character(ref$ID))
by_pos <- mean(paste(bim$V1, bim$V4) %in% paste(sub("^chr", "", ref$CHROM), ref$POS))
cat(sprintf("markers: %d; in the reference AF file by ID: %.1f%%, by CHROM:POS: %.1f%%\n", nrow(bim), 100 * by_id, 100 * by_pos))
if (by_id == 0 && by_pos == 0) stop("no marker of ", opt$geno, ".bim is in ", opt$ref_af, " (check IDs, chr naming and genome build)")

writeLines(as.character(nrow(ph)), paste0(opt$out, ".n.txt"))   # analysed N, for the sumstats n column

rhs <- if (length(covs)) paste(covs, collapse = " + ") else "1"
form <- as.formula(sprintf("Surv(%s, %s) ~ %s", opt$time, opt$event, rhs))
geno_file <- paste0(opt$geno, ".bed")

nf <- names(formals(GRAB.NullModel))
args <- list(formula = form, data = ph, subjData = ph[[opt$id]], method = "WtCoxG", traitType = "time-to-event",
             GenoFile = geno_file, SparseGRMFile = opt$sparse_grm, RefAfFile = opt$ref_af)
ctrl <- list()
# GRAB 0.2.5 takes RefPrevalence as a top-level argument through `...` (it is not a named formal) and errors when it
# is only in control; versions that name it as a formal take it the same way. Use control only if neither applies.
if (any(c("RefPrevalence", "...") %in% nf)) args$RefPrevalence <- opt$ref_prevalence else ctrl$RefPrevalence <- opt$ref_prevalence
if (length(ctrl)) args$control <- ctrl
args <- args[names(args) %in% nf | "..." %in% nf]
cat("GRAB.NullModel arguments:", paste(names(args), collapse = ", "),
    if (length(ctrl)) paste0(" (control: ", paste(names(ctrl), collapse = ", "), ")") else "", "\n")
obj <- do.call(GRAB.NullModel, args)

raw <- paste0(opt$out, ".grab.txt")
GRAB.Marker(obj, GenoFile = geno_file, OutputFile = raw, control = list(cutoff = opt$cutoff))
res <- fread(raw, data.table = FALSE)
cat(sprintf("markers tested: %d; output columns: %s\n", nrow(res), paste(names(res), collapse = ", ")))
