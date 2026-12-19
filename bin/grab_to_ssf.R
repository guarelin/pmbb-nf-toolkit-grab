#!/usr/bin/env Rscript
# Merge per-chromosome GRAB.Marker outputs into one GWAS-SSF table (I/O standard v0) plus a top-hits table.
#
# Each chromosome's output is joined to its .bim on the marker ID (positions; alleles if GRAB gives none). Column
# mapping for GRAB 0.2.5 is documented below; which GRAB column fed each SSF column is printed to the log.
suppressPackageStartupMessages({ library(optparse); library(data.table) })
opt <- parse_args(OptionParser(option_list = list(
  make_option("--method", default = "wtcoxg", help = "wtcoxg | spagrm: column mapping and output names"),
  make_option("--results", help = "comma-separated <unit>.grab.txt files"),
  make_option("--bims", help = "comma-separated .bim files, same order"),
  make_option("--ns", help = "comma-separated <unit>.n.txt files (analysed N per unit)"), make_option("--p-cutoff", dest = "p_cutoff", type = "double", default = 1e-5),
  make_option("--out", help = "prefix")
)))
res_f <- strsplit(opt$results, ",")[[1]]; bim_f <- strsplit(opt$bims, ",")[[1]]
n_all <- max(sapply(strsplit(opt$ns, ",")[[1]], function(f) as.integer(readLines(f)[1])))

pick <- function(nms, patterns, exclude = NULL) {
  for (p in patterns) {
    hit <- grep(p, nms, ignore.case = TRUE, value = TRUE)
    if (!is.null(exclude)) hit <- grep(exclude, hit, ignore.case = TRUE, value = TRUE, invert = TRUE)
    if (length(hit)) return(hit[1])
  }
  NA_character_
}

out <- rbindlist(lapply(seq_along(res_f), function(i) {
  r <- fread(res_f[i]); b <- fread(bim_f[i], header = FALSE, col.names = c("chr", "id", "cm", "pos", "a1", "a2"))
  b[, id := as.character(id)]; idc <- pick(names(r), c("^Marker$", "^SNP$", "^ID$"))
  r[, (idc) := as.character(get(idc))]
  merge(r, b, by.x = idc, by.y = "id", sort = FALSE)
}), fill = TRUE)

# GRAB 0.2.5 WtCoxG output (checked on GRAB's example): WtCoxG.ext, WtCoxG.noext, CHROM, POS, AF_ref, AN_ref, ID,
# REF, ALT, genoIndex, mu1, mr1, mu0, mr0, n1, n0, mu.int, ..., pvalue_bat, TPR, sigma2, w.ext, var.ratio.ext.
#  - alleles: REF/ALT as matched to the reference AF file; ALT is the tested (effect) allele, mu* are ALT frequencies
#    (mu1 events, mu0 censored, mu.int internal overall), AF_ref is the reference frequency
#  - WtCoxG.ext is NA where the batch-effect test (pvalue_bat < cutoff) rejects the external frequencies; there
#    WtCoxG.noext is the result, so p_value = WtCoxG.ext if available, else WtCoxG.noext
#  - score test: no beta / SE (written as NA)
nm <- names(out)
col <- list(
  variant_id = pick(nm, c("^Marker$", "^SNP$", "^ID$")),
  eaf        = pick(nm, c("^mu\\.int$", "^AltFreq$")),
  p          = pick(nm, c("ext"), exclude = "noext"),
  p_noext    = pick(nm, c("noext")),
  p_bat      = pick(nm, c("^pvalue_bat$")),
  af_ref     = pick(nm, c("^AF_ref$")),
  beta       = pick(nm, c("^Beta$", "^beta"), exclude = "se"),
  se         = pick(nm, c("^seBeta$", "^SE$", "se.?beta"))
)
if (is.na(col$p)) col$p <- pick(nm, c("^p", "pval"), exclude = "bat")
for (k in names(col)) cat(sprintf("  %-10s <- %s\n", k, col[[k]]))
get_or_na <- function(k) if (is.na(col[[k]])) NA_real_ else as.numeric(out[[col[[k]]]])
# Alleles: WtCoxG reports REF/ALT columns; SPAGRM (and GRAB's other methods) report Info = CHR:POS:REF:ALT, with
# AltFreq for ALT (checked on GRAB 0.2.5's example: ALT = .bim A1 there, but parse it rather than assume).
if (!all(c("REF", "ALT") %in% nm) && "Info" %in% nm) {
  parts <- tstrsplit(out$Info, ":", fixed = TRUE)
  if (length(parts) >= 4) { out[, REF := parts[[3]]]; out[, ALT := parts[[4]]]; nm <- names(out) }
}
has_alleles <- all(c("REF", "ALT") %in% nm)
cat("  alleles    <-", if (has_alleles) "GRAB REF/ALT (effect = ALT)" else ".bim A1/A2 (effect = A1)", "\n")
if (has_alleles) cat(sprintf("  ALT == .bim A1 for %.1f%% of variants\n", 100 * mean(out$ALT == out$a1)))
n_var <- if (all(c("n1", "n0") %in% nm)) out$n1 + out$n0 else n_all
p_ext <- get_or_na("p"); p_noext <- get_or_na("p_noext")

ssf <- data.table(
  chromosome = sub("^chr", "", as.character(out$chr)), base_pair_location = out$pos,
  effect_allele = if (has_alleles) out$ALT else out$a1, other_allele = if (has_alleles) out$REF else out$a2,
  beta = get_or_na("beta"), standard_error = get_or_na("se"),
  effect_allele_frequency = get_or_na("eaf"), p_value = fifelse(is.na(p_ext), p_noext, p_ext),
  variant_id = out[[col$variant_id]], n = n_var
)
if (opt$method == "wtcoxg") {
  ssf[, `:=`(p_value_ext = p_ext, p_value_noext = p_noext, p_value_batch = get_or_na("p_bat"),
             effect_allele_frequency_ref = get_or_na("af_ref"))]
  cat(sprintf("external AFs used for %d of %d variants (batch-effect test passed)\n", sum(!is.na(p_ext)), nrow(ssf)))
} else {
  z <- pick(nm, c("^zScore$", "^z"))
  if (!is.na(z)) ssf[, z_score := as.numeric(out[[z]])]
}
ssf <- ssf[order(suppressWarnings(as.integer(chromosome)), base_pair_location)]
# quote = FALSE: GWAS-SSF is plain TSV (fwrite otherwise quoted every character field on real data)
fwrite(ssf, sprintf("%s.%s.sumstats.tsv.gz", opt$out, opt$method), sep = "\t", na = "NA", quote = FALSE)
fwrite(ssf[p_value <= opt$p_cutoff][order(p_value)], sprintf("%s.%s.tophits.tsv", opt$out, opt$method),
       sep = "\t", na = "NA", quote = FALSE)
lam <- qchisq(median(ssf$p_value, na.rm = TRUE), 1, lower.tail = FALSE) / qchisq(0.5, 1)
cat(sprintf("variants: %d; lambda: %.3f; min p: %.3g; p<5e-8: %d\n", nrow(ssf), lam,
            min(ssf$p_value, na.rm = TRUE), sum(ssf$p_value < 5e-8, na.rm = TRUE)))
