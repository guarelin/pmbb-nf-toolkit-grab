# pmbb-nf-toolkit-grab

GRAB-family genome-wide association tests as a Nextflow pipeline, following the PMBB geno-pheno toolkit standards
(I/O standard v0: GWAS-SSF summary statistics and a `manifest.json` per run).

| Analysis | `--analysis` | What it does |
|---|---|---|
| **WtCoxG** | `wtcoxg` | Weighted Cox regression for time-to-event GWAS with case ascertainment. Relatedness via a sparse GRM; external allele frequencies (e.g. gnomAD) increase power when they match the cohort. [Li, Ma, Xu et al., *Nat Comput Sci* 2025](https://www.nature.com/articles/s43588-025-00864-z); software: [GRAB](https://cran.r-project.org/package=GRAB). |
| **SPAGRM** | `spagrm` | Null model without random effects (here a Cox model → martingale residuals); relatedness enters the marker test through the sparse GRM and pairwise IBD probabilities (`--pairwise_ibd`, or computed from `--grm_plink_prefix`); saddlepoint approximation for p-values. No case ascertainment weighting, no reference allele frequencies. Output: `<cohort_name>.spagrm.sumstats.tsv.gz`. |
| SPACox | planned | |

## Inputs

- `--data_csv`: one row per participant with `--id_col`, `--time_col`, `--event_col` (1 = event, 0 = censored) and
  `--covariates` (numeric; code categorical covariates as 0/1 columns).
- `--geno_prefix`: chromosome-separated PLINK 1 files, `<prefix><chr>.bed/.bim/.fam`, for `--chromosome_list`.
- Relatedness, from most to least prepared (all optional):
  - `--sparse_grm`: a GRAB sparse GRM (e.g. `Sparse_GRM/SparseGRM.txt` from an earlier run);
  - `--grm_plink_prefix`: one genome-wide PLINK set of good markers; the sparse GRM (GRAB → GCTA) and, for SPAGRM,
    the pairwise IBD are built from it;
  - nothing: the marker set is built from the genotype files (QC with `--grm_min_maf`, `--grm_max_missing`,
    `--grm_hwe`, LD pruning with `--grm_prune`, per chromosome, then merged), then as above.
  Everything built is published to `Sparse_GRM/` for reuse in later runs.
- `--ref_af_file`: reference allele frequencies, columns `CHROM POS ID REF ALT AF_ref AN_ref`, same genome build;
  `{chr}` in the path is replaced by the chromosome.
- `--ref_prevalence`: population prevalence of the event, in (0, 0.5).

WtCoxG is designed for ascertained case/control time-to-event outcomes, such as age at onset with controls censored
at their age at recruitment.

## Run

```
nextflow run . -profile singularity -params-file my_params.yaml -c my_site.config
nextflow run . -profile test,docker --outdir /tmp/grab_test      # GRAB's simulated example, no downloads
```

## Outputs (under `--outdir`)

| Path | Contents |
|---|---|
| `<cohort_name>/Sumstats/<cohort_name>.wtcoxg.sumstats.tsv.gz` | GWAS-SSF summary statistics. Effect allele = ALT, `effect_allele_frequency` = internal ALT frequency, `n` = events + censored with genotype; `beta`/`standard_error` are NA (score test). `p_value` uses the external allele frequencies where WtCoxG's batch-effect test accepts them (`p_value_ext`), otherwise the internal-only test (`p_value_noext`). Also `p_value_batch`, `effect_allele_frequency_ref`. |
| `<cohort_name>/Sumstats/<cohort_name>.wtcoxg.tophits.tsv` | Variants with p ≤ `--p_cutoff_summarize` |
| `<cohort_name>/WtCoxG_Results/` | Raw GRAB output and log per chromosome |
| `Sparse_GRM/` | The sparse GRM, when built here |
| `manifest.json` | Run manifest (I/O standard v0) |

## Image

`docker build -t pennbiobank/grab:0.1.0 docker/` (R 4.4, GRAB from CRAN, PLINK 1.9, GCTA). The build runs
`docker/smoke.sh`, which prints the GRAB version and function arguments.

## Known issue

Clone the pipeline to a path without spaces. Nextflow puts `bin/` on the task's PATH with an unquoted `export`,
so a space in the path (e.g. `VSCode Projects/`) breaks every process ("not a valid identifier", exit 127).

## Status

0.1.0, not yet run end to end: the core test (`nf-test test --tag core`) is the first check.
