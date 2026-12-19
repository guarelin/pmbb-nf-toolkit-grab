# pmbb-nf-toolkit-grab

## Contract
- Every process: one resource label (process_single|low|medium|high|long|high_memory) and a `stub:` block.
- Params: every param is in nextflow_schema.json with type + description. Output directory is `outdir`.
- No absolute paths, queue names, hostnames or PMBB identifiers. Site config lives in pmbb-nf-toolkit-site.
- Docker build context is docker/ only. Never COPY pipeline code into the image. Tools on the image PATH; `docker/smoke.sh` checks them.
- manifest.version and process.container carry `// x-release-please-version`. Never edit versions by hand.

## Commands
- Stub: `nextflow run . -profile test -stub-run --outdir /tmp/stub`
- Tests: `nf-test test --tag core` (needs the image: `docker build -t pennbiobank/grab:0.1.0 docker/`)

## Pipeline notes
- One entry point, `main.nf`; `--analysis` picks the GRAB method: `wtcoxg` (modules/wtcoxg), `spagrm`
  (modules/spagrm: Cox martingale residuals once, `SPAGRM.NullModel` once, saved as .rds, `GRAB.Marker` per
  chromosome); `spacox` planned. Shared processes (example staging, sparse GRM, pairwise IBD, GWAS-SSF merge) are in
  modules/common. GRAB's PLINK arguments for GRM/IBD functions take the prefix without extension.
- WtCoxG runs per chromosome (`wtcoxg_chr`): null model + `GRAB.Marker` on that chromosome's PLINK file, because the
  batch-effect step (internal vs external allele frequencies) uses that file's markers. `grab_to_ssf.R` joins the
  outputs to the .bim files and writes GWAS-SSF (effect allele = .bim A1 = ALT under GRAB's alt-first PLINK order).
- GRAB's argument layout changes between versions; `bin/` builds calls from `formals()` and logs what it passed, and
  `docker/smoke.sh` prints the formals at build time. Pin GRAB with `--build-arg GRAB_VERSION` once verified.
- `ref_prevalence` must be in (0, 0.5) (WtCoxG weights). WtCoxG targets ascertained case/control time-to-event data
  (e.g. age at onset, controls censored at their age); survival among cases with most of them having the event is
  outside its design.
- `-profile test` stages GRAB's bundled simulated example (extdata) from inside the image (`stage_grab_example`).
