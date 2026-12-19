# Build context is docker/ only. Never COPY pipeline code here: Nextflow stages bin/ itself.
#
#   docker build -t pennbiobank/grab:<version> docker/
#   docker build --build-arg GRAB_VERSION=<x.y.z> ...   another GRAB version (bin/ is written against 0.2.5:
#                                                       argument layout and WtCoxG output columns)
FROM mambaorg/micromamba:1.5.10

ARG GRAB_VERSION="0.2.5"
LABEL org.opencontainers.image.source="https://github.com/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-grab"

COPY --chown=$MAMBA_USER:$MAMBA_USER environment.yml /tmp/environment.yml
RUN micromamba install -y -n base -f /tmp/environment.yml && micromamba clean -afy

# The env must be on PATH in the image itself: Singularity/Apptainer skips the micromamba entrypoint.
ENV PATH=/opt/conda/bin:$PATH

RUN Rscript -e 'v <- Sys.getenv("GRAB_VERSION"); r <- "https://cloud.r-project.org"; \
      if (nzchar(v)) remotes::install_version("GRAB", version = v, repos = r, upgrade = "never", dependencies = NA) \
      else install.packages("GRAB", repos = r, dependencies = NA); \
      library(GRAB); cat("GRAB", as.character(packageVersion("GRAB")), "\n")'

# dependencies = NA: Depends/Imports/LinkingTo only (not Suggests); most come from conda (environment.yml).

# Smoke test, last; CI runs it again without the entrypoint, as a non-root user.
USER root
COPY smoke.sh /usr/local/bin/nftk-smoke
RUN chmod a+rx /usr/local/bin/nftk-smoke
USER $MAMBA_USER
RUN ["/bin/sh", "/usr/local/bin/nftk-smoke"]
