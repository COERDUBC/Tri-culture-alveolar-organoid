# syntax=docker/dockerfile:1
FROM mambaorg/micromamba:2.10.0@sha256:e1476182cd40eb1f7c0cfae4adec9bfd78f3d7f05c61368306abfdc8939c1198

# BuildKit selects the Linux package lock for the image architecture.
ARG TARGETARCH
COPY docker/linux-${TARGETARCH}.lock /tmp/explicit.txt
RUN micromamba install --yes --name base --file /tmp/explicit.txt && \
    micromamba clean --all --yes

# Use the image's R library even when running with the host user's UID.
ENV PATH="/opt/conda/bin:${PATH}" \
    HOME=/tmp LANG=C.UTF-8 LC_ALL=C.UTF-8 R_LIBS_USER=NULL \
    CONFIG=config.yml FIBRES_INPUT=csv OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1

# The x86-64 server lock includes all NicheNet imports. Install only the
# pinned source package here. No reference networks or study data are needed.
RUN if [ "$TARGETARCH" = amd64 ]; then \
      set -eu; \
      src="$(mktemp -d)"; \
      curl -fsSL --retry 3 https://codeload.github.com/saeyslab/nichenetr/tar.gz/66f90d5eeafef280b2b2f339b3fd70ffec1781dd -o "$src/nichenetr.tar.gz"; \
      echo "b1bc2be3dd43225aa9afe20859772ebb70380dd2271ee1ed0f994322e1803c8e  $src/nichenetr.tar.gz" | sha256sum -c -; \
      R CMD INSTALL --library=/opt/conda/lib/R/library "$src/nichenetr.tar.gz"; \
      Rscript --vanilla -e 'stopifnot(requireNamespace("circlize"), requireNamespace("nichenetr"), packageVersion("circlize") == "0.4.18", packageVersion("nichenetr") == "2.2.1.1", is.function(nichenetr::predict_ligand_activities))'; \
      rm -f "$src/nichenetr.tar.gz"; \
      rmdir "$src"; \
    fi

WORKDIR /analysis
COPY config.yml ./
COPY r_scripts/common.R r_scripts/01_import.R r_scripts/02_de.R r_scripts/03_gsea.R r_scripts/06_deconvolution.R r_scripts/07_lr.R r_scripts/08_nichenet.R ./r_scripts/
RUN Rscript --vanilla -e 'pkgs <- c("yaml","dplyr","readr","tibble","tidyr","ggplot2","ggrepel","pheatmap","RColorBrewer","matrixStats","svglite","scales","statmod","edgeR","limma","fgsea","msigdbr"); stopifnot(getRversion()=="4.5.3", capabilities("cairo")); for (p in pkgs) loadNamespace(p); for (f in list.files("r_scripts", full.names=TRUE)) invisible(parse(f))'

# Cache the MSigDB download in the writable results mount across runs.
ENV R_USER_CACHE_DIR=/analysis/runs/.cache
ENTRYPOINT []
CMD ["bash", "-ec", "for f in data/gene_counts_filtered.csv data/sample_metadata.csv data/CIBERSORTx_cap4_Results.csv; do test -r \"$f\" || { echo \"Missing or unreadable: $f\" >&2; exit 1; }; done; test -w runs || { echo 'Mount a writable directory at /analysis/runs' >&2; exit 1; }; Rscript r_scripts/01_import.R; Rscript r_scripts/02_de.R; Rscript r_scripts/03_gsea.R; Rscript r_scripts/06_deconvolution.R; echo \"Results: runs/$(cat runs/CURRENT_RUN)\""]
