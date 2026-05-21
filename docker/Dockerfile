FROM mambaorg/micromamba:1.5.10-bookworm-slim

ARG R_VERSION=4.5.3
ARG CLUSTERPROFILER_VERSION=4.18.4
ARG ENRICHPLOT_VERSION=1.30.4
ARG FGSEA_VERSION=1.36.2
ARG DOSE_VERSION=4.4.0
ARG ANNOTATIONDBI_VERSION=1.72.0
ARG GODB_VERSION=3.22.0
ARG GODB_TARBALL_MD5=5ae5557afa56227c4c9c145907b1f585
ARG KEGGREST_VERSION=1.50.0
ARG GSEABASE_VERSION=1.72.0
ARG DATA_TABLE_VERSION=1.17.8
ARG JSONLITE_VERSION=2.0.0
ARG GGPLOT2_VERSION=4.0.3

USER root
RUN apt-get update \
 && apt-get install -y --no-install-recommends \
      ca-certificates \
      bash \
 && rm -rf /var/lib/apt/lists/*

USER mambauser

RUN micromamba install -y -n base \
      -c conda-forge \
      -c bioconda \
      "r-base=${R_VERSION}" \
      "r-data.table=${DATA_TABLE_VERSION}" \
      "r-jsonlite=${JSONLITE_VERSION}" \
      "r-ggplot2=${GGPLOT2_VERSION}" \
      "bioconductor-clusterprofiler=${CLUSTERPROFILER_VERSION}" \
      "bioconductor-enrichplot=${ENRICHPLOT_VERSION}" \
      "bioconductor-fgsea=${FGSEA_VERSION}" \
      "bioconductor-dose=${DOSE_VERSION}" \
      "bioconductor-annotationdbi=${ANNOTATIONDBI_VERSION}" \
      "bioconductor-go.db=${GODB_VERSION}" \
      "bioconductor-keggrest=${KEGGREST_VERSION}" \
      "bioconductor-gseabase=${GSEABASE_VERSION}" \
 && micromamba clean -a -y

ENV PATH=/opt/conda/bin:${PATH}

RUN set -eux; \
    if ! Rscript -e "quit(status = ifelse(requireNamespace('GO.db', quietly = TRUE), 0, 1))"; then \
      tmp="/tmp/GO.db_${GODB_VERSION}.tar.gz"; \
      rm -rf /opt/conda/lib/R/library/GO.db "$tmp"; \
      for url in \
        "https://bioconductor.statistik.tu-dortmund.de/packages/3.22/data/annotation/src/contrib/GO.db_${GODB_VERSION}.tar.gz" \
        "https://bioconductor.org/packages/3.22/data/annotation/src/contrib/GO.db_${GODB_VERSION}.tar.gz"; do \
        curl -fL --retry 3 --retry-delay 3 --retry-all-errors -o "$tmp" "$url" && break; \
        rm -f "$tmp"; \
      done; \
      test -s "$tmp"; \
      echo "${GODB_TARBALL_MD5}  $tmp" | md5sum -c -; \
      R CMD INSTALL "$tmp"; \
      rm -f "$tmp"; \
    fi; \
    Rscript -e "stopifnot(as.character(packageVersion('GO.db')) == '${GODB_VERSION}')"

USER root

COPY bin/ /opt/enrichment-r/bin/
COPY R/ /opt/enrichment-r/R/

RUN chmod 0755 /opt/enrichment-r/bin/enrichment-r-run /opt/enrichment-r/bin/enrichment-r-versions \
 && ln -s /opt/enrichment-r/bin/enrichment-r-run /usr/local/bin/enrichment-r-run \
 && ln -s /opt/enrichment-r/bin/enrichment-r-versions /usr/local/bin/enrichment-r-versions

RUN set -eux; \
    enrichment-r-run --version | grep -Fx "enrichment-r 0.1.0" >/dev/null; \
    enrichment-r-run --help | grep -F "Offline ORA and GSEA runtime" >/dev/null; \
    enrichment-r-versions | grep -F "clusterProfiler" >/dev/null; \
    Rscript -e "pkgs <- c('clusterProfiler','enrichplot','fgsea','DOSE','AnnotationDbi','GO.db','KEGGREST','GSEABase','ggplot2','jsonlite','data.table'); invisible(lapply(pkgs, library, character.only=TRUE)); stopifnot(as.character(packageVersion('clusterProfiler')) == '${CLUSTERPROFILER_VERSION}'); stopifnot(as.character(packageVersion('fgsea')) == '${FGSEA_VERSION}'); stopifnot(as.character(packageVersion('ggplot2')) == '${GGPLOT2_VERSION}')"

RUN set -eux; \
    mkdir -p /tmp/taf-enrichment-r-smoke; \
    cd /tmp/taf-enrichment-r-smoke; \
    printf "A\nB\nC\n" > gene_list.tsv; \
    printf "gene_id\tscore\nA\t3\nB\t2\nC\t1\nD\t-1\nE\t-2\nF\t-3\nG\t-4\nH\t-5\n" > ranked_genes.tsv; \
    printf "A\nB\nC\nD\nE\nF\nG\nH\nI\nJ\n" > background.tsv; \
    printf "set_alpha\tAlpha pathway\tA\tB\tC\tD\nset_beta\tBeta pathway\tE\tF\tG\tH\nset_gamma\tGamma pathway\tA\tE\tI\tJ\n" > gene_sets.gmt; \
    enrichment-r-run --gene-list gene_list.tsv --ranked-genes ranked_genes.tsv --gene-sets gene_sets.gmt --background background.tsv --outdir out --min-size 1 --max-size 20 --top-n 5; \
    test -s out/ora_results.tsv; \
    test -s out/gsea_results.tsv; \
    test -s out/dotplot.pdf; \
    test -s out/dotplot.png; \
    test -s out/enrichment_summary.tsv; \
    test -s out/versions.tsv; \
    test -s out/run.manifest.json; \
    grep -F "set_alpha" out/ora_results.tsv >/dev/null; \
    grep -F "set_beta" out/gsea_results.tsv >/dev/null; \
    cd /; \
    rm -rf /tmp/taf-enrichment-r-smoke

WORKDIR /root

ENV TAFFISH_ENV=TAFFISH
ENV TAFFISH_NAME=enrichment-r
