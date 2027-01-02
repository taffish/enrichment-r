# Enrichment analysis in R

Test a gene list or ranked genes against local GMT gene sets and review the enrichment tables and plots.

[TAFFISH](https://taffish.com) assembles and maintains the enrichment-r environment. The bundled components are developed by their respective authors.

> If you find TAFFISH useful in your research, please [cite our paper](https://doi.org/10.1093/bioinformatics/btag825).

**TAFFISH Tool** · `enrichment-r` · `0.1.0-r1`

📖 **Documentation** — Find installation instructions and package help on [TAFFISH Hub](https://taffish.github.io/en/apps/enrichment-r/0.1.0-r1/).\
📦 **Container images** — Available on [Docker Hub](https://hub.docker.com/r/taffish/enrichment-r) and [GHCR](https://github.com/taffish/enrichment-r/pkgs/container/enrichment-r).

**[Installation](#installation) · [Quick Start](#quick-start) · [Usage](#usage) · [Inputs and Outputs](#inputs-and-outputs) · [Technical Details](#technical-details) · [Citation](#license-and-citation)**

## What's Included

**R 4.5.3** includes the enrichment-r 0.1.0 command-line helpers. The default command is `enrichment-r-run`. Choose `enrichment-r-versions` for versions, `Rscript` for scripts with `library(clusterProfiler)` or `R` for the console.

| Purpose | Packages and versions |
| --- | --- |
| Enrichment | `clusterProfiler 4.18.4` · `fgsea 1.36.2` · `DOSE 4.4.0` · `enrichplot 1.30.4` |
| Annotations | `AnnotationDbi 1.72.0` · `GO.db 3.22.0` · `KEGGREST 1.50.0` · `GSEABase 1.72.0` |
| Tables and plots | `data.table 1.17.8` · `jsonlite 2.0.0` · `ggplot2 4.0.3` |

Supply your own gene sets for offline work. Online resources and organism-specific annotations are separate.

**Other installed R packages**

- **A–C** — `annotate 1.88.0`, `ape 5.8-1`, `aplot 0.2.9`, `askpass 1.2.1`, `base 4.5.3`, `base64enc 0.1-6`, `BH 1.90.0-1`, `Biobase 2.70.0`, `BiocGenerics 0.56.0`, `BiocParallel 1.44.0`, `Biostrings 2.78.0`, `bit 4.6.0`, `bit64 4.8.2`, `blob 1.3.0`, `bslib 0.11.0`, `cachem 1.1.0`, `cli 3.6.6`, `cluster 2.1.8.2`, `codetools 0.2-20`, `colorspace 2.1-2`, `commonmark 2.0.0`, `compiler 4.5.3`, `cowplot 1.2.0`, `cpp11 0.5.5`, `crayon 1.5.3`, `crul 1.6.0`, `curl 7.1.0`.
- **D–H** — `datasets 4.5.3`, `DBI 1.3.0`, `digest 0.6.39`, `dplyr 1.2.1`, `ellipsis 0.3.3`, `evaluate 1.0.5`, `fansi 1.0.7`, `farver 2.1.2`, `fastmap 1.2.0`, `fastmatch 1.1-8`, `fontawesome 0.5.3`, `fontBitstreamVera 0.1.1`, `fontLiberation 0.1.0`, `fontquiver 0.2.1`, `formatR 1.14`, `fs 2.1.0`, `futile.logger 1.4.9`, `futile.options 1.0.1`, `gdtools 0.5.0`, `generics 0.1.4`, `gfonts 0.2.0`, `ggforce 0.5.0`, `ggfun 0.2.0`, `ggiraph 0.9.6`, `ggnewscale 0.5.2`, `ggplotify 0.1.3`, `ggrepel 0.9.8`, `ggtangle 0.1.2`, `ggtree 4.0.4`, `glue 1.8.1`, `GOSemSim 2.36.0`, `graph 1.88.1`, `graphics 4.5.3`, `grDevices 4.5.3`, `grid 4.5.3`, `gridGraphics 0.5-1`, `gson 0.1.0`, `gtable 0.3.6`, `highr 0.12`, `htmltools 0.5.9`, `htmlwidgets 1.6.4`, `httpcode 0.3.0`, `httpuv 1.6.17`, `httr 1.4.8`.
- **I–P** — `igraph 2.3.1`, `IRanges 2.44.0`, `isoband 0.3.0`, `jquerylib 0.1.4`, `knitr 1.51`, `labeling 0.4.3`, `lambda.r 1.2.4`, `later 1.4.8`, `lattice 0.22-9`, `lazyeval 0.2.3`, `lifecycle 1.0.5`, `magrittr 2.0.5`, `MASS 7.3-65`, `Matrix 1.7-5`, `memoise 2.0.1`, `methods 4.5.3`, `mime 0.13`, `munsell 0.5.1`, `nlme 3.1-169`, `openssl 2.4.1`, `otel 0.2.0`, `parallel 4.5.3`, `patchwork 1.3.2`, `pillar 1.11.1`, `pkgconfig 2.0.3`, `plogr 0.2.0`, `plyr 1.8.9`, `png 0.1-9`, `polyclip 1.10-7`, `promises 1.5.0`, `purrr 1.2.2`.
- **Q–S** — `qvalue 2.42.0`, `R.methodsS3 1.8.2`, `R.oo 1.27.1`, `R.utils 2.13.0`, `R6 2.6.1`, `rappdirs 0.3.4`, `RColorBrewer 1.1-3`, `Rcpp 1.1.1-1.1`, `RcppEigen 0.3.4.0.2`, `reshape2 1.4.5`, `rlang 1.2.0`, `rmarkdown 2.31`, `RSQLite 3.52.0`, `S4Vectors 0.48.0`, `S7 0.2.2`, `sass 0.4.10`, `scales 1.4.0`, `scatterpie 0.2.6`, `Seqinfo 1.0.0`, `shiny 1.13.0`, `snow 0.4-4`, `sourcetools 0.1.7-2`, `splines 4.5.3`, `stats 4.5.3`, `stats4 4.5.3`, `stringi 1.8.7`, `stringr 1.6.0`, `sys 3.4.3`, `systemfonts 1.3.2`.
- **T–Z** — `tcltk 4.5.3`, `tibble 3.3.1`, `tidydr 0.0.6`, `tidyr 1.3.2`, `tidyselect 1.2.1`, `tidytree 0.4.7`, `tinytex 0.59`, `tools 4.5.3`, `translations 4.5.3`, `treeio 1.34.0`, `triebeard 0.4.1`, `tweenr 2.0.3`, `urltools 1.7.3.1`, `utf8 1.2.6`, `utils 4.5.3`, `vctrs 0.7.3`, `viridisLite 0.4.3`, `withr 3.0.2`, `xfun 0.57`, `XML 3.99-0.22`, `xtable 1.8-8`, `XVector 0.50.0`, `yaml 2.3.12`, `yulab.utils 0.2.4`.

## Installation

New to TAFFISH? [Install TAFFISH](https://github.com/taffish/taffish-docs/blob/main/en/quick-start.en.md#install-taffish) and prepare a supported container backend first.

Container platforms: `linux/amd64`, `linux/arm64`.

```sh
taf update
taf install enrichment-r 0.1.0-r1
```

## Quick Start

Give `gene_list.tsv` and `background.tsv` each a single `gene_id` column with unique IDs matching `gene_sets.gmt` exactly. Use a new or empty writable `enrichment-out/` directory.

```sh
taf-enrichment-r-v0.1.0-r1 \
  --gene-list gene_list.tsv \
  --gene-sets gene_sets.gmt \
  --background background.tsv \
  --outdir enrichment-out
```

Read `enrichment-out/ora_results.tsv` for the over-representation results and `enrichment-out/enrichment_summary.tsv` for the background used.

## Usage

The default `enrichment-r-run` helper accepts `--gene-list` for over-representation analysis or `--ranked-genes` for preranked GSEA.

Show the TAFFISH help:

```sh
taf-enrichment-r --help
```

Show the runtime CLI help:

```sh
taf-enrichment-r -- --help
```

Run ORA:

```sh
taf-enrichment-r \
  --gene-list gene_list.tsv \
  --gene-sets gene_sets.gmt \
  --background background.tsv \
  --outdir enrichment-out
```

Run preranked GSEA:

```sh
taf-enrichment-r \
  --ranked-genes ranked_genes.tsv \
  --gene-sets gene_sets.gmt \
  --outdir enrichment-out
```

Run both ORA and GSEA:

```sh
taf-enrichment-r \
  --gene-list gene_list.tsv \
  --ranked-genes ranked_genes.tsv \
  --gene-sets gene_sets.gmt \
  --background background.tsv \
  --outdir enrichment-out
```

Call R directly in the same container:

```sh
taf-enrichment-r Rscript my_enrichment_script.R
taf-enrichment-r enrichment-r-versions
```

### Command Mode

The default wrapper command is `enrichment-r-run`. Since this is a tool app with
TAFFISH command mode enabled, non-option-leading calls run commands inside the
same R runtime container:

```sh
taf-enrichment-r Rscript -e 'library(clusterProfiler); packageVersion("clusterProfiler")'
taf-enrichment-r enrichment-r-versions
```

Use `taf-enrichment-r -- --help` when passing option-leading arguments to the
default `enrichment-r-run` command.

### TAFFISH help

```sh
taf-enrichment-r-v0.1.0-r1 --help
```

See [this release on TAFFISH Hub](https://taffish.github.io/en/apps/enrichment-r/0.1.0-r1/) for the original help and, where available, structured guides, parameters and command previews.

## Inputs and Outputs

### Inputs

`gene_list.tsv` is used for ORA. It should be a tab-delimited file with a
`gene_id` column, or a one-column TSV:

```text
gene_id
TP53
BRCA1
MYC
```

`ranked_genes.tsv` is used for preranked GSEA:

```text
gene_id	score
TP53	4.2
BRCA1	2.1
MYC	-1.7
```

`background.tsv` is optional for ORA and uses the same single-column format as
`gene_list.tsv`. If omitted, r1 uses the union of all genes in the GMT file as
the universe and records that choice in `enrichment_summary.tsv` and
`run.manifest.json`.

`gene_sets.gmt` must be standard GMT:

```text
set_id	description	gene1	gene2	gene3
```

Rules:

- Gene IDs are treated as exact strings.
- r1 does not do ID conversion or species inference.
- Duplicate gene IDs in `gene_list.tsv`, `ranked_genes.tsv`, or
  `background.tsv` are rejected.
- `ranked_genes.tsv` scores must be numeric.
- `<outdir>` must be empty or absent unless `--overwrite` is used.

### Outputs

All CLI outputs are written under `<outdir>/`:

```text
<outdir>/
  ora_results.tsv
  gsea_results.tsv
  dotplot.pdf
  dotplot.png
  enrichment_summary.tsv
  versions.tsv
  run.manifest.json
```

`ora_results.tsv` contains a standard hypergeometric ORA result table with
gene-set ID, description, gene ratio, background ratio, p-value, adjusted
p-value, hit genes, and hit count.

`gsea_results.tsv` is produced by `fgsea` and includes p-value, adjusted
p-value, ES, NES, gene-set size, and leading-edge genes.

`dotplot.pdf` and `dotplot.png` show the top ORA terms when ORA is available,
otherwise the top GSEA terms. If no terms pass the requested filters, the plot
contains a clear no-result message.

`versions.tsv` records R and package versions. `run.manifest.json` records
inputs, parameters, counts, outputs, and package versions for downstream flow
provenance.

## Technical Details

Release: [v0.1.0-r1](https://github.com/taffish/enrichment-r/tree/v0.1.0-r1) · [Package manifest](https://github.com/taffish/enrichment-r/blob/8e88e03bb0e5f39e1aec6e5baa4a1248ed8133da/taffish.toml) · Image: `ghcr.io/taffish/enrichment-r:0.1.0-r1`

<details>
<summary>Package overview</summary>

`taf-enrichment-r` is a TAFFISH first-party enrichment analysis runtime. It
packages a pinned R/Bioconductor/CRAN environment plus a small offline CLI for
GMT-based over-representation analysis (ORA), preranked GSEA, plots, tables, and
provenance.

Package identity:

- name: `enrichment-r`
- command: `taf-enrichment-r`
- kind: `tool`
- TAFFISH version: `0.1.0-r1`
- container image: `ghcr.io/taffish/enrichment-r:0.1.0-r1`
- default command: `enrichment-r-run`
- package license: Apache-2.0
- upstream type: TAFFISH first-party runtime composed from pinned R packages

</details>

<details>
<summary>Scope</summary>

r1 is intentionally offline and GMT-driven. It accepts prepared gene IDs and
gene sets, then writes standard enrichment outputs. It does not perform
differential expression, identifier conversion, organism detection, online KEGG
queries, Enrichr/g:Profiler requests, or MSigDB downloads.

This makes the app reusable beyond RNA-seq: proteomics, variant gene lists,
single-cell marker sets, pangenome gene lists, and other omics workflows can use
the same runtime if they provide compatible IDs and a GMT file.

</details>

<details>
<summary>Packaged Runtime</summary>

The container installs these pinned package versions from conda-forge and
bioconda:

| Component | Version |
| --- | --- |
| R | 4.5.3 |
| clusterProfiler | 4.18.4 |
| enrichplot | 1.30.4 |
| fgsea | 1.36.2 |
| DOSE | 4.4.0 |
| AnnotationDbi | 1.72.0 |
| GO.db | 3.22.0 |
| KEGGREST | 1.50.0 |
| GSEABase | 1.72.0 |
| ggplot2 | 4.0.3 |
| jsonlite | 2.0.0 |
| data.table | 1.17.8 |

`KEGGREST` is installed for R users who need it in their own scripts, but the
r1 CLI does not make online KEGG calls. `ReactomePA`, `msigdbr`,
`org.Hs.eg.db`, and `org.Mm.eg.db` are not included in r1; they are useful but
would make the default image heavier and more species/opinion specific.

`GO.db` is a Bioconductor data package. The Dockerfile verifies it explicitly
because the bioconda package may delegate the large data tarball download to a
post-link step. If that post-link step does not leave a loadable `GO.db`, the
build downloads the fixed `GO.db_3.22.0.tar.gz` tarball from a Bioconductor
mirror, checks MD5 `5ae5557afa56227c4c9c145907b1f585`, installs it, and then
asserts the runtime package version.

</details>

<details>
<summary>Smoke Coverage</summary>

The smoke tests cover:

- TAFFISH project metadata and wrapper command construction.
- Runtime help/version.
- Imports for clusterProfiler, enrichplot, fgsea, DOSE, AnnotationDbi, GO.db,
  KEGGREST, GSEABase, ggplot2, jsonlite, and data.table.
- Fixed versions for key packages.
- ORA-only, GSEA-only, and combined ORA+GSEA runs on tiny offline fixtures.
- Result tables, plots, summary, versions, and manifest outputs.

Smoke tests do not validate every statistical edge case, every R package API,
online KEGG/Enrichr/g:Profiler access, or large production gene-set
collections.

</details>

## License and Citation

TAFFISH packaging: `Apache-2.0`.

Upstream license information: Apache-2.0.

### Citations

- Wu T et al. clusterProfiler 4.0: A universal enrichment tool for interpreting
  omics data. The Innovation. 2021;2(3):100141.
  https://doi.org/10.1016/j.xinn.2021.100141
- Korotkevich G et al. Fast gene set enrichment analysis. bioRxiv.
  https://doi.org/10.1101/060012

### Citing TAFFISH

Han K et al. [TAFFISH: shell-native command-level reproducibility for bioinformatics](https://doi.org/10.1093/bioinformatics/btag825). *Bioinformatics*. 2026;42(12):btag825.
