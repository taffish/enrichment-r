# Enrichment analysis in R

Test a gene list or ranked genes against local GMT gene sets and review the enrichment tables and plots.

> If you use TAFFISH in your research, please [cite the TAFFISH paper](https://doi.org/10.1093/bioinformatics/btag825).

**TAFFISH Tool** · `enrichment-r` · `0.1.0-r1` · [TAFFISH Hub](https://taffish.github.io/en/apps/enrichment-r/0.1.0-r1/)

**[Installation](#installation) · [Quick Start](#quick-start) · [Usage](#usage) · [Inputs and Outputs](#inputs-and-outputs) · [Technical Details](#technical-details) · [Citation](#license-and-citation)**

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
