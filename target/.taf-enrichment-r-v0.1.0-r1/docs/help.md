enrichment-r 0.1.0-r1

Purpose:
  Offline R/Bioconductor runtime and CLI for GMT-based enrichment analysis.
  r1 runs ORA from a gene list, preranked GSEA from ranked genes, creates
  tables and dotplots, and records package versions and provenance.

Usage:
  taf-enrichment-r --gene-list gene_list.tsv --gene-sets gene_sets.gmt --outdir out
  taf-enrichment-r --ranked-genes ranked_genes.tsv --gene-sets gene_sets.gmt --outdir out
  taf-enrichment-r -- --help
  taf-enrichment-r Rscript script.R

Wrapper options:
  -h, --help       Show this TAFFISH help.
  -v, --version    Show the TAFFISH package version.
  --compile        Print generated shell code instead of running it.
  --               Pass following option-leading arguments to enrichment-r-run.

Default upstream command:
  enrichment-r-run

CLI options:
  --gene-list PATH       TSV for ORA. Uses gene_id column or first column.
  --ranked-genes PATH    TSV for GSEA with gene_id and score columns.
  --gene-sets PATH       Required GMT file.
  --background PATH      Optional ORA universe TSV.
  --outdir PATH          Output directory. Must be empty or absent.
  --id-column NAME       Gene ID column. Default: gene_id.
  --score-column NAME    Ranked score column. Default: score.
  --min-size N           Minimum gene-set size. Default: 1.
  --max-size N           Maximum gene-set size. Default: 500.
  --pvalue-cutoff X      Raw p-value cutoff for reported results. Default: 1.
  --padj-method NAME     Adjustment method for ORA. Default: BH.
  --top-n N              Terms shown in dotplot. Default: 20.
  --seed N               Random seed for fgsea. Default: 1.
  --no-plots             Skip dotplot.pdf and dotplot.png.
  --overwrite            Allow writing into an existing output directory.

Input formats:
  gene_list.tsv:
    gene_id
    GeneA
    GeneB

  ranked_genes.tsv:
    gene_id<TAB>score
    GeneA<TAB>3.2
    GeneB<TAB>-1.5

  gene_sets.gmt:
    set_id<TAB>description<TAB>gene1<TAB>gene2<TAB>gene3

Outputs:
  <outdir>/ora_results.tsv
  <outdir>/gsea_results.tsv
  <outdir>/dotplot.pdf
  <outdir>/dotplot.png
  <outdir>/enrichment_summary.tsv
  <outdir>/versions.tsv
  <outdir>/run.manifest.json

Command mode:
  This app keeps TAFFISH command mode enabled. Non-option-leading arguments run
  commands inside the same R runtime container.

  Examples:
    taf-enrichment-r Rscript -e 'library(fgsea); packageVersion("fgsea")'
    taf-enrichment-r enrichment-r-versions

Packaged R packages:
  R 4.5.3, clusterProfiler 4.18.4, enrichplot 1.30.4, fgsea 1.36.2,
  DOSE 4.4.0, AnnotationDbi 1.72.0, GO.db 3.22.0, KEGGREST 1.50.0,
  GSEABase 1.72.0, ggplot2 4.0.3, jsonlite 2.0.0, data.table 1.17.8.

Platform:
  Native linux/amd64 and linux/arm64 builds are supported through conda-forge
  and bioconda packages.

Boundaries:
  r1 is offline and GMT-driven. It does not do differential expression,
  identifier conversion, organism detection, online KEGG, Enrichr, g:Profiler,
  or MSigDB downloads. ReactomePA, msigdbr, org.Hs.eg.db, and org.Mm.eg.db are
  not bundled in r1.
