suppressPackageStartupMessages({
  library(data.table)
  library(jsonlite)
  library(ggplot2)
})

APP_NAME <- "enrichment-r"
APP_VERSION <- "0.1.0"

tracked_packages <- c(
  "clusterProfiler",
  "enrichplot",
  "fgsea",
  "DOSE",
  "AnnotationDbi",
  "GO.db",
  "KEGGREST",
  "GSEABase",
  "ggplot2",
  "jsonlite",
  "data.table"
)

usage <- function() {
  cat(paste0(
    "enrichment-r ", APP_VERSION, "\n",
    "\n",
    "Offline ORA and GSEA runtime for GMT gene sets.\n",
    "\n",
    "Usage:\n",
    "  enrichment-r-run --gene-list gene_list.tsv --gene-sets gene_sets.gmt --outdir out [options]\n",
    "  enrichment-r-run --ranked-genes ranked_genes.tsv --gene-sets gene_sets.gmt --outdir out [options]\n",
    "  enrichment-r-run --gene-list gene_list.tsv --ranked-genes ranked_genes.tsv --gene-sets gene_sets.gmt --outdir out [options]\n",
    "\n",
    "Required:\n",
    "  --gene-sets PATH          GMT file. Columns: set_id, description, gene...\n",
    "  --outdir PATH             Output directory. Must not already exist unless --overwrite is set.\n",
    "  At least one of --gene-list or --ranked-genes is required.\n",
    "\n",
    "ORA input:\n",
    "  --gene-list PATH          TSV with gene_id column, or a one-column TSV.\n",
    "  --background PATH         Optional TSV with gene_id column, or a one-column TSV.\n",
    "\n",
    "GSEA input:\n",
    "  --ranked-genes PATH       TSV with gene_id and score columns.\n",
    "\n",
    "Options:\n",
    "  --id-column NAME          Gene ID column name. Default: gene_id.\n",
    "  --score-column NAME       Ranked score column name. Default: score.\n",
    "  --min-size N              Minimum gene-set size after filtering. Default: 1.\n",
    "  --max-size N              Maximum gene-set size after filtering. Default: 500.\n",
    "  --pvalue-cutoff X         Raw p-value cutoff for reported results. Default: 1.\n",
    "  --padj-method NAME        P-value adjustment method. Default: BH.\n",
    "  --top-n N                 Terms shown in dotplot. Default: 20.\n",
    "  --seed N                  Random seed for fgsea. Default: 1.\n",
    "  --no-plots                Do not create dotplot.pdf or dotplot.png.\n",
    "  --overwrite               Allow writing into an existing output directory.\n",
    "  --versions                Print R/package versions as TSV.\n",
    "  -h, --help                Show this help.\n",
    "  -v, --version             Show version.\n",
    "\n",
    "Outputs:\n",
    "  ora_results.tsv, gsea_results.tsv, dotplot.pdf, dotplot.png,\n",
    "  enrichment_summary.tsv, versions.tsv, run.manifest.json\n"
  ))
}

fail <- function(...) {
  stop(paste0(...), call. = FALSE)
}

parse_args <- function(argv) {
  opts <- list(
    gene_list = NULL,
    ranked_genes = NULL,
    gene_sets = NULL,
    background = NULL,
    outdir = NULL,
    id_column = "gene_id",
    score_column = "score",
    min_size = 1L,
    max_size = 500L,
    pvalue_cutoff = 1,
    padj_method = "BH",
    top_n = 20L,
    seed = 1L,
    plots = TRUE,
    overwrite = FALSE,
    versions = FALSE
  )
  if (length(argv) == 0) {
    usage()
    quit(status = 0)
  }
  i <- 1L
  need_value <- function(flag) {
    if (i == length(argv)) {
      fail("missing value for ", flag)
    }
    argv[[i + 1L]]
  }
  while (i <= length(argv)) {
    arg <- argv[[i]]
    if (arg %in% c("-h", "--help")) {
      usage()
      quit(status = 0)
    } else if (arg %in% c("-v", "--version")) {
      cat(APP_NAME, " ", APP_VERSION, "\n", sep = "")
      quit(status = 0)
    } else if (arg == "--versions") {
      opts$versions <- TRUE
    } else if (arg == "--no-plots") {
      opts$plots <- FALSE
    } else if (arg == "--overwrite") {
      opts$overwrite <- TRUE
    } else if (arg %in% c("--gene-list", "--ranked-genes", "--gene-sets", "--background",
                          "--outdir", "--id-column", "--score-column", "--min-size",
                          "--max-size", "--pvalue-cutoff", "--padj-method", "--top-n",
                          "--seed")) {
      val <- need_value(arg)
      if (arg == "--gene-list") opts$gene_list <- val
      if (arg == "--ranked-genes") opts$ranked_genes <- val
      if (arg == "--gene-sets") opts$gene_sets <- val
      if (arg == "--background") opts$background <- val
      if (arg == "--outdir") opts$outdir <- val
      if (arg == "--id-column") opts$id_column <- val
      if (arg == "--score-column") opts$score_column <- val
      if (arg == "--min-size") opts$min_size <- as.integer(val)
      if (arg == "--max-size") opts$max_size <- as.integer(val)
      if (arg == "--pvalue-cutoff") opts$pvalue_cutoff <- as.numeric(val)
      if (arg == "--padj-method") opts$padj_method <- val
      if (arg == "--top-n") opts$top_n <- as.integer(val)
      if (arg == "--seed") opts$seed <- as.integer(val)
      i <- i + 1L
    } else {
      fail("unknown argument: ", arg)
    }
    i <- i + 1L
  }
  opts
}

version_table <- function() {
  rows <- list(
    data.table(component = "enrichment-r", version = APP_VERSION),
    data.table(component = "R", version = paste(R.version$major, R.version$minor, sep = "."))
  )
  for (pkg in tracked_packages) {
    ver <- tryCatch(as.character(packageVersion(pkg)), error = function(e) NA_character_)
    rows[[length(rows) + 1L]] <- data.table(component = pkg, version = ver)
  }
  rbindlist(rows)
}

print_versions <- function() {
  fwrite(version_table(), sep = "\t")
}

resolve_path <- function(path, must_work = TRUE) {
  if (is.null(path)) return(NULL)
  normalizePath(path, mustWork = must_work)
}

assert_file <- function(path, label) {
  if (is.null(path)) return()
  if (!file.exists(path)) fail(label, " does not exist: ", path)
  if (file.info(path)$size == 0) fail(label, " is empty: ", path)
}

read_gene_ids <- function(path, id_column, label) {
  assert_file(path, label)
  dt <- fread(path, sep = "\t", header = TRUE, data.table = TRUE)
  if (ncol(dt) == 0) fail(label, " has no columns: ", path)
  if (id_column %in% names(dt)) {
    genes <- trimws(as.character(dt[[id_column]]))
  } else {
    raw <- fread(path, sep = "\t", header = FALSE, data.table = TRUE)
    if (ncol(raw) != 1) {
      fail(label, " missing column: ", id_column)
    }
    genes <- trimws(as.character(raw[[1L]]))
    if (length(genes) > 0 && genes[[1L]] == id_column) {
      genes <- genes[-1L]
    }
  }
  genes <- genes[!is.na(genes) & genes != ""]
  if (length(genes) == 0) fail(label, " contains no gene IDs: ", path)
  dup <- unique(genes[duplicated(genes)])
  if (length(dup) > 0) {
    fail(label, " contains duplicate gene IDs, first duplicate: ", dup[[1L]])
  }
  genes
}

read_ranked_genes <- function(path, id_column, score_column) {
  assert_file(path, "ranked genes")
  dt <- fread(path, sep = "\t", header = TRUE, data.table = TRUE)
  if (!(id_column %in% names(dt))) fail("ranked genes missing column: ", id_column)
  if (!(score_column %in% names(dt))) fail("ranked genes missing column: ", score_column)
  genes <- trimws(as.character(dt[[id_column]]))
  scores <- suppressWarnings(as.numeric(dt[[score_column]]))
  keep <- !is.na(genes) & genes != "" & !is.na(scores)
  genes <- genes[keep]
  scores <- scores[keep]
  if (length(genes) == 0) fail("ranked genes contains no valid gene_id/score rows")
  dup <- unique(genes[duplicated(genes)])
  if (length(dup) > 0) {
    fail("ranked genes contains duplicate gene IDs, first duplicate: ", dup[[1L]])
  }
  stats <- scores
  names(stats) <- genes
  sort(stats, decreasing = TRUE)
}

read_gmt <- function(path) {
  assert_file(path, "gene sets")
  lines <- readLines(path, warn = FALSE)
  lines <- lines[nzchar(lines)]
  if (length(lines) == 0) fail("gene sets GMT is empty: ", path)
  pathways <- list()
  desc <- character()
  for (line in lines) {
    fields <- strsplit(line, "\t", fixed = TRUE)[[1L]]
    if (length(fields) < 3) fail("invalid GMT line, expected at least 3 fields: ", line)
    term <- fields[[1L]]
    if (term %in% names(pathways)) fail("duplicate gene set ID in GMT: ", term)
    genes <- unique(trimws(fields[-c(1L, 2L)]))
    genes <- genes[!is.na(genes) & genes != ""]
    if (length(genes) == 0) next
    pathways[[term]] <- genes
    desc[[term]] <- fields[[2L]]
  }
  if (length(pathways) == 0) fail("no usable gene sets in GMT: ", path)
  list(pathways = pathways, descriptions = desc)
}

empty_ora <- function() {
  data.table(
    ID = character(), Description = character(), GeneRatio = character(),
    BgRatio = character(), pvalue = numeric(), p.adjust = numeric(),
    qvalue = numeric(), geneID = character(), Count = integer()
  )
}

run_ora <- function(genes, background, gmt, min_size, max_size, padj_method) {
  if (is.null(genes)) return(empty_ora())
  universe <- if (is.null(background)) unique(unlist(gmt$pathways, use.names = FALSE)) else background
  universe <- unique(universe)
  query <- intersect(genes, universe)
  n <- length(query)
  N <- length(universe)
  if (n == 0 || N == 0) return(empty_ora())
  rows <- list()
  for (term in names(gmt$pathways)) {
    gs <- intersect(gmt$pathways[[term]], universe)
    K <- length(gs)
    if (K < min_size || K > max_size) next
    hits <- intersect(query, gs)
    k <- length(hits)
    if (k == 0) next
    pval <- phyper(k - 1, K, N - K, n, lower.tail = FALSE)
    rows[[length(rows) + 1L]] <- data.table(
      ID = term,
      Description = unname(gmt$descriptions[[term]]),
      GeneRatio = paste0(k, "/", n),
      BgRatio = paste0(K, "/", N),
      pvalue = pval,
      geneID = paste(sort(hits), collapse = "/"),
      Count = k
    )
  }
  if (length(rows) == 0) return(empty_ora())
  out <- rbindlist(rows)
  out[, `p.adjust` := p.adjust(pvalue, method = padj_method)]
  out[, qvalue := `p.adjust`]
  setcolorder(out, names(empty_ora()))
  setorder(out, p.adjust, pvalue, ID)
  out
}

empty_gsea <- function() {
  data.table(
    ID = character(), Description = character(), pvalue = numeric(),
    p.adjust = numeric(), ES = numeric(), NES = numeric(), size = integer(),
    leadingEdge = character()
  )
}

run_gsea <- function(stats, gmt, min_size, max_size, seed) {
  if (is.null(stats)) return(empty_gsea())
  suppressPackageStartupMessages(library(fgsea))
  set.seed(seed)
  pathways <- lapply(gmt$pathways, function(x) intersect(x, names(stats)))
  pathways <- pathways[lengths(pathways) >= min_size & lengths(pathways) <= max_size]
  if (length(pathways) == 0) return(empty_gsea())
  res <- suppressWarnings(fgsea::fgsea(pathways = pathways, stats = stats,
                                       minSize = min_size, maxSize = max_size,
                                       eps = 0))
  if (nrow(res) == 0) return(empty_gsea())
  dt <- as.data.table(res)
  dt[, ID := pathway]
  dt[, Description := unname(gmt$descriptions[ID])]
  dt[, leadingEdge := vapply(leadingEdge, function(x) paste(x, collapse = "/"), character(1))]
  out <- dt[, .(ID, Description, pvalue = pval, p.adjust = padj, ES, NES, size, leadingEdge)]
  out[, absNES := abs(NES)]
  setorder(out, p.adjust, -absNES, ID)
  out[, absNES := NULL]
  out
}

make_plot <- function(ora, gsea, outdir, top_n) {
  source <- NULL
  if (nrow(ora) > 0) {
    dt <- copy(ora[order(p.adjust, pvalue)][seq_len(min(top_n, nrow(ora)))])
    dt[, score := -log10(p.adjust + .Machine$double.xmin)]
    dt[, label := ifelse(Description == "" | is.na(Description), ID, Description)]
    p <- ggplot(dt, aes(x = score, y = reorder(label, score), size = Count, color = p.adjust)) +
      geom_point() +
      scale_color_viridis_c(option = "C", direction = -1) +
      labs(x = "-log10(adjusted p-value)", y = NULL, size = "Count", color = "Adjusted p",
           title = "ORA enrichment") +
      theme_bw(base_size = 11)
    source <- "ora"
  } else if (nrow(gsea) > 0) {
    dt <- copy(gsea[order(p.adjust, -abs(NES))][seq_len(min(top_n, nrow(gsea)))])
    dt[, label := ifelse(Description == "" | is.na(Description), ID, Description)]
    p <- ggplot(dt, aes(x = NES, y = reorder(label, NES), size = size, color = p.adjust)) +
      geom_point() +
      scale_color_viridis_c(option = "C", direction = -1) +
      labs(x = "Normalized enrichment score", y = NULL, size = "Size", color = "Adjusted p",
           title = "GSEA enrichment") +
      theme_bw(base_size = 11)
    source <- "gsea"
  } else {
    p <- ggplot() +
      annotate("text", x = 0, y = 0, label = "No enrichment results", size = 5) +
      theme_void(base_size = 11)
    source <- "empty"
  }
  pdf(file.path(outdir, "dotplot.pdf"), width = 7.5, height = 5)
  print(p)
  dev.off()
  png(file.path(outdir, "dotplot.png"), width = 1500, height = 1000, res = 200)
  print(p)
  dev.off()
  source
}

write_summary <- function(path, values) {
  dt <- data.table(metric = names(values), value = as.character(values))
  fwrite(dt, path, sep = "\t")
}

main <- function() {
  opts <- parse_args(commandArgs(trailingOnly = TRUE))
  if (opts$versions) {
    print_versions()
    return(invisible(NULL))
  }
  if (is.null(opts$gene_sets)) fail("--gene-sets is required")
  if (is.null(opts$outdir)) fail("--outdir is required")
  if (is.null(opts$gene_list) && is.null(opts$ranked_genes)) {
    fail("at least one of --gene-list or --ranked-genes is required")
  }
  if (is.na(opts$min_size) || opts$min_size < 1) fail("--min-size must be >= 1")
  if (is.na(opts$max_size) || opts$max_size < opts$min_size) fail("--max-size must be >= --min-size")
  if (is.na(opts$pvalue_cutoff) || opts$pvalue_cutoff < 0 || opts$pvalue_cutoff > 1) {
    fail("--pvalue-cutoff must be between 0 and 1")
  }
  if (!(opts$padj_method %in% p.adjust.methods)) {
    fail("--padj-method must be one of: ", paste(p.adjust.methods, collapse = ", "))
  }
  if (is.na(opts$top_n) || opts$top_n < 1) fail("--top-n must be >= 1")
  if (dir.exists(opts$outdir) && length(list.files(opts$outdir, all.files = TRUE, no.. = TRUE)) > 0 && !opts$overwrite) {
    fail("--outdir already exists and is not empty: ", opts$outdir)
  }
  dir.create(opts$outdir, recursive = TRUE, showWarnings = FALSE)

  gmt <- read_gmt(opts$gene_sets)
  genes <- if (!is.null(opts$gene_list)) read_gene_ids(opts$gene_list, opts$id_column, "gene list") else NULL
  background <- if (!is.null(opts$background)) read_gene_ids(opts$background, opts$id_column, "background") else NULL
  stats <- if (!is.null(opts$ranked_genes)) read_ranked_genes(opts$ranked_genes, opts$id_column, opts$score_column) else NULL

  ora <- run_ora(genes, background, gmt, opts$min_size, opts$max_size, opts$padj_method)
  gsea <- run_gsea(stats, gmt, opts$min_size, opts$max_size, opts$seed)
  if (nrow(ora) > 0) ora <- ora[pvalue <= opts$pvalue_cutoff]
  if (nrow(gsea) > 0) gsea <- gsea[pvalue <= opts$pvalue_cutoff]

  fwrite(ora, file.path(opts$outdir, "ora_results.tsv"), sep = "\t")
  fwrite(gsea, file.path(opts$outdir, "gsea_results.tsv"), sep = "\t")
  fwrite(version_table(), file.path(opts$outdir, "versions.tsv"), sep = "\t")

  plot_source <- "not_requested"
  if (isTRUE(opts$plots)) {
    plot_source <- make_plot(ora, gsea, opts$outdir, opts$top_n)
  }

  summary_values <- c(
    app = APP_NAME,
    version = APP_VERSION,
    gene_sets_total = length(gmt$pathways),
    gene_list_count = ifelse(is.null(genes), 0, length(genes)),
    ranked_gene_count = ifelse(is.null(stats), 0, length(stats)),
    background_count = ifelse(is.null(background), 0, length(background)),
    background_source = ifelse(is.null(background), "gmt_union", "background.tsv"),
    ora_result_count = nrow(ora),
    gsea_result_count = nrow(gsea),
    plot_source = plot_source
  )
  write_summary(file.path(opts$outdir, "enrichment_summary.tsv"), summary_values)

  manifest <- list(
    name = APP_NAME,
    version = APP_VERSION,
    command = paste(c("enrichment-r-run", commandArgs(trailingOnly = TRUE)), collapse = " "),
    inputs = list(
      gene_list = resolve_path(opts$gene_list, must_work = FALSE),
      ranked_genes = resolve_path(opts$ranked_genes, must_work = FALSE),
      gene_sets = resolve_path(opts$gene_sets, must_work = FALSE),
      background = resolve_path(opts$background, must_work = FALSE)
    ),
    parameters = list(
      id_column = opts$id_column,
      score_column = opts$score_column,
      min_size = opts$min_size,
      max_size = opts$max_size,
      pvalue_cutoff = opts$pvalue_cutoff,
      padj_method = opts$padj_method,
      top_n = opts$top_n,
      seed = opts$seed,
      plots = opts$plots,
      offline = TRUE
    ),
    counts = as.list(summary_values),
    outputs = list(
      ora_results = "ora_results.tsv",
      gsea_results = "gsea_results.tsv",
      dotplot_pdf = if (opts$plots) "dotplot.pdf" else NULL,
      dotplot_png = if (opts$plots) "dotplot.png" else NULL,
      summary = "enrichment_summary.tsv",
      versions = "versions.tsv"
    ),
    packages = as.data.frame(version_table())
  )
  jsonlite::write_json(manifest, file.path(opts$outdir, "run.manifest.json"),
                       auto_unbox = TRUE, pretty = TRUE, na = "null")
}

main()
