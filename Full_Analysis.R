# Dup15q organoid analysis
# Run in RStudio from the folder that contains app.R:
#   source("analysis_combined.R", local = FALSE)
# The four dialogs request: meta.tsv, counts_matrix.mtx.gz,
# counts_features.tsv.gz, and counts_barcodes.tsv.gz, in that order.
# Results are written to shiny_data/ and can overwrite existing output files.
# Install the required packages before running; gene-set versions may change.

library(Matrix)
library(msigdbr)
library(Seurat)
library(edgeR)
library(statmod)
library(clusterProfiler)
library(org.Hs.eg.db)
library(AnnotationDbi)

# ============================================================
# 1. Load the organoid data and align cell metadata
# ============================================================

cat("Select meta.tsv (organoid cell metadata).\n")
metadata_path <- file.choose()
cat("Select counts_matrix.mtx.gz.\n")
matrix_path <- file.choose()
cat("Select counts_features.tsv.gz.\n")
features_path <- file.choose()
cat("Select counts_barcodes.tsv.gz.\n")
barcodes_path <- file.choose()

meta <- read.delim(
  metadata_path,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

matrix_connection <- gzfile(matrix_path, open = "rt")
counts <- readMM(matrix_connection)
close(matrix_connection)

features <- read.delim(
  gzfile(features_path),
  header = FALSE,
  stringsAsFactors = FALSE
)

barcodes <- read.delim(
  gzfile(barcodes_path),
  header = FALSE,
  stringsAsFactors = FALSE
)

stopifnot(
  nrow(counts) == nrow(features),
  ncol(counts) == nrow(barcodes),
  !anyDuplicated(features[[1]]),
  !anyDuplicated(barcodes[[1]]),
  !anyDuplicated(meta$Cell)
)

rownames(counts) <- features[[1]]
colnames(counts) <- barcodes[[1]]
meta_aligned <- meta[match(colnames(counts), meta$Cell), , drop = FALSE]

stopifnot(identical(as.character(meta_aligned$Cell), colnames(counts)))

dir.create("shiny_data", showWarnings = FALSE)

# ============================================================
# 2. Calculate both single-cell gene-set scores
# ============================================================

# Neuron-development genes from MSigDB GO biological processes
go_bp <- msigdbr(
  species = "Homo sapiens",
  collection = "C5",
  subcollection = "GO:BP"
)

neuron_set <- subset(go_bp, gs_name == "GOBP_NEURON_DEVELOPMENT")
neuron_genes <- unique(neuron_set$gene_symbol)
neuron_genes_present <- intersect(neuron_genes, rownames(counts))

# Synaptic-signaling genes from the human GO annotation database
synaptic_annotations <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = "GO:0099536",
  keytype = "GOALL",
  columns = "SYMBOL"
)

synaptic_genes <- sort(unique(
  synaptic_annotations$SYMBOL[!is.na(synaptic_annotations$SYMBOL)]
))
synaptic_genes_present <- intersect(synaptic_genes, rownames(counts))

# Score the same combined set of cell types and time points as before
synaptic_cells <- which(
  meta_aligned$cell_type %in% c("L5-6", "IPCs") &
    meta_aligned$DIV %in% c(50, 100, 150)
)

synaptic_counts <- counts[, synaptic_cells, drop = FALSE]
synaptic_meta <- as.data.frame(meta_aligned[synaptic_cells, , drop = FALSE])
rownames(synaptic_meta) <- as.character(synaptic_meta$Cell)

stopifnot(
  identical(rownames(synaptic_meta), colnames(synaptic_counts)),
  length(neuron_genes_present) > 0,
  length(synaptic_genes_present) > 0
)

synaptic_object <- CreateSeuratObject(
  counts = synaptic_counts,
  meta.data = synaptic_meta
)

synaptic_object <- NormalizeData(
  synaptic_object,
  normalization.method = "LogNormalize",
  scale.factor = 10000
)

synaptic_object <- AddModuleScore(
  object = synaptic_object,
  features = list(synaptic_genes_present),
  name = "synaptic_score",
  seed = 42
)

synaptic_object <- AddModuleScore(
  object = synaptic_object,
  features = list(neuron_genes_present),
  name = "neuron_dev_pooled",
  seed = 42
)

score_metadata <- synaptic_object[[]]

score_comparison <- aggregate(
  cbind(synaptic_score1, neuron_dev_pooled1) ~
    cell_type + DIV + diagnosis + line,
  data = score_metadata,
  FUN = median
)

score_counts <- aggregate(
  synaptic_score1 ~ cell_type + DIV + diagnosis + line,
  data = score_metadata,
  FUN = length
)
names(score_counts)[5] <- "n_cells"

score_app_data <- merge(
  score_comparison,
  score_counts,
  by = c("cell_type", "DIV", "diagnosis", "line")
)

score_app_data <- subset(
  score_app_data,
  cell_type == "L5-6" & DIV %in% c(50, 150)
)

score_app_data <- score_app_data[
  order(score_app_data$DIV, score_app_data$diagnosis, score_app_data$line),
]

write.csv(
  score_app_data,
  "shiny_data/l56_score_summary.csv",
  row.names = FALSE
)

# ============================================================
# 3. Pseudobulk and edgeR analysis for one cell type and day
# ============================================================

analyze_pseudobulk <- function(cell_type, day) {

  cat("\nAnalyzing", cell_type, "at day", day, "\n")

  selected_cells <- which(
    meta_aligned$cell_type == cell_type & meta_aligned$DIV == day
  )
  if (length(selected_cells) == 0) {
    stop(paste("No cells found for", cell_type, "at day", day))
  }

  day_counts <- counts[, selected_cells, drop = FALSE]
  day_meta <- as.data.frame(meta_aligned[selected_cells, , drop = FALSE])
  stopifnot(identical(as.character(day_meta$Cell), colnames(day_counts)))

  line_names <- sort(unique(as.character(day_meta$line)))
  pseudobulk_counts <- do.call(
    cbind,
    lapply(line_names, function(cell_line) {
      cells_in_line <- as.character(day_meta$line) == cell_line
      Matrix::rowSums(day_counts[, cells_in_line, drop = FALSE])
    })
  )
  rownames(pseudobulk_counts) <- rownames(counts)
  colnames(pseudobulk_counts) <- line_names

  pb_meta <- unique(
    day_meta[, c("line", "diagnosis", "sample", "seq_batch", "capture_batch")]
  )
  pb_meta$line <- as.character(pb_meta$line)
  if (anyDuplicated(pb_meta$line)) {
    stop(paste("A line has multiple sample or batch records:", cell_type, day))
  }
  stopifnot(setequal(pb_meta$line, colnames(pseudobulk_counts)))
  pb_meta <- pb_meta[match(colnames(pseudobulk_counts), pb_meta$line), , drop = FALSE]
  rownames(pb_meta) <- pb_meta$line

  cells_per_line <- table(as.character(day_meta$line))
  pb_meta$n_cells <- as.integer(cells_per_line[pb_meta$line])
  pb_meta$diagnosis <- factor(pb_meta$diagnosis, levels = c("Control", "Dup15q"))
  pb_meta$seq_batch <- factor(pb_meta$seq_batch)
  stopifnot(
    identical(rownames(pb_meta), colnames(pseudobulk_counts)),
    !anyNA(pb_meta$diagnosis),
    !anyNA(pb_meta$seq_batch)
  )

  design <- model.matrix(~ seq_batch + diagnosis, data = pb_meta)
  if (qr(design)$rank < ncol(design) || nrow(design) <= qr(design)$rank) {
    stop(paste("Model design cannot be estimated for", cell_type, "at day", day))
  }

  dge <- DGEList(counts = pseudobulk_counts, group = pb_meta$diagnosis)
  keep <- filterByExpr(dge, group = pb_meta$diagnosis)
  dge <- dge[keep, , keep.lib.sizes = FALSE]
  dge <- calcNormFactors(dge, method = "TMM")

  dge_disp <- estimateDisp(dge, design = design, robust = TRUE)
  fit <- glmQLFit(dge_disp, design = design, robust = TRUE)
  qlf <- glmQLFTest(fit, coef = "diagnosisDup15q")

  de_results <- as.data.frame(topTags(qlf, n = Inf))
  if (cell_type == "IPCs") {
    de_results <- data.frame(
      gene = rownames(de_results), de_results,
      row.names = NULL, check.names = FALSE
    )
  } else {
    de_results$gene <- rownames(de_results)
  }

  log_cpm <- cpm(dge, log = TRUE, prior.count = 2)
  log_cpm_table <- data.frame(
    gene = rownames(log_cpm), log_cpm,
    row.names = NULL, check.names = FALSE
  )

  if (cell_type == "L5-6") {
    output_dir <- "shiny_data"
    prefix <- paste0("l56_day", day)
  } else {
    output_dir <- file.path("shiny_data", "ipc_pseudobulk")
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    prefix <- paste0("ipc_day", day)
  }

  write.csv(
    de_results, file.path(output_dir, paste0(prefix, "_de_results.csv")),
    row.names = FALSE
  )
  write.csv(
    pb_meta, file.path(output_dir, paste0(prefix, "_metadata.csv")),
    row.names = FALSE
  )
  write.csv(
    log_cpm_table, file.path(output_dir, paste0(prefix, "_logcpm.csv")),
    row.names = FALSE
  )

  significant <- !is.na(de_results$FDR) & de_results$FDR < 0.05
  summary <- data.frame(
    cell_type = cell_type,
    day = day,
    genes_tested = nrow(de_results),
    significant = sum(significant),
    higher_in_dup15q = sum(significant & de_results$logFC > 0, na.rm = TRUE),
    lower_in_dup15q = sum(significant & de_results$logFC < 0, na.rm = TRUE),
    status = "Available"
  )

  list(
    de_results = de_results,
    metadata = pb_meta,
    dge = dge,
    design = design,
    fit = fit,
    qlf = qlf,
    summary = summary
  )
}

# ============================================================
# 4. L5–6 pseudobulk: days 50, 100 and 150
# ============================================================

l56_results <- list()
for (day in c(50, 100, 150)) {
  l56_results[[as.character(day)]] <- analyze_pseudobulk("L5-6", day)
}

# ============================================================
# 5. IPC pseudobulk: days 50, 100 and 150
# ============================================================

ipc_results <- list()
for (day in c(50, 100, 150)) {
  ipc_results[[as.character(day)]] <- analyze_pseudobulk("IPCs", day)
}

significance_summary <- do.call(
  rbind,
  c(
    lapply(l56_results, function(x) x$summary),
    lapply(ipc_results, function(x) x$summary)
  )
)
rownames(significance_summary) <- NULL
write.csv(significance_summary, "shiny_data/significance_summary.csv", row.names = FALSE)
print(significance_summary)

# ============================================================
# 6. Map genes and run GO biological-process GSEA
# ============================================================

de_tables <- list(
  L56_day50 = l56_results[["50"]]$de_results,
  L56_day100 = l56_results[["100"]]$de_results,
  L56_day150 = l56_results[["150"]]$de_results,
  IPC_day50 = ipc_results[["50"]]$de_results,
  IPC_day100 = ipc_results[["100"]]$de_results,
  IPC_day150 = ipc_results[["150"]]$de_results
)

comparison_info <- data.frame(
  comparison = names(de_tables),
  cell_type = c("L5-6", "L5-6", "L5-6", "IPCs", "IPCs", "IPCs"),
  day = c(50, 100, 150, 50, 100, 150),
  stringsAsFactors = FALSE
)

all_tested_symbols <- unique(
  unlist(lapply(de_tables, function(x) as.character(x$gene)), use.names = FALSE)
)
all_tested_symbols <- all_tested_symbols[
  !is.na(all_tested_symbols) & all_tested_symbols != ""
]

available_symbols <- AnnotationDbi::keys(org.Hs.eg.db, keytype = "SYMBOL")
symbols_to_map <- intersect(all_tested_symbols, available_symbols)
if (length(symbols_to_map) == 0) stop("No tested gene symbols were recognized.")

gsea_gene_mapping <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = symbols_to_map,
  keytype = "SYMBOL",
  columns = "ENTREZID"
)

gsea_gene_mapping <- unique(
  gsea_gene_mapping[
    !is.na(gsea_gene_mapping$SYMBOL) & !is.na(gsea_gene_mapping$ENTREZID),
    c("SYMBOL", "ENTREZID")
  ]
)
gsea_gene_mapping$SYMBOL <- as.character(gsea_gene_mapping$SYMBOL)
gsea_gene_mapping$ENTREZID <- as.character(gsea_gene_mapping$ENTREZID)

gsea_output_dir <- file.path("shiny_data", "gsea_results")
dir.create(gsea_output_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(
  gsea_gene_mapping,
  file.path(gsea_output_dir, "gene_symbol_entrez_mapping.csv"),
  row.names = FALSE
)

run_go_gsea <- function(de_table, comparison, cell_type, day) {

  cat("\nRunning GSEA for", comparison, "\n")
  rank_input <- de_table[, c("gene", "logFC", "F"), drop = FALSE]
  rank_input$gene <- as.character(rank_input$gene)
  rank_input <- rank_input[
    !is.na(rank_input$gene) & is.finite(rank_input$logFC) &
      is.finite(rank_input$F) & rank_input$F >= 0,
    , drop = FALSE
  ]
  if (anyDuplicated(rank_input$gene)) {
    stop(paste("Duplicate gene symbols found in", comparison))
  }

  rank_input <- merge(
    rank_input, gsea_gene_mapping,
    by.x = "gene", by.y = "SYMBOL", all = FALSE, sort = FALSE
  )
  ambiguous_mapping <- (
    duplicated(rank_input$gene) |
      duplicated(rank_input$gene, fromLast = TRUE) |
      duplicated(rank_input$ENTREZID) |
      duplicated(rank_input$ENTREZID, fromLast = TRUE)
  )
  n_ambiguous_rows <- sum(ambiguous_mapping)
  rank_input <- rank_input[!ambiguous_mapping, , drop = FALSE]
  if (nrow(rank_input) == 0) stop(paste("No ranked genes for", comparison))

  rank_input$rank_stat <- sign(rank_input$logFC) * sqrt(rank_input$F)
  ranked_genes <- rank_input$rank_stat
  names(ranked_genes) <- as.character(rank_input$ENTREZID)
  ranked_genes <- sort(ranked_genes, decreasing = TRUE)
  n_ties <- sum(duplicated(ranked_genes))

  set.seed(42)
  gsea_object <- gseGO(
    geneList = ranked_genes,
    OrgDb = org.Hs.eg.db,
    keyType = "ENTREZID",
    ont = "BP",
    minGSSize = 10,
    maxGSSize = 500,
    pAdjustMethod = "BH",
    pvalueCutoff = 1,
    verbose = FALSE
  )

  gsea_table <- as.data.frame(gsea_object)
  if (nrow(gsea_table) > 0) {
    gsea_table$comparison <- comparison
    gsea_table$cell_type <- cell_type
    gsea_table$day <- day
    n_significant <- sum(gsea_table$p.adjust < 0.05, na.rm = TRUE)
  } else {
    gsea_table <- data.frame(
      ID = character(), Description = character(), setSize = integer(),
      NES = numeric(), pvalue = numeric(), p.adjust = numeric(),
      comparison = character(), cell_type = character(), day = numeric()
    )
    n_significant <- 0
  }

  write.csv(
    gsea_table, file.path(gsea_output_dir, paste0("gsea_", comparison, ".csv")),
    row.names = FALSE
  )
  write.csv(
    rank_input, file.path(gsea_output_dir, paste0("ranked_genes_", comparison, ".csv")),
    row.names = FALSE
  )
  saveRDS(gsea_object, file.path(gsea_output_dir, paste0("gsea_object_", comparison, ".rds")))

  summary <- data.frame(
    comparison = comparison, cell_type = cell_type, day = day,
    genes_ranked = length(ranked_genes),
    ambiguous_mapping_rows_removed = n_ambiguous_rows,
    repeated_rank_values = n_ties,
    go_terms_returned = nrow(gsea_table),
    significant_fdr_005 = n_significant
  )

  list(summary = summary, results = gsea_table, object = gsea_object, ranked_genes = ranked_genes)
}

# ============================================================
# 7. GSEA for all L5–6 and IPC comparisons
# ============================================================

gsea_analyses <- list()
for (i in seq_len(nrow(comparison_info))) {
  comparison <- comparison_info$comparison[i]
  gsea_analyses[[comparison]] <- run_go_gsea(
    de_table = de_tables[[comparison]],
    comparison = comparison,
    cell_type = comparison_info$cell_type[i],
    day = comparison_info$day[i]
  )
}

gsea_summary <- do.call(rbind, lapply(gsea_analyses, function(x) x$summary))
rownames(gsea_summary) <- NULL
write.csv(gsea_summary, file.path(gsea_output_dir, "gsea_summary.csv"), row.names = FALSE)
print(gsea_summary)

cat("\nAnalysis complete. App files saved in:", normalizePath("shiny_data"), "\n")
