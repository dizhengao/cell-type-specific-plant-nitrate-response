#!/usr/bin/env Rscript
# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║  NLP7 — SlNIR1 & SlNIR2 overall log2FC heatmap (CD vs CHX)                ║
# ║  4 rows: SlNIR1 NLP7a | SlNIR1 NLP7b | SlNIR2 NLP7a | SlNIR2 NLP7b       ║
# ║  1 column: overall pseudobulk log2FC                                        ║
# ╚══════════════════════════════════════════════════════════════════════════════╝

suppressMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(tibble)
  library(ggplot2)
  library(patchwork)
  library(pheatmap)
  library(RColorBrewer)
  library(readr)
})

# ============================================================
# PARAMETERS
# ============================================================

QUERY_RDS_A <- "/quobyte/sbradygrp/people/Deeksha/SC_NLP7a/NLP7a_analyzed.rds"
QUERY_RDS_B <- "/quobyte/sbradygrp/people/Deeksha/SC_NLP7b/NLP7b_analyzed.rds"
OUTPUT_DIR  <- "/home/deesingh/Work/Plots_mergedfile_a_b/NLP7_NIR_heatmap/"
dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)

TARGET_GENES <- c("Solyc01g108630", "Solyc10g050890")
GENE_LABELS  <- c(
  "Solyc01g108630" = "SlNIR1",
  "Solyc10g050890" = "SlNIR2"
)

SAMPLES <- list(
  NLP7a = list(CD = "CD_X", CHX = "CHX_X"),
  NLP7b = list(CD = "CD_4", CHX = "CHX_2")
)

# ============================================================
# HELPERS
# ============================================================

strip_version <- function(x) gsub("\\.[0-9]+$", "", x)

get_counts <- function(seu) {
  tryCatch(GetAssayData(seu, assay = "RNA", layer = "counts"),
           error = function(e)
             GetAssayData(seu, assay = "RNA", slot  = "counts"))
}

compute_overall_log2fc <- function(seu, tf_label, samples) {
  cat(sprintf("\n[log2FC overall] %s\n", tf_label))
  
  counts_mat <- get_counts(seu)
  rownames(counts_mat) <- strip_version(rownames(counts_mat))
  
  cd_cells  <- colnames(seu)[seu$orig.ident == samples$CD]
  chx_cells <- colnames(seu)[seu$orig.ident == samples$CHX]
  
  cat(sprintf("  CD: %d cells | CHX: %d cells\n",
              length(cd_cells), length(chx_cells)))
  
  cd_bulk  <- rowSums(counts_mat[, cd_cells,  drop = FALSE])
  chx_bulk <- rowSums(counts_mat[, chx_cells, drop = FALSE])
  
  cd_cpm  <- cd_bulk  / sum(cd_bulk)  * 1e6
  chx_cpm <- chx_bulk / sum(chx_bulk) * 1e6
  
  results <- lapply(TARGET_GENES, function(g) {
    log2fc <- log2(cd_cpm[g] + 1) - log2(chx_cpm[g] + 1)
    data.frame(
      TF         = tf_label,
      gene       = g,
      gene_label = GENE_LABELS[g],
      row_id     = paste0(GENE_LABELS[g], " | ", tf_label),
      log2FC     = round(as.numeric(log2fc), 4),
      CD_CPM     = round(as.numeric(cd_cpm[g]),  2),
      CHX_CPM    = round(as.numeric(chx_cpm[g]), 2),
      stringsAsFactors = FALSE
    )
  })
  
  out <- bind_rows(results)
  print(out[, c("row_id", "log2FC", "CD_CPM", "CHX_CPM")])
  out
}

# ============================================================
# HEATMAP
# ============================================================

make_overall_heatmap <- function(combined) {
  cat("\n[Heatmap] Overall log2FC\n")
  
  # Build single-column matrix
  row_order <- c(
    "SlNIR1 | NLP7a", "SlNIR1 | NLP7b",
    "SlNIR2 | NLP7a", "SlNIR2 | NLP7b"
  )
  
  hm_mat <- matrix(
    combined$log2FC[match(row_order, combined$row_id)],
    ncol = 1,
    dimnames = list(row_order, "log2FC\n(CD vs CHX)")
  )
  
  # Colour scale — symmetric, red = up, blue = down
  max_val <- max(abs(hm_mat), na.rm = TRUE) * 1.1
  if (!is.finite(max_val) || max_val == 0) max_val <- 0.5
  breaks  <- seq(-max_val, max_val, length.out = 101)
  colors  <- colorRampPalette(rev(brewer.pal(11, "RdBu")))(100)
  
  # Row annotation
  ann_row <- data.frame(
    Gene = ifelse(grepl("NIR1", row_order), "SlNIR1", "SlNIR2"),
    TF   = ifelse(grepl("NLP7a", row_order), "NLP7a",  "NLP7b"),
    row.names = row_order
  )
  ann_colors <- list(
    Gene = c(SlNIR1 = "#8E44AD", SlNIR2 = "#1A5276"),
    TF   = c(NLP7a  = "#E76F51", NLP7b  = "#264653")
  )
  
  p_hm <- pheatmap(
    mat               = hm_mat,
    color             = colors,
    breaks            = breaks,
    cluster_rows      = FALSE,
    cluster_cols      = FALSE,
    annotation_row    = ann_row,
    annotation_colors = ann_colors,
    annotation_names_row = FALSE,
    annotation_names_col = FALSE,
    border_color      = "white",
    fontsize          = 13,
    fontsize_row      = 13,
    fontsize_col      = 12,
    na_col            = "grey92",
    gaps_row          = 2,
    display_numbers   = TRUE,
    number_format     = "%.2f",
    number_color      = "black",
    show_colnames     = FALSE,
    main              = "log2 Fold Change (CD / CHX)"
  )
  
  for (ext in c("pdf", "png")) {
    path <- file.path(OUTPUT_DIR, paste0("NIR_overall_log2FC_heatmap.", ext))
    if (ext == "pdf") pdf(path, width = 6, height = 5)
    else              png(path, width = 6, height = 5, units = "in", res = 300)
    grid::grid.newpage()
    grid::grid.draw(p_hm$gtable)
    dev.off()
  }
  cat("  Saved: NIR_overall_log2FC_heatmap.pdf/.png\n")
}

# ============================================================
# MAIN
# ============================================================

cat("\n", strrep("=", 65), "\n")
cat("  NIR log2FC overall heatmap\n")
cat(strrep("=", 65), "\n\n")

seu_7a <- readRDS(QUERY_RDS_A)
rownames(seu_7a[["RNA"]]) <- strip_version(rownames(seu_7a[["RNA"]]))
if (inherits(seu_7a[["RNA"]], "Assay5"))
  seu_7a <- JoinLayers(seu_7a, assay = "RNA")
DefaultAssay(seu_7a) <- "RNA"
fc_7a <- compute_overall_log2fc(seu_7a, "NLP7a", SAMPLES$NLP7a)
rm(seu_7a); gc()

seu_7b <- readRDS(QUERY_RDS_B)
rownames(seu_7b[["RNA"]]) <- strip_version(rownames(seu_7b[["RNA"]]))
if (inherits(seu_7b[["RNA"]], "Assay5"))
  seu_7b <- JoinLayers(seu_7b, assay = "RNA")
DefaultAssay(seu_7b) <- "RNA"
fc_7b <- compute_overall_log2fc(seu_7b, "NLP7b", SAMPLES$NLP7b)
rm(seu_7b); gc()

combined <- bind_rows(fc_7a, fc_7b)
write_csv(combined, file.path(OUTPUT_DIR, "NIR_overall_log2FC.csv"))

make_overall_heatmap(combined)

cat("\n", strrep("=", 65), "\n")
cat("  COMPLETE\n")
cat(strrep("=", 65), "\n\n")
cat("OUTPUTS:\n")
cat("  NIR_overall_log2FC.csv\n")
cat("  NIR_overall_log2FC_heatmap.pdf/.png\n\n")
