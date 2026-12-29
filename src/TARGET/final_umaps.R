library(Seurat)
library(tidyverse)
library(patchwork)

# ============================================================
# SETTINGS
# ============================================================
SEURAT_OBJ <- "/quobyte/sbradygrp/people/Deeksha/NLP7_all_analyzed.rds"
OUT        <- "~/Work/Plots_mergedfile_a_b/Final_fig_files/UMAPs/"

dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# ============================================================
# CELL TYPE ANNOTATION
# ============================================================
annotate_broad <- function(seu) {
  cl <- as.integer(as.character(seu$seurat_clusters))
  seu$celltype_broad <- dplyr::case_when(
    cl %in% c(10, 6, 8)                    ~ "Cortex",
    cl %in% c(3, 0)                        ~ "Atrichoblast",
    cl %in% c(15)                          ~ "Trichoblast",
    cl %in% c(11, 18, 7, 16)               ~ "Exodermis",
    cl %in% c(23)                          ~ "Endodermis",
    cl %in% c(1, 21)                       ~ "Phloem_Procambium",
    cl %in% c(20)                          ~ "Xylem",
    cl %in% c(19)                          ~ "Pericycle",
    cl %in% c(13, 14, 12, 9, 22, 4, 5, 2) ~ "Meristematic_Zone",
    cl %in% c(17)                          ~ "RC_Columella_QC",
    TRUE                                   ~ NA_character_
  )
  seu
}

CT_ORDER <- c("Atrichoblast", "Trichoblast", "Exodermis", "Endodermis",
              "Cortex", "Pericycle", "Xylem", "Phloem_Procambium",
              "Meristematic_Zone", "RC_Columella_QC")

CT_COLORS <- c(
  "Atrichoblast"      = "#E87D72",
  "Trichoblast"       = "#E76BF3",
  "Exodermis"         = "#53B400",
  "Endodermis"        = "#F8766D",
  "Cortex"            = "#D39200",
  "Pericycle"         = "#00BFC4",
  "Xylem"             = "#FF61C3",
  "Phloem_Procambium" = "#00B9E3",
  "Meristematic_Zone" = "#93AA00",
  "RC_Columella_QC"   = "#00BA38"
)

CT_DISPLAY <- c(
  "Atrichoblast"      = "Atrichoblast",
  "Trichoblast"       = "Trichoblast",
  "Exodermis"         = "Exodermis",
  "Endodermis"        = "Endodermis",
  "Cortex"            = "Cortex",
  "Pericycle"         = "Pericycle",
  "Xylem"             = "Xylem",
  "Phloem_Procambium" = "Phloem&Procamb",
  "Meristematic_Zone" = "Merist.",
  "RC_Columella_QC"   = "RC"
)

# ============================================================
# SHARED THEME
# ============================================================
theme_umap <- function() {
  theme_classic(base_size = 12) +
    theme(
      plot.title      = element_text(face = "bold", size = 14, hjust = 0.5),
      axis.line       = element_line(color = "black", linewidth = 0.5),
      axis.ticks      = element_line(color = "black"),
      axis.text       = element_text(size = 10, color = "black"),
      axis.title      = element_text(size = 11),
      legend.position = "none",
      plot.tag        = element_text(face = "bold", size = 16),
      plot.margin     = margin(8, 8, 8, 8)
    )
}

# ============================================================
# FUNCTION: make cluster + celltype UMAP pair for one object
# ============================================================
make_umap_pair <- function(seu, title_prefix) {
  
  # Annotate
  seu <- annotate_broad(seu)
  seu$celltype_broad <- factor(seu$celltype_broad, levels = CT_ORDER)
  seu@meta.data$celltype_label <- CT_DISPLAY[as.character(seu@meta.data$celltype_broad)]
  
  cat(sprintf("\n--- %s ---\n", title_prefix))
  cat("Cells:", ncol(seu), "\n")
  cat("Cluster IDs:", paste(sort(unique(
    as.integer(as.character(seu$seurat_clusters)))), collapse = ", "), "\n")
  cat("Cell type counts:\n")
  print(table(seu$celltype_broad, useNA = "ifany"))
  
  # Panel (a) — clusters
  p_cl <- DimPlot(seu,
                  reduction  = "umap",
                  group.by   = "seurat_clusters",
                  label      = TRUE,
                  label.size = 4.5,
                  label.box  = TRUE,
                  repel      = TRUE,
                  pt.size    = 0.2) +
    ggtitle(paste0(title_prefix, " — Clusters")) +
    labs(x = "umap_1", y = "umap_2") +
    theme_umap()
  
  # Panel (b) — cell types
  p_ct <- DimPlot(seu,
                  reduction  = "umap",
                  group.by   = "celltype_label",
                  label      = TRUE,
                  label.size = 5,
                  label.box  = TRUE,
                  repel      = TRUE,
                  pt.size    = 0.2,
                  cols       = setNames(CT_COLORS,
                                        CT_DISPLAY[names(CT_COLORS)])) +
    ggtitle(paste0(title_prefix, " — Cell types")) +
    labs(x = "umap_1", y = "umap_2") +
    theme_umap()
  
  list(cluster = p_cl, celltype = p_ct)
}

# ============================================================
# LOAD WHOLE OBJECT
# ============================================================
cat("Loading merged Seurat object...\n")
seu_all <- readRDS(SEURAT_OBJ)

# Check what the experiment/sample column is called
cat("Metadata columns:", paste(colnames(seu_all@meta.data), collapse = ", "), "\n")

# Check unique values to find the NLP7a/NLP7b split column
# Common names: orig.ident, sample, experiment, condition
cat("orig.ident values:", paste(unique(seu_all$orig.ident), collapse = ", "), "\n")

# ============================================================
# SUBSET NLP7a and NLP7b
# — adjust the identity strings below to match your orig.ident values
# ============================================================
seu_a <- subset(seu_all, subset = project == "NLP7a")
seu_b <- subset(seu_all, subset = project == "NLP7b")

cat(sprintf("\nNLP7a cells: %d | NLP7b cells: %d\n", ncol(seu_a), ncol(seu_b)))

# ============================================================
# MAKE UMAP PAIRS
# ============================================================
plots_a <- make_umap_pair(seu_a, "NLP7a")
plots_b <- make_umap_pair(seu_b, "NLP7b")

# ============================================================
# COMBINE: NLP7a row then NLP7b row
# Layout:
#   (a) NLP7a clusters | (b) NLP7a cell types
#   (c) NLP7b clusters | (d) NLP7b cell types
# ============================================================
p_final <- (plots_a$cluster + plots_a$celltype) /
  (plots_b$cluster + plots_b$celltype) +
  plot_annotation(
    tag_levels = "a",
    tag_prefix = "(",
    tag_suffix = ")",
    theme = theme(
      plot.tag = element_text(face = "bold", size = 16)
    )
  ) +
  plot_layout(heights = c(1, 1))

# ============================================================
# SAVE
# ============================================================
ggsave(file.path(OUT, "UMAP_NLP7a_NLP7b_final.png"),
       p_final, width = 16, height = 14, dpi = 300, limitsize = FALSE)
ggsave(file.path(OUT, "UMAP_NLP7a_NLP7b_final.pdf"),
       p_final, width = 16, height = 14, limitsize = FALSE)
cat("\nSaved: UMAP_NLP7a_NLP7b_final (.png + .pdf)\n")

# Also save individual rows
p_a <- plots_a$cluster + plots_a$celltype +
  plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")")
p_b <- plots_b$cluster + plots_b$celltype +
  plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")")

ggsave(file.path(OUT, "UMAP_NLP7a_only.png"),
       p_a, width = 16, height = 7, dpi = 300, limitsize = FALSE)
ggsave(file.path(OUT, "UMAP_NLP7b_only.png"),
       p_b, width = 16, height = 7, dpi = 300, limitsize = FALSE)
cat("Saved: UMAP_NLP7a_only.png and UMAP_NLP7b_only.png\n")

cat("\n=== DONE ===\n")
cat("Output:", OUT, "\n")