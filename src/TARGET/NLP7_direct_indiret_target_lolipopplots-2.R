# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║  NLP7 CELL TYPE SPECIFIC LOLLIPOP PLOTS (black dots)                                   ║
# ║                                                                              ║
# ║  Runs Fisher test ONCE, then makes plots for TWO cutoffs:                   ║
# ║    • raw p_val < 0.05    → NLP7_celltype_fisher_pval/                       ║
# ║    • p_val_adj < 0.05    → NLP7_celltype_fisher_padj/                       ║
# ║                                                                              ║
# ║  3 plots per cutoff:                                                         ║
# ║    Plot 1 — Direct targets:        CD vs CHX                                 ║
# ║    Plot 2 — Indirect targets:      DEX vs DM (all NLP7-responsive)           ║
# ║    Plot 3 — Indirect-only targets: DEX vs DM MINUS CD vs CHX genes           ║
# ╚══════════════════════════════════════════════════════════════════════════════╝

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(patchwork)
  library(openxlsx)
  library(showtext)
  library(sysfonts)
})

font_add("Arial",
         regular    = "/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf",
         bold       = "/usr/share/fonts/truetype/liberation/LiberationSans-Bold.ttf",
         italic     = "/usr/share/fonts/truetype/liberation/LiberationSans-Italic.ttf",
         bolditalic = "/usr/share/fonts/truetype/liberation/LiberationSans-BoldItalic.ttf")
showtext_auto()
showtext_opts(dpi = 300)


# ══════════════════════════════════════════════════════════════════════════════
# PARAMETERS
# ══════════════════════════════════════════════════════════════════════════════

LOG2FC_CUTOFF <- 0.20
PVAL_CUTOFF   <- 0.05   # raw p-value cutoff
PADJ_CUTOFF   <- 0.05   # BH-adjusted p-value cutoff
MIN_PCT_EXPR  <- 0.02
MIN_CELLS     <- 2

SAMPLES <- list(
  NLP7a = list(CD = "CD_X", CHX = "CHX_X", DEX = "DEX_X", DM = "DM_X"),
  NLP7b = list(CD = "CD_4", CHX = "CHX_2", DEX = "DEX_3", DM = "DM_1")
)

BASE_DIR   <- "~/Work/Plots_mergedfile_a_b"
OUT_PVAL   <- file.path(path.expand(BASE_DIR), "NLP7_celltype_fisher_pval_blackdots")
OUT_PADJ   <- file.path(path.expand(BASE_DIR), "NLP7_celltype_fisher_padj_blackdots")
dir.create(OUT_PVAL, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_PADJ, recursive = TRUE, showWarnings = FALSE)

CT_COLS <- c(
  Exodermis         = "#E76F51",
  Cortex            = "#F4A261",
  Endodermis        = "#E9C46A",
  Pericycle         = "#2A9D8F",
  Xylem             = "#264653",
  Phloem_Procambium = "#6A4C93",
  Trichoblast       = "#43AA8B",
  Atrichoblast      = "#90BE6D",
  Meristematic_Zone = "#F9C74F",
  RC_Columella_QC   = "#577590"
)

cat("Output (pval) :", OUT_PVAL, "\n")
cat("Output (padj) :", OUT_PADJ, "\n")
cat(sprintf("Cutoffs: raw p_val < %.2f | p_val_adj < %.2f | |log2FC| > %.2f\n",
            PVAL_CUTOFF, PADJ_CUTOFF, LOG2FC_CUTOFF))


# ══════════════════════════════════════════════════════════════════════════════
# HELPER FUNCTIONS
# ══════════════════════════════════════════════════════════════════════════════

strip_version <- function(x) gsub("\\.[0-9]+$", "", x)

get_counts_mat <- function(seu) {
  tryCatch(
    GetAssayData(seu, assay = "RNA", layer = "counts"),
    error = function(e) GetAssayData(seu, assay = "RNA", slot = "counts"))
}

get_norm_mat <- function(seu) {
  tryCatch(
    GetAssayData(seu, assay = "RNA", layer = "data"),
    error = function(e) GetAssayData(seu, assay = "RNA", slot = "data"))
}

annotate_broad <- function(seu) {
  cl <- as.integer(as.character(seu$seurat_clusters))
  seu$celltype_broad <- dplyr::case_when(
    cl %in% c(10, 6, 8)               ~ "Cortex",
    cl %in% c(3, 0)                   ~ "Atrichoblast",
    cl %in% c(15)                     ~ "Trichoblast",
    cl %in% c(11, 18, 7, 16)          ~ "Exodermis",
    cl %in% c(23)                     ~ "Endodermis",
    cl %in% c(1, 21)                  ~ "Phloem_Procambium",
    cl %in% c(20)                     ~ "Xylem",
    cl %in% c(19)                     ~ "Pericycle",
    cl %in% c(13,14,12,9,22,4,5,2)   ~ "Meristematic_Zone",
    cl %in% c(17)                     ~ "RC_Columella_QC",
    TRUE                              ~ NA_character_
  )
  cat("  Cell type counts:\n")
  print(sort(table(seu$celltype_broad), decreasing = TRUE))
  return(seu)
}


# ══════════════════════════════════════════════════════════════════════════════
# FISHER EXACT TEST PER CELL TYPE
# Returns raw p_val AND p_val_adj — cutoff applied later
# ══════════════════════════════════════════════════════════════════════════════

run_fisher_ct <- function(seu_ct, cond1_label, cond2_label,
                          tf_label, ct_label, comparison_label) {
  
  counts   <- get_counts_mat(seu_ct)
  norm_mat <- get_norm_mat(seu_ct)
  
  cond1_cells <- colnames(seu_ct)[seu_ct$orig.ident == cond1_label]
  cond2_cells <- colnames(seu_ct)[seu_ct$orig.ident == cond2_label]
  n1 <- length(cond1_cells)
  n2 <- length(cond2_cells)
  
  if (n1 < MIN_CELLS | n2 < MIN_CELLS) {
    cat(sprintf("    SKIPPED %s | %s | %s: n1=%d n2=%d\n",
                tf_label, ct_label, comparison_label, n1, n2))
    return(NULL)
  }
  
  cat(sprintf("    %s | %s | %s: n1=%d n2=%d\n",
              comparison_label, tf_label, ct_label, n1, n2))
  
  lib1 <- sum(counts[, cond1_cells])
  lib2 <- sum(counts[, cond2_cells])
  
  mat1 <- norm_mat[, cond1_cells, drop = FALSE]
  mat2 <- norm_mat[, cond2_cells, drop = FALSE]
  
  pct1 <- rowSums(mat1 > 0) / n1
  pct2 <- rowSums(mat2 > 0) / n2
  expressed <- (pct1 >= MIN_PCT_EXPR) | (pct2 >= MIN_PCT_EXPR)
  if (sum(expressed) == 0) return(NULL)
  
  cnt1   <- rowSums(counts[, cond1_cells, drop = FALSE])
  cnt2   <- rowSums(counts[, cond2_cells, drop = FALSE])
  log2fc <- log2((cnt1 / lib1) * 1e6 + 1) -
    log2((cnt2 / lib2) * 1e6 + 1)
  
  pos1 <- rowSums(mat1 > 0); neg1 <- n1 - pos1
  pos2 <- rowSums(mat2 > 0); neg2 <- n2 - pos2
  
  pvals <- rep(NA_real_, nrow(norm_mat))
  expr_genes <- which(expressed)
  pvals[expr_genes] <- mapply(
    function(a, b, c, d)
      tryCatch(
        fisher.test(matrix(c(a,b,c,d), nrow=2),
                    alternative="two.sided")$p.value,
        error = function(e) NA_real_),
    pos1[expr_genes], neg1[expr_genes],
    pos2[expr_genes], neg2[expr_genes]
  )
  
  # BH correction
  padj <- rep(NA_real_, nrow(norm_mat))
  padj[expr_genes] <- p.adjust(pvals[expr_genes], method = "BH")
  
  # Return ALL results — regulation will be assigned per cutoff downstream
  tibble(
    gene       = rownames(norm_mat),
    gene_base  = strip_version(rownames(norm_mat)),
    log2FC     = as.numeric(log2fc),
    pct_cond1  = as.numeric(pct1),
    pct_cond2  = as.numeric(pct2),
    p_val      = pvals,
    p_val_adj  = padj,
    expressed  = expressed,
    TF         = tf_label,
    celltype   = ct_label,
    comparison = comparison_label
  ) %>% filter(expressed)
}


# ══════════════════════════════════════════════════════════════════════════════
# APPLY CUTOFF AND CLASSIFY TARGETS
# cutoff_col: "p_val" or "p_val_adj"
# ══════════════════════════════════════════════════════════════════════════════

apply_cutoff <- function(de_cd_chx, de_dex_dm, cutoff_col, cutoff_val) {
  
  empty_df <- tibble(
    gene=character(), gene_base=character(), log2FC=numeric(),
    pct_cond1=numeric(), pct_cond2=numeric(), p_val=numeric(),
    p_val_adj=numeric(), TF=character(), celltype=character(),
    comparison=character(), regulation=character()
  )
  sel_cols <- c("gene","gene_base","celltype","TF","comparison",
                "log2FC","pct_cond1","pct_cond2","p_val","p_val_adj",
                "regulation")
  
  add_regulation <- function(df) {
    if (is.null(df)) return(empty_df)
    df %>% mutate(
      regulation = case_when(
        !is.na(.data[[cutoff_col]]) & .data[[cutoff_col]] < cutoff_val &
          log2FC >  LOG2FC_CUTOFF ~ "Activated",
        !is.na(.data[[cutoff_col]]) & .data[[cutoff_col]] < cutoff_val &
          log2FC < -LOG2FC_CUTOFF ~ "Repressed",
        TRUE ~ "Not_significant"
      )
    ) %>% select(all_of(sel_cols))
  }
  
  res_cd  <- add_regulation(de_cd_chx)
  res_dex <- add_regulation(de_dex_dm)
  
  d_pos <- res_cd  %>% filter(regulation == "Activated")
  d_neg <- res_cd  %>% filter(regulation == "Repressed")
  i_pos <- res_dex %>% filter(regulation == "Activated")
  i_neg <- res_dex %>% filter(regulation == "Repressed")
  
  # Indirect-only: DEX vs DM sig genes NOT in CD vs CHX sig genes (per direction)
  io_pos <- i_pos %>% filter(!gene_base %in% unique(d_pos$gene_base))
  io_neg <- i_neg %>% filter(!gene_base %in% unique(d_neg$gene_base))
  
  list(
    direct_pos        = d_pos,
    direct_neg        = d_neg,
    indirect_pos      = i_pos,
    indirect_neg      = i_neg,
    indirect_only_pos = io_pos,
    indirect_only_neg = io_neg
  )
}


# ══════════════════════════════════════════════════════════════════════════════
# PIPELINE — runs all cell types for one Seurat object
# Returns raw Fisher results (no cutoff yet)
# ══════════════════════════════════════════════════════════════════════════════

run_pipeline_raw <- function(seu, samples, tf_label) {
  celltypes <- sort(unique(na.omit(seu$celltype_broad)))
  setNames(lapply(celltypes, function(ct) {
    cat(sprintf("\n  ── %s | %s ──\n", tf_label, ct))
    ct_cells <- colnames(seu)[!is.na(seu$celltype_broad) &
                                seu$celltype_broad == ct]
    seu_ct <- seu[, ct_cells]
    cat(sprintf("    Total cells: %d\n", ncol(seu_ct)))
    list(
      cd_chx = run_fisher_ct(seu_ct, samples$CD,  samples$CHX,
                             tf_label, ct, "CD_vs_CHX"),
      dex_dm = run_fisher_ct(seu_ct, samples$DEX, samples$DM,
                             tf_label, ct, "DEX_vs_DM")
    )
  }), celltypes)
}


# ══════════════════════════════════════════════════════════════════════════════
# LOAD, ANNOTATE, RUN FISHER
# ══════════════════════════════════════════════════════════════════════════════

cat("\n[Step 1] Loading Seurat objects ...\n")
seu_7a <- readRDS("/quobyte/sbradygrp/people/Deeksha/SC_NLP7a/NLP7a_analyzed.rds")
seu_7b <- readRDS("/quobyte/sbradygrp/people/Deeksha/SC_NLP7b/NLP7b_analyzed.rds")

cat("\n[Step 2] Annotating cell types ...\n")
cat("  NLP7a:\n"); seu_7a <- annotate_broad(seu_7a)
cat("  NLP7b:\n"); seu_7b <- annotate_broad(seu_7b)

if (inherits(seu_7a[["RNA"]], "Assay5")) seu_7a <- JoinLayers(seu_7a, assay="RNA")
if (inherits(seu_7b[["RNA"]], "Assay5")) seu_7b <- JoinLayers(seu_7b, assay="RNA")

cat("\n[Step 3] Running Fisher test per cell type — NLP7a ...\n")
raw_7a <- run_pipeline_raw(seu_7a, SAMPLES$NLP7a, "NLP7a")

cat("\n[Step 4] Running Fisher test per cell type — NLP7b ...\n")
raw_7b <- run_pipeline_raw(seu_7b, SAMPLES$NLP7b, "NLP7b")

cat("\n  Fisher tests complete. Now applying cutoffs ...\n")


# ══════════════════════════════════════════════════════════════════════════════
# APPLY BOTH CUTOFFS
# ══════════════════════════════════════════════════════════════════════════════

all_celltypes <- union(names(raw_7a), names(raw_7b))

# Apply raw p_val cutoff
targets_pval_7a <- setNames(lapply(names(raw_7a), function(ct)
  apply_cutoff(raw_7a[[ct]]$cd_chx, raw_7a[[ct]]$dex_dm, "p_val", PVAL_CUTOFF)
), names(raw_7a))

targets_pval_7b <- setNames(lapply(names(raw_7b), function(ct)
  apply_cutoff(raw_7b[[ct]]$cd_chx, raw_7b[[ct]]$dex_dm, "p_val", PVAL_CUTOFF)
), names(raw_7b))

# Apply BH-adjusted p_val_adj cutoff
targets_padj_7a <- setNames(lapply(names(raw_7a), function(ct)
  apply_cutoff(raw_7a[[ct]]$cd_chx, raw_7a[[ct]]$dex_dm, "p_val_adj", PADJ_CUTOFF)
), names(raw_7a))

targets_padj_7b <- setNames(lapply(names(raw_7b), function(ct)
  apply_cutoff(raw_7b[[ct]]$cd_chx, raw_7b[[ct]]$dex_dm, "p_val_adj", PADJ_CUTOFF)
), names(raw_7b))


# ══════════════════════════════════════════════════════════════════════════════
# BUILD SUMMARY TABLE (works for either cutoff)
# ══════════════════════════════════════════════════════════════════════════════

build_summary <- function(t7a, t7b) {
  cts <- union(names(t7a), names(t7b))
  bind_rows(lapply(sort(cts), function(ct) {
    g7a <- t7a[[ct]]
    g7b <- t7b[[ct]]
    data.frame(
      celltype                       = ct,
      NLP7a_direct_activated         = if (!is.null(g7a)) nrow(g7a$direct_pos)        else NA,
      NLP7a_direct_repressed         = if (!is.null(g7a)) nrow(g7a$direct_neg)        else NA,
      NLP7a_indirect_activated       = if (!is.null(g7a)) nrow(g7a$indirect_pos)      else NA,
      NLP7a_indirect_repressed       = if (!is.null(g7a)) nrow(g7a$indirect_neg)      else NA,
      NLP7a_indirect_only_activated  = if (!is.null(g7a)) nrow(g7a$indirect_only_pos) else NA,
      NLP7a_indirect_only_repressed  = if (!is.null(g7a)) nrow(g7a$indirect_only_neg) else NA,
      NLP7b_direct_activated         = if (!is.null(g7b)) nrow(g7b$direct_pos)        else NA,
      NLP7b_direct_repressed         = if (!is.null(g7b)) nrow(g7b$direct_neg)        else NA,
      NLP7b_indirect_activated       = if (!is.null(g7b)) nrow(g7b$indirect_pos)      else NA,
      NLP7b_indirect_repressed       = if (!is.null(g7b)) nrow(g7b$indirect_neg)      else NA,
      NLP7b_indirect_only_activated  = if (!is.null(g7b)) nrow(g7b$indirect_only_pos) else NA,
      NLP7b_indirect_only_repressed  = if (!is.null(g7b)) nrow(g7b$indirect_only_neg) else NA
    )
  })) %>% arrange(desc(NLP7a_direct_activated + NLP7a_direct_repressed))
}

summary_pval <- build_summary(targets_pval_7a, targets_pval_7b)
summary_padj <- build_summary(targets_padj_7a, targets_padj_7b)

cat("\n  Summary — raw p_val < 0.05:\n");  print(summary_pval)
cat("\n  Summary — p_val_adj < 0.05:\n"); print(summary_padj)


# ══════════════════════════════════════════════════════════════════════════════
# LOLLIPOP PLOT FUNCTION
# ══════════════════════════════════════════════════════════════════════════════

make_lollipop <- function(df, col_up, col_down, tf_title, y_lim, subtitle_txt) {
  df <- df %>%
    mutate(
      activated = .data[[col_up]],
      repressed = .data[[col_down]],
      rep_neg   = -repressed
    )
  
  ggplot(df) +
    geom_hline(yintercept = 0, colour = "grey30", linewidth = 0.8) +
    
    geom_segment(aes(x = celltype, xend = celltype, y = 0, yend = rep_neg),
                 colour = "grey60", linewidth = 1.8) +
    geom_point(aes(x = celltype, y = rep_neg),
               shape = 21, fill = "black", colour = "white", size = 7, stroke = 0.7) +
    geom_text(aes(x = celltype, y = rep_neg,
                  label = ifelse(repressed > 0, repressed, "")),
              nudge_y = -y_lim * 0.09, hjust = 1, size = 4,
              colour = "black", fontface = "bold") +
    
    geom_segment(aes(x = celltype, xend = celltype, y = 0, yend = activated),
                 colour = "grey60", linewidth = 1.8) +
    geom_point(aes(x = celltype, y = activated),
               shape = 21, fill = "black", colour = "white", size = 7, stroke = 0.7) +
    geom_text(aes(x = celltype, y = activated,
                  label = ifelse(activated > 0, activated, "")),
              nudge_y = y_lim * 0.09, hjust = 0, size = 4,
              colour = "black", fontface = "bold") +
    
    annotate("text", x = Inf, y =  y_lim * 0.97,
             label = "Activates \u2192", hjust = 1.05, vjust = -0.5,
             size = 4.5, colour = "#B2182B", fontface = "bold") +
    annotate("text", x = Inf, y = -y_lim * 0.97,
             label = "\u2190 Represses", hjust = 1.05, vjust = -0.5,
             size = 4.5, colour = "#2166AC", fontface = "bold") +
    
    scale_y_continuous(
      labels = function(x) abs(x),
      limits = c(-y_lim, y_lim),
      expand = expansion(mult = c(0.08, 0.08)),
      breaks = scales::pretty_breaks(n = 5)
    ) +
    coord_flip(clip = "off") +
    labs(title = tf_title, subtitle = NULL, x = NULL,
         y = "Number of target genes") +
    theme_classic(base_size = 14, base_family = "Arial") +
    theme(
      plot.title         = element_text(face="bold", size=15,
                                        hjust=0.5, colour="black"),
      plot.subtitle      = element_text(size=11, hjust=0.5, colour="grey40"),
      axis.title.x       = element_text(size=13, colour="black",
                                        margin=margin(t=6)),
      axis.title.y       = element_blank(),
      axis.text.y        = element_text(face="bold", size=13, colour="black"),
      axis.text.x        = element_text(size=12, colour="black"),
      axis.ticks         = element_line(colour="black", linewidth=0.5),
      axis.line          = element_line(colour="black", linewidth=0.6),
      panel.grid.major.x = element_blank(),
      panel.grid.minor.x = element_blank(),
      plot.background    = element_rect(fill="white", colour=NA),
      panel.background   = element_rect(fill="white", colour=NA),
      plot.margin        = margin(8, 65, 8, 8, unit="pt")
    )
}


# ══════════════════════════════════════════════════════════════════════════════
# MAKE ALL PLOTS FOR ONE CUTOFF VERSION
# ══════════════════════════════════════════════════════════════════════════════

make_and_save_plots <- function(summary_df, out_dir, subtitle_txt, file_tag) {
  
  ct_order <- summary_df %>%
    arrange(NLP7a_direct_activated + NLP7a_direct_repressed) %>%
    pull(celltype)
  
  plot_df <- summary_df %>%
    mutate(celltype = factor(celltype, levels = ct_order))
  
  pa_theme <- theme(
    text            = element_text(family = "Arial"),
    plot.title      = element_text(face="bold", size=16,
                                   hjust=0.5, colour="black"),
    plot.subtitle   = element_text(size=11, hjust=0.5, colour="grey40"),
    plot.background = element_rect(fill="white", colour=NA)
  )
  
  y_direct       <- max(c(plot_df$NLP7a_direct_activated,       plot_df$NLP7a_direct_repressed,
                          plot_df$NLP7b_direct_activated,       plot_df$NLP7b_direct_repressed),
                        na.rm=TRUE) * 1.3
  
  y_indirect     <- max(c(plot_df$NLP7a_indirect_activated,     plot_df$NLP7a_indirect_repressed,
                          plot_df$NLP7b_indirect_activated,     plot_df$NLP7b_indirect_repressed),
                        na.rm=TRUE) * 1.3
  
  y_indirect_only <- max(c(plot_df$NLP7a_indirect_only_activated, plot_df$NLP7a_indirect_only_repressed,
                           plot_df$NLP7b_indirect_only_activated, plot_df$NLP7b_indirect_only_repressed),
                         na.rm=TRUE) * 1.3
  
  p_direct <- (
    make_lollipop(plot_df, "NLP7a_direct_activated", "NLP7a_direct_repressed",
                  "NLP7a", y_direct, subtitle_txt) |
      make_lollipop(plot_df, "NLP7b_direct_activated", "NLP7b_direct_repressed",
                    "NLP7b", y_direct, subtitle_txt)
  ) + plot_annotation(
    title    = "NLP7 direct target genes per root cell type (CD vs CHX)",
    subtitle = subtitle_txt,
    theme    = pa_theme)
  
  p_indirect <- (
    make_lollipop(plot_df, "NLP7a_indirect_activated", "NLP7a_indirect_repressed",
                  "NLP7a", y_indirect, subtitle_txt) |
      make_lollipop(plot_df, "NLP7b_indirect_activated", "NLP7b_indirect_repressed",
                    "NLP7b", y_indirect, subtitle_txt)
  ) + plot_annotation(
    title    = "NLP7 indirect target genes per root cell type (DEX vs DM)",
    subtitle = subtitle_txt,
    theme    = pa_theme)
  
  p_indirect_only <- (
    make_lollipop(plot_df, "NLP7a_indirect_only_activated", "NLP7a_indirect_only_repressed",
                  "NLP7a", y_indirect_only, subtitle_txt) |
      make_lollipop(plot_df, "NLP7b_indirect_only_activated", "NLP7b_indirect_only_repressed",
                    "NLP7b", y_indirect_only, subtitle_txt)
  ) + plot_annotation(
    title    = "NLP7 indirect-only target genes per root cell type (DEX vs DM minus CD vs CHX)",
    subtitle = subtitle_txt,
    theme    = pa_theme)
  
  for (item in list(
    list(p_direct,        paste0("NLP7_direct_targets_lollipop_",        file_tag), 16, 8),
    list(p_indirect,      paste0("NLP7_indirect_targets_lollipop_",      file_tag), 16, 8),
    list(p_indirect_only, paste0("NLP7_indirect_only_targets_lollipop_", file_tag), 16, 8)
  )) {
    ggsave(file.path(out_dir, paste0(item[[2]], ".pdf")),
           item[[1]], width=item[[3]], height=item[[4]],
           bg="white", device=cairo_pdf)
    png_path <- file.path(out_dir, paste0(item[[2]], ".png"))
    if (requireNamespace("ragg", quietly=TRUE)) {
      ggsave(png_path, item[[1]], width=item[[3]], height=item[[4]],
             dpi=300, bg="white", device=ragg::agg_png)
    } else {
      ggsave(png_path, item[[1]], width=item[[3]], height=item[[4]],
             dpi=300, bg="white")
    }
    cat(sprintf("  Saved: %s\n", item[[2]]))
  }
}


# ══════════════════════════════════════════════════════════════════════════════
# SAVE EXCEL WITH SUMMARY + GENE LIST SHEETS
# ══════════════════════════════════════════════════════════════════════════════

save_excel <- function(summary_df, t7a, t7b, out_dir, file_name) {
  
  wb <- createWorkbook()
  hs <- createStyle(fontColour="#FFFFFF", fgFill="#2C3E50",
                    halign="center", textDecoration="bold")
  
  addWorksheet(wb, "SUMMARY")
  writeData(wb, "SUMMARY", summary_df)
  addStyle(wb, "SUMMARY", hs, rows=1, cols=1:ncol(summary_df), gridExpand=TRUE)
  setColWidths(wb, "SUMMARY", cols=1:ncol(summary_df), widths=25)
  
  collect_genes <- function(targets_list, slot_name) {
    bind_rows(lapply(names(targets_list), function(ct) {
      g <- targets_list[[ct]]
      if (!is.null(g) && !is.null(g[[slot_name]]) && nrow(g[[slot_name]]) > 0)
        g[[slot_name]]
      else NULL
    }))
  }
  
  sheet_specs <- list(
    list("NLP7a_direct_activated",       t7a, "direct_pos"),
    list("NLP7a_direct_repressed",       t7a, "direct_neg"),
    list("NLP7a_indirect_activated",     t7a, "indirect_pos"),
    list("NLP7a_indirect_repressed",     t7a, "indirect_neg"),
    list("NLP7a_indirectOnly_activated", t7a, "indirect_only_pos"),
    list("NLP7a_indirectOnly_repressed", t7a, "indirect_only_neg"),
    list("NLP7b_direct_activated",       t7b, "direct_pos"),
    list("NLP7b_direct_repressed",       t7b, "direct_neg"),
    list("NLP7b_indirect_activated",     t7b, "indirect_pos"),
    list("NLP7b_indirect_repressed",     t7b, "indirect_neg"),
    list("NLP7b_indirectOnly_activated", t7b, "indirect_only_pos"),
    list("NLP7b_indirectOnly_repressed", t7b, "indirect_only_neg")
  )
  
  for (spec in sheet_specs) {
    df_genes <- collect_genes(spec[[2]], spec[[3]])
    addWorksheet(wb, spec[[1]])
    if (nrow(df_genes) > 0) {
      writeData(wb, spec[[1]], df_genes)
      addStyle(wb, spec[[1]], hs, rows=1, cols=1:ncol(df_genes), gridExpand=TRUE)
      setColWidths(wb, spec[[1]], cols=1:ncol(df_genes), widths=18)
    } else {
      writeData(wb, spec[[1]], data.frame(note="No significant genes"))
    }
    cat(sprintf("  Sheet written: %s\n", spec[[1]]))
  }
  
  saveWorkbook(wb, file.path(out_dir, file_name), overwrite=TRUE)
  cat(sprintf("  Saved: %s\n", file_name))
}


# ══════════════════════════════════════════════════════════════════════════════
# RUN BOTH VERSIONS
# ══════════════════════════════════════════════════════════════════════════════

cat("\n[Step 5] Making plots — raw p_val < 0.05 ...\n")
make_and_save_plots(
  summary_pval, OUT_PVAL,
  subtitle_txt = "p_val (raw) < 0.05 | |log2FC| > 0.20",
  file_tag     = "pval"
)

cat("\n[Step 6] Making plots — p_val_adj (BH) < 0.05 ...\n")
make_and_save_plots(
  summary_padj, OUT_PADJ,
  subtitle_txt = "p_val_adj (BH) < 0.05 | |log2FC| > 0.20",
  file_tag     = "padj"
)

cat("\n[Step 7] Saving Excel — raw p_val < 0.05 ...\n")
save_excel(summary_pval, targets_pval_7a, targets_pval_7b,
           OUT_PVAL, "NLP7_celltype_fisher_targets_pval.xlsx")

cat("\n[Step 8] Saving Excel — p_val_adj (BH) < 0.05 ...\n")
save_excel(summary_padj, targets_padj_7a, targets_padj_7b,
           OUT_PADJ, "NLP7_celltype_fisher_targets_padj.xlsx")


# ══════════════════════════════════════════════════════════════════════════════
# DONE
# ══════════════════════════════════════════════════════════════════════════════

cat("\n", strrep("=", 65), "\n")
cat("  COMPLETE\n")
cat(strrep("=", 65), "\n\n")
cat("OUTPUTS:\n\n")
cat("  NLP7_celltype_fisher_pval/   (raw p_val < 0.05)\n")
cat("    NLP7_direct_targets_lollipop_pval.pdf/.png\n")
cat("    NLP7_indirect_targets_lollipop_pval.pdf/.png\n")
cat("    NLP7_indirect_only_targets_lollipop_pval.pdf/.png\n")
cat("    NLP7_celltype_fisher_targets_pval.xlsx\n\n")
cat("  NLP7_celltype_fisher_padj/   (p_val_adj BH < 0.05)\n")
cat("    NLP7_direct_targets_lollipop_padj.pdf/.png\n")
cat("    NLP7_indirect_targets_lollipop_padj.pdf/.png\n")
cat("    NLP7_indirect_only_targets_lollipop_padj.pdf/.png\n")
cat("    NLP7_celltype_fisher_targets_padj.xlsx\n\n")
cat("  Each Excel has 13 sheets:\n")
cat("    SUMMARY + NLP7a/NLP7b x direct/indirect/indirect-only x activated/repressed\n")