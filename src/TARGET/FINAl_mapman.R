library(tidyverse)
library(openxlsx)

# ============================================================
# SETTINGS
# ============================================================
MAPMAN    <- "~/GO_version4.0_solanumlycopersicum/mapman_annotation.txt"
EXCEL     <- "~/Work/Plots_mergedfile_a_b/NLP7_celltype_specific_fisher/NLP7_celltype_fisher_targets.xlsx"
OUT       <- "~/Work/Plots_mergedfile_a_b/MapMan_enrichment/"
MIN_GENES <- 2

dir.create(file.path(OUT, "plots"),   showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(OUT, "results"), showWarnings = FALSE, recursive = TRUE)

CT_ORDER <- c("Atrichoblast", "Trichoblast", "Exodermis", "Endodermis",
              "Cortex", "Pericycle", "Xylem", "Phloem_Procambium",
              "Meristematic_Zone", "RC_Columella_QC")

CT_LABELS <- c(
  "Atrichoblast"      = "Atrichoblast",
  "Trichoblast"       = "Trichoblast",
  "Exodermis"         = "Exodermis",
  "Endodermis"        = "Endodermis",
  "Cortex"            = "Cortex",
  "Pericycle"         = "Pericycle",
  "Xylem"             = "Xylem",
  "Phloem_Procambium" = "Phloem/\nProcambium",
  "Meristematic_Zone" = "Meristematic\nZone",
  "RC_Columella_QC"   = "Root Cap/\nColumella/QC"
)

# Shared theme base
theme_mapman <- function(base = 11) {
  theme_bw(base_size = base) +
    theme(
      plot.title        = element_text(face = "bold", size = base + 2, hjust = 0),
      plot.subtitle     = element_text(size = base - 1, color = "grey40", hjust = 0),
      strip.text        = element_text(face = "bold", size = base + 1, color = "white"),
      strip.background  = element_rect(fill = "#2c5282", color = NA),
      panel.grid.major  = element_blank(),
      panel.grid.minor  = element_blank(),
      panel.border      = element_rect(color = "grey70", linewidth = 0.4),
      legend.title      = element_text(size = base - 2, face = "bold"),
      legend.text       = element_text(size = base - 3),
      plot.margin       = margin(10, 15, 10, 10)
    )
}

# ============================================================
# HELPER
# ============================================================
clean_id <- function(x) {
  x <- sub("^gene:", "", x)
  x <- sub("\\.\\d+(\\.\\d+)*$", "", x)
  toupper(trimws(x))
}

save_plot <- function(p, name, w, h) {
  ggsave(file.path(OUT, "plots", paste0(name, ".png")),
         p, width = w, height = h, dpi = 300, limitsize = FALSE)
  ggsave(file.path(OUT, "plots", paste0(name, ".pdf")),
         p, width = w, height = h, limitsize = FALSE)
  cat("Saved:", name, "\n")
}

# ============================================================
# STEP 1: Load MapMan annotation
# ============================================================
cat("=== Loading MapMan annotation ===\n")
mapman_raw <- read.table(MAPMAN, header = TRUE, sep = "\t",
                         quote = "", fill = TRUE)

mapman <- mapman_raw %>%
  filter(!is.na(TYPE) & TYPE == TRUE) %>%
  mutate(
    gene_id        = clean_id(gsub("'", "", IDENTIFIER)),
    bincode        = gsub("'", "", BINCODE),
    bin_full       = gsub("'", "", NAME),
    broad_category = sub("\\..*", "", bin_full),
    full_name      = gsub("\\.", " > ", bin_full)
  ) %>%
  filter(gene_id != "" & !is.na(gene_id))

mapman_bg <- unique(mapman$gene_id)
cat(sprintf("MapMan: %d genes | %d bins\n",
            length(mapman_bg), n_distinct(mapman$bincode)))

# ============================================================
# STEP 2: Load direct target genes from Excel
# ============================================================
cat("\n=== Loading direct target genes ===\n")

nlp7a_act <- read.xlsx(EXCEL, sheet = "NLP7a_direct_activated")
nlp7a_rep <- read.xlsx(EXCEL, sheet = "NLP7a_direct_repressed")
nlp7b_act <- read.xlsx(EXCEL, sheet = "NLP7b_direct_activated")
nlp7b_rep <- read.xlsx(EXCEL, sheet = "NLP7b_direct_repressed")

nlp7a_act$direction <- "Activated"; nlp7a_act$experiment <- "NLP7a"
nlp7a_rep$direction <- "Repressed"; nlp7a_rep$experiment <- "NLP7a"
nlp7b_act$direction <- "Activated"; nlp7b_act$experiment <- "NLP7b"
nlp7b_rep$direction <- "Repressed"; nlp7b_rep$experiment <- "NLP7b"

sig_genes <- bind_rows(nlp7a_act, nlp7a_rep, nlp7b_act, nlp7b_rep) %>%
  mutate(gene_clean = clean_id(gene))

cat("NLP7a activated:", nrow(nlp7a_act),
    "| repressed:", nrow(nlp7a_rep), "\n")
cat("NLP7b activated:", nrow(nlp7b_act),
    "| repressed:", nrow(nlp7b_rep), "\n")

# ============================================================
# STEP 3: Fisher's exact test enrichment function
# ============================================================
run_mapman <- function(query_genes, label) {
  query   <- intersect(clean_id(query_genes), mapman_bg)
  n_query <- length(query)
  n_bg    <- length(mapman_bg)
  if (n_query < 3) {
    cat(sprintf("  Skipping %s — too few genes (%d)\n", label, n_query))
    return(NULL)
  }
  cat(sprintf("  %s: %d genes\n", label, n_query))
  
  results <- lapply(unique(mapman$bincode), function(bin) {
    bin_genes <- unique(mapman$gene_id[mapman$bincode == bin])
    if (length(bin_genes) < MIN_GENES) return(NULL)
    a <- length(intersect(query, bin_genes))
    if (a == 0) return(NULL)
    b  <- length(setdiff(query, bin_genes))
    c  <- length(bin_genes) - a
    d  <- n_bg - a - b - c
    ft <- fisher.test(matrix(c(a, b, c, d), nrow = 2), alternative = "greater")
    bc <- mapman[mapman$bincode == bin, ][1, ]
    data.frame(
      bincode        = bin,
      broad_category = bc$broad_category,
      full_name      = bc$full_name,
      n_bin          = length(bin_genes),
      n_query_in_bin = a,
      pvalue         = ft$p.value,
      odds_ratio     = as.numeric(ft$estimate),
      GeneRatio      = a / n_query,
      genes_in_bin   = paste(sort(intersect(query, bin_genes)), collapse = ";"),
      stringsAsFactors = FALSE)
  })
  
  res <- bind_rows(results)
  if (nrow(res) == 0) return(NULL)
  res %>%
    arrange(pvalue) %>%
    mutate(padj = p.adjust(pvalue, method = "BH"), label = label)
}

# ============================================================
# STEP 4: Run enrichment — per cell type, experiment, direction
# ============================================================
cat("\n=== Running per-celltype enrichment ===\n")

all_results <- list()
for (exp in c("NLP7a", "NLP7b")) {
  for (ct in unique(sig_genes$celltype)) {
    for (dir in c("Activated", "Repressed")) {
      genes <- sig_genes %>%
        filter(experiment == exp, celltype == ct, direction == dir) %>%
        pull(gene_clean)
      lbl <- paste(exp, ct, dir, sep = "_")
      res <- run_mapman(genes, lbl)
      if (!is.null(res)) {
        res$experiment <- exp; res$celltype <- ct; res$direction <- dir
        all_results[[lbl]] <- res
      }
    }
  }
}

mapman_combined <- bind_rows(all_results)
mapman_sig      <- mapman_combined %>% filter(pvalue < 0.05)
cat(sprintf("\nTotal significant bins (per-celltype): %d\n", nrow(mapman_sig)))

write.csv(mapman_combined,
          file.path(OUT, "results", "mapman_all_bins.csv"), row.names = FALSE)
write.csv(mapman_sig,
          file.path(OUT, "results", "mapman_significant_bins.csv"), row.names = FALSE)

# ============================================================
# Aggregate all plots to BROAD CATEGORY level
# ============================================================
agg_broad <- function(df) {
  df %>%
    group_by(broad_category, celltype, experiment, direction) %>%
    summarise(
      log10pval      = max(-log10(pvalue)),
      n_query_in_bin = sum(n_query_in_bin),
      .groups        = "drop"
    )
}

broad_sig <- agg_broad(mapman_sig)

# Global broad category order (by mean enrichment, for consistent y-axis)
global_cat_order <- broad_sig %>%
  group_by(broad_category) %>%
  summarise(m = mean(log10pval), .groups = "drop") %>%
  arrange(m) %>%
  pull(broad_category)

# ============================================================
# PLOT 1 — Heatmap: Activated targets, all cell types
#           Facet: NLP7a | NLP7b
#           X = cell type, Y = broad category
# ============================================================
cat("\n=== Plot 1: Heatmap — Activated, all cell types ===\n")

p1_df <- broad_sig %>%
  filter(direction == "Activated") %>%
  complete(broad_category, celltype = CT_ORDER, experiment,
           fill = list(log10pval = NA_real_, n_query_in_bin = 0)) %>%
  mutate(
    celltype       = factor(celltype, levels = CT_ORDER),
    experiment     = factor(experiment, levels = c("NLP7a", "NLP7b")),
    broad_category = factor(broad_category, levels = global_cat_order)
  )

p1 <- ggplot(p1_df, aes(x = celltype, y = broad_category, fill = log10pval)) +
  geom_tile(color = "white", linewidth = 0.4) +
  scale_fill_gradient(low = "#c6dbef", high = "#08306b",
                      name = expression(-log[10](p)),
                      na.value = "grey93",
                      guide = guide_colorbar(barwidth = 0.8, barheight = 8)) +
  scale_x_discrete(labels = CT_LABELS) +
  facet_wrap(~experiment, ncol = 2) +
  labs(title    = "MapMan Broad Category Enrichment — Activated Targets",
       subtitle = "NLP7a vs NLP7b across all cell types",
       x = NULL, y = NULL) +
  theme_mapman() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1,
                                   size = 9, face = "bold", color = "grey20"),
        axis.text.y = element_text(size = 9, color = "grey20"))

save_plot(p1, "P1_heatmap_activated_all_celltypes", w = 18, h = 11)

# ============================================================
# PLOT 2 — Heatmap: Repressed targets, all cell types
#           Facet: NLP7a | NLP7b
# ============================================================
cat("\n=== Plot 2: Heatmap — Repressed, all cell types ===\n")

p2_df <- broad_sig %>%
  filter(direction == "Repressed") %>%
  complete(broad_category, celltype = CT_ORDER, experiment,
           fill = list(log10pval = NA_real_, n_query_in_bin = 0)) %>%
  mutate(
    celltype       = factor(celltype, levels = CT_ORDER),
    experiment     = factor(experiment, levels = c("NLP7a", "NLP7b")),
    broad_category = factor(broad_category, levels = global_cat_order)
  )

p2 <- ggplot(p2_df, aes(x = celltype, y = broad_category, fill = log10pval)) +
  geom_tile(color = "white", linewidth = 0.4) +
  scale_fill_gradient(low = "#fdd0a2", high = "#7f2704",
                      name = expression(-log[10](p)),
                      na.value = "grey93",
                      guide = guide_colorbar(barwidth = 0.8, barheight = 8)) +
  scale_x_discrete(labels = CT_LABELS) +
  facet_wrap(~experiment, ncol = 2) +
  labs(title    = "MapMan Broad Category Enrichment — Repressed Targets",
       subtitle = "NLP7a vs NLP7b across all cell types",
       x = NULL, y = NULL) +
  theme_mapman() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1,
                                   size = 9, face = "bold", color = "grey20"),
        axis.text.y = element_text(size = 9, color = "grey20"))

save_plot(p2, "P2_heatmap_repressed_all_celltypes", w = 18, h = 11)

# ============================================================
# PLOT 3 — Dotplot: Activated + Repressed combined
#           Facet: direction (rows) × experiment (cols)
#           X = cell type, Y = broad category, size = genes, color = -log10p
# ============================================================
cat("\n=== Plot 3: Dotplot — Activated & Repressed, all cell types ===\n")

p3_df <- broad_sig %>%
  mutate(
    celltype       = factor(celltype, levels = CT_ORDER),
    experiment     = factor(experiment, levels = c("NLP7a", "NLP7b")),
    direction      = factor(direction, levels = c("Activated", "Repressed")),
    broad_category = factor(broad_category, levels = global_cat_order)
  )

p3 <- ggplot(p3_df,
             aes(x = celltype, y = broad_category,
                 size = n_query_in_bin, color = log10pval)) +
  geom_point(alpha = 0.85) +
  scale_color_gradient(low = "#6baed6", high = "#08306b",
                       name = expression(-log[10](p)),
                       guide = guide_colorbar(barwidth = 0.8, barheight = 8)) +
  scale_size_continuous(name = "# Genes", range = c(2, 11),
                        breaks = c(2, 5, 10, 20, 50)) +
  scale_x_discrete(labels = CT_LABELS) +
  facet_grid(direction ~ experiment) +
  labs(title    = "MapMan Broad Category Enrichment — Direct Targets",
       subtitle = "Activated vs Repressed | NLP7a vs NLP7b | all cell types",
       x = NULL, y = NULL) +
  theme_mapman() +
  theme(axis.text.x      = element_text(angle = 45, hjust = 1,
                                        size = 9, face = "bold", color = "grey20"),
        axis.text.y      = element_text(size = 9, color = "grey20"),
        panel.grid.major.y = element_line(color = "grey92", linewidth = 0.3))

h3 <- max(9, n_distinct(p3_df$broad_category) * 0.45 + 4)
save_plot(p3, "P3_dotplot_act_rep_all_celltypes", w = 20, h = h3)

# ============================================================
# PLOT 3b — Heatmap: Activated + Repressed combined
#            Same layout as P3 dotplot but as heatmap
#            Facet: direction (rows) x experiment (cols)
#            X = cell type, Y = broad category, fill = -log10p
# ============================================================
cat("\n=== Plot 3b: Heatmap — Activated & Repressed, all cell types ===\n")

p3b_df <- broad_sig %>%
  complete(broad_category, celltype = CT_ORDER, experiment, direction,
           fill = list(log10pval = NA_real_, n_query_in_bin = 0)) %>%
  mutate(
    celltype       = factor(celltype,   levels = CT_ORDER),
    experiment     = factor(experiment, levels = c("NLP7a", "NLP7b")),
    direction      = factor(direction,  levels = c("Activated", "Repressed")),
    broad_category = factor(broad_category, levels = global_cat_order)
  )

p3b <- ggplot(p3b_df, aes(x = celltype, y = broad_category, fill = log10pval)) +
  geom_tile(color = "white", linewidth = 0.4) +
  scale_fill_gradient(low = "#c6dbef", high = "#08306b",
                      name = expression(-log[10](p)),
                      na.value = "grey93",
                      guide = guide_colorbar(barwidth = 0.8, barheight = 8)) +
  scale_x_discrete(labels = CT_LABELS) +
  facet_grid(direction ~ experiment) +
  labs(title    = "MapMan Broad Category Enrichment — Direct Targets",
       subtitle = "Activated vs Repressed | NLP7a vs NLP7b | all cell types",
       x = NULL, y = NULL) +
  theme_mapman() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1,
                                   size = 9, face = "bold", color = "grey20"),
        axis.text.y = element_text(size = 9, color = "grey20"))

h3b <- max(9, n_distinct(p3b_df$broad_category) * 0.45 + 4)
save_plot(p3b, "P3b_heatmap_act_rep_all_celltypes", w = 20, h = h3b)

# ============================================================
# PLOT 4 — Exodermis focused dotplot
#           Broad categories on Y
#           X = NLP7a / NLP7b, facet cols = Activated | Repressed
# ============================================================
cat("\n=== Plot 4: Exodermis focused ===\n")

exo_df <- mapman_combined %>%
  filter(celltype == "Exodermis", pvalue < 0.05) %>%
  group_by(broad_category, experiment, direction) %>%
  summarise(
    log10pval      = max(-log10(pvalue)),
    n_query_in_bin = sum(n_query_in_bin),
    .groups        = "drop"
  ) %>%
  mutate(
    experiment = factor(experiment, levels = c("NLP7a", "NLP7b")),
    direction  = factor(direction,  levels = c("Activated", "Repressed"))
  )

if (nrow(exo_df) > 0) {
  exo_cat_order <- exo_df %>%
    group_by(broad_category) %>%
    summarise(best = max(log10pval), .groups = "drop") %>%
    arrange(best) %>% pull(broad_category)
  
  exo_df <- exo_df %>%
    mutate(broad_category = factor(broad_category, levels = exo_cat_order))
  
  p4 <- ggplot(exo_df,
               aes(x = experiment, y = broad_category,
                   size = n_query_in_bin, color = log10pval)) +
    geom_point(alpha = 0.85) +
    scale_color_gradient(low = "#6baed6", high = "#08306b",
                         name = expression(-log[10](p)),
                         guide = guide_colorbar(barwidth = 0.8, barheight = 8)) +
    scale_size_continuous(name = "# Genes", range = c(4, 14),
                          breaks = c(2, 5, 10, 20)) +
    facet_grid(. ~ direction) +
    labs(title    = "MapMan Enrichment — Exodermis Direct Targets",
         subtitle = "NLP7a vs NLP7b | Activated vs Repressed",
         x = NULL, y = NULL) +
    theme_mapman() +
    theme(axis.text.y = element_text(size = 10, color = "grey20"),
          axis.text.x = element_text(size = 11, face = "bold", color = "grey20"),
          panel.grid.major.y = element_line(color = "grey92", linewidth = 0.3))
  
  h4 <- max(5, n_distinct(exo_df$broad_category) * 0.5 + 3)
  save_plot(p4, "P4_exodermis_dotplot", w = 10, h = h4)
} else {
  cat("No significant MapMan bins for Exodermis\n")
}

# ============================================================
# STEP 5: Run enrichment — all cell types combined (NLP7a vs NLP7b)
# ============================================================
cat("\n=== Running all-combined enrichment ===\n")

nlp7a_all <- bind_rows(nlp7a_act, nlp7a_rep) %>% pull(gene) %>% clean_id() %>% unique()
nlp7b_all <- bind_rows(nlp7b_act, nlp7b_rep) %>% pull(gene) %>% clean_id() %>% unique()

cat("NLP7a total unique:", length(nlp7a_all),
    "| NLP7b total unique:", length(nlp7b_all), "\n")

res_a <- run_mapman(nlp7a_all, "NLP7a")
res_b <- run_mapman(nlp7b_all, "NLP7b")
if (!is.null(res_a)) res_a$experiment <- "NLP7a"
if (!is.null(res_b)) res_b$experiment <- "NLP7b"

combined_all <- bind_rows(res_a, res_b) %>% filter(pvalue < 0.05)
cat(sprintf("Significant bins (combined): %d\n", nrow(combined_all)))

write.csv(combined_all,
          file.path(OUT, "results", "mapman_all_combined_significant.csv"),
          row.names = FALSE)

# ============================================================
# PLOT 5 — Heatmap: all-combined, NLP7a vs NLP7b
#           X = experiment, Y = broad category
# ============================================================
cat("\n=== Plot 5: Heatmap — all cell types combined ===\n")

p5_df <- combined_all %>%
  group_by(broad_category, experiment) %>%
  summarise(log10pval = max(-log10(pvalue)),
            n_query_in_bin = sum(n_query_in_bin),
            .groups = "drop") %>%
  complete(broad_category, experiment,
           fill = list(log10pval = NA_real_)) %>%
  mutate(experiment = factor(experiment, levels = c("NLP7a", "NLP7b")))

comb_cat_order <- p5_df %>%
  group_by(broad_category) %>%
  summarise(m = mean(log10pval, na.rm = TRUE), .groups = "drop") %>%
  arrange(m) %>% pull(broad_category)

p5_df <- p5_df %>%
  mutate(broad_category = factor(broad_category, levels = comb_cat_order))

p5 <- ggplot(p5_df, aes(x = experiment, y = broad_category, fill = log10pval)) +
  geom_tile(color = "white", linewidth = 0.5) +
  scale_fill_gradient(low = "#c6dbef", high = "#08306b",
                      name = expression(-log[10](p)),
                      na.value = "grey93",
                      guide = guide_colorbar(barwidth = 0.8, barheight = 8)) +
  labs(title    = "MapMan Enrichment — All Cell Types Combined",
       subtitle = "NLP7a vs NLP7b | Activated + Repressed targets",
       x = NULL, y = NULL) +
  theme_mapman() +
  theme(axis.text.x = element_text(size = 12, face = "bold", color = "grey20"),
        axis.text.y = element_text(size = 10, color = "grey20"))

h5 <- max(6, n_distinct(p5_df$broad_category) * 0.45 + 3)
save_plot(p5, "P5_heatmap_all_combined", w = 7, h = h5)

# ============================================================
# PLOT 6 — Dotplot: all-combined, NLP7a vs NLP7b
#           X = experiment, Y = broad category, size + color
# ============================================================
cat("\n=== Plot 6: Dotplot — all cell types combined ===\n")

p6_df <- combined_all %>%
  group_by(broad_category, experiment) %>%
  summarise(log10pval = max(-log10(pvalue)),
            n_query_in_bin = sum(n_query_in_bin),
            .groups = "drop") %>%
  mutate(
    experiment     = factor(experiment, levels = c("NLP7a", "NLP7b")),
    broad_category = factor(broad_category, levels = comb_cat_order)
  )

p6 <- ggplot(p6_df,
             aes(x = experiment, y = broad_category,
                 size = n_query_in_bin, color = log10pval)) +
  geom_point(alpha = 0.85) +
  scale_color_gradient(low = "#6baed6", high = "#08306b",
                       name = expression(-log[10](p)),
                       guide = guide_colorbar(barwidth = 0.8, barheight = 8)) +
  scale_size_continuous(name = "# Genes", range = c(3, 14),
                        breaks = c(5, 10, 20, 50)) +
  labs(title    = "MapMan Enrichment — All Cell Types Combined",
       subtitle = "NLP7a vs NLP7b | Activated + Repressed targets",
       x = NULL, y = NULL) +
  theme_mapman() +
  theme(axis.text.x = element_text(size = 12, face = "bold", color = "grey20"),
        axis.text.y = element_text(size = 10, color = "grey20"),
        panel.grid.major.y = element_line(color = "grey92", linewidth = 0.3))

h6 <- max(5, n_distinct(p6_df$broad_category) * 0.45 + 3)
save_plot(p6, "P6_dotplot_all_combined", w = 7, h = h6)

# ============================================================
# STEP 6: Save Excel summary
# ============================================================
cat("\n=== Saving Excel summary ===\n")

header_style <- createStyle(fontSize = 10, fontColour = "#FFFFFF",
                            fgFill = "#2c5282", halign = "center",
                            textDecoration = "bold")

wb <- createWorkbook()

write_sheet <- function(wb, name, data) {
  addWorksheet(wb, name)
  writeData(wb, name, data)
  addStyle(wb, name, header_style,
           rows = 1, cols = seq_len(ncol(data)), gridExpand = TRUE)
  setColWidths(wb, name, cols = seq_len(ncol(data)), widths = 18)
}

write_sheet(wb, "All_significant", mapman_sig)
write_sheet(wb, "All_combined_NLP7ab",
            combined_all %>% arrange(experiment, pvalue))

for (ct in CT_ORDER) {
  ct_data <- mapman_sig %>% filter(celltype == ct)
  if (nrow(ct_data) == 0) next
  write_sheet(wb, substr(gsub("_", " ", ct), 1, 31), ct_data)
}

saveWorkbook(wb,
             file.path(OUT, "results", "MapMan_enrichment_results.xlsx"),
             overwrite = TRUE)
cat("Saved: MapMan_enrichment_results.xlsx\n")

# ============================================================
# PLOT 7 — Heatmap: NLP7a + NLP7b combined, all cell types
#           Same style as Zhengao — no facet, no direction split
#           X = cell type, Y = broad category, fill = max -log10p
# ============================================================
cat("\n=== Plot 7: Heatmap — NLP7a + NLP7b combined, all cell types ===\n")

p7_df <- mapman_sig %>%
  group_by(broad_category, celltype) %>%
  summarise(
    log10pval      = max(-log10(pvalue)),
    n_query_in_bin = sum(n_query_in_bin),
    .groups        = "drop"
  ) %>%
  complete(broad_category, celltype = CT_ORDER,
           fill = list(log10pval = NA_real_, n_query_in_bin = 0)) %>%
  mutate(
    celltype       = factor(celltype, levels = CT_ORDER),
    broad_category = factor(broad_category, levels = global_cat_order)
  )

p7 <- ggplot(p7_df, aes(x = celltype, y = broad_category, fill = log10pval)) +
  geom_tile(color = "white", linewidth = 0.4) +
  scale_fill_gradient(low = "#c6dbef", high = "#08306b",
                      name = expression(-log[10](p)),
                      na.value = "grey93",
                      guide = guide_colorbar(barwidth = 0.8, barheight = 8)) +
  scale_x_discrete(labels = CT_LABELS) +
  labs(title    = "MapMan Broad Category Enrichment — NLP7 Direct Targets",
       subtitle = "NLP7a + NLP7b combined | Activated + Repressed | all cell types",
       x = NULL, y = NULL) +
  theme_mapman() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1,
                                   size = 9, face = "bold", color = "grey20"),
        axis.text.y = element_text(size = 9, color = "grey20"))

h7 <- max(7, n_distinct(p7_df$broad_category) * 0.45 + 3)
save_plot(p7, "P7_heatmap_NLP7ab_combined_all_celltypes", w = 14, h = h7)

# ============================================================
# DONE
# ============================================================
cat("\n=== DONE ===\n")
cat("Output directory:", OUT, "\n\n")
cat("Plots (all use broad categories on y-axis):\n")
cat("  P1_heatmap_activated_all_celltypes   — heatmap, activated, NLP7a|NLP7b\n")
cat("  P2_heatmap_repressed_all_celltypes   — heatmap, repressed, NLP7a|NLP7b\n")
cat("  P3_dotplot_act_rep_all_celltypes     — dotplot, act+rep, all cell types\n")
cat("  P4_exodermis_dotplot                 — Exodermis only, broad categories\n")
cat("  P5_heatmap_all_combined              — heatmap, all cell types pooled\n")
cat("  P6_dotplot_all_combined              — dotplot, all cell types pooled\n")
cat("\nResults:\n")
cat("  mapman_significant_bins.csv\n")
cat("  mapman_all_combined_significant.csv\n")
cat("  MapMan_enrichment_results.xlsx\n")
