# GSEA ranked by PSEUDOBULK log2 fold change (counts summed over all cells of a cell type in each library). Not run by the author (no R available).
# Pseudobulk = 1 library vs 1 library, so there is NO per-gene p-value and no variance estimate. Significance comes only from
# (a) fgsea (random gene sets) and (b) a matched random-set control (random genes with the same total count level). Exploratory, no replicates.
suppressPackageStartupMessages({library(Seurat); library(Matrix); library(dplyr); library(tidyr); library(readxl); library(fgsea); library(ggplot2); library(readr)})
select <- dplyr::select; filter <- dplyr::filter; count <- dplyr::count; mutate <- dplyr::mutate
GENESETS <- path.expand("~/Work/gsea_final/GSEA_gene_sets_pruned_v3.xlsx")
RDS <- list(NLP7a = "/quobyte/sbradygrp/people/Deeksha/SC_NLP7a/NLP7a_analyzed.rds", NLP7b = "/quobyte/sbradygrp/people/Deeksha/SC_NLP7b/NLP7b_analyzed.rds")
SAMPLES <- list(NLP7a = list(CD = "CD_X", CHX = "CHX_X", DEX = "DEX_X", DM = "DM_X"), NLP7b = list(CD = "CD_4", CHX = "CHX_2", DEX = "DEX_3", DM = "DM_1"))
GSEA_CT <- "Exodermis"; MIN_COUNTS <- 1    # keep genes with >= MIN_COUNTS total counts in the two pseudobulks together (removes noisy low-count fold changes)
PRIOR <- 2; N_RAND <- 10000; MIN_SIZE <- 1; MIN_CELLS <- 2; COMPS <- c("direct")
OUT <- path.expand("~/Work/Pseudobulk_GSEA"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

annotate_broad <- function(seu) { cl <- as.integer(as.character(seu$seurat_clusters))
seu$celltype_broad <- dplyr::case_when(cl %in% c(10,6,8) ~ "Cortex", cl %in% c(3,0) ~ "Atrichoblast", cl %in% c(15) ~ "Trichoblast", cl %in% c(11,18,7,16) ~ "Exodermis",
                                       cl %in% c(23) ~ "Endodermis", cl %in% c(1,21) ~ "Phloem_Procambium", cl %in% c(20) ~ "Xylem", cl %in% c(19) ~ "Pericycle",
                                       cl %in% c(13,14,12,9,22,4,5,2) ~ "Meristematic_Zone", cl %in% c(17) ~ "RC_Columella_QC", TRUE ~ NA_character_); seu }
sets <- setdiff(excel_sheets(GENESETS), c("Summary", "Peroxidase_removed"))
pathways <- setNames(lapply(sets, function(s) { ids <- trimws(as.character(read_excel(GENESETS, sheet = s)[[1]])); unique(sub("\\.[0-9]+$", "", ids[!is.na(ids) & nzchar(ids)])) }), sets)

pb_lfc <- function(cnt, ids, c1, c2) {   # pseudobulk log2FC with a prior count (shrinks low-count genes)
  a <- ids == c1; b <- ids == c2; if (sum(a) < MIN_CELLS || sum(b) < MIN_CELLS) return(NULL)
  x1 <- Matrix::rowSums(cnt[, a, drop = FALSE]); x2 <- Matrix::rowSums(cnt[, b, drop = FALSE]); L1 <- sum(x1); L2 <- sum(x2); L <- mean(c(L1, L2))
  tibble(gene_base = sub("\\.[0-9]+$", "", rownames(cnt)), c1 = as.numeric(x1), c2 = as.numeric(x2),
         log2FC = log2((x1 + PRIOR * L1 / L) / L1) - log2((x2 + PRIOR * L2 / L) / L2)) %>% filter(c1 + c2 >= MIN_COUNTS)
}
set.seed(42); out <- list()
for (tf in names(RDS)) {
  seu <- annotate_broad(readRDS(RDS[[tf]])); if (inherits(seu[["RNA"]], "Assay5")) seu <- JoinLayers(seu, assay = "RNA")
  s <- seu[, which(seu$celltype_broad == GSEA_CT)]
  cnt <- tryCatch(GetAssayData(s, assay = "RNA", layer = "counts"), error = function(e) GetAssayData(s, assay = "RNA", slot = "counts")); ids <- as.character(s$orig.ident); S <- SAMPLES[[tf]]
  for (cmp in c("direct", "dexdm")) {
    g <- if (cmp == "direct") pb_lfc(cnt, ids, S$CD, S$CHX) else pb_lfc(cnt, ids, S$DEX, S$DM); if (is.null(g)) next
    g <- g %>% distinct(gene_base, .keep_all = TRUE); g$bin <- dplyr::ntile(rank(g$c1 + g$c2, ties.method = "first"), 10)   # 10 equal-size count bins (works with many tied low counts)
    write_csv(g, file.path(OUT, sprintf("pseudobulk_log2FC_%s_%s_%s.csv", tf, GSEA_CT, cmp)))
    fg <- fgseaMultilevel(pathways, sort(setNames(g$log2FC + runif(nrow(g), 0, 1e-9), g$gene_base), decreasing = TRUE), minSize = MIN_SIZE, maxSize = 500)
    pool <- split(seq_len(nrow(g)), g$bin)
    rs <- bind_rows(lapply(names(pathways), function(p) { ids2 <- intersect(pathways[[p]], g$gene_base); if (!length(ids2)) return(NULL)
    obs <- mean(g$log2FC[match(ids2, g$gene_base)]); bins <- g$bin[match(ids2, g$gene_base)]
    rnd <- replicate(N_RAND, mean(g$log2FC[vapply(bins, function(b) sample(pool[[as.character(b)]], 1), integer(1))]))
    tibble(pathway = p, mean_log2FC = obs, p_random = (1 + sum(abs(rnd - mean(rnd)) >= abs(obs - mean(rnd)))) / (N_RAND + 1)) })) %>% mutate(padj_random = p.adjust(p_random, "BH"))
    out[[length(out) + 1]] <- as_tibble(fg) %>% transmute(TF = tf, comparison = cmp, pathway, n_genes = size, NES, pval, padj_fgsea = padj,
                                                          leadingEdge = vapply(leadingEdge, paste, character(1), collapse = ";")) %>% left_join(rs, by = "pathway")
  }
}
R <- bind_rows(out); write_csv(R, file.path(OUT, "GSEA_pseudobulk_log2FC.csv"))
mk <- function(p) dplyr::case_when(is.na(p) ~ "", p < 0.1 ~ "*", TRUE ~ "")   # only BH padj < 0.1 is marked
lab <- c(Nitrogen_responsive = "Nitrate transport/assimilation", CASP_combined = "CASP Casparian strip", Laccase = "Laccase", Suberin_biosynthesis = "Suberin biosynthesis",
         Lignin_biosynthesis = "Lignin biosynthesis", Phenylpropanoid_full = "Phenylpropanoid (PAL)", MYB_TF = "MYB TF", Peroxidase = "Other peroxidases (non-class III)",
         ClassIII_Peroxidase = "Class III peroxidase", Dirigent = "Dirigent proteins")
b <- R %>% filter(comparison %in% COMPS) %>% tidyr::complete(TF, comparison = COMPS, pathway = names(lab)) %>%
  mutate(pathway = factor(lab[pathway], levels = rev(lab)), TFlab = paste0("Sl", TF, " | ", GSEA_CT), dir = ifelse(NES < 0, "lower", "higher"),
         mark = mk(padj_fgsea))
pb <- ggplot(b, aes(NES, pathway, fill = dir)) + geom_col(width = 0.8, na.rm = TRUE) + geom_vline(xintercept = 0, colour = "grey30") +
  geom_text(aes(label = mark, x = NES + sign(NES) * 0.2), size = 4.5, na.rm = TRUE) + facet_grid(comparison ~ TFlab) +
  scale_fill_manual(values = c(lower = "#4A6FB5", higher = "#F28E2B"), guide = "none") + scale_x_continuous(limits = c(-3, 3)) +
  labs(x = "NES (pseudobulk log2FC ranking)", y = NULL,
       caption = sprintf("Preranked fgsea (fgseaMultilevel) on pseudobulk log2FC (counts summed per library, prior count %d, genes with >= %d counts). * = BH padj < 0.1 (BH across the %d gene sets per TF and comparison).\nExploratory: one library per condition, no biological replicates.",
                         PRIOR, MIN_COUNTS, length(unique(R$pathway)))) +
  theme_classic(base_size = 12) + theme(strip.background = element_blank(), strip.text = element_text(face = "bold"), axis.text.y = element_text(colour = "black"))
ggsave(file.path(OUT, "GSEA_pseudobulk_log2FC_bars_BH0.1.png"), pb, width = 10, height = 5, dpi = 300, bg = "white"); ggsave(file.path(OUT, "GSEA_pseudobulk_log2FC_bars_BH0.1.pdf"), pb, width = 10, height = 5)
cat("Done:", OUT, "\n")