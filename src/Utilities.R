# gene_lists.R 
# Central repository of gene lists used across Arabidopsis, Tomato, and Comparison analyses.
# Source this file after setting ref_dir, e.g.:
#   ref_dir <- "../../references/"
#   source("../gene_lists.R")

# theme ----
# use classic theme and set transparent background 
theme_set(
    theme_classic() +
        theme(
            panel.background = element_rect(fill = "transparent", colour = NA),
            plot.background = element_rect(fill = "transparent", colour = NA),
            legend.background = element_rect(fill = "transparent", colour = NA),
            legend.box.background = element_rect(fill = "transparent", colour = NA),
            axis.text = element_text(size = 10),
            axis.title = element_text(size = 10),
            title = element_text(size = 12)
        )
)

# Set parameters ----
alpha <- 0.05
padj_cutoff <- 0.05
log2fc_cutoff <- 1
venn_cols <- c("#ea7d90", "#bae3f4", "#fabf01", "#82c785")
nitrate_colors <- c("1mM" = "#00BFC4", "10mM" = "#F8766D")
results_dir <- "../../results/"
ref_dir <- "../../references/"

samples_order_at <- c("anac032_1mM_1", "anac032_1mM_2", "anac032_10mM_1", "anac032_10mM_2", "Col0_1mM_1", "Col0_1mM_2", "Col0_10mM_1", "Col0_10mM_2", "nlp7_1mM_2", "nlp7_10mM_1", "nlp7_10mM_2")
celltype_levels_v1.1 <- c("Meristematic", "Root Cap", "Atrichoblast", "Trichoblast", "Cortex", "Endodermis", "Pericycle", "Procambium", "Phloem", "Xylem")
celltype_levels_v1.3 <- c("Meristematic", "Root Cap", "Atrichoblast", "Trichoblast", "Cortex_Res","Cortex_NonRes", "Endodermis_Res", "Endodermis_NonRes","Pericycle_Res","Pericycle_NonRes", "Procambium", "Phloem", "Xylem")

samples_order_sl <- c("Tomato_1mM_1", "Tomato_1mM_2", "Tomato_10mM_1", "Tomato_10mM_2")
celltype_levels_sl <- c(
  "Meristematic", "Root Cap", "Atrichoblast", "Trichoblast", "Exodermis",
  "Cortex", "Endodermis", "Pericycle", "Phloem&Procamb", "Xylem"
)
celltype_levels_sl_v1.1 <- c("Meristematic", "Root Cap", "Atrichoblast_Res", "Atrichoblast_NonRes", "Trichoblast",  "Exodermis","Cortex", "Endodermis_Res","Endodermis_NonRes", "Pericycle", "Phloem&Procamb", "Xylem")


allgenes_wt <- readLines(paste0(results_dir, "Allgenes_in_At_wt_sc.txt")) # genes present in the At wt sc data (rownames(wt)), can be used for enrichmenet analysis without importing whole Seurat dataset
allgenes_arab <- readLines(paste0(results_dir, "Allgenes_in_int_arab_sc.txt")) 

# DE results ----
de_geno_list <- readRDS(paste0(results_dir, "DE_arab_v1.2_tom_v1.0.rds")) # DEGs in both tomato and arab, rds format
de_tom <- readxl::read_xlsx(paste0(results_dir, "DE_tom_v1.0.xlsx")) # DEGs in each cell type, tomato
de_arab <- readxl::read_xlsx(paste0(results_dir, "DE_arab_v1.2.xlsx"), sheet = "Col0") # DEGs in each cell type, Arabidopsis
# de_nlp7 <- readxl::read_xlsx(paste0(results_dir, "DE_arab_v1.2.xlsx"), sheet = "nlp7") 
# de_anac032 <- readxl::read_xlsx(paste0(results_dir, "DE_arab_v1.2.xlsx"), sheet = "anac032") 

at_n_res <- readxl::read_xlsx(paste0(results_dir, "sc-bulk_de_arab_filtered.xlsx"), sheet = "Col0_Bulk")
at_n_res_sig_up <- at_n_res %>%
  filter(padj < 0.05, log2FoldChange > log2fc_cutoff) %>% 
  pull(GeneID) %>% 
  unique()
at_n_res_sig_down <- at_n_res %>%
  filter(padj < 0.05, log2FoldChange < -log2fc_cutoff) %>% 
  pull(GeneID) %>%
  unique()
  
sl_n_res <- readxl::read_xlsx(paste0(results_dir, "sc-bulk_de_tom_filtered.xlsx"), sheet = "Tomato_Bulk")
sl_n_res_sig_up <- sl_n_res %>%
  filter(padj < 0.05, log2FoldChange > log2fc_cutoff) %>% 
  pull(GeneID) %>% 
  unique()
sl_n_res_sig_down <- sl_n_res %>%
  filter(padj < 0.05, log2FoldChange < -log2fc_cutoff) %>% 
  pull(GeneID) %>%
  unique()

# DE+Specificity results ----
df_spec_res <- read_csv(paste0(results_dir, "wt_spec_res.csv"))

# Proteomics results ----
proteomics <- read_csv(paste0(results_dir, "proteomics_long_format.csv"))

# Mapman ontologies ----
mapman_at <- readxl::read_excel(paste0(ref_dir, "Mapman_mappings.xlsx"), sheet = "Arabidopsis") %>% 
  mutate(GeneID = str_remove(GeneID, "\\..*$"),
         depth = str_count(BINCODE, "\\.") + 1) %>% 
  filter(!NAME %in% c("not assigned", "not assigned.annotated","not assigned.not annotated"))
mapman_at_exp <- readxl::read_excel(paste0(ref_dir, "Mapman_mappings.xlsx"), sheet = "Arabidopsis_expanded") # all BIN levels expanded
mapman_at_d1 <- mapman_at_exp %>%
  filter(depth == 1)
mapman_at_d2 <- mapman_at_exp %>%
  filter(depth == 2)
mapman_at_d3 <- mapman_at_exp %>%
  filter(depth == 3)
mapman_at_d4 <- mapman_at_exp %>%
  filter(depth == 4)

mapman_sl <- readxl::read_excel(paste0(ref_dir, "Mapman_mappings.xlsx"), sheet = "Tomato") %>% 
  mutate(GeneID = str_remove(GeneID, "\\..*$"),
         depth = str_count(BINCODE, "\\.") + 1) %>% 
  filter(!NAME %in% c("not assigned", "not assigned.annotated","not assigned.not annotated"))
mapman_sl_exp <- readxl::read_excel(paste0(ref_dir, "Mapman_mappings.xlsx"), sheet = "Tomato_expanded") # all BIN levels expanded
mapman_sl_d1 <- mapman_sl_exp %>%
  filter(depth == 1)
mapman_sl_d2 <- mapman_sl_exp %>%
  filter(depth == 2)
mapman_sl_d3 <- mapman_sl_exp %>%
  filter(depth == 3)
mapman_sl_d4 <- mapman_sl_exp %>%
  filter(depth == 4)

# Gene lists ----
## Protoplasting induced genes ----
protoplast <- readxl::read_excel(paste0(ref_dir, "Markers_Curated.xlsx"), sheet = "Protoplast_denyer2019S1") %>% 
  dplyr::filter(q_value < 0.05 & abs(Log2FC) > 2)

## nxt ----
nxt_root <- readxl::read_excel(paste0(ref_dir, "GOI.xlsx"), sheet = "varala2018") %>%
    dplyr::filter(Tissue == "Root") %>%
    dplyr::pull(GeneID)

protoplast_no_n <- protoplast$GeneID[!protoplast$GeneID %in% nxt_root]

nxt_no_p <- nxt_root[!nxt_root %in% protoplast]

## NLP7 targets ----
### NLP7 direct targets (Alvarez2020) ----
alvarez20_dir_annotated <- readxl::read_excel(paste0(ref_dir, "nlp7_dir_targets_annotation.xlsx")) 

alvarez20_dir <- readxl::read_excel(paste0(ref_dir, "GOI.xlsx"), sheet = "Alvarez2020_S5") %>%
  dplyr::pull(GeneID)
alvarez20_dir_n <- c(alvarez20_dir, "AT4G24020")
alvarez20_dir_up <- readxl::read_excel(paste0(ref_dir, "GOI.xlsx"), sheet = "Alvarez2020_S5") %>%
  filter(log2FoldChange > 0) %>% 
  dplyr::pull(GeneID)
alvarez20_dir_down <- readxl::read_excel(paste0(ref_dir, "GOI.xlsx"), sheet = "Alvarez2020_S5") %>%
  filter(log2FoldChange < 0) %>% 
  dplyr::pull(GeneID)
alvarez20_dir_c1_up <- readxl::read_excel(paste0(ref_dir, "GOI.xlsx"), sheet = "Alvarez2020_S5") %>%
  filter(Class == "Class 1",
         log2FoldChange > 0) %>% 
  dplyr::pull(GeneID)
alvarez20_dir_c1_down <- readxl::read_excel(paste0(ref_dir, "GOI.xlsx"), sheet = "Alvarez2020_S5") %>%
  filter(Class == "Class 1",
         log2FoldChange < 0) %>% 
  dplyr::pull(GeneID)
alvarez20_dir_c2_up <- readxl::read_excel(paste0(ref_dir, "GOI.xlsx"), sheet = "Alvarez2020_S5") %>%
  filter(Class == "Class 2",
         log2FoldChange > 0) %>% 
  dplyr::pull(GeneID)
alvarez20_dir_c2_down <- readxl::read_excel(paste0(ref_dir, "GOI.xlsx"), sheet = "Alvarez2020_S5") %>%
  filter(Class == "Class 2",
         log2FoldChange < 0) %>% 
  dplyr::pull(GeneID)
alvarez20_dir_c3_up <- readxl::read_excel(paste0(ref_dir, "GOI.xlsx"), sheet = "Alvarez2020_S5") %>%
  filter(Class == "Class 3",
         log2FoldChange > 0) %>% 
  dplyr::pull(GeneID)
alvarez20_dir_c3_down <- readxl::read_excel(paste0(ref_dir, "GOI.xlsx"), sheet = "Alvarez2020_S5") %>%
  filter(Class == "Class 3",
         log2FoldChange < 0) %>% 
  dplyr::pull(GeneID)

### NLP7 indirect targets (Alvarez2020) ----
alvarez20_indir <- readxl::read_excel(paste0(ref_dir, "GOI.xlsx"), sheet = "Alvarez2020_S18") %>%
  dplyr::pull(GeneID)

alvarez20_indir_up <- readxl::read_excel(paste0(ref_dir, "GOI.xlsx"), sheet = "Alvarez2020_S18") %>%
  filter(log2FoldChange > 0) %>% 
  dplyr::pull(GeneID)

alvarez20_indir_down <- readxl::read_excel(paste0(ref_dir, "GOI.xlsx"), sheet = "Alvarez2020_S18") %>%
  filter(log2FoldChange < 0) %>% 
  dplyr::pull(GeneID)

### NLP7 direct binding via ChIP-seq (marchive13) ----
marchive13 <- readxl::read_excel(paste0(ref_dir, "GOI.xlsx"), sheet = "Marchive2013_S1") %>%
  dplyr::filter(str_detect(GeneID, "^AT")) %>%
  dplyr::pull(GeneID) %>% 
  unique()

#NLP7 targets via mesophyll protoplast transformation (liu22)
liu22 <- readxl::read_excel(paste0(ref_dir, "GOI.xlsx"), sheet = "Liu2022_S1") %>%
  dplyr::filter(NLP7 >= 1) %>%
  dplyr::pull(GeneID)

## TGA1 ----
tga1_targets <- readxl::read_excel(paste0(ref_dir, "GOI.xlsx"), sheet = "brooks2019") %>%
  dplyr::filter(TF_Name == "TGA1") %>% 
  dplyr::pull(Direct_Targets) %>%
  unique()

tga1_targets_up <- readxl::read_excel(paste0(ref_dir, "GOI.xlsx"), sheet = "brooks2019") %>%
  dplyr::filter(TF_Name == "TGA1") %>% 
  filter(Direct_Targets_log2FC > 0) %>%
  dplyr::pull(Direct_Targets) %>%
  unique()

tga1_targets_down <- readxl::read_excel(paste0(ref_dir, "GOI.xlsx"), sheet = "brooks2019") %>%
  dplyr::filter(TF_Name == "TGA1") %>% 
  filter(Direct_Targets_log2FC < 0) %>%
  dplyr::pull(Direct_Targets) %>%
  unique()

## TGA4 ----
tga4_targets <- readxl::read_excel(paste0(ref_dir, "GOI.xlsx"), sheet = "brooks2019") %>%
  dplyr::filter(TF_Name == "TGA4") %>% 
  dplyr::pull(Direct_Targets) %>%
  unique()

tga4_targets_up <- readxl::read_excel(paste0(ref_dir, "GOI.xlsx"), sheet = "brooks2019") %>%
  dplyr::filter(TF_Name == "TGA4") %>% 
  filter(Direct_Targets_log2FC > 0) %>%
  dplyr::pull(Direct_Targets) %>%
  unique()

tga4_targets_down <- readxl::read_excel(paste0(ref_dir, "GOI.xlsx"), sheet = "brooks2019") %>%
  dplyr::filter(TF_Name == "TGA4") %>% 
  filter(Direct_Targets_log2FC < 0) %>%
  dplyr::pull(Direct_Targets) %>%
  unique()

## ABFs ----
abf2_targets <- readxl::read_excel(paste0(ref_dir, "GOI.xlsx"), sheet = "contreras-lopez2022_S6") %>%
  dplyr::filter(TF == "ABF2") %>% 
  dplyr::pull(GeneID) %>%
  unique()

abf3_targets <- readxl::read_excel(paste0(ref_dir, "GOI.xlsx"), sheet = "contreras-lopez2022_S6") %>%
  dplyr::filter(TF == "ABF3") %>% 
  dplyr::pull(GeneID) %>%
  unique()


## NLPs ----
nlps <- readxl::read_excel(paste0(ref_dir, "GOI.xlsx"), sheet = "NLPs") 

## pathways of interest ----
goi <- readxl::read_excel(paste0(ref_dir, "GOI.xlsx"), sheet = "goi") %>%
  dplyr::filter(Include == "Y") %>%
  dplyr::mutate(NLP7_DirTargets = case_when(
    GeneID %in% alvarez20_dir_n ~ "Y",
    TRUE ~ "N"
  ),
  NLP7_IndirTargets = case_when(
    GeneID %in% alvarez20_indir ~ "Y",
    TRUE ~ "N"
  ),
  TGA1_DirTargets = case_when(
    GeneID %in% tga1_targets ~ "Y",
    TRUE ~ "N"
  ),
  TGA4_DirTargets = case_when(
    GeneID %in% tga4_targets ~ "Y",
    TRUE ~ "N"
  )) %>% 
  dplyr::select(GeneID, GeneName, Role,NLP7_DirTargets,NLP7_IndirTargets,TGA1_DirTargets,TGA4_DirTargets) %>% 
  rownames_to_column(var = "Number") %>% 
  dplyr::mutate(Number = as.numeric(Number))

autophagy <- goi %>%
  dplyr::filter(Role == "Autophagy") %>%
    dplyr::pull(GeneID)
transporter <- goi %>%
  dplyr::filter(Role == "N_transporter") %>%
    dplyr::pull(GeneID)
lignin <-  readxl::read_excel(paste0(ref_dir, "GOI.xlsx"), sheet = "goi") %>%
  dplyr::filter(Role == "Lignin_Biosys") %>%
    dplyr::pull(GeneID)
lignin_df <-  readxl::read_excel(paste0(ref_dir, "GOI.xlsx"), sheet = "goi") %>%
  dplyr::filter(Role == "Lignin_Biosys") 
# lignin <- goi %>%
#   dplyr::filter(Role == "Lignin_Biosys") %>%
#     dplyr::pull(GeneID)
suberin <- goi %>%
  dplyr::filter(Role == "Suberin_Biosys") %>%
    dplyr::pull(GeneID)
lrd <- goi %>%
  dplyr::filter(Role == "LR_Dev") %>%
    dplyr::pull(GeneID)
goi <- filter(goi, Role != "Lignin_Biosys")

# N-related pathways
n_related_genes <- readxl::read_excel(paste0(ref_dir, "GOI.xlsx"), sheet = "N_related_genes")

n_transporter <- n_related_genes %>%
    dplyr::filter(Role  == "N_transporter") 

aa <- n_related_genes %>%
    dplyr::filter(Role  == "AminoAcid_Metabolism") 

n_assimilation <- n_related_genes %>%
    dplyr::filter(Role  == "Nitrate_Assimilation") 

## Curated Sl genes ----
goi_tomato <- readxl::read_excel(paste0(ref_dir, "GOI.xlsx"), sheet = "goi_tomato") %>%
  dplyr::filter(Include == "Y") 

suberin_sl_curated <- goi_tomato %>%
  dplyr::filter(Role %in% c("Suberin_Biosys","Suberin_Regulator")) %>%
  dplyr::pull(GeneID)
lignin_sl_curated <- readxl::read_excel(paste0(ref_dir, "GOI.xlsx"), sheet = "goi_tomato") %>%
  dplyr::filter(Role %in% c("Lignin_Biosys")) %>%
  dplyr::pull(GeneID)

## SlNLP7A/B targets ----

nlp7a_down <- read_csv(paste0(ref_dir, "NLP7a_downregulated_genes_CHX>DM_CHX>CD.txt")) %>% pull(gene)
nlp7a_up <- read_csv(paste0(ref_dir, "NLP7a_upregulated_genes_CD>CHX_DEX>DM.txt")) %>% pull(gene)
nlp7b_down <- read_csv(paste0(ref_dir, "NLP7b_downregulated_genes_CHX>DM_CHX>CD.txt")) %>% pull(gene)
nlp7b_up <- read_csv(paste0(ref_dir, "NLP7b_upregulated_genes_CD>CHX_DEX>DM.txt")) %>% pull(gene)


# Homologues ----
orthology_EnsemblPlant <- readxl::read_excel(paste0(ref_dir,"GOI.xlsx"), sheet = "orthology_EnsemblPlant",col_types = "text") %>% 
  mutate(Sl_GeneID = gsub("\\.\\d+$", "", Sl_GeneID),
         has_pair = !is.na(At_GeneID) & !is.na(Sl_GeneID))
orthology_kk <- readxl::read_excel(paste0(ref_dir,"GOI.xlsx"), sheet = "orthology_kk",col_types = "text") %>% 
  rename(Sl_GeneID = Sl_ITAG2.4, At_GeneID = Ath_TAIR10.26) %>% 
  mutate(At_GeneID = gsub("\\.\\d+$", "", At_GeneID),
         across(everything(), ~ na_if(.x, "-")),
         has_pair = !is.na(At_GeneID) & !is.na(Sl_GeneID),
         n_At_per_Sl = ave(At_GeneID, Sl_GeneID, FUN = function(x) sum(!is.na(x))),
         n_Sl_per_At = ave(Sl_GeneID, At_GeneID, FUN = function(x) sum(!is.na(x))),
         one2one = has_pair & n_At_per_Sl == 1 & n_Sl_per_At == 1) 

# Sl Expressologs ----
# ── nxt ───────────────────────────────────────────────────────────────────────
nxt_root_sl            <- get_sl_homologs(nxt_root,database   = "kk")

# ── Alvarez 2020 direct targets ───────────────────────────────────────────────
alvarez20_dir_sl       <- get_sl_homologs(alvarez20_dir,database   = "kk")
alvarez20_dir_up_sl    <- get_sl_homologs(alvarez20_dir_up,database   = "kk")
alvarez20_dir_down_sl  <- get_sl_homologs(alvarez20_dir_down,database   = "kk")
alvarez20_dir_n_sl     <- get_sl_homologs(alvarez20_dir_n,database   = "kk")
alvarez20_dir_c1_up_sl <- get_sl_homologs(alvarez20_dir_c1_up,database   = "kk")
alvarez20_dir_c1_down_sl <- get_sl_homologs(alvarez20_dir_c1_down,database   = "kk")
alvarez20_dir_c2_up_sl <- get_sl_homologs(alvarez20_dir_c2_up,database   = "kk")
alvarez20_dir_c2_down_sl <- get_sl_homologs(alvarez20_dir_c2_down,database   = "kk")
alvarez20_dir_c3_up_sl <- get_sl_homologs(alvarez20_dir_c3_up,database   = "kk")
alvarez20_dir_c3_down_sl <- get_sl_homologs(alvarez20_dir_c3_down,database   = "kk")

# ── Alvarez 2020 indirect targets ─────────────────────────────────────────────
alvarez20_indir_sl     <- get_sl_homologs(alvarez20_indir,database   = "kk")
alvarez20_indir_up_sl  <- get_sl_homologs(alvarez20_indir_up,database   = "kk")
alvarez20_indir_down_sl <- get_sl_homologs(alvarez20_indir_down,database   = "kk")

# ── Marchive 2013 ─────────────────────────────────────────────────────────────
marchive13_sl          <- get_sl_homologs(marchive13,database   = "kk")

# ── TGA1 targets ──────────────────────────────────────────────────────────────
tga1_targets_sl        <- get_sl_homologs(tga1_targets,database   = "kk")
tga1_targets_up_sl     <- get_sl_homologs(tga1_targets_up,database   = "kk")
tga1_targets_down_sl   <- get_sl_homologs(tga1_targets_down,database   = "kk")

# ── TGA4 targets ──────────────────────────────────────────────────────────────
tga4_targets_sl        <- get_sl_homologs(tga4_targets,database   = "kk")
tga4_targets_up_sl     <- get_sl_homologs(tga4_targets_up,database   = "kk")
tga4_targets_down_sl   <- get_sl_homologs(tga4_targets_down,database   = "kk")

# ── pathways of interest ──────────────────────────────────────────────────────
autophagy_sl <- get_sl_homologs(autophagy,database   = "kk")
transporter_sl <- get_sl_homologs(transporter,database   = "kk")
lignin_sl <- get_sl_homologs(lignin,database   = "kk")
suberin_sl <- get_sl_homologs(suberin,database   = "kk")
lrd_sl <- get_sl_homologs(lrd,database   = "kk")
aa_sl <- get_sl_homologs(aa,database   = "kk") 
n_assimilation_sl <- get_sl_homologs(n_assimilation,database   = "kk")


