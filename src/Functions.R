plot_umap <- function(srat, dim, res, save = FALSE) {
  temp <- srat
  temp <- FindNeighbors(temp, dims = 1:dim)
  temp <- FindClusters(temp, resolution = res)
  temp <- RunUMAP(temp, dims = 1:dim)
  
  plot <- DimPlot(temp, reduction = "umap", label = TRUE) +
    ggtitle(paste0("Dim: ", dim, '; Res: ', res ))
  
  print(plot)
  
  if (save == TRUE) {
    return(temp)
  }
  
  rm(temp)
}

plot_goi <- function(srat, gene, name = '', id = '',split = FALSE, DE_database =FALSE){
  #use split="nitrate" to compare expression between 1 and 10mM on VlnPlot.
  plot1 <- VlnPlot(srat,features = gene,split.by = split) + labs(title = '') + theme(axis.title.x = element_blank())
  plot2 <- FeaturePlot(srat,gene,cols = c("lightgrey", "red")) + labs(title = '') #+ theme(legend.position = "none")
  plot3 <- DotPlot(srat,features = gene, dot.scale = 3) + 
    labs(title = '') + 
    scale_color_distiller(palette = "RdYlBu") + 
    theme(axis.title.x = element_blank(), axis.title.y = element_blank(), axis.text.x = element_blank())
  
  layout <- "
  AAAA
  BBBC
  BBBC
  BBBC"
  plot <- plot1 + plot2 + plot3 +
    plot_annotation(title = paste0(gene, ' (',name, ') ', id)) +
    plot_layout(design = layout)
  plot
  
  if (is.null(dim(DE_database)) == FALSE){
    sig_res <- DE_database %>% 
      rename(Gene = gene) %>% 
      filter(Gene == gene)
    
    if(dim(sig_res)[1] == 0){
      message("Not significantly DE in any cell type/group")
    } else{
      print(sig_res)
    }
  }
  return(plot)
}

#----- to produce stacked VlnPlot, modified from https://divingintogeneticsandgenomics.com/post/stacked-violin-plot-for-visualizing-single-cell-data-in-seurat/
# [2025.3.26] adding alpha to change transparency of dots

modify_vlnplot<- function(obj, 
                          feature, 
                          pt.size = 0.2, 
                          plot.margin = unit(c(-0.75, 0, -0.75, 0), "cm"), 
                          label,
                          alpha = 0.5,
                          ...) {
  p <- VlnPlot(obj, features = feature, pt.size = pt.size, ... )  + 
    xlab("") + ylab(label) + ggtitle("") + 
    theme(#legend.position = "none", 
          axis.text.x = element_blank(), 
          axis.ticks.x = element_blank(), 
          axis.title.y = element_text(size = rel(1), angle = 0), 
          axis.text.y = element_text(size = rel(1)), 
          plot.margin = plot.margin ) 
  if (pt.size != 0) p$layers[[2]]$aes_params$alpha <- alpha #Change transparency of dots
  
  return(p)
}

## extract the max value of the y axis
extract_max<- function(p){
  ymax<- max(ggplot_build(p)$layout$panel_scales_y[[1]]$range$range)
  return(ceiling(ymax))
}


## main function
StackedVlnPlot <- function(obj, features, label_list = c(),
                          pt.size = 0.2, 
                          plot.margin = unit(c(-0.75, 0, -0.75, 0), "cm"),
                          rotate=FALSE,
                          ...) {
  #use rotate = TRUE to rotate the x axis text if too long.
  if (length(label_list) == 0) {
    names(features) <- features
  } else {
    names(features) <- label_list
  }
  
  plot_list <- list() #for some reason the 'map' method (commented out below) did not work when defining own labels.
  for (i in 1:length(features)) {
    plot_list[[i]] <- modify_vlnplot(obj = obj,feature = features[i], label = names(features[i]), plot.margin = plot.margin, pt.size = pt.size, ...)
  }
  
  #plot_list <- purrr::map(features, function(x) modify_vlnplot(obj = obj,feature = x, label = names(x), plot.margin = plot.margin, pt.size = pt.size, ...))
  
  # Add back x-axis title to bottom plot. patchwork is going to support this?
  if (rotate == FALSE){
    plot_list[[length(plot_list)]] <- plot_list[[length(plot_list)]] +
      theme(axis.text.x=element_text(), axis.ticks.x = element_line())
  } else{
    if (rotate == TRUE){
      angle <- 90
    } else {
      angle <- rotate
    }
    plot_list[[length(plot_list)]] <- plot_list[[length(plot_list)]] +
      theme(axis.text.x = element_text(angle = angle, vjust = 0.5, hjust=1),
            axis.ticks.x = element_line())
  }
  
  
  # # change the y-axis tick to only max value 
  # ymaxs <- purrr::map_dbl(plot_list, extract_max)
  # plot_list <- purrr::map2(plot_list, ymaxs, function(x,y) x + 
  #                           scale_y_continuous(breaks = c(y)) + 
  #                           expand_limits(y = y))
  
  p <- patchwork::wrap_plots(plotlist = plot_list, ncol = 1,guides = 'collect') & theme(legend.justification = "top")
  return(p)
}

annotate_ici <- function(srt_cluster,ici_ct, dim = 25) {
  # Function to quickly annotate clusters according to ICI (v2, expanded) 
  # Input: srt_cluster, Seurat object that has been processed (SCTransform, RunPCA, RunUMAP). ici_ct, ici table. dim, number of PCs to include. 
  # Return annotated UMAP of clusters and UMAP of cell types.
  
  umap <- srt_cluster@reductions$umap@cell.embeddings %>% 
    as.data.frame() %>% 
    rownames_to_column('Cell') %>% 
    separate(col='Cell',into = c('sample',NA),sep = '_', remove = FALSE) 
  
  umap_ici <- left_join(umap, ici_ct, by = 'Cell') %>% 
    mutate(Cell_Type = replace_na(Cell_Type, "Unknown"))
  
  umap_ici <- srt_cluster@meta.data %>% 
    as.data.frame() %>% 
    rownames_to_column('Cell') %>% 
    dplyr::select(c('Cell','seurat_clusters')) %>% 
    base::merge(umap_ici, by = 'Cell')
  
  umap_ici$Cell_Type <- factor(umap_ici$Cell_Type, levels = c("Unknown","Trichoblast", "Atrichoblast", 'Mature_Cortex', 'Developing_Cortex', "Endodermis",'Phloem_Pole_Pericycle','Xylem_Pole_Pericycle','Phloem','Phloem_Companion_Cells','Meristematic_Xylem','Maturing_Xylem','Lateral_Root_Cap',"Columella"))
  
  #myPal <- c("#e8e6e6","#8DD3C7","#EDF8B6","#DE9AA2","#CB9297","#9CB1B8", "#F7B762","#B8DA68", "#EBD0C8", "#E6D4DD", "#CBAFCC", "#C0A0BF", "#D3EBB7", "#FFED6F")
  myPal <- c("#E2E2E2","#AA0DFE","#3283FE","#85660D","#782AB6","#1C8356", "#16FF32","#F7E1A0", "#DEA0FD", "#1CBE4F", "#C4451C", "#FE00FA", "#325A9B", "#565656") #alphabet2(n=14)
  
  #Visualise UMAP labelled with cell types (rather than cluster)
  umap_by_ct <- ggplot(umap_ici, aes(x = UMAP_1, y = UMAP_2)) + 
    geom_point(aes(color = Cell_Type), size = 0.1, alpha = 0.5) +
    scale_color_manual(values = myPal,drop = FALSE) +
    theme_classic() + 
    guides(colour = guide_legend(override.aes = list(size=4))) +
    theme(axis.text = element_text(size = 10, colour = "black"),
          axis.title = element_text(size = 15)) 
  
  umap_no_ct <- DimPlot(srt_cluster, 
                        reduction = 'umap',
                        label = T) +
    NoLegend() #+
    #ggtitle(paste0("UMAP, dim=",dim,", res=0.8")) 
  
  return(umap_no_ct + umap_by_ct)
  
}

barplot_ici <- function(object,ici_ct,mode = "Seurat"){
  #todo
  myPal <- c("#D2CFCE","#8DD3C7","#EDF8B6","#DE9AA2","#CB9297","#9CB1B8", "#F7B762","#B8DA68", "#EBD0C8", "#E6D4DD", "#CBAFCC", "#C0A0BF", "#D3EBB7", "#FFED6F")
  
  if (mode == "Seurat") {
    umap <- object@reductions$umap@cell.embeddings %>% 
      as.data.frame() %>% 
      rownames_to_column('Cell') %>% 
      separate(col='Cell',into = c('sample',NA),sep = '_', remove = FALSE) %>% 
      mutate(nitrate = case_when(
        str_detect(Cell, pattern = "^Arab1rep") ~ "1mM",
        str_detect(Cell, pattern = "^Arab10rep") ~ "10mM"))
    
    umap <- srt_cluster@meta.data %>% 
      as.data.frame() %>% 
      rownames_to_column('Cell') %>% 
      dplyr::select(c('Cell','seurat_clusters')) %>% 
      base::merge(umap, by = 'Cell')
    
    cell_cluster <- "seurat_clusters"
  } else {
    umap <- object %>% 
      as.data.frame() %>% 
      rownames_to_column('Cell') 
    
    cell_cluster <- "cell_group"
  }

  umap_ici <- left_join(umap, ici_ct, by = 'Cell') %>% 
    mutate(Cell_Type = replace_na(Cell_Type, "Unknown"))
  
  umap_ici$Cell_Type <- factor(umap_ici$Cell_Type, levels = c("Unknown","Trichoblast", "Atrichoblast", 'Mature_Cortex', 'Developing_Cortex', "Endodermis",'Phloem_Pole_Pericycle','Xylem_Pole_Pericycle','Phloem','Phloem_Companion_Cells','Meristematic_Xylem','Maturing_Xylem','Lateral_Root_Cap',"Columella"))
  
  p1 <- ggplot(umap_ici, aes(fill=Cell_Type, x=cell_cluster)) + 
    geom_bar() +
    scale_fill_manual(values = myPal)
  
  p2 <- ggplot(umap_ici, aes(fill=Cell_Type, x=cell_cluster)) + 
    geom_bar(position = 'fill') +
    scale_fill_manual(values = myPal) +
    ylab('Percentage')
  
  ici_barplot <- p1 + p2 + plot_layout(guides = "collect") + plot_annotation(title = 'Cell types identified by ICI')
  return(ici_barplot)
} 

#------------------ process conserved_markers ------------------#

process_conserved_markers <- function(cluster, n = 30) {
  # cluster: the cluster to be processed
  # n: the number of top conserved markers to be used for cell type annotation
  
  
  #------ process marker reference table, based on TableS1 of Wendrich2020 ----
  
  wendrich <- readxl::excel_sheets('../references/Wendrich2020/aay4970_tables1.xlsx') %>% 
    .[-1]
  marker_list <- lapply(setNames(wendrich,wendrich), function(x) readxl::read_excel('../references/Wendrich2020/aay4970_tables1.xlsx', sheet=x)) %>% 
    bind_rows(.id="Cell_Type") %>% 
    #filter(avg_logFC > 0) %>%  # uncomment this if only consider genes upregulated in each cell type
    filter(p_val_adj < 0.05 & abs(avg_logFC) > 0.5 ) %>% 
    dplyr::rename( 'Gene' = '...1' ) %>% 
    separate(col = Gene, into = c("gene", "GeneName"), sep = '-') %>%
    dplyr::rename("avg_log2FC_ref" = "avg_logFC")
  
  ##Use the cell type with the highest avg_logFC as the representative cell type for the gene
  marker_simplified <- marker_list %>% 
    group_by(gene) %>% 
    filter((avg_log2FC_ref == max(avg_log2FC_ref) )| avg_log2FC_ref == min(avg_log2FC_ref) ) %>% # here we keep the cell types that a gene is either strongest up-regulated or down-regulated as the cell types they may represent. 
    dplyr::select(gene, Cell_Type, avg_log2FC_ref) 
  
  #------ process conserved_markers table ----
  conserved_markers <- readxl::read_excel(paste0('../results/',version,'/conserved_markers.xlsx'),sheet = cluster) 
  
  # calculate the mean avg_log2FC of all samples
  conserved_markers$avg_log2FC <- rowMeans(conserved_markers %>% dplyr::select(ends_with("avg_log2FC")), na.rm = TRUE)
  conserved_markers$avg_pct.1 <- rowMeans(conserved_markers %>% dplyr::select(ends_with("pct.1")), na.rm = TRUE)
  conserved_markers$avg_pct.2 <- rowMeans(conserved_markers %>% dplyr::select(ends_with("pct.2")), na.rm = TRUE)
  
  conserved_markers <- conserved_markers %>% 
    dplyr::select(gene, avg_log2FC, avg_pct.1, avg_pct.2, max_pval) 
  
  conserved_markers$symbol <- mapIds(org.At.tair.db,
                                     keys=conserved_markers$gene,
                                     column="SYMBOL",
                                     keytype="TAIR",
                                     multiVals="first")
  conserved_markers$GeneName <- mapIds(org.At.tair.db,
                                       keys=conserved_markers$gene,
                                       column="GENENAME",
                                       keytype="TAIR",
                                       multiVals="first")
  #------ check the cell type of top n markers ----
  
  # extract top n markers
  topn <- conserved_markers %>% 
    filter(max_pval < 0.05) %>% 
    #filter((`10mM_pct.1` > 0.6 & `1mM_pct.1` > 0.6 & `10mM_pct.2` < 0.3 & `1mM_pct.2` < 0.3) | (`10mM_pct.1` / `10mM_pct.2` > 5 & `1mM_pct.1` / `1mM_pct.2` > 5) ) %>% 
    top_n(n = n, 
          wt = abs(avg_log2FC))

  cluster_celltype <- left_join(topn, marker_simplified, by = 'gene', relationship = "many-to-many") %>% 
    drop_na(any_of("Cell_Type")) %>%  #here avg_fc (from topn) is the average log2fc of a gene in a specific cluster over whole cell population, avg_logFC (from marker_list) is the average log2fc of a gene in a specific cell type over whole tissue
    mutate(SameDirection = case_when(
      (avg_log2FC > 0 & avg_log2FC_ref >0) | (avg_log2FC < 0 & avg_log2FC_ref < 0) ~ "TRUE",
      .default = "FALSE"
    )) %>% 
    filter(SameDirection == "TRUE") 
  
  cluster_celltype$Cluster <- cluster
  
  return(cluster_celltype)
}

#------------------ convert V5 to V4 gene IDs ------------------#
convert_V5toV4 <- function(v5_ids) {
  # Ensure input is character
  v5_ids <- as.character(v5_ids)
  convertor <- read_tsv("../references/SL4-SL5_covert.tsv",show_col_types = FALSE) %>%
    dplyr::mutate(
      V5_gene = V5_gene %>%
        gsub("\\..*", "", .) %>%  # removes everything from the first dot 
        gsub("^Solyc(\\d+)T", "Solyc\\1G", .),  # replaces 'T' with 'G'
      V4_gene = V4_gene %>%
        gsub("\\..*", "", .) %>% 
        gsub("^Solyc(\\d+)g", "Solyc\\1G", .) 
    )
  
  v4_ids <- convertor %>% 
    dplyr::filter(V5_gene == v5_ids) %>%
    dplyr::pull(V4_gene) %>% 
    paste(collapse = ",") #concatenate into a string
  
  return(v4_ids)
}

#------------------ retrieve DE stats ------------------#
retrieve_DE_stats <- function(goi, stats, de_cellgroup_list, cellgroup = c("Proliferation", "RC", "Atrichoblast", "Trichoblast", "10", "Cortex", "Endo","Pericycle", "Procambium", "Phloem", "Xylem")) {
  # Function to retrieve DE stats (FM or DEseq2) for a list of gene of a given DE model.
  # goi, a dataframe of genes of interest.
  # stats, DE calculated by FM or DESeq2
  # de_cellgroup_list, a list of DE results for each cell group, i.e. de_cellgroup_list <- de_geno_list[["Col0_batch-nitrate"]]
  # cellgroup, a vector of cell groups to be included in the output, default to all.
  
  df_list <- list()
  for (j in cellgroup){
    if (stats == "DESeq2"){
      df_list[[j]] <- de_cellgroup_list[[j]] %>% 
        dplyr::select(baseMean,DESeq2_lfc,DESeq2_threshold, gene, symbol) %>% 
        dplyr::mutate(CellGroup = j) %>% 
        dplyr::rename(GeneID = gene,
                      GeneName = symbol,
                      lfc = DESeq2_lfc,
                      threshold = DESeq2_threshold)
    } else if (stats == "FM") {
      df_list[[j]] <- de_cellgroup_list[[j]] %>% 
        dplyr::select(baseMean,FM_lfc,FM_threshold, gene, symbol) %>% 
        dplyr::mutate(CellGroup = j) %>% 
        dplyr::rename(GeneID = gene,
                      GeneName = symbol,
                      lfc = FM_lfc,
                      threshold = FM_threshold)
    } else {
      stop("stats must be either 'DESeq2' or 'FM'")
    }

  }
  df <- bind_rows(df_list) %>% 
    dplyr::mutate(CellGroup = factor(CellGroup, levels = cellgroup))
  
  df <- df %>%
    dplyr::left_join(goi, by = "GeneID") %>%
    dplyr::mutate(GeneName = coalesce(GeneName.y, GeneName.x)) %>%
    dplyr::select(-GeneName.x, -GeneName.y)
  
  return(df)
}

#------------------ read all sheets from an Excel file ------------------#
read_excel_allsheets <- function(filename, tibble = FALSE) {
  sheets <- readxl::excel_sheets(filename)
  x <- lapply(sheets, function(X) readxl::read_excel(filename, sheet = X))
  if (!tibble)
    x <- lapply(x, as.data.frame)
  names(x) <- sheets
  return(x)
}

#---------------- heatmap of lfc ------------------#
heatmap_lfc <- function(features, labels = NULL, de_cellgroup_list, cellgroup = NULL, cellgroup_levels = NULL, method = "FM", limits = NA) {
  # Function to plot heatmap of log2 fold changes for a list of cell groups.
  # features, a vector of gene names to be plotted.
  # labels, a vector of labels for the features, default to the same as features.
  # de_cellgroup_list, a list of DE results for each cell group, i.e. de_cellgroup_list <- de_geno_list[["Col0_batch-nitrate"]] (2023+2024), or de_cellgroup_list <- de_geno_list[["Col0.2024"]] (2024)
  # cellgroup, a vector of cell groups to be included in the output, default to all.
  # method, either "FM" or "DESeq2", default to "FM".
  
  if (is.null(cellgroup)) {
    cellgroup <- names(de_cellgroup_list)
  }
  if (is.null(cellgroup_levels)) {
    cellgroup_levels <- cellgroup
  }
  if (is.null(labels)) {
    labels <- features
  }

  lfc_all <- map_dfr(cellgroup, function(cellgroup) {
    df <- de_cellgroup_list[[cellgroup]]
    
    if (method == "FM") {
      df <- df %>%
        dplyr::select(gene, lfc = FM_lfc, padj = FM_padj)
    } else if (method == "DESeq2") {
      df <- df %>%
        dplyr::select(gene, lfc = DESeq2_lfc, padj = DESeq2_padj)
    } else {
      stop("method must be either 'FM' or 'DESeq2'")
    }
    
    df %>%
      dplyr::mutate(cellgroup = cellgroup) %>% 
      dplyr::mutate(sig_label = case_when(
        padj < 0.001 ~ "***",
        padj < 0.01  ~ "**",
        padj < 0.05  ~ "*",
        TRUE            ~ ""
      ))
  })
  
  plot_data <- lfc_all %>% 
    dplyr::filter(gene %in% features) %>% 
    dplyr::mutate(gene = factor(gene, levels = rev(features), labels = rev(labels)),
                  cellgroup = factor(cellgroup, levels = cellgroup_levels))
  
  if (is.na(limits)) {
    limits <- c(min(plot_data$lfc, na.rm = TRUE), max(plot_data$lfc, na.rm = TRUE))
  }
  
  
  p <- plot_data %>% 
    ggplot(aes(x = cellgroup, y = gene, fill = lfc)) +
    geom_tile(color = "white") +
    geom_text(aes(label = sig_label), size = 5, color = "black",vjust = 0.8) +
    scale_fill_gradient2(
      low = "blue", mid = "white", high = "red", midpoint = 0,
      limits = limits,
      name = "log2 FC"
    ) +
    theme_minimal(base_size = 11) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      axis.title.x = element_blank(),
      axis.title.y = element_blank(),
      panel.grid = element_blank()
    ) +
    labs(
      title = "Log2 fold change of selected genes",
      fill = "log2 FC"
    )
  return(p)
}

#---------------- DotBoardPlot of lfc and avg expression ------------------#

DotBoardPlot <- function(obj, features, labels = NULL, anno_version = "celltype_v1.1", de_cellgroup_list, cellgroup = NULL, cellgroup_levels = NULL, method = "FM") {
  # Function to plot a dot plot of average expression and log2 fold change for a list of genes.
  # average expression is calculated by AverageExpression, which gives the mean of log1p-normalized counts
  if (is.null(cellgroup)) {
    cellgroup <- names(de_cellgroup_list)
  }
  if (is.null(cellgroup_levels)) {
    cellgroup_levels <- cellgroup
  }
  if (is.null(labels)) {
    labels <- features
  }
  
  obj@meta.data <- obj@meta.data %>% 
    dplyr::mutate(celltype_N = paste0(.data[[anno_version]], ".",nitrate)) 
  
  avg <- AverageExpression(obj, group.by = "celltype_N", assays = "RNA", slot = "data",return.seurat = T, verbose = F)

  avg <- LayerData(avg, assay = "RNA", layer = "data") %>% 
    as.data.frame() %>%
    rownames_to_column(var = "gene") %>%
    pivot_longer(cols = -gene, names_to = "celltype_N", values_to = "AveExp") %>%
    separate(col = celltype_N, into = c(anno_version, "nitrate"), sep = "\\.", remove = TRUE) %>% 
    dplyr::mutate(nitrate = factor(nitrate, levels = c("1mM", "10mM"))) 

  avg_base <- avg %>%
    group_by(gene, cellgroup = .data[[anno_version]]) %>%
    summarise(AveExp = mean(AveExp, na.rm = TRUE), .groups = "drop")

  lfc_all <- map_dfr(cellgroup, function(cellgroup) {
    df <- de_cellgroup_list[[cellgroup]]
    
    if (method == "FM") {
      df <- df %>%
        dplyr::select(gene, lfc = FM_lfc, padj = FM_padj)
    } else if (method == "DESeq2") {
      df <- df %>%
        dplyr::select(gene, lfc = DESeq2_lfc, padj = DESeq2_padj)
    } else {
      stop("method must be either 'FM' or 'DESeq2'")
    }
    
    df %>%
      dplyr::mutate(cellgroup = cellgroup) %>% 
      dplyr::mutate(sig_label = case_when(
        padj < 0.001 ~ "***",
        padj < 0.01  ~ "**",
        padj < 0.05  ~ "*",
        TRUE            ~ ""
      ))
  })

  plot_data <- left_join(avg_base, lfc_all, by = c("gene", "cellgroup")) %>% 
    dplyr::filter(gene %in% features) %>% 
    dplyr::mutate(gene = factor(gene, levels = rev(features), labels = rev(labels)),
                  cellgroup = factor(cellgroup, levels = cellgroup_levels)) 
  
  p <- ggplot(plot_data, aes(x = cellgroup, y = gene)) +
    geom_point(aes(size = AveExp, color = lfc)) +
    geom_text(aes(label = sig_label), vjust = 0.8, size = 3) + # comment this if don't want significance labels
    scale_color_gradient2(
      low = "blue", mid = "white", high = "red",
      midpoint = 0, name = "log2FC"
    ) +
    theme_minimal(base_size = 11) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(
      title = "Average Expression (dot size), log2FC (color)",
      x = "Cell Type", y = "Gene",
      size = "Avg. Expr"
    )
  return(p)
}

#------------------ ModModuleUMAPPlot ------------------#
ModModuleUMAPPlot <- function(
    seurat_obj,
    sample_edges = TRUE,
    edge_prop = 0.2,
    label_hubs = 5,
    edge.alpha = 0.25,
    vertex.label.cex = 1.0,
    label_genes = NULL,
    gene_name_map = NULL,  # named vector: names = gene IDs, values = gene symbols
    return_graph = FALSE,
    keep_grey_edges = TRUE,
    wgcna_name = NULL,
    ...) {
  # Custom ModuleUMAPPlot with gene name labeling support
  # example: gene_name_map <- setNames(tfs$GeneName, tfs$GeneID)

  if (is.null(wgcna_name)) {
    wgcna_name <- seurat_obj@misc$active_wgcna
  }
  
  TOM <- GetTOM(seurat_obj, wgcna_name)
  modules <- GetModules(seurat_obj, wgcna_name)
  umap_df <- GetModuleUMAP(seurat_obj, wgcna_name)
  mods <- levels(umap_df$module)
  mods <- mods[mods != "grey"]
  
  subset_TOM <- TOM[umap_df$gene, umap_df$gene[umap_df$hub == "hub"]]
  
  hub_list <- lapply(mods, function(cur_mod) {
    cur <- subset(modules, module == cur_mod)
    cur[, c("gene_name", paste0("kME_", cur_mod))] %>%
      top_n(label_hubs) %>%
      .$gene_name
  })
  names(hub_list) <- mods
  hub_labels <- as.character(unlist(hub_list))
  
  # fallback label_genes
  if (is.null(label_genes)) {
    label_genes <- hub_labels
  } else {
    if (!any(label_genes %in% umap_df$gene)) {
      stop("Some genes in label_genes not found in the UMAP.")
    }
    label_genes <- unique(c(label_genes, hub_labels))
  }
  
  selected_modules <- modules[umap_df$gene, ]
  selected_modules <- cbind(selected_modules, umap_df[, c("UMAP1", "UMAP2", "hub", "kME")])
  
  # Add mapped names if provided
  if (!is.null(gene_name_map)) {
    selected_modules$gene_label <- ifelse(
      selected_modules$gene_name %in% names(gene_name_map),
      gene_name_map[selected_modules$gene_name],
      selected_modules$gene_name
    )
  } else {
    selected_modules$gene_label <- selected_modules$gene_name
  }
  
  selected_modules$label <- ifelse(
    selected_modules$gene_name %in% label_genes,
    selected_modules$gene_label,
    ""
  )
  
  selected_modules$fontcolor <- ifelse(
    selected_modules$color == "black", "gray50", "black"
  )
  selected_modules$framecolor <- ifelse(
    selected_modules$gene_name %in% label_genes, "black", selected_modules$color
  )
  
  edge_df <- reshape2::melt(subset_TOM)
  
  edge_df$color <- future.apply::future_sapply(1:nrow(edge_df), function(i) {
    gene1 <- as.character(edge_df[i, "Var1"])
    gene2 <- as.character(edge_df[i, "Var2"])
    col1 <- selected_modules[selected_modules$gene_name == gene1, "color"]
    col2 <- selected_modules[selected_modules$gene_name == gene2, "color"]
    if (col1 == col2) col1 else "grey90"
  })
  
  if (!keep_grey_edges) {
    edge_df <- subset(edge_df, color != "grey90")
  }
  
  edge_df <- if (sample_edges) {
    do.call(rbind, lapply(unique(edge_df$color), function(cur_group) {
      cur_df <- subset(edge_df, color == cur_group)
      cur_df[sample(nrow(cur_df), round(nrow(cur_df) * edge_prop)), ]
    }))
  } else {
    do.call(rbind, lapply(unique(edge_df$color), function(cur_group) {
      cur_df <- subset(edge_df, color == cur_group)
      dplyr::top_n(cur_df, round(nrow(cur_df) * edge_prop), wt = value)
    }))
  }
  
  edge_df <- edge_df %>%
    group_by(color) %>%
    mutate(value = scales::rescale(value)) %>%
    arrange(value)
  
  edge_df <- rbind(subset(edge_df, color == "grey90"), subset(edge_df, color != "grey90"))
  edge_df$color_alpha <- ifelse(
    edge_df$color == "grey90",
    alpha(edge_df$color, edge_df$value / 2),
    alpha(edge_df$color, edge_df$value)
  )
  
  selected_modules <- rbind(
    subset(selected_modules, hub == "other"),
    subset(selected_modules, hub != "other")
  )
  selected_modules <- rbind(
    subset(selected_modules, label == ""),
    subset(selected_modules, label != "")
  )
  
  g <- igraph::graph_from_data_frame(edge_df, directed = FALSE, vertices = selected_modules)
  if (return_graph) return(g)
  
  plot(
    g,
    layout = as.matrix(selected_modules[, c("UMAP1", "UMAP2")]),
    edge.color = adjustcolor(igraph::E(g)$color_alpha, alpha.f = edge.alpha),
    vertex.size = igraph::V(g)$kME * 3,
    edge.curved = 0,
    edge.width = 0.5,
    vertex.color = igraph::V(g)$color,
    vertex.label = igraph::V(g)$label,
    vertex.label.dist = 1.1,
    vertex.label.degree = -pi / 4,
    vertex.label.family = "Helvetica",
    vertex.label.font = 3,
    vertex.label.color = igraph::V(g)$fontcolor,
    vertex.label.cex = vertex.label.cex,
    vertex.frame.color = igraph::V(g)$framecolor,
    margin = 0
  )
}

#------------------ deseq_psdbulk ------------------#
deseq_psdbulk <- function(object, group1, group2, alpha = 0.05, padj_cutoff = 0.05, log2fc_cutoff = 1) {
  # object: Seurat object
  # group1: ident (seurat_clusters) of group 1, as character or vector
  # group2: ident (seurat_clusters) of group 2, as character or vector
  # alpha: significance level for DESeq2
  # return: DESeq2 results
  
  object@meta.data <- object@meta.data %>% 
    dplyr::mutate(group = ifelse(seurat_clusters %in% group1, "Group1", 
                                 ifelse(seurat_clusters %in% group2, "Group2", NA))) 
  object <- subset(object, subset = !is.na(group))
  
  object <- AggregateExpression(object, assays = "RNA", return.seurat = TRUE, group.by = c("sample","group"))
  object@meta.data <- object@meta.data %>% 
    separate(col = sample, into = c("genotype", "nitrate", "rep"), sep = "-", remove = FALSE) %>%
    dplyr::mutate(nitrate = factor(nitrate, levels = c("1mM", "10mM")))
  
  Idents(object) <- "group"
  cells.1 <- WhichCells(object, idents = "Group1")
  cells.2 <- WhichCells(object, idents = "Group2")
  
  group.info <- data.frame(row.names = c(cells.1, cells.2))
  group.info[cells.1, "group"] <- "Group1"
  group.info[cells.2, "group"] <- "Group2"
  group.info[, "group"] <- factor(x = group.info[, "group"])
  group.info$wellKey <- rownames(x = group.info)
  group.info <- group.info %>% 
    separate(col = wellKey, into = c("genotype", "nitrate", "rep", 
                                     'group'), sep = "[-_]", remove = FALSE)
  
  data.use <- object[["RNA"]]$counts
  data.use <- data.use[, rownames(group.info)]
  
  dds1 <- DESeq2::DESeqDataSetFromMatrix(countData = data.use, colData = group.info,
                                         design = ~nitrate + group)
  
  dds1 <- DESeq2::DESeq(dds1, quiet = TRUE)
  
  res <- DESeq2::results(object = dds1, contrast = c("group", "Group1", "Group2"),
                         alpha = alpha)
  
  res <- res %>%
    as.data.frame() %>%
    rownames_to_column(var = "GeneID") %>%
    dplyr::rename(DESeq2_lfc = log2FoldChange, DESeq2_lfcSE = lfcSE, DESeq2_stat = stat,
                  DESeq2_pvalue = pvalue, DESeq2_padj = padj) %>% 
    dplyr::mutate(Significant = case_when(DESeq2_padj < padj_cutoff & DESeq2_lfc > log2fc_cutoff ~ "Up",
                                          DESeq2_padj < padj_cutoff & DESeq2_lfc < -log2fc_cutoff ~ "Down",
                                          TRUE ~ "Not Sig"))  %>% 
    dplyr::mutate(GeneName = mapIds(org.At.tair.db, keys = GeneID, column = "SYMBOL", keytype = "TAIR", multiVals = "first"),
                  Description = mapIds(org.At.tair.db, keys = GeneID, column = "GENENAME", keytype = "TAIR", multiVals = "first")) %>% 
    arrange(DESeq2_padj, desc(abs(DESeq2_lfc))) 
  
  return(res)
}

#------------------ de_psdbulk ------------------#
de_psdbulk <- function(object, group1, group2, alpha = 0.05, padj_cutoff = 0.05, log2fc_cutoff = 1) {
  # object: Seurat object
  # group1: ident (seurat_clusters) of group 1, as character or vector
  # group2: ident (seurat_clusters) of group 2, as character or vector
  # alpha: significance level for DESeq2
  # return: FM and DESeq2 results

  ## set up group info for both FM and DESeq2  
  object@meta.data <- object@meta.data %>% 
    dplyr::mutate(group = ifelse(seurat_clusters %in% group1, "Group1", 
                                 ifelse(seurat_clusters %in% group2, "Group2", NA))) 
  object <- subset(object, subset = !is.na(group))
  
  ## FM
  Idents(object) <- "group"
  de_markers <- FindMarkers(object, ident.1 = "Group1", ident.2 = "Group2", verbose = F)

  de_markers <- de_markers %>%
      rownames_to_column(var = "gene") %>%
      dplyr::rename(FM_pvalue = p_val, FM_lfc = avg_log2FC, FM_padj = p_val_adj)

  ## DESeq2

  object <- AggregateExpression(object, assays = "RNA", return.seurat = TRUE, group.by = c("sample","group"))
  object@meta.data <- object@meta.data %>% 
    separate(col = sample, into = c("genotype", "nitrate", "rep"), sep = "-", remove = FALSE) %>%
    dplyr::mutate(nitrate = factor(nitrate, levels = c("1mM", "10mM")))
  
  Idents(object) <- "group"
  cells.1 <- WhichCells(object, idents = "Group1")
  cells.2 <- WhichCells(object, idents = "Group2")
  
  group.info <- data.frame(row.names = c(cells.1, cells.2))
  group.info[cells.1, "group"] <- "Group1"
  group.info[cells.2, "group"] <- "Group2"
  group.info[, "group"] <- factor(x = group.info[, "group"])
  group.info$wellKey <- rownames(x = group.info)
  group.info <- group.info %>% 
    separate(col = wellKey, into = c("genotype", "nitrate", "rep", 
                                     'group'), sep = "[-_]", remove = FALSE)
  
  data.use <- object[["RNA"]]$counts
  data.use <- data.use[, rownames(group.info)]
  
  dds1 <- DESeq2::DESeqDataSetFromMatrix(countData = data.use, colData = group.info,
                                         design = ~nitrate + group)
  
  dds1 <- DESeq2::DESeq(dds1, quiet = TRUE)
  
  res <- DESeq2::results(object = dds1, contrast = c("group", "Group1", "Group2"),
                         alpha = alpha)
  
  res <- res %>%
    as.data.frame() %>%
    rownames_to_column(var = "gene") %>%
    dplyr::rename(DESeq2_lfc = log2FoldChange, DESeq2_lfcSE = lfcSE, DESeq2_stat = stat,
                  DESeq2_pvalue = pvalue, DESeq2_padj = padj) 

  # Combine
  df <- full_join(de_markers, res, by = "gene")

  # add more information
  if (startsWith(df$gene[[1]], "AT")){
    df <- df %>%
      dplyr::mutate(symbol = mapIds(org.At.tair.db, keys = gene, column = "SYMBOL", keytype = "TAIR", multiVals = "first"), 
                    GeneName = mapIds(org.At.tair.db, keys = gene, column = "GENENAME", keytype = "TAIR", multiVals = "first"))
  }
                  
  df <- df %>%
      dplyr::mutate(
        FM_threshold = dplyr::case_when(
                      !is.na(FM_padj) & !is.na(FM_lfc) & FM_padj < padj_cutoff & FM_lfc > log2fc_cutoff ~ "Up", 
          !is.na(FM_padj) & !is.na(FM_lfc) & FM_padj < padj_cutoff & FM_lfc < -log2fc_cutoff ~ "Down", 
          TRUE ~ "Not Sig"), 
        DESeq2_threshold = dplyr::case_when(
          !is.na(DESeq2_padj) & !is.na(DESeq2_lfc) & DESeq2_padj < padj_cutoff & DESeq2_lfc > log2fc_cutoff ~ "Up",
          !is.na(DESeq2_padj) & !is.na(DESeq2_lfc) & DESeq2_padj < padj_cutoff & DESeq2_lfc < -log2fc_cutoff ~ "Down", 
          TRUE ~ "Not Sig"))

  return(df)
}

#------------------ make upset graph from a list------------------#
upset_from_list <- function(all_genes, upset_list, ...) {
  # all_genes: a vector of all genes to be considered, i.e. rownames(wt)
  # upset_list: a named list of gene vectors, each vector is a set to be included in the upset plot
  
  old_theme <- theme_get() 
  on.exit(theme_set(old_theme))
  theme_set(theme_gray()) #upset uses gray theme, set it here to avoid affecting other ggplot in the same session
  
  df <- data.frame(Gene = all_genes)
  
  for (name in names(upset_list)) {
    genes <- upset_list[[name]]
    df[[name]] <- ifelse(df$Gene %in% genes, 1, 0)
  }
  
  p <- UpSetR::upset(df, nsets = length(upset_list), ...)
  
  return(p)
}


# helper to convert upset to grob
upset_to_grob <- function(...) {
  g <- grid::grid.grabExpr(print(upset_from_list(...)))
  return(g)
}

#------------------ mann_whitney_test_per_gep ------------------#
mann_whitney_test_per_gep <- function(df_go, spectra_score, alternative = "greater") {
  # modified from https://codeocean.com/capsule/6314882/tree/v1/code/code/test_genesets.py
  # requires: 1) df_go: a dataframe with two columns: 'Gene_ID' and 'GO_ID', mapping genes to GO terms
  #           2) spectra_score: a matrix with GEPs as rows and genes as columns
  #           3) alternative: alternative hypothesis for the Mann-Whitney U test, default to "greater"
  # Get unique GO terms and GEP names
  go_terms <- unique(df_go$GO_ID)
  gep_names <- rownames(spectra_score)
  gene_names <- colnames(spectra_score)
  
  # Initialize results dataframe
  results <- data.frame(matrix(NA, nrow = length(go_terms), ncol = length(gep_names)))
  rownames(results) <- go_terms
  colnames(results) <- gep_names
  
  total_go_terms <- length(go_terms)
  
  for (i in 1:total_go_terms) {
    
    go_term <- go_terms[i]
    
    # Get genes in current GO term that are also in our gene expression data
    genes_in_go <- unlist(str_split(df_go$Gene_ID[df_go$GO_ID == go_term], ","))
    genes_in_go_present <- intersect(genes_in_go, gene_names)
    
    # Skip if no genes found
    if (length(genes_in_go_present) == 0) {
      next
    }
    
    # Create boolean index for genes in GO term
    genes_in_set <- gene_names %in% genes_in_go_present
    genes_not_in_set <- !genes_in_set
    
    # Skip if all genes are in set or no genes are in set
    if (sum(genes_in_set) == 0 || sum(genes_not_in_set) == 0) {
      next
    }
    
    # Test for each GEP
    for (gep in gep_names) {
      
      # Get gene scores for this GEP
      gep_scores <- as.numeric(spectra_score[gep, ])
      
      # Split scores into two groups
      scores_in_set <- gep_scores[genes_in_set]
      scores_not_in_set <- gep_scores[genes_not_in_set]
      
      # Perform Mann-Whitney U test
      tryCatch({
        test_result <- wilcox.test(scores_in_set, scores_not_in_set, 
                                   alternative  = alternative)
        results[go_term, gep] <- test_result$p.value
      }, error = function(e) {
        # Handle errors (e.g., if all values are identical)
        results[go_term, gep] <- NA
      })
    }
  }
  
  return(results)
}

read_excel_allsheets <- function(filename, tibble = FALSE) {
  sheets <- readxl::excel_sheets(filename)
  x <- lapply(sheets, function(X) readxl::read_excel(filename, sheet = X))
  if(!tibble) x <- lapply(x, as.data.frame)
  names(x) <- sheets
  x
}

get_clustered_order <- function(seurat_obj, gene_ids) {
  # Extract data and cluster genes for each gene set
  gene_ids <- intersect(gene_ids, rownames(seurat_obj))  
  dp_data <- DotPlot(seurat_obj, features = gene_ids)$data
  
  # Pivot to matrix: genes as rows, celltypes as columns
  mat <- dp_data %>%
    dplyr::select(features.plot, id, avg.exp.scaled) %>%
    tidyr::pivot_wider(names_from = id, values_from = avg.exp.scaled) %>%
    tibble::column_to_rownames("features.plot") %>%
    as.matrix()
  mat <- mat[complete.cases(mat), ]
  
  # Cluster by hierarchical clustering
  hc <- hclust(dist(mat), method = "complete")
  rownames(mat)[hc$order]  # return clustered gene order
}

# ── Helper: get Sl homologs from an At gene vector using both databases ────────
get_sl_homologs <- function(at_genes,
                            db_ensembl = orthology_EnsemblPlant,
                            db_kk      = orthology_kk,
                            database   = "ensembl" ) {
  # EnsemblPlants: At_GeneID → Sl_GeneID
  sl_ensembl <- db_ensembl %>%
    dplyr::filter(At_GeneID %in% at_genes, has_pair) %>%
    dplyr::pull(Sl_GeneID) %>%
    unique() %>%
    na.omit()
  
  # KK: Sl_GeneID → At_GeneID 
  sl_kk <- db_kk %>%
    dplyr::filter(At_GeneID %in% at_genes, has_pair) %>%
    dplyr::pull(Sl_GeneID) %>%
    unique() %>%
    na.omit()
  
  if (database == "ensembl") {
    return(unique(sl_ensembl))
  } else if (database == "kk") {
    return(unique(sl_kk))
  }
}

combine_dotplot <- function(p1, p2) {
  # Standardrise Dotplots scales
  d1 <- p1$data
  d2 <- p2$data
  
  # Combine
  df <- rbind(d1, d2)
  
  # Global limits
  color_limits <- range(df$avg.exp.scaled, na.rm = TRUE)
  size_limits  <- range(df$pct.exp, na.rm = TRUE)
  
  common_scales <- list(
    scale_color_distiller(
      palette = "RdBu",
      limits = color_limits,
      oob = scales::squish
    ),
    scale_size(
      limits = size_limits,
      range = c(0, 6)   # adjust for visual match
    )
  )
  
  p1 <- p1 + common_scales 
  p2 <- p2 + common_scales 
  
  return(list(p1 = p1, p2 = p2))
}

fisher_overlap_test <- function(set1, set2, allgenes = allgenes_arab) {
  # Function to perform Fisher's exact test on overlapping DEGs
  # Create 2x2 contingency table
  # In set1, In set2
  in_both <- length(intersect(set1, set2))
  in_set1_only <- length(setdiff(set1, set2))
  in_set2_only <- length(setdiff(set2, set1))
  in_neither <- length(allgenes) - in_both - in_set1_only - in_set2_only
  
  contingency <- matrix(
    c(in_both, in_set2_only, in_set1_only, in_neither),
    nrow = 2,
    dimnames = list(c("In Set1", "Not in Set1"), c("In Set2", "Not in Set2"))
  )
  
  test <- fisher.test(contingency, alternative = "greater")
  
  return(tibble(
    overlap = in_both,
    set1_size = length(set1),
    set2_size = length(set2),
    p_value = test$p.value
  ))
}
