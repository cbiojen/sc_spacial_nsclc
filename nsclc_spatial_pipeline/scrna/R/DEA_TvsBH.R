# Ported from R_pipeline/DEA_TvsBH.R: hard-coded paths replaced; logic unchanged.
# Run from the scrna/ folder:  SC_RES=<results/scrna> Rscript R/DEA_TvsBH.R
RES  <- Sys.getenv("SC_RES",  "results/scrna")
META <- Sys.getenv("SC_META", "metadata")
dir.create(file.path(RES, "DEA/DEG_pseudobulk_Manos/Downsampling_1"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(RES, "DEA/DEG_pseudobulk_Manos/Downsampling_1/TvsBH_final_data"), recursive = TRUE, showWarnings = FALSE)

# load essentials
library(Homo.sapiens)
library(EnhancedVolcano)
library(clusterProfiler)
library(pheatmap)
library(ggrepel)
library(tidyverse)

# load data - import all comparisons in a list
all_files <- list.files(path = file.path(RES, "DEA/DEG_pseudobulk_Manos/Downsampling_1/TvsBH_final_data/"), pattern = ".csv", full.names = T)

all_data <- list()

for (i in c(1:length(all_files))) {
  all_data[[i]] <- read.csv(file = all_files[i]) %>% 
    rename(genes=X) %>% 
    mutate(group = if_else(log2FoldChange > 0, "tumour", "B+H"))
  names(all_data)[[i]] <- str_extract_all(all_files[i], "(?<=iter_).+(?=.csv)")[[1]]
}

# list of genes with non-zero counts in each cluster (Haoliang 11/11/2023) + rename X to "genes"
tumour_pct <- read.csv(file.path(RES, "DEA/DEG_pseudobulk_Manos/Downsampling_1/Tumour_genes_exp_pct.csv"), header = T) %>% rename(genes = X)
bh_pct <- read.csv(file.path(RES, "DEA/DEG_pseudobulk_Manos/Downsampling_1/Healthy_Background_genes_exp_pct.csv"), header = T) %>% rename(genes = X)

# filter genes expressed by >= 30% cluster
all_data.f <- list()

all_data.f$Activated_adventitial_fibroblasts <- all_data$Activated_adventitial_fibroblasts %>% 
  filter(genes %in% unique(c(filter(tumour_pct, Activated.adventitial.fibroblasts >= 0.3)$genes, 
                             filter(bh_pct, Activated.adventitial.fibroblasts >= 0.3)$genes)))

all_data.f$Antiinflammatory_alveolar_macrophages <- all_data$Antiinflammatory_alveolar_macrophages %>% 
  filter(genes %in% unique(c(filter(tumour_pct, Anti.inflammatory.alveolar.macrophages >= 0.3)$genes, 
                             filter(bh_pct, Anti.inflammatory.alveolar.macrophages >= 0.3)$genes)))

all_data.f$Antiinflammatory_macrophages <- all_data$Antiinflammatory_macrophages %>% 
  filter(genes %in% unique(c(filter(tumour_pct, Anti.inflammatory.macrophages >= 0.3)$genes, 
                             filter(bh_pct, Anti.inflammatory.macrophages >= 0.3)$genes)))

all_data.f$AT2_cells <- all_data$AT2_cells %>% 
  filter(genes %in% unique(c(filter(tumour_pct, AT2.cells >= 0.3)$genes, 
                             filter(bh_pct, AT2.cells >= 0.3)$genes)))

all_data.f$Bcells <- all_data$Bcells %>% 
  filter(genes %in% unique(c(filter(tumour_pct, B.cells >= 0.3)$genes, 
                             filter(bh_pct, B.cells >= 0.3)$genes)))

all_data.f$CytotoxicTcells<- all_data$CytotoxicTcells %>% 
  filter(genes %in% unique(c(filter(tumour_pct, Cytotoxic.T.cells >= 0.3)$genes, 
                             filter(bh_pct, Cytotoxic.T.cells >= 0.3)$genes)))

all_data.f$ExhaustedCytotoxicTcells <- all_data$ExhaustedCytotoxicTcells %>% 
  filter(genes %in% unique(c(filter(tumour_pct, Exhausted.cytotoxic.T.cells >= 0.3)$genes, 
                             filter(bh_pct, Exhausted.cytotoxic.T.cells >= 0.3)$genes)))

all_data.f$Immaturemyeloidcells <- all_data$Immaturemyeloidcells %>% 
  filter(genes %in% unique(c(filter(tumour_pct, Immature.myeloid.cells >= 0.3)$genes, 
                             filter(bh_pct, Immature.myeloid.cells >= 0.3)$genes)))

all_data.f$Lymphatic_endothelial_cells <- all_data$Lymphatic_endothelial_cells %>% 
  filter(genes %in% unique(c(filter(tumour_pct, Lymphatic.endothelial.cells >= 0.3)$genes, 
                             filter(bh_pct, Lymphatic.endothelial.cells >= 0.3)$genes)))

all_data.f$moDC2 <- all_data$moDC2 %>% 
  filter(genes %in% unique(c(filter(tumour_pct, mo.DC2 >= 0.3)$genes, 
                             filter(bh_pct, mo.DC2 >= 0.3)$genes)))

all_data.f$NaiveTcells <- all_data$NaiveTcells %>% 
  filter(genes %in% unique(c(filter(tumour_pct, Naive.T.cells >= 0.3)$genes, 
                             filter(bh_pct, Naive.T.cells >= 0.3)$genes)))

all_data.f$NKcellshighercytotoxicity <- all_data$NKcellshighercytotoxicity %>% 
  filter(genes %in% unique(c(filter(tumour_pct, NK.cells..higher.cytotoxicity. >= 0.3)$genes, 
                             filter(bh_pct, NK.cells..higher.cytotoxicity. >= 0.3)$genes)))

all_data.f$NKcellslowercytotoxicity <- all_data$NKcellslowercytotoxicity %>% 
  filter(genes %in% unique(c(filter(tumour_pct, NK.cells..lower.cytotoxicity. >= 0.3)$genes, 
                             filter(bh_pct, NK.cells..lower.cytotoxicity. >= 0.3)$genes)))

all_data.f$PlasmaBcells <- all_data$PlasmaBcells %>% 
  filter(genes %in% unique(c(filter(tumour_pct, Plasma.B.cells >= 0.3)$genes, 
                             filter(bh_pct, Plasma.B.cells >= 0.3)$genes)))

all_data.f$Proinflammatory_macrophages <- all_data$Proinflammatory_macrophages %>% 
  filter(genes %in% unique(c(filter(tumour_pct, Pro.inflammatory.macrophages >= 0.3)$genes, 
                             filter(bh_pct, Pro.inflammatory.macrophages >= 0.3)$genes)))

# extract DEGs from filtered dataset
# empty lists
sig_data.f <- list()
sig_genes.f <- list()
sig_genes.up <- list()
sig_genes.do <- list()

# extract shared genes
for (i in c(1:length(all_data.f))) {
  sig_data.f[[i]] <- all_data.f[[i]] %>% 
    filter(abs(log2FoldChange) > 1 & padj <= 0.05)
  names(sig_data.f)[[i]] <- names(all_data.f)[[i]]
  
  sig_genes.f[[i]] <- sig_data.f[[i]]$genes
  names(sig_genes.f)[[i]] <- names(sig_data.f)[[i]]
  
  sig_genes.up[[i]] <- sig_data.f[[i]] %>% 
    filter(log2FoldChange > 1) %>% 
    pull(genes)
  names(sig_genes.up)[[i]] <- names(sig_data.f)[[i]]
  
  sig_genes.do[[i]] <- sig_data.f[[i]] %>% 
    filter(log2FoldChange < 1) %>% 
    pull(genes)
  names(sig_genes.do)[[i]] <- names(sig_data.f)[[i]]
}

#estimate common genes
comp_df <- data.frame(gene = all_data[[1]]$genes, count = 0, pctg = 0)
comp_df.up <- data.frame(gene = all_data[[1]]$genes, count = 0, pctg = 0)
comp_df.do <- data.frame(gene = all_data[[1]]$genes, count = 0, pctg = 0)

all_degs_names <- unname(do.call(c, sig_genes.f))
all_degs_up <- unname(do.call(c, sig_genes.up))
all_degs_do <- unname(do.call(c, sig_genes.do))

for (i in c(1:nrow(comp_df))) {
  comp_df[i,"count"] <- sum(all_degs_names == comp_df[i,"gene"])
  comp_df[i, "pctg"] <- comp_df[i,"count"]/length(all_data)
  
  comp_df.up[i,"count"] <- sum(all_degs_up == comp_df.up[i,"gene"])
  comp_df.up[i, "pctg"] <- comp_df.up[i,"count"]/length(all_data)
  
  comp_df.do[i,"count"] <- sum(all_degs_do == comp_df.do[i,"gene"])
  comp_df.do[i, "pctg"] <- comp_df.do[i,"count"]/length(all_data)
}


# filter for genes shared at least between 2 cell types (i.e. > 1)
comp_df2 <- filter(comp_df, count >1) %>% 
  mutate(all_genes = "All genes") %>% 
  mutate(highlight = if_else(pctg>.5, gene, NA))

comp_df.up2 <- filter(comp_df.up, count >1) %>% 
  mutate(all_genes = "All genes") %>%
  mutate(updown = "Up-regulated") %>% 
  mutate(highlight = if_else(pctg>.5, gene, NA))

comp_df.do2 <- filter(comp_df.do, count >1) %>% 
  mutate(all_genes = "All genes") %>%
  mutate(updown = "Down-regulated") %>% 
  mutate(highlight = if_else(pctg>.5, gene, NA))

comp_df3 <- rbind(comp_df.up2, comp_df.do2)

# plot histogram
ggplot(comp_df2, aes(x=count)) + 
  geom_histogram(binwidth=1) +
  stat_bin(aes(y=..count.., label=..count..), geom="text", vjust=-.5, binwidth=1) 

#plot dotplot - all genes
ggplot(comp_df3, aes(x=updown, y=count, color = updown)) +
  geom_jitter(position = position_jitter(width = 0.3, height = 0.3, seed = 1), alpha=0.6) +
  geom_text_repel(
    aes(label = highlight),
    seed = 42,
    size = 3,
    min.segment.length = 0,
    box.padding = 0.5,
    max.overlaps = Inf,
    arrow = arrow(length = unit(0.010, "npc")),
    color = "grey30",
    position = position_jitter(width = 0.3, height = 0.3, seed = 1)) +
  scale_color_manual(values = c("Down-regulated" = "#4393c3", "Up-regulated" = "#d6604d"))+
  theme_bw() +
  theme(panel.grid=element_blank(), legend.position = "none") +
  scale_y_continuous(breaks = seq(2,13, by = 1)) +
  geom_hline(yintercept = 7.5, linetype=3) +
  labs(x="", y="Cell types sharing", title="Shared DEGs")

# shared genes to be removed
genes_to_remove <- comp_df2$gene[!is.na(comp_df2$highlight)]

# perform GO enrichment on BP REMOVING SHARED GENES
BP_results_clean_30 <- list()

for (i in c(1:length(all_data))) {
  cat(paste0("Running ", i, " of ", length(all_data), "... \n"))
  tryCatch({
    temp <- compareCluster(genes~group,
                           data = filter(sig_data.f[[i]], !genes %in% genes_to_remove), 
                           universe = all_data[[i]]$genes,
                           fun = "enrichGO",
                           OrgDb = org.Hs.eg.db,
                           keyType = 'SYMBOL',
                           ont = "BP",
                           pAdjustMethod = "BH")
    BP_results_clean_30[[i]] <- temp
    names(BP_results_clean_30)[[i]] <- names(all_data)[[i]]
  }, error=function(e){cat("ERROR :",names(all_data)[i], conditionMessage(e), "\n")})
}
beepr::beep()

# enrichr on REACTOME
REAC_DB<-msigdbr::msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CP:REACTOME") %>% dplyr::select(gs_name, human_gene_symbol)

REAC_results_tumour <- list()
REAC_results_BH <- list()

for (i in c(1:length(sig_data.f))) {
  cat(paste0("Running ", i, " of ", length(all_data), "... \n"))
  tryCatch({
    temp <- enricher(
      gene = filter(sig_data.f[[i]], !genes %in% genes_to_remove & log2FoldChange >= 1)$genes,
      pvalueCutoff = 0.05,
      universe = all_data[[i]]$genes,
      minGSSize = 5,
      qvalueCutoff = 0.2,
      TERM2GENE = REAC_DB)
    REAC_results_tumour[[i]] <- temp
    names(REAC_results_tumour)[[i]] <- names(sig_data.f)[[i]]
  }, error=function(e){cat("ERROR :",names(sig_data.f)[i], " TUMOUR ", conditionMessage(e), "\n")})
  
  
  tryCatch({
    temp <- enricher(
      gene = filter(sig_data.f[[i]], !genes %in% genes_to_remove & log2FoldChange <= -1)$genes,
      pvalueCutoff = 0.05,
      universe = all_data[[i]]$genes,
      minGSSize = 5,
      qvalueCutoff = 0.2,
      TERM2GENE = REAC_DB)
    REAC_results_BH[[i]] <- temp
    names(REAC_results_BH)[[i]] <- names(sig_data.f)[[i]]
  }, error=function(e){cat("ERROR :",names(sig_data.f)[i], " B+H ", conditionMessage(e), "\n")})
}


##### Plot selected GO in jitterplot #####
# AT2
plot_selection <- c("response to hypoxia", "oxidative phosphorylation", "canonical glycolysis", "pyruvate metabolic process", "REACTOME_CELLULAR_RESPONSE_TO_HYPOXIA",
                    "REACTOME_TP53_REGULATES_METABOLIC_GENES", "REACTOME_THE_CITRIC_ACID_TCA_CYCLE_AND_RESPIRATORY_ELECTRON_TRANSPORT", "REACTOME_GLYCOLYSIS")

plot_temp_1 <- BP_results_clean_30$AT2_cells@compareClusterResult %>% 
  mutate(highlight = if_else(Description %in% plot_selection, Description, NA)) %>% 
  filter(group == "tumour") %>% 
  mutate(p.adjust_new = -log10(p.adjust)) %>% 
  select(p.adjust_new, highlight) %>% 
  mutate(path = "GO:BP")

plot_temp_2 <- REAC_results_tumour$AT2_cells@result %>% 
  mutate(highlight = if_else(Description %in% plot_selection, Description, NA)) %>% 
  filter(p.adjust <= 0.05) %>% 
  mutate(p.adjust_new = -log10(p.adjust)) %>% 
  select(p.adjust_new, highlight) %>% 
  mutate(path = "REACTOME")

plot_temp <- rbind(plot_temp_1, plot_temp_2)

ggplot(plot_temp, aes(x=path, y=p.adjust_new, color=path)) +
  geom_jitter(position = position_jitter(width = 0.35, seed = 1), alpha=0.6, size=2) +
  geom_text_repel(
    aes(label = highlight),
    seed = 42,
    size = 3,
    min.segment.length = 0,
    box.padding = 0.5,
    max.overlaps = Inf,
    arrow = arrow(length = unit(0.010, "npc")),
    color = "grey30",
    position = position_jitter(width = 0.35, seed = 1)) +
  theme_bw() +
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank())+
  labs(title="AT2 cells", y="log(adj.p)", x=NULL) +
  scale_color_brewer(palette = "Set2") +
  coord_flip()

# Macrophages
plot_selection <- c("cholesterol efflux", "plasma lipoprotein particle organization", "lipid transport", "negative regulation of immune system process", 
                    "antigen processing and presentation", "phagocytosis", "regulation of endocytosis", "regulation of lipid transport", "fatty acid biosynthetic process")
plot_temp_1 <- BP_results_clean_30$Antiinflammatory_macrophages@compareClusterResult %>% 
  mutate(highlight = if_else(Description %in% plot_selection, Description, NA)) %>% 
  filter(group == "tumour") %>% 
  mutate(p.adjust_new = -log10(p.adjust)) %>% 
  select(p.adjust_new, highlight) %>% 
  mutate(cell = "AI_Mac")

plot_temp_2 <- BP_results_clean_30$Antiinflammatory_alveolar_macrophages@compareClusterResult %>% 
  mutate(highlight = if_else(Description %in% plot_selection, Description, NA)) %>% 
  filter(group == "tumour") %>% 
  mutate(p.adjust_new = -log10(p.adjust)) %>% 
  select(p.adjust_new, highlight) %>% 
  mutate(cell = "Alveolar_Mac")

plot_temp <- rbind(plot_temp_1, plot_temp_2)


ggplot(plot_temp, aes(x=cell, y=p.adjust_new, color=cell)) +
  geom_jitter(position = position_jitter(width = 0.35, seed = 1), alpha=0.6, size=2) +
  geom_text_repel(
    aes(label = highlight),
    seed = 42,
    size = 3,
    min.segment.length = 0,
    box.padding = 0.5,
    max.overlaps = Inf,
    arrow = arrow(length = unit(0.010, "npc")),
    color = "grey30",
    position = position_jitter(width = 0.35, seed = 1)) +
  theme_bw() +
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank())+
  labs(title="Tumour macrophages", y="log(adj.p)", x=NULL) +
  scale_color_brewer(palette = "Set2") +
  coord_flip()


##### Volcano plots #####

EnhancedVolcano(all_data.f$Antiinflammatory_alveolar_macrophages,
                lab = all_data.f$Antiinflammatory_alveolar_macrophages$genes,
                title = "Anti-inflammatory alveolar MF",
                selectLab = c("ABCA1", "APOE", "APOC1", "SPP1", "TREM2"),
                x = "log2FoldChange",
                y = "padj", 
                drawConnectors = T,
                lengthConnectors = unit(0.01, "npc"),
                pCutoff = 0.05,
                col = c("grey30", "grey30", "grey30", "red2"),
                subtitle = NULL,
                caption = NULL,
                legendPosition = 'none')


##### sessionInfo #####
# > sessionInfo()
# R version 4.0.2 (2020-06-22)
# Platform: x86_64-apple-darwin17.0 (64-bit)
# Running under: OS X Snow Leopard 12.6.9
# 
# Matrix products: default
# LAPACK: /Library/Frameworks/R.framework/Versions/4.0/Resources/lib/libRlapack.dylib
# 
# locale:
# [1] en_GB.UTF-8/en_GB.UTF-8/en_GB.UTF-8/C/en_GB.UTF-8/en_GB.UTF-8
# 
# attached base packages:
# [1] parallel  stats4    stats     graphics  grDevices utils     datasets  methods   base     
# 
# other attached packages:
# [1] lubridate_1.9.2                         forcats_1.0.0                           stringr_1.5.0                          
# [4] dplyr_1.1.2                             purrr_1.0.1                             readr_2.1.4                            
# [7] tidyr_1.3.0                             tibble_3.2.1                            tidyverse_2.0.0                        
# [10] pheatmap_1.0.12                         clusterProfiler_3.18.1                  EnhancedVolcano_1.8.0                  
# [13] ggrepel_0.9.3                           ggplot2_3.4.2                           Homo.sapiens_1.3.1                     
# [16] TxDb.Hsapiens.UCSC.hg19.knownGene_3.2.2 org.Hs.eg.db_3.12.0                     GO.db_3.12.1                           
# [19] OrganismDbi_1.32.0                      GenomicFeatures_1.42.3                  GenomicRanges_1.42.0                   
# [22] GenomeInfoDb_1.26.7                     AnnotationDbi_1.52.0                    IRanges_2.24.1                         
# [25] S4Vectors_0.28.1                        Biobase_2.50.0                          BiocGenerics_0.36.1                    
# 
# loaded via a namespace (and not attached):
# [1] shadowtext_0.1.2            fastmatch_1.1-3             BiocFileCache_1.14.0        plyr_1.8.8                  igraph_1.5.0               
# [6] splines_4.0.2               BiocParallel_1.24.1         digest_0.6.29               yulab.utils_0.0.6           GOSemSim_2.16.1            
# [11] viridis_0.6.3               fansi_1.0.4                 magrittr_2.0.3              memoise_2.0.1               tzdb_0.4.0                 
# [16] Biostrings_2.58.0           graphlayouts_1.0.0          extrafont_0.19              matrixStats_1.0.0           extrafontdb_1.0            
# [21] timechange_0.2.0            askpass_1.1                 beepr_1.3                   enrichplot_1.10.2           prettyunits_1.1.1          
# [26] colorspace_2.1-0            blob_1.2.4                  rappdirs_0.3.3              crayon_1.5.2                RCurl_1.98-1.12            
# [31] graph_1.68.0                scatterpie_0.1.8            glue_1.6.2                  polyclip_1.10-4             gtable_0.3.3               
# [36] zlibbioc_1.36.0             XVector_0.30.0              DelayedArray_0.16.3         proj4_1.0-11                Rttf2pt1_1.3.12            
# [41] maps_3.4.1                  scales_1.2.1                DOSE_3.16.0                 msigdbr_7.5.1               DBI_1.1.3                  
# [46] Rcpp_1.0.11                 viridisLite_0.4.2           progress_1.2.2              bit_4.0.5                   httr_1.4.6                 
# [51] fgsea_1.16.0                RColorBrewer_1.1-3          pkgconfig_2.0.3             XML_3.99-0.14               farver_2.1.1               
# [56] dbplyr_2.3.2                utf8_1.2.3                  tidyselect_1.2.0            rlang_1.1.1                 reshape2_1.4.4             
# [61] munsell_0.5.0               tools_4.0.2                 cachem_1.0.6                downloader_0.4              cli_3.6.1                  
# [66] generics_0.1.3              RSQLite_2.3.1               audio_0.1-10                fastmap_1.1.1               babelgene_22.9             
# [71] bit64_4.0.5                 tidygraph_1.2.3             ggraph_2.1.0                RBGL_1.66.0                 ash_1.0-15                 
# [76] ggrastr_1.0.2               DO.db_2.9                   xml2_1.3.3                  biomaRt_2.46.3              compiler_4.0.2             
# [81] rstudioapi_0.14             beeswarm_0.4.0              curl_4.3.2                  tweenr_2.0.2                stringi_1.7.12             
# [86] ggalt_0.4.0                 lattice_0.21-8              Matrix_1.5-4.1              vctrs_0.6.3                 pillar_1.9.0               
# [91] lifecycle_1.0.3             BiocManager_1.30.21         data.table_1.14.8           cowplot_1.1.1               bitops_1.0-7               
# [96] rtracklayer_1.50.0          qvalue_2.22.0               R6_2.5.1                    KernSmooth_2.23-21          gridExtra_2.3              
# [101] vipor_0.4.5                 MASS_7.3-60                 SummarizedExperiment_1.20.0 openssl_2.0.6               withr_2.5.0                
# [106] GenomicAlignments_1.26.0    Rsamtools_2.6.0             GenomeInfoDbData_1.2.4      hms_1.1.3                   grid_4.0.2                 
# [111] ggfun_0.0.7                 rvcheck_0.2.1               MatrixGenerics_1.2.1        ggforce_0.4.1               ggbeeswarm_0.7.2 
