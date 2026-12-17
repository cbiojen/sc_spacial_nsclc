# Ported from R_pipeline/DEA_Intratumour.R: hard-coded paths replaced; logic unchanged.
# Run from the scrna/ folder:  SC_RES=<results/scrna> Rscript R/DEA_Intratumour.R
RES  <- Sys.getenv("SC_RES",  "results/scrna")
META <- Sys.getenv("SC_META", "metadata")
dir.create(file.path(RES, "DEA/DEG_pseudobulk_Manos/Downsampling_1"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(RES, "DEA/DEG_pseudobulk_Manos/Downsampling_1/Intratumour"), recursive = TRUE, showWarnings = FALSE)

# load essentials
library(Homo.sapiens)
library(EnhancedVolcano)
library(clusterProfiler)
library(pheatmap)
library(Vennerable)
library(ggvenn)
library(RColorBrewer)
library(ggrepel)
library(tidyverse)

# load data - import all comparisons in a list
all_files <- list.files(path = file.path(RES, "DEA/DEG_pseudobulk_Manos/Downsampling_1/Intratumour/"), pattern = ".csv", full.names = T)

all_data <- list()

for (i in c(1:length(all_files))) {
  all_data[[i]] <- read.csv(file = all_files[i]) %>% 
    rename(genes=X) %>% 
    mutate(group = if_else(log2FoldChange > 0, 
                           str_extract_all(all_files[i], "(?<=Cancer_).+(?=_Vs_)")[[1]], 
                           str_extract_all(all_files[i], "(?<=Vs_).+(?=.csv)")[[1]]))
  names(all_data)[[i]] <- str_extract_all(all_files[i], "(?<=Cancer_).+(?=.csv)")[[1]]
}

# list of genes with non-zero counts in each cluster (Haoliang 11/11/2023) + rename X to "genes"
tumour_pct <- read.csv(file.path(RES, "DEA/DEG_pseudobulk_Manos/Downsampling_1/Tumour_genes_exp_pct.csv"), header = T) %>% rename(genes = X)

# filter DEGs on those expressed by 30% cluster
all_data.f <- list()

all_data.f$AIM_Vs_STAB1 <- all_data$AIM_Vs_STAB1 %>% 
  filter(genes %in% unique(c(filter(tumour_pct, Anti.inflammatory.macrophages >= 0.3)$genes, 
                             filter(tumour_pct, STAB1..anti.inflammatory.macrophages >= 0.3)$genes)))

all_data.f$AlveolarM_Vs_AIM <- all_data$AlveolarM_Vs_AIM %>% 
  filter(genes %in% unique(c(filter(tumour_pct, Anti.inflammatory.alveolar.macrophages >= 0.3)$genes, 
                             filter(tumour_pct, Anti.inflammatory.macrophages >= 0.3)$genes)))

all_data.f$AlveolarM_Vs_STAB1 <- all_data$AlveolarM_Vs_STAB1 %>% 
  filter(genes %in% unique(c(filter(tumour_pct, Anti.inflammatory.alveolar.macrophages >= 0.3)$genes,
                             filter(tumour_pct, STAB1..anti.inflammatory.macrophages >= 0.3)$genes)))

# extract DEGs from filtered dataset
# empty lists
sig_data.f <- list()
sig_genes.f <- list()
sig_genes.up <- list()
sig_genes.do <- list()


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

# perform GO enrichment on BP
BP_results_clean_30 <- list()

for (i in c(1:length(sig_data.f))) {
  cat(paste0("Running ", i, " of ", length(sig_data.f), "... \n"))
  tryCatch({
    temp <- compareCluster(genes~group,
                           data = sig_data.f[[i]], 
                           universe = all_data[[i]]$genes,
                           fun = "enrichGO",
                           OrgDb = org.Hs.eg.db,
                           keyType = 'SYMBOL',
                           ont = "BP",
                           pAdjustMethod = "BH")
    BP_results_clean_30[[i]] <- temp
    names(BP_results_clean_30)[[i]] <- names(sig_data.f)[[i]]
  }, error=function(e){cat("ERROR :",names(sig_data.f)[i], conditionMessage(e), "\n")})
}
beepr::beep()

# perform GO enrichment on REACTOME
REAC_DB<-msigdbr::msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CP:REACTOME") %>% dplyr::select(gs_name, human_gene_symbol)

REAC_results_up <- list()
REAC_results_do <- list()

for (i in c(1:length(sig_data.f))) {
  cat(paste0("Running ", i, " of ", length(all_data.f), "... \n"))
  tryCatch({
    temp <- enricher(
      gene = filter(sig_data.f[[i]], log2FoldChange >= 1)$genes,
      pvalueCutoff = 0.05,
      universe = all_data[[i]]$genes,
      minGSSize = 5,
      qvalueCutoff = 0.2,
      TERM2GENE = REAC_DB)
    REAC_results_up[[i]] <- temp
    names(REAC_results_up)[[i]] <- names(sig_data.f)[[i]]
  }, error=function(e){cat("ERROR :",names(sig_data.f)[i], " up ", conditionMessage(e), "\n")})
  
  
  tryCatch({
    temp <- enricher(
      gene = filter(sig_data.f[[i]], log2FoldChange <= -1)$genes,
      pvalueCutoff = 0.05,
      universe = all_data[[i]]$genes,
      minGSSize = 5,
      qvalueCutoff = 0.2,
      TERM2GENE = REAC_DB)
    REAC_results_do[[i]] <- temp
    names(REAC_results_do)[[i]] <- names(sig_data.f)[[i]]
  }, error=function(e){cat("ERROR :",names(sig_data.f)[i], " down ", conditionMessage(e), "\n")})
}
beepr::beep()


##### Plot selected GO in jitterplot #####
# Marcophages
plot_selection <- c("acute inflammatory response", "response to iron ion", "negative regulation of lymphocyte activation", "granulocyte activation", 
                    "defense response to bacterium", "sequestering of metal ion")

plot_temp_1 <- BP_results_clean_30$AIM_Vs_STAB1@compareClusterResult %>% 
  mutate(highlight = if_else(Description %in% plot_selection, Description, NA)) %>% 
  mutate(p.adjust_new = if_else(group != "STAB1", -log10(p.adjust), log10(p.adjust))) %>% 
  select(p.adjust_new, highlight) %>% 
  mutate(path = "AIM vs STAB1")

plot_temp_2 <- BP_results_clean_30$AlveolarM_Vs_STAB1@compareClusterResult %>% 
  mutate(highlight = if_else(Description %in% plot_selection, Description, NA)) %>% 
  mutate(p.adjust_new = if_else(group != "STAB1", -log10(p.adjust), log10(p.adjust))) %>% 
  select(p.adjust_new, highlight) %>% 
  mutate(path = "AlvM vs STAB1")

plot_temp <- rbind(plot_temp_1, plot_temp_2)

ggplot(plot_temp, aes(x=path, y=p.adjust_new, color=path)) +
  geom_jitter(position = position_jitter(width = 0.35, seed = 1), alpha=0.6, size=2) +
  geom_text_repel(
    aes(label = highlight),
    seed = 42,
    size = 4,
    min.segment.length = 0,
    box.padding = 0.5,
    max.overlaps = Inf,
    arrow = arrow(length = unit(0.010, "npc")),
    color = "grey30",
    position = position_jitter(width = 0.35, seed = 1)) +
  theme_bw(base_size = 15) +
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank())+
  labs(title="STAB1 GO:BP", y="log(adj.p)", x=NULL) +
  scale_color_brewer(palette = "Set2") +
  geom_hline(yintercept = 0, linetype="dashed") +
  coord_flip()



##### Volcano plots ######
EnhancedVolcano(all_data.f$AlveolarM_Vs_STAB1,
                lab = all_data.f$AlveolarM_Vs_STAB1$genes,
                title = "Alveolar MF vs STAB1+ MF",
                selectLab = c("FABP4", "MCEMP1", "PPARG", "STAB1", "GAS6", "MERTK", "F13A1", "FOLR2", 
                              "SLC40A1", "FTH1", "FTL", "SLC11A1", "SELENOP"),
                x = "log2FoldChange",
                y = "padj", 
                drawConnectors = T,
                lengthConnectors = unit(0.01, "npc"),
                pCutoff = 0.05,
                col = c("grey30", "grey30", "grey30", "red2"),
                subtitle = NULL,
                caption = NULL,
                legendPosition = 'none')


#### STAB1 signature ####
# gene list
venn_stab <- Venn(list("STAB1>AIM" = filter(sig_data.f$AIM_Vs_STAB1, log2FoldChange <= -1)$genes,
                       "STAB1>AM" = filter(sig_data.f$AlveolarM_Vs_STAB1, log2FoldChange <= -1)$genes))
STAB1_genes <- venn_stab@IntersectionSets$`11`

# gene list
venn_AM <- Venn(list('AM>STAB1' = filter(sig_data.f$AlveolarM_Vs_STAB1, log2FoldChange >= 1)$genes,
                     'AM>AIM' = filter(sig_data.f$AlveolarM_Vs_AIM, log2FoldChange >= 1)$genes))
AM_genes <- venn_AM@IntersectionSets$`11`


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
# [1] grid      parallel  stats4    stats     graphics  grDevices utils     datasets  methods   base     
# 
# other attached packages:
# [1] lubridate_1.9.2                         forcats_1.0.0                           stringr_1.5.0                          
# [4] purrr_1.0.1                             readr_2.1.4                             tidyr_1.3.0                            
# [7] tibble_3.2.1                            tidyverse_2.0.0                         RColorBrewer_1.1-3                     
# [10] ggvenn_0.1.10                           dplyr_1.1.2                             Vennerable_3.1.0.9000                  
# [13] pheatmap_1.0.12                         clusterProfiler_3.18.1                  EnhancedVolcano_1.8.0                  
# [16] ggrepel_0.9.3                           ggplot2_3.4.2                           Homo.sapiens_1.3.1                     
# [19] TxDb.Hsapiens.UCSC.hg19.knownGene_3.2.2 org.Hs.eg.db_3.12.0                     GO.db_3.12.1                           
# [22] OrganismDbi_1.32.0                      GenomicFeatures_1.42.3                  GenomicRanges_1.42.0                   
# [25] GenomeInfoDb_1.26.7                     AnnotationDbi_1.52.0                    IRanges_2.24.1                         
# [28] S4Vectors_0.28.1                        Biobase_2.50.0                          BiocGenerics_0.36.1                    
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
# [51] fgsea_1.16.0                pkgconfig_2.0.3             XML_3.99-0.14               farver_2.1.1                dbplyr_2.3.2               
# [56] utf8_1.2.3                  tidyselect_1.2.0            rlang_1.1.1                 reshape2_1.4.4              munsell_0.5.0              
# [61] tools_4.0.2                 cachem_1.0.6                downloader_0.4              cli_3.6.1                   generics_0.1.3             
# [66] RSQLite_2.3.1               audio_0.1-10                fastmap_1.1.1               babelgene_22.9              bit64_4.0.5                
# [71] tidygraph_1.2.3             ggraph_2.1.0                RBGL_1.66.0                 ash_1.0-15                  ggrastr_1.0.2              
# [76] DO.db_2.9                   xml2_1.3.3                  biomaRt_2.46.3              compiler_4.0.2              rstudioapi_0.14            
# [81] beeswarm_0.4.0              curl_4.3.2                  tweenr_2.0.2                stringi_1.7.12              ggalt_0.4.0                
# [86] lattice_0.21-8              Matrix_1.5-4.1              vctrs_0.6.3                 pillar_1.9.0                lifecycle_1.0.3            
# [91] BiocManager_1.30.21         data.table_1.14.8           cowplot_1.1.1               bitops_1.0-7                rtracklayer_1.50.0         
# [96] qvalue_2.22.0               R6_2.5.1                    KernSmooth_2.23-21          gridExtra_2.3               vipor_0.4.5                
# [101] MASS_7.3-60                 SummarizedExperiment_1.20.0 openssl_2.0.6               withr_2.5.0                 GenomicAlignments_1.26.0   
# [106] Rsamtools_2.6.0             GenomeInfoDbData_1.2.4      hms_1.1.3                   ggfun_0.0.7                 rvcheck_0.2.1              
# [111] MatrixGenerics_1.2.1        ggforce_0.4.1               ggbeeswarm_0.7.2  