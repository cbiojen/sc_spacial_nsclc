# Ported from R_pipeline/DEA_LUAD_vs_LUSC.R: hard-coded paths replaced; logic unchanged.
# Run from the scrna/ folder:  SC_RES=<results/scrna> Rscript R/DEA_LUAD_vs_LUSC.R
RES  <- Sys.getenv("SC_RES",  "results/scrna")
META <- Sys.getenv("SC_META", "metadata")
dir.create(file.path(RES, "DEA/DEG_pseudobulk_Manos/Downsampling_1/LUAD_LUSC"), recursive = TRUE, showWarnings = FALSE)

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
all_files <- list.files(file.path(RES, "DEA/DEG_pseudobulk_Manos/Downsampling_1/LUAD_LUSC"), pattern = "Cluster", full.names = T)

all_data <- list()

for (i in c(1:length(all_files))) {
  all_data[[i]] <- read.csv(file = all_files[i]) %>% 
    rename(genes=X) %>% 
    mutate(group = if_else(log2FoldChange > 0, "LUSC", "LUAD"))
  names(all_data)[[i]] <- str_extract_all(all_files[i], "(?<=iter_).+(?=_LUSC*.)")[[1]]
}

# list of genes with non-zero counts in each cluster (Haoliang 11/11/2023) + rename X to "genes"
LUAD_pct <- read_csv(file = file.path(RES, "DEA/DEG_pseudobulk_Manos/Downsampling_1/LUAD_LUSC/LUAD_genes_exp_pct_bysubtype.csv")) %>% 
  rename(genes = "...1")
LUSC_pct <- read_csv(file = file.path(RES, "DEA/DEG_pseudobulk_Manos/Downsampling_1/LUAD_LUSC/LUSC_genes_exp_pct_bysubtype.csv")) %>% 
  rename(genes = "...1")

# add % of cells expressing DEG
cells_of_int <- c("Anti-inflammatory alveolar macrophages", "Anti-inflammatory macrophages", "CAMLs", "STAB1+ anti-inflammatory macrophages")

for (i in c(1:length(all_data))) {
  temp <- select(LUAD_pct, c(genes, cells_of_int[[i]]))
  temp2 <- select(LUSC_pct, c(genes, cells_of_int[[i]]))
  all_data[[i]] <- merge(all_data[[i]], temp, by="genes") %>% rename(LUAD = 9)
  all_data[[i]] <- merge(all_data[[i]], temp2, by="genes") %>% rename(LUSC = 10)
}

# export results
write_csv(do.call(rbind, all_data), file.path(RES, "DEA/DEG_pseudobulk_Manos/Downsampling_1/LUAD_LUSC/all_results_grouped.csv"))

# filter DEGs on those expressed by 30% cluster
all_data.f <- list()

all_data.f$AM <- all_data$AntiInflammatoryAlveolarMacrophages %>% 
  filter(genes %in% unique(c(filter(LUAD_pct, `Anti-inflammatory alveolar macrophages` >= 0.3)$genes, 
                             filter(LUSC_pct, `Anti-inflammatory alveolar macrophages` >= 0.3)$genes))) %>% 
  mutate(Cell_type = "AM")

all_data.f$AIM <- all_data$AntiInflammatoryMacrophages %>% 
  filter(genes %in% unique(c(filter(LUAD_pct, `Anti-inflammatory macrophages` >= 0.3)$genes, 
                             filter(LUSC_pct, `Anti-inflammatory macrophages` >= 0.3)$genes))) %>% 
  mutate(Cell_type = "AIM")

all_data.f$CAML <- all_data$CAMLs %>% 
  filter(genes %in% unique(c(filter(LUAD_pct, `CAMLs` >= 0.3)$genes, 
                             filter(LUSC_pct, `CAMLs` >= 0.3)$genes))) %>% 
  mutate(Cell_type = "CAMLs")

all_data.f$STAB1 <- all_data$STAB1pos_AntiInflammatoryMacrophages %>% 
  filter(genes %in% unique(c(filter(LUAD_pct, `STAB1+ anti-inflammatory macrophages` >= 0.3)$genes, 
                             filter(LUSC_pct, `STAB1+ anti-inflammatory macrophages` >= 0.3)$genes))) %>% 
  mutate(Cell_type = "STAB1")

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
# [16] Biostrings_2.58.0           graphlayouts_1.0.0          extrafont_0.19              matrixStats_1.0.0           vroom_1.6.3                
# [21] extrafontdb_1.0             timechange_0.2.0            askpass_1.1                 enrichplot_1.10.2           prettyunits_1.1.1          
# [26] colorspace_2.1-0            blob_1.2.4                  rappdirs_0.3.3              crayon_1.5.2                RCurl_1.98-1.12            
# [31] graph_1.68.0                scatterpie_0.1.8            glue_1.6.2                  polyclip_1.10-4             gtable_0.3.3               
# [36] zlibbioc_1.36.0             XVector_0.30.0              DelayedArray_0.16.3         proj4_1.0-11                Rttf2pt1_1.3.12            
# [41] maps_3.4.1                  scales_1.2.1                DOSE_3.16.0                 DBI_1.1.3                   Rcpp_1.0.11                
# [46] viridisLite_0.4.2           progress_1.2.2              bit_4.0.5                   httr_1.4.6                  fgsea_1.16.0               
# [51] pkgconfig_2.0.3             XML_3.99-0.14               farver_2.1.1                dbplyr_2.3.2                utf8_1.2.3                 
# [56] tidyselect_1.2.0            rlang_1.1.1                 reshape2_1.4.4              munsell_0.5.0               tools_4.0.2                
# [61] cachem_1.0.6                downloader_0.4              cli_3.6.1                   generics_0.1.3              RSQLite_2.3.1              
# [66] fastmap_1.1.1               bit64_4.0.5                 tidygraph_1.2.3             ggraph_2.1.0                RBGL_1.66.0                
# [71] ash_1.0-15                  ggrastr_1.0.2               DO.db_2.9                   xml2_1.3.3                  biomaRt_2.46.3             
# [76] compiler_4.0.2              rstudioapi_0.14             beeswarm_0.4.0              curl_4.3.2                  tweenr_2.0.2               
# [81] stringi_1.7.12              ggalt_0.4.0                 lattice_0.21-8              Matrix_1.5-4.1              vctrs_0.6.3                
# [86] pillar_1.9.0                lifecycle_1.0.3             BiocManager_1.30.21         data.table_1.14.8           cowplot_1.1.1              
# [91] bitops_1.0-7                rtracklayer_1.50.0          qvalue_2.22.0               R6_2.5.1                    KernSmooth_2.23-21         
# [96] gridExtra_2.3               vipor_0.4.5                 MASS_7.3-60                 SummarizedExperiment_1.20.0 openssl_2.0.6              
# [101] withr_2.5.0                 GenomicAlignments_1.26.0    Rsamtools_2.6.0             GenomeInfoDbData_1.2.4      hms_1.1.3                  
# [106] ggfun_0.0.7                 rvcheck_0.2.1               MatrixGenerics_1.2.1        ggforce_0.4.1               ggbeeswarm_0.7.2 