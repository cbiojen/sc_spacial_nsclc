# Ported from R_pipeline/Foetal_macs_signature.R: hard-coded paths replaced; logic unchanged.
# Run from the scrna/ folder:  SC_RES=<results/scrna> Rscript R/Foetal_macs_signature.R
RES  <- Sys.getenv("SC_RES",  "results/scrna")
META <- Sys.getenv("SC_META", "metadata")
dir.create(file.path(RES, "Fetal_Macs"), recursive = TRUE, showWarnings = FALSE)

library(Seurat)
library(SeuratDisk)
library(RColorBrewer)
library(tidyverse)

##### Foetal lung dataset #####
# convert h5ad file to Seurat h5
Convert(file.path(RES, "Fetal_Macs/C2filtered.h5ad"), dest = "h5seurat", overwrite = TRUE)

# import Seurat h5
lung_m <- LoadH5Seurat(file.path(RES, "Fetal_Macs/C2filtered.h5seurat"))

# use new_celltype as annotation levels (original manuscript annotations)
Idents(lung_m) <- lung_m$new_celltype

# plot UMAP
DimPlot(object = lung_m, pt.size = 0.5, reduction = "umap", group.by = "new_celltype")

# define gene list and calculate score
STAB_sign <- list(c("ADAM28","ADORA3","C3","ENPP2","EPB41L2","F13A1","FCGBP","FOLR2","GPR34","IL2RA","MERTK","OLFML2B","OLFML3",
                    "PLD4","SDC3","SELENOP","SLC40A1","ST6GAL1","STAB1","USP53"))

AM_sign <- list(c('AC026369.3', 'ACO1', 'ACOT7', 'ACP5', 'AKR1C3', 'ALDH1A1', 'AMIGO2', 'APOC1', 'APOE', 'AQP3', 'ARRDC4', 'CCL18', 'CD52', 'CD9', 'CES1', 
                  'COLEC12', 'CSTB', 'CTSD', 'CYP27A1', 'FABP3', 'FABP4', 'FABP5', 'FAM89A', 'FDX1', 'FN1', 'FTL', 'GCHFR', 'GLDN', 'GPNMB', 'HPGD', 
                  'HSD3B7', 'IGFBP2', 'LGALS3', 'LIPA', 'LPL', 'LTA4H', 'MARCO', 'MCEMP1', 'MGST1', 'MLPH', 'MME', 'NCEH1', 'NUPR1', 'PCOLCE2', 'PDLIM1', 
                  'PHLDA3', 'PPARG', 'PPIC', 'RBP4', 'RMDN3', 'S100A13', 'SCCPDH', 'SCD', 'SNTB1', 'UBASH3B', 'VAT1', 'VSIG4'))

lung_m <- AddModuleScore(object = lung_m, features = STAB_sign, name = "STAB1_score")
lung_m <- AddModuleScore(object = lung_m, features = AM_sign, name = "AM_score", search = T)

## cell number in clusters
cellno_lung <- as.data.frame(table(lung_m$new_celltype))

# calculate % and plot
cellno_lung %>% 
  filter(Var1 %in% c("APOE+ MΦ1","APOE+ MΦ2","CX3CR1+ MΦ","CXCL9+ MΦ","SPP1+ MΦ")) %>% 
  mutate(tot=sum(Freq)) %>% 
  group_by(Var1) %>% 
  mutate(pct=Freq/tot*100) %>% 
  ggplot(., aes(x=reorder(Var1, pct), y=pct, fill=Var1)) + 
  geom_bar(stat = "identity") + 
  geom_text(aes(label=Freq), hjust=-0.2) +
  theme_bw(base_size = 14) + 
  ylim(c(0,100)) +
  coord_flip()


## plot score on UMAP
# STAB1 signature
FeaturePlot(object = lung_m, features = "STAB1_score1", pt.size = 0.5, label = F, order = T, reduction = "umap") + 
  scale_colour_gradientn(colours = (brewer.pal(n = 9, name = "OrRd")))

# AM signature
FeaturePlot(object = lung_m, features = "AM_score1", pt.size = 0.5, label = F, order = T, reduction = "umap") + 
  scale_colour_gradientn(colours = (brewer.pal(n = 9, name = "OrRd")))

## dotplot genes
DotPlot(lung_m, features = STAB_sign[[1]], group.by = "new_celltype", scale = F, scale.max = 100, scale.min = 0) + 
  scale_color_distiller(palette = "GnBu", direction = 0) +
  theme(axis.text.x=element_text(angle=45, hjust=1))

ggsave(filename = file.path(RES, "Fetal_Macs/Dotplot_STAB1_LungMac_new.pdf"), device = "pdf", height = 20, width = 22, units = "cm")

# AM signature
DotPlot(lung_m, features = AM_sign[[1]], group.by = "new_celltype", scale = F, scale.max = 100, scale.min = 0) + 
  scale_color_distiller(palette = "GnBu", direction = 0) +
  theme(axis.text.x=element_text(angle=45, hjust=1))

ggsave(filename = file.path(RES, "Fetal_Macs/Dotplot_AM_LungMac_new.pdf"), device = "pdf", height = 20, width = 40, units = "cm")

## dotplot only on Macrophages
# STAB1 signature
DotPlot(lung_m, features = STAB_sign[[1]], idents = c("APOE+ MΦ1","APOE+ MΦ2","CX3CR1+ MΦ","CXCL9+ MΦ","SPP1+ MΦ"), scale=F, scale.max = 100, scale.min = 0) + 
  scale_color_distiller(palette = "GnBu", direction = 0) +
  theme(axis.text.x=element_text(angle=45, hjust=1), legend.position = "bottom", legend.box="vertical", legend.margin=margin())

ggsave(filename = file.path(RES, "Fetal_Macs/Dotplot_STAB1_LungMac_MACS.pdf"), device = "pdf", height = 9, width = 16, units = "cm")

# AM signature
DotPlot(lung_m, features = AM_sign[[1]], idents = c("APOE+ MΦ1","APOE+ MΦ2","CX3CR1+ MΦ","CXCL9+ MΦ","SPP1+ MΦ"), scale=F, scale.max = 100, scale.min = 0) + 
  scale_color_distiller(palette = "GnBu", direction = 0) +
  theme(axis.text.x=element_text(angle=45, hjust=1), legend.position = "bottom", legend.box="vertical", legend.margin=margin())

ggsave(filename = file.path(RES, "Fetal_Macs/Dotplot_AM_LungMac_MACS.pdf"), device = "pdf", height = 9, width = 40, units = "cm")


## violinplot w/o dots
# STAB1 signature
VlnPlot(lung_m, features = "STAB1_score1", group.by = "new_celltype", pt.size = 0, raster = F, sort = 'increasing') + 
  theme(legend.position = "none") + 
  ggtitle("STAB1 signature - foetal lung myeloid cells")

ggsave(filename = file.path(RES, "Fetal_Macs/Violin_STAB1_LungMac_new.pdf"), device = "pdf", height = 13, width = 21, units = "cm")

# AM signature
VlnPlot(lung_m, features = "AM_score1", group.by = "new_celltype", pt.size = 0, raster = F, sort = 'increasing') + 
  theme(legend.position = "none") + 
  ggtitle("AM signature - foetal lung myeloid cells")

ggsave(filename = file.path(RES, "Fetal_Macs/Violin_AM_LungMac_new.pdf"), device = "pdf", height = 13, width = 21, units = "cm")

##### mo-mac verse #####

# read RDS database
momac <- readRDS(Sys.getenv("MOMAC_RDS"))

# plot UMAP
p <- DimPlot(object = momac, pt.size = 0.5, reduction = "umap", group.by = "Clusters", raster = F)
ggsave(plot = p, filename = file.path(RES, "Fetal_Macs/UMAP_momac.png"), device = "png", width = 25, height = 20, units="cm", dpi= 600)

# save current annotation and use original annotations for plots
momac[["Origin"]] <- Idents(object = momac)
Idents(momac) <- momac$Clusters

# Add STAB1 and AM signatures
momac <- AddModuleScore(object = momac, features = STAB_sign, name = "STAB1_score_RNA", assay = "RNA")
momac <- AddModuleScore(object = momac, features = AM_sign, name = "AM_score_RNA", assay = "RNA")

## violinplot score on RNA data (should not use integrated data for anything than clustering)
# STAB1 signature
VlnPlot(momac, features = "STAB1_score_RNA1", group.by = "Clusters", pt.size = 0, raster = F, sort = 'increasing') + 
  theme(legend.position = "none") + 
  ggtitle("STAB1 score RNA assay")

ggsave(filename = file.path(RES, "Fetal_Macs/Violin_STAB1_MoMac.pdf"), device = "pdf", height = 13, width = 21, units = "cm")

# AM signature
VlnPlot(momac, features = "AM_score_RNA1", group.by = "Clusters", pt.size = 0, raster = F, sort = 'increasing') + 
  theme(legend.position = "none") + 
  ggtitle("AM score RNA assay")

ggsave(filename = file.path(RES, "Fetal_Macs/Violin_AM_MoMac.pdf"), device = "pdf", height = 13, width = 21, units = "cm")

## dotplot for each gene in the signature
# STAB1 signature
DotPlot(momac, assay = "RNA", features = STAB_sign[[1]], group.by = "Clusters", scale = F, scale.max = 100, scale.min = 0) +
  scale_color_distiller(palette = "GnBu", direction = 0) +
  theme(axis.text.x=element_text(angle=45, hjust=1))

ggsave(filename = file.path(RES, "Fetal_Macs/Dotplot_RNA_MoMac.pdf"), device = "pdf", height = 13, width = 20, units = "cm")

# AM signature
DotPlot(momac, assay = "RNA", features = AM_sign[[1]], group.by = "Clusters", scale = F, scale.max = 100, scale.min = 0) +
  scale_color_distiller(palette = "GnBu", direction = 0) +
  theme(axis.text.x=element_text(angle=45, hjust=1))

ggsave(filename = file.path(RES, "Fetal_Macs/Dotplot_RNA_AM_MoMac.pdf"), device = "pdf", height = 13, width = 40, units = "cm")

## dotplot on macrophages in MoMac
# STAB1 signature
DotPlot(momac, assay = "RNA", features = STAB_sign[[1]], scale = F, scale.max = 100, scale.min = 0,
        idents = c("FTL Macrophage -17","Macrophage -7","IL4I1 Macrophage -6","HES1 Macrophage -2", "TREM2 Macrophage -3","C1Q Macrophage -16","Macrophage -11","Macrophage -13")) +
  scale_color_distiller(palette = "GnBu", direction = 0) +
  theme(axis.text.x=element_text(angle=45, hjust=1), legend.position = "bottom", legend.box="vertical", legend.margin=margin())

ggsave(filename = file.path(RES, "Fetal_Macs/Dotplot_STAB1_MoMac_MACS.pdf"), device = "pdf", height = 11, width = 18, units = "cm")

# AM signature
DotPlot(momac, assay = "RNA", features = AM_sign[[1]], scale = F, scale.max = 100, scale.min = 0,
        idents = c("FTL Macrophage -17","Macrophage -7","IL4I1 Macrophage -6","HES1 Macrophage -2", "TREM2 Macrophage -3","C1Q Macrophage -16","Macrophage -11","Macrophage -13")) +
  scale_color_distiller(palette = "GnBu", direction = 0) +
  theme(axis.text.x=element_text(angle=45, hjust=1), legend.position = "bottom", legend.box="vertical", legend.margin=margin())

ggsave(filename = file.path(RES, "Fetal_Macs/Dotplot_AM_MoMac_MACS.pdf"), device = "pdf", height = 11, width = 36, units = "cm")



##### SessionInfo #####
# >  sessionInfo()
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
# [1] stats     graphics  grDevices utils     datasets  methods   base     
# 
# other attached packages:
# [1] lubridate_1.9.2       forcats_1.0.0         stringr_1.5.0         dplyr_1.1.2           purrr_1.0.1           readr_2.1.4          
# [7] tidyr_1.3.0           tibble_3.2.1          ggplot2_3.4.2         tidyverse_2.0.0       RColorBrewer_1.1-3    SeuratDisk_0.0.0.9020
# [13] SeuratObject_4.1.3    Seurat_4.3.0.1       
# 
# loaded via a namespace (and not attached):
# [1] Rtsne_0.16             colorspace_2.1-0       deldir_1.0-6           ellipsis_0.3.2         ggridges_0.5.4         rstudioapi_0.14       
# [7] spatstat.data_3.0-1    leiden_0.4.3           listenv_0.9.0          audio_0.1-10           ggrepel_0.9.3          bit64_4.0.5           
# [13] fansi_1.0.4            codetools_0.2-19       splines_4.0.2          polyclip_1.10-4        jsonlite_1.8.0         ica_1.0-3             
# [19] cluster_2.1.3          png_0.1-8              uwot_0.1.14            shiny_1.7.4            sctransform_0.3.5      spatstat.sparse_3.0-1 
# [25] msigdbr_7.5.1          compiler_4.0.2         httr_1.4.6             Matrix_1.5-4.1         fastmap_1.1.1          lazyeval_0.2.2        
# [31] cli_3.6.1              later_1.3.1            beepr_1.3              htmltools_0.5.5        tools_4.0.2            igraph_1.5.0          
# [37] gtable_0.3.3           glue_1.6.2             RANN_2.6.1             reshape2_1.4.4         Rcpp_1.0.11            scattermore_1.2       
# [43] vctrs_0.6.3            babelgene_22.9         spatstat.explore_3.2-1 nlme_3.1-162           progressr_0.13.0       lmtest_0.9-40         
# [49] spatstat.random_3.1-5  globals_0.16.2         timechange_0.2.0       mime_0.12              miniUI_0.1.1.1         lifecycle_1.0.3       
# [55] irlba_2.3.5.1          goftest_1.2-3          future_1.32.0          MASS_7.3-60            zoo_1.8-12             scales_1.2.1          
# [61] hms_1.1.3              promises_1.2.0.1       spatstat.utils_3.0-3   parallel_4.0.2         reticulate_1.30        pbapply_1.7-0         
# [67] gridExtra_2.3          stringi_1.7.12         rlang_1.1.1            pkgconfig_2.0.3        matrixStats_1.0.0      lattice_0.21-8        
# [73] ROCR_1.0-11            tensor_1.5             patchwork_1.1.2        htmlwidgets_1.6.2      cowplot_1.1.1          bit_4.0.5             
# [79] tidyselect_1.2.0       parallelly_1.36.0      RcppAnnoy_0.0.20       plyr_1.8.8             magrittr_2.0.3         R6_2.5.1              
# [85] generics_0.1.3         withr_2.5.0            pillar_1.9.0           fitdistrplus_1.1-11    survival_3.5-5         abind_1.4-5           
# [91] sp_2.0-0               future.apply_1.11.0    crayon_1.5.2           hdf5r_1.3.5            KernSmooth_2.23-21     utf8_1.2.3            
# [97] spatstat.geom_3.2-1    plotly_4.10.2          tzdb_0.4.0             grid_4.0.2             data.table_1.14.8      digest_0.6.29         
# [103] xtable_1.8-4           httpuv_1.6.11          munsell_0.5.0          viridisLite_0.4.2 