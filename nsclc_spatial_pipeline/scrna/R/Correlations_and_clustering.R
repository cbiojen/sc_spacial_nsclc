# Ported from R_pipeline/Correlations_and_clustering.R: hard-coded paths replaced; logic unchanged.
# Run from the scrna/ folder:  SC_RES=<results/scrna> Rscript R/Correlations_and_clustering.R
RES  <- Sys.getenv("SC_RES",  "results/scrna")
META <- Sys.getenv("SC_META", "metadata")
dir.create(file.path(RES, "_FIGURES/STable_2"), recursive = TRUE, showWarnings = FALSE)

library(tidyverse)
library(corrplot)
library(RColorBrewer)
library(pheatmap)

tumour <- read.csv(file.path(RES, "_FIGURES/STable_2/STab2_tumour.csv"), header = 1)
meta <- read.csv(file.path(META, "Clinical_metadata_tumour_RNA.csv"), header = 1)

##### correlation immune cells #####

# select only immune cells and calculate percentage of each cell type per patient
tumour_imm <- tumour %>% 
  filter(Sorting == "CD235a-") %>% 
  select(-AT2.cells, -Transitioning.epithelial.cells, -Atypical.epithelial.cells, -Ciliated.epithelial.cells, -Activated.adventitial.fibroblasts, 
         -Lymphatic.endothelial.cells, -Fibroblasts, -Cycling.epithelial.cells, -Cycling.AT2.cells, -Sorting, -CellRanger) %>% 
  group_by(Patient) %>% 
  summarise_all(sum) %>% 
  mutate(total = rowSums(across(where(is.numeric))), across(where(is.numeric), ~./total * 100, .names = 'per_{.col}')) %>% 
  select(Patient, starts_with("per_"), -per_total)

# select only non-immune cells and calculate percentage of each cell type per patient
tumour_stroma <- tumour %>% 
  filter(Sorting == "CD235a-" & Patient != "Patient 16") %>% 
  select(Patient, AT2.cells, Transitioning.epithelial.cells, Atypical.epithelial.cells, Ciliated.epithelial.cells, Activated.adventitial.fibroblasts, 
         Lymphatic.endothelial.cells, Fibroblasts, Cycling.epithelial.cells, Cycling.AT2.cells) %>% 
  group_by(Patient) %>% 
  summarise_all(sum) %>% 
  mutate(total = rowSums(across(where(is.numeric))), across(where(is.numeric), ~./total * 100, .names = 'per_{.col}')) %>% 
  select(Patient, starts_with("per_"), -per_total)


### Pearson correlation - immune cells
# calculate correlation and statistics
corr_imm <- cor(tumour_imm[,-1])
pmat_imm <- cor.mtest(tumour_imm[,-1])

# define color palette
my_col <- colorRampPalette(rev(brewer.pal(7, "RdBu")))

# plot
corrplot(corr_imm, p.mat = pmat_imm$p, method = 'color', diag = T, type = 'full',
         sig.level = c(0.001, 0.01, 0.05), pch.cex = 0.7, 
         insig = 'label_sig',  order = 'hclust', tl.col="black", tl.cex = 0.7, col=my_col(200))


##### Patient clustering #####

# select relevant metadata
hm_metadata <- meta %>% 
  select(Patient, Cancer.broad, Sex, Broad.stage) %>% 
  column_to_rownames("Patient")

# define heatmap annotation colors
ann_colors = list(
  Cancer.broad = c(LUAD = "#fc8d62", LUSC = "#66c2a5", LC = "grey"),
  Sex = c(Female="#e78ac3", Male="#a6d854"),
  Broad.stage = c(T1 = "#fee5d9", T2 = "#fcae91", T3 = "#fb6a4a", T4 = "#cb181d")
)

# cluster immune cells
pheatmap(column_to_rownames(tumour_imm, "Patient"), 
         annotation_row = hm_metadata,
         color = hcl.colors(50, "BluYl"),
         cellwidth = 10,
         cellheight = 10,
         annotation_colors = ann_colors,
         border_color = NA)

# cluster non-immune cells
pheatmap(column_to_rownames(tumour_stroma, "Patient"), 
         annotation_row = hm_metadata,
         color = hcl.colors(50, "BluYl"),
         cellwidth = 10,
         cellheight = 10,
         annotation_colors = ann_colors,
         border_color = NA)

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
# [1] stats     graphics  grDevices utils     datasets  methods   base     
# 
# other attached packages:
# [1] pheatmap_1.0.12    RColorBrewer_1.1-3 corrplot_0.92      lubridate_1.9.2    forcats_1.0.0      stringr_1.5.0      dplyr_1.1.2       
# [8] purrr_1.0.1        readr_2.1.4        tidyr_1.3.0        tibble_3.2.1       ggplot2_3.4.2      tidyverse_2.0.0   
# 
# loaded via a namespace (and not attached):
# [1] rstudioapi_0.14  magrittr_2.0.3   hms_1.1.3        tidyselect_1.2.0 munsell_0.5.0    timechange_0.2.0 colorspace_2.1-0 R6_2.5.1        
# [9] rlang_1.1.1      fansi_1.0.4      tools_4.0.2      grid_4.0.2       gtable_0.3.3     utf8_1.2.3       cli_3.6.1        withr_2.5.0     
# [17] lifecycle_1.0.3  tzdb_0.4.0       vctrs_0.6.3      glue_1.6.2       stringi_1.7.12   compiler_4.0.2   pillar_1.9.0     generics_0.1.3  
# [25] scales_1.2.1     pkgconfig_2.0.3 