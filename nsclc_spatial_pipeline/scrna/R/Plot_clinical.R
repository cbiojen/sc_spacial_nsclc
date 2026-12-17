# Ported from R_pipeline/Plot_clinical.R: hard-coded paths replaced; logic unchanged.
# Run from the scrna/ folder:  SC_RES=<results/scrna> Rscript R/Plot_clinical.R
RES  <- Sys.getenv("SC_RES",  "results/scrna")
META <- Sys.getenv("SC_META", "metadata")

library(tidyverse)

clinical <- read.csv(file.path(META, "Clinical_figure_data.csv"), header = T)

jitter <- position_jitter(width = 0.3, height = 0.3)

ggplot(clinical, aes(x=Cancer.broad, y=Stage_broad)) +
  geom_jitter(aes(fill=Sex, shape=Sample, colour=Sex), size=4, width = 0.35, height = 0.35) +
  scale_shape_manual(values = c(21, 23, 24)) +
  scale_color_manual(values = c("#af8dc3", "#7fbf7b")) +
  scale_fill_manual(values = c("#af8dc3", "#7fbf7b")) +
  theme_linedraw() +
  theme(panel.grid.major =  element_blank())+
  geom_vline(xintercept = c(1.5, 2.5, 3.5), color="gray", linetype = 2)+
  geom_hline(yintercept = c(1.5, 2.5, 3.5, 4.5), color="gray", linetype = 2)

# NB the symbol for SC+SPAT was changed in illustrator to a star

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
# [1] lubridate_1.9.2 forcats_1.0.0   stringr_1.5.0   dplyr_1.1.2     purrr_1.0.1     readr_2.1.4     tidyr_1.3.0     tibble_3.2.1    ggplot2_3.4.2  
# [10] tidyverse_2.0.0
# 
# loaded via a namespace (and not attached):
# [1] rstudioapi_0.14  magrittr_2.0.3   hms_1.1.3        tidyselect_1.2.0 munsell_0.5.0    cowplot_1.1.1    timechange_0.2.0 colorspace_2.1-0
# [9] R6_2.5.1         rlang_1.1.1      fansi_1.0.4      tools_4.0.2      grid_4.0.2       gtable_0.3.3     utf8_1.2.3       cli_3.6.1       
# [17] withr_2.5.0      lifecycle_1.0.3  tzdb_0.4.0       vctrs_0.6.3      glue_1.6.2       stringi_1.7.12   compiler_4.0.2   pillar_1.9.0    
# [25] generics_0.1.3   scales_1.2.1     pkgconfig_2.0.3 