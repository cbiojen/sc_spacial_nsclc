# Ported from R_pipeline/Downsampling_iteration.R: hard-coded paths replaced; logic unchanged.
# Run from the scrna/ folder:  SC_RES=<results/scrna> Rscript R/Downsampling_iteration.R
RES  <- Sys.getenv("SC_RES",  "results/scrna")
META <- Sys.getenv("SC_META", "metadata")
dir.create(file.path(RES, "DEA/DEG_pseudobulk_Manos/Downsampling_1/Intratumour"), recursive = TRUE, showWarnings = FALSE)

library(readxl)
library(tidyverse)
library(cowplot)

# function to plot running median plot with marginal distribution
marginal_distribution <- function(x, var, color) {
  ggplot(x, aes(.data[[var]])) +
    #geom_histogram(bins = 30, alpha = 0.4, position = "identity") +
    geom_density(alpha = 0.4, size = 0.1, fill=color, color=color) +
    guides(fill = "none") +
    theme_void() +
    theme(plot.margin = margin())
}


# import data- each iteration is in the sheet of an xlsx file
all_data <- list()

for (i in c(1:100)) {
  all_data[[i]] <- read_xlsx(path = file.path(RES, "DEA/DEG_pseudobulk_Manos/Downsampling_1/Intratumour/pandas_multiple_Cluster1_Cancer_CAMLsvsSTAB1_AIM.xlsx"), 
                             sheet = i) %>% 
    rename(gene = ...1)
}

# all significant genes
sig_genes <- read.csv(file.path(RES, "DEA/DEG_pseudobulk_Manos/Downsampling_1/Intratumour/Cluster101iter_Cancer_AlveolarM_Vs_STAB1.csv"), header = T) %>% rename(gene=X)


# select specific gene(s) to be plotted, add index for each iteration, then merge all lists in single DF
genetoplot <- list()

for (i in c(1:100)) {
  genetoplot[[i]] <- filter(all_data[[i]], gene == "SELENOP") %>% mutate(iter = i)    
  }

genetoplot <- bind_rows(genetoplot)

# add running median for log2FC and padj
genetoplot$lfc_med_run <- NA
genetoplot$padj_med_run <- NA

for (i in c(1:100)) {
  genetoplot$lfc_med_run[i] <- median(genetoplot$log2FoldChange[c(1:i)])
  genetoplot$padj_med_run[i] <- median(genetoplot$padj[c(1:i)])
}

# use this to plot running median, single data points and distribution curve
# build plot running lcf and adjp
lfc_plot <- ggplot(genetoplot, aes(x=iter, y=lfc_med_run)) + 
  geom_point(aes(x=iter, y=log2FoldChange), color="gray50", size=1, pch=1) +
  geom_line(color="#d8b365", linewidth=1) + 
  labs(title = paste0(genetoplot$gene), x="Downsampling iterations", y="Median LFC") + 
  geom_hline(yintercept = -1, linetype = 'dotted', size = 1) + # edit value for positive/negatice lfc
  theme_bw()

padj_plot <- ggplot(genetoplot, aes(x=iter, y=padj_med_run)) + 
  geom_point(aes(x=iter, y=padj), color="gray50", size=1, pch=1) +
  geom_line(color="#5ab4ac", linewidth=1) + 
  labs(title = paste0(genetoplot$gene), x="Downsampling iterations", y="Median adj.p") + 
  geom_hline(yintercept = 0.05, linetype = 'dotted', size = 1) +
  theme_bw()

# build disrtibution plot
lfc_y_dist <- marginal_distribution(genetoplot, "log2FoldChange", color="#d8b365") +
  coord_flip()

padj_y_dist <- marginal_distribution(genetoplot, "padj", color="#5ab4ac") +
  coord_flip()

# align plots
aligned_lfc <- align_plots(lfc_y_dist, lfc_plot, align = "h")[[1]]
aligned_padj <- align_plots(padj_y_dist, padj_plot, align = "h")[[1]]

# plot
plot_grid(lfc_plot,
  aligned_lfc,
  padj_plot,
  aligned_padj,
  ncol = 4,
  nrow = 1,
  rel_heights = c(1),
  rel_widths = c(1, 0.2))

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
# [1] cowplot_1.1.1   lubridate_1.9.2 forcats_1.0.0   stringr_1.5.0   dplyr_1.1.2     purrr_1.0.1     readr_2.1.4     tidyr_1.3.0     tibble_3.2.1   
# [10] ggplot2_3.4.2   tidyverse_2.0.0 readxl_1.4.2   
# 
# loaded via a namespace (and not attached):
# [1] rstudioapi_0.14  magrittr_2.0.3   hms_1.1.3        tidyselect_1.2.0 munsell_0.5.0    timechange_0.2.0 colorspace_2.1-0 R6_2.5.1        
# [9] rlang_1.1.1      fansi_1.0.4      tools_4.0.2      grid_4.0.2       gtable_0.3.3     utf8_1.2.3       cli_3.6.1        withr_2.5.0     
# [17] lifecycle_1.0.3  tzdb_0.4.0       vctrs_0.6.3      glue_1.6.2       stringi_1.7.12   compiler_4.0.2   pillar_1.9.0     cellranger_1.1.0
# [25] generics_0.1.3   scales_1.2.1     pkgconfig_2.0.3 
