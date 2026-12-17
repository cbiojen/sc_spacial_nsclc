# Ported from R_pipeline/Cell_count_SFig1_plot.R: hard-coded paths replaced; logic unchanged.
# Run from the scrna/ folder:  SC_RES=<results/scrna> Rscript R/Cell_count_SFig1_plot.R
RES  <- Sys.getenv("SC_RES",  "results/scrna")
META <- Sys.getenv("SC_META", "metadata")
dir.create(file.path(RES, "_FIGURES/STable_2"), recursive = TRUE, showWarnings = FALSE)

library(tidyverse)

tumour <- read.csv(file.path(RES, "_FIGURES/STable_2/STab2_tumour.csv"), header = 1)
bh <- read.csv(file.path(RES, "_FIGURES/STable_2/STab2_BH.csv"), header = 1)

#sums cell types from different sorting in the same patient
tumour2 <- tumour %>% 
  select(-Sorting, -CellRanger) %>% 
  group_by(Patient) %>% 
  summarise_all(sum) %>% 
  mutate(Sample = "tumour")

bh2 <- bh %>% 
  select(-Sorting, -CellRanger) %>% 
  group_by(Patient) %>% 
  summarise_all(sum) %>% 
  mutate(Sample = "bh")

# define broades annotations
stroma <- c("AT2.cells","Cycling.AT2.cells","Ciliated.epithelial.cells","Activated.adventitial.fibroblasts","Lymphatic.endothelial.cells","Fibroblasts",
            "Cycling.epithelial.cells","Atypical.epithelial.cells","Transitioning.epithelial.cells", "Club.cells")

immature <- c("Immature.myeloid.cells",  "Odd.immature.cells")

CAMLs <- c("CAMLs")

Pro_Mf <- c("Pro.inflammatory.macrophages")

Anti_Mf <- c("Anti.inflammatory.alveolar.macrophages", "Anti.inflammatory.macrophages", "STAB1..anti.inflammatory.macrophages", "Cycling.anti.inflammatory.macrophages", 
             "Cycling.anti.inflammatory.alveolar.macrophages")

mast <- c("Mast.cells", "Cycling.mast.cells")

DCs <- c("cDC2", "mo.DC2", "pDCs", "Cycling.mo.DC2", "Cycling.cDC2") 

NKs <- c("NK.cells..higher.cytotoxicity.", "NK.cells..lower.cytotoxicity.")

Tcells <- c("Cycling.T.cells", "Cycling.exhausted.cytotoxic.T.cells", "Cycling.cytotoxic.T.cells", "Cytotoxic.T.cells", "Exhausted.cytotoxic.T.cells", "Naive.T.cells", 
            "Downregulated.T.cells", "Tregs", "Exhausted.T.cells", "Gamma.delta.T.cells")

Bcells <- c("B.cells", "Plasma.B.cells", "Cycling.plasma.B.cells", "Downregulated.B.cells", "TNF..B.cells", "LYZ..B.cells", "Immature.plasma.B.cells", "NKB.cells")

# color set from "Set3" to match order in Figure 1 
my_cols <- c(Anti_inflammatory_Mf = "#b3de69",
             Bcells = "#fccde5",
             DCs = "#fdb462",
             Immature = "#fb8072",
             Mast_cells = "#80b1d3",
             NKs = "#8dd3c7",
             Pro_inflammatory_Mf = "#bebada",
             Stroma = "#bc80bd",
             Tcells = "#d9d9d9",
             CAMLs = "#ffffb3")

# re-arrange patients
pat_order <- c("Patient 1", "Patient 2", "Patient 3", "Patient 4", "Patient 5", "Patient 6", "Patient 7", "Patient 8", "Patient 9", "Patient 10", "Patient 11", "Patient 12",
               "Patient 13", "Patient 14", "Patient 15", "Patient 16", "Patient 17", "Patient 18", "Patient 19", "Patient 20", "Patient 21", "Patient 22", "Patient 23",
               "Patient 24", "Donor 1", "Donor 2")

pat_order.tum <- c("Patient 1", "Patient 2", "Patient 3", "Patient 4", "Patient 5", "Patient 6", "Patient 7", "Patient 8", "Patient 9", "Patient 10", "Patient 11", "Patient 12",
                   "Patient 13", "Patient 14", "Patient 15", "Patient 16", "Patient 17", "Patient 18", "Patient 19", "Patient 20", "Patient 21", "Patient 22", "Patient 23",
                   "Patient 24")


# calculate percentages of cell in each cluster by patient
all_proportions_bh <- bh2 %>%
  select(-Sample) %>% 
  pivot_longer(cols = (!Patient), names_to = "Cell_type", values_to = "Cell_count") %>% 
  mutate(cell_group = case_when(Cell_type %in% stroma ~ "Stroma",
                                Cell_type %in% immature ~ "Immature",
                                Cell_type %in% CAMLs ~"CAMLs",
                                Cell_type %in% Pro_Mf ~ "Pro_inflammatory_Mf",
                                Cell_type %in% Anti_Mf ~ "Anti_inflammatory_Mf",
                                Cell_type %in% mast ~ "Mast_cells",
                                Cell_type %in% DCs ~ "DCs",
                                Cell_type %in% NKs ~ "NKs",
                                Cell_type %in% Bcells ~ "Bcells",
                                Cell_type %in% Tcells ~ "Tcells")) %>% 
  group_by(Patient, cell_group) %>%
  summarise(sum_group_patient = sum(Cell_count)) %>% 
  group_by(Patient) %>% 
  mutate(tot_patient = sum(sum_group_patient)) %>% 
  ungroup() %>% 
  mutate(pct_patient = sum_group_patient/tot_patient*100)


all_proportions_tum <- tumour2 %>%
  select(-Sample) %>% 
  pivot_longer(cols = (!Patient), names_to = "Cell_type", values_to = "Cell_count") %>% 
  mutate(cell_group = case_when(Cell_type %in% stroma ~ "Stroma",
                                Cell_type %in% immature ~ "Immature",
                                Cell_type %in% CAMLs ~"CAMLs",
                                Cell_type %in% Pro_Mf ~ "Pro_inflammatory_Mf",
                                Cell_type %in% Anti_Mf ~ "Anti_inflammatory_Mf",
                                Cell_type %in% mast ~ "Mast_cells",
                                Cell_type %in% DCs ~ "DCs",
                                Cell_type %in% NKs ~ "NKs",
                                Cell_type %in% Bcells ~ "Bcells",
                                Cell_type %in% Tcells ~ "Tcells")) %>% 
  group_by(Patient, cell_group) %>%
  summarise(sum_group_patient = sum(Cell_count)) %>% 
  group_by(Patient) %>% 
  mutate(tot_patient = sum(sum_group_patient)) %>% 
  ungroup() %>% 
  mutate(pct_patient = sum_group_patient/tot_patient*100)

# plots Supplementry Figure
ggplot(all_proportions_bh, aes(x = Patient, y=sum_group_patient, fill=cell_group)) +
  geom_bar(stat = "identity", position = "fill") +
  scale_fill_manual(values = my_cols) +
  scale_x_discrete(limits = rev(pat_order)) +
  coord_flip() +
  theme_classic() +
  labs(title="Background + Healthy", x="", y="Broad cell proportion")

ggplot(all_proportions_tum, aes(x = Patient, y=sum_group_patient, fill=cell_group)) +
  geom_bar(stat = "identity", position = "fill") +
  scale_fill_manual(values = my_cols) +
  scale_x_discrete(limits = rev(pat_order.tum)) +
  coord_flip() +
  theme_classic() +
  labs(title="Tumour", x="", y="Broad cell proportion")


# number of cells in each broad cluster (info in text)
# number of cells in each cluster
cellcount_tum <- tumour2 %>%
  select(-Sample) %>% 
  pivot_longer(cols = (!Patient), names_to = "Cell_type", values_to = "Cell_count") %>% 
  mutate(cell_group = case_when(Cell_type %in% stroma ~ "Stroma",
                                Cell_type %in% immature ~ "Immature",
                                Cell_type %in% CAMLs ~"CAMLs",
                                Cell_type %in% Pro_Mf ~ "Pro_inflammatory_Mf",
                                Cell_type %in% Anti_Mf ~ "Anti_inflammatory_Mf",
                                Cell_type %in% mast ~ "Mast_cells",
                                Cell_type %in% DCs ~ "DCs",
                                Cell_type %in% NKs ~ "NKs",
                                Cell_type %in% Bcells ~ "Bcells",
                                Cell_type %in% Tcells ~ "Tcells")) %>% 
  group_by(Cell_type) %>%
  summarise(sum_cluster = sum(Cell_count)) 

cellcount_bh <- bh2 %>%
  select(-Sample) %>% 
  pivot_longer(cols = (!Patient), names_to = "Cell_type", values_to = "Cell_count") %>% 
  mutate(cell_group = case_when(Cell_type %in% stroma ~ "Stroma",
                                Cell_type %in% immature ~ "Immature",
                                Cell_type %in% CAMLs ~"CAMLs",
                                Cell_type %in% Pro_Mf ~ "Pro_inflammatory_Mf",
                                Cell_type %in% Anti_Mf ~ "Anti_inflammatory_Mf",
                                Cell_type %in% mast ~ "Mast_cells",
                                Cell_type %in% DCs ~ "DCs",
                                Cell_type %in% NKs ~ "NKs",
                                Cell_type %in% Bcells ~ "Bcells",
                                Cell_type %in% Tcells ~ "Tcells")) %>% 
  group_by(Cell_type) %>%
  summarise(sum_cluster = sum(Cell_count)) 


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
# [1] rstudioapi_0.14  magrittr_2.0.3   hms_1.1.3        tidyselect_1.2.0 munsell_0.5.0    timechange_0.2.0 colorspace_2.1-0 R6_2.5.1        
# [9] rlang_1.1.1      fansi_1.0.4      tools_4.0.2      grid_4.0.2       gtable_0.3.3     utf8_1.2.3       cli_3.6.1        withr_2.5.0     
# [17] lifecycle_1.0.3  tzdb_0.4.0       vctrs_0.6.3      glue_1.6.2       stringi_1.7.12   compiler_4.0.2   pillar_1.9.0     generics_0.1.3  
# [25] scales_1.2.1     pkgconfig_2.0.3
