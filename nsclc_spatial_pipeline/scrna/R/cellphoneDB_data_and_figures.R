# Ported from R_pipeline/cellphoneDB_data_and_figures.R: hard-coded paths replaced; logic unchanged.
# Run from the scrna/ folder:  SC_RES=<results/scrna> Rscript R/cellphoneDB_data_and_figures.R
RES  <- Sys.getenv("SC_RES",  "results/scrna")
META <- Sys.getenv("SC_META", "metadata")
dir.create(file.path(RES, "CellPhoneDB/NONintegrated_220901"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(RES, "CellPhoneDB/NONintegrated_220901/output"), recursive = TRUE, showWarnings = FALSE)

# load essential libraries
library(Vennerable)
library(circlize)
library(reshape2)
library(ggsankey)
library(ggalluvial)
library(ggvenn)
library(RColorBrewer)
library(tidyverse)
library(ComplexHeatmap)


# define function to reorder LR or cell pairs
swap_pair <- function(df, cell_1 = cell_1, cell_2 = cell_2, Ligand = Ligand, Receptor = Receptor, pair=c("cells", "LR")) {
  if (pair == "cells") {
    for (i in c(1:nrow(df))) {
      if (df$cell_1[i] > df$cell_2[i]) {
        temp <- df$cell_1[i]
        df$cell_1[i] <- df$cell_2[i]
        df$cell_2[i] <- temp
        temp <- df$Ligand[i]
        df$Ligand[i] <- df$Receptor[i]
        df$Receptor[i] <- temp
      }
    }
    return(df)
  }
  else if (pair == "LR") {
    for (i in c(1:nrow(df))) {
      if (df$Ligand[i] > df$Receptor[i]) {
        temp <- df$Ligand[i]
        df$Ligand[i] <- df$Receptor[i]
        df$Receptor[i] <- temp
        temp <- df$cell_1[i]
        df$cell_1[i] <- df$cell_2[i]
        df$cell_2[i] <- temp
      }
    }
    return(df)
  }
  else {stop("Specify a correct pair to swap.")}
}

##### combined tumour dataset #####

## Import data and cleanup

# Import datasets from Zaira's analysis
healthy <- read.csv(file.path(RES, "CellPhoneDB/NONintegrated_220901/Healthy_CellPhoneDB_original_stratified50_filtered_pairs.csv"), row.names = 1)
tumour <- read.csv(file.path(RES, "CellPhoneDB/NONintegrated_220901/Tumour_CellPhoneDB_original_stratified50_filtered_pairs.csv"), row.names = 1)
background <- read.csv(file.path(RES, "CellPhoneDB/NONintegrated_220901/Background_CellPhoneDB_original_stratified50_filtered_pairs.csv"), row.names = 1)

# NB there is a problem with "ACVR_1B2B receptor_INHBA" which has a double "_" -> need to rename it
tumour[tumour$L.R.pair == "ACVR_1B2B receptor_INHBA", "L.R.pair"] <- "ACVR1B2B receptor_INHBA"
background[background$L.R.pair == "ACVR_1B2B receptor_INHBA", "L.R.pair"] <- "ACVR1B2B receptor_INHBA"
healthy[healthy$L.R.pair == "ACVR_1B2B receptor_INHBA", "L.R.pair"] <- "ACVR1B2B receptor_INHBA"

# split cell type and LR
tumour_split <- tumour %>% 
  separate(col=Cell.group, into = c("cell_1", "cell_2"), sep = "\\|") %>% 
  separate(col=L.R.pair, into = c("Ligand", "Receptor"), sep = "_", extra = "merge")

background_split <- background %>% 
  separate(col=Cell.group, into = c("cell_1", "cell_2"), sep = "\\|") %>% 
  separate(col=L.R.pair, into = c("Ligand", "Receptor"), sep = "_", extra = "merge")

healthy_split <- healthy %>% 
  separate(col=Cell.group, into = c("cell_1", "cell_2"), sep = "\\|") %>% 
  separate(col=L.R.pair, into = c("Ligand", "Receptor"), sep = "_", extra = "merge")


# some pairs can exist in different sets just swapped (cellA_cellB L_R or cellB_cellA R_L) -  they are the same but considered different
# reorder LR alphabetically - if the LR is swapped, swap also the cell pair
# store the LR pair in a new variable (useful for later filtering)
tumour_split <- swap_pair(tumour_split, pair = "LR") %>% 
  mutate(LR_PAIR = paste0(Ligand, "_", Receptor))

background_split <- swap_pair(background_split, pair = "LR") %>% 
  mutate(LR_PAIR = paste0(Ligand, "_", Receptor))

healthy_split <- swap_pair(healthy_split, pair = "LR") %>% 
  mutate(LR_PAIR = paste0(Ligand, "_", Receptor))


# reorder cell pairs alphabetically - if the pair is swapped, swap also the LR pair
# store the full cell_cell*Ligand_Receptor pair in a new variable
# remove duplicated PAIRS
tumour_split <- swap_pair(tumour_split, pair = "cells") %>% 
  mutate(PAIR = paste0(cell_1, "_", cell_2, "*", Ligand, "_", Receptor)) %>% 
  distinct(PAIR, .keep_all = TRUE)

background_split <- swap_pair(background_split, pair = "cells") %>% 
  mutate(PAIR = paste0(cell_1, "_", cell_2, "*", Ligand, "_", Receptor)) %>% 
  distinct(PAIR, .keep_all = TRUE)

healthy_split <- swap_pair(healthy_split, pair = "cells") %>% 
  mutate(PAIR = paste0(cell_1, "_", cell_2, "*", Ligand, "_", Receptor)) %>% 
  distinct(PAIR, .keep_all = TRUE)


## Venn plot and combined tumour results
#create named list
pair_list <- list(healthy_split$PAIR, background_split$PAIR, tumour_split$PAIR)
names(pair_list) <- c("healthy", "background", "tumour")

#create Venn object and plot w/ weight
Venn_pair <- Venn(pair_list)
ggvenn(pair_list,
       fill_color = c("#66c2a5", "#8da0cb", "#fc8d62"),
       show_percentage = F,
       stroke_size = 0.5, text_size = 6)

# save pairs tumuor- and background-only datasets
tumour_only <- tumour_split %>% 
  filter(PAIR %in% Venn_pair@IntersectionSets$`001`)

background_only <- background_split %>% 
  filter(PAIR %in% Venn_pair@IntersectionSets$`010`)

healthy_only <- healthy_split %>% 
  filter(PAIR %in% Venn_pair@IntersectionSets$`100`)

#write.csv(tumour_only, file.path(RES, "CellPhoneDB/NONintegrated_220901/output/Tumour_only.csv"))
#write.csv(background_only, file.path(RES, "CellPhoneDB/NONintegrated_220901/output/Background_only.csv"))
#write.csv(healthy_only, file.path(RES, "CellPhoneDB/NONintegrated_220901/output/Healthy_only.csv"))



##### LUAD LUSC split #####

# import data from Zaira's analysis - split LUAD and LUSC data (removed LC) before running cellphoneDB
LUAD <- read.csv(file.path(RES, "CellPhoneDB/NONintegrated_220901/LUAD_filtered_pairs.csv"))
LUSC <- read.csv(file.path(RES, "CellPhoneDB/NONintegrated_220901/LUSC_filtered_pairs.csv"))

# NB there is a problem with "ACVR_1B2B receptor_INHBA" which has a double "_" -> need to rename it
LUAD[LUAD$L.R.pair == "ACVR_1B2B receptor_INHBA", "L.R.pair"] <- "ACVR1B2B receptor_INHBA"
LUSC[LUSC$L.R.pair == "ACVR_1B2B receptor_INHBA", "L.R.pair"] <- "ACVR1B2B receptor_INHBA"

# split cell type and LR
LUAD_split <- LUAD %>% 
  separate(col=Cell.group, into = c("cell_1", "cell_2"), sep = "\\|") %>% 
  separate(col=L.R.pair, into = c("Ligand", "Receptor"), sep = "_", extra = "merge")

LUSC_split <- LUSC %>% 
  separate(col=Cell.group, into = c("cell_1", "cell_2"), sep = "\\|") %>% 
  separate(col=L.R.pair, into = c("Ligand", "Receptor"), sep = "_", extra = "merge")


# some pairs can exist in different sets just swapped (cellA_cellB L_R or cellB_cellA R_L) -  they are the same but considered different
# reorder LR alphabetically - if the LR is swapped, swap also the cell pair
# store the LR pair in a new variable (useful for later filtering)
LUAD_split <- swap_pair(LUAD_split, pair = "LR") %>% 
  mutate(LR_PAIR = paste0(Ligand, "_", Receptor))

LUSC_split <- swap_pair(LUSC_split, pair = "LR") %>% 
  mutate(LR_PAIR = paste0(Ligand, "_", Receptor))

# reorder cell pairs alphabetically - if the pair is swapped, swap also the LR pair
# store the full cell_cell*Ligand_Receptor pair in a new variable
# remove duplicated PAIRS
LUAD_split <- swap_pair(LUAD_split, pair = "cells") %>% 
  mutate(PAIR = paste0(cell_1, "_", cell_2, "*", Ligand, "_", Receptor)) %>% 
  distinct(PAIR, .keep_all = TRUE)

LUSC_split <- swap_pair(LUSC_split, pair = "cells") %>% 
  mutate(PAIR = paste0(cell_1, "_", cell_2, "*", Ligand, "_", Receptor)) %>% 
  distinct(PAIR, .keep_all = TRUE)

## Venn plot and split tumour results - use backgound and healthy results to filter out non-tumour data
# make lists with full pairs or with LR_pairs on LUAD/LUSC-specific datasets and common background 
LUAD_LUSC_list.f <- list(LUAD = LUAD_split$PAIR, LUSC = LUSC_split$PAIR, background = background_split$PAIR, healthy = healthy_split$PAIR)

# build Venn object
Venn_LUAD_LUSC.f <- Venn(LUAD_LUSC_list.f)

# plot Venn diagrams
ggvenn(LUAD_LUSC_list.f,
       fill_color = c("#d95f02", "#1b9e77", "#b3b3b3", "#a6cee3"),
       show_percentage = F,
       stroke_size = 0.5, text_size = 6)

# extract and save LUAD-specific, LUSC-specific and LUAD+LUSC common results
LUAD_split.f <- LUAD_split %>% 
  filter(PAIR %in% Venn_LUAD_LUSC.f@IntersectionSets$`1000`)

LUSC_split.f <- LUSC_split %>% 
  filter(PAIR %in% Venn_LUAD_LUSC.f@IntersectionSets$`0100`)

common_split.f <- LUAD_split %>% 
  filter(PAIR %in% Venn_LUAD_LUSC.f@IntersectionSets$`1100`)

#write.csv(LUAD_split.f, file.path(RES, "CellPhoneDB/NONintegrated_220901/output/LUAD_only.csv"))
#write.csv(LUSC_split.f, file.path(RES, "CellPhoneDB/NONintegrated_220901/output/LUSC_only.csv"))
#write.csv(common_split.f, file.path(RES, "CellPhoneDB/NONintegrated_220901/output/common_only.csv"))


##### Plots #####

## ICI plot
# define curated ICI pairs
ICI = c("HAVCR2_LGALS9", "NECTIN2_TIGIT", "CD86_CTLA4", "CD80_CTLA4", "CD96_NECTIN1", "CD226_NECTIN2", "NECTIN3_TIGIT")

# subset each DF
LUAD_ex <- LUAD_split %>% 
  filter(PAIR %in% Venn_LUAD_LUSC.f@IntersectionSets$`1000`) %>% 
  filter(LR_PAIR %in% ICI) %>% 
  swap_pair(pair = "LR")%>% 
  mutate(col = "LUAD")

LUSC_ex <- LUSC_split %>% 
  filter(PAIR %in% Venn_LUAD_LUSC.f@IntersectionSets$`0100`) %>% 
  filter(LR_PAIR %in% ICI) %>% 
  swap_pair(pair = "LR") %>% 
  mutate(col = "LUSC")

common_ex <- LUAD_split %>% 
  filter(PAIR %in% Venn_LUAD_LUSC.f@IntersectionSets$`1100`) %>% 
  filter(LR_PAIR %in% ICI) %>%
  swap_pair(pair = "LR") %>% 
  mutate(col = "common")

# merge data
all_ex <- rbind(LUAD_ex, LUSC_ex, common_ex) %>% mutate(simple_conn = 1)

# Swap lympho-related and myelo-related
for (i in c(1:nrow(all_ex))) {
  if (all_ex$Receptor[i] %in% c("HAVCR2", "TIGIT", "CTLA4", "CD96", "CD226")) {
    temp <- all_ex$Ligand[i]
    all_ex$Ligand[i] <- all_ex$Receptor[i]
    all_ex$Receptor[i] <- temp
    temp <- all_ex$cell_1[i]
    all_ex$cell_1[i] <- all_ex$cell_2[i]
    all_ex$cell_2[i] <- temp
  }
}

# plot Sankey
ggplot(all_ex, aes(y = simple_conn, axis1 = cell_1, axis2 = Ligand, axis3 = Receptor, axis4 = cell_2)) +
  geom_alluvium(aes(fill = col), width = 0, reverse = T) +
  scale_fill_manual(values = c("#7570b3", "#d95f02", "#1b9e77")) +
  geom_stratum(width = 1/12, reverse = T, fill = "#f0f0f0")+
  geom_text(stat = "stratum", aes(label = after_stat(stratum)), reverse = T) +
  scale_x_continuous(breaks = 1:4, labels = c("cell_1", "Ligand", "Receptor", "cell_2")) +
  ggtitle("Curated ICI") +
  theme_void()


## VEGF plot
# define curated VEGF pairs
VEGF = c("FLT1_VEGFA", "FLT1_VEGFB", "NRP1_VEGFA", "NRP2_VEGFA", "NRP1_VEGFB", "NRP2_VEGFB", "KDR_VEGFA")

# subset each DF
LUAD_ex <- LUAD_split %>% 
  filter(PAIR %in% Venn_LUAD_LUSC.f@IntersectionSets$`1000`) %>% 
  filter(LR_PAIR %in% VEGF) %>% 
  swap_pair(pair = "LR") %>% 
  mutate(col = "LUAD")

LUSC_ex <- LUSC_split %>% 
  filter(PAIR %in% Venn_LUAD_LUSC.f@IntersectionSets$`0100`) %>% 
  filter(LR_PAIR %in% VEGF) %>% 
  swap_pair(pair = "LR") %>% 
  mutate(col = "LUSC")

common_ex <- LUAD_split %>% 
  filter(PAIR %in% Venn_LUAD_LUSC.f@IntersectionSets$`1100`) %>% 
  filter(LR_PAIR %in% VEGF) %>%
  swap_pair(pair = "LR") %>% 
  mutate(col = "common")

# merge data
all_ex <- rbind(LUAD_ex, LUSC_ex, common_ex) %>% mutate(simple_conn = 1)

# Swap lympho-related and myelo-related
for (i in c(1:nrow(all_ex))) {
  if (all_ex$Receptor[i] %in% c("VEGFA", "VEGFB")) {
    temp <- all_ex$Ligand[i]
    all_ex$Ligand[i] <- all_ex$Receptor[i]
    all_ex$Receptor[i] <- temp
    temp <- all_ex$cell_1[i]
    all_ex$cell_1[i] <- all_ex$cell_2[i]
    all_ex$cell_2[i] <- temp
  }
}

# plot Sankey
ggplot(all_ex, aes(y = simple_conn, axis1 = cell_1, axis2 = Ligand, axis3 = Receptor, axis4 = cell_2)) +
  geom_alluvium(aes(fill = col), width = 0, reverse = T) +
  scale_fill_manual(values = c("#7570b3", "#d95f02", "#1b9e77")) +
  geom_stratum(width = 1/12, reverse = T, fill = "#f0f0f0")+
  geom_text(stat = "stratum", aes(label = after_stat(stratum)), reverse = T) +
  scale_x_continuous(breaks = 1:4, labels = c("cell_1", "Ligand", "Receptor", "cell_2")) +
  ggtitle("VEGF") +
  theme_void()


## EGFR plot
# define curated VEGF pairs
EGFR = c('EGFR_EREG', "AREG_EGFR", 'EGFR_HBEGF', 'EGFR_MIF')

# subset each DF
LUAD_ex <- LUAD_split %>% 
  filter(PAIR %in% Venn_LUAD_LUSC.f@IntersectionSets$`1000`) %>% 
  filter(LR_PAIR %in% EGFR) %>% 
  swap_pair(pair = "LR") %>% 
  mutate(col = "LUAD")

LUSC_ex <- LUSC_split %>% 
  filter(PAIR %in% Venn_LUAD_LUSC.f@IntersectionSets$`0100`) %>% 
  filter(LR_PAIR %in% EGFR) %>% 
  swap_pair(pair = "LR") %>% 
  mutate(col = "LUSC")

common_ex <- LUAD_split %>% 
  filter(PAIR %in% Venn_LUAD_LUSC.f@IntersectionSets$`1100`) %>% 
  filter(LR_PAIR %in% EGFR) %>%
  swap_pair(pair = "LR") %>% 
  mutate(col = "common")

# merge data
all_ex <- rbind(LUAD_ex, LUSC_ex, common_ex) %>% mutate(simple_conn = 1)

# Swap lympho-related and myelo-related
for (i in c(1:nrow(all_ex))) {
  if (all_ex$Receptor[i] %in% c("EREG", "AREG", "MIF", "HBEGF")) {
    temp <- all_ex$Ligand[i]
    all_ex$Ligand[i] <- all_ex$Receptor[i]
    all_ex$Receptor[i] <- temp
    temp <- all_ex$cell_1[i]
    all_ex$cell_1[i] <- all_ex$cell_2[i]
    all_ex$cell_2[i] <- temp
  }
}

# plot Sankey
ggplot(all_ex, aes(y = simple_conn, axis1 = cell_1, axis2 = Ligand, axis3 = Receptor, axis4 = cell_2)) +
  geom_alluvium(aes(fill = col), width = 0, reverse = T) +
  scale_fill_manual(values = c("#7570b3", "#d95f02", "#1b9e77")) +
  geom_stratum(width = 1/12, reverse = T, fill = "#f0f0f0")+
  geom_text(stat = "stratum", aes(label = after_stat(stratum)), reverse = T) +
  scale_x_continuous(breaks = 1:4, labels = c("cell_1", "Ligand", "Receptor", "cell_2")) +
  ggtitle("EGFR") +
  theme_void()


## TLS plot
# define curated VEGF pairs
TLS = c('CD40_CD40LG', 'CD2_CD58', 'CD28_CD86', 'CCL21_CCR7', 'TNFRSF13B_TNFSF13B', 'TNFRSF13C_TNFSF13B')

# subset each DF
LUAD_ex <- LUAD_split %>% 
  filter(PAIR %in% Venn_LUAD_LUSC.f@IntersectionSets$`1000`) %>% 
  filter(LR_PAIR %in% TLS) %>% 
  swap_pair(pair = "LR") %>% 
  mutate(col = "LUAD")

LUSC_ex <- LUSC_split %>% 
  filter(PAIR %in% Venn_LUAD_LUSC.f@IntersectionSets$`0100`) %>% 
  filter(LR_PAIR %in% TLS) %>% 
  swap_pair(pair = "LR") %>% 
  mutate(col = "LUSC")

common_ex <- LUAD_split %>% 
  filter(PAIR %in% Venn_LUAD_LUSC.f@IntersectionSets$`1100`) %>% 
  filter(LR_PAIR %in% TLS) %>%
  swap_pair(pair = "LR") %>% 
  mutate(col = "common")

# merge data
all_ex <- rbind(LUAD_ex, LUSC_ex, common_ex) %>% mutate(simple_conn = 1)

# Swap lympho-related and myelo-related
for (i in c(1:nrow(all_ex))) {
  if (all_ex$Receptor[i] %in% c("CD40", "CD58", "CD86", "CCL21", "TNFSF13B")) {
    temp <- all_ex$Ligand[i]
    all_ex$Ligand[i] <- all_ex$Receptor[i]
    all_ex$Receptor[i] <- temp
    temp <- all_ex$cell_1[i]
    all_ex$cell_1[i] <- all_ex$cell_2[i]
    all_ex$cell_2[i] <- temp
  }
}

# plot Sankey
ggplot(all_ex, aes(y = simple_conn, axis1 = cell_1, axis2 = Ligand, axis3 = Receptor, axis4 = cell_2)) +
  geom_alluvium(aes(fill = col), width = 0, reverse = T) +
  scale_fill_manual(values = c("#7570b3", "#d95f02", "#1b9e77")) +
  geom_stratum(width = 1/12, reverse = T, fill = "#f0f0f0")+
  geom_text(stat = "stratum", aes(label = after_stat(stratum)), reverse = T) +
  scale_x_continuous(breaks = 1:4, labels = c("cell_1", "Ligand", "Receptor", "cell_2")) +
  ggtitle("TLS") +
  theme_void()


##### HM interactions #####
# define broad cell types
stroma <- c("AT2 cells","Cycling AT2 cells","Ciliated epithelial cells","Activated adventitial fibroblasts","Lymphatic endothelial cells","Fibroblasts",
            "Cycling epithelial cells","Atypical epithelial cells","Transitioning epithelial cells", "Club cells")

immature <- c("Immature myeloid cells",  "Odd immature cells")

CAMLs <- c("CAMLs")

Pro_Mf <- c("Pro-inflammatory macrophages")

Anti_Mf <- c("Anti-inflammatory alveolar macrophages", "Anti-inflammatory macrophages", "STAB1+ anti-inflammatory macrophages", "Cycling anti-inflammatory macrophages", 
             "Cycling anti-inflammatory alveolar macrophages")

mast <- c("Mast cells", "Cycling mast cells", "Cycling mo-DC2", "Cycling cDC2")

DCs <- c("cDC2", "mo-DC2", "pDCs") 

NKs <- c("NK cells (higher cytotoxicity)", "NK cells (lower cytotoxicity)")

Tcells <- c("Cycling T cells", "Cycling exhausted cytotoxic T cells", "Cycling cytotoxic T cells", "Cytotoxic T cells", "Exhausted cytotoxic T cells", "Naive T cells", 
            "Downregulated T cells", "Tregs", "Exhausted T cells", "Gamma delta T cells")

Bcells <- c("B cells", "Plasma B cells", "Cycling plasma B cells", "Downregulated B cells", "TNF+ B cells", "LYZ+ B cells", "Immature plasma B cells", "NKB cells")

# assign global cell types
LUAD_split_red <- LUAD_split %>% 
  mutate(cell_1_R = case_when(cell_1 %in% stroma ~ "Non-immune",
                              cell_1 %in% immature ~ "Immature",
                              cell_1 %in% CAMLs ~"CAMLs",
                              cell_1 %in% Pro_Mf ~ "Pro_inflammatory_Mf",
                              cell_1 %in% Anti_Mf ~ "Anti_inflammatory_Mf",
                              cell_1 %in% mast ~ "Mast_cells",
                              cell_1 %in% DCs ~ "DCs",
                              cell_1 %in% NKs ~ "NKs",
                              cell_1 %in% Bcells ~ "Bcells",
                              cell_1 %in% Tcells ~ "Tcells")) %>% 
  mutate(cell_2_R = case_when(cell_2 %in% stroma ~ "Non-immune",
                              cell_2 %in% immature ~ "Immature",
                              cell_2 %in% CAMLs ~"CAMLs",
                              cell_2 %in% Pro_Mf ~ "Pro_inflammatory_Mf",
                              cell_2 %in% Anti_Mf ~ "Anti_inflammatory_Mf",
                              cell_2 %in% mast ~ "Mast_cells",
                              cell_2 %in% DCs ~ "DCs",
                              cell_2 %in% NKs ~ "NKs",
                              cell_2 %in% Bcells ~ "Bcells",
                              cell_2 %in% Tcells ~ "Tcells"))

LUSC_split_red <- LUSC_split %>% 
  mutate(cell_1_R = case_when(cell_1 %in% stroma ~ "Non-immune",
                              cell_1 %in% immature ~ "Immature",
                              cell_1 %in% CAMLs ~"CAMLs",
                              cell_1 %in% Pro_Mf ~ "Pro_inflammatory_Mf",
                              cell_1 %in% Anti_Mf ~ "Anti_inflammatory_Mf",
                              cell_1 %in% mast ~ "Mast_cells",
                              cell_1 %in% DCs ~ "DCs",
                              cell_1 %in% NKs ~ "NKs",
                              cell_1 %in% Bcells ~ "Bcells",
                              cell_1 %in% Tcells ~ "Tcells")) %>% 
  mutate(cell_2_R = case_when(cell_2 %in% stroma ~ "Non-immune",
                              cell_2 %in% immature ~ "Immature",
                              cell_2 %in% CAMLs ~"CAMLs",
                              cell_2 %in% Pro_Mf ~ "Pro_inflammatory_Mf",
                              cell_2 %in% Anti_Mf ~ "Anti_inflammatory_Mf",
                              cell_2 %in% mast ~ "Mast_cells",
                              cell_2 %in% DCs ~ "DCs",
                              cell_2 %in% NKs ~ "NKs",
                              cell_2 %in% Bcells ~ "Bcells",
                              cell_2 %in% Tcells ~ "Tcells"))

# rerun count
cell_red <- c("Non-immune", "Immature", "CAMLs", "Pro_inflammatory_Mf", "Anti_inflammatory_Mf", "Mast_cells", "DCs", "NKs", "Bcells", "Tcells")

LUAD_count.red <- matrix(nrow = 10, ncol = 10)
colnames(LUAD_count.red) <- cell_red
rownames(LUAD_count.red) <- cell_red

for (i in c(1:length(cell_red))) {
  cell <- cell_red[i]
  temp <- LUAD_split_red %>% filter(cell_1_R == cell | cell_2_R == cell)
  for (k in c(1:length(cell_red))) {
    cell_k <- cell_red[k]
    if (cell == cell_k) {
      LUAD_count.red[i,k] <- sum(temp$cell_2_R == cell_k & temp$cell_1_R == cell_k)
    } else { 
      LUAD_count.red[i,k] <- sum(temp$cell_2_R == cell_k | temp$cell_1_R == cell_k)
    }
  }
}

LUSC_count.red <- matrix(nrow = 10, ncol = 10)
colnames(LUSC_count.red) <- cell_red
rownames(LUSC_count.red) <- cell_red

for (i in c(1:length(cell_red))) {  
  cell <- cell_red[i]
  temp <- LUSC_split_red %>% filter(cell_1_R == cell | cell_2_R == cell)
  for (k in c(1:length(cell_red))) {
    cell_k <- cell_red[k]
    if (cell == cell_k) {
      LUSC_count.red[i,k] <- sum(temp$cell_2_R == cell_k & temp$cell_1_R == cell_k)
    } else {
      LUSC_count.red[i,k] <- sum(temp$cell_2_R == cell_k | temp$cell_1_R == cell_k)
    }
  }
}

col_fun2 = circlize::colorRamp2(c(0,100,200,30,400,500,600,700), colors = viridis::viridis(8))

a <- Heatmap(LUAD_count.red, 
             col = col_fun2,
             width = unit(5, "cm"), height = unit(5, "cm"), 
             name = "LUAD",
             cluster_columns = F,
             cluster_rows = T,
             column_title = "LUAD")
b <- Heatmap(LUSC_count.red, 
             col = col_fun2,
             width = unit(5, "cm"), height = unit(5, "cm"), 
             name = "LUSC",
             cluster_columns =  F,
             cluster_rows = T,
             column_title = "LUSC")
draw(a + b)



# Export data for OTAR partners
#write.csv(tumour_split, file.path(RES, "CellPhoneDB/NONintegrated_220901/output/Tumour_combined_preprocessed.csv"))
#write.csv(background_split, file.path(RES, "CellPhoneDB/NONintegrated_220901/output/Background_preprocessed.csv"))
#write.csv(healthy_split, file.path(RES, "CellPhoneDB/NONintegrated_220901/output/Healthy_preprocessed.csv"))
#write.csv(LUAD_split, file.path(RES, "CellPhoneDB/NONintegrated_220901/output/LUAD_preprocessed.csv"))
#write.csv(LUSC_split, file.path(RES, "CellPhoneDB/NONintegrated_220901/output/LUSC_preprocessed.csv"))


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
# [1] grid      stats     graphics  grDevices utils     datasets  methods   base     
# 
# other attached packages:
# [1] ComplexHeatmap_2.15.4 RColorBrewer_1.1-3    ggvenn_0.1.10         ggalluvial_0.12.5     ggsankey_0.0.99999    reshape2_1.4.4       
# [7] circlize_0.4.15       Vennerable_3.1.0.9000 lubridate_1.9.2       forcats_1.0.0         stringr_1.5.0         dplyr_1.1.2          
# [13] purrr_1.0.1           readr_2.1.4           tidyr_1.3.0           tibble_3.2.1          ggplot2_3.4.2         tidyverse_2.0.0      
# 
# loaded via a namespace (and not attached):
# [1] shape_1.4.6         GetoptLong_1.0.5    tidyselect_1.2.0    lattice_0.21-8      colorspace_2.1-0    vctrs_0.6.3         generics_0.1.3     
# [8] stats4_4.0.2        viridisLite_0.4.2   utf8_1.2.3          RBGL_1.66.0         rlang_1.1.1         pillar_1.9.0        glue_1.6.2         
# [15] withr_2.5.0         BiocGenerics_0.36.1 matrixStats_1.0.0   foreach_1.5.2       lifecycle_1.0.3     plyr_1.8.8          munsell_0.5.0      
# [22] gtable_0.3.3        GlobalOptions_0.1.2 codetools_0.2-19    IRanges_2.24.1      tzdb_0.4.0          doParallel_1.0.17   parallel_4.0.2     
# [29] fansi_1.0.4         Rcpp_1.0.11         scales_1.2.1        S4Vectors_0.28.1    graph_1.68.0        gridExtra_2.3       rjson_0.2.21       
# [36] hms_1.1.3           png_0.1-8           digest_0.6.29       stringi_1.7.12      clue_0.3-60         cli_3.6.1           tools_4.0.2        
# [43] magrittr_2.0.3      cluster_2.1.3       crayon_1.5.2        pkgconfig_2.0.3     timechange_0.2.0    rstudioapi_0.14     viridis_0.6.3      
# [50] iterators_1.0.14    R6_2.5.1            compiler_4.0.2   
