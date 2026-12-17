library(tidyverse)

#### Visium ST ####
# import SPATIAL data - generated post QC filtration
abund <- read.csv("Documents/GitHub/lung/SpatialTranscriptomics/R_pipeline/cell_type_frequencies.csv", header = T)
metadata <- read.csv("Documents/GitHub/lung/SpatialTranscriptomics/R_pipeline/Spatial_metadata.csv", header = T)

# define broad cell categories
stroma <- c("AT2 cells", "Cycling AT2 cells", "Ciliated epithelial cells", "Activated adventitial fibroblasts", "Lymphatic endothelial cells", "Fibroblasts",
            "Cycling epithelial cells", "Atypical epithelial cells", "Transitioning epithelial cells", "Club cells")
immature <- c("Immature myeloid cells", "Odd immature cells")
MCs <- c("Mast cells", "Cycling mast cells")
AntiMf <- c("Anti-inflammatory alveolar macrophages", "Anti-inflammatory macrophages", "STAB1+ anti-inflammatory macrophages", 
            "Cycling anti-inflammatory macrophages", "Cycling anti-inflammatory alveolar macrophages")
CAMLs <- c("CAMLs")
ProMf <- c("Pro-inflammatory macrophages")
DCs <- c("cDC2", "mo-DC2", "pDCs", "Cycling mo-DC2", "Cycling cDC2")
NKs <- c("NK cells (higher cytotoxicity)", "NK cells (lower cytotoxicity)")
Tcell <- c("Naive T cells", "Cytotoxic T cells", "Exhausted cytotoxic T cells", "Cycling exhausted cytotoxic T cells", "Downregulated T cells", 
           "Cycling T cells", "Exhausted T cells", "Tregs", "Cycling cytotoxic T cells", "Gamma delta T cells")
Bcell <- c("B cells", "Plasma B cells", "Cycling plasma B cells", "Downregulated B cells", "TNF+ B cells", "LYZ+ B cells", "Immature plasma B cells", "NKB cells")

# merge dataset with metadata
abund_meta <- merge(x=abund, y=metadata, by.x="sample", by.y="CellRanger")

# remove "healthy" sections and match cell types with broad category
abund_meta <- abund_meta %>%
  filter(environment != "Healthy") %>% 
  mutate(Broad_cell = case_when(cell.type %in% stroma ~ "Stroma",
                                cell.type %in% immature ~ "Immature",
                                cell.type %in% CAMLs ~"CAMLs",
                                cell.type %in% ProMf ~ "Pro_inflammatory_Mf",
                                cell.type %in% AntiMf ~ "Anti_inflammatory_Mf",
                                cell.type %in% MCs ~ "Mast_cells",
                                cell.type %in% DCs ~ "DCs",
                                cell.type %in% NKs ~ "NKs",
                                cell.type %in% Bcell ~ "Bcells",
                                cell.type %in% Tcell ~ "Tcells"))

# summarise counts per immune cell type, without stroma + calculate percentages (match Fig 1) - DON'T GROUP BY CANCER TYPE
abund_immune_new <- abund_meta %>% 
  group_by(Broad_cell, environment) %>% 
  summarise(sum_all = sum(abundance)) %>% 
  filter(Broad_cell != "Stroma") %>% 
  group_by(environment) %>% 
  mutate(pct_imm = sum_all/sum(sum_all))

# filter only stroma an summarise per environment
abund_stroma_all <- abund_meta %>% 
  filter(Broad_cell == "Stroma") %>% 
  group_by(cell.type, environment) %>% 
  summarise(sum_all = sum(abundance)) %>% 
  group_by(environment) %>% 
  mutate(pct_str = sum_all/sum(sum_all))


#### scRNA ####
# import SCRNA data
tumour <- read.csv("~/Desktop/Lung project/_FIGURES/STable_2/STab2_tumour.csv", header = 1)
bh <- read.csv("~/Desktop/Lung project/_FIGURES/STable_2/STab2_BH.csv", header = 1)
meta <- read.csv("~/Desktop/Lung project/Correlations/Clinical_metadata_tumour_RNA.csv", header = 1)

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


# sum cell types from CD235- sorting in the same patient
tumour3 <- tumour %>% 
  filter(Sorting == 'CD235a-') %>% 
  select(-Sorting, -CellRanger) %>% 
  group_by(Patient) %>% 
  summarise_all(sum) %>% 
  mutate(Sample = "tumour")

bh3 <- bh %>% 
  filter(Sorting == 'CD235a-') %>% 
  select(-Sorting, -CellRanger) %>% 
  group_by(Patient) %>% 
  summarise_all(sum) %>% 
  mutate(Sample = "bh")

# calculate percentages of cell in each cluster, excluding non-immune
main_proportions_bh <- bh3 %>%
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
  filter(cell_group != "Stroma") %>% 
  group_by(cell_group) %>%
  summarise(sum_group = sum(Cell_count)) %>%
  ungroup() %>% 
  mutate(pct_group = sum_group/sum(sum_group)*100) %>% 
  mutate(group = "bh")


main_proportions_tum <- tumour3 %>%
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
  filter(cell_group != "Stroma") %>% 
  group_by(cell_group) %>%
  summarise(sum_group = sum(Cell_count)) %>% 
  ungroup() %>% 
  mutate(pct_group = sum_group/sum(sum_group)*100) %>% 
  mutate(group= 'tumour')


main_proportions = rbind(main_proportions_bh, main_proportions_tum)

## non-mmune cells
# calculate percentages of cell in each cluster, excluding immune
stroma_proportions_bh <- bh3 %>%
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
  filter(cell_group == "Stroma") %>% 
  group_by(Cell_type) %>%
  summarise(sum_group = sum(Cell_count)) %>%
  ungroup() %>% 
  mutate(pct_group = sum_group/sum(sum_group)*100) %>% 
  mutate(group = "bh") %>% 
  mutate(Cell_type = str_replace_all(Cell_type, pattern = "\\.", replacement = " ")) # removes the point to match names with ST


stroma_proportions_tum <- tumour3 %>%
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
  filter(cell_group == "Stroma") %>% 
  group_by(Cell_type) %>%
  summarise(sum_group = sum(Cell_count)) %>%
  ungroup() %>% 
  mutate(pct_group = sum_group/sum(sum_group)*100) %>% 
  mutate(group = "tumour") %>% 
  mutate(Cell_type = str_replace_all(Cell_type, pattern = "\\.", replacement = " ")) # removes the point to match names with ST


stroma_proportions = rbind(stroma_proportions_bh, stroma_proportions_tum)

#### comparison - immune ####

main_proportionsT <- main_proportions %>% 
  filter(group == "tumour") %>% 
  mutate(dataset = "scRNA")

main_proportionsBH <- main_proportions %>% 
  filter(group == "bh") %>% 
  mutate(dataset = "scRNA")

abund_immune_newT <- abund_immune_new %>% 
  rename(cell_group = "Broad_cell",
         sum_group = "sum_all",
         pct_group = "pct_imm",
         group = "environment") %>% 
  mutate(pct_group = pct_group*100) %>% 
  filter(group == "Tumour") %>% 
  mutate(dataset = "Visium")

abund_immune_newBH <- abund_immune_new %>% 
  rename(cell_group = "Broad_cell",
         sum_group = "sum_all",
         pct_group = "pct_imm",
         group = "environment") %>% 
  mutate(pct_group = pct_group*100) %>% 
  filter(group == "Background") %>% 
  mutate(dataset = "Visium")

comparisonT <- rbind(main_proportionsT, abund_immune_newT)
comparisonBH <- rbind(main_proportionsBH, abund_immune_newBH)

p1 <- ggplot(comparisonT, aes(x= cell_group, y=pct_group, fill=dataset)) +
  geom_col(position = "dodge") +
  scale_fill_brewer(palette = "Set2") +
  theme_bw(base_size = 14) +
  theme(panel.grid = element_blank()) +
  labs(title="Tumour", y="% of broad immune cells", x="") +
  coord_flip()

p2 <- ggplot(comparisonBH, aes(x= cell_group, y=pct_group, fill=dataset)) +
  geom_col(position = "dodge") +
  scale_fill_brewer(palette = "Set2") +
  theme_bw(base_size = 14) +
  theme(panel.grid = element_blank()) +
  labs(title="Background", y="% of broad immune cells", x="") +
  coord_flip()

cowplot::plot_grid(p1, p2, nrow = 1, align = "h") #export pdf 3.5x12


#### comparison NON-IMMUNE ####
stroma_proportionsT <- stroma_proportions %>% 
  filter(group == "tumour") %>% 
  mutate(dataset = "scRNA")

stroma_proportionsBH <- stroma_proportions %>% 
  filter(group == "bh") %>% 
  mutate(dataset = "scRNA")

abund_stromaT <- abund_stroma_all %>% 
  rename(Cell_type = "cell.type",
         sum_group = "sum_all",
         pct_group = "pct_str",
         group = "environment") %>% 
  mutate(pct_group = pct_group*100) %>% 
  filter(group == "Tumour") %>% 
  mutate(dataset = "Visium")

abund_stromaBH <- abund_stroma_all %>% 
  rename(Cell_type = "cell.type",
         sum_group = "sum_all",
         pct_group = "pct_str",
         group = "environment") %>% 
  mutate(pct_group = pct_group*100) %>% 
  filter(group == "Background") %>% 
  mutate(dataset = "Visium")

comparison_st_T <- rbind(stroma_proportionsT, abund_stromaT)
comparison_st_BH <- rbind(stroma_proportionsBH, abund_stromaBH)

p3 <- ggplot(comparison_st_T, aes(x= Cell_type, y=pct_group, fill=dataset)) +
  geom_col(position = "dodge") +
  scale_fill_brewer(palette = "Set2") +
  theme_bw(base_size = 14) +
  theme(panel.grid = element_blank()) +
  labs(title="Tumour", y="% of non-immune cells", x="") +
  coord_flip()

p4 <- ggplot(comparison_st_BH, aes(x= Cell_type, y=pct_group, fill=dataset)) +
  geom_col(position = "dodge") +
  scale_fill_brewer(palette = "Set2") +
  theme_bw(base_size = 14) +
  theme(panel.grid = element_blank()) +
  labs(title="Background", y="% of non-immune cells", x="") +
  coord_flip()

cowplot::plot_grid(p3, p4, nrow = 1, align = "h") #export pdf 3.5x12

