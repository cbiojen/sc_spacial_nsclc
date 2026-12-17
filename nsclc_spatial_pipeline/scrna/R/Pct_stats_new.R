# Ported from R_pipeline/Pct_stats_new.R: hard-coded paths replaced; logic unchanged.
# Run from the scrna/ folder:  SC_RES=<results/scrna> Rscript R/Pct_stats_new.R
RES  <- Sys.getenv("SC_RES",  "results/scrna")
META <- Sys.getenv("SC_META", "metadata")
dir.create(file.path(RES, "Cell_count"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(RES, "_FIGURES/STable_2"), recursive = TRUE, showWarnings = FALSE)

library(tidyverse)

tumour <- read.csv(file.path(RES, "_FIGURES/STable_2/STab2_tumour.csv"), header = 1)
bh <- read.csv(file.path(RES, "_FIGURES/STable_2/STab2_BH.csv"), header = 1)
meta <- read.csv(file.path(META, "Clinical_metadata_tumour_RNA.csv"), header = 1)

# define broad annotations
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

##### main figure #####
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

# plot main figure
ggplot(main_proportions, aes(x=group, y=pct_group, fill=cell_group)) +
  geom_bar(stat = "identity", position = "fill") +
  scale_fill_manual(values = my_cols) +
  theme_classic() +
  labs(title="Broad annotation", x="", y="Broad cell proportion") +
  theme(axis.line = element_blank())  +
  scale_y_continuous(expand = expansion(mult = 0, add = 0)) +
  scale_x_discrete(limits = c("tumour", "bh"), expand = expansion(mult = 0, add = 0))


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
  group_by(Patient, Cell_type, cell_group) %>%
  summarise(sum_type_patient = sum(Cell_count)) %>% 
  group_by(Patient, cell_group) %>% 
  mutate(tot_patient_group = sum(sum_type_patient)) %>% 
  mutate(pct_patient_group = sum_type_patient/tot_patient_group*100) %>% 
  mutate(group = "bh")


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
  group_by(Patient, Cell_type, cell_group) %>%
  summarise(sum_type_patient = sum(Cell_count)) %>% 
  group_by(Patient, cell_group) %>% 
  mutate(tot_patient_group = sum(sum_type_patient)) %>% 
  mutate(pct_patient_group = sum_type_patient/tot_patient_group*100) %>%
  mutate(group = "tumour")

stroma_proportions = rbind(stroma_proportions_bh, stroma_proportions_tum)

# colors for non-immune - as Fig1
my_cols2 <- c('Club.cells' = "#b3de69",
              'Fibroblasts' = "#fccde5",
              'Cycling.epithelial.cells' = "#fdb462",
              'Atypical.epithelial.cells' = "#fb8072",
              'Transitioning.epithelial.cells' = "#80b1d3",
              'AT2.cells' = "#8dd3c7",
              'Ciliated.epithelial.cells' = "#bebada",
              'Lymphatic.endothelial.cells' = "#bc80bd",
              'Activated.adventitial.fibroblasts' = "#d9d9d9",
              'Cycling.AT2.cells' = "#ffffb3")

# plot main figure - non-immune cells
ggplot(stroma_proportions, aes(x=group, y=pct_patient_group, fill=Cell_type)) +
  geom_bar(stat = "identity", position = "fill") +
  scale_fill_manual(values = my_cols2) +
  theme_classic() +
  labs(title="Broad annotation", x="", y="Broad cell proportion") +
  theme(axis.line = element_blank())  +
  scale_y_continuous(expand = expansion(mult = 0, add = 0)) +
  scale_x_discrete(limits = c("tumour", "bh"), expand = expansion(mult = 0, add = 0))


##### statistics - broad annotation #####
# calculate percentages of cell in each immune broad annotation, per patient, using the 235- samples
stat_bh <- bh3 %>%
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
  group_by(Patient, cell_group) %>%
  summarise(sum_group_patient = sum(Cell_count)) %>% 
  group_by(Patient) %>% 
  mutate(tot_patient = sum(sum_group_patient)) %>% 
  ungroup() %>% 
  mutate(pct_patient = sum_group_patient/tot_patient*100) %>% 
  mutate(group = "bh")

stat_tum <- tumour3 %>%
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
  group_by(Patient, cell_group) %>%
  summarise(sum_group_patient = sum(Cell_count)) %>% 
  group_by(Patient) %>% 
  mutate(tot_patient = sum(sum_group_patient)) %>% 
  ungroup() %>% 
  mutate(pct_patient = sum_group_patient/tot_patient*100) %>% 
  mutate(group = "tumour")

stat_all <- rbind(stat_bh, stat_tum)

# calculate Wilkoxon + BH correction 
cells <- levels(as_factor(stat_bh$cell_group))
stat_res <- list()

for (i in c(1:length(cells))) {
  cell <- cells[i]
  temp <- filter(stat_all, cell_group == cell)
  stat_res[[i]] <- wilcox.test(data=temp, pct_patient ~ group)
  names(stat_res)[[i]] <- cell
}

imm_stat_res <- as.data.frame(do.call(rbind, stat_res)) %>% 
  rownames_to_column("cell_group") %>% 
  mutate(p.value = as.numeric(p.value)) %>% 
  mutate(method = as.character(method)) %>% 
  mutate(padj = p.adjust(p.value, method = "bonferroni")) %>% 
  mutate(sig = case_when(padj < 0.001 ~ "***",
                         padj < 0.01 ~ "**",
                         padj < 0.05 ~ "*",
                         padj > 0.05 ~ "NS")) %>% 
  mutate(annotation_level = "broad")

write_csv(imm_stat_res, file.path(RES, "Cell_count/Broad_immune_stats.csv"))


##### statistics - fine annotation #####
# calculate percentages of fine cell annotationswithin each immune broad annotation, per patient, using the 235- samples
stat_fine_bh <- bh3 %>%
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
  group_by(Patient, Cell_type, cell_group) %>%
  summarise(sum_type_patient = sum(Cell_count)) %>% 
  group_by(Patient, cell_group) %>% 
  mutate(tot_patient_group = sum(sum_type_patient)) %>% 
  mutate(pct_patient_group = sum_type_patient/tot_patient_group*100) %>% 
  mutate(group = "bh")

stat_fine_tum <- tumour3 %>%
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
  group_by(Patient, Cell_type, cell_group) %>%
  summarise(sum_type_patient = sum(Cell_count)) %>% 
  group_by(Patient, cell_group) %>% 
  mutate(tot_patient_group = sum(sum_type_patient)) %>% 
  mutate(pct_patient_group = sum_type_patient/tot_patient_group*100) %>%
  mutate(group = "tumour")

stat_fine_all <- rbind(stat_fine_bh, stat_fine_tum)

# calculate Wilkoxon + BH correction for each broad annotation group
cells_fine <- c('Anti.inflammatory.alveolar.macrophages', 'Anti.inflammatory.macrophages', 'B.cells', 'Cycling.exhausted.cytotoxic.T.cells', 
                'Cycling.mast.cells', 'Cycling.plasma.B.cells', 'Cytotoxic.T.cells', 'Downregulated.T.cells', 'Exhausted.cytotoxic.T.cells', 
                'Mast.cells', 'NK.cells..higher.cytotoxicity.', 'NK.cells..lower.cytotoxicity.', 'Naive.T.cells', 
                'Plasma.B.cells', 'cDC2', 'mo.DC2', 'pDCs')

stat_res_fine <- list()

for (i in c(1:length(cells_fine))) {
  cell <- cells_fine[i]
  temp <- filter(stat_fine_all, Cell_type == cell)
  stat_res_fine[[i]] <- wilcox.test(data=temp, pct_patient_group ~ group)
  names(stat_res_fine)[[i]] <- cell
}

imm_stat_res_fine <- as.data.frame(do.call(rbind, stat_res_fine)) %>% 
  rownames_to_column("Cell_type") %>% 
  mutate(p.value = as.numeric(p.value)) %>% 
  mutate(method = as.character(method)) %>% 
  mutate(padj = p.adjust(p.value, method = "bonferroni")) %>% 
  mutate(sig = case_when(padj < 0.001 ~ "***",
                         padj < 0.01 ~ "**",
                         padj < 0.05 ~ "*",
                         padj > 0.05 ~ "NS")) %>% 
  mutate(annotation_level = "fine")

write_csv(imm_stat_res_fine, file.path(RES, "Cell_count/Fine_immune_stats.csv"))


##### statistics - non-immune cells #####
# calculate percentages of non-immune cells per patient
stat_stroma_bh <- bh3 %>%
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
  group_by(Patient, Cell_type, cell_group) %>%
  summarise(sum_type_patient = sum(Cell_count)) %>% 
  group_by(Patient, cell_group) %>% 
  mutate(tot_patient_group = sum(sum_type_patient)) %>% 
  mutate(pct_patient_group = sum_type_patient/tot_patient_group*100) %>% 
  mutate(group = "bh")

stat_stroma_tum <- tumour3 %>%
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
  group_by(Patient, Cell_type, cell_group) %>%
  summarise(sum_type_patient = sum(Cell_count)) %>% 
  group_by(Patient, cell_group) %>% 
  mutate(tot_patient_group = sum(sum_type_patient)) %>% 
  mutate(pct_patient_group = sum_type_patient/tot_patient_group*100) %>%
  mutate(group = "tumour")

stat_stroma_all <- rbind(stat_stroma_tum, stat_stroma_bh)

# calculate Wilkoxon + BH correction 
cells_stroma <- c("AT2.cells", "Activated.adventitial.fibroblasts", "Ciliated.epithelial.cells", "Cycling.AT2.cells", "Lymphatic.endothelial.cells")

stat_stroma <- list()

for (i in c(1:length(cells_stroma))) {
  cell <- cells_stroma[i]
  temp <- filter(stat_stroma_all, Cell_type == cell)
  stat_stroma[[i]] <- wilcox.test(data=temp, pct_patient_group ~ group)
  names(stat_stroma)[[i]] <- cell
}

stat_res_stroma <- as.data.frame(do.call(rbind, stat_stroma)) %>% 
  rownames_to_column("Cell_type") %>% 
  mutate(p.value = as.numeric(p.value)) %>% 
  mutate(method = as.character(method)) %>% 
  mutate(padj = p.adjust(p.value, method = "bonferroni")) %>% 
  mutate(sig = case_when(padj < 0.001 ~ "***",
                         padj < 0.01 ~ "**",
                         padj < 0.05 ~ "*",
                         padj > 0.05 ~ "NS"))

write_csv(stat_res_stroma, file.path(RES, "Cell_count/Stroma_stat.csv"))

##### Supplementary figure - broad cell % per patient #####
#sum cell types from different sorting in the same patient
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


# color set from "Set3" to match order in Figure 1 
my_cols3 <- c(Anti_inflammatory_Mf = "#b3de69",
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
  scale_fill_manual(values = my_cols3) +
  scale_x_discrete(limits = rev(pat_order)) +
  coord_flip() +
  theme_classic() +
  labs(title="Background + Healthy", x="", y="Broad cell proportion")

ggplot(all_proportions_tum, aes(x = Patient, y=sum_group_patient, fill=cell_group)) +
  geom_bar(stat = "identity", position = "fill") +
  scale_fill_manual(values = my_cols3) +
  scale_x_discrete(limits = rev(pat_order.tum)) +
  coord_flip() +
  theme_classic() +
  labs(title="Tumour", x="", y="Broad cell proportion")


# number of cells in each broad cluster (info in text)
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
  group_by(cell_group) %>%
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
  group_by(cell_group) %>%
  summarise(sum_cluster = sum(Cell_count)) 

##### LUAD vs LUSC #####
# minimal metadata matching patient and cancer type
meta_short <- meta %>% 
  select(Patient, Cancer.broad)

## broad annotations ##
# calculate percentages of broad immune cell tyes per patient, using the 235- samples, including only LUAD LUSC patients 
main_prop_LUADLUSC <- tumour %>% 
  filter(Sorting == "CD235a-") %>% 
  select(-Sorting, -CellRanger) %>% 
  merge(., meta_short, by = "Patient") %>% 
  pivot_longer(where(is.numeric), names_to = "Cell_type", values_to = "Cell_count") %>% 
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
  filter(Cancer.broad != "LC") %>% 
  group_by(Patient, cell_group, Cancer.broad) %>%
  summarise(sum_group = sum(Cell_count)) %>% 
  group_by(Cancer.broad) %>%
  mutate(pct_group = sum_group/sum(sum_group)*100) %>% 
  mutate(group= 'tumour')

# cell types to be tested
cells_LUADLUSC <- levels(as_factor(main_prop_LUADLUSC$cell_group))

# initialise empty result list
LUADLUSC_stat_broad <- list()

# perform WRS test, LUAD vs LUSC
for (i in c(1:length(cells_LUADLUSC))) {
  cell <- cells_LUADLUSC[i]
  temp <- filter(main_prop_LUADLUSC, cell_group == cell)
  LUADLUSC_stat_broad[[i]] <- wilcox.test(data=temp, pct_group ~ Cancer.broad)
  names(LUADLUSC_stat_broad)[[i]] <- cell
}

# calculate Bonferroni correction per group
LUADLUSC_stat_broad_res <- as.data.frame(do.call(rbind, LUADLUSC_stat_broad)) %>%  
  rownames_to_column("cell_group") %>% 
  mutate(p.value = as.numeric(p.value)) %>% 
  mutate(method = as.character(method)) %>% 
  mutate(padj = p.adjust(p.value, method = "bonferroni")) %>% 
  mutate(sig = case_when(padj < 0.001 ~ "***",
                         padj < 0.01 ~ "**",
                         padj < 0.05 ~ "*",
                         padj > 0.05 ~ "NS"))

write_csv(LUADLUSC_stat_broad_res, file.path(RES, "Cell_count/LUAD_LUSC_stats_proportion_broad.csv"))


# plot
ggplot(main_prop_LUADLUSC, aes(x=Cancer.broad, y=pct_group, fill=cell_group)) +
  geom_bar(stat = "identity", position = "fill") +
  scale_fill_manual(values = my_cols) +
  theme_classic() +
  labs(title="Broad annotations", x="", y="Broad cell proportion") +
  theme(axis.line = element_blank()) +
  scale_y_continuous(expand = expansion(mult = 0, add = 0)) +
  scale_x_discrete(limits = c("LUAD", "LUSC"), expand = expansion(mult = 0, add = 0))

## fine annotations ##
# calculate percentages of fine annotations within each broad immune cell type per patient, using the 235- samples, including only LUAD LUSC patients 
tumour_LUADLUSC<- tumour %>% 
  filter(Sorting == "CD235a-") %>% 
  select(-Sorting, -CellRanger) %>% 
  merge(., meta_short, by = "Patient") %>% 
  pivot_longer(where(is.numeric), names_to = "Cell_type", values_to = "cell_count") %>% 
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
  filter(Cancer.broad != "LC") %>% 
  drop_na() %>% 
  group_by(Patient, Cell_type, cell_group, Cancer.broad) %>% 
  summarise(sum_cell_count = sum(cell_count)) %>% 
  group_by(Patient, cell_group) %>% 
  mutate(group_cell_count = sum(sum_cell_count)) %>% 
  mutate(pct_cell = sum_cell_count/group_cell_count*100) %>% 
  mutate(sample = "tumour")

# cell types to be tested
cells_tum <- c('Anti.inflammatory.alveolar.macrophages', 'Anti.inflammatory.macrophages', 'B.cells', 'Cycling.T.cells', 
               'Cycling.anti.inflammatory.macrophages', 'Cycling.exhausted.cytotoxic.T.cells', 'Cycling.mast.cells', 'Cycling.plasma.B.cells', 
               'Cytotoxic.T.cells', 'Downregulated.B.cells', 'Downregulated.T.cells', 'Exhausted.T.cells', 'Exhausted.cytotoxic.T.cells', 
               'LYZ..B.cells', 'Mast.cells', 'NK.cells..higher.cytotoxicity.', 'NK.cells..lower.cytotoxicity.', 'Naive.T.cells', 
               'Plasma.B.cells', 'STAB1..anti.inflammatory.macrophages', 'TNF..B.cells', 'Tregs', 'cDC2', 'mo.DC2', 'pDCs')

# initialise empty result list
LUADLUSC_stat_type <- list()

# perform WRS test, LUAD vs LUSC
for (i in c(1:length(cells_tum))) {
  cell <- cells_tum[i]
  temp <- filter(tumour_LUADLUSC, Cell_type == cell)
  LUADLUSC_stat_type[[i]] <- wilcox.test(data=temp, pct_cell ~ Cancer.broad)
  names(LUADLUSC_stat_type)[[i]] <- cell
}

# calculate Bonferroni correction per group
LUADLUSC_stat_type_res <- as.data.frame(do.call(rbind, LUADLUSC_stat_type)) %>%  
  rownames_to_column("Cell_type") %>% 
  mutate(p.value = as.numeric(p.value)) %>% 
  mutate(method = as.character(method)) %>% 
  mutate(padj = p.adjust(p.value, method = "bonferroni")) %>% 
  mutate(sig = case_when(padj < 0.001 ~ "***",
                         padj < 0.01 ~ "**",
                         padj < 0.05 ~ "*",
                         padj > 0.05 ~ "NS"))

write_csv(LUADLUSC_stat_type_res, file.path(RES, "Cell_count/LUAD_LUSC_stats_proportion.csv"))


##### plots #####
# NKs
p1 <- ggplot(filter(tumour_LUADLUSC, Cell_type %in% NKs), aes(y=pct_cell, x=Cancer.broad, fill=Cell_type)) + 
  geom_bar(stat = "identity", position = "fill") +
  scale_fill_brewer(palette = "BuGn", direction = -1) + 
  theme_classic(base_size = 15) + 
  labs(x="", y="% of cells in NK cluster", title = "NK cell subsets") +
  theme(legend.position = "bottom") +
  guides(fill=guide_legend(nrow=2,byrow=TRUE)) +
  theme(axis.line = element_blank()) +
  scale_y_continuous(expand = expansion(mult = 0, add = 0)) +
  scale_x_discrete(expand = expansion(mult = 0, add = 0))

# Bcell
p2 <- ggplot(filter(tumour_LUADLUSC, Cell_type %in% Bcells), aes(y=pct_cell, x=Cancer.broad, fill=Cell_type)) + 
  geom_bar(stat = "identity", position = "fill") +
  scale_fill_brewer(palette = "PiYG") + 
  theme_classic(base_size = 15) + 
  labs(x="", y="% of cells in B cell cluster", title = "B cell subsets") +
  theme(legend.position = "bottom") +
  guides(fill=guide_legend(nrow=8,byrow=TRUE)) +
  theme(axis.line = element_blank())  +
  scale_y_continuous(expand = expansion(mult = 0, add = 0)) +
  scale_x_discrete(expand = expansion(mult = 0, add = 0))

# DCs
p3 <- ggplot(filter(tumour_LUADLUSC, Cell_type %in% DCs), aes(y=pct_cell, x=Cancer.broad, fill=Cell_type)) + 
  geom_bar(stat = "identity", position = "fill") +
  scale_fill_brewer(palette = "Oranges") + 
  theme_classic(base_size = 15) + 
  labs(x="", y="% of cells in DCs cluster", title = "DCs subsets") +
  theme(legend.position = "bottom") +
  guides(fill=guide_legend(nrow=5,byrow=TRUE)) +
  theme(axis.line = element_blank())  +
  scale_y_continuous(expand = expansion(mult = 0, add = 0)) +
  scale_x_discrete(expand = expansion(mult = 0, add = 0))

# Tcells
p4 <- ggplot(filter(tumour_LUADLUSC, Cell_type %in% Tcells), aes(y=pct_cell, x=Cancer.broad, fill=Cell_type)) + 
  geom_bar(stat = "identity", position = "fill") +
  scale_fill_brewer(palette = "RdGy") + 
  theme_classic(base_size = 15) + 
  labs(x="", y="% of cells in T cell cluster", title = "T cells subsets") +
  theme(legend.position = "bottom") +
  guides(fill=guide_legend(nrow=10,byrow=TRUE)) +
  theme(axis.line = element_blank())  +
  scale_y_continuous(expand = expansion(mult = 0, add = 0)) +
  scale_x_discrete(expand = expansion(mult = 0, add = 0))

# Macrophges
p5 <- ggplot(filter(tumour_LUADLUSC, Cell_type %in% Anti_Mf), aes(y=pct_cell, x=Cancer.broad, fill=Cell_type)) + 
  geom_bar(stat = "identity", position = "fill") +
  scale_fill_brewer(palette = "PRGn") + 
  theme_classic(base_size = 15) + 
  labs(x="", y="% of cells in Anti-inflammatory Mac cluster", title = "Monocyte/macrophage subsets") +
  theme(legend.position = "bottom") +
  guides(fill=guide_legend(nrow=6,byrow=TRUE)) +
  theme(axis.line = element_blank())  +
  scale_y_continuous(expand = expansion(mult = 0, add = 0)) +
  scale_x_discrete(expand = expansion(mult = 0, add = 0))

# merged plot
cowplot::plot_grid(p1,p2,p3,p4,p5, align = c("hv"), nrow=1)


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
