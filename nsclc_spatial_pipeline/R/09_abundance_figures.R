# Step 09 (repo: downstream_analysis/b2_Spatial_R_filtered.R) -> Fig 3A/3B bar plots + stats
# Usage: Rscript R/09_abundance_figures.R <downstream_dir> <sample_sheet.csv>
library(tidyverse)
args <- commandArgs(trailingOnly = TRUE)
out_dir <- args[1]
abund <- read.csv(file.path(out_dir, "cell_type_frequencies.csv"), header = T)
metadata <- read.csv(args[2], header = T) %>% select(sample, Patient_number, Broad_type)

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
abund_meta <- merge(x=abund, y=metadata, by="sample")

# cell types in your reference that are not in any category below end up NA here -- check this:
print(setdiff(unique(abund$cell.type), c(stroma, immature, MCs, AntiMf, CAMLs, ProMf, DCs, NKs, Tcell, Bcell)))

# match cell types with broad category
abund_meta <- abund_meta %>%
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

# summarise counts per immune cell type, without non-immune cells and healthy samples + calculate percentages (match Fig 1)
abund_immune <- abund_meta %>% 
  group_by(Broad_cell, environment, Broad_type) %>% 
  summarise(sum_all = sum(abundance)) %>% 
  filter(Broad_cell != "Stroma", environment != "Healthy") %>% 
  group_by(environment) %>% 
  mutate(pct_imm = sum_all/sum(sum_all))

# summarise counts per immune cell type, without non-immune cells and healthy samples, per patient
abund_immune.3 <- abund_meta %>% 
  group_by(Patient_number, Broad_cell, environment, Broad_type) %>% 
  summarise(sum_all = sum(abundance)) %>% 
  filter(Broad_cell != "Stroma", environment != "Healthy") %>% 
  group_by(Patient_number, environment) %>% 
  mutate(pct_imm = sum_all/sum(sum_all))


# match colors to fig 1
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

##### plots tumour vs background - IMMUNE CELLS #####
ggplot(abund_immune, aes(x=environment, y=pct_imm, fill=Broad_cell)) +
  geom_bar(stat = "identity") +
  scale_fill_manual(values = my_cols) +
  scale_x_discrete(limits = c("Tumour", "Background")) +
  labs(title="Spatial abundance - immune cells", x="", y="% of total") +
  scale_y_continuous(labels = scales::percent) +
  theme_classic()
ggsave(file.path(out_dir, "Fig3B_immune_composition.pdf"), width = 5, height = 6)

##### calculate statistics - IMMUNE CELLS #####
# all broad percentages, per patient)
immunecells <- c("Anti_inflammatory_Mf","Bcells","DCs","Immature","Mast_cells","NKs","Pro_inflammatory_Mf","Tcells")

broad_stat <- list()

for (i in c(1:length(immunecells))) {
  cell <- immunecells[i]
  temp <- filter(abund_immune.3, Broad_cell == cell)
  broad_stat[[i]] <- wilcox.test(data=temp, pct_imm ~ environment)
  names(broad_stat)[[i]] <- cell
}

immune_stat_res.2 <- as.data.frame(do.call(rbind, broad_stat)) %>% 
  mutate(padj = p.adjust(p.value, method = "bonferroni")) %>% 
  mutate(sig = case_when(padj < 0.001 ~ "***",
                         padj < 0.01 ~ "**",
                         padj < 0.05 ~ "*",
                         padj > 0.05 ~ "NS"))

# export results - need to change all elements from "list" to "numeric" or "char"
immune_stat_res.export <- immune_stat_res.2 %>% 
  mutate(statistic=as.character(statistic),
         parameter=as.character(parameter),
         p.value=as.numeric(p.value),
         null.value=as.character(null.value),
         alternative=as.character(alternative),
         method=as.character(method),
         data.name=as.character(data.name),
         padj=as.numeric(padj),
         sig=as.character(sig))

write.csv(immune_stat_res.export, file.path(out_dir, "Immune_abundance_stat.csv"))

##### plots tumour vs background - STROMA #####
# filter only non-immune and remove healthy, and summarise per environment
abund_stroma_all <- abund_meta %>% 
  filter(Broad_cell == "Stroma", environment != "Healthy") %>% 
  group_by(cell.type, environment, Broad_type) %>% 
  summarise(sum_all = sum(abundance)) %>% 
  group_by(environment) %>% 
  mutate(pct_str = sum_all/sum(sum_all))

# filter only non-immune and remove healthy, and summarise per cell type & environment
abund_stroma.3 <- abund_meta %>% 
  filter(Broad_cell == "Stroma", environment != "Healthy") %>% 
  group_by(Patient_number, cell.type, environment, Broad_type) %>% 
  summarise(sum_all = sum(abundance)) %>% 
  group_by(Patient_number, environment) %>% 
  mutate(pct_str = sum_all/sum(sum_all))

# colors for non-immune - as Fig1
my_cols2 <- c('Club cells' = "#b3de69",
              'Fibroblasts' = "#fccde5",
              'Cycling epithelial cells' = "#fdb462",
              'Atypical epithelial cells' = "#fb8072",
              'Transitioning epithelial cells' = "#80b1d3",
              'AT2 cells' = "#8dd3c7",
              'Ciliated epithelial cells' = "#bebada",
              'Lymphatic endothelial cells' = "#bc80bd",
              'Activated adventitial fibroblasts' = "#d9d9d9",
              'Cycling AT2 cells' = "#ffffb3")


# plot stacked barplot
ggplot(abund_stroma_all, aes(x=environment, y=pct_str, fill=cell.type)) +
  geom_bar(stat = "identity") +
  scale_fill_manual(values = my_cols2) +
  scale_x_discrete(limits = c("Tumour", "Background")) +
  labs(title="Spatial stroma composition", x="", y="% of total stromal cells") +
  scale_y_continuous(labels = scales::percent) +
  theme_classic()
ggsave(file.path(out_dir, "Fig3B_stroma_composition.pdf"), width = 5, height = 6)


##### calculate statistics - NON IMMUNE #####
celltypes_stroma <- c("Activated adventitial fibroblasts", "AT2 cells", "Ciliated epithelial cells", "Cycling AT2 cells", "Lymphatic endothelial cells")

# stromal cells percentages, per patient
broad_stat <- list()

for (i in c(1:length(celltypes_stroma))) {
  cell <- celltypes_stroma[i]
  temp <- filter(abund_stroma.3, cell.type == cell)
  broad_stat[[i]] <- wilcox.test(data=temp, pct_str ~ environment)
  names(broad_stat)[[i]] <- cell
}

stroma_stat_res.2 <- as.data.frame(do.call(rbind, broad_stat)) %>% 
  mutate(padj = p.adjust(p.value, method = "bonferroni")) %>% 
  mutate(sig = case_when(padj < 0.001 ~ "***",
                         padj < 0.01 ~ "**",
                         padj < 0.05 ~ "*",
                         padj > 0.05 ~ "NS"))

stroma_stat_res.export <- stroma_stat_res.2 %>% 
  mutate(statistic=as.character(statistic),
         parameter=as.character(parameter),
         p.value=as.numeric(p.value),
         null.value=as.character(null.value),
         alternative=as.character(alternative),
         method=as.character(method),
         data.name=as.character(data.name),
         padj=as.numeric(padj),
         sig=as.character(sig))

write.csv(stroma_stat_res.export, file.path(out_dir, "Stroma_abundance_stat.csv"))
