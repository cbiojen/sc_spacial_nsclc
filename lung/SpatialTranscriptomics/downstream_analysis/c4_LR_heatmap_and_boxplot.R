library(tidyverse)

##### stat results -heatmap and pair selection #####

# import results stat and colocalization %
res <- read.csv("Documents/GitHub/lung/SpatialTranscriptomics/R_pipeline/LRcolocalisation_Chi2_TvsB.csv", header = T)

# calculate Bonferroni correction for all possible LRs (309*8)
res <- res %>% 
  mutate(p.value = replace_na(p.value, 1)) %>% #replace NA pvals with 1
  mutate(padj_LR = p.value*309*8) %>% #Bonferroni correction
  mutate(padj_LR = if_else(padj_LR>1, 1, padj_LR)) #change adjp>1 to 1

write.csv(res, "Documents/GitHub/lung/SpatialTranscriptomics/R_pipeline/Bonferrroni_corrected_chi2_TvsB.csv")

# build hm matrix
hm <- res %>% 
  mutate(padj_pass = if_else(padj_LR<=0.05, 1, 0)) %>% #add "pass" element in padj<0.05
  select(L_R, Patient, padj_pass) %>% 
  pivot_wider(names_from = L_R, values_from = padj_pass) %>% 
  column_to_rownames('Patient')

# build row metadata (tumour type)
meta_row <- res %>% 
  select(Patient, Label) %>%
  rename(Tumour = Label) %>% 
  distinct() %>% 
  column_to_rownames('Patient')

# build column metadata ("pass" element for each pair if count >=4 i.e. 50% patients)
meta_col <- res %>% 
  mutate(padj_pass = if_else(padj_LR<=0.05, 1, 0)) %>% #add "pass" element in padj<0.05
  group_by(L_R) %>% 
  mutate(sum_padj = sum(padj_pass)) %>% #sum pass elements for each LR 
  mutate(LR_pass = if_else(sum_padj >= 4, "YES", "NO")) %>% #highlight pair if pass>=4
  select(L_R, LR_pass) %>%
  distinct() %>% 
  column_to_rownames('L_R')

# define colors
col_cols <- list(LR_pass = c(YES = '#2ca25f', NO = '#ffffff'), Tumour = c(LUAD='#fc8d62', LUSC='#66c2a5', NSCLC='#8da0cb'))

# plot heatmap
pheatmap::pheatmap(hm, color =c("#ffffff", "#636363"), annotation_row = meta_row, annotation_col = meta_col, annotation_colors = col_cols,
                   legend = F, cellwidth = 12, cellheight = 12, treeheight_row = 0, treeheight_col = 0, border_color = '#636363', angle_col = 45)

# extract highlighted LRs from pvals HM
LRlist <- res %>% 
  mutate(padj_pass = if_else(padj_LR<0.05, 1, 0)) %>% 
  group_by(L_R) %>% 
  mutate(sum_padj = sum(padj_pass)) %>% 
  mutate(LR_pass = if_else(sum_padj >= 4, "YES", "NO")) %>% 
  select(L_R, LR_pass) %>%
  distinct() %>% 
  filter(LR_pass == "YES") %>% pull(L_R)


##### barplot % of colocalizing spots in tumour and background #####

# import colocalization results per patiennt in tumour and background
# colocalization results are transposed and colnames added
coloc <- read.csv("Documents/GitHub/lung/SpatialTranscriptomics/R_pipeline/LRcolocalisation_SpotPercentage_TvsB.csv", header = F) %>% 
  t()
colnames(coloc) <- coloc[1,]
coloc <- coloc[-1,]

# change % values from char to num + pivot longer by patient/tissue and select only LRs highlighted in previous HM
coloc.2 <- coloc %>% 
  as.data.frame() %>% 
  mutate_at(c(3:ncol(coloc)), as.numeric) %>% 
  pivot_longer(cols = where(is.numeric), values_to = "coloc_pct", names_to = "LR")%>% 
  filter(LR %in% LRlist)


# boxplot
ggplot(coloc.2, aes(x=LR, y=coloc_pct, fill=Label)) + 
  geom_boxplot() +
  coord_flip() + 
  scale_fill_manual(values = c('#0571b0', '#ca0020')) + 
  theme_minimal(base_size = 18) +
  labs(y="% colocalising spots", x="",legend = "tissue")
