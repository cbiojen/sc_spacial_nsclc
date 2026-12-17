# Ported from PythonPipeline/09_small_issues/CheckCAMLs/e2_DESeq2_on_pseudo.R: hard-coded paths replaced; logic unchanged.
# Run from the scrna/ folder:  SC_RES=<results/scrna> Rscript R/e2_DESeq2_on_pseudo.R
RES  <- Sys.getenv("SC_RES",  "results/scrna")
META <- Sys.getenv("SC_META", "metadata")
dir.create(file.path(RES, "check_CAMLs"), recursive = TRUE, showWarnings = FALSE)

rm(list = ls())

library(DESeq2)
library(ggplot2)
library(ggrepel)

tabname <- "pseudobulk_CAMLs.EPCAM.csv"

countData <- read.csv(paste0(file.path(RES, "check_CAMLs/"), tabname),
                      row.names = 1)
metaData <- data.frame(row.names = as.factor(colnames(countData)),
                       "condition" = as.factor(str_extract(colnames(countData),
                                                           pattern = "[0-9]$")))
metaData$condition <- factor(metaData$condition, levels = c("1", "0"))

all(rownames(metaData) == colnames(countData))

dds <- DESeqDataSetFromMatrix(countData = countData,
                              colData = metaData,
                              design = ~condition)
dds <- DESeq(dds)

res <- results(dds)
summary(res) #summary of results

res <- na.omit(data.frame(res[order(res$padj),]))
write.csv(res, paste0(file.path(RES, "check_CAMLs/"), 
                      str_replace(tabname, ".csv", ".deseq2.csv")))

res$colour <- "dimgray"
res$colour[(res$padj < 0.05) & (res$log2FoldChange < 0)] <- "purple"
res$colour[(res$padj < 0.05) & (res$log2FoldChange > 0)] <- "red"

res$label <- ""
res$label[res$padj < 0.05] <- rownames(res)[res$padj < 0.05]

plt <- ggplot(data = res) +
    geom_point(aes(x = log2FoldChange, y = -log10(padj), col = colour)) +
    geom_text_repel(aes(x = log2FoldChange, y = -log10(padj), label = label, col = colour),
                    min.segment.length = 1) +
    geom_vline(xintercept = 0, linetype = "dashed") +
    scale_colour_manual(values = c("dimgray" = "dimgray", "purple" = "purple", "red" = "red")) +
    xlim(-6, 6) +
    theme_minimal() +
    theme(text = element_text(size = 15), legend.position = "none",
          plot.background = element_rect(color = "white"))
ggsave(paste0(file.path(RES, "check_CAMLs/"), str_replace(tabname, ".csv", ".volcano.png")),
       plt, width = 5, height = 3)
