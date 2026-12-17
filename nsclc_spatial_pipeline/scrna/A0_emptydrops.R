# Step A0 (repo: 01_preprocessing_annotation/0_emptyDrop/run_EmptyDrop.R)
# Only needed if the E-MTAB-13526 matrices are UNFILTERED (A1 tells you: > RAW_BARCODE_WARN barcodes per sample).
# Keeps barcodes with EmptyDrops FDR <= 0.001 AND total UMI >= the barcode-rank inflection point.
#
# Usage: Rscript A0_emptydrops.R <dir with *-matrix.mtx.gz files> <output dir>
suppressPackageStartupMessages({ library(DropletUtils); library(Matrix) })
args <- commandArgs(trailingOnly = TRUE)
in_dir <- args[1]; out_dir <- args[2]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

for (mtx in list.files(in_dir, pattern = "-matrix\\.mtx\\.gz$", full.names = TRUE)) {
  prefix <- sub("-matrix\\.mtx\\.gz$", "", basename(mtx))
  m <- readMM(mtx)
  bc <- read.delim(file.path(in_dir, paste0(prefix, "-barcodes.tsv.gz")), header = FALSE)$V1
  ft <- read.delim(file.path(in_dir, paste0(prefix, "-features.tsv.gz")), header = FALSE)
  m <- as(m, "CsparseMatrix"); colnames(m) <- bc; rownames(m) <- ft$V1

  set.seed(100)
  br <- barcodeRanks(m, lower = if (grepl("LowerBound", prefix)) 500 else 100)
  e <- emptyDrops(m)
  keep <- which(!is.na(e$FDR) & e$FDR <= 0.001 & e$Total >= metadata(br)$inflection)
  cat(prefix, ":", length(keep), "cells kept of", ncol(m), "barcodes\n")

  write10xCounts(file.path(out_dir, prefix), m[, keep], barcodes = bc[keep],
                 gene.id = ft$V1, gene.symbol = ft$V2, version = "3", overwrite = TRUE)
}
# A1 reads <out_dir>/<prefix>/{matrix.mtx.gz,barcodes.tsv.gz,features.tsv.gz}: set SC_RAW_DIR to <out_dir>.
