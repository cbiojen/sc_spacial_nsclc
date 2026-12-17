#!/usr/bin/env bash
# End-to-end run. Steps 01-02 need a GPU (hours per environment); the rest run on CPU.
set -euo pipefail
cd "$(dirname "$0")"
DOWN=$(python -c "import config as C; print(C.downstream_dir())")
SHEET=$(python -c "import config as C; print(C.OUT_DIR / 'sample_sheet.csv')")

python 00_prepare_visium.py

for ENV in Healthy Background Tumour; do
  python 01_reference_signatures.py -e "$ENV"
  python 02_map_cell2location.py  -e "$ENV"
done

python 03_spot_qc.py --plots
python 04_celltype_frequency.py
python 05_colocalisation.py
python 06_lr_colocalisation.py
python 07_lr_tests.py
python 08_lr_spatial_plots.py

Rscript R/09_abundance_figures.R "$DOWN" "$SHEET"
Rscript R/10_lr_heatmap_boxplot.R "$DOWN/LRres"
