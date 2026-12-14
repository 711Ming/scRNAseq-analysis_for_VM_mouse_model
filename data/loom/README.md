# Loom files for RNA velocity

Place one file per available sample in this directory. Use the sample ID from `LOOM_SAMPLES` as the filename stem, for example `CM12_1.loom` or `WT_1.loom`. Missing files are skipped.

The [script](../../scripts/mouse_sws_scrnaseq.py) also looks for `CM12_4`, `WT_2`, and `WT_3`. These samples have no matching 10x matrix in the default `SAMPLES` list. Only cells shared with the endothelial cell object contribute to velocity estimates.

Check barcode formatting before running the analysis. For 10x data, the script appends the sample ID directly to each barcode. For loom data, it appends the sample ID, keeps the text after the last colon, and removes `x` and `X`. The resulting cell IDs must match exactly, including any `-1` suffix. Gene names must also overlap.
