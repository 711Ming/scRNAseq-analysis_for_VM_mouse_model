# 10x Genomics count matrices

Place each sample in its own directory under `data/matrix/`. For example, the first sample uses these three files.

```text
data/matrix/CM12_1/
    matrix.mtx.gz
    features.tsv.gz
    barcodes.tsv.gz
```

Use a 10x Matrix Market layout compatible with `scanpy.read_10x_mtx`. The script reads gene symbols and makes duplicate names unique.

The directory names must match the `matrix` entries in `SAMPLES` in the [analysis script](../../scripts/mouse_sws_scrnaseq.py). The [default sample table](../../README.md#prepare-the-data) maps the `WT28` directory to sample `WT_1`.
