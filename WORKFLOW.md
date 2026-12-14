# Analysis workflow

The [Python script](scripts/mouse_sws_scrnaseq.py) runs the steps below in order. The only required manual step within the workflow is assigning cell types after clustering.

## Quality control and clustering

1. Read the [10x matrices](data/matrix/README.md), append sample IDs to cell barcodes, and keep the genes shared by all samples.
2. Keep cells with at least 300 detected genes, then keep genes detected in at least 50 cells. The QC table and violin plots describe this stage.
3. Keep cells with fewer than 4,000 detected genes and less than 15% mitochondrial counts. Mitochondrial gene names start with `mt-` or `MT-`.
4. Save the filtered counts in `adata.layers["counts"]`. Normalize each cell to 10,000 counts, apply `log1p`, and store the log-normalized data in `adata.raw`.
5. Select up to 10,000 highly variable genes, run PCA, and use Harmony to integrate samples. Build the neighbor graph with up to 30 corrected components and 100 neighbors. Compute UMAP and run Louvain clustering at resolution 1.0.

## Annotation and cell selection

Rank cluster markers with the Wilcoxon test. Review the marker table and plots, fill in `CLUSTER_TO_CELLTYPE`, and [rerun the script](README.md#run-the-analysis).

A cell is tdTomato-positive when its raw `tdTomato` count exceeds zero. If the gene or counts layer is missing, the status is `Unknown`. The script removes cells labeled `fEC` and extracts cells labeled `aEC`, `vEC`, `cEC`, or `dEC` for downstream analysis.

## Endothelial cell analyses

| Step | Comparison or summary |
| --- | --- |
| Subtype markers | Compare dECs with all other ECs. Test upregulated markers with adjusted P < 0.05 and log fold change > 0.25 for enrichment. |
| Cell cycle | Classify cells with a combined S and G2/M score of at least 0.2 as proliferating. |
| Vascular identity | Score arterial genes in aECs and venous genes in vECs. Use pairwise Mann-Whitney U tests with Benjamini-Hochberg correction for cell-level comparisons. |
| Signaling | Plot PI3K-AKT-mTOR, MAPK, VEGF, and ANGPT-TIE genes. Summarize expression and detection rates for selected angiogenesis genes. |
| Reporter-positive cells | Compare CM with WT in tdTomato-positive ECs and separately in positive aECs and vECs when both conditions are present. Compare subtype responses and run preranked GSEA. |
| MELD | Exclude dECs, then estimate group likelihoods for CM12 versus WT and CM28 versus CM12. Report means by subtype and group. |

## DESeq2 results

For each nonempty EC subtype and for tdTomato-positive ECs, the script sums raw counts by sample. Pair each `*_pseudobulk_counts.csv` file (genes by samples) with the corresponding `*_sample_info.csv` file. The script skips export if raw counts are unavailable.

Run DESeq2 separately with an appropriate sample-level design. Place the resulting CSV tables in `results/deseq2_results/` before rerunning the workflow. Each filename must match `*DESeq2*.csv`, and each table must contain the following fields.

| Field | Contents |
| --- | --- |
| `gene_name` or `gene` | Gene identifier |
| `log2FoldChange` | Signed log2 fold change |
| `pvalue` | Unadjusted P value |
| `baseMean` | Mean normalized count |

The script selects genes with **unadjusted** P < 0.05 and `baseMean` of at least 5 for separate GO and KEGG overrepresentation tests on upregulated and downregulated genes. For preranked GSEA it ranks all usable genes by log2 fold change and requires at least 10 unique genes. If no result files are available, the script warns and continues.

## RNA velocity

The script merges available [loom files](data/loom/README.md), matches cells and genes to the EC object, and copies the available spliced, unspliced, and ambiguous layers. scVelo computes neighborhood moments, velocities, and the velocity graph. The script plots streamlines on the existing UMAP and saves `results/endothelial_velocity.h5ad`. It skips this step if scVelo or the inputs are unavailable.
