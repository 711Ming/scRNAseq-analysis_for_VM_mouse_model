# Single-cell RNA-seq analysis of a mouse model of Sturge-Weber syndrome

This repository contains a Python workflow for studying endothelial cells (ECs) in a mouse model of Sturge-Weber syndrome (SWS). It starts with 10x Genomics count matrices and produces cluster markers, annotated cell populations, EC subtype profiles, and comparisons of tdTomato-positive cells across conditions.

**The first run stops for manual annotation.** Review the cluster markers and assign a cell type to every cluster before running the downstream analyses. The repository contains code and documentation only. Sequencing data, processed objects, and analysis results are excluded.

[Analysis workflow](WORKFLOW.md) | [Input data](data/README.md) | [Python script](scripts/mouse_sws_scrnaseq.py)

## Set up the environment

Use Python 3.10 in a virtual environment. From the repository root, run

```bash
python -m venv .venv
```

Activate the environment with `.venv\Scripts\Activate.ps1` in Windows PowerShell or `source .venv/bin/activate` on macOS or Linux. Then install the dependencies.

```bash
python -m pip install -r requirements.txt
```

The [requirements file](requirements.txt) includes MELD and scVelo. If you plan to omit either analysis, you can remove its dependency from your local copy before installing. Enrichment uses online gene set resources. Calls to Enrichr submit gene lists to an external service.

## Prepare the data

Place one [10x matrix directory](data/matrix/README.md) per sample under `data/matrix/`. Check `SAMPLES` near the top of the script against your study design. The six default entries are listed below.

| Matrix directory | Sample ID | Group | Condition |
| --- | --- | --- | --- |
| `CM12_1` | `CM12_1` | CM12 | CM |
| `CM12_2` | `CM12_2` | CM12 | CM |
| `CM12_3` | `CM12_3` | CM12 | CM |
| `CM28_1` | `CM28_1` | CM28 | CM |
| `CM28_2` | `CM28_2` | CM28 | CM |
| `WT28` | `WT_1` | WT | WT |

For RNA velocity, add [loom files](data/loom/README.md) named by sample ID. For enrichment of externally generated DESeq2 results, see the [DESeq2 input format](WORKFLOW.md#deseq2-results).

## Run the analysis

1. **Generate cluster markers.** Leave `CLUSTER_TO_CELLTYPE` empty and run the following command from the repository root.

   ```bash
   python scripts/mouse_sws_scrnaseq.py
   ```

2. **Review the clusters.** The script saves `results/all_cells_clustered.h5ad`, `results/cluster_marker_genes.csv`, and marker plots under `results/figures/`. It then exits with the IDs of unannotated clusters. This is the expected stopping point.

3. **Edit `CLUSTER_TO_CELLTYPE` in the script.** Use the marker evidence to label every Louvain cluster. The example below illustrates the syntax only.

   ```python
   CLUSTER_TO_CELLTYPE = {
       "0": "aEC",
       "1": "vEC",
       "2": "Astrocyte",
   }
   ```

   Assign ECs to the appropriate subtype in `EC_TYPES` (`aEC`, `vEC`, `cEC`, or `dEC`). The script excludes `fEC` and will skip cells labeled only `EC` when extracting subtypes.

4. **Run the same command again.** The script repeats preprocessing and clustering before applying your labels. It reuses output filenames. Save any results you need to keep and recheck the cluster IDs if the data or settings change.

## Find the results

The script creates `results/` automatically. Some outputs depend on the available genes, subtypes, conditions, or optional inputs.

| Analysis | Selected files in `results/` |
| --- | --- |
| Quality control and clustering | `QC_summary_before_final_filter.csv`, `cluster_marker_genes.csv` |
| Cell annotation | `all_cells_annotated.h5ad`, `celltype_counts_by_sample.csv` |
| EC subtypes | `endothelial_cells_analyzed.h5ad`, `EC_subtype_counts_by_sample.csv`, `dEC_markers_up.csv` |
| Proliferation and vascular identity | `EC_proliferation_summary.csv`, `EC_arterial_venous_scores_by_sample.csv` |
| Reporter expression | `tdTomato_by_sample.csv`, `tdTomato_positive_EC_CM_vs_WT_DEG.csv` |
| Pseudobulk counts and metadata | `*_pseudobulk_counts.csv`, `*_sample_info.csv` |
| Enrichment and MELD | `*_enrichment.csv`, `*_GSEA.csv`, `MELD_*_by_celltype.csv` |
| RNA velocity | `endothelial_velocity.h5ad` |

## Interpretation and reproducibility

- Check the sample list and [filtering thresholds](WORKFLOW.md#quality-control-and-clustering) against the analysis record. The current mitochondrial cutoff is strictly below 15%.
- The default design includes only one WT sample. Cells from the same sample are not independent biological replicates. Interpret cell-level comparisons accordingly.
- The script exports raw counts for pseudobulk analysis. Run DESeq2 separately in R. No DESeq2 script is included.
- The workflow was adapted from an analysis notebook. End-to-end reproduction requires the original data and a reviewed annotation map.
- Keep restricted data, personal paths, and private metadata out of public commits. Review [.gitignore](.gitignore) before adding files.
