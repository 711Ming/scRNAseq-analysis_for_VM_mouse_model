# Input data

| Input | Location | Required for |
| --- | --- | --- |
| [10x Genomics matrices](matrix/README.md) | `data/matrix/<matrix>/` | Preprocessing and clustering |
| [Loom files](loom/README.md) | `data/loom/<sample>.loom` | RNA velocity |
| [DESeq2 result tables](../WORKFLOW.md#deseq2-results) | `results/deseq2_results/*DESeq2*.csv` | Enrichment of external DESeq2 results |

Check the [sample table](../README.md#prepare-the-data) before running the workflow. The `matrix` field determines the input folder. The `sample` field identifies cells and links them to loom files.

Keep raw and restricted data out of version control.
