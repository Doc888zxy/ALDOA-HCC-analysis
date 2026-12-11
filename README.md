# ALDOA in hepatocellular carcinoma macrophages

Eight R and Python scripts used to reproduce selected analyses and plots from archived inputs for the R2 figures. Fig. 1c and S2a run with the counts encoded in the script. The other panels require study inputs described below. Some manuscript panels were edited after plotting.

## Quick start

Run from the repository root. The following command draws the pathway schematic and three-way Venn diagram. The seven region counts are fixed in the source.

```sh
python -m pip install -r requirements.txt
python analysis/F1c_S2a_pathways.py
```

Outputs appear in `outputs/figures/`. Set `ALDOA_OUT` to choose a different output directory. For R scripts, run `Rscript analysis/<filename>` from the repository root. Use absolute paths for the input environment variables in the table. Paths beginning with `rds/` or `results/` are relative to `ALDOA_OUT`.

| Panel | Script | Required input |
|---|---|---|
| 1b | F1b_heatmap.R | `rds/metab_scan.rds`, containing the archived pathway-by-cell-type contrasts and nominal P values. The export includes a fatty-acid control row omitted from R2. |
| 1c, S2a | F1c_S2a_pathways.py | Embedded pathway counts and gene labels. |
| 1d | F1d_plot.R | `results/07_8genes_expr_by_celltype.csv` and `results/07_8genes_NRvsR_by_celltype.csv`. |
| 1e | F1e_expression.R | `ALDOA_CELLS_CSV`, containing ALDOA and ICB_response (CR_PR or SD_PD), and `ALDOA_TEST_CSV`, containing the archived cell-level Wilcoxon P value in column p. The redraw shows medians and quartiles. |
| 1g | F1g_compute_means.R → F1g_cluster_means.py | `MAC_UC_RDS`, an annotated Seurat object with RNA expression, seurat_clusters and macro_subtype. Set `CLUSTER_MEANS_CSV` to the absolute path of the generated `results/05_FBP8_cluster_zscore.csv` for the Python plotting step. |
| S1b | S1b_top_pathways.R | `rds/global_screen.rds`. Selection takes the union of the 30 most variable pathways and the glucose-axis pathways, giving 35 rows in the archived data. |
| S3b | S3b_plot_archived_matrix.R | `DEG_Z_CSV`, the archived gene-by-cell Z-score matrix, and `MAC_LABELS_CSV`, containing cell_id and macro_subtype. This entry reproduces the archived heatmap. The upstream expression object for that matrix remains unverified. |

## Reproduction checks

All eight scripts were run with their specified inputs. The computed Fig. 1g cluster means, the exported Fig. 1g expression matrix and the S1b contrast table matched the archived CSVs byte-for-byte. The cohort plots use the response assignments supplied in the archived inputs. Clinical reconciliation of historical response assignments is pending. The source-derived script names and digests are listed in [SOURCES.tsv](SOURCES.tsv).

Python scripts were tested with Python 3.11.0 and the versions in requirements.txt. The Fig. 1 and S1 R scripts were tested with R 4.5.2, ggplot2 4.0.2, dplyr 1.2.1, tidyr 1.3.2 and Seurat 5.4.0 where required. The S3b heatmap was tested with R 4.3.1, ComplexHeatmap 2.18.0, circlize 0.4.18 and tidyverse 2.0.0.
