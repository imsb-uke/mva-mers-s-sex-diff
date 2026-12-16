# Original analysis

Whole-blood RNA-seq analyses: PCA, differential expression per sex, clustering of differentially
expressed genes (DEGs) and WGCNA. Run `bash run_all.sh` from this folder. Outputs are written to
`results/` and `figures/`.

| Step | Script | Content | Paper |
|---|---|---|---|
| 01 | `01_sample_set.py` | Sample sets: analysis (138), PCA (174), WGCNA (160) | |
| 02 | `02_vst.R` | Variance-stabilising transformation (DESeq2) | |
| 03 | `03_pca.py` | PCA on the 2,000 most variable genes | Figure 4 |
| 04 | `04_deseq2_per_sex.R` | DESeq2 D1 vs D0 per arm, vaccination and sex, design `~ Timepoint` | Figures 5 and 6A, C |
| 05 | `05_deg_tables_and_counts.py` | DEG tables (adjusted p ≤ 0.05, fold change ≥ 1.5) and counts | Figure 5 |
| 06 | `06_de_gene_clustering.py` | Clustering of the DEGs, heatmap, Enrichr GO terms per cluster | Figures 5 and S6 |
| 07 | `07_wgcna_input.py` | WGCNA input (10,000 genes, 80 samples per arm) | |
| 08 | `08_wgcna.R` | WGCNA networks and module-trait correlations | Figure 7A |
| 09 | `09_wgcna_modules.py` | Module codes, gene lists, module-trait heatmaps | Figure 7A |
| 10 | `10_wgcna_module_enrichment.R` | GO enrichment of the modules (clusterProfiler) | Figure 7B |
| 11 | `11_figure6_tables.py` | Tables for Figure 6 (TPM, per-participant fold changes) | Figure 6B |

Step 06 queries the Enrichr web service and needs internet access.
