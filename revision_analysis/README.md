# Revision analysis

Comparison of females and males for the transcriptional response to vaccination and for antibody
titres, and robustness of the WGCNA modules. Run `THREADS=16 bash run_all.sh` from this folder
after `original_analysis/`. Summary tables are written to `tables/`. Intermediate results,
per-participant values and figures are written to `results/` and `figures/`.

| Step | Script | Content | Paper |
|---|---|---|---|
| 01 | `01_prepare_data.py` | Sample sets, counts, cell-type fractions | |
| 02 | `02_vst.R` | Variance-stabilising transformation | |
| 03 | `03_population.py` | Participants and samples per arm and sex | |
| 04 | `04_gene_level_deseq2.R` | Sex difference in the D1 vs D0 change per gene, DESeq2 with participant as blocking factor | Figure 6D, Table S6 |
| 05 | `05_gene_level_mixed_model.R` | Same comparison with participant as random effect (dream) | |
| 06 | `06_signature_scores.py` | Vaccine-response and ISG scores, sex difference in their change | Results (vaccine-response score) |
| 07 | `07_signature_mixed_model.R` | Scores, mixed model | |
| 08 | `08_gene_level_summary.py` | Number of genes with a sex difference per arm and vaccination | |
| 09 | `09_variance_partitioning.py` | Partitioning of expression variance | |
| 10 | `10_variance_summary_and_cells.py` | Variance partitioning in eight categories, change in estimated cell proportions | |
| 11 | `11_irf7_isg15.py` | IRF7 and ISG15 fold change by sex | Table S6 |
| 12 | `12_deg_counts_and_permutation.R` | Per-sex DEG counts at equal group size, sex-label permutation | Figure 6E, F |
| 13 | `13_wgcna_robustness.R` | WGCNA module-trait FDR, networks rebuilt without each participant | Figure S7 |
| 14 | `14_wgcna_summary.py` | Summary of the WGCNA robustness analysis | |
| 15 | `15_antibody.R` | Antibody titres by sex: regression at each study day, longitudinal mixed model | Figure S2, Table S3 |
| 16 | `16_figures.py` | Figures | Figures 6D-F, S2, S7 |

Main model (step 04), per arm on all three vaccinations:
`counts ~ participant + vaccination + female:vaccination:D1 + male:vaccination:D1`. The sex
difference is the contrast `female:Tk:D1 - male:Tk:D1`.
