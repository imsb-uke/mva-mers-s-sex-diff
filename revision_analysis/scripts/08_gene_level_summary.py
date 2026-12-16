#!/usr/bin/env python
"""Summary of the gene-level sex-difference tests per arm and vaccination.

From the DESeq2 model (04_gene_level_deseq2.R) and the mixed model (05_gene_level_mixed_model.R),
number of genes at FDR < 0.05:
  responsive genes: D1 vs D0 change in females or in males (DESeq2)
  D1 vs D0 change in females and in males (DESeq2)
  sex difference in the D1 vs D0 change (DESeq2 and mixed model)
  female vs male difference at D0 (mixed model)

Inputs:  results/gene_level_deseq2/, results/gene_level_mixed/
Output:  tables/gene_level_summary.csv
"""
import os

import pandas as pd

from paths import RES, TAB

OD = os.path.join(RES, "gene_level_deseq2")
ARMS, VACS = ["SI", "LI"], ["T1", "T2", "T3"]

gl = pd.read_csv(os.path.join(OD, "gene_level_results.csv.gz"))
summ = pd.read_csv(os.path.join(OD, "gene_level_summary.csv")).set_index(["arm", "vaccination", "estimate"])
mx = pd.read_csv(os.path.join(RES, "gene_level_mixed", "mixed_model_summary.csv")).set_index(
    ["arm", "vaccination", "contrast"])

rows = []
for arm in ARMS:
    for vac in VACS:
        b = gl[(gl.arm == arm) & (gl.vaccination == vac)]
        w = b.pivot(index="gene", columns="estimate", values="padj")
        resp = w.index[(w.female_D1_vs_D0 < 0.05) | (w.male_D1_vs_D0 < 0.05)]
        rows.append({
            "arm": arm, "vaccination": vac,
            "n_genes_tested": summ.loc[(arm, vac, "sex_difference_F_minus_M"), "n_genes_tested"],
            "n_responsive_genes": len(resp),
            "n_female_D1_vs_D0_FDR05": summ.loc[(arm, vac, "female_D1_vs_D0"), "n_FDR05"],
            "n_male_D1_vs_D0_FDR05": summ.loc[(arm, vac, "male_D1_vs_D0"), "n_FDR05"],
            "n_sex_difference_FDR05": summ.loc[(arm, vac, "sex_difference_F_minus_M"), "n_FDR05"],
            "n_sex_difference_FDR05_mixed_model": mx.loc[(arm, vac, "response"), "n_FDR05"],
            "n_D0_sex_difference_FDR05_mixed_model": mx.loc[(arm, vac, "D0"), "n_FDR05"],
        })
tab = pd.DataFrame(rows)
tab.to_csv(os.path.join(TAB, "gene_level_summary.csv"), index=False)
print(tab.to_string(index=False))
