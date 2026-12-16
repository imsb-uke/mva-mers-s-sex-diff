#!/usr/bin/env python
"""Summary of the WGCNA robustness analysis (13_wgcna_robustness.R), per arm.

  module-trait cells of the matrix of Figure 7A: number tested, p < 0.05, BH-FDR < 0.05
  the vaccine-induced modules SI M19 and LI M23: size and median Jaccard index with the
    best-matching module when the network is rebuilt without one participant

Input:  results/wgcna_robustness/
Output: tables/wgcna_summary.csv
"""
import os

import pandas as pd

from paths import RES, TAB

W = os.path.join(RES, "wgcna_robustness")
mt = pd.read_csv(os.path.join(W, "module_trait_with_FDR.csv"))
jac = pd.read_csv(os.path.join(W, "loso_module_reconstruction_jaccard.csv"))
HIGHLIGHT = {"SI": "M19", "LI": "M23"}

rows = []
for arm in ["SI", "LI"]:
    t, j = (x[x.arm == arm] for x in (mt, jac))
    h = j[j.module == HIGHLIGHT[arm]].iloc[0]
    rows += [
        (arm, "Module-trait cells tested (matrix of Figure 7A)", len(t)),
        (arm, "Cells with nominal p < 0.05", int((t.p < 0.05).sum())),
        (arm, "Cells with FDR < 0.05", int((t.p_BH_matrix < 0.05).sum())),
        (arm, f"{HIGHLIGHT[arm]}: genes", int(h.n_genes)),
        (arm, f"{HIGHLIGHT[arm]}: median Jaccard index when one participant is left out", round(h.jaccard_LOSO_median, 2)),
    ]
out = pd.DataFrame(rows, columns=["arm", "measure", "value"], dtype=object)
out.to_csv(os.path.join(TAB, "wgcna_summary.csv"), index=False)
print(out.to_string(index=False))
