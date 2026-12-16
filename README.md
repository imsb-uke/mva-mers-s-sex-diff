# Sex differences in immune responses to the MVA-MERS-S vaccine

Analysis code for the whole-blood transcriptome and antibody analyses of the paper.

| Folder | Content |
|---|---|
| `original_analysis/` | PCA, differential expression per sex, clustering of differentially expressed genes, WGCNA |
| `revision_analysis/` | Comparison of females and males: transcriptional response to vaccination, antibody titres, robustness of the WGCNA modules |
| `environment/` | Conda environments (R and Python) |
| `data/` | Input tables, not included (see `data/README.md`) |

## Run

```
mamba env create -f environment/r_environment.yml
mamba env create -f environment/python_environment.yml
export PYTHON="conda run --no-capture-output -n mva_mers_sex_py python"
export RSCRIPT="conda run --no-capture-output -n mva_mers_sex_r Rscript"
cd original_analysis && bash run_all.sh && cd ..
cd revision_analysis && THREADS=16 bash run_all.sh
```

Run `original_analysis/` first, because `revision_analysis/` reads its WGCNA networks. Each
script starts with a description of its inputs, methods and outputs. Outputs are written to
`results/`, `figures/` and `logs/` of each analysis folder.

## License

MIT
