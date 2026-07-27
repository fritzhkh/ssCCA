# References (Harvard style)

Citations for the methods implemented in this package.

---

Benjamini, Y. and Hochberg, Y. (1995) 'Controlling the false discovery rate: a
practical and powerful approach to multiple testing', *Journal of the Royal
Statistical Society: Series B (Methodological)*, 57(1), pp. 289–300.
doi:10.1111/j.2517-6161.1995.tb02031.x.

Lee, E., Chuang, H.-Y., Kim, J.-W., Ideker, T. and Lee, D. (2008) 'Inferring
pathway activity toward precise disease classification', *PLoS Computational
Biology*, 4(11), e1000217. doi:10.1371/journal.pcbi.1000217.

Savage, S.R., Shi, Z., Liao, Y. and Zhang, B. (2019) 'Graph algorithms for
condensing and consolidating gene set analysis results', *Molecular & Cellular
Proteomics*, 18(8 Suppl 1), pp. S141–S152. doi:10.1074/mcp.TIR118.001263.

Tiganouri, A. (no date) *ChemEquivMapper* [software]. Available at:
https://github.com/tiganouri/ChemEquivMapper (Accessed: 2026).

Tomfohr, J., Lu, J. and Kepler, T.B. (2005) 'Pathway level analysis of gene
expression using singular value decomposition', *BMC Bioinformatics*, 6, 225.
doi:10.1186/1471-2105-6-225.

Wieder, C., Lai, R.P.J. and Ebbels, T.M.D. (2022) 'Single sample pathway
analysis in metabolomics: performance evaluation and application', *BMC
Bioinformatics*, 23, 481. doi:10.1186/s12859-022-05005-1.

---

## Method → reference mapping

| Method / component | Reference | Module |
|---|---|---|
| ChEBI ID annotation (ChemEquivMapper) | Tiganouri (no date) - software, GitHub only | `stage1_annotate` |
| Graph condensing / redundancy reduction | Savage et al. (2019) | `stage2_chebi_dag` |
| SVD / PLAGE class scoring | Tomfohr et al. (2005) | `stage3_score` |
| Combined z-score class scoring | Lee et al. (2008) | `stage3_score` |
| Kernel PCA class scoring | Wieder et al. (2022) | `stage3_score` |
| FDR correction | Benjamini and Hochberg (1995) | `stage3_score` |

Notes: the z-score is attributed to Lee et al. (2008) (no separate Stouffer
citation); ChemEquivMapper has no publication, so it is cited as software.
