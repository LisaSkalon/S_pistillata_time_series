## WGCNA and temporal dynamics of coral co-expression modules


| Script | Description |
| --- | --- |
| `wgcna.sp.R` | Filters and variance-stabilizes the count matrix, identifies sample outliers, constructs a signed WGCNA network, calculates module eigengenes and membership (kME), and exports gene-level module assignments and candidate hub genes. |
| `WGCNA_splines_manuscript.R` | Reuses the existing network and fits natural-spline mixed-effects models to module eigengenes. Tests temporal variation, depth × time interactions, depth, genetic cluster and morphotype associations, and produces within-depth and pairwise trajectory comparisons. |
|`hub_genes.R` | Identifies hub genes by MM >=0.7, gives top 10 hub genes for each module |
