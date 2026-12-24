## Stylophora-specific gene set enrichment

`gene_set_enrichment.sp.R` — tests the overrepresentation of biomineralization and cell-type-specific gene sets within WGCNA modules using Fisher’s exact tests with BH correction. All genes included in WGCNA serve as the background universe.

**Output files:**

- `WGCNA_Fisher_gene_sets.csv` — enrichment results for each module–gene set combination, including observed and expected overlap, fold enrichment, odds ratio, *p*-value, FDR and overlapping gene IDs.
- `WGCNA_enriched_genes_all.csv` — combined table of genes contributing to all significant enrichments.
