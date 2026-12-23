# Ischemic Skeletal Muscle Transcriptome Analysis Code: KLF2/KLF4 and Wound Angiogenesis

Reproducible Python and R analysis scripts accompanying our study on **Xuefu Zhuyu Capsule (XFZYC)** and early wound angiogenesis in a rat model of blood stasis, analyzing parallel human and rat ischemic skeletal muscle transcriptomes.

## Public Transcriptomic Datasets Analyzed

All datasets are publicly available without restriction from NCBI GEO:

| Accession | Database | Species | Modality | Role |
| :--- | :--- | :--- | :--- | :--- |
| `GSE289574` | NCBI GEO | *Homo sapiens* | RiboFree total RNA-seq (gastrocnemius; GEO normalized CPM-scale matrix; 30 independent individuals + 10 paired IC-post follow-ups, total *n* = 40 samples) | Consistent RLE secondary reanalysis (`duplicateCorrelation` + `limma-trend`), genome-wide `CAMERA` (`inter.gene.cor = NA`) & directional `fry` across 4,374 GO:BP sets, normalization/sex/pairing sensitivity suite, secondary ORA, and group-adjusted rank partial co-expression |
| `GSE324978` | NCBI GEO | *Rattus norvegicus* | Poly(A) RNA-seq (gastrocnemius & soleus, *n* = 20) | Parallel rat chronic hindlimb ischemia DESeq2 reanalysis (soleus *Klf4* and *Cd34* upregulation; *Klf2* NS) |
| `GSE287118` | NCBI GEO | *Homo sapiens* | Bulk RNA-seq TPM (calf muscle, *n* = 86) | Independent large-cohort *KLF2*–*KLF4* and *CD34*–*PECAM1* co-expression validation |

## Software Environment & Platform Requirements

- **OS / Graphics (for `03_plot_figure4.R`)**: **macOS** required for publication-grade vector PDF & 600 DPI LZW TIFF export (uses `grDevices::quartz` and `sips`; scripts `01`, `02`, and `04` are cross-platform).
- **Python** 3.14.6 (`requests`)
- **R** 4.6.1 / **Bioconductor** 3.23 (`data.table`, `R.utils` 2.13.0 [required by `data.table::fread` for direct `.gz` input], `dplyr`, `tidyr`, `stringr`, `statmod` 1.5.2 [required by `limma::duplicateCorrelation`], `limma` 3.68.4, `edgeR`, `DESeq2` 1.52.0, `AnnotationDbi`, `org.Hs.eg.db` 3.23.1, `GO.db` 3.23.1, `clusterProfiler` 4.20.0, `ReactomePA` 1.56.0, `ggplot2` 4.0.3, `ggrepel` 0.9.8, `patchwork` 1.3.2, `cowplot` 1.2.0); live simultaneous loading of all 18 packages and `BiocManager::valid()` (`0` packages too new) are recorded in [`sessionInfo_verified.txt`](sessionInfo_verified.txt).

## Statistical & Reproducibility Notes

- **`GSE289574` Composition Normalization & Pairing**: Because GEO deposits a uniform-sum normalized matrix (`GSE289574_norm_counts.txt.gz`, without raw counts) in which unmapped mitochondrial rRNAs vary across clinical stages, the primary secondary reanalysis applies consistent DESeq2-style RLE scaling across the 21,925 annotated deduplicated genes (`m[, j] * 1e6 / (colSums(m)[j] * nf_RLE[j])`), models paired `IC`/`IC-post` subjects with `limma::duplicateCorrelation`, and fits `eBayes(..., trend = TRUE)`. Comprehensive composition (`Orig_CPM`, unweighted `TMM`, `UQ`, `PC-RLE`), `rho = 0` clamping, expression-inferred sex, and atypical-sample (`PK37`) sensitivities are exported in `Table S2`.
- **Correlation-Aware Gene-Set Testing**: GO:BP gene sets are filtered first to `15–500` annotated `org.Hs.eg.db` genes (4,697 sets cached in `local_gobp_sets.rds`) and then to `15–500` expressed genes in `GSE289574`, yielding **4,374 tested sets** (excluding 37 sets with >500 annotated genes, such as `GO:0001525` with 594 annotated / 478 expressed genes). Competitive `limma::camera` (using subject-whitened residuals, `inter.gene.cor = NA`, `trend.var = TRUE`) and supporting self-contained `limma::fry` (`block`, `correlation`, `trend = TRUE`) are evaluated across all 4,374 sets. Standard hypergeometric ORA (`clusterProfiler` / `ReactomePA`, evaluated across all `org.Hs.eg.db` BP terms without the 500-gene pre-filter) is retained solely as secondary descriptive context in `Table S2`.
- **Co-expression Controls**: Pairwise two-sided Spearman correlations and clinical-group-adjusted rank partial correlations (`df = n - k - 2`) are evaluated on the *n* = 30 independent `GSE289574` baseline subjects and *n* = 86 `GSE287118` subjects (`BH21` multiplicity adjustment across the 21 pairwise tests), complemented by within-subgroup Spearman correlations in `Table S2`.

## Execution Order

Run all scripts sequentially from the repository root directory:

```bash
python3 scripts/01_download_data.py
Rscript scripts/02_analyze_tissue_transcriptome.R
Rscript scripts/03_plot_figure4.R
python3 scripts/04_export_supplementary_tables.py
```

## Outputs

- `figures/`: Publication-grade Figure 4 (600 DPI LZW TIFF, vector PDF, 300 DPI PNG) and individual panels (`panels/Fig4A`–`Fig4F`).
- `supplementary_tables/`: Processed multi-sheet black-and-white borderless Excel workbooks (`Table_S1`–`Table_S2`) and UTF-8 CSV backups.

## License

This code is released under the MIT License (see `LICENSE`).
