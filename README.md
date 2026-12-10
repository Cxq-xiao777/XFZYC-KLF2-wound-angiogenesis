# Multi-Omics Bioinformatic Analysis Code: KLF2/KLF4 and Wound Angiogenesis

Reproducible Python and R analysis scripts accompanying our study on **Xuefu Zhuyu Capsule (XFZYC)** and early wound angiogenesis in a rat model of blood stasis, integrating public cross-species ischemic muscle transcriptomes, endothelial perturbation RNA-seq, chromatin accessibility/3D looping epigenomics, and cross-species promoter motif scanning.

## Public Datasets Analyzed

All datasets are publicly available without restriction:

| Accession | Database | Species | Modality | Role |
| :--- | :--- | :--- | :--- | :--- |
| `GSE289574` | NCBI GEO | *Homo sapiens* | Bulk RNA-seq (gastrocnemius; 30 independent individuals + 10 paired IC-post follow-ups, total *n* = 40 samples) | Clinical PAD/CLI mixed+trend differential expression (`duplicateCorrelation`), 3-group independent Kruskal–Wallis, GSEA/ORA, and partial/subgroup co-expression |
| `GSE324978` | NCBI GEO | *Rattus norvegicus* | Bulk RNA-seq (gastrocnemius & soleus, *n* = 20) | Cross-species chronic hindlimb ischemia validation |
| `GSE287118` | NCBI GEO | *Homo sapiens* | Bulk RNA-seq TPM (calf muscle, *n* = 86) | Independent *KLF2*–*KLF4* group-adjusted partial & subgroup co-expression validation |
| `GSE266589` | NCBI GEO | *Homo sapiens* | HUVEC bulk RNA-seq (*n* = 6) | Pro-angiogenic endothelial activation (Ad-SRSF1 vs. Ad-GFP) |
| `GSE152897` | NCBI GEO | *Homo sapiens* | PAEC bulk RNA-seq under LSS (*n* = 6) | *KLF2*/*KLF4* double knockdown loss-of-function analysis |
| `GSE152889` | NCBI GEO | *Homo sapiens* | PAEC ATAC-seq union peaks (hg19, *n* = 6) | Open chromatin annotation at angiogenic gene loci |
| `GSE199832` | NCBI GEO | *Homo sapiens* | PAEC H3K27ac HiChIP loops (hg19, *n* = 4) | Pre-called differential H3K27ac-associated chromatin looping |
| `GSE195926` | NCBI GEO | *Mus musculus* | Primary EC KLF2/KLF4-FLAG ChIP-seq (mm10) | In vivo endothelial chromatin occupancy |
| `MA1515.2` / `MA0039.5` | JASPAR 2024 CORE | Human & Rat (`GRCh38/hg38`, `GRCr8`) | Promoter PWM scanning (−2000 to +200 bp) | Putative cross-species promoter binding motif screening with 1,000-permutation mononucleotide & first-order Markov dinucleotide/CpG-approximating null tests |

## Software Environment & Platform Requirements

- **OS / Graphics (for `04_plot_figure4.R` and `05_plot_figure7.R`)**: **macOS** required for publication-grade vector PDF & 600 DPI LZW TIFF export (uses `grDevices::quartz` and `sips`; scripts `01`–`03` and `06` are cross-platform).
- **Python** 3.14.6 (`requests`)
- **R** 4.6.1 (`data.table`, `dplyr`, `tidyr`, `stringr`, `jsonlite`, `statmod` [required by `limma::duplicateCorrelation`], `limma` 3.68.4, `DESeq2` 1.52.0, `clusterProfiler` 4.20.0, `ReactomePA` 1.56.0, `fgsea` 1.38.0, `org.Hs.eg.db` 3.23.1, `GO.db` 3.23.1, `GenomicRanges` 1.64.0, `Biostrings` 2.80.1, `ggplot2` 4.0.3, `ggrepel` 0.9.8, `patchwork` 1.3.2, `cowplot` 1.2.0)

## Statistical & Reproducibility Notes

- **`GSE289574` Pairing & Heteroscedasticity Handling**: Differential expression models subject-level pairing (`IC` vs. `IC-post`) using `limma::duplicateCorrelation` and accommodates the RNA-seq mean–variance relationship with `eBayes(..., trend = TRUE)`. Omnibus non-parametric comparisons (`3-grp KW`) and Fig 4F correlation matrices restrict to the *n* = 30 independent baseline individuals (`Control`, `IC`, `CLI`), with BH multiplicity adjustment applied across target genes/pairs; paired `IC` vs. `IC-post` comparisons use two-sided paired Wilcoxon signed-rank tests.
- **Co-expression & Promoter Motif Controls**: Partial Spearman/rank correlations adjust for clinical group covariates (`df = n − k − 2`) alongside within-subgroup correlations. Promoter motif enrichment is benchmarked against both mononucleotide GC-preserving and first-order Markov dinucleotide/CpG-approximating null sequences (1,000 permutations each). Live Ensembl/GEO queries may vary slightly if external annotations update after cached download.

## Execution Order

Run all scripts sequentially from the repository root directory:

```bash
python3 scripts/01_download_data.py
Rscript scripts/02_analyze_tissue_transcriptome.R
Rscript scripts/03_analyze_ec_and_regulation.R
Rscript scripts/04_plot_figure4.R
Rscript scripts/05_plot_figure7.R
python3 scripts/06_export_supplementary_tables.py
```

## Outputs

- `figures/`: Publication-grade Figure 4 and Figure 7 (600 DPI TIFF, vector PDF, 300 DPI PNG) and individual panels.
- `supplementary_tables/`: Processed multi-sheet Excel workbooks (`Table_S1`–`Table_S4`) and UTF-8 CSV backups.

## License

This code is released under the MIT License (see `LICENSE`).
