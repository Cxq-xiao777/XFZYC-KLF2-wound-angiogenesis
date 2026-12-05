# Multi-Omics Bioinformatic Analysis Code: KLF2/KLF4 and Wound Angiogenesis

Reproducible Python and R analysis scripts accompanying our study on **Xuefu Zhuyu Capsule (XFZYC)** and early wound angiogenesis in a rat model of blood stasis, integrating public cross-species ischemic muscle transcriptomes, endothelial perturbation RNA-seq, chromatin accessibility/3D looping epigenomics, and cross-species promoter motif scanning.

## Public Datasets Analyzed

All datasets are publicly available without restriction:

| Accession | Database | Species | Modality | Role |
| :--- | :--- | :--- | :--- | :--- |
| `GSE289574` | NCBI GEO | *Homo sapiens* | Bulk RNA-seq (gastrocnemius, *n* = 40) | Clinical PAD/CLI differential expression, GSEA/ORA, and co-expression |
| `GSE324978` | NCBI GEO | *Rattus norvegicus* | Bulk RNA-seq (gastrocnemius & soleus, *n* = 20) | Cross-species chronic hindlimb ischemia validation |
| `GSE287118` | NCBI GEO | *Homo sapiens* | Bulk RNA-seq TPM (calf muscle, *n* = 86) | Independent *KLF2*–*KLF4* co-expression validation |
| `GSE266589` | NCBI GEO | *Homo sapiens* | HUVEC bulk RNA-seq (*n* = 6) | Pro-angiogenic endothelial activation (Ad-SRSF1 vs. Ad-GFP) |
| `GSE152897` | NCBI GEO | *Homo sapiens* | PAEC bulk RNA-seq under LSS (*n* = 6) | *KLF2*/*KLF4* double knockdown loss-of-function analysis |
| `GSE152889` | NCBI GEO | *Homo sapiens* | PAEC ATAC-seq union peaks (hg19, *n* = 6) | Open chromatin annotation at angiogenic gene loci |
| `GSE199832` | NCBI GEO | *Homo sapiens* | PAEC H3K27ac HiChIP loops (hg19, *n* = 4) | Differential H3K27ac-associated chromatin looping |
| `GSE195926` | NCBI GEO | *Mus musculus* | Primary EC KLF2/KLF4-FLAG ChIP-seq (mm10) | In vivo endothelial chromatin occupancy |
| `MA1515.2` / `MA0039.5` | JASPAR 2024 CORE | Human & Rat (`hg38`, `rn7`) | Promoter PWM scanning (−2000 to +200 bp) | Putative cross-species promoter binding motif screening |

## Software Environment

- **Python** 3.14.6 (`requests`)
- **R** 4.6.1 (`data.table`, `dplyr`, `tidyr`, `stringr`, `jsonlite`, `limma` 3.68.4, `DESeq2` 1.52.0, `clusterProfiler` 4.20.0, `ReactomePA` 1.56.0, `fgsea` 1.38.0, `org.Hs.eg.db` 3.23.1, `GO.db` 3.23.1, `GenomicRanges` 1.64.0, `Biostrings` 2.80.1, `ggplot2` 4.0.3, `ggrepel` 0.9.8, `patchwork` 1.3.2, `cowplot` 1.2.0)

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
