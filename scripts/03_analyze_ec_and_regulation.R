#!/usr/bin/env Rscript
# Stage 3 Step 3: Analyze Endothelial Transcriptomes (GSE266589, GSE152897),
# Chromatin Accessibility / HiChIP Loops / ChIP-seq Peaks (GSE152889, GSE199832, GSE195926),
# and Cross-Species JASPAR Promoter Binding (hg38 & GRCr8).

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(DESeq2)
  library(org.Hs.eg.db)
  library(GO.db)
  library(AnnotationDbi)
  library(clusterProfiler)
  library(fgsea)
  library(Biostrings)
  library(GenomicRanges)
  library(jsonlite)
})

base_dir <- normalizePath(".", mustWork = TRUE)
raw_dir  <- file.path(base_dir, "data", "raw")
proc_dir <- file.path(base_dir, "data", "processed")

gobp_rds <- file.path(proc_dir, "local_gobp_sets.rds")
if (!file.exists(gobp_rds)) {
  stop("Missing local_gobp_sets.rds; please run 02_analyze_tissue_transcriptome.R first.")
}
go_list <- readRDS(gobp_rds)

cat("=== [1/4] Analyzing GSE266589 (HUVEC Ad-SRSF1 vs Ad-GFP, n=6) ===\n")
raw_266 <- fread(file.path(raw_dir, "GSE266589_raw_counts.txt.gz"))
sym_266 <- raw_266[[1]]
cnt_266 <- round(as.matrix(raw_266[, -1, with = FALSE]))
keep_266 <- !is.na(sym_266) & sym_266 != ""
cnt_266 <- cnt_266[keep_266, , drop = FALSE]
sym_266 <- sym_266[keep_266]
ord_266 <- order(rowSums(cnt_266), decreasing = TRUE)
cnt_266 <- cnt_266[ord_266, , drop = FALSE]
sym_266 <- sym_266[ord_266]
dup_266 <- duplicated(sym_266)
cnt_266 <- cnt_266[!dup_266, , drop = FALSE]
rownames(cnt_266) <- sym_266[!dup_266]
cnt_266 <- cnt_266[rowSums(cnt_266) >= 10, , drop = FALSE]

cold_266 <- data.frame(
  condition = factor(ifelse(grepl("^SRSF1", colnames(cnt_266)), "SRSF1", "Ctrl"), levels = c("Ctrl", "SRSF1")),
  row.names = colnames(cnt_266)
)
dds_266  <- DESeq(DESeqDataSetFromMatrix(cnt_266, cold_266, ~condition), quiet = TRUE)
res_266  <- as.data.frame(results(dds_266, contrast = c("condition", "SRSF1", "Ctrl")))
res_266$symbol <- rownames(res_266)
res_266  <- res_266[order(res_266$pvalue), ]
norm_266 <- counts(dds_266, normalized = TRUE)
fwrite(res_266, file.path(proc_dir, "GSE266589_DESeq2_results.tsv"), sep = "\t")

targets_266 <- intersect(c("KLF2", "KLF4", "ATF3", "ANGPT2", "ANGPT1", "CD34", "DLL4", "NOTCH1", "VEGFA", "NOS3"), rownames(norm_266))
norm_266_df <- as.data.frame(t(norm_266[targets_266, , drop = FALSE]))
norm_266_df$sample_id <- rownames(norm_266_df)
norm_266_df$condition <- as.character(cold_266[norm_266_df$sample_id, "condition"])
fwrite(norm_266_df, file.path(proc_dir, "GSE266589_target_norm_counts.tsv"), sep = "\t")
print(res_266[c("KLF2", "KLF4", "ATF3", "ANGPT2", "CD34"), c("baseMean", "log2FoldChange", "pvalue", "padj")])

cat("\n=== [2/4] Analyzing GSE152897 (Human PAEC siKLF2/4 vs siControl under LSS, n=6) ===\n")
raw_152 <- read.table(
  gzfile(file.path(raw_dir, "GSE152897_LSS_siKLF_vs_siC.RNAseq.geneCounts.matrix.gz")),
  header = TRUE, sep = "\t", row.names = 1, check.names = FALSE
)
cnt_152 <- round(as.matrix(raw_152))
cnt_152 <- cnt_152[rowSums(cnt_152) >= 10, , drop = FALSE]
cold_152 <- data.frame(
  condition = factor(ifelse(grepl("^LK", colnames(cnt_152)), "siKLF", "siControl"), levels = c("siControl", "siKLF")),
  row.names = colnames(cnt_152)
)
dds_152 <- DESeq(DESeqDataSetFromMatrix(cnt_152, cold_152, ~condition), quiet = TRUE)
res_152 <- as.data.frame(results(dds_152, contrast = c("condition", "siKLF", "siControl")))
res_152$ensembl_id <- sub("[.].*", "", rownames(res_152))
res_152$symbol <- suppressMessages(mapIds(
  org.Hs.eg.db,
  keys = res_152$ensembl_id,
  column = "SYMBOL",
  keytype = "ENSEMBL",
  multiVals = "first"
))
res_152_ord <- res_152[order(res_152$pvalue), ]
fwrite(res_152_ord, file.path(proc_dir, "GSE152897_DESeq2_results.tsv"), sep = "\t")

vst_152 <- assay(vst(dds_152, blind = FALSE))
rownames(vst_152) <- sub("[.].*", "", rownames(vst_152))
# Map target symbols cleanly via verified Ensembl IDs
heatmap_ens <- c(
  DLL4   = "ENSG00000128917",
  ANGPT2 = "ENSG00000091879",
  UNC5B  = "ENSG00000107731",
  CXCR4  = "ENSG00000121966",
  SOX17  = "ENSG00000164736",
  APLN   = "ENSG00000171388",
  PGF    = "ENSG00000119630",
  ESM1   = "ENSG00000164283",
  FLT4   = "ENSG00000037280",
  NRP1   = "ENSG00000099250",
  VEGFA  = "ENSG00000112715",
  NOS3   = "ENSG00000164867",
  KLF2   = "ENSG00000127528",
  KLF4   = "ENSG00000136826"
)
vst_sub <- as.data.frame(vst_152[heatmap_ens, , drop = FALSE])
vst_sub$symbol <- names(heatmap_ens)
res_sub <- res_152_ord[match(heatmap_ens, res_152_ord$ensembl_id), c("log2FoldChange", "pvalue", "padj")]
vst_sub <- cbind(vst_sub, res_sub)
fwrite(vst_sub, file.path(proc_dir, "GSE152897_vst_targets.tsv"), sep = "\t")

# ORA on UP-regulated DEGs (log2FC > 0.5 & pvalue < 0.05)
univ_152 <- unique(na.omit(res_152$symbol))
up_152   <- unique(na.omit(res_152$symbol[res_152$log2FoldChange > 0.5 & res_152$pvalue < 0.05]))
cat(sprintf("GSE152897 UP DEGs (log2FC > 0.5 & p < 0.05): %d\n", length(up_152)))
ego_up_152 <- enrichGO(
  gene = up_152,
  universe = univ_152,
  OrgDb = org.Hs.eg.db,
  keyType = "SYMBOL",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.2
)
ora_up_df <- as.data.frame(ego_up_152)
fwrite(ora_up_df, file.path(proc_dir, "GSE152897_siKLF_ORA_UP_GOBP.tsv"), sep = "\t")
print(ora_up_df[grepl("angiogen|vascul|endothel|branching|chemotaxis", ora_up_df$Description, ignore.case = TRUE), c("ID", "Description", "Count", "pvalue", "p.adjust")])

# GSEA on GSE152897 ranked by Wald stat
r152_clean <- res_152[!is.na(res_152$symbol) & !is.na(res_152$stat), ]
r152_clean <- r152_clean[order(abs(r152_clean$stat), decreasing = TRUE), ]
r152_clean <- r152_clean[!duplicated(r152_clean$symbol), ]
ranks_152  <- sort(setNames(r152_clean$stat, r152_clean$symbol), decreasing = TRUE)
set.seed(42)
gsea_152 <- fgseaMultilevel(
  pathways = go_list,
  stats = ranks_152,
  minSize = 15,
  maxSize = 500,
  nPermSimple = 5000,
  eps = 0
)
gsea_152_df <- as.data.frame(gsea_152)
gsea_152_df$GO_ID       <- sub(" \\| .*", "", gsea_152_df$pathway)
gsea_152_df$Description <- sub("^GO:[0-9]+ \\| ", "", gsea_152_df$pathway)
gsea_152_df$leadingEdge <- sapply(gsea_152_df$leadingEdge, paste, collapse = ";")
gsea_152_df <- gsea_152_df[order(gsea_152_df$pval), ]
fwrite(gsea_152_df, file.path(proc_dir, "GSE152897_siKLF_GSEA_GOBP.tsv"), sep = "\t")
print(gsea_152_df[gsea_152_df$GO_ID == "GO:0016525", c("GO_ID", "Description", "size", "NES", "pval", "padj")])

cat("\n=== [3/4] Annotating ATAC-seq (GSE152889), HiChIP (GSE199832) & ChIP-seq (GSE195926) ===\n")
hg19_models <- fromJSON(file.path(raw_dir, "hg19_gene_models.json"))
hg19_models <- hg19_models[intersect(c("VEGFA", "NOS3", "CD34"), names(hg19_models))]
hg19_loci <- data.frame(
  gene   = c("VEGFA", "NOS3", "CD34", "DLL4", "NOTCH1", "ANGPT2"),
  chrom  = c(hg19_models$VEGFA$chrom, hg19_models$NOS3$chrom, hg19_models$CD34$chrom, "chr15", "chr9", "chr8"),
  start  = c(hg19_models$VEGFA$start, hg19_models$NOS3$start, hg19_models$CD34$start, 41221531, 139388896, 6357172),
  end    = c(hg19_models$VEGFA$end,   hg19_models$NOS3$end,   hg19_models$CD34$end,   41231255, 139440238, 6420930),
  tss    = c(hg19_models$VEGFA$tss,   hg19_models$NOS3$tss,   hg19_models$CD34$tss,   41221531, 139440238, 6420930),
  strand = c(hg19_models$VEGFA$strand, hg19_models$NOS3$strand, hg19_models$CD34$strand, "+", "-", "-"),
  stringsAsFactors = FALSE
)

atac_bed <- fread(file.path(raw_dir, "GSE152889_ATAC.LSS.siKLF_vs_siCon.union.peaks.bed.gz"),
                  col.names = c("chrom", "peak_start", "peak_end"))
atac_hits <- list()
for (i in seq_len(nrow(hg19_loci))) {
  lc <- hg19_loci[i, ]
  sub <- atac_bed[chrom == lc$chrom & peak_end >= (lc$start - 25000) & peak_start <= (lc$end + 25000)]
  if (nrow(sub) > 0) {
    mid <- (sub$peak_start + sub$peak_end) / 2
    dist_tss <- (mid - lc$tss) * ifelse(lc$strand == "+", 1, -1)
    sub$gene <- lc$gene
    sub$genome <- "hg19"
    sub$dist_to_TSS <- round(dist_tss)
    sub$region_class <- ifelse(abs(dist_tss) <= 5000, "Promoter (±5 kb)", "Gene body / Flanking (±25 kb)")
    atac_hits[[length(atac_hits) + 1]] <- as.data.frame(sub)
  }
}
atac_hits_df <- bind_rows(atac_hits)
fwrite(atac_hits_df, file.path(proc_dir, "chromatin_ATAC_peaks_hg19.tsv"), sep = "\t")

hichip_df <- fread(file.path(raw_dir, "GSE199832_HiChIP_KLF_RNAi_DiffLoops.bed.gz"))
loop_hits <- list()
for (i in seq_len(nrow(hg19_loci))) {
  lc <- hg19_loci[i, ]
  sub <- hichip_df[chr1 == lc$chrom & (
    (end1 >= (lc$start - 100000) & start1 <= (lc$end + 100000)) |
    (end2 >= (lc$start - 100000) & start2 <= (lc$end + 100000))
  )]
  if (nrow(sub) > 0) {
    sub$gene <- lc$gene
    sub$genome <- "hg19"
    sub$anchor1_mid <- (sub$start1 + sub$end1) / 2
    sub$anchor2_mid <- (sub$start2 + sub$end2) / 2
    loop_hits[[length(loop_hits) + 1]] <- as.data.frame(sub)
  }
}
loop_hits_df <- bind_rows(loop_hits)
fwrite(loop_hits_df, file.path(proc_dir, "chromatin_HiChIP_loops_hg19.tsv"), sep = "\t")
print(table(loop_hits_df$gene))

# mm10 ChIP-seq peaks (GSE195926)
mm10_loci <- data.frame(
  gene   = c("Vegfa", "Nos3", "Cd34", "Dll4", "Notch1"),
  chrom  = c("chr17", "chr5", "chr1", "chr2", "chr2"),
  start  = c(46016997, 24368356, 194774636, 119334173, 26457903),
  end    = c(46032363, 24388043, 194800779, 119344446, 26516663),
  tss    = c(46032363, 24368356, 194774636, 119334173, 26516663),
  strand = c("-", "+", "+", "+", "-"),
  stringsAsFactors = FALSE
)
chip_files <- c(
  Heart_KLF2_FLAG = "GSE195926_H_K2FLAG.narrowPeak.gz",
  Lung_KLF2_FLAG  = "GSE195926_L_K2FLAG.narrowPeak.gz",
  Heart_KLF4_FLAG = "GSE195926_H_K4FLAG.narrowPeak.gz",
  Lung_KLF4_FLAG  = "GSE195926_L_K4FLAG.narrowPeak.gz"
)
chip_hits <- list()
for (nm in names(chip_files)) {
  pk <- fread(file.path(raw_dir, chip_files[[nm]]),
              col.names = c("chrom", "start", "end", "name", "score", "strand_pk", "signalValue", "pValue", "qValue", "peak"))
  for (i in seq_len(nrow(mm10_loci))) {
    lc <- mm10_loci[i, ]
    sub <- pk[chrom == lc$chrom & end >= (lc$start - 50000) & start <= (lc$end + 50000)]
    if (nrow(sub) > 0) {
      mid <- (sub$start + sub$end) / 2
      sub$dataset <- nm
      sub$gene    <- lc$gene
      sub$genome  <- "mm10"
      sub$dist_to_TSS <- round((mid - lc$tss) * ifelse(lc$strand == "+", 1, -1))
      chip_hits[[length(chip_hits) + 1]] <- as.data.frame(sub)
    }
  }
}
chip_hits_df <- bind_rows(chip_hits)
fwrite(chip_hits_df, file.path(proc_dir, "chromatin_ChIP_peaks_mm10.tsv"), sep = "\t")

cat("\n=== [4/4] Running Cross-Species JASPAR Promoter Scanning (hg38 & GRCr8) ===\n")
j2 <- fromJSON(file.path(raw_dir, "JASPAR_MA1515.2_KLF2.json"))
j4 <- fromJSON(file.path(raw_dir, "JASPAR_MA0039.5_KLF4.json"))

build_pwm <- function(pfm_list, tf_label, matrix_id) {
  m <- rbind(A = pfm_list$A, C = pfm_list$C, G = pfm_list$G, T = pfm_list$T)
  cs <- colSums(m)
  prob <- sweep(m + 0.8 * 0.25, 2, cs + 0.8, "/")
  # Shannon information content per position: IC = 2 + sum(p * log2(p))
  ic_pos <- 2 + colSums(prob * log2(prob))
  ic_mat <- sweep(prob, 2, ic_pos, "*")
  ic_df  <- as.data.frame(t(ic_mat))
  ic_df$pos <- seq_len(nrow(ic_df))
  ic_df$TF  <- tf_label
  ic_df$matrix_id <- matrix_id
  ic_long <- pivot_longer(ic_df, cols = c("A", "C", "G", "T"), names_to = "base", values_to = "bits")
  pwm <- log2(prob / 0.25)
  list(prob = prob, pwm = pwm, ic_long = as.data.frame(ic_long))
}

scan_promoters <- function(fa_path, pwm_mat, tf_label, matrix_id, min_rel = 0.85,
                           target_genes_upper = c("VEGFA", "NOS3", "CD34")) {
  seqs <- readDNAStringSet(fa_path)
  col_min <- sum(apply(pwm_mat, 2, min))
  col_max <- sum(apply(pwm_mat, 2, max))
  min_raw <- col_min + min_rel * (col_max - col_min)
  res <- list()
  for (i in seq_along(seqs)) {
    parts <- strsplit(names(seqs)[i], "|", fixed = TRUE)[[1]]
    sp <- parts[1]; sym <- parts[2]; build <- parts[3]
    if (!(toupper(sym) %in% target_genes_upper)) next
    seq_pos <- seqs[[i]]
    for (st in c("+", "-")) {
      pm <- if (st == "+") pwm_mat else reverseComplement(pwm_mat)
      hits <- matchPWM(pm, seq_pos, min.score = min_raw, with.score = TRUE)
      if (length(hits) > 0) {
        sc  <- mcols(hits)$score
        rel <- (sc - col_min) / (col_max - col_min)
        mseq <- if (st == "+") as.character(hits) else as.character(reverseComplement(DNAStringSet(as.character(hits))))
        res[[length(res) + 1]] <- data.frame(
          TF = tf_label,
          matrix_id = matrix_id,
          species = ifelse(sp == "homo_sapiens", "Human", "Rat"),
          species_latin = sp,
          genome_build = build,
          gene = sym,
          gene_upper = toupper(sym),
          strand = st,
          start_in_prom = start(hits),
          end_in_prom   = end(hits),
          pos_rel_TSS   = start(hits) - 2001L,
          matched_seq   = mseq,
          raw_score     = round(sc, 4),
          rel_score     = round(rel, 4),
          high_conf     = rel >= 0.90,
          stringsAsFactors = FALSE
        )
      }
    }
  }
  bind_rows(res)
}

p2 <- build_pwm(j2$pfm, "KLF2", "MA1515.2")
p4 <- build_pwm(j4$pfm, "KLF4", "MA0039.5")
ic_all <- bind_rows(p2$ic_long, p4$ic_long)
fwrite(ic_all, file.path(proc_dir, "JASPAR_motif_IC_tables.tsv"), sep = "\t")

fa_path <- file.path(raw_dir, "promoters_hg38_grcr8.fa")
jaspar_sites <- bind_rows(
  scan_promoters(fa_path, p2$pwm, "KLF2", "MA1515.2", 0.85),
  scan_promoters(fa_path, p4$pwm, "KLF4", "MA0039.5", 0.85)
)
jaspar_sites <- jaspar_sites[order(jaspar_sites$species, jaspar_sites$gene_upper, -jaspar_sites$rel_score), ]
fwrite(jaspar_sites, file.path(proc_dir, "JASPAR_promoter_binding_sites.tsv"), sep = "\t")
print(
  jaspar_sites %>%
    group_by(TF, species, gene) %>%
    summarise(n_85 = n(), n_90 = sum(high_conf), max_rel_score = max(rel_score), .groups = "drop")
)

# R3: 1,000-permutation mononucleotide GC-preserving & 1st-order Markov dinucleotide/CpG-approximating null tests
shuffled_null_promoters <- function(fa_path, p2_pwm, p4_pwm, sites_df, n_perm = 1000L, seed = 42L,
                                    target_genes_upper = c("VEGFA", "NOS3", "CD34")) {
  set.seed(seed)
  seqs <- readDNAStringSet(fa_path)
  pwm_list <- list(KLF2 = p2_pwm, KLF4 = p4_pwm)
  count_hits <- function(dna_str, pwm, rc, min_raw) {
    length(matchPWM(pwm, dna_str, min.score = min_raw)) +
      length(matchPWM(rc, dna_str, min.score = min_raw))
  }
  gen_markov <- function(chars) {
    n <- length(chars)
    bases <- c("A", "C", "G", "T")
    tab <- table(factor(chars[-n], bases), factor(chars[-1], bases))
    probs <- sweep(tab + 0.5, 1, rowSums(tab + 0.5), "/")
    cum_probs <- t(apply(probs, 1, cumsum))
    out <- character(n)
    out[1] <- sample(chars, 1)
    u <- runif(n - 1L)
    for (k in 2:n) {
      out[k] <- bases[findInterval(u[k - 1L], cum_probs[out[k - 1L], ], rightmost.closed = TRUE) + 1L]
    }
    DNAString(paste0(out, collapse = ""))
  }
  rows <- list()
  for (i in seq_along(seqs)) {
    parts <- strsplit(names(seqs)[i], "|", fixed = TRUE)[[1]]
    sp_latin <- parts[1]; sym <- parts[2]; build <- parts[3]
    if (!(toupper(sym) %in% target_genes_upper)) next
    sp_label <- ifelse(sp_latin == "homo_sapiens", "Human", "Rat")
    dna <- seqs[[i]]
    chars <- strsplit(as.character(dna), "")[[1]]
    len_bp <- length(chars)
    gc_pct <- round(mean(chars %in% c("G", "C")) * 100, 2)
    obs_cpg <- countPattern("CG", dna)
    shufs <- lapply(seq_len(n_perm), function(b) DNAString(paste0(sample(chars), collapse = "")))
    dinucs <- lapply(seq_len(n_perm), function(b) gen_markov(chars))
    mono_cpg  <- round(mean(vapply(shufs, function(x) countPattern("CG", x), integer(1))), 2)
    dinuc_cpg <- round(mean(vapply(dinucs, function(x) countPattern("CG", x), integer(1))), 2)
    stopifnot(abs(dinuc_cpg - obs_cpg) <= 4)
    for (tf in names(pwm_list)) {
      pwm <- pwm_list[[tf]]
      rc  <- reverseComplement(pwm)
      cmin <- sum(apply(pwm, 2, min))
      cmax <- sum(apply(pwm, 2, max))
      m85 <- cmin + 0.85 * (cmax - cmin)
      m90 <- cmin + 0.90 * (cmax - cmin)
      obs85 <- count_hits(dna, pwm, rc, m85)
      obs90 <- count_hits(dna, pwm, rc, m90)
      s85 <- vapply(shufs, count_hits, integer(1), pwm = pwm, rc = rc, min_raw = m85)
      s90 <- vapply(shufs, count_hits, integer(1), pwm = pwm, rc = rc, min_raw = m90)
      d85 <- vapply(dinucs, count_hits, integer(1), pwm = pwm, rc = rc, min_raw = m85)
      d90 <- vapply(dinucs, count_hits, integer(1), pwm = pwm, rc = rc, min_raw = m90)
      sub_sites <- sites_df[sites_df$TF == tf & sites_df$species == sp_label & sites_df$gene == sym, ]
      stopifnot(obs85 == nrow(sub_sites), obs90 == sum(sub_sites$high_conf))
      rows[[length(rows) + 1]] <- data.frame(
        TF = tf,
        matrix_id = ifelse(tf == "KLF2", "MA1515.2", "MA0039.5"),
        species = sp_label,
        genome_build = build,
        gene = sym,
        promoter_len_bp = len_bp,
        gc_pct = gc_pct,
        obs_cpg = obs_cpg,
        mono_mean_cpg = mono_cpg,
        dinuc_mean_cpg = dinuc_cpg,
        obs_n85 = obs85,
        shuf_mean_n85 = round(mean(s85), 3),
        shuf_sd_n85   = round(sd(s85), 3),
        fold_enrich_85 = round(obs85 / max(mean(s85), 1e-6), 3),
        emp_p_85 = (sum(s85 >= obs85) + 1) / (n_perm + 1),
        dinuc_mean_n85 = round(mean(d85), 3),
        dinuc_sd_n85   = round(sd(d85), 3),
        dinuc_fold_85  = round(obs85 / max(mean(d85), 1e-6), 3),
        dinuc_emp_p_85 = (sum(d85 >= obs85) + 1) / (n_perm + 1),
        obs_n90 = obs90,
        shuf_mean_n90 = round(mean(s90), 3),
        shuf_sd_n90   = round(sd(s90), 3),
        fold_enrich_90 = round(obs90 / max(mean(s90), 1e-6), 3),
        emp_p_90 = (sum(s90 >= obs90) + 1) / (n_perm + 1),
        dinuc_mean_n90 = round(mean(d90), 3),
        dinuc_sd_n90   = round(sd(d90), 3),
        dinuc_fold_90  = round(obs90 / max(mean(d90), 1e-6), 3),
        dinuc_emp_p_90 = (sum(d90 >= obs90) + 1) / (n_perm + 1),
        max_rel_score = max(sub_sites$rel_score),
        n_perm = n_perm,
        stringsAsFactors = FALSE
      )
    }
  }
  df <- bind_rows(rows)
  df$emp_padj_BH12_85       <- p.adjust(df$emp_p_85, method = "BH")
  df$dinuc_emp_padj_BH12_85 <- p.adjust(df$dinuc_emp_p_85, method = "BH")
  df$emp_padj_BH12_90       <- p.adjust(df$emp_p_90, method = "BH")
  df$dinuc_emp_padj_BH12_90 <- p.adjust(df$dinuc_emp_p_90, method = "BH")
  df <- df[, c(
    "TF", "matrix_id", "species", "genome_build", "gene", "promoter_len_bp", "gc_pct",
    "obs_cpg", "mono_mean_cpg", "dinuc_mean_cpg",
    "obs_n85", "shuf_mean_n85", "shuf_sd_n85", "fold_enrich_85", "emp_p_85", "emp_padj_BH12_85",
    "dinuc_mean_n85", "dinuc_sd_n85", "dinuc_fold_85", "dinuc_emp_p_85", "dinuc_emp_padj_BH12_85",
    "obs_n90", "shuf_mean_n90", "shuf_sd_n90", "fold_enrich_90", "emp_p_90", "emp_padj_BH12_90",
    "dinuc_mean_n90", "dinuc_sd_n90", "dinuc_fold_90", "dinuc_emp_p_90", "dinuc_emp_padj_BH12_90",
    "max_rel_score", "n_perm"
  )]
  df[order(df$species, df$gene, df$TF), ]
}

cat("Running 1,000-permutation mononucleotide & 1st-order Markov dinucleotide/CpG-approximating null tests...\n")
jaspar_shuffled_null <- shuffled_null_promoters(fa_path, p2$pwm, p4$pwm, jaspar_sites, n_perm = 1000L, seed = 42L)
stopifnot(sum(jaspar_shuffled_null$obs_n85) == 313L, sum(jaspar_shuffled_null$obs_n90) == 112L)
fwrite(jaspar_shuffled_null, file.path(proc_dir, "JASPAR_promoter_shuffled_null.tsv"), sep = "\t")
print(jaspar_shuffled_null[, c("species", "gene", "TF", "obs_cpg", "dinuc_mean_cpg", "obs_n90", "dinuc_mean_n90", "dinuc_emp_p_90", "dinuc_emp_padj_BH12_90")])

ec_reg_res <- list(
  res_266 = res_266,
  norm_266 = norm_266,
  cold_266 = cold_266,
  res_152 = res_152_ord,
  vst_152 = vst_152,
  vst_targets_152 = vst_sub,
  ora_up_152 = ora_up_df,
  ranks_152 = ranks_152,
  gsea_152 = gsea_152_df,
  hg19_models = hg19_models,
  hg19_loci = hg19_loci,
  atac_hits = atac_hits_df,
  loop_hits = loop_hits_df,
  chip_hits = chip_hits_df,
  ic_all = ic_all,
  jaspar_sites = jaspar_sites,
  jaspar_shuffled_null = jaspar_shuffled_null
)
saveRDS(ec_reg_res, file.path(proc_dir, "stage3_ec_reg_results.rds"))
cat("\n=== Step 03 completed successfully! ===\n")
