#!/usr/bin/env Rscript
# Stage 3 Step 2: Analyze Human PAD/CLI (GSE289574, GSE287118) and Rat Hindlimb Ischemia
# (GSE324978) transcriptomes using local offline annotation databases.

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(limma)
  library(DESeq2)
  library(org.Hs.eg.db)
  library(GO.db)
  library(AnnotationDbi)
  library(clusterProfiler)
  library(ReactomePA)
  library(fgsea)
})

base_dir <- normalizePath(".", mustWork = TRUE)
raw_dir  <- file.path(base_dir, "data", "raw")
proc_dir <- file.path(base_dir, "data", "processed")

cat("=== [1/4] Building & caching local GO:BP gene sets ===\n")
gobp_rds <- file.path(proc_dir, "local_gobp_sets.rds")
if (file.exists(gobp_rds)) {
  go_list <- readRDS(gobp_rds)
} else {
  go_df <- suppressMessages(AnnotationDbi::select(
    org.Hs.eg.db,
    keys = keys(org.Hs.eg.db, keytype = "SYMBOL"),
    columns = c("GOALL", "ONTOLOGYALL"),
    keytype = "SYMBOL"
  ))
  go_df <- unique(go_df[go_df$ONTOLOGYALL == "BP" & !is.na(go_df$GOALL), c("GOALL", "SYMBOL")])
  go_terms <- suppressMessages(AnnotationDbi::select(
    GO.db,
    keys = unique(go_df$GOALL),
    columns = "TERM",
    keytype = "GOID"
  ))
  term_map <- setNames(go_terms$TERM, go_terms$GOID)
  go_list <- split(go_df$SYMBOL, go_df$GOALL)
  go_list <- lapply(go_list, unique)
  lens <- sapply(go_list, length)
  go_list <- go_list[lens >= 15 & lens <= 500]
  names(go_list) <- paste0(names(go_list), " | ", term_map[names(go_list)])
  saveRDS(go_list, gobp_rds)
}
cat(sprintf("Loaded %d GO:BP gene sets (15..500 genes).\n", length(go_list)))

cat("\n=== [2/4] Analyzing GSE289574 (Human PAD/CLI Skeletal Muscle, n=40) ===\n")
meta_289 <- fread(file.path(proc_dir, "GSE289574_sample_meta.tsv"))
raw_289  <- fread(file.path(raw_dir, "GSE289574_norm_counts.txt.gz"))
ens_ids  <- sub("[.].*", "", raw_289[[1]])
mat_289  <- as.matrix(raw_289[, meta_289$library_id, with = FALSE])
storage.mode(mat_289) <- "numeric"

sym_map <- suppressMessages(mapIds(
  org.Hs.eg.db,
  keys = ens_ids,
  column = "SYMBOL",
  keytype = "ENSEMBL",
  multiVals = "first"
))
keep <- !is.na(sym_map) & sym_map != ""
mat_289 <- mat_289[keep, , drop = FALSE]
syms    <- unname(sym_map[keep])
ord     <- order(rowMeans(mat_289), decreasing = TRUE)
mat_289 <- mat_289[ord, , drop = FALSE]
syms    <- syms[ord]
dup     <- duplicated(syms)
mat_289 <- mat_289[!dup, , drop = FALSE]
rownames(mat_289) <- syms[!dup]
mat_289 <- mat_289[rowMeans(mat_289) >= 1, , drop = FALSE]
log_289 <- log2(mat_289 + 1)
cat(sprintf("GSE289574 matrix after deduplication & filtering: %d genes x %d samples.\n",
            nrow(log_289), ncol(log_289)))

# limma CLI vs Control
grp_synt <- factor(make.names(meta_289$group), levels = c("Control", "IC", "IC.post", "CLI"))
design   <- model.matrix(~0 + grp_synt)
colnames(design) <- levels(grp_synt)
fit      <- lmFit(log_289, design)
contr    <- makeContrasts(CLI_vs_Control = CLI - Control, levels = design)
fit2     <- eBayes(contrasts.fit(fit, contr))
tt_cli   <- topTable(fit2, coef = "CLI_vs_Control", number = Inf, sort.by = "P")
tt_cli$symbol <- rownames(tt_cli)
tt_cli   <- tt_cli[, c("symbol", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B")]
fwrite(tt_cli, file.path(proc_dir, "GSE289574_CLI_vs_Control_limma.tsv"), sep = "\t")

# Target gene 4-group nonparametric stats + sample-level table
target_genes <- c("KLF2", "KLF4", "VEGFA", "KDR", "NOS3", "CD34", "PECAM1", "DLL4")
grp_disp <- factor(meta_289$group, levels = c("Control", "IC", "IC-post", "CLI"))

sample_expr_289 <- as.data.frame(t(mat_289[target_genes, , drop = FALSE]))
sample_expr_289$library_id <- rownames(sample_expr_289)
sample_expr_289 <- merge(meta_289, sample_expr_289, by = "library_id", sort = FALSE)
fwrite(sample_expr_289, file.path(proc_dir, "GSE289574_target_sample_expr.tsv"), sep = "\t")

stats_4grp <- lapply(target_genes, function(g) {
  v <- as.numeric(mat_289[g, ])
  kw_p <- kruskal.test(v ~ grp_disp)$p.value
  w_cli_ctrl <- wilcox.test(v[grp_disp == "CLI"], v[grp_disp == "Control"])$p.value
  w_cli_ic   <- wilcox.test(v[grp_disp == "CLI"], v[grp_disp == "IC"])$p.value
  w_cli_post <- wilcox.test(v[grp_disp == "CLI"], v[grp_disp == "IC-post"])$p.value
  w_ic_ctrl  <- wilcox.test(v[grp_disp == "IC"], v[grp_disp == "Control"])$p.value
  data.frame(
    gene = g,
    mean_Control = mean(v[grp_disp == "Control"]),
    sd_Control   = sd(v[grp_disp == "Control"]),
    mean_IC      = mean(v[grp_disp == "IC"]),
    sd_IC        = sd(v[grp_disp == "IC"]),
    mean_IC_post = mean(v[grp_disp == "IC-post"]),
    sd_IC_post   = sd(v[grp_disp == "IC-post"]),
    mean_CLI     = mean(v[grp_disp == "CLI"]),
    sd_CLI       = sd(v[grp_disp == "CLI"]),
    kruskal_p    = kw_p,
    p_CLI_vs_Ctrl   = w_cli_ctrl,
    p_CLI_vs_IC     = w_cli_ic,
    p_CLI_vs_ICpost = w_cli_post,
    p_IC_vs_Ctrl    = w_ic_ctrl,
    limma_log2FC_CLI_vs_Ctrl = tt_cli[g, "logFC"],
    limma_P_CLI_vs_Ctrl      = tt_cli[g, "P.Value"],
    limma_padj_CLI_vs_Ctrl   = tt_cli[g, "adj.P.Val"]
  )
}) %>% bind_rows()
fwrite(stats_4grp, file.path(proc_dir, "GSE289574_target_group_stats.tsv"), sep = "\t")
print(stats_4grp[, c("gene", "mean_Control", "mean_IC", "mean_IC_post", "mean_CLI", "kruskal_p", "p_CLI_vs_Ctrl", "p_CLI_vs_IC")])

# GSEA on limma t-statistics (CLI vs Control)
ranks_cli <- setNames(tt_cli$t, tt_cli$symbol)
ranks_cli <- sort(ranks_cli, decreasing = TRUE)
set.seed(42)
gsea_cli <- fgseaMultilevel(
  pathways = go_list,
  stats = ranks_cli,
  minSize = 15,
  maxSize = 500,
  nPermSimple = 5000,
  eps = 0
)
gsea_cli_df <- as.data.frame(gsea_cli)
gsea_cli_df$GO_ID       <- sub(" \\| .*", "", gsea_cli_df$pathway)
gsea_cli_df$Description <- sub("^GO:[0-9]+ \\| ", "", gsea_cli_df$pathway)
gsea_cli_df$leadingEdge <- sapply(gsea_cli_df$leadingEdge, paste, collapse = ";")
gsea_cli_df <- gsea_cli_df[order(gsea_cli_df$pval), ]
fwrite(gsea_cli_df, file.path(proc_dir, "GSE289574_CLI_GSEA_GOBP.tsv"), sep = "\t")

# ORA on CLI down-regulated DEGs (logFC < -0.5 & P.Value < 0.05)
down_genes <- tt_cli$symbol[tt_cli$logFC < -0.5 & tt_cli$P.Value < 0.05]
cat(sprintf("CLI down-regulated DEGs (logFC < -0.5 & P < 0.05): %d\n", length(down_genes)))
ego_cli <- enrichGO(
  gene = down_genes,
  universe = rownames(log_289),
  OrgDb = org.Hs.eg.db,
  keyType = "SYMBOL",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.2
)
ora_go_df <- as.data.frame(ego_cli)
if (nrow(ora_go_df) > 0) ora_go_df$Source <- "GO:BP"

# Reactome ORA
entrez_down <- suppressMessages(mapIds(org.Hs.eg.db, keys = down_genes, column = "ENTREZID", keytype = "SYMBOL", multiVals = "first"))
entrez_univ <- suppressMessages(mapIds(org.Hs.eg.db, keys = rownames(log_289), column = "ENTREZID", keytype = "SYMBOL", multiVals = "first"))
entrez_down <- unique(na.omit(entrez_down))
entrez_univ <- unique(na.omit(entrez_univ))
epath_cli <- ReactomePA::enrichPathway(
  gene = entrez_down,
  universe = entrez_univ,
  organism = "human",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.2,
  readable = TRUE
)
ora_reac_df <- as.data.frame(epath_cli)
if (nrow(ora_reac_df) > 0) ora_reac_df$Source <- "Reactome"

ora_all_cli <- bind_rows(ora_go_df, ora_reac_df)
fwrite(ora_all_cli, file.path(proc_dir, "GSE289574_CLI_ORA_enrichment.tsv"), sep = "\t")

# Spearman correlations across all 40 samples
cor_mat_289 <- matrix(NA_real_, nrow = length(target_genes), ncol = length(target_genes),
                      dimnames = list(target_genes, target_genes))
pval_mat_289 <- cor_mat_289
cor_long_289 <- list()
for (i in seq_along(target_genes)) {
  for (j in seq_along(target_genes)) {
    g1 <- target_genes[i]; g2 <- target_genes[j]
    ct <- suppressWarnings(cor.test(as.numeric(mat_289[g1, ]), as.numeric(mat_289[g2, ]), method = "spearman"))
    cor_mat_289[i, j]  <- unname(ct$estimate)
    pval_mat_289[i, j] <- ct$p.value
    if (i < j) {
      cor_long_289[[length(cor_long_289) + 1]] <- data.frame(
        dataset = "GSE289574", n = ncol(mat_289), gene1 = g1, gene2 = g2,
        spearman_rho = unname(ct$estimate), p_value = ct$p.value
      )
    }
  }
}
cor_long_289_df <- bind_rows(cor_long_289)

cat("\n=== [3/4] Analyzing GSE324978 (Rat Chronic Limb Ischemia, n=20) ===\n")
rat_dt <- fread(file.path(proc_dir, "GSE324978_fpkm_counts.tsv"))
rat_targets <- c("Klf2", "Klf4", "Vegfa", "Kdr", "Nos3", "Cd34", "Dll4", "Notch1", "Pecam1")

rat_stats_list   <- list()
rat_samples_list <- list()
for (tissue in c("Gastro", "Soleus")) {
  f_sham <- paste0("FPKM.Sham_", 1:5, "_", tissue)
  f_pad  <- paste0("FPKM.PAD_",  1:5, "_", tissue)
  c_sham <- paste0("count.Sham_", 1:5, "_", tissue)
  c_pad  <- paste0("count.PAD_",  1:5, "_", tissue)

  cnt_r <- as.matrix(rat_dt[, c(c_sham, c_pad), with = FALSE])
  rownames(cnt_r) <- rat_dt$gene_id
  cnt_r <- round(cnt_r)
  keep_r <- rowSums(cnt_r) >= 10
  cnt_r <- cnt_r[keep_r, , drop = FALSE]
  cold_r <- data.frame(
    condition = factor(c(rep("Sham", 5), rep("PAD", 5)), levels = c("Sham", "PAD")),
    row.names = colnames(cnt_r)
  )
  dds_r <- DESeq(DESeqDataSetFromMatrix(cnt_r, cold_r, ~condition), quiet = TRUE)
  res_r <- as.data.frame(results(dds_r))
  res_r$gene_id   <- rownames(res_r)
  res_r$gene_name <- rat_dt$gene_name[match(res_r$gene_id, rat_dt$gene_id)]

  for (g in rat_targets) {
    sub <- rat_dt[tolower(gene_name) == tolower(g)]
    if (nrow(sub) > 1) {
      # Pick row with highest mean FPKM across the tissue samples
      means_t <- rowMeans(as.matrix(sub[, c(f_sham, f_pad), with = FALSE]))
      sub <- sub[which.max(means_t), ]
    }
    if (nrow(sub) == 1) {
      xs <- as.numeric(sub[1, ..f_sham])
      xp <- as.numeric(sub[1, ..f_pad])
      wp <- wilcox.test(xp, xs)$p.value
      tp <- t.test(log2(xp + 1), log2(xs + 1))$p.value
      dr <- res_r[res_r$gene_id == sub$gene_id, ]
      rat_stats_list[[length(rat_stats_list) + 1]] <- data.frame(
        tissue = tissue,
        gene_symbol = sub$gene_name,
        ensembl_id  = sub$gene_id,
        mean_FPKM_Sham = mean(xs),
        sd_FPKM_Sham   = sd(xs),
        mean_FPKM_PAD  = mean(xp),
        sd_FPKM_PAD    = sd(xp),
        fold_change_FPKM = mean(xp) / max(mean(xs), 1e-6),
        wilcox_p_FPKM    = wp,
        ttest_log2FPKM_p = tp,
        DESeq2_log2FC    = ifelse(nrow(dr) > 0, dr$log2FoldChange[1], NA_real_),
        DESeq2_pvalue    = ifelse(nrow(dr) > 0, dr$pvalue[1], NA_real_),
        DESeq2_padj      = ifelse(nrow(dr) > 0, dr$padj[1], NA_real_)
      )
      rat_samples_list[[length(rat_samples_list) + 1]] <- data.frame(
        tissue = tissue,
        gene   = sub$gene_name,
        group  = c(rep("Sham", 5), rep("PAD", 5)),
        sample = c(f_sham, f_pad),
        fpkm   = c(xs, xp)
      )
    }
  }
}
rat_stats_df   <- bind_rows(rat_stats_list)
rat_samples_df <- bind_rows(rat_samples_list)
fwrite(rat_stats_df,   file.path(proc_dir, "GSE324978_rat_limb_ischemia_stats.tsv"), sep = "\t")
fwrite(rat_samples_df, file.path(proc_dir, "GSE324978_rat_target_samples.tsv"), sep = "\t")
print(rat_stats_df[rat_stats_df$gene_symbol %in% c("Klf2", "Klf4", "Kdr", "Cd34", "Nos3", "Vegfa"), ])

cat("\n=== [4/4] Analyzing GSE287118 (Human PAD Calf Muscle Cohort, n=86) ===\n")
meta_287 <- fread(file.path(proc_dir, "GSE287118_sample_meta.tsv"))
raw_287  <- fread(file.path(raw_dir, "GSE287118_TPM_values.csv.gz"))
# Columns: ID, PAD201..PAD321, Gene.name
ens_287  <- sub("[.].*", "", raw_287[[1]])
sym_287  <- raw_287$Gene.name
mat_287  <- as.matrix(raw_287[, meta_287$sample_id, with = FALSE])
storage.mode(mat_287) <- "numeric"
rownames(mat_287) <- ens_287

ens_targets <- c(
  KLF2   = "ENSG00000127528",
  KLF4   = "ENSG00000136826",
  VEGFA  = "ENSG00000112715",
  KDR    = "ENSG00000128052",
  NOS3   = "ENSG00000164867",
  CD34   = "ENSG00000174059",
  PECAM1 = "ENSG00000261371",
  DLL4   = "ENSG00000128917"
)
tmat_287 <- mat_287[ens_targets, , drop = FALSE]
rownames(tmat_287) <- names(ens_targets)

sample_expr_287 <- as.data.frame(t(tmat_287))
sample_expr_287$sample_id <- rownames(sample_expr_287)
sample_expr_287 <- merge(meta_287, sample_expr_287, by = "sample_id", sort = FALSE)
fwrite(sample_expr_287, file.path(proc_dir, "GSE287118_target_sample_expr.tsv"), sep = "\t")

cor_long_287 <- list()
for (i in seq_along(target_genes)) {
  for (j in seq_along(target_genes)) {
    if (i < j) {
      g1 <- target_genes[i]; g2 <- target_genes[j]
      ct <- suppressWarnings(cor.test(as.numeric(tmat_287[g1, ]), as.numeric(tmat_287[g2, ]), method = "spearman"))
      cor_long_287[[length(cor_long_287) + 1]] <- data.frame(
        dataset = "GSE287118", n = ncol(tmat_287), gene1 = g1, gene2 = g2,
        spearman_rho = unname(ct$estimate), p_value = ct$p.value
      )
    }
  }
}
cor_all_df <- bind_rows(cor_long_289_df, bind_rows(cor_long_287))
fwrite(cor_all_df, file.path(proc_dir, "core_gene_correlations_tissue.tsv"), sep = "\t")
cat("KLF2 vs KLF4 correlation in GSE287118:\n")
print(cor_all_df[cor_all_df$dataset == "GSE287118" & cor_all_df$gene1 == "KLF2" & cor_all_df$gene2 == "KLF4", ])

tissue_res <- list(
  meta_289 = meta_289,
  log_289 = log_289,
  mat_289 = mat_289,
  tt_cli = tt_cli,
  stats_4grp = stats_4grp,
  sample_expr_289 = sample_expr_289,
  ranks_cli = ranks_cli,
  gsea_cli = gsea_cli_df,
  ora_cli = ora_all_cli,
  cor_mat_289 = cor_mat_289,
  pval_mat_289 = pval_mat_289,
  rat_stats = rat_stats_df,
  rat_samples = rat_samples_df,
  sample_expr_287 = sample_expr_287,
  cor_all = cor_all_df
)
saveRDS(tissue_res, file.path(proc_dir, "stage3_tissue_results.rds"))
cat("\n=== Step 02 completed successfully! ===\n")
