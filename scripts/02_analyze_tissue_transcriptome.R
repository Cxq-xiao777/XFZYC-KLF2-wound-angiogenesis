#!/usr/bin/env Rscript
# Stage 3 Step 2: Analyze Human PAD/CLI (GSE289574, GSE287118) and Rat Hindlimb Ischemia
# (GSE324978) transcriptomes using Candidate B (consistent RLE on 21,925 annotated genes),
# blocked limma-trend, correlation-aware CAMERA / fry across all 4,374 GO:BP sets,
# full M2 normalization & inferred-sex sensitivities, and partial co-expression.

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(limma)
  library(edgeR)
  library(DESeq2)
  library(org.Hs.eg.db)
  library(GO.db)
  library(AnnotationDbi)
  library(clusterProfiler)
  library(ReactomePA)
})

base_dir <- "."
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
cat(sprintf("Loaded %d cached GO:BP gene sets.\n", length(go_list)))

cat("\n=== [2/4] Analyzing GSE289574 (Human PAD/CLI Skeletal Muscle, n=40) — Candidate B (RLE) ===\n")
meta_289 <- fread(file.path(proc_dir, "GSE289574_sample_meta.tsv"))
raw_289  <- fread(file.path(raw_dir, "GSE289574_norm_counts.txt.gz"))
ens_ids  <- sub("[.].*", "", raw_289[[1]])
mat_raw  <- as.matrix(raw_289[, meta_289$library_id, with = FALSE])
storage.mode(mat_raw) <- "numeric"

sym_map <- suppressMessages(mapIds(
  org.Hs.eg.db, keys = ens_ids, column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first"
))
gtype_map <- suppressMessages(mapIds(
  org.Hs.eg.db, keys = ens_ids, column = "GENETYPE", keytype = "ENSEMBL", multiVals = "first"
))

build_dedup_matrix <- function(m_in, syms_in) {
  ord <- order(rowMeans(m_in), decreasing = TRUE)
  m_o <- m_in[ord, , drop = FALSE]
  s_o <- syms_in[ord]
  dup <- duplicated(s_o)
  m_u <- m_o[!dup, , drop = FALSE]
  rownames(m_u) <- s_o[!dup]
  m_u[rowMeans(m_u) >= 1, , drop = FALSE]
}

keep_all     <- !is.na(sym_map) & sym_map != ""
mat_289_orig <- build_dedup_matrix(mat_raw[keep_all, , drop = FALSE], unname(sym_map[keep_all]))
stopifnot(nrow(mat_289_orig) == 21925L, ncol(mat_289_orig) == 40L)

# Candidate B: consistent DESeq2-style RLE normalization preserving the million-total reference
scale_consistent <- function(m_in, method, ...) {
  nf <- edgeR::normLibSizes(m_in, method = method, ...)
  eff <- colSums(m_in) * nf
  sweep(m_in, 2, eff / 1e6, "/")
}

mat_289 <- scale_consistent(mat_289_orig, "RLE")
log_289 <- log2(mat_289 + 1)
cat(sprintf("GSE289574 matrix after deduplication & consistent RLE scaling: %d genes x %d samples.\n",
            nrow(log_289), ncol(log_289)))

target_genes <- c("KLF2", "KLF4", "VEGFA", "NOS3", "CD34", "PECAM1", "DLL4")
grp_synt <- factor(make.names(meta_289$group), levels = c("Control", "IC", "IC.post", "CLI"))
grp_disp <- factor(meta_289$group, levels = c("Control", "IC", "IC-post", "CLI"))
design   <- model.matrix(~0 + grp_synt)
colnames(design) <- levels(grp_synt)

rep_num <- as.integer(sub(".*replicate ([0-9]+).*", "\\1", meta_289$sample_title))
subject_id <- ifelse(
  meta_289$group == "Control", paste0("Ctrl_", rep_num),
  ifelse(meta_289$group %in% c("IC", "IC-post"), paste0("IC_", rep_num), paste0("CLI_", rep_num))
)
stopifnot(length(unique(subject_id)) == 30L)

# Primary model: limma duplicateCorrelation (block = subject_id) + eBayes(trend = TRUE)
corfit_289 <- duplicateCorrelation(log_289, design, block = subject_id)
consensus_cor_289 <- corfit_289$consensus.correlation
cat(sprintf("GSE289574 RLE within-subject consensus correlation: %.5f\n", consensus_cor_289))

fit_mm <- lmFit(log_289, design, block = subject_id, correlation = consensus_cor_289)
contr_mm <- makeContrasts(
  CLI_vs_Control = CLI - Control,
  CLI_vs_IC      = CLI - IC,
  ICpost_vs_IC   = IC.post - IC,
  IC_vs_Control  = IC - Control,
  levels = design
)
fit_mm2 <- eBayes(contrasts.fit(fit_mm, contr_mm), trend = TRUE)

fmt_tt <- function(fit_obj, coef_name) {
  tt <- topTable(fit_obj, coef = coef_name, number = Inf, sort.by = "P")
  tt$symbol <- rownames(tt)
  tt[, c("symbol", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B")]
}

tt_cli <- fmt_tt(fit_mm2, "CLI_vs_Control")
tt_cli_ic <- fmt_tt(fit_mm2, "CLI_vs_IC")
tt_icpost_ic <- topTable(fit_mm2, coef = "ICpost_vs_IC", number = Inf, sort.by = "none")

n_up_fdr   <- sum(tt_cli$adj.P.Val < 0.05 & tt_cli$logFC > 0)
n_down_fdr <- sum(tt_cli$adj.P.Val < 0.05 & tt_cli$logFC < 0)
cat(sprintf("Candidate B CLI vs Control FDR < 0.05 DEGs: Up = %d, Down = %d (Total = %d)\n",
            n_up_fdr, n_down_fdr, n_up_fdr + n_down_fdr))
stopifnot(n_up_fdr == 899L, n_down_fdr == 892L)

fwrite(tt_cli,    file.path(proc_dir, "GSE289574_RLE_CLI_vs_Control_limma.tsv"), sep = "\t")
fwrite(tt_cli_ic, file.path(proc_dir, "GSE289574_RLE_CLI_vs_IC_limma.tsv"),      sep = "\t")

# Strictly independent n = 30 sensitivity (Control, IC, CLI; excluding IC-post)
idx_indep30 <- grp_disp %in% c("Control", "IC", "CLI")
grp_indep30 <- droplevels(grp_synt[idx_indep30])
design_30   <- model.matrix(~0 + grp_indep30)
colnames(design_30) <- levels(grp_indep30)
fit_30      <- eBayes(contrasts.fit(lmFit(log_289[, idx_indep30], design_30),
                                    makeContrasts(CLI_vs_IC = CLI - IC, levels = design_30)), trend = TRUE)
tt_30_cli_ic <- topTable(fit_30, coef = "CLI_vs_IC", number = Inf, sort.by = "none")

sample_expr_289 <- as.data.frame(t(mat_289[target_genes, , drop = FALSE]))
sample_expr_289$library_id <- rownames(sample_expr_289)
sample_expr_289 <- merge(meta_289, sample_expr_289, by = "library_id", sort = FALSE)
fwrite(sample_expr_289, file.path(proc_dir, "GSE289574_target_sample_expr.tsv"), sep = "\t")

ic_idx  <- order(rep_num[grp_disp == "IC"])
icp_idx <- order(rep_num[grp_disp == "IC-post"])
stopifnot(identical(rep_num[grp_disp == "IC"][ic_idx], rep_num[grp_disp == "IC-post"][icp_idx]))

tt_cli_by_sym    <- tt_cli[target_genes, ]
tt_cli_ic_by_sym <- tt_cli_ic[target_genes, ]

stats_4grp <- lapply(target_genes, function(g) {
  v <- as.numeric(mat_289[g, ])
  kw3_p <- kruskal.test(v[idx_indep30] ~ droplevels(grp_disp[idx_indep30]))$p.value
  w_cli_ctrl <- wilcox.test(v[grp_disp == "CLI"], v[grp_disp == "Control"])$p.value
  w_cli_ic   <- wilcox.test(v[grp_disp == "CLI"], v[grp_disp == "IC"])$p.value
  w_cli_post <- wilcox.test(v[grp_disp == "CLI"], v[grp_disp == "IC-post"])$p.value
  w_ic_ctrl  <- wilcox.test(v[grp_disp == "IC"],  v[grp_disp == "Control"])$p.value
  w_ic_pair  <- suppressWarnings(wilcox.test(v[grp_disp == "IC-post"][icp_idx], v[grp_disp == "IC"][ic_idx], paired = TRUE)$p.value)
  data.frame(
    gene = g,
    mean_Control_RLE = mean(v[grp_disp == "Control"]),
    sd_Control_RLE   = sd(v[grp_disp == "Control"]),
    mean_IC_RLE      = mean(v[grp_disp == "IC"]),
    sd_IC_RLE        = sd(v[grp_disp == "IC"]),
    mean_IC_post_RLE = mean(v[grp_disp == "IC-post"]),
    sd_IC_post_RLE   = sd(v[grp_disp == "IC-post"]),
    mean_CLI_RLE     = mean(v[grp_disp == "CLI"]),
    sd_CLI_RLE       = sd(v[grp_disp == "CLI"]),
    RLE_log2FC_CLI_vs_Ctrl   = tt_cli_by_sym[g, "logFC"],
    RLE_t_CLI_vs_Ctrl        = tt_cli_by_sym[g, "t"],
    RLE_P_CLI_vs_Ctrl        = tt_cli_by_sym[g, "P.Value"],
    RLE_FDR_CLI_vs_Ctrl      = tt_cli_by_sym[g, "adj.P.Val"],
    RLE_log2FC_CLI_vs_IC     = tt_cli_ic_by_sym[g, "logFC"],
    RLE_t_CLI_vs_IC          = tt_cli_ic_by_sym[g, "t"],
    RLE_P_CLI_vs_IC          = tt_cli_ic_by_sym[g, "P.Value"],
    RLE_FDR_CLI_vs_IC        = tt_cli_ic_by_sym[g, "adj.P.Val"],
    RLE_log2FC_ICpost_vs_IC  = tt_icpost_ic[g, "logFC"],
    RLE_P_ICpost_vs_IC       = tt_icpost_ic[g, "P.Value"],
    RLE_FDR_ICpost_vs_IC     = tt_icpost_ic[g, "adj.P.Val"],
    indep30_RLE_FDR_CLI_vs_IC = tt_30_cli_ic[g, "adj.P.Val"],
    kruskal_3grp_p           = kw3_p,
    p_CLI_vs_Ctrl_wilcox     = w_cli_ctrl,
    p_CLI_vs_IC_wilcox       = w_cli_ic,
    p_CLI_vs_ICpost_wilcox   = w_cli_post,
    p_IC_vs_Ctrl_wilcox      = w_ic_ctrl,
    p_ICpost_vs_IC_paired    = w_ic_pair,
    stringsAsFactors = FALSE
  )
}) %>% bind_rows()
stats_4grp$kruskal_3grp_padj_BH7      <- p.adjust(stats_4grp$kruskal_3grp_p,        method = "BH")
stats_4grp$p_CLI_vs_Ctrl_wilcox_BH7   <- p.adjust(stats_4grp$p_CLI_vs_Ctrl_wilcox,  method = "BH")
stats_4grp$p_CLI_vs_IC_wilcox_BH7     <- p.adjust(stats_4grp$p_CLI_vs_IC_wilcox,    method = "BH")
stats_4grp$p_ICpost_vs_IC_paired_BH7  <- p.adjust(stats_4grp$p_ICpost_vs_IC_paired, method = "BH")
fwrite(stats_4grp, file.path(proc_dir, "GSE289574_target_group_stats.tsv"), sep = "\t")
print(stats_4grp[, c("gene", "RLE_log2FC_CLI_vs_Ctrl", "RLE_FDR_CLI_vs_Ctrl", "RLE_log2FC_CLI_vs_IC", "RLE_FDR_CLI_vs_IC")])

# === Correlation-aware Gene-Set Tests (CAMERA + fry across 4,374 GO:BP sets) ===
# Eligibility requires BOTH 15-500 org.Hs.eg.db annotated genes (4,697 sets in cache)
# AND 15-500 expressed genes in GSE289574 (4,374 sets tested; excludes 37 broader sets
# with >500 annotated genes such as GO:0001525 with 594 annotated / 478 expressed genes).
cat("\n=== Running whitened CAMERA (inter.gene.cor=NA, trend.var=TRUE) & blocked fry (trend=TRUE) ===\n")
idx_all <- ids2indices(go_list, rownames(log_289))
len_all <- lengths(idx_all)
idx_all <- idx_all[len_all >= 15L & len_all <= 500L]
stopifnot(length(idx_all) == 4374L)

whiten_matrix <- function(rho_val, subj_vec) {
  n <- length(subj_vec)
  V <- diag(n)
  if (abs(rho_val) > 1e-12) {
    for (s in unique(subj_vec)) {
      ii <- which(subj_vec == s)
      if (length(ii) > 1L) V[ii, ii] <- rho_val + (1 - rho_val) * diag(length(ii))
    }
  }
  solve(t(chol(V)))
}

W_raw  <- whiten_matrix(consensus_cor_289, subject_id)
cam_raw <- camera(log_289 %*% t(W_raw), index = idx_all, design = W_raw %*% design,
                  contrast = contr_mm[, "CLI_vs_Control"], inter.gene.cor = NA, trend.var = TRUE)
fry_raw <- fry(log_289, index = idx_all, design = design, contrast = contr_mm[, "CLI_vs_Control"],
               block = subject_id, correlation = consensus_cor_289, trend = TRUE)

# Sensitivity 1: rho = 0 (zero-clamped block correlation)
cam_rho0 <- camera(log_289, index = idx_all, design = design,
                   contrast = contr_mm[, "CLI_vs_Control"], inter.gene.cor = NA, trend.var = TRUE)
fry_rho0 <- fry(log_289, index = idx_all, design = design, contrast = contr_mm[, "CLI_vs_Control"],
                block = subject_id, correlation = 0, trend = TRUE)

# Sensitivity 2: restricted n = 20 (Control vs CLI only)
idx_20   <- grp_disp %in% c("Control", "CLI")
grp_20   <- droplevels(grp_synt[idx_20])
des_20   <- model.matrix(~0 + grp_20); colnames(des_20) <- levels(grp_20)
con_20   <- makeContrasts(CLI_vs_Control = CLI - Control, levels = des_20)
cam_n20  <- camera(log_289[, idx_20], index = idx_all, design = des_20,
                   contrast = con_20[, "CLI_vs_Control"], inter.gene.cor = NA, trend.var = TRUE)
fry_n20  <- fry(log_289[, idx_20], index = idx_all, design = des_20,
                contrast = con_20[, "CLI_vs_Control"], trend = TRUE)

all_paths <- names(idx_all)
t_vec <- setNames(tt_cli$t, tt_cli$symbol)
lfc_vec <- setNames(tt_cli$logFC, tt_cli$symbol)
mean_t_vec <- vapply(idx_all, function(ix) mean(t_vec[rownames(log_289)[ix]]), numeric(1))
med_t_vec  <- vapply(idx_all, function(ix) median(t_vec[rownames(log_289)[ix]]), numeric(1))
mean_lfc_vec <- vapply(idx_all, function(ix) mean(lfc_vec[rownames(log_289)[ix]]), numeric(1))

targeted_ids <- c("GO:0060055", "GO:0038084", "GO:0097699", "GO:0002040")
go_ids_all   <- sub(" \\| .*", "", all_paths)
is_targ      <- go_ids_all %in% targeted_ids

cam_fry_df <- data.frame(
  GO_ID = go_ids_all,
  Description = sub("^GO:[0-9]+ \\| ", "", all_paths),
  pathway = all_paths,
  NGenes = cam_raw[all_paths, "NGenes"],
  is_targeted_4 = is_targ,
  mean_moderated_t = round(mean_t_vec[all_paths], 4),
  median_moderated_t = round(med_t_vec[all_paths], 4),
  mean_log2FC = round(mean_lfc_vec[all_paths], 4),
  CAMERA_Correlation = cam_raw[all_paths, "Correlation"],
  CAMERA_Direction   = cam_raw[all_paths, "Direction"],
  CAMERA_PValue      = cam_raw[all_paths, "PValue"],
  CAMERA_FDR_4374    = cam_raw[all_paths, "FDR"],
  fry_Direction      = fry_raw[all_paths, "Direction"],
  fry_PValue         = fry_raw[all_paths, "PValue"],
  fry_FDR_4374       = fry_raw[all_paths, "FDR"],
  fry_PValue_Mixed   = fry_raw[all_paths, "PValue.Mixed"],
  fry_FDR_Mixed_4374 = fry_raw[all_paths, "FDR.Mixed"],
  CAMERA_rho0_PValue   = cam_rho0[all_paths, "PValue"],
  CAMERA_rho0_FDR_4374 = cam_rho0[all_paths, "FDR"],
  fry_rho0_PValue      = fry_rho0[all_paths, "PValue"],
  fry_rho0_FDR_4374    = fry_rho0[all_paths, "FDR"],
  CAMERA_n20_PValue    = cam_n20[all_paths, "PValue"],
  CAMERA_n20_FDR_4374  = cam_n20[all_paths, "FDR"],
  fry_n20_PValue       = fry_n20[all_paths, "PValue"],
  fry_n20_FDR_4374     = fry_n20[all_paths, "FDR"],
  stringsAsFactors = FALSE
)

cam_fry_df$CAMERA_BH4_exploratory_posthoc <- NA_real_
cam_fry_df$fry_BH4_exploratory_posthoc    <- NA_real_
cam_fry_df$CAMERA_n20_BH4_exploratory_posthoc <- NA_real_
cam_fry_df$CAMERA_BH4_exploratory_posthoc[cam_fry_df$is_targeted_4]     <- p.adjust(cam_fry_df$CAMERA_PValue[cam_fry_df$is_targeted_4], method = "BH")
cam_fry_df$fry_BH4_exploratory_posthoc[cam_fry_df$is_targeted_4]        <- p.adjust(cam_fry_df$fry_PValue[cam_fry_df$is_targeted_4], method = "BH")
cam_fry_df$CAMERA_n20_BH4_exploratory_posthoc[cam_fry_df$is_targeted_4] <- p.adjust(cam_fry_df$CAMERA_n20_PValue[cam_fry_df$is_targeted_4], method = "BH")

cam_fry_df <- cam_fry_df[order(cam_fry_df$CAMERA_PValue), ]
fwrite(cam_fry_df, file.path(proc_dir, "GSE289574_CAMERA_Fry_GOBP.tsv"), sep = "\t")
print(cam_fry_df[cam_fry_df$is_targeted_4, c("GO_ID", "NGenes", "mean_moderated_t", "CAMERA_Correlation", "CAMERA_PValue", "CAMERA_FDR_4374", "fry_FDR_4374")])

# Gene-level moderated t statistics for the 4 post hoc targeted pathways (for Figure 4C M3-B1)
targ_gene_rows <- lapply(targeted_ids, function(gid) {
  pname <- grep(paste0("^", gid, " "), all_paths, value = TRUE)[1]
  gs <- intersect(go_list[[pname]], rownames(log_289))
  sub_tt <- tt_cli[gs, ]
  data.frame(
    GO_ID = gid,
    Description = sub("^GO:[0-9]+ \\| ", "", pname),
    symbol = sub_tt$symbol,
    logFC = sub_tt$logFC,
    moderated_t = sub_tt$t,
    P.Value = sub_tt$P.Value,
    adj.P.Val = sub_tt$adj.P.Val,
    stringsAsFactors = FALSE
  )
}) %>% bind_rows()
fwrite(targ_gene_rows, file.path(proc_dir, "GSE289574_4targeted_gene_tstats.tsv"), sep = "\t")

# === M2 Inferred-Sex Audit & Comprehensive Sensitivity Table ===
cat("\n=== Running M2 normalization, inferred-sex, and PK37 sensitivities ===\n")
sex_rule <- ifelse(
  mat_289_orig["XIST", ] >= 10 & mat_289_orig["RPS4Y1", ] < 10 & mat_289_orig["DDX3Y", ] < 5,
  "Female_like", "Male_like"
)
sex_audit <- data.frame(
  library_id = meta_289$library_id,
  geo_accession = meta_289$geo_accession,
  group = meta_289$group,
  subject_id = subject_id,
  XIST = round(as.numeric(mat_289_orig["XIST", ]), 3),
  DDX3Y = round(as.numeric(mat_289_orig["DDX3Y", ]), 3),
  UTY = round(as.numeric(mat_289_orig["UTY", ]), 3),
  KDM5D = round(as.numeric(mat_289_orig["KDM5D", ]), 3),
  RPS4Y1 = round(as.numeric(mat_289_orig["RPS4Y1", ]), 3),
  inferred_sex = sex_rule,
  sample_flag = ifelse(meta_289$library_id == "PK37", "Atypical low-Y / moderate-XIST (XIST=35.40, DDX3Y=0.74, UTY=0, KDM5D=1.34, RPS4Y1=3.91)", ""),
  note = "Expression-inferred marker rule (XIST>=10, RPS4Y1<10, DDX3Y<5); Control 5M/5F, IC 10M/0F, CLI 5M/5F differs from PMC12684623 Table (CON 4M/6F, IC 9M/1F)",
  stringsAsFactors = FALSE
)
fwrite(sex_audit, file.path(proc_dir, "GSE289574_inferred_sex_audit.tsv"), sep = "\t")

keep_pc <- keep_all & !is.na(gtype_map) & gtype_map == "protein-coding"
mat_pc_orig <- build_dedup_matrix(mat_raw[keep_pc, , drop = FALSE], unname(sym_map[keep_pc]))
stopifnot(nrow(mat_pc_orig) == 17526L)

mat_tmm_unw <- scale_consistent(mat_289_orig, "TMM", doWeighting = FALSE)
mat_uq      <- scale_consistent(mat_289_orig, "upperquartile")
mat_pc_rle  <- scale_consistent(mat_pc_orig,  "RLE")
sex_f <- factor(ifelse(sex_rule == "Female_like", "F", "M"), levels = c("M", "F"))

run_m2_spec <- function(spec_name, m_in, use_sex = FALSE, excl_pk37 = FALSE, clamp_rho0 = FALSE) {
  keep_cols <- if (excl_pk37) meta_289$library_id != "PK37" else rep(TRUE, ncol(m_in))
  log_m <- log2(m_in[, keep_cols, drop = FALSE] + 1)
  g_sub <- droplevels(grp_synt[keep_cols])
  s_sub <- subject_id[keep_cols]
  if (use_sex) {
    sx <- sex_f[keep_cols]
    des <- model.matrix(~0 + g_sub + sx)
    colnames(des) <- c(levels(g_sub), "SexF")
  } else {
    des <- model.matrix(~0 + g_sub)
    colnames(des) <- levels(g_sub)
  }
  cf <- duplicateCorrelation(log_m, des, block = s_sub)
  r_val <- if (clamp_rho0) max(0, cf$consensus.correlation) else cf$consensus.correlation
  con <- makeContrasts(CLI_vs_Control = CLI - Control, CLI_vs_IC = CLI - IC, levels = des)
  fit <- eBayes(contrasts.fit(lmFit(log_m, des, block = s_sub, correlation = r_val), con), trend = TRUE)
  t1 <- topTable(fit, coef = "CLI_vs_Control", number = Inf, sort.by = "none")
  t2 <- topTable(fit, coef = "CLI_vs_IC",      number = Inf, sort.by = "none")
  data.frame(
    specification = spec_name,
    n_genes = nrow(log_m),
    n_samples = ncol(log_m),
    block_cor = round(r_val, 5),
    med_logFC_CLI_vs_Ctrl = round(median(t1$logFC), 5),
    med_logFC_CLI_vs_IC   = round(median(t2$logFC), 5),
    gene = target_genes,
    logFC_CLI_vs_Ctrl = t1[target_genes, "logFC"],
    P_CLI_vs_Ctrl     = t1[target_genes, "P.Value"],
    FDR_CLI_vs_Ctrl   = t1[target_genes, "adj.P.Val"],
    logFC_CLI_vs_IC   = t2[target_genes, "logFC"],
    P_CLI_vs_IC       = t2[target_genes, "P.Value"],
    FDR_CLI_vs_IC     = t2[target_genes, "adj.P.Val"],
    stringsAsFactors = FALSE
  )
}

m2_sens_df <- bind_rows(
  run_m2_spec("Primary_RLE_21925_rhoRaw",      mat_289,      use_sex = FALSE, excl_pk37 = FALSE, clamp_rho0 = FALSE),
  run_m2_spec("RLE_21925_rho0",                mat_289,      use_sex = FALSE, excl_pk37 = FALSE, clamp_rho0 = TRUE),
  run_m2_spec("Orig_CPM_21925",                mat_289_orig, use_sex = FALSE, excl_pk37 = FALSE, clamp_rho0 = FALSE),
  run_m2_spec("TMM_unw_consistent_21925",      mat_tmm_unw,  use_sex = FALSE, excl_pk37 = FALSE, clamp_rho0 = FALSE),
  run_m2_spec("UQ_consistent_21925",           mat_uq,       use_sex = FALSE, excl_pk37 = FALSE, clamp_rho0 = FALSE),
  run_m2_spec("PC_RLE_consistent_17526",       mat_pc_rle,   use_sex = FALSE, excl_pk37 = FALSE, clamp_rho0 = FALSE),
  run_m2_spec("RLE_21925_inferredSex_all40",   mat_289,      use_sex = TRUE,  excl_pk37 = FALSE, clamp_rho0 = FALSE),
  run_m2_spec("RLE_21925_inferredSex_exclPK37",mat_289,      use_sex = TRUE,  excl_pk37 = TRUE,  clamp_rho0 = FALSE),
  run_m2_spec("Orig_CPM_inferredSex_all40",    mat_289_orig, use_sex = TRUE,  excl_pk37 = FALSE, clamp_rho0 = FALSE)
)
fwrite(m2_sens_df, file.path(proc_dir, "GSE289574_M2_Normalization_Sex_Sensitivity.tsv"), sep = "\t")

# === Secondary Objective ORA on Candidate B FDR < 0.05 Downregulated DEGs ===
down_genes <- tt_cli$symbol[tt_cli$adj.P.Val < 0.05 & tt_cli$logFC < 0]
cat(sprintf("Candidate B FDR < 0.05 downregulated DEGs for secondary ORA: %d\n", length(down_genes)))
ego_cli <- enrichGO(
  gene = down_genes, universe = rownames(log_289), OrgDb = org.Hs.eg.db,
  keyType = "SYMBOL", ont = "BP", pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.2
)
ora_go_df <- as.data.frame(ego_cli)
if (nrow(ora_go_df) > 0) ora_go_df$Source <- "GO:BP"

entrez_down <- unique(na.omit(suppressMessages(mapIds(org.Hs.eg.db, keys = down_genes, column = "ENTREZID", keytype = "SYMBOL", multiVals = "first"))))
entrez_univ <- unique(na.omit(suppressMessages(mapIds(org.Hs.eg.db, keys = rownames(log_289), column = "ENTREZID", keytype = "SYMBOL", multiVals = "first"))))
epath_cli <- ReactomePA::enrichPathway(
  gene = entrez_down, universe = entrez_univ, organism = "human",
  pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.2, readable = TRUE
)
ora_reac_df <- as.data.frame(epath_cli)
if (nrow(ora_reac_df) > 0) ora_reac_df$Source <- "Reactome"

ora_all_cli <- bind_rows(ora_go_df, ora_reac_df)
fwrite(ora_all_cli, file.path(proc_dir, "GSE289574_CLI_ORA_enrichment.tsv"), sep = "\t")

# === Spearman & Group-Adjusted Rank/Residual Partial Correlations (Candidate B) ===
mat_289_indep30 <- mat_289[, idx_indep30, drop = FALSE]
cor_mat_289 <- matrix(NA_real_, nrow = length(target_genes), ncol = length(target_genes),
                      dimnames = list(target_genes, target_genes))
pval_mat_289 <- cor_mat_289
padj_mat_289 <- cor_mat_289
cor_long_289 <- list()
for (i in seq_along(target_genes)) {
  for (j in seq_along(target_genes)) {
    g1 <- target_genes[i]; g2 <- target_genes[j]
    ct <- suppressWarnings(cor.test(as.numeric(mat_289_indep30[g1, ]), as.numeric(mat_289_indep30[g2, ]),
                                    method = "spearman", exact = FALSE))
    cor_mat_289[i, j]  <- unname(ct$estimate)
    pval_mat_289[i, j] <- ct$p.value
    if (i < j) {
      cor_long_289[[length(cor_long_289) + 1]] <- data.frame(
        dataset = "GSE289574_RLE_indep30", n = ncol(mat_289_indep30), gene1 = g1, gene2 = g2,
        spearman_rho = unname(ct$estimate), p_value = ct$p.value
      )
    }
  }
}
cor_long_289_df <- bind_rows(cor_long_289)
cor_long_289_df$p_adj_BH21 <- p.adjust(cor_long_289_df$p_value, method = "BH")
for (k in seq_len(nrow(cor_long_289_df))) {
  g1 <- cor_long_289_df$gene1[k]; g2 <- cor_long_289_df$gene2[k]; qv <- cor_long_289_df$p_adj_BH21[k]
  padj_mat_289[g1, g2] <- qv
  padj_mat_289[g2, g1] <- qv
}
diag(padj_mat_289) <- 0

cat("\n=== [3/4] Analyzing GSE324978 (Rat Chronic Limb Ischemia, n=20) ===\n")
rat_dt <- fread(file.path(proc_dir, "GSE324978_fpkm_counts.tsv"))
rat_targets <- c("Klf2", "Klf4", "Vegfa", "Nos3", "Cd34", "Dll4", "Notch1", "Pecam1")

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
  cnt_r <- cnt_r[rowSums(cnt_r) >= 10, , drop = FALSE]
  cold_r <- data.frame(condition = factor(c(rep("Sham", 5), rep("PAD", 5)), levels = c("Sham", "PAD")),
                       row.names = colnames(cnt_r))
  dds_r <- DESeq(DESeqDataSetFromMatrix(cnt_r, cold_r, ~condition), quiet = TRUE)
  res_r <- as.data.frame(results(dds_r))
  res_r$gene_id   <- rownames(res_r)
  res_r$gene_name <- rat_dt$gene_name[match(res_r$gene_id, rat_dt$gene_id)]

  for (g in rat_targets) {
    sub <- rat_dt[tolower(gene_name) == tolower(g)]
    if (nrow(sub) > 1) {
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
        tissue = tissue, gene_symbol = sub$gene_name, ensembl_id = sub$gene_id,
        mean_FPKM_Sham = mean(xs), sd_FPKM_Sham = sd(xs),
        mean_FPKM_PAD  = mean(xp), sd_FPKM_PAD  = sd(xp),
        fold_change_FPKM = mean(xp) / max(mean(xs), 1e-6),
        wilcox_p_FPKM = wp, ttest_log2FPKM_p = tp,
        DESeq2_log2FC = ifelse(nrow(dr) > 0, dr$log2FoldChange[1], NA_real_),
        DESeq2_pvalue = ifelse(nrow(dr) > 0, dr$pvalue[1], NA_real_),
        DESeq2_padj   = ifelse(nrow(dr) > 0, dr$padj[1], NA_real_)
      )
      rat_samples_list[[length(rat_samples_list) + 1]] <- data.frame(
        tissue = tissue, gene = sub$gene_name,
        group = c(rep("Sham", 5), rep("PAD", 5)),
        sample = c(f_sham, f_pad), fpkm = c(xs, xp)
      )
    }
  }
}
rat_stats_df   <- bind_rows(rat_stats_list)
rat_samples_df <- bind_rows(rat_samples_list)
fwrite(rat_stats_df,   file.path(proc_dir, "GSE324978_rat_limb_ischemia_stats.tsv"), sep = "\t")
fwrite(rat_samples_df, file.path(proc_dir, "GSE324978_rat_target_samples.tsv"),      sep = "\t")

cat("\n=== [4/4] Analyzing GSE287118 (Human PAD Calf Muscle Cohort, n=86) ===\n")
meta_287 <- fread(file.path(proc_dir, "GSE287118_sample_meta.tsv"))
raw_287  <- fread(file.path(raw_dir, "GSE287118_TPM_values.csv.gz"))
ens_287  <- sub("[.].*", "", raw_287[[1]])
mat_287  <- as.matrix(raw_287[, meta_287$sample_id, with = FALSE])
storage.mode(mat_287) <- "numeric"
rownames(mat_287) <- ens_287

ens_targets <- c(
  KLF2 = "ENSG00000127528", KLF4 = "ENSG00000136826", VEGFA = "ENSG00000112715",
  NOS3 = "ENSG00000164867", CD34 = "ENSG00000174059", PECAM1 = "ENSG00000261371", DLL4 = "ENSG00000128917"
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
      ct <- suppressWarnings(cor.test(as.numeric(tmat_287[g1, ]), as.numeric(tmat_287[g2, ]),
                                      method = "spearman", exact = FALSE))
      cor_long_287[[length(cor_long_287) + 1]] <- data.frame(
        dataset = "GSE287118", n = ncol(tmat_287), gene1 = g1, gene2 = g2,
        spearman_rho = unname(ct$estimate), p_value = ct$p.value
      )
    }
  }
}
cor_long_287_df <- bind_rows(cor_long_287)
cor_long_287_df$p_adj_BH21 <- p.adjust(cor_long_287_df$p_value, method = "BH")
cor_all_df <- bind_rows(cor_long_289_df, cor_long_287_df)
stopifnot(all(cor_all_df$p_value > 0))
fwrite(cor_all_df, file.path(proc_dir, "core_gene_correlations_tissue.tsv"), sep = "\t")

calc_pair_cor_suite <- function(expr_mat_t, grp_vec, dataset_label, note_str, sex_cov = NULL) {
  out <- list()
  grp_f <- droplevels(factor(grp_vec))
  n_obs <- ncol(expr_mat_t)
  if (!is.null(sex_cov)) {
    sx_f <- droplevels(factor(sex_cov))
    des_c <- model.matrix(~grp_f + sx_f)
  } else {
    des_c <- model.matrix(~grp_f)
  }
  df_part <- n_obs - ncol(des_c) - 1L
  stopifnot(df_part > 2L)
  p_from_r_df <- function(r, df_val) {
    t_stat <- r * sqrt(df_val / pmax(1 - r^2, 1e-15))
    2 * pt(-abs(t_stat), df = df_val)
  }
  for (i in seq_along(target_genes)) {
    for (j in seq_along(target_genes)) {
      if (i < j) {
        g1 <- target_genes[i]; g2 <- target_genes[j]
        v1 <- as.numeric(expr_mat_t[g1, ]); v2 <- as.numeric(expr_mat_t[g2, ])
        ct_raw <- suppressWarnings(cor.test(v1, v2, method = "spearman", exact = FALSE))
        rk1 <- resid(lm.fit(des_c, rank(v1)))
        rk2 <- resid(lm.fit(des_c, rank(v2)))
        rk_r <- unname(cor(rk1, rk2))
        rk_p <- p_from_r_df(rk_r, df_part)
        rs1 <- resid(lm.fit(des_c, log2(v1 + 1)))
        rs2 <- resid(lm.fit(des_c, log2(v2 + 1)))
        resid_rho <- unname(suppressWarnings(cor.test(rs1, rs2, method = "spearman", exact = FALSE)$estimate))
        resid_p   <- p_from_r_df(resid_rho, df_part)
        out[[length(out) + 1]] <- data.frame(
          dataset = dataset_label, n = n_obs, df_partial = df_part,
          gene1 = g1, gene2 = g2,
          spearman_rho = unname(ct_raw$estimate), spearman_p = ct_raw$p.value,
          rank_partial_r = rk_r, rank_partial_p = rk_p,
          resid_log_spearman_rho = resid_rho, resid_log_spearman_p = resid_p,
          note = note_str, stringsAsFactors = FALSE
        )
      }
    }
  }
  df <- bind_rows(out)
  df$spearman_padj_BH21           <- p.adjust(df$spearman_p,           method = "BH")
  df$rank_partial_padj_BH21       <- p.adjust(df$rank_partial_p,       method = "BH")
  df$resid_log_spearman_padj_BH21 <- p.adjust(df$resid_log_spearman_p, method = "BH")
  df
}

calc_subgroup_cors <- function(expr_mat_t, grp_vec, dataset_label) {
  out <- list()
  for (gr in unique(as.character(grp_vec))) {
    idx <- which(as.character(grp_vec) == gr)
    sub_list <- list()
    for (i in seq_along(target_genes)) {
      for (j in seq_along(target_genes)) {
        if (i < j) {
          g1 <- target_genes[i]; g2 <- target_genes[j]
          ct <- suppressWarnings(cor.test(as.numeric(expr_mat_t[g1, idx]), as.numeric(expr_mat_t[g2, idx]),
                                          method = "spearman", exact = FALSE))
          sub_list[[length(sub_list) + 1]] <- data.frame(
            dataset = dataset_label, subgroup = gr, n = length(idx),
            gene1 = g1, gene2 = g2, spearman_rho = unname(ct$estimate), p_value = ct$p.value,
            stringsAsFactors = FALSE
          )
        }
      }
    }
    sub_df <- bind_rows(sub_list)
    sub_df$p_adj_BH21 <- p.adjust(sub_df$p_value, method = "BH")
    out[[length(out) + 1]] <- sub_df
  }
  bind_rows(out)
}

idx_indep30_noPK37 <- idx_indep30 & (meta_289$library_id != "PK37")
cor_partial_df <- bind_rows(
  calc_pair_cor_suite(mat_289[, idx_indep30, drop = FALSE], droplevels(grp_disp[idx_indep30]),
                      "GSE289574_RLE_indep30", "Primary Candidate B RLE independent subjects (n=30: Control, IC, CLI)"),
  calc_pair_cor_suite(mat_289[, idx_indep30, drop = FALSE], droplevels(grp_disp[idx_indep30]),
                      "GSE289574_RLE_indep30_inferredSex", "Sensitivity: group + expression-inferred sex adjusted (n=30)",
                      sex_cov = sex_f[idx_indep30]),
  calc_pair_cor_suite(mat_289[, idx_indep30_noPK37, drop = FALSE], droplevels(grp_disp[idx_indep30_noPK37]),
                      "GSE289574_RLE_indep29_exclPK37_sex", "Sensitivity: group + inferred sex excluding PK37 (n=29)",
                      sex_cov = sex_f[idx_indep30_noPK37]),
  calc_pair_cor_suite(mat_289, grp_disp,
                      "GSE289574_RLE_all40_archive", "Archive-only non-independent descriptive values (contains 10 paired IC/IC-post); p-values withheld"),
  calc_pair_cor_suite(tmat_287, meta_287$disease_state,
                      "GSE287118_all86", "Independent validation cohort (n=86 across 4 clinical groups)")
)
arch_idx <- cor_partial_df$dataset == "GSE289574_RLE_all40_archive"
for (pcol in c("df_partial", "spearman_p", "rank_partial_p", "resid_log_spearman_p",
               "spearman_padj_BH21", "rank_partial_padj_BH21", "resid_log_spearman_padj_BH21")) {
  cor_partial_df[[pcol]][arch_idx] <- NA_real_
}
fwrite(cor_partial_df, file.path(proc_dir, "core_gene_partial_correlations.tsv"), sep = "\t")

cor_subgroup_df <- bind_rows(
  calc_subgroup_cors(mat_289, grp_disp, "GSE289574_RLE"),
  calc_subgroup_cors(tmat_287, meta_287$disease_state, "GSE287118")
)
stopifnot(all(cor_subgroup_df$p_value > 0))
fwrite(cor_subgroup_df, file.path(proc_dir, "core_gene_subgroup_correlations.tsv"), sep = "\t")

cat("KLF2 vs KLF4 partial correlations:\n")
print(cor_partial_df[cor_partial_df$gene1 == "KLF2" & cor_partial_df$gene2 == "KLF4",
      c("dataset", "n", "df_partial", "spearman_rho", "rank_partial_r", "rank_partial_p", "rank_partial_padj_BH21")])

tissue_res <- list(
  meta_289 = meta_289,
  mat_289_orig = mat_289_orig,
  mat_289 = mat_289,
  log_289 = log_289,
  tt_cli = tt_cli,
  tt_cli_ic = tt_cli_ic,
  tt_icpost_ic = tt_icpost_ic,
  consensus_cor_289 = consensus_cor_289,
  genome_mean_t = mean(tt_cli$t),
  genome_median_t = median(tt_cli$t),
  stats_4grp = stats_4grp,
  sample_expr_289 = sample_expr_289,
  cam_fry = cam_fry_df,
  targeted_gene_tstats = targ_gene_rows,
  m2_sensitivity = m2_sens_df,
  sex_audit = sex_audit,
  ora_cli = ora_all_cli,
  cor_mat_289 = cor_mat_289,
  pval_mat_289 = pval_mat_289,
  padj_mat_289 = padj_mat_289,
  rat_stats = rat_stats_df,
  rat_samples = rat_samples_df,
  sample_expr_287 = sample_expr_287,
  cor_all = cor_all_df,
  cor_partial = cor_partial_df,
  cor_subgroup = cor_subgroup_df
)
saveRDS(tissue_res, file.path(proc_dir, "stage3_tissue_results.rds"))
cat("\n=== Step 02 (Candidate B + CAMERA/fry) completed successfully! ===\n")
