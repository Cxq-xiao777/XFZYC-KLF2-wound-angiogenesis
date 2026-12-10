#!/usr/bin/env Rscript
# Stage 3 Step 5: Generate Publication-Grade Figure 7 (Panels A-F)
# Typography: Times New Roman | Palette: Cohesive Warm Gray / Amber / Steel Blue

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(jsonlite)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  library(cowplot)
})

args        <- commandArgs(trailingOnly = TRUE)
panels_only <- "--panels-only" %in% args
panel_arg   <- sub("^--panel=", "", grep("^--panel=", args, value = TRUE))
only_panel  <- if (length(panel_arg) > 0) toupper(panel_arg[1]) else ""
pdir_arg    <- sub("^--panels-dir=", "", grep("^--panels-dir=", args, value = TRUE))

base_dir   <- normalizePath(".", mustWork = TRUE)
raw_dir    <- file.path(base_dir, "data", "raw")
proc_dir   <- file.path(base_dir, "data", "processed")
fig_dir    <- file.path(base_dir, "figures")
panels_dir <- if (length(pdir_arg) > 0) pdir_arg[1] else file.path(fig_dir, "panels")
dir.create(panels_dir, recursive = TRUE, showWarnings = FALSE)

grDevices::quartzFonts(
  TNR = grDevices::quartzFont(c(
    "Times New Roman",
    "Times New Roman Bold",
    "Times New Roman Italic",
    "Times New Roman Bold Italic"
  ))
)
grDevices::pdfFonts(TNR = grDevices::pdfFonts()$Times)

save_pub_plot <- function(plot_obj, stem, w_mm, h_mm, make_tiff = TRUE) {
  pdf_path <- paste0(stem, ".pdf")
  png_path <- paste0(stem, ".png")

  grDevices::quartz(type = "pdf", file = pdf_path, width = w_mm / 25.4, height = h_mm / 25.4, bg = "white")
  print(plot_obj)
  grDevices::dev.off()

  grDevices::png(png_path, width = w_mm, height = h_mm, units = "mm", res = 300, type = "quartz", bg = "white")
  print(plot_obj)
  grDevices::dev.off()

  if (make_tiff) {
    tif_path <- paste0(stem, ".tiff")
    grDevices::tiff(tif_path, width = w_mm, height = h_mm, units = "mm", res = 600, type = "quartz", bg = "white")
    print(plot_obj)
    grDevices::dev.off()
    suppressWarnings(system2("sips", c("-s", "format", "tiff", "-s", "formatOptions", "lzw",
                                       "-s", "dpiWidth", "600", "-s", "dpiHeight", "600",
                                       tif_path, "--out", tif_path),
                             stdout = FALSE, stderr = FALSE))
  }
}

theme_sci <- function(base_size = 7.5) {
  theme_classic(base_size = base_size, base_family = "TNR") +
    theme(
      text = element_text(family = "TNR", color = "#1A1A1A"),
      plot.title = element_text(size = base_size + 0.6, face = "bold", hjust = 0.5, margin = margin(b = 3)),
      plot.subtitle = element_text(size = base_size - 0.6, hjust = 0.5, color = "#4A4A4A", margin = margin(b = 2)),
      axis.title = element_text(size = base_size + 0.2, face = "bold", color = "#1A1A1A"),
      axis.text = element_text(size = base_size - 0.6, color = "#222222"),
      axis.line = element_line(linewidth = 0.5, color = "#1A1A1A"),
      axis.ticks = element_line(linewidth = 0.45, color = "#1A1A1A"),
      axis.ticks.length = unit(1.2, "mm"),
      legend.text = element_text(size = base_size - 0.8),
      legend.title = element_text(size = base_size - 0.4, face = "bold"),
      legend.background = element_blank(),
      legend.key = element_blank(),
      strip.background = element_rect(fill = "#F4F2EE", color = "#CFCAC2", linewidth = 0.4),
      strip.text = element_text(size = base_size - 0.3, face = "bold", color = "#1A1A1A", margin = margin(t = 2, b = 2)),
      plot.margin = margin(3, 3.5, 3, 3.5, unit = "mm")
    )
}

ec_res <- readRDS(file.path(proc_dir, "stage3_ec_reg_results.rds"))

# ==============================================================================
# Panel 7A: GSE266589 Pro-Angiogenic EC Model (Volcano + Key Target Bars)
# ==============================================================================
r266 <- ec_res$res_266 %>%
  filter(!is.na(pvalue) & !is.na(log2FoldChange)) %>%
  mutate(
    raw_neglog10p = -log10(pmax(pvalue, 1e-300)),
    capped = raw_neglog10p > 30,
    y_plot = pmin(raw_neglog10p, 30),
    Status = case_when(
      log2FoldChange >  0.5 & pvalue < 0.05 ~ "Up",
      log2FoldChange < -0.5 & pvalue < 0.05 ~ "Down",
      TRUE ~ "NS"
    )
  )

hl_266 <- r266 %>%
  filter((symbol %in% c("KLF2", "KLF4") & Status == "Down") |
         (symbol %in% c("ATF3", "ANGPT2", "ANGPT1") & Status == "Up")) %>%
  mutate(hl_grp = ifelse(Status == "Down", "Repressed", "Induced"))

stopifnot(all(hl_266$Status != "NS"))

p7A_vol <- ggplot(r266, aes(x = log2FoldChange, y = y_plot)) +
  geom_point(data = subset(r266, Status == "NS"), color = "#CCC7BF", size = 0.65, alpha = 0.5) +
  geom_point(data = subset(r266, Status == "Down"), color = "#7CB5EC", size = 0.8, alpha = 0.65) +
  geom_point(data = subset(r266, Status == "Up"), color = "#F0AD6B", size = 0.8, alpha = 0.65) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "#555555", linewidth = 0.38) +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", color = "#555555", linewidth = 0.38) +
  geom_point(data = hl_266, aes(fill = hl_grp, shape = capped), size = 2.3, stroke = 0.6, color = "#1A1A1A") +
  scale_shape_manual(values = c("FALSE" = 21, "TRUE" = 24), guide = "none") +
  scale_fill_manual(values = c("Repressed" = "#235789", "Induced" = "#C85A32"), guide = "none") +
  ggrepel::geom_label_repel(
    data = hl_266,
    aes(label = symbol, color = hl_grp),
    family = "TNR", fontface = "bold.italic", size = 2.25,
    fill = alpha("white", 0.90), label.size = 0.2, label.padding = unit(0.1, "lines"),
    box.padding = 0.36, point.padding = 0.22, min.segment.length = 0,
    segment.size = 0.35, segment.color = "#444444", max.overlaps = Inf, force = 2.0, seed = 42
  ) +
  scale_color_manual(values = c("Repressed" = "#235789", "Induced" = "#C85A32"), guide = "none") +
  coord_cartesian(xlim = c(-6.5, 6.5), ylim = c(0, 32.5)) +
  labs(
    title = NULL,
    x = expression(bold(log[2]*"FC (Ad-SRSF1 / Ad-GFP)")),
    y = expression(bold(-log[10]*"("*bolditalic(p)*") [cap = 30]"))
  ) +
  theme_sci() +
  theme(plot.margin = margin(3, 1.5, 3, 3, unit = "mm"))

genes_7a <- c("KLF2", "KLF4", "ATF3", "ANGPT2")
norm_266_df <- fread(file.path(proc_dir, "GSE266589_target_norm_counts.tsv")) %>%
  pivot_longer(cols = all_of(genes_7a), names_to = "gene", values_to = "norm_cnt") %>%
  mutate(
    gene = factor(gene, levels = genes_7a),
    condition = factor(ifelse(condition == "Ctrl", "Ad-GFP", "Ad-SRSF1"), levels = c("Ad-GFP", "Ad-SRSF1")),
    log_expr = log2(norm_cnt + 1)
  )

sum_266 <- norm_266_df %>%
  group_by(gene, condition) %>%
  summarise(mean_v = mean(log_expr), sd_v = sd(log_expr), .groups = "drop")

sig_266 <- r266 %>%
  filter(symbol %in% genes_7a) %>%
  transmute(
    gene = factor(symbol, levels = genes_7a),
    star = ifelse(pvalue < 0.001, "***", ifelse(pvalue < 0.01, "**", ifelse(pvalue < 0.05, "*", "ns")))
  ) %>%
  left_join(
    norm_266_df %>% group_by(gene) %>% summarise(ymax = max(log_expr), ymin = min(log_expr), .groups = "drop"),
    by = "gene"
  ) %>%
  mutate(y_pos = ymax + 0.14 * pmax(ymax - ymin, 1.5),
         y_pad = ymax + 0.34 * pmax(ymax - ymin, 1.5))

pad_266 <- sig_266 %>% transmute(gene = gene, condition = factor("Ad-GFP", levels = c("Ad-GFP", "Ad-SRSF1")), log_expr = y_pad)

p7A_bar <- ggplot(norm_266_df, aes(x = condition, y = log_expr, fill = condition, color = condition)) +
  geom_blank(data = pad_266) +
  geom_col(data = sum_266, aes(y = mean_v), width = 0.56, alpha = 0.85, linewidth = 0.45) +
  geom_errorbar(data = sum_266, aes(y = mean_v, ymin = mean_v - sd_v, ymax = mean_v + sd_v),
                width = 0.22, linewidth = 0.4, color = "#1A1A1A") +
  geom_jitter(width = 0.12, size = 1.0, color = "#1A1A1A", show.legend = FALSE) +
  geom_text(data = sig_266, aes(x = 1.5, y = y_pos, label = star), inherit.aes = FALSE,
            family = "TNR", fontface = "bold", size = 2.7) +
  facet_wrap(~gene, scales = "free_y", ncol = 2) +
  scale_fill_manual(values = c("Ad-GFP" = "#D9D5CF", "Ad-SRSF1" = "#BCD6F5"), guide = "none") +
  scale_color_manual(values = c("Ad-GFP" = "#8C857B", "Ad-SRSF1" = "#3B7DD8"), guide = "none") +
  labs(
    title = NULL,
    x = NULL,
    y = expression(bold(log[2]*"(Norm. Counts + 1)"))
  ) +
  theme_sci() +
  theme(
    strip.text = element_text(face = "bold.italic"),
    axis.text.x = element_text(angle = 25, hjust = 1, size = 6.2),
    plot.margin = margin(3, 3, 3, 1.5, unit = "mm")
  )

p7A <- p7A_vol + p7A_bar + plot_layout(widths = c(1.08, 1))

# ==============================================================================
# Panel 7B: GSE152897 Human PAEC siKLF2/4 vs siControl Z-score Heatmap + log2FC
# ==============================================================================
vst_df <- fread(file.path(proc_dir, "GSE152897_vst_targets.tsv")) %>%
  filter(symbol %in% c("DLL4", "ANGPT2", "UNC5B", "CXCR4", "SOX17", "APLN", "PGF", "ESM1", "VEGFA", "NOS3", "KLF2", "KLF4")) %>%
  arrange(desc(log2FoldChange))

samp_cols <- c("LC2", "LC3", "LC4", "LK2", "LK3", "LK4")
zmat <- t(scale(t(as.matrix(vst_df[, ..samp_cols]))))
rownames(zmat) <- vst_df$symbol

heat_long <- as.data.frame(zmat) %>%
  mutate(symbol = factor(rownames(zmat), levels = rev(vst_df$symbol))) %>%
  pivot_longer(cols = all_of(samp_cols), names_to = "sample", values_to = "zscore") %>%
  mutate(
    sample = factor(sample, levels = samp_cols),
    samp_lbl = factor(
      case_when(
        sample == "LC2" ~ "siC-1", sample == "LC3" ~ "siC-2", sample == "LC4" ~ "siC-3",
        sample == "LK2" ~ "siKLF-1", sample == "LK3" ~ "siKLF-2", sample == "LK4" ~ "siKLF-3"
      ),
      levels = c("siC-1", "siC-2", "siC-3", "siKLF-1", "siKLF-2", "siKLF-3")
    )
  )

anno_top <- data.frame(
  samp_lbl = factor(c("siC-1", "siC-2", "siC-3", "siKLF-1", "siKLF-2", "siKLF-3"),
                    levels = c("siC-1", "siC-2", "siC-3", "siKLF-1", "siKLF-2", "siKLF-3")),
  group = factor(c(rep("siControl", 3), rep("siKLF2/4", 3)), levels = c("siControl", "siKLF2/4")),
  y = 1
)

p7B_anno <- ggplot(anno_top, aes(x = samp_lbl, y = y, fill = group)) +
  geom_tile(color = "white", linewidth = 0.5) +
  scale_fill_manual(values = c("siControl" = "#8C857B", "siKLF2/4" = "#3B7DD8"), name = NULL) +
  labs(title = NULL, x = NULL, y = NULL) +
  theme_void(base_family = "TNR") +
  theme(
    plot.title = element_text(family = "TNR", size = 8.1, face = "bold", hjust = 0.5, margin = margin(b = 2)),
    legend.position = "top",
    legend.text = element_text(family = "TNR", size = 6.5),
    legend.key.size = unit(3.0, "mm"),
    legend.margin = margin(b = 1),
    plot.margin = margin(2, 1, 0, 2, unit = "mm")
  )

p7B_heat <- ggplot(heat_long, aes(x = samp_lbl, y = symbol, fill = zscore)) +
  geom_tile(color = "white", linewidth = 0.4) +
  scale_fill_gradient2(low = "#235789", mid = "#FFFFFF", high = "#C85A32", midpoint = 0,
                       limits = c(-1.8, 1.8), oob = scales::squish,
                       name = expression(bold(bolditalic(z)*"-score"))) +
  labs(x = NULL, y = NULL) +
  theme_sci() +
  theme(
    axis.text.x = element_text(angle = 30, hjust = 1, size = 6.4),
    axis.text.y = element_text(size = 6.8, face = "bold.italic"),
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    legend.position = "bottom",
    legend.key.width = unit(5.5, "mm"),
    legend.key.height = unit(2.2, "mm"),
    legend.margin = margin(t = 0),
    plot.margin = margin(0, 1, 2, 2, unit = "mm")
  )

lfc_df <- vst_df %>%
  mutate(
    symbol = factor(symbol, levels = rev(vst_df$symbol)),
    dir = ifelse(log2FoldChange >= 0, "Derepressed", "Repressed"),
    star = ifelse(pvalue < 0.001, "***", ifelse(pvalue < 0.01, "**", ifelse(pvalue < 0.05, "*", "ns"))),
    lbl_x = ifelse(log2FoldChange >= 0, log2FoldChange + 0.15, log2FoldChange - 0.15),
    hj = ifelse(log2FoldChange >= 0, 0, 1)
  )

p7B_lfc <- ggplot(lfc_df, aes(x = log2FoldChange, y = symbol, fill = dir)) +
  geom_vline(xintercept = 0, color = "#444444", linewidth = 0.4) +
  geom_col(width = 0.65, alpha = 0.9) +
  geom_text(aes(x = lbl_x, label = star, hjust = hj), family = "TNR", fontface = "bold", size = 2.3) +
  scale_fill_manual(values = c("Derepressed" = "#E68A2E", "Repressed" = "#3B7DD8"), guide = "none") +
  scale_x_continuous(limits = c(-3.7, 4.1), breaks = c(-2, 0, 2, 4)) +
  labs(x = expression(bold(log[2]*"FC")), y = NULL) +
  theme_sci() +
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    plot.margin = margin(0, 3, 2, 0.5, unit = "mm")
  )

p7B <- (p7B_anno + plot_spacer() + plot_layout(widths = c(1.55, 1))) /
       (p7B_heat + p7B_lfc + plot_layout(widths = c(1.55, 1))) +
       plot_layout(heights = c(0.24, 1))

# ==============================================================================
# Panel 7C: GSE152897 UP-DEG ORA + GSEA Brake Release (GO:0016525)
# ==============================================================================
ora_152 <- ec_res$ora_up_152 %>%
  filter(ID %in% c("GO:0008284", "GO:0001944", "GO:0006935", "GO:0030335",
                   "GO:0048514", "GO:0001525", "GO:0050920", "GO:0035239")) %>%
  mutate(
    neglog10padj = -log10(p.adjust),
    clean_term = case_when(
      ID == "GO:0008284" ~ "Pos. reg. of cell proliferation",
      ID == "GO:0030335" ~ "Pos. reg. of cell migration",
      TRUE ~ str_to_sentence(Description)
    )
  ) %>%
  arrange(neglog10padj) %>%
  mutate(clean_term = factor(clean_term, levels = clean_term))

p7C_top <- ggplot(ora_152, aes(x = neglog10padj, y = clean_term)) +
  geom_segment(aes(x = 0, xend = neglog10padj, y = clean_term, yend = clean_term), color = "#FCE0C1", linewidth = 0.9) +
  geom_point(aes(size = Count, fill = neglog10padj), shape = 21, color = "#1A1A1A", stroke = 0.45) +
  geom_vline(xintercept = -log10(0.05), linetype = "dashed", color = "#666666", linewidth = 0.4) +
  scale_fill_gradient(low = "#F0AD6B", high = "#C85A32", name = expression(bold(-log[10]*"(FDR)")),
                      guide = guide_colorbar(display = "gradient")) +
  scale_size_continuous(range = c(2.0, 4.0), breaks = c(15, 25, 30), name = "Genes") +
  scale_x_continuous(expand = expansion(mult = c(0.02, 0.16))) +
  labs(
    title = NULL,
    x = expression(bold(-log[10]*"(Adjusted "*bolditalic(p)*" value)")),
    y = NULL
  ) +
  theme_sci() +
  theme(
    axis.text.y = element_text(size = 6.3),
    legend.key.height = unit(2.4, "mm"),
    legend.key.width = unit(2.3, "mm"),
    legend.box.margin = margin(t = 2, l = -2),
    plot.margin = margin(3, 3, 2, 3, unit = "mm")
  )

# GSEA curve for GO:0016525 (negative regulation of angiogenesis)
go_list <- readRDS(file.path(proc_dir, "local_gobp_sets.rds"))
neg_ang_name <- grep("^GO:0016525 ", names(go_list), value = TRUE)[1]
neg_ang_row  <- ec_res$gsea_152 %>% filter(GO_ID == "GO:0016525")

calc_gsea_curve <- function(stats_vec, gene_set) {
  N <- length(stats_vec)
  hits <- which(names(stats_vec) %in% gene_set)
  Nh <- length(hits); Nm <- N - Nh
  w <- abs(stats_vec[hits])
  up <- numeric(N); up[hits] <- w / sum(w)
  dn <- rep(1 / Nm, N); dn[hits] <- 0
  rs <- cumsum(up - dn)
  idx_pts <- sort(unique(c(0, hits - 1, hits, N)))
  es_vec  <- c(0, rs[idx_pts[idx_pts > 0]])
  stopifnot(length(es_vec) == length(idx_pts), abs(tail(es_vec, 1)) < 1e-8)
  list(
    curve = data.frame(rank = idx_pts, es = es_vec),
    ticks = data.frame(rank = hits)
  )
}
gc_neg <- calc_gsea_curve(ec_res$ranks_152, go_list[[neg_ang_name]])
nes_neg_str <- ifelse(neg_ang_row$NES[1] < 0,
                      sprintf("\u2212%.2f", abs(neg_ang_row$NES[1])),
                      sprintf("%.2f", neg_ang_row$NES[1]))
gsea_line2_expr <- sprintf("bold('NES = %s,')~bolditalic(p)==bold('%.4f')",
                           nes_neg_str, neg_ang_row$pval[1])
gsea_line3_txt  <- sprintf("FDR = %.3f", neg_ang_row$padj[1])

p7C_bot <- ggplot(gc_neg$curve, aes(x = rank, y = es)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "#777777", linewidth = 0.35) +
  geom_line(color = "#3B7DD8", linewidth = 0.72) +
  geom_segment(data = gc_neg$ticks, aes(x = rank, xend = rank, y = -0.49, yend = -0.57),
               color = "#235789", linewidth = 0.3, alpha = 0.8) +
  annotate("rect", xmin = 300, xmax = 9900, ymin = -0.45, ymax = -0.17,
           fill = alpha("white", 0.92), color = "#235789", linewidth = 0.25) +
  annotate("text", x = 550, y = -0.225, label = "GO:0016525 (Neg. Reg.)", hjust = 0, vjust = 0.5,
           family = "TNR", fontface = "bold", size = 1.68, color = "#235789") +
  annotate("text", x = 550, y = -0.310, label = gsea_line2_expr, parse = TRUE, hjust = 0, vjust = 0.5,
           family = "TNR", size = 1.68, color = "#235789") +
  annotate("text", x = 550, y = -0.395, label = gsea_line3_txt, hjust = 0, vjust = 0.5,
           family = "TNR", fontface = "bold", size = 1.68, color = "#235789") +
  scale_x_continuous(breaks = c(0, 4000, 8000, 12000), labels = c("0", "4k", "8k", "12k"), expand = c(0.02, 0)) +
  coord_cartesian(ylim = c(-0.60, 0.12)) +
  labs(
    title = NULL,
    x = expression(bold("Gene Rank (siKLF2/4 High" %->% "siControl High)")),
    y = "ES"
  ) +
  theme_sci() +
  theme(
    plot.margin = margin(1, 3, 3, 3, unit = "mm")
  )

p7C <- p7C_top / p7C_bot + plot_layout(heights = c(1.35, 1))

# ==============================================================================
# Panel 7D: Multi-Track Chromatin Regulation (hg19 VEGFA & CD34)
# ==============================================================================
plot_locus_track <- function(gene_sym, xmin, xmax) {
  gm    <- ec_res$hg19_models[[gene_sym]]
  exons <- as.data.frame(gm$exons)
  loops <- ec_res$loop_hits %>%
    filter(gene == gene_sym) %>%
    mutate(
      x1 = pmin(anchor1_mid, anchor2_mid),
      x2 = pmax(anchor1_mid, anchor2_mid),
      mid = (x1 + x2) / 2,
      span = x2 - x1,
      dir = ifelse(logFC >= 0, "Gained (siKLF)", "Lost (siKLF)"),
      h_arc = 0.25 + 0.65 * (span / max(span, 1))
    ) %>%
    filter(x2 >= xmin & x1 <= xmax)

  # Generate smooth parabolic Bezier points for each loop arc
  arc_pts <- list()
  t_seq <- seq(0, 1, length.out = 40)
  for (i in seq_len(nrow(loops))) {
    lp <- loops[i, ]
    x_arc <- (1 - t_seq)^2 * lp$x1 + 2 * (1 - t_seq) * t_seq * lp$mid + t_seq^2 * lp$x2
    y_arc <- 0.55 + 2 * (1 - t_seq) * t_seq * lp$h_arc * 1.8
    arc_pts[[i]] <- data.frame(x = x_arc, y = y_arc, loop_id = i, dir = lp$dir, PValue = lp$PValue)
  }
  arc_df <- bind_rows(arc_pts)

  atac <- ec_res$atac_hits %>%
    filter(gene == gene_sym, peak_end >= xmin, peak_start <= xmax)

  min_p <- min(loops$PValue, na.rm = TRUE)
  sc_p  <- strsplit(formatC(min_p, format = "e", digits = 1), "e")[[1]]
  p_note_expr <- sprintf(
    "bolditalic('%s')*bold(' | HiChIP loops: ')*bolditalic(n)*bold(' = %d (min ')*bolditalic(p)*bold(' = %s')%%*%%bold('10')^bold(%d)*bold(') | ATAC peaks: ')*bolditalic(n)*bold(' = %d')",
    gene_sym, nrow(loops), sc_p[1], as.integer(sc_p[2]), nrow(atac)
  )
  y_track_lbls <- parse(text = c(sprintf("bolditalic('%s')", gene_sym), "bold('ATAC')", "bold('HiChIP')"))

  g <- ggplot() +
    # Track divider lines & labels
    geom_hline(yintercept = c(0.55, 0.22), color = "#E2DFD9", linewidth = 0.3) +
    # HiChIP loops
    {if (nrow(arc_df) > 0) geom_path(data = arc_df, aes(x = x / 1e6, y = y, group = loop_id, color = dir), linewidth = 0.55, alpha = 0.85)} +
    scale_color_manual(values = c("Lost (siKLF)" = "#3B7DD8", "Gained (siKLF)" = "#C85A32"), name = "HiChIP Loops") +
    # ATAC-seq peaks (y: 0.24..0.46)
    geom_rect(data = atac, aes(xmin = peak_start / 1e6, xmax = peak_end / 1e6, ymin = 0.26, ymax = 0.46, fill = region_class),
              color = NA) +
    scale_fill_manual(values = c("Promoter (±5 kb)" = "#E68A2E", "Gene body / Flanking (±25 kb)" = "#6B8EAD"), name = "ATAC Peaks") +
    # Gene intron line + exons (y: 0.05..0.15)
    annotate("segment", x = gm$start / 1e6, xend = gm$end / 1e6, y = 0.10, yend = 0.10, color = "#1A1A1A", linewidth = 0.5) +
    geom_rect(data = exons, aes(xmin = start / 1e6, xmax = end / 1e6, ymin = 0.05, ymax = 0.15), fill = "#235789", color = "#235789") +
    # TSS marker
    annotate("segment", x = gm$tss / 1e6, xend = gm$tss / 1e6, y = 0.02, yend = 0.52,
             linetype = "dashed", color = "#C85A32", linewidth = 0.45) +
    annotate("text", x = (xmin + 0.015 * (xmax - xmin)) / 1e6, y = 1.43, label = p_note_expr, parse = TRUE,
             hjust = 0, family = "TNR", size = 2.05, color = "#333333") +
    annotate("text", x = gm$tss / 1e6, y = 0.50, label = "TSS", hjust = -0.15, family = "TNR",
             size = 1.9, fontface = "bold", color = "#C85A32") +
    scale_x_continuous(limits = c(xmin / 1e6, xmax / 1e6), expand = c(0.01, 0), labels = function(x) sprintf("%.2f", x)) +
    scale_y_continuous(limits = c(0, 1.52), breaks = c(0.10, 0.36, 0.95), labels = y_track_lbls) +
    labs(title = NULL, x = sprintf("%s Position (Mb, hg19)", gm$chrom), y = NULL) +
    theme_sci() +
    theme(
      axis.text.y = element_text(size = 6.2, face = "bold"),
      axis.ticks.y = element_blank(),
      axis.line.y = element_blank(),
      legend.position = "none",
      plot.margin = margin(2, 3, 2, 2, unit = "mm")
    )
  g
}

p7D_vegfa <- plot_locus_track("VEGFA", 43640000,  44048000)
p7D_cd34  <- plot_locus_track("CD34",  207995000, 208108000)

# Add clean shared legend strip at top of 7D
leg_7d_df <- data.frame(
  x = c(1, 2, 3, 4), y = 1,
  lbl = factor(c("Lost Loop (siKLF)", "Gained Loop (siKLF)", "Promoter ATAC (±5 kb)", "Gene body / Distal ATAC"),
               levels = c("Lost Loop (siKLF)", "Gained Loop (siKLF)", "Promoter ATAC (±5 kb)", "Gene body / Distal ATAC")),
  col = c("#3B7DD8", "#C85A32", "#E68A2E", "#6B8EAD")
)
p7D_leg <- ggplot(leg_7d_df, aes(x = x, y = y, color = lbl)) +
  geom_point(shape = 15, size = 2.5) +
  scale_color_manual(values = setNames(leg_7d_df$col, leg_7d_df$lbl), name = NULL) +
  theme_void(base_family = "TNR") +
  theme(legend.position = "top", legend.text = element_text(family = "TNR", size = 5.6),
        legend.key.size = unit(2.2, "mm"), legend.margin = margin(0, 0, 0, 0),
        plot.margin = margin(0, 1, 0, 9, unit = "mm"))
leg_grob <- cowplot::get_legend(p7D_leg)

p7D <- cowplot::plot_grid(leg_grob, p7D_vegfa, p7D_cd34, ncol = 1, rel_heights = c(0.14, 1, 1))

# ==============================================================================
# Panel 7E: JASPAR Base Probability Matrix Heatmap + Consensus Strip (Option 4A)
# ==============================================================================
j2 <- fromJSON(file.path(raw_dir, "JASPAR_MA1515.2_KLF2.json"))
j4 <- fromJSON(file.path(raw_dir, "JASPAR_MA0039.5_KLF4.json"))

make_ppm_df <- function(pfm_list, facet_label) {
  m <- rbind(A = pfm_list$A, C = pfm_list$C, G = pfm_list$G, T = pfm_list$T)
  prob <- sweep(m + 0.8 * 0.25, 2, colSums(m) + 0.8, "/")
  df <- as.data.frame(prob)
  colnames(df) <- as.character(1:ncol(prob))
  df$base <- rownames(df)
  long <- pivot_longer(df, cols = as.character(1:ncol(prob)), names_to = "pos", values_to = "prob") %>%
    mutate(
      pos = as.integer(pos),
      base = factor(base, levels = c("T", "G", "C", "A")),
      facet_lbl = facet_label,
      lbl = sprintf("%.2f", prob),
      txt_col = ifelse(prob >= 0.50, "white", "#222222")
    )
  cons_bases <- rownames(prob)[apply(prob, 2, which.max)]
  cons_df <- data.frame(
    pos = 1:ncol(prob),
    cons_base = cons_bases,
    facet_lbl = facet_label,
    is_shared = (1:ncol(prob)) %in% c(1, 2, 4, 6, 7, 8)
  )
  list(ppm = long, cons = cons_df)
}

ppm2 <- make_ppm_df(j2$pfm, "KLF2 (MA1515.2)")
ppm4 <- make_ppm_df(j4$pfm, "KLF4 (MA0039.5)")
ppm_all  <- bind_rows(ppm2$ppm, ppm4$ppm) %>%
  mutate(facet_lbl = factor(facet_lbl, levels = c("KLF2 (MA1515.2)", "KLF4 (MA0039.5)")))
cons_all <- bind_rows(ppm2$cons, ppm4$cons) %>%
  mutate(facet_lbl = factor(facet_lbl, levels = c("KLF2 (MA1515.2)", "KLF4 (MA0039.5)")),
         y_pos = 5)

p7E <- ggplot() +
  geom_tile(data = ppm_all, aes(x = pos, y = as.numeric(base), fill = prob), color = "white", linewidth = 0.5) +
  geom_text(data = ppm_all, aes(x = pos, y = as.numeric(base), label = lbl, color = txt_col),
            family = "TNR", fontface = "bold", size = 1.80, show.legend = FALSE) +
  scale_color_identity() +
  scale_fill_gradientn(
    colours = c("#FFFFFF", "#FCE0C1", "#E68A2E", "#C85A32"),
    limits = c(0, 1), breaks = c(0, 0.5, 1), name = "Prob.",
    guide = guide_colorbar(title.position = "top", title.hjust = 0.5, barwidth = unit(28, "mm"), barheight = unit(2.2, "mm"))
  ) +
  geom_rect(
    data = cons_all,
    aes(xmin = pos - 0.5, xmax = pos + 0.5, ymin = y_pos - 0.5, ymax = y_pos + 0.5),
    fill = ifelse(cons_all$is_shared, "#F4ECE1", "#D8E9FA"),
    color = "white", linewidth = 0.6
  ) +
  geom_text(data = cons_all, aes(x = pos, y = y_pos, label = cons_base),
            family = "TNR", fontface = "bold", size = 2.35, color = "#1A1A1A") +
  geom_hline(yintercept = 4.5, color = "#8C857B", linewidth = 0.5) +
  facet_wrap(~facet_lbl, ncol = 1) +
  scale_x_continuous(breaks = 1:8, expand = c(0.02, 0)) +
  scale_y_continuous(breaks = 1:5, labels = c("T", "G", "C", "A", "Cons."), expand = c(0.02, 0)) +
  labs(title = NULL, x = "Motif Position (bp)", y = NULL) +
  theme_sci() +
  theme(
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    axis.text.y = element_text(face = "bold", size = 6.5),
    axis.text.x = element_text(face = "bold", size = 6.5),
    legend.position = "bottom",
    legend.title = element_text(size = 6.1, face = "bold", margin = margin(b = 1)),
    legend.margin = margin(t = 0)
  )

# ==============================================================================
# Panel 7F: Cross-Species (Human hg38 & Rat GRCr8) Promoter Binding Map & Score Matrix
# ==============================================================================
jp_all <- fread(file.path(proc_dir, "JASPAR_promoter_binding_sites.tsv")) %>%
  filter(toupper(gene) %in% c("VEGFA", "NOS3", "CD34"))
row_order <- c(
  "Human VEGFA", "Rat Vegfa",
  "Human NOS3",  "Rat Nos3",
  "Human CD34",  "Rat Cd34"
)
jp_hc <- jp_all %>%
  filter(high_conf == TRUE) %>%
  mutate(
    prom_lbl = factor(paste(species, gene), levels = rev(row_order)),
    y_num = as.numeric(prom_lbl),
    y_off = ifelse(TF == "KLF2", y_num + 0.16, y_num - 0.16)
  )

bg_bands <- data.frame(
  y_num = seq_along(row_order),
  prom_lbl = factor(rev(row_order), levels = rev(row_order)),
  pair_grp = rep(1:3, each = 2) %% 2 == 1
)

y_prom_exprs <- parse(text = c(
  "bold('Rat')~bolditalic('Cd34')",
  "bold('Human')~bolditalic('CD34')",
  "bold('Rat')~bolditalic('Nos3')",
  "bold('Human')~bolditalic('NOS3')",
  "bold('Rat')~bolditalic('Vegfa')",
  "bold('Human')~bolditalic('VEGFA')"
))

p7F_map <- ggplot() +
  geom_rect(data = subset(bg_bands, pair_grp), aes(xmin = -2050, xmax = 250, ymin = y_num - 0.48, ymax = y_num + 0.48),
            fill = "#F5F3EF", color = NA) +
  annotate("rect", xmin = -500, xmax = 200, ymin = 0.5, ymax = 6.5, fill = "#FCE0C1", alpha = 0.25) +
  geom_hline(yintercept = 1:6, color = "#D9D5CF", linewidth = 0.35) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#C85A32", linewidth = 0.55) +
  geom_segment(data = jp_hc, aes(x = pos_rel_TSS, xend = pos_rel_TSS, y = y_num, yend = y_off, color = TF),
               linewidth = 0.38, alpha = 0.85) +
  geom_point(data = jp_hc, aes(x = pos_rel_TSS, y = y_off, color = TF, shape = TF), size = 1.65, alpha = 0.9) +
  scale_color_manual(values = c("KLF2" = "#E68A2E", "KLF4" = "#3B7DD8"), name = "TF (Score \u2265 90%)") +
  scale_shape_manual(values = c("KLF2" = 16, "KLF4" = 18), name = "TF (Score \u2265 90%)") +
  scale_x_continuous(limits = c(-2050, 250), breaks = c(-2000, -1500, -1000, -500, 0),
                     labels = c("\u22122.0 kb", "\u22121.5 kb", "\u22121.0 kb", "\u22120.5 kb", "TSS")) +
  scale_y_continuous(limits = c(0.5, 6.5), breaks = 1:6, labels = y_prom_exprs, expand = c(0.03, 0)) +
  labs(title = NULL, x = "Position Relative to TSS", y = NULL) +
  theme_sci() +
  theme(
    axis.text.y = element_text(size = 6.7, face = "bold"),
    legend.position = "top",
    legend.key.size = unit(3.0, "mm"),
    legend.margin = margin(b = 1),
    plot.margin = margin(3, 1.5, 3, 2, unit = "mm")
  )

# Max relative score matrix across all 12 combinations
max_mat <- jp_all %>%
  group_by(species, gene, TF) %>%
  summarise(max_pct = max(rel_score) * 100, n_sites = n(), .groups = "drop") %>%
  mutate(
    prom_lbl = factor(paste(species, gene), levels = rev(row_order)),
    y_num = as.numeric(prom_lbl),
    TF = factor(TF, levels = c("KLF2", "KLF4")),
    pct_lbl = sprintf("%.1f%%", max_pct),
    n_lbl = sprintf("bold('(')*bolditalic(n)*bold(' = %d)')", n_sites)
  )

p7F_mat <- ggplot(max_mat, aes(x = TF, y = y_num, fill = max_pct)) +
  geom_tile(height = 0.96, color = "white", linewidth = 0.5) +
  geom_text(aes(y = y_num + 0.16, label = pct_lbl), family = "TNR", fontface = "bold", size = 1.95, color = "white") +
  geom_text(aes(y = y_num - 0.17, label = n_lbl), parse = TRUE, family = "TNR", size = 1.95, color = "white") +
  scale_fill_gradient(low = "#7CB5EC", high = "#C85A32", limits = c(89, 100), name = "Max %") +
  scale_y_continuous(limits = c(0.5, 6.5), breaks = 1:6, expand = c(0.03, 0)) +
  labs(title = NULL, x = "Peak Score (n: \u226585%)", y = NULL) +
  theme_sci() +
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line = element_blank(),
    axis.text.x = element_text(size = 6.8, face = "bold"),
    legend.position = "none",
    plot.margin = margin(3, 3, 3, 1, unit = "mm")
  )

p7F <- p7F_map + p7F_mat + plot_layout(widths = c(2.45, 1))

# ==============================================================================
# Assemble Full Figure 7 (180 mm x 220 mm) with Clean Panel Labels A-F
# ==============================================================================
if (!panels_only) {
  tag_panel <- function(p, tag_chr) {
    cowplot::ggdraw() +
      cowplot::draw_plot(p, x = 0.025, y = 0, width = 0.975, height = 0.97) +
      cowplot::draw_label(tag_chr, x = 0.008, y = 0.992, hjust = 0, vjust = 1,
                          fontfamily = "TNR", fontface = "bold", size = 13, color = "#1A1A1A")
  }

  row1 <- cowplot::plot_grid(tag_panel(p7A, "A"), tag_panel(p7B, "B"), ncol = 2, rel_widths = c(0.49, 0.51))
  row2 <- cowplot::plot_grid(tag_panel(p7C, "C"), tag_panel(p7D, "D"), ncol = 2, rel_widths = c(0.44, 0.56))
  row3 <- cowplot::plot_grid(tag_panel(p7E, "E"), tag_panel(p7F, "F"), ncol = 2, rel_widths = c(0.35, 0.65))

  fig7_full <- cowplot::plot_grid(row1, row2, row3, ncol = 1, rel_heights = c(0.95, 1.08, 0.97))

  save_pub_plot(fig7_full, file.path(fig_dir, "Figure7_EC_KLF2_KLF4_Mechanism"), w_mm = 180, h_mm = 220, make_tiff = TRUE)
}

if (only_panel == "" || only_panel == "7A") save_pub_plot(p7A, file.path(panels_dir, "Fig7A"), w_mm = 95,  h_mm = 70, make_tiff = FALSE)
if (only_panel == "" || only_panel == "7B") save_pub_plot(p7B, file.path(panels_dir, "Fig7B"), w_mm = 95,  h_mm = 70, make_tiff = FALSE)
if (only_panel == "" || only_panel == "7C") save_pub_plot(p7C, file.path(panels_dir, "Fig7C"), w_mm = 84,  h_mm = 76, make_tiff = FALSE)
if (only_panel == "" || only_panel == "7D") save_pub_plot(p7D, file.path(panels_dir, "Fig7D"), w_mm = 105, h_mm = 76, make_tiff = FALSE)
if (only_panel == "" || only_panel == "7E") save_pub_plot(p7E, file.path(panels_dir, "Fig7E"), w_mm = 62,  h_mm = 68, make_tiff = FALSE)
if (only_panel == "" || only_panel == "7F") save_pub_plot(p7F, file.path(panels_dir, "Fig7F"), w_mm = 124, h_mm = 68, make_tiff = FALSE)

cat("\n=== Step 05 (Figure 7) generated successfully! ===\n")
