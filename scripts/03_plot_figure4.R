#!/usr/bin/env Rscript
# Step 3: Generate Publication-Grade Figure 4 (Panels A-F)
# Based on Candidate B (consistent RLE on 21,925 annotated genes), blocked limma-trend (FDR < 0.05),
# correlation-aware whitened CAMERA (inter.gene.cor = NA) + directional fry (M3-B1 & 4D-Opt2),
# parallel rat hindlimb ischemia analysis (GSE324978), and dual-cohort co-expression (GSE289574 + GSE287118).

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(stringr)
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

base_dir   <- "."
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

theme_sci <- function(base_size = 7.4) {
  theme_classic(base_size = base_size, base_family = "TNR") +
    theme(
      text = element_text(family = "TNR", color = "#1A1A1A"),
      plot.title = element_text(size = base_size + 0.5, face = "bold", hjust = 0.5, margin = margin(b = 2.5)),
      plot.subtitle = element_text(size = base_size - 0.8, hjust = 0.5, color = "#4A4A4A", margin = margin(b = 2)),
      axis.title = element_text(size = base_size + 0.1, face = "bold", color = "#1A1A1A"),
      axis.text = element_text(size = base_size - 0.6, color = "#222222"),
      axis.line = element_line(linewidth = 0.48, color = "#1A1A1A"),
      axis.ticks = element_line(linewidth = 0.42, color = "#1A1A1A"),
      axis.ticks.length = unit(1.1, "mm"),
      legend.text = element_text(size = base_size - 0.9),
      legend.title = element_text(size = base_size - 0.5, face = "bold"),
      legend.background = element_blank(),
      legend.key = element_blank(),
      strip.background = element_rect(fill = "#F4F2EE", color = "#CFCAC2", linewidth = 0.4),
      strip.text = element_text(size = base_size - 0.4, face = "bold", color = "#1A1A1A", margin = margin(t = 2, b = 2)),
      plot.margin = margin(2.5, 3.5, 2.5, 3.5, unit = "mm")
    )
}

pal_4grp <- c(
  "Control" = "#8C857B",
  "IC"      = "#7CB5EC",
  "IC-post" = "#3B7DD8",
  "CLI"     = "#E68A2E"
)
fill_4grp <- c(
  "Control" = "#D9D5CF",
  "IC"      = "#D8E9FA",
  "IC-post" = "#BCD6F5",
  "CLI"     = "#FCE0C1"
)

res_tissue <- readRDS(file.path(proc_dir, "stage3_tissue_results.rds"))

# ==============================================================================
# Panel 4A: GSE289574 RLE CLI vs Control Volcano Plot (Genome-wide BH-FDR < 0.05)
# ==============================================================================
tt <- res_tissue$tt_cli
tt$neglog10FDR <- -log10(pmax(tt$adj.P.Val, 1e-300))
tt$Status <- "NS"
tt$Status[tt$adj.P.Val < 0.05 & tt$logFC > 0] <- "Up"
tt$Status[tt$adj.P.Val < 0.05 & tt$logFC < 0] <- "Down"
tt$Status <- factor(tt$Status, levels = c("Up", "Down", "NS"))

n_up   <- sum(tt$Status == "Up")
n_down <- sum(tt$Status == "Down")

hl_up   <- c("ANGPT2", "FOS")
hl_down <- c("VEGFA", "EPAS1", "PPARGC1A", "FLT1", "NRP1")

hl_df <- tt %>%
  filter((symbol %in% hl_up & Status == "Up") | (symbol %in% hl_down & Status == "Down")) %>%
  mutate(Highlight = ifelse(Status == "Up", "Sig_Up", "Sig_Down"))

stopifnot(nrow(hl_df) == (length(hl_up) + length(hl_down)), all(hl_df$Status != "NS"))

p4A <- ggplot(tt, aes(x = logFC, y = neglog10FDR)) +
  geom_point(data = subset(tt, Status == "NS"), color = "#CCC7BF", size = 0.65, alpha = 0.55) +
  geom_point(data = subset(tt, Status == "Down"), color = "#7CB5EC", size = 0.85, alpha = 0.68) +
  geom_point(data = subset(tt, Status == "Up"), color = "#F0AD6B", size = 0.85, alpha = 0.68) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "#555555", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dotted", color = "#777777", linewidth = 0.35) +
  geom_point(
    data = hl_df,
    aes(fill = Highlight),
    shape = 21, size = 2.15, stroke = 0.6, color = "#1A1A1A"
  ) +
  scale_fill_manual(values = c("Sig_Up" = "#C85A32", "Sig_Down" = "#235789"), guide = "none") +
  ggrepel::geom_label_repel(
    data = hl_df,
    aes(label = symbol, color = Highlight),
    family = "TNR", fontface = "bold.italic", size = 2.15,
    fill = alpha("white", 0.90), label.size = 0.2, label.padding = unit(0.09, "lines"),
    box.padding = 0.36, point.padding = 0.22, min.segment.length = 0,
    segment.size = 0.35, segment.color = "#444444", max.overlaps = Inf, force = 2.5, seed = 42
  ) +
  scale_color_manual(values = c("Sig_Up" = "#C85A32", "Sig_Down" = "#235789"), guide = "none") +
  annotate("text", x = -Inf, y = Inf, label = sprintf("Down: %d (FDR < 0.05)", n_down),
           hjust = -0.06, vjust = 1.4, family = "TNR", fontface = "bold", size = 2.15, color = "#235789") +
  annotate("text", x = Inf, y = Inf, label = sprintf("Up: %d (FDR < 0.05)", n_up),
           hjust = 1.06, vjust = 1.4, family = "TNR", fontface = "bold", size = 2.15, color = "#C85A32") +
  coord_cartesian(xlim = c(-4.0, 4.0), ylim = c(0, max(tt$neglog10FDR, na.rm = TRUE) * 1.12)) +
  labs(
    title = NULL,
    x = expression(bold(log[2]*"FC (CLI / Control)")),
    y = expression(bold(-log[10]*"(BH-adjusted "*bolditalic(p)*")"))
  ) +
  theme_sci()

# ==============================================================================
# Panel 4B: GSE289574 4-Group Core Gene Boxplot (limma-trend RLE FDR brackets)
# ==============================================================================
genes_4b <- c("KLF2", "KLF4", "VEGFA", "NOS3", "CD34", "PECAM1")
expr_4b <- res_tissue$sample_expr_289 %>%
  pivot_longer(cols = all_of(genes_4b), names_to = "gene", values_to = "norm_count") %>%
  mutate(
    gene = factor(gene, levels = genes_4b),
    group = factor(group, levels = c("Control", "IC", "IC-post", "CLI")),
    log_expr = log2(norm_count + 1)
  )

p_to_star <- function(p) {
  ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "ns")))
}
st_4b <- res_tissue$stats_4grp %>%
  filter(gene %in% genes_4b) %>%
  mutate(gene = factor(gene, levels = genes_4b))

yranges <- expr_4b %>%
  group_by(gene) %>%
  summarise(ymin = min(log_expr), ymax = max(log_expr), .groups = "drop") %>%
  mutate(span = pmax(ymax - ymin, 0.8))

brk_list <- list()
for (i in seq_len(nrow(st_4b))) {
  g <- st_4b$gene[i]
  yr <- yranges[yranges$gene == g, ]
  q_cc <- st_4b$RLE_FDR_CLI_vs_Ctrl[i]
  q_ci <- st_4b$RLE_FDR_CLI_vs_IC[i]
  if (q_cc < 0.05) {
    brk_list[[length(brk_list) + 1]] <- data.frame(
      gene = g, x1 = 1, x2 = 4,
      y = yr$ymax + 0.14 * yr$span,
      y_drop = yr$ymax + 0.14 * yr$span - 0.045 * yr$span,
      y_txt  = yr$ymax + 0.14 * yr$span + 0.015 * yr$span,
      label = p_to_star(q_cc),
      ltype = "solid", col = "#222222", fface = "bold", tsize = 2.4,
      stringsAsFactors = FALSE
    )
  }
  if (q_ci < 0.05) {
    y_off <- ifelse(q_cc < 0.05, 0.34 * yr$span, 0.14 * yr$span)
    brk_list[[length(brk_list) + 1]] <- data.frame(
      gene = g, x1 = 2, x2 = 4,
      y = yr$ymax + y_off,
      y_drop = yr$ymax + y_off - 0.045 * yr$span,
      y_txt  = yr$ymax + y_off + 0.015 * yr$span,
      label = p_to_star(q_ci),
      ltype = "solid", col = "#222222", fface = "bold", tsize = 2.4,
      stringsAsFactors = FALSE
    )
  } else if (as.character(g) == "KLF2") {
    # Explicitly show borderline KLF2 CLI-vs-IC q = 0.054 without significance star
    brk_list[[length(brk_list) + 1]] <- data.frame(
      gene = g, x1 = 2, x2 = 4,
      y = yr$ymax + 0.14 * yr$span,
      y_drop = yr$ymax + 0.14 * yr$span - 0.045 * yr$span,
      y_txt  = yr$ymax + 0.14 * yr$span + 0.020 * yr$span,
      label = sprintf("q = %.3f (NS)", q_ci),
      ltype = "dashed", col = "#666666", fface = "plain", tsize = 1.75,
      stringsAsFactors = FALSE
    )
  }
}
brk_df <- bind_rows(brk_list)
brk_df$gene <- factor(brk_df$gene, levels = genes_4b)

pad_df <- yranges %>%
  mutate(group = factor("Control", levels = c("Control", "IC", "IC-post", "CLI")),
         log_expr = ymax + 0.56 * span)

p4B <- ggplot(expr_4b, aes(x = group, y = log_expr, color = group, fill = group)) +
  geom_blank(data = pad_df) +
  geom_boxplot(width = 0.58, outlier.shape = NA, linewidth = 0.42, alpha = 0.85) +
  geom_point(position = position_jitter(width = 0.14, height = 0, seed = 42), size = 0.90, alpha = 0.85, show.legend = FALSE) +
  geom_segment(data = subset(brk_df, ltype == "solid"), aes(x = x1, xend = x2, y = y, yend = y),
               inherit.aes = FALSE, linewidth = 0.38, color = "#222222") +
  geom_segment(data = subset(brk_df, ltype == "solid"), aes(x = x1, xend = x1, y = y, yend = y_drop),
               inherit.aes = FALSE, linewidth = 0.38, color = "#222222") +
  geom_segment(data = subset(brk_df, ltype == "solid"), aes(x = x2, xend = x2, y = y, yend = y_drop),
               inherit.aes = FALSE, linewidth = 0.38, color = "#222222") +
  geom_segment(data = subset(brk_df, ltype == "dashed"), aes(x = x1, xend = x2, y = y, yend = y),
               inherit.aes = FALSE, linewidth = 0.35, linetype = "dashed", color = "#666666") +
  geom_segment(data = subset(brk_df, ltype == "dashed"), aes(x = x1, xend = x1, y = y, yend = y_drop),
               inherit.aes = FALSE, linewidth = 0.35, color = "#666666") +
  geom_segment(data = subset(brk_df, ltype == "dashed"), aes(x = x2, xend = x2, y = y, yend = y_drop),
               inherit.aes = FALSE, linewidth = 0.35, color = "#666666") +
  geom_text(data = subset(brk_df, fface == "bold"), aes(x = (x1 + x2) / 2, y = y_txt, label = label),
            inherit.aes = FALSE, family = "TNR", fontface = "bold", size = 2.4, vjust = 0, color = "#1A1A1A") +
  geom_text(data = subset(brk_df, fface == "plain"), aes(x = (x1 + x2) / 2, y = y_txt, label = label),
            inherit.aes = FALSE, family = "TNR", size = 1.75, vjust = 0, color = "#555555") +
  facet_wrap(~gene, scales = "free_y", ncol = 3) +
  scale_x_discrete(labels = c("Control" = "Control", "IC" = "IC", "IC-post" = "IC-post\u2020", "CLI" = "CLI")) +
  scale_color_manual(values = pal_4grp) +
  scale_fill_manual(values = fill_4grp) +
  labs(
    title = NULL,
    x = NULL,
    y = expression(bold(log[2]*"(RLE-Norm. Expr. + 1)")),
    caption = "n = 40 (30 subjects; 10 paired \u2020IC-post); blocked limma-trend FDR: * < 0.05, ** < 0.01, *** < 0.001."
  ) +
  theme_sci() +
  theme(
    legend.position = "none",
    strip.text = element_text(face = "bold.italic"),
    axis.text.x = element_text(angle = 32, hjust = 1, size = 6.2),
    plot.caption = element_text(family = "TNR", size = 5.2, hjust = 0.5, color = "#555555", margin = margin(t = 2))
  )

# ==============================================================================
# Panel 4C (M3-B1): Gene-Level Moderated-t Statistics in 4 Post Hoc Selected Sets
# ==============================================================================
targ_ids_4c <- c("GO:0060055", "GO:0038084", "GO:0097699", "GO:0002040")
short_lbls_4c <- c(
  "GO:0060055" = "Angiogenesis in wound healing\n(GO:0060055)",
  "GO:0038084" = "VEGF signaling pathway\n(GO:0038084)",
  "GO:0097699" = "EC response to fluid shear stress\n(GO:0097699)",
  "GO:0002040" = "Sprouting angiogenesis\n(GO:0002040)"
)

cf_sub <- res_tissue$cam_fry %>%
  filter(GO_ID %in% targ_ids_4c) %>%
  mutate(GO_ID = factor(GO_ID, levels = rev(targ_ids_4c))) %>%
  arrange(GO_ID)

tg_df <- res_tissue$targeted_gene_tstats %>%
  mutate(
    GO_ID = factor(GO_ID, levels = rev(targ_ids_4c)),
    y_num = as.numeric(GO_ID),
    pt_dir = ifelse(moderated_t < 0, "Negative", "Positive")
  )

cf_sum <- cf_sub %>%
  mutate(
    y_num = as.numeric(GO_ID),
    cam_sig = CAMERA_FDR_4374 < 0.05,
    stat_lbl = sprintf(
      "n=%d | cor=%.3f\nCAMERA q=%.3f%s\nfry q=%.4f",
      NGenes, CAMERA_Correlation, CAMERA_FDR_4374,
      ifelse(cam_sig, " *", " (NS)"),
      fry_FDR_4374
    )
  )

gw_mean_t <- res_tissue$genome_mean_t

p4C <- ggplot() +
  geom_vline(xintercept = 0, color = "#444444", linewidth = 0.45) +
  geom_vline(xintercept = gw_mean_t, color = "#235789", linetype = "dashed", linewidth = 0.48) +
  geom_hline(yintercept = 1:4, color = "#EAE7E0", linewidth = 0.35) +
  geom_point(
    data = tg_df,
    aes(x = moderated_t, y = y_num - 0.14, color = pt_dir),
    position = position_jitter(width = 0, height = 0.08, seed = 42),
    size = 1.05, alpha = 0.72, show.legend = FALSE
  ) +
  scale_color_manual(values = c("Negative" = "#3B7DD8", "Positive" = "#E68A2E")) +
  geom_segment(
    data = cf_sum,
    aes(x = mean_moderated_t, xend = mean_moderated_t, y = y_num - 0.30, yend = y_num + 0.04),
    color = "#C85A32", linewidth = 0.7
  ) +
  geom_point(
    data = cf_sum,
    aes(x = mean_moderated_t, y = y_num - 0.14),
    shape = 23, size = 2.7, fill = "#C85A32", color = "#1A1A1A", stroke = 0.55
  ) +
  geom_label(
    data = subset(cf_sum, cam_sig),
    aes(x = 3.8, y = y_num, label = stat_lbl),
    hjust = 0, vjust = 0.5, family = "TNR", fontface = "bold", size = 1.68,
    lineheight = 0.92, fill = "#EEF4FB", color = "#235789", linewidth = 0.25,
    label.padding = unit(0.13, "lines")
  ) +
  geom_label(
    data = subset(cf_sum, !cam_sig),
    aes(x = 3.8, y = y_num, label = stat_lbl),
    hjust = 0, vjust = 0.5, family = "TNR", size = 1.68,
    lineheight = 0.92, fill = "#F8F7F4", color = "#555555", linewidth = 0.20,
    label.padding = unit(0.13, "lines")
  ) +
  scale_x_continuous(limits = c(-6.0, 9.8), breaks = c(-6, -4, -2, 0, 2)) +
  scale_y_continuous(limits = c(0.45, 4.48), breaks = 1:4, labels = short_lbls_4c[levels(cf_sub$GO_ID)]) +
  labs(
    title = NULL,
    x = expression(bold("Moderated "*bolditalic(t)*" (CLI \u2212 Control; < 0 = lower in CLI)")),
    y = NULL,
    caption = sprintf("Solid: 0 | Dashed: genome mean t = +%.3f | Diamond: set mean t", gw_mean_t)
  ) +
  theme_sci() +
  theme(
    axis.text.y = element_text(size = 5.9, lineheight = 0.9),
    plot.caption = element_text(size = 5.6, hjust = 0, color = "#555555"),
    plot.margin = margin(2.5, 2.5, 2.5, 2.5, unit = "mm")
  )

# ==============================================================================
# Panel 4D (4D-Opt2): Genome-Wide Competitive CAMERA (4,374 GO:BP Sets)
# ==============================================================================
cf_all <- res_tissue$cam_fry
top10_down <- cf_all %>%
  filter(CAMERA_Direction == "Down") %>%
  arrange(CAMERA_FDR_4374, CAMERA_PValue) %>%
  slice_head(n = 10) %>%
  mutate(section = "Top 10 CAMERA Down sets (4,374 GO:BP)")

targ4_rows <- cf_all %>%
  filter(GO_ID %in% targ_ids_4c) %>%
  mutate(section = "Post hoc selected vascular/shear sets")

cam_plot_df <- bind_rows(top10_down, targ4_rows) %>%
  mutate(
    neglog10FDR = -log10(pmax(CAMERA_FDR_4374, 1e-12)),
    sig_status  = ifelse(CAMERA_FDR_4374 < 0.05, "FDR < 0.05", "FDR >= 0.05"),
    clean_term = case_when(
      GO_ID == "GO:0098704" ~ "Carbohydrate import across PM",
      GO_ID == "GO:0098708" ~ "D-glucose import across PM",
      GO_ID == "GO:0140271" ~ "Hexose import across PM",
      GO_ID == "GO:1901568" ~ "Fatty acid derivative metab.",
      GO_ID == "GO:1904659" ~ "D-glucose transmem. transport",
      GO_ID == "GO:0090092" ~ "Reg. Ser/Thr kinase signaling",
      GO_ID == "GO:0090287" ~ "Reg. cellular resp. to GF",
      GO_ID == "GO:0030003" ~ "Intracell. cation homeostasis",
      GO_ID == "GO:0097699" ~ "EC resp. to fluid shear stress",
      GO_ID == "GO:0038084" ~ "VEGF signaling pathway",
      GO_ID == "GO:0060055" ~ "Angiogenesis in wound healing",
      GO_ID == "GO:0002040" ~ "Sprouting angiogenesis",
      TRUE ~ str_trunc(str_to_sentence(Description), 34)
    ),
    row_key = paste(section, GO_ID, sep = "|")
  ) %>%
  arrange(section, neglog10FDR)

cam_plot_df$row_key <- factor(cam_plot_df$row_key, levels = cam_plot_df$row_key)
cam_plot_df$section <- factor(cam_plot_df$section,
                              levels = c("Top 10 CAMERA Down sets (4,374 GO:BP)", "Post hoc selected vascular/shear sets"))

p4D_top <- ggplot(subset(cam_plot_df, section == "Top 10 CAMERA Down sets (4,374 GO:BP)"),
                  aes(x = neglog10FDR, y = row_key)) +
  geom_segment(aes(x = 0, xend = neglog10FDR, y = row_key, yend = row_key, color = sig_status), linewidth = 0.65) +
  geom_vline(xintercept = -log10(0.05), linetype = "dashed", color = "#C85A32", linewidth = 0.42) +
  geom_point(aes(size = NGenes, fill = sig_status, color = sig_status), shape = 21, stroke = 0.45) +
  facet_wrap(~section, ncol = 1) +
  scale_fill_manual(values = c("FDR < 0.05" = "#235789", "FDR >= 0.05" = "#FFFFFF"), guide = "none") +
  scale_color_manual(values = c("FDR < 0.05" = "#235789", "FDR >= 0.05" = "#7A756E"), guide = "none") +
  scale_size_continuous(range = c(1.25, 2.55), limits = c(20, 410), breaks = c(25, 100, 300), guide = "none") +
  scale_y_discrete(labels = setNames(cam_plot_df$clean_term, cam_plot_df$row_key), expand = expansion(add = 0.65)) +
  scale_x_continuous(limits = c(0, 2.55), expand = expansion(mult = c(0.02, 0.06))) +
  labs(title = NULL, x = NULL, y = NULL) +
  theme_sci() +
  theme(
    axis.text.y = element_text(size = 5.6),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    plot.margin = margin(1, 2, 1, 2, unit = "mm")
  )

p4D_bot <- ggplot(subset(cam_plot_df, section == "Post hoc selected vascular/shear sets"),
                  aes(x = neglog10FDR, y = row_key)) +
  geom_segment(aes(x = 0, xend = neglog10FDR, y = row_key, yend = row_key, color = sig_status), linewidth = 0.65) +
  geom_vline(xintercept = -log10(0.05), linetype = "dashed", color = "#C85A32", linewidth = 0.42) +
  geom_point(aes(size = NGenes, fill = sig_status, color = sig_status), shape = 21, stroke = 0.45) +
  facet_wrap(~section, ncol = 1) +
  scale_fill_manual(values = c("FDR < 0.05" = "#235789", "FDR >= 0.05" = "#FFFFFF"), name = "CAMERA 4,374") +
  scale_color_manual(values = c("FDR < 0.05" = "#235789", "FDR >= 0.05" = "#7A756E"), name = "CAMERA 4,374") +
  scale_size_continuous(range = c(1.25, 2.55), limits = c(20, 410), breaks = c(25, 100, 300), name = "Expressed genes") +
  scale_y_discrete(labels = setNames(cam_plot_df$clean_term, cam_plot_df$row_key), expand = expansion(add = 0.65)) +
  scale_x_continuous(limits = c(0, 2.55), expand = expansion(mult = c(0.02, 0.06))) +
  labs(
    title = NULL,
    x = expression(bold(-log[10]*"(BH-adjusted "*bolditalic(p)*" across 4,374 sets)")),
    y = NULL
  ) +
  theme_sci() +
  theme(
    axis.text.y = element_text(size = 5.6),
    legend.position = "bottom",
    legend.box = "vertical",
    legend.box.margin = margin(t = 0, b = 0),
    legend.text = element_text(size = 5.2),
    legend.title = element_text(size = 5.4, face = "bold"),
    legend.key.height = unit(2.0, "mm"),
    legend.key.width = unit(2.2, "mm"),
    legend.spacing.y = unit(0.5, "mm"),
    legend.margin = margin(t = 0, b = 0),
    plot.margin = margin(1, 4, 1.5, 1.5, unit = "mm")
  ) +
  guides(
    fill  = guide_legend(order = 1, nrow = 1, override.aes = list(size = 2.2)),
    color = guide_legend(order = 1, nrow = 1),
    size  = guide_legend(order = 2, nrow = 1)
  )

p4D <- (p4D_top / p4D_bot) + plot_layout(heights = c(1.65, 0.95))

# ==============================================================================
# Panel 4E: GSE324978 Parallel Rat Hindlimb Ischemia Analysis
# ==============================================================================
rat_df <- res_tissue$rat_samples %>%
  filter(gene %in% c("Klf2", "Klf4")) %>%
  mutate(
    gene = factor(gene, levels = c("Klf2", "Klf4")),
    tissue_lbl = factor(ifelse(tissue == "Gastro", "Gastrocnemius", "Soleus"),
                        levels = c("Gastrocnemius", "Soleus")),
    group = factor(group, levels = c("Sham", "PAD"))
  )

rat_st <- res_tissue$rat_stats %>%
  filter(gene_symbol %in% c("Klf2", "Klf4")) %>%
  mutate(
    gene = factor(gene_symbol, levels = c("Klf2", "Klf4")),
    tissue_lbl = factor(ifelse(tissue == "Gastro", "Gastrocnemius", "Soleus"),
                        levels = c("Gastrocnemius", "Soleus")),
    p_lbl = ifelse(DESeq2_padj < 0.01, sprintf("FDR = %.4f\n**", DESeq2_padj),
                   sprintf("FDR = %.2f", DESeq2_padj))
  )

rat_yr <- rat_df %>%
  group_by(gene) %>%
  summarise(ymax = max(fpkm), ymin = min(fpkm), .groups = "drop") %>%
  mutate(span = pmax(ymax - ymin, 2))
rat_st <- rat_st %>%
  left_join(rat_yr, by = "gene") %>%
  mutate(x_pos = ifelse(tissue_lbl == "Gastrocnemius", 1, 2),
         y_brk = ymax + 0.12 * span)
rat_pad <- rat_yr %>% mutate(tissue_lbl = "Gastrocnemius", group = "Sham", fpkm = ymax + 0.40 * span)

p4E <- ggplot(rat_df, aes(x = tissue_lbl, y = fpkm, fill = group, color = group)) +
  geom_blank(data = rat_pad) +
  geom_boxplot(position = position_dodge(width = 0.68), width = 0.54, outlier.shape = NA, linewidth = 0.42, alpha = 0.85) +
  geom_point(position = position_jitterdodge(jitter.width = 0.12, dodge.width = 0.68, seed = 42),
             size = 1.10, alpha = 0.9, show.legend = FALSE) +
  geom_segment(data = rat_st, aes(x = x_pos - 0.16, xend = x_pos + 0.16, y = y_brk, yend = y_brk),
               inherit.aes = FALSE, linewidth = 0.38, color = "#222222") +
  geom_text(data = subset(rat_st, DESeq2_padj >= 0.01), aes(x = x_pos, y = y_brk + 0.04 * span, label = p_lbl),
            inherit.aes = FALSE, family = "TNR", size = 1.72, vjust = 0) +
  geom_text(data = subset(rat_st, DESeq2_padj < 0.01), aes(x = x_pos, y = y_brk + 0.03 * span, label = p_lbl),
            inherit.aes = FALSE, family = "TNR", fontface = "bold", lineheight = 0.85, size = 1.70, vjust = 0) +
  facet_wrap(~gene, scales = "free_y", ncol = 2) +
  scale_color_manual(values = c("Sham" = "#8C857B", "PAD" = "#E68A2E"), name = NULL) +
  scale_fill_manual(values = c("Sham" = "#D9D5CF", "PAD" = "#FCE0C1"), name = NULL) +
  labs(
    title = NULL,
    x = NULL,
    y = "Expression (FPKM)"
  ) +
  theme_sci() +
  theme(
    legend.position = "top",
    legend.key.size = unit(2.8, "mm"),
    legend.margin = margin(t = 0, b = 0),
    legend.box.margin = margin(b = -2),
    strip.text = element_text(face = "bold.italic"),
    plot.margin = margin(2.5, 3, 2.5, 3.5, unit = "mm")
  )

# ==============================================================================
# Panel 4F: Spearman Correlation Heatmap (RLE indep n=30) + Co-expression
# ==============================================================================
genes_cor <- c("KLF2", "KLF4", "VEGFA", "NOS3", "CD34", "PECAM1", "DLL4")
cm <- res_tissue$cor_mat_289[genes_cor, genes_cor]
pm <- res_tissue$padj_mat_289[genes_cor, genes_cor]

tri_rows <- list()
for (r_idx in 2:length(genes_cor)) {
  for (c_idx in 1:(r_idx - 1)) {
    g_row <- genes_cor[r_idx]
    g_col <- genes_cor[c_idx]
    rho_v <- cm[g_row, g_col]
    p_v   <- pm[g_row, g_col]
    star  <- ifelse(p_v < 0.001, "***", ifelse(p_v < 0.01, "**", ifelse(p_v < 0.05, "*", "")))
    lbl_txt <- ifelse(star == "", sprintf("%.2f", rho_v), sprintf("%.2f\n%s", rho_v, star))
    tri_rows[[length(tri_rows) + 1]] <- data.frame(
      col_gene = g_col, row_gene = g_row, rho = rho_v, pval = p_v, txt = lbl_txt,
      txt_col = ifelse(abs(rho_v) > 0.55, "white", "#1A1A1A"),
      stringsAsFactors = FALSE
    )
  }
}
tri_df <- bind_rows(tri_rows) %>%
  mutate(
    col_gene = factor(col_gene, levels = genes_cor[1:(length(genes_cor) - 1)]),
    row_gene = factor(row_gene, levels = rev(genes_cor[2:length(genes_cor)]))
  )

p4F_heat <- ggplot(tri_df, aes(x = col_gene, y = row_gene, fill = rho)) +
  geom_tile(color = "white", linewidth = 0.55) +
  geom_text(aes(label = txt, color = txt_col), family = "TNR", size = 1.75,
            lineheight = 0.78, fontface = "bold", show.legend = FALSE) +
  scale_color_identity() +
  scale_fill_gradient2(low = "#235789", mid = "#FFFFFF", high = "#C85A32", midpoint = 0, limits = c(-1, 1),
                       name = expression(bolditalic("\u03c1")),
                       guide = guide_colorbar(title.vjust = 0.80)) +
  coord_fixed() +
  labs(title = NULL, x = NULL, y = NULL) +
  theme_sci() +
  theme(
    axis.text.x = element_text(angle = 40, hjust = 1, size = 6.1, face = "bold.italic"),
    axis.text.y = element_text(size = 6.1, face = "bold.italic"),
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    legend.position = "bottom",
    legend.title = element_text(margin = margin(r = 5)),
    legend.key.height = unit(2.1, "mm"),
    legend.key.width = unit(6.2, "mm"),
    legend.margin = margin(t = 0),
    plot.margin = margin(2.5, 1.5, 2, 2, unit = "mm")
  )

cohort_lvls <- c(
  "bold('GSE289574 RLE (')*bolditalic(n)*bold(' = 30)')",
  "bold('GSE287118 TPM (')*bolditalic(n)*bold(' = 86)')"
)
sc_289 <- res_tissue$sample_expr_289 %>%
  filter(group %in% c("Control", "IC", "CLI")) %>%
  transmute(Cohort = cohort_lvls[1], x = log2(KLF2 + 1), y = log2(KLF4 + 1))
sc_287 <- res_tissue$sample_expr_287 %>%
  transmute(Cohort = cohort_lvls[2], x = log2(KLF2 + 1), y = log2(KLF4 + 1))
sc_both <- bind_rows(sc_289, sc_287) %>%
  mutate(Cohort = factor(Cohort, levels = cohort_lvls))

fmt_cor_line1 <- function(rho_v, p_v) {
  sc <- strsplit(formatC(p_v, format = "e", digits = 2), "e")[[1]]
  sprintf("bolditalic('\u03c1')==bold('%.3f,')~~bolditalic(p)==bold('%s')%%*%%bold('10')^bold(%d)",
          rho_v, sc[1], as.integer(sc[2]))
}
fmt_cor_line2 <- function(r_part, q_part) {
  if (q_part < 0.001) {
    sc <- strsplit(formatC(q_part, format = "e", digits = 2), "e")[[1]]
    sprintf("paste(bold('part. '), bolditalic(r)==bold('%.2f, '), bolditalic(q)==bold('%s')%%*%%bold('10')^bold(%d))",
            r_part, sc[1], as.integer(sc[2]))
  } else {
    sprintf("paste(bold('part. '), bolditalic(r)==bold('%.2f, '), bolditalic(q)==bold('%.3f'))",
            r_part, q_part)
  }
}
row_289 <- res_tissue$cor_partial %>% filter(dataset == "GSE289574_RLE_indep30", gene1 == "KLF2", gene2 == "KLF4")
row_287 <- res_tissue$cor_partial %>% filter(dataset == "GSE287118_all86",       gene1 == "KLF2", gene2 == "KLF4")
stopifnot(nrow(row_289) == 1L, nrow(row_287) == 1L)

cor_lbls1 <- data.frame(
  Cohort = factor(cohort_lvls, levels = cohort_lvls),
  lbl = c(fmt_cor_line1(row_289$spearman_rho[1], row_289$spearman_p[1]),
          fmt_cor_line1(row_287$spearman_rho[1], row_287$spearman_p[1]))
)
cor_lbls2 <- data.frame(
  Cohort = factor(cohort_lvls, levels = cohort_lvls),
  lbl = c(fmt_cor_line2(row_289$rank_partial_r[1], row_289$rank_partial_padj_BH21[1]),
          fmt_cor_line2(row_287$rank_partial_r[1], row_287$rank_partial_padj_BH21[1]))
)

p4F_sc <- ggplot(sc_both, aes(x = x, y = y)) +
  geom_point(size = 0.85, color = "#3B7DD8", alpha = 0.75) +
  geom_smooth(method = "lm", formula = y ~ x, color = "#C85A32", fill = "#FCE0C1", linewidth = 0.6, alpha = 0.55) +
  geom_text(data = cor_lbls1, aes(x = -Inf, y = Inf, label = lbl), parse = TRUE,
            hjust = -0.05, vjust = 1.25, family = "TNR", size = 1.65, color = "#1A1A1A") +
  geom_text(data = cor_lbls2, aes(x = -Inf, y = Inf, label = lbl), parse = TRUE,
            hjust = -0.05, vjust = 2.55, family = "TNR", size = 1.60, color = "#4A4A4A") +
  facet_wrap(~Cohort, scales = "free", ncol = 1, labeller = label_parsed) +
  scale_y_continuous(expand = expansion(mult = c(0.06, 0.34))) +
  labs(
    title = NULL,
    x = expression(bold(log[2]*"("*bolditalic("KLF2")*" + 1)")),
    y = expression(bold(log[2]*"("*bolditalic("KLF4")*" + 1)"))
  ) +
  theme_sci() +
  theme(
    strip.text = element_text(size = 6.0, face = "bold"),
    plot.margin = margin(2.5, 3, 2.5, 1.5, unit = "mm")
  )

p4F <- p4F_heat + p4F_sc + plot_layout(widths = c(1.52, 1.13))

# ==============================================================================
# Assemble Full Figure 4 (180 mm x 222 mm) with Clean Panel Labels A-F
# ==============================================================================
if (!panels_only) {
  tag_panel <- function(p, tag_chr) {
    cowplot::ggdraw() +
      cowplot::draw_plot(p, x = 0.024, y = 0, width = 0.976, height = 0.97) +
      cowplot::draw_label(tag_chr, x = 0.006, y = 0.992, hjust = 0, vjust = 1,
                          fontfamily = "TNR", fontface = "bold", size = 13, color = "#1A1A1A")
  }

  row1 <- cowplot::plot_grid(tag_panel(p4A, "A"), tag_panel(p4B, "B"), ncol = 2, rel_widths = c(0.43, 0.57))
  row2 <- cowplot::plot_grid(tag_panel(p4C, "C"), tag_panel(p4D, "D"), ncol = 2, rel_widths = c(0.50, 0.50))
  row3 <- cowplot::plot_grid(tag_panel(p4E, "E"), tag_panel(p4F, "F"), ncol = 2, rel_widths = c(0.43, 0.57))

  fig4_full <- cowplot::plot_grid(row1, row2, row3, ncol = 1, rel_heights = c(1.02, 1.05, 0.95))

  save_pub_plot(fig4_full, file.path(fig_dir, "Figure4_Transcriptome_Ischemia"), w_mm = 180, h_mm = 222, make_tiff = TRUE)
}

if (only_panel == "" || only_panel == "4A") save_pub_plot(p4A, file.path(panels_dir, "Fig4A"), w_mm = 88,  h_mm = 74, make_tiff = FALSE)
if (only_panel == "" || only_panel == "4B") save_pub_plot(p4B, file.path(panels_dir, "Fig4B"), w_mm = 108, h_mm = 74, make_tiff = FALSE)
if (only_panel == "" || only_panel == "4C") save_pub_plot(p4C, file.path(panels_dir, "Fig4C"), w_mm = 102, h_mm = 76, make_tiff = FALSE)
if (only_panel == "" || only_panel == "4D") save_pub_plot(p4D, file.path(panels_dir, "Fig4D"), w_mm = 102, h_mm = 76, make_tiff = FALSE)
if (only_panel == "" || only_panel == "4E") save_pub_plot(p4E, file.path(panels_dir, "Fig4E"), w_mm = 80,  h_mm = 68, make_tiff = FALSE)
if (only_panel == "" || only_panel == "4F") save_pub_plot(p4F, file.path(panels_dir, "Fig4F"), w_mm = 114, h_mm = 68, make_tiff = FALSE)

cat("\n=== Step 03 (Figure 4) generated successfully! ===\n")
