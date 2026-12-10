#!/usr/bin/env Rscript
# Stage 3 Step 4: Generate Publication-Grade Figure 4 (Panels A-F)
# Typography: Times New Roman | Palette: Cohesive Warm Gray / Amber / Steel Blue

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

base_dir   <- normalizePath(".", mustWork = TRUE)
proc_dir   <- file.path(base_dir, "data", "processed")
fig_dir    <- file.path(base_dir, "figures")
panels_dir <- if (length(pdir_arg) > 0) pdir_arg[1] else file.path(fig_dir, "panels")
dir.create(panels_dir, recursive = TRUE, showWarnings = FALSE)

# Register Times New Roman cleanly for macOS quartz PDF / TIFF / PNG and fallback pdfFonts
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
    # Apply lossless LZW compression via sips while explicitly preserving 600 DPI metadata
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
      plot.title = element_text(size = base_size + 0.8, face = "bold", hjust = 0.5, margin = margin(b = 3)),
      plot.subtitle = element_text(size = base_size - 0.5, hjust = 0.5, color = "#4A4A4A", margin = margin(b = 3)),
      axis.title = element_text(size = base_size + 0.3, face = "bold", color = "#1A1A1A"),
      axis.text = element_text(size = base_size - 0.5, color = "#222222"),
      axis.line = element_line(linewidth = 0.5, color = "#1A1A1A"),
      axis.ticks = element_line(linewidth = 0.45, color = "#1A1A1A"),
      axis.ticks.length = unit(1.2, "mm"),
      legend.text = element_text(size = base_size - 0.7),
      legend.title = element_text(size = base_size - 0.3, face = "bold"),
      legend.background = element_blank(),
      legend.key = element_blank(),
      strip.background = element_rect(fill = "#F4F2EE", color = "#CFCAC2", linewidth = 0.4),
      strip.text = element_text(size = base_size - 0.2, face = "bold", color = "#1A1A1A", margin = margin(t = 2, b = 2)),
      plot.margin = margin(3, 4, 3, 4, unit = "mm")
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

# Load processed datasets
res_tissue <- readRDS(file.path(proc_dir, "stage3_tissue_results.rds"))
go_list    <- readRDS(file.path(proc_dir, "local_gobp_sets.rds"))

# ==============================================================================
# Panel 4A: GSE289574 CLI vs Control Volcano Plot
# ==============================================================================
tt <- res_tissue$tt_cli
tt$neglog10P <- -log10(pmax(tt$P.Value, 1e-300))
tt$Status <- "NS"
tt$Status[tt$logFC >  0.5 & tt$P.Value < 0.05] <- "Up"
tt$Status[tt$logFC < -0.5 & tt$P.Value < 0.05] <- "Down"
tt$Status <- factor(tt$Status, levels = c("Up", "Down", "NS"))

n_up   <- sum(tt$Status == "Up")
n_down <- sum(tt$Status == "Down")

hl_up   <- c("KLF2", "PFKFB3", "ANGPT2")
hl_down <- c("VEGFA", "FLT1", "NRP1", "CDH5", "EPAS1")

hl_df <- tt %>%
  filter((symbol %in% hl_up & Status == "Up") | (symbol %in% hl_down & Status == "Down")) %>%
  mutate(Highlight = ifelse(Status == "Up", "Sig_Up", "Sig_Down"))

stopifnot(all(hl_df$Status != "NS"))

p4A <- ggplot(tt, aes(x = logFC, y = neglog10P)) +
  geom_point(data = subset(tt, Status == "NS"), color = "#CCC7BF", size = 0.7, alpha = 0.55) +
  geom_point(data = subset(tt, Status == "Down"), color = "#7CB5EC", size = 0.85, alpha = 0.65) +
  geom_point(data = subset(tt, Status == "Up"), color = "#F0AD6B", size = 0.85, alpha = 0.65) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "#555555", linewidth = 0.4) +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", color = "#555555", linewidth = 0.4) +
  geom_point(
    data = hl_df,
    aes(fill = Highlight),
    shape = 21, size = 2.15, stroke = 0.6, color = "#1A1A1A"
  ) +
  scale_fill_manual(values = c("Sig_Up" = "#C85A32", "Sig_Down" = "#235789"), guide = "none") +
  ggrepel::geom_label_repel(
    data = hl_df,
    aes(label = symbol, color = Highlight),
    family = "TNR", fontface = "bold.italic", size = 2.25,
    fill = alpha("white", 0.90), label.size = 0.2, label.padding = unit(0.10, "lines"),
    box.padding = 0.36, point.padding = 0.22, min.segment.length = 0,
    segment.size = 0.35, segment.color = "#444444", max.overlaps = Inf, force = 2.2, seed = 42
  ) +
  scale_color_manual(values = c("Sig_Up" = "#C85A32", "Sig_Down" = "#235789"), guide = "none") +
  annotate("text", x = -Inf, y = Inf, label = sprintf("Down: %d", n_down),
           hjust = -0.12, vjust = 1.4, family = "TNR", fontface = "bold", size = 2.4, color = "#235789") +
  annotate("text", x = Inf, y = Inf, label = sprintf("Up: %d", n_up),
           hjust = 1.12, vjust = 1.4, family = "TNR", fontface = "bold", size = 2.4, color = "#C85A32") +
  coord_cartesian(xlim = c(-4.2, 4.2), ylim = c(0, max(tt$neglog10P, na.rm = TRUE) * 1.07)) +
  labs(
    title = NULL,
    x = expression(bold(log[2]*"FC (CLI / Control)")),
    y = expression(bold(-log[10]*"("*bolditalic(p)*" value)"))
  ) +
  theme_sci()

# ==============================================================================
# Panel 4B: GSE289574 4-Group Core Gene Boxplot + Jitter
# ==============================================================================
genes_4b <- c("KLF2", "KLF4", "VEGFA", "NOS3", "CD34", "PECAM1")
expr_4b <- res_tissue$sample_expr_289 %>%
  pivot_longer(cols = all_of(genes_4b),
               names_to = "gene", values_to = "norm_count") %>%
  mutate(
    gene = factor(gene, levels = genes_4b),
    group = factor(group, levels = c("Control", "IC", "IC-post", "CLI")),
    log_expr = log2(norm_count + 1)
  )

# Compute exact pairwise brackets for CLI vs Control & CLI vs IC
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
  p_cc <- if ("p_CLI_vs_Ctrl_BH7" %in% names(st_4b)) st_4b$p_CLI_vs_Ctrl_BH7[i] else st_4b$p_CLI_vs_Ctrl[i]
  p_ci <- if ("p_CLI_vs_IC_BH7"   %in% names(st_4b)) st_4b$p_CLI_vs_IC_BH7[i]   else st_4b$p_CLI_vs_IC[i]
  # CLI vs Control (x=1 to x=4) and CLI vs IC (x=2 to x=4) under BH7 multiplicity correction
  if (p_cc < 0.05) {
    brk_list[[length(brk_list) + 1]] <- data.frame(
      gene = g, x1 = 1, x2 = 4,
      y = yr$ymax + 0.14 * yr$span,
      y_drop = yr$ymax + 0.14 * yr$span - 0.045 * yr$span,
      y_txt  = yr$ymax + 0.14 * yr$span + 0.015 * yr$span,
      label = p_to_star(p_cc)
    )
  }
  if (p_ci < 0.05) {
    y_off <- ifelse(p_cc < 0.05, 0.34 * yr$span, 0.14 * yr$span)
    brk_list[[length(brk_list) + 1]] <- data.frame(
      gene = g, x1 = 2, x2 = 4,
      y = yr$ymax + y_off,
      y_drop = yr$ymax + y_off - 0.045 * yr$span,
      y_txt  = yr$ymax + y_off + 0.015 * yr$span,
      label = p_to_star(p_ci)
    )
  }
}
brk_df <- bind_rows(brk_list)
brk_df$gene <- factor(brk_df$gene, levels = genes_4b)

# Invisible y-expansion layer so brackets & KW label never collide
pad_df <- yranges %>%
  mutate(group = factor("Control", levels = c("Control", "IC", "IC-post", "CLI")),
         log_expr = ymax + 0.72 * span)

fmt_kw_expr <- function(p) {
  vapply(p, function(pv) {
    if (pv < 0.001) {
      sc <- strsplit(formatC(pv, format = "e", digits = 1), "e")[[1]]
      sprintf("\"3-grp\"~KW~italic(p)[adj]==\"%s\"%%*%%10^%d", sc[1], as.integer(sc[2]))
    } else if (pv < 0.01) {
      sprintf("\"3-grp\"~KW~italic(p)[adj]==\"%.4f\"", pv)
    } else {
      sprintf("\"3-grp\"~KW~italic(p)[adj]==\"%.3f\"", pv)
    }
  }, character(1))
}

kw_p_col <- if ("kruskal_3grp_padj_BH7" %in% names(st_4b)) st_4b$kruskal_3grp_padj_BH7 else if ("kruskal_3grp_p" %in% names(st_4b)) st_4b$kruskal_3grp_p else st_4b$kruskal_p
kw_df <- st_4b %>%
  mutate(kw_p_use = kw_p_col) %>%
  left_join(yranges, by = "gene") %>%
  mutate(label = fmt_kw_expr(kw_p_use),
         x = 0.52, y = ymax + 0.62 * span)

p4B <- ggplot(expr_4b, aes(x = group, y = log_expr, color = group, fill = group)) +
  geom_blank(data = pad_df) +
  geom_boxplot(width = 0.58, outlier.shape = NA, linewidth = 0.45, alpha = 0.85) +
  geom_jitter(width = 0.14, size = 0.95, alpha = 0.85, show.legend = FALSE) +
  geom_segment(data = brk_df, aes(x = x1, xend = x2, y = y, yend = y), inherit.aes = FALSE, linewidth = 0.38, color = "#222222") +
  geom_segment(data = brk_df, aes(x = x1, xend = x1, y = y, yend = y_drop), inherit.aes = FALSE, linewidth = 0.38, color = "#222222") +
  geom_segment(data = brk_df, aes(x = x2, xend = x2, y = y, yend = y_drop), inherit.aes = FALSE, linewidth = 0.38, color = "#222222") +
  geom_text(data = brk_df, aes(x = (x1 + x2) / 2, y = y_txt, label = label),
            inherit.aes = FALSE, family = "TNR", fontface = "bold", size = 2.5, vjust = 0) +
  geom_text(data = kw_df, aes(x = x, y = y, label = label), parse = TRUE,
            inherit.aes = FALSE, family = "TNR", size = 1.90, hjust = 0, color = "#444444") +
  facet_wrap(~gene, scales = "free_y", ncol = 3) +
  scale_x_discrete(labels = c("Control" = "Control", "IC" = "IC", "IC-post" = "IC-post\u2020", "CLI" = "CLI")) +
  scale_color_manual(values = pal_4grp) +
  scale_fill_manual(values = fill_4grp) +
  labs(
    title = NULL,
    x = NULL,
    y = expression(bold(log[2]*"(Normalized Counts + 1)")),
    caption = expression("\u2020Paired follow-up of IC; BH7-adjusted 3-grp KW & pairwise Wilcoxon ("*italic(n)*" = 30).")
  ) +
  theme_sci() +
  theme(
    legend.position = "none",
    strip.text = element_text(face = "bold.italic"),
    axis.text.x = element_text(angle = 32, hjust = 1, size = 6.5),
    plot.caption = element_text(family = "TNR", size = 6.0, hjust = 0, color = "#555555", margin = margin(t = 2))
  )

# ==============================================================================
# Panel 4C: GSE289574 Multi-Pathway GSEA Running Enrichment Curve
# ==============================================================================
calc_gsea_curve <- function(stats_vec, gene_set, pathway_label) {
  N <- length(stats_vec)
  hits <- which(names(stats_vec) %in% gene_set)
  Nh <- length(hits)
  Nm <- N - Nh
  w  <- abs(stats_vec[hits])
  up <- numeric(N); up[hits] <- w / sum(w)
  dn <- rep(1 / Nm, N); dn[hits] <- 0
  rs <- cumsum(up - dn)
  idx_pts <- sort(unique(c(0, hits - 1, hits, N)))
  idx_pos <- idx_pts[idx_pts > 0]
  vals <- c(0, rs[idx_pos])
  stopifnot(length(vals) == length(idx_pts), abs(tail(vals, 1)) < 1e-8)
  list(
    curve = data.frame(rank = idx_pts, es = vals, pathway = pathway_label),
    ticks = data.frame(rank = hits, pathway = pathway_label)
  )
}

sel_go_ids <- c("GO:0097699", "GO:0038084", "GO:0002040", "GO:0060055")
short_names <- c(
  "GO:0097699" = "EC response to fluid shear stress",
  "GO:0038084" = "VEGF signaling pathway",
  "GO:0002040" = "Sprouting angiogenesis",
  "GO:0060055" = "Angiogenesis in wound healing"
)
gsea_sub <- res_tissue$gsea_cli %>%
  filter(GO_ID %in% sel_go_ids) %>%
  mutate(GO_ID = factor(GO_ID, levels = sel_go_ids)) %>%
  arrange(GO_ID)

curve_list <- list(); tick_list <- list(); leg_keys <- character(); leg_expr_strs <- character()
for (i in seq_len(nrow(gsea_sub))) {
  gid <- as.character(gsea_sub$GO_ID[i])
  full_name <- gsea_sub$pathway[i]
  nes_val <- gsea_sub$NES[i]
  nes_str <- ifelse(nes_val < 0, sprintf("\u2212%.2f", abs(nes_val)), sprintf("%.2f", nes_val))
  sc_fdr  <- strsplit(formatC(gsea_sub$padj[i], format = "e", digits = 1), "e")[[1]]
  expr_s  <- sprintf("'%s (NES = %s, FDR = %s'%%*%%10^%d*')'",
                     short_names[gid], nes_str, sc_fdr[1], as.integer(sc_fdr[2]))
  leg_keys <- c(leg_keys, gid)
  leg_expr_strs <- c(leg_expr_strs, expr_s)
  res_c <- calc_gsea_curve(res_tissue$ranks_cli, go_list[[full_name]], gid)
  res_c$curve$tier <- factor(i, levels = 1:4)
  res_c$ticks$tier <- i
  curve_list[[i]] <- res_c$curve
  tick_list[[i]]  <- res_c$ticks
}
curve_df <- bind_rows(curve_list)
curve_df$pathway <- factor(curve_df$pathway, levels = leg_keys)
tick_df  <- bind_rows(tick_list)
tick_df$pathway  <- factor(tick_df$pathway, levels = leg_keys)

gsea_cols  <- setNames(c("#C85A32", "#E68A2E", "#235789", "#3B7DD8"), leg_keys)
gsea_lbls  <- parse(text = leg_expr_strs)

p4C_top <- ggplot(curve_df, aes(x = rank, y = es, color = pathway)) +
  geom_hline(yintercept = 0, color = "#777777", linewidth = 0.4, linetype = "dashed") +
  geom_line(linewidth = 0.72) +
  scale_color_manual(values = gsea_cols, labels = gsea_lbls, name = NULL) +
  scale_x_continuous(expand = c(0.01, 0)) +
  labs(
    title = NULL,
    x = NULL,
    y = "Enrichment Score (ES)"
  ) +
  theme_sci() +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.line.x = element_blank(),
    legend.position = c(0.02, 0.04),
    legend.justification = c(0, 0),
    legend.background = element_rect(fill = alpha("white", 0.85), color = "#D9D5CF", linewidth = 0.3),
    legend.key.height = unit(3.1, "mm"),
    legend.key.width = unit(4.0, "mm"),
    legend.text = element_text(size = 5.9),
    plot.margin = margin(3, 4, 0, 4, unit = "mm")
  )

p4C_bot <- ggplot(tick_df, aes(x = rank, y = -tier, color = pathway)) +
  geom_segment(aes(xend = rank, y = -tier + 0.38, yend = -tier - 0.38), linewidth = 0.28, alpha = 0.8) +
  scale_color_manual(values = gsea_cols, guide = "none") +
  scale_x_continuous(expand = c(0.01, 0), labels = scales::comma) +
  scale_y_continuous(breaks = NULL) +
  labs(x = expression(bold("Rank in Ordered Gene List (CLI-High" %->% "Control-High)")), y = NULL) +
  theme_sci() +
  theme(
    axis.line.y = element_blank(),
    plot.margin = margin(0, 4, 3, 4, unit = "mm")
  )

p4C <- p4C_top / p4C_bot + plot_layout(heights = c(3.2, 1))

# ==============================================================================
# Panel 4D: GSE289574 CLI Down-Regulated DEGs Functional Enrichment (GO:BP & Reactome)
# ==============================================================================
sel_ora_ids <- c(
  "GO:0001525", "GO:0043542", "GO:0035924", "GO:0038084",
  "GO:0060055", "GO:0006809", "GO:0010595", "GO:0002040",
  "R-HSA-9860931"
)
ora_sub <- res_tissue$ora_cli %>%
  filter(ID %in% sel_ora_ids) %>%
  distinct(ID, .keep_all = TRUE) %>%
  mutate(
    neglog10padj = -log10(pmax(p.adjust, 1e-20)),
    clean_term = case_when(
      ID == "GO:0035924" ~ "Cellular response to VEGF stimulus",
      ID == "GO:0038084" ~ "VEGF signaling pathway",
      ID == "GO:0010595" ~ "Pos. reg. of endothelial cell migration",
      ID == "GO:0060055" ~ "Angiogenesis in wound healing",
      ID == "R-HSA-9860931" ~ "EC response to shear stress (Reactome)",
      TRUE ~ str_to_sentence(Description)
    )
  ) %>%
  arrange(neglog10padj) %>%
  mutate(clean_term = factor(clean_term, levels = clean_term))
stopifnot(nrow(ora_sub) == length(sel_ora_ids))

p4D <- ggplot(ora_sub, aes(x = neglog10padj, y = clean_term)) +
  geom_segment(aes(x = 0, xend = neglog10padj, y = clean_term, yend = clean_term),
               color = "#BCD6F5", linewidth = 0.9) +
  geom_point(aes(size = Count, fill = neglog10padj), shape = 21, color = "#1A1A1A", stroke = 0.45) +
  geom_vline(xintercept = -log10(0.05), linetype = "dashed", color = "#666666", linewidth = 0.4) +
  scale_fill_gradient(low = "#7CB5EC", high = "#235789", name = expression(bold(-log[10]*"(FDR)")),
                      guide = guide_colorbar(display = "gradient")) +
  scale_size_continuous(range = c(2.0, 4.6), name = "Genes") +
  scale_x_continuous(expand = expansion(mult = c(0.02, 0.14))) +
  labs(
    title = NULL,
    x = expression(bold(-log[10]*"(Adjusted "*bolditalic(p)*" value)")),
    y = NULL
  ) +
  theme_sci() +
  theme(
    axis.text.y = element_text(size = 6.6),
    legend.position = "right",
    legend.key.height = unit(3.0, "mm"),
    legend.key.width = unit(2.8, "mm"),
    legend.spacing.y = unit(1.5, "mm")
  )

# ==============================================================================
# Panel 4E: GSE324978 Rat Hindlimb Ischemia Cross-Species Validation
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
    p_lbl = ifelse(wilcox_p_FPKM < 0.01, sprintf("bolditalic(p)==bold('%.4f **')", wilcox_p_FPKM),
                   sprintf("bolditalic(p)==bold('%.2f')", wilcox_p_FPKM))
  )

rat_yr <- rat_df %>%
  group_by(gene) %>%
  summarise(ymax = max(fpkm), ymin = min(fpkm), .groups = "drop") %>%
  mutate(span = pmax(ymax - ymin, 2))
rat_st <- rat_st %>%
  left_join(rat_yr, by = "gene") %>%
  mutate(x_pos = ifelse(tissue_lbl == "Gastrocnemius", 1, 2),
         y_brk = ymax + 0.12 * span)
rat_pad <- rat_yr %>% mutate(tissue_lbl = "Gastrocnemius", group = "Sham", fpkm = ymax + 0.28 * span)

p4E <- ggplot(rat_df, aes(x = tissue_lbl, y = fpkm, fill = group, color = group)) +
  geom_blank(data = rat_pad) +
  geom_boxplot(position = position_dodge(width = 0.68), width = 0.54, outlier.shape = NA, linewidth = 0.45, alpha = 0.85) +
  geom_point(position = position_jitterdodge(jitter.width = 0.12, dodge.width = 0.68),
             size = 1.15, alpha = 0.9, show.legend = FALSE) +
  geom_segment(data = rat_st, aes(x = x_pos - 0.17, xend = x_pos + 0.17, y = y_brk, yend = y_brk),
               inherit.aes = FALSE, linewidth = 0.4, color = "#222222") +
  geom_text(data = rat_st, aes(x = x_pos, y = y_brk + 0.04 * span, label = p_lbl), parse = TRUE,
            inherit.aes = FALSE, family = "TNR", size = 2.15, vjust = 0) +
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
    legend.key.size = unit(3.0, "mm"),
    legend.margin = margin(t = 0, b = 0),
    legend.box.margin = margin(b = -2),
    strip.text = element_text(face = "bold.italic"),
    plot.margin = margin(3, 3, 3, 4, unit = "mm")
  )

# ==============================================================================
# Panel 4F: Spearman Correlation Heatmap (GSE289574 indep n=30) + Co-expression
# ==============================================================================
genes_cor <- c("KLF2", "KLF4", "VEGFA", "NOS3", "CD34", "PECAM1", "DLL4")
cm <- res_tissue$cor_mat_289[genes_cor, genes_cor]
pm <- if (!is.null(res_tissue$padj_mat_289)) res_tissue$padj_mat_289[genes_cor, genes_cor] else res_tissue$pval_mat_289[genes_cor, genes_cor]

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
      col_gene = g_col,
      row_gene = g_row,
      rho = rho_v,
      pval = p_v,
      txt = lbl_txt,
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
    axis.text.x = element_text(angle = 40, hjust = 1, size = 6.3, face = "bold.italic"),
    axis.text.y = element_text(size = 6.3, face = "bold.italic"),
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    legend.position = "bottom",
    legend.title = element_text(margin = margin(r = 5)),
    legend.key.height = unit(2.2, "mm"),
    legend.key.width = unit(6.5, "mm"),
    legend.margin = margin(t = 0),
    plot.margin = margin(3, 1.5, 2, 2, unit = "mm")
  )

cohort_lvls <- c(
  "bold('GSE289574 (')*bolditalic(n)*bold(' = 30)')",
  "bold('GSE287118 (')*bolditalic(n)*bold(' = 86)')"
)
sc_289 <- res_tissue$sample_expr_289 %>%
  filter(group %in% c("Control", "IC", "CLI")) %>%
  transmute(Cohort = cohort_lvls[1], x = log2(KLF2 + 1), y = log2(KLF4 + 1))
sc_287 <- res_tissue$sample_expr_287 %>%
  transmute(Cohort = cohort_lvls[2], x = log2(KLF2 + 1), y = log2(KLF4 + 1))
sc_both <- bind_rows(sc_289, sc_287) %>%
  mutate(Cohort = factor(Cohort, levels = cohort_lvls))

fmt_cor_lbl <- function(rho_v, p_v) {
  sc <- strsplit(formatC(p_v, format = "e", digits = 2), "e")[[1]]
  sprintf("bolditalic('\u03c1')==bold('%.3f,')~~bolditalic(p)==bold('%s')%%*%%bold('10')^bold(%d)",
          rho_v, sc[1], as.integer(sc[2]))
}
row_289 <- res_tissue$cor_all %>% filter(grepl("GSE289574", dataset), gene1 == "KLF2", gene2 == "KLF4")
row_287 <- res_tissue$cor_all %>% filter(dataset == "GSE287118", gene1 == "KLF2", gene2 == "KLF4")
stopifnot(nrow(row_289) == 1L, nrow(row_287) == 1L)

cor_lbls <- data.frame(
  Cohort = factor(cohort_lvls, levels = cohort_lvls),
  lbl = c(
    fmt_cor_lbl(row_289$spearman_rho[1], row_289$p_value[1]),
    fmt_cor_lbl(row_287$spearman_rho[1], row_287$p_value[1])
  )
)

p4F_sc <- ggplot(sc_both, aes(x = x, y = y)) +
  geom_point(size = 0.85, color = "#3B7DD8", alpha = 0.75) +
  geom_smooth(method = "lm", formula = y ~ x, color = "#C85A32", fill = "#FCE0C1", linewidth = 0.6, alpha = 0.55) +
  geom_text(data = cor_lbls, aes(x = -Inf, y = Inf, label = lbl), parse = TRUE,
            hjust = -0.06, vjust = 1.25, family = "TNR", size = 1.95, color = "#1A1A1A") +
  facet_wrap(~Cohort, scales = "free", ncol = 1, labeller = label_parsed) +
  scale_y_continuous(expand = expansion(mult = c(0.06, 0.25))) +
  labs(
    title = NULL,
    x = expression(bold(log[2]*"("*bolditalic("KLF2")*" + 1)")),
    y = expression(bold(log[2]*"("*bolditalic("KLF4")*" + 1)"))
  ) +
  theme_sci() +
  theme(
    strip.text = element_text(size = 6.3, face = "bold"),
    plot.margin = margin(3, 3, 3, 1.5, unit = "mm")
  )

p4F <- p4F_heat + p4F_sc + plot_layout(widths = c(1.65, 1))

# ==============================================================================
# Assemble Full Figure 4 (180 mm x 205 mm) with Clean Panel Labels A-F
# ==============================================================================
if (!panels_only) {
  tag_panel <- function(p, tag_chr) {
    cowplot::ggdraw() +
      cowplot::draw_plot(p, x = 0.025, y = 0, width = 0.975, height = 0.97) +
      cowplot::draw_label(tag_chr, x = 0.008, y = 0.992, hjust = 0, vjust = 1,
                          fontfamily = "TNR", fontface = "bold", size = 13, color = "#1A1A1A")
  }

  row1 <- cowplot::plot_grid(tag_panel(p4A, "A"), tag_panel(p4B, "B"), ncol = 2, rel_widths = c(0.43, 0.57))
  row2 <- cowplot::plot_grid(tag_panel(p4C, "C"), tag_panel(p4D, "D"), ncol = 2, rel_widths = c(0.49, 0.51))
  row3 <- cowplot::plot_grid(tag_panel(p4E, "E"), tag_panel(p4F, "F"), ncol = 2, rel_widths = c(0.41, 0.59))

  fig4_full <- cowplot::plot_grid(row1, row2, row3, ncol = 1, rel_heights = c(1.04, 0.98, 0.98))

  save_pub_plot(fig4_full, file.path(fig_dir, "Figure4_Transcriptome_Ischemia"), w_mm = 180, h_mm = 205, make_tiff = TRUE)
}

# Export individual panels (PDF + PNG)
if (only_panel == "" || only_panel == "4A") save_pub_plot(p4A, file.path(panels_dir, "Fig4A"), w_mm = 85,  h_mm = 72, make_tiff = FALSE)
if (only_panel == "" || only_panel == "4B") save_pub_plot(p4B, file.path(panels_dir, "Fig4B"), w_mm = 105, h_mm = 72, make_tiff = FALSE)
if (only_panel == "" || only_panel == "4C") save_pub_plot(p4C, file.path(panels_dir, "Fig4C"), w_mm = 90,  h_mm = 68, make_tiff = FALSE)
if (only_panel == "" || only_panel == "4D") save_pub_plot(p4D, file.path(panels_dir, "Fig4D"), w_mm = 92,  h_mm = 68, make_tiff = FALSE)
if (only_panel == "" || only_panel == "4E") save_pub_plot(p4E, file.path(panels_dir, "Fig4E"), w_mm = 80,  h_mm = 65, make_tiff = FALSE)
if (only_panel == "" || only_panel == "4F") save_pub_plot(p4F, file.path(panels_dir, "Fig4F"), w_mm = 108, h_mm = 65, make_tiff = FALSE)

cat("\n=== Step 04 (Figure 4) generated successfully! ===\n")
