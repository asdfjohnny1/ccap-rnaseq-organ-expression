# Adult samples together: expressed genes per tissue, expression heatmap,
# principal component analysis and correlation between tissues.
# Input:  results of 10_tissue_landscapes.R and 11_tissue_go.R
# Output: 04_results/13_global_atlas/ ; Figures 1, S1, S2
source(here::here("03_analysis/R/setup.R"))
outdir <- make_outdir("13_global_atlas")

meta_adult <- meta_raw %>%
  filter(tissue %in% adult_tissues) %>%
  mutate(tissue_label = unname(tissues[tissue]))
lcpm <- build_adult_lcpm(counts_short_raw, meta_raw)

# ---- Figure S1: PCA of the 5,000 most variable genes -----------------------
top5k <- names(sort(rowVars(lcpm), decreasing = TRUE))[1:5000]
pca   <- prcomp(t(lcpm[top5k, ]), scale. = TRUE)
vexp  <- pca$sdev^2 / sum(pca$sdev^2)
pca_df <- as.data.frame(pca$x[, 1:2]) %>%
  rownames_to_column("id") %>%
  left_join(meta_adult, by = "id")
write_tsv(pca_df %>% dplyr::select(id, tissue_label, sex, mating_status, PC1, PC2),
          file.path(outdir, "adult_pca_coordinates.tsv"))

p_pca <- ggplot(pca_df %>% mutate(tissue = factor(tissue_label(tissue_label),
                                                 levels = unname(tissue_names)),
                                  sex = if_else(sex == "M", "Male", "Female")),
                aes(PC1, PC2, colour = tissue, shape = sex)) +
  geom_point(size = 4) +
  scale_colour_manual(values = tissue_cols, name = NULL) +
  scale_shape_manual(values = c(Female = 16, Male = 17), name = NULL) +
  labs(x = sprintf("PC1 (%.1f%%)", vexp[1] * 100), y = sprintf("PC2 (%.1f%%)", vexp[2] * 100)) +
  plot_theme
save_figure(p_pca, "Figure_S1", 7, 5.5)

# ---- Figure S2: Spearman correlation of tissue mean log2 CPM ---------------
tissue_means <- sapply(adult_tissues, function(tc)
  rowMeans(lcpm[, meta_adult$id[meta_adult$tissue == tc], drop = FALSE]))
colnames(tissue_means) <- tissue_names[adult_tissues]
cor_mat <- cor(tissue_means, method = "spearman")
write_tsv(as.data.frame(cor_mat) %>% rownames_to_column("tissue"),
          file.path(outdir, "tissue_spearman_correlation.tsv"))

heatmap <- ComplexHeatmap::pheatmap(
  cor_mat,
  color  = diverging(seq(-3, 3, length.out = 100)),
  breaks = seq(-1, 1, length.out = 101),
  display_numbers = TRUE,
  number_format   = "%.2f",
  fontsize_number = 10,
  clustering_method = "ward.D2",
  name = "Spearman")

figdir <- make_outdir("figures")
pdf(file.path(figdir, "Figure_S2.pdf"), width = 7, height = 6)
ComplexHeatmap::draw(heatmap)
invisible(dev.off())
png(file.path(figdir, "Figure_S2.png"), width = 7, height = 6, units = "in", res = 300)
ComplexHeatmap::draw(heatmap)
invisible(dev.off())

# ---- Figure 1A: genes expressed per adult tissue ---------------------------
# Expressed in a tissue: mean log2 CPM > 0.
inputs <- c(results_dir("10_tissue_landscapes", "tissue_mean_logcpm.tsv"),
            results_dir("11_tissue_go", "tissue_private_GO_terms.tsv"))
if (!all(file.exists(inputs))) stop(
  "Missing: ", paste(basename(inputs[!file.exists(inputs)]), collapse = ", "),
  "\n  Run 03_analysis/scripts/10_tissue_landscapes.R and 11_tissue_go.R first.",
  call. = FALSE)
tissue_mean <- read_tsv(inputs[1], show_col_types = FALSE)

expressed <- lapply(set_names(names(tissue_names), tissue_names), function(tc)
  tissue_mean$gene[tissue_mean$tissue == tissues[[tc]] & tissue_mean$mean_logcpm > 0])
pA <- upset_plot(expressed, tissue_cols,
                 fills = c("11111" = navy, "10000" = tissue_cols[["Testes"]]),
                 ylab = "Genes (thousands)", y_labels = function(x) x / 1000)

# ---- Figure 1B: 1,000 most variable genes ----------------------------------
top1k <- names(sort(rowVars(lcpm, useNames = TRUE), decreasing = TRUE))[1:1000]
mat_z <- t(scale(t(lcpm[top1k, meta_adult$id])))
mat_z[mat_z >  3] <-  3
mat_z[mat_z < -3] <- -3
col_tissue <- factor(tissue_names[meta_adult$tissue], levels = unname(tissue_names))

atlas <- ComplexHeatmap::Heatmap(
  mat_z, name = "Z-score", col = diverging,
  top_annotation = HeatmapAnnotation(Tissue = col_tissue, col = list(Tissue = tissue_cols),
                                     show_annotation_name = FALSE,
                                     simple_anno_size = unit(3.5, "mm")),
  column_split = col_tissue, column_title = NULL, cluster_column_slices = FALSE,
  column_gap = unit(1, "mm"), show_column_dend = FALSE, show_column_names = FALSE,
  clustering_method_rows = "ward.D2", show_row_dend = FALSE, show_row_names = FALSE,
  row_title = "1,000 most variable genes", row_title_gp = gpar(fontsize = 11),
  use_raster = TRUE, raster_quality = 3,
  heatmap_legend_param = list(at = c(-3, 0, 3)))
pB <- wrap_elements(full = grid::grid.grabExpr(
  ComplexHeatmap::draw(atlas, merge_legend = TRUE)))

# ---- Figure 1C: GO of genes expressed only in the testes -------------------
panel_1c <- "Expressed only in testes"
go_te <- read_tsv(inputs[2], show_col_types = FALSE) %>%
  filter(tissue == tissues[["TE"]]) %>%
  mutate(panel = factor(panel_1c))
pC <- go_lollipop(go_te, setNames(tissue_cols[["Testes"]], panel_1c), ncol = 1, wrap = 26)

fig1 <- wrap_elements(full = pA) / ((pB | pC) + plot_layout(widths = c(1.35, 1))) +
  plot_layout(heights = c(1, 1.1))
save_figure(panel_tags(fig1), "Figure_1", 10, 10)
