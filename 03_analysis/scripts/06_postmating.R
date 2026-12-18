# Female response to mating: mated against virgin abdomen and ovary, and ovary
# against abdomen within each mating status.
# Output: 04_results/06_postmating/ ; Figures 5, S19
source(here::here("03_analysis/R/setup.R"))
outdir <- make_outdir("06_postmating")

female <- meta_raw %>%
  filter(sex == "F", tissue %in% c("AB", "OO", "YO"), experiment == 1)

mating <- function(tc, label) {
  female %>% filter(tissue == tc) %>%
    mutate(group = paste0(if_else(mating_status == "M", "Mated_", "Virgin_"), label))
}
ovary_abdomen <- function(status) {
  female %>% filter(mating_status == status) %>%
    mutate(group = if_else(tissue == "AB", "Abdomen", "Ovary"))
}

comparisons <- list(
  mated_vs_virgin_abdomen = list(meta = mating("AB", "abdomen"), go = FALSE,
                                 contrast = "Mated_abdomen - Virgin_abdomen"),
  mated_vs_virgin_OO      = list(meta = mating("OO", "OO"), go = TRUE,
                                 contrast = "Mated_OO - Virgin_OO"),
  mated_vs_virgin_YO      = list(meta = mating("YO", "YO"), go = TRUE,
                                 contrast = "Mated_YO - Virgin_YO"),
  ovary_vs_abdomen_virgin = list(meta = ovary_abdomen("V"), go = FALSE,
                                 contrast = "Ovary - Abdomen"),
  ovary_vs_abdomen_mated  = list(meta = ovary_abdomen("M"), go = FALSE,
                                 contrast = "Ovary - Abdomen")
)

res <- lapply(set_names(names(comparisons)), function(cn) {
  cfg    <- comparisons[[cn]]
  design <- model.matrix(~ 0 + group, data = cfg$meta)
  colnames(design) <- sub("group", "", colnames(design))
  contrast <- setNames(cfg$contrast, cn)
  short <- run_de(counts_short_raw[, cfg$meta$id], design, contrast, "short", outdir)[[cn]]
  run_de(counts_long_raw[, cfg$meta$id], design, contrast, "long", outdir)
  if (cfg$go) run_go_contrast(short, file.path(outdir, paste0(cn, "_GO.tsv")))
  short
})

mating_classes <- c("Higher in mated" = mating_cols[["Mated"]],
                    "Higher in virgin" = mating_cols[["Virgin"]], "Not different" = grey_other)
panel_names <- c(mated_vs_virgin_abdomen = "Abdomen", mated_vs_virgin_OO = "Proximal ovary",
                 mated_vs_virgin_YO = "Distal ovary")
volcano_data <- bind_rows(lapply(names(panel_names), function(cn)
  res[[cn]] %>% mutate(panel = panel_names[[cn]]))) %>%
  mutate(lfc = logFC, panel = factor(panel, levels = panel_names),
         class = factor(case_when(FDR < fdr_thresh & lfc >  lfc_thresh ~ "Higher in mated",
                                  FDR < fdr_thresh & lfc < -lfc_thresh ~ "Higher in virgin",
                                  TRUE ~ "Not different"), levels = names(mating_classes)))

# ---- Figure S19: mated against virgin distal ovary, genes labelled ---------
distal <- volcano_data %>% filter(panel == "Distal ovary") %>% droplevels()
p_s19 <- volcano_plot(distal, mating_classes, "log2 fold change (mated / virgin)") +
  geom_text_repel(data = distal %>% filter(class != "Not different"), aes(label = clean_ids(gene)),
                  size = 8 / .pt, max.overlaps = Inf, seed = 1, show.legend = FALSE)
save_figure(p_s19, "Figure_S19", 7, 5.5)

# ---- Figure 5A: volcano plots, mated against virgin ------------------------
pA <- volcano_plot(volcano_data, mating_classes, "log2 fold change (mated / virgin)")

# ---- Figure 5B: ovary against abdomen within each mating status ------------
bar_rows <- tribble(
  ~cn,                       ~contrast,        ~left,     ~right,
  "ovary_vs_abdomen_virgin", "Virgin females", "Abdomen", "Ovary",
  "ovary_vs_abdomen_mated",  "Mated females",  "Abdomen", "Ovary")
bar_rows$n_left  <- vapply(bar_rows$cn, function(cn) length(de_genes(res[[cn]], "down")), 0L)
bar_rows$n_right <- vapply(bar_rows$cn, function(cn) length(de_genes(res[[cn]], "up")), 0L)
pB <- de_bar(bar_rows, c(Abdomen = tissue_cols[["Abdomen"]], Ovary = navy), pad = 1.9)

# ---- Figure 5C: top distal-ovary mating genes in all female samples --------
top_genes <- res$mated_vs_virgin_YO %>%
  filter(FDR < fdr_thresh, abs(logFC) >= lfc_thresh) %>%
  arrange(FDR) %>%
  slice_head(n = 40) %>%
  pull(gene)

meta_hm <- meta_raw %>% filter(tissue %in% c("YO", "OO", "AB"), sex == "F")

dge_hm <- DGEList(counts = counts_short_raw[, meta_hm$id])
dge_hm <- dge_hm[rowSums(cpm(dge_hm) >= 1) >= 2, , keep.lib.sizes = FALSE]
dge_hm <- calcNormFactors(dge_hm)
lcpm_hm <- cpm(dge_hm, log = TRUE, prior.count = 2)

mat_z <- t(scale(t(lcpm_hm[intersect(top_genes, rownames(lcpm_hm)), ])))
mat_z[mat_z >  3] <-  3
mat_z[mat_z < -3] <- -3

annotation <- HeatmapAnnotation(
  Tissue = unname(tissue_names[meta_hm$tissue]),
  Mating = if_else(meta_hm$mating_status == "M", "Mated", "Virgin"),
  col = list(Tissue = tissue_cols, Mating = mating_cols),
  annotation_name_gp = gpar(fontsize = 10), simple_anno_size = unit(3.5, "mm"))

heatmap <- ComplexHeatmap::Heatmap(
  mat_z, name = "Z-score", col = diverging, top_annotation = annotation,
  clustering_method_rows = "ward.D2", clustering_method_columns = "ward.D2",
  show_row_names = FALSE, show_column_names = FALSE,
  row_dend_width = unit(5, "mm"), column_dend_height = unit(5, "mm"),
  heatmap_legend_param = list(at = c(-3, 0, 3)))

pC <- wrap_elements(full = grid::grid.grabExpr(
  ComplexHeatmap::draw(heatmap, merge_legend = TRUE)))

save_figure(panel_tags(pA / (pB + pC + plot_layout(widths = c(1, 1))) +
                         plot_layout(heights = c(1, 1.1))), "Figure_5", 10, 9)
