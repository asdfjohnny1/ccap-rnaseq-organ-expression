# Male tissues: testes against accessory gland and ovary, accessory gland
# against abdomen, and male-biased genes shared by germline and soma.
# Input:  results of 04_sexual_dimorphism.R
# Output: 04_results/08_maleness/ ; Figures 6, S20
source(here::here("03_analysis/R/setup.R"))
outdir <- make_outdir("08_maleness")

dimorphism_files <- results_dir("04_sexual_dimorphism",
  c("short_female_gonad_vs_male_gonad_edgeR.tsv", "short_AbdomenF_mated_vs_AbdomenM_edgeR.tsv"))
if (!all(file.exists(dimorphism_files))) stop(
  "Missing: ", paste(basename(dimorphism_files[!file.exists(dimorphism_files)]), collapse = ", "),
  "\n  Run 03_analysis/scripts/04_sexual_dimorphism.R first.", call. = FALSE)

comparisons <- list(
  AG_vs_TE = list(groups = c(TE = "Testes", AG = "Accessory_Gland"), go = TRUE,
                  contrast = "Accessory_Gland - Testes"),
  YO_vs_TE = list(groups = c(TE = "Testes", YO = "Distal_Oocyte"), go = FALSE,
                  contrast = "Distal_Oocyte - Testes"),
  OO_vs_TE = list(groups = c(TE = "Testes", OO = "Proximal_Oocyte"), go = FALSE,
                  contrast = "Proximal_Oocyte - Testes"),
  AB_vs_AG = list(groups = c(AG = "Accessory_Gland", AB = "Abdomen"), go = TRUE,
                  contrast = "Abdomen - Accessory_Gland")
)

res <- lapply(set_names(names(comparisons)), function(cn) {
  cfg  <- comparisons[[cn]]
  meta <- meta_raw %>%
    filter(tissue %in% names(cfg$groups)) %>%
    mutate(group = unname(cfg$groups[tissue]))
  design <- model.matrix(~ 0 + group, data = meta)
  colnames(design) <- sub("group", "", colnames(design))
  contrast <- setNames(cfg$contrast, cn)
  short <- run_de(counts_short_raw[, meta$id], design, contrast, "short", outdir)[[cn]]
  run_de(counts_long_raw[, meta$id], design, contrast, "long", outdir)
  if (cfg$go) run_go_contrast(short, file.path(outdir, paste0(cn, "_GO.tsv")))
  short
})

# ---- Figure S20: testes against accessory gland ----------------------------
s20_cols <- c("Higher in accessory gland" = tissue_cols[["Accessory gland"]],
              "Higher in testes" = tissue_cols[["Testes"]], "Not different" = grey_other)
s20 <- res$AG_vs_TE %>%
  mutate(lfc = logFC, panel = factor("Accessory gland vs testes"),
         class = factor(case_when(
           FDR < fdr_thresh & lfc >  lfc_thresh ~ "Higher in accessory gland",
           FDR < fdr_thresh & lfc < -lfc_thresh ~ "Higher in testes",
           TRUE ~ "Not different"), levels = names(s20_cols)))
save_figure(volcano_plot(s20, s20_cols, "log2 fold change (accessory gland / testes)"),
            "Figure_S20", 7, 5.5)

# ---- Figure 6A: number of differentially expressed genes -------------------
bar_rows <- tribble(
  ~cn,        ~contrast,                      ~left,             ~right,
  "AG_vs_TE", "Testes vs accessory gland",    "Testes",          "Accessory gland",
  "YO_vs_TE", "Testes vs distal ovary",       "Testes",          "Distal ovary",
  "OO_vs_TE", "Testes vs proximal ovary",     "Testes",          "Proximal ovary",
  "AB_vs_AG", "Accessory gland vs abdomen",   "Accessory gland", "Abdomen")
bar_rows$n_left  <- vapply(bar_rows$cn, function(cn) length(de_genes(res[[cn]], "down")), 0L)
bar_rows$n_right <- vapply(bar_rows$cn, function(cn) length(de_genes(res[[cn]], "up")), 0L)
pA <- de_bar(bar_rows, tissue_cols, pad = 2.1, wrap = 10)

# ---- Figure 6B: male-biased genes, germline against mated-female soma ------
germline <- read_tsv(dimorphism_files[1], show_col_types = FALSE)
soma     <- read_tsv(dimorphism_files[2], show_col_types = FALSE)
male_germ <- de_genes(germline, "down")
male_soma <- de_genes(soma, "down")
overlap <- tibble(
  category = c("Germline\nonly", "Soma\nonly", "Shared"),
  n = c(length(setdiff(male_germ, male_soma)),
        length(setdiff(male_soma, male_germ)),
        length(intersect(male_germ, male_soma)))
) %>%
  mutate(category = factor(category, levels = category))

pB <- ggplot(overlap, aes(category, n, fill = category)) +
  geom_col(width = 0.6) +
  geom_text(aes(label = scales::comma(n)), vjust = -0.4, size = 11 / .pt, colour = navy) +
  scale_fill_manual(values = rep(sex_cols[["Male-biased"]], 3), guide = "none") +
  scale_y_continuous(labels = scales::label_comma(), expand = expansion(mult = c(0, 0.12))) +
  labs(x = NULL, y = "Male-biased genes") +
  plot_theme

# ---- Figure 6C: genes higher in testes than accessory gland and ovary ------
testes_genes <- intersect(de_genes(res$AG_vs_TE, "down"), de_genes(res$YO_vs_TE, "down"))

meta_male <- meta_raw %>% filter(tissue %in% c("TE", "AG", "AB"), sex == "M")
dge_male  <- DGEList(counts = counts_short_raw[, meta_male$id])
dge_male  <- dge_male[rowSums(cpm(dge_male) >= 1) >= 2, , keep.lib.sizes = FALSE]
dge_male  <- calcNormFactors(dge_male)
lcpm_male <- cpm(dge_male, log = TRUE, prior.count = 2)

# The 25 genes with the lowest FDR against accessory gland.
top_te <- head(intersect(testes_genes, rownames(lcpm_male)), 25)

dot_df <- lcpm_male[top_te, ] %>%
  as.data.frame() %>%
  rownames_to_column("gene") %>%
  pivot_longer(-gene, names_to = "id", values_to = "logcpm") %>%
  left_join(meta_male %>% dplyr::select(id, tissue), by = "id") %>%
  mutate(tissue = recode(tissue, TE = "Testes", AG = "Accessory\ngland",
                         AB = "Abdomen")) %>%
  group_by(gene, tissue) %>%
  summarise(mean_logcpm = mean(logcpm), .groups = "drop")
write_tsv(dot_df, file.path(outdir, "testes_enriched_genes_plotted.tsv"))

pC <- ggplot(dot_df, aes(tissue, fct_reorder(gene, mean_logcpm),
                         size = mean_logcpm, colour = mean_logcpm)) +
  geom_point() +
  scale_colour_viridis_c(end = 0.9, breaks = c(0, 3, 6), name = "Mean\nlog2 CPM") +
  scale_size_continuous(range = c(1, 6), breaks = c(0, 3, 6), name = "Mean\nlog2 CPM") +
  guides(colour = guide_legend(reverse = TRUE), size = guide_legend(reverse = TRUE)) +
  scale_y_discrete(labels = function(x) sub("^gene-", "", x)) +
  labs(x = NULL, y = NULL) +
  plot_theme +
  theme(axis.text.y = element_text(size = 9), axis.text.x = element_text(size = 9))

save_figure(panel_tags(((pA / pB) | pC) + plot_layout(widths = c(1.25, 1))), "Figure_6", 10, 8)
