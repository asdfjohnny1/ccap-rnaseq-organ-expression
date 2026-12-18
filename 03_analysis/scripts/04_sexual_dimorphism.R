# Sexual dimorphism: testes against ovary, distal against proximal ovary, and
# male against female abdomen, with GO enrichment.
# Output: 04_results/04_sexual_dimorphism/ ; Figures 4, S14, S15, S16
source(here::here("03_analysis/R/setup.R"))
outdir <- make_outdir("04_sexual_dimorphism")

# Each comparison: samples, group of each sample, contrast, and the GO figure with
# the names and colours of its two groups (NULL = no GO).
comparisons <- list(
  female_gonad_vs_male_gonad = list(
    meta = meta_raw %>% filter(tissue %in% c("TE", "OO", "YO")) %>%
      mutate(group = if_else(tissue == "TE", "Testes", "Ovary")),
    contrast = "Ovary - Testes", go_figure = "Figure_S14",
    groups = c("ovary", "testes"), cols = unname(sex_cols[c("Female-biased", "Male-biased")])),
  distal_vs_proximal = list(
    meta = meta_raw %>% filter(tissue %in% c("YO", "OO")) %>%
      mutate(group = if_else(tissue == "YO", "Distal", "Proximal")),
    contrast = "Distal - Proximal", go_figure = "Figure_S15",
    groups = c("distal ovary", "proximal ovary"),
    cols = unname(tissue_cols[c("Distal ovary", "Proximal ovary")])),
  AbdomenF_virgin_vs_AbdomenM = list(
    meta = meta_raw %>% filter(tissue == "AB", !(sex == "F" & mating_status == "M")) %>%
      mutate(group = if_else(sex == "M", "Abdomen_M", "Abdomen_F_virgin")),
    contrast = "Abdomen_F_virgin - Abdomen_M", go_figure = "Figure_S16",
    groups = c("female abdomen", "male abdomen"),
    cols = unname(sex_cols[c("Female-biased", "Male-biased")])),
  AbdomenF_mated_vs_AbdomenM = list(
    meta = meta_raw %>% filter(tissue == "AB", !(sex == "F" & mating_status == "V")) %>%
      mutate(group = if_else(sex == "M", "Abdomen_M", "Abdomen_F_mated")),
    contrast = "Abdomen_F_mated - Abdomen_M", go_figure = NULL)
)

res <- lapply(set_names(names(comparisons)), function(cn) {
  cfg    <- comparisons[[cn]]
  design <- model.matrix(~ 0 + group, data = cfg$meta)
  colnames(design) <- sub("group", "", colnames(design))
  contrast <- setNames(cfg$contrast, cn)
  short <- run_de(counts_short_raw[, cfg$meta$id], design, contrast, "short", outdir)[[cn]]
  run_de(counts_long_raw[, cfg$meta$id], design, contrast, "long", outdir)
  if (!is.null(cfg$go_figure))
    run_go_contrast(short, file.path(outdir, paste0(cn, "_GO.tsv")), figure = cfg$go_figure,
                    groups = cfg$groups, cols = cfg$cols)
  short
})

res_germline    <- res$female_gonad_vs_male_gonad
res_soma_virgin <- res$AbdomenF_virgin_vs_AbdomenM

# ---- Figure 4A: volcano plots ----------------------------------------------
# Contrasts are female minus male, so the fold change is negated.
volcano_data <- bind_rows(
  res_germline %>% mutate(panel = "Testes vs ovary"),
  res_soma_virgin %>% mutate(panel = "Male vs female abdomen")) %>%
  mutate(lfc = -logFC,
         panel = factor(panel, levels = c("Testes vs ovary", "Male vs female abdomen")),
         class = factor(case_when(FDR < fdr_thresh & lfc >  lfc_thresh ~ "Male-biased",
                                  FDR < fdr_thresh & lfc < -lfc_thresh ~ "Female-biased",
                                  TRUE ~ "Not different"), levels = names(sex_cols)))
pA <- volcano_plot(volcano_data, sex_cols, "log2 fold change (male / female)")

# ---- Figure 4B: number of differentially expressed genes -------------------
# Left group: n_left genes higher in it; right group likewise.
bar_rows <- tribble(
  ~cn,                           ~contrast,                  ~left,      ~left_dir, ~right,
  "female_gonad_vs_male_gonad",  "Germline",                 "Ovary",    "up",      "Testes",
  "distal_vs_proximal",          "Ovary axis",               "Proximal", "down",    "Distal",
  "AbdomenF_virgin_vs_AbdomenM", "Abdomen (virgin females)", "Female",   "up",      "Male",
  "AbdomenF_mated_vs_AbdomenM",  "Abdomen (mated females)",  "Female",   "up",      "Male")
bar_rows$n_left <- mapply(function(cn, d) length(de_genes(res[[cn]], d)),
                          bar_rows$cn, bar_rows$left_dir)
bar_rows$n_right <- mapply(function(cn, d) length(de_genes(res[[cn]], setdiff(c("up", "down"), d))),
                           bar_rows$cn, bar_rows$left_dir)
pB <- de_bar(bar_rows, c(Ovary = sex_cols[["Female-biased"]], Testes = sex_cols[["Male-biased"]],
                         Proximal = tissue_cols[["Proximal ovary"]],
                         Distal = tissue_cols[["Distal ovary"]],
                         Female = sex_cols[["Female-biased"]], Male = sex_cols[["Male-biased"]]))

# ---- Figure 4C: male-biased genes in germline and soma ---------------------
male_germ <- de_genes(res_germline, "down")
male_soma <- de_genes(res_soma_virgin, "down")
overlap <- tibble(
  set = c("Germline\nonly", "Soma\nonly", "Shared"),
  n   = c(length(setdiff(male_germ, male_soma)),
          length(setdiff(male_soma, male_germ)),
          length(intersect(male_germ, male_soma)))
) %>%
  mutate(set = factor(set, levels = set))

pC <- ggplot(overlap, aes(set, n, fill = set)) +
  geom_col(width = 0.6) +
  geom_text(aes(label = scales::comma(n)), vjust = -0.4, size = 11 / .pt, colour = navy) +
  scale_fill_manual(values = rep(sex_cols[["Male-biased"]], 3), guide = "none") +
  scale_y_continuous(labels = scales::label_comma(), expand = expansion(mult = c(0, 0.12))) +
  labs(x = NULL, y = "Male-biased genes") +
  plot_theme

save_figure(panel_tags(pA / (pB + pC + plot_layout(widths = c(1.8, 1))) +
                         plot_layout(heights = c(1.3, 1))), "Figure_4", 10, 9)
