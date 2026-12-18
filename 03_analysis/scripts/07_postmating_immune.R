# Gene-set tests of immune-annotated genes, mated against virgin females, in
# abdomen, proximal ovary and distal ovary.
# Input:  results of 06_postmating.R
# Output: 04_results/07_postmating_immune/ ; Figure S18
source(here::here("03_analysis/R/setup.R"))
outdir <- make_outdir("07_postmating_immune")

tissue_files <- c(
  Abdomen        = results_dir("06_postmating", "short_mated_vs_virgin_abdomen_edgeR.tsv"),
  Proximal_Ovary = results_dir("06_postmating", "short_mated_vs_virgin_OO_edgeR.tsv"),
  Distal_Ovary   = results_dir("06_postmating", "short_mated_vs_virgin_YO_edgeR.tsv"))
if (!all(file.exists(tissue_files))) stop(
  "Missing: ", paste(basename(tissue_files[!file.exists(tissue_files)]), collapse = ", "),
  "\n  Run 03_analysis/scripts/06_postmating.R first.", call. = FALSE)

min_set_size <- 5

# ---- Immune gene sets: each term and its descendants -----------------------
immune_term_names <- c(
  "immune response", "innate immune response", "defense response to other organism",
  "Toll signaling pathway", "antimicrobial humoral response",
  "defense response to Gram-positive bacterium", "defense response to Gram-negative bacterium",
  "peptidoglycan recognition protein signaling pathway")

go_bp <- AnnotationDbi::select(GO.db, keys = keys(GO.db, "GOID"),
                               columns = c("TERM", "ONTOLOGY"), keytype = "GOID") %>%
  filter(ONTOLOGY == "BP", TERM %in% immune_term_names)
if (nrow(go_bp) != length(immune_term_names)) stop(
  "Immune GO term resolution incomplete: expected ", length(immune_term_names),
  ", matched ", nrow(go_bp), ".", call. = FALSE)

offspring <- as.list(GOBPOFFSPRING)
genes_with <- function(go_ids) names(geneID2GO_short)[
  vapply(geneID2GO_short, function(t) any(t %in% go_ids), logical(1))]

term_sets <- setNames(
  lapply(go_bp$GOID, function(id) genes_with(c(id, offspring[[id]]))),
  go_bp$TERM)
gene_sets <- c(list("All immune terms" = unique(unlist(term_sets))), term_sets)
write_tsv(tibble(set = names(gene_sets), n_genes = lengths(gene_sets)),
          file.path(outdir, "gene_set_sizes.tsv"))

# ---- Gene-set tests --------------------------------------------------------
# Per-gene statistic: signed square root of the quasi-likelihood F (positive =
# higher in mated). limma::geneSetTest on ranks; "mixed" ranks the absolute
# statistic.
tests <- list(); de_list <- list(); stats <- list()
for (tissue in names(tissue_files)) {
  res  <- read_tsv(tissue_files[[tissue]], show_col_types = FALSE) %>% mutate(id = clean_ids(gene))
  stat <- sign(res$logFC) * sqrt(res$F)
  stats[[tissue]] <- tibble(tissue = tissue, stat = stat,
    group = if_else(res$id %in% gene_sets[["All immune terms"]], "Immune genes", "Other genes"))
  for (set in names(gene_sets)) {
    idx <- which(res$id %in% gene_sets[[set]])
    if (length(idx) < min_set_size) next
    tests[[paste(tissue, set)]] <- tibble(
      tissue = tissue, set = set, n_genes_tested = length(idx),
      mean_stat_set = mean(stat[idx]), mean_stat_other = mean(stat[-idx]),
      p_higher_in_mated  = geneSetTest(idx, stat, alternative = "up"),
      p_higher_in_virgin = geneSetTest(idx, stat, alternative = "down"),
      p_mixed            = geneSetTest(idx, stat, alternative = "mixed"))
  }
  de_list[[tissue]] <- res %>%
    filter(FDR < fdr_thresh, abs(logFC) >= lfc_thresh) %>%
    transmute(tissue = tissue, gene, logFC, FDR,
              higher_in = if_else(logFC > 0, "mated", "virgin"),
              in_immune_set = id %in% gene_sets[["All immune terms"]])
}
# Benjamini-Hochberg across tissues and gene sets.
tests <- bind_rows(tests) %>%
  mutate(across(starts_with("p_"), ~ p.adjust(.x, "BH"), .names = "FDR_{.col}"))
write_tsv(tests, file.path(outdir, "immune_geneset_tests.tsv"))
write_tsv(bind_rows(de_list), file.path(outdir, "mating_de_genes.tsv"))

# ---- Figure S18 ------------------------------------------------------------
tissue_levels <- gsub("_", " ", names(tissue_files))

p_shift <- tests %>%
  mutate(set = factor(set, levels = rev(names(gene_sets))),
         tissue = factor(gsub("_", " ", tissue), levels = tissue_levels),
         sig = FDR_p_mixed < fdr_thresh) %>%
  ggplot(aes(mean_stat_set - mean_stat_other, set, colour = sig)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey60") +
  geom_point(size = 2.6) +
  facet_wrap(~ tissue, nrow = 1) +
  scale_colour_manual(values = c(`FALSE` = grey_mid, `TRUE` = navy),
                      labels = c("FDR >= 0.05", "FDR < 0.05")) +
  labs(x = "Mean shift of the set relative to other genes (positive = higher in mated)",
       y = NULL, colour = NULL) +
  plot_theme + theme(legend.position = "bottom")

p_dist <- bind_rows(stats) %>%
  mutate(tissue = factor(gsub("_", " ", tissue), levels = tissue_levels)) %>%
  ggplot(aes(stat, colour = group, fill = group)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey60") +
  geom_density(alpha = 0.25, adjust = 1.2) +
  coord_cartesian(xlim = c(-5, 5)) +
  facet_wrap(~ tissue, nrow = 1) +
  scale_colour_manual(values = c(`Immune genes` = navy, `Other genes` = grey_mid)) +
  scale_fill_manual(values = c(`Immune genes` = navy, `Other genes` = grey_mid)) +
  labs(x = "Signed statistic (positive = higher in mated)", y = "Density",
       colour = NULL, fill = NULL) +
  plot_theme + theme(legend.position = "bottom")

fig <- p_shift / p_dist +
  plot_layout(heights = c(1.5, 1)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 14))
save_figure(fig, "Figure_S18", 10, 8)
