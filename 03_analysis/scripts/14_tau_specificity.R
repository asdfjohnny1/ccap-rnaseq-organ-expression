# Tissue-specificity index tau (Yanai et al. 2005) across the five adult tissues.
# Output: 04_results/14_tau_specificity/ ; Figure S3
source(here::here("03_analysis/R/setup.R"))
outdir <- make_outdir("14_tau_specificity")

lcpm <- build_adult_lcpm(counts_short_raw, meta_raw)

# Mean CPM per tissue, back-transformed from log2 CPM.
mean_cpm <- sapply(adult_tissues, function(tc) {
  ids <- meta_raw$id[meta_raw$tissue == tc]
  rowMeans(2^lcpm[, ids, drop = FALSE] - 1)
})

# tau = sum(1 - x / max(x)) / (n - 1): 0 ubiquitous, 1 specific to one tissue.
tau <- apply(mean_cpm, 1, function(x) {
  x[x < 0] <- 0
  if (max(x) == 0) return(NA_real_)
  sum(1 - x / max(x)) / (length(x) - 1)
})

tau_df <- tibble(gene = names(tau), tau = tau,
                 peak_tissue = unname(tissues[colnames(mean_cpm)[
                   max.col(mean_cpm, ties.method = "first")]])) %>%
  filter(!is.na(tau)) %>%
  arrange(desc(tau))
write_tsv(tau_df, file.path(outdir, "tau_scores.tsv"))
write_tsv(tibble(n_genes = nrow(tau_df),
                 n_tau_above_0.85 = sum(tau_df$tau > 0.85),
                 pct_tau_above_0.85 = 100 * mean(tau_df$tau > 0.85),
                 median_tau = median(tau_df$tau)),
          file.path(outdir, "tau_summary.tsv"))

# Genes above the threshold are coloured by the tissue with the highest expression.
bins <- tau_df %>%
  mutate(class = if_else(tau > 0.85, tissue_label(peak_tissue), "Not tissue-specific"),
         tau_mid = (cut(tau, breaks = seq(0, 1, 0.025), include.lowest = TRUE,
                        labels = FALSE) - 0.5) * 0.025) %>%
  dplyr::count(tau_mid, class)

p <- ggplot(bins, aes(tau_mid, n, fill = class)) +
  geom_col(width = 0.024) +
  geom_vline(xintercept = 0.85, linetype = "dashed", colour = "#39415C") +
  scale_fill_manual(values = c(tissue_cols, "Not tissue-specific" = grey_other), name = NULL,
                    breaks = unname(tissue_names)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05)), labels = function(x) x / 1000) +
  labs(x = "Tissue specificity (tau)", y = "Genes (thousands)") +
  plot_theme + theme(legend.position = "inside", legend.position.inside = c(0.3, 0.75))
save_figure(p, "Figure_S3", 7, 5)
