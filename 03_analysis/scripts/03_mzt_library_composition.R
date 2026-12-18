# Unfertilised-egg libraries: composition, sensitivity of the unfertilised
# against 1 h contrast to normalisation, and similarity to adult tissues.
# Output: 04_results/03_mzt_library_composition/ ; Figure S10
source(here::here("03_analysis/R/setup.R"))
outdir <- make_outdir("03_mzt_library_composition")

norm_methods <- c("TMM", "TMMwsp", "RLE", "upperquartile", "none")
top_n_genes  <- 100

meta_eg <- meta_raw %>%
  filter(tissue == "EG") %>%
  mutate(age = as.numeric(age),
         stage = factor(case_when(age == 0 ~ "Unfertilised", age <= 4 ~ "Early", TRUE ~ "Late"),
                        levels = c("Unfertilised", "Early", "Late")))
counts_eg <- counts_short_raw[, meta_eg$id]

# ---- Library composition ---------------------------------------------------
dge_eg <- DGEList(counts_eg)
dge_eg <- dge_eg[rowSums(dge_eg$counts >= min_count) >= min_samples, , keep.lib.sizes = FALSE]
dge_eg <- calcNormFactors(dge_eg)
composition <- meta_eg %>%
  mutate(top_gene_share = apply(counts_eg, 2, function(x)
           sum(sort(x, decreasing = TRUE)[seq_len(top_n_genes)]) / sum(x)),
         tmm_factor     = setNames(dge_eg$samples$norm.factors, rownames(dge_eg$samples))[id],
         library_size   = colSums(counts_eg))
write_tsv(composition %>%
            dplyr::select(id, age, stage, library_size, top_gene_share, tmm_factor),
          file.path(outdir, "library_composition_by_sample.tsv"))

p_comp <- composition %>%
  pivot_longer(c(top_gene_share, tmm_factor), names_to = "metric", values_to = "value") %>%
  mutate(metric = recode(metric,
                         top_gene_share = paste0("Share of counts in top ", top_n_genes, " genes"),
                         tmm_factor = "TMM normalisation factor")) %>%
  ggplot(aes(factor(age), value, colour = stage)) +
  geom_point(size = 2.4) +
  facet_wrap(~ metric, scales = "free_y") +
  scale_colour_manual(values = setNames(unname(stage_cols), c("Unfertilised", "Early", "Late"))) +
  labs(x = "Hours post-oviposition", y = NULL, colour = NULL) +
  plot_theme

# ---- Unfertilised against 1 h eggs under each normalisation ----------------
meta1  <- meta_eg %>% filter(experiment == 1)
group  <- factor(ifelse(meta1$age == 0, "Unfertilised", "Fertilised"))
design <- model.matrix(~ 0 + group)
colnames(design) <- levels(group)

sens <- bind_rows(lapply(norm_methods, function(nm) {
  fit <- fit_ql(counts_short_raw[, meta1$id], design, norm_method = nm)
  res <- test_contrast(fit, design, "Unfertilised - Fertilised")
  tibble(normalisation = nm,
         n_higher_in_unfertilised = sum(res$FDR < fdr_thresh & res$logFC >=  lfc_thresh),
         n_higher_in_fertilised   = sum(res$FDR < fdr_thresh & res$logFC <= -lfc_thresh),
         median_logFC = median(res$logFC),
         n_tested = nrow(res))
}))
write_tsv(sens, file.path(outdir, "normalisation_sensitivity.tsv"))

p_norm <- sens %>%
  pivot_longer(c(n_higher_in_unfertilised, n_higher_in_fertilised),
               names_to = "direction", values_to = "n_genes") %>%
  mutate(normalisation = factor(normalisation, levels = norm_methods),
         direction = factor(direction,
                            levels = c("n_higher_in_unfertilised", "n_higher_in_fertilised"),
                            labels = c("Higher in unfertilised", "Higher in fertilised"))) %>%
  ggplot(aes(normalisation, n_genes, fill = direction)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7) +
  scale_fill_manual(values = c("Higher in unfertilised" = stage_cols[[1]],
                               "Higher in fertilised" = stage_cols[[2]])) +
  scale_x_discrete(labels = function(x) sub("upperquartile", "upper\nquartile", x)) +
  labs(x = "Normalisation", y = "Genes (FDR < 0.05, at least 2-fold)", fill = NULL) +
  plot_theme + theme(legend.position = "bottom")

# ---- Similarity of unfertilised eggs to adult tissues ----------------------
# Group-mean log-CPM of each adult tissue and the 0 h eggs, normalised together.
meta_sim <- meta_raw %>%
  filter(tissue %in% adult_tissues | (tissue == "EG" & age == 0)) %>%
  mutate(group = case_when(tissue == "EG" ~ "Unfertilised egg",
                           tissue == "TE" ~ "Testes",
                           tissue == "AG" ~ "Accessory gland",
                           tissue == "YO" ~ "Distal ovary",
                           tissue == "OO" ~ "Proximal ovary",
                           tissue == "AB" & sex == "M" ~ "Abdomen (male)",
                           TRUE ~ "Abdomen (female)"))
dge_sim <- DGEList(counts_short_raw[, meta_sim$id])
dge_sim <- dge_sim[rowSums(cpm(dge_sim) >= 1) >= min_samples, , keep.lib.sizes = FALSE]
dge_sim <- calcNormFactors(dge_sim)
lcpm_sim   <- cpm(dge_sim, log = TRUE, prior.count = 2)
group_mean <- sapply(split(meta_sim$id, meta_sim$group),
                     function(ids) rowMeans(lcpm_sim[, ids, drop = FALSE]))
similarity <- tibble(group = setdiff(colnames(group_mean), "Unfertilised egg")) %>%
  mutate(spearman = sapply(group, function(g)
           cor(group_mean[, "Unfertilised egg"], group_mean[, g], method = "spearman")),
         n_genes = nrow(group_mean)) %>%
  arrange(desc(spearman))
write_tsv(similarity, file.path(outdir, "unfertilised_egg_similarity_to_tissues.tsv"))

p_sim <- ggplot(similarity, aes(spearman, reorder(group, spearman),
                                fill = sub(" \\(.*", "", group))) +
  geom_col(width = 0.65) +
  scale_fill_manual(values = tissue_cols, guide = "none") +
  labs(x = "Spearman correlation of mean log-CPM with unfertilised eggs", y = NULL) +
  plot_theme

fig <- p_comp / (p_norm | p_sim) +
  plot_layout(heights = c(1, 1.1)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 14))
save_figure(fig, "Figure_S10", 10, 8)
