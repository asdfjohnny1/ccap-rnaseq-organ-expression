# Maternal-to-zygotic transition: differential expression between embryo stages,
# co-expression modules and GO enrichment.
# Output: 04_results/01_mzt/ ; Figures 2, S9, S11, S12, S13
source(here::here("03_analysis/R/setup.R"))
outdir <- make_outdir("01_mzt")

meta_egg   <- meta_raw %>% filter(tissue == "EG")
counts_egg <- counts_short_raw[, meta_egg$id]

# ---- Unfertilised against 1 h fertilised eggs (experiment 1) ---------------
meta1   <- meta_egg %>% filter(experiment == 1)
design1 <- model.matrix(~ 0 + egg_status, data = meta1)
colnames(design1) <- sub("egg_status", "", colnames(design1))
contrast1 <- c(unfert_vs_fert = "unfertilised - fertilised")

res_fert <- run_de(counts_short_raw[, meta1$id], design1, contrast1, "short", outdir)
invisible(run_de(counts_long_raw[, meta1$id], design1, contrast1, "long", outdir))
run_go_contrast(res_fert$unfert_vs_fert,
                file.path(outdir, "unfert_vs_fert_GO.tsv"), figure = "Figure_S9",
                groups = c("unfertilised", "1 h embryo"),
                cols = unname(stage_cols[c("Unfertilised", "Early (1-4 h)")]))

# ---- Unfertilised, early and late eggs -------------------------------------
dge_egg <- DGEList(counts = counts_egg)
dge_egg <- dge_egg[rowSums(dge_egg$counts >= min_count) >= min_samples, ,
                   keep.lib.sizes = FALSE]
dge_egg <- calcNormFactors(dge_egg)
logcpm_egg <- cpm(dge_egg, log = TRUE, prior.count = 2)

# Early and late groups: the two main clusters of fertilised samples (Ward,
# 2,000 most variable genes).
meta_fert <- meta_egg %>% filter(age > 0)
mat_fert  <- logcpm_egg[, meta_fert$id]
top_var   <- names(sort(rowVars(mat_fert), decreasing = TRUE))[1:2000]
hc        <- hclust(dist(t(mat_fert[top_var, ])), method = "ward.D2")
meta_fert$cluster <- cutree(hc, k = 2)[meta_fert$id]
early_cluster <- meta_fert %>%
  group_by(cluster) %>%
  summarise(mean_age = mean(age), .groups = "drop") %>%
  slice_min(mean_age) %>%
  pull(cluster)

meta_grp <- meta_egg %>%
  left_join(meta_fert %>% dplyr::select(id, cluster), by = "id") %>%
  mutate(time_group = case_when(age == 0 ~ "unfertilised",
                                cluster == early_cluster ~ "early",
                                TRUE ~ "late"))
write_tsv(meta_grp %>% dplyr::select(id, age, time_group),
          file.path(outdir, "sample_stage_groups.tsv"))

design_grp <- model.matrix(~ 0 + time_group, data = meta_grp)
colnames(design_grp) <- sub("time_group", "", colnames(design_grp))
contrasts_grp <- c(early_vs_unfert = "early - unfertilised",
                   late_vs_unfert  = "late - unfertilised",
                   late_vs_early   = "late - early")

res_grp <- run_de(counts_short_raw[, meta_grp$id], design_grp, contrasts_grp,
                  "short", outdir)
invisible(run_de(counts_long_raw[, meta_grp$id], design_grp, contrasts_grp,
                 "long", outdir))
for (cn in names(contrasts_grp))
  run_go_contrast(res_grp[[cn]], file.path(outdir, paste0(cn, "_GO.tsv")))

# ---- Co-expression modules of fertilised eggs ------------------------------
logcpm_fert <- logcpm_egg[, meta_fert$id]
top3k <- names(sort(rowVars(logcpm_fert), decreasing = TRUE))[1:3000]

set.seed(42)
km <- kmeans(logcpm_fert[top3k, ], centers = 3, nstart = 25, iter.max = 100)

# Modules are numbered by late (8-24 h) minus early (1-4 h) expression:
# M1 maternal decay, M2 transient activation, M3 late activation.
is_early <- meta_fert$age <= 4
change <- sapply(1:3, function(k) {
  m <- logcpm_fert[top3k[km$cluster == k], meta_fert$id]
  mean(m[, !is_early]) - mean(m[, is_early])
})
module_df <- tibble(gene = top3k, module = paste0("M", rank(change))[km$cluster])
write_tsv(module_df, file.path(outdir, "gene_modules.tsv"))

module_names <- c(M1 = "Maternal decay", M2 = "Transient activation", M3 = "Late activation")
module_figures <- c(M1 = "Figure_S11", M2 = "Figure_S12", M3 = "Figure_S13")
for (mod in names(module_figures)) {
  go_mod <- run_topgo_all_ont(module_df$gene[module_df$module == mod],
                              rownames(logcpm_fert))
  go_tbl <- bind_rows(go_mod, .id = "ontology")
  write_tsv(go_tbl, file.path(outdir, paste0("module_", mod, "_GO.tsv")))
  panels <- paste0(c("A  ", "B  ", "C  "),
                   c("Biological process", "Molecular function", "Cellular component"))
  go_tbl$panel <- factor(panels[match(go_tbl$ontology, c("BP", "MF", "CC"))], levels = panels)
  save_figure(go_lollipop(go_tbl, setNames(rep(navy, 3), panels), ncol = 1,
                          wrap = 45),
              module_figures[[mod]], 7, 10)
}

# ---- Figure 2A: PCA of all egg samples -------------------------------------
dge_pca <- DGEList(counts = counts_egg)
dge_pca <- dge_pca[rowSums(cpm(dge_pca) >= 1) >= 2, , keep.lib.sizes = FALSE]
dge_pca <- calcNormFactors(dge_pca)
lcpm_pca <- cpm(dge_pca, log = TRUE, prior.count = 2)

top2k   <- names(sort(rowVars(lcpm_pca), decreasing = TRUE))[1:2000]
pca_egg <- prcomp(t(lcpm_pca[top2k, ]), scale. = TRUE)
vexp    <- pca_egg$sdev^2 / sum(pca_egg$sdev^2)

pca_df <- as.data.frame(pca_egg$x[, 1:2]) %>%
  rownames_to_column("id") %>%
  left_join(meta_egg, by = "id") %>%
  mutate(stage = factor(case_when(age == 0 ~ names(stage_cols)[1],
                                  age <= 4 ~ names(stage_cols)[2],
                                  TRUE ~ names(stage_cols)[3]), levels = names(stage_cols)))

pA <- ggplot(pca_df, aes(PC1, PC2, colour = stage)) +
  geom_point(size = 3.2) +
  geom_text_repel(aes(label = paste0(age, " h")), size = 9 / .pt, show.legend = FALSE,
                  box.padding = 0.25, max.overlaps = 8, seed = 1) +
  scale_colour_manual(values = stage_cols, name = NULL) +
  guides(colour = guide_legend(nrow = 1)) +
  labs(x = sprintf("PC1 (%.1f%%)", vexp[1] * 100), y = sprintf("PC2 (%.1f%%)", vexp[2] * 100)) +
  plot_theme +
  theme(legend.position = "bottom")

# ---- Figure 2B: module expression over time --------------------------------
mod_traj <- lcpm_pca[intersect(module_df$gene, rownames(lcpm_pca)), meta_fert$id] %>%
  as.data.frame() %>%
  rownames_to_column("gene") %>%
  pivot_longer(-gene, names_to = "id", values_to = "logcpm") %>%
  left_join(module_df, by = "gene") %>%
  left_join(meta_fert %>% dplyr::select(id, age), by = "id") %>%
  group_by(module, age) %>%
  summarise(m = mean(logcpm), ci = 1.96 * sd(logcpm) / sqrt(n()), .groups = "drop")

# Direct labels sit on the lines: M1 and M3 at 17 h, M2 at 1 h.
label_at <- function(mod, at) with(mod_traj[mod_traj$module == mod, ], approx(age, m, at)$y)
mod_lab <- tibble(module = c("M1", "M2", "M3"), age = c(17, 1, 17),
                  m = c(label_at("M1", 17), label_at("M2", 1), label_at("M3", 17)),
                  vj = c(-0.9, -1.1, 2.2), hj = c(0.5, 0, 0))

pB <- ggplot(mod_traj, aes(age, m, linetype = module, shape = module)) +
  annotate("rect", xmin = 4, xmax = 8, ymin = -Inf, ymax = Inf, fill = "#E8E8E8") +
  annotate("text", x = 6, y = Inf, label = "Zygotic\nactivation", vjust = 1.2,
           size = 10 / .pt, colour = "#5B6478", lineheight = 0.9) +
  geom_errorbar(aes(ymin = m - ci, ymax = m + ci), width = 0.4, linewidth = 0.6,
                linetype = 1, colour = navy) +
  geom_line(linewidth = 1.1, colour = navy) +
  geom_point(size = 2.8, colour = navy) +
  geom_text(data = mod_lab, aes(label = module_names[module], hjust = hj, vjust = vj),
            size = 10 / .pt, colour = navy, show.legend = FALSE) +
  scale_linetype_manual(values = c(M1 = "solid", M2 = "22", M3 = "solid"), guide = "none") +
  scale_shape_manual(values = c(M1 = 16, M2 = 15, M3 = 17), guide = "none") +
  scale_x_continuous(breaks = c(1, 4, 8, 12, 24)) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.14))) +
  labs(x = "Hours after oviposition", y = "Mean log2 CPM of module genes") +
  plot_theme

# ---- Figure 2C: number of differentially expressed genes -------------------
all_res <- c(res_fert, res_grp)
all_contrasts <- c(contrast1, contrasts_grp)
group_names <- c(unfertilised = "Unfertilised", fertilised = "1 h embryo",
                 early = "Early", late = "Late")
count_labels <- c(unfert_vs_fert  = "Unfertilised vs 1 h",
                  early_vs_unfert = "Early vs unfertilised",
                  late_vs_unfert  = "Late vs unfertilised",
                  late_vs_early   = "Late vs early")

de_counts <- bind_rows(lapply(names(count_labels), function(cn) {
  g <- trimws(strsplit(all_contrasts[[cn]], "-")[[1]])
  tibble(contrast = count_labels[[cn]],
         left  = group_names[[g[2]]], n_left  = length(de_genes(all_res[[cn]], "down")),
         right = group_names[[g[1]]], n_right = length(de_genes(all_res[[cn]], "up")))
}))

pC <- de_bar(de_counts, c("Unfertilised" = stage_cols[[1]], "1 h embryo" = stage_cols[[2]],
                          "Early" = stage_cols[[2]], "Late" = stage_cols[[3]]))

save_figure(panel_tags((pA | pB) / pC + plot_layout(heights = c(1.4, 1))), "Figure_2", 10, 8.5)
