# Maternal-to-zygotic transition from exonic and intronic fragment counts.
# Input:  02_preprocessing/06_intron_exon_counts/results/
# Output: 04_results/02_mzt_intron_exon/ ; Figure 3
source(here::here("03_analysis/R/setup.R"))
outdir <- make_outdir("02_mzt_intron_exon")

indir  <- here("02_preprocessing/06_intron_exon_counts/results")
inputs <- file.path(indir, c("exon_counts.txt", "intron_counts.txt", "intron_lengths.tsv"))
if (!all(file.exists(inputs))) stop(
  "Missing: ", paste(basename(inputs[!file.exists(inputs)]), collapse = ", "),
  "\n  Produced by 02_preprocessing/06_intron_exon_counts/.", call. = FALSE)

min_intron_bp <- 300    # genes with less intronic sequence are not tested
age_levels    <- c(1, 2, 3, 4, 8, 12, 24)

exon_all   <- read_featurecounts(inputs[1])
intron_all <- read_featurecounts(inputs[2])
intron_len <- read_tsv(inputs[3], show_col_types = FALSE) %>%
  mutate(gene_id = clean_ids(gene_id))

meta <- meta_raw %>%
  filter(tissue == "EG") %>%
  mutate(age   = as.numeric(age),
         stage = factor(case_when(age == 0 ~ "Unfertilised",
                                  age <= 4 ~ "Early",
                                  TRUE     ~ "Late"),
                        levels = c("Unfertilised", "Early", "Late")),
         age_f = factor(paste0("h", age), levels = paste0("h", c(0, age_levels))))

common <- intersect(rownames(exon_all), rownames(intron_all))
exon   <- exon_all[common, meta$id]
intron <- intron_all[common, meta$id]

# ---- Intronic fraction per sample ------------------------------------------
# genes_for_half: genes needed to account for half of the intronic fragments.
genes_for_half <- apply(intron, 2, function(x) {
  v <- sort(x, decreasing = TRUE)
  which(cumsum(v) >= sum(v) / 2)[1]
})
frac <- meta %>%
  mutate(exon_reads      = colSums(exon),
         intron_reads    = colSums(intron),
         intron_fraction = intron_reads / (intron_reads + exon_reads),
         genes_for_half  = genes_for_half[id])
write_tsv(frac %>% dplyr::select(id, age, stage, exon_reads, intron_reads,
                                 intron_fraction, genes_for_half),
          file.path(outdir, "intronic_fraction_by_sample.tsv"))

# Marks the 4-8 h window of zygotic genome activation.
zga_window <- function(label_y = Inf) list(
  annotate("rect", xmin = 4, xmax = 8, ymin = -Inf, ymax = Inf, fill = "#E8E8E8"),
  annotate("text", x = 6, y = label_y, label = "Zygotic\nactivation", vjust = 1.2,
           size = 10 / .pt, colour = "#5B6478", lineheight = 0.9))

frac_med <- frac %>% group_by(age) %>%
  summarise(med = median(intron_fraction) * 100, .groups = "drop")
p_frac <- ggplot(frac, aes(age, intron_fraction * 100)) +
  zga_window() +
  geom_line(data = frac_med, aes(y = med), colour = "#5B6478", linewidth = 0.8) +
  geom_point(aes(colour = genes_for_half), size = 3) +
  scale_colour_viridis_c(option = "plasma", trans = "log10", breaks = c(10, 30, 100),
                         end = 0.9, name = "Genes giving half\nof intronic reads") +
  scale_x_continuous(breaks = c(0, 4, 8, 12, 24), labels = c("Unfert.", 4, 8, 12, 24)) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.14))) +
  labs(x = "Hours after oviposition", y = "Intronic reads (% of gene reads)") +
  plot_theme +
  theme(legend.position = "bottom", legend.key.width = unit(1, "cm"))

# ---- Differential expression of exon and intron counts ---------------------
# Both layers use library sizes and TMM factors from exon + intron counts, so
# their fold changes share one scale.
combined <- calcNormFactors(DGEList(exon + intron))$samples[, c("lib.size", "norm.factors")]
intron_genes <- intersect(common, intron_len$gene_id[intron_len$intron_bp >= min_intron_bp])

run_layer <- function(counts, design, contrasts) {
  fit <- fit_ql(counts, design, samples = combined)
  lapply(set_names(names(contrasts)), function(cn)
    test_contrast(fit, design, contrasts[[cn]]))
}

design_stage <- model.matrix(~ 0 + stage, data = meta)
colnames(design_stage) <- levels(meta$stage)
stage_contrasts <- c(early_vs_unfert = "Early - Unfertilised",
                     late_vs_unfert  = "Late - Unfertilised",
                     late_vs_early   = "Late - Early")

design_age <- model.matrix(~ 0 + age_f, data = meta)
colnames(design_age) <- levels(meta$age_f)
age_contrasts <- setNames(paste0("h", age_levels, " - h0"), age_levels)

layers     <- list(exon = exon[intron_genes, ], intron = intron[intron_genes, ])
stage_res  <- lapply(layers, run_layer, design_stage, stage_contrasts)
age_res    <- lapply(layers, run_layer, design_age, age_contrasts)
for (layer in names(layers))
  write_tsv(bind_rows(age_res[[layer]], .id = "age") %>% mutate(age = as.numeric(age)),
            file.path(outdir, paste0(layer, "_vs_unfertilised_by_timepoint_edgeR.tsv")))

# ---- Exonic against intronic change per stage contrast ---------------------
status <- function(fdr, lfc) case_when(fdr < fdr_thresh & lfc >=  lfc_thresh ~ "up",
                                       fdr < fdr_thresh & lfc <= -lfc_thresh ~ "down",
                                       TRUE ~ "ns")
class_levels <- c("Intron and exon up", "Intron up only", "Exon down, intron not up",
                  "Exon up, intron not up", "Other")

paired <- bind_rows(lapply(names(stage_contrasts), function(cn) {
  inner_join(
    stage_res$exon[[cn]]   %>% dplyr::select(gene, logFC_exon = logFC, FDR_exon = FDR),
    stage_res$intron[[cn]] %>% dplyr::select(gene, logFC_intron = logFC, FDR_intron = FDR),
    by = "gene") %>%
    mutate(contrast      = factor(cn, levels = names(stage_contrasts)),
           exon_status   = status(FDR_exon,   logFC_exon),
           intron_status = status(FDR_intron, logFC_intron),
           class = factor(case_when(
             intron_status == "up" & exon_status == "up"   ~ class_levels[1],
             intron_status == "up"                         ~ class_levels[2],
             exon_status == "down" & intron_status != "up" ~ class_levels[3],
             exon_status == "up"   & intron_status != "up" ~ class_levels[4],
             TRUE                                          ~ class_levels[5]),
             levels = class_levels))
}))
write_tsv(paired, file.path(outdir, "exon_vs_intron_by_stage_contrast.tsv"))
write_tsv(paired %>% dplyr::count(contrast, class) %>%
            pivot_wider(names_from = class, values_from = n, values_fill = 0),
          file.path(outdir, "exon_vs_intron_class_counts.tsv"))

# ---- Genes changed against unfertilised eggs at each timepoint -------------
count_dir <- function(res_list, layer) {
  bind_rows(lapply(names(res_list), function(a) {
    r <- res_list[[a]]
    tibble(layer = layer, age = as.numeric(a), n_tested = nrow(r),
           n_up   = sum(r$FDR < fdr_thresh & r$logFC >=  lfc_thresh),
           n_down = sum(r$FDR < fdr_thresh & r$logFC <= -lfc_thresh))
  }))
}
onset <- bind_rows(count_dir(age_res$exon, "Exon"), count_dir(age_res$intron, "Intron"))
write_tsv(onset, file.path(outdir, "genes_changed_vs_0h_by_timepoint.tsv"))

layer_cols <- c(Intron = navy, Exon = grey_mid)
onset_pct <- onset %>%
  mutate(pct = 100 * n_up / n_tested, layer = factor(layer, levels = names(layer_cols)))
end_pct <- with(onset_pct[onset_pct$age == max(age_levels), ], setNames(pct, layer))

p_onset <- ggplot(onset_pct, aes(age, pct, colour = layer)) +
  zga_window() +
  geom_line(linewidth = 1.1) + geom_point(size = 2.6) +
  annotate("text", x = 24, y = end_pct[["Intron"]] + 5, hjust = 1, vjust = 0, size = 10 / .pt,
           colour = layer_cols[["Intron"]], lineheight = 0.95,
           label = "Intronic reads\n(new transcription)") +
  annotate("text", x = 24, y = end_pct[["Exon"]] - 5, hjust = 1, vjust = 1, size = 10 / .pt,
           colour = layer_cols[["Exon"]], lineheight = 0.95,
           label = "Exonic reads\n(new transcription\nand maternal decay)") +
  scale_colour_manual(values = layer_cols, guide = "none") +
  scale_x_continuous(breaks = c(1, 4, 8, 12, 24)) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0.02, 0.2))) +
  labs(x = "Hours after oviposition", y = "% of genes higher than\nin the unfertilised egg") +
  plot_theme

save_figure(panel_tags(p_frac + p_onset + plot_layout(widths = c(1, 1.1))), "Figure_3", 10, 5)
