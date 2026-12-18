# Tissue expression landscapes: expression classes, breadth, tissue-private and
# constitutive genes, and Drosophila housekeeping orthologues.
# Output: 04_results/10_tissue_landscapes/ ; Figures S4, S7
source(here::here("03_analysis/R/setup.R"))
source(here::here("03_analysis/R/housekeeping_symbols.R"))
outdir <- make_outdir("10_tissue_landscapes")

eggnog_file <- here("01_data/GO_terms/eggNOG-mapper/medfly_short.emapper.annotations.gz")
gff_file    <- here("01_data/Genomic_files/GCF_000347755.3_Ccap_2.1_genomic.gff.gz")
class_file  <- here("01_data/expression_classes.tsv")
if (!all(file.exists(c(eggnog_file, gff_file)))) stop(
  "Missing: ", paste(c(eggnog_file, gff_file)[!file.exists(c(eggnog_file, gff_file))],
                     collapse = ", "), call. = FALSE)

# TMM-normalised DGEList of one tissue (genes with CPM >= 1 in >= 2 samples).
tissue_dge <- function(code) {
  ids <- meta_raw$id[meta_raw$tissue == code]
  dge <- DGEList(counts = counts_short_raw[, ids, drop = FALSE])
  dge <- dge[rowSums(cpm(dge) >= 1) >= 2, , keep.lib.sizes = FALSE]
  calcNormFactors(dge)
}

# ---- Expression classes ----------------------------------------------------
# Three-component Gaussian mixture on log2(mean CPM + 1). The fit starts from a
# random subset of genes, so assignments vary between runs: those in
# 01_data/expression_classes.tsv are used if the file exists. Delete it to refit.
saved_classes <- if (file.exists(class_file))
  read_tsv(class_file, show_col_types = FALSE) else NULL

expression_classes <- function(mean_cpm, tissue_name) {
  if (!is.null(saved_classes)) {
    saved <- saved_classes %>% filter(tissue == tissue_name)
    out <- saved$expr_class[match(names(mean_cpm), saved$gene)]
    if (anyNA(out)) stop(class_file, " does not cover every gene of ", tissue_name,
                         call. = FALSE)
    return(out)
  }
  set.seed(1)
  fit <- Mclust(log2(mean_cpm + 1), G = 3, verbose = FALSE)
  mu  <- fit$parameters$mean
  unname(case_when(fit$classification == which.max(mu) ~ "high",
                   fit$classification == which.min(mu) ~ "low",
                   TRUE ~ "medium"))
}

landscapes <- lapply(set_names(names(tissues), tissues), function(code) {
  dge  <- tissue_dge(code)
  dge  <- estimateDisp(dge, model.matrix(~ 1, data = meta_raw %>% filter(tissue == code)),
                       robust = TRUE)
  lcpm <- cpm(dge, log = TRUE, prior.count = 2)
  overdisp <- log2((dge$tagwise.dispersion + 0.001) / (dge$trended.dispersion + 0.001))
  tibble(
    gene             = rownames(lcpm),
    mean_logcpm      = rowMeans(lcpm),
    cv               = apply(lcpm, 1, function(x) sd(x) / (mean(x) + 0.1)),
    overdispersion   = overdisp,
    is_constitutive  = rowSums(lcpm >= 1) >= 0.8 * ncol(lcpm),
    is_overdispersed = overdisp > 0.5,
    expr_class       = factor(expression_classes(rowMeans(cpm(dge)), tissues[[code]]),
                              levels = c("low", "medium", "high"))
  )
})
for (tc in names(landscapes))
  write_tsv(landscapes[[tc]], file.path(outdir, paste0(tc, "_gene_landscape.tsv")))

# ---- GO of the high and medium classes (biological process) ----------------
class_go <- bind_rows(lapply(names(landscapes), function(tc) {
  l <- landscapes[[tc]]
  bind_rows(lapply(c("high", "medium"), function(cls) {
    run_topgo(l$gene[l$expr_class == cls], l$gene) %>%
      mutate(p_value = parse_topgo_p(weight01_fisher), tissue = tc, classification = cls)
  }))
}))
write_tsv(class_go, file.path(outdir, "tissue_class_GO_terms.tsv"))

# ---- Breadth of expression across adult tissues ----------------------------
# Expressed in a tissue: mean log2 CPM > 0.
tissue_mean <- bind_rows(lapply(adult_tissues, function(code) {
  lcpm <- cpm(tissue_dge(code), log = TRUE, prior.count = 2)
  tibble(gene = rownames(lcpm), mean_logcpm = rowMeans(lcpm), tissue = tissues[[code]])
}))
write_tsv(tissue_mean, file.path(outdir, "tissue_mean_logcpm.tsv"))

breadth <- tissue_mean %>%
  group_by(gene) %>%
  summarise(n_tissues_expressed = sum(mean_logcpm > 0),
            max_logcpm = max(mean_logcpm), .groups = "drop")
write_tsv(breadth, file.path(outdir, "gene_breadth.tsv"))

# ---- Tissue-private genes, ovary merged and split (Figures 1B, S4) ---------
# One expression matrix for all adult samples (CPM >= 1 in >= 3 samples); the
# merged ovary is the union of the distal and proximal expressed genes.
meta_adult <- meta_raw %>% filter(tissue %in% adult_tissues)
dge_adult  <- DGEList(counts = counts_short_raw[, meta_adult$id])
dge_adult  <- dge_adult[rowSums(cpm(dge_adult) >= 1) >= 3, , keep.lib.sizes = FALSE]
dge_adult  <- calcNormFactors(dge_adult)
lcpm_adult <- cpm(dge_adult, log = TRUE, prior.count = 2)

expressed_split <- lapply(set_names(adult_tissues, tissues[adult_tissues]), function(code) {
  ids <- meta_adult$id[meta_adult$tissue == code]
  rownames(lcpm_adult)[rowMeans(lcpm_adult[, ids, drop = FALSE]) > 0]
})
expressed_merged <- list(
  "Accessory gland" = expressed_split$Accessory_Gland,
  "Abdomen"         = expressed_split$Abdomen,
  "Testes"          = expressed_split$Testes,
  "Ovary"           = union(expressed_split$Distal_Ovary, expressed_split$Proximal_Ovary))

n_private <- function(sets, which) {
  vapply(which, function(s) sum(!sets[[s]] %in% unlist(sets[names(sets) != s])), integer(1))
}
shared_private <- tibble(
  organ           = names(expressed_merged),
  total_expressed = lengths(expressed_merged),
  private         = n_private(expressed_merged, names(expressed_merged)),
  shared_all      = vapply(names(expressed_merged), function(s)
    sum(expressed_merged[[s]] %in% Reduce(intersect, expressed_merged[names(expressed_merged) != s])),
    integer(1))
) %>%
  mutate(other = total_expressed - private - shared_all,
         pct_private = private / total_expressed * 100)
write_tsv(shared_private, file.path(outdir, "shared_private_summary.tsv"))

ovary_parts <- c("Distal_Ovary", "Proximal_Ovary")
compare <- bind_rows(
  tibble(organ = c("Distal ovary", "Proximal ovary"),
         total_expressed = lengths(expressed_split[ovary_parts]),
         pct_private = n_private(expressed_split, ovary_parts) /
           lengths(expressed_split[ovary_parts]) * 100,
         approach = "Split compartments"),
  shared_private %>% filter(organ == "Ovary") %>%
    transmute(organ, total_expressed, pct_private, approach = "Merged ovary"))
write_tsv(compare, file.path(outdir, "ovary_split_vs_merged.tsv"))

p_s4 <- ggplot(compare, aes(total_expressed, pct_private, colour = approach, label = organ)) +
  geom_point(size = 5) +
  geom_text_repel(size = 3.5, show.legend = FALSE, seed = 1, box.padding = 0.6,
                  point.padding = 0.5) +
  scale_colour_manual(values = c("Split compartments" = grey_mid,
                                 "Merged ovary" = navy)) +
  scale_x_continuous(labels = scales::comma, expand = expansion(mult = 0.12)) +
  labs(x = "Total expressed genes", y = "% tissue-private genes", colour = NULL) +
  plot_theme +
  theme(legend.position = "bottom")
save_figure(p_s4, "Figure_S4", 6, 5)

# ---- Constitutive genes across all adult tissues ---------------------------
adult_landscape <- bind_rows(landscapes[tissues[adult_tissues]], .id = "tissue") %>%
  mutate(gene = clean_ids(gene))

constitutive <- adult_landscape %>%
  group_by(gene) %>%
  summarise(n_tissues_constitutive = sum(is_constitutive),
            mean_expr_all = mean(mean_logcpm),
            mean_cv_all   = mean(cv), .groups = "drop") %>%
  filter(n_tissues_constitutive == length(adult_tissues),
         mean_expr_all > 2, mean_cv_all < 0.3) %>%
  arrange(desc(mean_expr_all))
write_tsv(constitutive, file.path(outdir, "constitutive_all_tissues.tsv"))
write_tsv(bind_rows(run_topgo_all_ont(constitutive$gene, unique(adult_landscape$gene)),
                    .id = "ontology"),
          file.path(outdir, "constitutive_all_tissues_GO.tsv"))

# ---- Housekeeping orthologues ----------------------------------------------
# eggNOG-mapper preferred names are matched to the reference symbols, and
# proteins to genes through the CDS records of the annotation.
eggnog <- read_tsv(eggnog_file, comment = "##", skip = 3, show_col_types = FALSE)
hk_proteins <- eggnog %>%
  dplyr::select(protein = 1, preferred_name = Preferred_name) %>%
  filter(!is.na(preferred_name), preferred_name != "-") %>%
  mutate(name_upper = toupper(preferred_name)) %>%
  filter(name_upper %in% hk_symbols) %>%
  mutate(category = unname(hk_categories[name_upper]))

prot2gene <- read_tsv(gff_file, comment = "#",
                      col_names = c("seqid", "source", "type", "start", "end",
                                    "score", "strand", "phase", "attributes"),
                      show_col_types = FALSE) %>%
  filter(type == "CDS") %>%
  mutate(protein = str_extract(attributes, "(?<=protein_id=)[^;]+"),
         gene_id = coalesce(str_extract(attributes, "(?<=gene=)[^;]+"),
                            str_extract(attributes, "(?<=locus_tag=)[^;]+"))) %>%
  filter(!is.na(protein), !is.na(gene_id)) %>%
  distinct(protein, gene_id)

hk_map <- hk_proteins %>%
  inner_join(prot2gene, by = "protein") %>%
  filter(gene_id %in% adult_landscape$gene) %>%
  distinct(gene_id, preferred_name, category)
write_tsv(hk_map, file.path(outdir, "housekeeping_orthologue_mapping.tsv"))
write_tsv(tibble(n_reference_symbols = length(hk_symbols),
                 n_matched_symbols   = n_distinct(toupper(hk_map$preferred_name)),
                 n_matched_genes     = n_distinct(hk_map$gene_id)),
          file.path(outdir, "housekeeping_match_summary.tsv"))
write_tsv(hk_map %>% dplyr::count(category, sort = TRUE),
          file.path(outdir, "housekeeping_category_counts.tsv"))

# Figure S7A: expression classes in the accessory gland; the annotated test is
# HK orthologue x constitutive.
hk_ag <- adult_landscape %>%
  filter(tissue == "Accessory_Gland") %>%
  mutate(is_hk = gene %in% hk_map$gene_id)
ft <- fisher.test(table(hk_ag$is_hk, hk_ag$is_constitutive))

p_s7a <- hk_ag %>%
  mutate(gene_class = if_else(is_hk, "HK orthologue", "Background")) %>%
  dplyr::count(gene_class, expr_class) %>%
  group_by(gene_class) %>%
  mutate(frac = n / sum(n)) %>%
  ungroup() %>%
  ggplot(aes(gene_class, frac, fill = expr_class)) +
  geom_col(colour = "lightgrey", linewidth = 0.4) +
  scale_fill_manual(values = c(low = "white", medium = grey_mid, high = navy)) +
  scale_y_continuous(labels = scales::percent) +
  annotate("text", x = 1.5, y = 1.08, size = 3.5, hjust = 0.5,
           label = paste0("Fisher OR = ", round(ft$estimate, 2),
                          "\np = ", signif(ft$p.value, 3))) +
  labs(x = NULL, y = "Fraction", fill = "Expression class") +
  plot_theme

# Figure S7B: mean cross-tissue CV. Genes with a non-positive mean CV (mean
# log2 CPM near -0.1) are omitted from the log-scale plot, not from the test.
cv_all <- adult_landscape %>%
  group_by(gene) %>%
  summarise(mean_cv_all = mean(cv), .groups = "drop") %>%
  mutate(is_hk = gene %in% hk_map$gene_id) %>%
  filter(is.finite(mean_cv_all))
wt <- wilcox.test(mean_cv_all ~ is_hk, data = cv_all)
cv_plot <- cv_all %>%
  filter(mean_cv_all > 0) %>%
  mutate(gene_class = if_else(is_hk, "HK orthologue", "Background"))

p_s7b <- ggplot(cv_plot, aes(gene_class, mean_cv_all, colour = gene_class, fill = gene_class)) +
  stat_halfeye(adjust = 0.5, width = 0.6, .width = c(0.5, 0.95),
               justification = -0.15, point_colour = "black", alpha = 0.6) +
  scale_colour_manual(values = c(Background = grey_mid, `HK orthologue` = navy),
                      guide = "none") +
  scale_fill_manual(values = c(Background = grey_other, `HK orthologue` = navy),
                    guide = "none") +
  scale_y_log10() +
  annotate("text", x = 1.5, y = max(cv_plot$mean_cv_all) * 0.9, size = 3.5, hjust = 0.5,
           label = paste0("Wilcoxon p = ", signif(wt$p.value, 3))) +
  labs(x = NULL, y = "Mean CV across adult tissues (log scale)") +
  plot_theme

save_figure(panel_tags(p_s7a + p_s7b), "Figure_S7", 10, 5)
