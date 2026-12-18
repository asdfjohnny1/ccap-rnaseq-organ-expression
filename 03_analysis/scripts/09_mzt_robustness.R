# Robustness of the embryonic intronic signal, and overlap of ovary-expressed
# genes with maternal genes.
# Input:  results of 01, 02 and 04; intron counts (02_preprocessing/06_intron_exon_counts)
# Output: 04_results/09_mzt_robustness/
source(here::here("03_analysis/R/setup.R"))
outdir <- make_outdir("09_mzt_robustness")

indir <- here("02_preprocessing/06_intron_exon_counts/results")
inputs <- c(
  exon     = file.path(indir, "exon_counts.txt"),
  intron   = file.path(indir, "intron_counts.txt"),
  length   = file.path(indir, "intron_lengths.tsv"),
  onset    = results_dir("02_mzt_intron_exon", "intron_vs_unfertilised_by_timepoint_edgeR.tsv"),
  unfert   = results_dir("01_mzt", "short_unfert_vs_fert_edgeR.tsv"),
  modules  = results_dir("01_mzt", "gene_modules.tsv"),
  germline = results_dir("04_sexual_dimorphism", "short_female_gonad_vs_male_gonad_edgeR.tsv"))
if (!all(file.exists(inputs))) stop(
  "Missing: ", paste(inputs[!file.exists(inputs)], collapse = ", "),
  "\n  Produced by scripts 01, 02, 04 and 02_preprocessing/06_intron_exon_counts/.",
  call. = FALSE)

exon_all   <- read_featurecounts(inputs[["exon"]])
intron_all <- read_featurecounts(inputs[["intron"]])
intron_len <- read_tsv(inputs[["length"]], show_col_types = FALSE) %>%
  mutate(gene_id = clean_ids(gene_id))

meta <- meta_raw %>% filter(tissue == "EG") %>%
  mutate(age = as.numeric(age),
         stage = factor(case_when(age == 0 ~ "Unfertilised", age <= 4 ~ "Early", TRUE ~ "Late"),
                        levels = c("Unfertilised", "Early", "Late")))
common <- intersect(rownames(exon_all), rownames(intron_all))
exon   <- exon_all[common, meta$id]
intron <- intron_all[common, meta$id]

# Genes that account for half of the intronic fragments in any sample.
dominant <- unique(unlist(lapply(colnames(intron), function(s) {
  v <- sort(intron[, s], decreasing = TRUE)
  names(v)[seq_len(which(cumsum(v) >= sum(v) / 2)[1])]
})))
write_lines(dominant, file.path(outdir, "dominant_intronic_genes.txt"))

# ---- Intronic fraction with and without the dominant genes -----------------
stage_tab <- function(genes_drop) {
  keep <- setdiff(common, genes_drop)
  meta %>%
    mutate(intron_reads = colSums(intron[keep, id]), exon_reads = colSums(exon[keep, id]),
           intron_fraction = intron_reads / (intron_reads + exon_reads)) %>%
    group_by(stage) %>%
    summarise(min = min(intron_fraction), max = max(intron_fraction), .groups = "drop")
}
write_tsv(bind_rows(stage_tab(character(0)) %>% mutate(genes = "All genes"),
                    stage_tab(dominant) %>% mutate(genes = "Dominant genes removed")),
          file.path(outdir, "intronic_fraction_without_dominant_genes.tsv"))

# ---- Genes above the unfertilised level: by gene set and intron length -----
tertiles <- quantile(intron_len$intron_bp[intron_len$intron_bp >= 300], c(1/3, 2/3))
onset <- read_tsv(inputs[["onset"]], show_col_types = FALSE) %>%
  left_join(intron_len %>% dplyr::select(gene = gene_id, intron_bp), by = "gene") %>%
  mutate(up = FDR < fdr_thresh & logFC >= lfc_thresh,
         length_tertile = cut(intron_bp, c(0, tertiles, Inf),
                              labels = c("Short", "Medium", "Long")))
summarise_up <- function(d, set) {
  d %>% group_by(age) %>%
    summarise(n_tested = n(), n_up = sum(up), .groups = "drop") %>%
    mutate(set = set)
}
robustness <- bind_rows(
  summarise_up(onset, "All tested genes"),
  summarise_up(onset %>% filter(!gene %in% dominant), "Dominant genes removed"),
  bind_rows(lapply(levels(onset$length_tertile), function(l)
    summarise_up(onset %>% filter(length_tertile == l), paste("Intron length:", l))))
) %>%
  mutate(pct_up = 100 * n_up / n_tested) %>%
  arrange(age)
write_tsv(robustness, file.path(outdir, "intronic_onset_robustness.tsv"))

# ---- Overlap of ovary genes with maternal genes ----------------------------
# Expressed: CPM >= 1 in at least two samples.
cpm_all <- cpm(counts_short_raw[, meta_raw$id])
expressed_in <- function(ids) rowSums(cpm_all[, ids, drop = FALSE] >= 1) >= 2
ids_unf <- meta_raw$id[meta_raw$tissue == "EG" & meta_raw$age %in% 0]
ids_ov  <- meta_raw$id[meta_raw$tissue %in% c("OO", "YO")]
any_expr <- Reduce(`|`, lapply(unique(meta_raw$tissue), function(t)
  expressed_in(meta_raw$id[meta_raw$tissue == t])))
univ <- names(any_expr)[any_expr]

germline <- read_tsv(inputs[["germline"]], show_col_types = FALSE)
unfert   <- read_tsv(inputs[["unfert"]], show_col_types = FALSE)
modules  <- read_tsv(inputs[["modules"]], show_col_types = FALSE)

sets <- list(
  ovary = list(
    "Expressed in ovary" = names(which(expressed_in(ids_ov))),
    "Higher in ovary than testes" = de_genes(germline, "up")),
  maternal = list(
    "Expressed in unfertilised egg" = names(which(expressed_in(ids_unf))),
    "Higher in unfertilised than 1 h embryo" = de_genes(unfert, "up"),
    "Maternal decay module" = modules$gene[modules$module == "M1"]))

overlap <- bind_rows(lapply(names(sets$ovary), function(o)
  bind_rows(lapply(names(sets$maternal), function(m) {
    a <- intersect(sets$ovary[[o]], univ)
    b <- intersect(sets$maternal[[m]], univ)
    ft <- fisher.test(table(factor(univ %in% a, c(FALSE, TRUE)),
                            factor(univ %in% b, c(FALSE, TRUE))))
    tibble(ovary_set = o, maternal_set = m, n_universe = length(univ),
           n_ovary = length(a), n_maternal = length(b),
           n_overlap = length(intersect(a, b)),
           pct_of_maternal_in_ovary_set = 100 * length(intersect(a, b)) / length(b),
           odds_ratio = unname(ft$estimate), p_value = ft$p.value)
  }))))
write_tsv(overlap, file.path(outdir, "ovary_vs_maternal_gene_overlap.tsv"))
