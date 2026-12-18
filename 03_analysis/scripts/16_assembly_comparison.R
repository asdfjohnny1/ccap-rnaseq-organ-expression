# Short-read (Ccap_2.1) against long-read (EGII-3.2.1) assembly: agreement of each
# differential expression contrast for reciprocal-best-hit gene pairs.
# Input:  results of 01, 04, 06 and 08; 02_preprocessing/03_gene_id_crosswalk_rbh
# Output: 04_results/16_assembly_comparison/
source(here::here("03_analysis/R/setup.R"))
outdir <- make_outdir("16_assembly_comparison")

map_file <- here("02_preprocessing/03_gene_id_crosswalk_rbh/results",
                 "gene_mapping_rbh_filtered_short_long.tsv")
if (!file.exists(map_file)) stop(
  "Missing: ", map_file, "\n  Produced by 02_preprocessing/03_gene_id_crosswalk_rbh/.",
  call. = FALSE)
pairs <- read_tsv(map_file, show_col_types = FALSE) %>%
  transmute(gene_short = clean_ids(ccap21_gene_id), gene_long = clean_ids(egii321_gene_id)) %>%
  distinct()

read_res <- function(assembly, i) {
  f <- results_dir(de_contrasts$script[i],
                   paste0(assembly, "_", de_contrasts$contrast[i], "_edgeR.tsv"))
  if (!file.exists(f)) stop("Missing: ", f, "\n  Run the script ", de_contrasts$script[i],
                            ".R first.", call. = FALSE)
  read_tsv(f, show_col_types = FALSE) %>%
    mutate(gene = clean_ids(gene),
           dir = case_when(FDR < fdr_thresh & logFC >  lfc_thresh ~ "up",
                           FDR < fdr_thresh & logFC < -lfc_thresh ~ "down",
                           TRUE ~ "ns"))
}

comparison <- lapply(seq_len(nrow(de_contrasts)), function(i) {
  short <- read_res("short", i)
  long  <- read_res("long", i)
  both  <- pairs %>%
    inner_join(short %>% dplyr::select(gene_short = gene, logFC_short = logFC,
                                       FDR_short = FDR, dir_short = dir), by = "gene_short") %>%
    inner_join(long %>% dplyr::select(gene_long = gene, logFC_long = logFC,
                                      FDR_long = FDR, dir_long = dir), by = "gene_long")
  de_either <- both %>% filter(dir_short != "ns" | dir_long != "ns")

  summary <- tibble(
    Q = de_contrasts$Q[i], contrast = de_contrasts$label[i],
    n_DE_short = sum(short$dir != "ns"), n_DE_long = sum(long$dir != "ns"),
    n_pairs_tested = nrow(both),
    spearman_logFC = cor(both$logFC_short, both$logFC_long, method = "spearman"),
    n_DE_short_with_pair = sum(both$dir_short != "ns"),
    n_DE_long_with_pair  = sum(both$dir_long != "ns"),
    n_DE_both = sum(both$dir_short != "ns" & both$dir_long != "ns"),
    n_DE_both_same_direction = sum(both$dir_short != "ns" & both$dir_short == both$dir_long))
  list(summary = summary,
       genes = de_either %>% mutate(Q = de_contrasts$Q[i], contrast = de_contrasts$label[i],
                                    .before = 1))
})

write_tsv(bind_rows(lapply(comparison, `[[`, "summary")),
          file.path(outdir, "assembly_comparison_summary.tsv"))
write_tsv(bind_rows(lapply(comparison, `[[`, "genes")),
          file.path(outdir, "assembly_comparison_DE_genes.tsv"))
