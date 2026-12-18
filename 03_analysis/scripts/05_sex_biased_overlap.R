# Overlap of sex-biased genes between germline and soma.
# Input:  results of 04_sexual_dimorphism.R
# Output: 04_results/05_sex_biased_overlap/ ; Figure S17
source(here::here("03_analysis/R/setup.R"))
outdir <- make_outdir("05_sex_biased_overlap")

files <- c(
  Germline  = "female_gonad_vs_male_gonad",
  Abdomen_V = "AbdomenF_virgin_vs_AbdomenM",
  Abdomen_M = "AbdomenF_mated_vs_AbdomenM"
)
files[] <- results_dir("04_sexual_dimorphism", paste0("short_", files, "_edgeR.tsv"))
if (!all(file.exists(files))) stop(
  "Missing: ", paste(basename(files[!file.exists(files)]), collapse = ", "),
  "\n  Run 03_analysis/scripts/04_sexual_dimorphism.R first.", call. = FALSE)
res <- lapply(files, read_tsv, show_col_types = FALSE)

# All contrasts are female minus male: male-biased genes have negative logFC.
male   <- lapply(res, de_genes, "down")
female <- lapply(res, de_genes, "up")

# ---- Germline against soma -------------------------------------------------
# expected_shared: overlap expected by chance among genes tested in both contrasts.
overlap <- bind_rows(lapply(c("Abdomen_V", "Abdomen_M"), function(soma) {
  both <- intersect(res$Germline$gene, res[[soma]]$gene)
  tibble(soma_contrast   = soma,
         n_germline_only = length(setdiff(male$Germline, male[[soma]])),
         n_soma_only     = length(setdiff(male[[soma]], male$Germline)),
         n_shared        = length(intersect(male$Germline, male[[soma]])),
         n_tested_both   = length(both),
         expected_shared = length(intersect(male$Germline, both)) *
           length(intersect(male[[soma]], both)) / length(both))
}))
write_tsv(overlap, file.path(outdir, "male_biased_germline_soma_overlap.tsv"))

shared <- intersect(male$Germline, male$Abdomen_V)
write_tsv(tibble(gene = shared,
                 logFC_germline = res$Germline$logFC[match(shared, res$Germline$gene)],
                 logFC_soma = res$Abdomen_V$logFC[match(shared, res$Abdomen_V$gene)]),
          file.path(outdir, "male_biased_shared_germline_virgin_soma.tsv"))

# ---- Figure S17: overlap across all three contrasts ------------------------
tested_all <- Reduce(intersect, lapply(res, `[[`, "gene"))
set_labels <- c(Germline = "Germline", Abdomen_V = "Abdomen (virgin)",
                Abdomen_M = "Abdomen (mated)")
set_cols <- setNames(rep(navy, length(set_labels)), set_labels)

sets <- list("Male-biased" = male, "Female-biased" = female)
upsets <- list(); go_shared <- list()
for (direction in names(sets)) {
  s <- setNames(sets[[direction]][names(set_labels)], set_labels)
  upsets[[direction]] <- upset_plot(s, set_cols, fills = c("111" = sex_cols[[direction]]),
                                    ylab = paste(direction, "genes"))

  stem <- paste0(tolower(sub("-biased", "", direction)), "_biased_shared_all_contrasts")
  shared_all <- Reduce(intersect, s)
  write_lines(shared_all, file.path(outdir, paste0(stem, ".txt")))
  go <- run_topgo(shared_all, tested_all)
  write_tsv(go, file.path(outdir, paste0(stem, "_GO.tsv")))
  go_shared[[direction]] <- go
}

go_df <- bind_rows(go_shared, .id = "panel") %>%
  mutate(panel = factor(panel, levels = names(sets)))
fig <- (wrap_elements(full = upsets[[1]]) | wrap_elements(full = upsets[[2]])) /
  go_lollipop(go_df, sex_cols) + plot_layout(heights = c(1.1, 1))
save_figure(panel_tags(fig), "Figure_S17", 10, 9)
