# Number of differentially expressed genes per contrast, for both assemblies.
# Input:  results of 01, 04, 06 and 08
# Output: 04_results/15_de_counts_table/ ; Table 1 (short-read assembly)
source(here::here("03_analysis/R/setup.R"))
outdir <- make_outdir("15_de_counts_table")

# Table 1 rows are `de_contrasts`; n_up is higher in the first group of a contrast.
counts <- bind_rows(lapply(c("short", "long"), function(assembly) {
  bind_rows(lapply(seq_len(nrow(de_contrasts)), function(i) {
    f <- results_dir(de_contrasts$script[i],
                     paste0(assembly, "_", de_contrasts$contrast[i], "_edgeR.tsv"))
    if (!file.exists(f)) stop("Missing: ", f, "\n  Run the script ",
                              de_contrasts$script[i], ".R first.", call. = FALSE)
    res <- read_tsv(f, show_col_types = FALSE)
    n_up   <- length(de_genes(res, "up"))
    n_down <- length(de_genes(res, "down"))
    tibble(Q = de_contrasts$Q[i], contrast = de_contrasts$label[i], assembly = assembly,
           n_tested = nrow(res), n_up = n_up, n_down = n_down, n_DE = n_up + n_down,
           pct_DE = round(100 * (n_up + n_down) / nrow(res), 2))
  }))
}))
write_tsv(counts, file.path(outdir, "DE_counts_both_assemblies.tsv"))
write_tsv(counts %>% filter(assembly == "short") %>% dplyr::select(-assembly),
          file.path(outdir, "Table_1.tsv"))
