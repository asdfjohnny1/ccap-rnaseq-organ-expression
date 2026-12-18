# Count matrices, sample metadata and GO annotation.

read_counts <- function(assembly) {
  f <- here("02_preprocessing/05_results_summary", paste0(assembly, "_read_genome"),
            "salmon.merged.gene_counts.tsv")
  if (!file.exists(f)) stop("Missing: ", f, "\n  Produced by 02_preprocessing/02_nfcore_rnaseq/.",
                            call. = FALSE)
  m <- read_tsv(f, show_col_types = FALSE) %>%
    dplyr::select(-any_of("gene_name")) %>%
    column_to_rownames("gene_id") %>%
    as.matrix()
  mode(m) <- "numeric"
  m
}

counts_short_raw <- read_counts("short")
counts_long_raw  <- read_counts("long")
rownames(counts_long_raw) <- sub("^CCAP1982_", "", rownames(counts_long_raw))

# The experiment 2 abdomen libraries (RN34-RN36) are contaminated and excluded.
meta_raw <- read_csv(here("01_data/metadata.csv"), show_col_types = FALSE) %>%
  mutate(across(where(is.character), trimws)) %>%
  filter(!(tissue == "AB" & experiment == 2))

go_file <- here("02_preprocessing/04_go_annotation/geneID2GO_short.rds")
if (!file.exists(go_file)) stop(
  "Missing: ", go_file, "\n  Produced by 02_preprocessing/04_go_annotation/build_geneID2GO.R.",
  call. = FALSE)
geneID2GO_short <- readRDS(go_file)
