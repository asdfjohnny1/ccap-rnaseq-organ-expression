# GO enrichment of tissue-private and highly expressed genes in adult tissues.
# Input:  results of 10_tissue_landscapes.R
# Output: 04_results/11_tissue_go/ ; Figures S5, S8
source(here::here("03_analysis/R/setup.R"))
outdir <- make_outdir("11_tissue_go")

inputs <- results_dir("10_tissue_landscapes",
                      c("tissue_mean_logcpm.tsv", "tissue_class_GO_terms.tsv"))
if (!all(file.exists(inputs))) stop(
  "Missing: ", paste(basename(inputs[!file.exists(inputs)]), collapse = ", "),
  "\n  Run 03_analysis/scripts/10_tissue_landscapes.R first.", call. = FALSE)
tissue_mean <- read_tsv(inputs[1], show_col_types = FALSE)
class_go    <- read_tsv(inputs[2], show_col_types = FALSE)

# ---- Figure S5: genes expressed in only one adult tissue -------------------
expressed <- lapply(set_names(tissues[adult_tissues]), function(tc)
  tissue_mean$gene[tissue_mean$tissue == tc & tissue_mean$mean_logcpm > 0])
private <- lapply(set_names(names(expressed)), function(tc)
  setdiff(expressed[[tc]], unlist(expressed[names(expressed) != tc])))
write_tsv(enframe(private, "tissue", "gene") %>% unnest(gene),
          file.path(outdir, "tissue_private_genes.tsv"))

go_private <- lapply(private, run_topgo, gene_universe = unique(unlist(expressed)))
write_tsv(bind_rows(go_private, .id = "tissue"),
          file.path(outdir, "tissue_private_GO_terms.tsv"))

tissue_levels <- c("Testes", "Accessory_Gland", "Abdomen", "Distal_Ovary", "Proximal_Ovary")
panel_levels <- paste0(LETTERS[1:5], "  ", tissue_label(tissue_levels))
panel_cols <- setNames(tissue_cols[tissue_label(tissue_levels)], panel_levels)
as_panel <- function(tc) factor(panel_levels[match(tc, tissue_levels)], levels = panel_levels)

go_s5 <- bind_rows(go_private, .id = "tissue") %>% mutate(panel = as_panel(tissue))
save_figure(go_lollipop(go_s5, panel_cols), "Figure_S5", 10, 11)

# ---- Figure S8: highly expressed genes -------------------------------------
n_top     <- 12   # terms considered per tissue, by p-value
min_genes <- 3    # of those, terms with at least this many genes
n_terms   <- 10   # terms plotted per tissue

top <- class_go %>%
  filter(tissue %in% tissue_levels, classification == "high") %>%
  group_by(tissue) %>%
  arrange(p_value, .by_group = TRUE) %>%
  slice_head(n = n_top) %>%
  filter(Significant >= min_genes) %>%
  arrange(p_value, desc(Significant), .by_group = TRUE) %>%
  slice_head(n = n_terms) %>%
  ungroup()

# topGO truncates long term names; full names come from GO.db.
full_names <- AnnotationDbi::select(GO.db, keys = unique(top$GO.ID),
                                    columns = "TERM", keytype = "GOID")
write_tsv(top %>%
            mutate(term = coalesce(full_names$TERM[match(GO.ID, full_names$GOID)], Term)) %>%
            arrange(match(tissue, tissue_levels)) %>%
            dplyr::select(tissue, GO.ID, term, Annotated, Significant, p_value),
          file.path(outdir, "high_expressed_GO_terms_plotted.tsv"))

save_figure(go_lollipop(top %>% mutate(panel = as_panel(tissue)), panel_cols, n_show = n_terms),
            "Figure_S8", 10, 12)
