# Packages, thresholds, plot style and helper functions shared by the analysis
# scripts. Sources load_data.R, so each script only needs to source this file.

# tidyverse is attached last so that dplyr verbs mask the Bioconductor ones.
suppressPackageStartupMessages({
  library(here)
  library(edgeR)
  library(limma)
  library(matrixStats)
  library(mclust)
  library(topGO)
  library(GO.db)
  library(ComplexHeatmap)
  library(circlize)
  library(ggrepel)
  library(ggdist)
  library(patchwork)
  library(tidytext)
  library(tidyverse)
})

# ---- Differential expression thresholds ------------------------------------
min_count   <- 10    # a gene is tested if it has at least this many counts
min_samples <- 2     # in at least this many samples of the contrast
fdr_thresh  <- 0.05
lfc_thresh  <- 1     # absolute log2 fold change

# ---- Tissues ---------------------------------------------------------------
tissues <- c(AG = "Accessory_Gland",
             AB = "Abdomen",
             TE = "Testes",
             YO = "Distal_Ovary",
             OO = "Proximal_Ovary",
             EG = "Egg")
adult_tissues <- c("AG", "AB", "TE", "YO", "OO")

# ---- Differential expression contrasts -------------------------------------
# group1 and group2 follow the contrast "first - second".
de_contrasts <- tibble::tribble(
  ~Q,   ~label,                      ~script,                ~contrast,
  "Q1", "Unfert vs fert",            "01_mzt",               "unfert_vs_fert",
  "Q1", "Early vs unfert",           "01_mzt",               "early_vs_unfert",
  "Q1", "Late vs unfert",            "01_mzt",               "late_vs_unfert",
  "Q1", "Late vs early",             "01_mzt",               "late_vs_early",
  "Q2", "Germline: ovary vs testes", "04_sexual_dimorphism", "female_gonad_vs_male_gonad",
  "Q2", "Ovary: distal vs proximal", "04_sexual_dimorphism", "distal_vs_proximal",
  "Q2", "Soma (virgin): F vs M",     "04_sexual_dimorphism", "AbdomenF_virgin_vs_AbdomenM",
  "Q2", "Soma (mated): F vs M",      "04_sexual_dimorphism", "AbdomenF_mated_vs_AbdomenM",
  "Q3", "Abdomen: mated vs virgin",  "06_postmating",        "mated_vs_virgin_abdomen",
  "Q3", "Proximal OV: mated vs virgin", "06_postmating",     "mated_vs_virgin_OO",
  "Q3", "Distal OV: mated vs virgin", "06_postmating",       "mated_vs_virgin_YO",
  "Q3", "Virgin: ovary vs abdomen",  "06_postmating",        "ovary_vs_abdomen_virgin",
  "Q3", "Mated: ovary vs abdomen",   "06_postmating",        "ovary_vs_abdomen_mated",
  "Q4", "AG vs testes",              "08_maleness",          "AG_vs_TE",
  "Q4", "Distal oocyte vs testes",   "08_maleness",          "YO_vs_TE",
  "Q4", "Proximal oocyte vs testes", "08_maleness",          "OO_vs_TE",
  "Q4", "Abdomen vs AG",             "08_maleness",          "AB_vs_AG"
)

# Keeps grid drawing from writing Rplots.pdf in non-interactive runs.
if (!interactive()) pdf(NULL)

# ---- Output folders --------------------------------------------------------
results_dir <- function(...) here("04_results", ...)

# Creates and returns the output folder of one script.
make_outdir <- function(name) {
  d <- results_dir(name)
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  d
}

# Manuscript figure, saved as PDF and 300 dpi PNG in 04_results/figures/.
save_figure <- function(plot, name, width, height) {
  d <- make_outdir("figures")
  ggsave(file.path(d, paste0(name, ".pdf")), plot, width = width, height = height)
  ggsave(file.path(d, paste0(name, ".png")), plot, width = width, height = height,
         dpi = 300)
}

# ---- Palettes and theme ----------------------------------------------------
# Each colour has one meaning across all figures. Tissues and male bias use
# Okabe-Ito; navy and grey mark groups that are identified by their labels.
okabe <- c(orange = "#E69F00", sky = "#56B4E9", green = "#009E73", blue = "#0072B2",
           verm = "#D55E00", pink = "#CC79A7", black = "#000000")
grey_other <- "#C8C8C8"
grey_mid <- "#7F7F7F"
navy <- "#1B2A4A"

tissue_names <- c(TE = "Testes", AG = "Accessory gland", AB = "Abdomen",
                  YO = "Distal ovary", OO = "Proximal ovary")
tissue_cols <- c("Testes" = okabe[["verm"]], "Accessory gland" = okabe[["green"]],
                 "Abdomen" = okabe[["orange"]], "Distal ovary" = okabe[["pink"]],
                 "Proximal ovary" = okabe[["sky"]])
# Display name of a tissue value in the metadata ("Accessory_Gland" and so on).
tissue_label <- function(x) unname(tissue_names[names(tissues)[match(x, tissues)]])
sex_cols <- c("Male-biased" = okabe[["blue"]], "Female-biased" = "#882255",
              "Not different" = grey_other)
stage_cols <- c("Unfertilised" = "#C3AEE0", "Early (1-4 h)" = "#8F6BBF",
                "Late (8-24 h)" = "#4A1A7A")
mating_cols <- c("Mated" = "#6B3E26", "Virgin" = "#999933")
diverging <- circlize::colorRamp2(c(-3, 0, 3), c(okabe[["blue"]], "white", okabe[["verm"]]))

# Sized for figures at most 10 in wide.
plot_theme <- theme_classic(base_size = 12) +
  theme(axis.text  = element_text(size = 11, colour = "#39415C"),
        axis.title = element_text(size = 12, colour = navy),
        strip.text = element_text(size = 11, face = "bold", colour = navy),
        strip.background = element_rect(fill = "#F0F0F0", colour = NA),
        legend.text = element_text(size = 11), legend.title = element_text(size = 11),
        panel.grid.major.y = element_line(colour = "#E5E5E5", linewidth = 0.4))

panel_tags <- function(p) {
  p + plot_annotation(tag_levels = "A") &
    theme(plot.tag = element_text(face = "bold", size = 14))
}

# Removes the genome-specific prefixes from gene IDs.
clean_ids <- function(x) {
  x <- sub("^gene-", "", as.character(x))
  trimws(sub("^CCAP1982_", "", x))
}

# ---- Differential expression (edgeR quasi-likelihood) ----------------------

# Filtering, normalisation, dispersion and model fit. `samples` (a data frame of
# lib.size and norm.factors, rows named by sample) replaces the values
# calculated from `counts`.
fit_ql <- function(counts, design, norm_method = "TMM", samples = NULL) {
  dge  <- DGEList(counts = counts)
  keep <- rowSums(dge$counts >= min_count) >= min_samples
  dge  <- dge[keep, , keep.lib.sizes = FALSE]
  if (!is.null(samples)) {
    dge$samples$lib.size     <- samples[rownames(dge$samples), "lib.size"]
    dge$samples$norm.factors <- samples[rownames(dge$samples), "norm.factors"]
  } else if (norm_method != "none") {
    dge <- calcNormFactors(dge, method = norm_method)
  }
  dge <- estimateDisp(dge, design, robust = TRUE)
  glmQLFit(dge, design, robust = TRUE)
}

# Full results table of one contrast.
test_contrast <- function(fit, design, contrast) {
  qlf <- glmQLFTest(fit, contrast = makeContrasts(contrasts = contrast, levels = design))
  topTags(qlf, n = Inf)$table %>% rownames_to_column("gene")
}

# Tests every contrast ("A - B") from one fit and writes
# <outdir>/<assembly>_<contrast>_edgeR.tsv. Returns the tables by contrast name.
run_de <- function(counts, design, contrasts, assembly, outdir) {
  fit <- fit_ql(counts, design)
  lapply(set_names(names(contrasts)), function(cn) {
    groups <- trimws(strsplit(contrasts[[cn]], "-")[[1]])
    res <- test_contrast(fit, design, contrasts[[cn]]) %>%
      mutate(DE_status = case_when(
        FDR < fdr_thresh & logFC >=  lfc_thresh ~ groups[1],
        FDR < fdr_thresh & logFC <= -lfc_thresh ~ groups[2],
        TRUE ~ "NS"
      ))
    write_tsv(res, file.path(outdir, paste0(assembly, "_", cn, "_edgeR.tsv")))
    res
  })
}

# Genes higher in the first ("up") or second ("down") group of a contrast.
de_genes <- function(res, direction = c("up", "down")) {
  direction <- match.arg(direction)
  sign <- if (direction == "up") 1 else -1
  res$gene[res$FDR < fdr_thresh & sign * res$logFC > lfc_thresh]
}

# ---- GO enrichment (topGO, short-read assembly annotation) -----------------

parse_topgo_p <- function(x) {
  x <- trimws(as.character(x))
  x[x %in% c("< 1e-30", "<1e-30")] <- "1e-30"
  suppressWarnings(as.numeric(x))
}

# weight01 / Fisher test of one gene set in one ontology; top 30 terms. The
# background is the genes of `gene_universe` that carry a GO annotation.
run_topgo <- function(target_genes, gene_universe, ontology = "BP") {
  gene_universe <- intersect(clean_ids(gene_universe), names(geneID2GO_short))
  target_genes  <- intersect(clean_ids(target_genes), gene_universe)
  if (length(target_genes) < 2) return(NULL)

  gene_list <- factor(as.integer(gene_universe %in% target_genes), levels = c(0, 1))
  names(gene_list) <- gene_universe

  go_data <- new("topGOdata", ontology = ontology, allGenes = gene_list,
                 annot = annFUN.gene2GO, gene2GO = geneID2GO_short)
  result <- runTest(go_data, algorithm = "weight01", statistic = "fisher")
  as_tibble(GenTable(go_data, weight01_fisher = result,
                     orderBy = "weight01_fisher", topNodes = 30))
}

run_topgo_all_ont <- function(target_genes, gene_universe) {
  lapply(set_names(c("BP", "MF", "CC")),
         function(ont) run_topgo(target_genes, gene_universe, ont))
}

# Lollipop plot of GO terms, one facet per panel. `df` holds GO.ID, Term,
# weight01_fisher, Significant and panel (a factor); `cols` is named by panel.
go_lollipop <- function(df, cols, n_show = 8, ncol = 2, wrap = 44) {
  full <- AnnotationDbi::select(GO.db, keys = unique(df$GO.ID), columns = "TERM",
                                keytype = "GOID")
  d <- df %>%
    mutate(p = parse_topgo_p(weight01_fisher), genes = as.numeric(Significant),
           term = coalesce(full$TERM[match(GO.ID, full$GOID)], Term)) %>%
    filter(!is.na(p), genes > 0) %>%
    group_by(panel) %>%
    arrange(p, desc(genes), .by_group = TRUE) %>%
    slice_head(n = n_show) %>%
    ungroup() %>%
    mutate(logp = -log10(p),
           term = reorder_within(str_wrap(term, wrap), logp, panel))

  ggplot(d, aes(logp, term)) +
    geom_segment(aes(x = 0, xend = logp, yend = term), colour = "#E5E5E5", linewidth = 1) +
    geom_point(aes(size = genes, colour = panel)) +
    facet_wrap(~ panel, scales = "free", ncol = ncol) +
    scale_y_reordered() +
    scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.08))) +
    scale_colour_manual(values = cols, guide = "none") +
    scale_size_continuous(range = c(2, 7), trans = "sqrt", name = "Genes") +
    labs(x = "Enrichment (-log10 p)", y = NULL) +
    plot_theme +
    theme(panel.grid.major.y = element_blank(),
          axis.text.y = element_text(size = 10, lineheight = 0.85),
          legend.position = "bottom")
}

# GO tables for both directions of a contrast, written to `table_file`. With
# `figure`, saves them as panels A-F: higher in the first | second group (columns)
# by BP, MF, CC (rows). `groups` and `cols` are in (first, second) order.
run_go_contrast <- function(res, table_file, figure = NULL, groups = NULL, cols = NULL) {
  go <- lapply(set_names(c("up", "down")), function(direction)
    run_topgo_all_ont(de_genes(res, direction), res$gene))

  tbl <- bind_rows(lapply(names(go), function(direction)
    bind_rows(go[[direction]], .id = "ontology") %>% mutate(direction = direction)))
  write_tsv(tbl, table_file)

  if (!is.null(figure)) {
    key <- expand.grid(direction = c("up", "down"), ontology = c("BP", "MF", "CC"),
                       stringsAsFactors = FALSE)
    names(groups) <- names(cols) <- c("up", "down")
    key$panel <- paste0(LETTERS[seq_len(nrow(key))], "  Higher in\n", groups[key$direction],
                        " (", key$ontology, ")")
    df <- inner_join(tbl, key, by = c("direction", "ontology")) %>%
      mutate(panel = factor(panel, levels = key$panel))
    save_figure(go_lollipop(df, setNames(cols[key$direction], key$panel)), figure, 10, 12)
  }
}

# ---- Shared plots and matrices ---------------------------------------------

# Volcano plot, one facet per panel. `d` holds lfc, FDR, panel (a factor) and
# class; `cols` is named by class, with "Not different" last. The number of genes
# in each class is printed in the panel corners: names(cols)[1] on the right.
volcano_plot <- function(d, cols, xlab) {
  xmax <- ceiling(max(abs(d$lfc)))
  classes <- setdiff(names(cols), "Not different")
  n <- expand.grid(panel = levels(d$panel), class = classes, stringsAsFactors = FALSE) %>%
    left_join(d %>% dplyr::count(panel, class) %>%
                mutate(panel = as.character(panel), class = as.character(class)),
              by = c("panel", "class")) %>%
    mutate(n = coalesce(n, 0L), panel = factor(panel, levels = levels(d$panel)),
           x = if_else(class == classes[1], Inf, -Inf),
           hj = if_else(class == classes[1], 1.2, -0.2),
           lab = format(n, big.mark = ",", trim = TRUE))

  ggplot(d, aes(lfc, -log10(FDR), colour = class)) +
    geom_point(size = 0.9, alpha = 0.6, stroke = 0) +
    geom_text(data = n, aes(x = x, y = Inf, label = lab, hjust = hj, colour = class),
              vjust = 1.3, size = 12 / .pt, fontface = "bold", show.legend = FALSE) +
    facet_wrap(~ panel) +
    scale_colour_manual(values = cols, name = NULL, breaks = classes) +
    scale_x_continuous(limits = c(-xmax, xmax)) +
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.12))) +
    guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) +
    labs(x = xlab, y = "-log10 FDR") +
    plot_theme + theme(legend.position = "bottom")
}

# Diverging bars of differentially expressed genes. `d` holds contrast, left,
# n_left, right and n_right; `cols` is named by group. `pad` is the axis
# half-width as a multiple of the longest bar, leaving room for the labels.
de_bar <- function(d, cols, pad = 1.6, wrap = 30) {
  d <- d %>% mutate(contrast = factor(contrast, levels = rev(contrast)))
  long <- bind_rows(
    d %>% transmute(contrast, group = left,  n = n_left,  x = -n_left,  hj = 1.08),
    d %>% transmute(contrast, group = right, n = n_right, x = n_right, hj = -0.08)) %>%
    mutate(lab = paste0(str_wrap(group, wrap), "\n", format(n, big.mark = ",", trim = TRUE)))
  xmax <- max(long$n, 1)

  ggplot(long, aes(x, contrast)) +
    geom_col(aes(fill = group), width = 0.65) +
    geom_vline(xintercept = 0, colour = "grey40") +
    geom_text(aes(label = lab, hjust = hj), size = 10 / .pt, lineheight = 0.9, colour = navy) +
    scale_fill_manual(values = cols, guide = "none") +
    scale_x_continuous(limits = c(-pad, pad) * xmax,
                       labels = function(v) scales::comma(abs(v))) +
    labs(x = "Differentially expressed genes", y = NULL) +
    plot_theme +
    theme(panel.grid.major.y = element_blank(), plot.margin = margin(5.5, 18, 5.5, 5.5))
}

# UpSet plot. `sets` is a named list, drawn bottom to top. `fills` colours the
# bars of named combinations (strings of 0/1 in the order of `sets`), others take
# `other`.
upset_plot <- function(sets, set_cols, fills = c(), other = grey_other, n_show = 12,
                       ylab = "Genes", y_labels = scales::label_comma()) {
  genes <- unique(unlist(sets))
  member <- vapply(sets, function(g) genes %in% g, logical(length(genes)))
  combo_n <- sort(table(apply(member, 1, function(x) paste(as.integer(x), collapse = ""))),
                  decreasing = TRUE)
  top <- names(combo_n)[seq_len(min(n_show, length(combo_n)))]
  bars <- tibble(combo = top, n = as.integer(combo_n[top]), x = seq_along(top),
                 fill = coalesce(unname(fills[top]), other))
  dots <- expand.grid(x = bars$x, y = seq_along(sets)) %>%
    mutate(on = substr(bars$combo[x], y, y) == "1", set = names(sets)[y])
  segs <- dots %>% filter(on) %>% group_by(x) %>%
    summarise(ymin = min(y), ymax = max(y), .groups = "drop") %>% filter(ymax > ymin)

  p_top <- ggplot(bars, aes(x, n)) +
    geom_col(aes(fill = fill), width = 0.7) +
    geom_text(aes(label = format(n, big.mark = ",", trim = TRUE)), vjust = -0.4,
              size = 10 / .pt, colour = navy) +
    scale_fill_identity() +
    scale_x_continuous(limits = c(0.2, length(top) + 0.8), expand = c(0, 0)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.12)), labels = y_labels) +
    labs(x = NULL, y = ylab) + plot_theme +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          axis.line.x = element_blank())
  p_mat <- ggplot() +
    geom_point(data = dots %>% filter(!on), aes(x, y), colour = "#E5E5E5", size = 2.8) +
    geom_segment(data = segs, aes(x = x, xend = x, y = ymin, yend = ymax),
                 colour = navy, linewidth = 1) +
    geom_point(data = dots %>% filter(on), aes(x, y, colour = set), size = 3.8) +
    scale_colour_manual(values = set_cols, guide = "none") +
    scale_x_continuous(limits = c(0.2, length(top) + 0.8), expand = c(0, 0)) +
    scale_y_continuous(breaks = seq_along(sets), labels = names(sets),
                       expand = expansion(add = 0.5)) +
    labs(x = NULL, y = NULL) + theme_void() +
    theme(axis.text.y = element_text(size = 11, hjust = 1, colour = "#39415C"))
  p_top / p_mat + plot_layout(heights = c(1.6, 1))
}

# TMM-normalised log2 CPM of the adult samples (CPM >= 1 in >= 2 samples).
build_adult_lcpm <- function(counts, meta) {
  ids  <- meta$id[meta$tissue %in% adult_tissues]
  dge  <- DGEList(counts = counts[, ids, drop = FALSE])
  keep <- rowSums(cpm(dge) >= 1) >= 2
  dge  <- dge[keep, , keep.lib.sizes = FALSE]
  dge  <- calcNormFactors(dge)
  cpm(dge, log = TRUE, prior.count = 2)
}

# featureCounts table as a gene x sample matrix.
read_featurecounts <- function(path) {
  x <- read_tsv(path, comment = "#", show_col_types = FALSE)
  m <- as.matrix(x[, -(1:6)])
  rownames(m) <- clean_ids(x$Geneid)
  colnames(m) <- sub("\\.(markdup\\.)?sorted\\.bam$|\\.bam$", "", basename(colnames(m)))
  m
}

source(here("03_analysis/R/load_data.R"))
