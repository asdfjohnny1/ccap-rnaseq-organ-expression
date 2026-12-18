# Gene-to-GO lists used by topGO, from the eggNOG-mapper annotations. Proteins
# are mapped to genes through the CDS records of each assembly's GFF3, and terms
# are pooled across the proteins of a gene.
# Output: geneID2GO_short.rds, geneID2GO_long.rds (this folder)
# Run from the repository root:  Rscript 02_preprocessing/04_go_annotation/build_geneID2GO.R
suppressPackageStartupMessages({
  library(here)
  library(tidyverse)
})

build_gene2go <- function(eggnog_file, gff_file) {
  prot2gene <- read_tsv(gff_file, comment = "#",
                        col_names = c("seqid", "source", "type", "start", "end",
                                      "score", "strand", "phase", "attributes"),
                        show_col_types = FALSE) %>%
    filter(type == "CDS") %>%
    mutate(protein = str_extract(attributes, "(?<=protein_id=)[^;]+"),
           gene_id = coalesce(str_extract(attributes, "(?<=gene=)[^;]+"),
                              str_extract(attributes, "(?<=locus_tag=)[^;]+")),
           gene_id = sub("^CCAP1982_", "", gene_id)) %>%
    filter(!is.na(protein), !is.na(gene_id)) %>%
    distinct(protein, gene_id)

  gene2go <- read_tsv(eggnog_file, comment = "##", show_col_types = FALSE) %>%
    dplyr::select(protein = 1, GOs) %>%
    filter(!is.na(GOs), GOs != "-") %>%
    separate_longer_delim(GOs, delim = ",") %>%
    inner_join(prot2gene, by = "protein") %>%
    mutate(go_id = trimws(GOs)) %>%
    filter(str_starts(go_id, "GO:")) %>%
    distinct(gene_id, go_id)

  split(gene2go$go_id, gene2go$gene_id)
}

assemblies <- list(short = "GCF_000347755.3_Ccap_2.1_genomic.gff.gz",
                   long  = "GCA_905071925.1_EGII-3.2.1_genomic.gff.gz")
for (assembly in names(assemblies)) {
  eggnog <- here("01_data/GO_terms/eggNOG-mapper",
                 paste0("medfly_", assembly, ".emapper.annotations.gz"))
  gff    <- here("01_data/Genomic_files", assemblies[[assembly]])
  if (!all(file.exists(c(eggnog, gff)))) stop("Missing: ", eggnog, " or ", gff, call. = FALSE)
  gene2go <- build_gene2go(eggnog, gff)
  saveRDS(gene2go, here("02_preprocessing/04_go_annotation",
                        paste0("geneID2GO_", assembly, ".rds")))
  message(assembly, ": ", length(gene2go), " genes with GO terms")
}
