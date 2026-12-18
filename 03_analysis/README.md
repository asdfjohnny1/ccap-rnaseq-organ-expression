# R analysis

```bash
bash 03_analysis/run_pipeline.sh
```

Run from the repository root. Scripts run in numerical order and can be run one
at a time with `Rscript 03_analysis/scripts/<script>.R` once the scripts they
read from have run. Each writes its tables to `04_results/<script name>/` and
its manuscript figures to `04_results/figures/`.

| Script | Analysis | Figures and tables | Reads results of |
|---|---|---|---|
| `01_mzt` | embryo differential expression, modules, GO | Figures 2, S9, S11-S13 | |
| `02_mzt_intron_exon` | exonic and intronic change | Figure 3 | |
| `03_mzt_library_composition` | library composition, normalisation, similarity to adult tissues | Figure S10 | |
| `04_sexual_dimorphism` | sex and ovary-region contrasts, GO | Figures 4, S14-S16 | |
| `05_sex_biased_overlap` | sex-biased genes shared between germline and soma | Figure S17 | 04 |
| `06_postmating` | mated against virgin females, ovary against abdomen | Figures 5, S19 | |
| `07_postmating_immune` | immune gene-set tests | Figure S18 | 06 |
| `08_maleness` | male tissue contrasts | Figures 6, S20 | 04 |
| `09_mzt_robustness` | robustness of intronic signal, ovary and maternal gene overlap | text | 01, 02, 04 |
| `10_tissue_landscapes` | expression classes, breadth, private and constitutive genes, housekeeping orthologues | Figures S4, S7 | |
| `11_tissue_go` | GO of tissue-private and highly expressed genes | Figures S5, S8 | 10 |
| `12_housekeeping_tests` | housekeeping orthologue tests | Figure S6 | 10 |
| `13_global_atlas` | expressed genes, expression heatmap, PCA, tissue correlation | Figures 1, S1, S2 | 10, 11 |
| `14_tau_specificity` | tissue-specificity index | Figure S3 | |
| `15_de_counts_table` | differential expression counts | Table 1 | 01, 04, 06, 08 |
| `16_assembly_comparison` | short-read against long-read assembly, gene pair by gene pair | tables | 01, 04, 06, 08 |

`R/setup.R` holds the thresholds (tested genes: at least 10 counts in at least 2
samples; differential: FDR < 0.05 and |log2 fold change| > 1) and shared
functions; `R/load_data.R` reads the inputs; `R/housekeeping_symbols.R` is the
reference gene list for the housekeeping orthologues.

## Notes

- The experiment 2 abdomen libraries (`RN34`-`RN36`) are contaminated and
  excluded.
- The Gaussian mixture that assigns expression classes starts from a random
  subset of genes. `10_tissue_landscapes` uses the assignments in
  `01_data/expression_classes.tsv`, which are those behind the manuscript;
  delete that file to refit with seed 1.
- The assembly comparison uses reciprocal-best-hit gene pairs, so genes without
  a one-to-one partner are not compared.
- topGO p-values (`weight01`, Fisher's exact test) are not corrected for
  multiple testing.

## Software

R 4.5.3 with:

| Package | Version | Package | Version |
|---|---|---|---|
| edgeR | 4.8.2 | tidyverse | 2.0.0 |
| limma | 3.66.0 | ggplot2 | 4.0.3 |
| topGO | 2.62.0 | patchwork | 1.3.2 |
| GO.db | 3.22.0 | ggrepel | 0.9.8 |
| AnnotationDbi | 1.72.0 | ggdist | 3.3.3 |
| ComplexHeatmap | 2.26.1 | tidytext | 0.4.3 |
| circlize | 0.4.18 | here | 1.0.2 |
| matrixStats | 1.5.0 | mclust | 6.1.3 |

```r
install.packages(c("BiocManager", "tidyverse", "here", "matrixStats", "mclust",
                   "circlize", "ggrepel", "ggdist", "patchwork", "tidytext"))
BiocManager::install(c("edgeR", "limma", "topGO", "GO.db", "AnnotationDbi",
                       "ComplexHeatmap"))
```
