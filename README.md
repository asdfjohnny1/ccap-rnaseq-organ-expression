# *Ceratitis capitata* transcriptome atlas

Code and results for a bulk RNA-seq atlas of the medfly: five adult tissues
(testes, male accessory glands, male and female abdomen, distal and proximal
ovary; virgin and mated females) and an embryonic series from the unfertilised
egg to 24 h after oviposition.

Raw reads: European Nucleotide Archive, study
[PRJEB124423](https://www.ebi.ac.uk/ena/browser/view/PRJEB124423).

## Layout

| Folder | Contents |
|---|---|
| `01_data/` | sample sheet, genome annotations, eggNOG-mapper output, tissue expression classes |
| `02_preprocessing/` | reads to counts and GO annotation (HPC); see its [README](02_preprocessing/README.md) |
| `03_analysis/` | R analysis; see its [README](03_analysis/README.md) |
| `04_results/` | tables from each analysis script, and the figures in `figures/` |

## Reproducing the results

The count tables are included, so the R analysis runs without the HPC steps.
From the repository root:

```bash
bash 03_analysis/run_pipeline.sh
```

## Reference genomes

| Assembly | Accession | Use |
|---|---|---|
| Ccap_2.1 (short-read) | `GCF_000347755.3` | all results and interpretation |
| EGII-3.2.1 (long-read) | `GCA_905071925.1` | differential expression cross-check |
