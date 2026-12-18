# Preprocessing

From raw reads to the count tables and GO annotation used by `../03_analysis/`.
Run the HPC (SLURM) steps in order. Set `PROJECT_ROOT` (or
`/path/to/your/project`) in each script and config first.

| Step | Contents | Output |
|---|---|---|
| `01_genome_download/` | downloads the Ccap_2.1 (GCF_000347755.3) and EGII-3.2.1 (GCA_905071925.1) assemblies, annotations and proteins | `Genomes/` |
| `02_nfcore_rnaseq/` | GTF preparation, nf-core/rnaseq v3.23.0 launch scripts and configs | gene counts and TPM |
| `03_gene_id_crosswalk_rbh/` | reciprocal-best-hit gene mapping between the two assemblies (DIAMOND, gffread) | `results/gene_mapping_rbh_filtered_short_long.tsv` |
| `04_go_annotation/` | eggNOG-mapper annotation and gene-to-GO lists | `geneID2GO_{short,long}.rds` |
| `05_results_summary/` | merged gene counts and TPM from step 02 | input to the R analysis |
| `06_intron_exon_counts/` | exon and intron counts of the embryo samples | `results/` |

## nf-core/rnaseq

Raw reads are in the European Nucleotide Archive, study
[PRJEB124423](https://www.ebi.ac.uk/ena/browser/view/PRJEB124423). The launch
scripts expect one folder per sample under
`${PROJECT_ROOT}/Bulk_RNA/raw_data/D:X204SC22083995-Z01-F001/01.RawData/`,
holding `<sample>_1.fq.gz` and `<sample>_2.fq.gz`, and build the sample sheet
from it (`samplesheet.csv` lists the 57 samples; all unstranded).

1. Prepare the short-read GTF (the long-read GTF is used as downloaded):

```bash
bash make_short_read_gtf.sh
```

2. Copy `configs/rnaseq_slurm_{short,long}_genome.config` to
   `${PROJECT_ROOT}/Bulk_RNA/data/`.
3. Submit the launch scripts from `${PROJECT_ROOT}/Bulk_RNA` with `log/`
   present:

```bash
sbatch nf_core_short_read_genome_RNA_seq.sh
```

```bash
sbatch nf_core_long_read_genome_RNA_seq.sh
```

The files used here are
`star_salmon/salmon.merged.gene_{counts,tpm}.tsv`.
