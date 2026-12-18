# Exon and intron counts for the embryo time course

Counts the 27 embryo samples (`embryo_samples.txt`) as exonic and intronic
fragments per gene from the short-read STAR alignments.

| File | Role |
|---|---|
| `01_build_exon_intron_features.R` | builds `exons.saf`, `introns.saf`, `intron_lengths.tsv` from the GTF. Exons are the union across transcripts; introns are the gene span minus the exons of every gene on either strand (unstranded libraries), segments of at least 100 bp |
| `02_featurecounts_exon_intron.slurm` | runs step 1, then `featureCounts` for exons and for introns (`--fracOverlap 1`: fragments wholly inside an intron) |
| `results/` | count tables read by the R analysis |

## Run (HPC)

Create the environment once, from this folder:

```bash
module load mamba
```

```bash
mamba env create -p fc_exon_intron -f environment.yml
```

Set `PROJECT_ROOT` at the top of the slurm script (and `BAM_SUFFIX` if the STAR
output is named differently), then submit:

```bash
mkdir -p log
```

```bash
sbatch 02_featurecounts_exon_intron.slurm
```

Counting steps are skipped when their output in `results/` exists; delete a
table to recount it.
