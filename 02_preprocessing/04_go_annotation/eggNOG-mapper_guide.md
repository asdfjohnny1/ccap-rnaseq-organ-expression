# GO annotation with eggNOG-mapper

eggNOG-mapper v2.1.13 with the eggNOG v5.0.2 database, run separately on the
proteins of each assembly. Set `PROJECT_ROOT` to your working directory.

## Install

```bash
micromamba create -n eggnog_env -c conda-forge -c bioconda eggnog-mapper=2.1.13 python=3.10
```

```bash
micromamba activate eggnog_env
```

## Database

```bash
DATA_DIR=${PROJECT_ROOT}/GO_Terms/eggNOG-mapper/eggnog_data
mkdir -p "$DATA_DIR"
cd "$DATA_DIR"
for f in eggnog.db.gz eggnog.taxa.tar.gz eggnog_proteins.dmnd.gz; do
    wget "http://eggnog6.embl.de/download/emapperdb-5.0.2/$f"
done
gunzip eggnog.db.gz eggnog_proteins.dmnd.gz
tar -xzf eggnog.taxa.tar.gz
```

## Run

The input for each assembly is its decompressed protein FASTA
(`01_genome_download/`), saved as `medfly_short.faa` or `medfly_long.faa`.

```bash
for g in short long; do
    mkdir -p ${PROJECT_ROOT}/GO_Terms/eggNOG-mapper/medfly_${g}
    emapper.py -i ${PROJECT_ROOT}/GO_Terms/eggNOG-mapper/tmp/medfly_${g}.faa \
        --itype proteins -m diamond --sensmode sensitive --cpu 16 --override \
        --data_dir ${PROJECT_ROOT}/GO_Terms/eggNOG-mapper/eggnog_data \
        --output medfly_${g} --output_dir ${PROJECT_ROOT}/GO_Terms/eggNOG-mapper/medfly_${g}
done
```

## Gene-to-GO lists

The `*.emapper.annotations` files used in the study are in
`01_data/GO_terms/eggNOG-mapper/` (gzipped). From the repository root:

```bash
Rscript 02_preprocessing/04_go_annotation/build_geneID2GO.R
```
