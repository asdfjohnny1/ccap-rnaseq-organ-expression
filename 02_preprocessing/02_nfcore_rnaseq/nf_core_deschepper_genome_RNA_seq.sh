#!/bin/bash
# nf-core/rnaseq on the Deschepper 2024 assembly (Zenodo record 13928607).
#
# Edits to the genome files; the downloaded originals are kept:
#   FASTA: "/" characters at the ends of sequence lines are removed, because RSEM
#          stops on them. No bases, Ns or coordinates change. Section 3 does this
#          and writes Ccapitata_DDBJ_100Ngaps.clean.fa.
#   GFF:   scaffold names are changed from Scaffold_* to ScaffoldCc_* to match the
#          FASTA (Ccapitata_DDBJ_100Ngaps.name_fixed.gff, made beforehand).
#SBATCH --job-name=nfcore_rnaseq
#SBATCH -o /gpfs/home/jah14xyu/Postdoc/Bulk_RNA/log/RNAseq_nfcore_%j.out
#SBATCH -e /gpfs/home/jah14xyu/Postdoc/Bulk_RNA/log/RNAseq_nfcore_%j.err
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=20G
#SBATCH --time=7-00:00:00
#SBATCH --mail-type=ALL
#SBATCH --mail-user=jah14xyu@uea.ac.uk

set -euo pipefail

########################################
# 1) LOAD MODULES
########################################
module purge
module load nextflow
module load apptainer/1.4.0-rc.1
module load python/anaconda/2023.07/3.11

########################################
# 2) PATHS
########################################
PROJECT_DIR="/gpfs/home/jah14xyu/Postdoc/Bulk_RNA"
RAW_DIR="${PROJECT_DIR}/raw_data/D:X204SC22083995-Z01-F001/01.RawData"
DATA_DIR="${PROJECT_DIR}/data"
LOG_DIR="${PROJECT_DIR}/log"
WORK_DIR="${PROJECT_DIR}/nextflow_work"
RESULTS_DIR="${PROJECT_DIR}/results/results_deschepper_genome"

SAMPLESHEET="${DATA_DIR}/samplesheet.csv"
CONFIG="${PROJECT_DIR}/data/rnaseq_slurm_deschepper_genome.config"

GENOME_DIR="/gpfs/home/jah14xyu/Postdoc/Genomes/Deschepper_2024"
FASTA="${GENOME_DIR}/Ccapitata_DDBJ_100Ngaps.fa"
CLEAN_FASTA="${GENOME_DIR}/Ccapitata_DDBJ_100Ngaps.clean.fa"
GFF="${GENOME_DIR}/Ccapitata_DDBJ_100Ngaps.name_fixed.gff"

STRANDEDNESS="unstranded"

mkdir -p "${DATA_DIR}" "${LOG_DIR}" "${WORK_DIR}" "${RESULTS_DIR}"
mkdir -p "${PROJECT_DIR}/apptainer_cache" "${PROJECT_DIR}/tmp"

########################################
# 3) CLEAN THE GENOME FASTA IF NEEDED
########################################
for f in "${FASTA}" "${GFF}"; do
    [[ -f "${f}" && -s "${f}" ]] || { echo "ERROR: missing ${f}" >&2; exit 1; }
done

# True if any sequence line contains "/"
has_slash() { awk '!/^>/ && /\// { found = 1; exit } END { exit !found }' "$1"; }

if has_slash "${FASTA}"; then
    if [[ ! ( -f "${CLEAN_FASTA}" && -s "${CLEAN_FASTA}" ) ]]; then
        echo "Found / in ${FASTA}, writing ${CLEAN_FASTA}"
        sed -e '/^>/!s#/*$##' -e '/^$/d' "${FASTA}" > "${CLEAN_FASTA}.tmp"
        mv "${CLEAN_FASTA}.tmp" "${CLEAN_FASTA}"
    fi
    # A "/" inside a sequence is not removed, as that would shift the GFF coordinates
    if has_slash "${CLEAN_FASTA}"; then
        echo "ERROR: / found inside a sequence in ${CLEAN_FASTA}" >&2
        exit 1
    fi
    FASTA="${CLEAN_FASTA}"
fi
echo "Genome FASTA: ${FASTA}"

########################################
# 4) NEXTFLOW / APPTAINER CACHE LOCATIONS
########################################
export NXF_HOME="${PROJECT_DIR}/.nextflow"
export NXF_WORK="${WORK_DIR}"
export NXF_APPTAINER_CACHEDIR="${PROJECT_DIR}/apptainer_cache"
export APPTAINER_CACHEDIR="${PROJECT_DIR}/apptainer_cache"
export NXF_TEMP="${PROJECT_DIR}/tmp"
export TMPDIR="${PROJECT_DIR}/tmp"

########################################
# 5) BUILD SAMPLE SHEET
########################################
echo "sample,fastq_1,fastq_2,strandedness" > "${SAMPLESHEET}"

find "${RAW_DIR}" -mindepth 1 -maxdepth 1 -type d -name 'RN*' | sort | while read -r sample_dir; do
    sample=$(basename "${sample_dir}")

    r1="${sample_dir}/${sample}_1.fq.gz"
    r2="${sample_dir}/${sample}_2.fq.gz"

    if [[ ! -f "${r1}" ]]; then
        r1="${sample_dir}/${sample}_1.fastq.gz"
    fi
    if [[ ! -f "${r2}" ]]; then
        r2="${sample_dir}/${sample}_2.fastq.gz"
    fi

    if [[ ! -f "${r1}" ]]; then
        echo "ERROR: R1 not found for sample ${sample}" >&2
        exit 1
    fi
    if [[ ! -f "${r2}" ]]; then
        echo "ERROR: R2 not found for sample ${sample}" >&2
        exit 1
    fi

    r1_abs=$(readlink -f "${r1}")
    r2_abs=$(readlink -f "${r2}")

    echo "${sample},${r1_abs},${r2_abs},${STRANDEDNESS}" >> "${SAMPLESHEET}"
done

echo "Built samplesheet:"
cat "${SAMPLESHEET}"

########################################
# 6) RUN NF-CORE/RNASEQ
########################################
cd "${PROJECT_DIR}"

nextflow run nf-core/rnaseq \
    -r 3.23.0 \
    -profile apptainer \
    -c "${CONFIG}" \
    --input "${SAMPLESHEET}" \
    --fasta "${FASTA}" \
    --gff "${GFF}" \
    --outdir /gpfs/home/jah14xyu/Postdoc/Bulk_RNA/results/results_deschepper_genome \
    --email jah14xyu@uea.ac.uk \
    --save_reference \
    -resume
