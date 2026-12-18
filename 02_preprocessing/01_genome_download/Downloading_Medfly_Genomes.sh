#!/usr/bin/env bash
# Downloads the short-read (Ccap_2.1, RefSeq) and long-read (EGII-3.2.1,
# GenBank) assemblies, annotations and proteins. Files are left gzipped.
set -euo pipefail

PROJECT_ROOT="/path/to/your/project"   # set this to your project root
NCBI="https://ftp.ncbi.nlm.nih.gov/genomes/all"

# fetch <url> <destination>: skips files that already exist and are non-empty
fetch() {
    [[ -f "$2" && -s "$2" ]] || wget -O "$2" "$1"
}

# ---- Short-read assembly: GCF_000347755.3 -----------------------------------
DIR="${PROJECT_ROOT}/Genomes/Short_Read/short_read_ccap21"
URL="${NCBI}/GCF/000/347/755/GCF_000347755.3_Ccap_2.1/GCF_000347755.3_Ccap_2.1"
mkdir -p "$DIR"
fetch "${URL}_genomic.fna.gz" "${DIR}/GCF_000347755.3_genomic.fna.gz"
fetch "${URL}_genomic.gff.gz" "${DIR}/GCF_000347755.3_genomic.gff.gz"
fetch "${URL}_protein.faa.gz" "${DIR}/GCF_000347755.3_protein.faa.gz"

# ---- Long-read assembly: GCA_905071925.1 ------------------------------------
DIR="${PROJECT_ROOT}/Genomes/Long_Read/long_read_egii321"
URL="${NCBI}/GCA/905/071/925/GCA_905071925.1_EGII-3.2.1/GCA_905071925.1_EGII-3.2.1"
mkdir -p "$DIR"
fetch "${URL}_genomic.fna.gz" "${DIR}/GCA_905071925.1_genomic.fna.gz"
fetch "${URL}_genomic.gtf.gz" "${DIR}/GCA_905071925.1_genomic.gtf.gz"
fetch "${URL}_genomic.gff.gz" "${DIR}/GCA_905071925.1_EGII-3.2.1_genomic.gff.gz"
fetch "${URL}_protein.faa.gz" "${DIR}/GCA_905071925.1_EGII-3.2.1_protein.faa.gz"

echo "Download complete."
