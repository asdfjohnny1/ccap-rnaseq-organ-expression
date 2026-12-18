#!/bin/bash
# Converts the Ccap_2.1 GFF3 to GTF and adds gene_id to records that lack it,
# taken from gene_name, gene, transcript_id or protein_id (first present).
# Output: GCF_000347755.3_genomic.fixed.gtf, used for alignment and counting.
set -euo pipefail

PROJECT_ROOT="/path/to/your/project"   # set this to your project root
GDIR="${PROJECT_ROOT}/Genomes/Short_Read/short_read_ccap21"
GFF="${GDIR}/GCF_000347755.3_genomic.gff"
GTF="${GDIR}/GCF_000347755.3_genomic.gtf"
FIXED="${GDIR}/GCF_000347755.3_genomic.fixed.gtf"

[[ -f "${GFF}.gz" && -s "${GFF}.gz" ]] ||
    { echo "Missing ${GFF}.gz (run 01_genome_download first)" >&2; exit 1; }
[[ -f "$FIXED" && -s "$FIXED" ]] && { echo "$FIXED exists - nothing to do"; exit 0; }

module load gffread/0.12.7

gunzip -c "${GFF}.gz" > "$GFF"
gffread "$GFF" -T -o "$GTF"

awk 'BEGIN{FS=OFS="\t"}
{
    if ($0 ~ /^#/) { print; next }
    attr = $9
    if (attr !~ /gene_id "/) {
        gid = ""
        if (match(attr, /gene_name "[^"]+"/))          gid = substr(attr, RSTART+11, RLENGTH-12)
        else if (match(attr, /gene "[^"]+"/))          gid = substr(attr, RSTART+6, RLENGTH-7)
        else if (match(attr, /transcript_id "[^"]+"/)) gid = substr(attr, RSTART+15, RLENGTH-16)
        else if (match(attr, /protein_id "[^"]+"/))    gid = substr(attr, RSTART+12, RLENGTH-13)
        if (gid != "") {
            $9 = attr
            sub(/[[:space:]]*$/, "", $9)
            if ($9 !~ /;$/) $9 = $9 ";"
            $9 = $9 " gene_id \"" gid "\";"
        }
    }
    print
}' "$GTF" > "${FIXED}.tmp"
mv "${FIXED}.tmp" "$FIXED"
