#!/usr/bin/env bash
# HLA and KIR genotypes with T1K.
# T1K does not read CRAM. Reads are extracted as FASTQ from the MHC (chr6) and KIR (chr19) windows
# plus unmapped reads, which is where these genes' reads often land, then genotyped with the
# hla-wgs and kir-wgs presets against IPD references built by t1k-build.pl.
# Missing binary or a failed reference download marks the step not assessed. A genotyping run that
# fails after the references exist stops the pipeline.
set -euo pipefail
source "$(dirname "$0")/env.sh"
W=$WGS/06_pgx/t1k
mkdir -p "$W"
mark() { printf 'status\tnot_assessed\nreason\t%s\n' "$1" > "$W/status.txt"; echo "T1K: $1"; }

T1K_BIN=$(command -v run-t1k || true)
if [ -z "$T1K_BIN" ]; then mark "run-t1k is not on PATH (install it with setup/00_install_tools.sh)"; exit 0; fi
if [ ! -s "$CRAM" ]; then echo "T1K: reads not found at $CRAM" >&2; exit 1; fi

if [ ! -f "$TOOLS/T1K/t1k-build.pl" ]; then
  git clone --depth 1 https://github.com/mourisl/T1K.git "$TOOLS/T1K" || { mark "could not clone T1K to build allele references"; exit 0; }
fi
IDX=$REF_DIR/t1k
mkdir -p "$IDX/hla" "$IDX/kir"
HLA_FA=$IDX/hla/hla_dna_seq.fa
KIR_FA=$IDX/kir/kir_dna_seq.fa
if [ ! -s "$HLA_FA" ]; then
  perl "$TOOLS/T1K/t1k-build.pl" -o "$IDX/hla" --prefix hla --download IPD-IMGT/HLA || { mark "IPD-IMGT/HLA reference build failed"; exit 0; }
fi
if [ ! -s "$KIR_FA" ]; then
  perl "$TOOLS/T1K/t1k-build.pl" -o "$IDX/kir" --prefix kir --download IPD-KIR || { mark "IPD-KIR reference build failed"; exit 0; }
fi

extract_fq() {
  local name=$1 region=$2
  samtools view -@ "$THREADS" -T "$REF" -b -o "$W/${name}.region.bam" "$CRAM" "$region"
  if [ ! -s "$W/unmapped.bam" ]; then
    samtools view -@ "$THREADS" -T "$REF" -b -f 4 -o "$W/unmapped.bam" "$CRAM"
  fi
  samtools merge -f -@ "$THREADS" "$W/${name}.bam" "$W/${name}.region.bam" "$W/unmapped.bam"
  samtools fastq -@ "$THREADS" -n -1 "$W/${name}_R1.fq" -2 "$W/${name}_R2.fq" -0 /dev/null -s /dev/null "$W/${name}.bam"
}

extract_fq hla 6:28000000-34000000
extract_fq kir 19:54000000-56000000
rm -f "$W/status.txt"
run-t1k -1 "$W/hla_R1.fq" -2 "$W/hla_R2.fq" --preset hla-wgs -f "$HLA_FA" -o hla --od "$W" -t "$THREADS"
run-t1k -1 "$W/kir_R1.fq" -2 "$W/kir_R2.fq" --preset kir-wgs -f "$KIR_FA" -o kir --od "$W" -t "$THREADS"
[ -s "$W/hla_genotype.tsv" ] && [ -s "$W/kir_genotype.tsv" ]
echo "T1K wrote $W/hla_genotype.tsv and $W/kir_genotype.tsv"
