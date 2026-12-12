#!/usr/bin/env bash
# SMN1/SMN2 copy number. Depth across these genes is not a copy-number call: the two genes are nearly identical.
# CRAM is accepted when the GRCh37 fasta is passed as --reference.
set -euo pipefail
source "$(dirname "$0")/env.sh"
W=$WGS/08_sv/smn
mkdir -p "$W"
mark() { printf 'status\tnot_assessed\nreason\t%s\n' "$1" > "$W/status.txt"; echo "SMN: $1"; }

PY=${TOOLS}/env/bin/python
[ -x "$PY" ] || PY=$(command -v python3)
CALLER=${SMN_CALLER:-$TOOLS/SMNCopyNumberCaller}/smn_caller.py
if [ ! -f "$CALLER" ]; then mark "smn_caller.py is not installed under tools/SMNCopyNumberCaller"; exit 0; fi
if [ ! -s "$CRAM" ]; then echo "SMN: reads not found at $CRAM" >&2; exit 1; fi

abs=$(python3 -c 'import os,sys; print(os.path.realpath(sys.argv[1]))' "$CRAM")
printf '%s\n' "$abs" > "$W/manifest.txt"
rm -f "$W/status.txt"
if ! "$PY" "$CALLER" --manifest "$W/manifest.txt" --genome 37 --prefix target --outDir "$W" --threads "$THREADS" --reference "$REF"; then
  echo "SMNCopyNumberCaller failed; see $W" >&2
  exit 1
fi
if [ ! -s "$W/target.tsv" ]; then mark "SMNCopyNumberCaller finished without target.tsv"; exit 0; fi
echo "SMNCopyNumberCaller wrote $W/target.tsv"
