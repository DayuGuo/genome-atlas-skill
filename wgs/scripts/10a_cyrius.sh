#!/usr/bin/env bash
# CYP2D6 star alleles with Cyrius. CRAM is accepted when the GRCh37 fasta is passed as --reference.
# If Cyrius itself is not installed, write a not-assessed marker and continue. A Cyrius run that
# starts and then fails stops the pipeline: do not invent a diplotype.
set -euo pipefail
source "$(dirname "$0")/env.sh"
W=$WGS/06_pgx/cyrius
mkdir -p "$W"
mark() { printf 'status\tnot_assessed\nreason\t%s\n' "$1" > "$W/status.txt"; echo "Cyrius: $1"; }

PY=${TOOLS}/env/bin/python
[ -x "$PY" ] || PY=$(command -v python3)
CALLER=${CYRIUS:-$TOOLS/Cyrius}/star_caller.py
if [ ! -f "$CALLER" ]; then mark "star_caller.py is not installed under tools/Cyrius"; exit 0; fi
if [ ! -s "$CRAM" ]; then echo "Cyrius: reads not found at $CRAM" >&2; exit 1; fi

abs=$(python3 -c 'import os,sys; print(os.path.realpath(sys.argv[1]))' "$CRAM")
printf '%s\n' "$abs" > "$W/manifest.txt"
rm -f "$W/status.txt"
if ! "$PY" "$CALLER" --manifest "$W/manifest.txt" --genome 37 --prefix target --outDir "$W" --threads "$THREADS" --reference "$REF"; then
  echo "Cyrius failed; see $W" >&2
  exit 1
fi
if [ ! -s "$W/target.tsv" ]; then mark "Cyrius finished without target.tsv"; exit 0; fi
echo "Cyrius wrote $W/target.tsv"
