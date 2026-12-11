#!/usr/bin/env bash
# plink2 publishes no aarch64 binary. Build it against OpenBLAS from conda-forge.
# x86_64: setup/00_install_tools.sh downloads a binary; you do not need this script there.
# Run from anywhere: paths come from scripts/env.sh (work/tools/plink2).
set -euo pipefail
cd "$(dirname "$0")/.."
source scripts/env.sh
mkdir -p "$TOOLS"
cd "$TOOLS"
MAMBA=${MAMBA:-$(command -v mamba || command -v micromamba || command -v conda)}
[ -n "${MAMBA:-}" ] || { echo "need mamba, micromamba, or conda on PATH" >&2; exit 1; }
"$MAMBA" create -y -p ./blas -c conda-forge openblas liblapack
[ -d plink-ng ] || git clone --depth 1 https://github.com/chrchang/plink-ng.git
cd plink-ng/2.0
B="$TOOLS/blas"
make -j"$(nproc)" \
  CXXFLAGS="-O2 -std=c++14 -I$B/include -DNDEBUG" \
  CFLAGS="-O2 -I$B/include -DNDEBUG" \
  BLASFLAGS64="-L$B/lib -lopenblas -llapack -Wl,-rpath,$B/lib"
cp bin/plink2 "$TOOLS/plink2"
chmod +x "$TOOLS/plink2"
"$TOOLS/plink2" --version
