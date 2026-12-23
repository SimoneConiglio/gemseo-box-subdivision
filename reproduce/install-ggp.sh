#!/usr/bin/env bash
# Create the conda environment of the cantilever runs and clone the GGP code.
#
# Usage: reproduce/install-ggp.sh [directory of the GGP clone]
# Requires conda, mamba or micromamba. The environment of the runs of the paper
# is recorded in reproduce/ggp-pip-freeze.txt, whose packages this script
# installs at their versions.
set -euo pipefail
cd "$(dirname "$0")/.."
HERE=$(pwd)
GGP_DIR=${1:-../generalized_geometry_projection}
GGP_COMMIT=c03c4c9814caa0f0e0f6cc86912baa9d3e1a4907  # preset short_cantilever_mna
CONDA=$(command -v micromamba || command -v mamba || command -v conda)
if [ ! -d "$GGP_DIR" ]; then
  git clone https://github.com/SimoneConiglio/generalized_geometry_projection.git "$GGP_DIR"
fi
git -C "$GGP_DIR" fetch origin "$GGP_COMMIT"
git -C "$GGP_DIR" checkout "$GGP_COMMIT"
# The three tools spell the creation from a file differently; an existing
# environment is kept, so that the script can be run again.
if ! "$CONDA" env list | grep -qE '(^|[[:space:]/])ggp-paper([[:space:]]|$)'; then
  case "$(basename "$CONDA")" in
    micromamba) "$CONDA" create -y -n ggp-paper -f "$GGP_DIR/environment.yml" ;;
    *) "$CONDA" env create -n ggp-paper -f "$GGP_DIR/environment.yml" ;;
  esac
fi
RUN="$CONDA run -n ggp-paper"
# The packages of the runs, at their versions, over those of conda: the wheel of
# NumPy, with its own BLAS, changes the designs at the twelfth digit, which the
# master amplifies into other boxes.
# The OpenTURNS of conda, which pip cannot uninstall, would be mixed with its
# wheel and break its import.
"$CONDA" remove -y -n ggp-paper --force openturns || true
grep '==' reproduce/ggp-pip-freeze.txt > "${TMPDIR:-/tmp}/ggp-pins.txt"
$RUN pip install --no-deps --ignore-installed -r "${TMPDIR:-/tmp}/ggp-pins.txt"
$RUN pip install --no-deps -e "$GGP_DIR" -e "$HERE"
echo "Run the cantilever with: $CONDA activate ggp-paper && reproduce/cantilever.sh $GGP_DIR"
