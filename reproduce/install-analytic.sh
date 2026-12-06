#!/usr/bin/env bash
# Create the analytic environment of the paper in ./.venv-paper (Python 3.12).
set -euo pipefail
cd "$(dirname "$0")/.."
PYTHON=${PYTHON:-python3.12}
"$PYTHON" -m venv .venv-paper
.venv-paper/bin/pip install --upgrade pip
.venv-paper/bin/pip install -r reproduce/requirements-analytic.txt
.venv-paper/bin/pip install --no-deps -e .
.venv-paper/bin/python -m pytest -q tests
echo "Activate it with: source .venv-paper/bin/activate"
