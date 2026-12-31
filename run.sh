#!/usr/bin/env bash
set -euo pipefail

if [ ! -d ".venv" ]; then
  python3 -m venv .venv
fi
source .venv/bin/activate
pip install -q pandas numpy scipy matplotlib seaborn gseapy pytest

python3 scripts/01_fetch_and_qc.py
python3 scripts/02_de_and_enrich.py
python3 scripts/03_visualize.py
pytest -v tests/test_pipeline.py
