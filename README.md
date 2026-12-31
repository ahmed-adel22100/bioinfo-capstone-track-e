# Bioinformatics Capstone: Differential Expression & Pathway Enrichment (Track E)

A reproducible, CPU-only Linux/WSL workflow for quality control, differential expression analysis, functional enrichment (`gseapy`), visualization, and automated validation on processed omics expression data.

## Requirements
- Linux or WSL2 (Ubuntu recommended)
- Python 3.9+
- 8 GB RAM (CPU-only, no GPU required)

## Installation
```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt