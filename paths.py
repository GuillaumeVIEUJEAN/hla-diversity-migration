"""Folder layout, resolved from this file so the scripts run from anywhere."""

from pathlib import Path

ROOT = Path(__file__).resolve().parent
DATA_DIR = ROOT / "data"       # downloaded and intermediate tables
OUTPUT_DIR = ROOT / "output"   # figures, result tables, the animation

for _d in (DATA_DIR, OUTPUT_DIR):
    _d.mkdir(exist_ok=True)
