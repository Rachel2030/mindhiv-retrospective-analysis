"""Run the full MindHIV retrospective analysis pipeline, in order.

Usage (from the repository root):  python run_all.py
Requires data/mindhiv_deidentified_1.csv (not distributed; see data/README.md).
"""
import runpy
import sys
from pathlib import Path

SRC = Path(__file__).resolve().parent / "src"
sys.path.insert(0, str(SRC))
STEPS = ["01_clean.py", "02_descriptives.py", "03_prevalence_correlates.py", "04_hiv_outcomes.py",
         "05_facility_variation.py", "06_ml_baseline.py"]

for step in STEPS:
    print(f"\n==== {step} ====")
    runpy.run_path(str(SRC / step), run_name="__main__")
print("\nDone. Tables: outputs/tables  ·  Figures: outputs/figures")
