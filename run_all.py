"""
run_all.py — End-to-End Reproducible Pipeline Orchestrator
Runs all 5 computational discovery modules in sequence:
  01: Real RCSB PDB 3D structure & pocket contact / resistance / PROTAC exit-vector analysis
  02: Live ClinicalTrials.gov v2 & Europe PMC research-gap ("white-space") mining
  03: Live PubChem PUG-REST ADMET & 4-modality candidate molecule screening
  04: N=10,000 Monte Carlo multi-criteria probabilistic feasibility engine
  05: Vector SVG scientific figure generation + Turkish & English research dossiers
"""

import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SCRIPTS = [
    "scripts/01_structural_pocket_analysis.py",
    "scripts/02_clinical_literature_whitespace.py",
    "scripts/03_candidate_admet_screening.py",
    "scripts/04_monte_carlo_feasibility.py",
    "scripts/05_generate_figures_and_reports.py",
]


def main():
    for rel in SCRIPTS:
        script_path = ROOT / rel
        print(f"\n{'=' * 72}\nRunning {rel}\n{'=' * 72}")
        res = subprocess.run([sys.executable, str(script_path)], cwd=str(ROOT))
        if res.returncode != 0:
            sys.exit(res.returncode)
    print("\nALL 5 PIPELINE STAGES COMPLETED SUCCESSFULLY!")


if __name__ == "__main__":
    main()
