#!/usr/bin/env python3
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

from common import MAPS, MIMIC


ROOT = Path(__file__).resolve().parent


def run(script: str) -> None:
    print(f"\n=== {script} ===", flush=True)
    subprocess.run([sys.executable, str(ROOT / script)], cwd=ROOT, check=True)


def run_stroke_sensitivity() -> None:
    print("\n=== run_stroke_43310_sensitivity.py ===", flush=True)
    subprocess.run(
        [
            sys.executable,
            str(ROOT / "run_stroke_43310_sensitivity.py"),
            "--diagnoses", str(MIMIC / "hosp/diagnoses_icd.csv.gz"),
            "--gem", str(MAPS / "icd9toicd10cmgem.csv"),
            "--phecode", str(MAPS / "phecodeX_unrolled_ICD_CM.csv"),
            "--phenotypes", str(ROOT / "phenotypes_ijmi.json"),
            "--out", str(ROOT / "results"),
        ],
        cwd=ROOT,
        check=True,
    )


if __name__ == "__main__":
    run("run_mapping_panel.py")
    run_stroke_sensitivity()
    for item in (
        "run_downstream.py",
        "run_taxonomy.py",
        "summarize_results.py",
        "build_provenance.py",
        "validate_results.py",
    ):
        run(item)
