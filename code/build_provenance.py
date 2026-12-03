#!/usr/bin/env python3
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pandas as pd

from common import OUT, PROVENANCE, ROOT, load_config


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def records(frame: pd.DataFrame) -> list[dict]:
    clean = frame.astype(object).where(pd.notna(frame), None)
    return clean.to_dict(orient="records")


def main() -> None:
    config = load_config()
    manifest = json.loads((OUT / "run_manifest.json").read_text(encoding="utf-8"))
    summary = pd.read_csv(OUT / "phenotype_summary.csv")
    pairs = pd.read_csv(OUT / "pairwise_mapping_metrics.csv")
    taxonomy = pd.read_csv(OUT / "disagreement_taxonomy.csv")
    downstream_path = OUT / "downstream_estimates.csv"
    effects_path = OUT / "downstream_pairwise_effects.csv"
    downstream = pd.read_csv(downstream_path) if downstream_path.exists() else pd.DataFrame()
    effects = pd.read_csv(effects_path) if effects_path.exists() else pd.DataFrame()
    sensitivity_path = OUT / "stroke_43310_sensitivity.csv"
    sensitivity = pd.read_csv(sensitivity_path) if sensitivity_path.exists() else pd.DataFrame()

    outputs = [
        path for path in OUT.iterdir()
        if path.is_file()
        and path.name not in {
            "provenance_manifest.json", "provenance_index.csv", "validation_report.json"
        }
    ]
    output_hashes = {path.name: sha256(path) for path in sorted(outputs)}
    phenotype_lookup = {item["id"]: item for item in config["phenotypes"]}
    index_records = []
    for pid, definition in phenotype_lookup.items():
        payload = {
            "schema_version": "1.0.0",
            "artifact_type": "phenotype_mapping_provenance_record",
            "phenotype": definition,
            "frozen_at": config["frozen_at"],
            "design_status": config["design_status"],
            "dataset": {
                "name_version": config["dataset"],
                "unit": config["unit"],
                "n_admissions": manifest["n_admissions"],
                "n_diagnosis_rows": manifest["n_diagnosis_rows"],
            },
            "mapping_versions": config["mapping_versions"],
            "cohort_paths": records(summary[summary.phenotype_id == pid]),
            "pairwise_mapping_metrics": records(
                pairs[(pairs.phenotype_id == pid) & (pairs.stratum == "overall")]
            ),
            "disagreement_taxonomy": records(taxonomy[taxonomy.phenotype_id == pid]),
            "downstream_estimates": records(
                downstream[downstream.phenotype_id == pid]
            ) if not downstream.empty else [],
            "downstream_effects_vs_native": records(
                effects[effects.phenotype_id == pid]
            ) if not effects.empty else [],
            "stroke_43310_sensitivity": records(sensitivity) if pid == "i_stroke" and not sensitivity.empty else [],
            "reproducibility": {
                "entry_point": "run_all.py",
                "bootstrap_seed": manifest["bootstrap_seed"],
                "bootstrap_replicates": manifest["bootstrap_replicates"],
                "input_sha256": manifest["input_sha256"],
                "output_sha256": output_hashes,
            },
        }
        destination = PROVENANCE / f"{pid}.json"
        destination.write_text(
            json.dumps(payload, indent=2, ensure_ascii=False, allow_nan=False),
            encoding="utf-8",
        )
        index_records.append(
            {
                "phenotype_id": pid,
                "phenotype": definition["name"],
                "system": definition["system"],
                "record": str(destination.relative_to(ROOT)),
                "sha256": sha256(destination),
            }
        )

    pd.DataFrame(index_records).to_csv(OUT / "provenance_index.csv", index=False)
    provenance_manifest = {
        "schema_version": "1.0.0",
        "records": len(index_records),
        "record_index": "provenance_index.csv",
        "source_configuration": "phenotypes_ijmi.json",
        "generated_from_same_frozen_configuration_as_cohorts": True,
    }
    (OUT / "provenance_manifest.json").write_text(
        json.dumps(provenance_manifest, indent=2), encoding="utf-8"
    )
    print(f"Wrote {len(index_records)} executable provenance records.")


if __name__ == "__main__":
    main()
