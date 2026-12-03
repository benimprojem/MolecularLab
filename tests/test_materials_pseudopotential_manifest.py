"""Provenance and reproducibility checks for bundled pseudopotential references."""
import json
import re
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def test_silicon_pbe_reference_manifest_is_complete_and_explicitly_not_bundled():
    path = ROOT / "molecular_lab" / "materials" / "data" / "pseudopotentials" / "si_pbe_sssp_1.3.0.json"
    record = json.loads(path.read_text(encoding="utf-8"))

    assert record["format"] == "molecular-lab-pseudopotential-reference/v1"
    assert record["element"] == "Si"
    assert record["exchange_correlation"] == "PBE"
    assert record["pseudopotential_type"] == "ultrasoft"
    assert record["source_license"] == "GPL-2.0-or-later"
    assert record["bundled"] is False
    assert "requires the exact UPF file" in record["offline_status"]
    assert record["file_size_bytes"] == 1_299_382
    assert re.fullmatch(r"[0-9a-f]{64}", record["sha256"])
    assert record["suggested_cutoffs_rydberg"] == {
        "wavefunction": 44,
        "charge_density": 175,
    }
    assert record["verified_smoke_cutoffs_rydberg"] == {
        "wavefunction": 44,
        "charge_density": 176,
    }
