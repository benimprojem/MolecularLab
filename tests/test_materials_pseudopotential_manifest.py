"""Provenance and reproducibility checks for bundled pseudopotential references."""
import json
import re
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def test_silicon_pbe_reference_manifest_is_complete_and_bundled():
    path = ROOT / "molecular_lab" / "materials" / "data" / "pseudopotentials" / "si_pbe_sssp_1.3.0.json"
    record = json.loads(path.read_text(encoding="utf-8"))

    assert record["format"] == "molecular-lab-pseudopotential-reference/v1"
    assert record["element"] == "Si"
    assert record["exchange_correlation"] == "PBE"
    assert record["pseudopotential_type"] == "ultrasoft"
    assert record["source_license"] == "GPL-2.0-or-later"
    assert record["bundled"] is True
    assert "without network access" in record["offline_status"]
    pseudo_path = ROOT / record["local_path"]
    license_path = ROOT / record["license_file"]
    assert pseudo_path.is_file()
    assert license_path.is_file()
    import hashlib
    raw = pseudo_path.read_bytes()
    assert len(raw) == record["file_size_bytes"]
    assert hashlib.sha256(raw).hexdigest() == record["sha256"]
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



def test_verified_silicon_qe_recipe_links_bundled_structure_and_pseudopotential():
    recipe_path = ROOT / "molecular_lab" / "materials" / "data" / "recipes" / "si_qe_pbe_fatbands_smoke.json"
    recipe = json.loads(recipe_path.read_text(encoding="utf-8"))
    assert recipe["format"] == "molecular-lab-calculation-recipe/v1"
    assert recipe["status"] == "verified_smoke_recipe"
    assert (ROOT / recipe["structure"]["file"]).is_file()
    assert (ROOT / recipe["pseudopotential"]["file"]).is_file()
    assert recipe["offline_input_status"].startswith("complete")
    assert recipe["workflow"]["verified_version"] == "7.6"
    assert recipe["workflow"]["qe_band_overlap_tracking"] is False
    assert recipe["workflow"]["character_tracking"]["advisory_only"] is True
    assert recipe["validation"]["result"] == "passed"
    assert any("fatband-character-tracking.json" in item for item in recipe["expected_artifacts"])
    assert recipe["expected_artifacts"]
