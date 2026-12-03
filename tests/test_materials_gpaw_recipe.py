"""Regression tests for the verified GPAW silicon recipe."""
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def test_gpaw_recipe_records_exact_settings_and_external_paw_setup_requirement():
    path = ROOT / "molecular_lab" / "materials" / "data" / "recipes" / "si_gpaw_pbe_scf_smoke.json"
    recipe = json.loads(path.read_text(encoding="utf-8"))
    assert recipe["status"] == "verified_smoke_recipe"
    assert recipe["structure"]["structure_id"] == "silicon-diamond-primitive"
    assert (ROOT / recipe["structure"]["file"]).is_file()
    assert recipe["workflow"]["backend"] == "GPAW"
    assert recipe["workflow"]["verified_version"] == "26.11.0"
    assert recipe["workflow"]["verified_paw_setup_version"] == "1.2.1"
    assert recipe["workflow"]["settings"]["ecut_ev"] == 350
    assert recipe["offline_input_status"].startswith("structure is bundled")
    assert "not bundled" in recipe["offline_input_status"]
    assert recipe["validation"]["result"] == "passed"
    assert recipe["expected_artifacts"]
