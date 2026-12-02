"""Validate the bundled desktop UI demo project manifest and structure."""
from pathlib import Path
import sys
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "ui" / "src"))
from molecular_lab_ui.project import Project
from molecular_lab.structures.io import read_crystal_structure

def test_bundled_ui_demo_project_loads():
    project = Project.open(ROOT / "examples" / "ui-demo")
    assert project.name == "Molecular Lab UI Demo"
    assert len(project.structure_files) == 1
    structure = read_crystal_structure(project.structure_files[0])
    assert structure.structure_id == "synthetic-fcc-demo"
    assert len(structure.sites) == 4
