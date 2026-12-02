"""Project manifest contract and safe structure path resolution."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "ui" / "src"))
import json
import pytest
from molecular_lab.structures.crystal import CrystalSite, CrystalStructure
from molecular_lab.structures.io import write_crystal_structure
from molecular_lab_ui.project import PROJECT_FILE, Project, initialize_project

def sample_structure():
    return CrystalStructure("test-cell",((2.,0.,0.),(0.,2.,0.),(0.,0.,2.)),(CrystalSite("Si1","Si",(0.,0.,0.)),))

def test_initialize_and_open_project(tmp_path):
    initialize_project(tmp_path,"Demo")
    path=write_crystal_structure(sample_structure(),tmp_path/"structures"/"cell.json")
    manifest=tmp_path/PROJECT_FILE
    data=json.loads(manifest.read_text(encoding="utf-8"))
    data["structure_files"]=["structures/cell.json"]
    manifest.write_text(json.dumps(data),encoding="utf-8")
    opened=Project.open(tmp_path)
    assert opened.name=="Demo"
    assert opened.structure_files==(path.resolve(),)

def test_rejects_path_traversal(tmp_path):
    initialize_project(tmp_path)
    manifest=tmp_path/PROJECT_FILE
    data=json.loads(manifest.read_text())
    data["structure_files"]=["../outside.json"]
    manifest.write_text(json.dumps(data))
    with pytest.raises(ValueError,match="escapes project folder"):
        Project.open(tmp_path)

def test_missing_structure_file_fails(tmp_path):
    initialize_project(tmp_path)
    manifest=tmp_path/PROJECT_FILE
    data=json.loads(manifest.read_text())
    data["structure_files"]=["missing.json"]
    manifest.write_text(json.dumps(data))
    with pytest.raises(FileNotFoundError):
        Project.open(tmp_path)

def test_add_external_structure_copies_and_registers(tmp_path):
    project_root = tmp_path / "project"
    project_root.mkdir()
    initialize_project(project_root, "Demo")
    source = write_crystal_structure(sample_structure(), tmp_path / "external" / "cell.json")
    updated = Project.open(project_root).add_structure_file(source)
    assert len(updated.structure_files) == 1
    stored = updated.structure_files[0]
    assert stored.is_relative_to(project_root)
    assert stored.read_text(encoding="utf-8") == source.read_text(encoding="utf-8")
    assert json.loads((project_root / PROJECT_FILE).read_text(encoding="utf-8"))["structure_files"] == ["structures/cell.json"]

def test_add_molecular_json_file(tmp_path):
    from molecular_lab.structures.molecule import MolecularAtom,MolecularStructure
    from molecular_lab.structures.io import write_molecular_structure
    project_root=tmp_path/"project"
    project_root.mkdir()
    initialize_project(project_root,"Molecule demo")
    source=write_molecular_structure(MolecularStructure("H2",(MolecularAtom("H1","H",(0.,0.,0.)),MolecularAtom("H2","H",(0.74,0.,0.)))),tmp_path/"outside"/"h2.json")
    updated=Project.open(project_root).add_structure_file(source)
    assert updated.structure_files[0].name=="h2.json"
