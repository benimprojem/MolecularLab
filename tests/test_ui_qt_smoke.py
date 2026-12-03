"""Headless Qt/OpenGL integration smoke test; skipped in core-only environments."""
from pathlib import Path
import sys
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "ui" / "src"))
pytest.importorskip("PySide6")
pytest.importorskip("fastmolwidget")

from PySide6.QtWidgets import QApplication
from molecular_lab.structures.crystal import CrystalSite, CrystalStructure
from molecular_lab.structures.molecule import MolecularAtom, MolecularBond, MolecularStructure
from molecular_lab.calculations.dft_settings import DFTTask, DFTOutput
from molecular_lab_ui.widgets.structure_viewer import StructureViewer
from molecular_lab_ui.widgets.calculation_setup import CalculationSetupPanel
from molecular_lab_ui.main_window import MainWindow
from molecular_lab_ui.project import Project
from molecular_lab.jobs import CalculationJob,JobStore

def test_qt_structure_viewer_creates_and_renders_3d_widget(tmp_path, monkeypatch):
    app = QApplication.instance() or QApplication([])
    structure = CrystalStructure(
        "ui-smoke",
        ((4.0,0.0,0.0),(0.0,4.0,0.0),(0.0,0.0,4.0)),
        (
            CrystalSite("C0","C",(0.0,0.0,0.0)),
            CrystalSite("C1","C",(0.0,0.5,0.5)),
            CrystalSite("C2","C",(0.5,0.0,0.5)),
            CrystalSite("C3","C",(0.5,0.5,0.0)),
        ),
    )
    viewer = StructureViewer()
    viewer.resize(800, 600)
    viewer.set_structure(structure)
    viewer.show()
    app.processEvents()
    assert viewer._render_widget is not None
    assert viewer.table.rowCount() == 4
    assert viewer._render_widget.isValid(), "OpenGL widget did not create a valid context"
    assert not viewer._render_widget.grab().isNull(), "3D widget did not produce a frame"
    molecule = MolecularStructure(
        "water-demo",
        (MolecularAtom("O1","O",(0.0,0.0,0.0)), MolecularAtom("H1","H",(0.96,0.0,0.0)), MolecularAtom("H2","H",(-0.24,0.93,0.0))),
        (MolecularBond("O1","H1"), MolecularBond("O1","H2")),
    )
    viewer.set_structure(molecule)
    app.processEvents()
    assert viewer.table.rowCount() == 3
    assert viewer._render_widget.isValid()
    setup = CalculationSetupPanel()
    setup.set_structure(structure)
    setup.backend.setCurrentIndex(setup.backend.findData("gpaw"))
    setup.xc.setText("PBE")
    setup.cutoff.setText("400")
    settings = setup.build_settings()
    gpaw_preview = setup.preview_backend_input()
    assert gpaw_preview is not None and "xc" in gpaw_preview
    assert settings.task.value == "scf"
    assert settings.energy_cutoff.value_ev == 400.0

    setup.backend.setCurrentIndex(setup.backend.findData("qe"))
    setup.task.setCurrentIndex(setup.task.findData(DFTTask.BANDS.value))
    setup.pseudo_table.item(0,1).setText("C.upf")
    setup.pseudo_table.item(0,2).setText("PBE")
    setup.pseudo_table.item(0,3).setText("local test file")
    setup.band_path.setPlainText("G 0 0 0 20\nX 0.5 0 0 0")
    bands = setup.build_settings()
    assert bands.band_path.sample_count == 21
    assert bands.requested_outputs == (DFTOutput.BAND_STRUCTURE,)
    bands_preview = setup.preview_backend_input()
    assert bands_preview is not None, setup.preview.toPlainText()
    assert "&BANDS" in bands_preview

    setup.task.setCurrentIndex(setup.task.findData(DFTTask.DOS.value))
    setup.dos_min.setText("-10")
    setup.dos_max.setText("10")
    setup.projected_dos.setChecked(True)
    dos = setup.build_settings()
    assert dos.dos.energy_min_ev == -10.0
    assert DFTOutput.PROJECTED_DOS in dos.requested_outputs
    dos_preview = setup.preview_backend_input()
    assert dos_preview is not None, setup.preview.toPlainText()
    assert "&DOS" in dos_preview and "&PROJWFC" in dos_preview
    pseudo_root=tmp_path/"pseudo"
    pseudo_root.mkdir()
    (pseudo_root/"C.upf").write_text("synthetic placeholder; input preview only",encoding="utf-8")
    setup.working_directory.setText(str(tmp_path/"calculation"))
    setup.pseudo_directory.setText(str(pseudo_root))
    monkeypatch.setattr("molecular_lab_ui.widgets.calculation_setup.shutil.which",lambda executable: "/fake/bin/"+executable)
    assert setup.preflight(), setup.preview.toPlainText()
    assert "no directories were created" in setup.preview.toPlainText()
    monkeypatch.setattr("molecular_lab_ui.widgets.calculation_setup.shutil.which",lambda executable: None)
    assert not setup.preflight()
    assert "Required executable not found" in setup.preview.toPlainText()
    viewer.close()

def test_main_window_routes_molecular_project_structure_to_viewer(tmp_path):
    from molecular_lab.structures.io import write_molecular_structure
    molecule = MolecularStructure(
        "h2",
        (MolecularAtom("H1","H",(0.0,0.0,0.0)), MolecularAtom("H2","H",(0.74,0.0,0.0))),
        (MolecularBond("H1","H2"),),
    )
    path = write_molecular_structure(molecule, tmp_path / "structures" / "h2.json")
    window = MainWindow()
    window._project = Project(tmp_path, "molecule project", (path,))
    window._structure_panel.selector.addItem(path.name, str(path))
    window._load_selected_structure(0)
    assert window._structure_viewer.table.rowCount() == 2
    assert window._calculation_setup._structure is None
    store=JobStore(tmp_path)
    store.create(CalculationJob.create(name="Preview only",backend="qe",task="scf",structure_file="structures/h2.json",working_directory="calculations/job-001",job_id="job-ui"))
    window._job_store=store
    window.refresh_jobs()
    assert window._job_panel.table.rowCount()==1
    assert window._job_panel.table.item(0,3).text()=="created"
    window._job_panel.refresh_button.click()
    assert window._job_panel.table.rowCount()==1
    window.close()

def test_queue_job_persists_settings_without_starting_worker(tmp_path):
    from molecular_lab.structures.io import write_crystal_structure
    from molecular_lab_ui.project import initialize_project,Project
    project_root=tmp_path/"queue-project"
    project_root.mkdir()
    initialize_project(project_root,"Queue demo")
    crystal=CrystalStructure("C-demo",((4.,0.,0.),(0.,4.,0.),(0.,0.,4.)),(CrystalSite("C1","C",(0.,0.,0.)),))
    source=write_crystal_structure(crystal,tmp_path/"external"/"c.json")
    Project.open(project_root).add_structure_file(source)
    window=MainWindow()
    window._activate_project(project_root)
    setup=window._calculation_setup
    setup.backend.setCurrentIndex(setup.backend.findData("gpaw"))
    setup.xc.setText("PBE")
    setup.cutoff.setText("400")
    setup.queue_job()
    jobs=window._job_store.list_jobs()
    assert len(jobs)==1
    assert jobs[0].status.value=="queued"
    assert jobs[0].settings_snapshot["format"]=="molecular-lab-dft-settings/v1"
    assert not Path(jobs[0].working_directory).exists()
    window.close()


def test_working_directory_and_pseudopotential_preview_is_read_only(tmp_path):
    app = QApplication.instance() or QApplication([])
    structure = CrystalStructure(
        "preview", ((4.,0.,0.),(0.,4.,0.),(0.,0.,4.)),
        (CrystalSite("Si1","Si",(0.,0.,0.)),),
    )
    panel = CalculationSetupPanel()
    panel.set_structure(structure)
    panel.backend.setCurrentIndex(panel.backend.findData("qe"))
    panel.xc.setText("PBE")
    panel.cutoff.setText("40")
    panel.pseudo_table.item(0,1).setText("Si.upf")
    panel.pseudo_table.item(0,2).setText("PBE")
    panel.pseudo_table.item(0,3).setText("test reference")
    work = tmp_path / "not-created" / "calc"
    pseudo = tmp_path / "pseudo"
    pseudo.mkdir()
    (pseudo / "Si.upf").write_text("placeholder for preview only", encoding="utf-8")
    panel.working_directory.setText(str(work))
    panel.pseudo_directory.setText(str(pseudo))
    report = panel.preview_working_directory()
    rendered = panel.preview.toPlainText()
    assert report is not None
    assert "[FOUND] Si" in rendered
    assert "Directory exists: False" in rendered
    assert not work.exists()


def test_cancel_queued_job_without_starting_solver(tmp_path):
    from molecular_lab_ui.project import initialize_project, Project
    from molecular_lab.structures.io import write_crystal_structure
    project_root = tmp_path / "cancel-project"
    project_root.mkdir()
    initialize_project(project_root, "Cancel demo")
    crystal = CrystalStructure(
        "C-demo", ((4.,0.,0.),(0.,4.,0.),(0.,0.,4.)),
        (CrystalSite("C1","C",(0.,0.,0.)),),
    )
    source = write_crystal_structure(crystal, tmp_path / "external" / "c.json")
    Project.open(project_root).add_structure_file(source)
    window = MainWindow()
    window._activate_project(project_root)
    setup = window._calculation_setup
    setup.backend.setCurrentIndex(setup.backend.findData("gpaw"))
    setup.xc.setText("PBE")
    setup.cutoff.setText("400")
    setup.queue_job()
    job = window._job_store.list_jobs()[0]
    window._job_panel.set_jobs(window._job_store.list_jobs())
    window._job_panel.table.selectRow(0)
    window._job_panel.cancel_button.click()
    assert window._job_store.get(job.job_id).status.value == "cancelled"
    assert "no solver was started" in window._job_store.get(job.job_id).error_message
    assert not Path(job.working_directory).exists()
    window.close()



def test_material_discovery_candidate_hands_off_structure_to_calculation_setup(tmp_path):
    app = QApplication.instance() or QApplication([])
    from molecular_lab_ui.project import initialize_project
    project_root = tmp_path / "material-handoff"
    project_root.mkdir()
    initialize_project(project_root, "Material hand-off")
    window = MainWindow()
    window._activate_project(project_root)

    panel = window._material_discovery
    row = next(
        index for index, candidate in enumerate(panel._visible)
        if candidate.material_id == "si-diamond-i"
    )
    panel.table.setCurrentCell(row, 0)
    assert panel.use_structure_button.isEnabled()
    panel.use_structure_button.click()
    panel.use_structure_button.click()  # Reuse the same imported structure without duplicate metadata.

    assert len(window._project.structure_files) == 1
    selected = Path(window._structure_panel.selector.currentData())
    assert selected.is_file()
    assert selected.parent == project_root / "structures"
    assert window._calculation_setup._structure.structure_id == "silicon-diamond-primitive"
    window.close()
