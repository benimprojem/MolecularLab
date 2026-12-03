"""Project workspace with manifest-driven structure inspection."""
from __future__ import annotations
from pathlib import Path
import re
from PySide6.QtCore import QDir, Qt, QThreadPool
from PySide6.QtGui import QAction
from PySide6.QtWidgets import QFileDialog, QFileSystemModel, QDockWidget, QLabel, QMainWindow, QMessageBox, QScrollArea, QTreeView, QVBoxLayout, QWidget
from molecular_lab.structures.io import read_structure, write_crystal_structure
from molecular_lab.structures.crystal import CrystalStructure
from molecular_lab.jobs import CalculationJob,JobStatus,JobStore
from molecular_lab.calculations.settings_io import dft_settings_to_dict
from molecular_lab_ui.project import Project, initialize_project
from molecular_lab_ui.workers.dft_job import DFTJobWorker
from molecular_lab_ui.widgets.calculation_setup import CalculationSetupPanel
from molecular_lab_ui.widgets.job_panel import JobPanel
from molecular_lab_ui.widgets.results_panel import ResultsPanel
from molecular_lab_ui.widgets.material_discovery import MaterialDiscoveryPanel
from molecular_lab_ui.widgets.structure_panel import StructurePanel
from molecular_lab_ui.widgets.structure_viewer import StructureViewer

MAX_CONCURRENT_DFT_JOBS = 1  # Conservative default until per-backend memory estimates exist.

class MainWindow(QMainWindow):
    def __init__(self):
        super().__init__()
        self._project: Project | None = None
        self._job_store: JobStore | None = None
        self._loaded_structures: tuple[Path, ...] = ()
        self._thread_pool=QThreadPool(self)
        self._thread_pool.setMaxThreadCount(MAX_CONCURRENT_DFT_JOBS)
        self._active_job_ids=set()
        self._active_workers={}
        self.setWindowTitle("Molecular Lab")
        self.resize(1200, 800)
        self._build_project_explorer()
        self._build_structure_panel()
        self._build_calculation_dock()
        self._build_central_workspace()
        self._build_job_dock()
        self._build_results_dock()
        self._build_material_discovery_dock()
        self._build_actions()
        self.statusBar().showMessage("No project open")

    def _build_project_explorer(self):
        self._project_model = QFileSystemModel(self)
        self._project_model.setFilter(QDir.Filter.AllEntries | QDir.Filter.NoDotAndDotDot)
        self._project_model.setRootPath("")
        self._project_tree = QTreeView()
        self._project_tree.setModel(self._project_model)
        self._project_tree.setRootIndex(self._project_model.index(""))
        self._project_tree.setMinimumWidth(220)
        dock = QDockWidget("Project", self)
        dock.setObjectName("projectExplorerDock")
        dock.setWidget(self._project_tree)
        self.addDockWidget(Qt.DockWidgetArea.LeftDockWidgetArea, dock)

    def _build_structure_panel(self):
        self._structure_panel = StructurePanel()
        self._structure_panel.selector.currentIndexChanged.connect(self._load_selected_structure)
        dock = QDockWidget("Structures", self)
        dock.setObjectName("structureSelectionDock")
        dock.setWidget(self._structure_panel)
        self._structure_dock = dock
        self.addDockWidget(Qt.DockWidgetArea.RightDockWidgetArea, dock)

    def _build_calculation_dock(self):
        self._calculation_setup = CalculationSetupPanel(self)
        self._calculation_setup.settingsValidated.connect(self._on_settings_validated)
        self._calculation_setup.queueRequested.connect(self._queue_job)
        dock = QDockWidget("Calculation Setup", self)
        dock.setObjectName("calculationSetupDock")
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setWidget(self._calculation_setup)
        dock.setWidget(scroll)
        self.addDockWidget(Qt.DockWidgetArea.RightDockWidgetArea, dock)
        self.tabifyDockWidget(self._structure_dock, dock)

    def _on_settings_validated(self, settings):
        self.statusBar().showMessage(
            f"Validated {settings.task.value} settings; no calculation submitted."
        )

    def _build_central_workspace(self):
        workspace = QWidget()
        layout = QVBoxLayout(workspace)
        self._project_label = QLabel("Open a Molecular Lab project to begin.")
        self._project_label.setObjectName("projectPathLabel")
        layout.addWidget(self._project_label)
        self._structure_viewer = StructureViewer()
        layout.addWidget(self._structure_viewer, stretch=1)
        self.setCentralWidget(workspace)

    def _build_job_dock(self):
        dock = QDockWidget("Jobs", self)
        dock.setObjectName("jobManagerDock")
        self._job_panel=JobPanel()
        self._job_panel.refreshRequested.connect(self.refresh_jobs)
        self._job_panel.runSelectedRequested.connect(self._run_job)
        self._job_panel.showResultsRequested.connect(self._show_job_results)
        self._job_panel.selectionChanged.connect(self._show_job_results)
        self._job_panel.cancelSelectedRequested.connect(self._cancel_queued_job)
        self._job_panel.compareSelectedRequested.connect(self._compare_selected_jobs)
        dock.setWidget(self._job_panel)
        self._job_dock = dock
        self.addDockWidget(Qt.DockWidgetArea.BottomDockWidgetArea, dock)

    def _build_results_dock(self):
        dock = QDockWidget("Results", self)
        dock.setObjectName("resultsWorkspaceDock")
        self._results_panel = ResultsPanel()
        dock.setWidget(self._results_panel)
        self._results_dock = dock
        self.addDockWidget(Qt.DockWidgetArea.BottomDockWidgetArea, dock)
        self.tabifyDockWidget(self._job_dock, dock)

    def _build_material_discovery_dock(self):
        dock = QDockWidget("Material Discovery", self)
        dock.setObjectName("materialDiscoveryDock")
        self._material_discovery = MaterialDiscoveryPanel()
        dock.setWidget(self._material_discovery)
        self._material_discovery_dock = dock
        self._material_discovery.useStructureRequested.connect(self._import_discovered_candidate)
        self.addDockWidget(Qt.DockWidgetArea.RightDockWidgetArea, dock)
        self.tabifyDockWidget(self._structure_dock, dock)

    def _build_actions(self):
        file_menu = self.menuBar().addMenu("&File")
        open_action = QAction("&Open Project…", self)
        open_action.setShortcut("Ctrl+O")
        open_action.triggered.connect(self.open_project)
        file_menu.addAction(open_action)
        close_action = QAction("&Close Project", self)
        close_action.triggered.connect(self.close_project)
        file_menu.addAction(close_action)
        file_menu.addSeparator()
        exit_action = QAction("E&xit", self)
        exit_action.setShortcut("Ctrl+Q")
        exit_action.triggered.connect(self.close)
        file_menu.addAction(exit_action)
        project_menu = self.menuBar().addMenu("&Project")
        init_action = QAction("&Initialize Project Metadata…", self)
        init_action.triggered.connect(self.initialize_current_folder)
        project_menu.addAction(init_action)
        add_structure_action = QAction("&Add Structure JSON…", self)
        add_structure_action.triggered.connect(self.add_structure_file)
        project_menu.addAction(add_structure_action)
        refresh_action = QAction("&Refresh Structures", self)
        refresh_action.triggered.connect(self.refresh_structures)
        project_menu.addAction(refresh_action)

    def open_project(self):
        folder = QFileDialog.getExistingDirectory(self, "Open Molecular Lab Project")
        if folder:
            self._activate_project(folder)

    def _activate_project(self, folder: str | Path):
        try:
            project = Project.open(folder)
        except (ValueError, FileNotFoundError) as exc:
            QMessageBox.warning(self, "Cannot open project", str(exc))
            return
        self._project = project
        self._job_store = JobStore(project.root)
        self._job_panel.set_jobs(self._job_store.list_jobs())
        self._results_panel.clear_result("Select a job and choose Show Results.")
        self._calculation_setup.set_project_root(project.root)
        self._material_discovery.set_project_root(project.root)
        self._project_tree.setRootIndex(self._project_model.index(str(project.root)))
        self._project_label.setText(f"Project: {project.name}\n{project.root}")
        self.setWindowTitle(f"Molecular Lab — {project.name}")
        self.statusBar().showMessage(f"Opened project: {project.name}")
        self.refresh_structures()

    def initialize_current_folder(self):
        folder = QFileDialog.getExistingDirectory(self, "Select folder to initialize as a project")
        if not folder:
            return
        try:
            initialize_project(folder)
            self._activate_project(folder)
        except (ValueError, FileExistsError, OSError) as exc:
            QMessageBox.warning(self, "Cannot initialize project", str(exc))

    def add_structure_file(self):
        if self._project is None:
            QMessageBox.information(self, "No project open", "Open or initialize a project first.")
            return
        filename, _ = QFileDialog.getOpenFileName(self, "Add Molecular Lab Structure", "", "Molecular Lab structure JSON (*.json)")
        if not filename:
            return
        try:
            self._project = self._project.add_structure_file(filename)
        except (ValueError, FileNotFoundError, OSError) as exc:
            QMessageBox.warning(self, "Cannot add structure", str(exc))
            return
        self.refresh_structures()
        target = self._project.structure_files[-1]
        for index in range(self._structure_panel.selector.count()):
            if Path(self._structure_panel.selector.itemData(index)).resolve() == target:
                self._structure_panel.selector.setCurrentIndex(index)
                break

    def refresh_structures(self):
        selector = self._structure_panel.selector
        selector.blockSignals(True)
        selector.clear()
        self._loaded_structures = self._project.structure_files if self._project else ()
        for path in self._loaded_structures:
            selector.addItem(path.name, str(path))
        selector.blockSignals(False)
        if self._loaded_structures:
            selector.setCurrentIndex(0)
            self._load_selected_structure(0)
            self._structure_panel.note.setText(f"{len(self._loaded_structures)} structure file(s) listed in project metadata.")
        else:
            self._structure_viewer.clear_structure()
            self._structure_panel.note.setText("No structures listed. Use Project → Add Structure JSON.")

    def _import_discovered_candidate(self, structure, candidate_id: str, formula: str):
        if self._project is None:
            QMessageBox.information(self, "No project open", "Open a project before importing a discovered structure.")
            return
        if not isinstance(structure, CrystalStructure):
            QMessageBox.warning(self, "Unsupported structure", "The selected material candidate is not a crystal structure.")
            return
        slug = re.sub(r"[^A-Za-z0-9_.-]+", "_", candidate_id).strip("._-") or "candidate"
        destination_dir = self._project.root / "structures"
        destination_dir.mkdir(parents=True, exist_ok=True)
        destination = destination_dir / f"material_{slug}.json"
        suffix = 2
        while destination.exists():
            try:
                existing = read_structure(destination)
            except (OSError, ValueError):
                existing = None
            if existing == structure:
                break
            destination = destination_dir / f"material_{slug}_{suffix}.json"
            suffix += 1
        try:
            if not destination.exists():
                write_crystal_structure(structure, destination)
            if destination.resolve() not in set(self._project.structure_files):
                self._project = self._project.add_structure_file(destination)
        except (OSError, ValueError, FileExistsError) as exc:
            QMessageBox.warning(self, "Cannot import candidate", str(exc))
            return
        self.refresh_structures()
        for index in range(self._structure_panel.selector.count()):
            selected = self._structure_panel.selector.itemData(index)
            if selected and Path(selected).resolve() == destination.resolve():
                self._structure_panel.selector.setCurrentIndex(index)
                break
        self.statusBar().showMessage(
            f"Imported {formula} ({candidate_id}) into the project and selected it for calculation setup."
        )

    def _load_selected_structure(self, index: int):
        if index < 0 or self._project is None:
            return
        selected = self._structure_panel.selector.itemData(index)
        if not selected:
            return
        try:
            structure = read_structure(Path(selected))
        except (ValueError, OSError) as exc:
            QMessageBox.warning(self, "Cannot load structure", str(exc))
            return
        self._structure_viewer.set_structure(structure)
        self._calculation_setup.set_structure(structure if isinstance(structure, CrystalStructure) else None)
        if not isinstance(structure, CrystalStructure):
            self.statusBar().showMessage("Molecular structure loaded; periodic DFT setup requires a crystal structure.")
            return
        self.statusBar().showMessage(f"Loaded structure: {structure.structure_id} · {len(structure.sites)} sites")

    def _queue_job(self,settings):
        if self._project is None or self._job_store is None:
            QMessageBox.warning(self,"No project open","Open a project before queueing a calculation.")
            return
        selected=self._structure_panel.selector.currentData()
        if not selected:
            QMessageBox.warning(self,"No structure selected","Select a structure before queueing.")
            return
        try:
            structure_path=Path(selected).resolve()
            relative_structure=structure_path.relative_to(self._project.root).as_posix()
            working=Path(self._calculation_setup.working_directory.text()).expanduser()
            if not working.is_absolute():
                working=self._project.root/working
            working=working.resolve()
            job=CalculationJob.create(
                name=f"{settings.task.value.upper()} - {structure_path.stem}",
                backend=self._calculation_setup.backend.currentData(),
                task=settings.task.value,
                structure_file=relative_structure,
                working_directory=str(working),
                settings_snapshot=dft_settings_to_dict(settings),
            )
            self._job_store.create(job)
            self._job_store.transition(job.job_id,JobStatus.QUEUED,stage="Queued; start explicitly")
        except (OSError,ValueError,KeyError) as exc:
            QMessageBox.warning(self,"Cannot queue job",str(exc))
            return
        self.refresh_jobs()
        self.statusBar().showMessage(f"Queued {job.name}; select it and press Run Selected Job.")

    def _run_job(self,job_id):
        if self._project is None or self._job_store is None:return
        if job_id in self._active_job_ids:return
        try:
            job=self._job_store.get(job_id)
            if job.status is not JobStatus.QUEUED:raise ValueError("Only queued jobs can start.")
            if job.task not in ("scf","relax","vc_relax"):raise ValueError("Worker supports SCF, RELAX and VC_RELAX only.")
        except (KeyError,ValueError) as exc:
            QMessageBox.warning(self,"Cannot run job",str(exc));return
        worker=DFTJobWorker(job_id,self._project.root,self._job_store)
        worker.signals.finished.connect(self._on_job_finished)
        self._active_workers[job_id] = worker
        self._active_job_ids.add(job_id);self._job_panel.run_button.setEnabled(False)
        self._thread_pool.start(worker)
        self.statusBar().showMessage(f"Started {job.name} in background.")


    def _cancel_queued_job(self,job_id):
        if self._job_store is None:
            return
        try:
            job=self._job_store.get(job_id)
            if job.status is JobStatus.QUEUED:
                self._job_store.transition(
                    job_id,JobStatus.CANCELLED,stage="Cancelled before execution",
                    error_message="Cancelled by user while queued; no solver was started.",
                )
                self.refresh_jobs()
                self.statusBar().showMessage(f"Queued job {job_id} cancelled; no solver process was started.")
                return
            if job.status in (JobStatus.PREPARING, JobStatus.RUNNING):
                if job.status is JobStatus.RUNNING and job.backend.strip().lower() not in ("qe", "quantum_espresso", "quantum-espresso"):
                    QMessageBox.information(
                        self,"Safe stop unavailable",
                        "This running backend does not yet expose a safe interruption point. The job will continue; it will not be force-killed.",
                    )
                    return
                worker = self._active_workers.get(job_id)
                if worker is None:
                    QMessageBox.warning(self,"Cannot stop job","The active worker handle is unavailable; no process was signalled.")
                    return
                worker.cancel()
                self.statusBar().showMessage(f"Stop requested for QE job {job_id}; waiting for process-tree shutdown.")
                return
            QMessageBox.information(self,"Cancellation unavailable","Only queued or currently running QE jobs can be cancelled.")
        except (KeyError,ValueError) as exc:
            QMessageBox.warning(self,"Cannot cancel job",str(exc))

    def _compare_selected_jobs(self,job_ids):
        if self._job_store is None or self._project is None:
            return
        jobs=[]
        for job_id in job_ids:
            try:
                jobs.append(self._job_store.get(job_id))
            except KeyError:
                continue
        self._results_panel.compare_jobs(jobs,self._project.root)
        self._results_dock.show()
        self._results_dock.raise_()

    def _show_job_results(self, job_id):
        if self._job_store is None:
            return
        try:
            job = self._job_store.get(job_id)
        except KeyError:
            self._results_panel.clear_result("Selected job record no longer exists.")
            return
        self._results_panel.show_job(job,self._project.root if self._project else None)
        self._results_dock.show()
        self._results_dock.raise_()

    def _on_job_finished(self,job_id,succeeded,message):
        self._active_job_ids.discard(job_id);self._active_workers.pop(job_id, None);self._job_panel.run_button.setEnabled(True);self.refresh_jobs()
        status = self._job_store.get(job_id).status.value if self._job_store is not None else ('succeeded' if succeeded else 'failed')
        self.statusBar().showMessage(f"Job {job_id}: {status} — {message}")

    def refresh_jobs(self):
        self._job_panel.set_jobs(self._job_store.list_jobs() if self._job_store is not None else ())

    def close_project(self):
        self._project = None
        self._job_store = None
        self._job_panel.set_jobs(())
        self._results_panel.clear_result("No project open.")
        self._calculation_setup.set_project_root(None)
        self._material_discovery.set_project_root(None)
        self._loaded_structures = ()
        self._structure_panel.selector.clear()
        self._structure_viewer.clear_structure()
        self._calculation_setup.set_structure(None)
        self._project_tree.setRootIndex(self._project_model.index(""))
        self._project_label.setText("Open a Molecular Lab project to begin.")
        self.setWindowTitle("Molecular Lab")
        self.statusBar().showMessage("No project open")
