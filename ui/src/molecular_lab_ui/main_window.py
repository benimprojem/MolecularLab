"""Initial project workspace shell."""

from __future__ import annotations
from pathlib import Path
from PySide6.QtCore import QDir, Qt
from PySide6.QtGui import QAction
from PySide6.QtWidgets import QFileDialog, QFileSystemModel, QDockWidget, QLabel, QMainWindow, QTreeView, QVBoxLayout, QWidget
from molecular_lab_ui.widgets.job_panel import JobPanel
from molecular_lab_ui.widgets.structure_viewer import StructureViewer

class MainWindow(QMainWindow):
    def __init__(self) -> None:
        super().__init__()
        self._project_path: Path | None = None
        self.setWindowTitle("Molecular Lab")
        self.resize(1200, 800)
        self._build_project_explorer()
        self._build_central_workspace()
        self._build_job_dock()
        self._build_actions()
        self.statusBar().showMessage("No project open")

    def _build_project_explorer(self) -> None:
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

    def _build_central_workspace(self) -> None:
        workspace = QWidget()
        layout = QVBoxLayout(workspace)
        self._project_label = QLabel("Open a project folder to begin.")
        self._project_label.setObjectName("projectPathLabel")
        layout.addWidget(self._project_label)
        self._structure_viewer = StructureViewer()
        layout.addWidget(self._structure_viewer, stretch=1)
        self.setCentralWidget(workspace)

    def _build_job_dock(self) -> None:
        dock = QDockWidget("Jobs", self)
        dock.setObjectName("jobManagerDock")
        dock.setWidget(JobPanel())
        self.addDockWidget(Qt.DockWidgetArea.BottomDockWidgetArea, dock)

    def _build_actions(self) -> None:
        menu = self.menuBar().addMenu("&File")
        open_action = QAction("&Open Project…", self)
        open_action.setShortcut("Ctrl+O")
        open_action.triggered.connect(self.open_project)
        menu.addAction(open_action)
        close_action = QAction("&Close Project", self)
        close_action.triggered.connect(self.close_project)
        menu.addAction(close_action)
        menu.addSeparator()
        exit_action = QAction("E&xit", self)
        exit_action.setShortcut("Ctrl+Q")
        exit_action.triggered.connect(self.close)
        menu.addAction(exit_action)

    def open_project(self) -> None:
        selected = QFileDialog.getExistingDirectory(self, "Open Molecular Lab Project")
        if not selected:
            return
        self._project_path = Path(selected)
        self._project_tree.setRootIndex(self._project_model.index(str(self._project_path)))
        self._project_label.setText(f"Project: {self._project_path}")
        self.setWindowTitle(f"Molecular Lab — {self._project_path.name}")
        self.statusBar().showMessage(f"Opened project folder: {self._project_path}")

    def close_project(self) -> None:
        self._project_path = None
        self._project_tree.setRootIndex(self._project_model.index(""))
        self._project_label.setText("Open a project folder to begin.")
        self.setWindowTitle("Molecular Lab")
        self.statusBar().showMessage("No project open")
