"""Presentation-only persistent job list."""
from PySide6.QtCore import Signal, Qt
from PySide6.QtWidgets import QLabel, QPushButton, QTableWidget, QTableWidgetItem, QVBoxLayout, QWidget


class JobPanel(QWidget):
    refreshRequested = Signal()
    runSelectedRequested = Signal(str)
    showResultsRequested = Signal(str)
    cancelSelectedRequested = Signal(str)
    selectionChanged = Signal(str)
    compareSelectedRequested = Signal(object)
    COLUMNS = ("Job", "Backend", "Task", "Status", "Progress", "Stage")

    def __init__(self, parent=None):
        super().__init__(parent)
        layout = QVBoxLayout(self)
        self.refresh_button = QPushButton("Refresh Jobs")
        self.refresh_button.clicked.connect(lambda: self.refreshRequested.emit())
        layout.addWidget(self.refresh_button)
        self.run_button = QPushButton("Run Selected Job")
        self.run_button.clicked.connect(self._run_selected)
        layout.addWidget(self.run_button)
        self.results_button = QPushButton("Show Results")
        self.results_button.clicked.connect(self._show_results)
        layout.addWidget(self.results_button)
        self.cancel_button = QPushButton("Cancel / Stop Selected Job")
        self.cancel_button.clicked.connect(self._cancel_selected)
        layout.addWidget(self.cancel_button)
        self.compare_button = QPushButton("Compare Selected Results")
        self.compare_button.clicked.connect(self._compare_selected)
        layout.addWidget(self.compare_button)
        self.table = QTableWidget(0, len(self.COLUMNS))
        self.table.setHorizontalHeaderLabels(self.COLUMNS)
        self.table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        self.table.setSelectionBehavior(QTableWidget.SelectionBehavior.SelectRows)
        self.table.setSelectionMode(QTableWidget.SelectionMode.ExtendedSelection)
        self.table.itemSelectionChanged.connect(self._emit_selection)
        self.table.horizontalHeader().setStretchLastSection(True)
        layout.addWidget(self.table)
        self.empty_label = QLabel("No jobs recorded.")
        self.empty_label.setWordWrap(True)
        layout.addWidget(self.empty_label)

    def set_jobs(self, jobs):
        self.table.setRowCount(0)
        for job in jobs:
            row = self.table.rowCount()
            self.table.insertRow(row)
            progress = "" if job.progress_percent is None else f"{job.progress_percent}%"
            values = (job.name, job.backend, job.task, job.status.value, progress, job.stage)
            for column, value in enumerate(values):
                item = QTableWidgetItem(str(value))
                if column == 0:
                    item.setData(Qt.ItemDataRole.UserRole, job.job_id)
                self.table.setItem(row, column, item)
        self.empty_label.setVisible(not bool(jobs))

    def selected_job_ids(self):
        ids=[]
        for row in sorted({index.row() for index in self.table.selectionModel().selectedRows()}):
            item=self.table.item(row,0)
            job_id=item.data(Qt.ItemDataRole.UserRole) if item else None
            if job_id:
                ids.append(job_id)
        return ids

    def _emit_selection(self):
        job_id=self.selected_job_id()
        if job_id:
            self.selectionChanged.emit(job_id)

    def _cancel_selected(self):
        job_id=self.selected_job_id()
        if job_id:
            self.cancelSelectedRequested.emit(job_id)

    def _compare_selected(self):
        job_ids=self.selected_job_ids()
        if len(job_ids)>=2:
            self.compareSelectedRequested.emit(job_ids)

    def selected_job_id(self):
        row = self.table.currentRow()
        if row < 0:
            return None
        item = self.table.item(row, 0)
        return item.data(Qt.ItemDataRole.UserRole) if item else None

    def _run_selected(self):
        job_id = self.selected_job_id()
        if job_id:
            self.runSelectedRequested.emit(job_id)

    def _show_results(self):
        job_id = self.selected_job_id()
        if job_id:
            self.showResultsRequested.emit(job_id)

    def add_job_row(self, name: str, backend: str, task: str, status: str):
        """Compatibility helper for a future application-layer job service."""
        row = self.table.rowCount()
        self.table.insertRow(row)
        for column, value in enumerate((name, backend, task, status, "", "")):
            self.table.setItem(row, column, QTableWidgetItem(value))
        self.empty_label.hide()
