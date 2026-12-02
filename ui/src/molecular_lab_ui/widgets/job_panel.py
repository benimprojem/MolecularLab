"""Presentation-only job table."""
from PySide6.QtWidgets import QLabel, QTableWidget, QTableWidgetItem, QVBoxLayout, QWidget

class JobPanel(QWidget):
    """Shows job state; does not schedule or execute calculations."""
    COLUMNS = ("Job", "Backend", "Task", "Status")
    def __init__(self, parent=None) -> None:
        super().__init__(parent)
        layout = QVBoxLayout(self)
        self.table = QTableWidget(0, len(self.COLUMNS))
        self.table.setHorizontalHeaderLabels(self.COLUMNS)
        self.table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        self.table.setSelectionBehavior(QTableWidget.SelectionBehavior.SelectRows)
        self.table.horizontalHeader().setStretchLastSection(True)
        layout.addWidget(self.table)
        self.empty_label = QLabel("No jobs yet. Persistent queue and job submission are outside UI-01.")
        self.empty_label.setWordWrap(True)
        layout.addWidget(self.empty_label)
    def add_job_row(self, name: str, backend: str, task: str, status: str) -> None:
        """Add a row supplied by a future application-layer job service."""
        row = self.table.rowCount()
        self.table.insertRow(row)
        for column, value in enumerate((name, backend, task, status)):
            self.table.setItem(row, column, QTableWidgetItem(value))
        self.empty_label.hide()
