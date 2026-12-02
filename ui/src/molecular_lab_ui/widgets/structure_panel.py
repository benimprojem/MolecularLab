"""Structure selection list for the active project."""
from PySide6.QtWidgets import QComboBox, QLabel, QVBoxLayout, QWidget
class StructurePanel(QWidget):
    def __init__(self, parent=None):
        super().__init__(parent)
        layout = QVBoxLayout(self)
        layout.addWidget(QLabel("Project structures"))
        self.selector = QComboBox()
        self.selector.setObjectName("structureSelector")
        layout.addWidget(self.selector)
        self.note = QLabel("Structure files are declared in project metadata.")
        self.note.setWordWrap(True)
        layout.addWidget(self.note)
        layout.addStretch(1)
