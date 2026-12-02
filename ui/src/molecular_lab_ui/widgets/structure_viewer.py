"""Placeholder for the future 3D molecule/crystal viewer."""
from PySide6.QtCore import Qt
from PySide6.QtWidgets import QLabel, QFrame, QVBoxLayout

class StructureViewer(QFrame):
    """UI-01 view area; no 3D renderer is connected yet."""
    def __init__(self, parent=None) -> None:
        super().__init__(parent)
        self.setObjectName("structureViewer")
        self.setFrameShape(QFrame.Shape.StyledPanel)
        layout = QVBoxLayout(self)
        title = QLabel("Structure Viewer")
        title.setAlignment(Qt.AlignmentFlag.AlignCenter)
        title.setStyleSheet("font-size: 18px; font-weight: 600;")
        layout.addWidget(title)
        message = QLabel("3D molecule / crystal rendering will be connected here.\nStructure data and the viewer remain separate from the Qt shell.")
        message.setAlignment(Qt.AlignmentFlag.AlignCenter)
        message.setWordWrap(True)
        layout.addWidget(message, stretch=1)
