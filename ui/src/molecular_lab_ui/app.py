"""Qt application entry point."""

from __future__ import annotations
import sys
from collections.abc import Sequence
from PySide6.QtWidgets import QApplication
from molecular_lab_ui.main_window import MainWindow

def main(argv: Sequence[str] | None = None) -> int:
    application = QApplication(list(argv) if argv is not None else sys.argv)
    application.setApplicationName("Molecular Lab")
    application.setOrganizationName("Molecular Lab")
    window = MainWindow()
    window.show()
    return application.exec()
