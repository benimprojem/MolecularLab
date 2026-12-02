"""Static checks for the optional desktop package without installing Qt."""

from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
UI_SOURCE = ROOT / "ui" / "src" / "molecular_lab_ui"


def test_ui_python_sources_compile() -> None:
    sources = sorted(UI_SOURCE.rglob("*.py"))
    assert sources, "UI package source files should be present"
    for source in sources:
        compile(source.read_text(encoding="utf-8"), str(source), "exec")


def test_ui_declares_qt_as_an_optional_separate_package() -> None:
    metadata = (ROOT / "ui" / "pyproject.toml").read_text(encoding="utf-8")
    assert 'name = "molecular-lab-ui"' in metadata
    assert 'dependencies = ["PySide6>=6.7,<7"]' in metadata
