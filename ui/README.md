# Molecular Lab Desktop UI

Optional PySide6 / Qt desktop package. UI-01 provides a project folder browser, a labeled structure-view placeholder and a presentation-only job table. It does not implement 3D rendering/editing, calculation submission, persistent jobs, cancellation or solver execution.

Install the scientific core and the optional desktop package from the repository root:

    python -m pip install -e .
    python -m pip install -e ./ui
    python -m molecular_lab_ui

For the optional Fastmolwidget 3D renderer (Python 3.12+):

    python -m pip install -e ".[viewer3d]" -f ui

The renderer is optional and imported lazily; the site table remains available without it. Widgets must call application-layer services; they must not implement scientific algorithms or launch solver processes directly. See [ROADMAP.md](ROADMAP.md) for the approved UI sequence. UI-02 now defines the project manifest and loads ordered crystal-site records into a read-only table. The 3D renderer is still pending; see [ROADMAP.md](ROADMAP.md).
