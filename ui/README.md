# Molecular Lab Desktop UI

Optional PySide6 / Qt desktop package. UI-01 provides a project folder browser, a labeled structure-view placeholder and a presentation-only job table. It does not implement 3D rendering/editing, calculation submission, persistent jobs, cancellation or solver execution.

Install and launch from the repository root:

    python -m pip install -e ./ui
    python -m molecular_lab_ui

Widgets must call application-layer services; they must not implement scientific algorithms or launch solver processes directly. See [ROADMAP.md](ROADMAP.md) for the approved UI sequence. Next: UI-02, define project metadata/open contracts and connect existing ordered structure records to a real viewer.
