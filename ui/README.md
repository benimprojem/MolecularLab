# Molecular Lab Desktop UI

Optional PySide6 / Qt desktop package. UI-02 provides project metadata, folder browsing, adding validated crystal or molecular JSON files, structure selection and a read-only ordered site table. Fastmolwidget 1.5.1 is integrated as an optional 3D crystal/molecule renderer. Structure editing, calculation submission, persistent jobs, cancellation and solver execution are not implemented yet.

Install the scientific core and the optional desktop package from the repository root:

    python -m pip install -e .
    python -m pip install -e ./ui
    python -m molecular_lab_ui

For the optional Fastmolwidget 3D renderer (Python 3.12+):

    python -m pip install -e "./ui[viewer3d]"

The renderer is optional and imported lazily; the site table remains available without it. Use Python 3.12+ for the Fastmolwidget extra. Widgets must call application-layer services; they must not implement scientific algorithms or launch solver processes directly. See [ROADMAP.md](ROADMAP.md) for the approved UI sequence. A dedicated GitHub Actions job runs the optional Qt/OpenGL widget smoke test on Linux with software rendering.
