# Molecular Lab Desktop UI

Optional PySide6 / Qt desktop package. UI-02 provides project metadata, folder browsing, adding validated crystal or molecular JSON files, structure selection and a read-only ordered site table. Fastmolwidget (CI-tested 1.6.1; dependency range starts at 1.5.1) is integrated as an optional 3D crystal/molecule renderer. Structure editing is not implemented. Calculation setup builds validated settings and previews backend inputs, working directories and required QE file presence. Jobs can be queued, explicitly run in a background worker, safely cancelled while still queued, and linked to persisted results. Running solver processes are not yet safely cancellable.

Install the scientific core and the optional desktop package from the repository root:

    python -m pip install -e .
    python -m pip install -e ./ui
    python -m molecular_lab_ui

For the optional Fastmolwidget 3D renderer (Python 3.12+):

    python -m pip install -e "./ui[viewer3d]"

The renderer is optional and imported lazily; the atom/site table remains available without it. Use Python 3.12+ for the Fastmolwidget extra. Open the bundled demonstration project at `examples/ui-demo` to try the viewer. In an open project, use **Project → Add Structure JSON…** to validate and copy a molecular or crystal structure into the project. Widgets must call application-layer services; they must not implement scientific algorithms or launch solver processes directly. See [ROADMAP.md](ROADMAP.md) for the approved UI sequence. A dedicated GitHub Actions job runs the optional Qt/OpenGL widget smoke test on Linux with software rendering.

## Backend input preview dependencies

To enable input-deck and parameter previews through the existing QE/GPAW
preparation adapters, install ASE as an optional UI extra:

    python -m pip install -e "./ui[input-preview]"

The preview never launches QE or GPAW. It does not verify pseudopotential
contents, PAW setup availability, convergence or scientific suitability.

## Basic preflight

The **Run Basic Preflight** button checks local prerequisites only. It does not
create the calculation directory or launch a solver. QE preflight checks
required executable names and referenced pseudopotential file presence; GPAW
package presence is checked, but PAW setup data are not. Neither preview nor
preflight certifies convergence or scientific suitability.

## Job persistence

The Jobs panel reads `.molecular-lab/jobs.json` from the active project.
Records are persisted and can be refreshed, but this milestone does not submit or execute jobs.
The lifecycle store is currently single-process; concurrent multi-process
writers are not supported.

## Queueing

**Queue Job (no worker)** stores a versioned settings snapshot and marks the
record as queued. It does not start QE/GPAW, create a working directory or
produce results. Worker execution is not connected yet.


## Working-directory and file preview

Use **Preview Working Directory & Files** to inspect the resolved target path,
whether it exists, the nearest existing parent and write access, and QE UPF
reference presence. This is read-only: it does not create directories or files,
validate UPF contents, inspect GPAW PAW setup data, or certify scientific
suitability.

## Results comparison

Select multiple rows in Jobs and choose **Compare Selected Results**. The
comparison reads versioned execution summaries. It shows settings and result
provenance side by side, and reports an energy range only when the recorded
backend, task, input structure, exchange-correlation, cutoff, k-mesh and energy
unit match. It never treats cross-backend absolute energies as directly
comparable.


## Material discovery (UI-06A)

The Material Discovery dock imports a versioned local candidate catalog,
filters by formula and required elements, applies optional numeric property
ranges with exact units, and displays source/method/evidence details.
The project catalog is stored at `.molecular-lab/materials.json`. No external
database is queried and missing properties are never inferred. See
[Material Catalog Format](../docs/MATERIAL_CATALOG_FORMAT.md) for the schema
and evidence categories.
