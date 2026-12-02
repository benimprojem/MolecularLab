# Dependencies and Runtime Requirements

Molecular Lab keeps scientific backends optional. Core records and chemistry utilities should remain importable without installing a DFT engine, ASE, or RDKit. Install only the components required by the workflow being used.

## Python environment

- CI currently tests with **Python 3.11**.
- The repository does not yet publish package metadata or a pinned, unified runtime requirements file.
- Avoid treating the CI test environment as a complete scientific runtime environment.

## Component matrix

| Component | Required software | Notes |
|---|---|---|
| Core domain models and formula parsing | Python standard library | No scientific backend is loaded implicitly. |
| RDKit graph identification | RDKit (optional) | Used by the optional RDKit adapter. The core graph model does not require RDKit. |
| ASE structure bridge | ASE (optional) | Imported only when ASE conversion is requested. |
| Quantum ESPRESSO input preparation | ASE | ASE supplies atomic masses used for QE ATOMIC_SPECIES preparation. |
| Quantum ESPRESSO execution | QE installation, including pw.x; ASE; element-specific UPF files | Put pseudopotentials in the working directory's pseudo/ folder. Molecular Lab does not download or certify UPF files. |
| QE BANDS post-processing | bands.x | Required for conventional band-structure output. |
| QE total DOS post-processing | dos.x | Required for total DOS output. |
| QE projected DOS / fat bands | projwfc.x | Required for atom/orbital PDOS and the current fat-band projection workflow. |
| QE/Wannier90 Bloch-state overlaps | QE `pw2wannier90.x` and Wannier90 `wannier90.x` | Optional; requires a compatible full regular-mesh NSCF save, `.nnkp` setup and explicit projection configuration. No real overlap run has yet been validated. |
| GPAW execution | GPAW and ASE | GPAW must have access to the PAW setups required by the selected elements. QE UPF files are not GPAW setups. |
| Automated tests | pytest | RDKit is an optional test-matrix dependency; workflow tests mock external QE executables. |
| Desktop interface | Optional **PySide6** (Qt 6) | Install with `python -m pip install -e ./ui`; launch with `python -m molecular_lab_ui`. Core modules do not require PySide6. |

## Workflow-specific notes

### RDKit

RDKit is an optional graph-identification integration, not a mandatory dependency of the core package. Tests are run both with and without RDKit to preserve this boundary.

### ASE

ASE is used by the optional structure bridge and by the current QE/GPAW adapters. Importing unrelated core modules should not require ASE. Install ASE in the same Python environment that runs the relevant adapter.

### Quantum ESPRESSO

Install QE separately and ensure the required executables are discoverable through the process environment (for example, PATH) or the executable configuration accepted by the runner.

- SCF / RELAX / VC_RELAX require pw.x.
- BANDS additionally requires bands.x.
- Total DOS additionally requires dos.x.
- Atom/orbital PDOS and fat-band projections require projwfc.x.
- The selected UPF files must be present under working_directory/pseudo/ and must be scientifically compatible with the chosen functional, cutoff, and relativistic treatment.

The preflight checks executable and file availability; it does not prove runtime compatibility or scientific suitability.

### GPAW

Install GPAW and ASE using a supported environment for the target platform and numerical libraries. Confirm that the GPAW PAW setup data for every requested element is installed and accessible. The adapter does not use QE-style UPF files.

### Tests

The GitHub Actions test workflow uses Python 3.11 and installs pytest. A separate matrix job installs RDKit, while the other job runs without it. QE and GPAW are not installed in CI; external solver workflows are tested with mocked executables and synthetic outputs.

## Installation policy

A unified pyproject.toml / extras-based installation model has not yet been added. Until then, install optional dependencies explicitly in the environment for the workflow you intend to run. Do not infer that a passing CI run means QE, GPAW, their numerical libraries, or scientific data files are installed.

### Wannier90 overlap workflow

The optional Bloch-state overlap prototype requires both the Quantum ESPRESSO
`pw2wannier90.x` interface and Wannier90's `wannier90.x`. They must be
compatible builds. The workflow consumes a QE NSCF save and a matching
`.nnkp`; it is not part of the core installation and no executable is
installed or launched automatically. See [QE/Wannier90 overlap notes](QE_WANNIER_OVERLAPS.md).
