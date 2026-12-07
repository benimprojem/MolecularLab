<!--
Project: Molecular Lab
Version: 0.1
Rev.: 26
Status: QE BANDS, total DOS and atom/orbital PDOS workflow execution prototype; SCF/RELAX/VC_RELAX on QE and GPAW
-->

# Molecular Lab

**Molecular Lab** is a planned Windows desktop environment for exploring molecules, compounds, crystals, and functional materials through computational chemistry and materials-science workflows.

> **Project status:** Research prototype with verified real-solver smoke workflows. The repository includes 118-element identity/research facets, bounded molecular composition and graph discovery, optional RDKit conformers, an offline materials library, crystal/defect records, QE and GPAW periodic DFT execution, QE collinear fat bands, GPAW BANDS/DOS/PDOS, full-zone mesh/interpolation analysis, and a PySide6 desktop workspace. Real references include QE/GPAW silicon, seeded GPAW alpha-Fe, GPAW H2 vibration and Na2 optical response, and QE H2/O2 molecular relaxations. These are smoke validations, not broad scientific convergence or experimental validation. The real fcc-Al Fermi-surface mesh series is not yet converged (the small band-3 sheet remains mesh-sensitive). QE process-tree cancellation and cooperative GPAW safe-point cancellation/checkpointing are implemented; immediate interruption during active GPAW SCF, automatic restart recovery and configurable resource scheduling remain future work. Inverse discovery, general molecular chemistry, relativistic spinors, general response solvers, large-system workflows and metamaterial multiphysics also remain future work. See the [current project status](docs/PROJECT_STATUS.md) and [2026-12-07 project-wide audit](docs/PROJECT_AUDIT_2026-12-07.md).

## DFT validation resources

- [Fat-band implementation and plotting](docs/FAT_BANDS.md)
- [Real QE silicon validation procedure](docs/QE_REFERENCE_VALIDATION.md)

## 1. Project goal

Molecular Lab is intended to support two complementary discovery directions:

- **Forward discovery:** start with a set of available chemical elements and search for chemically plausible compositions, structures, and candidate compounds.
- **Inverse discovery:** start with desired material properties and constraints, then search for compositions, crystal structures, defects, and dopants that may satisfy them.

The scope is intended to include molecules, solids, crystals, and eventually liquid, gas, and phase-related investigations.

## 2. Discovery modes

### 2.1 Forward discovery — elements to candidates

The user selects the elements that may participate in a candidate system. Exact atom counts do not have to be supplied.

For example, an H/O search may explore bounded, chemically plausible compositions such as H₂O and H₂O₂, then consider possible structures and isomers. The search engine must not interpret every mathematical combination of atom counts as a valid molecule. Chemical constraints, charge, electron count, bonding, geometry, and computational screening must guide candidate generation.

The search space will be bounded by configurable limits such as maximum total atoms and maximum count per element. Candidates should be classified by evidence level, rather than presented as equally reliable discoveries.

### 2.2 Formula-based structure exploration

A user may also provide a fixed formula, such as H₂O₂, and ask the application to explore possible connectivity patterns, isomers, conformers, and geometries.

### 2.3 Inverse discovery — target properties to candidates

The user specifies desired properties and constraints. Possible targets include:

- Optical transmission, reflection, absorption, refractive index, phase, polarization, and response over selected wavelength ranges.
- Magnetic response, permeability, susceptibility, anisotropy, resonance, and magnetic losses.
- Electrical conductivity/resistivity, dielectric response, impedance, and breakdown behavior.
- Electronic structure, band gap, density of states, carrier concentration, and semiconductor/insulator/conductor behavior (with conditions and classification criteria stated).
- Mechanical properties such as hardness, brittleness, and elastic moduli.
- Thermal and phase stability under specified temperature and pressure.
- Defects, vacancies, substitutions, dopants, and compositional constraints such as cost, abundance, toxicity, and rare-element avoidance.

## 3. Scientific integrity

Molecular Lab must distinguish experimental validation, database support, theoretical calculation, heuristic screening, and hypothesis. A proposed structure is not a confirmed substance; a local minimum is not automatically thermodynamic or kinetic stability; and a prediction must not be presented as an experimental fact.

Every numerical result should preserve units, operating conditions, method, software/backend version, evidence, uncertainty interpretation, convergence status, and limitations where applicable.

## 4. Calculation architecture

The common solver orchestration contract lives in `molecular_lab/engines/calculation_protocol.py`. It separates electronic structure, electrical transport, magnetic response, and electromagnetic response.

Backend-neutral DFT settings are described in [docs/DFT_SETTINGS.md](docs/DFT_SETTINGS.md). The optional ASE conversion contract is described in [docs/ASE_BRIDGE.md](docs/ASE_BRIDGE.md). The Quantum ESPRESSO input writer is documented in [docs/QUANTUM_ESPRESSO.md](docs/QUANTUM_ESPRESSO.md), and the GPAW calculator preparation adapter is documented in [docs/GPAW.md](docs/GPAW.md). The common SCF and fixed-cell RELAX execution API is described in [docs/DFT_EXECUTION.md](docs/DFT_EXECUTION.md). Electronic-structure result schemas and their limits are described in [docs/ELECTRONIC_STRUCTURE.md](docs/ELECTRONIC_STRUCTURE.md) and [docs/CRYSTAL_STRUCTURES.md](docs/CRYSTAL_STRUCTURES.md). Cross-chat project progress and the active development roadmap are tracked in [docs/PROJECT_STATUS.md](docs/PROJECT_STATUS.md). See also [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md) and [docs/METAMATERIALS.md](docs/METAMATERIALS.md).

The common execution entry point is `execute_dft_calculation`, with explicit backend selection (`qe` or `gpaw`). SCF returns total energy. A successful fixed-cell RELAX returns the final total energy, a separate optimized `CrystalStructure`, and per-site forces in eV/angstrom. The original structure is not mutated. QE requires a local `pw.x` executable and all referenced UPF files in the caller's `pseudo` directory; its final coordinates and forces must be present in the output before a RELAX result is accepted. GPAW is imported lazily and uses ASE BFGS for ionic optimization. Both backends require an explicit force tolerance for RELAX. Variable-cell optimization is not yet exposed through the common execution API.

### Application dependencies

Dependencies are optional by workflow; importing the core data models does not install or launch scientific backends.

| Component / workflow | Dependencies |
|---|---|
| Core chemistry, formula and material models | Python standard library |
| RDKit graph-identification adapter | Optional **RDKit** |
| ASE structure bridge and QE input preparation | Optional **ASE** |
| Quantum ESPRESSO calculations | **ASE**, local QE executables (`pw.x`; additionally `bands.x`, `dos.x` or `projwfc.x` for the requested workflow), and compatible UPF files in `pseudo/` |
| QE/Wannier90 Bloch-overlap workflow | **QE `pw2wannier90.x` + Wannier90 `wannier90.x`**, plus the same QE NSCF save; requires a full regular mesh and explicit projection setup |
| GPAW calculations | **GPAW + ASE**, with the required GPAW PAW setups available locally |
| Automated tests | **pytest**; **RDKit** is installed only for the RDKit-enabled test job |
| Desktop UI | Optional **PySide6 / Qt** package in `ui/`; install with `python -m pip install -e ./ui` |

See [the dependency guide](docs/DEPENDENCIES.md) for component boundaries and setup notes. The initial desktop workspace is documented in [ui/README.md](ui/README.md).


## 5. Large systems and metamaterials

Large molecular systems require hierarchical fragment construction rather than exhaustive atom-by-atom enumeration. See [docs/LARGE_SYSTEMS.md](docs/LARGE_SYSTEMS.md) and [docs/FRAGMENTS.md](docs/FRAGMENTS.md).

Metamaterials are modeled as periodic geometries linked to constituent materials. Their optical, magnetic, electrical, and electronic responses are treated as distinct but potentially coupled physical domains. See [docs/METAMATERIALS.md](docs/METAMATERIALS.md).

## 6. Development principles

- Prefer bounded, deterministic, inspectable search procedures.
- Keep optional scientific packages behind adapters.
- Do not silently replace a requested method with a less accurate one.
- Keep units and provenance attached to every result.
- Distinguish search truncation from chemical rejection.
- Record model limitations and uncertainty instead of hiding them.
- Add tests for domain validation and backend boundaries before adding complex integrations.

## 7. Repository structure

- `molecular_lab/core/` — foundational domain models.
- `molecular_lab/chemistry/` — element data, formula parsing, and chemical diagnostics.
- `molecular_lab/engines/` — discovery engines and calculation orchestration.
- `molecular_lab/calculations/` — backend-neutral settings, ASE conversion, solver adapters, and explicit execution entry points.
- `molecular_lab/materials/` — metamaterial, electronic-structure, response, and classification records.
- `docs/` — architecture and scientific design notes.
- `tests/` — automated tests.

## 8. License

This project is distributed under the MIT License. See [LICENSE](LICENSE).
