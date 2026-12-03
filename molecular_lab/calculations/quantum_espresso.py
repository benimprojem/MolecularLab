"""Quantum ESPRESSO pw.x input-deck generation (no solver execution).

The adapter intentionally supports a conservative first subset of periodic
calculations. Unsupported settings are rejected rather than silently dropped.
"""
from __future__ import annotations

from dataclasses import dataclass
from math import isfinite
import re
from types import MappingProxyType
from typing import Mapping

from molecular_lab.calculations.ase_bridge import to_ase_atoms
from molecular_lab.calculations.dft_settings import (
    BandPath,
    DFTCalculationSettings,
    DFTOutput,
    DFTTask,
    EnergyUnit,
    KPointScheme,
    SmearingScheme,
    EnergyCutoff,
    PseudopotentialReference,
)
from molecular_lab.structures.crystal import CrystalStructure
from molecular_lab.structures.molecule import MolecularStructure
from molecular_lab.chemistry.elements import get_element


class QuantumEspressoInputError(ValueError):
    """The requested settings cannot be represented safely in a pw.x input."""


@dataclass(frozen=True, slots=True)
class PreparedQEInput:
    input_text: str
    required_pseudopotentials: tuple[str, ...]
    warnings: tuple[str, ...] = ()


@dataclass(frozen=True, slots=True)
class PreparedQEPostprocessInput:
    input_text: str
    required_saved_calculation: str
    warnings: tuple[str, ...] = ()


_TOKEN_RE = re.compile(r"^[A-Za-z0-9_.+\-]+$")
_SMEARING_NAMES = {
    SmearingScheme.FERMI_DIRAC: "fermi-dirac",
    SmearingScheme.GAUSSIAN: "gaussian",
    SmearingScheme.METHFESSEL_PAXTON: "methfessel-paxton",
    SmearingScheme.COLD: "marzari-vanderbilt",
}
_RY_EV = 13.605693122994
_BOHR_ANGSTROM = 0.529177210903


def _token(value: str, field: str) -> str:
    if not isinstance(value, str) or not _TOKEN_RE.fullmatch(value):
        raise QuantumEspressoInputError(
            f"{field} must contain only letters, digits, underscore, dot, plus or hyphen"
        )
    return value


def _number(value: float) -> str:
    return f"{value:.12g}"


def _quoted_path(value: str, field: str) -> str:
    if not isinstance(value, str) or not value or any(c in value for c in ("\n", "\r", "'", "!")):
        raise QuantumEspressoInputError(f"{field} must be a non-empty safe path")
    return "'" + value.replace("\\", "/") + "'"


def prepare_pw_input(
    structure: CrystalStructure,
    settings: DFTCalculationSettings,
    *,
    prefix: str = "molecular_lab",
    outdir: str = "./tmp",
    pseudo_dir: str = "./pseudo",
) -> PreparedQEInput:
    """Build a pw.x input deck for SCF, RELAX, or VC-RELAX.

    ASE is required for this bridge because QE's ATOMIC_SPECIES card needs
    standard atomic masses. No pseudopotential file is opened or verified.
    """
    if not isinstance(structure, CrystalStructure):
        raise TypeError("structure must be a CrystalStructure")
    if not isinstance(settings, DFTCalculationSettings):
        raise TypeError("settings must be DFTCalculationSettings")

    if settings.task not in (
        DFTTask.SCF, DFTTask.RELAX, DFTTask.VC_RELAX, DFTTask.BANDS, DFTTask.DOS
    ):
        raise QuantumEspressoInputError("unsupported QE task")
    if settings.spin_orbit_coupling:
        raise QuantumEspressoInputError(
            "SOC input is not enabled until fully relativistic pseudopotential metadata is modeled"
        )
    if any(site.magnetic_moment_mu_b is not None for site in structure.sites):
        raise QuantumEspressoInputError(
            "site-resolved initial magnetic moments cannot yet be mapped safely to QE species"
        )
    if settings.pressure_gpa is not None and settings.task is not DFTTask.VC_RELAX:
        raise QuantumEspressoInputError("pressure_gpa is supported only for VC_RELAX")
    if settings.task is DFTTask.VC_RELAX and not all(structure.periodic_boundary_conditions):
        raise QuantumEspressoInputError(
            "VC_RELAX currently requires three-dimensional periodic boundary conditions"
        )
    supported_outputs = {
        DFTTask.SCF: {DFTOutput.TOTAL_ENERGY, DFTOutput.STRESS},
        DFTTask.RELAX: {DFTOutput.TOTAL_ENERGY, DFTOutput.FORCES, DFTOutput.STRESS},
        DFTTask.VC_RELAX: {DFTOutput.TOTAL_ENERGY, DFTOutput.FORCES, DFTOutput.STRESS},
        DFTTask.BANDS: {DFTOutput.BAND_STRUCTURE, DFTOutput.FAT_BAND_STRUCTURE},
        DFTTask.DOS: {DFTOutput.DENSITY_OF_STATES, DFTOutput.PROJECTED_DOS},
    }[settings.task]
    unsupported = set(settings.requested_outputs).difference(supported_outputs)
    if unsupported:
        names = ", ".join(sorted(item.value for item in unsupported))
        raise QuantumEspressoInputError(f"requested outputs are not implemented by this adapter: {names}")

    settings.validate_for_structure(structure)
    if settings.kpoint_mesh.scheme is not KPointScheme.MONKHORST_PACK:
        raise QuantumEspressoInputError(
            "this adapter currently accepts Monkhorst-Pack meshes only"
        )
    shifts = []
    for value in settings.kpoint_mesh.shift:
        if value not in (0.0, 1.0):
            raise QuantumEspressoInputError(
                "QE automatic k-point shifts must be exactly 0 or 1"
            )
        shifts.append(int(value))

    prefix = _token(prefix, "prefix")
    xc = _token(settings.exchange_correlation, "exchange_correlation")
    for element, pseudo in settings.pseudopotentials.items():
        _token(element, "pseudopotential element")
        _token(pseudo.file_name, f"{element} pseudopotential file_name")

    # The ASE bridge also enforces ordered, fully occupied sites and materialized defects.
    atoms = to_ase_atoms(structure)
    symbols = atoms.get_chemical_symbols()
    masses = atoms.get_masses()
    scaled = atoms.get_scaled_positions(wrap=False)
    cell = atoms.cell.array
    species = sorted(set(symbols))
    species_lines = []
    for element in species:
        index = symbols.index(element)
        species_lines.append(
            f"{element:4s} {_number(float(masses[index])):>14s} "
            f"{settings.pseudopotentials[element].file_name}"
        )

    calculation = {
        DFTTask.SCF: "scf",
        DFTTask.RELAX: "relax",
        DFTTask.VC_RELAX: "vc-relax",
        DFTTask.BANDS: "bands",
        DFTTask.DOS: "nscf",
    }[settings.task]
    cutoff_ry = settings.energy_cutoff.to(EnergyUnit.RYDBERG).value
    conv_thr_ry = settings.convergence.energy_tolerance_ev / _RY_EV
    force_thr_ry_bohr = None
    if settings.convergence.force_tolerance_ev_per_angstrom is not None:
        force_thr_ry_bohr = (
            settings.convergence.force_tolerance_ev_per_angstrom
            / _RY_EV
            * _BOHR_ANGSTROM
        )

    control = [
        "&CONTROL",
        f"  calculation = '{calculation}'",
        f"  prefix = '{prefix}'",
        f"  outdir = {_quoted_path(outdir, 'outdir')}",
        f"  pseudo_dir = {_quoted_path(pseudo_dir, 'pseudo_dir')}",
        f"  tprnfor = {'.true.' if settings.task in (DFTTask.RELAX, DFTTask.VC_RELAX) or DFTOutput.FORCES in settings.requested_outputs else '.false.'}",
        f"  tstress = {'.true.' if DFTOutput.STRESS in settings.requested_outputs or settings.task is DFTTask.VC_RELAX else '.false.'}",
    ]
    if force_thr_ry_bohr is not None:
        if settings.task is DFTTask.SCF:
            raise QuantumEspressoInputError(
                "force convergence tolerance is meaningful here only for RELAX or VC_RELAX"
            )
        control.append(f"  forc_conv_thr = {_number(force_thr_ry_bohr)}")
    control.extend(["/", ""])

    system = [
        "&SYSTEM",
        "  ibrav = 0",
        f"  nat = {len(symbols)}",
        f"  ntyp = {len(species)}",
        f"  ecutwfc = {_number(cutoff_ry)}",
        *([f"  ecutrho = {_number(settings.charge_density_cutoff.to(EnergyUnit.RYDBERG).value)}"] if settings.charge_density_cutoff is not None else []),
        f"  input_dft = '{xc}'",
    ]
    if structure.total_charge is not None:
        system.append(f"  tot_charge = {_number(float(structure.total_charge))}")
    if settings.number_of_bands is not None:
        system.append(f"  nbnd = {settings.number_of_bands}")
    if settings.spin_polarized:
        system.append("  nspin = 2")
        if settings.smearing is not None and settings.total_magnetization is None:
            if not any(value != 0.0 for value in settings.starting_magnetization.values()):
                raise QuantumEspressoInputError(
                    "spin-polarized smearing requires at least one nonzero starting_magnetization fraction"
                )
        for index, element in enumerate(species, start=1):
            if element in settings.starting_magnetization:
                system.append(
                    f"  starting_magnetization({index}) = "
                    f"{_number(float(settings.starting_magnetization[element]))}"
                )
        if settings.total_magnetization is not None:
            system.append(f"  tot_magnetization = {settings.total_magnetization}")
        elif settings.smearing is None:
            # QE 7.x requires a fixed total magnetization for LSDA with fixed occupations.
            system.append("  tot_magnetization = 0")
    if settings.smearing is not None:
        system.extend([
            "  occupations = 'smearing'",
            f"  smearing = '{_SMEARING_NAMES[settings.smearing.scheme]}'",
            f"  degauss = {_number(settings.smearing.width.to(EnergyUnit.RYDBERG).value)}",
        ])
    system.extend(["/", ""])

    electrons = [
        "&ELECTRONS",
        f"  conv_thr = {_number(conv_thr_ry)}",
        f"  electron_maxstep = {settings.convergence.max_scf_iterations}",
        "/",
        "",
    ]
    sections = control + system + electrons

    if settings.task in (DFTTask.RELAX, DFTTask.VC_RELAX):
        sections.extend(["&IONS", "  ion_dynamics = 'bfgs'", "/", ""])
    if settings.task is DFTTask.VC_RELAX:
        if settings.convergence.stress_tolerance_gpa is None:
            raise QuantumEspressoInputError(
                "VC_RELAX requires an explicit stress_tolerance_gpa"
            )
        sections.extend([
            "&CELL",
            "  cell_dynamics = 'bfgs'",
            f"  press_conv_thr = {_number(settings.convergence.stress_tolerance_gpa * 10.0)}",
        ])
        if settings.pressure_gpa is not None:
            sections.append(f"  press = {_number(settings.pressure_gpa * 10.0)}")
        sections.extend(["/", ""])

    sections.extend(["ATOMIC_SPECIES", *species_lines, "", "CELL_PARAMETERS angstrom"])
    sections.extend("  " + " ".join(_number(float(v)) for v in vector) for vector in cell)
    sections.extend(["", "ATOMIC_POSITIONS crystal"])
    sections.extend(
        f"  {symbol:4s} " + " ".join(_number(float(v)) for v in position)
        for symbol, position in zip(symbols, scaled)
    )
    sections.append("")
    if settings.task is DFTTask.BANDS:
        if settings.band_path is None:
            raise QuantumEspressoInputError(
                "QE BANDS input requires explicit BandPath vertices; a reference string alone is insufficient"
            )
        sections.extend(["K_POINTS crystal_b", str(len(settings.band_path.points))])
        for index, point in enumerate(settings.band_path.points):
            subdivisions = point.points_to_next if index < len(settings.band_path.points) - 1 else 0
            sections.append(
                "  " + " ".join(_number(value) for value in point.coordinates)
                + f" {subdivisions}"
            )
        sections.append("")
    else:
        sections.extend([
            "K_POINTS automatic",
            "  " + " ".join(str(v) for v in settings.kpoint_mesh.grid)
            + " " + " ".join(str(v) for v in shifts),
            "",
        ])

    warnings = [
        "Pseudopotential files are referenced by name but are not downloaded, opened or validated.",
        "The selected exchange-correlation identifier is passed to QE; availability in the installed QE build is not checked.",
    ]
    if settings.spin_polarized:
        warnings.append(
            "Spin-polarized mode is enabled, but no species-specific starting magnetization is generated."
        )
    if settings.temperature_kelvin is not None:
        warnings.append(
            "temperature_kelvin is retained as metadata only; this deck is not a finite-temperature DFT workflow."
        )
    if settings.task in (DFTTask.RELAX, DFTTask.VC_RELAX) and force_thr_ry_bohr is None:
        warnings.append(
            "No ionic force-convergence tolerance was supplied; QE's built-in default will be used."
        )
    if settings.task in (DFTTask.RELAX, DFTTask.VC_RELAX):
        warnings.append(
            "The backend-neutral energy tolerance maps to QE SCF conv_thr; QE ionic etot_conv_thr remains at its built-in default."
        )

    return PreparedQEInput(
        input_text="\n".join(sections),
        required_pseudopotentials=tuple(
            settings.pseudopotentials[element].file_name for element in species
        ),
        warnings=tuple(warnings),
    )



def prepare_qe_bands_postprocess_input(
    settings: DFTCalculationSettings,
    *,
    prefix: str = "molecular_lab",
    outdir: str = "./tmp",
    output_file: str = "molecular_lab.bands",
    spin_component: int | None = None,
    track_band_overlaps: bool | None = None,
) -> PreparedQEPostprocessInput:
    """Prepare bands.x input after a successful pw.x BANDS calculation."""
    if settings.task is not DFTTask.BANDS or settings.band_path is None:
        raise QuantumEspressoInputError("bands.x preparation requires a BANDS task with BandPath")
    prefix = _token(prefix, "prefix")
    if spin_component not in (None, 1, 2):
        raise QuantumEspressoInputError("spin_component must be 1 or 2")
    if track_band_overlaps is None:
        track_band_overlaps = settings.qe_band_overlap_tracking
    if not isinstance(track_band_overlaps, bool):
        raise QuantumEspressoInputError("track_band_overlaps must be boolean")
    if not output_file or any(c in output_file for c in ("\n", "\r", "'", "!")):
        raise QuantumEspressoInputError("output_file must be a safe non-empty filename")
    lines = [
        "&BANDS",
        f"  prefix = '{prefix}'",
        f"  outdir = {_quoted_path(outdir, 'outdir')}",
        f"  filband = '{output_file}'",
        f"  lsym = {'.false.' if track_band_overlaps else '.true.'}",
    ]
    if track_band_overlaps:
        lines.append("  no_overlap = .false.")
    if spin_component is not None:
        lines.append(f"  spin_component = {spin_component}")
    lines.extend(["/", ""])
    text = "\n".join(lines)
    return PreparedQEPostprocessInput(
        input_text=text,
        required_saved_calculation=f"{outdir.rstrip('/')}/{prefix}.save",
        warnings=(
            "bands.x input assumes a completed pw.x BANDS calculation in the same prefix and outdir.",
            *( ("QE overlap-based band ordering is enabled; symmetry classification is disabled.",) if track_band_overlaps else () ),
            "This helper prepares input only; it does not execute bands.x or parse its output.",
        ),
    )


def prepare_qe_dos_postprocess_input(
    settings: DFTCalculationSettings,
    *,
    prefix: str = "molecular_lab",
    outdir: str = "./tmp",
    output_file: str = "molecular_lab.dos",
) -> PreparedQEPostprocessInput:
    """Prepare dos.x input after a successful NSCF calculation.

    The SCF and NSCF pw.x stages must already have completed in the same
    prefix/outdir. This helper only creates dos.x input text.
    """
    if settings.task is not DFTTask.DOS or settings.dos is None:
        raise QuantumEspressoInputError("DOS post-processing requires a DOS task with DOSSettings")
    prefix = _token(prefix, "prefix")
    if any(c in output_file for c in ("\n", "\r", "'", "!")) or not output_file:
        raise QuantumEspressoInputError("output_file must be a safe non-empty filename")
    dos = settings.dos
    delta_ev = (dos.energy_max_ev - dos.energy_min_ev) / (dos.points - 1)
    text = "\n".join([
        "&DOS",
        f"  prefix = '{prefix}'",
        f"  outdir = {_quoted_path(outdir, 'outdir')}",
        f"  fildos = '{output_file}'",
        f"  Emin = {_number(dos.energy_min_ev)}",
        f"  Emax = {_number(dos.energy_max_ev)}",
        f"  DeltaE = {_number(delta_ev)}",
        f"  degauss = {_number(dos.broadening_ev / _RY_EV)}",
        "  ngauss = 0",
        "/",
        "",
    ])
    return PreparedQEPostprocessInput(
        input_text=text,
        required_saved_calculation=f"{outdir.rstrip('/')}/{prefix}.save",
        warnings=(
            "dos.x input assumes a completed compatible SCF/NSCF workflow in the same prefix and outdir.",
            "This helper prepares input only; it does not execute dos.x or parse its output.",
        ),
    )



def prepare_qe_fatband_projection_input(
    settings: DFTCalculationSettings,
    *,
    prefix: str = "molecular_lab",
    outdir: str = "./tmp",
) -> PreparedQEPostprocessInput:
    """Prepare projwfc.x for per-eigenstate projections of a completed BANDS run.

    projwfc.x writes atomic_proj.xml inside prefix.save. The XML stores the
    complex projector amplitudes for each band, k-point and spin channel.
    kresolveddos is deliberately not enabled: its energy-binned k-resolved DOS
    is a different product from the per-eigenstate weights required for fat bands.
    """
    if settings.task is not DFTTask.BANDS or settings.band_path is None:
        raise QuantumEspressoInputError(
            "fat-band projection requires a BANDS task with a structured BandPath"
        )
    if settings.spin_orbit_coupling:
        raise QuantumEspressoInputError(
            "fat-band projections do not yet support non-collinear/SOC spinor data"
        )
    prefix = _token(prefix, "prefix")
    text = "\n".join([
        "&PROJWFC",
        f"  prefix = '{prefix}'",
        f"  outdir = {_quoted_path(outdir, 'outdir')}",
        "  lsym = .false.",
        "/",
        "",
    ])
    return PreparedQEPostprocessInput(
        input_text=text,
        required_saved_calculation=f"{outdir.rstrip('/')}/{prefix}.save",
        warnings=(
            "projwfc.x must read the same completed pw.x BANDS wavefunctions used by bands.x.",
            "atomic_proj.xml contains raw per-state projections; these are distinct from energy-binned PDOS.",
            "Collinear spin-polarized calculations retain separate spin-up and spin-down channels.",
            "The caller must preserve original QE eigenstate ordering when joining weights to energies.",
        ),
    )

def prepare_qe_projected_dos_postprocess_input(
    settings: DFTCalculationSettings,
    *,
    prefix: str = "molecular_lab",
    outdir: str = "./tmp",
    pdos_prefix: str = "molecular_lab.pdos",
) -> PreparedQEPostprocessInput:
    """Prepare projwfc.x input after a compatible SCF and NSCF calculation."""
    if settings.task is not DFTTask.DOS or settings.dos is None:
        raise QuantumEspressoInputError("projected DOS requires a DOS task with DOSSettings")
    prefix = _token(prefix, "prefix")
    if not pdos_prefix or any(c in pdos_prefix for c in ("\n", "\r", "'", "!")):
        raise QuantumEspressoInputError("pdos_prefix must be a safe non-empty filename prefix")
    dos = settings.dos
    delta_ev = (dos.energy_max_ev - dos.energy_min_ev) / (dos.points - 1)
    text = "\n".join([
        "&PROJWFC",
        f"  prefix = '{prefix}'",
        f"  outdir = {_quoted_path(outdir, 'outdir')}",
        f"  filpdos = '{pdos_prefix}'",
        f"  Emin = {_number(dos.energy_min_ev)}",
        f"  Emax = {_number(dos.energy_max_ev)}",
        f"  DeltaE = {_number(delta_ev)}",
        f"  degauss = {_number(dos.broadening_ev / _RY_EV)}",
        "  ngauss = 0",
        "/",
        "",
    ])
    return PreparedQEPostprocessInput(
        input_text=text,
        required_saved_calculation=f"{outdir.rstrip('/')}/{prefix}.save",
        warnings=(
            "projwfc.x requires compatible saved NSCF wavefunctions in the same prefix and outdir.",
            "Atomic projections depend on the pseudopotential's atomic wavefunctions and are not a unique observable decomposition.",
        ),
    )


@dataclass(frozen=True, slots=True)
class MolecularQESettings:
    """Conservative pw.x settings for an isolated molecule in a cubic box."""
    exchange_correlation: str
    energy_cutoff: EnergyCutoff
    pseudopotentials: Mapping[str, PseudopotentialReference]
    task: str = "scf"
    vacuum_angstrom: float = 8.0
    charge_density_cutoff: EnergyCutoff | None = None
    energy_tolerance_ev: float = 1e-6
    force_tolerance_ev_per_angstrom: float = 0.02
    max_scf_iterations: int = 150
    max_ionic_steps: int = 100

    def __post_init__(self) -> None:
        if self.task not in {"scf", "relax"}:
            raise QuantumEspressoInputError("molecular QE task must be 'scf' or 'relax'")
        if not self.exchange_correlation.strip():
            raise QuantumEspressoInputError("exchange_correlation cannot be empty")
        if not isinstance(self.energy_cutoff, EnergyCutoff):
            raise TypeError("energy_cutoff must be EnergyCutoff")
        if self.charge_density_cutoff is not None:
            if not isinstance(self.charge_density_cutoff, EnergyCutoff):
                raise TypeError("charge_density_cutoff must be EnergyCutoff or None")
            if self.charge_density_cutoff.value_ev < self.energy_cutoff.value_ev:
                raise QuantumEspressoInputError(
                    "charge_density_cutoff must be >= energy_cutoff"
                )
        for name, value in (
            ("vacuum_angstrom", self.vacuum_angstrom),
            ("energy_tolerance_ev", self.energy_tolerance_ev),
            ("force_tolerance_ev_per_angstrom", self.force_tolerance_ev_per_angstrom),
        ):
            if isinstance(value, bool) or not isinstance(value, (int, float)) or not isfinite(value) or value <= 0:
                raise QuantumEspressoInputError(f"{name} must be finite and positive")
        for name, value in (
            ("max_scf_iterations", self.max_scf_iterations),
            ("max_ionic_steps", self.max_ionic_steps),
        ):
            if isinstance(value, bool) or not isinstance(value, int) or value < 1:
                raise QuantumEspressoInputError(f"{name} must be a positive integer")
        pseudo = dict(self.pseudopotentials)
        if any(not isinstance(value, PseudopotentialReference) for value in pseudo.values()):
            raise TypeError("pseudopotentials must contain PseudopotentialReference values")
        if any(key != value.element for key, value in pseudo.items()):
            raise QuantumEspressoInputError("pseudopotential keys must match their element")
        object.__setattr__(self, "pseudopotentials", MappingProxyType(pseudo))


def _qe_molecular_atomic_mass(element: str) -> float:
    """Return ASE's standard atomic mass for a canonical element symbol."""
    try:
        from ase.data import atomic_masses
    except ImportError as exc:
        raise RuntimeError("ASE is required to prepare Quantum ESPRESSO molecular inputs") from exc
    return float(atomic_masses[get_element(element).atomic_number])


def prepare_qe_molecular_input(
    structure: MolecularStructure,
    settings: MolecularQESettings,
    *,
    prefix: str = "molecular_lab_molecule",
    outdir: str = "./tmp",
    pseudo_dir: str = "./pseudo",
) -> PreparedQEInput:
    """Prepare a pw.x isolated-molecule SCF/RELAX deck.

    Uses a centered cubic supercell, Gamma-only sampling and QE's
    Martyna-Tuckerman isolated-system correction. This is input generation only;
    vacuum, cutoff and pseudopotential convergence remain the caller's duty.
    """
    if not isinstance(structure, MolecularStructure):
        raise TypeError("structure must be MolecularStructure")
    if not isinstance(settings, MolecularQESettings):
        raise TypeError("settings must be MolecularQESettings")
    if structure.net_charge is None or structure.spin_multiplicity is None:
        raise QuantumEspressoInputError(
            "molecular net_charge and spin_multiplicity must be explicit"
        )
    prefix = _token(prefix, "prefix")
    xc = _token(settings.exchange_correlation, "exchange_correlation")
    species = sorted({atom.element for atom in structure.atoms})
    missing = set(species).difference(settings.pseudopotentials)
    if missing:
        raise QuantumEspressoInputError(
            "missing pseudopotentials for: " + ", ".join(sorted(missing))
        )
    for element in species:
        _token(settings.pseudopotentials[element].file_name, f"{element} pseudopotential file_name")

    electron_count = sum(get_element(atom.element).atomic_number for atom in structure.atoms) - structure.net_charge
    unpaired = structure.spin_multiplicity - 1
    if electron_count < 1 or unpaired > electron_count or (electron_count - unpaired) % 2:
        raise QuantumEspressoInputError(
            f"charge/multiplicity are incompatible with {electron_count} electrons"
        )

    coordinates = [atom.cartesian_coordinates_angstrom for atom in structure.atoms]
    minima = [min(point[axis] for point in coordinates) for axis in range(3)]
    maxima = [max(point[axis] for point in coordinates) for axis in range(3)]
    spans = [maxima[axis] - minima[axis] for axis in range(3)]
    side = max(spans) + 2.0 * settings.vacuum_angstrom
    padding = [(side - span) / 2.0 for span in spans]
    centered = [
        tuple(coordinates[index][axis] - minima[axis] + padding[axis] for axis in range(3))
        for index in range(len(coordinates))
    ]

    masses = {element: _qe_molecular_atomic_mass(element) for element in species}
    species_lines = [
        f"{element:4s} {_number(masses[element]):>14s} "
        f"{settings.pseudopotentials[element].file_name}"
        for element in species
    ]
    cutoff_ry = settings.energy_cutoff.to(EnergyUnit.RYDBERG).value
    conv_thr_ry = settings.energy_tolerance_ev / _RY_EV
    force_thr_ry_bohr = (
        settings.force_tolerance_ev_per_angstrom / _RY_EV * _BOHR_ANGSTROM
    )
    control = [
        "&CONTROL",
        f"  calculation = '{settings.task}'",
        f"  prefix = '{prefix}'",
        f"  outdir = {_quoted_path(outdir, 'outdir')}",
        f"  pseudo_dir = {_quoted_path(pseudo_dir, 'pseudo_dir')}",
        f"  tprnfor = {'.true.' if settings.task == 'relax' else '.false.'}",
    ]
    if settings.task == "relax":
        control.extend([
            f"  forc_conv_thr = {_number(force_thr_ry_bohr)}",
            f"  etot_conv_thr = {_number(settings.energy_tolerance_ev / _RY_EV)}",
            f"  nstep = {settings.max_ionic_steps}",
        ])
    control.extend(["/", ""])

    system = [
        "&SYSTEM",
        "  ibrav = 0",
        f"  nat = {len(structure.atoms)}",
        f"  ntyp = {len(species)}",
        f"  ecutwfc = {_number(cutoff_ry)}",
        *([f"  ecutrho = {_number(settings.charge_density_cutoff.to(EnergyUnit.RYDBERG).value)}"] if settings.charge_density_cutoff is not None else []),
        f"  input_dft = '{xc}'",
        "  assume_isolated = 'mt'",
        "  occupations = 'fixed'",
        "  nosym = .true.",
        f"  tot_charge = {_number(float(structure.net_charge))}",
    ]
    if structure.spin_multiplicity > 1:
        system.extend(["  nspin = 2", f"  tot_magnetization = {unpaired}"])
    system.extend(["/", ""])

    electrons = [
        "&ELECTRONS",
        f"  conv_thr = {_number(conv_thr_ry)}",
        f"  electron_maxstep = {settings.max_scf_iterations}",
        "/",
        "",
    ]
    sections = control + system + electrons
    if settings.task == "relax":
        sections.extend([
            "&IONS",
            "  ion_dynamics = 'bfgs'",
            "/",
            "",
        ])
    sections.extend(["ATOMIC_SPECIES", *species_lines, "", "CELL_PARAMETERS angstrom"])
    sections.extend([
        f"  {_number(side)} 0 0",
        f"  0 {_number(side)} 0",
        f"  0 0 {_number(side)}",
        "",
        "ATOMIC_POSITIONS angstrom",
    ])
    sections.extend(
        f"  {atom.element:4s} " + " ".join(_number(value) for value in position)
        for atom, position in zip(structure.atoms, centered)
    )
    sections.extend(["", "K_POINTS gamma", ""])
    return PreparedQEInput(
        input_text="\n".join(sections),
        required_pseudopotentials=tuple(
            settings.pseudopotentials[element].file_name for element in species
        ),
        warnings=(
            "Molecular input uses a cubic supercell, Gamma-only sampling and the QE Martyna-Tuckerman isolated-system correction.",
            "The requested vacuum padding, plane-wave cutoffs and pseudopotentials require system-specific convergence checks.",
            "Charged molecules use QE tot_charge; electrostatic finite-size behavior must be checked against vacuum/cell convergence.",
            "Open-shell multiplicity is mapped to collinear nspin=2 and tot_magnetization=multiplicity-1; local spin density is not prescribed.",
            "This function prepares an input deck only; it does not execute pw.x or parse convergence/results.",
        ),
    )
