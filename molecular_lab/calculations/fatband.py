"""Backend-neutral fat-band records and QE projection-to-band mapping."""
from __future__ import annotations

from dataclasses import dataclass, replace
from math import isfinite
from typing import Mapping

from molecular_lab.calculations.qe_projection import QEAtomicProjectionData
from molecular_lab.materials.electronic_structure import BandStructureData, KPoint
from molecular_lab.structures.crystal import CrystalStructure


@dataclass(frozen=True, slots=True)
class FatBandContribution:
    """Projection weight grouped by atom and angular-momentum projector."""

    atom_index: int
    element: str
    angular_momentum: int
    magnetic_number: int | None
    total_angular_momentum: float | None
    orbital_label: str
    source_wavefunction_indices: tuple[int, ...]
    raw_weight: float

    def __post_init__(self) -> None:
        if self.atom_index < 1:
            raise ValueError("atom_index must be one-based and positive")
        if not self.element or not self.orbital_label:
            raise ValueError("element and orbital_label cannot be empty")
        if not self.source_wavefunction_indices:
            raise ValueError("at least one source wavefunction index is required")
        if not isfinite(self.raw_weight) or self.raw_weight < 0:
            raise ValueError("raw_weight must be finite and non-negative")


@dataclass(frozen=True, slots=True)
class FatBandPoint:
    """One spin-resolved band eigenstate at one sampled k-point."""

    kpoint_index: int
    band_index: int
    spin_channel: str
    energy_ev: float
    contributions: tuple[FatBandContribution, ...]

    def __post_init__(self) -> None:
        if self.kpoint_index < 0 or self.band_index < 1:
            raise ValueError("kpoint_index is zero-based; band_index is one-based")
        if not self.spin_channel or not isfinite(self.energy_ev):
            raise ValueError("spin_channel and finite energy are required")
        object.__setattr__(self, "contributions", tuple(self.contributions))

    @property
    def total_projected_weight(self) -> float:
        """Raw sum of retained projector weights; not forced to one."""
        return sum(item.raw_weight for item in self.contributions)


@dataclass(frozen=True, slots=True)
class FatBandProjectionWarning:
    """Advisory about a suspicious raw projection-weight total or component."""

    code: str
    message: str
    kpoint_index: int
    band_index: int
    spin_channel: str
    observed_value: float
    threshold: float

    def __post_init__(self) -> None:
        if not self.code.strip() or not self.message.strip() or not self.spin_channel.strip():
            raise ValueError("projection warning code, message and spin channel are required")
        if (isinstance(self.kpoint_index, bool) or not isinstance(self.kpoint_index, int)
                or self.kpoint_index < 0 or isinstance(self.band_index, bool)
                or not isinstance(self.band_index, int) or self.band_index < 1):
            raise ValueError("projection warning state indices are invalid")
        if (not isfinite(self.observed_value) or not isfinite(self.threshold)
                or self.observed_value < 0 or self.threshold < 0):
            raise ValueError("projection warning values must be finite and non-negative")


@dataclass(frozen=True, slots=True)
class FatBandDataset:
    """Band energies and atom/orbital weights on the same sampled k-point grid."""

    kpoints: tuple[KPoint, ...]
    spin_channels: tuple[str, ...]
    number_of_bands: int
    points: tuple[FatBandPoint, ...]
    method: str = "Quantum ESPRESSO projwfc.x atomic projections"
    notes: tuple[str, ...] = ()
    projection_warnings: tuple[FatBandProjectionWarning, ...] = ()

    def __post_init__(self) -> None:
        kpoints = tuple(self.kpoints)
        spins = tuple(self.spin_channels)
        points = tuple(self.points)
        if (not kpoints or not spins or isinstance(self.number_of_bands, bool)
                or not isinstance(self.number_of_bands, int) or self.number_of_bands < 1):
            raise ValueError("fat-band dataset requires k-points, spins, and a positive integer band count")
        if len(spins) != len(set(spins)) or any(not spin.strip() for spin in spins):
            raise ValueError("fat-band spin channels must be non-empty and unique")
        expected = {
            (k, spin, band)
            for k in range(len(kpoints))
            for spin in spins
            for band in range(1, self.number_of_bands + 1)
        }
        observed = [(p.kpoint_index, p.spin_channel, p.band_index) for p in points]
        if len(observed) != len(set(observed)):
            raise ValueError("fat-band dataset contains duplicate state keys")
        if set(observed) != expected:
            raise ValueError("fat-band dataset state grid is incomplete or out of range")
        atom_elements: dict[int, str] = {}
        for point in points:
            seen_contributions: set[tuple] = set()
            for contribution in point.contributions:
                previous = atom_elements.setdefault(contribution.atom_index, contribution.element)
                if previous != contribution.element:
                    raise ValueError(
                        f"atom {contribution.atom_index} has conflicting element labels"
                    )
                key = (
                    contribution.atom_index, contribution.angular_momentum,
                    contribution.magnetic_number, contribution.total_angular_momentum,
                )
                if key in seen_contributions:
                    raise ValueError("duplicate atom/orbital contribution in one fat-band state")
                seen_contributions.add(key)
                source_indices = contribution.source_wavefunction_indices
                if (not source_indices or len(source_indices) != len(set(source_indices))
                        or any(isinstance(index, bool) or not isinstance(index, int) or index < 1
                               for index in source_indices)):
                    raise ValueError("source wavefunction indices must be unique positive integers")
        object.__setattr__(self, "kpoints", kpoints)
        object.__setattr__(self, "spin_channels", spins)
        warnings = tuple(self.projection_warnings)
        if any(not isinstance(item, FatBandProjectionWarning) for item in warnings):
            raise ValueError("projection_warnings must contain FatBandProjectionWarning records")
        object.__setattr__(self, "points", points)
        object.__setattr__(self, "notes", tuple(self.notes))
        object.__setattr__(self, "projection_warnings", warnings)


def _orbital_label(angular_momentum: int, magnetic_number: int | None) -> str:
    if magnetic_number is None:
        return {0: "s", 1: "p", 2: "d", 3: "f"}.get(
            angular_momentum, f"l={angular_momentum}"
        )
    return f"l={angular_momentum},m={magnetic_number}"


def build_band_index_mapping_by_energy(
    original: BandStructureData,
    reordered: BandStructureData,
    *,
    tolerance_ev: float = 1e-4,
) -> dict[tuple[int, str, int], int]:
    """Map original eigenstate band indices to bands.x reordered indices.

    Energies are used only as a safe bridge between the two outputs. Every
    original state must have exactly one reordered-energy match at the same
    k-point and spin. Degenerate/near-degenerate matches are rejected rather
    than assigned arbitrarily.
    """
    if (isinstance(tolerance_ev, bool) or not isinstance(tolerance_ev, (int, float))
            or not isfinite(tolerance_ev) or tolerance_ev < 0):
        raise ValueError("tolerance_ev must be a finite non-negative number")
    if len(original.kpoints) != len(reordered.kpoints):
        raise ValueError("Cannot map band indices: k-point counts differ")
    if len(original.channels) != len(reordered.channels):
        raise ValueError("Cannot map band indices: spin-channel counts differ")

    aliases = {
        "total": ("total", "non_spin_polarized"),
        "non_spin_polarized": ("non_spin_polarized", "total"),
        "spin_up": ("spin_up", "up"),
        "up": ("up", "spin_up"),
        "spin_down": ("spin_down", "down"),
        "down": ("down", "spin_down"),
    }
    reordered_by_name = {channel.spin_channel: channel for channel in reordered.channels}
    mapping: dict[tuple[int, str, int], int] = {}
    used_channels: set[str] = set()
    for original_channel in original.channels:
        candidates = aliases.get(
            original_channel.spin_channel, (original_channel.spin_channel,)
        )
        name = next((item for item in candidates if item in reordered_by_name), None)
        if name is None or name in used_channels:
            raise ValueError(
                f"Cannot uniquely map reordered spin channel for {original_channel.spin_channel!r}"
            )
        used_channels.add(name)
        reordered_channel = reordered_by_name[name]
        if original_channel.band_count != reordered_channel.band_count:
            raise ValueError("Cannot map band indices: band counts differ")
        for kpoint_index in range(len(original.kpoints)):
            target_energies = [
                row[kpoint_index] for row in reordered_channel.energies_ev
            ]
            used_targets: set[int] = set()
            for source_band_index, source_row in enumerate(
                original_channel.energies_ev, start=1
            ):
                source_energy = source_row[kpoint_index]
                matches = [
                    target_index for target_index, target_energy in enumerate(
                        target_energies, start=1
                    )
                    if abs(source_energy - target_energy) <= tolerance_ev
                ]
                if len(matches) != 1 or matches[0] in used_targets:
                    raise ValueError(
                        "Ambiguous QE overlap band-index mapping at "
                        f"k-point {kpoint_index}, spin {original_channel.spin_channel!r}, "
                        f"original band {source_band_index}: found {len(matches)} "
                        "unique energy matches. Degenerate states cannot be mapped "
                        "safely from eigenvalues alone."
                    )
                target_band_index = matches[0]
                used_targets.add(target_band_index)
                mapping[(kpoint_index, original_channel.spin_channel, source_band_index)] = (
                    target_band_index
                )
            if len(used_targets) != original_channel.band_count:
                raise ValueError(
                    f"Incomplete QE overlap band-index mapping at k-point {kpoint_index}"
                )
    return mapping


def build_fatband_dataset(
    bands: BandStructureData,
    projections: QEAtomicProjectionData,
    *,
    structure: CrystalStructure | None = None,
    band_index_mapping: Mapping[tuple[int, str, int], int] | None = None,
) -> FatBandDataset:
    """Join projections to energies by k-point order, band index and spin.

    Both inputs must originate from the same saved pw.x calculation and have
    identical k-point ordering. This function validates dimensions and labels;
    it cannot prove coordinate identity when the projection file omits a
    reciprocal-space grid.
    """
    if structure is not None:
        expected_elements = {
            index: site.element for index, site in enumerate(structure.sites, start=1)
        }
        observed_elements: dict[int, str] = {}
        for wavefunction in projections.atomic_wavefunctions:
            previous = observed_elements.setdefault(wavefunction.atom_index, wavefunction.element)
            if previous != wavefunction.element:
                raise ValueError(
                    f"Projection metadata has conflicting elements for atom {wavefunction.atom_index}"
                )
        if set(observed_elements) != set(expected_elements):
            raise ValueError(
                "Projection atom indices do not cover the input crystal structure "
                f"({len(observed_elements)} projector atoms vs {len(expected_elements)} structure sites)"
            )
        for atom_index, expected_element in expected_elements.items():
            if observed_elements[atom_index] != expected_element:
                raise ValueError(
                    f"Projection atom {atom_index} is {observed_elements[atom_index]}, "
                    f"but input structure site {atom_index} is {expected_element}"
                )

    if len(bands.kpoints) != projections.number_of_kpoints:
        raise ValueError("Band structure and atomic projections have different k-point counts")
    if len(bands.channels) != len(projections.spin_channels):
        raise ValueError("Band structure and atomic projections have different spin-channel counts")

    band_by_spin = {channel.spin_channel: channel for channel in bands.channels}
    aliases = {
        "total": ("total", "non_spin_polarized"),
        "spin_up": ("spin_up", "up"),
        "spin_down": ("spin_down", "down"),
    }
    resolved: dict[str, str] = {}
    for projection_spin in projections.spin_channels:
        candidates = aliases.get(projection_spin, (projection_spin,))
        match = next((name for name in candidates if name in band_by_spin), None)
        if match is None:
            raise ValueError(f"No matching band spin channel for projection channel {projection_spin!r}")
        resolved[projection_spin] = match
    if len(set(resolved.values())) != len(resolved):
        raise ValueError("Spin-channel aliases do not map one-to-one")

    number_of_bands = projections.number_of_bands
    for projection_spin, band_spin in resolved.items():
        channel = band_by_spin[band_spin]
        if channel.band_count != number_of_bands:
            raise ValueError(f"Band count mismatch for spin channel {projection_spin}")
        if channel.kpoint_count != projections.number_of_kpoints:
            raise ValueError(f"K-point count mismatch for spin channel {projection_spin}")

    source_band_by_target: dict[tuple[int, str, int], int] = {}
    if band_index_mapping is not None:
        expected_mapping_keys = {
            (kpoint_index, band_spin, source_band)
            for projection_spin, band_spin in resolved.items()
            for kpoint_index in range(projections.number_of_kpoints)
            for source_band in range(1, number_of_bands + 1)
        }
        if set(band_index_mapping) != expected_mapping_keys:
            raise ValueError("band_index_mapping must cover every k-point, spin and source band")
        for projection_spin, band_spin in resolved.items():
            for kpoint_index in range(projections.number_of_kpoints):
                targets = [
                    band_index_mapping[(kpoint_index, band_spin, source_band)]
                    for source_band in range(1, number_of_bands + 1)
                ]
                if (any(isinstance(value, bool) or not isinstance(value, int)
                        or value < 1 or value > number_of_bands for value in targets)
                        or len(set(targets)) != number_of_bands):
                    raise ValueError(
                        f"band_index_mapping is not a one-to-one mapping at k-point {kpoint_index}"
                    )
                for source_band, target_band in enumerate(targets, start=1):
                    source_band_by_target[(kpoint_index, band_spin, target_band)] = source_band

    wavefunctions = {item.index: item for item in projections.atomic_wavefunctions}
    grouped: dict[tuple, dict[str, object]] = {}
    for coefficient in projections.coefficients:
        wfc = wavefunctions.get(coefficient.atomic_wfc_index)
        if wfc is None:
            raise ValueError(
                f"Projection references unknown atomic wavefunction {coefficient.atomic_wfc_index}"
            )
        label = _orbital_label(wfc.angular_momentum, wfc.magnetic_number)
        key = (
            coefficient.kpoint_index, coefficient.spin_channel,
            coefficient.band_index, wfc.atom_index, wfc.element,
            wfc.angular_momentum, wfc.magnetic_number, wfc.total_angular_momentum, label,
        )
        aggregate = grouped.setdefault(key, {"weight": 0.0, "wfcs": set()})
        aggregate["weight"] = float(aggregate["weight"]) + coefficient.weight
        aggregate["wfcs"].add(coefficient.atomic_wfc_index)

    points: list[FatBandPoint] = []
    for spin in projections.spin_channels:
        channel = band_by_spin[resolved[spin]]
        for band_index in range(1, number_of_bands + 1):
            for kpoint_index in range(projections.number_of_kpoints):
                source_band_index = (
                    source_band_by_target[(kpoint_index, resolved[spin], band_index)]
                    if band_index_mapping is not None else band_index
                )
                contributions = []
                for key, aggregate in grouped.items():
                    (key_k, key_spin, key_band, atom, element,
                     angular, magnetic, total_j, label) = key
                    if (key_k, key_spin, key_band) != (kpoint_index, spin, source_band_index):
                        continue
                    contributions.append(FatBandContribution(
                        atom_index=atom,
                        element=element,
                        angular_momentum=angular,
                        magnetic_number=magnetic,
                        total_angular_momentum=total_j,
                        orbital_label=label,
                        source_wavefunction_indices=tuple(sorted(aggregate["wfcs"])),
                        raw_weight=float(aggregate["weight"]),
                    ))
                contributions.sort(key=lambda item: (
                    item.atom_index, item.angular_momentum,
                    -1 if item.magnetic_number is None else item.magnetic_number,
                ))
                points.append(FatBandPoint(
                    kpoint_index=kpoint_index,
                    band_index=band_index,
                    spin_channel=spin,
                    energy_ev=channel.energies_ev[band_index - 1][kpoint_index],
                    contributions=tuple(contributions),
                ))

    dataset = FatBandDataset(
        kpoints=bands.kpoints,
        spin_channels=projections.spin_channels,
        number_of_bands=number_of_bands,
        points=tuple(points),
        notes=(
            "Projection weights are raw |c|^2 values summed over matching atomic wavefunctions.",
            "Weights are not normalized; completeness depends on the pseudopotential projector basis.",
            "The join assumes identical k-point ordering from the same saved pw.x calculation.",
            *( ("Projection indices were mapped to QE overlap-reordered bands by unique eigenvalue matches.",) if band_index_mapping is not None else () ),
            "Band energies and k-point coordinates come from BandStructureData.",
        ),
    )
    return replace(
        dataset,
        projection_warnings=diagnose_fatband_projection_weights(dataset),
    )

def validate_band_energy_spectra(
    reference: BandStructureData,
    comparison: BandStructureData,
    *,
    tolerance_ev: float = 1e-4,
) -> None:
    """Check per-k-point eigenvalue spectra without assuming band ordering.

    QE's bands.x may reorder band indices to improve visual continuity, while
    projwfc.x reports the original pw.x eigenstate order. Sorting energies
    independently at each k-point permits a spectrum-level comparison without
    pretending to recover state identity.
    """
    if (isinstance(tolerance_ev, bool) or not isinstance(tolerance_ev, (int, float))
            or not isfinite(tolerance_ev) or tolerance_ev < 0):
        raise ValueError("tolerance_ev must be a finite non-negative number")
    if len(reference.kpoints) != len(comparison.kpoints):
        raise ValueError("Band spectra have different k-point counts")
    if len(reference.channels) != len(comparison.channels):
        raise ValueError("Band spectra have different spin-channel counts")

    aliases = {
        "total": ("total", "non_spin_polarized"),
        "non_spin_polarized": ("non_spin_polarized", "total"),
        "spin_up": ("spin_up", "up"),
        "up": ("up", "spin_up"),
        "spin_down": ("spin_down", "down"),
        "down": ("down", "spin_down"),
    }
    comparison_by_name = {channel.spin_channel: channel for channel in comparison.channels}
    used: set[str] = set()
    for reference_channel in reference.channels:
        candidates = aliases.get(reference_channel.spin_channel, (reference_channel.spin_channel,))
        name = next((item for item in candidates if item in comparison_by_name), None)
        if name is None or name in used:
            raise ValueError(
                f"No unique matching spin channel for {reference_channel.spin_channel!r}"
            )
        used.add(name)
        comparison_channel = comparison_by_name[name]
        if reference_channel.band_count != comparison_channel.band_count:
            raise ValueError(
                f"Band count differs in spin channel {reference_channel.spin_channel!r}"
            )
        for kpoint_index in range(len(reference.kpoints)):
            reference_energies = sorted(band[kpoint_index] for band in reference_channel.energies_ev)
            comparison_energies = sorted(band[kpoint_index] for band in comparison_channel.energies_ev)
            maximum_deviation = max(
                (abs(left - right) for left, right in zip(reference_energies, comparison_energies)),
                default=0.0,
            )
            if maximum_deviation > tolerance_ev:
                raise ValueError(
                    "Band eigenvalue spectra disagree at k-point "
                    f"{kpoint_index} for spin {reference_channel.spin_channel!r}: "
                    f"maximum deviation {maximum_deviation:.6g} eV exceeds "
                    f"tolerance {tolerance_ev:.6g} eV"
                )

@dataclass(frozen=True, slots=True)
class FatBandProjectionWarning:
    """Advisory about a suspicious raw projection-weight total or component."""

    code: str
    message: str
    kpoint_index: int
    band_index: int
    spin_channel: str
    observed_value: float
    threshold: float

    def __post_init__(self) -> None:
        if not self.code.strip() or not self.message.strip() or not self.spin_channel.strip():
            raise ValueError("projection warning code, message and spin channel are required")
        if (isinstance(self.kpoint_index, bool) or not isinstance(self.kpoint_index, int)
                or self.kpoint_index < 0 or isinstance(self.band_index, bool)
                or not isinstance(self.band_index, int) or self.band_index < 1):
            raise ValueError("projection warning state indices are invalid")
        if not isfinite(self.observed_value) or not isfinite(self.threshold):
            raise ValueError("projection warning values must be finite")


def diagnose_fatband_projection_weights(
    dataset: FatBandDataset,
    *,
    zero_weight_tolerance: float = 1e-12,
    high_total_weight_threshold: float = 1.0,
    high_contribution_weight_threshold: float = 1.0,
) -> tuple[FatBandProjectionWarning, ...]:
    """Return advisory warnings; thresholds are heuristics, not physical limits.

    Raw projector weights are intentionally not normalized. Values above one
    can occur with incomplete/non-orthogonal projector descriptions, so this
    routine reports them for inspection and never rejects or rescales data.
    """
    thresholds = (
        zero_weight_tolerance,
        high_total_weight_threshold,
        high_contribution_weight_threshold,
    )
    if any(
        isinstance(value, bool) or not isinstance(value, (int, float))
        or not isfinite(value) or value < 0
        for value in thresholds
    ):
        raise ValueError("projection diagnostic thresholds must be finite non-negative numbers")

    warnings: list[FatBandProjectionWarning] = []
    for point in dataset.points:
        total = point.total_projected_weight
        state = (
            point.kpoint_index, point.band_index, point.spin_channel,
        )
        if total <= zero_weight_tolerance:
            warnings.append(FatBandProjectionWarning(
                "zero_total_weight",
                "No meaningful atomic-projector weight was recorded for this state.",
                *state, total, zero_weight_tolerance,
            ))
        if total > high_total_weight_threshold:
            warnings.append(FatBandProjectionWarning(
                "high_total_weight",
                "Total raw projector weight exceeds the advisory threshold; inspect projector overlap/completeness.",
                *state, total, high_total_weight_threshold,
            ))
        for contribution in point.contributions:
            if contribution.raw_weight > high_contribution_weight_threshold:
                warnings.append(FatBandProjectionWarning(
                    "high_orbital_weight",
                    f"Atom {contribution.atom_index} {contribution.orbital_label} contribution exceeds the advisory threshold.",
                    *state, contribution.raw_weight, high_contribution_weight_threshold,
                ))
    return tuple(warnings)

