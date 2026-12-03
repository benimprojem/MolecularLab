"""Deterministic supercell construction and point-defect materialization."""
from __future__ import annotations

from itertools import product

from molecular_lab.structures.crystal import (
    CrystalDefect,
    CrystalSite,
    CrystalStructure,
    DefectKind,
)


def _validate_repeats(repeats: tuple[int, int, int]) -> tuple[int, int, int]:
    values = tuple(repeats)
    if len(values) != 3 or any(
        isinstance(value, bool) or not isinstance(value, int) or value < 1
        for value in values
    ):
        raise ValueError("repeats must contain three positive integers")
    return values


def make_supercell(
    structure: CrystalStructure,
    repeats: tuple[int, int, int] = (2, 2, 2),
) -> CrystalStructure:
    """Build a diagonal integer supercell from a defect-free periodic structure.

    Defect annotations are rejected here to avoid silently replicating one
    point defect into every repeated cell. Build the pristine supercell first,
    then apply the intended defect(s) with :func:`apply_crystal_defects`.
    """
    nx, ny, nz = _validate_repeats(repeats)
    if structure.defects:
        raise ValueError(
            "materialize defects explicitly after supercell construction; "
            "supercell expansion does not replicate point-defect annotations"
        )
    for axis, (periodic, repeat) in enumerate(zip(
        structure.periodic_boundary_conditions, repeats
    )):
        if not periodic and repeat != 1:
            raise ValueError(
                f"cannot repeat non-periodic axis {axis}; expected repeat 1"
            )

    lattice = tuple(
        tuple(value * repeats[index] for value in row)
        for index, row in enumerate(structure.lattice_vectors_angstrom)
    )
    sites = []
    for ix, iy, iz in product(range(nx), range(ny), range(nz)):
        offset = (ix, iy, iz)
        for site in structure.sites:
            coordinates = tuple(
                (site.fractional_coordinates[axis] + offset[axis]) / repeats[axis]
                if structure.periodic_boundary_conditions[axis]
                else site.fractional_coordinates[axis]
                for axis in range(3)
            )
            coordinates = tuple(
                value % 1.0 if structure.periodic_boundary_conditions[axis] else value
                for axis, value in enumerate(coordinates)
            )
            sites.append(CrystalSite(
                site_id=f"{site.site_id}@{ix},{iy},{iz}",
                element=site.element,
                fractional_coordinates=coordinates,
                occupancy=site.occupancy,
                oxidation_state=site.oxidation_state,
                magnetic_moment_mu_b=site.magnetic_moment_mu_b,
                label=site.label,
            ))

    multiplier = nx * ny * nz
    return CrystalStructure(
        structure_id=f"{structure.structure_id}-{nx}x{ny}x{nz}",
        lattice_vectors_angstrom=lattice,
        sites=tuple(sites),
        periodic_boundary_conditions=structure.periodic_boundary_conditions,
        defects=(),
        space_group=None,
        magnetic_ordering=structure.magnetic_ordering,
        total_charge=(
            structure.total_charge * multiplier
            if structure.total_charge is not None else None
        ),
        source=structure.source,
        notes=tuple(structure.notes) + (
            f"Generated diagonal supercell {nx}x{ny}x{nz} from {structure.structure_id}.",
            "Space-group symmetry was not re-determined after supercell expansion.",
        ),
    )


def apply_crystal_defects(
    structure: CrystalStructure,
    defects: tuple[CrystalDefect, ...] | None = None,
) -> CrystalStructure:
    """Materialize vacancy, substitution, antisite and interstitial annotations."""
    selected = tuple(structure.defects if defects is None else defects)
    if not selected:
        return structure

    sites = list(structure.sites)
    site_index = {site.site_id: index for index, site in enumerate(sites)}
    if any(not isinstance(item, CrystalDefect) for item in selected):
        raise TypeError("defects must contain CrystalDefect records")
    if len({item.defect_id for item in selected}) != len(selected):
        raise ValueError("defect IDs must be unique")
    applied_notes = []
    charge_delta = 0
    charge_known = structure.total_charge is not None

    for defect in selected:
        if defect.charge_state is None:
            charge_known = False
        else:
            charge_delta += defect.charge_state

        if defect.kind is DefectKind.INTERSTITIAL:
            if defect.defect_id in site_index:
                raise ValueError(f"interstitial site ID already exists: {defect.defect_id}")
            sites.append(CrystalSite(
                site_id=defect.defect_id,
                element=defect.inserted_element,
                fractional_coordinates=defect.fractional_coordinates,
                label=f"interstitial:{defect.defect_id}",
            ))
            site_index[defect.defect_id] = len(sites) - 1
            applied_notes.append(
                f"Applied interstitial {defect.inserted_element} ({defect.defect_id})."
            )
            continue

        if defect.host_site_id not in site_index:
            raise ValueError(f"defect references missing or already removed site: {defect.host_site_id}")
        index = site_index[defect.host_site_id]
        host = sites[index]

        if defect.kind is DefectKind.VACANCY:
            sites.pop(index)
            site_index = {
                site.site_id: position for position, site in enumerate(sites)
            }
            applied_notes.append(
                f"Applied vacancy ({defect.defect_id}) at {defect.host_site_id}."
            )
        elif defect.kind in (DefectKind.SUBSTITUTION, DefectKind.ANTISITE):
            sites[index] = CrystalSite(
                site_id=host.site_id,
                element=defect.inserted_element,
                fractional_coordinates=host.fractional_coordinates,
                occupancy=host.occupancy,
                oxidation_state=None,
                magnetic_moment_mu_b=None,
                label=f"{host.label} [{defect.kind.value}:{defect.defect_id}]".strip(),
            )
            applied_notes.append(
                f"Applied {defect.kind.value} {defect.inserted_element} "
                f"({defect.defect_id}) at {defect.host_site_id}."
            )
        else:
            raise ValueError(f"unsupported crystal defect kind: {defect.kind}")

    total_charge = (
        structure.total_charge + charge_delta
        if charge_known and structure.total_charge is not None else None
    )
    return CrystalStructure(
        structure_id=f"{structure.structure_id}-defected",
        lattice_vectors_angstrom=structure.lattice_vectors_angstrom,
        sites=tuple(sites),
        periodic_boundary_conditions=structure.periodic_boundary_conditions,
        defects=(),
        space_group=None,
        magnetic_ordering=structure.magnetic_ordering,
        total_charge=total_charge,
        source=structure.source,
        notes=tuple(structure.notes) + tuple(applied_notes) + (
            "Defect annotations were materialized into the site list; inspect the recorded notes for provenance.",
        ),
    )


__all__ = ["make_supercell", "apply_crystal_defects"]
