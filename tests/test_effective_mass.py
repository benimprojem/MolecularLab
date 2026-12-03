'''Analytic synthetic tests for effective-mass tensor extraction.'''
import math

import pytest

from molecular_lab.materials.electronic_structure import BandChannelData
from molecular_lab.materials.kpoint_mesh import BandStructureMesh
from molecular_lab.materials.effective_mass import calculate_effective_mass


def _parabolic_mesh(curvatures=(4.0, 4.0, 4.0), *, maximum=False, shape=(5, 5, 5)):
    count = math.prod(shape)
    energies = []
    for i in range(shape[0]):
        for j in range(shape[1]):
            for k in range(shape[2]):
                delta = tuple(min(index / size, 1.0 - index / size)
                              for index, size in zip((i, j, k), shape))
                value = 0.5 * sum(curvature * coordinate ** 2
                                  for curvature, coordinate in zip(curvatures, delta))
                energies.append(-value if maximum else value)
    channel = BandChannelData("total", (tuple(energies),))
    return BandStructureMesh(
        grid_shape=shape,
        channels=(channel,),
        reciprocal_lattice_vectors_inv_angstrom=(
            (1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0),
        ),
        weights=(1.0 / count,) * count,
    )


def test_isotropic_parabolic_minimum_recovers_effective_mass():
    result = calculate_effective_mass(
        _parabolic_mesh(), spin_channel="total", band_index=1,
        mesh_index=(0, 0, 0), extremum="minimum",
    )
    assert result.curvature_eigenvalues_ev_angstrom2 == pytest.approx((4.0, 4.0, 4.0))
    assert result.principal_masses_me == pytest.approx((7.619964231 / 4.0,) * 3)
    assert result.extremum == "minimum"


def test_anisotropic_curvature_gives_anisotropic_principal_masses():
    result = calculate_effective_mass(
        _parabolic_mesh((2.0, 4.0, 8.0)), spin_channel="total",
        band_index=1, mesh_index=(0, 0, 0),
    )
    assert sorted(result.curvature_eigenvalues_ev_angstrom2) == pytest.approx([2.0, 4.0, 8.0])
    assert sorted(result.principal_masses_me) == pytest.approx(
        sorted([7.619964231 / 2.0, 7.619964231 / 4.0, 7.619964231 / 8.0])
    )


def test_valence_band_maximum_returns_positive_hole_masses():
    result = calculate_effective_mass(
        _parabolic_mesh(maximum=True), spin_channel="total", band_index=1,
        mesh_index=(0, 0, 0), extremum="maximum",
    )
    assert result.principal_masses_me == pytest.approx((7.619964231 / 4.0,) * 3)
    assert result.extremum == "maximum"


def test_non_extremum_and_under_sampled_mesh_are_rejected():
    mesh = _parabolic_mesh()
    with pytest.raises(ValueError, match="not a sampled local"):
        calculate_effective_mass(
            mesh, spin_channel="total", band_index=1, mesh_index=(1, 0, 0)
        )
    small = _parabolic_mesh(shape=(2, 5, 5))
    with pytest.raises(ValueError, match="at least three"):
        calculate_effective_mass(
            small, spin_channel="total", band_index=1, mesh_index=(0, 0, 0)
        )


def test_missing_channel_and_invalid_band_are_rejected():
    mesh = _parabolic_mesh()
    with pytest.raises(ValueError, match="not present"):
        calculate_effective_mass(
            mesh, spin_channel="spin-up", band_index=1, mesh_index=(0, 0, 0)
        )
    with pytest.raises(ValueError, match="band_index"):
        calculate_effective_mass(
            mesh, spin_channel="total", band_index=2, mesh_index=(0, 0, 0)
        )



def test_reciprocal_metric_transforms_fractional_hessian_to_cartesian():
    shape = (5, 5, 5)
    reciprocal = (
        (1.0, 0.3, 0.0),
        (0.0, 1.2, 0.2),
        (0.1, 0.0, 0.9),
    )
    target_curvatures = (2.0, 4.0, 8.0)
    values = []
    for i in range(shape[0]):
        for j in range(shape[1]):
            for k in range(shape[2]):
                q = tuple(index / size if index <= size // 2 else index / size - 1.0
                          for index, size in zip((i, j, k), shape))
                cartesian = tuple(sum(q[row] * reciprocal[row][column]
                                      for row in range(3)) for column in range(3))
                values.append(0.5 * sum(curvature * coordinate ** 2
                                        for curvature, coordinate in zip(target_curvatures, cartesian)))
    count = math.prod(shape)
    mesh = BandStructureMesh(
        grid_shape=shape,
        channels=(BandChannelData("total", (tuple(values),)),),
        reciprocal_lattice_vectors_inv_angstrom=reciprocal,
        weights=(1.0 / count,) * count,
    )
    result = calculate_effective_mass(
        mesh, spin_channel="total", band_index=1, mesh_index=(0, 0, 0)
    )
    assert sorted(result.curvature_eigenvalues_ev_angstrom2) == pytest.approx(
        list(target_curvatures), abs=1e-10
    )


def test_effective_mass_rejects_nonfinite_tolerances_and_noninteger_band():
    mesh = _parabolic_mesh()
    with pytest.raises(ValueError, match="finite and non-negative"):
        calculate_effective_mass(
            mesh, spin_channel="total", band_index=1, mesh_index=(0, 0, 0),
            extremum_tolerance_ev=float("nan"),
        )
    with pytest.raises(ValueError, match="positive integer"):
        calculate_effective_mass(
            mesh, spin_channel="total", band_index=True, mesh_index=(0, 0, 0),
        )
