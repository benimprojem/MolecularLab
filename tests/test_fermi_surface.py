"""Tests for periodic marching-tetrahedra Fermi-surface extraction."""
import pytest

from molecular_lab.materials.electronic_structure import BandChannelData
from molecular_lab.materials.kpoint_mesh import BandStructureMesh
from molecular_lab.materials.fermi_surface import extract_fermi_surface


def _mesh(shape=(4, 4, 4), energies=None, channels=None):
    count = shape[0] * shape[1] * shape[2]
    if channels is None:
        if energies is None:
            energies = tuple(
                (i / shape[0] - 0.5) ** 2 +
                (j / shape[1] - 0.5) ** 2 +
                (k / shape[2] - 0.5) ** 2
                for i in range(shape[0])
                for j in range(shape[1])
                for k in range(shape[2])
            )
        channels = (BandChannelData("total", (tuple(energies),)),)
    return BandStructureMesh(
        grid_shape=shape,
        channels=channels,
        reciprocal_lattice_vectors_inv_angstrom=(
            (1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0),
        ),
        weights=(1.0 / count,) * count,
    )


def test_extracts_nonempty_triangular_isosurface_for_sampled_band():
    surface = extract_fermi_surface(
        _mesh(), spin_channel="total", band_index=1, fermi_level_ev=0.12
    )
    assert surface.triangle_count > 0
    assert all(len(triangle) == 3 for triangle in surface.triangles)
    assert all(len(point) == 3 for triangle in surface.triangles for point in triangle)
    assert surface.spin_channel == "total"
    assert surface.band_index == 1


def test_no_surface_when_level_is_outside_band_range():
    surface = extract_fermi_surface(
        _mesh(), spin_channel="total", band_index=1, fermi_level_ev=10.0
    )
    assert surface.triangles == ()
    assert surface.triangle_count == 0


def test_extracts_each_spin_channel_independently():
    mesh = _mesh(channels=(
        BandChannelData("spin-up", ((-1.0, 1.0) * 32,)),
        BandChannelData("spin-down", ((-0.5, 0.5) * 32,)),
    ))
    up = extract_fermi_surface(mesh, spin_channel="spin-up", band_index=1,
                               fermi_level_ev=0.0)
    down = extract_fermi_surface(mesh, spin_channel="spin-down", band_index=1,
                                 fermi_level_ev=0.0)
    assert up.triangle_count > 0
    assert down.triangle_count > 0


def test_periodic_boundary_triangles_preserve_unwrapped_coordinates():
    mesh = _mesh(shape=(3, 3, 3), energies=tuple(
        -1.0 if i == 2 else 1.0
        for i in range(3) for j in range(3) for k in range(3)
    ))
    surface = extract_fermi_surface(mesh, spin_channel="total", band_index=1,
                                    fermi_level_ev=0.0)
    assert surface.triangle_count > 0
    assert any(any(value >= 1.0 for value in point)
               for triangle in surface.triangles for point in triangle)


@pytest.mark.parametrize("kwargs, message", [
    ({"spin_channel": "missing", "band_index": 1, "fermi_level_ev": 0.0}, "not present"),
    ({"spin_channel": "total", "band_index": 2, "fermi_level_ev": 0.0}, "band_index"),
    ({"spin_channel": "total", "band_index": 1, "fermi_level_ev": float("nan")}, "finite"),
])
def test_rejects_invalid_channel_band_and_energy(kwargs, message):
    with pytest.raises(ValueError, match=message):
        extract_fermi_surface(_mesh(), **kwargs)


def test_rejects_undersampled_mesh():
    mesh = _mesh(shape=(1, 4, 4), energies=(0.0,) * 16)
    with pytest.raises(ValueError, match="at least two"):
        extract_fermi_surface(mesh, spin_channel="total", band_index=1,
                              fermi_level_ev=0.0)
