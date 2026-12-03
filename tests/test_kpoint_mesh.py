'''Tests for explicit regular 3-D band sampling contracts.'''
import pytest

from molecular_lab.materials.electronic_structure import BandChannelData
from molecular_lab.materials.kpoint_mesh import BandStructureMesh


def _mesh(**overrides):
    values = dict(
        grid_shape=(2, 2, 2),
        channels=(BandChannelData("total", ((-1.0,) * 8, (1.0,) * 8)),),
        reciprocal_lattice_vectors_inv_angstrom=(
            (1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0),
        ),
        weights=(0.125,) * 8,
    )
    values.update(overrides)
    return BandStructureMesh(**values)


def test_regular_mesh_defines_fractional_coordinates_and_flattening():
    mesh = _mesh(grid_shape=(2, 3, 4), channels=(
        BandChannelData("total", ((0.0,) * 24,)),
    ), weights=(1.0,) * 24, shift=(0.5, 0.0, 0.5))
    assert mesh.number_of_kpoints == 24
    assert mesh.flat_index(1, 2, 3) == 23
    assert mesh.fractional_kpoint(1, 2, 3) == pytest.approx((0.75, 2 / 3, 0.875))
    assert mesh.fractional_kpoint(0, 0, 0) == pytest.approx((0.25, 0.0, 0.125))


def test_mesh_preserves_weights_and_spin_channels():
    mesh = _mesh(
        weights=(0.25,) * 8,
        channels=(
            BandChannelData("spin-up", ((0.0,) * 8,)),
            BandChannelData("spin-down", ((0.1,) * 8,)),
        ),
    )
    assert sum(mesh.weights) == pytest.approx(2.0)
    assert tuple(channel.spin_channel for channel in mesh.channels) == ("spin-up", "spin-down")


@pytest.mark.parametrize("shape", [(2, 2), (2, 0, 2), (2, True, 2), (2.0, 2, 2)])
def test_mesh_rejects_invalid_grid_shape(shape):
    with pytest.raises(ValueError, match="grid_shape"):
        _mesh(grid_shape=shape)


def test_mesh_rejects_wrong_energy_count_and_weight_count():
    with pytest.raises(ValueError, match="grid_shape product"):
        _mesh(channels=(BandChannelData("total", ((0.0,) * 7,)),))
    with pytest.raises(ValueError, match="weights length"):
        _mesh(weights=(1.0,) * 7)


def test_mesh_rejects_singular_lattice_and_nonperiodic_axes():
    with pytest.raises(ValueError, match="linearly independent"):
        _mesh(reciprocal_lattice_vectors_inv_angstrom=(
            (1.0, 0.0, 0.0), (2.0, 0.0, 0.0), (0.0, 0.0, 1.0),
        ))
    with pytest.raises(ValueError, match="all three axes"):
        _mesh(periodic_axes=(True, True, False))


def test_mesh_index_validation():
    mesh = _mesh()
    with pytest.raises(IndexError):
        mesh.flat_index(2, 0, 0)
    with pytest.raises(TypeError):
        mesh.flat_index(True, 0, 0)
