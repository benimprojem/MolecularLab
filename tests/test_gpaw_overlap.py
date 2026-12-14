import pytest

from molecular_lab.calculations.gpaw_overlap import calculate_gpaw_neighbor_overlap_magnitudes


class FakeGPAW:
    def __init__(self, matrix=None):
        self.matrix = matrix if matrix is not None else (
            (1.0 + 0j, 0.1j), (0.2 + 0j, 0.95 + 0j),
        )
        self.calls = []

    def get_ibz_k_points(self):
        return ((0.0, 0.0, 0.0), (0.25, 0.0, 0.0))

    def get_wannier_integrals(self, spin, source, target, g_c, nbands=None):
        self.calls.append((spin, source, target, g_c, nbands))
        return self.matrix


def test_gpaw_adapter_uses_ibz_indices_and_reciprocal_shift():
    calc = FakeGPAW()
    result = calculate_gpaw_neighbor_overlap_magnitudes(
        calc, source_kpoint=0, target_kpoint=1, reciprocal_shift=(1, 0, 0),
        spin=0, band_count=2,
    )
    assert result[0] == pytest.approx((1.0, 0.1))
    assert result[1] == pytest.approx((0.2, 0.95))
    assert calc.calls == [(0, 0, 1, (-0.75, 0.0, 0.0), 2)]


def test_gpaw_adapter_uses_all_bands_when_unspecified():
    calc = FakeGPAW()
    calculate_gpaw_neighbor_overlap_magnitudes(calc, source_kpoint=1, target_kpoint=0)
    assert calc.calls == [(0, 1, 0, (-0.25, 0.0, 0.0), None)]


@pytest.mark.parametrize("kwargs", [
    {"source_kpoint": -1, "target_kpoint": 0},
    {"source_kpoint": 0, "target_kpoint": 2},
    {"source_kpoint": 0, "target_kpoint": 1, "reciprocal_shift": (0, 1.0, 0)},
    {"source_kpoint": 0, "target_kpoint": 1, "band_count": 0},
])
def test_gpaw_adapter_rejects_invalid_indices_and_options(kwargs):
    args = {"source_kpoint": 0, "target_kpoint": 1}
    args.update(kwargs)
    with pytest.raises((ValueError, IndexError)):
        calculate_gpaw_neighbor_overlap_magnitudes(FakeGPAW(), **args)


@pytest.mark.parametrize("matrix", [(), ((1.0, 0.2),), ((float("nan"),),), ((1.1,),)])
def test_gpaw_adapter_rejects_invalid_overlap_matrices(matrix):
    with pytest.raises(ValueError):
        calculate_gpaw_neighbor_overlap_magnitudes(
            FakeGPAW(matrix), source_kpoint=0, target_kpoint=1,
        )


def test_gpaw_adapter_requires_supported_gpaw_api():
    with pytest.raises(TypeError, match="get_wannier_integrals"):
        calculate_gpaw_neighbor_overlap_magnitudes(
            object(), source_kpoint=0, target_kpoint=1,
        )


def test_gpaw_adapter_reads_integrals_from_wavefunctions():
    class Wavefunctions:
        def get_wannier_integrals(self, spin, source, target, g_c, nbands=None):
            return ((1.0 + 0j,),)

    class Calculator:
        wfs = Wavefunctions()

        def get_ibz_k_points(self):
            return ((0.0, 0.0, 0.0),)

    result = calculate_gpaw_neighbor_overlap_magnitudes(
        Calculator(), source_kpoint=0, target_kpoint=0, band_count=1,
    )
    assert result == ((1.0,),)
