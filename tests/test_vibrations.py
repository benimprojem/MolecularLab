import pytest

np = pytest.importorskip("numpy")

from molecular_lab.calculations.vibrations import (
    VibrationalAnalysisError,
    calculate_vibrational_spectrum,
)


def test_harmonic_diatomic_force_constants_produce_one_real_mode():
    positions = np.array([[0.0, 0.0, -0.5], [0.0, 0.0, 0.5]])
    masses = (1.0, 1.0)
    spring = 10.0

    def forces(coords):
        displacement = coords[1, 2] - coords[0, 2] - 1.0
        result = np.zeros((2, 3))
        result[0, 2] = spring * displacement
        result[1, 2] = -spring * displacement
        return result

    spectrum = calculate_vibrational_spectrum(positions, masses, forces)
    real_modes = [mode for mode in spectrum.modes if mode.character == "real"]
    assert len(real_modes) == 1
    assert real_modes[0].frequency_cm1 == pytest.approx(
        np.sqrt(2.0 * spring) * 521.4708983725064, rel=1e-8
    )
    assert all(abs(mode.frequency_cm1) < 1e-5 for mode in spectrum.modes if mode.character == "zero")


def test_dipole_derivative_is_recorded_as_relative_ir_activity():
    positions = np.array([[0.0, 0.0, -0.5], [0.0, 0.0, 0.5]])

    def forces(coords):
        displacement = coords[1, 2] - coords[0, 2] - 1.0
        result = np.zeros((2, 3))
        result[0, 2] = 10.0 * displacement
        result[1, 2] = -10.0 * displacement
        return result

    def dipole(coords):
        return np.array([0.0, 0.0, coords[1, 2] - coords[0, 2]])

    spectrum = calculate_vibrational_spectrum(
        positions, (1.0, 1.0), forces, dipole_evaluator=dipole
    )
    active = [mode for mode in spectrum.modes if mode.character == "real"][0]
    assert active.intensity is not None and active.intensity > 0
    assert spectrum.intensity_unit == "Debye^2/(amu*angstrom^2)"


def test_negative_curvature_is_reported_as_imaginary_mode():
    positions = np.zeros((1, 3))

    def unstable_force(coords):
        return coords

    spectrum = calculate_vibrational_spectrum(positions, (12.0,), unstable_force)
    assert all(mode.character == "imaginary" for mode in spectrum.modes)


@pytest.mark.parametrize("positions,masses", [
    ([[0.0, 0.0]], (1.0,)),
    ([[0.0, 0.0, 0.0]], (0.0,)),
    ([[0.0, 0.0, 0.0]], (1.0, 2.0)),
])
def test_invalid_geometry_and_masses_are_rejected(positions, masses):
    with pytest.raises(VibrationalAnalysisError):
        calculate_vibrational_spectrum(positions, masses, lambda xyz: np.zeros_like(xyz))


def test_force_evaluator_shape_and_finiteness_are_validated():
    with pytest.raises(VibrationalAnalysisError, match="force evaluator"):
        calculate_vibrational_spectrum(
            [[0.0, 0.0, 0.0]], (1.0,), lambda xyz: [[float("nan"), 0.0, 0.0]]
        )


def test_rigid_body_projection_keeps_only_diatomic_stretching_mode():
    positions = np.array([[0.0, 0.0, -0.5], [0.0, 0.0, 0.5]])

    def forces(coords):
        displacement = coords[1, 2] - coords[0, 2] - 1.0
        result = np.zeros((2, 3))
        result[0, 2] = 10.0 * displacement
        result[1, 2] = -10.0 * displacement
        return result

    spectrum = calculate_vibrational_spectrum(
        positions, (1.0, 1.0), forces, project_external_modes=True
    )
    assert len(spectrum.modes) == 1
    assert spectrum.modes[0].character == "real"
    assert spectrum.modes[0].frequency_cm1 == pytest.approx(
        np.sqrt(20.0) * 521.4708983725064, rel=1e-8
    )
