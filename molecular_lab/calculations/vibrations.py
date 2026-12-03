"""Finite-difference molecular vibrational analysis.

The force evaluator is supplied by a calculator adapter. The Hessian is
constructed from central differences of Cartesian forces and diagonalized in
mass-weighted coordinates. Frequencies are harmonic, at the supplied geometry.
"""
from __future__ import annotations

from dataclasses import dataclass
from math import isfinite
from typing import Callable, Sequence

import numpy as np

# sqrt(eV / (angstrom**2 * atomic_mass_unit)) converted to cm^-1.
_EV_ANGSTROM2_AMU_TO_WAVENUMBER = 521.4708983725064


class VibrationalAnalysisError(ValueError):
    """Invalid geometry, masses, displacement, or force response."""


@dataclass(frozen=True, slots=True)
class VibrationalMode:
    frequency_cm1: float
    intensity: float | None
    mass_weighted_eigenvector: tuple[float, ...]
    character: str


@dataclass(frozen=True, slots=True)
class VibrationalSpectrum:
    modes: tuple[VibrationalMode, ...]
    hessian_ev_per_angstrom2: tuple[tuple[float, ...], ...]
    displacement_angstrom: float
    frequency_unit: str = "cm^-1"
    intensity_unit: str | None = None
    method: str = "central finite differences of Cartesian forces"


def calculate_vibrational_spectrum(
    positions_angstrom: Sequence[Sequence[float]],
    masses_amu: Sequence[float],
    force_evaluator: Callable[[np.ndarray], Sequence[Sequence[float]]],
    *,
    displacement_angstrom: float = 0.01,
    dipole_evaluator: Callable[[np.ndarray], Sequence[float]] | None = None,
    project_external_modes: bool = False,
) -> VibrationalSpectrum:
    """Calculate harmonic normal modes from a user-supplied force evaluator.

    The evaluator receives an (N, 3) Cartesian position array and must return
    forces in eV/angstrom. If supplied, dipole_evaluator returns a Cartesian
    dipole in Debye; its central derivative gives a relative IR activity
    measure in Debye^2/(amu*angstrom^2), not a standardized km/mol intensity.
    If project_external_modes is true, mass-weighted translations and rotations
    are projected out before diagonalization (3N-5 linear, 3N-6 nonlinear).
    """
    positions = np.asarray(positions_angstrom, dtype=float)
    masses = np.asarray(masses_amu, dtype=float)
    if positions.ndim != 2 or positions.shape[1] != 3 or positions.shape[0] == 0:
        raise VibrationalAnalysisError("positions must have shape (N, 3)")
    if masses.shape != (positions.shape[0],) or not np.all(np.isfinite(masses)) or np.any(masses <= 0):
        raise VibrationalAnalysisError("masses must contain one finite positive value per atom")
    if not np.all(np.isfinite(positions)):
        raise VibrationalAnalysisError("positions must be finite")
    if isinstance(displacement_angstrom, bool) or not isfinite(displacement_angstrom) or displacement_angstrom <= 0:
        raise VibrationalAnalysisError("displacement_angstrom must be finite and positive")

    atom_count = len(masses)
    dimension = atom_count * 3
    hessian = np.empty((dimension, dimension), dtype=float)
    dipole_derivative = np.zeros((3, dimension), dtype=float) if dipole_evaluator else None

    def evaluate_force(coords: np.ndarray) -> np.ndarray:
        force = np.asarray(force_evaluator(coords.copy()), dtype=float)
        if force.shape != (atom_count, 3) or not np.all(np.isfinite(force)):
            raise VibrationalAnalysisError("force evaluator must return finite (N, 3) eV/angstrom values")
        return force.reshape(-1)

    for coordinate in range(dimension):
        atom, axis = divmod(coordinate, 3)
        plus = positions.copy()
        minus = positions.copy()
        plus[atom, axis] += displacement_angstrom
        minus[atom, axis] -= displacement_angstrom
        f_plus = evaluate_force(plus)
        f_minus = evaluate_force(minus)
        hessian[:, coordinate] = -(f_plus - f_minus) / (2.0 * displacement_angstrom)
        if dipole_evaluator is not None:
            mu_plus = np.asarray(dipole_evaluator(plus.copy()), dtype=float)
            mu_minus = np.asarray(dipole_evaluator(minus.copy()), dtype=float)
            if mu_plus.shape != (3,) or mu_minus.shape != (3,) or not np.all(np.isfinite(mu_plus)) or not np.all(np.isfinite(mu_minus)):
                raise VibrationalAnalysisError("dipole evaluator must return a finite Cartesian 3-vector in Debye")
            dipole_derivative[:, coordinate] = (mu_plus - mu_minus) / (2.0 * displacement_angstrom)

    # Numerical force noise can make the independently differenced Hessian
    # slightly asymmetric; the physical Hessian is symmetric.
    hessian = 0.5 * (hessian + hessian.T)
    mass_sqrt = np.repeat(np.sqrt(masses), 3)
    mass_weighted = hessian / np.outer(mass_sqrt, mass_sqrt)
    if project_external_modes:
        # Build mass-weighted rigid translations and rotations about the
        # center of mass, then diagonalize only the orthogonal vibrational
        # subspace. SVD handles linear molecules (one redundant rotation).
        center = np.average(positions, axis=0, weights=masses)
        centered = positions - center
        external = []
        for axis in np.eye(3):
            translation = np.repeat(axis[None, :], atom_count, axis=0) * np.sqrt(masses)[:, None]
            external.append(translation.reshape(-1))
        for axis in np.eye(3):
            rotation = np.cross(np.repeat(axis[None, :], atom_count, axis=0), centered)
            external.append((rotation * np.sqrt(masses)[:, None]).reshape(-1))
        external_matrix = np.column_stack(external)
        basis, singular_values, _ = np.linalg.svd(external_matrix, full_matrices=True)
        threshold = (max(external_matrix.shape) * np.finfo(float).eps * singular_values[0]
                     if singular_values.size else 0.0)
        external_rank = int(np.count_nonzero(singular_values > threshold))
        vibrational_basis = basis[:, external_rank:]
    else:
        vibrational_basis = np.eye(dimension)
    reduced_hessian = vibrational_basis.T @ mass_weighted @ vibrational_basis
    eigenvalues, reduced_eigenvectors = np.linalg.eigh(reduced_hessian)
    eigenvectors = vibrational_basis @ reduced_eigenvectors

    modes = []
    for index, eigenvalue in enumerate(eigenvalues):
        signed_frequency = np.sign(eigenvalue) * np.sqrt(abs(eigenvalue)) * _EV_ANGSTROM2_AMU_TO_WAVENUMBER
        vector = eigenvectors[:, index]
        intensity = None
        if dipole_derivative is not None:
            # Convert Cartesian displacement derivative to mass-weighted mode.
            derivative = dipole_derivative @ (vector / mass_sqrt)
            intensity = float(np.dot(derivative, derivative))
        modes.append(VibrationalMode(
            frequency_cm1=float(signed_frequency),
            intensity=intensity,
            mass_weighted_eigenvector=tuple(float(value) for value in vector),
            character="imaginary" if eigenvalue < -1e-10 else ("zero" if abs(eigenvalue) <= 1e-10 else "real"),
        ))

    return VibrationalSpectrum(
        modes=tuple(modes),
        hessian_ev_per_angstrom2=tuple(tuple(float(value) for value in row) for row in hessian),
        displacement_angstrom=float(displacement_angstrom),
        intensity_unit="Debye^2/(amu*angstrom^2)" if dipole_evaluator is not None else None,
    )
