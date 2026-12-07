import pytest

from molecular_lab.calculations import execution as execution_module
from molecular_lab.calculations import gpaw as gpaw_module
from molecular_lab.calculations.dft_settings import (
    BandPath, BandPathPoint, ConvergenceSettings, DOSSettings, DFTCalculationSettings, DFTOutput, DFTTask,
    EnergyCutoff, EnergyUnit, KPointMesh, KPointScheme,
    PseudopotentialReference, SmearingScheme, SmearingSettings,
)
from molecular_lab.calculations.execution import DFTExecutionStatus, execute_dft_calculation, execute_gpaw
from molecular_lab.calculations.gpaw import (
    GPAWInputError, GPAWUnavailableError, PreparedGPAWInput,
    build_optimization_target, create_gpaw_calculator, prepare_gpaw_input,
)
from molecular_lab.structures.crystal import CrystalSite, CrystalStructure


class FakeAtoms:
    def __init__(self):
        self.calc = None
        self.initial_magnetic_moments = None

    def set_initial_magnetic_moments(self, moments):
        self.initial_magnetic_moments = tuple(moments)


@pytest.fixture(autouse=True)
def fake_ase_bridge(monkeypatch):
    monkeypatch.setattr(gpaw_module, "to_ase_atoms", lambda structure: FakeAtoms())


def crystal(pbc=(True, True, True), moments=(None, None)):
    return CrystalStructure(
        structure_id="NaCl",
        lattice_vectors_angstrom=((5.6, 0, 0), (0, 5.6, 0), (0, 0, 5.6)),
        sites=(
            CrystalSite("Na1", "Na", (0, 0, 0), magnetic_moment_mu_b=moments[0]),
            CrystalSite("Cl1", "Cl", (0.5, 0.5, 0.5), magnetic_moment_mu_b=moments[1]),
        ),
        periodic_boundary_conditions=pbc,
    )


def settings(**overrides):
    values = dict(
        task=DFTTask.SCF,
        exchange_correlation="PBE",
        energy_cutoff=EnergyCutoff(500, EnergyUnit.EV),
        kpoint_mesh=KPointMesh((6, 6, 6), KPointScheme.GAMMA_CENTERED),
        # GPAW uses its local PAW setup library; these QE-style references are ignored.
        pseudopotentials={},
    )
    values.update(overrides)
    return DFTCalculationSettings(**values)


def test_scf_prepares_gpaw_parameters_without_external_pseudos():
    result = prepare_gpaw_input(crystal(), settings())
    assert result.task is DFTTask.SCF
    assert result.plane_wave_cutoff_ev == 500
    assert result.calculator_parameters["xc"] == "PBE"
    assert result.calculator_parameters["kpts"] == {
        "size": (6, 6, 6), "gamma": True,
    }
    assert result.calculator_parameters["maxiter"] == 100
    assert any("not used" in warning for warning in result.warnings)


def test_monkhorst_pack_and_nonzero_charge_are_mapped():
    result = prepare_gpaw_input(crystal(), settings(
        kpoint_mesh=KPointMesh((4, 4, 4), KPointScheme.MONKHORST_PACK),
    ))
    assert result.calculator_parameters["kpts"]["gamma"] is False


def test_energy_cutoff_converts_to_ev():
    result = prepare_gpaw_input(crystal(), settings(
        energy_cutoff=EnergyCutoff(2, EnergyUnit.HARTREE),
    ))
    assert result.plane_wave_cutoff_ev == pytest.approx(54.422772491976)


def test_smearing_and_convergence_are_mapped():
    result = prepare_gpaw_input(crystal(), settings(
        task=DFTTask.RELAX,
        smearing=SmearingSettings(
            SmearingScheme.FERMI_DIRAC,
            EnergyCutoff(0.1, EnergyUnit.EV),
        ),
        convergence=ConvergenceSettings(
            energy_tolerance_ev=1e-5,
            force_tolerance_ev_per_angstrom=0.03,
            max_scf_iterations=250,
            density_tolerance=1e-7,
        ),
    ))
    assert result.calculator_parameters["occupations"] == {
        "name": "fermi-dirac", "width": 0.1,
    }
    assert result.calculator_parameters["convergence"] == {
        "energy": 1e-5, "density": 1e-7, "forces": 0.03,
    }
    assert result.optimizer_fmax_ev_per_angstrom == 0.03


def test_relaxation_target_is_atoms_and_fmax_is_separate():
    result = prepare_gpaw_input(crystal(), settings(
        task=DFTTask.RELAX,
        convergence=ConvergenceSettings(force_tolerance_ev_per_angstrom=0.04),
    ))
    assert result.optimizer_fmax_ev_per_angstrom == 0.04
    assert build_optimization_target(result) is result.atoms


def test_vc_relax_pressure_converts_to_ev_per_angstrom3(monkeypatch):
    class Filter:
        def __init__(self, atoms, **kwargs):
            self.atoms = atoms
            self.kwargs = kwargs

    import sys
    import types
    fake_filters = types.ModuleType("ase.filters")
    fake_filters.FrechetCellFilter = Filter
    fake_ase = types.ModuleType("ase")
    fake_ase.filters = fake_filters
    monkeypatch.setitem(sys.modules, "ase", fake_ase)
    monkeypatch.setitem(sys.modules, "ase.filters", fake_filters)

    result = prepare_gpaw_input(crystal(), settings(
        task=DFTTask.VC_RELAX, pressure_gpa=1.0,
    ))
    assert result.cell_filter_parameters["scalar_pressure"] == pytest.approx(
        0.006241509074
    )
    target = build_optimization_target(result)
    assert target.kwargs["scalar_pressure"] == pytest.approx(0.006241509074)


def test_bands_preparation_requires_explicit_path_and_band_count():
    path = BandPath((
        BandPathPoint((0.0, 0.0, 0.0), "G", 2),
        BandPathPoint((0.5, 0.0, 0.0), "X", 0),
    ))
    value = settings(
        task=DFTTask.BANDS, band_path=path, number_of_bands=8,
        requested_outputs=(DFTOutput.BAND_STRUCTURE,),
    )
    prepared = prepare_gpaw_input(crystal(), value)
    assert prepared.task is DFTTask.BANDS
    assert prepared.calculator_parameters["nbands"] == 8


def test_total_dos_settings_are_prepared():
    value = settings(
        task=DFTTask.DOS,
        dos=DOSSettings(-5.0, 5.0, points=101, broadening_ev=0.15),
        requested_outputs=(DFTOutput.DENSITY_OF_STATES, DFTOutput.PROJECTED_DOS),
    )
    prepared = prepare_gpaw_input(crystal(), value)
    assert prepared.task is DFTTask.DOS
    assert prepared.calculator_parameters["kpts"]["size"] == (6, 6, 6)


def test_soc_partial_pbc_and_site_moment_mapping():
    with pytest.raises(GPAWInputError, match="SOC"):
        prepare_gpaw_input(crystal(), settings(spin_orbit_coupling=True))
    with pytest.raises(GPAWInputError, match="3D PBC"):
        prepare_gpaw_input(crystal((True, True, False)), settings())
    magnetic_structure = crystal(moments=(2.2, -2.2))
    with pytest.raises(GPAWInputError, match="spin_polarized=True"):
        prepare_gpaw_input(magnetic_structure, settings())
    prepared = prepare_gpaw_input(
        magnetic_structure, settings(spin_polarized=True)
    )
    assert prepared.calculator_parameters["spinpol"] is True
    assert prepared.atoms.initial_magnetic_moments == (2.2, -2.2)
    assert any("site moments" in warning for warning in prepared.warnings)


def test_unsupported_smearing_shift_and_outputs_are_rejected():
    with pytest.raises(GPAWInputError, match="Fermi-Dirac"):
        prepare_gpaw_input(crystal(), settings(
            smearing=SmearingSettings(
                SmearingScheme.GAUSSIAN, EnergyCutoff(0.1, EnergyUnit.EV)
            )
        ))
    with pytest.raises(GPAWInputError, match="zero explicit"):
        prepare_gpaw_input(crystal(), settings(
            kpoint_mesh=KPointMesh(
                (4, 4, 4), KPointScheme.GAMMA_CENTERED, (0.5, 0, 0)
            )
        ))
    pdos_prepared = prepare_gpaw_input(crystal(), settings(
        task=DFTTask.DOS,
        dos=DOSSettings(-5.0, 5.0),
        requested_outputs=(DFTOutput.TOTAL_ENERGY, DFTOutput.PROJECTED_DOS),
    ))
    assert pdos_prepared.task is DFTTask.DOS


def test_calculator_factory_reports_missing_gpaw(monkeypatch):
    import builtins
    real_import = builtins.__import__

    def fake_import(name, *args, **kwargs):
        if name == "gpaw":
            raise ImportError("not installed")
        return real_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", fake_import)
    prepared = PreparedGPAWInput(
        atoms=FakeAtoms(), calculator_parameters={}, plane_wave_cutoff_ev=300,
        task=DFTTask.SCF, optimizer_fmax_ev_per_angstrom=None,
        cell_filter_parameters={},
    )
    with pytest.raises(GPAWUnavailableError, match="gpaw"):
        create_gpaw_calculator(prepared)


def test_scf_cannot_build_optimization_target():
    prepared = prepare_gpaw_input(crystal(), settings())
    with pytest.raises(GPAWInputError, match="SCF"):
        build_optimization_target(prepared)


@pytest.mark.parametrize("spin_polarized", [False, True])
def test_execute_gpaw_dos_returns_absolute_energy_grid_and_spin_channels(
    monkeypatch, spin_polarized,
):
    import sys
    import types
    from types import SimpleNamespace

    class FakeAtoms:
        calc = None

        def get_potential_energy(self):
            return -12.5

    class FakeDOS:
        def get_energies(self, *, emin, emax, npoints):
            return [emin + (emax - emin) * i / (npoints - 1) for i in range(npoints)]

        def raw_dos(self, energies, *, spin, width):
            assert width == pytest.approx(0.2)
            value = 1.0 if spin is None else float(spin + 1)
            return [value for _ in energies]

        def raw_pdos(self, energies, *, a, l, m, spin, width):
            assert width == pytest.approx(0.2)
            value = 0.1 * (l + 1) + 0.01 * m + 0.001 * a
            if spin is not None:
                value += 0.1 * spin
            return [value for _ in energies]

    class FakeCalculator:
        dft = object()

        def dos(self, *, shift_fermi_level):
            assert shift_fermi_level is False
            return FakeDOS()

        def get_fermi_level(self):
            return 0.75

    fake_gpaw = types.ModuleType("gpaw")
    fake_gpaw.__version__ = "test-gpaw"
    monkeypatch.setitem(sys.modules, "gpaw", fake_gpaw)
    fake_ase_optimize = types.ModuleType("ase.optimize")
    fake_ase_optimize.BFGS = object
    monkeypatch.setitem(sys.modules, "ase.optimize", fake_ase_optimize)

    value = settings(
        task=DFTTask.DOS,
        dos=DOSSettings(-4.0, 4.0, points=5, broadening_ev=0.2),
        spin_polarized=spin_polarized,
        requested_outputs=(DFTOutput.DENSITY_OF_STATES, DFTOutput.PROJECTED_DOS),
    )
    prepared = PreparedGPAWInput(
        atoms=FakeAtoms(), calculator_parameters={},
        plane_wave_cutoff_ev=400.0, task=DFTTask.DOS,
        optimizer_fmax_ev_per_angstrom=None, cell_filter_parameters={},
    )
    monkeypatch.setattr(gpaw_module, "prepare_gpaw_input", lambda *args: prepared)
    monkeypatch.setattr(gpaw_module, "create_gpaw_calculator", lambda *args, **kwargs: FakeCalculator())

    result = execute_gpaw(crystal(), value)
    assert result.status is DFTExecutionStatus.SUCCEEDED, result.message
    assert result.total_energy_ev == pytest.approx(-12.5)
    assert result.density_of_states.energies_ev == (-4.0, -2.0, 0.0, 2.0, 4.0)
    assert result.density_of_states.fermi_level_ev == pytest.approx(0.75)
    if spin_polarized:
        assert [channel.spin_channel for channel in result.density_of_states.channels] == [
            "spin_up", "spin_down"
        ]
        assert result.density_of_states.channels[1].density_states_per_ev == (2.0,) * 5
    else:
        assert result.density_of_states.channels[0].spin_channel == "total"
        assert result.density_of_states.channels[0].density_states_per_ev == (1.0,) * 5

    pdos = result.projected_density_of_states
    assert pdos is not None
    assert pdos.energies_ev == result.density_of_states.energies_ev
    expected_record_count = 16 if spin_polarized else 8
    assert len(pdos.records) == expected_record_count
    first = pdos.records[0]
    assert first.atom_index == 1
    assert first.element == "Na"
    assert first.angular_momentum == 0
    assert first.components[0].component_label == "s"
    assert first.local_dos_states_per_ev == first.components[0].density_states_per_ev
    p_record = next(record for record in pdos.records if record.angular_momentum == 1)
    assert [item.component_label for item in p_record.components] == ["p_y", "p_z", "p_x"]


def test_execute_gpaw_bands_returns_normalized_spin_channels(monkeypatch):
    import sys
    import types
    from types import SimpleNamespace

    class FakeAtoms:
        calc = None

        def get_potential_energy(self):
            return -8.0

    class FakeBandCalculator:
        def get_potential_energy(self):
            return -8.0

        def band_structure(self):
            return SimpleNamespace(energies=(
                ((-5.0, -2.0, 2.0, 4.0), (-4.5, -1.5, 2.5, 4.5), (-4.0, -1.0, 3.0, 5.0)),
                ((-5.1, -2.1, 1.9, 3.9), (-4.6, -1.6, 2.4, 4.4), (-4.1, -1.1, 2.9, 4.9)),
            ))

        def get_fermi_level(self):
            return 0.5

    class FakeCalculator:
        dft = object()

        def fixed_density(self, *, kpts, symmetry, nbands, convergence, txt):
            assert kpts == ((0.0, 0.0, 0.0), (0.25, 0.0, 0.0), (0.5, 0.0, 0.0))
            assert symmetry == "off"
            assert nbands == 4
            assert convergence == {"bands": 4}
            return FakeBandCalculator()

    fake_gpaw = types.ModuleType("gpaw")
    fake_gpaw.__version__ = "test-gpaw"
    monkeypatch.setitem(sys.modules, "gpaw", fake_gpaw)
    fake_ase_optimize = types.ModuleType("ase.optimize")
    fake_ase_optimize.BFGS = object
    monkeypatch.setitem(sys.modules, "ase.optimize", fake_ase_optimize)

    path = BandPath((
        BandPathPoint((0.0, 0.0, 0.0), "G", 2),
        BandPathPoint((0.5, 0.0, 0.0), "X", 0),
    ))
    value = settings(
        task=DFTTask.BANDS, band_path=path, number_of_bands=4,
        spin_polarized=True,
        requested_outputs=(DFTOutput.BAND_STRUCTURE,),
    )
    prepared = PreparedGPAWInput(
        atoms=FakeAtoms(), calculator_parameters={},
        plane_wave_cutoff_ev=350.0, task=DFTTask.BANDS,
        optimizer_fmax_ev_per_angstrom=None, cell_filter_parameters={},
    )
    monkeypatch.setattr(gpaw_module, "prepare_gpaw_input", lambda *args: prepared)
    monkeypatch.setattr(gpaw_module, "create_gpaw_calculator", lambda *args, **kwargs: FakeCalculator())

    result = execute_gpaw(crystal(), value)
    assert result.status is DFTExecutionStatus.SUCCEEDED, result.message
    assert [channel.spin_channel for channel in result.band_structure.channels] == [
        "spin_up", "spin_down"
    ]
    assert result.band_structure.channels[0].energies_ev[0] == (-5.0, -4.5, -4.0)
    assert result.band_structure.channels[1].energies_ev[0] == (-5.1, -4.6, -4.1)
    assert result.band_structure.fermi_level_ev == pytest.approx(0.5)
    assert len(result.band_structure.kpoints) == 3


def test_public_gpaw_dispatch_routes_bands_to_executor(monkeypatch):
    path = BandPath((
        BandPathPoint((0.0, 0.0, 0.0), "G", 2),
        BandPathPoint((0.5, 0.0, 0.0), "X", 0),
    ))
    value = settings(
        task=DFTTask.BANDS,
        band_path=path,
        number_of_bands=4,
        requested_outputs=(DFTOutput.BAND_STRUCTURE,),
    )
    expected = object()
    calls = []

    def fake_execute(structure, request, *, log_file=None, cancel_event=None):
        calls.append((structure, request, log_file, cancel_event))
        return expected

    monkeypatch.setattr(execution_module, "execute_gpaw", fake_execute)
    result = execute_dft_calculation("gpaw", crystal(), value, log_file="gpaw.log")

    assert result is expected
    assert len(calls) == 1
    assert calls[0][1:3] == (value, "gpaw.log")
    assert calls[0][3] is None



def test_gpaw_cancel_after_scf_writes_checkpoint_and_returns_cancelled(monkeypatch, tmp_path):
    import sys
    import threading
    import types

    cancel_event = threading.Event()

    class FakeAtoms:
        calc = None

        def get_potential_energy(self):
            cancel_event.set()
            return -1.0

    class FakeCalculator:
        dft = object()

        def write(self, path, mode):
            assert mode == "all"
            with open(path, "w", encoding="utf-8") as stream:
                stream.write("GPAW restart")

    fake_gpaw = types.ModuleType("gpaw")
    fake_gpaw.__version__ = "test-gpaw"
    monkeypatch.setitem(sys.modules, "gpaw", fake_gpaw)
    fake_ase_optimize = types.ModuleType("ase.optimize")
    fake_ase_optimize.BFGS = object
    monkeypatch.setitem(sys.modules, "ase.optimize", fake_ase_optimize)

    value = settings()
    prepared = PreparedGPAWInput(
        atoms=FakeAtoms(), calculator_parameters={},
        plane_wave_cutoff_ev=350.0, task=DFTTask.SCF,
        optimizer_fmax_ev_per_angstrom=None, cell_filter_parameters={},
    )
    monkeypatch.setattr(gpaw_module, "prepare_gpaw_input", lambda *args: prepared)
    monkeypatch.setattr(gpaw_module, "create_gpaw_calculator", lambda *args, **kwargs: FakeCalculator())

    result = execute_gpaw(
        crystal(), value, log_file=tmp_path / "logs" / "execution.log",
        cancel_event=cancel_event,
    )
    assert result.status is DFTExecutionStatus.CANCELLED
    checkpoint = tmp_path / "logs" / "gpaw-restart.gpw"
    assert checkpoint.read_text(encoding="utf-8") == "GPAW restart"



def test_gpaw_relax_cancels_at_optimizer_observer_with_checkpoint(monkeypatch, tmp_path):
    import sys
    import threading
    import types
    from types import SimpleNamespace

    cancel_event = threading.Event()

    class Cell:
        array = ((5.6, 0.0, 0.0), (0.0, 5.6, 0.0), (0.0, 0.0, 5.6))

    class FakeAtoms:
        cell = Cell()
        calc = None

        def get_potential_energy(self):
            return -1.0

        def get_forces(self):
            return ((0.001, 0.0, 0.0), (-0.001, 0.0, 0.0))

        def get_scaled_positions(self, wrap=False):
            return ((0.01, 0.0, 0.0), (0.49, 0.5, 0.5))

    class FakeCalculator:
        scf = SimpleNamespace(converged=True)

        def write(self, path, mode):
            assert mode == "all"
            with open(path, "w", encoding="utf-8") as stream:
                stream.write("ionic-step restart")

    class FakeBFGS:
        def __init__(self, target, logfile=None):
            self.target = target

        def attach(self, function, interval=1):
            self.observer = function

        def run(self, fmax):
            cancel_event.set()
            self.observer()
            return True

    fake_gpaw = types.ModuleType("gpaw")
    fake_gpaw.__version__ = "test-gpaw"
    monkeypatch.setitem(sys.modules, "gpaw", fake_gpaw)
    fake_ase_optimize = types.ModuleType("ase.optimize")
    fake_ase_optimize.BFGS = FakeBFGS
    monkeypatch.setitem(sys.modules, "ase.optimize", fake_ase_optimize)

    value = settings(
        task=DFTTask.RELAX,
        convergence=ConvergenceSettings(force_tolerance_ev_per_angstrom=0.02),
        requested_outputs=(DFTOutput.TOTAL_ENERGY, DFTOutput.FORCES),
    )
    prepared = PreparedGPAWInput(
        atoms=FakeAtoms(), calculator_parameters={},
        plane_wave_cutoff_ev=350.0, task=DFTTask.RELAX,
        optimizer_fmax_ev_per_angstrom=0.02, cell_filter_parameters={},
    )
    monkeypatch.setattr(gpaw_module, "prepare_gpaw_input", lambda *args: prepared)
    monkeypatch.setattr(gpaw_module, "create_gpaw_calculator", lambda *args, **kwargs: FakeCalculator())

    result = execute_gpaw(
        crystal(), value, log_file=tmp_path / "logs" / "execution.log",
        cancel_event=cancel_event,
    )
    assert result.status is DFTExecutionStatus.CANCELLED
    assert "ionic-step" in result.message
    assert (tmp_path / "logs" / "gpaw-restart.gpw").read_text(encoding="utf-8") == "ionic-step restart"
