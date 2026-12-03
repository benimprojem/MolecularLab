"""Round-trip tests for durable DFT settings snapshots."""
from molecular_lab.calculations.dft_settings import (
    BandPath,BandPathPoint,ConvergenceSettings,DOSSettings,DFTCalculationSettings,
    DFTOutput,DFTTask,EnergyCutoff,EnergyUnit,KPointMesh,KPointScheme,
    PseudopotentialReference,
)
from molecular_lab.calculations.settings_io import dft_settings_from_dict,dft_settings_to_dict

def test_dft_settings_snapshot_roundtrip():
    settings=DFTCalculationSettings(task=DFTTask.BANDS,exchange_correlation="PBE",
        energy_cutoff=EnergyCutoff(50,EnergyUnit.RYDBERG),kpoint_mesh=KPointMesh((4,4,4),KPointScheme.MONKHORST_PACK),
        pseudopotentials={"Si":PseudopotentialReference("Si","Si.upf","PBE","local",valence_electrons=4)},
        convergence=ConvergenceSettings(energy_tolerance_ev=1e-7,force_tolerance_ev_per_angstrom=0.02,max_scf_iterations=150),
        requested_outputs=(DFTOutput.BAND_STRUCTURE,),band_path=BandPath((BandPathPoint((0,0,0),"G",20),BandPathPoint((0.5,0,0),"X",0))),
        spin_polarized=True,total_magnetization=1,starting_magnetization={"Si":0.1})
    assert dft_settings_from_dict(dft_settings_to_dict(settings))==settings

def test_dos_settings_snapshot_roundtrip():
    settings=DFTCalculationSettings(task=DFTTask.DOS,exchange_correlation="PBE",energy_cutoff=EnergyCutoff(400),
        kpoint_mesh=KPointMesh((3,3,3),KPointScheme.MONKHORST_PACK),pseudopotentials={},
        requested_outputs=(DFTOutput.DENSITY_OF_STATES,DFTOutput.PROJECTED_DOS),dos=DOSSettings(-10,10,1501,0.1))
    assert dft_settings_from_dict(dft_settings_to_dict(settings))==settings


def test_old_settings_snapshot_defaults_total_magnetization_to_none():
    settings = DFTCalculationSettings(
        task=DFTTask.SCF, exchange_correlation="PBE",
        energy_cutoff=EnergyCutoff(50, EnergyUnit.RYDBERG),
        kpoint_mesh=KPointMesh((4, 4, 4), KPointScheme.MONKHORST_PACK),
        pseudopotentials={},
    )
    data = dft_settings_to_dict(settings)
    data.pop("total_magnetization", None)
    restored = dft_settings_from_dict(data)
    assert restored.total_magnetization is None
