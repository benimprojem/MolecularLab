"""Versioned JSON snapshot serialization for DFT calculation settings."""
from __future__ import annotations
from typing import Any
from molecular_lab.calculations.dft_settings import (
    BandPath,BandPathPoint,ConvergenceSettings,DOSSettings,DFTCalculationSettings,
    DFTOutput,DFTTask,EnergyCutoff,EnergyUnit,KPointMesh,KPointScheme,
    PseudopotentialReference,SmearingScheme,SmearingSettings,
)
FORMAT="molecular-lab-dft-settings/v1"

def dft_settings_to_dict(settings:DFTCalculationSettings)->dict[str,Any]:
    def cutoff(value):
        return None if value is None else {"value":value.value,"unit":value.unit.value}
    return {
        "format":FORMAT,"task":settings.task.value,"exchange_correlation":settings.exchange_correlation,
        "energy_cutoff":cutoff(settings.energy_cutoff),
        "charge_density_cutoff":cutoff(settings.charge_density_cutoff),
        "kpoint_mesh":{"grid":list(settings.kpoint_mesh.grid),"scheme":settings.kpoint_mesh.scheme.value,"shift":list(settings.kpoint_mesh.shift)},
        "pseudopotentials":{element:{"element":p.element,"file_name":p.file_name,"family":p.family,"source":p.source,
            "valence_electrons":p.valence_electrons,"checksum":p.checksum,"license":p.license} for element,p in settings.pseudopotentials.items()},
        "spin_polarized":settings.spin_polarized,"total_magnetization":settings.total_magnetization,"starting_magnetization":dict(settings.starting_magnetization),"number_of_bands":settings.number_of_bands,"spin_orbit_coupling":settings.spin_orbit_coupling,
        "smearing":None if settings.smearing is None else {"scheme":settings.smearing.scheme.value,"width":cutoff(settings.smearing.width)},
        "convergence":{"energy_tolerance_ev":settings.convergence.energy_tolerance_ev,
            "force_tolerance_ev_per_angstrom":settings.convergence.force_tolerance_ev_per_angstrom,
            "max_scf_iterations":settings.convergence.max_scf_iterations,"density_tolerance":settings.convergence.density_tolerance,
            "stress_tolerance_gpa":settings.convergence.stress_tolerance_gpa},
        "requested_outputs":[item.value for item in settings.requested_outputs],
        "temperature_kelvin":settings.temperature_kelvin,"pressure_gpa":settings.pressure_gpa,
        "band_path_ref":settings.band_path_ref,
        "band_path":None if settings.band_path is None else {"coordinate_system":settings.band_path.coordinate_system,
            "points":[{"coordinates":list(p.coordinates),"label":p.label,"points_to_next":p.points_to_next} for p in settings.band_path.points]},
        "dos":None if settings.dos is None else {"energy_min_ev":settings.dos.energy_min_ev,"energy_max_ev":settings.dos.energy_max_ev,
            "points":settings.dos.points,"broadening_ev":settings.dos.broadening_ev},
        "notes":settings.notes,"qe_band_overlap_tracking":settings.qe_band_overlap_tracking,
    }

def dft_settings_from_dict(data:dict[str,Any])->DFTCalculationSettings:
    if not isinstance(data,dict) or data.get("format")!=FORMAT:
        raise ValueError(f"expected DFT settings format {FORMAT!r}")
    try:
        def cutoff(value):
            return None if value is None else EnergyCutoff(value["value"],EnergyUnit(value["unit"]))
        mesh_data=data["kpoint_mesh"]
        mesh=KPointMesh(tuple(mesh_data["grid"]),KPointScheme(mesh_data["scheme"]),tuple(mesh_data.get("shift",(0,0,0))))
        pseudo={element:PseudopotentialReference(element=p["element"],file_name=p["file_name"],family=p["family"],source=p["source"],
            valence_electrons=p.get("valence_electrons"),checksum=p.get("checksum",""),license=p.get("license",""))
            for element,p in data.get("pseudopotentials",{}).items()}
        smear_data=data.get("smearing")
        smearing=None if smear_data is None else SmearingSettings(SmearingScheme(smear_data["scheme"]),cutoff(smear_data["width"]))
        conv=ConvergenceSettings(**data.get("convergence",{}))
        path_data=data.get("band_path")
        path=None if path_data is None else BandPath(tuple(BandPathPoint(tuple(p["coordinates"]),p["label"],p.get("points_to_next",20))
            for p in path_data["points"]),path_data.get("coordinate_system","crystal"))
        dos_data=data.get("dos")
        dos=None if dos_data is None else DOSSettings(**dos_data)
        return DFTCalculationSettings(task=DFTTask(data["task"]),exchange_correlation=data["exchange_correlation"],
            energy_cutoff=cutoff(data["energy_cutoff"]),charge_density_cutoff=cutoff(data.get("charge_density_cutoff")),
            kpoint_mesh=mesh,pseudopotentials=pseudo,spin_polarized=data.get("spin_polarized",False),total_magnetization=data.get("total_magnetization"),starting_magnetization=data.get("starting_magnetization",{}),number_of_bands=data.get("number_of_bands"),
            spin_orbit_coupling=data.get("spin_orbit_coupling",False),smearing=smearing,convergence=conv,
            requested_outputs=tuple(DFTOutput(item) for item in data["requested_outputs"]),
            temperature_kelvin=data.get("temperature_kelvin"),pressure_gpa=data.get("pressure_gpa"),
            band_path_ref=data.get("band_path_ref",""),band_path=path,dos=dos,notes=data.get("notes",""),
            qe_band_overlap_tracking=data.get("qe_band_overlap_tracking",False))
    except (KeyError,TypeError,ValueError) as exc:
        raise ValueError(f"invalid {FORMAT} settings snapshot: {exc}") from exc
