from molecular_lab.materials.catalog import (
    EvidenceKind, MaterialCandidate, MaterialCatalog, MaterialProperty,
    PropertyConstraint, load_bundled_material_catalog,
)
"""Material phases, defects, and physical-property models.

Version: 0.1 | Rev.: 04
"""

from molecular_lab.materials.electronic_structure import (
    BandChannelData, BandGapAssessment, BandGapStatus, BandStructureData,
    DensityOfStatesChannel, DensityOfStatesData, KPoint, assess_band_gap,
    ProjectedDOSComponent, ProjectedDOSRecord, ProjectedDensityOfStatesData,
)
from molecular_lab.materials.kpoint_mesh import BandStructureMesh, interpolate_band_energy
from molecular_lab.materials.effective_mass import EffectiveMassResult, calculate_effective_mass
from molecular_lab.materials.fermi_surface import FermiSurface, extract_fermi_surface
from molecular_lab.materials.electrical_classification import (
    ElectricalBehavior, ElectricalBehaviorAssessment, ElectricalClassificationCriteria,
    ElectricalMetric, assess_electrical_behavior,
)
from molecular_lab.materials.metamaterials import (
    MetamaterialDesign, MetamaterialMechanism, MetamaterialPropertyDomain,
    MetamaterialPropertyTarget, MetamaterialUnitCell, TargetRelation, UnitCellParameter,
)
from molecular_lab.materials.response import (
    ComplexValue, ConvergenceInfo, ConvergenceStatus, MaterialResponseDataset,
    ResponseSample, SolverProvenance,
)

__all__ = [
    "BandChannelData", "BandGapAssessment", "BandGapStatus", "BandStructureData", "BandStructureMesh", "interpolate_band_energy", "EffectiveMassResult", "calculate_effective_mass", "FermiSurface", "extract_fermi_surface",
    "DensityOfStatesChannel", "DensityOfStatesData", "KPoint", "assess_band_gap",
    "ProjectedDOSComponent", "ProjectedDOSRecord", "ProjectedDensityOfStatesData",
    "ComplexValue", "ConvergenceInfo", "ConvergenceStatus", "ElectricalBehavior",
    "ElectricalBehaviorAssessment", "ElectricalClassificationCriteria", "ElectricalMetric",
    "MaterialResponseDataset", "MetamaterialDesign", "MetamaterialMechanism",
    "MetamaterialPropertyDomain", "MetamaterialPropertyTarget", "MetamaterialUnitCell",
    "ResponseSample", "SolverProvenance", "TargetRelation", "UnitCellParameter",
    "assess_electrical_behavior", "EvidenceKind", "MaterialCandidate", "MaterialCatalog",
    "MaterialProperty", "PropertyConstraint", "load_bundled_material_catalog",
    "load_bundled_library_manifest", "validate_bundled_library",
]



def __getattr__(name):
    if name in {"load_bundled_library_manifest", "validate_bundled_library"}:
        from molecular_lab.materials import library
        return getattr(library, name)
    raise AttributeError(name)
