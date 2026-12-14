"""Calculation interfaces and computational backend adapters.

Version: 0.1 | Rev.: 04
"""

from molecular_lab.calculations.qe_projection import (
    AtomicWavefunction, QEAtomicProjectionCoefficient, QEAtomicProjectionData,
    QEProjectionParseError, parse_qe_atomic_proj_xml, read_qe_atomic_proj_xml,
    parse_qe_projwfc_band_output,
)
from molecular_lab.calculations.fatband import (
    build_band_index_mapping_by_energy,
    FatBandContribution, FatBandDataset, FatBandPoint, FatBandProjectionWarning,
    build_fatband_dataset, diagnose_fatband_projection_weights,
    validate_band_energy_spectra,
)
from molecular_lab.calculations.fatband_plot import (
    FatBandPlotData, FatBandPlotPoint, FatBandPlotSeries, FatBandSymmetryTick,
    prepare_fatband_plot_data,
)
from molecular_lab.calculations.fatband_svg import render_fatband_svg
from molecular_lab.calculations.qe_wannier import (
    QEBlochOverlapBlock, QEBlochOverlapData, QEBandOverlapAssignment, QEBandPathTracking, QEBandSubspaceOverlap, QEDegenerateBandPathAnalysis, QEBandEigenvalueData, QEWannierProjectionData, QEWannierParseError,
    QEWannierMeshError, QEKPointNeighbor, QEWannierProjection, map_path_kpoints_to_regular_mesh,
    build_regular_mesh_neighbor_links, extract_path_neighbor_links, extract_path_overlap_blocks, validate_mmn_neighbor_graph, render_wannier_nnkpts_block, render_wannier_nnkp, write_wannier_nnkp,
    qe_kpoints_2pi_over_alat_to_crystal,
    QEXMLParseError, QESavedKPointData,
    parse_qe_data_file_schema, read_qe_data_file_schema,
    map_qe_saved_kpoints_to_regular_mesh,
    parse_wannier_amn, read_wannier_amn, parse_wannier_eig, read_wannier_eig, validate_wannier_dataset_compatibility, validate_wannier_projection_definitions, parse_wannier_mmn, read_wannier_mmn, assign_bands_by_overlap, track_bands_along_path, group_degenerate_bands, compare_band_subspaces, analyze_degenerate_band_path, analyze_degenerate_band_path_from_data,
)

from molecular_lab.calculations.gpaw_overlap import calculate_gpaw_neighbor_overlap_magnitudes
from molecular_lab.calculations.band_tracking import (
    FatBandCharacterTrackPoint, FatBandCharacterTracking,
    track_fatband_character,
)

from molecular_lab.calculations.pdos_analysis import (
    BandEdgePDOSAnalysis, PDOSWindowSummary, ProjectedDOSAggregate,
    aggregate_projected_dos, analyze_band_edge_pdos,
    integrate_pdos_window, summarize_pdos_window,
)
from molecular_lab.calculations.dft_settings import (
    BandPath, BandPathPoint, ConvergenceSettings, DOSSettings,
    DFTCalculationSettings, DFTOutput, DFTTask, EnergyCutoff, EnergyUnit,
    KPointMesh, KPointScheme, PseudopotentialReference,
    SmearingScheme, SmearingSettings,
)
from molecular_lab.calculations.ase_bridge import (
    ASEBridgeError, ASEUnavailableError, ASEUnsupportedStructureError,
    ase_availability, to_ase_atoms,
)
from molecular_lab.calculations.quantum_espresso import (
    MolecularQESettings, prepare_qe_molecular_input,
    PreparedQEInput, PreparedQEPostprocessInput, QuantumEspressoInputError,
    prepare_pw_input, prepare_qe_bands_postprocess_input,
    prepare_qe_dos_postprocess_input, prepare_qe_projected_dos_postprocess_input,
    prepare_qe_fatband_projection_input,
)
from molecular_lab.calculations.gpaw import (
    GPAWInputError, GPAWUnavailableError, PreparedGPAWInput,
    build_optimization_target, create_gpaw_calculator, prepare_gpaw_input,
)
from molecular_lab.calculations.qe_output import (
    QEOutputParseError, parse_qe_bands_gnu, parse_qe_fermi_level,
    parse_qe_total_dos, read_qe_bands_gnu, read_qe_total_dos,
    parse_qe_projected_dos, read_qe_projected_dos,
)
from molecular_lab.calculations.molecular_dft import (
    MolecularDFTInputError, MolecularDFTResult, MolecularDFTSettings, MolecularOrbitalChannel,
    execute_gpaw_molecular_calculation, molecular_spin_setup,
)
from molecular_lab.calculations.execution import (
    DFTExecutionResult, DFTExecutionStatus,
    execute_dft_calculation, execute_gpaw, execute_gpaw_scf,
    execute_qe_bands, execute_qe_dos,
    execute_quantum_espresso, execute_quantum_espresso_scf,
)

__all__ = [
    "AtomicWavefunction", "QEAtomicProjectionCoefficient", "QEAtomicProjectionData",
    "QEProjectionParseError", "parse_qe_atomic_proj_xml", "read_qe_atomic_proj_xml",
    "parse_qe_projwfc_band_output",
    "FatBandContribution", "FatBandDataset", "FatBandPoint", "FatBandProjectionWarning",
    "build_fatband_dataset",
    "build_band_index_mapping_by_energy", "diagnose_fatband_projection_weights",
    "validate_band_energy_spectra",
    "FatBandPlotData", "FatBandPlotPoint", "FatBandPlotSeries", "FatBandSymmetryTick",
    "prepare_fatband_plot_data",
    "render_fatband_svg",
    "QEBlochOverlapBlock", "QEBlochOverlapData", "QEBandOverlapAssignment", "QEBandPathTracking", "QEBandSubspaceOverlap", "QEDegenerateBandPathAnalysis", "QEBandEigenvalueData", "QEWannierProjectionData", "QEWannierParseError", "QEWannierMeshError",
    "parse_wannier_amn", "read_wannier_amn", "parse_wannier_eig", "read_wannier_eig", "validate_wannier_dataset_compatibility", "validate_wannier_projection_definitions", "parse_wannier_mmn", "read_wannier_mmn", "assign_bands_by_overlap", "track_bands_along_path", "group_degenerate_bands", "compare_band_subspaces", "analyze_degenerate_band_path", "analyze_degenerate_band_path_from_data", "map_path_kpoints_to_regular_mesh",
    "QEKPointNeighbor", "QEWannierProjection", "build_regular_mesh_neighbor_links", "extract_path_neighbor_links", "extract_path_overlap_blocks", "validate_mmn_neighbor_graph", "render_wannier_nnkpts_block", "render_wannier_nnkp", "write_wannier_nnkp",
    "qe_kpoints_2pi_over_alat_to_crystal",
    "QEXMLParseError", "QESavedKPointData",
    "parse_qe_data_file_schema", "read_qe_data_file_schema",
    "map_qe_saved_kpoints_to_regular_mesh",
    "validate_wannier_kpoint_order",
    "parse_wannier_win_kpoints", "read_wannier_win_kpoints",
    "validate_wannier_win_kpoint_order",
    "render_wannier_win_kpoints",
    "validate_qe_neighbor_links",
    "FatBandCharacterTrackPoint", "FatBandCharacterTracking",
    "track_fatband_character",
    "BandEdgePDOSAnalysis", "PDOSWindowSummary", "ProjectedDOSAggregate",
    "aggregate_projected_dos", "analyze_band_edge_pdos",
    "integrate_pdos_window", "summarize_pdos_window",
    "ASEBridgeError", "ASEUnavailableError", "ASEUnsupportedStructureError",
    "ase_availability", "to_ase_atoms",
    "BandPath", "BandPathPoint", "ConvergenceSettings", "DOSSettings",
    "DFTCalculationSettings", "DFTOutput", "DFTTask",
    "EnergyCutoff", "EnergyUnit", "KPointMesh", "KPointScheme",
    "PseudopotentialReference", "SmearingScheme", "SmearingSettings",
    "MolecularQESettings", "prepare_qe_molecular_input",
    "PreparedQEInput", "PreparedQEPostprocessInput", "QuantumEspressoInputError",
    "prepare_pw_input", "prepare_qe_bands_postprocess_input",
    "prepare_qe_dos_postprocess_input", "prepare_qe_projected_dos_postprocess_input",
    "prepare_qe_fatband_projection_input",
    "QEOutputParseError", "parse_qe_bands_gnu", "parse_qe_fermi_level",
    "parse_qe_total_dos", "read_qe_bands_gnu", "read_qe_total_dos",
    "parse_qe_projected_dos", "read_qe_projected_dos",
    "GPAWInputError", "GPAWUnavailableError", "PreparedGPAWInput",
    "build_optimization_target", "create_gpaw_calculator", "prepare_gpaw_input",
    "MolecularDFTInputError", "MolecularDFTResult", "MolecularDFTSettings", "MolecularOrbitalChannel",
    "execute_gpaw_molecular_calculation", "molecular_spin_setup",
    "DFTExecutionResult", "DFTExecutionStatus",
    "execute_dft_calculation", "execute_gpaw", "execute_gpaw_scf",
    "execute_qe_bands", "execute_qe_dos",
    "execute_quantum_espresso", "execute_quantum_espresso_scf",
]
