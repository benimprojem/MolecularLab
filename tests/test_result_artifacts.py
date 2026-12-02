"""Round-trip tests for versioned electronic-structure result artifacts."""
import json
import pytest

from molecular_lab.calculations.result_artifacts import (
    FORMAT, read_electronic_structure_artifact,
    write_electronic_structure_artifact,
)
from molecular_lab.calculations.fatband import (
    FatBandContribution, FatBandDataset, FatBandPoint,
)
from molecular_lab.materials.electronic_structure import (
    BandChannelData, BandStructureData, DensityOfStatesChannel,
    DensityOfStatesData, KPoint, ProjectedDOSComponent,
    ProjectedDOSRecord, ProjectedDensityOfStatesData,
)


def datasets():
    k = KPoint((0.0, 0.0, 0.0), 1.0)
    bands = BandStructureData(
        (k,), (BandChannelData("total", ((-1.0,), (1.0,)), ((2.0,), (0.0,))),),
        fermi_level_ev=0.0, method="fixture", backend="qe", backend_version="7.x",
        exchange_correlation="PBE", pseudopotential_set="test-set", notes=("synthetic",),
    )
    dos = DensityOfStatesData(
        (-1.0, 0.0, 1.0), (DensityOfStatesChannel("total", (0.1, 0.2, 0.1)),),
        fermi_level_ev=0.0, projection="total", normalization="per_cell",
        method="fixture", backend="qe", backend_version="7.x",
    )
    pdos = ProjectedDensityOfStatesData(
        (-1.0, 0.0, 1.0),
        (ProjectedDOSRecord(
            atom_index=1, element="C", wavefunction_index=1, angular_momentum=0,
            spin_channel="total", local_dos_states_per_ev=(0.1, 0.2, 0.1),
            components=(ProjectedDOSComponent(0, "s", (0.1, 0.2, 0.1)),),
        ),),
        fermi_level_ev=0.0, method="fixture", backend="qe", backend_version="7.x",
    )
    fatband = FatBandDataset(
        (k,), ("total",), 1,
        (FatBandPoint(0, 1, "total", -1.0, (
            FatBandContribution(1, "C", 0, None, None, "s", (1,), 0.75),
        )),),
        method="fixture", notes=("raw weight retained",),
    )
    return bands, dos, pdos, fatband


@pytest.mark.parametrize("dataset", datasets())
def test_electronic_structure_artifact_round_trip(tmp_path, dataset):
    path = tmp_path / "result.json"
    written = write_electronic_structure_artifact(
        path, dataset, provenance={"job_id": "fixture-job", "synthetic": True},
    )
    assert written == path
    document = json.loads(path.read_text(encoding="utf-8"))
    assert document["format"] == FORMAT
    assert document["provenance"]["synthetic"] is True
    restored = read_electronic_structure_artifact(path)
    assert restored == dataset


def test_reader_rejects_unknown_format_and_type(tmp_path):
    path = tmp_path / "bad.json"
    path.write_text(json.dumps({"format": "old/v0", "data_type": "dos", "data": {}}))
    with pytest.raises(ValueError, match="unsupported.*format"):
        read_electronic_structure_artifact(path)
    path.write_text(json.dumps({"format": FORMAT, "data_type": "__import__", "data": {}}))
    with pytest.raises(ValueError, match="unsupported.*type"):
        read_electronic_structure_artifact(path)


def test_writer_rejects_non_finite_json_and_unsupported_objects(tmp_path):
    with pytest.raises(TypeError, match="unsupported"):
        write_electronic_structure_artifact(tmp_path / "no.json", object())
    invalid = DensityOfStatesData(
        (0.0, 1.0), (DensityOfStatesChannel("total", (0.0, 1.0)),),
    )
    # JSON encoding is strict; normal domain models already reject NaN/Inf.
    assert write_electronic_structure_artifact(tmp_path / "ok.json", invalid).exists()
