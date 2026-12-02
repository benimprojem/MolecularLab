"""Tests for the backend-neutral crystal JSON format."""
from molecular_lab.structures.crystal import CrystalSite, CrystalStructure
from molecular_lab.structures.io import crystal_structure_from_dict, crystal_structure_to_dict, read_crystal_structure, write_crystal_structure
import pytest

def sample():
    return CrystalStructure(
        structure_id="ordered-cell",
        lattice_vectors_angstrom=((3.,0.,0.),(0.,4.,0.),(0.,0.,5.)),
        sites=(CrystalSite("site-b","O",(.25,.5,.75)), CrystalSite("site-a","Si",(0.,0.,0.),occupancy=.5)),
        source="synthetic test", notes=("keep order",),
    )

def test_dict_roundtrip_preserves_site_order_and_coordinates():
    original=sample()
    restored=crystal_structure_from_dict(crystal_structure_to_dict(original))
    assert restored == original
    assert [s.site_id for s in restored.sites] == ["site-b","site-a"]

def test_file_roundtrip(tmp_path):
    original=sample()
    path=write_crystal_structure(original,tmp_path/"structures"/"sample.json")
    assert read_crystal_structure(path)==original

def test_rejects_unknown_format_and_invalid_values():
    with pytest.raises(ValueError,match="expected structure format"):
        crystal_structure_from_dict({"format":"other"})
    payload=crystal_structure_to_dict(sample())
    payload["sites"][0]["fractional_coordinates"]=[float("nan"),0,0]
    with pytest.raises(ValueError,match="finite"):
        crystal_structure_from_dict(payload)
