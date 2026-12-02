"""SVG visualization tests use synthetic electronic-structure records."""
from xml.etree import ElementTree as ET
import pytest
from molecular_lab.calculations.electronic_structure_svg import (
    render_band_structure_svg, render_density_of_states_svg, render_projected_dos_svg,
)
from molecular_lab.materials.electronic_structure import (
    BandChannelData, BandStructureData, DensityOfStatesChannel,
    DensityOfStatesData, KPoint, ProjectedDOSComponent,
    ProjectedDOSRecord, ProjectedDensityOfStatesData,
)


def test_band_svg_is_valid_and_contains_each_band():
    data=BandStructureData(
        (KPoint((0,0,0),1),KPoint((.5,0,0),1)),
        (BandChannelData("spin<up>",((-1.,-.5),(.5,1.)),((2.,2.),(0.,0.))),),
        fermi_level_ev=0.0,
    )
    svg=render_band_structure_svg(data)
    root=ET.fromstring(svg)
    ns={"s":"http://www.w3.org/2000/svg"}
    assert len(root.findall(".//s:polyline",ns))==2
    assert "spin&lt;up&gt;" in svg
    assert "Fermi" not in svg  # reference line has no fabricated label


def test_dos_and_pdos_svg_render_curves():
    dos=DensityOfStatesData(
        (-1.,0.,1.),(DensityOfStatesChannel("total",(0.1,0.3,0.1)),),
        fermi_level_ev=0.,
    )
    assert len(ET.fromstring(render_density_of_states_svg(dos)).tag)>0
    pdos=ProjectedDensityOfStatesData(
        (-1.,0.,1.),(ProjectedDOSRecord(
            1,"C",1,0,"total",(0.1,0.2,0.1),
            (ProjectedDOSComponent(0,"s",(0.1,0.2,0.1)),),
        ),),fermi_level_ev=0.,
    )
    svg=render_projected_dos_svg(pdos)
    ET.fromstring(svg)
    assert "C1" in svg and "wfc 1" in svg


def test_renderer_rejects_invalid_dimensions():
    data=BandStructureData((KPoint((0,0,0),1),),(BandChannelData("total",((-1.,),(1.,))),),fermi_level_ev=0.)
    with pytest.raises(ValueError,match="dimensions"):
        render_band_structure_svg(data,width=200,height=200)
