import pytest

from molecular_lab.calculations.qe_wannier import (
    QEWannierParseError, parse_wannier_mmn,
)


def mmn_text():
    return """Synthetic MMN fixture
2 2 1
1 2 0 0 0
1.0 0.0
2.0 0.0
3.0 0.0
4.0 0.0
2 1 0 0 0
5.0 0.0
6.0 0.0
7.0 0.0
8.0 0.0
"""


def test_mmn_parser_preserves_m_fastest_matrix_order_and_neighbor_indices():
    data = parse_wannier_mmn(mmn_text())

    assert data.number_of_bands == 2
    assert data.number_of_kpoints == 2
    assert data.neighbors_per_kpoint == 1
    assert data.comment == "Synthetic MMN fixture"

    first = data.neighbors(0)[0]
    assert first.neighbor_kpoint_index == 1
    assert first.reciprocal_shift == (0, 0, 0)
    assert first.matrix == (
        (1.0 + 0j, 3.0 + 0j),
        (2.0 + 0j, 4.0 + 0j),
    )

    second = data.neighbors(1)[0]
    assert second.neighbor_kpoint_index == 0
    assert second.matrix == (
        (5.0 + 0j, 7.0 + 0j),
        (6.0 + 0j, 8.0 + 0j),
    )


def test_mmn_parser_accepts_fortran_exponents_and_complex_values():
    text = """complex fixture
1 1 1
1 1 1 -1 0
1.25D+00 -2.5d-01
"""
    data = parse_wannier_mmn(text)
    assert data.blocks[0].reciprocal_shift == (1, -1, 0)
    assert data.blocks[0].matrix == ((1.25 - 0.25j,),)


@pytest.mark.parametrize(
    "text, message",
    [
        ("missing dimensions", "missing its comment or dimensions"),
        ("comment\n2 1\n", "three integers"),
        ("comment\n0 1 1\n", "positive"),
        ("comment\n1 1 1\n2 1 0 0 0\n1 0\n", "source k-point index"),
        ("comment\n1 1 1\n1 2 0 0 0\n1 0\n", "neighbor k-point index"),
        ("comment\n1 1 1\n1 1 0 0 0\n1\n", "contain 2 fields"),
        ("comment\n1 1 1\n1 1 0 0 0\nNaN 0\n", "finite"),
        ("comment\n1 1 1\n1 1 0 0 0\n1 0\nextra\n", "trailing data"),
    ],
)
def test_mmn_parser_rejects_malformed_input(text, message):
    with pytest.raises(QEWannierParseError, match=message):
        parse_wannier_mmn(text)


def test_mmn_neighbors_rejects_invalid_kpoint_index():
    data = parse_wannier_mmn(mmn_text())
    with pytest.raises(IndexError, match="outside"):
        data.neighbors(2)


def test_path_kpoints_map_to_complete_regular_mesh_modulo_reciprocal_vectors():
    from molecular_lab.calculations.qe_wannier import map_path_kpoints_to_regular_mesh

    mesh = (
        (0.0, 0.0, 0.0),
        (0.5, 0.0, 0.0),
        (0.0, 0.5, 0.0),
        (0.5, 0.5, 0.0),
    )
    path = ((0.0, 0.0, 0.0), (-0.5, 0.0, 0.0), (0.5, 0.5, 0.0))
    assert map_path_kpoints_to_regular_mesh(mesh, path) == (0, 1, 3)


def test_path_kpoint_mesh_mapping_rejects_incomplete_cartesian_grid():
    from molecular_lab.calculations.qe_wannier import (
        QEWannierMeshError, map_path_kpoints_to_regular_mesh,
    )

    with pytest.raises(QEWannierMeshError, match="complete regular mesh"):
        map_path_kpoints_to_regular_mesh(
            ((0.0, 0.0, 0.0), (0.5, 0.0, 0.0), (0.0, 0.5, 0.0)),
            ((0.0, 0.0, 0.0),),
        )


def test_path_kpoint_mesh_mapping_rejects_path_points_missing_from_mesh():
    from molecular_lab.calculations.qe_wannier import (
        QEWannierMeshError, map_path_kpoints_to_regular_mesh,
    )

    mesh = ((0.0, 0.0, 0.0), (0.5, 0.0, 0.0), (0.0, 0.5, 0.0), (0.5, 0.5, 0.0))
    with pytest.raises(QEWannierMeshError, match="not present"):
        map_path_kpoints_to_regular_mesh(mesh, ((0.25, 0.0, 0.0),))


def test_path_kpoint_mesh_mapping_rejects_duplicate_reciprocal_points():
    from molecular_lab.calculations.qe_wannier import (
        QEWannierMeshError, map_path_kpoints_to_regular_mesh,
    )

    with pytest.raises(QEWannierMeshError, match="duplicate"):
        map_path_kpoints_to_regular_mesh(
            ((0.0, 0.0, 0.0), (1.0, 0.0, 0.0)),
            ((0.0, 0.0, 0.0),),
        )


def test_path_kpoint_mesh_mapping_validates_tolerance():
    from molecular_lab.calculations.qe_wannier import (
        QEWannierMeshError, map_path_kpoints_to_regular_mesh,
    )

    with pytest.raises(QEWannierMeshError, match="tolerance"):
        map_path_kpoints_to_regular_mesh(
            ((0.0, 0.0, 0.0),), ((0.0, 0.0, 0.0),), tolerance=0
        )


def test_regular_mesh_neighbor_links_have_six_directed_neighbors_per_point():
    from molecular_lab.calculations.qe_wannier import build_regular_mesh_neighbor_links

    mesh = (
        (0.5, 0.5, 0.0),
        (0.0, 0.0, 0.0),
        (0.5, 0.0, 0.0),
        (0.0, 0.5, 0.0),
    )
    links = build_regular_mesh_neighbor_links(mesh)
    assert len(links) == 6 * len(mesh)
    for source in range(len(mesh)):
        source_links = [link for link in links if link.source_kpoint_index == source]
        assert len(source_links) == 6
        assert {link.direction for link in source_links} == {
            (1, 0, 0), (-1, 0, 0), (0, 1, 0),
            (0, -1, 0), (0, 0, 1), (0, 0, -1),
        }


def test_regular_mesh_neighbor_links_encode_reciprocal_boundary_crossings():
    from molecular_lab.calculations.qe_wannier import build_regular_mesh_neighbor_links

    mesh = ((0.0, 0.0, 0.0), (0.5, 0.0, 0.0))
    links = build_regular_mesh_neighbor_links(mesh)
    boundary = next(
        link for link in links
        if link.source_kpoint_index == 1 and link.direction == (1, 0, 0)
    )
    assert boundary.neighbor_kpoint_index == 0
    assert boundary.reciprocal_shift == (1, 0, 0)


def test_regular_mesh_neighbor_links_keep_one_point_axis_as_shifted_self_links():
    from molecular_lab.calculations.qe_wannier import build_regular_mesh_neighbor_links

    links = build_regular_mesh_neighbor_links(((0.0, 0.0, 0.0),))
    z_links = [link for link in links if link.direction[2] != 0]
    assert len(z_links) == 2
    assert all(link.neighbor_kpoint_index == 0 for link in z_links)
    assert {link.reciprocal_shift for link in z_links} == {
        (0, 0, 1), (0, 0, -1),
    }


def test_regular_mesh_neighbor_links_reject_nonuniform_axis_spacing():
    from molecular_lab.calculations.qe_wannier import (
        QEWannierMeshError, build_regular_mesh_neighbor_links,
    )

    mesh = tuple(
        (x, y, 0.0)
        for x in (0.0, 0.2, 0.5)
        for y in (0.0, 0.5)
    )
    with pytest.raises(QEWannierMeshError, match="uniformly spaced"):
        build_regular_mesh_neighbor_links(mesh)


def test_extract_path_neighbor_links_selects_ordered_edges_and_keeps_g_shifts():
    from molecular_lab.calculations.qe_wannier import (
        build_regular_mesh_neighbor_links, extract_path_neighbor_links,
    )

    mesh = (
        (0.5, 0.5, 0.0),
        (0.0, 0.0, 0.0),
        (0.5, 0.0, 0.0),
        (0.0, 0.5, 0.0),
    )
    selected = extract_path_neighbor_links(
        (1, 2, 0),
        build_regular_mesh_neighbor_links(mesh),
        directions=((1, 0, 0), (0, 1, 0)),
    )
    assert tuple(
        (link.source_kpoint_index, link.neighbor_kpoint_index, link.direction)
        for link in selected
    ) == ((1, 2, (1, 0, 0)), (2, 0, (0, 1, 0)))


def test_extract_path_neighbor_links_preserves_periodic_boundary_shift():
    from molecular_lab.calculations.qe_wannier import (
        build_regular_mesh_neighbor_links, extract_path_neighbor_links,
    )

    mesh = ((0.0, 0.0, 0.0), (0.5, 0.0, 0.0))
    selected = extract_path_neighbor_links(
        (1, 0), build_regular_mesh_neighbor_links(mesh),
        directions=((1, 0, 0),),
    )
    assert selected[0].reciprocal_shift == (1, 0, 0)


def test_extract_path_neighbor_links_rejects_ambiguous_two_point_axis():
    from molecular_lab.calculations.qe_wannier import (
        QEWannierMeshError, build_regular_mesh_neighbor_links,
        extract_path_neighbor_links,
    )

    mesh = ((0.0, 0.0, 0.0), (0.5, 0.0, 0.0))
    with pytest.raises(QEWannierMeshError, match="ambiguous"):
        extract_path_neighbor_links(
            (0, 1), build_regular_mesh_neighbor_links(mesh)
        )


def test_extract_path_neighbor_links_rejects_sparse_or_diagonal_segments():
    from molecular_lab.calculations.qe_wannier import (
        QEWannierMeshError, build_regular_mesh_neighbor_links,
        extract_path_neighbor_links,
    )

    mesh = tuple(
        (x, y, 0.0) for x in (0.0, 0.5) for y in (0.0, 0.5)
    )
    links = build_regular_mesh_neighbor_links(mesh)
    with pytest.raises(QEWannierMeshError, match="nearest-neighbor"):
        extract_path_neighbor_links((0, 3), links, directions=((1, 0, 0),))
    with pytest.raises(QEWannierMeshError, match="nearest-neighbor"):
        extract_path_neighbor_links((0, 1), links, directions=((1, 0, 0),))


def test_extract_path_neighbor_links_validates_direction_hints():
    from molecular_lab.calculations.qe_wannier import (
        QEWannierMeshError, build_regular_mesh_neighbor_links,
        extract_path_neighbor_links,
    )

    links = build_regular_mesh_neighbor_links(((0.0, 0.0, 0.0), (0.5, 0.0, 0.0)))
    with pytest.raises(QEWannierMeshError, match="one direction per"):
        extract_path_neighbor_links((0, 1), links, directions=())
    with pytest.raises(QEWannierMeshError, match="signed Cartesian"):
        extract_path_neighbor_links((0, 1), links, directions=((1, 1, 0),))

def test_extract_path_overlap_blocks_matches_full_edge_identity_and_path_order():
    from molecular_lab.calculations.qe_wannier import (
        build_regular_mesh_neighbor_links, extract_path_neighbor_links,
        extract_path_overlap_blocks, parse_wannier_mmn,
    )

    mesh = ((0.0, 0.0, 0.0), (0.5, 0.0, 0.0))
    links = build_regular_mesh_neighbor_links(mesh)
    path_links = extract_path_neighbor_links(
        (0, 1, 0), links, directions=((-1, 0, 0), (1, 0, 0)),
    )
    mmn = parse_wannier_mmn(
        """two-point periodic axis
1 2 2
1 2 0 0 0
1.0 0.0
1 2 -1 0 0
2.0 0.0
2 1 1 0 0
3.0 0.0
2 1 0 0 0
4.0 0.0
"""
    )
    blocks = extract_path_overlap_blocks(mmn, path_links)
    assert tuple(block.reciprocal_shift for block in blocks) == (
        (-1, 0, 0), (1, 0, 0),
    )
    assert tuple(block.matrix[0][0] for block in blocks) == (2 + 0j, 3 + 0j)


def test_extract_path_overlap_blocks_rejects_missing_edge_and_wrong_input():
    from molecular_lab.calculations.qe_wannier import (
        QEWannierMeshError, QEKPointNeighbor, extract_path_overlap_blocks,
        parse_wannier_mmn,
    )

    mmn = parse_wannier_mmn(
        """one edge only
1 2 1
1 2 0 0 0
1.0 0.0
2 1 0 0 0
2.0 0.0
"""
    )
    with pytest.raises(QEWannierMeshError, match="missing path edge"):
        extract_path_overlap_blocks(
            mmn, (QEKPointNeighbor(0, 1, (-1, 0, 0), (-1, 0, 0)),)
        )
    with pytest.raises(QEWannierMeshError, match="QEBlochOverlapData"):
        extract_path_overlap_blocks(
            object(), (QEKPointNeighbor(0, 1, (0, 0, 0), (1, 0, 0)),)
        )


def test_overlap_assignment_uses_global_optimum_not_row_greedy():
    from molecular_lab.calculations.qe_wannier import (
        QEBlochOverlapBlock, assign_bands_by_overlap,
    )
    block = QEBlochOverlapBlock(
        0, 1, (0, 0, 0), 0,
        ((0.9 + 0j, 0.8 + 0j), (0.85 + 0j, 0.1 + 0j)),
    )
    result = assign_bands_by_overlap(block)
    assert result.source_to_target == (1, 0)
    assert result.overlap_magnitudes == pytest.approx((0.8, 0.85))
    assert result.total_squared_overlap == pytest.approx(0.8**2 + 0.85**2)


def test_overlap_assignment_handles_complex_matrices_and_three_band_permutation():
    from molecular_lab.calculations.qe_wannier import (
        QEBlochOverlapBlock, assign_bands_by_overlap,
    )
    block = QEBlochOverlapBlock(
        2, 3, (0, 0, 0), 0,
        (
            (0.0 + 0j, 0.0 + 0j, 0.7 + 0.7j),
            (0.8 + 0j, 0.0 + 0j, 0.0 + 0j),
            (0.0 + 0j, 0.9 + 0j, 0.0 + 0j),
        ),
    )
    result = assign_bands_by_overlap(block)
    assert result.source_to_target == (2, 0, 1)
    assert result.overlap_magnitudes == pytest.approx((0.98**0.5, 0.8, 0.9))


def test_overlap_assignment_rejects_wrong_input_type():
    from molecular_lab.calculations.qe_wannier import QEWannierMeshError, assign_bands_by_overlap
    with pytest.raises(QEWannierMeshError, match="QEBlochOverlapBlock"):
        assign_bands_by_overlap(object())


def test_render_complete_nnkp_preserves_qe_xml_order_and_writes_required_blocks():
    from molecular_lab.calculations.qe_wannier import (
        QEWannierProjection, parse_qe_data_file_schema,
        build_regular_mesh_neighbor_links, render_wannier_nnkp,
    )
    saved = parse_qe_data_file_schema(qe_schema_xml().replace("0.25 0.5 0.75", "0.5 0.0 0.0"))
    links = build_regular_mesh_neighbor_links(saved.crystal_kpoints)
    projection = QEWannierProjection(
        centre=(0.0, 0.0, 0.0), angular_momentum=0,
        magnetic_quantum_number=1, radial_index=1, zona_per_angstrom=2.0,
    )
    text = render_wannier_nnkp(saved, links, (projection,), exclude_bands=(1, 3))
    assert text.startswith("Generated by MolecularLab")
    assert "begin real_lattice" in text and "end real_lattice" in text
    assert "begin recip_lattice" in text and "end recip_lattice" in text
    kblock = text.split("begin kpoints", 1)[1].split("end kpoints", 1)[0]
    expected = "\n".join("  " + "  ".join(f"{v:.12f}" for v in p)
                          for p in saved.crystal_kpoints)
    assert expected in kblock
    assert "begin projections\n1\n" in text
    assert "begin nnkpts\n6\n" in text
    assert "begin exclude_bands\n2\n1\n3\nend exclude_bands" in text
    assert text.endswith("\n")


def test_nnkp_reciprocal_lattice_is_dual_to_real_lattice():
    from molecular_lab.calculations.qe_wannier import (
        QEWannierProjection, parse_qe_data_file_schema,
        build_regular_mesh_neighbor_links, render_wannier_nnkp,
    )
    saved = parse_qe_data_file_schema(qe_schema_xml().replace("0.25 0.5 0.75", "0.5 0.0 0.0"))
    text = render_wannier_nnkp(
        saved, build_regular_mesh_neighbor_links(saved.crystal_kpoints),
        (QEWannierProjection((0, 0, 0), 0, 1, 1),),
    )
    real_text = text.split("begin real_lattice", 1)[1].split("end real_lattice", 1)[0]
    recip_text = text.split("begin recip_lattice", 1)[1].split("end recip_lattice", 1)[0]
    real = [[float(x) for x in line.split()] for line in real_text.splitlines() if line.strip()]
    recip = [[float(x) for x in line.split()] for line in recip_text.splitlines() if line.strip()]
    for i in range(3):
        for j in range(3):
            dot = sum(real[i][k] * recip[j][k] for k in range(3))
            assert dot == pytest.approx(2 * 3.141592653589793 if i == j else 0.0)


def test_nnkp_renderer_requires_explicit_valid_projections_and_valid_exclusions():
    from molecular_lab.calculations.qe_wannier import (
        QEWannierMeshError, QEWannierProjection, parse_qe_data_file_schema,
        build_regular_mesh_neighbor_links, render_wannier_nnkp,
    )
    saved = parse_qe_data_file_schema(qe_schema_xml().replace("0.25 0.5 0.75", "0.5 0.0 0.0"))
    links = build_regular_mesh_neighbor_links(saved.crystal_kpoints)
    with pytest.raises(QEWannierMeshError, match="projection is required"):
        render_wannier_nnkp(saved, links, ())
    with pytest.raises(ValueError, match="orthogonal"):
        QEWannierProjection((0, 0, 0), 1, 1, 1, z_axis=(0, 0, 1), x_axis=(0, 0, 2))
    projection = QEWannierProjection((0, 0, 0), 0, 1, 1)
    with pytest.raises(QEWannierMeshError, match="positive one-based"):
        render_wannier_nnkp(saved, links, (projection,), exclude_bands=(0,))


def test_write_wannier_nnkp_writes_rendered_payload(tmp_path):
    from molecular_lab.calculations.qe_wannier import (
        QEWannierProjection, parse_qe_data_file_schema,
        build_regular_mesh_neighbor_links, render_wannier_nnkp, write_wannier_nnkp,
    )
    saved = parse_qe_data_file_schema(qe_schema_xml().replace("0.25 0.5 0.75", "0.5 0.0 0.0"))
    links = build_regular_mesh_neighbor_links(saved.crystal_kpoints)
    projection = QEWannierProjection((0, 0, 0), 0, 1, 1)
    expected = render_wannier_nnkp(saved, links, (projection,))
    destination = tmp_path / "fixture.nnkp"
    result = write_wannier_nnkp(destination, saved, links, (projection,))
    assert result == destination
    assert destination.read_text(encoding="utf-8") == expected


def test_nnkp_renderer_rejects_neighbor_graph_from_different_mesh_order():
    from molecular_lab.calculations.qe_wannier import (
        QEWannierMeshError, QEWannierProjection, parse_qe_data_file_schema,
        build_regular_mesh_neighbor_links, render_wannier_nnkp,
    )
    saved = parse_qe_data_file_schema(qe_schema_xml().replace("0.25 0.5 0.75", "0.5 0.0 0.0"))
    wrong_order_mesh = tuple(reversed(saved.crystal_kpoints))
    wrong_links = build_regular_mesh_neighbor_links(wrong_order_mesh)
    with pytest.raises(QEWannierMeshError, match="saved QE k-point order"):
        render_wannier_nnkp(
            saved, wrong_links, (QEWannierProjection((0, 0, 0), 0, 1, 1),)
        )


def test_render_wannier_nnkpts_block_uses_one_based_indices_and_fixed_count():
    from molecular_lab.calculations.qe_wannier import (
        build_regular_mesh_neighbor_links, render_wannier_nnkpts_block,
    )

    mesh = ((0.0, 0.0, 0.0), (0.5, 0.0, 0.0))
    block = render_wannier_nnkpts_block(
        build_regular_mesh_neighbor_links(mesh), number_of_kpoints=2
    )
    lines = block.splitlines()
    assert lines[:2] == ["begin nnkpts", "6"]
    assert lines[-1] == "end nnkpts"
    assert len(lines) == 2 + 6 * 2 + 1
    assert lines[2].startswith("1 ")
    assert lines[8].startswith("2 ")


def test_render_wannier_nnkpts_block_rejects_inconsistent_neighbor_counts():
    from molecular_lab.calculations.qe_wannier import (
        QEKPointNeighbor, QEWannierMeshError, render_wannier_nnkpts_block,
    )

    links = (
        QEKPointNeighbor(0, 1, (0, 0, 0), (1, 0, 0)),
        QEKPointNeighbor(1, 0, (0, 0, 0), (-1, 0, 0)),
        QEKPointNeighbor(1, 1, (0, 0, 1), (0, 0, 1)),
    )
    with pytest.raises(QEWannierMeshError, match="same positive number"):
        render_wannier_nnkpts_block(links, number_of_kpoints=2)


def test_render_wannier_nnkpts_block_rejects_out_of_range_indices():
    from molecular_lab.calculations.qe_wannier import (
        QEKPointNeighbor, QEWannierMeshError, render_wannier_nnkpts_block,
    )

    with pytest.raises(QEWannierMeshError, match="outside"):
        render_wannier_nnkpts_block(
            (QEKPointNeighbor(0, 2, (0, 0, 0), (1, 0, 0)),),
            number_of_kpoints=2,
        )


def test_qe_kpoint_cartesian_to_crystal_conversion_for_orthorhombic_cell():
    from molecular_lab.calculations.qe_wannier import (
        qe_kpoints_2pi_over_alat_to_crystal,
    )

    converted = qe_kpoints_2pi_over_alat_to_crystal(
        ((0.25, 0.5, 0.75),),
        ((4.0, 0.0, 0.0), (0.0, 6.0, 0.0), (0.0, 0.0, 8.0)),
        alat_bohr=4.0,
    )
    assert converted[0] == pytest.approx((0.25, 0.75, 1.5))


def test_qe_kpoint_cartesian_to_crystal_conversion_handles_triclinic_cell():
    from molecular_lab.calculations.qe_wannier import (
        qe_kpoints_2pi_over_alat_to_crystal,
    )

    converted = qe_kpoints_2pi_over_alat_to_crystal(
        ((0.25, 0.5, 0.75),),
        ((2.0, 0.0, 0.0), (1.0, 3.0, 0.0), (0.0, 0.0, 4.0)),
        alat_bohr=2.0,
    )
    assert converted[0] == pytest.approx((0.25, 0.875, 1.5))


def test_qe_kpoint_cartesian_to_crystal_rejects_singular_lattice():
    from molecular_lab.calculations.qe_wannier import (
        QEWannierMeshError, qe_kpoints_2pi_over_alat_to_crystal,
    )

    with pytest.raises(QEWannierMeshError, match="nonsingular"):
        qe_kpoints_2pi_over_alat_to_crystal(
            ((0.0, 0.0, 0.0),),
            ((1.0, 0.0, 0.0), (2.0, 0.0, 0.0), (0.0, 0.0, 1.0)),
            alat_bohr=1.0,
        )


def qe_schema_xml(namespace=True):
    ns = ' xmlns="http://www.quantum-espresso.org/ns/qes/qes-1.0"' if namespace else ""
    return f"""<?xml version="1.0"?>
<espresso{ns}>
  <output>
    <atomic_structure nat="2" alat="4.0">
      <cell>
        <a1>4.0 0.0 0.0</a1>
        <a2>0.0 6.0 0.0</a2>
        <a3>0.0 0.0 8.0</a3>
      </cell>
    </atomic_structure>
    <band_structure>
      <nks>2</nks>
      <ks_energies><k_point weight="0.5">0.0 0.0 0.0</k_point></ks_energies>
      <ks_energies><k_point weight="5.0D-1">0.25 0.5 0.75</k_point></ks_energies>
    </band_structure>
  </output>
</espresso>
"""


def test_qe_schema_parser_extracts_ordered_kpoints_and_converts_coordinates():
    from molecular_lab.calculations.qe_wannier import parse_qe_data_file_schema

    data = parse_qe_data_file_schema(qe_schema_xml())
    assert data.number_of_kpoints == 2
    assert data.alat_bohr == pytest.approx(4.0)
    assert data.direct_lattice_vectors_bohr == (
        (4.0, 0.0, 0.0), (0.0, 6.0, 0.0), (0.0, 0.0, 8.0),
    )
    assert data.raw_kpoints_2pi_over_alat == (
        (0.0, 0.0, 0.0), (0.25, 0.5, 0.75),
    )
    assert data.crystal_kpoints[0] == pytest.approx((0.0, 0.0, 0.0))
    assert data.crystal_kpoints[1] == pytest.approx((0.25, 0.75, 1.5))
    assert data.kpoint_weights == pytest.approx((0.5, 0.5))


def test_qe_schema_parser_supports_xml_without_namespace():
    from molecular_lab.calculations.qe_wannier import parse_qe_data_file_schema

    data = parse_qe_data_file_schema(qe_schema_xml(namespace=False))
    assert data.number_of_kpoints == 2
    assert data.crystal_kpoints[1] == pytest.approx((0.25, 0.75, 1.5))


@pytest.mark.parametrize("xml, message", [
    ("<espresso><output>", "well-formed"),
    ("<espresso><output><band_structure/></output></espresso>", "atomic_structure"),
    (qe_schema_xml().replace('alat="4.0"', ''), "alat"),
    (qe_schema_xml().replace("<nks>2</nks>", "<nks>3</nks>"), "declares 3"),
    (qe_schema_xml().replace("<a3>0.0 0.0 8.0</a3>", "<a3>0.0 0.0 0.0</a3>"), "nonsingular"),
    (qe_schema_xml().replace("0.25 0.5 0.75", "0.25 bad 0.75"), "non-numeric"),
])
def test_qe_schema_parser_rejects_invalid_or_incomplete_xml(xml, message):
    from molecular_lab.calculations.qe_wannier import (
        QEXMLParseError, parse_qe_data_file_schema,
    )

    with pytest.raises(QEXMLParseError, match=message):
        parse_qe_data_file_schema(xml)


def test_qe_schema_parser_rejects_missing_kpoint_record():
    from molecular_lab.calculations.qe_wannier import (
        QEXMLParseError, parse_qe_data_file_schema,
    )

    xml = qe_schema_xml().replace(
        '      <ks_energies><k_point weight="5.0D-1">0.25 0.5 0.75</k_point></ks_energies>\n',
        "",
    )
    with pytest.raises(QEXMLParseError, match="contains 1 ks_energies"):
        parse_qe_data_file_schema(xml)


def test_qe_xml_saved_order_maps_path_points_and_builds_neighbor_graph():
    from molecular_lab.calculations.qe_wannier import (
        build_regular_mesh_neighbor_links,
        map_qe_saved_kpoints_to_regular_mesh,
        parse_qe_data_file_schema,
    )

    xml = """<espresso><output>
      <atomic_structure alat="4.0"><cell>
        <a1>4.0 0.0 0.0</a1><a2>0.0 6.0 0.0</a2><a3>0.0 0.0 8.0</a3>
      </cell></atomic_structure>
      <band_structure><nks>4</nks>
        <ks_energies><k_point>0.5 0.3333333333333333 0.0</k_point></ks_energies>
        <ks_energies><k_point>0.0 0.0 0.0</k_point></ks_energies>
        <ks_energies><k_point>0.5 0.0 0.0</k_point></ks_energies>
        <ks_energies><k_point>0.0 0.3333333333333333 0.0</k_point></ks_energies>
      </band_structure>
    </output></espresso>"""
    saved = parse_qe_data_file_schema(xml)
    path = ((0.0, 0.0, 0.0), (0.5, 0.0, 0.0), (0.5, 0.5, 0.0))

    # XML order is intentionally non-lexicographic and must remain authoritative.
    assert saved.crystal_kpoints == (
        (0.5, 0.5, 0.0), (0.0, 0.0, 0.0),
        (0.5, 0.0, 0.0), (0.0, 0.5, 0.0),
    )
    assert map_qe_saved_kpoints_to_regular_mesh(saved, path) == (1, 2, 0)

    links = build_regular_mesh_neighbor_links(saved.crystal_kpoints)
    assert len(links) == 6 * saved.number_of_kpoints
    assert {link.source_kpoint_index for link in links} == {0, 1, 2, 3}
    # The link indices still address the original XML sequence, not sorted points.
    x_positive_from_xml_second = next(
        link for link in links
        if link.source_kpoint_index == 1 and link.direction == (1, 0, 0)
    )
    assert x_positive_from_xml_second.neighbor_kpoint_index == 2


def test_qe_xml_path_mapping_rejects_non_saved_data_input():
    from molecular_lab.calculations.qe_wannier import map_qe_saved_kpoints_to_regular_mesh

    with pytest.raises(TypeError, match="QESavedKPointData"):
        map_qe_saved_kpoints_to_regular_mesh(
            ((0.0, 0.0, 0.0),), ((0.0, 0.0, 0.0),)
        )


def test_track_bands_along_path_composes_three_edge_permutations():
    from molecular_lab.calculations.qe_wannier import (
        QEBlochOverlapBlock, track_bands_along_path,
    )

    def block(source, target, permutation):
        matrix = tuple(
            tuple(0.95 + 0j if column == permutation[row] else 0.01 + 0j
                  for column in range(3))
            for row in range(3)
        )
        return QEBlochOverlapBlock(source, target, (0, 0, 0), 0, matrix)

    result = track_bands_along_path((
        block(0, 2, (1, 0, 2)),
        block(2, 1, (2, 0, 1)),
        block(1, 3, (1, 2, 0)),
    ))
    assert result.kpoint_indices == (0, 2, 1, 3)
    assert result.bands_by_kpoint == (
        (0, 1, 2), (1, 0, 2), (0, 2, 1), (1, 0, 2),
    )
    assert tuple(item.source_to_target for item in result.edge_assignments) == (
        (1, 0, 2), (2, 0, 1), (1, 2, 0),
    )


def test_track_bands_along_path_can_track_a_selected_initial_subset():
    from molecular_lab.calculations.qe_wannier import (
        QEBlochOverlapBlock, track_bands_along_path,
    )

    block = QEBlochOverlapBlock(
        4, 7, (0, 0, 0), 0,
        (
            (0j, 0.9 + 0j, 0j),
            (0.9 + 0j, 0j, 0j),
            (0j, 0j, 0.9 + 0j),
        ),
    )
    result = track_bands_along_path((block,), initial_bands=(2, 0))
    assert result.kpoint_indices == (4, 7)
    assert result.bands_by_kpoint == ((2, 0), (2, 1))


def test_track_bands_along_path_rejects_disconnected_edges_and_dimensions():
    from molecular_lab.calculations.qe_wannier import (
        QEBlochOverlapBlock, QEWannierMeshError, track_bands_along_path,
    )

    identity2 = ((1 + 0j, 0j), (0j, 1 + 0j))
    identity3 = (
        (1 + 0j, 0j, 0j),
        (0j, 1 + 0j, 0j),
        (0j, 0j, 1 + 0j),
    )
    first = QEBlochOverlapBlock(0, 1, (0, 0, 0), 0, identity2)
    disconnected = QEBlochOverlapBlock(2, 3, (0, 0, 0), 0, identity2)
    wrong_size = QEBlochOverlapBlock(1, 3, (0, 0, 0), 0, identity3)
    with pytest.raises(QEWannierMeshError, match="disconnected"):
        track_bands_along_path((first, disconnected))
    with pytest.raises(QEWannierMeshError, match="dimensions differ"):
        track_bands_along_path((first, wrong_size))


def test_track_bands_along_path_validates_initial_band_selection():
    from molecular_lab.calculations.qe_wannier import (
        QEBlochOverlapBlock, QEWannierMeshError, track_bands_along_path,
    )

    block = QEBlochOverlapBlock(
        0, 1, (0, 0, 0), 0,
        ((1 + 0j, 0j), (0j, 1 + 0j)),
    )
    for selected in ((), (0, 0), (-1,), (2,), (True,)):
        with pytest.raises(QEWannierMeshError):
            track_bands_along_path((block,), initial_bands=selected)


def test_group_degenerate_bands_uses_energy_spread_and_preserves_original_indices():
    from molecular_lab.calculations.qe_wannier import group_degenerate_bands

    groups = group_degenerate_bands(
        (1.0, 0.0002, 0.0, 1.0002), tolerance_ev=0.001
    )
    assert groups == ((2, 1), (0, 3))

    # Adjacent chaining must not create a group wider than the tolerance.
    assert group_degenerate_bands(
        (0.0, 0.0004, 0.0008, 1.0), tolerance_ev=0.0005
    ) == ((0, 1), (2,), (3,))


def test_group_degenerate_bands_rejects_invalid_energy_or_tolerance():
    from molecular_lab.calculations.qe_wannier import (
        QEWannierMeshError, group_degenerate_bands,
    )

    with pytest.raises(QEWannierMeshError, match="tolerance_ev"):
        group_degenerate_bands((0.0, 1.0), tolerance_ev=-1.0)
    with pytest.raises(QEWannierMeshError, match="finite numbers"):
        group_degenerate_bands((0.0, float("nan")), tolerance_ev=0.01)
    with pytest.raises(QEWannierMeshError, match="cannot be empty"):
        group_degenerate_bands((), tolerance_ev=0.01)


def test_compare_band_subspaces_reports_singular_values_without_individual_mapping():
    from molecular_lab.calculations.qe_wannier import (
        QEBlochOverlapBlock, compare_band_subspaces,
    )

    # This complex matrix is unitary: the two-dimensional subspaces coincide,
    # although individual basis vectors are mixed by a rotation.
    block = QEBlochOverlapBlock(
        0, 1, (0, 0, 0), 0,
        (
            (0.6 + 0j, 0.8j),
            (0.8j, 0.6 + 0j),
        ),
    )
    result = compare_band_subspaces(block, (0, 1), (0, 1))
    assert result.source_bands == (0, 1)
    assert result.target_bands == (0, 1)
    assert result.singular_values == pytest.approx((1.0, 1.0), abs=1e-10)
    assert result.total_squared_overlap == pytest.approx(2.0)


def test_compare_band_subspaces_handles_rectangular_selected_groups():
    from molecular_lab.calculations.qe_wannier import (
        QEBlochOverlapBlock, compare_band_subspaces,
    )

    block = QEBlochOverlapBlock(
        0, 1, (0, 0, 0), 0,
        (
            (0.8 + 0j, 0j, 0j),
            (0j, 0.6 + 0j, 0j),
            (0j, 0j, 0.2 + 0j),
        ),
    )
    result = compare_band_subspaces(block, (0, 1), (0, 1, 2))
    assert result.singular_values == pytest.approx((0.8, 0.6))
    assert result.total_squared_overlap == pytest.approx(1.0)


def test_compare_band_subspaces_rejects_invalid_group_indices():
    from molecular_lab.calculations.qe_wannier import (
        QEBlochOverlapBlock, QEWannierMeshError, compare_band_subspaces,
    )

    block = QEBlochOverlapBlock(
        0, 1, (0, 0, 0), 0,
        ((1 + 0j, 0j), (0j, 1 + 0j)),
    )
    for source, target in (((), (0,)), ((0, 0), (0,)), ((2,), (0,)), ((0,), (-1,))):
        with pytest.raises(QEWannierMeshError):
            compare_band_subspaces(block, source, target)


def test_analyze_degenerate_band_path_tracks_degeneracy_splitting_without_forced_pairing():
    from molecular_lab.calculations.qe_wannier import (
        QEBlochOverlapBlock, analyze_degenerate_band_path,
    )

    block = QEBlochOverlapBlock(
        5, 8, (0, 0, 0), 0,
        (
            (0.7071067811865476 + 0j, 0.7071067811865476j),
            (0.7071067811865476j, 0.7071067811865476 + 0j),
        ),
    )
    result = analyze_degenerate_band_path(
        (block,),
        ((0.0, 0.0), (-0.1, 0.1)),
        tolerance_ev=0.01,
    )
    assert result.kpoint_indices == (5, 8)
    assert result.energy_groups_by_kpoint == (((0, 1),), ((0,), (1,)))
    assert len(result.edge_subspace_comparisons) == 1
    comparisons = result.edge_subspace_comparisons[0]
    assert tuple(item.target_bands for item in comparisons) == ((0,), (1,))
    assert tuple(item.singular_values for item in comparisons) == ((1.0,), (1.0,))


def test_analyze_degenerate_band_path_tracks_degeneracy_merging():
    from molecular_lab.calculations.qe_wannier import (
        QEBlochOverlapBlock, analyze_degenerate_band_path,
    )

    block = QEBlochOverlapBlock(
        0, 1, (0, 0, 0), 0,
        ((1 + 0j, 0j), (0j, 1 + 0j)),
    )
    result = analyze_degenerate_band_path(
        (block,),
        ((-0.1, 0.1), (0.0, 0.0)),
        tolerance_ev=0.01,
    )
    assert result.energy_groups_by_kpoint == (((0,), (1,)), ((0, 1),))
    assert tuple(item.source_bands for item in result.edge_subspace_comparisons[0]) == (
        (0,), (1,),
    )
    assert tuple(item.singular_values for item in result.edge_subspace_comparisons[0]) == (
        (1.0,), (1.0,),
    )


def test_analyze_degenerate_band_path_rejects_mismatched_energy_rows_and_edges():
    from molecular_lab.calculations.qe_wannier import (
        QEBlochOverlapBlock, QEWannierMeshError, analyze_degenerate_band_path,
    )

    identity = ((1 + 0j, 0j), (0j, 1 + 0j))
    first = QEBlochOverlapBlock(0, 1, (0, 0, 0), 0, identity)
    disconnected = QEBlochOverlapBlock(2, 3, (0, 0, 0), 0, identity)
    with pytest.raises(QEWannierMeshError, match="energy row"):
        analyze_degenerate_band_path((first,), ((0.0,), (0.0,)), tolerance_ev=0.01)
    with pytest.raises(QEWannierMeshError, match="disconnected"):
        analyze_degenerate_band_path(
            (first, disconnected),
            ((0.0, 1.0), (0.0, 1.0), (0.0, 1.0)),
            tolerance_ev=0.01,
        )


def test_validate_mmn_neighbor_graph_matches_source_target_and_reciprocal_shift():
    from molecular_lab.calculations.qe_wannier import (
        QEKPointNeighbor, parse_wannier_mmn, validate_mmn_neighbor_graph,
    )

    data = parse_wannier_mmn(mmn_text())
    expected = (
        QEKPointNeighbor(0, 1, (0, 0, 0), (1, 0, 0)),
        QEKPointNeighbor(1, 0, (0, 0, 0), (-1, 0, 0)),
    )
    validate_mmn_neighbor_graph(data, tuple(reversed(expected)))


def test_validate_mmn_neighbor_graph_rejects_reciprocal_shift_mismatch():
    from molecular_lab.calculations.qe_wannier import (
        QEKPointNeighbor, QEWannierMeshError, parse_wannier_mmn,
        validate_mmn_neighbor_graph,
    )

    data = parse_wannier_mmn(mmn_text())
    expected = (
        QEKPointNeighbor(0, 1, (1, 0, 0), (1, 0, 0)),
        QEKPointNeighbor(1, 0, (-1, 0, 0), (-1, 0, 0)),
    )
    with pytest.raises(QEWannierMeshError, match="does not match expected mesh"):
        validate_mmn_neighbor_graph(data, expected)


def test_validate_mmn_neighbor_graph_rejects_incomplete_duplicate_and_out_of_range_graphs():
    from molecular_lab.calculations.qe_wannier import (
        QEKPointNeighbor, QEWannierMeshError, parse_wannier_mmn,
        validate_mmn_neighbor_graph,
    )

    data = parse_wannier_mmn(mmn_text())
    one_edge = (QEKPointNeighbor(0, 1, (0, 0, 0), (1, 0, 0)),)
    duplicate = (
        QEKPointNeighbor(0, 1, (0, 0, 0), (1, 0, 0)),
        QEKPointNeighbor(0, 1, (0, 0, 0), (-1, 0, 0)),
    )
    out_of_range = (
        QEKPointNeighbor(0, 2, (0, 0, 0), (1, 0, 0)),
        QEKPointNeighbor(1, 0, (0, 0, 0), (-1, 0, 0)),
    )
    with pytest.raises(QEWannierMeshError, match="size"):
        validate_mmn_neighbor_graph(data, one_edge)
    with pytest.raises(QEWannierMeshError, match="duplicate"):
        validate_mmn_neighbor_graph(data, duplicate)
    with pytest.raises(QEWannierMeshError, match="out-of-range"):
        validate_mmn_neighbor_graph(data, out_of_range)


def test_nnkp_mesh_graph_round_trips_against_synthetic_mmn_blocks():
    from molecular_lab.calculations.qe_wannier import (
        build_regular_mesh_neighbor_links, parse_qe_data_file_schema,
        parse_wannier_mmn, render_wannier_nnkp, QEWannierProjection,
        validate_mmn_neighbor_graph,
    )

    saved = parse_qe_data_file_schema(
        qe_schema_xml().replace("0.25 0.5 0.75", "0.5 0.0 0.0")
    )
    links = build_regular_mesh_neighbor_links(saved.crystal_kpoints)
    nnkp = render_wannier_nnkp(
        saved, links, (QEWannierProjection((0.0, 0.0, 0.0), 0, 1, 1),)
    )
    assert "begin nnkpts" in nnkp
    assert f"\n{len(links) // saved.number_of_kpoints}\n" in nnkp

    records = [
        "synthetic QE/Wannier90 graph round-trip",
        f"1 {saved.number_of_kpoints} {len(links) // saved.number_of_kpoints}",
    ]
    for link in links:
        records.append(
            f"{link.source_kpoint_index + 1} {link.neighbor_kpoint_index + 1} "
            f"{link.reciprocal_shift[0]} {link.reciprocal_shift[1]} {link.reciprocal_shift[2]}"
        )
        records.append("1.0 0.0")
    mmn = parse_wannier_mmn("\n".join(records) + "\n")
    validate_mmn_neighbor_graph(mmn, links)


def test_qe_wannier_public_api_exports_projection_and_graph_validator():
    from molecular_lab.calculations import (
        QEWannierProjection, validate_mmn_neighbor_graph,
    )

    assert QEWannierProjection((0.0, 0.0, 0.0), 0, 1, 1).radial_index == 1
    assert callable(validate_mmn_neighbor_graph)


def test_wannier_eig_parser_preserves_band_and_kpoint_indices_in_eV():
    from molecular_lab.calculations.qe_wannier import parse_wannier_eig

    data = parse_wannier_eig("""2 2 1.25D+00
1 1 -6.5
2 1 2.5
1 2 -5.5
""")
    assert data.number_of_bands == 2
    assert data.number_of_kpoints == 2
    assert data.energies_by_kpoint_ev == ((-6.5, 2.5), (-5.5, 1.25))
    assert data.path_energies((1, 0, 1)) == (
        (-5.5, 1.25), (-6.5, 2.5), (-5.5, 1.25),
    )


def test_wannier_eig_parser_rejects_duplicate_missing_and_invalid_records():
    from molecular_lab.calculations.qe_wannier import (
        QEWannierParseError, parse_wannier_eig,
    )

    with pytest.raises(QEWannierParseError, match="duplicates"):
        parse_wannier_eig("""1 1 0.0
1 1 1.0
""")
    with pytest.raises(QEWannierParseError, match="incomplete"):
        parse_wannier_eig("""1 1 0.0
2 2 1.0
""")
    with pytest.raises(QEWannierParseError, match="positive"):
        parse_wannier_eig("0 1 0.0")
    with pytest.raises(QEWannierParseError, match="finite"):
        parse_wannier_eig("1 1 NaN")
    with pytest.raises(QEWannierParseError, match="must contain band index"):
        parse_wannier_eig("1 1 0.0 extra")
    with pytest.raises(QEWannierParseError, match="no eigenvalue"):
        parse_wannier_eig("  ")


def test_wannier_eig_path_selection_rejects_empty_and_out_of_range_indices():
    from molecular_lab.calculations.qe_wannier import (
        QEWannierParseError, parse_wannier_eig,
    )

    data = parse_wannier_eig("1 1 0.0")
    with pytest.raises(QEWannierParseError, match="cannot be empty"):
        data.path_energies(())
    with pytest.raises(QEWannierParseError, match="out-of-range"):
        data.path_energies((1,))


def test_wannier_eig_file_reader_and_degeneracy_path_integration(tmp_path):
    from molecular_lab.calculations.qe_wannier import (
        QEBlochOverlapBlock, analyze_degenerate_band_path, read_wannier_eig,
    )

    eig_path = tmp_path / "seed.eig"
    eig_path.write_text("""1 1 0.0
2 1 0.0001
1 2 -0.2
2 2 0.2
""", encoding="utf-8")
    data = read_wannier_eig(eig_path)
    overlap = QEBlochOverlapBlock(
        0, 1, (0, 0, 0), 0,
        ((1 + 0j, 0j), (0j, 1 + 0j)),
    )
    analysis = analyze_degenerate_band_path(
        (overlap,), data.path_energies((0, 1)), tolerance_ev=0.001,
    )
    assert analysis.energy_groups_by_kpoint == (
        ((0, 1),), ((0,), (1,)),
    )


def test_wannier_eig_parser_and_reader_are_public_calculation_exports(tmp_path):
    from molecular_lab.calculations import (
        QEBandEigenvalueData, parse_wannier_eig, read_wannier_eig,
    )

    source = "1 1 -0.25"
    path = tmp_path / "bands.eig"
    path.write_text(source, encoding="utf-8")
    assert isinstance(parse_wannier_eig(source), QEBandEigenvalueData)
    assert read_wannier_eig(path).energies_by_kpoint_ev == ((-0.25,),)


def test_validate_wannier_dataset_compatibility_accepts_matching_eig_and_mmn():
    from molecular_lab.calculations.qe_wannier import (
        parse_wannier_eig, parse_wannier_mmn,
        validate_wannier_dataset_compatibility,
    )

    eig = parse_wannier_eig("""1 1 -1.0
2 1 1.0
1 2 -0.5
2 2 0.5
""")
    mmn = parse_wannier_mmn(mmn_text())
    validate_wannier_dataset_compatibility(eig, mmn)


def test_validate_wannier_dataset_compatibility_rejects_band_and_kpoint_mismatch():
    from molecular_lab.calculations.qe_wannier import (
        QEWannierParseError, parse_wannier_eig, parse_wannier_mmn,
        validate_wannier_dataset_compatibility,
    )

    mmn = parse_wannier_mmn(mmn_text())
    wrong_bands = parse_wannier_eig("1 1 0.0\n1 2 0.1")
    wrong_kpoints = parse_wannier_eig("1 1 0.0\n2 1 0.1\n")
    with pytest.raises(QEWannierParseError, match="band-count mismatch"):
        validate_wannier_dataset_compatibility(wrong_bands, mmn)
    with pytest.raises(QEWannierParseError, match="k-point-count mismatch"):
        validate_wannier_dataset_compatibility(wrong_kpoints, mmn)


def test_integrated_degenerate_path_analysis_uses_eig_rows_and_exact_mmn_edges():
    from molecular_lab.calculations.qe_wannier import (
        QEKPointNeighbor, analyze_degenerate_band_path_from_data,
        parse_wannier_eig, parse_wannier_mmn,
    )

    eig = parse_wannier_eig("""1 1 0.0
2 1 0.0001
1 2 -0.2
2 2 0.2
""")
    mmn = parse_wannier_mmn(mmn_text())
    path_links = (QEKPointNeighbor(0, 1, (0, 0, 0), (1, 0, 0)),)
    result = analyze_degenerate_band_path_from_data(
        eig, mmn, path_links, tolerance_ev=0.001,
    )
    assert result.kpoint_indices == (0, 1)
    assert result.energy_groups_by_kpoint == (
        ((0, 1),), ((0,), (1,)),
    )
    assert len(result.edge_subspace_comparisons[0]) == 2


def test_integrated_degenerate_path_analysis_rejects_wrong_edge_and_incompatible_data():
    from molecular_lab.calculations.qe_wannier import (
        QEKPointNeighbor, QEWannierParseError, QEWannierMeshError,
        analyze_degenerate_band_path_from_data, parse_wannier_eig,
        parse_wannier_mmn,
    )

    eig = parse_wannier_eig("""1 1 0.0
2 1 0.1
1 2 0.2
2 2 0.3
""")
    mmn = parse_wannier_mmn(mmn_text())
    wrong_g = (QEKPointNeighbor(0, 1, (1, 0, 0), (1, 0, 0)),)
    with pytest.raises(QEWannierMeshError, match="missing path edge"):
        analyze_degenerate_band_path_from_data(
            eig, mmn, wrong_g, tolerance_ev=0.01,
        )

    wrong_bands = parse_wannier_eig("1 1 0.0\n1 2 0.1")
    with pytest.raises(QEWannierParseError, match="band-count mismatch"):
        analyze_degenerate_band_path_from_data(
            wrong_bands, mmn,
            (QEKPointNeighbor(0, 1, (0, 0, 0), (1, 0, 0)),),
            tolerance_ev=0.01,
        )


def test_wannier_amn_parser_preserves_complex_projection_indices():
    from molecular_lab.calculations.qe_wannier import parse_wannier_amn

    data = parse_wannier_amn("""Synthetic AMN fixture
2 2 2
2 2 2 0.25 -0.5
1 1 1 1.0 0.0
2 1 1 0.5 0.25
1 2 1 -0.5 0.0
1 1 2 0.75D+00 1.0D-01
2 1 2 0.0 0.5
1 2 2 -1.0 0.0
2 2 1 0.125 0.0
""")
    assert data.number_of_bands == 2
    assert data.number_of_kpoints == 2
    assert data.number_of_wannier_functions == 2
    assert data.comment == "Synthetic AMN fixture"
    assert data.projections_by_kpoint[0][0] == (1 + 0j, -0.5 + 0j)
    assert data.projections_by_kpoint[1][0] == (0.75 + 0.1j, -1 + 0j)
    assert data.projections_by_kpoint[1][1] == (0.0 + 0.5j, 0.25 - 0.5j)


def test_wannier_amn_parser_rejects_duplicate_missing_and_malformed_records():
    from molecular_lab.calculations.qe_wannier import (
        QEWannierParseError, parse_wannier_amn,
    )

    with pytest.raises(QEWannierParseError, match="duplicates"):
        parse_wannier_amn("""comment
1 1 1
1 1 1 0.0 0.0
1 1 1 1.0 0.0
""")
    with pytest.raises(QEWannierParseError, match="incomplete"):
        parse_wannier_amn("""comment
2 1 1
1 1 1 0.0 0.0
""")
    with pytest.raises(QEWannierParseError, match="out-of-range"):
        parse_wannier_amn("""comment
1 1 1
2 1 1 0.0 0.0
""")
    with pytest.raises(QEWannierParseError, match="finite"):
        parse_wannier_amn("""comment
1 1 1
1 1 1 NaN 0.0
""")
    with pytest.raises(QEWannierParseError, match="three indices"):
        parse_wannier_amn("""comment
1 1 1
1 1 1 0.0
""")
    with pytest.raises(QEWannierParseError, match="three integers"):
        parse_wannier_amn("""comment
1 1
""")


def test_wannier_amn_reader_and_public_exports(tmp_path):
    from molecular_lab.calculations import (
        QEWannierProjectionData, parse_wannier_amn, read_wannier_amn,
    )

    source = """AMN reader fixture
1 1 1
1 1 1 0.5 -0.25
"""
    path = tmp_path / "seed.amn"
    path.write_text(source, encoding="utf-8")
    assert isinstance(parse_wannier_amn(source), QEWannierProjectionData)
    assert read_wannier_amn(path).projections_by_kpoint == (((0.5 - 0.25j,),),)


def test_validate_wannier_dataset_compatibility_accepts_matching_amn_eig_mmn():
    from molecular_lab.calculations.qe_wannier import (
        parse_wannier_amn, parse_wannier_eig, parse_wannier_mmn,
        validate_wannier_dataset_compatibility,
    )

    eig = parse_wannier_eig("""1 1 -1.0
2 1 1.0
1 2 -0.5
2 2 0.5
""")
    mmn = parse_wannier_mmn(mmn_text())
    amn = parse_wannier_amn("""AMN compatibility fixture
2 2 1
1 1 1 1.0 0.0
2 1 1 0.5 0.0
1 1 2 0.8 0.0
2 1 2 0.4 0.0
""")
    validate_wannier_dataset_compatibility(eig, mmn, amn)


def test_validate_wannier_dataset_compatibility_rejects_amn_dimension_and_projection_mismatch():
    from molecular_lab.calculations.qe_wannier import (
        QEWannierParseError, parse_wannier_amn, parse_wannier_eig,
        parse_wannier_mmn, validate_wannier_dataset_compatibility,
    )

    eig = parse_wannier_eig("""1 1 0.0
2 1 0.1
1 2 0.2
2 2 0.3
""")
    mmn = parse_wannier_mmn(mmn_text())
    wrong_bands = parse_wannier_amn("""wrong bands
1 2 1
1 1 1 0.0 0.0
1 1 2 0.0 0.0
""")
    wrong_kpoints = parse_wannier_amn("""wrong kpoints
2 1 1
1 1 1 0.0 0.0
2 1 1 0.0 0.0
""")
    too_many_wann = parse_wannier_amn("""too many projections
2 2 3
1 1 1 0.0 0.0
1 2 1 0.0 0.0
1 3 1 0.0 0.0
2 1 1 0.0 0.0
2 2 1 0.0 0.0
2 3 1 0.0 0.0
1 1 2 0.0 0.0
1 2 2 0.0 0.0
1 3 2 0.0 0.0
2 1 2 0.0 0.0
2 2 2 0.0 0.0
2 3 2 0.0 0.0
""")
    with pytest.raises(QEWannierParseError, match="AMN/EIG band-count mismatch"):
        validate_wannier_dataset_compatibility(eig, mmn, wrong_bands)
    with pytest.raises(QEWannierParseError, match="AMN/EIG k-point-count mismatch"):
        validate_wannier_dataset_compatibility(eig, mmn, wrong_kpoints)
    with pytest.raises(QEWannierParseError, match="cannot exceed"):
        validate_wannier_dataset_compatibility(eig, mmn, too_many_wann)


def test_validate_wannier_projection_definitions_matches_nnkp_and_amn_counts():
    from molecular_lab.calculations.qe_wannier import (
        QEWannierProjection, parse_wannier_amn,
        validate_wannier_projection_definitions,
    )

    amn = parse_wannier_amn("""projection count fixture
2 1 2
1 1 1 0.0 0.0
1 2 1 0.0 0.0
2 1 1 0.0 0.0
2 2 1 0.0 0.0
""")
    projections = (
        QEWannierProjection((0.0, 0.0, 0.0), 0, 1, 1),
        QEWannierProjection((0.5, 0.5, 0.5), 1, 0, 1),
    )
    validate_wannier_projection_definitions(projections, amn)


def test_validate_wannier_projection_definitions_rejects_count_and_type_mismatch():
    from molecular_lab.calculations.qe_wannier import (
        QEWannierParseError, QEWannierProjection, parse_wannier_amn,
        validate_wannier_projection_definitions,
    )

    amn = parse_wannier_amn("""projection count fixture
1 1 2
1 1 1 0.0 0.0
1 2 1 0.0 0.0
""")
    one_projection = (QEWannierProjection((0.0, 0.0, 0.0), 0, 0, 1),)
    two_projections = (
        one_projection[0],
        QEWannierProjection((0.5, 0.0, 0.0), 0, 0, 1),
    )
    with pytest.raises(QEWannierParseError, match="projection-count mismatch"):
        validate_wannier_projection_definitions(one_projection, amn)
    with pytest.raises(QEWannierParseError, match="QEWannierProjection"):
        validate_wannier_projection_definitions((object(), object()), amn)


def test_wannier_kpoint_order_validation_accepts_exact_and_reciprocal_equivalent_order():
    from molecular_lab.calculations.qe_wannier import (
        parse_qe_data_file_schema, validate_wannier_kpoint_order,
    )

    saved = parse_qe_data_file_schema(qe_schema_xml())
    validate_wannier_kpoint_order(saved, saved.crystal_kpoints)
    equivalent = (
        saved.crystal_kpoints[0],
        (saved.crystal_kpoints[1][0], saved.crystal_kpoints[1][1],
         saved.crystal_kpoints[1][2] - 1.0),
    )
    validate_wannier_kpoint_order(saved, equivalent)


def test_wannier_kpoint_order_validation_rejects_reordered_points():
    from molecular_lab.calculations.qe_wannier import (
        QEWannierMeshError, parse_qe_data_file_schema,
        validate_wannier_kpoint_order,
    )

    saved = parse_qe_data_file_schema(qe_schema_xml())
    with pytest.raises(QEWannierMeshError, match="order mismatch at position 1"):
        validate_wannier_kpoint_order(saved, tuple(reversed(saved.crystal_kpoints)))


def test_wannier_kpoint_order_validation_checks_count_and_coordinate_tolerance():
    from molecular_lab.calculations.qe_wannier import (
        QEWannierMeshError, parse_qe_data_file_schema,
        validate_wannier_kpoint_order,
    )

    saved = parse_qe_data_file_schema(qe_schema_xml())
    with pytest.raises(QEWannierMeshError, match="count"):
        validate_wannier_kpoint_order(saved, saved.crystal_kpoints[:1])

    point = list(saved.crystal_kpoints[1])
    point[0] += 5e-7
    adjusted = (saved.crystal_kpoints[0], tuple(point))
    validate_wannier_kpoint_order(saved, adjusted, tolerance=1e-6)
    with pytest.raises(QEWannierMeshError, match="order mismatch"):
        validate_wannier_kpoint_order(saved, adjusted, tolerance=1e-8)


def test_wannier_kpoint_order_validation_rejects_invalid_saved_data():
    from molecular_lab.calculations.qe_wannier import (
        QEWannierMeshError, parse_qe_data_file_schema,
        validate_wannier_kpoint_order,
    )

    with pytest.raises(TypeError, match="QESavedKPointData"):
        validate_wannier_kpoint_order(((0.0, 0.0, 0.0),), ((0.0, 0.0, 0.0),))
    with pytest.raises(QEWannierMeshError, match="tolerance"):
        validate_wannier_kpoint_order(
            parse_qe_data_file_schema(qe_schema_xml()),
            parse_qe_data_file_schema(qe_schema_xml()).crystal_kpoints,
            tolerance=0,
        )


def test_wannier_win_kpoint_parser_reads_ordered_fractional_coordinates():
    from molecular_lab.calculations.qe_wannier import parse_wannier_win_kpoints

    points = parse_wannier_win_kpoints("""num_bands = 4
begin kpoints
  0.5 0.0 0.0
  0.0 0.5 0.0 # comment
  0.0 0.0 0.5
  0.0D+00 0.0 0.0
end kpoints
""")
    assert points == (
        (0.5, 0.0, 0.0), (0.0, 0.5, 0.0),
        (0.0, 0.0, 0.5), (0.0, 0.0, 0.0),
    )


def test_wannier_win_kpoint_parser_rejects_missing_duplicate_and_empty_blocks():
    from molecular_lab.calculations.qe_wannier import (
        QEWannierParseError, parse_wannier_win_kpoints,
    )

    with pytest.raises(QEWannierParseError, match="exactly one"):
        parse_wannier_win_kpoints("num_bands = 2")
    with pytest.raises(QEWannierParseError, match="exactly one"):
        parse_wannier_win_kpoints(
            "begin kpoints\n0 0 0\nend kpoints\nbegin kpoints\n1 0 0\nend kpoints"
        )
    with pytest.raises(QEWannierParseError, match="cannot be empty"):
        parse_wannier_win_kpoints("begin kpoints\n# no points\nend kpoints")


@pytest.mark.parametrize("row, message", [
    ("0.0 0.0", "exactly three"),
    ("0.0 invalid 0.0", "non-numeric"),
    ("0.0 NaN 0.0", "finite"),
])
def test_wannier_win_kpoint_parser_rejects_invalid_coordinate_rows(row, message):
    from molecular_lab.calculations.qe_wannier import (
        QEWannierParseError, parse_wannier_win_kpoints,
    )

    text = f"begin kpoints\n{row}\nend kpoints"
    with pytest.raises(QEWannierParseError, match=message):
        parse_wannier_win_kpoints(text)


def test_wannier_win_kpoint_reader_reads_file(tmp_path):
    from molecular_lab.calculations.qe_wannier import read_wannier_win_kpoints

    path = tmp_path / "sample.win"
    path.write_text("begin kpoints\n0.25 0.5 0.75\nend kpoints\n", encoding="utf-8")
    assert read_wannier_win_kpoints(path) == ((0.25, 0.5, 0.75),)


def test_wannier_win_to_qe_xml_order_validation_integrates_parser_and_validator():
    from molecular_lab.calculations.qe_wannier import (
        parse_qe_data_file_schema, validate_wannier_win_kpoint_order,
    )

    saved = parse_qe_data_file_schema(qe_schema_xml())
    win = "begin kpoints\n" + "\n".join(
        " ".join(str(value) for value in point)
        for point in saved.crystal_kpoints
    ) + "\nend kpoints\n"
    validate_wannier_win_kpoint_order(saved, win)


def test_wannier_win_to_qe_xml_order_validation_rejects_reordered_win_block():
    from molecular_lab.calculations.qe_wannier import (
        QEWannierMeshError, parse_qe_data_file_schema,
        validate_wannier_win_kpoint_order,
    )

    saved = parse_qe_data_file_schema(qe_schema_xml())
    win = "begin kpoints\n" + "\n".join(
        " ".join(str(value) for value in point)
        for point in reversed(saved.crystal_kpoints)
    ) + "\nend kpoints\n"
    with pytest.raises(QEWannierMeshError, match="order mismatch"):
        validate_wannier_win_kpoint_order(saved, win)


def test_render_wannier_win_kpoints_preserves_qe_xml_order_and_round_trips():
    from molecular_lab.calculations.qe_wannier import (
        parse_qe_data_file_schema, parse_wannier_win_kpoints,
        render_wannier_win_kpoints, validate_wannier_kpoint_order,
    )

    saved = parse_qe_data_file_schema(qe_schema_xml())
    block = render_wannier_win_kpoints(saved)
    assert block.startswith("begin kpoints\n")
    assert block.endswith("end kpoints\n")
    parsed = parse_wannier_win_kpoints(block)
    assert parsed == saved.crystal_kpoints
    validate_wannier_kpoint_order(saved, parsed)


def test_render_wannier_win_kpoints_rejects_non_qe_xml_input():
    from molecular_lab.calculations.qe_wannier import render_wannier_win_kpoints

    with pytest.raises(TypeError, match="QESavedKPointData"):
        render_wannier_win_kpoints(((0.0, 0.0, 0.0),))


def qe_two_point_mesh_schema_xml():
    return """<espresso><output>
      <atomic_structure alat="4.0"><cell>
        <a1>4.0 0.0 0.0</a1><a2>0.0 4.0 0.0</a2><a3>0.0 0.0 4.0</a3>
      </cell></atomic_structure>
      <band_structure><nks>2</nks>
        <ks_energies><k_point>0.0 0.0 0.0</k_point></ks_energies>
        <ks_energies><k_point>0.5 0.0 0.0</k_point></ks_energies>
      </band_structure>
    </output></espresso>"""


def test_qe_neighbor_link_validator_accepts_expected_graph_independent_of_order():
    from molecular_lab.calculations.qe_wannier import (
        build_regular_mesh_neighbor_links, parse_qe_data_file_schema,
        validate_qe_neighbor_links,
    )

    saved = parse_qe_data_file_schema(qe_two_point_mesh_schema_xml())
    expected = build_regular_mesh_neighbor_links(saved.crystal_kpoints)
    validate_qe_neighbor_links(saved, expected)
    validate_qe_neighbor_links(saved, tuple(reversed(expected)))


def test_qe_neighbor_link_validator_rejects_missing_or_wrong_shift_links():
    from molecular_lab.calculations.qe_wannier import (
        QEKPointNeighbor, QEWannierMeshError, build_regular_mesh_neighbor_links,
        parse_qe_data_file_schema, validate_qe_neighbor_links,
    )

    saved = parse_qe_data_file_schema(qe_two_point_mesh_schema_xml())
    expected = build_regular_mesh_neighbor_links(saved.crystal_kpoints)
    with pytest.raises(QEWannierMeshError, match="missing and .*unexpected"):
        validate_qe_neighbor_links(saved, expected[:-1])

    wrong = list(expected)
    link = wrong[0]
    wrong[0] = QEKPointNeighbor(
        link.source_kpoint_index, link.neighbor_kpoint_index,
        (link.reciprocal_shift[0] + 1, link.reciprocal_shift[1],
         link.reciprocal_shift[2]), link.direction,
    )
    with pytest.raises(QEWannierMeshError, match="does not match QE XML"):
        validate_qe_neighbor_links(saved, wrong)


def test_qe_neighbor_link_validator_rejects_invalid_saved_data_and_duplicates():
    from molecular_lab.calculations.qe_wannier import (
        QEWannierMeshError, build_regular_mesh_neighbor_links,
        parse_qe_data_file_schema, validate_qe_neighbor_links,
    )

    saved = parse_qe_data_file_schema(qe_two_point_mesh_schema_xml())
    links = build_regular_mesh_neighbor_links(saved.crystal_kpoints)
    with pytest.raises(TypeError, match="QESavedKPointData"):
        validate_qe_neighbor_links(links, links)
    with pytest.raises(QEWannierMeshError, match="duplicate"):
        validate_qe_neighbor_links(saved, links + (links[0],))
