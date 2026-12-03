"""Periodic Fermi-surface extraction from full 3-D band meshes.

The extractor uses a six-tetrahedra-per-cell marching-tetrahedra scheme.
It is a lightweight piecewise-linear visualization surface, not a
plane-wave/Wannier interpolant or a transport calculation.
"""
from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations, permutations
from math import atan2, isfinite, sqrt

from molecular_lab.materials.kpoint_mesh import BandStructureMesh


@dataclass(frozen=True, slots=True)
class FermiSurface:
    """Triangular isosurface in fractional reciprocal coordinates.

    Each triangle stores three unwrapped fractional coordinates. Coordinates
    may reach the upper cell boundary (1, or slightly beyond for shifted
    grids); this preserves short triangles across periodic cell boundaries.
    Consumers rendering one reciprocal cell may apply periodic images/wraps.
    """

    spin_channel: str
    band_index: int
    fermi_level_ev: float
    triangles: tuple[
        tuple[
            tuple[float, float, float],
            tuple[float, float, float],
            tuple[float, float, float],
        ], ...
    ]
    method: str = "periodic marching tetrahedra; piecewise-linear interpolation"
    notes: tuple[str, ...] = (
        "Visualization-level isosurface from sampled eigenvalues.",
        "Not a plane-wave/Wannier interpolation or a converged physical Fermi surface.",
        "Band crossings and degeneracies are not tracked between neighboring k-points.",
    )

    @property
    def triangle_count(self) -> int:
        return len(self.triangles)


_CUBE_TETRAHEDRA = tuple(
    ((0, 0, 0), tuple(1 if axis == p[0] else 0 for axis in range(3)),
     tuple(1 if axis in p[:2] else 0 for axis in range(3)), (1, 1, 1))
    for p in permutations(range(3))
)


def _subtract(a, b):
    return tuple(x - y for x, y in zip(a, b))


def _dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def _cross(a, b):
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def _norm(vector):
    return sqrt(_dot(vector, vector))


def _order_polygon(points):
    """Order 3/4 coplanar points around their centroid."""
    if len(points) <= 3:
        return points
    center = tuple(sum(point[axis] for point in points) / len(points)
                   for axis in range(3))
    normal = _cross(_subtract(points[1], points[0]),
                    _subtract(points[2], points[0]))
    normal_length = _norm(normal)
    if normal_length <= 1e-15:
        return points
    normal = tuple(value / normal_length for value in normal)
    u = _subtract(points[0], center)
    u_length = _norm(u)
    if u_length <= 1e-15:
        return points
    u = tuple(value / u_length for value in u)
    v = _cross(normal, u)
    return sorted(
        points,
        key=lambda point: atan2(_dot(_subtract(point, center), v),
                                _dot(_subtract(point, center), u)),
    )


def _triangle_area_twice(a, b, c):
    return _norm(_cross(_subtract(b, a), _subtract(c, a)))


def extract_fermi_surface(
    mesh: BandStructureMesh,
    *,
    spin_channel: str,
    band_index: int,
    fermi_level_ev: float,
    energy_tolerance_ev: float = 1e-10,
) -> FermiSurface:
    """Extract one band's E(k)=Fermi-level surface from a full periodic mesh.

    Each periodic mesh cell is split consistently into six tetrahedra. The
    eigenvalue is linearly interpolated along tetrahedron edges. The result
    contains independent triangles (vertices are intentionally not welded),
    avoiding ambiguous vertex identity at periodic seams.
    """
    if not isinstance(mesh, BandStructureMesh):
        raise TypeError("mesh must be BandStructureMesh")
    if (isinstance(fermi_level_ev, bool)
            or not isinstance(fermi_level_ev, (int, float))
            or not isfinite(fermi_level_ev)):
        raise ValueError("fermi_level_ev must be finite")
    if (isinstance(energy_tolerance_ev, bool)
            or not isinstance(energy_tolerance_ev, (int, float))
            or not isfinite(energy_tolerance_ev)
            or energy_tolerance_ev < 0):
        raise ValueError("energy_tolerance_ev must be finite and non-negative")
    if any(size < 2 for size in mesh.grid_shape):
        raise ValueError("Fermi-surface extraction requires at least two samples per mesh axis")
    channel = next((item for item in mesh.channels
                    if item.spin_channel == spin_channel), None)
    if channel is None:
        raise ValueError(f"spin channel {spin_channel!r} is not present")
    if (isinstance(band_index, bool) or not isinstance(band_index, int)
            or not 1 <= band_index <= channel.band_count):
        raise ValueError("band_index must identify an existing one-based band")

    energies = channel.energies_ev[band_index - 1]
    level = float(fermi_level_ev)
    tolerance = float(energy_tolerance_ev)
    n1, n2, n3 = mesh.grid_shape
    sizes = mesh.grid_shape
    shifts = mesh.shift
    triangles = []

    for i in range(n1):
        for j in range(n2):
            for k in range(n3):
                origin = (i, j, k)
                cube = {}
                for corner in ((0, 0, 0), (1, 0, 0), (0, 1, 0),
                               (1, 1, 0), (0, 0, 1), (1, 0, 1),
                               (0, 1, 1), (1, 1, 1)):
                    grid = tuple(origin[a] + corner[a] for a in range(3))
                    wrapped = tuple(grid[a] % sizes[a] for a in range(3))
                    flat = mesh.flat_index(*wrapped)
                    fractional = tuple((grid[a] + shifts[a]) / sizes[a]
                                       for a in range(3))
                    cube[corner] = (flat, fractional, energies[flat])

                for tetra in _CUBE_TETRAHEDRA:
                    vertices = [cube[corner] for corner in tetra]
                    intersections = {}
                    for left, right in combinations(range(4), 2):
                        flat_a, point_a, energy_a = vertices[left]
                        flat_b, point_b, energy_b = vertices[right]
                        on_a = abs(energy_a - level) <= tolerance
                        on_b = abs(energy_b - level) <= tolerance
                        if on_a and on_b:
                            continue
                        if on_a:
                            key, point = ("v", flat_a), point_a
                        elif on_b:
                            key, point = ("v", flat_b), point_b
                        elif (energy_a < level) != (energy_b < level):
                            fraction = (level - energy_a) / (energy_b - energy_a)
                            point = tuple(point_a[a] + fraction *
                                          (point_b[a] - point_a[a])
                                          for a in range(3))
                            key = ("e", min(flat_a, flat_b), max(flat_a, flat_b))
                        else:
                            continue
                        intersections[key] = point

                    polygon = _order_polygon(list(intersections.values()))
                    if len(polygon) < 3:
                        continue
                    for index in range(1, len(polygon) - 1):
                        a, b, c = polygon[0], polygon[index], polygon[index + 1]
                        if _triangle_area_twice(a, b, c) <= 1e-14:
                            continue
                        triangles.append((a, b, c))

    return FermiSurface(
        spin_channel=spin_channel,
        band_index=band_index,
        fermi_level_ev=level,
        triangles=tuple(triangles),
    )
