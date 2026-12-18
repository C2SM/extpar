import os
import sys
import itertools

import numpy as np
import pytest
from numba import njit

try:
    from extpar.lib import radtopo
except ImportError:
    sys.path.append(
        os.path.join(os.path.dirname(__file__), '..', '..', 'python', 'lib'))
    import radtopo

RADIUS_EARTH = radtopo.RADIUS_EARTH

# -----------------------------------------------------------------------------
# Helpers
# -----------------------------------------------------------------------------


def lonlat2cart(lon, lat):
    """Longitude/latitude [rad] to cartesian coordinates on the unit sphere."""
    return np.column_stack(
        (np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)))


def cart2lonlat(pts):
    """Cartesian coordinates to longitude/latitude [rad]."""
    pts = pts / np.linalg.norm(pts, axis=1, keepdims=True)
    return np.arctan2(pts[:, 1], pts[:, 0]), np.arcsin(pts[:, 2])


def is_ccw(pts, faces):
    """Check if triangles are counter-clockwise when viewed from outside."""
    p0, p1, p2 = pts[faces[:, 0]], pts[faces[:, 1]], pts[faces[:, 2]]
    return np.einsum("ij,ij->i", np.cross(p1 - p0, p2 - p0), p0) > 0.0


def is_closed_manifold(faces):
    """
    Check if every directed edge occurs exactly once, together with its
    reverse (-> closed, consistently oriented surface).
    """
    edges = {}
    for face in faces:
        for a, b in ((face[0], face[1]), (face[1], face[2]), (face[2],
                                                              face[0])):
            edges[(int(a), int(b))] = edges.get((int(a), int(b)), 0) + 1
    return all(count == 1 and edges.get((b, a)) == 1
               for (a, b), count in edges.items())


@pytest.fixture
def icosahedron():
    """
    Create ICON-like icosahedron (closed triangle mesh). Cells are ordered
    counter-clockwise and the missing cell for the 12 pentagon point vertices
    is padded with -1. The direction of the edges in 'edge_vertices' is
    randomised.
    """

    # Vertices
    phi = (1.0 + np.sqrt(5.0)) / 2.0
    vertices = []
    for s1, s2 in itertools.product((-1.0, 1.0), repeat=2):
        vertices += [(0.0, s1, s2 * phi), (s1, s2 * phi, 0.0),
                     (s2 * phi, 0.0, s1)]
    vertices = np.array(vertices)
    vertices /= np.linalg.norm(vertices, axis=1, keepdims=True)

    # Faces (triples of mutually adjacent vertices; shortest distance)
    dist = np.linalg.norm(vertices[:, None, :] - vertices[None, :, :], axis=2)
    dist_edge = dist[dist > 0.0].min()
    adjacent = np.isclose(dist, dist_edge)
    faces = []
    for i, j, k in itertools.combinations(range(12), 3):
        if adjacent[i, j] and adjacent[j, k] and adjacent[i, k]:
            face = [i, j, k]
            if not is_ccw(vertices, np.array([face]))[0]:
                face = [i, k, j]
            faces.append(face)
    vertex_of_cell = np.array(faces, dtype=np.int32).T  # (3, 20)

    # Edges
    rng = np.random.default_rng(42)
    edge_index = {}
    edge_vertices = []
    edge_of_cell = np.empty_like(vertex_of_cell)
    for idx_cell in range(vertex_of_cell.shape[1]):
        for k in range(3):
            a = vertex_of_cell[k, idx_cell]
            b = vertex_of_cell[(k + 1) % 3, idx_cell]
            key = (min(a, b), max(a, b))
            if key not in edge_index:
                edge_index[key] = len(edge_vertices)
                edge_vertices.append(key if rng.random() < 0.5 else key[::-1])
            edge_of_cell[k, idx_cell] = edge_index[key]
    edge_vertices = np.array(edge_vertices, dtype=np.int32).T  # (2, 30)

    # Adjacency (padded with -1, like the ICON indices after normalisation in
    # 'extpar_radtopo_to_buffer.py')
    num_vert, num_cell = vertices.shape[0], vertex_of_cell.shape[1]
    cells_of_vertex = np.full((6, num_vert), -1, dtype=np.int32)
    for idx_vert in range(num_vert):
        cells = np.where((vertex_of_cell == idx_vert).any(axis=0))[0]
        slots = rng.permutation(6)[:cells.size]  # padding at random slot
        cells_of_vertex[slots, idx_vert] = cells
    neighbor_cell_index = np.full((3, num_cell), -1, dtype=np.int32)
    for idx_cell in range(num_cell):
        for k in range(3):
            cells = np.where(
                (edge_of_cell == edge_of_cell[k, idx_cell]).any(axis=0))[0]
            neighbor_cell_index[k, idx_cell] = cells[cells != idx_cell][0]

    return {
        "vertices": vertices,
        "vertex_of_cell": vertex_of_cell,
        "edge_of_cell": edge_of_cell,
        "edge_vertices": edge_vertices,
        "cells_of_vertex": cells_of_vertex,
        "neighbor_cell_index": neighbor_cell_index,
    }


# -----------------------------------------------------------------------------
# lonlat2ecef
# -----------------------------------------------------------------------------


def test_lonlat2ecef_known_points():
    coord = np.array([
        [0.0, 0.0, 0.0],
        [np.pi / 2.0, 0.0, 0.0],
        [np.pi, 0.0, 100.0],
        [0.3, np.pi / 2.0, 0.0],
        [-1.2, -np.pi / 2.0, -50.0],
    ])
    radtopo.lonlat2ecef(coord)
    expected = np.array([
        [RADIUS_EARTH, 0.0, 0.0],
        [0.0, RADIUS_EARTH, 0.0],
        [-(RADIUS_EARTH + 100.0), 0.0, 0.0],
        [0.0, 0.0, RADIUS_EARTH],
        [0.0, 0.0, -(RADIUS_EARTH - 50.0)],
    ])
    np.testing.assert_allclose(coord, expected, rtol=0.0, atol=1e-6)


def test_lonlat2ecef_random_points():
    rng = np.random.default_rng(0)
    num = 1000
    lon = rng.uniform(-np.pi, np.pi, num)
    lat = rng.uniform(-np.pi / 2.0, np.pi / 2.0, num)
    elevation = rng.uniform(-400.0, 8_800.0, num)
    coord = np.column_stack((lon, lat, elevation))
    radtopo.lonlat2ecef(coord)
    # Radius
    np.testing.assert_allclose(np.linalg.norm(coord, axis=1),
                               RADIUS_EARTH + elevation,
                               rtol=1e-12)
    # Direction
    lon_back, lat_back = cart2lonlat(coord)
    np.testing.assert_allclose(lon_back, lon, atol=1e-10)
    np.testing.assert_allclose(lat_back, lat, atol=1e-10)


# -----------------------------------------------------------------------------
# ecef2enu
# -----------------------------------------------------------------------------


@pytest.mark.parametrize("lon_origin, lat_origin", [(0.0, 0.0), (0.15, 0.81),
                                                    (-2.5, -0.6),
                                                    (np.pi, 1.2)])
def test_ecef2enu_local_directions(lon_origin, lat_origin):
    d = 1e-5  # [rad] (ca. 64 m)
    h = 250.0  # [m]
    coord = np.array([
        [lon_origin, lat_origin, 0.0],  # origin
        [lon_origin, lat_origin, h],  # above origin
        [lon_origin + d, lat_origin, 0.0],  # east of origin
        [lon_origin, lat_origin + d, 0.0],  # north of origin
    ])
    radtopo.lonlat2ecef(coord)
    radtopo.ecef2enu(coord, lon_origin, lat_origin)

    np.testing.assert_allclose(coord[0], [0.0, 0.0, 0.0], atol=1e-6)
    np.testing.assert_allclose(coord[1], [0.0, 0.0, h], atol=1e-6)
    dist_east = RADIUS_EARTH * np.cos(lat_origin) * d
    dist_north = RADIUS_EARTH * d
    np.testing.assert_allclose(coord[2, :2], [dist_east, 0.0], atol=1e-3)
    np.testing.assert_allclose(coord[3, :2], [0.0, dist_north], atol=1e-3)
    # curvature of the earth -> points below tangent plane
    assert coord[2, 2] <= 0.0
    assert coord[3, 2] < 0.0


def test_ecef2enu_preserves_distances():
    rng = np.random.default_rng(1)
    num = 500
    coord = np.column_stack(
        (rng.uniform(-np.pi, np.pi,
                     num), rng.uniform(-np.pi / 2.0, np.pi / 2.0,
                                       num), rng.uniform(0.0, 5_000.0, num)))
    radtopo.lonlat2ecef(coord)
    coord_ecef = coord.copy()
    radtopo.ecef2enu(coord, 0.7, -0.4)
    # Rotation + translation -> pairwise distances are preserved
    idx = rng.integers(0, num, size=(200, 2))
    dist_ecef = np.linalg.norm(coord_ecef[idx[:, 0]] - coord_ecef[idx[:, 1]],
                               axis=1)
    dist_enu = np.linalg.norm(coord[idx[:, 0]] - coord[idx[:, 1]], axis=1)
    np.testing.assert_allclose(dist_enu, dist_ecef, rtol=1e-9, atol=1e-6)


def test_ecef2enu_earth_centre():
    lon_origin, lat_origin = -0.9, 0.5
    coord = np.zeros((1, 3))  # earth centre
    radtopo.ecef2enu(coord, lon_origin, lat_origin)
    np.testing.assert_allclose(coord[0], [0.0, 0.0, -RADIUS_EARTH], atol=1e-6)


# -----------------------------------------------------------------------------
# geometric_svf
# -----------------------------------------------------------------------------


@pytest.mark.parametrize("scaling", [0, 1, 2])
def test_geometric_svf_flat_and_closed(scaling):
    num_azim = 24
    horizon = np.zeros((2, num_azim), dtype=np.float32)
    horizon[1, :] = 90.0
    svf = radtopo.geometric_svf(horizon, scaling)
    assert svf.dtype == np.float32
    np.testing.assert_allclose(svf, [1.0, 0.0], atol=1e-6)


@pytest.mark.parametrize("scaling", [0, 1, 2])
def test_geometric_svf_random_horizon(scaling):
    rng = np.random.default_rng(2)
    horizon = rng.uniform(0.0, 60.0, (50, 36)).astype(np.float32)
    svf = radtopo.geometric_svf(horizon, scaling)
    expected = np.mean(
        1.0 - np.sin(np.deg2rad(horizon.astype(np.float64)))**(scaling + 1),
        axis=1)
    np.testing.assert_allclose(svf, expected, rtol=1e-5)
    assert np.all((svf >= 0.0) & (svf <= 1.0))


@pytest.mark.parametrize("scaling", [-1, 3])
def test_geometric_svf_invalid_scaling(scaling):
    horizon = np.zeros((2, 4), dtype=np.float32)
    with pytest.raises(ValueError):
        radtopo.geometric_svf(horizon, scaling)


# -----------------------------------------------------------------------------
# build_tri_mesh_circ_vert
# -----------------------------------------------------------------------------


def test_build_tri_mesh_circ_vert(icosahedron):
    ico = icosahedron
    vertices = ico["vertices"]
    vertex_of_cell = ico["vertex_of_cell"]
    num_cell = vertex_of_cell.shape[1]
    num_vert = vertices.shape[0]

    # Icosahedron triangles are equilateral -> circumcenters equal centroids
    circ = vertices[vertex_of_cell].mean(axis=0)
    lon_circ, lat_circ = cart2lonlat(circ)
    lon_vert, lat_vert = cart2lonlat(vertices)
    rng = np.random.default_rng(3)
    elevation_circ = rng.uniform(0.0, 3_000.0, num_cell)

    tri_vert, tri_face = radtopo.build_tri_mesh_circ_vert(
        lon_circ, lat_circ, elevation_circ, lon_vert, lat_vert,
        ico["cells_of_vertex"], ico["neighbor_cell_index"])

    # Vertices: circumcenters followed by ICON vertices
    assert tri_vert.shape == (num_cell + num_vert, 3)
    np.testing.assert_array_equal(tri_vert[:num_cell, 0], lon_circ)
    np.testing.assert_array_equal(tri_vert[:num_cell, 1], lat_circ)
    np.testing.assert_array_equal(tri_vert[:num_cell, 2], elevation_circ)
    np.testing.assert_array_equal(tri_vert[num_cell:, 0], lon_vert)
    np.testing.assert_array_equal(tri_vert[num_cell:, 1], lat_vert)
    for idx_vert in range(num_vert):
        cells = ico["cells_of_vertex"][:, idx_vert]
        cells = cells[cells != -1]
        np.testing.assert_allclose(tri_vert[num_cell + idx_vert, 2],
                                   elevation_circ[cells].mean())

    # Faces: one triangle per pair of neighbouring cells around each vertex
    assert tri_face.dtype == np.uint32
    assert tri_face.shape == (3 * num_cell, 3)
    for idx_vert in range(num_vert):
        faces_vert = tri_face[tri_face[:, 0] == num_cell + idx_vert]
        assert faces_vert.shape[0] == 5
        cells = set(ico["cells_of_vertex"][:, idx_vert]) - {-1}
        assert set(faces_vert[:, 1:].ravel()) == cells
    assert np.all(tri_face[:, 1:] < num_cell)

    # Orientation and closedness
    pts = lonlat2cart(tri_vert[:, 0], tri_vert[:, 1])
    assert np.all(is_ccw(pts, tri_face))
    assert is_closed_manifold(tri_face)


@pytest.mark.parametrize("case", [
    "padding_cells_of_vertex", "padding_neighbor_cell_index",
    "index_cells_of_vertex", "index_neighbor_cell_index",
    "shape_cells_of_vertex", "shape_neighbor_cell_index", "isolated_vertex"
])
def test_build_tri_mesh_circ_vert_invalid(icosahedron, case):
    ico = icosahedron
    vertices, vertex_of_cell = ico["vertices"], ico["vertex_of_cell"]
    num_cell = vertex_of_cell.shape[1]
    lon_circ, lat_circ = cart2lonlat(vertices[vertex_of_cell].mean(axis=0))
    lon_vert, lat_vert = cart2lonlat(vertices)
    elevation_circ = np.zeros(num_cell)
    cells_of_vertex = ico["cells_of_vertex"].copy()
    neighbor_cell_index = ico["neighbor_cell_index"].copy()
    if case == "padding_cells_of_vertex":  # padding other than -1
        cells_of_vertex[cells_of_vertex == -1] = -2
    elif case == "padding_neighbor_cell_index":
        neighbor_cell_index[0, 0] = -3
    elif case == "index_cells_of_vertex":  # cell index out of range
        cells_of_vertex[cells_of_vertex[:, 0].argmax(), 0] = num_cell
    elif case == "index_neighbor_cell_index":
        neighbor_cell_index[0, 0] = num_cell
    elif case == "shape_cells_of_vertex":
        cells_of_vertex = np.ascontiguousarray(cells_of_vertex[:5, :])
    elif case == "shape_neighbor_cell_index":
        neighbor_cell_index = np.ascontiguousarray(neighbor_cell_index[:, :-1])
    elif case == "isolated_vertex":  # grid vertex without adjacent cells
        cells_of_vertex[:, 0] = -1
    with pytest.raises(ValueError):
        radtopo.build_tri_mesh_circ_vert(lon_circ, lat_circ, elevation_circ,
                                         lon_vert, lat_vert, cells_of_vertex,
                                         neighbor_cell_index)


def _build_circumcenter_fan(longitudes, closed=False):
    """Fan of cells around a single ICON vertex at the North Pole. Cell i is
    neighbour of cell i + 1 (and the last of the first cell if closed)."""
    num_cell = len(longitudes)
    cells_of_vertex = np.full((6, 1), -1, dtype=np.int32)
    cells_of_vertex[:num_cell, 0] = np.arange(num_cell)
    neighbor_cell_index = np.full((3, num_cell), -1, dtype=np.int32)
    for i in range(num_cell - 1):
        neighbor_cell_index[0, i] = i + 1
        neighbor_cell_index[1, i + 1] = i
    if closed:
        neighbor_cell_index[1, 0] = num_cell - 1
        neighbor_cell_index[0, -1] = 0
    # Place circumcenters on a latitude circle around the North Pole
    return radtopo.build_tri_mesh_circ_vert(
        np.deg2rad(np.asarray(longitudes, dtype=np.float64)),
        np.full(num_cell, np.deg2rad(80.0)),
        np.arange(num_cell, dtype=np.float64),
        np.array([0.0]),
        np.array([np.pi / 2.0]),
        cells_of_vertex,
        neighbor_cell_index,
    )


@pytest.mark.parametrize(
    "num_cell, closed",
    [(n, False) for n in range(2, 6)] + [(6, True)],
)
def test_build_tri_mesh_circ_vert_fans(num_cell, closed):
    vertices, faces = _build_circumcenter_fan(60.0 * np.arange(num_cell),
                                              closed)
    expected = {(i, i + 1) for i in range(num_cell - 1)}
    if closed:
        expected.add((0, num_cell - 1))
    assert faces.shape == (len(expected), 3)
    assert {tuple(sorted(face[1:])) for face in faces} == expected
    assert np.all(faces[:, 0] == num_cell)
    assert np.all(is_ccw(lonlat2cart(vertices[:, 0], vertices[:, 1]), faces))


def test_build_tri_mesh_circ_vert_distinct_cell_pairs():
    # In a folded fan, both cell pairs have the same first cell after the
    # winding correction -> one triangle is dropped, which is detected.
    with pytest.raises(ValueError, match="not part of the output triangle"):
        _build_circumcenter_fan([30.0, 0.0, 60.0])


def test_build_tri_mesh_circ_vert_coincident_circumcenters():
    message = "ICON vertex 0 and circumcenters of cells 0 and 1"
    with pytest.raises(ValueError, match=message):
        _build_circumcenter_fan([0.0, 0.0])


# -----------------------------------------------------------------------------
# rotation_enu_max
# -----------------------------------------------------------------------------


def _enu_basis(lon, lat):
    """Rows: east, north and up unit vectors (ECEF) of the local ENU system."""
    return np.array([
        [-np.sin(lon), np.cos(lon), 0.0],
        [-np.sin(lat) * np.cos(lon), -np.sin(lat) * np.sin(lon),
         np.cos(lat)],
        [np.cos(lat) * np.cos(lon),
         np.cos(lat) * np.sin(lon),
         np.sin(lat)],
    ])


def _rotation_enu_max_reference(lon_circ, lat_circ, lon_vert, lat_vert,
                                vertex_of_cell):
    """Reference: rotation angle from the explicit relative rotation matrix."""
    rot_max = np.zeros(lon_circ.size)
    for i in range(lon_circ.size):
        basis_circ = _enu_basis(lon_circ[i], lat_circ[i])
        for j in vertex_of_cell[:, i]:
            rot = _enu_basis(lon_vert[j], lat_vert[j]) @ basis_circ.T
            cos_rot = np.clip((np.trace(rot) - 1.0) / 2.0, -1.0, 1.0)
            rot_max[i] = max(rot_max[i], np.arccos(cos_rot))
    return rot_max


def _single_triangle(lon_circ, lat_circ, lon_vert, lat_vert):
    """Arrays [rad] for one triangle (vertex indices 0, 1, 2)."""
    return (np.deg2rad(np.atleast_1d(lon_circ)),
            np.deg2rad(np.atleast_1d(lat_circ)), np.deg2rad(lon_vert),
            np.deg2rad(lat_vert), np.array([[0], [1], [2]], dtype=np.int32))


def test_rotation_enu_max_random_triangles():
    rng = np.random.default_rng(3)
    num_cell = 500
    lon_circ = rng.uniform(-np.pi, np.pi, num_cell)
    lat_circ = rng.uniform(-1.5, 1.5, num_cell)
    # vertices in the vicinity of the circumcenters (ca. 5 - 50 km)
    offset = rng.uniform(-0.008, 0.008, (2, 3, num_cell))
    lon_vert = (lon_circ + offset[0]).ravel(order="F")
    lat_vert = (lat_circ + offset[1]).ravel(order="F")
    lon_vert = (lon_vert + np.pi) % (2.0 * np.pi) - np.pi
    vertex_of_cell = np.arange(3 * num_cell, dtype=np.int32).reshape(
        (num_cell, 3)).T
    args = (lon_circ, lat_circ, lon_vert, lat_vert, vertex_of_cell)

    rot_max = radtopo.rotation_enu_max(*args)

    assert rot_max.shape == (num_cell, )
    assert np.all((rot_max >= 0.0) & (rot_max <= np.pi))
    np.testing.assert_allclose(rot_max,
                               _rotation_enu_max_reference(*args),
                               rtol=0.0,
                               atol=1e-7)


def test_rotation_enu_max_shared_vertices(icosahedron):
    # ICON-like connectivity: vertices are shared by several cells
    vertices = icosahedron["vertices"]
    vertex_of_cell = icosahedron["vertex_of_cell"]
    lon_vert, lat_vert = cart2lonlat(vertices)
    circ = vertices[vertex_of_cell].sum(axis=0)  # (num_cell, 3)
    lon_circ, lat_circ = cart2lonlat(circ)
    args = (lon_circ, lat_circ, lon_vert, lat_vert, vertex_of_cell)
    np.testing.assert_allclose(radtopo.rotation_enu_max(*args),
                               _rotation_enu_max_reference(*args),
                               rtol=0.0,
                               atol=1e-7)


@pytest.mark.parametrize("lon, lat", [(0.0, 0.0), (47.3, 46.8),
                                      (-120.0, -33.0), (180.0, 75.0)])
def test_rotation_enu_max_coincident_points(lon, lat):
    args = _single_triangle(lon, lat, np.full(3, lon), np.full(3, lat))
    np.testing.assert_allclose(radtopo.rotation_enu_max(*args), 0.0, atol=1e-7)


def test_rotation_enu_max_known_angles():
    # Equator: shift in longitude -> rotation about polar axis by d_lon
    args = _single_triangle(0.0, 0.0, [1.0, -2.0, 0.0], [0.0, 0.0, 0.0])
    np.testing.assert_allclose(radtopo.rotation_enu_max(*args),
                               np.deg2rad(2.0))
    # Meridian: shift in latitude -> rotation about east axis by d_lat
    args = _single_triangle(10.0, 46.0, [10.0, 10.0, 10.0], [45.0, 49.0, 46.0])
    np.testing.assert_allclose(radtopo.rotation_enu_max(*args),
                               np.deg2rad(3.0))


@pytest.mark.parametrize("lat_circ", [0.0, 46.0, -70.0])
def test_rotation_enu_max_dateline(lat_circ):
    # Triangle across the dateline (vertex longitudes in [-180, 180) and in
    # [0, 360)) must give the same result as the identical triangle shifted
    # away from the dateline
    lon_vert = np.array([179.6, -179.7, 179.9])
    lat_vert = lat_circ + np.array([-0.3, 0.1, 0.35])
    args_ref = _single_triangle(10.0, lat_circ, lon_vert - 170.0 + [0, 360, 0],
                                lat_vert)
    rot_max_ref = radtopo.rotation_enu_max(*args_ref)
    assert rot_max_ref[0] > np.deg2rad(0.1)
    for lon_circ, lon_vert_sel in ((180.0, lon_vert), (-180.0, lon_vert),
                                   (180.0, lon_vert % 360.0)):
        args = _single_triangle(lon_circ, lat_circ, lon_vert_sel, lat_vert)
        np.testing.assert_allclose(radtopo.rotation_enu_max(*args),
                                   rot_max_ref,
                                   rtol=0.0,
                                   atol=1e-10)
        np.testing.assert_allclose(radtopo.rotation_enu_max(*args),
                                   _rotation_enu_max_reference(*args),
                                   rtol=0.0,
                                   atol=1e-7)


@pytest.mark.parametrize("lat_pole", [90.0, -90.0])
def test_rotation_enu_max_pole_vertex(lat_pole):
    # At the pole, the ENU system is defined by the stored longitude of the
    # pole vertex. The result equals the limit when approaching the pole along
    # this meridian and the reference computed with the explicit ENU systems.
    sign = np.sign(lat_pole)
    lat_vert = np.array([lat_pole, sign * 89.7, sign * 89.7])
    lon_vert = np.array([0.0, 50.0, 70.0])  # pole stored with lon = 0.0
    args = _single_triangle(60.0, sign * 89.8, lon_vert, lat_vert)
    rot_max = radtopo.rotation_enu_max(*args)
    np.testing.assert_allclose(rot_max,
                               _rotation_enu_max_reference(*args),
                               rtol=0.0,
                               atol=1e-7)
    args_limit = _single_triangle(60.0, sign * 89.8, lon_vert,
                                  lat_vert - sign * np.array([1e-7, 0.0, 0.0]))
    np.testing.assert_allclose(rot_max,
                               radtopo.rotation_enu_max(*args_limit),
                               rtol=0.0,
                               atol=1e-6)
    # Rotation angle ~ longitude difference between pole vertex and
    # circumcenter (60 deg); other vertices only differ by +/-10 deg
    np.testing.assert_allclose(rot_max, np.deg2rad(60.0), atol=np.deg2rad(0.5))

    # Result depends on the (arbitrary) longitude stored for the pole: with
    # lon = 60 deg, the pole vertex is on the meridian of the circumcenter
    lon_vert_alt = np.array([60.0, 50.0, 70.0])
    args_alt = _single_triangle(60.0, sign * 89.8, lon_vert_alt, lat_vert)
    rot_max_alt = radtopo.rotation_enu_max(*args_alt)
    np.testing.assert_allclose(rot_max_alt,
                               np.deg2rad(10.0),
                               atol=np.deg2rad(0.5))
    np.testing.assert_allclose(rot_max_alt,
                               _rotation_enu_max_reference(*args_alt),
                               rtol=0.0,
                               atol=1e-7)


@pytest.mark.parametrize("lat_pole", [90.0, -90.0])
@pytest.mark.parametrize("lon_pole", [0.0, 45.0, -135.0])
def test_rotation_enu_max_pole_circumcenter(lat_pole, lon_pole):
    # Equilateral triangle centred on the pole (vertices 120 deg apart in
    # longitude). The ENU system at the circumcenter is defined by its stored
    # longitude -> one vertex is rotated by ca. 0 deg (same meridian), the
    # other two by ca. 120 deg.
    sign = np.sign(lat_pole)
    lon_vert = lon_pole + np.array([0.0, 120.0, -120.0])
    lat_vert = np.full(3, sign * 89.5)
    args = _single_triangle(lon_pole, lat_pole, lon_vert, lat_vert)
    rot_max = radtopo.rotation_enu_max(*args)
    np.testing.assert_allclose(rot_max,
                               _rotation_enu_max_reference(*args),
                               rtol=0.0,
                               atol=1e-7)
    np.testing.assert_allclose(rot_max,
                               np.deg2rad(120.0),
                               atol=np.deg2rad(0.5))
    args_limit = _single_triangle(lon_pole, lat_pole - sign * 1e-7, lon_vert,
                                  lat_vert)
    np.testing.assert_allclose(rot_max,
                               radtopo.rotation_enu_max(*args_limit),
                               rtol=0.0,
                               atol=1e-6)


@pytest.mark.parametrize("case, message", [
    ("circ_size", "Inconsistent sizes of circumcenter arrays"),
    ("vert_size", "Inconsistent sizes of vertex arrays"),
    ("shape", r"must have shape \(3, num_cell\)"),
    ("transposed", r"must have shape \(3, num_cell\)"),
    ("negative", "contains invalid indices"),
    ("one_based", "contains invalid indices"),
])
def test_rotation_enu_max_invalid(case, message):
    lon_circ = np.zeros(2)
    lat_circ = np.zeros(2)
    lon_vert = np.deg2rad([0.0, 1.0, 0.0, -1.0])
    lat_vert = np.deg2rad([0.0, 0.0, 1.0, 0.0])
    vertex_of_cell = np.array([[0, 0], [1, 2], [2, 3]], dtype=np.int32)
    if case == "circ_size":
        lat_circ = np.zeros(3)
    elif case == "vert_size":
        lat_vert = lat_vert[:3]
    elif case == "shape":
        vertex_of_cell = vertex_of_cell[:2, :]
    elif case == "transposed":
        vertex_of_cell = np.array([[0, 1, 2], [0, 2, 3]], dtype=np.int32)
    elif case == "negative":
        vertex_of_cell[0, 1] = -1
    elif case == "one_based":
        vertex_of_cell = vertex_of_cell + 1
    with pytest.raises(ValueError, match=message):
        radtopo.rotation_enu_max(lon_circ, lat_circ, lon_vert, lat_vert,
                                 vertex_of_cell)


# -----------------------------------------------------------------------------
# refine_tri_mesh
# -----------------------------------------------------------------------------


@pytest.fixture
def spherical_triangle():
    """Return one octant triangle with zero-based int32 connectivity."""
    vertices = np.eye(3, dtype=np.float64)
    vertex_of_cell = np.array([[0], [1], [2]], dtype=np.int32)
    edge_of_cell = np.array([[0], [1], [2]], dtype=np.int32)
    edge_vertices = np.array([[0, 1, 2], [1, 2, 0]], dtype=np.int32)
    return vertices, vertex_of_cell, edge_of_cell, edge_vertices


@pytest.mark.parametrize("n", [1, 2, 3, 6])
def test_refine_tri_mesh(icosahedron, n):
    ico = icosahedron
    vertices = ico["vertices"]
    vertex_of_cell = ico["vertex_of_cell"]
    num_vert, num_cell = vertices.shape[0], vertex_of_cell.shape[1]
    num_edge = ico["edge_vertices"].shape[1]

    vertices_child, faces_child = radtopo.refine_tri_mesh(
        vertices, vertex_of_cell, ico["edge_of_cell"], ico["edge_vertices"], n)

    # Sizes
    num_vert_expected = (num_vert + num_edge * (n - 1) + num_cell * (n - 1) *
                         (n - 2) // 2)
    assert vertices_child.shape == (num_vert_expected, 3)
    assert faces_child.shape == (num_cell * n**2, 3)
    assert faces_child.dtype == np.uint32
    assert faces_child.max() == num_vert_expected - 1

    # Vertices: parent vertices unchanged, all on unit sphere, no duplicates
    np.testing.assert_allclose(vertices_child[:num_vert], vertices)
    np.testing.assert_allclose(np.linalg.norm(vertices_child, axis=1), 1.0)
    dist = np.linalg.norm(vertices_child[:, None, :] -
                          vertices_child[None, :, :],
                          axis=2)
    np.fill_diagonal(dist, np.inf)
    assert dist.min() > 1e-6
    assert np.unique(faces_child).size == num_vert_expected

    # Faces: orientation preserved, closed surface, Euler characteristic
    assert np.all(is_ccw(vertices_child, faces_child))
    assert is_closed_manifold(faces_child)
    num_edge_child = faces_child.shape[0] * 3 // 2
    assert (vertices_child.shape[0] - num_edge_child +
            faces_child.shape[0]) == 2

    # Child triangles are located within their parent triangle
    for idx_cell in range(num_cell):
        p0, p1, p2 = vertices[vertex_of_cell[:, idx_cell]]
        normals = np.array(
            [np.cross(p0, p1),
             np.cross(p1, p2),
             np.cross(p2, p0)])  # inward normals of great circle planes
        faces = faces_child[idx_cell * n**2:(idx_cell + 1) * n**2]
        pts = vertices_child[np.unique(faces)]
        assert pts.shape[0] == (n + 1) * (n + 2) // 2
        assert np.all(pts @ normals.T > -1e-12)

    # All child triangles have a similar size (projection of the linearly
    # subdivided parent triangle onto the sphere causes some variation)
    p0, p1, p2 = (vertices_child[faces_child[:, i]] for i in range(3))
    area = 0.5 * np.linalg.norm(np.cross(p1 - p0, p2 - p0), axis=1)
    assert area.max() / area.min() < 2.0


def test_refine_tri_mesh_edges_shared(icosahedron):
    # Refined vertices on a parent edge are shared by both adjacent cells
    ico = icosahedron
    n = 4
    num_vert = ico["vertices"].shape[0]
    vertices_child, faces_child = radtopo.refine_tri_mesh(
        ico["vertices"], ico["vertex_of_cell"], ico["edge_of_cell"],
        ico["edge_vertices"], n)
    for idx_edge in range(ico["edge_vertices"].shape[1]):
        idx_edge_vert = np.arange(num_vert + idx_edge * (n - 1),
                                  num_vert + (idx_edge + 1) * (n - 1))
        cells = np.where((ico["edge_of_cell"] == idx_edge).any(axis=0))[0]
        assert cells.size == 2
        for idx_cell in cells:
            faces = faces_child[idx_cell * n**2:(idx_cell + 1) * n**2]
            assert np.isin(idx_edge_vert, faces).all()
        # Edge vertices lie on great circle between the edge's end points
        v0, v1 = ico["vertices"][ico["edge_vertices"][:, idx_edge]]
        np.testing.assert_allclose(
            vertices_child[idx_edge_vert] @ np.cross(v0, v1), 0.0, atol=1e-12)


# These tests document scalar conversion and unchecked geometry
@pytest.mark.parametrize("invalid_value", [0.0, np.nan, np.inf, -np.inf],
                         ids=["zero", "nan", "positive-inf", "negative-inf"])
def test_refine_tri_mesh_unchecked_invalid_vertex(spherical_triangle,
                                                  invalid_value):
    """The unchecked kernel returns non-finite parent coordinates."""
    vertices = spherical_triangle[0]
    vertices[0, :] = [invalid_value, 0.0, 0.0]
    vertices_child, _ = radtopo.refine_tri_mesh(*spherical_triangle, n=2)

    assert not np.isfinite(vertices_child[0]).all()


def test_refine_tri_mesh_unchecked_antipodal_edge(spherical_triangle):
    """An antipodal edge creates a zero midpoint despite finite unit inputs."""
    vertices = spherical_triangle[0]
    vertices[1] = -vertices[0]
    vertices_child, faces_child = radtopo.refine_tri_mesh(*spherical_triangle,
                                                          n=2)

    # With n = 2, the first new vertex is the midpoint of edge zero.
    idx_midpoint = vertices.shape[0]
    assert np.isnan(vertices_child[idx_midpoint]).all()
    assert np.any(faces_child == idx_midpoint)


@pytest.mark.parametrize("n, n_effective", [
    pytest.param(np.int32(3), 3, id="numpy-int32"),
    pytest.param(np.int64(3), 3, id="numpy-int64"),
    pytest.param(1.9, 1, id="fractional-float"),
    pytest.param(2.0, 2, id="integral-float"),
    pytest.param(np.float64(2.9), 2, id="numpy-float64"),
    pytest.param(True, 1, id="python-bool"),
    pytest.param(np.bool_(True), 1, id="numpy-bool"),
    pytest.param(2**32 + 1, 1, id="overflowing-python-int"),
    pytest.param(np.int64(2**32 + 1), 1, id="overflowing-numpy-int64"),
])
def test_refine_tri_mesh_n_scalar_conversion(spherical_triangle, n,
                                             n_effective):
    """The int32 signature converts scalars without validating their values."""
    expected_vertices, expected_faces = radtopo.refine_tri_mesh(
        *spherical_triangle, n=n_effective)
    vertices_child, faces_child = radtopo.refine_tri_mesh(*spherical_triangle,
                                                          n=n)

    np.testing.assert_array_equal(vertices_child, expected_vertices)
    np.testing.assert_array_equal(faces_child, expected_faces)


@pytest.mark.parametrize("n", [0, -1])
def test_refine_tri_mesh_invalid_n(spherical_triangle, n):
    """Non-positive triangle division numbers are rejected."""
    with pytest.raises(ValueError, match="must be at least 1"):
        radtopo.refine_tri_mesh(*spherical_triangle, n=n)


@pytest.mark.parametrize("case, message", [
    ("shape_vertices", "'vertices' must have shape"),
    ("shape_vertex_of_cell", "'vertex_of_cell' must have shape"),
    ("shape_edge_of_cell", "'edge_of_cell' must have shape"),
    ("shape_edge_vertices", "'edge_vertices' must have shape"),
    ("index_vertex_of_cell_negative", "'vertex_of_cell' contains invalid"),
    ("index_vertex_of_cell_too_large", "'vertex_of_cell' contains invalid"),
    ("index_edge_of_cell_negative", "'edge_of_cell' contains invalid"),
    ("index_edge_of_cell_too_large", "'edge_of_cell' contains invalid"),
    ("index_edge_vertices_negative", "'edge_vertices' contains invalid"),
    ("index_edge_vertices_too_large", "'edge_vertices' contains invalid"),
    ("edge_not_in_cell", "Edge vertex is not a vertex of the cell"),
    ("duplicate_edge", "Edges of cell do not cover its three sides"),
    ("degenerate_edge", "Edges of cell do not cover its three sides"),
])
def test_refine_tri_mesh_invalid_input(spherical_triangle, case, message):
    vertices, vertex_of_cell, edge_of_cell, edge_vertices = spherical_triangle
    num_vert, num_edge = vertices.shape[0], edge_vertices.shape[1]
    if case == "shape_vertices":
        vertices = np.ascontiguousarray(vertices[:, :2])
    elif case == "shape_vertex_of_cell":
        vertex_of_cell = np.ascontiguousarray(vertex_of_cell[:2, :])
    elif case == "shape_edge_of_cell":
        edge_of_cell = np.zeros((3, 2), dtype=np.int32)  # num_cell mismatch
    elif case == "shape_edge_vertices":
        edge_vertices = np.ascontiguousarray(edge_vertices[:1, :])
    elif case == "index_vertex_of_cell_negative":
        vertex_of_cell[0, 0] = -1
    elif case == "index_vertex_of_cell_too_large":
        vertex_of_cell[0, 0] = num_vert
    elif case == "index_edge_of_cell_negative":
        edge_of_cell[0, 0] = -1
    elif case == "index_edge_of_cell_too_large":
        edge_of_cell[0, 0] = num_edge
    elif case == "index_edge_vertices_negative":
        edge_vertices[0, 0] = -1
    elif case == "index_edge_vertices_too_large":
        edge_vertices[0, 0] = num_vert
    elif case == "edge_not_in_cell":
        # Add a fourth vertex and an edge to it, and assign that edge to the
        # cell
        vertices = np.vstack([vertices, np.full((1, 3), 1.0 / np.sqrt(3.0))])
        edge_vertices = np.hstack(
            [edge_vertices,
             np.array([[0], [3]], dtype=np.int32)])
        edge_of_cell[2, 0] = 3
    elif case == "duplicate_edge":
        edge_of_cell[2, 0] = edge_of_cell[1, 0]
    elif case == "degenerate_edge":
        edge_vertices[1, 2] = edge_vertices[0, 2]
    with pytest.raises(ValueError, match=message):
        radtopo.refine_tri_mesh(vertices, vertex_of_cell, edge_of_cell,
                                edge_vertices, 2)


# -----------------------------------------------------------------------------
# assign_points_to_tiles
# -----------------------------------------------------------------------------


def test_assign_points_to_tiles_known_points():
    lon = np.deg2rad([-180.0, -170.0, 179.9, 180.0, 0.0, 15.0, -160.0])
    lat = np.deg2rad([90.0, 85.0, -89.9, -90.0, 0.0, 47.0, 50.0])
    idx = radtopo.assign_points_to_tiles(lon, lat, 18, 18)
    idx_lon = [0, 0, 17, 17, 9, 9, 1]
    idx_lat = [0, 0, 17, 17, 9, 4, 4]
    np.testing.assert_array_equal(idx, np.array(idx_lat) * 18 + idx_lon)


@pytest.mark.parametrize("num_tile_lon, num_tile_lat", [(18, 18), (12, 6),
                                                        (1, 1), (180, 90)])
def test_assign_points_to_tiles_consistent_with_tile_name(
        num_tile_lon, num_tile_lat):
    rng = np.random.default_rng(4)
    lon = rng.uniform(-np.pi, np.pi, 500)
    lat = rng.uniform(-np.pi / 2.0, np.pi / 2.0, 500)
    idx = radtopo.assign_points_to_tiles(lon, lat, num_tile_lon, num_tile_lat)
    assert idx.min() >= 0
    assert idx.max() < num_tile_lon * num_tile_lat
    extent_lon = 360.0 / num_tile_lon
    extent_lat = 180.0 / num_tile_lat
    for k in range(lon.size):
        i, j = idx[k] % num_tile_lon, idx[k] // num_tile_lon
        lon_west = -180.0 + i * extent_lon
        lat_north = 90.0 - j * extent_lat
        assert lon_west <= np.rad2deg(lon[k]) <= lon_west + extent_lon
        assert lat_north - extent_lat <= np.rad2deg(lat[k]) <= lat_north


def test_assign_points_to_tiles_strided_columns():
    # The driver passes 'vertices_child[:, 0]' and 'vertices_child[:, 1]',
    # which are non-contiguous views. The explicit Numba signature must
    # accept them (layout 'A', not '::1').
    rng = np.random.default_rng(4)
    coord = np.empty((500, 3), dtype=np.float64)
    coord[:, 0] = rng.uniform(-np.pi, np.pi, 500)
    coord[:, 1] = rng.uniform(-np.pi / 2.0, np.pi / 2.0, 500)
    assert not coord[:, 0].flags.c_contiguous
    idx_strided = radtopo.assign_points_to_tiles(coord[:, 0], coord[:, 1], 18,
                                                 18)
    idx_contig = radtopo.assign_points_to_tiles(
        np.ascontiguousarray(coord[:, 0]), np.ascontiguousarray(coord[:, 1]),
        18, 18)
    np.testing.assert_array_equal(idx_strided, idx_contig)


@pytest.mark.parametrize("lon, lat, num_tile_lon, num_tile_lat", [
    ([0.0, 1.0], [0.0], 18, 18),
    ([3.2], [0.0], 18, 18),
    ([0.0], [-1.6], 18, 18),
    ([0.0], [0.0], 7, 18),
    ([0.0], [0.0], 18, 0),
])
def test_assign_points_to_tiles_invalid(lon, lat, num_tile_lon, num_tile_lat):
    with pytest.raises(ValueError):
        radtopo.assign_points_to_tiles(np.array(lon), np.array(lat),
                                       num_tile_lon, num_tile_lat)


@pytest.mark.parametrize("lon, lat", [
    ([np.nan, 0.1], [0.1, 0.1]),
    ([0.1, 0.1], [0.1, np.nan]),
    ([np.inf], [0.1]),
    ([0.1], [-np.inf]),
])
def test_assign_points_to_tiles_non_finite(lon, lat):
    with pytest.raises(ValueError, match="not finite"):
        radtopo.assign_points_to_tiles(np.array(lon), np.array(lat), 18, 18)


@pytest.mark.parametrize("num_tile_lon, num_tile_lat", [
    (18.5, 18),
    (18, 18.0),
    (np.float64(18.0), 18),
    (True, 18),
    (18, False),
    (np.bool_(True), 18),
])
def test_assign_points_to_tiles_non_integer_tile_count(num_tile_lon,
                                                       num_tile_lat):
    with pytest.raises(TypeError, match="must be an integer"):
        radtopo.assign_points_to_tiles(np.zeros(2), np.zeros(2), num_tile_lon,
                                       num_tile_lat)


def test_assign_points_to_tiles_float32_and_list_input():
    # Points away from tile boundaries (float32 rounding)
    lon = np.deg2rad([15.3, -157.4])
    lat = np.deg2rad([47.2, 52.6])
    expected = radtopo.assign_points_to_tiles(lon, lat, 18, 18)
    np.testing.assert_array_equal(
        radtopo.assign_points_to_tiles(lon.astype(np.float32),
                                       lat.astype(np.float32), 18, 18),
        expected)
    np.testing.assert_array_equal(
        radtopo.assign_points_to_tiles(list(lon), list(lat), np.int32(18),
                                       np.int64(18)), expected)


# -----------------------------------------------------------------------------
# get_tile_name
# -----------------------------------------------------------------------------


@pytest.mark.parametrize(
    "idx_tile_lon, idx_tile_lat, num_tile_lon, num_tile_lat, name, lon_add", [
        (0, 0, 18, 18, "N90-N80_W180-W160", 0.0),
        (17, 17, 18, 18, "S80-S90_E160-E180", 0.0),
        (9, 9, 18, 18, "N00-S10_E000-E020", 0.0),
        (8, 4, 18, 18, "N50-N40_W020-E000", 0.0),
        (0, 1, 12, 6, "N60-N30_W180-W150", 0.0),
        (11, 5, 12, 6, "S60-S90_E150-E180", 0.0),
        (18, 3, 18, 18, "N60-N50_W180-W160", 360.0),
        (-1, 3, 18, 18, "N60-N50_E160-E180", -360.0),
        (12, 2, 12, 6, "N30-N00_W180-W150", 360.0),
        (25, 2, 12, 6, "N30-N00_W150-W120", 720.0),
    ])
def test_get_tile_name(idx_tile_lon, idx_tile_lat, num_tile_lon, num_tile_lat,
                       name, lon_add):
    result = radtopo.get_tile_name(idx_tile_lon, idx_tile_lat, num_tile_lon,
                                   num_tile_lat)
    assert result[0] == name
    assert result[1] == lon_add


def test_get_tile_name_all_tiles_unique():
    names = {
        radtopo.get_tile_name(i, j, 18, 18)[0]
        for i in range(18)
        for j in range(18)
    }
    assert len(names) == 18 * 18


@pytest.mark.parametrize(
    "idx_tile_lon, idx_tile_lat, num_tile_lon, "
    "num_tile_lat", [
        (0, -1, 18, 18),
        (0, 18, 18, 18),
        (0, 0, 7, 18),
        (0, 0, 18, 7),
        (0, 0, 0, 18),
    ])
def test_get_tile_name_invalid(idx_tile_lon, idx_tile_lat, num_tile_lon,
                               num_tile_lat):
    with pytest.raises(ValueError):
        radtopo.get_tile_name(idx_tile_lon, idx_tile_lat, num_tile_lon,
                              num_tile_lat)


@pytest.mark.parametrize("args", [
    (0, 0, 18.0, 18),
    (0.0, 0, 18, 18),
    (True, 0, 18, 18),
    (0, 0, 18, True),
])
def test_get_tile_name_non_integer(args):
    with pytest.raises(TypeError, match="must be integers"):
        radtopo.get_tile_name(*args)


# -----------------------------------------------------------------------------
# interp_bilinear
# -----------------------------------------------------------------------------


def bilinear_function(x, y):
    return 3.0 + 2.0 * x - 1.5 * y + 0.5 * x * y


@pytest.fixture
def regular_grid():
    x_axis = np.linspace(-2.0, 3.0, 26)
    y_axis = np.linspace(4.0, 1.0, 16)  # descending (like DEM latitudes)
    xx, yy = np.meshgrid(x_axis, y_axis)
    data = bilinear_function(xx, yy).astype(np.float32)
    return data, x_axis, y_axis


def test_interp_bilinear_grid_points(regular_grid):
    data, x_axis, y_axis = regular_grid
    xx, yy = np.meshgrid(x_axis, y_axis)
    result = radtopo.interp_bilinear(data, x_axis, y_axis, xx.ravel(),
                                     yy.ravel(), 1e-10)
    assert result.dtype == np.float32
    np.testing.assert_allclose(result, data.ravel(), rtol=1e-6)


def test_interp_bilinear_exact_for_bilinear_function(regular_grid):
    data, x_axis, y_axis = regular_grid
    rng = np.random.default_rng(5)
    x = rng.uniform(x_axis[0], x_axis[-1], 1000)
    y = rng.uniform(y_axis[-1], y_axis[0], 1000)
    result = radtopo.interp_bilinear(data, x_axis, y_axis, x, y, 1e-10)
    np.testing.assert_allclose(result, bilinear_function(x, y), rtol=1e-5)


def test_interp_bilinear_clamping(regular_grid):
    data, x_axis, y_axis = regular_grid
    x = np.array([-10.0, 10.0, 0.5, 0.5, -10.0, 10.0])
    y = np.array([2.0, 2.0, 10.0, -10.0, 10.0, -10.0])
    x_clamped = np.clip(x, x_axis.min(), x_axis.max())
    y_clamped = np.clip(y, y_axis.min(), y_axis.max())
    result = radtopo.interp_bilinear(data, x_axis, y_axis, x, y, 1e-10)
    np.testing.assert_allclose(result,
                               bilinear_function(x_clamped, y_clamped),
                               rtol=1e-5)


def test_interp_bilinear_minimal_grid():
    data = np.array([[0.0, 1.0], [2.0, 3.0]], dtype=np.float32)
    x_axis = np.array([0.0, 1.0])
    y_axis = np.array([0.0, 1.0])
    x = np.array([0.5, 0.0, 1.0, 0.25])
    y = np.array([0.5, 1.0, 1.0, 0.75])
    result = radtopo.interp_bilinear(data, x_axis, y_axis, x, y, 1e-10)
    np.testing.assert_allclose(result, [1.5, 2.0, 3.0, 1.75], rtol=1e-6)


def test_interp_bilinear_invalid(regular_grid):
    data, x_axis, y_axis = regular_grid
    x = np.array([0.0])
    y = np.array([2.0])
    # Shape mismatch
    with pytest.raises(ValueError):
        radtopo.interp_bilinear(data, x_axis[:-1].copy(), y_axis, x, y, 1e-10)
    # Unequal size of interpolation coordinates
    with pytest.raises(ValueError):
        radtopo.interp_bilinear(data, x_axis, y_axis, np.array([0.0, 1.0]), y,
                                1e-10)
    # Less than two points along an axis
    with pytest.raises(ValueError):
        radtopo.interp_bilinear(data[:1, :].copy(), x_axis, y_axis[:1].copy(),
                                x, y, 1e-10)
    # Negative tolerance
    with pytest.raises(ValueError):
        radtopo.interp_bilinear(data, x_axis, y_axis, x, y, -1.0)
    # Irregular spacing
    x_irregular = x_axis.copy()
    x_irregular[5] += 0.01
    with pytest.raises(ValueError):
        radtopo.interp_bilinear(data, x_irregular, y_axis, x, y, 1e-10)


# -----------------------------------------------------------------------------
# _compute_sw_dir_cor_agg / process_block
# -----------------------------------------------------------------------------


def _ecef_triangle(upward):
    """One small triangle at (r, 0, 0); local ENU: east = +y, north = +z."""
    r = 1000.0
    tri_vert = np.array([[r, 0.0, 0.0], [r, 10.0, 0.0], [r, 0.0, 10.0]],
                        dtype=np.float32)
    face = [0, 1, 2] if upward else [0, 2, 1]
    tri_face = np.array([face], dtype=np.uint32)
    earth_centre = np.zeros(3, dtype=np.float32)
    north_pole = np.array([0.0, 0.0, r], dtype=np.float32)
    return tri_vert, tri_face, earth_centre, north_pole


@pytest.mark.parametrize("upward, num_expected", [(True, 0), (False, 1)])
def test_compute_sw_dir_cor_agg_counts_not_upward(upward, num_expected):
    tri_vert, tri_face, earth_centre, north_pole = _ecef_triangle(upward)
    num_azim = 8
    horizon = np.zeros((1, num_azim), dtype=np.float32)
    elev = np.linspace(0.0, 90.0, 19)
    _, illuminated, terrain_normal, num_not_upward = \
        radtopo._compute_sw_dir_cor_agg(tri_vert, tri_face, earth_centre,
                                        north_pole, horizon, elev, False)
    assert num_not_upward == num_expected
    # The sphere normal at the centroid tilts by ~3.3e-3 against the face
    np.testing.assert_allclose(terrain_normal,
                               [0.0, 0.0, 1.0 if upward else -1.0],
                               atol=1e-2)
    # Flat upward triangle: lit at every elevation above 0; downward: never
    assert np.all(illuminated[:, 1:] == (1 if upward else 0))


@pytest.mark.parametrize("upward", [True, False])
def test_process_block_not_upward(upward):
    tri_vert, tri_face, earth_centre, north_pole = _ecef_triangle(upward)
    num_azim, num_nodes = 8, 4
    elev = np.linspace(0.0, 90.0, 19)
    args = (
        np.int32(1),  # num_cell_child_per_parent
        np.int32(num_nodes),
        10.0,  # sw_dir_cor_agg_max
        1.0,  # eta_sel
        np.array([0, 1], dtype=np.int64),
        elev,
        tri_vert,
        tri_face,
        earth_centre,
        north_pole,
        np.zeros((1, num_azim), dtype=np.float32),
        np.empty((1, 3), dtype=np.float32),
        np.empty((1, num_azim, 3), dtype=np.float32),
        np.empty((1, num_azim, num_nodes), dtype=np.float32),
        False,  # subgrid_inc_area
    )
    if upward:
        radtopo.process_block(*args)
    else:
        with pytest.raises(ValueError, match="not facing upward"):
            radtopo.process_block(*args)


@njit
def _sw_dir_cor_agg_reference(tri_vert, tri_face, earth_centre, north_pole,
                              horizon, elev):
    """
    Brute-force reference for '_compute_sw_dir_cor_agg'.

    This is the original loop of '_compute_sw_dir_cor_agg', before the binary
    search and cumulative sums replaced it. For every triangle, azimuth and
    elevation angle above 0 deg, it tests whether the sun is above the
    horizon and in front of the face. If so, it adds dot(sun, normal) /
    sin(elev) to 'sw_dir_cor' and 1 to 'illuminated'. It makes no assumption
    about monotonicity in the elevation angle.

    Numba compiles it, so its float32 frame and normal arithmetic matches the
    kernel bit for bit and the test can require identical 'illuminated'
    counts. Keep the frame and normal code in sync with the kernel.

    Returns
    -------
    sw_dir_cor : ndarray of float64 (num_azim, num_elev)
        Averaged direct shortwave correction factor [-]
    illuminated : ndarray of uint32 (num_azim, num_elev)
        Number of illuminated triangles [-]
    """
    num_azim = horizon.shape[1]
    num_elev = elev.size
    sw_dir_cor = np.zeros((num_azim, num_elev), dtype=np.float64)
    illuminated = np.zeros((num_azim, num_elev), dtype=np.uint32)
    azim = np.deg2rad(np.arange(0.0, 360.0, 360.0 / num_azim))
    azim_sin = np.sin(azim)
    azim_cos = np.cos(azim)
    elev_rad = np.deg2rad(elev)
    elev_sin = np.sin(elev_rad)
    elev_cos = np.cos(elev_rad)
    num_tri = tri_face.shape[0]
    for idx_tri in range(num_tri):
        vert_0, vert_1, vert_2 = tri_vert[tri_face[idx_tri, :]]
        centroid = (vert_0 + vert_1 + vert_2) / np.float32(3.0)
        sphere_normal = centroid - earth_centre
        sphere_normal /= np.linalg.norm(sphere_normal)
        v_n = north_pole - centroid
        dot_prod = np.dot(v_n, sphere_normal)
        north_dir = v_n - sphere_normal * dot_prod
        north_dir /= np.linalg.norm(north_dir)
        east_dir = np.cross(north_dir, sphere_normal)
        tri_normal = np.cross(vert_2 - vert_1, vert_0 - vert_1)
        tri_normal /= np.linalg.norm(tri_normal)
        tri_normal_x = np.dot(east_dir, tri_normal)
        tri_normal_y = np.dot(north_dir, tri_normal)
        tri_normal_z = np.dot(sphere_normal, tri_normal)
        for idx_azim in range(num_azim):
            horizon_rad = np.deg2rad(np.float64(horizon[idx_tri, idx_azim]))
            for idx_elev in range(1, num_elev):
                if elev_rad[idx_elev] <= horizon_rad:
                    continue
                dir_x = elev_cos[idx_elev] * azim_sin[idx_azim]
                dir_y = elev_cos[idx_elev] * azim_cos[idx_azim]
                dir_z = elev_sin[idx_elev]
                dot_prod_ts = (dir_x * tri_normal_x + dir_y * tri_normal_y +
                               dir_z * tri_normal_z)
                if dot_prod_ts <= 0.0:
                    continue
                sw_dir_cor[idx_azim, idx_elev] += dot_prod_ts / dir_z
                illuminated[idx_azim, idx_elev] += np.uint32(1)
    sw_dir_cor /= float(num_tri)
    return sw_dir_cor, illuminated


def _tilted_triangles(num_tri, seed):
    """Upward-facing triangles near (r, 0, 0) with slopes up to 60 deg."""
    rng = np.random.default_rng(seed)
    r = 1000.0
    # Local horizontal offsets (east = +y, north = +z), counter-clockwise
    corner = np.array([[0.0, 0.0], [10.0, 0.0], [0.0, 10.0]])
    tri_vert = np.empty((3 * num_tri, 3), dtype=np.float32)
    for k in range(num_tri):
        offset = rng.uniform(-20.0, 20.0, 2)
        slope = np.deg2rad(rng.uniform(0.0, 60.0))
        aspect = rng.uniform(0.0, 2.0 * np.pi)
        gradient = np.tan(slope) * np.array([np.sin(aspect), np.cos(aspect)])
        yz = corner + offset
        tri_vert[3 * k:3 * k + 3, 0] = r + yz @ gradient
        tri_vert[3 * k:3 * k + 3, 1:] = yz
    tri_face = np.arange(3 * num_tri, dtype=np.uint32).reshape(num_tri, 3)
    earth_centre = np.zeros(3, dtype=np.float32)
    north_pole = np.array([0.0, 0.0, r], dtype=np.float32)
    return tri_vert, tri_face, earth_centre, north_pole


def test_compute_sw_dir_cor_agg_matches_reference():
    num_tri, num_azim = 40, 16
    elev = np.linspace(0.0, 90.0, 37)  # 2.5 deg, exact in float32
    tri_vert, tri_face, earth_centre, north_pole = _tilted_triangles(num_tri,
                                                                     seed=7)
    rng = np.random.default_rng(8)
    horizon = rng.uniform(0.0, 40.0, (num_tri, num_azim)).astype(np.float32)
    # A quarter of the horizon values coincide with an elevation angle
    mask = rng.random((num_tri, num_azim)) < 0.25
    horizon[mask] = elev[rng.integers(1, 17, mask.sum())]
    sw_dir_cor, illuminated, _, num_not_upward = \
        radtopo._compute_sw_dir_cor_agg(tri_vert, tri_face, earth_centre,
                                        north_pole, horizon, elev, False)
    sw_dir_cor_ref, illuminated_ref = _sw_dir_cor_agg_reference(
        tri_vert, tri_face, earth_centre, north_pole, horizon, elev)
    assert num_not_upward == 0
    # The cumulative sums need triangles that light up at different elevation
    # angles: per azimuth, the count rises at five or more elevation steps
    num_steps = (np.diff(illuminated.astype(np.int64), axis=1) > 0).sum(axis=1)
    assert np.all(num_steps >= 5)
    np.testing.assert_array_equal(illuminated, illuminated_ref)
    np.testing.assert_allclose(sw_dir_cor,
                               sw_dir_cor_ref,
                               rtol=1e-9,
                               atol=1e-12)


def test_compute_sw_dir_cor_agg_horizon_on_elevation_angle():
    """A horizon equal to an elevation angle keeps that angle shadowed."""
    tri_vert, tri_face, earth_centre, north_pole = _ecef_triangle(True)
    elev = np.linspace(0.0, 90.0, 19)  # 5 deg
    horizon = np.full((1, 8), elev[4], dtype=np.float32)  # 20 deg
    _, illuminated, _, _ = radtopo._compute_sw_dir_cor_agg(
        tri_vert, tri_face, earth_centre, north_pole, horizon, elev, False)
    assert np.all(illuminated[:, :5] == 0)
    assert np.all(illuminated[:, 5:] == 1)


@pytest.mark.parametrize(
    "tri_vert",
    [
        # Vertical: centroid on the x-axis, face in the x-z plane (n_z = 0.0)
        [[1000.0, 0.0, -5.0], [1010.0, 0.0, 0.0], [1000.0, 0.0, 5.0]],
        # Degenerate: collinear vertices (NaN normal)
        [[1000.0, 0.0, 0.0], [1000.0, 5.0, 0.0], [1000.0, 10.0, 0.0]],
    ],
    ids=["vertical", "degenerate"])
def test_compute_sw_dir_cor_agg_vertical_and_degenerate(tri_vert):
    """Both count as not upward. Neither is lit at the zenith for every
    azimuth, so '_get_elev_shadow' would reject the cell as well."""
    tri_vert = np.array(tri_vert, dtype=np.float32)
    tri_face = np.array([[0, 1, 2]], dtype=np.uint32)
    earth_centre = np.zeros(3, dtype=np.float32)
    north_pole = np.array([0.0, 0.0, 1000.0], dtype=np.float32)
    horizon = np.zeros((1, 8), dtype=np.float32)
    elev = np.linspace(0.0, 90.0, 19)
    _, illuminated, _, num_not_upward = radtopo._compute_sw_dir_cor_agg(
        tri_vert, tri_face, earth_centre, north_pole, horizon, elev, False)
    assert num_not_upward == 1
    assert np.any(illuminated[:, -1] == 0)


def _local_terrain_mesh(height, length=1000.0, num_div=40):
    """Triangulated terrain in a local frame (x: east, y: north, z: up) whose
    origin lies on the Earth's surface; returns vertices, faces, Earth centre
    and North Pole as expected by '_compute_sw_dir_cor_agg'."""
    x = np.linspace(0.0, length, num_div + 1)
    x_2d, y_2d = np.meshgrid(x, x, indexing='ij')
    vert = np.column_stack(
        (x_2d.ravel(), y_2d.ravel(), height(x_2d,
                                            y_2d).ravel())).astype(np.float32)
    faces = []
    for i in range(num_div):
        for j in range(num_div):
            v00 = i * (num_div + 1) + j
            v10 = v00 + num_div + 1
            # counter-clockwise when viewed from above
            faces += [(v00, v10, v10 + 1), (v00, v10 + 1, v00 + 1)]
    earth_centre = np.array([0.0, 0.0, -RADIUS_EARTH], dtype=np.float32)
    north_pole = np.array([0.0, RADIUS_EARTH, -RADIUS_EARTH], dtype=np.float32)
    return vert, np.array(faces, dtype=np.uint32), earth_centre, north_pole


def _fcor_terrain_normal(terrain_normal, azim, elev):
    """Correction factor from terrain normal (as 'compute_fcor_tn' in ICON)"""
    azim_rad, elev_rad = np.meshgrid(np.deg2rad(azim),
                                     np.deg2rad(elev),
                                     indexing='ij')
    sun = np.stack((np.cos(elev_rad) * np.sin(azim_rad),
                    np.cos(elev_rad) * np.cos(azim_rad), np.sin(elev_rad)))
    dot_prod = np.tensordot(terrain_normal, sun, axes=1)
    return np.maximum(0.0, dot_prod / sun[2])


def test_compute_sw_dir_cor_agg_tilted_plane_inc_area():
    grad_x, grad_y = 0.3, -0.5
    vert, faces, earth_centre, north_pole = _local_terrain_mesh(
        lambda x, y: grad_x * x + grad_y * y)
    num_azim = 24
    horizon = np.zeros((faces.shape[0], num_azim), dtype=np.float32)
    elev = np.linspace(0.0, 90.0, 361)
    sw_dir_cor, _, terrain_normal, _ = radtopo._compute_sw_dir_cor_agg(
        vert, faces, earth_centre, north_pole, horizon, elev, True)
    # area-weighted terrain normal: (-dh/dx, -dh/dy, 1)
    np.testing.assert_allclose(terrain_normal, [-grad_x, -grad_y, 1.0],
                               atol=1e-3)
    # consistent with correction factor computed from terrain normal
    azim = np.arange(0.0, 360.0, 360.0 / num_azim)
    np.testing.assert_allclose(sw_dir_cor[:, 1:],
                               _fcor_terrain_normal(terrain_normal, azim,
                                                    elev[1:]),
                               atol=1e-4)


def test_compute_sw_dir_cor_agg_energy_conservation_inc_area():
    # periodic ridges without mean slope (true area ca. 1.6 x horizontal area)
    amplitude, wavelength = 150.0, 500.0
    vert, faces, earth_centre, north_pole = _local_terrain_mesh(
        lambda x, y: amplitude * np.sin(2.0 * np.pi * x / wavelength))
    num_azim = 24
    horizon = np.zeros((faces.shape[0], num_azim), dtype=np.float32)
    elev = np.linspace(0.0, 90.0, 361)
    sw_dir_cor, _, terrain_normal, _ = radtopo._compute_sw_dir_cor_agg(
        vert, faces, earth_centre, north_pole, horizon, elev, True)
    np.testing.assert_allclose(terrain_normal, [0.0, 0.0, 1.0], atol=1e-3)
    # sun above steepest slope -> no self-shading -> intercepted direct flux
    # per horizontal area equals the flux on a flat surface
    slope_max = np.rad2deg(np.arctan(amplitude * 2.0 * np.pi / wavelength))
    np.testing.assert_allclose(sw_dir_cor[:, elev > slope_max + 1.0],
                               1.0,
                               atol=1e-3)


def test_compute_sw_dir_cor_agg_no_area():
    # 'subgrid_inc_area' = False: arithmetic mean over triangles (all
    # triangles of the test mesh have the same horizontally projected area)
    amplitude, wavelength = 150.0, 500.0
    vert, faces, earth_centre, north_pole = _local_terrain_mesh(
        lambda x, y: amplitude * np.sin(2.0 * np.pi * x / wavelength))
    num_azim = 24
    horizon = np.zeros((faces.shape[0], num_azim), dtype=np.float32)
    elev = np.linspace(0.0, 90.0, 361)
    sw_dir_cor, _, terrain_normal, _ = radtopo._compute_sw_dir_cor_agg(
        vert, faces, earth_centre, north_pole, horizon, elev, False)
    pts = vert[faces].astype(np.float64)
    normal = np.cross(pts[:, 2] - pts[:, 1], pts[:, 0] - pts[:, 1])
    normal /= np.linalg.norm(normal, axis=1, keepdims=True)
    np.testing.assert_allclose(terrain_normal, normal.mean(axis=0), atol=1e-4)
    # without self-shading, the correction factor equals the mean cosine of
    # the slope angle (< 1.0: surface area of sloped terrain not considered)
    slope_max = np.rad2deg(np.arctan(amplitude * 2.0 * np.pi / wavelength))
    np.testing.assert_allclose(sw_dir_cor[:, elev > slope_max + 1.0],
                               normal[:, 2].mean(),
                               atol=1e-3)
