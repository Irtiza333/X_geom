"""
_cad_kernel_test.py

Self-check for cad_kernel.py, XGeom's CAD kernel (the one module that calls
OpenCascade): each function on simple shapes whose answers are known (a box, a
cube sewn from six faces, a loft between two squares, a B-spline face, a
cylinder, a turned rectangle, the booleans of two boxes, an arc, a prism, a
patch of a cylinder, a rational quarter cylinder, a curve through points, a
cylinder made B-splines, STEP and IGES written and read back; 10 Dec 2026: the
cuts by a plane and by a cylinder, an edge's and a face's parameters and points,
points evenly in arc length), and that the modules moved over to it call no
OpenCascade themselves (the extraction modules too since 10 Dec 2026). Without
pythonocc-core or cadquery-ocp only the second part runs.

    python _cad_kernel_test.py
"""

import os
import re
import sys
import tempfile

import numpy as np

import cad_kernel as CK

_FAILED = []
HERE = os.path.dirname(os.path.abspath(__file__))
MOVED = ("xcad_loft.py", "X_CAD_new.py", "prop_hub.py",   # the modules that reach OpenCascade only through
         "vehicle_cad.py", "wing_modify.py", "hull_modify.py",  # the kernel (27 Nov 2026: steps 1, 2 and 3;
         "Rudder_geom_extraction.py", "hull_extraction.py",     # 10 Dec 2026: the extraction modules, From CAD)
         "blade_extraction.py")


def check(name, got, want, tol):
    got, want = np.asarray(got, float), np.asarray(want, float)
    err = float(np.abs(got - want).max()) if got.size else 0.0
    ok = err <= tol
    if not ok:
        _FAILED.append(name)
    print(f"  {'ok ' if ok else 'FAIL'}  {name:<62s} max error {err:.3e}   (tol {tol:.0e})")


def test_seam():
    print("the seam: the modules moved over call no OpenCascade themselves")
    calls = re.compile(r"\b(_occ|_static|_topods)\(|^\s*(from|import)\s+(OCC|OCP)\b"
                       r"|importlib\.import_module\(f?\"\{?[\w.]*_PKG", re.M)
    found = {}
    for name in MOVED:
        path = os.path.join(HERE, name)
        if not os.path.exists(path):
            continue
        with open(path) as fh:
            found[name] = len(calls.findall(fh.read()))
    check("no _occ, _static, _topods call and no OCC or OCP import in " + ", ".join(found),
          list(found.values()), [0] * len(found), 0)


def square(z, a=10.0):
    """A square of side a at height z, as a closed wire of four straight edges."""
    p = [(0.0, 0.0, z), (a, 0.0, z), (a, a, z), (0.0, a, z)]
    return CK.wire([CK.line_edge(p[i], p[(i + 1) % 4]) for i in range(4)])


def cube_faces(a=10.0):
    """The six faces of the cube [0, a]^3, each bounded by its own straight edges."""
    c = np.array([[x, y, z] for z in (0.0, a) for y in (0.0, a) for x in (0.0, a)])
    quads = ((0, 1, 3, 2), (4, 6, 7, 5), (0, 4, 5, 1), (2, 3, 7, 6), (0, 2, 6, 4), (1, 5, 7, 3))
    return [CK.wire_face([CK.line_edge(c[q[i]], c[q[(i + 1) % 4]]) for i in range(4)]) for q in quads]


def test_kernel(tmp):
    print(f"\nthe kernel's functions ({CK.binding()})")
    b = CK.box((0.0, 0.0, 0.0), (10.0, 20.0, 30.0))
    vol, area = CK.mass_properties(b)
    check("box: volume, area, 6 faces, valid, its bounding box",
          [vol, area, CK.count_faces(b), CK.is_valid(b), *CK.bounding_box(b).ravel()],
          [6000.0, 2200.0, 6, 1, 0, 0, 0, 10, 20, 30], 1e-6)
    inner = CK.common(b, CK.box((5.0, 5.0, 5.0), (50.0, 50.0, 50.0)))
    check("common: the part of the box inside another, 5 x 15 x 25",
          [CK.mass_properties(inner)[0], CK.is_valid(inner)], [1875.0, 1], 1e-6)
    cube, free = CK.sew_solid(cube_faces(), 1.0e-6)
    check("sew_solid: a cube from six plane faces (wire_face), closed, 1000 mm^3",
          [CK.mass_properties(cube)[0], free, CK.count_faces(cube), CK.is_valid(cube)], [1000.0, 0, 6, 1], 1e-6)
    prism = CK.loft([square(0.0), square(5.0)], True, True)
    check("loft: two squares 5 apart, ruled and closed: a 10 x 10 x 5 block",
          [CK.mass_properties(prism)[0], CK.count_faces(prism), CK.is_valid(prism)], [500.0, 6, 1], 1e-6)
    face = CK.planar_face(square(0.0, 4.0))
    check("planar_face: a 4 x 4 square", CK.mass_properties(face)[1], 16.0, 1e-9)
    k = np.array([0.0] * 4 + [1.0] * 4)                         # one cubic span each way: a flat patch
    u = np.linspace(0.0, 1.0, 4)
    grid = np.array([[[3.0 * x, 2.0 * y, 0.0] for x in u] for y in u])
    patch = CK.surface_face(grid, k, k)
    edge = CK.bspline_edge(np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [3.0, 0.0, 0.0]]), k, 3)
    check("surface_face: the flat 3 x 2 patch of a 4 x 4 pole grid; bspline_edge: a straight cubic, 3 long (its "
          "box takes in the edge's tolerance, 1e-7)",
          [CK.mass_properties(patch)[1], *CK.bounding_box(edge).ravel()[[0, 3]]], [6.0, 0.0, 3.0], 1e-6)
    step, iges = CK.write_step(cube, os.path.join(tmp, "cube.step")), os.path.join(tmp, "cube.iges")
    CK.write_iges(cube, iges)
    s_back, i_back = CK.read_step(step), CK.read_iges(iges)
    CK.write_iges(cube, os.path.join(tmp, "cube_brep.iges"), brep=True)
    b_back = CK.read_iges(os.path.join(tmp, "cube_brep.iges"))
    check("STEP and IGES written and read back: the cube's volume and faces (IGES as faces, and as a BRep "
          "solid)", [CK.mass_properties(s_back)[0], CK.count_faces(s_back), CK.count_faces(i_back),
                     CK.mass_properties(b_back)[0]], [1000.0, 6, 6, 1000.0], 1e-6)
    shell = CK.sew(cube_faces(), 1.0e-6)
    loose = CK.sew(cube_faces(), 1.0e-6, fix=False)
    check("sew: the six faces into one closed shell, fixed and not: 6 faces, valid, 1000 mm^3 inside",
          [CK.count_faces(shell), CK.is_valid(shell), CK.mass_properties(shell)[0], CK.count_faces(loose),
           CK.is_valid(loose)], [6, 1, 1000.0, 6, 1], 1e-6)
    a, c = CK.box((0.0, 0.0, 0.0), (10.0, 10.0, 10.0)), CK.box((5.0, 5.0, 5.0), (15.0, 15.0, 15.0))
    vols = [CK.mass_properties(op(a, c, fz))[0] for fz in (None, 1.0e-4) for op in (CK.common, CK.cut, CK.fuse)]
    check("common, cut and fuse of two boxes overlapping 5 x 5 x 5: 125, 875, 1875 mm^3 (no fuzzy value, 1e-4)",
          vols, [125.0, 875.0, 1875.0] * 2, 1e-6)
    pair = CK.compound([a, CK.box((20.0, 0.0, 0.0), (21.0, 1.0, 1.0))])
    check("compound: two boxes apart, 12 faces, 1001 mm^3", [CK.count_faces(pair), CK.mass_properties(pair)[0]],
          [12, 1001.0], 1e-6)
    cyl = CK.cylinder((1.0, 0.0, 0.0), (1.0, 0.0, 0.0), 2.0, 10.0)
    kinds = sorted(CK.surface_kind(f) for f in CK.faces(cyl))
    check("cylinder: radius 2 from x 1 along x, 10 long: 40 pi mm^3, x 1 .. 11, a cylinder face and two planes",
          [CK.mass_properties(cyl)[0], *CK.bounding_box(cyl)[:, 0], kinds == ["cylinder", "plane", "plane"]],
          [40.0 * np.pi, 1.0, 11.0, 1], 1e-6)
    rect = CK.planar_face(CK.wire([CK.line_edge(p, q) for p, q in
                                   (((0, 0, 0), (2, 0, 0)), ((2, 0, 0), (2, 1, 0)), ((2, 1, 0), (0, 1, 0)),
                                    ((0, 1, 0), (0, 0, 0)))]))
    turned = CK.revolve(rect, (0.0, 0.0, 0.0), (1.0, 0.0, 0.0), 2.0 * np.pi)
    check("revolve: the rectangle 2 x 1 on the x axis turned about it, a cylinder of 2 pi mm^3",
          [CK.mass_properties(turned)[0], CK.is_valid(turned)], [2.0 * np.pi, 1], 1e-6)
    arc = CK.edge_points(CK.arc_edge((3.0, 0.0, 0.0), (0.0, 3.0, 0.0), (-3.0, 0.0, 0.0)), 9)
    line = CK.edge_points(CK.line_edge((0.0, 0.0, 0.0), (3.0, 0.0, 0.0)), 4)
    check("arc_edge, edge_points: the half circle of radius 3 through (0, 3, 0), its ends; a straight edge's 4 "
          "points", [*np.linalg.norm(arc, axis=1), *arc[[0, -1, 4]].ravel(), *line.ravel()],
          [3.0] * 9 + [3, 0, 0, -3, 0, 0, 0, 3, 0] + [0, 0, 0, 1, 0, 0, 2, 0, 0, 3, 0, 0], 1e-9)
    srf = CK.bspline_surface(grid, k, k)
    pts = CK.surface_points(srf, [0.0, 0.5, 1.0], [0.0, 0.25, 1.0])
    check("bspline_surface, surface_points, natural_face: the flat patch at (u, v), 6 mm^2, a 'bspline' face",
          [*pts.ravel(), CK.mass_properties(CK.natural_face(srf))[1], CK.surface_kind(CK.natural_face(srf))
           == "bspline"], [0, 0, 0, 1.5, 0.5, 0, 3, 2, 0, 6, 1], 1e-9)
    kinds = [len(CK.shapes(b, k)) for k in ("SOLID", "SHELL", "FACE", "WIRE", "EDGE", "VERTEX")]
    f0, f1 = CK.faces(b)[:2]
    check("shapes, is_same: the box's 1 solid, 1 shell, 6 faces and wires, 24 edges and 48 vertices (each once "
          "for every face it bounds); a face is itself, not another",
          kinds + [CK.is_same(f0, f0), CK.is_same(f0, f1)], [1, 1, 6, 6, 24, 48, 1, 0], 0)
    p, first, last = CK.prism(CK.planar_face(square(0.0)), (0.0, 0.0, 5.0))
    sides = [f for f in CK.faces(p) if not (CK.is_same(f, first) or CK.is_same(f, last))]
    check("prism: the square 10 x 10 swept 5 up, 500 mm^3; its last face at z 5, 4 sides",
          [CK.mass_properties(p)[0], *CK.bounding_box(last)[:, 2], len(sides)], [500.0, 5.0, 5.0, 4], 1e-6)
    moved = CK.transformed(CK.box((0.0, 0.0, 0.0), (1.0, 1.0, 1.0)), 2.0 * np.eye(3), (10.0, 0.0, 0.0))
    mir = CK.mirrored(CK.box((1.0, 1.0, 1.0), (2.0, 2.0, 2.0)), (0.0, 0.0, 0.0), (0.0, 1.0, 0.0))
    check("transformed: the unit box scaled 2 and moved 10 along x; mirrored in y = 0: y -2 .. -1",
          [CK.volume(moved), *CK.bounding_box(moved).ravel(), *CK.bounding_box(mir)[:, 1]],
          [8.0, 10, 0, 0, 12, 2, 2, -2, -1], 1e-6)
    a, c = CK.box((0.0, 0.0, 0.0), (10.0, 10.0, 10.0)), CK.box((5.0, 0.0, 0.0), (15.0, 10.0, 10.0))
    union = CK.fuse_all([a, c, CK.box((12.0, 0.0, 0.0), (15.0, 10.0, 10.0))], 1.0e-3)
    one = CK.unify(union)
    check("fuse_all, unify: three boxes in a row, 15 x 10 x 10; the split faces merged back into 6",
          [CK.volume(union), CK.count_faces(union) > 6, CK.volume(one), CK.count_faces(one), CK.is_valid(one)],
          [1500.0, 1, 1500.0, 6, 1], 1e-6)
    cyl3 = CK.cylinder((0.0, 0.0, 0.0), (0.0, 0.0, 1.0), 2.0, 10.0)
    f3 = CK.faces(cyl3)
    turned = CK.reordered(cyl3, [f3[2], f3[0], f3[1]])
    back3 = CK.read_step(CK.write_step(turned, os.path.join(tmp, "turned.step")))

    def refused(fn, *args):
        try:
            fn(*args)
            return 0
        except RuntimeError:
            return 1
    check("reordered: the cylinder's three faces in another order (plane, cylinder, plane): the same solid (valid, "
          "its volume), the faces in that order in the solid and in its STEP file read back; faces that are not "
          "the solid's own, each once, refused",
          [[CK.surface_kind(f) for f in CK.faces(turned)] == ["plane", "cylinder", "plane"],
           all(CK.is_same(a, b) for a, b in zip(CK.faces(turned), [f3[2], f3[0], f3[1]])), CK.is_valid(turned),
           CK.volume(turned) / (40.0 * np.pi), len(CK.shapes(turned, "SOLID")),
           [CK.surface_kind(f) for f in CK.faces(back3)] == ["plane", "cylinder", "plane"],
           refused(CK.reordered, cyl3, [f3[0], f3[0], f3[1]]), refused(CK.reordered, cyl3, f3[:2])],
          [1, 1, 1, 1, 1, 1, 1, 1], 1e-6)
    conv = CK.nurbs(CK.cylinder((0.0, 0.0, 0.0), (0.0, 0.0, 1.0), 2.0, 10.0))
    v_c, a_c = CK.mass_properties(conv)
    check("nurbs: the cylinder of radius 2, 10 long, its three faces B-splines (rational, exact), its volume and "
          "area kept (to the integration's 1e-5 on rational faces)",
          [[CK.surface_kind(f) for f in CK.faces(conv)] == ["bspline"] * 3, v_c / (40.0 * np.pi),
           a_c / (48.0 * np.pi)], [1, 1, 1], 1e-5)
    box6 = CK.box((0.0, 0.0, 0.0), (10.0, 20.0, 30.0))
    check("volume, centroid: the box 10 x 20 x 30, 6000 mm^3 about (5, 10, 15)",
          [CK.volume(box6), *CK.centroid(box6)], [6000.0, 5.0, 10.0, 15.0], 1e-6)
    open_box = CK.sew(cube_faces()[1:], 1.0e-6)                 # the cube without its bottom face
    loops = CK.free_wires(open_box, 1.0e-3)
    check("free_wires: the cube without its bottom has one free loop, the bottom's square at z 0",
          [len(loops), *CK.bounding_box(loops[0]).ravel()], [1, 0, 0, 0, 10, 10, 0], 1e-6)
    r, s2 = 2.0, np.sqrt(0.5)
    loop = CK.wire([CK.line_edge((0.0, r, 0.0), (5.0, r, 0.0)),          # anticlockwise seen from outside
                    CK.arc_edge((5.0, r, 0.0), (5.0, r * s2, r * s2), (5.0, 0.0, r)),
                    CK.line_edge((5.0, 0.0, r), (0.0, 0.0, r)),
                    CK.arc_edge((0.0, 0.0, r), (0.0, r * s2, r * s2), (0.0, r, 0.0))])
    patch = CK.cylinder_face((0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, -s2, -s2), r, loop)
    check("cylinder_face: a quarter of the cylinder of radius 2 about x, 5 long, bounded by two arcs and two "
          "lines: 5 pi mm^2, a valid 'cylinder' face",
          [CK.mass_properties(patch)[1], CK.is_valid(patch), CK.surface_kind(patch) == "cylinder"],
          [5.0 * np.pi, 1, 1], 1e-6)
    line = np.array([[x, 2.0 * x, 0.0] for x in np.linspace(0.0, 4.0, 5)])
    tan = np.array([1.0, 2.0, 0.0]) / np.sqrt(5.0)
    q, wq, kn, deg = CK.interpolate(line, tan, tan)
    ends = CK.edge_points(CK.bspline_edge(q, kn, deg), 2)
    check("interpolate: the cubic through five points on y = 2x (its end tangents along it): poles on the line, "
          "weights 1, clamped knots, its ends the first and last points",
          [*(q[:, 1] - 2.0 * q[:, 0]), *(wq - 1.0), kn[3] - kn[0], kn[-1] - kn[-4], deg, *ends.ravel()],
          [0.0] * (2 * len(q)) + [0.0, 0.0, 3, 0, 0, 0, 4, 8, 0], 1e-9)
    quarter = np.array([[[x, r * cy, r * cz] for x in (0.0, 5.0)] for cy, cz in ((1, 0), (1, 1), (0, 1))])
    k1, k2 = np.array([0.0, 0.0, 1.0, 1.0]), np.array([0.0, 0.0, 0.0, 1.0, 1.0, 1.0])
    srf = CK.bspline_surface(quarter, k1, k2, 1, 2, weights=[[1.0, 1.0], [s2, s2], [1.0, 1.0]])
    mid = CK.surface_points(srf, [0.5, 0.2], [0.5, 0.7])
    check("bspline_surface with weights: the rational quarter cylinder (radius 2, 5 long), its points on the "
          "radius, its area 5 pi mm^2", [*np.hypot(mid[:, 1], mid[:, 2]), mid[0, 0],
                                         CK.mass_properties(CK.natural_face(srf))[1]],
          [r, r, 2.5, 5.0 * np.pi], 1e-9)
    verts, tris = CK.tessellate(cube, 0.5, 0.5)
    normals = np.cross(verts[tris[:, 1]] - verts[tris[:, 0]], verts[tris[:, 2]] - verts[tris[:, 0]])
    outward = np.einsum("ij,ij->i", normals, verts[tris].mean(axis=1) - 5.0) > 0.0
    check("tessellate: the cube's triangles, every one facing outward", [len(tris) >= 12, outward.all()], [1, 1], 0)


def test_sections():
    print(f"\nthe cuts and the sampling (10 Dec 2026: From CAD on the kernel)")
    b = CK.box((0.0, 0.0, 0.0), (2.0, 3.0, 4.0))
    cut = CK.plane_section(b, (0.0, 0.0, 1.0), (0.0, 0.0, 1.0))
    pts = np.vstack([CK.edge_points(e, 7) for e in cut])
    tilted = CK.plane_section(b, (1.0, 1.5, 2.0), (1.0, 0.0, 1.0) / np.sqrt(2.0))
    tp = np.vstack([CK.edge_points(e, 7) for e in tilted])
    check("plane_section: the box 2 x 3 x 4 cut at z 1, four edges on z 1 round the 2 x 3 rectangle; a plane "
          "that misses it, no edge; a tilted plane through its centre, its points on the plane",
          [len(cut), np.abs(pts[:, 2] - 1.0).max(), *pts.min(axis=0)[:2], *pts.max(axis=0)[:2],
           len(CK.plane_section(b, (0.0, 0.0, 9.0), (0.0, 0.0, 1.0))),
           np.abs((tp - (1.0, 1.5, 2.0)) @ (1.0, 0.0, 1.0)).max()], [4, 0, 0, 0, 2, 3, 0, 0], 1e-9)
    c = CK.box((-1.0, -1.0, -1.0), (1.0, 1.0, 1.0))
    ring = CK.cylinder_section(c, (-2.0, 0.0, 0.0), (1.0, 0.0, 0.0), 0.5, 4.0)
    rp = np.vstack([CK.edge_points(e, 40) for e in ring])
    short = CK.cylinder_section(c, (-2.0, 0.0, 0.0), (1.0, 0.0, 0.0), 0.5, 1.5)
    check("cylinder_section: the cube of side 2 cut by the cylinder of radius 0.5 on x from x -2, 4 long: the "
          "two circles where it meets the cube's ends (x -1 and 1), points at radius 0.5; 1.5 long: the one at "
          "x -1", [len(ring), np.abs(np.hypot(rp[:, 1], rp[:, 2]) - 0.5).max(), *np.unique(np.round(rp[:, 0], 9)),
                   len(short)], [2, 0, -1, 1, 1], 1e-9)
    line = CK.line_edge((0.0, 0.0, 0.0), (3.0, 0.0, 0.0))
    arc = CK.arc_edge((2.0, 0.0, 0.0), (np.sqrt(2.0), np.sqrt(2.0), 0.0), (0.0, 2.0, 0.0))
    t0, t1 = CK.edge_range(arc)
    av = CK.edge_values(arc, np.linspace(t0, t1, 11))
    check("edge_range, edge_values: a straight edge 3 long (0 .. 3); the quarter circle of radius 2 (0 .. pi/2), "
          "its 11 points on the circle, its ends; one parameter alone",
          [*CK.edge_range(line), t0, t1, np.abs(np.hypot(av[:, 0], av[:, 1]) - 2.0).max(), *av[0], *av[-1],
           *CK.edge_values(line, 1.5)[0]],
          [0, 3, 0, np.pi / 2, 0, 2, 0, 0, 0, 2, 0, 1.5, 0, 0], 1e-12)
    on_arc = CK.edge_points(arc, 11, spacing="length")
    a_step = np.linalg.norm(np.diff(on_arc, axis=0), axis=1)
    curve = CK.bspline_edge(np.array([[0.0, 0.0, 0.0], [1.0, 3.0, 0.0], [2.0, -3.0, 0.0], [6.0, 0.0, 0.0]]),
                            np.array([0.0] * 4 + [1.0] * 4), 3)
    even = CK.edge_points(curve, 21, spacing="length")
    step = np.linalg.norm(np.diff(even, axis=0), axis=1)
    by_t = CK.edge_points(curve, 21)
    t_step = np.linalg.norm(np.diff(by_t, axis=0), axis=1)
    try:
        CK.edge_points(curve, 3, spacing="arc")
        refused = 0
    except ValueError:
        refused = 1
    check("edge_points evenly in arc length: on the quarter circle its 11 steps alike to 1e-9 of the length; on "
          "an S-shaped cubic 21 points (GCPnts_QuasiUniformAbscissa: the chords alike to 0.5 % of the length, "
          "evenly in the parameter 5 % apart), both ends; the default as before; another spacing refused",
          [(a_step.max() - a_step.min()) / a_step.sum(), (step.max() - step.min()) / step.sum() < 0.005,
           (t_step.max() - t_step.min()) / t_step.sum() > 0.05, *even[0], *even[-1],
           np.abs(by_t - CK.edge_values(curve, np.linspace(0, 1, 21))).max(), refused],
          [0, 1, 1, 0, 0, 0, 6, 0, 0, 0, 1], 1e-9)
    cyl = CK.cylinder((1.0, 0.0, 0.0), (1.0, 0.0, 0.0), 2.0, 10.0)
    side = next(f for f in CK.faces(cyl) if CK.surface_kind(f) == "cylinder")
    u0, u1, v0, v1 = CK.face_range(side)
    uu, vv = np.meshgrid(np.linspace(u0, u1, 5), np.linspace(v0, v1, 5), indexing="ij")
    fv = CK.face_values(side, uu.ravel(), vv.ravel())
    cap = next(f for f in CK.faces(cyl) if CK.surface_kind(f) == "plane")
    q = CK.face_values(cap, *zip(*[(a, b) for a, b in ((0.0, 0.0), (1.0, 0.0), (0.0, 1.0))]))
    n = np.cross(q[1] - q[0], q[2] - q[0])
    check("face_range, face_values: the cylinder of radius 2 from x 1, 10 long: its side over 0 .. 2 pi and its "
          "length, a 5 x 5 grid of points on it (radius 2, x 1 .. 11); an end's normal from three of its points, "
          "along x", [u1 - u0, v1 - v0, np.abs(np.hypot(fv[:, 1], fv[:, 2]) - 2.0).max(), fv[:, 0].min(),
                      fv[:, 0].max(), abs(n[0]) / np.linalg.norm(n)], [2.0 * np.pi, 10, 0, 1, 11, 1], 1e-12)


def main():
    print("cad_kernel self-check")
    test_seam()
    if not CK.available():
        print("\n       the kernel's functions skipped: no pythonocc-core or cadquery-ocp")
    else:
        with tempfile.TemporaryDirectory() as tmp:
            test_kernel(tmp)
            test_sections()
    print()
    if _FAILED:
        print(f"{len(_FAILED)} check(s) FAILED: " + ", ".join(_FAILED))
        raise SystemExit(1)
    print("all checks passed")


if __name__ == "__main__":
    sys.exit(main())
