"""
_xgeom_tool_test.py

Self-check for the design tool: the CAD loft (xcad_loft.py: one loft, and
two joined at a section, loft_split) and Save CAD's files, the rudder adapter
(xgeom_rudder.py: its tangent switches, the two lofts of a design not
tangent at H, and its reset to the file's values), temp_rudder_cad.py (sections of any number of points on the
original's layout, its two lofts) and, with --gui, the window itself
(xgeom_tool.py, Save CAD included).

    python _xgeom_tool_test.py          loft and adapter
    python _xgeom_tool_test.py --gui    also open the tool for a moment

The loft checks need pythonocc-core (or cadquery-ocp) and are skipped
without it; the adapter needs the extraction's outputs in outputs/ (the X_geom
repo) and is skipped without them.
"""

import copy
import json
import os
import re
import sys
import tempfile
import time

import numpy as np

import replica_funcs as RF
import xcad_loft as XL
import xgeom_files as XF

_FAILED = []
HERE = os.path.dirname(os.path.abspath(__file__))


def check(name, got, want, tol):
    got, want = np.asarray(got, float), np.asarray(want, float)
    err = float(np.abs(got - want).max()) if got.size else 0.0
    ok = err <= tol
    if not ok:
        _FAILED.append(name)
    print(f"  {'ok ' if ok else 'FAIL'}  {name:<62s} max error {err:.3e}   (tol {tol:.0e})")


def gap(a, b):
    """The largest difference between the numbers of two records (dicts, lists and tuples walked); inf where
    they differ in anything else (a name, a flag, a text)."""
    if isinstance(a, dict) and isinstance(b, dict):
        return max([gap(a[k], b[k]) for k in a] + [0.0]) if sorted(a) == sorted(b) else float("inf")
    if isinstance(a, (list, tuple)) and isinstance(b, (list, tuple)):
        return max([gap(x, y) for x, y in zip(a, b)] + [0.0]) if len(a) == len(b) else float("inf")
    if isinstance(a, bool) or isinstance(b, bool) or a is None or b is None or isinstance(a, str):
        return 0.0 if a is b or a == b else float("inf")
    try:
        return float(np.abs(np.asarray(a, float) - np.asarray(b, float)).max())
    except (TypeError, ValueError):
        return float("inf")


def file_shown(app):
    """The file the panel's File box names (its first line)."""
    for box in app.panel.winfo_children():
        if box.winfo_class() == "TLabelframe" and box.cget("text") == "File":
            return box.winfo_children()[0].cget("text")
    return None


CAP_RINGS = (0.15, 0.3, 0.5, 0.7, 0.85, 1.0)               # the round cap's loops: shares of a quarter turn


def cad_edge(shape, a, b, tol=1.0e-3):
    """The length (mm) of the solid's edge from point a to point b (either way), as OCCT measures it on the
    CAD (BRepGProp on the edge); None when no edge runs between them."""
    import importlib
    explorer, edge_kind = XL._occ("TopExp", "TopExp_Explorer"), XL._occ("TopAbs", "TopAbs_EDGE")
    as_edge = XL._topods("Edge")
    mod = importlib.import_module(f"{XL._PKG}.TopExp")
    topexp = getattr(mod, "topexp", None) or getattr(mod, "TopExp")
    first, last = XL._static(topexp, "FirstVertex"), XL._static(topexp, "LastVertex")
    pnt = XL._static(XL._occ("BRep", "BRep_Tool"), "Pnt")
    mod = importlib.import_module(f"{XL._PKG}.BRepGProp")
    linear = XL._static(getattr(mod, "brepgprop", None) or getattr(mod, "BRepGProp"), "LinearProperties")
    props_of = XL._occ("GProp", "GProp_GProps")
    ex = explorer(shape, edge_kind)
    while ex.More():
        e = as_edge(ex.Current())
        ends = [np.array([p.X(), p.Y(), p.Z()]) for p in (pnt(first(e)), pnt(last(e)))]
        if min(max(np.linalg.norm(ends[0] - p), np.linalg.norm(ends[1] - q)) for p, q in ((a, b), (b, a))) < tol:
            props = props_of()
            linear(e, props)
            return float(props.Mass())
        ex.Next()
    return None


def wing_loops(n=40, tilt=True, cap="round"):
    """A tapered wing in the XCAD frame (x chordwise, y thickness, z height),
    mm: n horizontal loops from z = 0 to 100, then (tilt) a tilted loop and a
    cap over it, each 200 points starting at the LE; and the section areas.
    cap "round": six loops of a cap with half an ellipse as its cross
    profile, 2 % of the chord tall at mid-chord and falling to nothing at
    the two ends, where every loop runs into the tilted loop's LE and TE
    points (as the extraction's cap loops do); the last is the crest line.
    cap "lid": one thin loop above the tilted one, its LE and TE points over
    the tilted loop's, not in them."""
    loops, areas, zs = [], [], np.linspace(0.0, 100.0, n)
    for z in zs:
        c = 150.0 - 0.4 * z
        xy = RF.rounded_section(0.2177, 0.30, 0.0734, 0.1235, 0.004, chord=c, chord_type="actual", num_pts=200)
        i_le = 99
        loop2 = np.vstack([xy[:i_le + 1][::-1], xy[i_le:][::-1][1:]])            # LE, +y side, TE, back
        loops.append(np.column_stack((0.05 * z + loop2[:, 0], -loop2[:, 1], np.full(200, z))))
        x, y = xy[:, 0], xy[:, 1]
        areas.append(0.5 * abs(np.dot(x, np.roll(y, 1)) - np.dot(y, np.roll(x, 1))))
    if tilt:
        top = loops[-1].copy()
        top[:, 2] += 0.5 + 0.04 * (top[:, 0] - top[0, 0])                        # tilted, rising to the TE
        loops.append(top)
        if cap == "lid":
            lid = top.copy()
            lid[:, 1] *= 0.3                                                      # a thin loop above it
            lid[:, 2] += 1.0 + 0.01 * (lid[:, 0] - lid[0, 0])
            loops.append(lid)
        else:
            s = (top[:, 0] - top[0, 0]) / (top[99, 0] - top[0, 0])
            height = 0.02 * (top[99, 0] - top[0, 0]) * np.sqrt(np.clip(4.0 * s * (1.0 - s), 0.0, None))
            for f in CAP_RINGS:
                ring = top.copy()
                ring[:, 1] *= np.cos(0.5 * np.pi * f) if f < 1.0 else 0.0
                ring[:, 2] += height * np.sin(0.5 * np.pi * f)
                loops.append(ring)
    return loops, np.array(areas), zs


def test_loft():
    print("\nCAD loft (xcad_loft.py)")
    loops, areas, zs = wing_loops(tilt=False)
    fit = XL._SectionFitter(200, 40)
    err = max(fit.wire(lp)[1] for lp in loops) if XL.occ_available() else None
    a, _ = XL._basis(100, 40)
    pts = np.column_stack((np.linspace(0, 1, 100)**3, np.linspace(0, 1, 100)**2, np.linspace(0, 1, 100)))
    check("section fit: a cubic is reproduced, ends held", np.abs(a @ XL._fit_poles(pts, a) - pts).max(), 0.0, 1e-12)
    if not XL.occ_available():
        print("       skipped: no pythonocc-core or cadquery-ocp here")
        return
    check("section curves within 20 um of the loops' points", err < 0.02, 1, 0)
    res = XL.loft_loops(loops)
    vol_ref = float(np.sum(0.5 * (areas[1:] + areas[:-1]) * np.diff(zs)))
    print(f"       {res.n_smooth} loops smooth, {res.seconds:.1f} s, volume {res.volume:.1f} mm^3 "
          f"(trapezoid rule {vol_ref:.1f})")
    check("horizontal loops: a valid closed solid", [res.valid, res.free_edges, res.n_ruled], [1, 0, 0], 0)
    check("its volume matches the sections' (relative)", abs(res.volume / vol_ref - 1.0), 0.0, 5e-4)
    loops2, _, _ = wing_loops(tilt=True)
    res2 = XL.loft_loops(loops2)
    check("with a tilted loop and a round cap of 6 loops over it: valid, closed; the five patches and the "
          "root, 6 faces", [res2.valid, res2.free_edges, res2.n_ruled, res2.volume > res.volume,
                            XL.count_faces(res2.shape)], [1, 0, 1 + len(CAP_RINGS), 1, 6], 0)
    res2h = XL.loft_loops(loops2, half=True)
    check("its half body: valid, closed, 6 faces, half the volume",
          [res2h.valid, res2h.free_edges, XL.count_faces(res2h.shape), res2h.volume / res2.volume], [1, 0, 6, 0.5],
          1e-4)
    r_te = 0.004 * 150.0                                   # the TE's round at the root: radius 0.6 mm
    arc = r_te * (0.5 * np.pi - np.radians(10.0))          # from the TE to about where it meets the flank
    cor = res2.corners
    cad = [cad_edge(res2.shape, cor["ur_a"], cor["ur_b"]), cad_edge(res2.shape, cor["ul_a"], cor["ul_b"])]
    print(f"       the tip patch's LE and TE edges {res2.tip_edges[0]:.4f} and {res2.tip_edges[1]:.4f} mm (the CAD's "
          f"{cad[0]:.4f} and {cad[1]:.4f}); the strips {res2.strips[0]:.3f} and {res2.strips[1]:.3f} mm, "
          f"{len(res2.strip_knots) - 4} poles across")
    check("the LE strip as wide as half the LE's rounding (about 2 % of the chord); the TE strip wider than the "
          "TE's round (its arc to the flank), until the tip patch's TE edge is as long as its LE edge (to "
          "EDGE_RTOL; the CAD's two edges measured by OCCT the same); the note says so",
          [res2.te_round, res2.strips[1] > 2.0 * arc, 0.01 * 150.0 < res2.strips[0] < 0.04 * 150.0,
           abs(res2.tip_edges[1] / res2.tip_edges[0] - 1.0) < XL.EDGE_RTOL, abs(cad[1] / cad[0] - 1.0) < 2e-3,
           abs(cad[0] / res2.tip_edges[0] - 1.0) < 1e-3, "as long as its LE edge" in res2.notes[0]],
          [0, 1, 1, 1, 1, 1, 1], 0)
    check("no cap (a flat top): its TE edge as long as its LE edge too, so the TE strip as wide as the LE strip",
          [abs(res.tip_edges[1] / res.tip_edges[0] - 1.0) < XL.EDGE_RTOL,
           abs(res.strips[1] / res.strips[0] - 1.0) < 0.01, "flat top's TE edge" in res.notes[0]], [1, 1, 1], 0)
    levels = [XL._SmoothLoop(lp, 99) for lp in loops2[:res2.n_smooth]]
    plain = XL._refined_knots(40, "strip")
    ring0 = XL._strip_knots(levels, res2.strips[0], res2.strips[1], plain, cap=len(plain) - 4)[1]
    k_ref, ring1 = XL._strip_knots(levels, res2.strips[0], res2.strips[1], plain)
    print(f"       the strips' rows on the plain knots within {ring0:.3f} deg of the sections' curves, on the "
          f"refined ones ({len(k_ref) - 4} poles) {ring1:.3f} deg")
    check("the TE's round inside the wider TE strip: fitted across on the plain knots, the rows turn off the "
          "sections' curves by more than STRIP_ANGLE about the round's ends; on the knots refined there (as the "
          "loft's are, mirrored about the middle) within it",
          [ring0 > XL.STRIP_ANGLE, ring1 <= XL.STRIP_ANGLE, len(k_ref) > len(plain),
           len(res2.strip_knots) > len(plain), np.abs(k_ref[::-1] - (1.0 - k_ref)).max() < 1e-12], [1, 1, 1, 1, 1], 0)
    k2 = res2.n_smooth                                     # the rim: the tilted loop
    top_le, top_te, cor = loops2[k2][0], loops2[k2][99], res2.corners
    run = [0.5 * (abs(cor[a][0] - top[0]) + abs(cor[b][0] - top[0]))
           for a, b, top in (("ur_a", "ur_b", top_le), ("ul_a", "ul_b", top_te))]
    check("the tip patch's corners sit on the strip lines under the tip: under the tops of the LE and TE lines "
          f"by TIP_DROP ({XL.TIP_DROP:g}) times their distance from them along the chord (the diagonals' slope), "
          "the same on both sides",
          [res2.drops[0] / run[0], res2.drops[1] / run[1], top_le[2] - cor["ur_a"][2] - res2.drops[0],
           cor["ur_a"][2] - cor["ur_b"][2], cor["ul_a"][2] - cor["ul_b"][2]], [XL.TIP_DROP, XL.TIP_DROP, 0, 0, 0],
          1e-6)
    pair = XL.loft_loops(loops2, tip_drop=(2.0, 1.5))
    run = [0.5 * (abs(pair.corners[a][0] - top[0]) + abs(pair.corners[b][0] - top[0]))
           for a, b, top in (("ur_a", "ur_b", top_le), ("ul_a", "ul_b", top_te))]
    check("tip_drop sets the slope, a pair one for each end: valid, 6 faces",
          [pair.valid, XL.count_faces(pair.shape), pair.drops[0] / run[0], pair.drops[1] / run[1]],
          [1, 6, 2.0, 1.5], 1e-6)
    keep = XL.EDGE_TURN
    XL.EDGE_TURN = 0.0                                     # any turn counts: built again at TIP_DROP_SAFE
    try:
        flat = XL.loft_loops(loops2, tip_drop=(1.0, 0.5))
    finally:
        XL.EDGE_TURN = keep
    run = [0.5 * (abs(flat.corners[a][0] - top[0]) + abs(flat.corners[b][0] - top[0]))
           for a, b, top in (("ur_a", "ur_b", top_le), ("ul_a", "ul_b", top_te))]
    note = next(t for t in flat.notes if t.startswith("the tip patch within"))
    check("a slope under TIP_DROP_SAFE that turns the normal across the tip patch's edges by more than EDGE_TURN "
          "(here set to 0; this wing at 1.0/0.5 0.84 deg, at 1.5 0.53) is built again at TIP_DROP_SAFE and the "
          "smoother kept, the note says so; at the default the turn is under EDGE_TURN",
          [flat.valid, XL.count_faces(flat.shape), flat.drops[0] / run[0], flat.drops[1] / run[1],
           "built again at 1.5/1.5" in note, res2.tip_turn <= XL.EDGE_TURN],
          [1, 6, XL.TIP_DROP_SAFE, XL.TIP_DROP_SAFE, 1, 1], 1e-6)
    check("the tip patch lies within a ten-thousandth of the chord of the tip; no more than 150 poles each way",
          [res2.tip_error < 1.5e-4 * 150.0, max(res2.tip_poles) <= 150, min(res2.tip_poles) > 20], [1, 1, 1], 0)
    k4 = np.r_[[0.0] * 4, [0.5], [1.0] * 4]                # a 5 x 5 cubic patch: flat and square, sheared
    gu, gv = np.meshgrid(XL._greville(k4), XL._greville(k4))               # by 60 deg, and doubled back on
    square = np.dstack((gu, gv, 0.0 * gu))                                 # itself along u
    shear = np.dstack((gu + gv * np.cos(np.radians(60.0)), gv * np.sin(np.radians(60.0)), 0.0 * gu))
    fold = np.dstack((gu * (1.0 - gu) * 4.0, gv, 0.0 * gu))
    check("the angle between a patch's two families of lines (_lines_angle): 90 deg on a square patch, 60 on a "
          "sheared one, 0 where the lines cross (a fold); the tip patch does not fold, and the note says so",
          [XL._lines_angle(square, k4, k4), XL._lines_angle(shear, k4, k4), XL._lines_angle(fold, k4, k4),
           res2.tip_angle > 2.0, flat.tip_angle > 2.0, "no fold" in res2.notes[-1]], [90, 60, 0, 1, 1, 1], 1e-4)
    lid = XL.loft_loops(wing_loops(cap="lid")[0])
    check("a cap loop that ends over the tops of the LE and TE lines, not in them (a blade over each end): "
          "still a valid closed solid of 6 faces, and the result and its note say that the tip patch folds",
          [lid.valid, lid.free_edges, XL.count_faces(lid.shape), lid.tip_angle, "folds" in lid.notes[-1]],
          [1, 0, 6, 0, 1], 0)
    from scipy.interpolate import CubicSpline
    r_arc, s_pt = 0.3, 0.05                                # a wrap over a rounded cap: a wall 1 tall, a round
    th = np.linspace(0.0, 0.5 * np.pi, int(round(0.5 * np.pi * r_arc / s_pt)) + 1)[1:]   # of radius 0.3, a
    left = np.vstack((np.column_stack((0 * np.arange(0, 1, s_pt), -1.0 + 0 * np.arange(0, 1, s_pt), np.arange(0, 1, s_pt))),
                      np.column_stack((0 * th, -1.0 + r_arc * (1.0 - np.cos(th)), 1.0 + r_arc * np.sin(th)))))
    flat = np.column_stack((0 * np.arange(-1.0 + r_arc + s_pt, 1.0 - r_arc, s_pt), np.arange(-1.0 + r_arc + s_pt, 1.0 - r_arc, s_pt), 1.0 + r_arc + 0 * np.arange(-1.0 + r_arc + s_pt, 1.0 - r_arc, s_pt)))
    right = left[::-1] * np.array([1.0, -1.0, 1.0])
    q = np.vstack((left, flat, right))                     # flat top, the round and a wall down again
    s = XL._loop_arc(q)
    ends = ((1, np.array([0.0, 0.0, 1.0])), (1, np.array([0.0, 0.0, -1.0])))
    wrap = CubicSpline(s, q, axis=0, bc_type=ends)
    jump, top = XL._curvature_jumps(wrap, s)
    th2 = np.linspace(np.pi, 0.0, 61)                       # a half circle: no jump, its curvature 1
    q2 = np.column_stack((0 * th2, np.cos(th2), 1.0 + np.sin(th2)))
    s2 = XL._loop_arc(q2)
    dome = CubicSpline(s2, q2, axis=0, bc_type=((1, np.array([0.0, 0.0, 1.0])), (1, np.array([0.0, 0.0, -1.0]))))
    jump2, top2 = XL._curvature_jumps(dome, s2)
    check("_curvature_jumps: a wrap up a wall, round a 0.3 radius and over a flat top jumps (its largest "
          "curvature 1 / 0.3, plus the cubic's overshoot at the jump, under 25 %); a half circle does not "
          "(curvature 1)", [jump, 1.0 < top * r_arc < 1.25, jump2, top2], [1, 1, 0, 1], 0.05)
    length = XL.CAP_BLEND / top
    soft = XL._blended(wrap, length, ends)
    fine = np.linspace(0.0, s[-1], 2001)
    moved = np.linalg.norm(soft(fine) - wrap(fine), axis=1)
    mid = np.abs(fine - 0.5 * s[-1]) < 0.3                  # the middle of the flat top, far from the round

    def ramp(curve):
        """The loops' steps the curvature takes to rise from a tenth to nine tenths of its top, up the first
        round (the cubic through the points)."""
        d1, d2 = curve(s, 1), curve(s, 2)
        kap = np.linalg.norm(np.cross(d1, d2), axis=1) / np.linalg.norm(d1, axis=1) ** 3
        kap = kap[:len(s) // 2]
        return int(np.argmax(kap > 0.9 * kap.max()) - np.argmax(kap > 0.1 * kap.max()))

    check("_blended: the ends and their directions held, the middle of the flat top left alone, the round "
          "moved in by about its curvature x length^2 / 12 (two passes), and the curvature now climbs the "
          "round over two or more of the loops' steps, not one",
          [np.linalg.norm(soft(0.0) - q[0]), np.linalg.norm(soft(s[-1]) - q[-1]),
           np.linalg.norm(soft(0.0, 1) / np.linalg.norm(soft(0.0, 1)) - ends[0][1]), moved[mid].max() < 1e-7,
           0.6 < moved.max() / (top * length ** 2 / 12.0) < 1.4, ramp(wrap), ramp(soft) >= 2],
          [0, 0, 0, 1, 1, 1, 1], 1e-9)
    check("the test wing's cap and the note agree on whether it was blended; a blend moves it under 0.05 mm",
          [("blended" in res2.notes[-1]) == (res2.tip_blend[1] > 0.0), res2.tip_blend[1] < 0.05], [1, 1], 0)
    one = XL.loft_loops(loops2, strip_frac=0.07)
    check("one fraction: the LE strip 0.07 of the root chord, the TE strip as wide as the tip patch's edges "
          "need, the note says so",
          [one.strips[0] - 0.07 * 150.0, one.te_round, one.strips[1] > 2.0 * arc,
           abs(one.tip_edges[1] / one.tip_edges[0] - 1.0) < XL.EDGE_RTOL, "as long as its LE edge" in one.notes[0]],
          [0, 0, 1, 1, 1], 1e-9)
    wide = XL.loft_loops(loops2, strip_frac=0.12)
    check("a wider LE strip: still valid, 6 faces; the TE strip widens with it, its edge as long",
          [wide.valid, XL.count_faces(wide.shape), wide.strips[0] - 0.12 * 150.0, wide.strips[1] > one.strips[1],
           abs(wide.tip_edges[1] / wide.tip_edges[0] - 1.0) < XL.EDGE_RTOL], [1, 6, 0, 1, 1], 1e-9)
    pair = XL.loft_loops(loops2, strip_frac=(0.07, 0.03))
    check("a strip width each for the LE and the TE is used as given (the TE edge then shorter): valid, 6 "
          "faces; no step found in the horizontal loops",
          [pair.valid, XL.count_faces(pair.shape), len(res.steps), pair.strips[1] - 0.03 * 150.0, pair.te_round,
           pair.tip_edges[1] < 0.9 * pair.tip_edges[0]], [1, 6, 0, 0, 0, 1], 1e-9)
    print(f"       with that 4.5 mm TE strip round a 0.6 mm TE: {pair.notes[-1]}")
    lo = XL._SmoothLoop(loops2[5], 99)
    st = np.array([0.0, 0.3 * lo.S, lo.s_te, 0.8 * lo.S, lo.S, lo.S + 2.0])
    poly = np.column_stack([np.interp(np.mod(st, lo.S), lo.s, lo.dense[:, c]) for c in range(3)])
    kap = lo.curvature([lo.s_te, lo.s_te - 0.3, 0.5 * lo.s_te])
    check("rows are sampled from the loop's smooth curve: on its dense polyline to its sag, the LE and the TE "
          "exactly; the TE round's curvature 1 / 0.6 mm, the flank's nearly none",
          [np.abs(lo.at(st) - poly).max() < 2e-3, np.abs(lo.at([0.0, lo.s_te]) - [loops2[5][0], loops2[5][99]]).max(),
           abs(kap[0] * 0.6 - 1.0) < 0.25, abs(kap[1] * 0.6 - 1.0) < 0.25, kap[2] < 0.05], [1, 0, 1, 1, 1], 1e-12)
    stepped = [lp.copy() for lp in loops]
    for lp in stepped[:15]:
        lp[:, 1] *= 1.01                                   # the loops below z = 36 a hundredth thicker: a step
    jump = 0.01 * float(np.abs(loops[14][:, 1]).max())
    low = XL.loft_loops(stepped, ease="below")
    both = XL.loft_loops(stepped)
    print(f"       a step of {jump:.3f} mm in the loops: found {low.steps[0][1]:.3f} mm above loop {low.steps[0][0]}, "
          f"eased over {low.steps[0][2]:.1f} mm below; from both sides over {both.steps[0][2]:.1f} and "
          f"{both.steps[0][3]:.1f} mm")
    check("a step between loops is found and eased out of the loops below it; the solid valid, 6 faces",
          [low.valid, XL.count_faces(low.shape), len(low.steps), low.steps[0][0], low.steps[0][2] > 5.0,
           low.steps[0][3], abs(low.steps[0][1] / jump - 1.0) < 0.5], [1, 6, 1, 15, 1, 0, 1], 0)
    check("eased from both sides by default: a band below and one above, the loops within the step of the patches",
          [both.valid, len(both.steps), both.steps[0][2] > 5.0, both.steps[0][3] > 5.0, both.v_error < jump],
          [1, 1, 1, 1, 1], 0)
    try:
        XL.loft_loops(loops2, strip_frac=0.5)
        overlapped = 0
    except ValueError:
        overlapped = 1
    check("strips too wide to fit are refused", overlapped, 1, 0)
    bent = [lp.copy() for lp in loops2]
    for lp in bent:
        lp[:, 1] -= 0.4 * np.sin(np.pi * np.clip(lp[:, 0] / 150.0, 0, 1))      # cambered: not symmetric
    try:
        XL.loft_loops(bent, half=True)
        refused_half = 0
    except ValueError:
        refused_half = 1
    check("a cambered set of loops is refused a half body", refused_half, 1, 0)
    j = 20                                                 # the loops below loop 20 swept back: a kink there
    kinked = [lp + np.column_stack((np.where(lp[:, 2] < zs[j], 0.3 * (zs[j] - lp[:, 2]), 0.0),
                                    np.zeros(len(lp)), np.zeros(len(lp)))) for lp in loops2]
    one_k, two = XL.loft_loops(kinked), XL.loft_split(kinked, j)
    two_h = XL.loft_split(kinked, j, half=True)
    print(f"       a kink in the LE line at loop {j + 1}: one loft {one_k.v_error:.3g} mm off the loops, two "
          f"lofts {two.v_error:.2g} mm (the tip patch {two.tip_error:.2g} mm of that), {two.seconds:.1f} s")
    check("a kink at a section (the part below swept back): two lofts joined there (loft_split) follow it, one "
          "loft smooths it over; one valid solid, the seams' strips the whole stack's (the TE strip as the upper "
          "loft's tip patch needs, the one loft's to EDGE_RTOL), nine patches and the root; its half body 9 "
          "faces, half the volume",
          [two.valid, two.free_edges, two.faces, two.joint, two.v_error < 0.005, one_k.v_error > 0.02,
           two.strips[0] - one_k.strips[0], abs(two.strips[1] / one_k.strips[1] - 1.0) < XL.EDGE_RTOL,
           abs(two.tip_edges[1] / two.tip_edges[0] - 1.0) < XL.EDGE_RTOL, abs(two.volume / one_k.volume - 1.0),
           two_h.valid, two_h.faces, two_h.volume / two.volume],
          [1, 0, 10, j + 1, 1, 1, 0, 1, 1, 0, 1, 9, 0.5], 1e-4)
    refused = []
    for bad in ((kinked, 0), (kinked, len(kinked) - 1), (kinked, len(kinked) - 3)):
        try:
            XL.loft_split(*bad)
            refused.append(0)
        except ValueError:
            refused.append(1)
    check("loft_split refuses a joint at the first or the last loop, or among the cap's loops", refused, [1, 1, 1], 0)
    v, t = XL.tessellate(res2.shape, 0.5, 0.5)
    check("tessellation: triangles index the vertices", [len(t) > 500, t.min() >= 0, t.max() < len(v)], [1, 1, 1], 0)
    with tempfile.TemporaryDirectory() as tmp:
        step = XL.write_step(res2.shape, os.path.join(tmp, "wing.step"))
        back = XL.read_step(step)
        check("STEP written and read back: the same volume", XL.mass_properties(back)[0], res2.volume, 1e-5 * res2.volume)
        igs, stp, own = (os.path.join(tmp, n) for n in ("saved.igs", "saved.stp", "own.iges"))
        how = [XL.save_cad(step, igs), XL.save_cad(step, stp), XL.save_cad(step, own, iges=igs)]
        back_i = XL.read_iges(igs)
        try:
            XL.save_cad(step, os.path.join(tmp, "saved.txt"))
            txt = 0
        except ValueError:
            txt = 1
        check("save_cad: IGES converted from the STEP (its 6 faces, their area), STEP copied, a build's own IGES "
              "copied, .txt refused", [how[0].startswith("IGES converted"), XL.count_faces(back_i),
                                       XL.mass_properties(back_i)[1] / XL.mass_properties(back)[1] - 1.0,
                                       open(stp, "rb").read() == open(step, "rb").read(),
                                       open(own, "rb").read() == open(igs, "rb").read(), txt],
              [1, 6, 0, 1, 1, 1], 1e-6)


def test_adapter():
    print("\nrudder adapter (xgeom_rudder.py)")
    need = ["outputs/corner_points.dat", "outputs/thickness_params_H80_info.dat",
            "outputs/sections_xcad_with_cap_y0_y200_m.dat", "outputs/sections_stack_y0_y200_raw_mm.dat"]
    missing = [p for p in need if not os.path.exists(os.path.join(HERE, p))]
    if missing:
        print("       skipped, not here: " + ", ".join(missing))
        return
    cwd = os.getcwd()
    os.chdir(HERE)
    try:
        import rudder_modify as RM
        import xgeom_rudder as XR
        ad = XR.RudderAdapter()
        check("starts from the original below H (no problems), P1x held",
              [len(ad.preview()["problems"]), ad.n_free("P1x")[0], ad.n_free("P2x")[0]], [0, 0, 4], 0)

        def off_original(lp):                                # a loop of the 3D view against the original there
            x_le, xy = RM.original_section_at(ad.stack, lp[0, 1])
            return np.abs(lp - RM.xcad_loop(xy, x_le, lp[0, 1])).max()

        sk0 = ad.skeleton()
        model = RM.modified_sections(ad.design, ad.orig, 50)
        check("as it starts the sections drawn (and written) are the extracted ones, not the model's fit of "
              "them, 0.1 to 0.2 mm away (mm)",
              [max(off_original(lp) for lp in sk0["modified"] + sk0["cut"]) < 1e-4,
               0.1 < max(off_original(sec.loop()) for sec in model) < 0.2,
               max(off_original(sec.loop()) for sec in ad.preview()["sections"]) < 1e-4], [1, 1, 1], 0)
        v = ad.set("LE.dx3", -500.0)
        check("a value is clamped into its bounds", v, ad.bounds("LE.dx3")[0], 0.0)
        ad.set("LE.dx3", -20.0)
        check("the LE root moves 20 mm forward", ad.design.curve("LE")([1.0])[0, 1], -20.0, 1e-9)
        ad.set_order("P2z", 5)
        rows = [r.name for r in ad.curve_rows("P2z") if r.kind == "var"]
        check("6 control points: d1 .. d4 and the values of C2 .. C5 (C1 on the tangent)",
              [len(rows), rows[0] == "P2z.d1", rows[-1] == "P2z.v5"], [8, 1, 1], 0)
        ad.set_tangent("P2z", False)
        check("off the tangent frees the value of C1", "P2z.v1" in [r.name for r in ad.curve_rows("P2z") if r.kind == "var"],
              1, 0)
        secs0 = RM.modified_sections(ad.design, ad.orig, 30)
        ad.set_tangent_all(False)
        names_off, state_off = set(ad.values), ad.tangent_state()
        secs1 = RM.modified_sections(ad.design, ad.orig, 30)
        ad.set_tangent("LE", True)
        state_mixed = ad.tangent_state()
        ad.set_tangent_all(True)
        H0 = ad.design.H
        on_tangent = max(abs(ad.design.curves[c].v[1] - RM._pins(ad.orig, c, ad.design.curves[c].s, H0, "G1")[1])
                         for c in ad.names)
        check("tangent at H for every curve (set_tangent_all): off frees every C1 where it was (the sections as "
              "before), one curve back on makes it mixed, on puts every C1 back on the original's tangent",
              [state_off == "none", all(f"{c}.{'dx' if c == 'LE' else 'v'}1" in names_off for c in ad.names),
               max(np.abs(a.selig - b.selig).max() for a, b in zip(secs0, secs1)), state_mixed == "mixed",
               ad.tangent_state() == "all", on_tangent], [1, 1, 0, 1, 1, 0], 1e-12)
        ad.set("P2z.v5", 0.085)
        ad.set_bounds("H", 40.0, 150.0)
        ad.set("H", 150.0)
        sk = ad.skeleton()
        tip = [lp for lp in sk["unchanged"] if np.ptp(lp[:, 1]) > 1e-9]
        n_top = sum(1 for lp in ad.loops0 if np.ptp(lp[:, 1]) > 1e-9)
        check("H bounds 40 .. 150: H = 150 builds; the 3D view keeps the tip section and every cap loop",
              [len(ad.preview()["problems"]), ad.get("H"), len(tip), n_top > 1], [0, 150.0, n_top, 1], 1e-9)
        check("the changed design still meets the extracted section at H (no step), its root 20 mm forward (mm)",
              [off_original(sk["cut"][0]) < 1e-4, sk["modified"][0][0, 0] - sk0["modified"][0][0, 0]], [1, -20.0],
              1e-9)
        try:
            ad.set_bounds("H", 40.0, 250.0)
            refused = False
        except ValueError:
            refused = True
        check("an H bound above the top horizontal section is refused", [refused, ad.bounds("H")[1]], [1, 150.0], 0)
        check("3D view: 49 modified sections + the cut at H, 70 .. 200 loops in all",
              [len(sk["modified"]), len(sk["cut"]), 70 <= sum(len(v) for v in sk.values()) <= 200], [49, 1, 1], 0)
        secs_before = RM.modified_sections(ad.design, ad.orig, 30)
        err = ad.set_degree(5)
        secs_after = RM.modified_sections(ad.design, ad.orig, 30)
        check("a section control point added: P4 x and z curves, the sections as before (mm)",
              [len(ad.names), "P4z" in ad.names, max(np.abs(a.selig - b.selig).max() for a, b in zip(secs_before,
                                                                                                  secs_after))],
              [9, 1, 0], 1e-9)
        print(f"       degree 4 -> 5 carried the design over, largest refit change {err:.1e}")
        ad.set_free("P3x.v2", False)
        n_free, n_all = ad.n_free()
        with tempfile.TemporaryDirectory() as tmp:
            ad.out_dir = tmp
            res = ad.build_xcad("t", plot=False, cad=XL.occ_available())
            check("XCAD: the case files are written (no thickness format: P2z moved off P1z)",
                  [os.path.exists(p) for p in res["case"]["paths"].values()] + ["params" in res["case"]["paths"]],
                  [1] * len(res["case"]["paths"]) + [0], 0)
            if XL.occ_available():
                lr = res["loft"]
                print(f"       solid: volume {lr.volume:.1f} mm^3, {lr.seconds:.1f} s, {lr.faces} faces")
                print(f"       the strips {lr.strips[0]:.3f} and {lr.strips[1]:.3f} mm, {len(lr.strip_knots) - 4} "
                      f"poles across; the tip patch's edges {lr.tip_edges[0]:.3f} and {lr.tip_edges[1]:.3f} mm")
                check("XCAD: a valid closed solid and its STEP file; the rudder's 6 patches (the LE and TE "
                      "strips, the central panels, the tip, the root); no step at H for the loft to ease; "
                      "the TE strip wider than the 0.75 mm round (2 to 5 mm to each side), as the tip "
                      "patch's TE edge needs to be as long as its LE edge; the tip patch's corners under the tip "
                      "on the strip lines; the cap's 0.7 mm edge rounding blended over 0.2 to 0.4 mm, which "
                      "moved the cap by 0.005 to 0.03 mm",
                      [lr.valid, lr.free_edges, os.path.exists(res["step"]), lr.faces, len(lr.steps), lr.te_round,
                       2.0 < lr.strips[1] < 5.0, abs(lr.tip_edges[1] / lr.tip_edges[0] - 1.0) < XL.EDGE_RTOL,
                       lr.drops[0] > 0.0, lr.drops[1] > 0.0, lr.tip_angle > 5.0,
                       0.2 < lr.tip_blend[0] < 0.4, 0.005 < lr.tip_blend[1] < 0.03],
                      [1, 0, 1, 6, 0, 0, 1, 1, 1, 1, 1, 1, 1], 0)
                hres = ad.build_xcad("th", plot=False, cad=True, half=True)
                hlr = hres["loft"]
                check("XCAD half body: valid, 6 faces, half the volume",
                      [hlr.valid, hlr.half, hlr.faces, hlr.volume / lr.volume], [1, 1, 6, 0.5], 2e-3)
                keep = (ad.design.copy(), dict(ad.join))
                ad.set_tangent_all(False)                     # every curve free at H; two of them turn there
                ad.set("P2z.v1", ad.get("P2z.v1") + 0.01)
                ad.set("LE.dx1", ad.get("LE.dx1") - 5.0)
                out2 = ad.build_task("tk")()
                klr = out2["loft"]
                print(f"       not tangent at H: two lofts, {klr.faces} faces, {klr.seconds:.1f} s, the walls within "
                      f"{max(float(t.split('the rows within ')[1].split(' mm')[0]) for t in klr.notes if 'the rows within' in t):.2g} "
                      f"mm of the loops' rows")
                check("XCAD with the curves not tangent at H (C1 of the LE and of P2z moved off the tangent): two "
                      "lofts joined at the H section (loop 50): one valid closed solid, nine patches and the root, "
                      "no step taken out of the loops, the patches on them; the status line says so",
                      [klr.valid, klr.free_edges, klr.faces, klr.joint, len(klr.steps), klr.v_error < 0.01,
                       "not tangent at H" in out2["message"], out2["error"]], [1, 0, 10, 50, 0, 1, 1, 0], 0)
                hk = ad.build_xcad("tkh", plot=False, cad=True, half=True)["loft"]
                check("... its half body: valid, 9 faces, half the volume",
                      [hk.valid, hk.half, hk.faces, hk.volume / klr.volume], [1, 1, 9, 0.5], 2e-3)
                ad.set_bounds("H", 40.0, ad.settings["z_top"])
                ad.set("H", 196.0)                            # above the tip patch's corners (about 190 mm)
                try:
                    ad.build_xcad("tt", plot=False, cad=True)
                    near = ""
                except ValueError as exc:
                    near = str(exc)
                check("... with H among the tip patch's rows (196 mm): refused, saying why and what to do",
                      ["too close to the tip" in near, "tick tangent at H" in near], [1, 1], 0)
                ad.design, ad.join = keep
                ad._rebuild()
                ad.set_bounds("H", 40.0, 150.0)
            before = dict(ad.values)
            ad2 = XR.RudderAdapter()
            ad2.load_params(res["case"]["paths"]["component"])
            check("the case's set-up (<case>.txt, a component file) read back: degree, values, free flags, H bounds",
                  [ad2.degree, max(abs(ad2.values[k] - before[k]) for k in before), ad2.is_free("P3x.v2"),
                   ad2.settings["h_min"], ad2.settings["h_max"], ad2.n_free()[0] == n_free,
                   os.path.basename(res["case"]["paths"]["component"]) == "t.txt"], [5, 0, 0, 40.0, 150.0, 1, 1],
                  1e-9)
            setup = ad.save_file(os.path.join(tmp, "setup.txt"))
            ld = RM.load_component(setup)
            space3, design3 = ld.space, ld.design
            check("Save set-up, then rudder_modify.load_component: the same free variables, values, bounds; "
                  "xgeom_files.load reads it by its kind (rudder_h)",
                  [space3.names == ad.free_space().names,
                   np.abs(space3.to_vector(design3) - ad.free_space().to_vector(ad.design)).max(),
                   np.abs(space3.bounds - ad.free_space().bounds).max(), XF.load(setup).kind == XF.MODIFIED],
                  [1, 0, 0, 1], 1e-9)
            with open(setup, "rb") as fh:
                first = fh.read()
            with open(ad.save_file(os.path.join(tmp, "setup_again.txt")), "rb") as fh:
                second = fh.read()
            with open(XR.RudderAdapter(params=setup).save_file(os.path.join(tmp, "setup_read.txt")), "rb") as fh:
                third = fh.read()
            check("an unchanged set-up saves to the same bytes but for its name (LF only, no time stamp), and so "
                  "does the set-up opened and saved again",
                  [second.replace(b"setup_again", b"setup") == first, third.replace(b"setup_read", b"setup") == first,
                   first.startswith(b"# XGeom component\n# kind          rudder_h\n"), b"\r" in first],
                  [1, 1, 1, 0], 0)
            space = ad2.free_space()
            check("the optimiser's space leaves the held slots out", ["P3x.v2" in space.names, len(space)],
                  [0, n_free], 0)
        check("every curve stays pinned to the original at H",
              max(abs(ad.design.curve(c)([0.0])[0, 1] - ad.orig.value(c, ad.design.H)[0]) for c in ad.names), 0.0,
              1e-12)
        check("strip_frac from modify_control: None (the strips as wide as their edges' rounding, the default), "
              "one fraction, or a pair (LE, TE) kept as a pair; tip_drop beside it",
              [XR._strip_frac(None) is None, XR._strip_frac(0.07), *XR._strip_frac((0.07, 0.05)),
               ad.settings["strip_frac"] is None, ad.settings["tip_drop"]], [1, 0.07, 0.07, 0.05, 1, XL.TIP_DROP], 0)
        thin = XR.RudderAdapter()
        thin.set("P1z.v3", 0.002)                            # a nose far thinner than the model's fit is off
        pv = thin.preview(skeleton=True)
        check("a section too thin to write as extracted + change is a problem (named), not a broken loop",
              [len(pv["problems"]), "too thin to write" in pv["problems"][0], len(pv["skeleton"]["modified"])],
              [1, 1, 0], 0)
    finally:
        os.chdir(cwd)


def test_span():
    print("\nthe full height (xgeom_rudder.set_span)")
    need = ["outputs/corner_points.dat", "outputs/thickness_params_H80_info.dat",
            "outputs/sections_xcad_with_cap_y0_y200_m.dat", "outputs/sections_stack_y0_y200_raw_mm.dat"]
    if any(not os.path.exists(os.path.join(HERE, p)) for p in need):
        print("       skipped, the extraction's outputs are not here")
        return
    cwd = os.getcwd()
    os.chdir(HERE)
    try:
        import rudder_modify as RM
        import xgeom_rudder as XR
        ad = XR.RudderAdapter()
        ad.set("LE.dx3", -10.0)
        span0, h0, (lo0, hi0), vals0 = ad.span, ad.design.H, ad.bounds("H"), dict(ad.values)
        secs0 = RM.modified_sections(ad.design, ad.orig, 20)
        r = ad.set_span(1.5 * span0)
        secs1 = RM.modified_sections(ad.design, ad.orig, 20)
        top = max(lp[:, 1].max() for v in ad.skeleton().values() for lp in v)
        check("full height x1.5: H and its bounds x1.5, the other variables kept, the sections x1.5 as high, "
              "the 3D loops to the new top",
              [r, ad.design.H / h0, ad.bounds("H")[0] / lo0, ad.bounds("H")[1] / hi0,
               max(abs(ad.values[n] - vals0[n]) for n in vals0 if n != "H"),
               max(abs(b.y - 1.5 * a.y) + np.abs(a.selig - b.selig).max() for a, b in zip(secs0, secs1)),
               top / (1.5 * span0), len(ad.preview()["problems"])], [1.5, 1.5, 1.5, 1.5, 0, 0, 1, 0], 1e-9)
        try:
            ad.set_span(0.1 * span0)
            refused = False
        except ValueError:
            refused = True
        with tempfile.TemporaryDirectory() as tmp:
            setup = ad.save_file(os.path.join(tmp, "s.txt"))
            ld = RM.load_component(setup)
            space, design = ld.space, ld.design
            ad2 = XR.RudderAdapter()
            ad2.load_params(setup)
            check("a full height of a tenth refused; the set-up keeps it: load_component and load_params",
                  [refused, space.orig.scale, design.H / h0, ad2.span / span0,
                   np.abs(space.to_vector(design) - ad.free_space().to_vector(ad.design)).max(),
                   max(abs(ad2.values[n] - ad.values[n]) for n in ad.values)], [1, 1.5, 1.5, 1.5, 0, 0], 1e-9)
            ad3 = XR.RudderAdapter()                               # an adapter that has moved on, every way
            ad3.set_degree(6)
            ad3.set_span(0.8 * span0)
            ad3.set_order("LE", 5)
            ad3.set("H", 0.9 * ad3.get("H"))
            ad3.set_bounds("LE.dx2", -3.0, 4.0)
            ad3.set_free("LE.dx3", False)
            ad3.settings.update(n_sections=7, half=True, te_radius_mm=0.5)
            ad3.load_params(setup)
            check("load_params at any time (another degree, height, order, value, bounds, free flag, settings): "
                  "the adapter as the one that saved the set-up",
                  [ad3.degree - ad.degree, ad3.span / ad.span, ad3.orders == ad.orders, ad3.join == ad.join,
                   sorted(ad3.values) == sorted(ad.values), max(abs(ad3.values[n] - ad.values[n]) for n in ad.values),
                   gap(ad3.meta, ad.meta), gap(ad3.settings, ad.settings),
                   ad3.file == os.path.abspath(setup), len(ad3.preview()["problems"])],
                  [0, 1, 1, 1, 1, 0, 0, 0, 1, 0], 1e-9)
            import modify_control as MC
            with open(setup) as fh:
                text = fh.read()
            saved = re.findall(r"(?m)^# (gap_mm|xcad_units) +(\S+)$", text)
            for name, body in (("old.txt", re.sub(r"(?m)^# (gap_mm|xcad_units) .*\n", "", text)),   # before 29 Nov
                               ("mine.txt", re.sub(r"(?m)^(# xcad_units +)\S+", r"\g<1>mm",
                                                   re.sub(r"(?m)^(# gap_mm +)\S+", r"\g<1>3", text)))):
                with open(os.path.join(tmp, name), "w", newline="\n") as fh:
                    fh.write(body)
            was_mc = (MC.settings.gap_mm, MC.settings.xcad_units)
            MC.settings.gap_mm, MC.settings.xcad_units = 5.0, "mm"            # modify_control.py edited
            try:
                a_old, a_mine = (XR.RudderAdapter(params=os.path.join(tmp, n)) for n in ("old.txt", "mine.txt"))
                fresh = XR.RudderAdapter()
            finally:
                MC.settings.gap_mm, MC.settings.xcad_units = was_mc
            ld_mine = RM.load_component(os.path.join(tmp, "mine.txt"))
            check("gap_mm and xcad_units in the set-up (29 Nov 2026): saved (none, m); a set-up's own taken by the "
                  "adapter and load_component (the gap as saved, at the set-up's full height, not stretched "
                  "again); one without them (from before) takes the defaults, not modify_control.py's (5 mm and "
                  "mm here), which only a rudder started without a set-up takes",
                  [saved == [("gap_mm", "none"), ("xcad_units", "m")], a_old.settings["gap_mm"] is None,
                   a_old.settings["xcad_units"] == "m", a_mine.settings["gap_mm"],
                   a_mine.settings["xcad_units"] == "mm", ld_mine.settings["gap_mm"],
                   ld_mine.settings["xcad_units"] == "mm", fresh.settings["gap_mm"],
                   fresh.settings["xcad_units"] == "mm"], [1, 1, 1, 3.0, 1, 3.0, 1, 5.0, 1], 0)
            ad3.set_degree(5)
            ad3.set_span(0.9 * span0)
            ad3.set_bounds("H", 50.0, 120.0)
            was = (ad3.orig, ad3.design, ad3.space, ad3.stack, ad3.loops0, ad3.settings, ad3.file)
            vals, meta, sets = dict(ad3.values), copy.deepcopy(ad3.meta), dict(ad3.settings)
            with open(setup) as fh:
                text = fh.read()
            broken = re.sub(r"(?m)^(# var +)LE\.dx3 ", r"\1LE.dx9 ",
                            re.sub(r"(?m)^(# sections +)\d+", r"\g<1>99", text))
            said = []                                              # the first: read as far as the variables
            for name, bad in (("bad.txt", broken), ("old_design_space.json", '{"geometry": "rudder", "space": {}}'),
                              ("wing.txt", text.replace("rudder_h", "wing", 1)),
                              ("notes.txt", "H = 60 mm, LE swept back")):
                with open(os.path.join(tmp, name), "w") as fh:
                    fh.write(bad)
                try:
                    ad3.load_params(os.path.join(tmp, name))
                    said.append("read")
                except ValueError as exc:
                    said.append(str(exc))
            check("a file that cannot be taken over (a set-up broken part way, an old JSON set-up, another "
                  "component's file, no component file) raises a ValueError that names it and says why, and leaves "
                  "the adapter as it was",
                  [broken != text and said[0].startswith("bad.txt could not be taken as a rudder set-up (ValueError"),
                   "LE.dx9" in said[0], "old_design_space.json: a JSON file, not a component file" in said[1],
                   "wing.txt" in said[2] and said[2] != "read", "notes.txt: not a component file" in said[3],
                   all(a is b for a, b in zip(was, (ad3.orig, ad3.design, ad3.space, ad3.stack, ad3.loops0,
                                                    ad3.settings, ad3.file))),
                   ad3.values == vals, ad3.meta == meta, ad3.settings == sets, ad3.span / (0.9 * span0)],
                  [1, 1, 1, 1, 1, 1, 1, 1, 1, 1], 1e-12)
        ad.set_span(span0)
        check("back to the extracted height: H and the stretch as before", [ad.design.H - h0, ad.orig.scale],
              [0, 1], 1e-9)
    finally:
        os.chdir(cwd)


def test_reset():
    print("\nreset: every variable back to the value the file gives (xgeom_rudder.reset, 9 Dec 2026)")
    need = ["outputs/corner_points.dat", "outputs/thickness_params_H80_info.dat",
            "outputs/sections_xcad_with_cap_y0_y200_m.dat", "outputs/sections_stack_y0_y200_raw_mm.dat"]
    if any(not os.path.exists(os.path.join(HERE, p)) for p in need):
        print("       skipped, the extraction's outputs are not here")
        return
    cwd = os.getcwd()
    os.chdir(HERE)
    try:
        import bezier_section as BS
        import rudder_modify as RM
        import xgeom_rudder as XR
        ad = XR.RudderAdapter()
        te = ad.settings["te_radius_mm"]

        def shape(a, n=41):
            return RM.curve_values(a.design, np.linspace(0.0, a.design.H, n), a.orig, te)

        def off(a, ref):
            now = shape(a)
            return max(float(np.abs(now[c] - ref[c]).max()) for c in ref)
        start, s0, h0 = dict(ad.values), shape(ad), ad.design.H
        ad.set("H", 60.0)
        ad.set("LE.dx3", -20.0)
        ad.set("P2z.v2", ad.get("P2z.v2") * 1.2)
        ad.set_bounds("LE.dx3", -50.0, -10.0)
        ad.set_free("LE.d1", False)
        said = ad.reset()
        check("values moved, bounds narrowed, a free flag off, then reset: every variable back where the rudder "
              "started (the original), the bounds and the flag kept, the variable now outside its bounds named",
              [max(abs(ad.values[n] - start[n]) for n in start), ad.bounds("LE.dx3") == (-50.0, -10.0),
               ad.is_free("LE.d1"), said.startswith("every variable back to the value it started with"),
               "outside the bounds as they are now: LE.dx3" in said, ad.outside() == ["LE.dx3"]],
              [0, 1, 0, 1, 1, 1], 1e-12)
        ad.set_order("LE", 5)                                # the forms changed since stay; the shape is the start's
        ad.set_tangent("P2z", False)
        ad.set("LE.dx2", -15.0)
        ad.set("P2z.v1", ad.get("P2z.v1") + 0.01)
        said = ad.reset()
        forms = [ad.order("LE"), ad.design.curves["P2z"].join == "G0", "P2z.v1" in ad.meta, off(ad, s0)]
        ad.set_degree(5)                                     # a section control point more
        ad.set("P3z.v2", ad.get("P3z.v2") * 1.3)
        ad.reset()
        now = RM.curve_values(ad.design, np.linspace(0.0, ad.design.H, 41), ad.orig, te)
        raised = BS.change_degree(BS.polygon_from_values(s0, 4), 5)
        deg = [ad.degree, float(np.abs(BS.polygon_from_values(now, 5) - raised).max())]
        ad.set_degree(4)
        ad.set_span(1.2 * ad.span)                           # stretched in height: H in proportion
        ad.set("LE.dx3", -40.0)
        ad.reset()
        tall = [ad.design.H / h0, ad.get("LE.dx3")]
        ad.set_span(ad.span / 1.2)
        ad.set_laws("P2z", "orig.P2z*orig.chord/chord", "2*orig.P2z*orig.chord/chord")
        ad.set("P2z.f2", 0.5)
        ad.reset()
        check("with the forms changed since (the LE's control points, a curve not tangent at H, a section control "
              "point more, the full height, a curve between laws) reset keeps each of them and gives the starting "
              "shape in it: the same curves along the height; the sections' polygons those of the start raised a "
              "degree; H 1.2 times as high; the fractions between the laws 0 (on the original)",
              forms + deg + tall + [ad.laws_of("P2z") is not None, max(abs(ad.get(n)) for n in ad.meta
                                                                       if n.startswith("P2z.f")), off(ad, s0)],
              [5, 1, 1, 0, 5, 0, 1.2, 0, 1, 0, 0], 1e-9)
        with tempfile.TemporaryDirectory() as tmp:
            mod = XR.RudderAdapter()
            mod.set("H", 70.0)
            mod.set("LE.dx3", -12.0)
            setup = mod.save_file(os.path.join(tmp, "moved.txt"))
            got = XR.RudderAdapter(params=setup)
            file_vals = dict(got.values)
            got.set("LE.dx3", -30.0)
            got.set("H", 50.0)
            said = got.reset()
            got.set("LE.dx2", -5.0)
            again = got.save_file(os.path.join(tmp, "saved_since.txt"))      # saving does not move the reset
            got.set("LE.dx2", -9.0)
            got.reset()
            check("a set-up loaded: reset goes back to its values (not the original's), also after the design was "
                  "saved under another name in between",
                  [max(abs(got.values[n] - file_vals[n]) for n in file_vals), got.get("LE.dx3"), got.get("H"),
                   said.startswith("every variable back to the value the file gives"), os.path.exists(again)],
                  [0, -12.0, 70.0, 1, 1], 1e-9)
    finally:
        os.chdir(cwd)


def find_button(widget, text):
    """The first button under a widget with this text (None when there is none)."""
    for w in widget.winfo_children():
        if w.winfo_class() == "TButton" and str(w.cget("text")) == text:
            return w
        hit = find_button(w, text)
        if hit is not None:
            return hit
    return None


def test_gui_reset():
    print("\nthe window: Reset in the File box")
    try:
        import tkinter as tk
        root = tk.Tk()
    except Exception as exc:                                   # no tkinter or no display
        print(f"       skipped: {exc}")
        return
    import xgeom_tool as XT
    cwd = os.getcwd()
    os.chdir(HERE)
    try:
        app = XT.App(root, "rudder")
        root.update()
        start = dict(app.ad.values)
        app.set_value("H", 60.0, None)
        app.curve.set("LE")
        app.on_curve()
        app.set_value("LE.dx3", -25.0, None)
        app.nctrl.set(6)                                     # the LE with 6 control points
        app.on_order()
        root.update()
        moved = max(abs(app.ad.values[n] - start[n]) for n in start if n in app.ad.values)
        rows = len(app.rows)
        btn = find_button(app.panel, "Reset")
        btn.invoke()
        app.update_views()
        said, colour = app.status.cget("text"), app.status.cget("background")
        root.update()
        check("Reset beside Load ...: the sliders back to their starting values (H, the LE), the LE's 6 control "
              "points kept and on the original again, the status bar says what was done",
              [btn is not None, moved >= 20.0, app.ad.get("H") - start["H"], app.ad.order("LE"), len(app.rows) == rows,
               max(abs(app.ad.get(n)) for n in app.ad.meta if n.startswith("LE.dx")),
               [r for r in app.rows if r.name == "H"][0].val.get() == f"{start['H']:.3f}",
               said.startswith("reset: every variable back to the value it started with; LE fitted to it again"),
               colour == XT.STATUS["ok"][0]], [1, 1, 0, 5, 1, 0, 1, 1, 1], 1e-9)
    finally:
        root.destroy()
        os.chdir(cwd)


def test_gui():
    print("\nthe window (xgeom_tool.py)")
    try:
        import tkinter as tk
        root = tk.Tk()
    except Exception as exc:                                   # no tkinter or no display
        print(f"       skipped: {exc}")
        return
    import xgeom_tool as XT
    cwd = os.getcwd()
    os.chdir(HERE)
    try:
        app = XT.App(root, "rudder")
        root.update()
        app.set_value("H", 60.0, None)
        app.update_views()
        root.update()
        app.curve.set("P3z")
        app.on_curve()
        app.npts.set(6)
        app.on_points()
        app.book.select(1)
        root.update()
        app.update_views()
        root.update()
        n3 = sum(len(c.get_segments()) for c in app.view3.col.values())
        check("the window follows a slider, a new section point, the 3D sections",
              [app.ad.get("H"), app.ad.degree, len(app.rows) > 3, 70 <= n3 <= 200], [60.0, 5, 1, 1], 1e-12)
        app.tangent_all.set(False)
        app.on_tangent_all()
        root.update()
        off = [app.ad.tangent_state(), app.tangent.get(), app.tangent_all.get(),
               "P3z.v1" in [r.name for r in app.rows]]
        app.tangent.set(True)                                      # the picked curve's own switch back on
        app.on_tangent()
        root.update()
        mixed = [app.ad.tangent_state(), app.tangent_all.get()]
        app.tangent_all.set(True)
        app.on_tangent_all()
        root.update()
        check("the Region box's tangent at H: off frees every curve's C1 (the picked curve's switch and rows show "
              "it), that curve's own switch back on leaves the box unticked (mixed), on ties every curve again",
              [off == ["none", False, False, True], mixed == ["mixed", False], app.ad.tangent_state() == "all",
               app.tangent.get(), app.tangent_all.get()], [1, 1, 1, 1, 1], 0)
        span0 = app.ad.span
        app.span_box.set("300")
        app.on_span()
        app.update_views()
        root.update()
        tops = max(s[:, 2].max() for c in app.view3.col.values() for s in c._segments3d)
        app.span_box.set("10")                                     # too low: refused, the box shows 300
        app.on_span()
        check("the full height box: 300 mm stretches the rudder (H 60 -> 60 x 300 / the extracted), 10 refused",
              [app.ad.span, app.ad.get("H") / (60.0 * 300.0 / span0), tops > 290.0, app.span_box.get() == "300.00",
               app.status.cget("background") == XT.STATUS["error"][0]], [300.0, 1, 1, 1, 1], 1e-9)
        ask_open, ask_save, out_dir = XT.filedialog.askopenfilename, XT.filedialog.asksaveasfilename, app.ad.out_dir
        with tempfile.TemporaryDirectory() as tmp:
            try:
                app.ad.out_dir = tmp
                none = file_shown(app)
                app.case.delete(0, "end")
                app.case.insert(0, "kept")
                setup, saves = os.path.join(tmp, "kept.txt"), []
                XT.filedialog.asksaveasfilename = lambda **kw: saves.append(kw) or setup
                app.on_save()
                root.update()
                named = file_shown(app)
                vals, meta, span = dict(app.ad.values), copy.deepcopy(app.ad.meta), app.ad.span
                app.npts.set(5)                                    # the design moved on: degree, height, H, half
                app.on_points()
                app.span_box.set("250")
                app.on_span()
                app.set_value("H", 0.8 * app.ad.get("H"), None)
                app.vhalf.set(True)
                app.on_half()
                app.case.delete(0, "end")
                app.case.insert(0, "other")
                moved = [app.ad.degree, app.ad.span, app.ad.settings["half"]]
                asked = []
                XT.filedialog.askopenfilename = lambda **kw: asked.append(kw) or setup
                app.on_load_params()
                app.update_views()                                 # the update it scheduled, now
                loaded = app.status.cget("text")
                root.update()
                check("Save set-up (the dialog opens on the output folder and the case), a changed design, then "
                      "Load ... in the File box: the design, the panel and the views as saved (the case name left "
                      "alone); the dialog opens on the set-up's folder; the status line says what was loaded",
                      [os.path.exists(setup), none.startswith("(no set-up file"),
                       named.endswith("kept.txt"), moved == [4, 250.0, True], app.ad.degree,
                       app.ad.span / span,
                       max(abs(app.ad.values[n] - vals[n]) for n in vals), gap(app.ad.meta, meta),
                       app.npts.get() == "6", app.span_box.get() == f"{span:.2f}", app.vhalf.get(),
                       app.case.get() == "other", file_shown(app) == named,
                       (saves[0]["initialdir"], saves[0]["initialfile"]) == (tmp, "kept.txt"),
                       asked[0]["initialdir"] == tmp, app.status.cget("background") == XT.STATUS["ok"][0],
                       loaded == f"loaded {setup}"],
                      [1, 1, 1, 1, 5, 1, 0, 0, 1, 1, 0, 1, 1, 1, 1, 1, 1], 1e-9)
                app.set_value("H", 0.9 * app.ad.get("H"), None)
                design, bad = app.ad.design, os.path.join(tmp, "other_design.json")
                with open(bad, "w") as fh:
                    json.dump({"H": 60.0, "curves": {}}, fh)       # a design JSON, not a set-up
                XT.filedialog.askopenfilename = lambda **kw: bad
                app.on_load_params()
                root.update()
                text = app.status.cget("text")
                XT.filedialog.askopenfilename = lambda **kw: ""    # the dialog cancelled
                app.on_load_params()
                check("Load ... of a file that is no set-up (a JSON file): said in red, the design as it was; a "
                      "cancelled dialog changes nothing",
                      [app.ad.design is design, "a JSON file, not a component file" in text,
                       app.status.cget("background") == XT.STATUS["error"][0],
                       file_shown(app) == named], [1, 1, 1, 1], 0)
            finally:
                XT.filedialog.askopenfilename, XT.filedialog.asksaveasfilename = ask_open, ask_save
                app.ad.out_dir = out_dir
        import xgeom_from_cad as FC
        import xgeom_rudder as XR
        with tempfile.TemporaryDirectory() as tmp:
            ad0 = XR.RudderAdapter(out_dir=tmp)
            ad0.set("LE.dx3", -7.0)
            fake = ad0.save_file(os.path.join(tmp, "fake.txt"))
            real, out_dir = FC.from_cad, app.ad.out_dir
            FC.from_cad = lambda kind, path, out, case, progress: {"kind": kind, "setup": fake, "file": tmp,
                                                                    "forms": {"LE": (2, 0.0)}, "report": ["LE: order 2"],
                                                                    "seconds": 0.0}
            XT.filedialog.askopenfilename = lambda **kw: os.path.join(tmp, "some.step")
            try:
                app.on_from_cad()
                wait_job(app, root)
                root.update()
                check("From CAD ... (the extraction stubbed): the job runs off the GUI thread, its set-up is loaded "
                      "into the panel when it ends (the value it holds, the File box naming it)",
                      [app.ad.get("LE.dx3"), app.ad.file == fake, file_shown(app).endswith("fake.txt"),
                       app.status.cget("background") == XT.STATUS["ok"][0]], [-7.0, 1, 1, 1], 1e-12)
            finally:
                FC.from_cad, app.ad.out_dir = real, out_dir
                XT.filedialog.askopenfilename = ask_open
        if not XL.occ_available():
            print("       Save CAD skipped: no pythonocc-core or cadquery-ocp here")
            return
        builds, ask, log = [], XT.filedialog.asksaveasfilename, XT.LOG
        real = app.ad.build_task
        app.ad.build_task = lambda case, **kw: builds.append(case) or real(case, **kw)
        with tempfile.TemporaryDirectory() as tmp:
            app.ad.out_dir = tmp                                   # the build's case files go here
            XT.LOG = os.path.join(tmp, "log.txt")
            picks = iter(os.path.join(tmp, n) for n in ("saved.step", "saved.igs", "changed"))
            XT.filedialog.asksaveasfilename = lambda **kw: next(picks)
            try:
                said = []
                for change in (False, False, True):
                    if change:
                        app.set_value("H", 0.9 * app.ad.get("H"), None)
                    app.save_btn.invoke()
                    busy = str(app.save_btn.cget("state"))
                    wait_job(app, root)
                    said.append(app.status.cget("text"))
                built = app.built["rudder"]["step"]
                faces = XL.count_faces(XL.read_iges(os.path.join(tmp, "saved.igs")))
                check("Save CAD: built first and saved (the build's STEP), then as IGES without a new build; a "
                      "change builds again (no extension: .step); the button off while it runs",
                      [len(builds), said[0].startswith("XCAD done") and "saved" in said[0],
                       said[1].startswith("Save CAD done"), faces, os.path.exists(os.path.join(tmp, "changed.step")),
                       open(os.path.join(tmp, "changed.step"), "rb").read() == open(built, "rb").read(),
                       busy == "disabled", app.status.cget("background") == XT.STATUS["ok"][0]],
                      [2, 1, 1, 6, 1, 1, 1, 1], 0)
            finally:
                XT.filedialog.asksaveasfilename, XT.LOG = ask, log
                app.ad.build_task = real
    finally:
        root.destroy()
        os.chdir(cwd)


def test_laws():
    print("\nbounding laws and the original as the lower bound (xgeom_rudder: set_laws, set_keep_inside; "
          "rudder_laws_setup.py)")
    need = ["outputs/corner_points.dat", "outputs/thickness_params_H80_info.dat",
            "outputs/sections_xcad_with_cap_y0_y200_m.dat", "outputs/sections_stack_y0_y200_raw_mm.dat"]
    missing = [p for p in need if not os.path.exists(os.path.join(HERE, p))]
    if missing:
        print("       skipped, not here: " + ", ".join(missing))
        return
    import rudder_laws_setup as RL
    import rudder_modify as RM
    import xgeom_rudder as XR
    cwd = os.getcwd()
    os.chdir(HERE)
    try:
        with tempfile.TemporaryDirectory() as tmp:
            ad = XR.RudderAdapter(out_dir=tmp)
            pv = ad.preview()
            ad.set_tangent_all(False)
            v = ad.get("P3z.v3")
            ad.set("P3z.v3", 0.9 * v)                             # P3 lower at the root: inside the original there
            warn = ad.preview()
            ad.set_keep_inside(False)
            off = ad.preview()
            ad.set_keep_inside(True, 5.0)
            wide = ad.preview()
            ad.set("P3z.v3", v)
            ad.set_keep_inside(True, XR.INSIDE_TOL)
            check("the original is the lower bound of the shape: kept inside by measure from the start (0.01 mm), "
                  "nothing to say of the original itself; a control point lowered is warned of, with how far and "
                  "where; not when switched off (no measure then) or inside a wider tolerance",
                  [ad.settings["keep_inside"], ad.settings["inside_tol_mm"], pv["inside"]["depth"],
                   len(pv["warnings"]), pv["bands"] == {}, 0.5 < warn["inside"]["depth"] < 2.0, warn["inside"]["y"],
                   sum("lies inside the original by up to" in w for w in warn["warnings"]), off["inside"] is None,
                   len(off["warnings"]), wide["inside"]["depth"] - warn["inside"]["depth"], len(wide["warnings"])],
                  [1, 0.01, 0, 0, 1, 1, 0.0, 1, 1, 0, 0, 0], 1e-12)

            RL.set_up(ad, 2.0, 2.0)                               # the rule of building on the original
            pv = ad.preview()
            rows = {c: [r.name for r in ad.curve_rows(c)] for c in ("P2z", "P1z", "P1x")}
            check("rudder_laws_setup: P2x, P2z, P3x, P3z between their laws (their rows the fractions f1 .., 0 .. 1), "
                  "P1z set by its law (no variables), 26 free variables; the original itself: every fraction 0, no "
                  "problem, no warning, enclosed",
                  [sorted(ad.laws) == ["P1z", "P2x", "P2z", "P3x", "P3z"],
                   ad.laws_of("P2z") == ("orig.P2z*orig.chord/chord", "2*orig.P2z*orig.chord/chord"),
                   rows["P2z"] == ["", "P2z.d1", "P2z.f1", "P2z.d2", "P2z.f2", "P2z.f3"], rows["P1z"] == [""],
                   rows["P1x"][-1] == "P1x.v3", ad.law_defined("P1z"), ad.n_free()[0], ad.tangent_state() == "none",
                   ad.bounds("P2z.f2") == (0.0, 1.0), max(abs(ad.get(n)) for n in ad.space.all_names if ".f" in n),
                   sorted(pv["bands"]) == ["P1z", "P2x", "P2z", "P3x", "P3z"], len(pv["problems"]),
                   len(pv["warnings"]), pv["inside"]["depth"], ad.row_info("P2z.f2").startswith("y ")],
                  [1, 1, 1, 1, 1, 1, 26, 1, 1, 0, 1, 0, 0, 0, 1], 1e-9)
            base = RM.build_sections(ad.design, ad.orig, [0.0, 40.0], 200, ad.settings["te_radius_mm"])
            for n, x in (("LE.dx3", -80.0), ("LE.dx2", -40.0), ("LE.dx1", -20.0)):
                ad.set(n, x)
            fwd = ad.preview()
            moved = RM.build_sections(ad.design, ad.orig, [0.0, 40.0], 200, ad.settings["te_radius_mm"])
            ad.set("P3z.f3", 0.5)
            ad.set("P2z.f3", 0.25)
            up = RM.build_sections(ad.design, ad.orig, [0.0], 200, ad.settings["te_radius_mm"])[0]

            def mm(sec, i):
                return np.array([sec.x_le + sec.ctrl[i, 0] * sec.cs, sec.ctrl[i, 1] * sec.cs])
            check("the LE 80 mm forward at the root, the fractions left at 0: P2 and P3 stay where the original's are "
                  "in mm, and the rudder lies 0.3 mm inside the original near mid chord, which the measure warns "
                  "of; P3's fraction 0.5 puts it 1.5 times as high, P2's 0.25 it and P1 1.25 times",
                  [moved[0].x_le - base[0].x_le, max(np.abs(mm(a, i) - mm(b, i)).max() for a, b in zip(moved, base)
                                                      for i in (2, 3)), 0.3 < fwd["inside"]["depth"] < 0.4,
                   0.3 < fwd["inside"]["x_c"] < 0.6, sum("lies inside the original" in w for w in fwd["warnings"]),
                   mm(up, 3)[1] / mm(base[0], 3)[1], mm(up, 2)[1] / mm(base[0], 2)[1],
                   mm(up, 1)[1] / mm(base[0], 2)[1]],
                  [-80.0, 0, 1, 1, 1, 1.5, 1.25, 1.25], 1e-9)

            path = ad.save_file(os.path.join(tmp, "laws.txt"))
            comp = XF.read_component(path)
            ld = RM.load_component(path)
            space, design = ld.space, ld.design
            ad2 = XR.RudderAdapter(out_dir=tmp)
            ad2.load_params(path)
            x = space.to_vector(design)
            check("the set-up (a component file): the laws on the curve lines, the measure's switch and tolerance "
                  "in the settings; rudder_modify.load_component gives the optimiser 26 variables (the fractions "
                  "among them, 0 .. 1) and the design back; the adapter loads it as it was",
                  [tuple(comp.laws["P1z"]) == ("P2z", "P2z"), "P1z" not in comp.joins, comp.joins["LE"] == "G0",
                   ld.settings["keep_inside"], ld.settings["inside_tol_mm"], len(space.names),
                   "P3z.f3" in space.names,
                   max(abs(a - b) for a, b in zip(space.to_vector(space.to_design(x)), x)),
                   ad2.laws == ad.laws, ad2.space.all_names == ad.space.all_names,
                   max(abs(ad2.get(n) - ad.get(n)) for n in ad.space.all_names), ad2.settings["keep_inside"]],
                  [1, 1, 1, 1, 0.01, 26, 1, 0, 1, 1, 0, 1], 1e-9)
            shape = ad2.preview()["curves"]["P3x"]
            ad2.set_laws("P3x")
            kept = np.abs(ad2.preview()["curves"]["P3x"] - shape).max()
            said = []
            for fn in (lambda: ad2.set_laws("P2z", "0", "foo"), lambda: ad2.set_laws("P2z", "0"),
                       lambda: ad2.set_tangent("P2z", True), lambda: ad2.set_degree(5)):
                try:
                    fn()
                    said.append("")
                except ValueError as exc:
                    said.append(str(exc))
            ad2.set_tangent_all(True)
            check("laws taken off a curve: its control values again, its shape kept as closely as they can; a text "
                  "that is no law, one law alone, a tangent join for a curve between laws and another section "
                  "degree are refused, saying why; tangent at H for all leaves the curves between laws as they are",
                  ["P3x" not in ad2.laws, [r.name for r in ad2.curve_rows("P3x")][-1] == "P3x.v3",
                   kept < 0.02, "'foo' is not a name a law can use" in said[0],
                   "a low law and a high law, or neither" in said[1], "lies between bounding laws" in said[2],
                   "keeps its section degree" in said[3], ad2.laws_of("P2z") == ad.laws_of("P2z"),
                   ad2.design.curves["P2z"].join == "G0", ad2.design.curves["LE"].join == "G1"], [1] * 10, 0)
            res = ad.build_xcad("laws", plot=True, cad=XL.occ_available())
            jrec = json.load(open(res["case"]["paths"]["json"]))
            got = [jrec["design"]["laws"]["P3z"][1] == ad.laws_of("P3z")[1],
                   os.path.exists(res["case"]["paths"]["png"]),
                   XF.read_component(res["case"]["paths"]["component"]).laws == comp.laws]
            if res["loft"] is not None:
                got += [res["loft"].valid, bool(res["loft"].joint)]
            check("the case written with laws: the design's JSON and the set-up (laws.txt) name them, the check plot "
                  "draws them; its CAD one valid solid, lofted below and above H and joined there",
                  got, [1] * len(got), 0)
    finally:
        os.chdir(cwd)


def test_gui_laws():
    print("\nthe window: a curve's laws, keep the original inside, the Rudder slot's two options")
    try:
        import tkinter as tk
        root = tk.Tk()
    except Exception as exc:                                   # no tkinter or no display
        print(f"       skipped: {exc}")
        return
    import importlib.util
    import xgeom_tool as XT
    cwd = os.getcwd()
    os.chdir(HERE)

    def settle(n=6):
        for _ in range(n):
            root.update()
            time.sleep(0.02)

    def typed(side, text):
        app.law[side].delete(0, "end")
        app.law[side].insert(0, text)
    try:
        app = XT.App(root, "rudder")
        settle()
        app.tangent_all.set(False)
        app.on_tangent_all()
        app.curve.set("P3z")
        app.on_curve()
        settle()
        first = [app.law["low"].get(), app.law["high"].get(), app.keep_inside.get(), app.inside_tol.get(),
                 app.inside_label.cget("text")]
        typed("low", "orig.P3z * orig.chord / chord")
        app.on_laws()                                              # one law alone waits for the other
        alone = app.ad.laws_of("P3z")
        typed("high", "2 orig.P3z*orig.chord/chord")
        app.on_laws()
        app.update_views()
        settle()
        rows = [r.name for r in app.rows]
        set_ = [app.ad.laws_of("P3z"), app.law["low"].get(), app.law["high"].get(), app.tangent.get()]
        typed("high", "2*foo")
        app.on_laws()
        bad = [app.status.cget("background") == XT.STATUS["error"][0], "'foo' is not a name a law can use" in
               app.status.cget("text"), app.ad.laws_of("P3z") == set_[0]]
        typed("low", "")
        typed("high", "")
        app.on_laws()
        settle()
        check("the Curve box's low law and high law: one alone waits; both given, the curve lies between them (the "
              "boxes as the tool writes them, its rows the fractions, its tangent switch off); a text that is no "
              "law is said in red and changes nothing; both emptied, its laws are taken off",
              [first == ["", "", True, "0.01", "now: the original is enclosed"], alone is None,
               set_ == [("orig.P3z*orig.chord/chord", "2*orig.P3z*orig.chord/chord"), "orig.P3z*orig.chord/chord",
                        "2*orig.P3z*orig.chord/chord", False], "P3z.f1" in rows and "P3z.v1" not in rows, *bad,
               app.ad.laws_of("P3z") is None, "P3z.v1" in [r.name for r in app.rows]], [1] * 9, 0)
        app.set_value("P3z.v3", 0.9 * app.ad.get("P3z.v3"), None)
        app.update_views()
        inside = [app.inside_label.cget("text").startswith("now: inside the original by up to"),
                  app.status.cget("background") == XT.STATUS["warn"][0], "lies inside the original" in
                  app.status.cget("text")]
        app.inside_tol.delete(0, "end")
        app.inside_tol.insert(0, "abc")
        app.on_keep_inside()
        refused = [app.status.cget("background") == XT.STATUS["error"][0], app.inside_tol.get() == "0.01"]
        app.inside_tol.delete(0, "end")
        app.inside_tol.insert(0, "3")
        app.on_keep_inside()
        app.update_views()
        wide = [app.ad.settings["inside_tol_mm"], app.status.cget("background") == XT.STATUS["ok"][0]]
        app.keep_inside.set(False)
        app.on_keep_inside()
        app.update_views()
        check("the Region box's keep the original inside: a section lowered shows how far inside and warns; a "
              "tolerance that is no number is refused; a wider one stops the warning; unticked, nothing is measured",
              [*inside, *refused, *wide, app.ad.settings["keep_inside"], app.inside_label.cget("text") == ""],
              [1, 1, 1, 1, 1, 3.0, 1, 0, 1], 0)
        if importlib.util.find_spec("xgeom_wing") is None:
            print("       the Rudder slot's two options: skipped, the planar model is not here (no xgeom_wing.py)")
            return
        ad_mod, ask = app.ad, XT.filedialog.askopenfilename
        app.vrudder.set("new")
        app.on_rudder()
        settle()
        new = [XT.rudder_of(app.ad), app.ad.title, app.vrudder.get(), type(app.rudders.get("modify")).__name__]
        ad_new = app.ad
        app.set_value("span", 240.0, None)
        with tempfile.TemporaryDirectory() as tmp:
            try:
                mine = app.ad.save_file(os.path.join(tmp, "mine.txt"))
                app.set_value("span", 200.0, None)
                XT.filedialog.askopenfilename = lambda **kw: mine
                app.on_load_params()                               # a planar rudder's file: into the new rudder
                settle()
                loaded = [XT.rudder_of(app.ad), app.ad.get("span"), app._job is None]
                app.vrudder.set("modify")
                app.on_rudder()
                settle()
                back = [app.ad is ad_mod, app.rudders.get("new") is ad_new, hasattr(app, "keep_inside")]
                app.vrudder.set("new")
                app.on_rudder()
                settle()
                again = [app.ad is ad_new, app.ad.get("span")]
                setup = ad_mod.save_file(os.path.join(tmp, "m.txt"))
                XT.filedialog.askopenfilename = lambda **kw: setup
                app.on_load_params()                               # a set-up of the other option: the slot on it
                settle()
                over = [XT.rudder_of(app.ad), app.rudders.get("new") is ad_new, app.vrudder.get()]
            finally:
                XT.filedialog.askopenfilename = ask
        check("the Rudder box: design a new rudder puts the slot on the planar model (rudder.txt the first time), "
              "modify an existing rudder back on the one modified below H; each keeps its state; Load ... of a "
              "planar rudder's file goes into the new rudder, of a set-up modified below H onto that option",
              [new == ["new", "Rudder (rudder.txt)", "new", "RudderAdapter"], loaded == ["new", 240.0, True],
               back == [True, True, True], again == [True, 240.0], over == ["modify", True, "modify"]], [1] * 5, 0)
    finally:
        root.destroy()
        os.chdir(cwd)


def test_from_cad():
    print("\nset-ups from other files (xgeom_from_cad.py, the rudder adapter on an extraction folder)")
    import modify_control as MC
    import xgeom_from_cad as FC
    check("case names from CAD file names", [FC.case_name("a b/Wind Tunnel-Rudder (2).stp") == "Wind_Tunnel_Rudder_2",
                                            FC.case_name("x/(-).stp") == "cad"], [1, 1], 0)
    got = FC.pick([(3, "a", 0.05), (4, "b", 0.0101), (5, "c", 0.0100), (7, "d", 0.0094), (8, "e", 0.002)])
    check("pick: the least error, a costlier form only when FIT_TIE better (c and d not over b, e over all)",
          [got[0] == "e", got[1], FC.pick([(3, "a", 0.05), (5, "c", 0.0495)])[0] == "a"], [1, 0.002, 1], 0)
    need = [MC.CORNER_POINTS, MC.SECTION_TABLE, MC.XCAD_ORIGINAL, MC.STACK]
    missing = [p for p in need if not os.path.exists(os.path.join(HERE, p))]
    if missing:
        print("       the rudder adapter on an extraction folder skipped, not here: " + ", ".join(missing))
        return
    cwd = os.getcwd()
    os.chdir(HERE)
    try:
        import shutil
        import rudder_modify as RM
        import xgeom_rudder as XR
        with tempfile.TemporaryDirectory() as tmp:
            folder = os.path.join(tmp, "other_extraction")           # the repo's extraction, copied
            os.makedirs(folder)
            for p in need:
                shutil.copy(os.path.join(HERE, p), folder)
            files = FC.rudder_files(folder)
            orders = FC.best_rudder_orders(files["corner_points"], files["section_table"])
            ad = XR.RudderAdapter(files=files, fit_orders={c: v[0] for c, v in orders.items()}, out_dir=tmp)
            ad.set("LE.dx3", -12.0)
            setup = ad.save_file(os.path.join(tmp, "other.txt"))
            ad2 = XR.RudderAdapter()                                 # modify_control's files, then the set-up
            ad2.load_params(setup)
            rr = np.linspace(0.0, ad.get("H"), 101)
            base = XR.RudderAdapter(files=files, out_dir=tmp)       # modify_control's orders (3) on the same files
            d_orig = max(float(np.abs(ad.orig.value(c, rr) - base.orig.value(c, rr)).max()) for c in ad.orig.names)
            check("the rudder adapter on an extraction folder: the files found, the laws at the orders that fit "
                  "best (within 1e-4 of the cubic fits: this rudder's laws are that simple), a set-up from them "
                  "loaded into the default adapter switches its files, the orders and the values",
                  [all(os.path.isabs(v) for v in files.values()), all(2 <= v[0] <= FC.MAX_LAW_ORDER for v in orders.values()),
                   d_orig < 1e-4, ad2.files == ad.files, {c: ad2.orig.curves[c].order for c in ad.orig.names} ==
                   {c: ad.orig.curves[c].order for c in ad.orig.names}, ad2.get("LE.dx3"),
                   max(abs(ad2.values[n] - ad.values[n]) for n in ad.values), len(ad2.preview()["problems"])],
                  [1, 1, 1, 1, 1, -12.0, 0, 0], 1e-9)
            ld = RM.load_component(setup)
            check("rudder_modify.load_component reads it too (the files it names, relative to the set-up)",
                  [ld.design.H, len(ld.params.files), all(os.path.isfile(v) for v in ld.params.files.values()),
                   "other_extraction/corner_points.dat" in open(setup).read()], [ad.get("H"), 4, 1, 1], 1e-9)
    finally:
        os.chdir(cwd)


def test_temp_cad():
    print("\ntemp_rudder_cad.py: modified sections of any number of points, two lofts")
    original = os.path.join(HERE, "outputs", "sections_xcad_with_cap_y0_y200_m.dat")
    if not os.path.exists(original):
        print("       skipped: no outputs/sections_xcad_with_cap_y0_y200_m.dat here")
        return
    import temp_rudder_cad as TC
    orig = TC.read_sections(original)
    flats = [s for s in orig if TC.is_flat(s)]
    below = [s for s in flats if s[0, 2] <= 80.0]
    layout = TC.Layout(flats, len(flats[0]))

    def spaced(s, n):                                    # the section's smooth curve at n points, cosine arcs
        sl = XL._SmoothLoop(s, (len(s) + 1) // 2 - 1)
        u = lambda k: 0.5 * (1.0 - np.cos(np.linspace(0.0, np.pi, k)))
        q = np.vstack((sl.at(u((n + 1) // 2) * sl.s_te),
                       sl.at(sl.s_te + u(n - (n + 1) // 2 + 1) * (sl.S - sl.s_te))[1:]))
        q[:, 2] = s[0, 2]
        return q

    s0 = below[40]
    q = spaced(s0, 121)
    on, how = layout.onto(q)
    back, how0 = layout.onto(s0)
    rev, how_r = layout.onto(np.vstack((q[:1], q[1:-1][::-1], q[:1])))
    opened, _ = layout.onto(q[:-1])
    check("a section of 121 points goes onto the original's layout at its height (200 points, the LE first, the "
          "TE at index 99): within 0.03 mm of the original's points there; the original's own section comes back "
          "unchanged; the other side first is turned round, an open loop closed, to the same points",
          [len(on), how == "resampled", np.abs(on[0] - s0[0]).max(), np.abs(on[99] - s0[99]).max() < 1e-6,
           np.linalg.norm(on - s0, axis=1).max() < 0.03, how0 == "kept", np.abs(back - s0).max(),
           how_r == "turned round", np.abs(rev - on).max(), np.abs(opened - on).max()],
          [200, 1, 0, 1, 1, 1, 0, 1, 0, 0], 1e-9)
    if not XL.occ_available():
        print("       the two lofts skipped: no pythonocc-core or cadquery-ocp here")
        return
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "mixed_m.dat")
        with open(path, "w") as fh:            # 121 points, no '#' lines, every third reversed, every other open
            for k, s in enumerate(below):
                lp = spaced(s, 121)
                if k % 3 == 0:
                    lp = np.vstack((lp[:1], lp[1:-1][::-1], lp[:1]))
                lp = lp[:-1] if k % 2 else lp
                fh.write("\n".join(f"{x / 1000:.8f} {y / 1000:.8f} {z / 1000:.8f}" for x, y, z in lp) + "\n")
        t0 = time.time()
        res, line = TC.build(path, original)
        print(f"       {line}; {res.faces} faces, volume {res.volume:.1f} mm^3, {time.time() - t0:.0f} s")
        check("two lofts joined at the top modified section (loop 80): one valid closed solid, nine patches and "
              "the root; no step at H (a change of layout there read as a 3.6 mm step before 20 Nov 2026), the "
              "patches on the loops",
              [res.valid, res.free_edges, res.faces, res.joint, len(res.steps), res.v_error < 0.01],
              [1, 0, 10, 80, 0, 1], 0)


def wait_job(app, root, limit=600.0):
    """Let the window run until its build (or save) is done."""
    t0 = time.time()
    while app._job is not None and time.time() - t0 < limit:
        root.update()
        time.sleep(0.05)


def main():
    print("design tool self-check")
    test_loft()
    test_adapter()
    test_span()
    test_reset()
    test_laws()
    test_from_cad()
    test_temp_cad()
    if "--gui" in sys.argv:
        test_gui()
        test_gui_reset()
        test_gui_laws()
    print()
    if _FAILED:
        print(f"{len(_FAILED)} check(s) FAILED: " + ", ".join(_FAILED))
        raise SystemExit(1)
    print("all checks passed")


if __name__ == "__main__":
    main()
