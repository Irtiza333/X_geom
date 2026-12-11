"""
_xgeom_blade_test.py

Self-check for the propeller blade in XGeom: the component file (a table file)
and its fitted curves of 1 and 2 segments (blade_modify.py), its vary lines (Y/N per parameter,
blade_vary.py, blade_control.py, and para_control in the MSc pipeline:
para_control_bez_updated, x_blade_new), the blade radius, hub radius and hub height, the geometry through the MSc
code (para.py, blade_surface_new.py), the design tool's blade adapter
(xgeom_blade.py), curves with pinned ends (on the original below start and
above end: test_pins) and, with --gui, the window; with --cad the DRDC CAD
(IGES and STEP, pythonocc-core, about two minutes).

    python _xgeom_blade_test.py                 file, vary lines, curves, design space, geometry, adapter
    python _xgeom_blade_test.py --gui           also the window
    python _xgeom_blade_test.py --cad           also the CAD
    python _xgeom_blade_test.py --section-table PATH
                                                another section table than airfoil_data_fixed.csv

The geometry and adapter checks need the section table and are skipped without
it. (The optimization workflow, Initial_sampling.py and xgeom_headless.py: _xgeom_workflow_test.py.)
"""

import json
import os
import subprocess
import sys
import tempfile
import time

import numpy as np

import blade_modify as BM
import blade_vary as BV
import rudder_modify as RM
import xgeom_files as XF

_FAILED = []
HERE = os.path.dirname(os.path.abspath(__file__))
ONE = {c: 1 for c in BM.CURVES}                      # every curve 1 segment


def check(name, got, want, tol):
    got, want = np.asarray(got, float), np.asarray(want, float)
    err = float(np.abs(got - want).max()) if got.size else 0.0
    ok = err <= tol
    if not ok:
        _FAILED.append(name)
    print(f"  {'ok ' if ok else 'FAIL'}  {name:<66s} max error {err:.3e}   (tol {tol:.0e})")


def msc_file(tmp, table=None):
    """The MSc blade as a table file (a component file with no curve or var lines), with another section table if
    given."""
    p = BM.msc_params()
    if table:
        p.section_table = os.path.abspath(table)
    return BM.write_params(os.path.join(tmp, "msc.txt"), p)


def vary_file(tmp, name, lines, table=None):
    """The MSc blade's table file with '# vary' lines (e.g. 'pitch Y 0.6 1.6') above its table."""
    head, rest = open(msc_file(tmp, table)).read().split("# ---- distributions", 1)
    path = os.path.join(tmp, name)
    with open(path, "w") as fh:
        fh.write(head + "".join(f"# vary {s}\n" for s in lines) + "# ---- distributions" + rest)
    return path


ALL_N = [f"{n} N" for n in BM.VARY_NAMES]          # every vary line N: the original blade


def setup_lines(path, name=None):
    """A component file's lines above its table (name: put for the file's own name in them). A design written for
    the first time may differ from the file read and written again in the last decimal of a table value, the
    table being worked out from values not yet rounded to the var lines' 12 figures; from then on a file read and
    written again is the same bytes."""
    with open(path) as fh:
        text = fh.read()
    if name:
        text = text.replace(os.path.splitext(os.path.basename(path))[0], name)
    return [ln for ln in text.splitlines() if ln.startswith("#")]


def refused(fn, *args):
    try:
        fn(*args)
        return 0
    except ValueError:
        return 1


def runtime_error(fn, *args):
    try:
        fn(*args)
        return 0
    except RuntimeError:
        return 1


def test_file(tmp):
    print("\nthe table file (the geometry and the table: read_params, write_params)")
    import x_blade_new as XB
    path = msc_file(tmp)
    p = BM.read_params(path)
    p0 = BM.msc_params()
    check("written and read back: globals (hub height too) and the table (8 decimals)",
          [p.diameter - 1.4, p.blades - 5, p.root_r - XB.R_VALUES[0], p.hub_height - BM.HUB_HEIGHT,
           os.path.basename(p.section_table) == "airfoil_data_fixed.csv" and os.path.isfile(p.section_path()),
           max(np.abs(p.values[c] - p0.values[c]).max() for c in BM.CURVES), np.abs(p.r - p0.r).max()],
          [0, 0, 0, 0, 1, 0, 0], 5e-9)
    rf = np.linspace(XB.R_VALUES[0], 1.0, 5001)
    fns = {"pitch": XB.BASE_PITCH, "chord": XB.BASE_CHORD, "thickness": XB.BASE_MAX_THICKNESS,
           "camber": XB.BASE_MAX_CAMBER, "skew": XB.BASE_SKEW_ANGLE, "rake": XB.BASE_RAKE}
    check("the file's splines follow the MSc polynomials (fraction of each range)",
          [np.abs(p.spline(c)(rf) - fns[c](rf)).max() / np.ptp(fns[c](rf)) for c in BM.CURVES], 0.0, 1e-5)
    q = BM.read_params(path)
    q.root_r, q.hub_height = 0.2, None
    BM.write_params(os.path.join(tmp, "root02.txt"), q)
    q2 = BM.read_params(os.path.join(tmp, "root02.txt"))
    r, v = q2.rows()
    check("a root between two rows: the table written from it, the root's row from the spline; no hub height: "
          "None",
          [r[0], r[1] > 0.2, v["pitch"][0] - fns["pitch"](0.2), q2.hub_height is None,
           BM.fit_design(q2, segments=ONE)[0].hub_height], [0.2, 1, 0, 1, BM.HUB_HEIGHT], 1e-5)
    bad = os.path.join(tmp, "bad.txt")
    cols = "# r/R  P/D  c/D  t/c  f/c  skew_deg  rake/D\n"
    out = []
    for text in ("# diameter_m 1.4\n# blades 5\n" + cols + "0.2 1 2 3 4 5 6\n0.3 1 2 3 4 5 6\n",
                 "# diameter_m 1.4\n# blades 5\n# section x.csv\n# r/R  P/D  c/D  t/c\n0.2 1 2 3\n0.3 1 2 3\n"):
        with open(bad, "w") as fh:
            fh.write("# XGeom component\n# kind blade\n" + text)
        out.append(refused(BM.read_params, bad))
    check("a file without the section, or with 4 columns, is refused", out, [1, 1], 0)
    q = BM.read_params(path)
    q.section_table, q.airfoil = "", "NACA 2416"
    pa = BM.write_params(os.path.join(tmp, "naca.txt"), q)
    qa = BM.read_params(pa)
    tab = np.loadtxt(qa.section_path(), delimiter=",", skiprows=1)
    pts, _ = BM.blade_points(BM.fit_design(qa, segments=ONE)[0], qa)
    out = []
    for head in ("# section_table airfoil_data_fixed.csv\n# airfoil naca2412\n", "# section nosuchfoil\n"):
        with open(bad, "w") as fh:
            fh.write("# XGeom component\n# kind blade\n# diameter_m 1.4\n# blades 5\n" + head
                     + open(pa).read().split("# ---- distributions", 1)[1].split("\n", 1)[1])
        out.append(refused(BM.read_params, bad))
    check("an airfoil by name (NACA 2416): read back, its section table (26 rows), the blade; the section given "
          "twice (the old keys section_table and airfoil) or an unknown airfoil refused", [qa.airfoil == "NACA 2416", qa.section_table == "", tab.shape[0],
                                      np.all(np.isfinite(pts))] + out, [1, 1, 26, 1, 1, 1], 0)


def test_vary(tmp):
    print("\nthe vary lines (Y/N per parameter)")
    p = BM.read_params(vary_file(tmp, "vary.txt", ["pitch Y 0.6 1.6", "chord y", "skew N", "radius yes 0.6 0.8"]))
    check("read: Y (y, yes) and N, a range; a name not listed is N; a file with no vary line: None",
          [BM.vary_free(p) == ("pitch", "chord", "radius"), BM.vary_bounds(p) == {"pitch": (0.6, 1.6),
                                                                                 "radius": (0.6, 0.8)},
           p.vary["thickness"].on, p.vary["skew"].on, BM.vary_free(BM.read_params(msc_file(tmp))) is None],
          [1, 1, 0, 0, 1], 0)
    out = [refused(BM.read_params, vary_file(tmp, "bad_vary.txt", lines))
           for lines in (["twist Y"], ["pitch Y", "pitch N"], ["pitch maybe"], ["pitch Y 1.6 0.6"], ["pitch Y 0.6"],
                         ["pitch Y low high"])]
    check("refused: an unknown name, a second line for one, a flag not Y or N, low not below high, one bound, "
          "not numbers", out, [1] * 6, 0)
    check("blade_modify's names are blade_vary.py's",
          [BM.VARY_NAMES is BV.VARY_NAMES, BM.VARY_NAMES == BM.CURVES + BM.GLOBAL_SLOTS + BM.HUB_SLOTS], [1, 1], 0)
    design, _ = BM.fit_design(p, segments={"chord": 1, "thickness": 1})
    kept = [c for c in BM.CURVES if c not in ("pitch", "chord")]
    rr = np.linspace(design.r0, design.r1, 2001)
    rep = BM.fit_report(p, design)
    check("fit_design: pitch 2 segments, chord 1 (SEGMENTS); the N curves the file's own (also with SEGMENTS), "
          "exactly its splines",
          [design.curves["pitch"].segments, design.curves["chord"].segments]
          + [design.curves[c].segments for c in kept]
          + [max(np.abs(design.prop(c)(rr) - p.spline(c)(rr)).max() for c in kept), max(rep[c][0] for c in kept)],
          [2, 1, 0, 0, 0, 0, 0, 0], 1e-12)
    space = BM.file_space(p, design)
    bnd = dict(zip(space.names, map(tuple, space.bounds)))
    x0 = space.to_vector(design)
    check("file_space: the Y parameters free (pitch 8, chord 10, the radius), no slot of a file's own curve; "
          "pitch's values and the radius in the file's ranges; round trip; the blade inside them",
          [len(space), sum(n.startswith("pitch.") for n in space.names), sum(n.startswith("chord.") for n in space.names),
           "radius" in space.names, any(n.split(".")[0] in kept for n in space.all_names),
           all(bnd[n] == (0.6, 1.6) for n in space.names if n.startswith("pitch.v")), bnd["radius"] == (0.6, 0.8),
           np.abs(space.to_vector(space.to_design(x0)) - x0).max(), len(BM.outside_bounds(space, design))],
          [19, 8, 10, 1, 0, 1, 1, 0, 0], 1e-14)
    narrow = BM.read_params(vary_file(tmp, "narrow.txt", ["pitch Y 1.0 1.2"]))
    dn, _ = BM.fit_design(narrow)
    out_n = BM.outside_bounds(BM.file_space(narrow, dn), dn)
    alln = BM.read_params(vary_file(tmp, "all_n.txt", ALL_N))
    da, _ = BM.fit_design(alln)
    check("a range the file's blade leaves (pitch 1.0 .. 1.2): outside_bounds names pitch's values; every line N: "
          "nothing free, every curve the file's own, the blade exactly the file's",
          [len(out_n) > 0, all(n.startswith("pitch.v") for n in out_n), BM.vary_free(alln) == (),
           len(BM.file_space(alln, da)), all(da.curves[c].segments == 0 for c in BM.CURVES),
           max(BM.fit_report(alln, da)[c][0] for c in BM.CURVES)], [1, 1, 1, 0, 1, 0], 1e-12)
    q = BM.read_params(BM.write_params(os.path.join(tmp, "vary_back.txt"), BM.design_params(design, p)))
    big = design.copy()
    big.radius, big.hub_radius = 0.77, 1.2 * design.hub_radius
    frac = np.linspace(0.0, 1.0, 11)
    check("written (design_params) and read back: the same vary lines; the file's own curves stretch with the "
          "blade and hub radius", [q.vary == p.vary] + [np.abs(big.at(c, big.r0 + frac * (big.r1 - big.r0))
                                                            - design.at(c, design.r0 + frac * (design.r1 - design.r0))
                                                            ).max() for c in kept], [1, 0, 0, 0, 0], 1e-12)
    repo = BM.read_params(os.path.join(HERE, "msc_blade.txt"))
    m = BM.msc_params()
    ld = BM.load_component(vary_file(tmp, "free_src.txt", ["pitch Y", "radius Y"]))
    setup = BM.write_component(os.path.join(tmp, "free_setup.txt"), ld.params, ld.design, ld.space)
    sv = BM.load_component(setup).space
    check("msc_blade.txt: no vary line, nothing free (its curves the table); its table the MSc polynomials' (8 "
          "decimals, written on another machine; the rake the generator rake, format 2); a saved set-up's free "
          "var lines: pitch's and the radius Y, the others N",
          [repo.vary is None, len(BM.load_component(os.path.join(HERE, "msc_blade.txt")).space.names),
           max(np.abs(repo.values[c] - m.values[c]).max() for c in BM.CURVES),
           sorted({n.split(".")[0] for n in sv.names}) == ["pitch", "radius"],
           XF.read_component(os.path.join(HERE, "msc_blade.txt")).format], [1, 0, 0, 1, 2], 2e-8)


def test_msc_flags():
    print("\nthe MSc pipeline's para_control (para_control_bez_updated, x_blade_new)")
    import para_control_bez_updated as PB
    import x_blade_new as XB
    pcon = np.array([0.9, 1.0, 0.5, 0.3, 0.3, 0.7])
    ccon = np.array([0.2, 0.6, 0.3, 0.45, 0.2])
    args = (XB.BASE_PITCH, XB.BASE_CHORD, XB.R_VALUES)
    o0 = PB.para_control_bez_updated(*args, 0, pcon, ccon)
    o3 = PB.para_control_bez_updated(*args, 3, pcon, ccon, max_pitch=1.3)
    o2 = PB.para_control_bez_updated(*args, 2, pcon, ccon)
    check("para_control from Y/N (both 7, chord 2, pitch 3, neither 0); 0: the original pitch and chord, no "
          "control points; 3: pitch only, P4 at max_pitch; 2: chord only; 5 refused",
          [PB.para_control_flag(a, b) for a, b in ((1, 1), (0, 1), (1, 0), (0, 0))]
          + [o0[0] is XB.BASE_PITCH, o0[1] is XB.BASE_CHORD, np.abs(o0[2]).max() + np.abs(o0[3]).max(),
             o3[1] is XB.BASE_CHORD, float(o3[0](0.5)), o2[0] is XB.BASE_PITCH, o2[1] is not XB.BASE_CHORD,
             refused(PB.para_control_bez_updated, *args, 5, pcon, ccon)],
          [7, 2, 3, 0, 1, 1, 0, 1, 1.3, 1, 1, 1], 1e-12)
    if not os.path.exists(os.path.join(HERE, "airfoil_data_fixed.csv")):
        print("       X_blade skipped: no airfoil_data_fixed.csv")
        return
    from para import para
    pts = XB.X_blade(np.zeros(6), np.zeros(5), 0, write_dat=False, para_control=0)[0]
    ref = para(XB.BASE_MAX_CAMBER, XB.BASE_PITCH, XB.BASE_CHORD, XB.BASE_MAX_THICKNESS, XB.BASE_SKEW_ANGLE,
               XB.BASE_RAKE, XB.R_VALUES, 0, write_dat=False)
    check("X_blade with para_control 0: the original blade's points (the polynomials'), m", np.abs(pts - ref).max(),
          0.0, 0)


def test_curves(tmp):
    print("\nthe curves")
    u = np.array([0.0, 0.3, 0.55, 0.8, 1.0])
    v = np.array([1.2, 1.4, 0.9, 1.1, 0.6])
    d = BM.BladeDesign(0.7, 0.14, 1.0, 1.0, {c: BM.BladeCurve(u, v) for c in BM.CURVES})
    rr = np.linspace(0.2, 1.0, 41)
    cu, res = BM.fit_curve(rr, d.at("pitch", rr), 0.2, 1.0, 4)
    d2 = BM.BladeDesign(0.7, 0.14, 1.0, 1.0, {c: cu for c in BM.CURVES})
    rf = np.linspace(0.2, 1.0, 2001)
    check("1 segment: fit_curve finds a Bezier of its own order again",
          [d.r0 - 0.2, np.abs(res).max(), np.abs(d2.prop("pitch")(rf) - d.prop("pitch")(rf)).max()], 0.0, 1e-8)
    two = BM.TwoSegmentCurve(1.2, 0.3, 0.5, 0.45, 1.5, 0.6, 0.8, 0.7)
    d3 = BM.BladeDesign(0.7, 0.14, 1.0, 1.0, {c: two for c in BM.CURVES})
    rr = np.linspace(0.2, 1.0, 81)
    t2, res2 = BM.fit_two_segment(rr, d3.at("pitch", rr), 0.2, 1.0)
    d4 = BM.BladeDesign(0.7, 0.14, 1.0, 1.0, {c: t2 for c in BM.CURVES})
    check("2 segments: fit_two_segment finds a 2-segment curve again",
          [np.abs(res2).max(), np.abs(d4.prop("pitch")(rf) - d3.prop("pitch")(rf)).max()], 0.0, 1e-6)
    r4, h = two.radii(0.2, 1.0)[1], 1e-7
    p = two.ctrl(0.2, 1.0)
    check("2 segments: P2 = P3 and P5 = P6 at P4's value, zero slope at P4, ends at P1 and P7",
          [np.abs(p[1] - p[2]).max(), np.abs(p[4] - p[5]).max(), np.ptp(p[1:6, 1]),
           (d3.at("pitch", r4) - d3.at("pitch", r4 - h)) / h, (d3.at("pitch", r4 + h) - d3.at("pitch", r4)) / h,
           d3.at("pitch", 0.2) - 1.2, d3.at("pitch", 1.0) - 0.7], 0.0, 1e-6)
    p = BM.read_params(msc_file(tmp))
    for segs, tol, rake_tol in ((ONE, 0.01, 5e-4), (None, 0.08, 2e-3)):
        design, _ = BM.fit_design(p, segments=segs)
        rep = BM.fit_report(p, design)
        form = "1 segment, 6 control points" if segs else "2 segments"
        for c in BM.CURVES:
            print(f"       {c:9s} {form}: largest difference from the file {rep[c][0]:.2e} {BM.UNITS[c]} "
                  f"({100 * rep[c][1]:.2f} % of its range)")
        # the generator rake of the MSc blade is next to none (its range 0.014 D): judged by the difference itself
        check(f"fit_design on the MSc file, {form}: each curve within {100 * tol:.0f} % of its range (the rake, "
              f"the generator rake since 3 Dec 2026, within {rake_tol:g} D)",
              [rep[c][1] / tol for c in BM.CURVES if c != "rake"] + [rep["rake"][0] / rake_tol], 0.0, 1.0)
    d1, _ = BM.fit_design(p, segments=ONE)
    rs = d1.r0 + rf * (d1.r1 - d1.r0)
    ref = d1.prop("chord")(rs)
    d7 = BM.refit_curve(d1, "chord", 7)
    check("refit_curve to 8 control points keeps the shape (c/D)",
          [d7.curves["chord"].order - 7, np.abs(d7.prop("chord")(rs) - ref).max()], 0.0, 5e-4)
    d2s = BM.refit_curve(d1, "chord", segments=2)
    check("refit_curve from 1 to 2 segments: close to the shape (fraction of the range)",
          [d2s.curves["chord"].segments - 2,
           np.abs(d2s.prop("chord")(rs) - ref).max() / np.ptp(ref)], 0.0, 0.02)
    design, _ = BM.fit_design(p)
    path = BM.write_params(os.path.join(tmp, "design.txt"), BM.design_params(design, p))
    q = BM.read_params(path)
    rr = np.linspace(design.r0, design.r1, 3001)
    check("the design (2 segments) written as a table file reproduces it (fraction of each range)",
          [np.abs(q.spline(c)(rr) - design.prop(c)(rr)).max() / np.ptp(design.prop(c)(rr)) for c in BM.CURVES],
          0.0, 2e-3)
    f = design.prop("skew")
    check("a property function: single values and arrays agree, linear beyond the ends",
          [np.abs(np.array([float(f(x)) for x in rr[::50]]) - f(rr[::50])).max(),
           float(f(1.01)) - (float(f(1.0)) + 0.01 * (float(f(1.0)) - float(f(1.0 - 1e-6))) / 1e-6)], 0.0, 1e-4)


def test_space(tmp):
    print("\nthe design space")
    p = BM.read_params(msc_file(tmp))
    d1, _ = BM.fit_design(p, {"pitch": 6}, ONE)
    d2, _ = BM.fit_design(p)
    for design, form, n_all, n_free in ((d1, "1 segment", 3 + 5 * 10 + 12, 12 + 10), (d2, "2 segments", 3 + 6 * 8, 16)):
        space = BM.BladeSpace(p, design, free=("pitch", "chord"))
        x0 = space.to_vector(design)
        dd = space.to_design(x0)
        check(f"{form}: slots (3 globals and the curves'), free pitch and chord",
              [len(space.all_names), len(space), all(n.split(".")[0] in ("pitch", "chord") for n in space.names)],
              [n_all, n_free, 1], 0)
        rr = np.linspace(design.r0, design.r1, 501)
        allv = space.values(design)
        inside = [space.all_bounds[i, 0] <= allv[n] <= space.all_bounds[i, 1] for i, n in enumerate(space.all_names)]
        check(f"{form}: design vector round trip; the fitted design inside its default bounds",
              [max(np.abs(dd.at(c, rr) - design.at(c, rr)).max() for c in BM.CURVES), dd.radius - design.radius,
               all(inside)], [0, 0, 1], 1e-14)
    space = BM.BladeSpace(p, d2, free=("pitch", "radius", "hub_height"))
    vals = space.values(d2)
    vals.update(radius=0.8, hub_height=1.2)
    d3 = space.design_of(vals)
    check("globals in the space: radius and hub height free, the hub radius held",
          [space.names[:2] == ["radius", "hub_height"], d3.radius, d3.hub_height, d3.hub_radius, d3.r0],
          [1, 0.8, 1.2, d2.hub_radius, d2.hub_radius / 0.8], 1e-12)
    path = BM.write_component(os.path.join(tmp, "space.txt"), p, d3, space)
    ld = BM.load_component(path)
    s3, d4 = ld.space, ld.design
    check("the set-up as a component file, then load_component: the same variables, values, bounds, forms (to "
          "the figures written)",
          [s3.names == space.names, np.abs(s3.to_vector(d4) - space.to_vector(d3)).max(),
           np.abs(s3.bounds - space.bounds).max(), ld.kind == "blade", s3.forms == space.forms],
          [1, 0, 0, 1, 1], 1e-9)
    old = BM.BladeSpace(p, d1, free=("pitch",)).to_dict(d1)           # a set-up saved before the globals
    old.pop("forms")
    old["r0"] = d1.r0
    old["slots"] = [q for q in old["slots"] if q["name"] not in BM.GLOBAL_SLOTS]
    s5, d5 = BM.BladeSpace.from_dict(p, old)
    rr = np.linspace(d1.r0, d1.r1, 201)
    check("an older set-up (no globals, 1 segment): read, the globals held at the file's",
          [max(np.abs(d5.at(c, rr) - d1.at(c, rr)).max() for c in BM.CURVES), d5.radius - 0.7, d5.r0 - d1.r0,
           "radius" in s5.fixed, len(s5) - 12], [0, 0, 0, 1, 0], 1e-12)


def key_error(fn, *args):
    try:
        fn(*args)
        return 0
    except KeyError:
        return 1


def test_points(tmp):
    print("\ncontrol points added to the segments of a 2-segment curve (9 Dec 2026)")
    T = BM.TwoSegmentCurve
    two = T(1.2, 0.3, 0.5, 0.45, 1.5, 0.6, 0.8, 0.7)
    more = T(1.2, 0.3, 0.5, 0.45, 1.5, 0.6, 0.8, 0.7, ((0.4, 1.1),), ((0.3, 1.6), (0.5, 0.9)))
    p0, p = two.ctrl(0.2, 1.0), more.ctrl(0.2, 1.0)
    own = [0, 2, 3, 4, 5, 6, 9]                              # the form's own P1 .. P7 among the 10 points
    check("none added: order 3, the keys and P1 .. P7 of before. One added to the first segment and two to the "
          "second: orders (4, 5), the keys in place from the root to the tip, 10 control points, the form's own "
          "where they were with their weights, A1 between P1 and P2 = P3, B1 and B2 between P5 = P6 and P7, each "
          "the fraction d of the way from the point before it, weight 1",
          [two.order == 3, two.keys() == list(T.KEYS), len(p0), more.order == (4, 5),
           more.keys() == ["v1", "da1", "va1", "d1", "w23", "u4", "v4", "d2", "w56", "db1", "vb1", "db2", "vb2", "v7"],
           len(p), np.abs(p[own] - p0).max(), np.abs(more.weights()[own] - two.weights()).max(),
           p[1, 0] - (0.2 + 0.4 * (p[2, 0] - 0.2)), p[7, 0] - (p[6, 0] + 0.3 * (1.0 - p[6, 0])),
           p[8, 0] - (p[7, 0] + 0.5 * (1.0 - p[7, 0])), np.all(np.diff(p[:, 0]) >= 0.0), p[1, 1], p[7, 1], p[8, 1],
           np.abs(more.weights()[[1, 7, 8]] - 1.0).max()],
          [1, 1, 7, 1, 1, 10, 0, 0, 0, 0, 0, 1, 1.1, 1.6, 0.9, 0], 1e-12)
    d = BM.BladeDesign(0.7, 0.14, 1.0, 1.0, {c: more for c in BM.CURVES})
    r4, h = more.radii(0.2, 1.0)[1], 1e-7
    back = T.from_keys({k: more.get(k) for k in more.keys()}, more.order)
    check("with them: still zero slope at P4, from P1's value to P7's; the curve from its keys again; its values "
          "scaled; each variable's control point, each point's variables and names; a key it does not have and "
          "orders it cannot have refused",
          [(d.at("pitch", r4) - d.at("pitch", r4 - h)) / h, (d.at("pitch", r4 + h) - d.at("pitch", r4)) / h,
           d.at("pitch", 0.2) - 1.2, d.at("pitch", 1.0) - 0.7, back == more,
           np.abs(more.scaled(2.0).v - 2.0 * more.v).max(),
           [more.point(k) for k in more.keys()] == [0, 1, 1, 2, 2, 4, 4, 5, 5, 7, 7, 8, 8, 9],
           more.moves()[1] == ("da1", "va1") and more.moves()[8] == ("db2", "vb2") and len(more.moves()) == 10,
           [n for n in more.names() if n and len(n) == 2] == ["P1", "A1", "P4", "B1", "B2", "P7"],
           [k for k, _ in more.rows()] == more.keys(), key_error(more.get, "da2"), key_error(more.get, "vc1"),
           refused(BM.added_points, (2, 3)), refused(BM.added_points, (3, BM.SEG_POINTS[1])),
           BM.added_points(5) == (0, 0), BM.two_segment_order(0, 0) == 3, BM.two_segment_order(2, 0) == (5, 3)],
          [0, 0, 0, 0, 1, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1], 1e-6)
    rr = np.linspace(0.2, 1.0, 81)
    again, res = BM.fit_two_segment(rr, d.at("pitch", rr), 0.2, 1.0, (1, 2))
    d2 = BM.BladeDesign(0.7, 0.14, 1.0, 1.0, {c: again for c in BM.CURVES})
    rf = np.linspace(0.2, 1.0, 2001)
    check("fit_two_segment with the points added finds such a curve again",
          [again.order == (4, 5), np.abs(res).max(), np.abs(d2.prop("pitch")(rf) - d.prop("pitch")(rf)).max()],
          [1, 0, 0], 1e-6)
    p = BM.read_params(msc_file(tmp))
    plain, _ = BM.fit_design(p)
    added, _ = BM.fit_design(p, orders={"pitch": (4, 3), "thickness": (5, 5), "camber": (5, 5), "skew": (3, 4)})
    r0, r1 = BM.fit_report(p, plain), BM.fit_report(p, added)
    for c in ("pitch", "thickness", "camber", "skew"):
        print(f"       {c:9s} 2 segments: largest difference from the file {100 * r0[c][1]:.2f} % of its range; with "
              f"{' and '.join(str(o + 1) for o in added.curves[c].order)} points: {100 * r1[c][1]:.2f} %")
    check("the MSc file fitted with points added (fit_design's orders a pair): closer to the file than the form's "
          "own points (pitch under 0.6 %, thickness and camber under 1 %, skew under 0.2 % of the range); the curves "
          "not named the fits of before",
          [added.curves["pitch"].order == (4, 3), r1["pitch"][1] < 0.006, r1["thickness"][1] < 0.01,
           r1["camber"][1] < 0.01, r1["skew"][1] < 0.002, all(r1[c][1] < r0[c][1] for c in ("pitch", "thickness",
                                                                                            "camber", "skew")),
           added.curves["chord"] == plain.curves["chord"], added.curves["rake"] == plain.curves["rake"]], [1] * 8, 0)
    space = BM.BladeSpace(p, added, free=("pitch", "camber"))
    allv = space.values(added)
    b = dict(zip(space.all_names, space.all_bounds))
    x0 = space.to_vector(added)
    dd = space.to_design(x0)
    rr = np.linspace(added.r0, added.r1, 501)
    check("the design space: 2 more slots for each point added (their fraction within the 1-segment fractions' "
          "bounds, their value within the curve's), free with their curve; the design vector round trip; the fitted "
          "design inside its default bounds",
          [len(space.all_names) - (3 + 6 * 8), len(space) - (8 + 2 + 8 + 8), tuple(b["pitch.da1"]) == BM.D_BOUNDS,
           tuple(b["camber.db2"]) == BM.D_BOUNDS, tuple(b["pitch.va1"]) == tuple(b["pitch.v4"]),
           tuple(b["pitch.d1"]) == BM.SEG_D_BOUNDS, "pitch.va1" in space.names, "skew.vb1" in space.fixed,
           max(np.abs(dd.at(c, rr) - added.at(c, rr)).max() for c in BM.CURVES),
           all(b[n][0] <= allv[n] <= b[n][1] for n in space.all_names)],
          [2 * (1 + 4 + 4 + 1), 0, 1, 1, 1, 1, 1, 1, 0, 1], 1e-14)
    path = BM.write_component(os.path.join(tmp, "points.txt"), p, added, space)
    text = open(path).read()
    ld = BM.load_component(path)
    again = BM.write_component(os.path.join(tmp, "points2.txt"), ld.params, ld.design, ld.space, name="points")
    ld2 = BM.load_component(again)
    third = BM.write_component(os.path.join(tmp, "points3.txt"), ld2.params, ld2.design, ld2.space, name="points")
    lines = [ln.split() for ln in text.splitlines() if ln.startswith("# curve")]
    check("the component file: the curve line gives the points of each segment where some are added ('bezier2 5 "
          "4'), plain 'bezier2' for the form's own, and the title line says so; load_component reads it back (the "
          "same variables, values, bounds, forms) and writes the same lines above the table again; that file read "
          "and written once more: the same bytes",
          [["pitch", "bezier2", "5", "4"] in [ln[2:] for ln in lines], ["chord", "bezier2"] in [ln[2:] for ln in lines],
           ["skew", "bezier2", "4", "5"] in [ln[2:] for ln in lines], "<points of its first segment>" in text,
           ld.space.names == space.names, np.abs(ld.space.to_vector(ld.design) - x0).max(),
           np.abs(ld.space.bounds - space.bounds).max(), ld.space.forms == space.forms,
           setup_lines(again) == setup_lines(path), open(third, "rb").read() == open(again, "rb").read()],
          [1, 1, 1, 1, 1, 0, 0, 1, 1, 1], 1e-9)
    plain_path = BM.write_component(os.path.join(tmp, "plain.txt"), p, plain, BM.BladeSpace(p, plain))
    check("a file with no point added: the curve lines and the title line of before", [
        "<points of its first segment>" in open(plain_path).read(),
        sum(ln.startswith("# curve") and ln.split()[-1] == "bezier2" for ln in open(plain_path).read().splitlines())],
        [0, 6], 0)

    def edited(old, new, name="edited.txt"):
        path2 = os.path.join(tmp, name)
        with open(path2, "w", newline="\n") as fh:
            fh.write(text.replace(old, new))
        return path2
    with open(os.path.join(tmp, "four.txt"), "w", newline="\n") as fh:        # the form's own points, written out
        fh.write("\n".join(ln + " 4 4" if ln.startswith("# curve") and ln.split()[2] == "pitch" else ln
                           for ln in open(plain_path).read().splitlines()) + "\n")
    four = BM.load_component(os.path.join(tmp, "four.txt"))
    check("'bezier2 4 4' reads as plain bezier2; refused: one number, a segment of 3 points, of more than "
          f"{BM.SEG_POINTS[1]}, a text for a number, the points' var lines left under 'bezier2 4 4', a var line of "
          "a point the curve does not have",
          [four.design.curves["pitch"].order == 3,
           refused(BM.load_component, edited("bezier2 5 4", "bezier2 5")),
           refused(BM.load_component, edited("bezier2 5 4", "bezier2 5 3")),
           refused(BM.load_component, edited("bezier2 5 4", f"bezier2 5 {BM.SEG_POINTS[1] + 1}")),
           refused(BM.load_component, edited("bezier2 5 4", "bezier2 5 four")),
           refused(BM.load_component, edited("bezier2 5 4", "bezier2 4 4")),
           refused(BM.load_component, edited("# var    pitch.da1 ", "# var    pitch.da2 "))], [1] * 7, 0)


def test_forms(tmp):
    print("\nthe forms that fit a blade's distributions best (xgeom_from_cad.best_blade_forms)")
    import xgeom_from_cad as FC
    p = BM.read_params(msc_file(tmp))
    forms = FC.best_blade_forms(p)
    r, vals = p.rows()
    errs = {}
    for c, ((seg, order), err) in forms.items():
        cu, _ = BM.fit_form(r, vals[c], r[0], r[-1], seg, None if seg == 2 else order)
        errs[c] = abs(np.abs(BM.curve_at(cu, r[0], r[-1], r) - vals[c]).max() / np.ptp(vals[c]) - err)
    chord = {n: BM.fit_form(r, vals["chord"], r[0], r[-1], 1, n - 1)[0] for n in range(3, FC.MAX_POINTS + 1)}
    chord_err = {n: np.abs(BM.curve_at(cu, r[0], r[-1], r) - vals["chord"]).max() / np.ptp(vals["chord"])
                 for n, cu in chord.items()}
    best_n = min(chord_err, key=chord_err.get)
    picked = forms["chord"][0]
    check("every curve: 2 segments or 1 segment of 3 .. 8 points, the error as refitting in that form gives it, "
          "under 2 % of the range for the MSc polynomials; the chord's pick no worse than the best 1-segment fit "
          "plus the tie band",
          [all(f[0] in [(2, None)] + [(1, n) for n in range(2, FC.MAX_POINTS)] for f in forms.values()),
           max(errs.values()), max(f[1] for f in forms.values()) < 0.02,
           forms["chord"][1] <= chord_err[best_n] + FC.FIT_TIE + 1e-12,
           picked == (2, None) or picked[1] + 1 <= best_n],
          [1, 0, 1, 1, 1], 1e-12)
    import xgeom_blade as XBL
    free0 = set(XBL.BladeAdapter(params=msc_file(tmp))._free0())
    setup, forms2 = FC.blade_setup(msc_file(tmp), os.path.join(tmp, "msc_setup.txt"))
    ad = XBL.BladeAdapter(params=setup)
    got = {c: (ad.segments(c), ad.order(c) if ad.segments(c) == 1 else None) for c in BM.CURVES}
    free = {n.split(".")[0] for n, m in ad.meta.items() if m["free"] and "." in n}
    inside = all(ad.bounds(n)[0] - 1e-9 <= ad.values[n] <= ad.bounds(n)[1] + 1e-9 for n in ad.values)
    check("blade_setup: the set-up file in those forms (the tool reads them back), the variables of the file's "
          "free parameters free (blade_control.FREE when it says none), every value inside its bounds",
          [got == {c: f[0] for c, f in forms2.items()}, forms2 == forms, free == free0, inside,
           len(ad.preview()["problems"])], [1, 1, 1, 1, 0], 0)
    return forms


def test_hub(tmp, table):
    print("\nthe hub (prop_hub.py): the cone with its rounded nose, the design, the files, the CAD part")
    import dataclasses
    from prop_hub import HubProfile
    S = 18.348                                              # a hub as a drawing gives it: model scale mm to full
    hp = HubProfile(0.5 * 86.9 * S, 138.0353, 85.5 * S, x_base=-31.4 * S)
    k = (0.5 * 86.9 * S - 0.5 * 45.9 * S) / (46.0 * S)       # the drawing's cone: through the split radius
    sin_a = k / np.hypot(1.0, k)
    rho = (0.5 * 86.9 * S / k - 85.5 * S) * sin_a / (1.0 - sin_a)          # the sphere through the tip, by hand
    x = np.array([hp.x_base, hp.x_base + 46.0 * S, hp.x_tangent, 0.5 * (hp.x_tangent + hp.x_tip), hp.x_tip])
    check("a conic hub from a drawing (base 797.2, top 138.0, 1568.8 mm): the drawing's cone (its radius at the "
          "split) and the nose sphere worked out by hand, tangent to the cone through the tip; the radius along it",
          [hp.slope / k, hp.rho / rho, hp.radius(x[1]) / (0.5 * 45.9 * S), hp.radius(x[0]) / hp.base,
           hp.radius(x[2]) / hp.top, hp.radius(x[4]), hp.radius(x[3]) < hp.top, hp.radius(hp.x_tip + 1.0),
           hp.outline(60)[-1, 1], hp.scaled(0.001).rho / rho * 1000.0], [1, 1, 1, 1, 1, 0, 1, 0, 0, 1], 1e-6)
    cyl = HubProfile(0.126, None, 0.625)
    bad = [refused(HubProfile, 100.0, 120.0, 300.0), refused(HubProfile, 0.0, None, 1.0),
           refused(HubProfile, 100.0, 50.0, -1.0)]
    check("a cylinder centred on x = 0 (its radius inside, 0 outside); refused: a top radius above the base, no "
          "radius, no height", [cyl.x_base, cyl.x_tip, cyl.radius(0.0), cyl.radius(0.4), len(cyl.outline())] + bad,
          [-0.3125, 0.3125, 0.126, 0.0, 4, 1, 1, 1], 1e-12)

    p = BM.read_params(msc_file(tmp, table))
    d, _ = BM.fit_design(p, segments=ONE)
    dc = d.with_hub("cone", base=0.2, top=0.07, x=-0.4)
    ext = BM.root_extension(dc, p)
    a, b = BM.root_extent(dc, p)
    a2, b2 = BM.root_extent(dc, p, r=(dc.hub_radius - ext) / dc.radius)
    r_min = dc.hub.min_radius(a2, b2)
    check("a design with the cone: the slots hub_base, hub_top, hub_x after the three globals; the blade root "
          "extended into the hub to the margin under its smallest radius there (at the extended section's own "
          "axial extent); no problem; the cylinder again drops them",
          [BM.BladeSpace(p, dc).all_names[:6] == list(BM.GLOBAL_SLOTS + BM.HUB_SLOTS), dc.hub_shape == "cone",
           d.hub_shape == "cylinder", ext > 0.0, (dc.hub_radius - ext) < r_min, r_min - (dc.hub_radius - ext),
           b2 - a2 > 0.0 and (a2, b2) != (a, b), len(BM.design_checks(dc, p)[0]), BM.root_extension(d, p),
           len(dc.with_hub("cylinder").hub_slots())],
          [1, 1, 1, 1, 1, max(BM.ROOT_MARGIN * (dc.radius - dc.hub_radius), BM.ROOT_MARGIN_M), 1, 0, 0, 3], 1e-6)
    short = d.with_hub("cone", base=0.126, top=0.05, x=-0.1)       # the base plane under the blade root
    prob = BM.design_checks(short, p)[0]
    check("a cone that does not reach under the whole root: a problem (no CAD)",
          [len(prob), "does not reach under" in prob[0]], [1, 1], 0)
    sp = BM.BladeSpace(p, dc, free=("hub_top", "hub_x"))
    vals = sp.values(dc)
    vals.update(hub_top=0.05, hub_x=-0.35)
    d2 = sp.design_of(vals)
    s3, d3 = BM.BladeSpace.from_dict(p, sp.to_dict(d2))
    check("hub_top and hub_x free: the design from the vector, the set-up record read back with the cone",
          [sp.names == ["hub_top", "hub_x"], d2.hub_top, d2.hub_x, d2.hub_base, d3.hub_top, d3.hub_x, d3.hub_base,
           s3.names == sp.names], [1, 0.05, -0.35, 0.2, 0.05, -0.35, 0.2, 1], 1e-12)
    comp = os.path.join(tmp, "cone.txt")
    BM.write_component(comp, p, d2, sp, {"part": "half", "sections": 40})
    ld = BM.load_component(comp)
    text = open(comp).read()
    tab_file = os.path.join(tmp, "cone_table.txt")
    BM.write_params(tab_file, BM.design_params(ld.design, ld.params))
    pd = BM.read_params(tab_file)
    lines = [l for l in open(tab_file).read().splitlines() if not l.startswith("# hub_x_m")]
    with open(os.path.join(tmp, "two.txt"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    check("the component file: hub_base_m, hub_top_m, hub_x_m and the var lines; the part setting; read back "
          "exactly; a table file carries the keys too; two of the three keys refused",
          ["# hub_top_m     0.05" in text, "# var    hub_x" in text, ld.settings["part"] == "half",
           ld.design.hub_top, ld.design.hub_x, ld.design.hub_base, ld.space.names == sp.names,
           pd.hub_top, pd.hub_x, pd.hub_cone, refused(BM.read_params, os.path.join(tmp, "two.txt"))],
          [1, 1, 1, 0.05, -0.35, 0.2, 1, 0.05, -0.35, 1, 1], 1e-12)
    test_hub_extends(tmp, p, d, dc)
    parts = [BM.cad_part({"part": s}, 6) for s in ("whole", "half", "sector")] + [BM.cad_part({}, 6)]
    check("cad_part: whole (6 blades), half (3), sector (1), the default sector; half of 5 blades refused, an "
          "unknown part refused",
          [parts[0] == ("whole", 6), parts[1] == ("half", 3), parts[2] == ("sector", 1), parts[3] == ("sector", 1),
           refused(BM.cad_part, {"part": "half"}, 5), refused(BM.cad_part, {"part": "all"}, 6)], [1] * 6, 0)
    rec = BM.design_record(d2, p)["globals"]
    check("design.json's globals: the hub's shape, radii, base x and the root extension",
          [rec["hub_shape"] == "cone", rec["hub_top_m"], rec["hub_x_m"], rec["root_extension_m"] > 0], [1, 0.05, -0.35, 1],
          1e-12)

    # the section shape per r/R (blade_sections.py): the same table at three radii is the plain surface
    from blade_sections import SectionsBladeSurface, read_tables
    tab = open(table).read()
    tables = os.path.join(tmp, "tables.dat")
    with open(tables, "w") as fh:
        fh.write("# three copies of one table\n" + "".join(f"# r/R {r}\n{tab}" for r in (0.2, 0.6, 1.0)))
    pt = dataclasses.replace(p, section_tables=tables)
    bs0, bs1 = BM.blade_surface(d, p), BM.blade_surface(d, pt)
    rng = np.random.default_rng(3)
    xi, eta = rng.random(200), rng.random(200)
    diff = np.abs(bs1.b(xi, eta) - bs0.b(xi, eta)).max()
    comp2 = os.path.join(tmp, "tables.txt")
    BM.write_component(comp2, pt, d, BM.BladeSpace(pt, d), None)
    ld2 = BM.load_component(comp2)
    check("section tables: SectionsBladeSurface with one shape at three radii is BladeSurface; the component file "
          "names the file and reads it back; a missing file refused",
          [isinstance(bs1, SectionsBladeSurface), diff, len(read_tables(tables)), "section_tables tables.dat" in
           open(comp2).read(), os.path.basename(ld2.params.tables_path()) == "tables.dat",
           refused(BM.load_component, _without_tables(comp2, tmp))], [1, 0, 3, 1, 1, 1], 1e-7)


def test_hub_measure():
    print("\nthe hub measured from a file's faces (blade_extraction.measure_hub_faces, 10 Dec 2026)")
    import cad_kernel as CK
    if not CK.available():
        print("       skipped: no pythonocc-core or cadquery-ocp")
        return
    import blade_extraction as BX
    import prop_hub as PH
    cone = PH.hub_solid(PH.HubProfile(200.0, 70.0, 800.0, -400.0))          # mm: the base plane at x -400
    turned = CK.transformed(cone, np.diag([-1.0, -1.0, 1.0]), np.zeros(3))   # its nose towards -x
    cyl = CK.cylinder((-312.5, 0.0, 0.0), (1.0, 0.0, 0.0), 126.0, 625.0)
    truncated = CK.revolve(CK.planar_face(CK.wire([CK.line_edge(p, q) for p, q in (
        ((0, 0, 0), (0, 200, 0)), ((0, 200, 0), (800, 70, 0)), ((800, 70, 0), (800, 0, 0)), ((800, 0, 0), (0, 0, 0)))])),
        (0, 0, 0), (1, 0, 0), 2 * np.pi)                                       # a cone without the rounded nose
    m1, m2, m3 = (BX.measure_hub_faces(CK.faces(s)) for s in (cone, turned, cyl))
    m4 = BX.measure_hub_faces(CK.faces(truncated))
    blade_face = CK.surface_face(np.array([[[x, 50.0 + 20.0 * y + 5.0 * x * y, 10.0 * x] for x in (0.0, 1.0, 2.0, 3.0)]
                                           for y in (0.0, 1.0, 2.0, 3.0)]), [0.0] * 4 + [1.0] * 4, [0.0] * 4 + [1.0] * 4)
    check("measure_hub_faces: a cone with its rounded nose (base radius 200, top 70, 800 long, the base plane at "
          "x -400) back to the mm, its nose either way along x; a cylinder (radius 126, 625 long); a cone without "
          "the nose does not fit the model (not taken); the faces of revolution found whatever their slope, a "
          "blade-like face not; no faces, None",
          [m1["shape"] == "cone", m1["base"], m1["top"], m1["height"], m1["x_base"], m1["x_tip"], m1["fit"] < 1e-4,
           m2["x_base"], m2["x_tip"], m2["top"], m3["shape"] == "cylinder", m3["base"], m3["height"],
           m3["fits"], m4["fits"], all(BX.revolved_face(f) or CK.surface_kind(f) == "plane" for f in CK.faces(cone)),
           BX.revolved_face(blade_face), BX.measure_hub_faces([]) is None],
          [1, 200, 70, 800, -400, 400, 1, 400, -400, 70, 1, 126, 625, 1, 0, 1, 0, 1], 1e-6)
    print(f"       the cone without its nose: the model {m4['fit']:.1f} mm off ({100 * m4['fit'] / m4['base']:.1f} % of "
          f"its base radius; taken within {100 * BX.HUB_FIT:g} %)")


def test_root(tmp, table):
    print("\nthe root on its hub (blade_modify.root_on_hub): no root that is not completely on or inside the hub")
    import dataclasses
    p = BM.read_params(msc_file(tmp, table))
    d, _ = BM.fit_design(p, segments=ONE)

    def with_curve(design, name, fn):
        e = design.copy()
        c = e.curves[name]
        e.curves[name] = BM.BladeCurve(c.u, fn(np.array(c.v, dtype=float)))
        return e

    surf = BM.section_surface(d, p)
    root = BM.section_at(surf, d.r0, 600)
    a, b = BM.root_extent(d, p)
    ds = with_curve(d, "skew", lambda v: v + 20.0)                  # the whole blade 20 deg more skew
    a_s, b_s = BM.root_extent(ds, p)
    shift = np.deg2rad(20.0) * float(ds.prop("pitch")(ds.r0)) * ds.diameter / (2.0 * np.pi)   # theta_s P / (2 pi)
    para_r, para_s = (BM.blade_points(q, p)[0][:53] for q in (d, ds))   # para.py's root section, of each
    turn = np.arctan2(para_s[:, 1], para_s[:, 2]) - np.arctan2(para_r[:, 1], para_r[:, 2])
    check("root_extent: the root section's axial extent on the blade's surface, the CAD's (every point at the "
          "root radius; 600 points and 240 agree to 0.02 mm); 20 deg more skew moves it along the axis by the "
          "skew-induced rake, theta_s P / (2 pi). para.py's root section follows since 4 Dec 2026 (it was built "
          "at skew 0 whatever the root's skew): the same shift along the axis, turned 20 deg about it, and its "
          "extent the surface's within 0.5 mm",
          [np.abs(np.hypot(root[:, 1], root[:, 2]) - d.hub_radius).max(), root[:, 0].min() - a, root[:, 0].max() - b,
           abs(a_s - a) - shift, abs(b_s - b) - shift, np.abs(np.abs(para_s[:, 0] - para_r[:, 0]) - shift).max(),
           np.abs(np.abs(turn) - np.deg2rad(20.0)).max(), abs(para_s[:, 0].min() - a_s) < 5e-4,
           abs(para_s[:, 0].max() - b_s) < 5e-4],
          [0, 0, 0, 0, 0, 0, 0, 1, 1], 2e-5)

    dc = d.with_hub("cone", base=0.2, top=0.07, x=-0.4)
    margin = max(BM.ROOT_MARGIN * (dc.radius - dc.hub_radius), BM.ROOT_MARGIN_M)
    rows = []
    for design in (dc, with_curve(dc, "skew", lambda v: v - 40.0)):       # the second lies forward, where the
        info = BM.root_on_hub(design, p)                                  # cone is wider: a shallower extension
        sf = BM.section_surface(design, p)
        r_b = design.hub_radius - info["extension"]
        end = BM.section_at(sf, r_b / design.radius)
        less = BM.section_at(sf, (r_b + 0.02 * margin) / design.radius)   # a little less deep: not inside
        fp = info["footprint"]
        rows.append([len(info["problems"]), (design.hub.radius(end[:, 0]) - r_b).min() - margin,
                     (design.hub.radius(less[:, 0]) - r_b - 0.02 * margin).min() < margin,
                     np.abs(np.hypot(fp[:, 1], fp[:, 2]) - design.hub.radius(fp[:, 0])).max(),
                     info["gap_deg"] > 1.0, info["extension"] - BM.root_extension(design, p)])
    check("a conic hub: the blade runs below its root to the least depth that puts the whole section it ends on "
          "the margin inside the hub (every point of it; a little less deep and it is not); the footprint, where "
          "the blade's surface leaves the hub, lies on the hub; no problem. With 40 deg less skew the same",
          rows, [[0, 0, 1, 0, 1, 0]] * 2, 1e-7)
    print(f"       the root extension {1000 * BM.root_extension(dc, p):.1f} mm; with 40 deg less skew "
          f"{1000 * BM.root_extension(with_curve(dc, 'skew', lambda v: v - 40.0), p):.1f} mm (the root further "
          f"forward, where the cone is wider)")

    aft = BM.design_problems(with_curve(dc, "skew", lambda v: v + 20.0), p)
    cyl = BM.design_problems(with_curve(d, "skew", lambda v: v + 40.0), p)
    over_c = BM.root_on_hub(with_curve(dc, "thickness", lambda v: 1.5 * v), p)
    over_y = BM.root_on_hub(with_curve(d, "thickness", lambda v: 2.5 * v), p)
    z7 = BM.root_on_hub(d, BM.with_blades(p, 7))
    check("problems (no CAD, no sample): a root with skew that reaches past the hub's end, on the cone and on the "
          "cylinder (where the root is: its own skew counts); the blades' roots overlapping on the hub (a thicker "
          "root: the footprint leaves its 360/Z sector), on both; 7 blades of the MSc root still fit",
          [len(aft), "does not reach under the whole blade root" in aft[0], len(cyl),
           "does not cover the blade root" in cyl[0], len(over_c["problems"]), over_c["gap_deg"] < 1.0,
           "roots overlap on the hub" in over_c["problems"][0], len(over_y["problems"]), over_y["gap_deg"] < 1.0,
           len(z7["problems"]), 1.0 < z7["gap_deg"] < BM.root_on_hub(d, p)["gap_deg"]],
          [1, 1, 1, 1, 1, 1, 1, 1, 1, 0, 1], 0)

    import prop_hub as PH

    class Centre:                                           # a sector's centre curve p_h(x), as hub_new's spline
        def __init__(self, x0, x1, fn):
            self.x, self.fn = np.array([x0, x1]), fn

        def __call__(self, x):
            return self.fn(np.asarray(x, dtype=float))

    flat, helix = Centre(0.0, 1.0, lambda x: 0.0 * x), Centre(0.0, 1.0, lambda x: np.radians(80.0) * (x - 0.5))
    rad = np.radians
    t_in = PH.seam_turn(rad(90.0), flat, rad(70.0), 0.0, 1.0, 6)          # the wedge 40 .. 100 deg: the seam in it
    t_half = PH.seam_turn(rad(90.0), flat, rad(-60.0), 0.0, 1.0, 6, 3)    # half a propeller: -90 .. 90 deg
    t_helix = PH.seam_turn(rad(90.0), helix, rad(20.0), 0.0, 1.0, 6)      # a helical wedge: -50 .. 90 deg over x
    check("the hub's seam and the sector (prop_hub.seam_turn; 4 Dec 2026: the same faces in every design): a seam "
          "outside the wedge leaves the hub as it is (turn 0), a degree clear of it too; a seam inside it, or "
          "within half a degree of it, is turned to the angle opposite the wedge's middle (turn_x takes theta to "
          "theta - turn), for one blade, for half a propeller and for a wedge that winds along the hub; a wedge "
          "all the way round the hub: no turn",
          [PH.seam_turn(rad(90.0), flat, rad(0.0), 0.0, 1.0, 6), PH.seam_turn(rad(90.0), flat, rad(59.0), 0.0, 1.0, 6),
           np.degrees(rad(90.0) - t_in) % 360.0 - 250.0, np.degrees(rad(90.0) - t_half) % 360.0 - 180.0,
           np.degrees(rad(90.0) - t_helix) % 360.0 - 200.0,
           PH.seam_turn(rad(90.0), flat, rad(59.6), 0.0, 1.0, 6) != 0.0,
           PH.seam_turn(rad(90.0), Centre(0.0, 1.0, lambda x: rad(320.0) * x), 0.0, 0.0, 1.0, 6)],
          [0, 0, 0, 0, 0, 1, 0], 1e-9)

    steep = with_curve(dc, "chord", lambda v: np.r_[0.02, v[1:]])       # the chord falls steeply to the root
    r_s = BM.root_on_hub(steep, p)
    hub_only = dataclasses.replace(dc, hub_height=0.3)
    check("a root whose distributions run away under it (the blade finds no section inside the hub, or one with no "
          "positive chord, thickness or pitch) and a hub that ends under the root: problems, each naming the root "
          "or the hub; without the hub (hub N) nothing is asked of the root",
          [len(r_s["problems"]) > 0, any(w in r_s["problems"][0] for w in ("root", "hub")),
           len(BM.root_on_hub(hub_only, p)["problems"]) > 0, len(BM.design_checks(hub_only, p, hub=False)[0])],
          [1, 1, 1, 0], 0)


def test_hub_extends(tmp, p, d, dc):
    """Which end of the hub moves when its height changes (hub_extends, 26 Nov 2026): the cylinder d (centred) and
    the cone dc, in the design space, the component file and the checks."""
    def ends(design):
        return [design.hub_front, design.hub_front + design.hub_height]
    h = d.hub_height
    check("the end that moves with the hub height: the hub's own (the cylinder both, the cone aft) unless named; "
          "fore, aft, both named in any case; another word refused",
          [BM.hub_extends_of(d) == "both", BM.hub_extends_of(dc) == "aft", BM.hub_extends_of(d, "Fore") == "fore",
           BM.hub_extends_of(dc, "both") == "both", refused(BM.hub_extends_of, d, "sideways")], [1] * 5, 0)
    got = []
    for design in (d, dc):
        for end in (None, "fore", "aft", "both"):
            sp = BM.BladeSpace(p, design, free=("hub_height",), hub_extends=end)
            x = sp.to_vector(design)
            x[sp.names.index("hub_height")] = h + 0.2
            got.append(ends(sp.to_design(x)) + [sp.to_design(x).hub_x is None])
    x0, x1 = ends(d)
    c0, c1 = ends(dc)
    check("the space, the hub height 0.2 m more (an optimiser): the cylinder's own (both) and both 0.1 m each way "
          "(still centred: no hub_x), fore the upstream end 0.2 m, aft the tip 0.2 m; the cone's own (aft) the tip, "
          "fore its base plane, both half each (its base x held follows)",
          got, [[x0 - 0.1, x1 + 0.1, 1], [x0 - 0.2, x1, 0], [x0, x1 + 0.2, 0], [x0 - 0.1, x1 + 0.1, 1],
                [c0, c1 + 0.2, 0], [c0 - 0.2, c1, 0], [c0, c1 + 0.2, 0], [c0 - 0.1, c1 + 0.1, 0]], 1e-12)
    sp = BM.BladeSpace(p, dc, free=("hub_height", "hub_x"), hub_extends="fore")
    x = sp.to_vector(dc)
    x[sp.names.index("hub_height")], x[sp.names.index("hub_x")] = h + 0.2, -0.45
    check("the cone's base x free as well: the vector sets it (the end named moves only what is held)",
          ends(sp.to_design(x)), [-0.45, -0.45 + h + 0.2], 1e-12)
    shifted = d.copy()
    shifted.hub_x = -0.25                                  # a cylinder from x -0.25, its height as before
    sp = BM.BladeSpace(p, shifted, free=("hub_height",), hub_extends="fore")
    path = BM.write_component(os.path.join(tmp, "cyl_fore.txt"), p, shifted, sp, {"hub_extends": "fore"})
    text = open(path).read()
    ld = BM.load_component(path)
    again = BM.write_component(os.path.join(tmp, "cyl_fore_again.txt"), ld.params, ld.design, ld.space, ld.settings,
                               "cyl_fore")
    centred = BM.write_component(os.path.join(tmp, "cyl.txt"), p, d, BM.BladeSpace(p, d))
    table = BM.write_params(os.path.join(tmp, "cyl_table.txt"), BM.design_params(shifted, p))
    bad = text.replace("# hub_extends   fore", "# hub_extends   sideways")
    with open(os.path.join(tmp, "cyl_bad.txt"), "w") as fh:
        fh.write(bad)
    try:
        BM.load_component(os.path.join(tmp, "cyl_bad.txt"))
        said = ""
    except ValueError as exc:
        said = str(exc)
    check("a cylinder off-centre in the component file: hub_x_m alone (its upstream end) and the setting hub_extends; "
          "read back (the space's end fore), written again the same header and var lines; a centred one has "
          "neither; a table file carries hub_x_m too; an end that is none refused, naming the file",
          ["# hub_x_m       -0.25\n" in text, "# hub_extends   fore\n" in text, ld.design.hub_x,
           ld.design.hub_top is None, ld.space.hub_extends == "fore", setup_lines(again) == setup_lines(path),
           "hub_x_m" in open(centred).read() or "hub_extends" in open(centred).read(), BM.read_params(table).hub_x,
           "cyl_bad.txt: hub_extends is fore, aft or both, not 'sideways'" in said],
          [1, 1, -0.25, 1, 1, 1, 0, -0.25, 1], 1e-12)
    a, b = BM.root_extent(d, p)
    far = d.copy()
    far.hub_x = b - 0.1                                    # the cylinder starts behind the blade root
    prob = BM.design_checks(far, p)[0]
    check("a cylinder that no longer covers the blade root: a problem that says where the hub is",
          [len(prob), "does not cover the blade root" in prob[0], f"the hub from {1000 * (b - 0.1):.0f} to" in prob[0],
           len(BM.design_checks(shifted, p)[0])], [1, 1, 1, 0], 0)


def _without_tables(comp, tmp):
    """A copy of a component file whose section tables file does not exist."""
    path = os.path.join(tmp, "no_tables.txt")
    with open(comp) as src, open(path, "w") as dst:
        dst.write(src.read().replace("section_tables tables.dat", "section_tables gone.dat"))
    return path


def test_geometry(tmp, table):
    print("\nthe geometry (MSc code: para.py, BladeSurface)")
    if not os.path.exists(table):
        print(f"       skipped: no section table {table}")
        return False
    import x_blade_new as XB
    from para import para
    p = BM.read_params(msc_file(tmp, table))
    st = BM.r_stations(XB.R_VALUES[0])
    check(f"r_stations({XB.R_VALUES[0]:g}) are x_blade_new.R_VALUES",
          [st.shape == XB.R_VALUES.shape, np.abs(st - XB.R_VALUES).max() if st.shape == XB.R_VALUES.shape else 1],
          [1, 0], 0)
    props = tuple(p.spline(c) for c in ("camber", "pitch", "chord", "thickness", "skew", "rake"))
    pts = para(*props, st, 0, write_dat=False, d=p.diameter, airfoil_path=p.section_path())
    ref = para(XB.BASE_MAX_CAMBER, XB.BASE_PITCH, XB.BASE_CHORD, XB.BASE_MAX_THICKNESS, XB.BASE_SKEW_ANGLE,
               XB.BASE_RAKE, XB.R_VALUES, 0, write_dat=False, airfoil_path=p.section_path())
    check("para.py on the file's splines = para.py on the polynomials (m)", np.abs(pts - ref).max(), 0.0, 2e-5)
    from scipy.spatial import cKDTree
    from rot_axis import rot_axis
    p2 = ref @ rot_axis(np.array([1, 0, 0]), np.deg2rad(72))
    gap_xb = min(float(np.min(cKDTree(p2).query(ref, k=1)[0])), float(np.min(cKDTree(ref).query(p2, k=1)[0])))
    check("clearance = X_blade's check (m)", BM.clearance(ref, 5) - gap_xb, 0.0, 1e-15)
    design, _ = BM.fit_design(p)
    bs = BM.blade_surface(design, p)
    eta = np.linspace(bs.eta_min, 1.0, 40)
    xi = np.linspace(0.0, 0.5, 40)
    check("BladeSurface of the design: TE and tip closed (m)",
          [np.abs(bs.b(0.0, eta) - bs.b(1.0, eta)).max(), np.abs(bs.b(xi, 1.0) - bs.b(1.0 - xi, 1.0)).max()], 0.0, 1e-12)
    probs = BM.design_problems(design, p)
    bad = design.copy()
    bad.curves["chord"] = bad.curves["chord"].scaled(-1.0)
    short, wide = design.copy(), design.copy()
    short.hub_height = 0.2
    wide.hub_radius = 0.95 * design.radius
    check("problems: none for the fitted design; a negative chord, a large clearance limit, a short hub, a hub "
          "radius near the tip found",
          [len(probs), "chord not positive" in " ".join(BM.design_problems(bad, p)),
           "apart" in " ".join(BM.design_problems(design, p, clearance_mm=1e4)),
           "does not cover the blade root" in " ".join(BM.design_problems(short, p)),
           "hub radius" in " ".join(BM.design_problems(wide, p)),
           len(BM.design_problems(short, p, hub=False))], [0, 1, 1, 1, 1, 0], 0)
    big = design.copy()
    big.radius *= 1.1
    big.hub_radius *= 1.2
    pb, sb = BM.blade_points(big, p)
    rad = np.hypot(pb[:, 1], pb[:, 2]).reshape(-1, 53)
    frac = np.linspace(0.0, 1.0, 11)
    check("blade and hub radius: the root and tip sections at them (mm), the curves stretched over the span",
          [1000.0 * rad[0].mean() - 1200.0 * design.hub_radius, 1000.0 * rad[-1].mean() - 1100.0 * design.radius,
           max(np.abs(big.at(c, big.r0 + frac * (big.r1 - big.r0)) - design.at(c, design.r0 + frac * (
               design.r1 - design.r0))).max() for c in BM.CURVES)], 0.0, 1e-6)
    res = BM.write_case(tmp, "t", design, p, BM.BladeSpace(p, design, free=("pitch",)), cad=False)
    secs = [b for b in open(res["paths"]["xcad_m.dat"]).read().split("#")[1:]]
    pts_back = np.loadtxt(res["paths"]["xcad_m.dat"], comments="#")
    q = BM.read_params(res["paths"]["component"])
    check(f"write_case: XCAD points ({BM.SECTIONS} sections of 53, as para.py), the component file, the JSON, "
          "the plot",
          [len(secs), pts_back.shape[0], q.blades, json.load(open(res["paths"]["design.json"]))["globals"]["blades"],
           os.path.exists(res["paths"]["check"])], [BM.SECTIONS, BM.SECTIONS * 53, 5, 5, 1], 0)
    res_b = BM.write_case(tmp, "big", big, p, cad=False, plot=False)
    qb = BM.read_params(res_b["paths"]["component"])
    lb = BM.load_component(res_b["paths"]["component"])
    check("write_case of a bigger blade and hub: the component file has its D, root r/R, hub height, its curves "
          "(every variable held)",
          [qb.diameter - big.diameter, qb.root_r - big.r0, qb.hub_height - big.hub_height,
           max(np.abs(lb.design.at(c, lb.design.r0 + frac * (lb.design.r1 - lb.design.r0))
                      - big.at(c, big.r0 + frac * (big.r1 - big.r0))).max() for c in BM.CURVES), len(lb.space.names)],
          0.0, 1e-8)
    s = BM.section_stations(0.17, 57, 0.93, 14)
    s2 = BM.section_stations(0.2, 30, 0.9, 8)
    check("section_stations: 57 from the root to the tip, 14 from r/R 0.93 closer together, even below",
          [len(s), s[0], s[-1], s[43], np.ptp(np.diff(s[:44])), np.all(np.diff(s[43:]) > 0),
           np.all(np.diff(np.diff(s[43:])) < 0), len(s2), s2[0], s2[22], s2[-1]],
          [57, 0.17, 1.0, 0.93, 0.0, 1, 1, 30, 0.2, 0.9, 1.0], 1e-12)
    out = [refused(BM.section_stations, *args)
           for args in ((0.17, 20, 0.1, 5), (0.17, 20, 1.0, 5), (0.17, 10, 0.93, 10), (0.17, 10, 0.93, 1))]
    check("section_stations refuses a band outside the blade, too few sections", out, [1, 1, 1, 1], 0)
    res2 = BM.write_case(tmp, "t30", design, p, cad=False, settings={"sections": 30, "tip_sections": 8}, plot=False)
    secs2 = open(res2["paths"]["xcad_m.dat"]).read().split("#")[1:]
    rec2 = json.load(open(res2["paths"]["design.json"]))
    check("write_case with 30 sections (8 in the tip band): 30 in the file; the clearance as before",
          [len(secs2), res2["sections"], rec2["settings"]["sections"], res2["clearance_mm"] - res["clearance_mm"]],
          [30, 30, 30, 0], 0)
    return True


def test_adapter(tmp, table):
    print("\nthe tool's blade adapter (xgeom_blade.py)")
    import xgeom_blade as XBL
    path = msc_file(tmp, table)
    ad = XBL.BladeAdapter(params=path)
    check("starts with 2-segment curves, pitch and chord free: 16 of 51 variables",
          [ad.n_free()[0], ad.n_free()[1], all(ad.segments(c) == 2 for c in BM.CURVES)], [16, 51, 1], 0)
    v = ad.set("pitch.v4", 99.0)
    check("set clamps to the bounds", v, ad.bounds("pitch.v4")[1], 0)
    ad.set_bounds("chord.w56", 0.1, 1.5)
    w_lo = ad.bounds("chord.w56")[0]
    ad.set_free("skew.v7", True)
    no_order = refused(ad.set_order, "chord", 6)
    msg1 = ad.set_segments("chord", 1)
    msg2 = ad.set_order("chord", 6)
    msg3 = ad.set_segments("pitch", 1)                    # pitch was changed above: its present shape kept
    check("bounds, a free flag, order refused at 2 segments; chord (as fitted) to 1 segment, 7 control points "
          "(free), fitted to the file; pitch (changed) fitted to its shape",
          [w_lo, ad.is_free("skew.v7"), no_order, ad.segments("chord"), ad.order("chord"), ad.n_free("chord")[0],
           msg1.startswith("fitted to the parameter file"), msg2.startswith("fitted to the parameter file"),
           BM.fit_report(ad.params, ad.design)["chord"][1] < 0.01, msg3.startswith("fitted to the curve as it was")],
          [0.1, 1, 1, 1, 6, 12, 1, 1, 1, 1], 0)
    print(f"       {msg1}; {msg2}; pitch: {msg3}")
    msg4 = ad.set_form("thickness", 1, 4)                    # From CAD puts a curve in its best form this way
    form4 = (ad.segments("thickness"), ad.order("thickness"))
    msg5 = ad.set_form("thickness", 2)
    bad_form = refused(ad.set_form, "thickness", 1, 0)
    check("set_form: thickness as 1 segment of 5 points, then 2 segments again, fitted to the file each time "
          "(the error said); order 0 refused",
          [msg4.startswith("fitted to the parameter file"), "% of its range" in msg4, form4 == (1, 4),
           ad.segments("thickness"), msg5.startswith("fitted to the parameter file"), bad_form], [1, 1, 1, 2, 1, 1], 0)
    pv = ad.preview(skeleton=True)
    check(f"preview: no problems, 6 sections, {BM.SECTIONS} sections in the skeleton",
          [len(pv["problems"]), np.shape(pv["sections"])[0], np.shape(pv["skeleton"])[0]], [0, 6, BM.SECTIONS], 0)
    ad.set("hub_radius", 0.13)
    ad.set("radius", 0.72)
    pv2 = ad.preview()
    ad.set_bounds("hub_height", 0.1, 2.0)
    ad.set("hub_height", 0.2)
    pv3 = ad.preview()
    ad.set("hub_height", 1.0)
    check("globals: hub radius 0.13 m, R 0.72 m (root r/R follows), a 0.2 m hub is a problem",
          [ad.design.r0, ad.row_info("hub_radius") == f"r/R {0.13 / 0.72:.3f}", len(pv2["problems"]),
           "does not cover" in " ".join(pv3["problems"])], [0.13 / 0.72, 1, 0, 1], 1e-12)
    ad.set_sections(40, 0.9, 10)
    no_sec = refused(ad.set_sections, 12, 0.9, 12)
    pv = ad.preview(skeleton=True)
    check("set_sections: 40 sections in the skeleton, a bad set refused",
          [np.shape(pv["skeleton"])[0], no_sec, ad.settings["tip_sections"]], [40, 1, 10], 0)
    sp = ad.save_file(os.path.join(tmp, "setup.txt"))
    ld = BM.load_component(sp)
    s2, d2 = ld.space, ld.design
    ad2 = XBL.BladeAdapter(params=sp)
    check("Save set-up (a component file): load_component and the adapter read it back (forms, globals, sections; "
          "to the figures written)",
          [s2.names == ad.free_space().names, np.abs(s2.to_vector(d2) - ad.free_space().to_vector(ad.design)).max(),
           max(abs(ad2.values[k] - ad.values[k]) for k in ad.values), ad2.n_free() == ad.n_free(),
           ad2.segments("chord"), ad2.design.radius, ad2.settings["sections"] == 40],
          [1, 0, 0, 1, 1, 0.72, 1], 1e-8)
    saved = BM.write_params(os.path.join(tmp, "saved.txt"), BM.design_params(ad.design, ad.params))
    ad3 = XBL.BladeAdapter(params=saved)
    for c in BM.CURVES:                                    # the same forms (a curve as fitted: from the file)
        ad3.set_segments(c, ad.segments(c))
    rr = np.linspace(ad.design.r0, ad.design.r1, 501)
    check("the design as a table file, then Load: the globals, the curves fitted again to it (fraction of range)",
          [ad3.design.radius - 0.72, ad3.design.hub_radius - 0.13]
          + [np.abs(ad3.design.prop(c)(rr) - ad.design.prop(c)(rr)).max() / np.ptp(ad.design.prop(c)(rr))
             for c in BM.CURVES], 0.0, 0.01)
    gap5 = ad.preview()["clearance_mm"]
    no_z = [refused(ad.set_blades, z) for z in (1, 8, 4.5)]
    ad.set_blades(7)
    pv7 = ad.preview()
    sp7 = ad.save_file(os.path.join(tmp, "setup7.txt"))
    s7 = BM.load_component(sp7).space
    ad7 = XBL.BladeAdapter(params=sp7)
    p7 = BM.read_params(BM.write_params(os.path.join(tmp, "z7.txt"), BM.design_params(ad.design, ad.params)))
    check("blades Z: 1, 8 and 4.5 refused (2 to 7); 7: the blades closer, the set-up and a table file of the "
          "design keep 7, the adapter that loads the set-up starts with 7",
          no_z + [pv7["clearance_mm"] < gap5, s7.params.blades, ad7.params.blades, ad7.file_blades, p7.blades],
          [1, 1, 1, 1, 7, 7, 7, 7], 0)
    print(f"       blades {gap5:.1f} mm apart with 5, {pv7['clearance_mm']:.1f} mm with 7")
    ad.settings["clearance_mm"] = pv7["clearance_mm"] + 10.0       # closer than the clearance: interfering
    pvw = ad.preview()
    res = BM.write_case(tmp, "warn", ad.design, ad.params, cad=False, settings=ad._case_settings(), plot=False)
    rec = json.load(open(res["paths"]["design.json"]))
    strict = BM.design_problems(ad.design, ad.params, ad.settings["clearance_mm"])
    check("blades closer than the clearance: a warning, not a problem (the tool builds the CAD); design.json "
          "records it; design_problems (the optimiser's check) still rejects the design",
          [len(pvw["problems"]), len(pvw["warnings"]), "interfere" in pvw["warnings"][0], len(res["problems"]),
           len(rec["warnings"]), len(strict)], [0, 1, 1, 0, 1, 1], 0)
    ad.settings["clearance_mm"] = BM.CLEARANCE_MM
    msg = ad.set_hub_shape("cone")
    rows = [r.name for r in ad.global_rows()]
    pv = ad.preview()
    ad.set_bounds("hub_x", -0.9, 0.1)
    ad.set("hub_x", -0.2)
    held = [ad.is_free(n) for n in BM.HUB_SLOTS]
    hub_x = ad.get("hub_x")
    part = ad.set_part("whole")
    bad_part = refused(ad.set_part, "half")                  # 7 blades: no half
    ad.set_blades(6)
    half = ad.set_part("half")
    comp = ad.save_file(os.path.join(tmp, "cone_gui.txt"))
    ad2 = XBL.BladeAdapter(params=comp)
    ad.set_hub_shape("cylinder")
    check("the adapter: the hub a cone (six global rows, its variables held, a negative hub_x allowed), the "
          "preview's hub outline, CAD part whole, half refused with 7 blades and allowed with 6; the set-up saved "
          "and read back with the cone and the part; a cylinder again",
          [msg.startswith("cone"), rows == list(BM.GLOBAL_SLOTS + BM.HUB_SLOTS), pv["hub_shape"] == "cone",
           pv["hub_outline"].shape[1], any(held), hub_x, part == "whole", bad_part,
           half == "half", ad2.design.hub_shape == "cone", ad2.design.hub_x, ad2.settings["part"] == "half",
           ad2.n_free()[1] - ad.n_free()[1], ad.hub_shape == "cylinder", len(ad.global_rows())],
          [1, 1, 1, 2, 0, -0.2, 1, 1, 1, 1, -0.2, 1, 3, 1, 3], 1e-12)
    ad.set_blades(5)
    ad.set_part("sector")
    import xgeom_vehicle as XV
    h = ad.get("hub_height")
    own = [ad.hub_extends, ad.set_hub_extends("both"), ad.settings["hub_extends"] is None]   # the own: nothing set
    ad.set_hub_extends("fore")
    ad.set("hub_height", h + 0.2)
    fore = [ad.design.hub_front, ad.design.hub_front + ad.design.hub_height, ad.row_info("hub_height"),
            XV.hub_front(XV.blade_part(ad))[0]]
    comp = ad.save_file(os.path.join(tmp, "fore_gui.txt"))
    ad2 = XBL.BladeAdapter(params=comp)
    ad2.set("hub_height", h)                               # back, the tip still held: centred again
    back = [ad2.hub_extends, ad2.design.hub_front, ad2.design.hub_x is None]
    ad.set_hub_shape("cone")                               # its base plane where the cylinder's upstream end is
    ad.set_bounds("hub_height", 0.1, 3.0)
    f0, h1, lo0 = ad.design.hub_front, ad.get("hub_height"), ad.bounds("hub_x")[0]
    ad.set("hub_height", h1 + 0.7)                         # fore on the cone: its base x 0.7 m further upstream,
    cone = [f0, ad.get("hub_x"), ad.bounds("hub_x")[0], lo0 > f0 - 0.7,      # past its bounds (x -+ h1 / 2)
            ad.design.hub_front + ad.design.hub_height, ad.hub_extends]
    bad = refused(ad.set_hub_extends, "sideways")
    plain = XBL.BladeAdapter(params=path)
    check("the adapter's hub extends: the cylinder's own (both: nothing set); fore: a 0.2 m higher hub reaches "
          "0.2 m further upstream, the tip where it was (the row says where, the Vehicle tab places the hub's "
          "front there); saved and read back with it (back to its height: centred again); the cone from the "
          "cylinder's upstream end, its base x following fore, its bounds widened to the mm, the tip held; another "
          "end refused; another file starts with the hub's own",
          [own == ["both", "both", True], fore[0], fore[1], fore[2] == f"x {fore[0]:.3f} to {fore[1]:.3f}", fore[3],
           back[0] == "fore", back[1], back[2], cone[0], cone[1], cone[2], cone[3], cone[4], cone[5] == "fore", bad,
           plain.hub_extends == "both", plain.settings["hub_extends"] is None],
          [1, -0.5 * h - 0.2, 0.5 * h, 1, -0.5 * h - 0.2, 1, -0.5 * h, 1, -0.5 * h - 0.2, -0.5 * h - 0.9,
           np.floor((-0.5 * h - 0.9) * 1000.0) / 1000.0, 1, f0 + h1, 1, 1, 1, 1], 1e-9)
    ad.set_hub_shape("cylinder")


def test_adapter_points(tmp, table):
    print("\nthe tool's blade adapter: control points added to a 2-segment curve, and reset (9 Dec 2026)")
    import xgeom_blade as XBL
    path = msc_file(tmp, table)
    ad = XBL.BladeAdapter(params=path)
    start = dict(ad.values)
    own = ad.segment_points("pitch")
    msg = ad.set_segment_points("pitch", 5, 6)
    rows = [r.name.split(".")[1] for r in ad.curve_rows("pitch")]
    labels = [r.label for r in ad.curve_rows("pitch")]
    info = [float(ad.row_info(f"pitch.{k}").split()[1]) for k in rows]
    fitted = dict(ad.values)
    check("set_segment_points: 5 and 6 control points on pitch's segments (the form's own: 4 and 4), fitted to the "
          "file (the error said, under 0.5 % of its range); a row for each new variable, from the root to the tip, "
          "where its point sits; free as the curve was; the points drawn free",
          [own == (4, 4), ad.segment_points("pitch") == (5, 6), msg.startswith("fitted to the parameter file"),
           BM.fit_report(ad.params, ad.design)["pitch"][1] < 0.005,
           rows == ["v1", "da1", "va1", "d1", "w23", "u4", "v4", "d2", "w56", "db1", "vb1", "db2", "vb2", "v7"],
           labels[1:3] == ["A1 d", "A1 value"] and labels[11:13] == ["B2 d", "B2 value"],
           all(a <= b + 1e-9 for a, b in zip(info, info[1:])), ad.n_free("pitch") == (14, 14),
           ad.n_free()[1] - len(start), len(ad.ctrl_free("pitch")), bool(ad.ctrl_free("pitch").all()),
           "A1 between the root and P2 = P3" in ad.describe("pitch"), ad.segment_points("skew") == (4, 4)],
          [1, 1, 1, 1, 1, 1, 1, 1, 6, 10, 1, 1, 1], 0)
    print(f"       pitch: {msg}")
    check("refused: 3 points on a segment, more than the most, a curve that is not of 2 segments; set_order on a "
          "2-segment curve; the same points again change nothing",
          [refused(ad.set_segment_points, "pitch", 3, 4), refused(ad.set_segment_points, "pitch", 4,
                                                                   BM.SEG_POINTS[1] + 1),
           refused(ad.set_order, "pitch", 5), ad.set_segment_points("pitch", 5, 6) == "unchanged",
           ad.set_segments("rake", 1) is not None and refused(ad.set_segment_points, "rake", 5, 4)], [1] * 5, 0)
    ad.set_segments("rake", 2)
    ad.set("pitch.va1", ad.get("pitch.va1") + 0.05)
    ad.set("pitch.db2", 0.7)
    ad.set("chord.v4", ad.get("chord.v4") * 1.1)
    ad.set_bounds("radius", 0.5, 0.9)
    ad.set("radius", 0.75)
    ad.set_bounds("chord.v1", ad.get("chord.v1") + 0.01, ad.bounds("chord.v1")[1])    # the file's value left out
    ad.set_free("chord.d1", False)
    moved = max(abs(ad.values[n] - fitted[n]) for n in fitted)
    said = ad.reset()
    check("reset: every variable back to the file's value (pitch, whose points were added since, as the file's "
          "table fitted in the form it has now; the radius; the chord), the forms, the bounds and the free flags "
          "kept; the variable its narrowed bounds now leave out named",
          [moved > 0.04, max(abs(ad.values[n] - fitted[n]) for n in fitted), ad.segment_points("pitch") == (5, 6),
           ad.get("radius") - start["radius"], ad.bounds("radius") == (0.5, 0.9), ad.is_free("chord.d1"),
           "pitch fitted to it again" in said, "outside the bounds as they are now: chord.v1" in said,
           ad.outside() == ["chord.v1"], sorted(ad.as_fitted) == sorted(BM.CURVES)],
          [1, 0, 1, 0, 1, 0, 1, 1, 1, 1], 1e-12)
    print(f"       {said}")
    sp = ad.save_file(os.path.join(tmp, "points_gui.txt"))
    ad2 = XBL.BladeAdapter(params=sp)
    again = ad2.save_file(os.path.join(tmp, "points_gui_again.txt"))
    third = XBL.BladeAdapter(params=again).save_file(os.path.join(tmp, "points_gui_third.txt"))
    ad2.set("pitch.vb1", ad2.get("pitch.vb1") + 0.02)
    ad2.set_segment_points("pitch", 4, 4)                 # changed since it was read: fitted to its present shape
    ad2.set_hub_shape("cone")
    ad2.set("hub_top", 0.05)
    said2 = ad2.reset()
    ld = BM.load_component(sp)
    rr = np.linspace(ld.design.r0, ld.design.r1, 201)
    check("Save set-up with the points, read back (the same forms and values; saved again: the same lines above "
          "the table, and that file saved once more: the same bytes); there the points taken off again, a cone hub, "
          "then reset: pitch the file's table fitted with the form's own points, the cone as its switch gives it, "
          "the other curves the file's",
          [ad2.segment_points("pitch") == (4, 4), max(abs(XBL.BladeAdapter(params=sp).values[n] - ad.values[n])
                                                      for n in ad.values),
           setup_lines(again, "points_gui") == setup_lines(sp),
           open(third, "rb").read().replace(b"points_gui_third", b"points_gui_again") == open(again, "rb").read(),
           "pitch fitted to it again" in said2, ad2.hub_shape == "cone", ad2.get("hub_top") - 0.5 * ad2.get("hub_base"),
           np.abs(ad2.design.at("pitch", rr) - ld.design.at("pitch", rr)).max() / np.ptp(ld.design.at("pitch", rr))
           < 0.02, max(np.abs(ad2.design.at(c, rr) - ld.design.at(c, rr)).max() for c in BM.CURVES if c != "pitch")],
          [1, 0, 1, 1, 1, 1, 0, 1, 0], 1e-9)


def test_adapter_vary(tmp, table):
    print("\nthe tool's blade adapter and the vary lines")
    import xgeom_blade as XBL
    ad = XBL.BladeAdapter(params=vary_file(tmp, "vary_ad.txt", ["pitch Y 0.6 1.6", "chord Y", "radius Y"], table))
    kept = ("thickness", "camber", "skew", "rake")
    check("starts from the vary lines: pitch and chord 2 segments, free (pitch's values in 0.6 .. 1.6), the radius "
          "free, the hub height held; the N curves the file's own ('(file)' in the picker, a pinned row)",
          [ad.n_free()[0], ad.n_free()[1], ad.bounds("pitch.v4") == (0.6, 1.6), ad.is_free("radius"),
           ad.is_free("hub_height"), all(ad.segments(c) == 0 for c in kept), ad.pick_note("skew") == "  (file)",
           ad.pick_note("pitch") == "", [r.kind for r in ad.curve_rows("skew")] == ["pinned"]],
          [17, 19, 1, 1, 0, 1, 1, 1, 1], 0)
    no_order = refused(ad.set_order, "skew", 6)
    msg1 = ad.set_segments("skew", 1)
    n1, rel1 = ad.n_free("skew"), BM.fit_report(ad.params, ad.design)["skew"][1]
    msg0 = ad.set_segments("skew", 0)
    rr = np.linspace(ad.design.r0, ad.design.r1, 501)
    check("a file's own curve: no order to set; 1 segment: fitted to the file, its 10 variables free; 'file' "
          "again: exactly the file's, no variables",
          [no_order, n1[0], n1[1], rel1 < 0.01, msg1.startswith("fitted to the parameter file"),
           msg0.startswith("as the parameter file has it"), ad.n_free("skew")[1],
           np.abs(ad.design.prop("skew")(rr) - ad.params.spline("skew")(rr)).max()], [1, 10, 10, 1, 1, 1, 0, 0], 1e-12)
    for n in ad.space.all_names:
        if n.startswith("chord."):
            ad.set_free(n, False)
    saved = ad.save_file(os.path.join(tmp, "vary_saved.txt"))
    ad2 = XBL.BladeAdapter(params=saved)
    on = sorted({n.split(".")[0] for n in BM.load_component(saved).space.names})
    check("Save set-up as the design stands (chord's variables held; pitch's free in 0.6 .. 1.6, the radius "
          "free): loaded again the same, and its design space (load_component) has pitch's and the radius",
          [on == ["pitch", "radius"], ad2.bounds("pitch.v4") == (0.6, 1.6),
           ad2.segments("chord"), ad2.n_free() == ad.n_free(), ad2.n_free()[0], ad2.is_free("radius")],
          [1, 1, 2, 1, 9, 1], 0)


def test_control_original(tmp, table):
    print("\nblade_control.py with every vary line N (no CAD, no plot)")
    out = os.path.join(tmp, "control")
    src = open(os.path.join(HERE, "blade_control.py")).read()
    src = src.replace('if __name__ == "__main__":', f"PARAMS, OUT_DIR = {vary_file(tmp, 'control_n.txt', ALL_N, table)!r}"
                      f", {out!r}\nsettings.cad = settings.plot = False\n\nif __name__ == \"__main__\":", 1)
    script = os.path.join(tmp, "blade_control_n.py")
    with open(script, "w") as fh:
        fh.write(src)
    env = dict(os.environ, PYTHONPATH=os.pathsep.join([HERE] + [os.environ.get("PYTHONPATH", "")]))
    run = subprocess.run([sys.executable, script], capture_output=True, text=True, cwd=tmp, env=env)
    files = sorted(os.listdir(out)) if os.path.isdir(out) else []
    if run.returncode:
        print(run.stdout + run.stderr)
    check("'nothing (every vary line N)': only the case 'original' (component file, XCAD points, design)",
          [run.returncode, "the original blade only" in run.stdout,
           files == ["original.txt"] + [f"original_{f}" for f in ("design.json", "xcad_m.dat")]],
          [0, 1, 1], 0)


def _joins(d, c, orig):
    """At each pinned end of curve c of design d: (|value - the original's|, |the curve's slope there (along its
    control polygon's end) - the original's| relative to the slope's size, the jump of its property function
    across it), and the largest difference from the original beyond the ends (the curve's values and its
    property function, para.py's)."""
    from scipy.interpolate import CubicSpline
    cu = d.curves[c]
    rs, re = cu.span(d.r0, d.r1)
    o = orig.prop(d.r0, d.r1)
    cs = CubicSpline(orig.radii(d.r0, d.r1), orig.v)
    p, fn = d.ctrl(c), d.prop(c)
    out, beyond = [], []
    for x, on, i, j in ((rs, cu.start is not None, 0, 1), (re, cu.end is not None, -1, -2)):
        if not on:
            continue
        slope = (p[j, 1] - p[i, 1]) / (p[j, 0] - p[i, 0])
        out += [abs(p[i, 1] - float(cs(x))), abs(slope - float(cs(x, 1))) / max(1.0, abs(float(cs(x, 1)))),
                abs(float(fn(x + 1e-12)) - float(fn(x - 1e-12)))]
        rr = np.linspace(d.r0, x, 60) if i == 0 else np.linspace(x, d.r1, 60)
        beyond += [np.abs(d.at(c, rr) - o(rr)).max(), np.abs(fn(rr) - o(rr)).max()]
    return out, max(beyond)


def test_pins(tmp, table):
    print("\npinned ends: a curve on the original below start and above end (11 Dec 2026)")
    path = msc_file(tmp, table)
    p = BM.read_params(path)
    r, vals = p.rows()
    orig = {c: BM.FileCurve(r, vals[c]) for c in BM.CURVES}
    d0, _ = BM.fit_design(p)                                  # every curve 2 segments
    d = BM.refit_to_file(p, d0, "pitch", 2, 3, pins=(0.3, None, orig["pitch"]))        # A1 added for the tangent
    d = BM.refit_to_file(p, d, "chord", 2, (4, 5), pins=(0.3, 0.95, orig["chord"]))
    d = BM.refit_to_file(p, d, "skew", 1, 5, pins=(0.25, 0.9, orig["skew"]))
    for c in ("pitch", "chord", "skew"):
        joins, beyond = _joins(d, c, orig[c])
        check(f"{c}: on the original at its pinned ends (value, slope, para.py's jump) and beyond them",
              joins + [beyond], [0.0] * (len(joins) + 1), 1e-9)
    pc, cc, sc = (d.curves[c] for c in ("pitch", "chord", "skew"))
    check("the variables: start (end) in the place of the values the ends fix; pitch got A1 (5 and 4 points), "
          "skew 6 points; P1 and P7 at r/R 0.3 and 0.95",
          [pc.keys()[:3] == ["start", "da1", "d1"], "v1" not in pc.keys() and "va1" not in pc.keys(),
           cc.keys()[-3:] == ["vb1", "db2", "end"], "vb2" not in cc.keys(),
           pc.order == (4, 3), sc.keys() == ["start", "d1", "d2", "d3", "d4", "v2", "v3", "end"],
           d.ctrl("chord")[0, 0], d.ctrl("chord")[-1, 0]], [1, 1, 1, 1, 1, 1, 0.3, 0.95], 1e-12)
    back = {c: d.curves[c].with_keys({k: d.curves[c].get(k) for k in d.curves[c].keys()}) for c in ("pitch", "skew")}
    check("a pinned curve from its variables (with_keys) is the same curve",
          [np.abs(back[c].ctrl(d.r0, d.r1) - d.ctrl(c)).max() for c in back], [0, 0], 1e-14)
    space = BM.BladeSpace(p, d, free=("pitch", "chord", "skew"))
    vals0 = space.values(d)
    vals0["pitch.start"], vals0["skew.end"] = 0.4, 0.8
    d2 = space.design_of(vals0)
    joins2, beyond2 = zip(*[_joins(d2, c, orig[c]) for c in ("pitch", "skew")])
    lo, hi = space.all_bounds[space.all_names.index("pitch.start")]
    check("a design vector with start 0.4 and skew's end 0.8: still on the original there, smoothly; start's "
          "default bounds the root .. the span's middle",
          list(joins2[0]) + list(joins2[1]) + [max(beyond2), d2.ctrl("pitch")[0, 0], lo, hi],
          [0] * (len(joins2[0]) + len(joins2[1]) + 1) + [0.4, r[0], 0.59], 1e-9)
    vals0["pitch.v4"] *= 1.1                                  # the rest of the curve changed
    d3 = space.design_of(vals0)
    tab = d0
    for c in BM.CURVES:
        tab = BM.refit_to_file(p, tab, c, 0)                  # the file's own blade
    for c in BM.CURVES:
        if c not in ("pitch", "chord", "skew"):
            d3.curves[c] = tab.curves[c]
    st = BM.r_stations(p.root_r)
    below = st[st < 0.25 - 1e-9]
    pts3 = BM.blade_points(d3, p, below)[0]
    pts0 = BM.blade_points(tab, p, below)[0]
    check(f"the blade below the pinned starts ({len(below)} of para.py's stations) is the file's, the rest "
          f"changed; the root extension the same",
          [np.abs(pts3 - pts0).max(), BM.root_extension(d3, p) - BM.root_extension(tab, p),
           np.abs(BM.blade_points(d3, p, st[st > 0.5])[0] - BM.blade_points(tab, p, st[st > 0.5])[0]).max() > 1e-4],
          [0, 0, 1], 1e-12)
    f1 = BM.write_component(os.path.join(tmp, "pinned.txt"), p, d, space, name="pinned")
    ld = BM.load_component(f1)
    f2 = BM.write_component(os.path.join(tmp, "pinned2.txt"), ld.params, ld.design, ld.space, name="pinned")
    text = open(f1).read()
    rr = np.linspace(d.r0, d.r1, 601)
    check("the set-up: var lines start and end, '# original' lines for the three curves, no line for a value the "
          "ends fix; read back the same curves, written again the same bytes",
          [max(np.abs(ld.design.at(c, rr) - d.at(c, rr)).max() for c in BM.CURVES), "# var    pitch.start" in text,
           "# var    chord.end" in text, "pitch.v1 " in text, "pitch.va1 " in text, "skew.v4 " in text,
           sorted(XF.read_component(f1).originals) == ["chord", "pitch", "skew"],
           open(f1).read() == open(f2).read(), BM.pins_of(ld.design.curves["skew"]) == (True, True)],
          [0, 1, 1, 0, 0, 0, 1, 1, 1], 1e-9)
    lines = text.splitlines()

    def variant(name, keep):
        q = os.path.join(tmp, name)
        with open(q, "w") as fh:
            fh.write("\n".join(keep(lines)) + "\n")
        return q
    extra_var = variant("pin_v1.txt", lambda ls: [ln if not ln.startswith("# var    pitch.start") else
                                                   ln + "\n# var    pitch.v1  1.2  0.5  2  N" for ln in ls])
    no_orig = variant("pin_no_orig.txt", lambda ls: [ln for ln in ls if not ln.startswith("# original  pitch")])
    no_pin = variant("pin_no_pin.txt", lambda ls: [ln for ln in ls if not ln.startswith("# var    skew.start")
                                                   and not ln.startswith("# var    skew.end")])
    check("refused: a var line for a value a pinned end fixes, pinned ends without '# original' lines, '# original' "
          "lines for a curve without pinned ends",
          [refused(BM.load_component, extra_var), refused(BM.load_component, no_orig),
           refused(BM.load_component, no_pin)], [1, 1, 1], 0)
    vals0["chord.start"] = 0.96
    check("design_checks: a pinned start above its pinned end is a problem (no CAD)",
          ["chord: its pinned start" in " ".join(BM.design_checks(space.design_of(vals0), p)[0])], [1], 0)
    vals0["chord.start"] = 0.3
    vals0["radius"] = 0.75                                    # the blade stretched: the pins with it
    d4 = space.design_of(vals0)
    f4 = BM.write_component(os.path.join(tmp, "pinned_stretched.txt"), p, d4, space, name="stretched")
    ld4 = BM.load_component(f4)
    rr4 = np.linspace(d4.r0, d4.r1, 601)
    check("a blade of another radius: its pinned ends and originals carried onto its span in the file (rows of 8 "
          "decimals), the same curves read back",
          [max(np.abs(ld4.design.at(c, rr4) - d4.at(c, rr4)).max() for c in BM.CURVES),
           ld4.design.curves["pitch"].start - d4.curves["pitch"].span(d4.r0, d4.r1)[0]], [0, 0], 1e-6)

    import xgeom_blade as XBL
    ad = XBL.BladeAdapter(params=path)
    msg = ad.set_pins("pitch", p.root_r, None)
    rows = [(s.kind, s.label) for s in ad.curve_rows("pitch")]
    msg2 = ad.set("pitch.start", 0.3) and ad.take_note()
    j, beyond = _joins(ad.design, "pitch", orig["pitch"])
    refused_pts = refused(ad.set_segment_points, "pitch", 4, 4)
    ad.set_segments("skew", 1)
    ad.set_pins("skew", 0.3, 0.9)
    refused_order = refused(ad.set_order, "skew", 2)
    saved = ad.save_file(os.path.join(tmp, "pinned_ad.txt"))
    ad2 = XBL.BladeAdapter(params=saved)
    loaded = (ad2.pins("pitch"), ad2.pins("skew"))
    ad2.set("pitch.v4", ad2.get("pitch.v4") * 1.05)
    reset = ad2.reset()
    after_reset = ad2.pins("pitch")
    off = ad2.set_pins("pitch", None, None)
    check("the adapter: P1 on the original at the root (A1 added), then start typed 0.3 (fitted again, said); the "
          "rows; start held; 4 points refused on a pinned segment, 3 on skew pinned at both ends; saved and read "
          "back with its pins; Reset keeps them; switched off: P1 free again, A1 kept",
          [msg.startswith("P1 on the original at r/R 0.18, control points 5 and 4"),
           msg2.startswith("pitch: P1 on the original at r/R 0.3: fitted to the parameter file"),
           rows[:4] == [("var", "P1 at r/R (on the original)"), ("follows", "P1 value"), ("var", "A1 d"),
                        ("follows", "A1 value")], ad.is_free("pitch.start"), ad.typed("pitch.start"),
           max(j + [beyond]) < 1e-9, refused_pts, refused_order, loaded[0] == (0.3, None),
           loaded[1] == (0.3, 0.9), reset.startswith("every variable back"), after_reset == (0.3, None),
           off.startswith("no end on the original"), ad2.segment_points("pitch") == (5, 4),
           "pitch below r/R 0.3" in ad.summary()],
          [1, 1, 1, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1], 0)


def test_gui(tmp, table):
    print("\nthe window (xgeom_tool.py, blade)")
    try:
        import tkinter as tk
        root = tk.Tk()
    except Exception as exc:
        print(f"       skipped: {exc}")
        return
    import xgeom_tool as XT
    try:
        app = XT.App(root, "blade", params=msc_file(tmp, table))
        root.update()
        app.curve.set("chord")
        app.on_curve()
        app.set_value("chord.v4", app.ad.get("chord.v4") * 1.1, None)
        rows2 = len(app.rows)
        app.nseg.set(1)
        app.on_segments()
        app.nctrl.set(8)
        app.on_order()
        app.update_views()
        app.book.select(1)
        root.update()
        app.update_views()
        root.update()
        n3 = sum(len(c.get_segments()) for c in app.view3.col.values())
        check("the window: a slider, chord to 1 segment of 8 control points, the propeller tab with the hub",
              [rows2, app.ad.segments("chord"), app.ad.order("chord"), len(app.rows), n3],
              [3 + 8, 1, 7, 3 + 14, BM.SECTIONS * 5 + 14], 0)
        ok_bg = app.status.cget("background")
        app.sec["sections"].set(30)
        app.sec["tip_sections"].set(6)
        app.on_sections()
        app.update_views()
        root.update()
        n30 = sum(len(c.get_segments()) for c in app.view3.col.values())
        app.sec["tip_sections"].set(40)                       # more than fit: refused, the boxes reset
        app.on_sections()
        err_bg = app.status.cget("background")
        kept = app.sec["tip_sections"].get()
        check("Sections: 30 sections (6 in the tip band) in the propeller tab, 40 in the band refused",
              [app.ad.settings["sections"], n30, kept == "6"], [30, 30 * 5 + 14, 1], 0)
        app.ad.set_bounds("hub_height", 0.1, 2.0)
        app.set_value("hub_height", 0.2, None)                # too short for the blade root
        app.update_views()
        prob = app.status.cget("text")
        check("the status bar: green ok, red for an error and for a problem (a short hub: no CAD)",
              [ok_bg == XT.STATUS["ok"][0], err_bg == XT.STATUS["error"][0], prob.startswith("problem (no CAD"),
               "hub height" in prob, app.status.cget("background") == XT.STATUS["error"][0],
               app.status.winfo_ismapped()], [1] * 6, 0)
        app.nblades.set(7)
        app.on_blades()
        app.book.select(1)
        root.update()
        app.update_views()
        root.update()
        n7 = sum(len(c.get_segments()) for c in app.view3.col.values())
        app.nblades.set(8)                                    # refused: the box shows the Z in use
        app.on_blades()
        check("blades Z 7 from the box: 7 blades in the propeller tab; 8 refused (the box shows 7)",
              [app.ad.params.blades, n7, app.nblades.get() == "7"], [7, 30 * 7 + 14, 1], 0)
        app.ad.set("hub_height", 1.0)                          # no problem left
        app.ad.settings["clearance_mm"] = 500.0               # every gap is closer than that
        app.update_views()
        warn = app.status.cget("text")
        check("a warning in orange (blades interfere), the build still allowed",
              [app.status.cget("background") == XT.STATUS["warn"][0], warn.startswith("warning (CAD still possible)"),
               len(app.ad.preview()["problems"])], [1, 1, 0], 0)
        app.ad.settings["clearance_mm"] = BM.CLEARANCE_MM
        app.ad.load_params(vary_file(tmp, "vary_gui.txt", ["pitch Y", "chord Y"], table))   # as Load ... does
        app._title()
        app.after_change(structure=True)
        app.curve.set("skew")
        app.on_curve()
        root.update()
        texts = {n: rb.cget("text") for n, (rb, _) in app.picks.items()}
        seg0, rows0 = app.nseg.get(), len(app.rows)
        app.nseg.set(1)
        app.on_segments()
        rows1 = len(app.rows)
        app.nseg.set(0)
        app.on_segments()
        app.update_views()
        note = app.status.cget("text")
        root.update()
        check("a file with vary lines: '(file)' by the N curves; skew: the 'file' form, no variables; 1 segment: "
              "its 10; 'file' again (the status bar says so)",
              [texts["skew"].endswith("(file)"), texts["pitch"].endswith("(file)"), seg0, rows0, rows1, len(app.rows),
               note.startswith("skew: as the parameter file has it")], [1, 0, 0, 3, 13, 3, 1], 0)
        app.vhub.set("cone")
        app.on_hub_shape()
        rows_cone = len(app.rows)
        app.book.select(1)
        root.update()
        app.update_views()
        root.update()
        n_hub = len(app.view3.col["hub"].get_segments())
        app.vpart.set("half")                                  # 5 blades: refused, the radio back to sector
        app.on_part()
        part5, said5 = app.vpart.get(), app.status.cget("text")
        app.nblades.set(6)
        app.on_blades()
        app.vpart.set("half")
        app.on_part()
        part6 = app.ad.settings["part"]
        app.vhub.set("cylinder")
        app.on_hub_shape()
        h = app.ad.get("hub_height")
        app.vhub_end.set("aft")
        app.on_hub_extends()
        said_end = app.status.cget("text")
        app.set_value("hub_height", h + 0.1, None)
        aft = [app.ad.design.hub_front, app.ad.design.hub_front + app.ad.design.hub_height]
        app.set_value("hub_height", h, None)
        check("the window: hub extends aft from its radio (the status bar says so); the hub height 0.1 m more moves "
              "the tip only", [app.ad.hub_extends == "aft", said_end == "hub: a new height moves its tip (the base "
                               "stays)", aft[0], aft[1]], [1, 1, -0.5 * h, 0.5 * h + 0.1], 1e-9)
        check("the window: hub cone from the radio (3 more rows, the cone drawn in the propeller tab), CAD writes "
              "half refused with 5 blades (said in red) and taken with 6; cylinder again",
              [rows_cone - rows0, n_hub > 14, part5 == "sector", "even number of blades" in said5, part6 == "half",
               app.ad.hub_shape == "cylinder", len(app.rows) - rows0], [3, 1, 1, 1, 1, 1, 0], 0)
        import time
        import xgeom_from_cad as FC
        tables = app.ad.design                                 # as blade_extraction writes it: six tables
        for c in BM.CURVES:
            tables = BM.refit_to_file(app.ad.params, tables, c, 0)
        comp = BM.write_component(os.path.join(tmp, "extracted.txt"), app.ad.params, tables,
                                  BM.BladeSpace(app.ad.params, tables))
        forms = {"pitch": ((1, 4), 0.001), "chord": ((2, None), 0.002), "thickness": ((1, 6), 0.001),
                 "camber": ((1, 2), 0.004), "skew": ((1, 3), 0.002), "rake": ((2, None), 0.003)}
        real, ask = FC.from_cad, XT.filedialog.askopenfilename
        FC.from_cad = lambda kind, path, out, case, progress: {"kind": kind, "setup": comp, "file": comp, "forms": forms,
                                                                "report": [f"{c}: ..." for c in forms], "seconds": 0.0}
        XT.filedialog.askopenfilename = lambda **kw: os.path.join(tmp, "some.igs")
        try:
            app.on_from_cad()
            t0 = time.time()
            while app._job is not None and time.time() - t0 < 60.0:
                root.update()
                time.sleep(0.05)
            root.update()
        finally:
            FC.from_cad, XT.filedialog.askopenfilename = real, ask
        got = {c: (app.ad.segments(c), app.ad.order(c) if app.ad.segments(c) == 1 else None) for c in BM.CURVES}
        free = {n.split(".")[0] for n, m in app.ad.meta.items() if m["free"] and "." in n}
        check("From CAD ... (the extraction stubbed): the extracted file loaded, each curve in its form, the "
              "variables of the free parameters free, the panel rebuilt, the status names the set-up",
              [got == {c: f[0] for c, f in forms.items()}, free == set(app.ad._free0()), bool(free),
               app.ad.file == os.path.abspath(comp), "set-up saved as extracted.txt" in app.status.cget("text"),
               app.status.cget("background") == XT.STATUS["ok"][0]], [1, 1, 1, 1, 1, 1], 0)
        app.ad.load_params(msc_file(tmp, table))                # as Load ... does: every curve 2 segments
        app._title()
        app.curve.set("chord")
        app.after_change(structure=True)
        root.update()
        boxes = [sb.get() for sb in app.seg_pts]
        rows4 = len(app.rows)
        app.seg_pts[0].set(5)
        app.seg_pts[1].set(6)
        app.on_segment_points()
        app.update_views()
        said = app.status.cget("text")
        names = [r.name for r in app.rows if r.name.startswith("chord.")]
        fitted = dict(app.ad.values)
        app.set_value("chord.vb1", app.ad.get("chord.vb1") * 1.2, None)
        app.set_value("radius", 0.72, None)
        app.seg_pts[1].set(99)                                # refused: the boxes show the points in use
        app.on_segment_points()
        kept = [sb.get() for sb in app.seg_pts]
        app.curve.set("skew")                                 # a curve of 1 segment has no such boxes
        app.on_curve()
        app.nseg.set(1)
        app.on_segments()
        one = [w for w in app.seg_pts if w.winfo_exists()]
        app.on_reset()
        app.update_views()
        reset_said, reset_colour = app.status.cget("text"), app.status.cget("background")
        root.update()
        check("the window: a 2-segment curve's two boxes (4 and 4), 5 and 6 from them: the curve fitted again with "
              "6 more rows (the status bar says so), a count out of range refused; Reset in the File box: every "
              "variable back to the file's value, the forms kept (chord's points, skew's 1 segment), the status "
              "bar says what was fitted again",
              [boxes == ["4", "4"], len(names) - 8, names[-4:] == ["chord.vb1", "chord.db2", "chord.vb2", "chord.v7"],
               rows4 == 3 + 8, said.startswith("chord: 5 and 6 control points on its segments, fitted to the "
                                               "parameter file"), kept == ["5", "6"], len(one),
               max(abs(app.ad.values[n] - fitted[n]) for n in fitted if not n.startswith("skew.")),
               app.ad.segment_points("chord") == (5, 6), app.ad.segments("skew"),
               reset_said.startswith("reset: every variable back to the value the file gives; chord, skew fitted "
                                     "to it again"),
               reset_colour == XT.STATUS["ok"][0]], [1, 6, 1, 1, 1, 1, 0, 0, 1, 1, 1, 1], 1e-12)
        app.curve.set("pitch")                                # pinned ends (11 Dec 2026)
        app.on_curve()
        root.update()
        rows_before = len(app.rows)
        app.pin_start.set(True)
        app.on_pins()
        app.update_views()
        said_on = app.status.cget("text")
        row = next(q for q in app.rows if q.name == "pitch.start")
        no_slider = "disabled" in row.scale.state()
        row.val.delete(0, "end")
        row.val.insert(0, "0.3")
        row.on_value()
        app.update_views()
        said_typed = app.status.cget("text")
        root.update()
        shown = [lab.cget("text") for lab in app.pinned]
        boxes = [sb.get() for sb in app.seg_pts]
        app.pin_start.set(False)
        app.on_pins()
        check("the window: 'P1 on the original' in the Curve box: the start row (typed, no slider) and the values "
              "it fixes; start typed 0.3: the curve fitted again over its new span (the status bar says so); "
              "switched off again",
              [said_on.startswith("pitch: P1 on the original at r/R 0.18, control points 5 and 4"), no_slider,
               app.ad.pins("pitch") == (None, None),
               said_typed.startswith("pitch: P1 on the original at r/R 0.3: fitted"),
               len(shown) == 2 and "(the original's)" in shown[0] and "(on its tangent)" in shown[1],
               boxes == ["5", "4"], rows_before, any(q.name == "pitch.start" for q in app.rows)],
              [1, 1, 1, 1, 1, 1, 3 + 8, 0], 0)
    finally:
        root.destroy()


def PH_read_step(path):
    import xcad_loft as XL
    return XL.read_step(path)


def test_cad(tmp, table):
    print("\nthe CAD (tip_surfaces_new, X_CAD_new; about two minutes)")
    import importlib.util
    if importlib.util.find_spec("OCC") is None:
        print("       skipped: no pythonocc-core")
        return
    p = BM.read_params(vary_file(tmp, "cad.txt", ["pitch Y", "chord Y"], table))
    design, _ = BM.fit_design(p)                           # pitch and chord 2 segments, the others the file's own
    design.hub_height = 0.8
    out = BM.write_cad(tmp, "cad", design, p)
    from OCC.Core.STEPControl import STEPControl_Reader
    from OCC.Core.TopExp import TopExp_Explorer
    from OCC.Core.TopAbs import TopAbs_FACE
    from OCC.Core.BRepCheck import BRepCheck_Analyzer
    rd = STEPControl_Reader()
    rd.ReadFile(out["cad_paths"]["step"])
    rd.TransferRoots()
    shape = rd.OneShape()
    n, ex = 0, TopExp_Explorer(shape, TopAbs_FACE)
    while ex.More():
        n += 1
        ex.Next()
    try:                                                   # the hub's length along x (mm)
        from OCC.Core.Bnd import Bnd_Box
        from OCC.Core.BRepBndLib import brepbndlib
        box = Bnd_Box()
        brepbndlib.Add(shape, box)
        x0, _, _, x1, _, _ = box.Get()
    except ImportError:
        x0, x1 = -400.0, 400.0
    print(f"       grids {out['grid_seconds']:.0f} s, faces and IGES {out['cad_seconds']:.1f} s; x from {x0:.1f} "
          f"to {x1:.1f} mm")
    check("IGES and STEP (pitch, chord 2 segments, the others the file's; hub 0.8 m): 5 blade faces, hub sector, "
          "2 caps, valid; hub length",
          [os.path.exists(out["cad_paths"]["iges"]), n, BRepCheck_Analyzer(shape).IsValid(),
           not any(f.startswith("x_cad_") for f in os.listdir(tmp)), (x1 - x0) / 800.0], [1, 8, 1, 1, 1], 2e-3)

    # how the five surfaces were laid out, and how near the blade they are (8 Dec 2026)
    check("the outcome says how the blade's five surfaces follow it: along blade cuts, within the tolerance of "
          "0.001 D (1.4 mm) of the blade either way, nothing added (tip_surfaces_new.surface_error)",
          [out["surface_rows"] == "cuts", out["surface_why"] is None, out["surface_refined"] == [],
           0.0 < out["surface_error_mm"] < 1.4], [1, 1, 1, 1], 0)
    hooked = design.copy()                                 # the tip swept round 70 deg over the last 15% of the radius
    c = hooked.curves["skew"]                              # (the file's own skew: its rows)
    hooked.curves["skew"] = BM.FileCurve(np.array(c.r, dtype=float), np.array(c.v, dtype=float)
                                         - 70.0 * np.clip((np.array(c.r, dtype=float) - 0.85) / 0.15, 0.0, None) ** 2)
    t0 = time.time()
    out_h = BM.write_cad(tmp, "cad_hook", hooked, p)
    rd = STEPControl_Reader()
    rd.ReadFile(out_h["cad_paths"]["step"])
    rd.TransferRoots()
    shape_h = rd.OneShape()
    n_h, ex = 0, TopExp_Explorer(shape_h, TopAbs_FACE)
    while ex.More():
        n_h += 1
        ex.Next()
    print(f"       the swept tip: {time.time() - t0:.0f} s; {out_h['surface_why']}; within "
          f"{out_h['surface_error_mm']:.2f} mm, refined: {out_h['surface_refined'] or 'nothing'}")
    check("a tip swept round 70 deg, which planes cannot cut (a cut never reaches its edge point; it left a tip "
          "surface of sheets and ripples): the same five surfaces along lines of the planform, within the "
          "tolerance of the blade; 8 faces, valid",
          [out_h["surface_rows"] == "lines", "blade cut" in str(out_h["surface_why"]),
           0.0 < out_h["surface_error_mm"] < 1.4, n_h, BRepCheck_Analyzer(shape_h).IsValid()], [1, 1, 1, 8, 1], 0)

    # the six curves backed out of that CAD (blade_extraction.py): the design's own, para.py's model
    import blade_extraction as BX
    t0 = time.time()
    res = BX.extract(out["cad_paths"]["step"], "back", tmp, stations_n=24, log=lambda *a, **k: None)
    rr = res["table"][1:-1, 0]                              # the cuts' rows
    got = {c: res["table"][1:-1, i + 1] for i, c in enumerate(BM.CURVES)}
    want = design.values(rr)
    # the design in the extraction's datum: the root row at skew 0 (the blade turned about its axis by the
    # root's skew s0, the same blade: skew - s0 and, the generator rake being measured along the pitch helix,
    # rake/D + s0 (P/D) / 360) and the first cut's reference point on the generator line (rake 0 there)
    s0 = float(design.values(np.array([res["table"][0, 0]]))["skew"][0])
    want["skew"] = want["skew"] - s0
    want["rake"] = want["rake"] + s0 * want["pitch"] / 360.0
    want["rake"] = want["rake"] - want["rake"][0]
    inner = rr < 0.9                                        # below the tip taper and closure
    err = {c: float(np.abs(got[c] - want[c])[inner].max() / max(np.ptp(want[c]), 1e-9))
           for c in BM.CURVES if c != "rake"}
    rake_err = float(np.abs(got["rake"] - want["rake"])[inner].max())      # over D (its range is small)
    print(f"       extracted in {time.time() - t0:.0f} s: {res['blades']} blades, R {res['R_mm']:.1f} mm; the "
          f"curves within " + ", ".join(f"{c} {100 * e:.2f} %" for c, e in err.items()) + " of their ranges below "
          f"r/R 0.9, the rake within {rake_err:.1e} D ({rake_err * 2.0 * res['R_mm']:.2f} mm); the rebuilt blade "
          f"within {res['deviation'][0, :, 0].max():.3f} mm of the cuts")
    mc = res["measured"] or {}
    check("the DRDC CAD's hub measured from it, taken: a cylinder of the hub's radius and height (0.8 m)",
          [mc.get("shape") == "cylinder", mc.get("base"), mc.get("height"), res["hub_taken"],
           res["hub"]["hub_height_m"]], [1, 1000 * design.hub_radius, 800, 1, 0.8], 1e-6)
    check("blade_extraction on the DRDC CAD: its one blade found, the hub sector and caps left out, the axis "
          "turned round (X_CAD's x runs downstream), R and the root as the design's; pitch, chord, thickness, "
          "camber and skew within 1.5 % of their ranges below r/R 0.9 and the rake within 5e-4 D (the "
          "distributions para.py built it from, in the extraction's datum: the root row at skew 0, the first cut "
          "on the generator line); the rebuilt blade within 1 mm of the cuts (the blunt TE's cap)",
          [res["blades"], res["R_mm"] / 700.0, res["table"][0, 0] / design.r0, res["flipped"], res["mirrored"],
           max(err.values()) < 0.015, rake_err < 5e-4, res["deviation"][0, :, 0].max() < 1.0,
           os.path.exists(res["paths"]["component"])], [1, 1, 1, 1, 0, 1, 1, 1, 1], 2e-3)

    # a cylinder off-centre (hub_extends fore or aft): the DRDC hub sector and the solid from its ends
    def x_range(shape):                                    # from the vertices (a box is loose on trimmed faces)
        import xcad_loft as XL
        import vehicle_cad as VC
        pnt = XL._static(XL._occ("BRep", "BRep_Tool"), "Pnt")
        xs = [pnt(v).X() for v in VC._shapes(shape, "VERTEX")]
        return min(xs), max(xs)
    shifted = design.copy()
    shifted.hub_x = -0.25                                  # 0.8 m from x -0.25 m
    out3 = BM.write_cad(tmp, "cad_aft", shifted, p)
    rd = STEPControl_Reader()
    rd.ReadFile(out3["cad_paths"]["step"])
    rd.TransferRoots()
    sector = x_range(rd.OneShape())
    out4 = BM.write_cad(tmp, "cad_aft_solid", shifted, p, {"part": "sector", "solids": True})
    solid = x_range(PH_read_step(out4["cad_paths"]["step"]))
    print(f"       the hub from x -250 mm: the DRDC sector from {sector[0]:.2f} to {sector[1]:.2f} mm, the solid from "
          f"{solid[0]:.2f} to {solid[1]:.2f} mm")
    check("a cylinder hub off-centre (from x -250 mm, 800 mm long): the DRDC hub sector and the 1/Z solid from -250 "
          "to 550 mm", [*sector, *solid, out4["valid"]], [-250.0, 550.0, -250.0, 550.0, 1], 0.05)

    # a conic hub: one blade on its 1/Z of the hub as a solid (the blade extended into the hub and trimmed)
    import cad_kernel as CK
    import vehicle_cad as VC
    dc = design.with_hub("cone", base=0.2, top=0.07, x=-0.4)
    t0 = time.time()
    import prop_hub as PH
    kept, sector_of = {}, PH.propeller_solid

    def keep_blade(blade, hub, n_blades, k=None):                    # the blade solid write_cad makes, for the
        kept["blade"] = blade                                        # checks of the sector below
        return sector_of(blade, hub, n_blades, k)
    PH.propeller_solid = keep_blade
    try:
        out2 = BM.write_cad(tmp, "cone", dc, p, {"part": "sector"})
    finally:
        PH.propeller_solid = sector_of
    solid = CK.read_step(out2["cad_paths"]["step"])
    n_solids, valid, vol = VC.solid_report(solid)
    print(f"       the cone sector in {time.time() - t0:.0f} s: {out2['faces']} faces, {vol / 1e6:.3f} dm^3, the "
          f"footprint {out2['footprint_gap_deg']:.1f} deg from the sector's edges")
    check("the cone hub, one blade on 1/5 of the hub: a valid solid, its STEP read back as one solid of the same "
          "volume; the root ring below the hub's radius there; the footprint clear of the sector's edges",
          [out2["part"] == "sector", out2["valid"], n_solids, valid, vol / out2["volume_mm3"],
           out2["root_ring_mm"] < 1000.0 * dc.hub.min_radius(*BM.root_extent(dc, p)),
           out2["footprint_gap_deg"] > 1.0], [1, 1, 1, 1, 1, 1, 1], 1e-6)
    import blade_extraction as BX
    back = BX.extract(out2["cad_paths"]["step"], "cone_back", tmp, stations_n=16, log=lambda *a, **k: None)
    mh = back["measured"] or {}
    fp = 1000.0 * BM.root_on_hub(dc, p)["footprint"]
    print(f"       extracted again: the hub {BX.hub_text(mh)} (the model within {mh.get('fit', 0):.4f} mm); the root at "
          f"r {back['table'][0, 0] * back['R_mm']:.2f} mm, the design's footprint up to "
          f"{np.hypot(fp[:, 1], fp[:, 2]).max():.2f} mm")
    check("blade_extraction on that sector measures its hub, taken: the cone of base radius 200 mm, top 70 mm and the "
          "design's height (base plane to tip), the model on its faces, written as the component's hub; the one "
          "blade of five faces found among the sector's faces; its root where it leaves the cone completely",
          [mh.get("shape") == "cone", mh.get("base"), mh.get("top"), mh.get("height"), mh.get("fit", 1.0) < 1e-3,
           back["hub_taken"], back["blades"], 1000 * back["hub"]["hub_base_m"], 1000 * back["hub"]["hub_top_m"],
           1000 * back["hub"]["hub_height_m"],
           abs(back["table"][0, 0] * back["R_mm"] - np.hypot(fp[:, 1], fp[:, 2]).max()) < 2.0],
          [1, 200, 70, 1000 * dc.hub_height, 1, 1, 1, 200, 70, 1000 * dc.hub_height, 1], 1e-3)
    hub_mm = dc.hub.scaled(1000.0)
    inside = CK.box((-50.0, -20.0, 30.0), (50.0, 20.0, 60.0))        # in the hub's radius everywhere (mm)
    outside = CK.box((150.0, -20.0, 60.0), (210.0, 20.0, 150.0))     # part of it out of the cone's narrow end
    kinds = [CK.surface_kind(f) for f in CK.faces(solid)]
    through = CK.box((-50.0, -20.0, 30.0), (50.0, 20.0, 400.0))      # from inside the hub out through its surface
    cut = PH._cut_blade(through, PH.hub_solid(hub_mm), hub_mm)
    boolean = PH._boolean
    PH._boolean = lambda name, a, b, *rest: a                        # a cut that removes nothing (OpenCascade's
    try:                                                             # failure on a sample of 4 Dec 2026)
        no_cut = runtime_error(PH._cut_blade, through, PH.hub_solid(hub_mm), hub_mm)
    finally:
        PH._boolean = boolean
    check("the root in the CAD itself: the built sector has no face of the blade's own end (a cylinder face is the "
          "root ring left uncovered, as in a blade whose root is not inside its hub); the footprint's clearance as "
          "the design's check gives it (root_on_hub, no CAD); prop_hub.root_outside of a solid inside the hub and "
          "of one partly out of it, which propeller_solid refuses to build on; the hub's cut of a solid leaves "
          "nothing of it inside the hub (inside_hub), and a cut that removes nothing is refused",
          [kinds.count("cylinder"), out2["footprint_gap_deg"] - BM.root_on_hub(dc, p)["gap_deg"],
           PH.root_outside(inside, hub_mm) < 0.0, PH.root_outside(outside, hub_mm) > 1.0,
           runtime_error(PH.propeller_solid, outside, hub_mm, 5), PH.inside_hub(through, hub_mm) > 1.0,
           PH.inside_hub(cut, hub_mm) < PH.CUT_IN_MM, len(CK.shapes(cut, "SOLID")), no_cut],
          [0, 0, 1, 1, 1, 1, 1, 1, 1], 0.05)
    # the same faces in every design (4 Dec 2026): the hub's seam in the blade's sector, and the hub as NURBS
    # surfaces when OpenCascade gets the cut wrong
    hub_of, cut_of, th_ref = PH.hub_solid, PH._cut_blade, np.radians(out2["theta_ref_deg"])

    def with_seam(theta):                                            # the sector on a hub whose seam is at theta
        PH.hub_solid = lambda h: VC.transformed(hub_of(h), VC.turn_x(np.radians(90.0) - theta), np.zeros(3))
        try:
            return PH.propeller_solid(kept["blade"], hub_mm, 5, 1)
        finally:
            PH.hub_solid = hub_of
    seam_solid, seam_info = with_seam(th_ref)                        # on the footprint's own angle: in the sector
    away_solid, away_info = with_seam(th_ref - np.radians(seam_info["seam_turn_deg"]))   # where that one put it
    tries = []

    def cut_fails_once(blade, solid_hub, h):
        tries.append(1)
        if len(tries) == 1:
            raise PH.KernelError("the hub did not cut the blade at its root (made to fail here)")
        return cut_of(blade, solid_hub, h)
    PH._cut_blade = cut_fails_once
    try:
        nurbs_solid, nurbs_info = PH.propeller_solid(kept["blade"], hub_mm, 5, 1)
    finally:
        PH._cut_blade = cut_of
    nurbs_kinds = {CK.surface_kind(f) for f in CK.faces(nurbs_solid)}
    import hub_new
    fp_mm = 1000.0 * BM.root_on_hub(dc, p)["footprint"]              # the sector's centre curve, from the design
    centre = hub_new._centred_centre_curve(fp_mm, th_ref, hub_mm.x_base, hub_mm.x_tip)[0]

    def names(shape):                                                # the faces' names, in the shape's order
        named = PH.sector_faces(shape, hub_mm, th_ref, centre)
        return [next(n for n, f in named.items() if CK.is_same(f, g)) for g in CK.faces(shape)] if named else []
    f10 = CK.faces(solid)
    mixed = CK.reordered(solid, f10[5:] + f10[:5])                   # the blade's faces first, the hub's after
    again, told = PH.in_order(mixed, hub_mm, th_ref, centre)
    check("the faces' order (prop_hub.SECTOR_FACES; a mesh script counts on it): the built sector's ten faces, "
          "read back from its STEP, are base, cone, the two sides, nose and the blade's five (the side that "
          "looks downstream, the leading edge's, the side that looks upstream, the trailing edge's, the tip), in "
          "that order, and the build says so; a sector with the same faces in another order is put back in it "
          "(valid, the same volume); the sector built with the hub as NURBS has them in that order too",
          [names(solid) == list(PH.SECTOR_FACES), out2.get("faces_in_order") is True,
           names(mixed) == list(PH.SECTOR_FACES[5:] + PH.SECTOR_FACES[:5]), told,
           names(again) == list(PH.SECTOR_FACES), CK.is_valid(again), CK.volume(again) / CK.volume(solid),
           names(nurbs_solid) == list(PH.SECTOR_FACES), nurbs_info.get("faces_in_order") is True,
           names(seam_solid) == list(PH.SECTOR_FACES)], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1], 1e-9)
    print(f"       the build's own sector: the hub's seam turned {out2['seam_turn_deg']:.1f} deg; with the seam on "
          f"the footprint's angle: {seam_info['seam_turn_deg']:.1f} deg")
    check("the same faces in every design: with the hub's seam on the blade's own angle (in the sector) the hub is "
          "turned about its axis and the sector has the faces and the volume of the build's, its cone one face; "
          "with the seam where that turn put it nothing is turned and the sector is the same. When the cut fails "
          "(made to, once) the sector is built with the hub as NURBS surfaces: one valid solid, the same number "
          "of faces, all B-splines, the same volume and footprint clearance, and the info says so",
          [seam_info["seam_turn_deg"] != 0.0, CK.count_faces(seam_solid) - out2["faces"],
           [CK.surface_kind(f) for f in CK.faces(seam_solid)].count("cone"), CK.is_valid(seam_solid),
           abs(VC.volume(seam_solid) / out2["volume_mm3"] - 1.0) < 1e-6, away_info["seam_turn_deg"],
           CK.count_faces(away_solid) - out2["faces"], abs(VC.volume(away_solid) / VC.volume(seam_solid) - 1.0) < 1e-8,
           nurbs_info.get("hub_surfaces") == "nurbs", "made to fail" in nurbs_info.get("kernel_note", ""),
           len(CK.shapes(nurbs_solid, "SOLID")), CK.is_valid(nurbs_solid), CK.count_faces(nurbs_solid) - out2["faces"],
           nurbs_kinds == {"bspline"}, abs(VC.volume(nurbs_solid) / out2["volume_mm3"] - 1.0) < 1e-5,
           abs(nurbs_info["footprint_gap_deg"] - out2["footprint_gap_deg"]) < 0.05, "hub_surfaces" in out2],
          [1, 0, 1, 1, 1, 0, 0, 1, 1, 1, 1, 1, 0, 1, 1, 1, 0], 1e-7)
    back = CK.read_iges(out2["cad_paths"]["iges"])
    with open(out2["cad_paths"]["iges"]) as fh:
        d = [ln for ln in fh.read().splitlines() if len(ln) >= 73 and ln[72] == "D"]
    ents = [int(d[i][:8]) for i in range(0, len(d), 2)]
    check("... its IGES face by face, as the DRDC IGES (a mesher takes each face as its own model): one trimmed "
          "surface (144) a face, no solid (186); read back, the solid's faces, all B-splines, of the solid's area",
          [ents.count(144), ents.count(186), len(CK.shapes(back, "SOLID")), CK.count_faces(back),
           all(CK.surface_kind(f) == "bspline" for f in CK.faces(back)),
           CK.mass_properties(back)[1] / CK.mass_properties(solid)[1]], [out2["faces"], 0, 0, out2["faces"], 1, 1],
          1e-5)                                                     # (the integration on rational faces: 1e-5)


def main():
    print("blade self-check")
    table = os.path.join(HERE, "airfoil_data_fixed.csv")
    if "--section-table" in sys.argv:
        table = os.path.abspath(sys.argv[sys.argv.index("--section-table") + 1])
    assert RM.Bezier                                       # the curves are rudder_modify's Bezier
    with tempfile.TemporaryDirectory() as tmp:
        test_file(tmp)
        test_vary(tmp)
        test_msc_flags()
        test_curves(tmp)
        test_space(tmp)
        test_points(tmp)
        test_forms(tmp)
        test_hub(tmp, table)
        test_root(tmp, table)
        test_hub_measure()
        if test_geometry(tmp, table):
            test_adapter(tmp, table)
            test_adapter_points(tmp, table)
            test_adapter_vary(tmp, table)
            test_control_original(tmp, table)
            test_pins(tmp, table)
            if "--gui" in sys.argv:
                test_gui(tmp, table)
            if "--cad" in sys.argv:
                test_cad(tmp, table)
    print()
    if _FAILED:
        print(f"{len(_FAILED)} check(s) FAILED: " + ", ".join(_FAILED))
        raise SystemExit(1)
    print("all checks passed")


if __name__ == "__main__":
    main()
