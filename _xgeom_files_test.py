"""
_xgeom_files_test.py

Self-check for the XGeom input files (xgeom_files.py): the component file's text (every kind, and what it
refuses, old parameter files among it), each kind through its module (blade_modify, wing_modify, hull_modify: a
table file, its design written and read back exactly, rewrites identical, a hand-written file), and the
assembly file.

    python _xgeom_files_test.py          the files and the modules
    python _xgeom_files_test.py --gui    also the window's Load ... and Save set-up ...
"""

import dataclasses
import filecmp
import os
import sys
import tempfile

import numpy as np

import blade_modify as BM
import hull_modify as HM
import wing_modify as WM
import xgeom_files as XF

_FAILED = []
HERE = os.path.dirname(os.path.abspath(__file__))


def check(name, got, want, tol):
    got, want = np.asarray(got, float), np.asarray(want, float)
    err = float(np.abs(got - want).max()) if got.size else 0.0
    ok = err <= tol
    if not ok:
        _FAILED.append(name)
    print(f"  {'ok ' if ok else 'FAIL'}  {name:<76s} max error {err:.3e}   (tol {tol:.0e})")


def refused(fn, *args, **kw):
    try:
        fn(*args, **kw)
        return 0
    except ValueError:
        return 1


def text_file(tmp, name, lines):
    path = os.path.join(tmp, name)
    with open(path, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    return path


def same_design(a, b, names, at, grid):
    return max(float(np.abs(at(a, c, grid) - at(b, c, grid)).max()) for c in names)


def blade_at(d, c, u):
    return d.at(c, d.r0 + u * (d.r1 - d.r0))


def test_text(tmp):
    print("\nthe component file's text")
    head = ["# XGeom component", "# format  2", "# kind  blade", "# diameter_m  1.4", "# blades  5",
            "# section  naca2412", "# r/R  P/D  c/D  t/c  f/c  skew_deg  rake/D"]
    rows = ["0.2  1.0  0.2  0.1  0.02  0  0", "0.5  1.1  0.3  0.06  0.02  5  0", "0.8  1.0  0.3  0.04  0.01  10  0",
            "1.0  0.9  0.1  0.02  0.005  15  0"]
    good = text_file(tmp, "good.txt", head + rows)
    comp = XF.read_component(good)
    check("a hand-written blade: kind, name from the file, geometry, columns, rows",
          [comp.kind == "blade", comp.name == "good", comp.geometry["section"] == "naca2412", len(comp.columns),
           comp.table.shape[0]], [1, 1, 1, 7, 4], 0)
    bad = {
        "not a component file": ["# XGeom blade parameters"] + head[1:] + rows,
        "no kind line": head[:2] + head[3:] + rows,
        "an unknown key": head[:6] + ["# sectoin  naca2412"] + head[6:] + rows,
        "a settings key of another kind": head[:6] + ["# change_points  3"] + head[6:] + rows,
        "a wrong column line": head[:-1] + ["# r/R  P/D  c/D  t/c  f/c  rake/D  skew_deg"] + rows,
        "a row of 6 numbers": head + rows[:-1] + ["1.0  0.9  0.1  0.02  0.005  15"],
        "a header line under the table": head + rows[:2] + ["# note  late"] + rows[2:],
        "a var line of 4 fields": head[:6] + ["# var  radius  0.7  0.5  0.9"] + head[6:] + rows,
        "a var line with low above high": head[:6] + ["# var  radius  0.7  0.9  0.5  Y"] + head[6:] + rows,
        "a curve form the kind has not": head[:6] + ["# curve  pitch  cst 4"] + head[6:] + rows,
        "bezier1 with no number of points": head[:6] + ["# curve  pitch  bezier1"] + head[6:] + rows,
        "a key given twice": head[:6] + ["# blades  6"] + head[6:] + rows,
        "a newer format (3)": head[:1] + ["# format  3"] + head[2:] + rows,
        "a format that is no whole number": head[:1] + ["# format  two"] + head[2:] + rows,
    }
    got = [refused(XF.read_component, text_file(tmp, f"bad{i}.txt", lines)) for i, lines in enumerate(bad.values())]
    check("refused: " + ", ".join(bad), got, [1] * len(bad), 0)
    comp.notes = ["a note", "another"]
    path = XF.write_component(os.path.join(tmp, "again.txt"), comp)
    back = XF.read_component(path)
    check("written and read back: notes, geometry, table; the blade's format line (2) second",
          [back.notes == comp.notes, back.geometry == comp.geometry, float(np.abs(back.table - comp.table).max()),
           open(path).read().split("\n")[1].split() == ["#", "format", "2"], back.format], [1, 1, 0, 1, 2], 0)
    # a format 1 blade file (before 3 Dec 2026): its rake/D held the generator rake plus twice the skew-induced
    # rake, skew_deg P/D / 180 more; read_component converts it
    rows1 = ["0.2  1.0  0.2  0.1  0.02  0  0.010", "0.5  1.1  0.3  0.06  0.02  5  0.045",
             "0.8  1.0  0.3  0.04  0.01  10  0.080", "1.0  0.9  0.1  0.02  0.005  15  0.100"]
    old1 = text_file(tmp, "format1.txt", [head[0]] + head[2:6] + [
        "# curve  rake  bezier1 2", "# var  rake.v0  0.010  -0.2  0.2  Y", "# var  rake.v1  0.100  -0.2  0.2  Y",
        "# vary  skew  Y", "# vary  rake  Y  -0.2  0.2"] + head[6:] + rows1)
    c1 = XF.read_component(old1)
    want = [0.010, 0.045 - 5 * 1.1 / 180.0, 0.080 - 10 * 1.0 / 180.0, 0.100 - 15 * 0.9 / 180.0]
    again = XF.read_component(XF.write_component(os.path.join(tmp, "format2.txt"), c1))
    check("a format 1 blade file (no format line): rake/D less skew_deg P/D / 180, the generator rake; its rake "
          "curve the table, its var lines and the vary line's range gone, a note; written as format 2 and read "
          "back the same, not converted twice",
          [float(np.abs(c1.column("rake/D") - want).max()), c1.format, c1.curves["rake"] == ("table", None),
           len(c1.vars), c1.vary["rake"] == (True, None, None), c1.vary["skew"] == (True, None, None),
           c1.notes[-1].startswith(XF.RAKE_NOTE), float(np.abs(again.table - c1.table).max()) < 1e-8,
           again.notes == c1.notes], [0, 2, 1, 0, 1, 1, 1, 1, 1], 1e-15)
    tied = text_file(tmp, "format1_tied.txt", [head[0]] + head[2:6] + [
        "# curve  rake  bezier1 2", "# var  rake.v0  0.010  -0.2  0.2  Y", "# var  rake.v1  0.100  -0.2  0.2  Y",
        "# var  radius  0.7  0.5  0.9  Y  < 10*rake.v1"] + head[6:] + rows1)
    fin = text_file(tmp, "fin_format.txt", ["# XGeom component", "# format  2", "# kind  fin", "# span_mm  100",
                                            "# section  naca0012",
                                            "# eta pitch_deg chord_mm t/c f/c sweep_mm rake_mm",
                                            "0 0 50 0.12 0 0 0", "1 0 40 0.12 0 10 0"])
    fin1 = text_file(tmp, "fin_format1.txt", open(fin).read().replace("# format  2", "# format  1").split("\n")[:-1])
    check("refused: a format 1 blade file with a variable tied to the rake's; a fin file of format 2 (a fin's is "
          "1: 'made by a newer XGeom'); a fin's '# format 1' reads, and a fin is written without the line",
          [refused(XF.read_component, tied), refused(XF.read_component, fin),
           XF.read_component(fin1).format,
           any(t.startswith("# format") for t in XF.component_text(XF.read_component(fin1)).split("\n"))],
          [1, 1, 1, 0], 0)
    # a bezier2 curve with control points added to its segments (9 Dec 2026): the points of each on its line
    def curve_line(text):
        return text_file(tmp, "curve_line.txt", head[:6] + [f"# curve  pitch  {text}"] + head[6:] + rows)
    forms = [XF.read_component(curve_line(t)).curves["pitch"] for t in ("bezier2", "bezier2 4 4", "bezier2 5 4",
                                                                        "bezier2 4 7")]
    c2 = XF.read_component(curve_line("bezier2 5 4"))
    c2.curves["chord"] = ("bezier2", None)
    text2 = XF.component_text(c2)
    c0 = XF.read_component(curve_line("bezier2"))
    wing = ["# XGeom component", "# kind  bwb", "# span_mm  100", "# section  naca0012", "# curve  chord  bezier2 5 4",
            "# eta pitch_deg chord_mm t/c f/c sweep_mm rake_mm", "0 0 50 0.12 0 0 0", "1 0 40 0.12 0 10 0"]
    check("a bezier2 curve line: alone, or with the control points of its two segments (4 and 4 the form's own, "
          "read as alone; more with points added, kept as a pair); written back with them, the title line then "
          "saying what the numbers are, and without them the title of before; refused: one number, a segment of "
          "3, a text, three numbers, and on a blended wing body's file",
          [forms == [("bezier2", None), ("bezier2", None), ("bezier2", (5, 4)), ("bezier2", (4, 7))],
           any(t.split() == ["#", "curve", "pitch", "bezier2", "5", "4"] for t in text2.split("\n")),
           any(t.split() == ["#", "curve", "chord", "bezier2"] for t in text2.split("\n")),
           "<points of its first segment> <of its second>" in text2,
           "# ---- curve <name> <form>: table | bezier1 <points> | bezier2\n" in XF.component_text(c0),
           refused(XF.read_component, curve_line("bezier2 5")), refused(XF.read_component, curve_line("bezier2 3 4")),
           refused(XF.read_component, curve_line("bezier2 five 4")),
           refused(XF.read_component, curve_line("bezier2 5 4 4")),
           refused(XF.read_component, text_file(tmp, "bwb_bezier2.txt", wing))], [1] * 10, 0)
    old = {kind: text_file(tmp, f"old_{kind}.dat", [f"# XGeom {word} parameters", "# span_mm  200",
                                                    "# r/R  P/D  c/D  t/c  f/c  skew_deg  rake/D", "0 1 2 3 4 5 6"])
           for word, kind in (("propeller blade", "blade"), ("wing", "wing"), ("fin", "fin"), ("hull", "hull"))}
    check("first lines: a component file, its kind; an old parameter file's kind (legacy_kind, file_kind)", [
        XF.is_component(path), XF.component_kind(path) == "blade", XF.file_kind(good) == "blade"]
        + [XF.legacy_kind(f) == k and XF.file_kind(f) == k and not XF.is_component(f) for k, f in old.items()],
        [1] * 7, 0)
    msgs = []
    for k, f in old.items():
        module = BM if k == "blade" else HM if k == "hull" else WM
        for fn in (XF.read_component, XF.load, module.read_params, module.load_component):
            try:
                fn(f)
                msgs.append("")
            except ValueError as exc:
                msgs.append(str(exc))
    check("an old parameter file is refused by read_component, load and its module's read_params and "
          "load_component, the message naming it", [m.startswith(f"{f}: an old ") and "parameter file" in m
                                                    for f, m in zip([f for f in old.values() for _ in range(4)], msgs)],
          [1] * 16, 0)


def test_blade(tmp):
    print("\nthe blade (blade_modify)")
    flags = {"pitch": BM.Vary(True, 0.6, 1.4), "chord": BM.Vary(True), "skew": BM.Vary(True), "radius": BM.Vary(True)}
    table = BM.write_params(os.path.join(tmp, "msc_y.txt"), BM.msc_params(vary={n: flags.get(n, BM.Vary(False))
                                                                                 for n in BM.VARY_NAMES}))
    comp = XF.read_component(table)
    ld = BM.load_component(table, {"skew": 4}, {"skew": 1})
    check("a table file (write_params): no curve or var lines, its vary lines (not the cone's); its curves' forms "
          "from them, the flagged ones free",
          [not comp.curves and not comp.vars, len(comp.vary), comp.vary["pitch"] == (True, 0.6, 1.4),
           ld.design.curves["pitch"].segments, ld.design.curves["skew"].segments,
           ld.design.curves["rake"].segments, "radius" in ld.space.names, "hub_radius" in ld.space.names,
           ld.space.bounds[ld.space.names.index("pitch.v4")][1]], [1, 9, 1, 2, 1, 0, 1, 0, 1.4], 0)
    again = BM.write_params(os.path.join(tmp, "msc_y2.txt"), BM.read_params(table), "msc_y")
    check("a table file read and written again: the same file", filecmp.cmp(table, again, shallow=False), 1, 0)
    vals = ld.space.values(ld.design)
    vals.update({"pitch.v4": 1.05 * vals["pitch.v4"], "chord.u4": 0.55, "skew.v2": vals["skew.v2"] + 1.0,
                 "radius": 0.72, "hub_radius": 0.13})
    d = ld.space.design_of(vals)
    st = {"sections": 40, "tip_band": 0.9, "tip_sections": 10, "clearance_mm": 20.0, "hub": False}
    p1 = BM.write_component(os.path.join(tmp, "blade.txt"), ld.params, d, ld.space, st, "blade", ["changed"])
    back = BM.load_component(p1)
    u = np.linspace(0.0, 1.0, 501)
    v1, v2 = ld.space.values(d), back.space.values(back.design)
    check("its design written and read back: the curves, every variable (to the 12 figures written)",
          [same_design(d, back.design, BM.CURVES, blade_at, u), max(abs(v1[n] - v2[n]) for n in v1),
           abs(back.design.radius - 0.72), abs(back.design.hub_radius - 0.13)], 0, 1e-8)
    check("... the forms, the free variables, the bounds, the settings, the name and notes",
          [[back.design.curves[c].segments for c in BM.CURVES] == [d.curves[c].segments for c in BM.CURVES],
           back.space.names == ld.space.names, float(np.abs(back.space.all_bounds - ld.space.all_bounds).max()),
           back.settings == st, back.name == "blade", back.notes == ["changed"]], [1, 1, 0, 1, 1, 1], 0)
    p2 = BM.write_component(os.path.join(tmp, "blade2.txt"), back.params, back.design, back.space, back.settings,
                            back.name, back.notes)
    check("written again from what was read: the same file", filecmp.cmp(p1, p2, shallow=False), 1, 0)
    check("LF line endings on every platform", open(p1, "rb").read().count(b"\r"), 0, 0)
    lines = open(p1).read().splitlines()
    i = next(k for k, s in enumerate(lines) if not s.startswith("#")) + 10
    edited = lines[:i] + [lines[i].replace(lines[i].split()[1], f"{float(lines[i].split()[1]) + 0.01:.8f}", 1)] \
        + lines[i + 1:]
    no_vars = [s for s in edited if not s.startswith("# var    pitch.")]
    partial = [s for s in lines if not s.startswith("# var    pitch.v7")]
    clash = [s.replace("# diameter_m    1.44", "# diameter_m    1.5") for s in lines]
    check("refused: a P/D column edited under its var lines, a curve's var lines in part, D against var radius",
          [refused(BM.load_component, text_file(tmp, "e1.txt", edited)),
           refused(BM.load_component, text_file(tmp, "e2.txt", partial)),
           refused(BM.load_component, text_file(tmp, "e3.txt", clash))], [1, 1, 1], 0)
    fitted = BM.load_component(text_file(tmp, "e4.txt", no_vars))
    r = fitted.params.r
    check("the edited column with the curve's var lines deleted: fitted to it (2 segments), held (no vary line)",
          [fitted.design.curves["pitch"].segments, "pitch.v1" in fitted.space.all_names,
           "pitch.v1" in fitted.space.names,
           float(np.abs(fitted.design.at("pitch", r) - fitted.params.values["pitch"]).max()) < 0.02], [2, 1, 0, 1], 0)
    hand = text_file(tmp, "hand.txt", ["# XGeom component", "# kind  blade", "# diameter_m  1.4", "# blades  5",
                                       "# section  naca2416", "# vary  chord  Y  0.1  0.6",
                                       "# r/R  P/D  c/D  t/c  f/c  skew_deg  rake/D"]
                     + [f"{x:.4f}  {1.2 - 0.4 * x:.4f}  {0.2 + 0.3 * x * (1 - x):.4f}  {0.2 - 0.18 * x:.4f}  0.02  "
                        f"{20 * x:.4f}  0" for x in np.linspace(0.2, 1.0, 9)])
    h = BM.load_component(hand)
    check("a hand-written file with a vary line: chord a free Bezier within its range, the others the table's",
          [h.design.curves["chord"].segments, h.design.curves["pitch"].segments, h.params.airfoil == "naca2416",
           all(n.startswith("chord.") for n in h.space.names), min(lo for (lo, hi), n in zip(h.space.bounds,
                                                                                             h.space.names)
                                                                     if n.startswith("chord.v"))], [2, 0, 1, 1, 0.1],
          0)
    sub = os.path.join(tmp, "with_tables")                               # a blade with a section shape per r/R,
    os.makedirs(sub)                                                     # its tables in the file's own folder
    with open(os.path.join(HERE, "airfoil_data_fixed.csv")) as fh:
        tab = fh.read()
    tables = os.path.join(sub, "tables.dat")
    with open(tables, "w") as fh:
        fh.write("".join(f"# r/R {r}\n{tab}" for r in (0.2, 0.6, 1.0)))
    pt = dataclasses.replace(ld.params, section_tables=tables)
    lb = BM.load_component(BM.write_component(os.path.join(sub, "tabled.txt"), pt, ld.design, ld.space, {}, "tabled",
                                              ["a blade with section tables", "a second note"]))
    pb = BM.write_component(os.path.join(tmp, "tabled.txt"), lb.params, lb.design, lb.space, {}, "tabled", lb.notes,
                            lb.extra)
    lb2 = BM.load_component(pb)
    check("a blade with section tables, written into another folder: its section_tables kept (a path that finds "
          "the file), its notes",
          [os.path.exists(XF.resolve(lb2.extra["section_tables"], tmp)), lb2.notes == lb.notes,
           len(lb.notes) >= 2], [1, 1, 1], 0)


def test_planar(tmp):
    print("\nthe rudder, the fin and the wing (wing_modify)")
    for sample, kind in (("wing.txt", "wing"), ("fin.txt", "fin"), ("fin.txt", "rudder")):
        src = WM.write_params(os.path.join(tmp, f"{kind}_table.txt"), WM.read_params(sample))   # the sample's table
        comp = XF.read_component(src)
        check(f"{kind}: the table file of {sample}: no curve or var lines, its geometry and table",
              [not comp.curves and not comp.vars, comp.geometry == {k: v for k, v in XF.read_component(sample)
                                                                    .geometry.items()},
               float(np.abs(comp.table - XF.read_component(sample).table).max())], [1, 1, 0], 0)
        ld = WM.load_component(src, free=("chord", "pitch"))
        vals = ld.space.values(ld.design)
        vals.update({"chord.v1": 1.1 * vals["chord.v1"], "span": 210.0, "dt1.v1": 0.004,
                     "pitch.v2": vals["pitch.v2"] + 0.5})
        d = ld.space.design_of(vals)
        space = ld.space
        if kind == "rudder":                              # pitch and rake as the table has them
            d = WM.refit_to_file(ld.params, WM.refit_to_file(ld.params, d, "pitch", 0), "rake", 0)
            space = WM.WingSpace(ld.params, d, bounds=dict(zip(space.all_names, map(tuple, space.all_bounds))),
                                 free=("chord",))
        p1 = WM.write_component(os.path.join(tmp, f"{kind}.txt"), ld.params, d, space,
                                {"sections": 33, "half": kind == "rudder"}, kind, ld.notes, kind)
        back = WM.load_component(p1)
        p2 = WM.write_component(os.path.join(tmp, f"{kind}2.txt"), back.params, back.design, back.space,
                                back.settings, back.name, back.notes)
        e = np.linspace(0.0, 1.0, 301)
        v1, v2 = space.values(d), back.space.values(back.design)
        check(f"{kind}: written and read back: curves (mm, deg, t/c, f/c), variables (12 figures)",
              [same_design(d, back.design, d.names, lambda q, c, x: q.at(c, x), e),
               max(abs(v1[n] - v2[n]) for n in v1)], 0, 1e-9)
        forms = [back.design.curves[c].segments for c in ("pitch", "rake")]
        check(f"{kind}: kind, span, change points, sections, half, forms, free, the rewrite the same file",
              [back.kind == kind, back.design.span, back.design.changes, back.settings["sections"],
               back.settings.get("half", False) == (kind == "rudder"),
               forms == ([0, 0] if kind == "rudder" else [1, 1]), back.space.names == space.names,
               filecmp.cmp(p1, p2, shallow=False)], [1, 210, 3, 33, 1, 1, 1, 1], 0)
    comp = XF.read_component(os.path.join(tmp, "rudder.txt"))
    check("the rudder's table: 0 in pitch and rake, sweep from 0 at the root",
          [np.abs(comp.column("pitch_deg")).max(), np.abs(comp.column("rake_mm")).max(), comp.column("sweep_mm")[0]],
          0, 0)
    lines = open(os.path.join(tmp, "wing.txt")).read().splitlines()
    pinned = [s for s in lines if not s.startswith("# var    chord.v3")] + []
    root = lines[:12] + ["# var    sweep.v0   0   -20   48   N"] + lines[12:]
    check("refused: a curve's var lines in part, a var line for sweep's pinned root",
          [refused(WM.load_component, text_file(tmp, "w1.txt", pinned)),
           refused(WM.load_component, text_file(tmp, "w2.txt", root))], [1, 1], 0)


def test_hull(tmp):
    print("\nthe hull (hull_modify)")
    suboff = HM.write_params(os.path.join(tmp, "suboff_hull_table.txt"), HM.suboff_params())   # SUBOFF's stations
    for src in (suboff,):
        ld = HM.load_component(src)
        vals = ld.space.values(ld.design)
        vals.update({"nose": 1.05 * vals["nose"], "middle": 0.9 * vals["middle"], "tail_r.N2": 2.2})
        d = ld.space.design_of(vals)
        name = os.path.basename(src)[:-len("_table.txt")]
        p1 = HM.write_component(os.path.join(tmp, f"{name}.txt"), ld.params, d, ld.space, name, ld.notes,
                                settings={"half": True})
        back = HM.load_component(p1)
        p2 = HM.write_component(os.path.join(tmp, f"{name}2.txt"), back.params, back.design, back.space, back.name,
                                back.notes, settings=back.settings)
        x = np.linspace(0.0, d.length * (1.0 - 1e-9), 2001)
        v1, v2 = ld.space.values(d), back.space.values(back.design)
        check(f"{name}: written and read back: half-heights (m), variables; the rewrite the same file",
              [float(np.abs(d.radius("r", x) - back.design.radius("r", x)).max()),
               max(abs(v1[n] - v2[n]) for n in v1), 1 - filecmp.cmp(p1, p2, shallow=False),
               1 - (back.space.names == ld.space.names)], 0, 1e-9)
        check(f"{name}: the stations on the new lengths (from 0 to the end, rising; m), the notes and the half "
              "setting kept",
              [back.params.x[0], back.params.x[-1] - (d.length - (d.cap if back.params.x[-1] < d.length else 0)),
               float(np.diff(back.params.x).min() > 0), back.notes == ld.notes,
               back.settings.get("half", False)], [0, 0, 1, 1, 1], 1e-6 * d.length)
    ld = HM.load_component(suboff)
    el = ld.space.values(ld.design)
    design = HM.HullDesign(ld.design.nose, ld.design.middle, ld.design.tail, ld.design.cap, ld.design.r,
                           ld.design.re, {**{k: c.copy() for k, c in ld.design.curves.items()},
                                          "nose_rp": ld.design.curves["nose_r"].copy(),
                                          "tail_rp": ld.design.curves["tail_r"].copy()}, 0.8 * ld.design.r,
                           0.8 * ld.design.re)
    space = HM.HullSpace(design)
    p = HM.write_component(os.path.join(tmp, "elliptic.txt"), ld.params, design, space, "elliptic")
    back = HM.load_component(p)
    x = np.linspace(0.0, design.length * (1.0 - 1e-9), 801)
    check("elliptical sections: written (rp_m column, axisymmetric N) and read back",
          [back.design.axisymmetric, float(np.abs(back.design.radius("rp", x) - design.radius("rp", x)).max()) < 1e-9,
           XF.read_component(p).has("rp_m"), len(el) < len(space.all_names)], [0, 1, 1, 1], 0)
    lines = open(p).read().splitlines()
    i = next(k for k, s in enumerate(lines) if not s.startswith("#")) + 40
    lines[i] = lines[i].replace(lines[i].split()[1], f"{float(lines[i].split()[1]) + 0.001:.9f}", 1)
    check("refused: a station's r edited under the curves' var lines",
          refused(HM.load_component, text_file(tmp, "h1.txt", lines)), 1, 0)


def test_assembly(tmp):
    print("\nthe assembly file")
    asm = XF.Assembly("suboff", ["the example vehicle"], {"hull": "suboff_hull.txt", "blade": "msc_blade.txt"},
                      {"prop_x": "1", "rudders": "4", "rudder_rake": "none"}, {"samples": "30", "seed": "1"})
    path = XF.write_assembly(os.path.join(tmp, "asm.txt"), asm)
    back = XF.read_assembly(path)
    old_keys = os.path.join(tmp, "old.txt")             # the placement in m (prop_dx, rudder_dx) until 13 Nov 2026
    with open(old_keys, "w") as fh:
        fh.write("# XGeom assembly\n# hull  h.txt\n# prop_dx  0\n")
    check("an assembly with the old placement keys (prop_dx, rudder_dx, in m) is refused, not misread: positions "
          "are x/L now", refused(XF.read_assembly, old_keys), 1, 0)
    check("the assembly file: LF line endings on every platform", open(path, "rb").read().count(b"\r"), 0, 0)
    check("written and read back: name, notes, components, placement, run; the component paths resolved",
          [back.name == "suboff", back.notes == asm.notes, back.components == asm.components,
           back.placement == asm.placement, back.run == asm.run,
           back.component_path("hull") == os.path.join(tmp, "suboff_hull.txt"), back.component_path("fin") is None,
           XF.is_assembly(path)], [1] * 8, 0)
    bad = [text_file(tmp, "a1.txt", ["# XGeom assembly", "# hulls  x.txt"]),
           text_file(tmp, "a2.txt", ["# XGeom assembly", "# hull  x.txt", "1 2 3"]),
           text_file(tmp, "a3.txt", ["# XGeom component", "# hull  x.txt"])]
    check("refused: an unknown key, a table, not an assembly file", [refused(XF.read_assembly, p) for p in bad],
          [1, 1, 1], 0)
    import xgeom_vehicle as XV
    check("the placement keys are xgeom_vehicle.Placement's fields",
          tuple(f.name for f in dataclasses.fields(XV.Placement)) == XF.PLACEMENT_KEYS, 1, 0)


def test_examples():
    print("\nthe example files of this folder")
    for path, kind in (("msc_blade.txt", "blade"), ("wing.txt", "wing"), ("fin.txt", "fin"),
                       ("suboff_hull.txt", "hull")):
        if not os.path.exists(path):
            check(f"{path} is there", 0, 1, 0)
            continue
        ld = XF.load(path)
        check(f"{path}: a {kind} component, read through its module", ld.kind == kind, 1, 0)


def test_gui(tmp):
    print("\nthe window: Save set-up ... and Load ... with component files (xgeom_tool.py)")
    try:
        import tkinter as tk
        root = tk.Tk()
    except Exception as exc:                                   # no tkinter or no display
        print(f"       skipped: {exc}")
        return
    import time
    import xgeom_tool as XT

    def settle(n=5):
        for _ in range(n):
            root.update()
            time.sleep(0.03)
    save, open_ = XT.filedialog.asksaveasfilename, XT.filedialog.askopenfilename
    try:
        old = text_file(tmp, "old_blade.dat", ["# XGeom propeller blade parameters", "# diameter_m 1.4"])
        js = text_file(tmp, "old_design_space.json", ['{"geometry": "blade", "params_file": "x.dat", "space": {}}'])
        msgs = []
        for fn in (lambda: XT.load_adapter("blade", old), lambda: XT.App(root, "blade", params=js),
                   lambda: XT.App(root, "vehicle", params=[js])):
            try:
                fn()
                msgs.append("")
            except ValueError as exc:
                msgs.append(str(exc))
        check("the tool refuses an old parameter file (--file, Load ...) and an old set-up JSON (--file), before "
              "any window is built, saying why",
              ["an old blade parameter file" in msgs[0], "a JSON file, not a component file" in msgs[1],
               "a JSON file, not a component file" in msgs[2], len(root.winfo_children())], [1, 1, 1, 0], 0)
        app = XT.App(root, "vehicle")
        settle()
        cases = (("blade", "radius", 0.69, "pitch.v1", "msc_blade.txt"),
                 ("fin", "chord.v3", 210.0, "chord.v0", "fin.txt"),
                 ("wing", "pitch.v1", 1.5, "chord.v1", "wing.txt"),
                 ("hull", "nose", 1.1, "middle", "suboff_hull.txt"))
        for kind, name, value, held, default in cases:
            app.switch(kind)
            settle()
            ad = app.ad
            check(f"{kind}: starts from {default}; the File box names it; Save set-up opens a dialog",
                  [os.path.basename(ad.file) == default, app.save_target()[1] == default], [1, 1], 0)
            if kind == "blade":                                # pitch from the table's form to 2 segments
                app.curve.set("pitch")
                app.on_curve()
                app.nseg.set(2)
                app.on_segments()
                settle()
            ad.set_free(name, True)
            app.set_value(name, value, None)
            ad.set_free(held, not ad.is_free(held))
            flag = ad.is_free(held)
            if kind == "blade":
                app.sec["sections"].set(40)
                app.on_sections()
            elif kind != "hull":
                app.wsec["sections"].set(29)
                app.on_wing_sections()
            settle()
            target = os.path.join(tmp, f"gui_{kind}.txt")
            seen = {}
            XT.filedialog.asksaveasfilename = lambda **kw: (seen.update(kw), target)[1]
            app.on_save()
            settle()
            values, meta = dict(ad.values), {k: dict(m) for k, m in ad.meta.items()}
            check(f"{kind}: Save set-up wrote a {kind} component file where the dialog said; it is the file in use",
                  [XF.component_kind(target) == kind, seen.get("initialfile") == default, ad.file == target,
                   app.save_target()[1] == os.path.basename(target)], [1, 1, 1, 1], 0)
            for path in (os.path.join(HERE, default), target):
                XT.filedialog.askopenfilename = lambda **kw: path
                app.on_load_params()
                settle()
            ad = app.ad
            same = [abs(ad.values[k] - values[k]) <= 1e-9 * max(1.0, abs(values[k])) for k in values]
            check(f"{kind}: Load ... the default file, then the saved one: every value, bound and free flag back",
                  [all(same), ad.meta == meta, ad.is_free(held) == flag, abs(ad.get(name) - value) < 1e-9],
                  [1, 1, 1, 1], 0)
            if kind == "blade":
                check("blade: pitch 2 segments and the sections setting back from the file, in its boxes",
                      [ad.segments("pitch"), ad.settings["sections"], int(app.sec["sections"].get())], [2, 40, 40], 0)
                check("blade: no half-body setting (a blade has none)", "half" in ad.settings, 0, 0)
            if kind in ("fin", "wing"):
                check(f"{kind}: the sections setting back from the file, in its box",
                      [ad.settings["sections"], int(app.wsec["sections"].get())], [29, 29], 0)
            if kind in ("fin", "hull"):
                app.vhalf.set(True)
                app.on_half()
                target2 = os.path.join(tmp, f"gui_{kind}_half.txt")
                XT.filedialog.asksaveasfilename = lambda **kw: target2
                app.on_save()
                settle()
                XT.filedialog.askopenfilename = lambda **kw: target2
                app.vhalf.set(False)
                app.ad.settings["half"] = False
                app.on_load_params()
                settle()
                check(f"{kind}: the half-body switch saves with the set-up and loads back (box ticked)",
                      [app.ad.settings.get("half"), bool(app.vhalf.get()),
                       XF.load(target2).settings.get("half")], [1, 1, 1], 0)
                app.vhalf.set(False)
                app.on_half()
    finally:
        XT.filedialog.asksaveasfilename, XT.filedialog.askopenfilename = save, open_
        root.destroy()


def main():
    print("XGeom input files: self-check")
    cwd = os.getcwd()
    os.chdir(HERE)
    try:
        with tempfile.TemporaryDirectory() as tmp:
            test_text(tmp)
            test_blade(tmp)
            test_planar(tmp)
            test_hull(tmp)
            test_assembly(tmp)
            test_examples()
            if "--gui" in sys.argv:
                test_gui(tmp)
    finally:
        os.chdir(cwd)
    print()
    if _FAILED:
        print(f"{len(_FAILED)} check(s) FAILED: " + ", ".join(_FAILED))
        raise SystemExit(1)
    print("all checks passed")


if __name__ == "__main__":
    sys.path.insert(0, HERE)
    main()
