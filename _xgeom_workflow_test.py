"""
_xgeom_workflow_test.py

Self-check for the optimization workflow (3 Dec 2026): the sample file (xgeom_files.py), a set-up file as a design
space (xgeom_space.py), the entry point that draws the first designs (Initial_sampling.py) and XGeom without the
window, which builds their CAD (xgeom_headless.py).

    python _xgeom_workflow_test.py           the files, the design space, the sampling, and the CAD of fins (a few
                                             seconds each) when pythonocc-core or cadquery-ocp is here
    python _xgeom_workflow_test.py --cad     also a blade sample's CAD (about a minute)
"""

import contextlib
import io
import json
import os
import shutil
import sys
import tempfile

import numpy as np

import blade_modify as BM
import cad_kernel as CK
import Initial_sampling as IS
import xgeom_files as XF
import xgeom_headless as XH
import xgeom_space as XS

_FAILED = []
HERE = os.path.dirname(os.path.abspath(__file__))
FIN, BLADE = os.path.join(HERE, "fin.txt"), os.path.join(HERE, "msc_blade.txt")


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
    except (ValueError, SystemExit):
        return 1


def stop_text(fn, *args, **kw):
    """What fn(...) says as it stops (its SystemExit's text; '' when it does not stop)."""
    try:
        fn(*args, **kw)
        return ""
    except SystemExit as exc:
        return str(exc)


def set_row(paths, case, name, value):
    """A round-0 table's row changed in one variable and its sample file removed, for Initial_sampling to write
    again from the table: a table whose row cannot be built, as the infill code's can be."""
    with open(paths["control_points"]) as fh:
        lines = fh.read().split("\n")
    row = lines[1 + case].split()
    row[lines[0].split().index(name)] = f"{value:.10g}"
    lines[1 + case] = " ".join(row)
    with open(paths["control_points"], "w") as fh:
        fh.write("\n".join(lines))
    os.remove(os.path.join(paths["samples_dir"], f"sample_{case}.txt"))


def quiet(fn, *args, **kw):
    """fn(...) with what it prints kept: (its result, the text)."""
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        out = fn(*args, **kw)
    return out, buf.getvalue()


def text_file(tmp, name, lines):
    path = os.path.join(tmp, name)
    with open(path, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    return path


def blade_setup(tmp):
    """A blade set-up as the design tool saves it: the MSc blade with pitch and chord of 2 segments, five free
    variables, P4's pitch between P1's and 1.4 (a dependent bound) and the tip's pitch under 0.9 of the root's (a
    relation)."""
    import xgeom_blade as XBL
    ad = XBL.BladeAdapter(params=BLADE)
    ad.set_segments("pitch", 2)
    ad.set_segments("chord", 2)
    free = ("pitch.v1", "pitch.u4", "pitch.v4", "pitch.v7", "chord.v4")
    for n in ad.space.all_names:
        ad.set_free(n, n in free)
    ad.set_bounds("pitch.v1", 0.9, 1.3)
    ad.set_bounds("pitch.v7", 0.5, 1.2)
    ad.set_bounds("pitch.v4", "pitch.v1", 1.4)
    ad.set_relation("pitch.v7", "< 0.9*pitch.v1")
    return ad.save_file(os.path.join(tmp, "blade_setup.txt")), free


def cone_setup(tmp):
    """A blade set-up on a conic hub with the skew of its root free (the MSc blade, the skew 1 segment, its
    root's value within +-60 deg): a root with skew lies elsewhere along the axis, so many of its designs have
    a root that is not on the hub."""
    import xgeom_blade as XBL
    ad = XBL.BladeAdapter(params=BLADE)
    ad.set_hub_shape("cone")
    ad.set_segments("skew", 1)
    for n in ad.space.all_names:
        ad.set_free(n, n in ("skew.v0", "skew.v1"))
    ad.set_bounds("skew.v0", -60.0, 60.0)
    return ad.save_file(os.path.join(tmp, "cone_setup.txt"))


# --------------------------------------------------------------------------

def test_sample_file(tmp):
    print("\nthe sample file (xgeom_files.py)")
    values = {"pitch.v1": 1.1032, "pitch.v4": 1.3105123456789, "skew.v2": -36.21, "span": 0.0}
    path = XF.write_sample(os.path.join(tmp, "samples", "initial", "sample_12.txt"),
                           XF.Sample("../../my_blade.txt", 12, ["round 0", "a second note"], values))
    back = XF.read_sample(path)
    with open(path, "rb") as fh:
        data = fh.read()
    check("written and read back: the set-up, the case, the notes, the values in order (12 figures); '# XGeom "
          "sample' first, LF only; the set-up's path relative to the sample file",
          [back.setup == "../../my_blade.txt", back.case, back.notes == ["round 0", "a second note"],
           list(back.values) == list(values), max(abs(back.values[n] - v) for n, v in values.items()),
           data.startswith(b"# XGeom sample\n"), b"\r" in data, XF.is_sample(path), XF.is_component(path),
           back.setup_path() == os.path.join(tmp, "my_blade.txt")], [1, 12, 1, 1, 0, 1, 0, 1, 0, 1], 1e-11)
    head = ["# XGeom sample", "# setup  s.txt", "# case  3"]
    bad = {"no setup line": [head[0], head[2], "a 1"], "no values": head, "a name twice": head + ["a 1", "a 2"],
           "a value that is no number": head + ["a one"], "three words": head + ["a 1 2"],
           "a header line under the values": head + ["a 1", "# note late"], "an unknown key": head + ["# kind fin"],
           "a case that is no whole number": head[:2] + ["# case 1.5", "a 1"], "not a sample file": ["# XGeom "
                                                                                                    "component"]}
    got = [refused(XF.read_sample, text_file(tmp, f"bad{i}.txt", lines)) for i, lines in enumerate(bad.values())]
    check("refused: " + ", ".join(bad), got, [1] * len(bad), 0)
    plain = XF.read_sample(text_file(tmp, "plain.txt", [head[0], head[1], "", "a 1e-3", "b  -2"]))
    check("no case line: case None; blank lines skipped", [plain.case is None, plain.values["a"], plain.values["b"]],
          [1, 1e-3, -2], 0)


def test_space(tmp):
    print("\na set-up file as a design space (xgeom_space.py)")
    setup, free = blade_setup(tmp)
    sp = XS.Space(setup)
    ld = BM.load_component(setup)
    j = sp.names.index("pitch.v4")
    check("the blade's set-up: its free variables the design vector (the kind's own space), P4's pitch a fraction "
          "(bounds 0 .. 1); the set-up's own design inside the bounds, buildable",
          [sp.kind == "blade", sp.names == list(ld.space.names), sorted(sp.names) == sorted(free),
           np.abs(sp.bounds - ld.space.bounds).max(), sp.fractions == ("pitch.v4",), *sp.bounds[j],
           np.all((sp.x0 >= sp.bounds[:, 0]) & (sp.x0 <= sp.bounds[:, 1])), len(sp.problems(sp.x0))],
          [1, 1, 1, 0, 1, 0, 1, 1, 0], 0)
    x = sp.x0.copy()
    x[sp.names.index("pitch.v1")], x[j], x[sp.names.index("pitch.v7")] = 1.0, 0.25, 0.6
    vals = sp.values(x)
    check("values(x): each free variable's value, P4's pitch placed between its bounds (1 + 0.25 (1.4 - 1)); "
          "vector(values) gives x back; the design's own values the same",
          [vals["pitch.v4"], np.abs(sp.vector(vals) - x).max(),
           max(abs(ld.space.values(sp.design(x))[n] - v) for n, v in vals.items())], [1.1, 0, 0], 1e-12)
    hi = x.copy()
    hi[sp.names.index("pitch.v7")] = 1.1                                # above 0.9 x 1.0
    out = x.copy()
    out[j] = 1.2                                                        # a fraction above 1
    check("problems: none for x; the relation that does not hold (named); an entry outside its bounds",
          [len(sp.problems(x)), len(sp.problems(hi)), "does not satisfy < 0.9*pitch.v1" in sp.problems(hi)[0],
           "outside its bounds" in sp.problems(out)[0]], [0, 1, 1, 1], 0)
    check("vector() refuses values that are not the free variables' (one missing, one more)",
          [refused(sp.vector, {n: v for n, v in vals.items() if n != "pitch.v7"}),
           refused(sp.vector, dict(vals, radius=0.7))], [1, 1], 0)
    sample = sp.write_sample(os.path.join(tmp, "s", "sample_7.txt"), x, 7, ["a note"])
    sp2, x2, smp = XS.load_sample(sample)
    full = sp.write_setup(os.path.join(tmp, "g", "sample_blade7.txt"), x)
    l2 = BM.load_component(full)
    check("a sample file written and loaded with its set-up: the same vector; the design as a set-up of its own "
          "(write_setup): read back the same vector, variables, bounds and relation",
          [np.abs(x2 - x).max(), smp.case, sp2 is XS.space_of(setup), smp.setup_path() == setup,
           np.abs(l2.space.to_vector(l2.design) - x).max(), l2.space.names == sp.names,
           np.abs(l2.space.bounds - sp.bounds).max(), l2.space.relation("pitch.v7") == "< 0.9*pitch.v1"],
          [0, 7, 1, 1, 0, 1, 0, 1], 1e-11)
    names, bounds, x0, fractions = XS.read_table(text_file(tmp, "design_space.dat", sp.table_text(tmp).split("\n")))
    check("the design space as a table (design_space.dat) and read back: names, bounds, the set-up's own vector, "
          "the fractions", [names == sp.names, np.abs(bounds - sp.bounds).max(), np.abs(x0 - sp.x0).max(),
                            fractions == sp.fractions], [1, 0, 0, 1], 1e-11)
    other = text_file(tmp, "other.txt", open(sample).read().replace("pitch.v7", "pitch.w23").split("\n")[:-1])
    check("refused: a set-up with nothing free (msc_blade.txt); a sample whose variables are not its set-up's "
          "free ones; a sample whose set-up is not there",
          [refused(XS.Space, BLADE), refused(XS.load_sample, other),
           refused(XS.load_sample, text_file(tmp, "lost.txt", ["# XGeom sample", "# setup nowhere.txt", "a 1"]))],
          [1, 1, 1], 0)
    kinds = {"fin.txt": "fin", "wing.txt": "wing", "rudder.txt": "rudder", "bwb_glider.txt": "bwb",
             "suboff_hull.txt": "hull"}
    got = []
    for name, kind in kinds.items():
        s = XS.Space(os.path.join(HERE, name))
        xs = s.bounds[:, 0] + 0.4 * (s.bounds[:, 1] - s.bounds[:, 0])
        p = s.write_setup(os.path.join(tmp, "k", f"sample_{kind}1.txt"), xs)
        l3 = XF.load(p)
        got += [s.kind == kind, len(s.problems(s.x0)), float(np.abs(s.vector(s.values(xs)) - xs).max()) < 1e-12,
                l3.kind == kind and float(np.abs(l3.space.to_vector(l3.design) - xs).max()) < 1e-9 * np.abs(xs).max()]
    check("every kind's samples (" + ", ".join(kinds.values()) + "): the kind, its own design buildable, values and "
          "vector, a design written as a set-up and read back", got, [1, 0, 1, 1] * len(kinds), 0)
    rudder = os.path.join(HERE, "outputs", "modified", "add_to_original.txt")
    if os.path.exists(rudder):
        s = XS.Space(rudder)
        xs = s.x0.copy()
        xs[s.names.index("P2z.f1")] = 0.3                               # P2 raised: a third of the way to its high law
        l4 = XF.load(s.write_setup(os.path.join(tmp, "k", "sample_rudder_h1.txt"), xs))
        check("the rudder modified below H (add_to_original.txt, kind rudder_h): its own design buildable (inside "
              "the original too); a design with P2 raised buildable, written as a set-up and read back",
              [s.kind == XF.MODIFIED, len(s.problems(s.x0)), len(s.problems(xs)),
               np.abs(l4.space.to_vector(l4.design) - xs).max() < 1e-9, np.abs(s.vector(s.values(xs)) - xs).max()],
              [1, 0, 0, 1, 0], 1e-12)
    else:
        print("       the rudder modified below H skipped: no outputs/modified/add_to_original.txt here")


def test_sampling(tmp):
    print("\nInitial_sampling.py")
    root = os.path.join(tmp, "campaign_fin")
    (sp, x, paths), said = quiet(IS.run, FIN, 0, root, 8, 5)
    table = np.loadtxt(paths["control_points"], skiprows=1)
    with open(paths["control_points"]) as fh:
        names = fh.readline().split()
    lo, hi = sp.bounds[:, 0], sp.bounds[:, 1]
    strata = np.floor(8 * (table - lo) / (hi - lo) * (1 - 1e-12)).astype(int)
    samples = sorted(os.listdir(paths["samples_dir"]), key=lambda n: int(n[7:-4]))
    vectors = np.array([XS.load_sample(os.path.join(paths["samples_dir"], n))[1] for n in samples])
    s3 = XF.read_sample(os.path.join(paths["samples_dir"], "sample_3.txt"))
    check("round 0 on fin.txt, 8 designs: the table under the variables' names, inside the bounds, a Latin "
          "hypercube (each variable once in each eighth of its range); a sample file per design (sample_0 .. 7) "
          "with the table's row as its vector, its case and its set-up; design_space.dat; all buildable",
          [names == sp.names, table.shape == (8, len(sp)), np.all((table >= lo) & (table <= hi)),
           all(sorted(col) == list(range(8)) for col in strata.T), samples == [f"sample_{k}.txt" for k in range(8)],
           np.abs(vectors - table).max() / np.abs(table).max() < 1e-11, s3.case, s3.setup_path() == FIN,
           XS.read_table(paths["design_space"])[0] == sp.names, "all buildable" in said,
           np.abs(x - table).max()], [1, 1, 1, 1, 1, 1, 3, 1, 1, 1, 0], 0)
    before = open(paths["control_points"]).read()
    os.remove(os.path.join(paths["samples_dir"], "sample_5.txt"))
    (_, x_again, _), said = quiet(IS.run, FIN, 0, root, 3, 99)
    (_, x_other, p_other), _ = quiet(IS.run, FIN, 0, os.path.join(tmp, "campaign_fin2"), 8, 5)
    (_, x_seed, _), _ = quiet(IS.run, FIN, 0, os.path.join(tmp, "campaign_fin3"), 8, 6)
    check("run again (other settings): the table kept as it is, only the missing sample file written; the same "
          "seed in another folder gives the same designs, another seed others",
          [open(paths["control_points"]).read() == before, "1 sample files written" in said, len(x_again),
           os.path.exists(os.path.join(paths["samples_dir"], "sample_5.txt")), np.abs(x_other - x).max(),
           np.abs(x_seed - x).max() > 0], [1, 1, 8, 1, 0, 1], 0)
    s4 = os.path.join(paths["samples_dir"], "sample_4.txt")
    with open(s4) as fh:
        own = fh.read()
    lines = own.split("\n")
    k = [t.startswith("chord.v3 ") for t in lines].index(True)
    another = "\n".join(lines[:k] + [f"chord.v3 {1.001 * float(lines[k].split()[1]):.12g}"] + lines[k + 1:])
    elsewhere = own.replace(XF.read_sample(s4).setup, shutil.copy(FIN, os.path.join(tmp, "fin_of_before.txt")))
    said = []
    for text in (another, elsewhere):
        with open(s4, "w") as fh:
            fh.write(text)
        said.append(stop_text(quiet, IS.run, FIN, 0, root))
        with open(s4) as fh:
            said.append(fh.read() == text)
    with open(s4, "w") as fh:
        fh.write(own)
    check("a sample file left from another table or set-up (4 Dec 2026): the script stops and names it (its "
          "values are another design's; its set-up is another file), nothing overwritten; Space.mismatch tells "
          "a sample file from a design to the figures the files carry",
          ["sample_4.txt: its values are another design's" in said[0] and "nothing is overwritten" in said[0], said[1],
           "sample_4.txt: its set-up is" in said[2] and "fin_of_before.txt" in said[2], said[3],
           sp.mismatch(s4, x[4]) == "", sp.mismatch(s4, x[4] * (1 + 1e-9)) == "",
           sp.mismatch(s4, x[4] * 1.001) == sp.mismatch(s4, x[3]) == "its values are another design's",
           sp.mismatch(s4, x[4][:-1]) == "its variables are not the set-up's free ones",
           stop_text(quiet, IS.run, FIN, 0, root) == ""], [1, 1, 1, 1, 1, 1, 1, 1, 1], 0)
    setup, _ = blade_setup(tmp)
    root_b = os.path.join(tmp, "campaign_blade")
    (sb, xb, pb), said = quiet(IS.run, setup, 0, root_b, 6, 1)
    check("round 0 on the blade's set-up (a relation, a dependent bound): the points that cannot be built are no "
          "samples (a larger hypercube, the most spread out kept): 6 designs, each buildable, inside the bounds",
          ["cannot be built" in said and "most spread out kept" in said, len(xb),
           sum(len(sb.problems(v)) for v in xb), np.all((xb >= sb.bounds[:, 0]) & (xb <= sb.bounds[:, 1]))],
          [1, 6, 0, 1], 0)
    with open(pb["control_points"]) as fh:
        head = fh.readline()
    paths1 = IS.infill_paths(1, root=root_b)
    rows = np.vstack([xb[2], sb.x0, xb[4]])
    rows[2, sb.names.index("pitch.v7")] = 1.19                           # breaks the relation
    with open(paths1["control_points"], "w") as fh:                      # as the infill code writes its proposals
        fh.write(head + "".join(" ".join(f"{v:.10g}" for v in r) + "\n" for r in rows))
    (s1, x1, _), said = quiet(IS.run, None, 1, root_b)
    files = sorted(os.listdir(paths1["samples_dir"]))
    check("round 1: the infill code's table read (the set-up taken from design_space.dat), its sample files "
          "sample_100 .. 102; the row that cannot be built reported and still written; round 2 without a table "
          "refused; another set-up in the campaign's folder refused",
          [s1.setup == setup, files == ["sample_100.txt", "sample_101.txt", "sample_102.txt"],
           np.abs(XS.load_sample(os.path.join(paths1["samples_dir"], "sample_101.txt"))[1] - rows[1]).max() < 1e-9,
           "row 2 (case 102) cannot be built" in said, refused(quiet, IS.run, None, 2, root_b),
           refused(quiet, IS.run, FIN, 0, root_b), refused(quiet, IS.run, None, 0, os.path.join(tmp, "nowhere"))],
          [1, 1, 1, 1, 1, 1, 1], 0)
    cone = cone_setup(tmp)
    (sc, xc, _), said = quiet(IS.run, cone, 0, os.path.join(tmp, "campaign_cone"), 6, 2)
    roots = [BM.root_on_hub(sc.design(v), sc.ld.params) for v in xc]
    far = sc.x0.copy()
    far[sc.names.index("skew.v0")] = 55.0                               # the root 55 deg round: off the hub's end
    check("round 0 on a conic hub with the root's skew free (4 Dec 2026): the designs whose root is not "
          "completely on the hub are no samples (the reason said: the hub and the root); every design kept has "
          "its root on the hub (blade_modify.root_on_hub: no problem, the footprint inside its sector); a root "
          "55 deg round is refused by problems()",
          ["cannot be built" in said and "blade root" in said, len(xc), sum(len(r["problems"]) for r in roots),
           min(r["gap_deg"] for r in roots) > 1.0, len(sc.problems(far)) > 0], [1, 6, 0, 1, 1], 0)
    blank = os.path.join(tmp, "My  set ups", "of things")               # blanks, two in a row too
    os.makedirs(blank)
    setup_s = shutil.copy(FIN, os.path.join(blank, "my fin.txt"))
    root_s = os.path.join(tmp, "camp one")
    (ss, _, ps), _ = quiet(IS.run, setup_s, 0, root_s, 2, 1)
    with open(IS.infill_paths(1, root=root_s)["control_points"], "w") as fh:
        fh.write(" ".join(f"{v:.10g}" for v in ss.x0) + "\n")
    (s2, _, p2), _ = quiet(IS.run, None, 1, root_s)
    check("folders with blanks in their names: design_space.dat names the set-up and a later round finds it; a "
          "sample file's set-up is found",
          [IS.setup_of(ps["design_space"]) == setup_s, s2.setup == setup_s,
           XF.read_sample(os.path.join(p2["samples_dir"], "sample_100.txt")).setup_path() == setup_s], [1, 1, 1], 0)
    return root, root_b


def test_headless(tmp, root, root_b, cad):
    print("\nxgeom_headless.py")
    paths, paths_b = IS.infill_paths(0, root=root), IS.infill_paths(0, root=root_b)
    s0 = os.path.join(paths["samples_dir"], "sample_0.txt")
    b0 = os.path.join(paths_b["samples_dir"], "sample_0.txt")
    bad = os.path.join(IS.infill_paths(1, root=root_b)["samples_dir"], "sample_102.txt")
    check("what a file is: a sample (its set-up's kind, the case sample_<kind><case>), a set-up (its kind and "
          "name); another file refused",
          [XH.describe(s0)[:2] == ("fin", "sample_fin0"), XH.describe(b0)[:2] == ("blade", "sample_blade0"),
           XH.describe(FIN) == ("fin", "fin", FIN), refused(XH.describe, paths["control_points"])], [1, 1, 1, 1], 0)
    out = os.path.join(tmp, "geometry_bad")
    os.makedirs(out)
    for ext in (".step", ".iges", ".txt"):                               # an earlier build's files
        text_file(out, "sample_blade102" + ext, ["an earlier build"])
    res = XH.run_one(bad, out, timeout=0)
    with open(os.path.join(out, "sample_blade102_cad.json")) as fh:
        rec = json.load(fh)
    check("a sample that cannot be built: no CAD, the reason (the relation), the outcome also in "
          "<case>_cad.json with the design checks' number; an earlier build's .step and .iges removed (its other "
          "files stay); a set-up is not built beside itself under its own name",
          [res["ok"], res["message"].startswith("no CAD: pitch.v7"), rec["message"] == res["message"],
           res["case"] == "sample_blade102", rec["checks"] == XH.CHECKS,
           sorted(n for n in os.listdir(out) if not n.endswith(".json")) == ["sample_blade102.txt"],
           XH.run_one(FIN, HERE, timeout=0)["ok"], "replace it" in XH.run_one(FIN, HERE, timeout=0)["message"]],
          [0, 1, 1, 1, 1, 1, 0, 1], 0)
    counted = os.path.join(tmp, "geometry_counted")                      # three CADs' records, one with a face more
    os.makedirs(counted)
    fins = {c: os.path.join(paths["samples_dir"], f"sample_{c}.txt") for c in (0, 1, 2, 3)}
    for c, n in ((0, 10), (1, 10), (2, 11)):
        with open(os.path.join(counted, f"sample_fin{c}_cad.json"), "w") as fh:
            json.dump({"ok": True, "faces": n}, fh)
    check("the faces of a round's CADs (faces_report; a mesh script counts on the same faces in every design): the "
          "same number in each said so; one that differs named with its case; a record without a count (a CAD "
          "of before) left out, and nothing said when none has one",
          [XH.faces_report(counted, fins, [0, 1]) == "every CAD has 10 faces",
           XH.faces_report(counted, fins, [0, 1, 2, 3])
           == "the CADs do NOT all have the same faces: 10 in 2 of them; 11 in case 2",
           XH.faces_report(counted, fins, [3]) == ""], [1, 1, 1], 0)
    if not CK.available():
        res = XH.run_one(s0, os.path.join(tmp, "geometry_none"), timeout=0)
        check("no OCCT binding here: the design's set-up file written, no CAD and the message says why",
              [res["ok"], "no CAD" in res["message"], os.path.exists(res["files"].get("setup", ""))], [0, 1, 1], 0)
        print("       the CAD checks skipped: no pythonocc-core or cadquery-ocp here")
        return
    import xgeom_wing as XW
    out = os.path.join(tmp, "geometry_one")
    res = XH.run_one(s0, out, iges=True, timeout=0)
    ad = XW.FinAdapter(params=res["files"]["setup"])                     # the same design through the tool's adapter
    ad.out_dir, ad.settings["plot"] = os.path.join(tmp, "tool"), False
    step = ad.build_task("t")()["view"]
    v_h, v_t = (CK.mass_properties(CK.read_step(p))[0] for p in (res["files"]["step"], step))
    sp, x0, _ = XS.load_sample(s0)
    check("a fin sample built in this process: sample_fin0.step and .iges (--iges), its set-up file (the sample's "
          "vector), the outcome with the CAD's number of faces; the same solid as the design tool's CAD of that "
          "set-up",
          [res["ok"], res["faces"] == 6, os.path.basename(res["files"]["step"]) == "sample_fin0.step",
           os.path.getsize(res["files"]["iges"]) > 1000, np.abs(XS.Space(res["files"]["setup"]).x0 - x0).max() < 1e-9,
           np.abs(np.array(res["vector"]) - x0).max(), v_h / v_t - 1.0, "solid valid" in res["message"]],
          [1, 1, 1, 1, 1, 0, 0, 1], 1e-12)
    stopped = XH.run_one(s0, os.path.join(tmp, "geometry_timeout"), timeout=0.05)
    alone = XH.run_one(FIN, os.path.join(tmp, "geometry_original"), timeout=300)
    check("in a process of its own: stopped at the timeout (0.05 s: no CAD, 'timeout'); a set-up file by itself "
          "(fin.txt): fin.step",
          [stopped["ok"], "timeout" in stopped["message"], alone["ok"],
           os.path.basename(alone["files"].get("step", "")) == "fin.step"], [0, 1, 1, 1], 0)
    set_row(paths, 6, "chord.v3", -40.0)                                  # a design that cannot be built
    quiet(IS.run, FIN, 0, root)
    done, said = quiet(XH.run_round, 0, root, False, 300, 4)
    table = np.loadtxt(paths["control_points"], skiprows=1)
    acc, rej = np.loadtxt(paths["cad_accepted"], ndmin=2), np.loadtxt(paths["cad_rejected"], ndmin=2)
    again, said2 = quiet(XH.run_round, 0, root, False, 300, 2)
    geo = set(os.listdir(paths["geometry_dir"]))
    check("a campaign round (--round 0, 4 at a time): the CAD of 7 of the 8 samples in geometry/initial, the "
          "accepted list (case, the table's row) and the rejected one (case 6); the round says its CADs' faces "
          "(6 in each); run again: the 7 skipped, case 6 tried again",
          [len(done), sum(r["ok"] for r in done), acc[:, 0].tolist() == [0, 1, 2, 3, 4, 5, 7],
           np.abs(acc[:, 1:] - table[[0, 1, 2, 3, 4, 5, 7]]).max(), rej[:, 0].tolist() == [6],
           np.abs(rej[0, 1:] - table[6]).max(), {"sample_fin0.step", "sample_fin7.step", "sample_fin0.txt"} <= geo,
           "sample_fin6.step" in geo, "every CAD has 6 faces" in said, len(again), "7 with CAD already" in said2],
          [8, 7, 1, 0, 1, 0, 1, 0, 1, 1, 1], 0)
    for case, change in ((3, "checks"), (5, "checks"), (1, "source_md5"), (2, "setup_md5")):
        record = os.path.join(paths["geometry_dir"], f"sample_fin{case}_cad.json")
        with open(record) as fh:                              # accepted CADs that are not their samples' of now:
            rec = json.load(fh)                               # 3 and 5 of before the checks of now, 1 built from
        if change == "checks":                                # another sample file, 2 from another set-up
            del rec["checks"]
        else:
            rec[change] = "0" * 32
        with open(record, "w") as fh:
            json.dump(rec, fh)
    set_row(paths, 5, "chord.v3", -40.0)                      # and 5 a design the checks refuse
    quiet(IS.run, FIN, 0, root)
    with open(paths["cad_accepted"], "a") as fh:              # a row left from a longer table
        fh.write("9 " + " ".join(f"{v:.10g}" for v in table[0]) + "\n")
    third, said3 = quiet(XH.run_round, 0, root, False, 300, 2)
    acc, rej = np.loadtxt(paths["cad_accepted"], ndmin=2), np.loadtxt(paths["cad_rejected"], ndmin=2)
    geo = set(os.listdir(paths["geometry_dir"]))
    recs = []
    for case in (1, 2, 3):
        with open(os.path.join(paths["geometry_dir"], f"sample_fin{case}_cad.json")) as fh:
            recs.append(json.load(fh))
    check("accepted cases whose CAD is not their sample's of now (its <case>_cad.json: built under older design "
          "checks, from another sample file, from another set-up): checked and built again, said so; those that are "
          "still designs keep a CAD, the one the checks refuse goes to the rejected list and its .step is "
          "removed; the others are skipped; a row of the lists with no sample file is taken off",
          ["checked and built again, 4 of the accepted cases (1, 2, 3, 5)" in said3,
           "taken off the lists, the cases with no sample file: 9\n" in said3,
           sorted(r["case"] for r in third) == [f"sample_fin{c}" for c in (1, 2, 3, 5, 6)],
           acc[:, 0].tolist() == [0, 1, 2, 3, 4, 7], rej[:, 0].tolist() == [5, 6],
           all(r["checks"] == XH.CHECKS and r["setup_md5"] == XH._md5(FIN) for r in recs),
           recs[0]["source_md5"] == XH._md5(os.path.join(paths["samples_dir"], "sample_1.txt")),
           "sample_fin3.step" in geo, "sample_fin5.step" in geo], [1, 1, 1, 1, 1, 1, 1, 1, 0], 0)
    s4 = os.path.join(paths["samples_dir"], "sample_4.txt")
    with open(s4) as fh:
        own = fh.read().split("\n")
    k = [t.startswith("chord.v3 ") for t in own].index(True)
    with open(s4, "w") as fh:                                 # a sample file left from another table
        fh.write("\n".join(own[:k] + [f"chord.v3 {1.001 * float(own[k].split()[1]):.12g}"] + own[k + 1:]))
    lists = [open(paths[n]).read() for n in ("cad_accepted", "cad_rejected")]
    said4 = stop_text(quiet, XH.run_round, 0, root, False, 300, 2)
    with open(s4, "w") as fh:
        fh.write("\n".join(own))
    s44 = shutil.copy(s4, os.path.join(paths["samples_dir"], "sample_44.txt"))
    said5 = stop_text(quiet, XH.run_round, 0, root, False, 300, 2)
    os.remove(s44)
    check("a round with a sample file that is not its table's row (left from another table: its CAD would be "
          "listed with the table's vector): the round stops before it builds, names the file and what to do; "
          "so does one with a sample the table has no row for; the lists are left as they were",
          ["initial_control_points.txt: 1 in " in said4 and "sample_4.txt: its values are another design's" in said4,
           "run Initial_sampling.py again" in said4, "sample_44.txt: not a row of the table" in said5,
           lists == [open(paths[n]).read() for n in ("cad_accepted", "cad_rejected")],
           stop_text(quiet, XH.run_round, 0, root, False, 300, 2) == ""], [1, 1, 1, 1, 1], 0)
    if cad:
        res = XH.run_one(b0, os.path.join(tmp, "geometry_blade"), timeout=900)
        check("a blade sample (--cad): sample_blade0.iges, the DRDC surfaces with the hub sector, and .step",
              [res["ok"], os.path.getsize(res["files"].get("iges", b0)) > 1e5,
               os.path.basename(res["files"].get("iges", "")) == "sample_blade0.iges",
               CK.count_faces(CK.read_step(res["files"]["step"]))], [1, 1, 1, 8], 0)


def main():
    print("XGeom optimization workflow: self-check")
    cwd = os.getcwd()
    os.chdir(HERE)
    try:
        with tempfile.TemporaryDirectory() as tmp:
            tmp = os.path.realpath(tmp)
            test_sample_file(tmp)
            test_space(tmp)
            root, root_b = test_sampling(tmp)
            test_headless(tmp, root, root_b, "--cad" in sys.argv)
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
