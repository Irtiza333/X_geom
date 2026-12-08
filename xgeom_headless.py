"""
xgeom_headless.py

XGeom without the window, for the optimization workflow (3 Dec 2026): its only job is the CAD of the designs that
Initial_sampling.py or the infill code ask for. Each design is built as its component's CAD button in the design
tool builds it (the adapters' build_task: xgeom_blade, xgeom_wing, xgeom_hull, xgeom_rudder), with no Tk and no
plots.

    python xgeom_headless.py samples/initial/sample_12.txt --out geometry/initial
                            a sample file (xgeom_files.py, '# XGeom sample': the free variables' values, written
                            by Initial_sampling.py): the set-up it names with those values. --setup FILE: another
                            copy of the set-up to use
    python xgeom_headless.py samples/initial/*.txt --out geometry/initial --workers 4
    python xgeom_headless.py my_blade.txt --out geometry/original
                            a set-up file by itself (a component file): its own design, the original
    python xgeom_headless.py --round 0
                            a campaign round, the CAD step of the Prop_hull workflow (pipeline_config's folders;
                            --root: the campaign folder): every sample of samples/<tag>/ into geometry/<tag>/,
                            and the lists Training_3d/<tag>_cad_accepted.txt and <tag>_cad_rejected.txt (a row
                            per case: the case number and its design vector), which the mesh step reads. A case
                            already accepted is skipped, so it can be run again after a stop; one whose CAD
                            was built under older design checks (CHECKS), or from another sample file or
                            set-up than those of now, is checked and built again. A sample file that is
                            not its table's row stops the round (files left from another table). At
                            the end it says how many faces the accepted CADs have, and which cases differ (a
                            mesh script counts on the same faces in every design)

Written per design in --out (default: a folder 'cad' beside the file), the case named sample_<kind><case> for a
sample (sample_blade12, the name the mesh script takes) and after the file for a set-up:
    <case>.txt        the design as a set-up file of its own, which the design tool opens
    <case>.step       the CAD; for a blade <case>.iges too (the DRDC surfaces with the hub sector, or its part's
                      faces: what its CAD button writes), for the others with --iges (the STEP converted, as the
                      tool's Save CAD)
    the component's other case files (the XCAD points, the design record)
    <case>_cad.json   the outcome: ok, the message, the files, the CAD's number of faces, the seconds, and what
                      it is the CAD of (the design vector; the md5 of the file given and of its set-up; CHECKS);
                      for a blade also 'surface': how its five surfaces were laid out (rows: 'cuts' or 'lines',
                      why, refined) and how far they lie from the blade at most (error_mm)
A sample whose design cannot be built gets no CAD and the reason (xgeom_space.Space.problems: a relation that
does not hold, dependent bounds that cross, a design its component refuses, blades that touch, a blade's root
that is not completely on its hub); so does a solid that is not valid. A design that gets no CAD keeps none:
its <case>.step and <case>.iges are removed, an earlier build's too.

Each design is built in a process of its own, stopped after --timeout seconds (default 2000: OpenCascade can hang
on a degenerate shape and cannot be interrupted from Python), so a bad design costs its own case only; --workers
of them at a time. --timeout 0 builds in this process. Exit status 0 when every design got its CAD, else 1.
Needs pythonocc-core or cadquery-ocp (cad_kernel.py).
"""

from __future__ import annotations

import argparse
import glob
import hashlib
import importlib
import json
import os
import subprocess
import sys
import threading
import time

import xgeom_files as XF

HERE = os.path.dirname(os.path.abspath(__file__))
ADAPTERS = {"blade": ("xgeom_blade", "BladeAdapter"), "hull": ("xgeom_hull", "HullAdapter"),
            XF.MODIFIED: ("xgeom_rudder", "RudderAdapter"), "rudder": ("xgeom_wing", "PlanarRudderAdapter"),
            "fin": ("xgeom_wing", "FinAdapter"), "wing": ("xgeom_wing", "WingAdapter"),
            "bwb": ("xgeom_wing", "BwbAdapter")}        # a component file's kind -> its adapter (the tool's)
TIMEOUT_S = 2000               # per design (Initial_sampling's CAD_TIMEOUT_S of the MSc pipeline)
CHECKS = 4                     # the design checks and the CAD's make a CAD was built under, in its <case>_cad.json.
                               # 2 (4 Dec 2026): a blade's root completely on its hub, the root extension found on
                               # the blade's surface. 3 (4 Dec 2026, later): the same faces in every sector of a
                               # conic hub (its seam out of it, the faces in one order), para.py's root at its own
                               # skew (the clearance check, the points file). 4 (8 Dec 2026): a blade's surfaces
                               # within a tolerance of the blade, along lines of its planform where its blade
                               # cuts cannot be traced (a CAD of an older number can have surfaces that left the
                               # blade). A round's accepted case of an older number is checked and built again
FIGURES = 10                   # the design vectors in the accepted and rejected lists (Initial_sampling.FIGURES)


# ============================== One design ==============================

def describe(path, setup=None):
    """(kind, case name, the set-up file) of a file to build: a sample file (its set-up's kind, the case
    sample_<kind><case>, or the file's name without a case line) or a set-up file (its own kind and name)."""
    path = os.path.abspath(path)
    stem = os.path.splitext(os.path.basename(path))[0]
    if XF.is_sample(path):
        sample = XF.read_sample(path)
        file = os.path.abspath(setup) if setup else sample.setup_path()
        if not os.path.isfile(file):
            raise ValueError(f"{path}: its set-up {sample.setup} is not there ({file}); give it with --setup")
        kind = XF.component_kind(file)
        if kind not in ADAPTERS:
            raise ValueError(f"{file}: not a component file")
        return kind, stem if sample.case is None else f"sample_{kind}{sample.case}", file
    if XF.is_component(path):
        return XF.read_component(path).kind, stem, path
    raise ValueError(f"{path}: neither a sample file ('{XF.SAMPLE}' first) nor a set-up file ('{XF.COMPONENT}')")


def build(path, out_dir=None, setup=None, iges=False):
    """Build one design's CAD in this process (see the module docstring); returns the outcome, a dict: case,
    kind, ok, message, files ({'step', 'iges', 'setup'}: those written), seconds. Also written as
    <case>_cad.json."""
    t0 = time.time()
    path = os.path.abspath(path)
    out_dir = os.path.abspath(out_dir or os.path.join(os.path.dirname(path), "cad"))
    kind, case, setup = describe(path, setup)
    os.makedirs(out_dir, exist_ok=True)
    out = {"case": case, "kind": kind, "source": path, "ok": False, "message": "", "files": {}, "checks": CHECKS,
           "source_md5": _md5(path), "setup_md5": _md5(setup)}
    component = os.path.join(out_dir, f"{case}.txt")

    def done():
        out["seconds"] = round(time.time() - t0, 1)
        if not out["ok"]:                                     # no CAD: none of this or an earlier build is kept
            out["files"] = {k: v for k, v in out["files"].items() if k == "setup"}
            out["message"] += _drop_cad(out_dir, case)
        with open(os.path.join(out_dir, f"{case}_cad.json"), "w") as fh:
            json.dump(out, fh, indent=1)
        return out

    if XF.is_sample(path):
        import xgeom_space as XS
        space, x, sample = XS.load_sample(path, setup)
        out["vector"] = [float(v) for v in x]
        problems = space.problems(x)
        if problems:
            out["message"] = "no CAD: " + problems[0]
            return done()
        space.write_setup(component, x, case, space.ld.notes + [f"{case}: a sample of "
                                                                 f"{os.path.basename(space.setup)}"])
    elif os.path.exists(component) and os.path.samefile(component, path):
        raise ValueError(f"{path}: its CAD would be written beside it under its own name and replace it; give "
                         f"another folder with --out")
    else:
        component = path
    os.chdir(HERE)                                            # the adapters' own files are relative to here
    os.environ.setdefault("MPLBACKEND", "Agg")
    module, cls = ADAPTERS[kind]
    ad = getattr(importlib.import_module(module), cls)(params=component)
    ad.out_dir = out_dir
    ad.settings["plot"] = False
    res = ad.build_task(case)()
    out["message"] = str(res.get("message", ""))
    if "surface" in res:
        out["surface"] = res["surface"]
    step = res.get("view")
    if step and os.path.exists(step):
        import xcad_loft as XL
        own = os.path.splitext(step)[0] + ".iges"             # a blade's own IGES
        files = {"step": os.path.join(out_dir, f"{case}.step")}
        XL.save_cad(step, files["step"])
        if kind == "blade" or iges:
            files["iges"] = os.path.join(out_dir, f"{case}.iges")
            XL.save_cad(step, files["iges"], own if kind == "blade" else None)
        out["files"] = files
        out["ok"] = not res.get("error") and "NOT valid" not in out["message"]
        import cad_kernel as CK
        out["faces"] = CK.count_faces(CK.read_step(files["step"]))    # as a mesh script finds them in the file
    if os.path.exists(os.path.join(out_dir, f"{case}.txt")):
        out["files"]["setup"] = os.path.join(out_dir, f"{case}.txt")
    return done()


def _md5(path):
    """The md5 of a file's bytes ('' when it cannot be read)."""
    try:
        with open(path, "rb") as fh:
            return hashlib.md5(fh.read()).hexdigest()
    except OSError:
        return ""


def _drop_cad(out_dir, case):
    """Remove a case's CAD files from out_dir: a design that gets no CAD keeps none (a solid that is not valid,
    an earlier build under older checks, what a stopped build left half written). Returns a note for the
    outcome's message: '', or the files that could not be removed (open in another program)."""
    left = []
    for ext in (".step", ".iges"):
        path = os.path.join(out_dir, f"{case}{ext}")
        try:
            if os.path.exists(path):
                os.remove(path)
        except OSError:
            left.append(os.path.basename(path))
    return f" (could not remove {' and '.join(left)}: not a CAD to use)" if left else ""


def run_one(path, out_dir=None, setup=None, iges=False, timeout=TIMEOUT_S):
    """build(), in a process of its own stopped after timeout seconds (0 or None: in this process). An error or
    a timeout is an outcome too (ok False, the reason as the message)."""
    t0 = time.time()
    path = os.path.abspath(path)
    out_dir = os.path.abspath(out_dir or os.path.join(os.path.dirname(path), "cad"))
    try:
        kind, case, _ = describe(path, setup)
    except (OSError, ValueError) as exc:
        return {"case": os.path.splitext(os.path.basename(path))[0], "kind": None, "source": path, "ok": False,
                "message": str(exc), "files": {}, "seconds": 0.0}
    failed = {"case": case, "kind": kind, "source": path, "ok": False, "files": {}}
    if not timeout:
        try:
            return build(path, out_dir, setup, iges)
        except Exception as exc:                               # noqa: BLE001 - one design's failure, reported
            return dict(failed, message=f"{type(exc).__name__}: {exc}", seconds=round(time.time() - t0, 1))
    record = os.path.join(out_dir, f"{case}_cad.json")
    if os.path.exists(record):
        os.remove(record)                                     # an earlier run's
    cmd = [sys.executable, os.path.abspath(__file__), "--worker", path, "--out", out_dir]
    cmd += (["--setup", os.path.abspath(setup)] if setup else []) + (["--iges"] if iges else [])
    log = os.path.join(out_dir, f"{case}_cad.log")
    os.makedirs(out_dir, exist_ok=True)
    try:
        with open(log, "w") as fh:
            code = subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT, timeout=timeout).returncode
    except subprocess.TimeoutExpired:
        return dict(failed, message=f"no CAD: stopped after {timeout:g} s (timeout)" + _drop_cad(out_dir, case),
                    seconds=round(time.time() - t0, 1))
    if os.path.exists(record):
        with open(record) as fh:
            return json.load(fh)
    with open(log, errors="replace") as fh:
        last = [t for t in fh.read().strip().split("\n") if t.strip()][-1:]
    return dict(failed, message=f"no CAD: the build stopped (exit {code}): " + (last[0].strip() if last else "")
                + _drop_cad(out_dir, case), seconds=round(time.time() - t0, 1))


def run_many(paths, out_dir=None, setup=None, iges=False, timeout=TIMEOUT_S, workers=1, say=print, each=None):
    """run_one for every path, workers at a time (each in its own process; with timeout 0 one after another
    here); each(path, outcome) is called as they finish. Returns the outcomes in the paths' order."""
    paths = [os.path.abspath(p) for p in paths]              # before a build in this process changes folder
    out_dir, setup = (os.path.abspath(q) if q else None for q in (out_dir, setup))

    def one(p):
        res = run_one(p, out_dir, setup, iges, timeout)
        say(f"  {res['case']}: " + ("CAD written" if res["ok"] else "NO CAD") + f" ({res.get('seconds', 0):.0f} s)"
            + ("" if res["ok"] else f": {res['message']}"))
        if each:
            each(p, res)
        return res
    if workers > 1 and timeout:
        from concurrent.futures import ThreadPoolExecutor
        with ThreadPoolExecutor(max_workers=int(workers)) as pool:
            return list(pool.map(one, paths))
    return [one(p) for p in paths]


# ============================== A campaign round ==============================

def case_of(path):
    """The case number in a sample file's name, sample_<case>.txt (None for another name)."""
    stem = os.path.splitext(os.path.basename(path))[0]
    return int(stem[7:]) if stem.startswith("sample_") and stem[7:].isdigit() else None


def _rows(path):
    """{case: the row's text after the case number} of an accepted or rejected list."""
    out = {}
    if os.path.exists(path):
        with open(path) as fh:
            for line in fh:
                parts = line.split()
                if parts and parts[0].isdigit():
                    out[int(parts[0])] = " ".join(parts[1:])
    return out


def _current(out_dir, sample):
    """Is the CAD of a sample in out_dir the CAD of the sample file as it is now, built under the checks of
    now? Its <case>_cad.json must say so: CHECKS, the md5 of the sample file and of its set-up file (False for
    no record, one of an older code, a CAD left from another table or set-up, a sample that cannot be read)."""
    try:
        _, case, setup = describe(sample)
        with open(os.path.join(str(out_dir), f"{case}_cad.json")) as fh:
            record = json.load(fh)
    except (OSError, ValueError):
        return False
    md5 = (_md5(sample), _md5(setup))
    return record.get("checks") == CHECKS and all(md5) and (record.get("source_md5"), record.get("setup_md5")) == md5


def _not_the_tables(samples, vectors):
    """The sample files that are not their table's rows, as phrases ([]: every sample is its row). samples
    {case: path}, vectors {case: the table's design vector}."""
    import xgeom_space as XS
    out = []
    for c in sorted(samples):
        name = os.path.basename(samples[c])
        if c not in vectors:
            out.append(f"{name}: not a row of the table")
            continue
        try:
            sample = XF.read_sample(samples[c])
            setup = sample.setup_path()
            why = (XS.space_of(setup).mismatch(samples[c], vectors[c]) if os.path.isfile(setup)
                   else f"its set-up {sample.setup} is not there")
        except (OSError, ValueError) as exc:                  # not a sample file, or its set-up no set-up file
            why = str(exc).replace(samples[c] + ": ", "")
        if why:
            out.append(f"{name}: {why}")
    return out


def faces_report(out_dir, samples, cases):
    """What a round's accepted CADs have for faces, as a line to say: the same number in every one, or the
    numbers and the cases that differ from the most common one (a mesh script counts on the same faces in every
    design). '' when no record says (CADs of before 4 Dec 2026)."""
    counts = {}
    for c in cases:
        try:
            with open(os.path.join(str(out_dir), f"{describe(samples[c])[1]}_cad.json")) as fh:
                n = json.load(fh).get("faces")
        except (OSError, ValueError, KeyError):
            n = None
        if n is not None:
            counts.setdefault(int(n), []).append(c)
    if not counts:
        return ""
    usual = max(counts, key=lambda n: len(counts[n]))
    if len(counts) == 1:
        return f"every CAD has {usual} faces"
    others = "; ".join(f"{n} in case{'s' if len(counts[n]) > 1 else ''} " + ", ".join(str(c) for c in sorted(counts[n]))
                       for n in sorted(counts) if n != usual)
    return f"the CADs do NOT all have the same faces: {usual} in {len(counts[usual])} of them; {others}"


def _write_rows(path, rows):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w", newline="\n") as fh:
        fh.write("".join(f"{case} {text}\n" for case, text in sorted(rows.items())))


def run_round(round_num, root=None, iges=False, timeout=TIMEOUT_S, workers=1, say=print):
    """The CAD of a campaign round's samples (see the module docstring); returns the outcomes of the cases built
    now. The accepted and rejected lists are written after every case."""
    from pipeline_config import case_id, infill_paths, round_tag
    from pipeline_io import load_table, split_case_ids
    paths = infill_paths(round_num, root=os.path.abspath(root) if root else None)
    tag = round_tag(round_num)
    samples = {case_of(p): p for p in glob.glob(os.path.join(str(paths["samples_dir"]), "sample_*.txt"))}
    samples.pop(None, None)
    if not samples:
        raise SystemExit(f"no sample files in {paths['samples_dir']}: run Initial_sampling.py"
                         + (f" --round {round_num}" if round_num else "") + " first")
    vectors = {}                                              # the round's table: each case's design vector
    if paths["control_points"].exists():
        d = len(XF.read_sample(samples[min(samples)]).values)
        wrong = []
        try:
            rows, x = split_case_ids(load_table(paths["control_points"]), d)
            vectors = {case_id(round_num, row): xi for row, xi in zip(rows, x)}
            wrong = _not_the_tables(samples, vectors)
        except ValueError as exc:                             # another number of variables than the samples'
            wrong = [f"{os.path.basename(samples[min(samples)])} has {d} variables: {exc}"]
        if wrong:                                             # never a CAD listed with another design's vector
            raise SystemExit(f"sample files that are not the designs of {paths['control_points'].name}: "
                             f"{len(wrong)} in {paths['samples_dir']} (" + "; ".join(wrong[:3])
                             + ("; ..." if len(wrong) > 3 else "") + "). They are left from another table or "
                             "set-up: move or delete that folder, run Initial_sampling.py"
                             + (f" --round {round_num}" if round_num else "") + " again (it writes the table's "
                             "sample files), then this")
    accepted, rejected = _rows(paths["cad_accepted"]), _rows(paths["cad_rejected"])
    gone = sorted(c for c in set(accepted) | set(rejected) if c not in samples)
    if gone:                                                  # rows left from another table
        say(f"round {round_num}: taken off the lists, the cases with no sample file: "
            + ", ".join(str(c) for c in gone))
        for c in gone:
            accepted.pop(c, None)
            rejected.pop(c, None)
    old = [c for c in sorted(accepted) if not _current(paths["geometry_dir"], samples[c])]
    if old:                                                   # not the CAD of the sample as it is now
        say(f"round {round_num}: checked and built again, {len(old)} of the accepted cases ("
            + ", ".join(str(c) for c in old) + "): a CAD built under older design checks (those of now: 4 Dec "
            "2026, the root completely on its hub, the same faces in every sector; 8 Dec 2026, the blade's "
            "surfaces within a tolerance of the blade), or from another sample file or set-up than those of now")
        for c in old:
            del accepted[c]
    todo = [c for c in sorted(samples) if c not in accepted]
    say(f"round {round_num} ({tag}): {len(samples)} samples, {len(samples) - len(todo)} with CAD already; building "
        f"{len(todo)} into {paths['geometry_dir']}")

    lock = threading.Lock()                                   # the builds end in several threads (--workers)

    def each(path, res):
        case = case_of(path)
        text = " ".join(f"{v:.{FIGURES}g}" for v in vectors.get(case, res.get("vector", ())))
        with lock:
            (accepted if res["ok"] else rejected)[case] = text
            if res["ok"]:
                rejected.pop(case, None)
            _write_rows(paths["cad_accepted"], accepted)
            _write_rows(paths["cad_rejected"], rejected)

    out = run_many([samples[c] for c in todo], str(paths["geometry_dir"]), None, iges, timeout, workers, say, each)
    _write_rows(paths["cad_accepted"], accepted)
    _write_rows(paths["cad_rejected"], rejected)
    say(f"round {round_num}: CAD for {len(accepted)} of {len(samples)} designs ({paths['cad_accepted'].name}); "
        f"{len(rejected)} without ({paths['cad_rejected'].name})")
    faces = faces_report(paths["geometry_dir"], samples, [c for c in sorted(accepted) if c in samples])
    if faces:
        say(f"round {round_num}: {faces}")
    return out


# ============================== Main ==============================

def main(argv=None):
    ap = argparse.ArgumentParser(description="XGeom without the window: the CAD of sample files or set-up files.")
    ap.add_argument("files", nargs="*", help="sample files (Initial_sampling.py's) or set-up files")
    ap.add_argument("--round", type=int, default=None, dest="round_num",
                    help="a campaign round: its samples/<tag>/ into geometry/<tag>/, with the accepted list")
    ap.add_argument("--root", default=None, help="with --round: the campaign folder (default: this file's)")
    ap.add_argument("--out", default=None, help="the folder for the CAD (default: 'cad' beside each file)")
    ap.add_argument("--setup", default=None, help="the set-up file for the samples (default: the one each names)")
    ap.add_argument("--iges", action="store_true", help="an IGES file too for a component that is not a blade")
    ap.add_argument("--timeout", type=float, default=TIMEOUT_S,
                    help=f"seconds per design (default {TIMEOUT_S}; 0: build in this process, no limit)")
    ap.add_argument("--workers", type=int, default=1, help="designs built at the same time (default 1)")
    ap.add_argument("--worker", default=None, help=argparse.SUPPRESS)       # one design, in this process
    args = ap.parse_args(argv)
    if args.worker:
        res = build(args.worker, args.out, args.setup, args.iges)
        print(("CAD written: " if res["ok"] else "NO CAD: ") + res["message"])
        return 0 if res["ok"] else 1
    if args.round_num is not None:
        if args.files or args.out or args.setup:
            ap.error("--round takes the campaign's own folders: no files, --out or --setup with it")
        run_round(args.round_num, args.root, args.iges, args.timeout, args.workers)
        return 0
    if not args.files:
        ap.error("give sample or set-up files, or --round r")
    files = [f for pattern in args.files for f in (sorted(glob.glob(pattern)) or [pattern])]
    out = run_many(files, args.out, args.setup, args.iges, args.timeout, args.workers)
    print(f"CAD for {sum(r['ok'] for r in out)} of {len(out)} designs")
    return 0 if all(r["ok"] for r in out) else 1


if __name__ == "__main__":
    sys.exit(main())
