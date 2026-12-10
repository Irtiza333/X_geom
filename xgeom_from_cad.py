"""
xgeom_from_cad.py

A set-up from a CAD file (13 Nov 2026, the user's request): the design tool's
"From CAD ..." button picks a STEP or IGES file, the extraction code of the
component reads its geometry, the parameters are fitted and a set-up is saved,
and the tool's sliders show where the parameters of the starting geometry lie,
so bounds can be set about them. For the blade, the hull and the rudder, which
have extraction codes (blade_extraction.py, hull_extraction.py,
Rudder_geom_extraction.py); the other components later.

The fit (best_forms): a distribution can be captured by more than one form
(n or n + 1 control points, 1 or 2 segments, a CST curve of order n or n + 1),
so the form with the least error is taken: the candidates are fitted and the
largest difference from the extracted data, as a fraction of its range, is
compared; a candidate whose error is not FIT_TIE (0.1 % of the range) below the
best cheaper one does not earn its extra control points, so the fewest control
points among forms that fit alike win. The user can then change the number of
points or of segments in the tool, which refits the curve and shows the error
(as it did already: "fitted to the parameter file (largest difference ...)").

    blade   blade_extraction.extract writes <case>.txt (the six distributions as
            tables, the reference data; the hub measured from the file when it
            has one, 10 Dec 2026, the report saying what was measured so the
            user can check it) and the section files in out_dir; the
            curves are fitted (2 segments, or 1 segment of 3 to MAX_POINTS
            control points) and the set-up with them is written as
            <case>_setup.txt (blade_setup: the tool's adapter, the variables of
            blade_control.FREE free, the others held)
    hull    hull_extraction's stations of the CAD (hull_extraction.stations_
            from_cad; closed transverse sections) give the station table
            <case>_table.txt (a table file, hull_modify.write_params: x, the
            half-height r and half-width r' from the
            sections' depth and breadth, axisymmetric when alike; the nose, the
            middle body and the tail from the sectional area curve's parallel
            middle body, cap 0) and the set-up <case>.txt with each CST curve of
            the order (3 to MAX_ORDER) that fits best (hull_setup: the tool's
            adapter, the lengths and curves free as hull_modify.DEFAULT_FREE)
    rudder  Rudder_geom_extraction.run on the CAD into <out_dir>/<case>_
            extraction (its default run: 200 horizontal sections, the tilted
            tip section, the cap loops), then rudder_modify.fit_section_table on
            every horizontal section (the per-section quartic fits, about 0.4 s
            each), then the original shape fitted with the law orders (2 to
            MAX_LAW_ORDER) that fit best and the set-up <out_dir>/<case>.txt, a
            component file of kind rudder_h (xgeom_rudder.RudderAdapter on
            those files; the design the baseline, which is the rudder itself;
            rudder_modify.load_component and the tool's Load ... read it)

    from_cad(kind, cad_path, out_dir, case, progress)   -> dict: "setup", "file", "forms", "report"
    best_blade_forms, best_hull_orders, best_rudder_orders   the chosen forms with their errors
    blade_setup, hull_setup                               the set-up of an extracted table
    best_wing_forms, wing_setup                           the same for a planar rudder, fin or wing's table
                                                          (wing_modify.WingParams, however it was
                                                          extracted)
    planar_rudder_setup(folder, setup_path)               a planar rudder's set-up from Rudder_geom_extraction's
                                                          outputs (the wind-tunnel rudder: its tilted tip and
                                                          its cap; 18 Nov 2026)
    rudder_from_planar(component)                         a planar rudder's set-up as the original of the model
                                                          modified below H (its sections written and fitted
                                                          beside the file; the tool's Load ... of a planar
                                                          rudder file; 19 Nov 2026)

Command line (the file a STEP or IGES; for the blade an extracted <case>.txt, for
the hull a table file <case>_table.txt: the set-up only; written next to the file):

    python xgeom_from_cad.py rudder Wind_Tunnel_Rudder.stp
    python xgeom_from_cad.py blade outputs/blade/my_prop.txt
    python xgeom_from_cad.py hull outputs/hull/my_hull_table.txt --case my_hull
    python xgeom_from_cad.py rudder_planar outputs --case wind_tunnel_rudder   (an extraction folder: the
                                                                             planar set-up, no OCC needed)
    python xgeom_from_cad.py rudder outputs/wind_tunnel_rudder.txt   (a planar rudder's file: the original
                                                                    modified below H, no OCC needed)
"""

from __future__ import annotations

import glob
import os
import re
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))

MAX_POINTS = 8          # a 1-segment Bezier (blade): up to this many control points
MAX_ORDER = 8           # the hull's CST curves: orders 3 to this
MAX_LAW_ORDER = 6       # the rudder's laws (the original shape's fits): orders 2 to this
FIT_TIE = 1.0e-3        # of the range: a form must beat the best cheaper one by this to earn its points
KINDS = ("blade", "hull", "rudder", "rudder_planar")
PLANAR_ROWS = 21        # rows of a planar rudder's table from an extraction: evenly along the span
PLANAR_X = 201          # chord fractions (cosine spacing) where its thickness is fitted
MAX_CHANGES = 8         # its change points tried: 0 .. this


def case_name(cad_path):
    """A case name from a CAD file's name: letters, digits and underscores."""
    name = os.path.splitext(os.path.basename(cad_path))[0]
    return re.sub(r"[^A-Za-z0-9_]+", "_", name).strip("_") or "cad"


def pick(candidates):
    """The form with the least error among candidates [(points, form, error)], the fewest points when a
    costlier form is not FIT_TIE better than the best cheaper one: (form, error)."""
    best = None
    for points, form, err in sorted(candidates, key=lambda c: c[0]):
        if best is None or err < best[1] - FIT_TIE:
            best = (form, err)
    return best


# --------------------------------------------------------------------------
# The blade
# --------------------------------------------------------------------------

def best_blade_forms(params, max_points=MAX_POINTS):
    """{curve: ((segments, order), error)} for a BladeParams: 2 segments, or 1 segment of 3 .. max_points
    control points, the least error (pick) as a fraction of the distribution's range."""
    import blade_modify as BM
    r, vals = params.rows()
    out = {}
    for c in BM.CURVES:
        v = vals[c]
        span = max(float(np.ptp(v)), 1e-12)
        cands = []
        for n in range(3, max_points + 1):
            cu, _ = BM.fit_form(r, v, r[0], r[-1], 1, n - 1)
            cands.append((n, (1, n - 1), float(np.abs(BM.curve_at(cu, r[0], r[-1], r) - v).max() / span)))
        cu, _ = BM.fit_form(r, v, r[0], r[-1], 2)
        cands.append((7, (2, None), float(np.abs(BM.curve_at(cu, r[0], r[-1], r) - v).max() / span)))
        out[c] = pick(cands)
    return out


def blade_setup(component, setup_path):
    """The set-up of a blade's component file (an extracted <case>.txt): as the tool starts from the file
    (xgeom_blade.BladeAdapter), each distribution in the form that fits it best (best_blade_forms), the
    variables of blade_control.FREE free; written as a component file. Returns (path, forms)."""
    import xgeom_blade as XB
    ad = XB.BladeAdapter(params=component)
    forms = best_blade_forms(ad.params)
    ad.set_forms({c: f[0] for c, f in forms.items()})
    ad.notes.append(f"the set-up: each distribution in the form that fits {os.path.basename(component)} best "
                    f"(xgeom_from_cad.py); the variables of {', '.join(ad._free0())} free")
    return ad.save_file(setup_path), forms


def blade_from_cad(cad_path, out_dir, case=None, progress=print, **extract_kw):
    """The blade's set-up from its CAD (the module docstring). extract_kw: blade_extraction.extract's options
    (diameter_mm, x0, hub, tip_pitch, stations_n, ...)."""
    import blade_extraction as BX
    case = case or case_name(cad_path)
    t0 = time.time()
    progress(f"extracting the blade from {os.path.basename(cad_path)}")
    res = BX.extract(cad_path, case, out_dir, log=lambda *a, **k: None, **extract_kw)
    progress("fitting the distributions")
    setup, forms = blade_setup(res["component"], os.path.join(out_dir, f"{case}_setup.txt"))
    report = [f"{c}: " + ("2 segments" if f[0][0] == 2 else f"1 segment, {f[0][1] + 1} points")
              + f" ({100 * f[1]:.2f} % of its range)" for c, f in forms.items()]
    report.append(f"the blade rebuilt from the tables lies within {res['deviation'][0, :, 0].max():.2f} mm of the "
                  f"cuts; {len(res['cuts'])} cuts, {res['blades']} blades, R {res['R_mm']:.1f} mm")
    m = res.get("measured")
    if m is not None:                                       # the hub measured: for the user to confirm
        report.append(f"hub measured from the file: {BX.hub_text(m)}, the model within {m['fit']:.2f} mm of its "
                      f"faces" + ("" if res.get("hub_taken") else "; not taken (the default cylinder of the root "
                                  "radius instead)") + ": check it in the Blade and hub box")
    else:
        report.append("hub: none in the file (or not measured): a cylinder of the root radius, "
                      f"{1000 * res['hub']['hub_height_m']:.0f} mm long; check it in the Blade and hub box")
    progress(f"done in {time.time() - t0:.0f} s")
    return {"kind": "blade", "setup": setup, "file": res["component"], "forms": forms, "report": report,
            "extraction": res, "seconds": time.time() - t0}


# --------------------------------------------------------------------------
# The hull
# --------------------------------------------------------------------------

def best_hull_orders(params, max_order=MAX_ORDER):
    """{curve: (order, error)} for a HullParams: CST orders 3 .. max_order, the error the largest difference
    from the stations over the largest radius."""
    import hull_modify as HM
    scale = max(float(params.r.max()), 1e-12)
    names = list(HM.fit_report(params, HM.fit_design(params)))
    reports = {}
    for n in range(3, max_order + 1):
        d = HM.fit_design(params, orders={name: n for name in names})
        reports[n] = {k: v / scale for k, v in HM.fit_report(params, d).items()}
    return {name: pick([(n, n, reports[n][name]) for n in reports]) for name in names}


def hull_params_from_cad(cad_path, n=201, case=None):
    """A HullParams from a hull's CAD (hull_extraction: the stations' depth and breadth, the parallel middle
    body of the sectional area curve), and the hydrostatics."""
    import hull_extraction as HX
    import hull_modify as HM
    case = case or case_name(cad_path)
    shape = HX.load_cad(cad_path)
    st = HX.stations_from_cad(shape, n, source=os.path.basename(cad_path))
    try:
        vol, area, c = HX.solid_properties(shape)
        lo = HX._rge().bounding_box(shape)[0] / HX.CAD_SCALE
        hs = HX.hydrostatics(st, exact={"volume": vol, "wetted_surface": area, "lcb": c[0] - lo[0]})
    except Exception:
        hs = HX.hydrostatics(st)
    x = st.x - st.x[0]
    r, rp = 0.5 * st.depth, 0.5 * st.breadth
    axi = bool(np.allclose(r, rp, atol=1e-4 * max(r.max(), 1e-12)))
    nose, end = float(hs["pmb_start"] - st.x[0]), float(hs["pmb_end"] - st.x[0])
    middle = max(end - nose, 0.0)
    tail = float(x[-1] - nose - middle)
    if hs.get("pmb_length", 0.0) <= 0.0:                     # no middle body: the nose ends at the largest section
        k = int(np.argmax(st.area))
        nose, middle, tail = float(x[k]), 0.0, float(x[-1] - x[k])
    keep = np.ones(len(x), dtype=bool)
    keep[1:] = np.diff(x) > 0
    params = HM.HullParams(nose, middle, tail, 0.0, x[keep], r[keep], (r if axi else rp)[keep], axi, "",
                           [f"stations of {os.path.basename(cad_path)} (hull_extraction, {len(x)} cuts): r the "
                            f"half-height, r' the half-width; nose, middle body and tail from the sectional area "
                            f"curve's parallel middle body"])
    return params, hs


def hull_setup(params_path, setup_path, source=None):
    """The set-up of a hull's table file (its stations, no curve or var lines): as the tool starts from the file
    (xgeom_hull.HullAdapter: the lengths and curves free, the radii held), each curve of the CST order that fits
    the stations best (best_hull_orders); written as a component file. Returns (path, orders)."""
    import hull_modify as HM
    import xgeom_hull as XH
    orders = best_hull_orders(HM.read_params(params_path))
    ad = XH.HullAdapter(params_path)
    for k, v in orders.items():
        ad.set_order(k, v[0])
    ad.notes.append(f"the set-up from {source or os.path.basename(params_path)}: each curve of the CST order "
                    f"that fits the stations best (xgeom_from_cad.py)")
    return ad.save_file(setup_path), orders


def hull_from_cad(cad_path, out_dir, case=None, progress=print, n=201):
    """The hull's set-up from its CAD (the module docstring)."""
    import hull_modify as HM
    case = case or case_name(cad_path)
    os.makedirs(out_dir, exist_ok=True)
    t0 = time.time()
    progress(f"cutting {n} stations of {os.path.basename(cad_path)}")
    params, hs = hull_params_from_cad(cad_path, n, case)
    path = HM.write_params(os.path.join(out_dir, f"{case}_table.txt"), params)
    params = HM.read_params(path)
    progress("fitting the curves")
    setup, orders = hull_setup(path, os.path.join(out_dir, f"{case}.txt"), os.path.basename(cad_path))
    scale = float(params.r.max())
    report = [f"{k}: order {v[0]} ({100 * v[1]:.2f} % of r*, {1000 * v[1] * scale:.2f} mm)" for k, v in orders.items()]
    report.append(f"L {hs['length']:.4g} m, nose {params.nose:.4g}, middle body {params.middle:.4g}, tail "
                  f"{params.tail:.4g} m; r* {scale:.4g} m" + ("" if params.axisymmetric else ", elliptical sections"))
    progress(f"done in {time.time() - t0:.0f} s")
    return {"kind": "hull", "setup": setup, "file": path, "forms": orders, "report": report, "hydrostatics": hs,
            "seconds": time.time() - t0}


# --------------------------------------------------------------------------
# A planar rudder, fin or wing (wing_modify)
# --------------------------------------------------------------------------

WING_FLOORS = {"chord": 1.0, "sweep": 1.0, "rake": 1.0, "pitch": 0.01, "thickness": 1.0e-4, "camber": 1.0e-4}
CHANGE_FLOOR = 1.0e-5   # a section change (dt, dc), a fraction of the chord


def best_wing_forms(params, max_points=MAX_POINTS):
    """{curve: ((segments, order), error)} for a wing_modify.WingParams (the six distributions and the section
    changes): 1 segment of 2 .. max_points control points, or 2 segments, the least error (pick) as a fraction
    of the distribution's range along the span, the range at least WING_FLOORS (mm, deg, t/c, f/c) or
    CHANGE_FLOOR (a change), since a distribution that hardly changes has a range of the extraction's scatter."""
    import wing_modify as WM
    eta = WM.fit_stations(params)
    out = {}
    for c in params.names:
        v = params.spline(c)(eta)
        span = max(float(np.ptp(v)), WING_FLOORS.get(c, CHANGE_FLOOR))
        cands = []
        for n in range(2, max_points + 1):
            cu = WM.fit_curve_to(eta, v, c, 1, n - 1)
            cands.append((n, (1, n - 1), float(np.abs(WM.curve_at(cu, 0.0, 1.0, eta) - v).max() / span)))
        cu = WM.fit_curve_to(eta, v, c, 2)
        cands.append((7, (2, None), float(np.abs(WM.curve_at(cu, 0.0, 1.0, eta) - v).max() / span)))
        out[c] = pick(cands)
    return out


def wing_setup(params, setup_path, kind=None, name=None, notes=(), free=None):
    """The set-up of a planar component's table (a WingParams with its section and change columns): each
    distribution in the form that fits it best (best_wing_forms), the variables of free (default
    xgeom_wing.FREE, as the tool starts a file) free, the others held; written as a component file of kind
    (default the table's). Returns (path, forms)."""
    import wing_modify as WM
    forms = best_wing_forms(params)
    design, _ = WM.fit_design(params, orders={c: f[0][1] for c, f in forms.items() if f[0][0] == 1},
                              segments={c: f[0][0] for c, f in forms.items()}, changes=params.changes)
    if free is None:
        import xgeom_wing as XW
        free = XW.FREE
    space = WM.WingSpace(params, design, free=tuple(free))
    notes = list(notes) + [f"the set-up: each distribution in the form that fits the table best (xgeom_from_cad.py); "
                           f"the variables of {', '.join(free)} free"]
    path = WM.write_component(setup_path, params, design, space, {"sections": WM.SECTIONS, "half": False}, name,
                              notes, kind)
    return path, forms


# --------------------------------------------------------------------------
# The rudder (modified below H)
# --------------------------------------------------------------------------

LAW_FLOOR = 0.01        # the rudder's laws: the error over the law's range, the range at least this (a chord
                        # fraction; for the LE this fraction of z_top in mm), since a law that hardly changes
                        # along the span has a range of the fits' scatter only


def best_rudder_orders(corner_points, section_table, degree=None, max_order=MAX_LAW_ORDER):
    """{law: (order, error)} for the original shape's fits (rudder_modify.fit_original): orders 2 .. max_order
    per law, the error the largest residual over the law's range (at least LAW_FLOOR: the section coordinates
    are chord fractions, the LE is in mm and takes LAW_FLOOR of z_top)."""
    import rudder_modify as RM
    degree = RM.BASE_DEGREE if degree is None else int(degree)
    fits = {}
    for n in range(2, max_order + 1):
        orig = RM.fit_original(corner_points, section_table, None, {c: n for c in RM.curve_names(degree)},
                               degree=degree)
        fits[n] = orig
    out = {}
    for c in fits[2].names:
        data = fits[2].data[c][1]
        floor = LAW_FLOOR * (fits[2].z_top if c == "LE" else 1.0)
        span = max(float(np.ptp(data)), floor)
        out[c] = pick([(n, n, float(np.abs(fits[n].residuals[c]).max()) / span) for n in fits])
    return out


def rudder_files(folder):
    """The files of an extraction folder that the rudder adapter takes: corner points, the section table (the
    per-section fits), the XCAD file with the cap, the stack; relative to the X_geom folder when inside it,
    else absolute (a set-up names them relative to itself)."""
    def one(pattern, what):
        hits = sorted(glob.glob(os.path.join(folder, pattern)))
        if not hits:
            raise FileNotFoundError(f"{folder}: no {what} ({pattern})")
        path = os.path.abspath(hits[-1])
        inside = os.path.commonpath([path, HERE]) == HERE
        return os.path.relpath(path, HERE).replace(os.sep, "/") if inside else path
    return {"corner_points": one("corner_points.dat", "corner points"),
            "section_table": one("thickness_params_*_info.dat", "section table"),
            "xcad_original": one("sections_xcad_with_cap_*_m.dat", "XCAD file with the cap"),
            "stack": one("sections_stack_*_raw_mm.dat", "section stack")}


def rudder_from_cad(cad_path, out_dir, case=None, progress=print, num_sec=None):
    """The rudder's set-up from its CAD (the module docstring): the extraction into <out_dir>/<case>_extraction,
    the section fits, the original fitted with the best law orders, the set-up <case>.txt (kind rudder_h)."""
    import Rudder_geom_extraction as RGE
    import rudder_modify as RM
    import xgeom_rudder as XR
    case = case or case_name(cad_path)
    folder = os.path.join(out_dir, f"{case}_extraction")
    os.makedirs(folder, exist_ok=True)
    t0 = time.time()
    progress(f"extracting {os.path.basename(cad_path)}: the sections, the tip and the cap")
    kw = {"cut_height": None}                   # 200 mm, or the top of the LE on a shorter rudder
    if num_sec is not None:
        kw["num_sec"] = int(num_sec)
    RGE.run(cad_path, out_dir=folder, plot=False, **kw)
    stack = rudder_files_partial(folder, "sections_stack_*_raw_mm.dat")
    secs = [s for s in RM.read_stack(stack) if s.tilt_deg == 0.0]
    top = max(s.y for s in secs)
    tag = re.search(r"sections_stack_(y[\d.]+_y[\d.]+)_raw_mm", os.path.basename(stack)).group(1)
    txt = os.path.join(folder, f"thickness_params_{tag}.txt")
    info = os.path.join(folder, f"thickness_params_{tag}_info.dat")
    t1 = time.time()
    progress(f"fitting the {len(secs)} horizontal sections (about 0.4 s each)")
    RM.fit_section_table(stack, top + 1e-6, txt, info, verbose=False)
    files = rudder_files(folder)
    progress("fitting the original shape's laws")
    orders = best_rudder_orders(files["corner_points"], files["section_table"])
    ad = XR.RudderAdapter(files=files, fit_orders={c: v[0] for c, v in orders.items()}, out_dir=out_dir)
    setup = ad.save_file(os.path.join(out_dir, f"{case}.txt"))
    report = [f"{c}: order {v[0]} ({100 * v[1]:.2f} % of its range)" for c, v in orders.items()]
    report.append(f"{len(secs)} sections to z_top {ad.orig.z_top:.2f} mm, full height {ad.span:.2f} mm; the "
                  f"section fits {time.time() - t1:.0f} s")
    progress(f"done in {time.time() - t0:.0f} s")
    return {"kind": "rudder", "setup": setup, "file": folder, "files": files, "forms": orders, "report": report,
            "seconds": time.time() - t0}


def _cosine(n):
    return 0.5 * (1.0 - np.cos(np.pi * np.linspace(0.0, 1.0, int(n))))


def _shape_over_chord(sec, xf):
    """(thickness, camber line) over the chord at the chord fractions xf of a stack section (its Selig points in
    mm, x from its LE)."""
    xy = np.asarray(sec.xy, dtype=float)
    i = int(np.argmin(xy[:, 0]))
    a, b = xy[:i + 1][::-1], xy[i:]                       # each from the LE to the TE
    c = float(sec.chord)
    za = np.interp(xf * c, a[:, 0], a[:, 1])
    zb = np.interp(xf * c, b[:, 0], b[:, 1])
    zu, zl = (za, zb) if za.mean() > zb.mean() else (zb, za)
    return (zu - zl) / c, 0.5 * (zu + zl) / c


def planar_rudder_setup(folder, setup_path, name=None, notes=(), rows=PLANAR_ROWS):
    """A planar rudder's set-up (kind rudder, wing_modify's model) from Rudder_geom_extraction's outputs in
    folder: corner_points.dat (the LE and TE lines, straight lines fitted to the horizontal rows),
    sections_stack_*_raw_mm.dat (the sections' shapes) and parameters.json (the tip's tilt and the cap's
    parameters). The span is the top of the LE (the tilted tip section's pivot); rows of the table at `rows`
    heights along it (the stack sections nearest to even fractions, the last at the top of the LE with the top
    section's shape), each with the chord and the sweep from the lines, rake and pitch 0, the thickness over
    the chord fitted as t/c times the rows' mean thickness shape (written as <setup>_section.dat beside the
    set-up) plus k Bernstein changes (the k of 0 .. MAX_CHANGES with the least error, pick), the camber 0 when
    the sections are symmetric to 1e-4 of the chord. tip_tilt_deg is the extraction's tilt, the cap its fitted
    radius cap. Each distribution in the form that fits best (wing_setup). Returns (setup path, report lines,
    the forms)."""
    import json
    import rudder_modify as RM
    import tip_cap as TC
    import wing_modify as WM
    stack = RM.read_stack(rudder_files_partial(folder, "sections_stack_*_raw_mm.dat"))
    flat = [s for s in stack if s.tilt_deg == 0.0]
    with open(os.path.join(folder, "parameters.json")) as fh:
        par = json.load(fh)
    layout = par.get("stack_layout", {})
    tilt = float(layout.get("tilt_deg", 0.0)) if layout.get("tip") else 0.0
    span = float(layout["le_top"][1]) if tilt > 0.0 else float(flat[-1].y)
    cp = np.loadtxt(os.path.join(folder, "corner_points.dat"))
    hz = cp[np.abs(cp[:, 1] - cp[:, 4]) < 1.0e-9]
    le, te = np.polyfit(hz[:, 1], hz[:, 0], 1), np.polyfit(hz[:, 1], hz[:, 3], 1)
    miss = max(np.abs(np.polyval(le, hz[:, 1]) - hz[:, 0]).max(), np.abs(np.polyval(te, hz[:, 1]) - hz[:, 3]).max())
    ys = np.array([s.y for s in flat])
    pick_i = np.unique([int(np.argmin(np.abs(ys - y))) for y in np.linspace(0.0, span, int(rows))[:-1]])
    secs = [flat[i] for i in pick_i] + [flat[-1]]
    y_rows = np.r_[ys[pick_i], span]
    eta = y_rows / span
    xf = _cosine(PLANAR_X)
    shapes = [_shape_over_chord(s, xf) for s in secs]
    T = np.array([q[0] for q in shapes])
    camber = float(np.abs(np.array([q[1] for q in shapes])).max())
    tn = (T / T.max(axis=1)[:, None]).mean(axis=0)
    tc_mean = float(T.max(axis=1).mean())
    base = os.path.splitext(setup_path)[0]
    sec_path = base + "_section.dat"
    yv = 0.5 * tc_mean * tn
    xy = np.vstack((np.column_stack((xf[::-1], yv[::-1])), np.column_stack((xf[1:], -yv[1:]))))
    with open(sec_path, "w", newline="\n") as fh:
        fh.write(f"{os.path.basename(base)}_section (the mean thickness shape of the rows, xgeom_from_cad."
                 f"planar_rudder_setup)\n")
        fh.write("\n".join(f"{a:.8f} {b:.8f}" for a, b in xy) + "\n")
    T0 = WM.base_shape(sec_path)[0](xf)
    fits = {}
    for k in range(MAX_CHANGES + 1):
        A = np.column_stack((T0, WM.change_basis(xf, k)))
        coef = np.linalg.lstsq(A, T.T, rcond=None)[0]
        fits[k] = (coef, float(np.abs(A @ coef - T.T).max()))
    k, _ = pick([(k, k, fits[k][1]) for k in fits])
    coef = fits[k][0]
    x_le = np.polyval(le, y_rows)
    values = {"chord": np.polyval(te, y_rows) - x_le, "sweep": x_le - x_le[0], "rake": np.zeros(len(eta)),
              "pitch": np.zeros(len(eta)), "thickness": coef[0], "camber": np.zeros(len(eta))}
    for i in range(k):
        values[f"dt{i + 1}"] = coef[i + 1]
        values[f"dc{i + 1}"] = np.zeros(len(eta))
    cap = None
    if tilt > 0.0 and "tip_cap" in par:
        q = dict(par["tip_cap"]["params"])
        q["crown_radius"] = TC.INF if q.get("crown_radius") is None else float(q["crown_radius"])
        cap = TC.CapParams(**q)
    params = WM.WingParams(span, sec_path, eta, values, k, WM.REF_XC, WM.CAMBER_XC, "rudder", "", cap, tilt)
    name = name or os.path.splitext(os.path.basename(setup_path))[0]
    src = par.get("source", par.get("cad_file", "the extraction"))
    notes = list(notes) + [
        f"{name}: a planar rudder from Rudder_geom_extraction's outputs ({os.path.basename(os.path.abspath(folder))}"
        f"/, {src}) by xgeom_from_cad.planar_rudder_setup: {len(eta)} rows to the top of the LE at y {span:.6g} mm, "
        f"the LE and TE lines straight (within {miss:.2g} mm of the extracted rows), the section the rows' mean "
        f"thickness shape with {k} change points (within {100 * fits[k][1]:.3f} % of the chord), the camber 0 "
        f"(at most {camber:.1e} of the chord)"]
    if tilt > 0.0:
        notes.append(f"the tip section tilted {tilt:.6g} deg about the top of the LE (the extraction's tilt), "
                     + ("the cap the extraction's fitted radius cap over it" if cap is not None else "no cap"))
    setup, forms = wing_setup(params, setup_path, "rudder", name, notes)
    report = [f"{len(eta)} rows, span {span:.4f} mm (the top of the LE), chord {values['chord'][0]:.4f} to "
              f"{values['chord'][-1]:.4f} mm, the lines within {miss:.2g} mm of the extracted rows",
              f"t/c {values['thickness'].min():.5f} to {values['thickness'].max():.5f}; change points {k} (the "
              f"thickness within " + ", ".join(f"k {kk} {100 * fits[kk][1]:.3f} %" for kk in fits) + " of the chord)",
              f"tip tilted {tilt:.6g} deg; cap: " + ("none" if cap is None else WM.cap_describe(cap))]
    report += [f"{c}: " + ("2 segments" if f[0][0] == 2 else f"{f[0][1] + 1} points") + f" ({100 * f[1]:.2f} %)"
               for c, f in forms.items()]
    return setup, report, forms


PLANAR_SECTIONS = 61    # a planar rudder as the original of the model modified below H: its horizontal sections
PLANAR_POINTS = 61      # ... points per side of each loop of its XCAD file, 121 a loop (cosine stations, the layout
                        # rudder_modify's sections take at that count): wing_modify.POINTS, the planar builds' own
                        # (at 101 the tip patch over a domed cap folds, in the planar build too)
PLANAR_FIT_POINTS = 101     # ... and of the sections its section fits take (the stack file): a blunt TE round
                            # needs them to find its flank (temp_funcs.untruncated_profile; 61 do not)
H_FRACTIONS = (0.1, 0.4)    # ... H between these fractions of its top horizontal section (the wind-tunnel
                            # rudder's 20 and 80 mm of 199.5), H itself the upper one
PLANAR_VERSION = 1      # the made original's layout: one kept from another version is made again


def _inputs_digest(component):
    """A digest of a planar component file and the section file it names (a change to either changes the
    rudder)."""
    import hashlib
    h = hashlib.md5(open(component, "rb").read())
    for line in open(component, errors="replace"):
        m = re.match(r"#\s*section\s+(\S+)", line)
        if m:
            path = os.path.join(os.path.dirname(component), m.group(1))
            if os.path.isfile(path):
                h.update(open(path, "rb").read())
    return h.hexdigest()


def _write_planar_stack(path, stack, source):
    """Horizontal sections (rudder_modify.StackSection, root first) as Rudder_geom_extraction writes its stack
    file: top to bottom, each section's Selig points in its airfoil frame (rudder_modify.read_stack reads it)."""
    top = sorted(stack, key=lambda s: -s.y)
    n = len(top[0].xy)
    with open(path, "w") as fh:
        fh.write("# Rudder cross-sectional airfoil coordinates\n")
        fh.write(f"# source        : {source} (a planar rudder's sections, xgeom_from_cad.rudder_from_planar)\n")
        fh.write("# frame         : origin at the root leading edge; +X LE->TE, +Y root->tip, +Z thickness\n")
        fh.write(f"# n_sections    : {len(top)}\n# n_points      : {n} per section\n")
        fh.write(f"# section order : TOP to BOTTOM, y = {top[0].y:.6f} down to y = {top[-1].y:.6f} mm\n")
        fh.write("# point order   : Selig, TE -> upper -> LE -> lower -> TE\n")
        fh.write("# columns       : x_mm y_mm in that section's own airfoil frame, x = 0 at its LE and growing aft,\n")
        fh.write("#                 y = thickness with the +Z side positive\n")
        fh.write(f"# load          : np.loadtxt(path).reshape({len(top)}, {n}, 2)\n")
        for k, s in enumerate(top, start=1):
            fh.write(f"#\n# SECTION {k:d} / {len(top):d}   y = {s.y:.6f}   chord = {s.chord:.6f}   x_le = {s.x_le:.6f}"
                     f"   x_te = {s.x_te:.6f}\n# {'x_mm':>18s} {'y_mm':>18s}\n")
            for x, y in s.xy:
                fh.write(f"{x:20.9f} {y:18.9f}\n")


def _write_planar_corners(path, rows, tilted):
    """The LE and TE points (rows of x1 y1 z1 x2 y2 z2, root first) as Rudder_geom_extraction writes
    corner_points.dat; the last row the tilted tip section's when there is one."""
    with open(path, "w") as fh:
        fh.write("# LE and TE corner points, one spanwise station per row (a planar rudder's sections)\n")
        fh.write("# frame   : origin at the root leading edge; +X LE->TE, +Y root->tip, +Z thickness\n")
        fh.write("# point 1 : leading edge      point 2 : trailing edge\n")
        fh.write(f"# rows    : {len(rows)}, root first" + ("; the last row the tilted tip section, top of the LE to "
                                                         "the top of the TE" if tilted else "") + "\n")
        fh.write("# {:>16s} {:>16s} {:>16s} {:>18s} {:>16s} {:>16s}\n".format("x1", "y1", "z1", "x2", "y2", "z2"))
        for le, te in rows:
            fh.write(f"{le[0]:18.9f} {le[1]:16.9f} {le[2]:16.9f} {te[0]:18.9f} {te[1]:16.9f} {te[2]:16.9f}\n")


def rudder_from_planar(component, out_dir=None, progress=print, sections=None, points=None):
    """A planar rudder (a component file of kind rudder, such as
    outputs/wind_tunnel_rudder.txt) as the original of the model modified below H (the user, 19 Nov 2026:
    loaded, it must give the same panel as the default rudder, H, tangent at H and the section control points
    with it). Its sections are written as Rudder_geom_extraction writes a CAD's, into out_dir (default
    <the file's folder>/<name>_modified_below_H): `sections` horizontal ones (PLANAR_SECTIONS; the layout of
    wing_modify.section_stations, so a tilted tip follows half a step above the last) of 2 `points` - 1 points
    in the XCAD file (cosine stations, as rudder_modify lays out its own sections at that count), the tilted tip
    section and the cap loops after them, the LE and TE points; then every horizontal section is fitted
    (rudder_modify.fit_section_table, about 0.4 s each, on the stack file's sections of 2 PLANAR_FIT_POINTS - 1
    points), the original's laws with the orders that fit best, and the set-up <name>_original.txt (a
    component file of kind rudder_h) written there: the rudder as it is (the baseline), its sections' TE
    radius, 2 points - 1 points a section, H from H_FRACTIONS of the top horizontal section. The tool's cases
    of it go to that folder too. Kept for the next time: while the component file and its section file are
    unchanged (their digest in source.json) the set-up is read back instead. A rudder with pitch or rake is
    refused (the model takes untwisted sections in the plane of symmetry). Returns a dict: the adapter (its
    out_dir that folder), "setup", "folder", "cached", "name", "report", "seconds"."""
    import json
    import rudder_modify as RM
    import wing_modify as WM
    import xgeom_rudder as XR
    t0 = time.time()
    sections, points = int(sections or PLANAR_SECTIONS), int(points or PLANAR_POINTS)
    component = os.path.abspath(component)
    name = os.path.splitext(os.path.basename(component))[0]
    folder = os.path.abspath(out_dir or os.path.join(os.path.dirname(component), f"{name}_modified_below_H"))
    setup, src = os.path.join(folder, f"{name}_original.txt"), os.path.join(folder, "source.json")
    stamp = {"component": component, "digest": _inputs_digest(component), "sections": sections, "points": points,
             "version": PLANAR_VERSION}
    if os.path.isfile(setup) and os.path.isfile(src):
        try:
            with open(src) as fh:
                old = json.load(fh)
        except ValueError:
            old = {}
        if all(old.get(k) == stamp[k] for k in ("digest", "sections", "points", "version")):
            progress(f"{name}: the original made from it before (the file unchanged)")
            ad = XR.RudderAdapter(out_dir=folder, params=setup)
            return {"adapter": ad, "setup": setup, "folder": folder, "cached": True, "seconds": time.time() - t0,
                    "name": name, "report": [f"{name}: the original made from it before, {setup}"]}
    progress(f"{name}: its sections, tip and cap")
    ld = WM.load_component(component)
    if ld.kind != "rudder":
        raise ValueError(f"{component}: a {ld.kind}'s file, not a planar rudder's")
    d, p = ld.design, ld.params
    problems = WM.design_checks(d, p)[0]
    if problems:
        raise ValueError(f"{name}: {problems[0]}")
    v = d.values(np.linspace(0.0, 1.0, 201))
    if np.abs(v["pitch"]).max() > 1e-9 or np.abs(v["rake"]).max() > 1e-9:
        raise ValueError(f"{name}: pitch or rake is not zero; the model modified below H takes untwisted sections "
                         f"in the plane of symmetry")
    tilted = p.tip_tilt > 0.0
    eta = WM.section_stations(sections, tilted)
    flats = [np.asarray(lp, dtype=float) for lp in WM.section_loops(d, p, eta, points)]
    n_cap = int(ld.settings.get("cap_loops", WM.CAP_LOOPS)) if p.cap is not None else 0
    tips = [np.asarray(lp, dtype=float) for lp in WM.tip_loops(d, p, points, n_cap)]
    stack = RM.stack_of_loops([np.asarray(lp, dtype=float) for lp in WM.section_loops(d, p, eta, PLANAR_FIT_POINTS)])
    tag = f"y0_y{d.span:.6g}"
    os.makedirs(folder, exist_ok=True)
    stack_path = os.path.join(folder, f"sections_stack_{tag}_raw_mm.dat")
    _write_planar_stack(stack_path, stack, os.path.basename(component))
    i_te = points - 1
    rows = [(lp[0], lp[i_te]) for lp in flats] + ([(tips[0][0], tips[0][i_te])] if tilted else [])
    _write_planar_corners(os.path.join(folder, "corner_points.dat"), rows, tilted)
    RM.write_xcad_lines(os.path.join(folder, f"sections_xcad_with_cap_{tag}_m.dat"),
                        [RM.xcad_lines(lp, "m") for lp in flats + tips])
    top = max(s.y for s in stack)
    t1 = time.time()
    progress(f"{name}: fitting its {len(stack)} horizontal sections (about 0.4 s each)")
    RM.fit_section_table(stack_path, top + 1e-6, os.path.join(folder, f"thickness_params_{tag}.txt"),
                         os.path.join(folder, f"thickness_params_{tag}_info.dat"), verbose=False)
    files = rudder_files(folder)
    progress(f"{name}: fitting the original shape's laws")
    orders = best_rudder_orders(files["corner_points"], files["section_table"])
    ad = XR.RudderAdapter(files=files, fit_orders={c: o[0] for c, o in orders.items()}, out_dir=folder)
    z_top = ad.orig.z_top
    ad.settings.update(te_radius_mm=float(ad.orig.te_radius), num_pts=2 * points - 1,
                       h_min=H_FRACTIONS[0] * z_top, h_max=H_FRACTIONS[1] * z_top)
    ad.design = RM.baseline_design(ad.orig, ad.settings["h_max"], ad.orders, ad.join)
    ad.meta = {}
    ad._rebuild()
    ad.mark_loaded()                                 # what its reset goes back to: this rudder unchanged
    ad.save_file(setup)
    with open(src, "w") as fh:
        json.dump(dict(stamp, written=time.strftime("%d %b %Y %H:%M")), fh, indent=1)
    report = [f"{c}: order {o[0]} ({100 * o[1]:.2f} % of its range)" for c, o in orders.items()]
    report.append(f"{name}: {len(stack)} sections to z_top {z_top:.6g} mm" + (", the tilted tip section" if tilted
                                                                               else "")
                  + (f", {n_cap} cap loops" if n_cap else "") + f"; TE radius {ad.orig.te_radius:.4g} mm; the "
                  f"section fits {time.time() - t1:.0f} s; {setup}")
    progress(f"{name}: done in {time.time() - t0:.0f} s")
    return {"adapter": ad, "setup": setup, "folder": folder, "cached": False, "report": report, "name": name,
            "seconds": time.time() - t0}


def rudder_files_partial(folder, pattern):
    hits = sorted(glob.glob(os.path.join(folder, pattern)))
    if not hits:
        raise FileNotFoundError(f"{folder}: no {pattern}")
    return hits[-1]


FROM_CAD = {"blade": blade_from_cad, "hull": hull_from_cad, "rudder": rudder_from_cad}


def from_cad(kind, cad_path, out_dir, case=None, progress=print, **kw):
    """The set-up of a component of the kind from its CAD: FROM_CAD[kind]."""
    if kind not in FROM_CAD:
        raise ValueError(f"no extraction for a {kind} yet (one of {', '.join(FROM_CAD)})")
    return FROM_CAD[kind](cad_path, out_dir, case, progress, **kw)


def main(argv=None):
    import argparse
    ap = argparse.ArgumentParser(description="A set-up from a CAD file, each curve in the form that fits best "
                                             "(the module docstring).")
    ap.add_argument("kind", choices=KINDS)
    ap.add_argument("file", help="a STEP or IGES file; for the blade an extracted <case>.txt, for the hull a "
                                 "table file <case>_table.txt (the set-up only)")
    ap.add_argument("--out", help="the folder to write in (default: the file's)")
    ap.add_argument("--case", help="the case name (default: from the file's name)")
    a = ap.parse_args(argv)
    a.file = os.path.abspath(a.file)
    out = os.path.abspath(a.out or os.path.dirname(a.file))
    os.makedirs(out, exist_ok=True)
    os.chdir(HERE)                                   # the adapters' files are relative to this folder
    if a.kind == "rudder_planar":
        if not os.path.isdir(a.file):
            ap.error("rudder_planar takes an extraction folder (Rudder_geom_extraction's outputs)")
        case = a.case or "wind_tunnel_rudder"
        setup, lines, _ = planar_rudder_setup(a.file, os.path.join(out if a.out else a.file, f"{case}.txt"), case)
        print(setup)
        print("\n".join(lines))
        return
    table = a.file.lower().endswith(".txt")
    if table and a.kind == "rudder":
        import xgeom_files as XF
        if not (a.file.lower().endswith(".txt") and XF.component_kind(a.file) == "rudder"):
            ap.error("the rudder's set-up needs its CAD (the extraction writes the files it is fitted to) or a "
                     "planar rudder's component file")
        res = rudder_from_planar(a.file, a.out)
        print(res["setup"])
        print("\n".join(res["report"]))
        return
    if table:
        case = a.case or re.sub(r"_table$", "", case_name(a.file))
        if a.kind == "blade":
            setup, forms = blade_setup(a.file, os.path.join(out, f"{case}_setup.txt"))
            lines = [f"{c}: " + ("2 segments" if f[0][0] == 2 else f"1 segment, {f[0][1] + 1} points")
                     + f" ({100 * f[1]:.2f} % of its range)" for c, f in forms.items()]
        else:
            setup, forms = hull_setup(a.file, os.path.join(out, f"{case}.txt"))
            lines = [f"{k}: order {v[0]} ({100 * v[1]:.2f} % of r*)" for k, v in forms.items()]
    else:
        res = from_cad(a.kind, a.file, out, a.case)
        setup, lines = res["setup"], res["report"]
    print(setup)
    print("\n".join(lines))


if __name__ == "__main__":
    main()
