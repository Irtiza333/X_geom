"""
blade_modify.py

A propeller blade from a component file (xgeom_files.py, kind blade; claude/xgeom-file-formats.md), and its
design space: the blade radius, hub radius and hub height, and each radial distribution as a Bezier curve over
r/R fitted to the file's table, whose control points (and, for 2 segments, weights) are the design variables.
The geometry is the MSc blade code's: para.py gives the sections (the XCAD point file and the blade clearance
check of x_blade_new.X_blade), blade_surface_new.BladeSurface, tip_surfaces_new, hub_new and X_CAD_new give the
DRDC five-surface CAD with the hub sector.

Component file ('#' header, np.loadtxt reads the table): the geometry, the settings (SETTING_TYPES), each
curve's form ('table' as the file has it, 'bezier1 <points>', 'bezier2', or 'bezier2 <points of its first
segment> <of its second>' with control points added, 4 4 the form's own) and every variable's value, bounds,
free flag and, when it depends on others, its relation ('# var', xgeom_relations.py), and the radial table. A
table file has no curve or var lines (write_params writes one), only the geometry, optional vary lines and the
table:

    # XGeom component
    # format        2
    # kind          blade
    # name          msc_blade
    # ---- geometry
    # diameter_m    1.4
    # blades        5
    # root_r        0.18
    # hub_height_m  0.625
    # section       airfoil_data_fixed.csv              (or an airfoil by name: naca2416)
    # ---- vary                                         (optional: what changes, below)
    # vary   pitch       Y  0.6  1.4
    # vary   chord       Y
    # ---- distributions over r/R
    #        r/R         P/D         c/D         t/c         f/c     skew_deg      rake/D
      0.18000000  1.24135133  0.24524880  0.21585422  0.03041617   0.27575388  0.00001628
    ...

    diameter_m     propeller diameter D, m (the blade radius R = D/2)
    blades         number of blades Z (the clearance check and the hub sector)
    root_r         r/R of the blade root, the hub radius over R (default: the
                   first row); the table starts there
    hub_height_m   axial length of the hub in the CAD, m (optional, default
                   HUB_HEIGHT = hub_new.DEFAULT_HUB_HEIGHT); a cylinder of the
                   hub radius centred at x = 0 (hub_x_m alone: its upstream end
                   there instead), unless the next three keys make it a cone
    hub_base_m, hub_top_m, hub_x_m
                   a conic hub with a rounded nose (prop_hub.py, 13 Nov 2026):
                   the base radius (the larger end, upstream), the top radius
                   where the cone meets the nose (the sphere tangent to the
                   cone through the tip, hub_height_m from the base), and the
                   x of the base plane (m, downstream positive; the generator
                   line is x = 0). All three, or none. The blade root (root_r,
                   the table's first row) then lies in the hub where it is
                   wider and clear of it where it is narrower: the blade is
                   extended below its root into the hub (root_extension) and
                   the hub trims it in the CAD. A root that does not lie
                   completely on its hub, cone or cylinder, is a problem
                   (root_on_hub, 4 Dec 2026: no CAD, no sample)
    hub_extends    (a setting, 26 Nov 2026) which end of the hub moves when the
                   hub height changes: fore (its upstream end, the base plane;
                   the tip stays), aft (the tip; the base plane stays) or both
                   (half each; the middle stays). Absent: the hub's own, both
                   for the cylinder (hub_new centres it) and aft for the cone.
                   The tool and an optimiser that varies hub_height move the
                   same end (BladeSpace; a conic hub's hub_x free is set by the
                   optimiser instead)
    section        the section: a file relative to the component file's folder,
                   para.py's section table (x/c, camber, camber slope and
                   thickness, comma-separated: airfoil_data_fixed.csv) or
                   airfoil coordinates (x y per line), else an airfoil by name
                   (airfoils.py: the UIUC database in airfoils/, else the NACA
                   4- and 5-digit equations), e.g. naca2416, clarky, e387. It
                   gives the shapes of the camber line and the thickness; t/c
                   and f/c below scale them at each radius (a symmetric
                   airfoil: no camber, f/c has no effect)
    section_tables the section shape per r/R (blade_sections.py; blade_extraction.py
                   writes it), a file relative to the component file (optional)
    r/R            radius over the tip radius, rising to the tip (1)
    P/D            pitch ratio
    c/D            chord over the diameter
    t/c, f/c       maximum thickness and camber over the chord (para.py's
                   MaxThickness and MaxCamber)
    skew_deg       skew angle, deg
    rake/D         the generator rake over the diameter: para.py and BladeSurface
                   place a section at x = -(rake + r skew tan(phi)), Carlton Eq.
                   3.17, the skew-induced rake on top of it. The file's format 2
                   (3 Dec 2026): a format 1 file held the generator rake plus
                   twice the skew-induced rake (para.py's sign until then), and
                   xgeom_files.read_component converts it, the same blade
    vary           which parameters change, one line each: '# vary <name> Y|N [low high]'
                   (blade_vary.py) with <name> one of pitch, chord, thickness, camber, skew, rake (the
                   distributions), radius, hub_radius, hub_height (m) and, for a conic hub,
                   hub_base, hub_top, hub_x (m), for the curves and globals with no var lines. Y: a design
                   variable; low high (optional) the range of its values (every control
                   value of a distribution, in its units), else default_bounds. N: as the
                   file has it, a distribution exactly (its cubic spline, FileCurve), a
                   radius or height held. A name not listed is N. A table file with no vary
                   line: every distribution a fitted Bezier curve and blade_control.FREE
                   free. Nothing Y: the original blade (blade_control.py writes
                   it and its CAD only). An optimization campaign takes its design
                   space from a set-up's var lines (xgeom_space.py, Initial_sampling.py).

Between the rows a distribution is the cubic spline through them: the file's
shape, the reference the design is compared with. load_component reads a
component file exactly (a table file: its curves fitted as below);
write_component writes the design as one (the design tool's Save set-up,
write_case's <case>.txt), write_params the table alone (a table file). Old
parameter files (.dat) are not read (20 Nov 2026).

Design (BladeDesign): the blade radius R and the hub radius (m), the hub height
(m), for a conic hub its base and top radii and base x (m), and per distribution
a curve in the (r/R, value) plane from the root (r/R = hub radius / R) to the
tip. Positions along a curve are fractions of the span, so
a change of either radius stretches the curves over the new span. A curve has
1 or 2 segments:
  1 segment (BladeCurve): a Bezier with control points C0 at the root .. Cm at
    the tip; the inner positions are set by fractions d (C_k covers the fraction
    d_k of the span left between C_(k-1) and the tip, so any d in (0, 1) keeps
    them in order).
  2 segments (TwoSegmentCurve): the form of para_control_bez_updated (x_blade),
    rational cubic Beziers P1 .. P4 and P4 .. P7 with P2 = P3 and P5 = P6 at the
    value of the common point P4, so the curve has zero slope there; P4's
    position u4, the fractions d1 (P2 = P3 from P4 towards the root) and d2
    (P5 = P6 from P4 towards the tip), the weights w23 and w56, the values v1
    (root), v4 (P4) and v7 (tip). Control points can be added to either
    segment (9 Dec 2026): free points between the root and P2 = P3, or
    between P5 = P6 and the tip, each with a position fraction and a value
    (da1, va1 ..; db1, vb1 ..); the form's own points stay as they are.
  as the file (FileCurve, vary N): the file's cubic spline over the span, no
    design variables.
Pinned ends (11 Dec 2026): a curve of 1 or 2 segments may leave the original
(the table's rows, a FileCurve kept with the curve) at r/R start and rejoin it
at r/R end: its first control point (P1, C0) sits on the original at start and
the curve leaves it along the original's tangent (the next point, A1 or C1, on
that tangent), so value and slope are continuous; below start the curve is the
original. The same at end with the last points. The Bezier then spans start ..
end (its fractions of that span), start and end are its variables (r/R on the
original's own span, carried with it when the radii change) and the values the
ends fix are not. A 2-segment curve needs a point added to a pinned end's
segment (the one on the tangent), a 1-segment curve one control point more per
pinned end (pinned_order). In a component file: var lines <curve>.start and
<curve>.end, and '# original <curve> <values at the table's rows>' (xgeom_files).
A blade frozen to its original near the hub keeps its root, its extension into
the hub and its footprint there whatever the rest of it does.
fit_design fits the curves to the file (positions, weights and values by least
squares); with vary lines only the distributions flagged Y.

    params = read_params("msc_blade.txt")                   # the geometry and the table
    design, residuals = fit_design(params)                  # Y curves 2 segments, N as the file
    space = file_space(params, design)                       # the Y parameters free within their ranges
    x0, bounds = space.to_vector(design), space.bounds      # for the optimiser
    d = space.to_design(x)
    problems = design_problems(d, params)
    paths = write_case("outputs/blade", "case1", d, params, space, settings={"sections": 80})

    ld = load_component("msc_blade.txt")                    # a component file: design and space exactly
    d = ld.space.to_design(x)

The XCAD points file has para.py's sections (53 points each) at section_stations:
'sections' in all, the last 'tip_sections' from r/R 'tip_band' to the tip closer
together (defaults 56, 14, 0.93). The clearance check keeps x_blade_new's
stations (r_stations).
"""

from __future__ import annotations

import bisect
import copy
import dataclasses
import datetime
import json
import os
import shutil
from dataclasses import dataclass

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import least_squares
from scipy.spatial import cKDTree

import xgeom_files as XF
import xgeom_relations as REL
from blade_vary import CURVES, GLOBAL_SLOTS, HUB_SLOTS, VARY_NAMES, Vary   # the names; a vary line
from prop_hub import HubProfile
from hub_new import DEFAULT_HUB_HEIGHT
from rudder_modify import Bezier, fit_values, fractions_from_heights, heights_from_fractions, law_basis

COLUMNS = ("r/R", "P/D", "c/D", "t/c", "f/c", "skew_deg", "rake/D")
UNITS = dict(zip(CURVES, ("P/D", "c/D", "t/c", "f/c", "deg", "rake/D")))
DESCRIPTIONS = {
    "pitch": "pitch ratio P/D",
    "chord": "chord over the diameter, c/D",
    "thickness": "maximum thickness over the chord, t/c",
    "camber": "maximum camber over the chord, f/c",
    "skew": "skew angle, deg",
    "rake": "generator rake over the diameter, rake/D",
}
HUB_KEYS = {"hub_base": "hub_base_m", "hub_top": "hub_top_m", "hub_x": "hub_x_m"}   # the slots' file keys
HUB_EXTENDS = ("fore", "aft", "both")   # which end of the hub moves when its height changes (the setting hub_extends)
EXTEND_SHARE = {"fore": 1.0, "aft": 0.0, "both": 0.5}   # the share of a change of height the base plane moves
                                                         # upstream: the tip keeps its place, the base, the middle
PARTS = ("whole", "half", "sector")  # what the CAD writes: the whole propeller, half of it (an even Z), one blade
                                     # on its 1/Z of the hub
ROOT_MARGIN = 0.02                   # a conic hub: the blade runs this fraction of the span below the hub's
                                     # smallest radius under its root (at least ROOT_MARGIN_M)
ROOT_MARGIN_M = 0.005
ROOT_FLOOR = 0.05                    # ... and the section it ends on never below this fraction of the root radius
ROOT_POINTS = 240                    # stations round a section in the root checks (root_on_hub)
ROOT_SCAN = 96                       # radial steps from the blade's end in the hub to the hub's largest radius
DEFAULT_SEGMENTS = 2              # each curve 2 segments (para_control_bez_updated) unless set otherwise
DEFAULT_ORDER = 5                 # 1 segment: 6 control points
D_BOUNDS = (0.01, 0.99)           # 1 segment: the position fractions d, in the fit and the design space
SEG_D_BOUNDS = (0.01, 1.0)        # 2 segments: d1, d2 (1: P2 = P3 at the root, P5 = P6 at the tip)
SEG_U_BOUNDS = (0.02, 0.98)       # 2 segments: P4's position u4, fraction of the span
SEG_W_BOUNDS = (0.02, 5.0)        # 2 segments: the weights w23, w56 in the fit
SEG_POINTS = (4, 10)              # 2 segments: the control points of a segment, 4 (the form's own: P1 .. P4, P4 ..
                                  # P7) up to this many with points added (TwoSegmentCurve.a, .b)
HUB_HEIGHT = DEFAULT_HUB_HEIGHT    # m, hub_new's: the hub height when the file gives none
CLEARANCE_MM = 25.0               # x_blade_new.CLEARANCE_THRESHOLD, the MSc blade (D = 1.4 m)
BLADES = (2, 7)                   # the number of blades with_blades accepts
SECTIONS = 56                     # sections in the XCAD points file (x_blade_new.R_VALUES: 56 from r/R 0.18)
TIP_BAND = 0.93                   # r/R where the tip band starts (x_blade_new.R_TIP_BAND)
TIP_SECTIONS = 14                 # sections in the tip band, closer together towards the tip (x_blade_new)
N_SAMPLES = 2001                  # samples of a curve behind its property function
ROW_TOL = 1e-8                    # r/R: a table row this close to root_r is the root's (the table has 8 decimals)
_PROPS = {}                       # property functions by the curve's data


# --------------------------------------------------------------------------
# The parameters (a component file's geometry and table)
# --------------------------------------------------------------------------

@dataclass
class BladeParams:
    """A blade's parameters (its file's geometry and table): the globals and the radial table."""
    diameter: float               # m
    blades: int
    root_r: float
    section_table: str            # as written in the file ("" with an airfoil)
    r: np.ndarray                 # the table's r/R, rising
    values: dict                  # curve name -> column
    path: str = ""                # the file it was read from ("" when made here)
    hub_height: float = None      # m; None: not in the file (HUB_HEIGHT)
    airfoil: str = None           # an airfoil by name instead of a section table
    vary: dict = None             # name -> Vary for every VARY_NAMES; None: the file has no vary line
    hub_base: float = None        # m; a conic hub (prop_hub.py): its base and top radii and base x, all three
    hub_top: float = None
    hub_x: float = None
    section_tables: str = None    # the section shape per r/R (blade_sections.py; blade_extraction.py writes
                                  # it), as written in the file; None: the one section everywhere

    @property
    def hub_cone(self):
        return self.hub_top is not None

    def tables_path(self):
        """The section tables file, relative to the parameter file's folder when it is there, else as written;
        None without one."""
        p = self.section_tables
        if not p:
            return None
        if not os.path.isabs(p) and self.path:
            q = os.path.join(os.path.dirname(os.path.abspath(self.path)), p)
            if os.path.exists(q):
                return q
        return p

    def rows(self):
        """The table rows from the root to the tip; a root between two rows gets
        a row of its own, from the splines through the whole table (a row within
        ROW_TOL of the root is the root's)."""
        keep = self.r > self.root_r + ROW_TOL
        r = np.concatenate(([self.root_r], self.r[keep]))
        i = int(np.argmin(np.abs(self.r - self.root_r)))
        out = {}
        for c in CURVES:
            at_root = self.values[c][i]
            if abs(self.r[i] - self.root_r) > ROW_TOL:
                at_root = float(CubicSpline(self.r, self.values[c])(self.root_r))
            out[c] = np.concatenate(([at_root], self.values[c][keep]))
        return r, out

    def section_path(self):
        """The section table: the airfoil's (airfoils.section_table), else the
        file's, relative to the parameter file's folder, else as written."""
        if self.airfoil:
            import airfoils
            return airfoils.section_table(self.airfoil)
        p = self.section_table
        if not os.path.isabs(p) and self.path:
            q = os.path.join(os.path.dirname(os.path.abspath(self.path)), p)
            if os.path.exists(q):
                return q
        return p

    def spline(self, name):
        """The file's distribution between its rows (cubic spline; linear beyond the ends)."""
        r, v = self.rows()
        return _extended(CubicSpline(r, v[name]), r[0], r[-1])


def _extended(spline, r0, r1):
    """spline(r) inside [r0, r1], continued linearly with its end slopes outside;
    takes and returns any array shape. Single values (BladeSurface and the DRDC
    grids ask for them by the million) go through plain float arithmetic."""
    f0, f1 = float(spline(r0)), float(spline(r1))
    s0, s1 = float(spline(r0, 1)), float(spline(r1, 1))
    xs = spline.x.tolist()
    c0, c1, c2, c3 = (row.tolist() for row in spline.c)
    last = len(xs) - 2

    def one(r):
        if r < r0:
            return f0 + s0 * (r - r0)
        if r > r1:
            return f1 + s1 * (r - r1)
        i = min(max(bisect.bisect_right(xs, r) - 1, 0), last)
        t = r - xs[i]
        return ((c0[i] * t + c1[i]) * t + c2[i]) * t + c3[i]

    def fn(r):
        a = np.asarray(r, dtype=float)
        if a.size == 1:
            v = one(float(a.reshape(-1)[0]))
            return np.full(a.shape, v) if a.ndim else np.float64(v)
        out = np.asarray(spline(np.clip(a, r0, r1)), dtype=float)
        out = np.where(a < r0, f0 + s0 * (a - r0), out)
        return np.where(a > r1, f1 + s1 * (a - r1), out)
    return fn


def hub_extends_of(design, setting=None):
    """Which end of the hub moves when its height changes (HUB_EXTENDS): the setting, else the hub's own, both ends
    for the cylinder (hub_new centres it on x = 0) and aft for the cone (its base plane held). ValueError for a
    setting that is none of them."""
    if setting is None or not str(setting).strip():
        return "aft" if design.hub_cone else "both"
    end = str(setting).strip().lower()
    if end not in HUB_EXTENDS:
        raise ValueError(f"hub_extends is {', '.join(HUB_EXTENDS[:-1])} or {HUB_EXTENDS[-1]}, not '{setting}'")
    return end


def vary_free(params):
    """The names flagged Y in the parameter file; None when it has no vary line."""
    if params.vary is None:
        return None
    return tuple(n for n in VARY_NAMES if params.vary[n].on)


def vary_bounds(params):
    """{name: (low, high)} of the parameters flagged Y with a range (BladeSpace bounds: a curve's values, or
    the slot)."""
    return {n: (v.lo, v.hi) for n, v in (params.vary or {}).items() if v.on and v.lo is not None}


def read_params(path):
    """The BladeParams of a component file (see the module docstring): its geometry, its table and its vary
    lines (load_component gives its design and variables too)."""
    comp = XF.read_component(path)
    if comp.kind != "blade":
        raise ValueError(f"{path}: a {comp.kind} file, not a blade's")
    return _component_params(comp)


def _hub_values(head, path):
    """(hub_base, hub_top, hub_x) in m from a header's hub_base_m, hub_top_m, hub_x_m: all three (a cone), hub_x_m
    alone (a cylinder placed by its upstream end) or none (a cylinder centred on x = 0)."""
    keys = tuple(HUB_KEYS.values())
    have = [k for k in keys if k in head]
    if not have:
        return None, None, None
    if have == ["hub_x_m"]:
        try:
            return None, None, float(head["hub_x_m"])
        except ValueError as exc:
            raise ValueError(f"{path}: {exc}") from None
    if len(have) != 3:
        raise ValueError(f"{path}: a conic hub needs {', '.join(keys)} together ({', '.join(have)} given; "
                         f"hub_x_m alone places a cylinder)")
    try:
        vals = [float(head[k]) for k in keys]
    except ValueError as exc:
        raise ValueError(f"{path}: {exc}") from None
    HubProfile(vals[0], vals[1], float(head.get("hub_height_m", HUB_HEIGHT)), vals[2])     # refused if impossible
    return tuple(vals)


def with_blades(params, blades):
    """The parameter file's data with another number of blades Z (BLADES: 2 .. 7): the clearance check, the
    hub sector of the CAD and the parameter file written follow it; the same params when Z is unchanged."""
    z = int(blades)
    if z != blades or not BLADES[0] <= z <= BLADES[1]:
        raise ValueError(f"the number of blades is a whole number from {BLADES[0]} to {BLADES[1]}")
    return params if z == params.blades else dataclasses.replace(params, blades=z)


def write_params(path, params, name=None, notes=()):
    """Write the parameters as a table file, a component file with no curve or var lines (read_params reads it
    back; load_component fits the curves to its table): the geometry (D, Z, the root r/R, the hub height and a
    conic hub, the section and the section tables, files relative to the new file's folder), the vary lines
    when params has them, and the table from the root (rows), 8 decimals."""
    folder = os.path.dirname(os.path.abspath(path))
    comp = XF.Component("blade", name or os.path.splitext(os.path.basename(path))[0], list(notes))
    g = comp.geometry
    g["diameter_m"] = XF.num(params.diameter)
    g["blades"] = str(int(params.blades))
    g["root_r"] = XF.num(params.root_r)
    if params.hub_height is not None:
        g["hub_height_m"] = XF.num(params.hub_height)
    if params.hub_cone:
        for slot, key in HUB_KEYS.items():
            g[key] = XF.num(getattr(params, slot))
    elif params.hub_x is not None:               # a cylinder off-centre: its upstream end
        g["hub_x_m"] = XF.num(params.hub_x)
    g.update(_section_keys(params, folder))
    if params.vary is not None:                  # a cylinder hub: no lines for the cone's slots
        comp.vary = {n: (v.on, v.lo, v.hi) for n, v in params.vary.items() if params.hub_cone or n not in HUB_SLOTS}
    r, v = params.rows()
    comp.columns = XF.COLUMNS["blade"]
    comp.table = np.column_stack([r] + [v[c] for c in CURVES])
    return XF.write_component(path, comp)


def _section_keys(params, folder, extra=None):
    """The geometry keys of the section ('section': a section table or a coordinate file relative to folder,
    else the airfoil's name) and of extra (default: section_tables, when params has them; a file relative to
    folder when it is there, else as written)."""
    base = os.path.dirname(params.path) if params.path else folder
    g = {}
    if params.airfoil:
        own = os.path.isabs(params.airfoil) and os.path.isfile(params.airfoil)     # a coordinate file
        g["section"] = XF.rel(params.airfoil, folder) if own else params.airfoil
    else:
        sp = params.section_path()
        g["section"] = XF.rel(os.path.abspath(sp), folder) if os.path.exists(sp) else params.section_table
    extra = dict(extra or {})
    if params.section_tables and "section_tables" not in extra:
        extra["section_tables"] = params.section_tables
    for k, v in extra.items():
        full = XF.resolve(v, base)
        g[k] = XF.rel(full, folder) if os.path.exists(full) else v
    return g


def _clean(v):
    """No negative zero at the written precision."""
    v = float(v)
    return 0.0 if abs(v) < 5e-9 else v


def cosine_stations(r0, r1, n=61):
    """n stations from r0 to r1, clustered at both ends (where propeller
    distributions change fastest)."""
    return r0 + (r1 - r0) * 0.5 * (1.0 - np.cos(np.pi * np.linspace(0.0, 1.0, int(n))))


def msc_params(n=61, vary=None):
    """The MSc blade as the pipeline builds it (the polynomials of x_blade_new.py,
    D = 1.4 m, 5 blades, the root at R_VALUES[0], hub_new's hub height)
    tabulated at n cosine-clustered stations: the cubic splines through them
    follow the polynomials to 6e-6 of each distribution's range. vary: the
    vary lines ({name: Vary}), default none."""
    import x_blade_new as XB
    root = float(XB.R_VALUES[0])
    r = cosine_stations(root, 1.0, n)
    fns = {"pitch": XB.BASE_PITCH, "chord": XB.BASE_CHORD, "thickness": XB.BASE_MAX_THICKNESS,
           "camber": XB.BASE_MAX_CAMBER, "skew": XB.BASE_SKEW_ANGLE, "rake": XB.BASE_RAKE}
    return BladeParams(1.4, 5, root, "airfoil_data_fixed.csv", r, {c: np.asarray(fns[c](r)) for c in CURVES},
                       hub_height=HUB_HEIGHT, vary=copy.deepcopy(vary))


# --------------------------------------------------------------------------
# Curves and designs
# --------------------------------------------------------------------------

def positions_from_fractions(d):
    """Control positions u (fractions of the span from the root), root first:
    u_0 = 0, u_k = 1 - (1 - u_(k-1)) (1 - d_k), u_m = 1."""
    return 1.0 - heights_from_fractions(d)


def fractions_from_positions(u):
    return fractions_from_heights(1.0 - np.asarray(u, dtype=float))


PIN_KEYS = ("start", "end")      # a curve's pinned ends (11 Dec 2026): its variables, r/R on the original
PIN_GAP = 0.1                    # the point on a pinned end's tangent keeps this fraction of its stretch from the
                                 # end (the fits, the default bounds), so the curve leaves the original smoothly


def pins_of(curve):
    """(start pinned?, end pinned?) of a curve: does its first control point (P1, C0) leave the original at
    start, does its last (P7, Cm) rejoin it at end? A FileCurve: neither."""
    return getattr(curve, "start", None) is not None, getattr(curve, "end", None) is not None


def _pin_span(curve, r0, r1):
    """(rs, re): r/R of a curve's first and last control points on the span r0 .. r1. Unpinned, r0 and r1; a
    pinned end at start (end), r/R on the original's own span, carried onto r0 .. r1 as the original's rows are
    (fractions of the span: FileCurve.radii)."""
    s, e = curve.start, curve.end
    if s is None and e is None:
        return r0, r1
    o0, o1 = float(curve.orig.r[0]), float(curve.orig.r[-1])
    same = r0 == o0 and r1 == o1
    rs = r0 if s is None else s if same else r0 + (s - o0) / (o1 - o0) * (r1 - r0)
    re = r1 if e is None else e if same else r1 - (o1 - e) / (o1 - o0) * (r1 - r0)
    return rs, re


def _orig_at(orig, x):
    """(value, slope) of the original (its cubic spline through its rows, as FileCurve.prop has it) at the r/R x
    of its own span; the slope per unit r/R."""
    cs = CubicSpline(np.asarray(orig.r, dtype=float), np.asarray(orig.v, dtype=float))
    return float(cs(x)), float(cs(x, 1))


def _pin_ends(curve, has_start, has_end):
    """start and end of a curve with pinned ends, as numbers on the original's span (clamped to it); None for
    an end that is not pinned. ValueError without an original."""
    if not (has_start or has_end):
        return None, None
    if curve.orig is None:
        raise ValueError("a curve with a pinned end needs the original it follows")
    o0, o1 = float(curve.orig.r[0]), float(curve.orig.r[-1])
    clamp = lambda x: min(max(float(x), o0), o1)
    return (clamp(curve.start) if has_start else None), (clamp(curve.end) if has_end else None)


@dataclass
class BladeCurve:
    """1 segment: a Bezier with control points C0 (root) .. Cm (tip) at
    positions u (fractions of the span, 0 at the root .. 1 at the tip) with
    values v, in the distribution's units. Its design variables (keys): the
    fractions d1 .. d(m-1) that place the inner points, the values v0 .. vm.

    Pinned ends (11 Dec 2026): with start, C0 sits on the original (orig, a
    FileCurve: the table's rows) at r/R start and the curve leaves it along
    its tangent there (C1 on that tangent), the original below start; with
    end, Cm sits on it at end and C(m-1) on its tangent, the original above.
    u then spans C0 .. Cm, start .. end. start and end are variables (keys);
    v0 and v1 (v(m-1) and vm) are not: they follow the original."""
    u: np.ndarray
    v: np.ndarray
    start: float = None
    end: float = None
    orig: object = None
    segments = 1

    @property
    def order(self):
        return len(self.u) - 1

    @staticmethod
    def keys_of(order, start=False, end=False):
        """The variables' keys (d1 .. d(m-1), v0 .. vm); start and/or end (pinned ends) in the place of the
        values that follow the original. ValueError for too few control points for the pinned ends."""
        need = 1 + int(bool(start)) + int(bool(end))
        if (start or end) and order < need:
            raise ValueError(f"a 1-segment curve with {'both ends' if start and end else 'an end'} on the original "
                             f"has {need + 1} control points at least (the end and the point on its tangent "
                             f"follow the original)")
        gone = ({"v0", "v1"} if start else set()) | ({f"v{order}", f"v{order - 1}"} if end else set())
        return ((["start"] if start else []) + [f"d{k}" for k in range(1, order)]
                + [f"v{k}" for k in range(order + 1) if f"v{k}" not in gone] + (["end"] if end else []))

    def keys(self):
        return self.keys_of(self.order, *pins_of(self))

    def get(self, key):
        if key in PIN_KEYS:
            x = getattr(self, key)
            if x is None:
                raise KeyError(f"this curve has no pinned {key}")
            return float(x)
        k = int(key[1:])
        return float(fractions_from_positions(self.u)[k - 1]) if key[0] == "d" else float(self.v[k])

    @classmethod
    def from_keys(cls, vals, order, orig=None):
        """The curve of these variables (keys); with start or end among them (pinned ends) orig, the original
        they follow, and the values that follow it worked out."""
        has_s, has_e = "start" in vals, "end" in vals
        d = np.clip([vals[f"d{k}"] for k in range(1, order)], 0.0, 1.0)
        if not (has_s or has_e):
            return cls(positions_from_fractions(d), np.array([vals[f"v{k}"] for k in range(order + 1)], dtype=float))
        v = np.array([vals.get(f"v{k}", 0.0) for k in range(order + 1)], dtype=float)
        cu = cls(positions_from_fractions(d), v, vals.get("start"), vals.get("end"), orig)
        cu.start, cu.end = _pin_ends(cu, has_s, has_e)
        return cu.pinned()

    def with_keys(self, vals):
        """The same form (order, pinned ends, original) with these variables."""
        return type(self).from_keys(vals, self.order, self.orig)

    def pinned(self):
        """The curve with the values its pinned ends fix: C0 (Cm) the original's at start (end), C1 (C(m-1)) on
        the original's tangent there; itself when no end is pinned."""
        has_s, has_e = pins_of(self)
        if not (has_s or has_e):
            return self
        self.keys_of(self.order, has_s, has_e)                     # enough control points
        o0, o1 = float(self.orig.r[0]), float(self.orig.r[-1])
        s = self.start if has_s else o0
        e = self.end if has_e else o1
        u, v = np.asarray(self.u, dtype=float), np.array(self.v, dtype=float)
        m = len(u) - 1
        if has_s:
            f, slope = _orig_at(self.orig, s)
            v[0], v[1] = f, f + slope * u[1] * (e - s)
        if has_e:
            f, slope = _orig_at(self.orig, e)
            v[m], v[m - 1] = f, f + slope * (u[m - 1] - 1.0) * (e - s)
        return BladeCurve(np.array(u), v, self.start, self.end, self.orig)

    def key(self):
        base = (1, np.asarray(self.u, dtype=float).tobytes(), np.asarray(self.v, dtype=float).tobytes())
        return base if not any(pins_of(self)) else base + (self.start, self.end, self.orig.key())

    def span(self, r0, r1):
        """r/R of C0 and Cm on the span r0 .. r1 (pinned ends: where they leave and rejoin the original)."""
        return _pin_span(self, r0, r1)

    def ctrl(self, r0, r1):
        """The control points (r/R, value), root first."""
        rs, re = self.span(r0, r1)
        return np.column_stack((rs + np.asarray(self.u, dtype=float) * (re - rs), self.v))

    def weights(self):
        return np.ones(len(self.u))

    def beziers(self, r0, r1):
        return [Bezier(self.ctrl(r0, r1))]

    def moves(self):
        """For each control point of ctrl, the variables that place it (a pinned end: start or end; the point
        on its tangent: its fraction d)."""
        m = self.order
        has_s, has_e = pins_of(self)
        out = []
        for k in range(m + 1):
            if k == 0 and has_s:
                out.append(("start",))
            elif k == m and has_e:
                out.append(("end",))
            else:
                q = (f"d{k}",) if 0 < k < m else ()
                follows = (k == 1 and has_s) or (k == m - 1 and has_e)
                out.append(q + (() if follows else (f"v{k}",)))
        return out

    def scaled(self, f):
        """The curve with its values times f (a pinned curve's original too)."""
        orig = None if self.orig is None else self.orig.scaled(f)
        return BladeCurve(np.array(self.u, dtype=float), np.asarray(self.v, dtype=float) * f, self.start, self.end,
                          orig)


def added_points(order):
    """(m, n): how many control points a 2-segment curve of this order has added to its first and to its second
    segment. A single number (3, the form's own two cubics; fit_form's callers pass a 1-segment order there):
    none. A pair, the two segments' orders (3 + m, 3 + n): m and n."""
    if np.ndim(order) == 0:
        return 0, 0
    o = [int(q) for q in order]
    if len(o) != 2 or min(o) < 3 or max(o) > SEG_POINTS[1] - 1:
        raise ValueError(f"a 2-segment curve has {SEG_POINTS[0]} .. {SEG_POINTS[1]} control points a segment (orders "
                         f"{SEG_POINTS[0] - 1} .. {SEG_POINTS[1] - 1}), not orders {tuple(order)}")
    return o[0] - 3, o[1] - 3


def two_segment_order(m, n):
    """The order of a 2-segment curve with m and n control points added to its segments: 3 with none (the form's
    own, as before), else the pair (3 + m, 3 + n)."""
    return 3 if not m and not n else (3 + int(m), 3 + int(n))


def form_order(segments, order, default=None):
    """The order of a curve of `segments` segments from a setting (blade_control.ORDERS, fit_design's orders):
    2 segments, a pair (its segments' orders, with control points added) or its own points, 3, for anything
    else; 1 segment, a number, the default (DEFAULT_ORDER) for none or for a pair, which is meant for 2
    segments."""
    if int(segments) == 2:
        return two_segment_order(*added_points(3 if order is None else order))
    return int((DEFAULT_ORDER if default is None else default) if order is None or np.ndim(order) else order)


def form_points(curve):
    """What a component file's curve line gives after the form: a 1-segment curve's control points; a 2-segment
    curve's per segment when it has points added, (4 + m, 4 + n); else None."""
    if curve.segments == 1:
        return curve.order + 1
    if curve.segments == 2 and np.ndim(curve.order):
        return tuple(int(o) + 1 for o in curve.order)
    return None


@dataclass
class TwoSegmentCurve:
    """2 segments, the form of para_control_bez_updated (x_blade): rational
    cubic Beziers P1 P2 P3 P4 and P4 P5 P6 P7 with

        P1 = (r0, v1)          the root
        P2 = P3 = (r2, v4)     r2 = r4 - (r4 - r0) d1,   weight w23
        P4 = (r4, v4)          r4 = r0 + u4 (r1 - r0),   the common point
        P5 = P6 = (r5, v4)     r5 = r4 + (r1 - r4) d2,   weight w56
        P7 = (r1, v7)          the tip

    (P1, P4 and P7 of weight 1): zero slope at P4. Its design variables (keys)
    from the root to the tip: v1, d1, w23, u4, v4, d2, w56, v7.

    Either segment may have control points added (9 Dec 2026): a, the points
    A1 .. Am between the root P1 and P2 = P3 (root first), and b, the points
    B1 .. Bn between P5 = P6 and the tip P7 (towards the tip). Each is a free
    point of weight 1, a pair (d, v): its value v, and its place as the
    fraction d of the way from the point before it to the end of its stretch,

        A_k = (ra_k, va_k)     ra_k = ra_(k-1) + da_k (r2 - ra_(k-1)),   ra_0 = r0
        B_k = (rb_k, vb_k)     rb_k = rb_(k-1) + db_k (r1 - rb_(k-1)),   rb_0 = r5

    so any d in (0, 1) keeps them in order. The segments are then the rational
    Beziers P1 A1 .. Am P2 P3 P4 and P4 P5 P6 B1 .. Bn P7, of orders 3 + m and
    3 + n: the form's own points keep their places, their weights and the zero
    slope at P4. The added points' keys are da1, va1, .. and db1, vb1, ..;
    order is then the pair (3 + m, 3 + n). With none added (the default) the
    curve is the form of before exactly, order 3.

    Pinned ends (11 Dec 2026): with start, P1 sits on the original (orig, a
    FileCurve: the table's rows) at r/R start and the curve leaves it along
    its tangent there: A1 lies on that tangent, so a pinned start needs a
    point added to the first segment (A1's value follows, its place da1 stays
    a variable). The original is the curve below start. With end the same at
    the tip: P7 on the original at end, the last point added to the second
    segment on its tangent, the original above end. The fractions (u4, d1, d2,
    da, db) then span P1 .. P7, start .. end. start and end are variables
    (keys); v1 and va1 (v7 and the last vb) are not: they follow the
    original."""
    v1: float
    d1: float
    w23: float
    u4: float
    v4: float
    d2: float
    w56: float
    v7: float
    a: tuple = ()
    b: tuple = ()
    start: float = None
    end: float = None
    orig: object = None
    segments = 2
    KEYS = ("v1", "d1", "w23", "u4", "v4", "d2", "w56", "v7")
    LABELS = {"v1": "P1 value (root)", "d1": "P2=P3 d1", "w23": "P2=P3 weight", "u4": "P4 position",
              "v4": "P4 value", "d2": "P5=P6 d2", "w56": "P5=P6 weight", "v7": "P7 value (tip)",
              "start": "P1 at r/R (on the original)", "end": "P7 at r/R (on the original)"}

    def __post_init__(self):
        self.a = tuple((float(d), float(v)) for d, v in self.a)
        self.b = tuple((float(d), float(v)) for d, v in self.b)
        self.start = None if self.start is None else float(self.start)
        self.end = None if self.end is None else float(self.end)

    @property
    def order(self):
        """3 (two cubics), or with points added the two segments' orders (3 + m, 3 + n)."""
        return two_segment_order(len(self.a), len(self.b))

    @classmethod
    def keys_of(cls, order=3, start=False, end=False):
        """The variables' keys from the root to the tip, for the form's own order (3) or a pair of orders; start
        and/or end (pinned ends) in the place of the values that follow the original. ValueError when a pinned
        end's segment has no point added to it (the point on the original's tangent)."""
        m, n = added_points(order)
        if (start and not m) or (end and not n):
            raise ValueError(f"a 2-segment curve with its {'P1' if start and not m else 'P7'} on the original has "
                             f"a point added to that segment for the original's tangent ({SEG_POINTS[0] + 1} "
                             f"control points on it at least)")
        gone = ({"v1", "va1"} if start else set()) | ({"v7", f"vb{n}"} if end else set())
        keys = (["v1"] + [f"{q}a{k}" for k in range(1, m + 1) for q in "dv"] + ["d1", "w23", "u4", "v4", "d2", "w56"]
                + [f"{q}b{k}" for k in range(1, n + 1) for q in "dv"] + ["v7"])
        return (["start"] if start else []) + [k for k in keys if k not in gone] + (["end"] if end else [])

    def keys(self):
        return self.keys_of(self.order, *pins_of(self))

    def get(self, key):
        if key in PIN_KEYS:
            x = getattr(self, key)
            if x is None:
                raise KeyError(f"this curve has no pinned {key}")
            return float(x)
        if key in self.KEYS:
            return float(getattr(self, key))
        if len(key) < 3 or key[0] not in "dv" or key[1] not in "ab" or not key[2:].isdigit():
            raise KeyError(f"a 2-segment curve has no variable {key}")
        pts = self.a if key[1] == "a" else self.b
        k = int(key[2:])
        if not 1 <= k <= len(pts):
            raise KeyError(f"this 2-segment curve has no variable {key}")
        return float(pts[k - 1]["dv".index(key[0])])

    @classmethod
    def from_keys(cls, vals, order=3, orig=None):
        """The curve of these variables (keys); with start or end among them (pinned ends) orig, the original
        they follow, and the values that follow it worked out."""
        has_s, has_e = "start" in vals, "end" in vals
        if has_s or has_e:
            m, n = added_points(order)
            vals = {**{k: 0.0 for k in ("v1", "va1") if has_s}, **{k: 0.0 for k in ("v7", f"vb{n}") if has_e},
                    **vals}
        q = {k: float(vals[k]) for k in cls.KEYS}
        q["u4"] = min(max(q["u4"], 1e-3), 1.0 - 1e-3)               # P4 strictly inside the span
        for k in ("d1", "d2"):
            q[k] = min(max(q[k], 0.0), 1.0)
        for k in ("w23", "w56"):
            q[k] = max(q[k], 1e-6)
        m, n = added_points(order)
        for s, count in (("a", m), ("b", n)):
            q[s] = tuple((min(max(float(vals[f"d{s}{k}"]), 0.0), 1.0), float(vals[f"v{s}{k}"]))
                         for k in range(1, count + 1))
        if not (has_s or has_e):
            return cls(**q)
        cu = cls(**q, start=vals.get("start"), end=vals.get("end"), orig=orig)
        cu.start, cu.end = _pin_ends(cu, has_s, has_e)
        return cu.pinned()

    def with_keys(self, vals):
        """The same form (orders, pinned ends, original) with these variables."""
        return type(self).from_keys(vals, self.order, self.orig)

    def pinned(self):
        """The curve with the values its pinned ends fix: P1 (P7) the original's at start (end), A1 (the last
        point added to the second segment) on the original's tangent there; itself when no end is pinned."""
        has_s, has_e = pins_of(self)
        if not (has_s or has_e):
            return self
        self.keys_of(self.order, has_s, has_e)                     # the points on the tangents are there
        o0, o1 = float(self.orig.r[0]), float(self.orig.r[-1])
        s = self.start if has_s else o0
        e = self.end if has_e else o1
        x = self._ctrl_on(0.0, 1.0)[:, 0]                          # the control points' places, 0 at P1 .. 1 at P7
        v1, v7, a, b = self.v1, self.v7, list(self.a), list(self.b)
        if has_s:
            f, slope = _orig_at(self.orig, s)
            v1, a[0] = f, (a[0][0], f + slope * x[1] * (e - s))
        if has_e:
            f, slope = _orig_at(self.orig, e)
            v7, b[-1] = f, (b[-1][0], f + slope * (x[-2] - 1.0) * (e - s))
        return dataclasses.replace(self, v1=v1, v7=v7, a=tuple(a), b=tuple(b))

    def key(self):
        base = (2,) + tuple(float(getattr(self, k)) for k in self.KEYS) + (self.a, self.b)
        return base if not any(pins_of(self)) else base + (self.start, self.end, self.orig.key())

    def span(self, r0, r1):
        """r/R of P1 and P7 on the span r0 .. r1 (pinned ends: where they leave and rejoin the original)."""
        return _pin_span(self, r0, r1)

    @property
    def v(self):
        """The control values from the root to the tip: v1, v4, v7, the added points' between them."""
        return np.array([self.v1] + [q for _, q in self.a] + [self.v4] + [q for _, q in self.b] + [self.v7])

    def with_values(self, vals):
        """The curve with its control values replaced: vals as v gives them."""
        vals = [float(x) for x in vals]
        m, n = len(self.a), len(self.b)
        if len(vals) != 3 + m + n:
            raise ValueError(f"{3 + m + n} control values, not {len(vals)}")
        return dataclasses.replace(self, v1=vals[0], v4=vals[m + 1], v7=vals[-1],
                                   a=tuple((d, x) for (d, _), x in zip(self.a, vals[1:m + 1])),
                                   b=tuple((d, x) for (d, _), x in zip(self.b, vals[m + 2:m + 2 + n])))

    def _radii_on(self, rs, re):
        """r/R of P2 = P3, P4 and P5 = P6 with P1 at rs and P7 at re."""
        r4 = rs + self.u4 * (re - rs)
        return r4 - (r4 - rs) * self.d1, r4, r4 + (re - r4) * self.d2

    def radii(self, r0, r1):
        """r/R of P2 = P3, P4 and P5 = P6."""
        return self._radii_on(*self.span(r0, r1))

    def _added_on(self, rs, re):
        r2, _, r5 = self._radii_on(rs, re)
        ra, rb = [], []
        x = rs
        for d, _ in self.a:
            x = x + d * (r2 - x)
            ra.append(x)
        x = r5
        for d, _ in self.b:
            x = x + d * (re - x)
            rb.append(x)
        return ra, rb

    def added_radii(self, r0, r1):
        """r/R of the added points: (A1 .. Am, root first; B1 .. Bn, towards the tip)."""
        return self._added_on(*self.span(r0, r1))

    def _ctrl_on(self, rs, re):
        r2, r4, r5 = self._radii_on(rs, re)
        ra, rb = self._added_on(rs, re)
        return np.array([[rs, self.v1]] + [[r, q] for r, (_, q) in zip(ra, self.a)]
                        + [[r2, self.v4], [r2, self.v4], [r4, self.v4], [r5, self.v4], [r5, self.v4]]
                        + [[r, q] for r, (_, q) in zip(rb, self.b)] + [[re, self.v7]], dtype=float)

    def ctrl(self, r0, r1):
        """The control points (r/R, value) from the root to the tip: P1, the points added to the first segment,
        P2, P3, P4, P5, P6, those added to the second, P7 (none added: P1 .. P7)."""
        return self._ctrl_on(*self.span(r0, r1))

    def weights(self):
        return np.array([1.0] + [1.0] * len(self.a) + [self.w23, self.w23, 1.0, self.w56, self.w56]
                        + [1.0] * len(self.b) + [1.0])

    def beziers(self, r0, r1):
        p, w = self.ctrl(r0, r1), self.weights()
        k = 4 + len(self.a)                                         # the first segment's points; P4 ends it
        return [Bezier(p[:k], w[:k]), Bezier(p[k - 1:], w[k - 1:])]

    def scaled(self, f):
        """The curve with its values times f (a pinned curve's original too)."""
        orig = None if self.orig is None else self.orig.scaled(f)
        return dataclasses.replace(self, v1=self.v1 * f, v4=self.v4 * f, v7=self.v7 * f,
                                   a=tuple((d, q * f) for d, q in self.a), b=tuple((d, q * f) for d, q in self.b),
                                   orig=orig)

    # ---- what a panel and a plot show of it (the design tool's adapters)
    def point(self, key):
        """The index, in ctrl, of the control point a variable moves (d1 and w23: P2, the first of the pair;
        start: P1, end: P7)."""
        m = len(self.a)
        if key == "start":
            return 0
        if key == "end":
            return m + 6 + len(self.b)
        if key in self.KEYS:
            return {"v1": 0, "d1": m + 1, "w23": m + 1, "u4": m + 3, "v4": m + 3, "d2": m + 4, "w56": m + 4,
                    "v7": m + 6 + len(self.b)}[key]
        self.get(key)                                               # KeyError for a key it does not have
        return int(key[2:]) if key[1] == "a" else m + 5 + int(key[2:])

    def moves(self):
        """For each control point of ctrl, the variables that place it (a pinned end: start or end; the point on
        its tangent: its fraction)."""
        has_s, has_e = pins_of(self)
        m, n = len(self.a), len(self.b)
        return ([("start",) if has_s else ("v1",)]
                + [(f"da{k}",) if k == 1 and has_s else (f"da{k}", f"va{k}") for k in range(1, m + 1)]
                + [("d1", "w23"), ("d1", "w23"), ("u4", "v4"), ("d2", "w56"), ("d2", "w56")]
                + [(f"db{k}",) if k == n and has_e else (f"db{k}", f"vb{k}") for k in range(1, n + 1)]
                + [("end",) if has_e else ("v7",)])

    def names(self):
        """For each control point of ctrl its name in a plot (None for the second of a pair)."""
        return (["P1"] + [f"A{k}" for k in range(1, len(self.a) + 1)]
                + [f"P2=P3 (w {self.w23:.2f})", None, "P4", f"P5=P6 (w {self.w56:.2f})", None]
                + [f"B{k}" for k in range(1, len(self.b) + 1)] + ["P7"])

    def rows(self):
        """(key, label) of every variable from the root to the tip, for a panel's rows."""
        def label(k):
            return self.LABELS[k] if k in self.LABELS else f"{k[1].upper()}{k[2:]} {'d' if k[0] == 'd' else 'value'}"
        return [(k, label(k)) for k in self.keys()]


@dataclass
class FileCurve:
    """A distribution as the parameter file has it (vary N): the cubic spline
    through its rows (r/R, value), root first, the rows' positions taken as
    fractions of the span, so a change of either radius stretches it as any
    curve. No design variables."""
    r: np.ndarray
    v: np.ndarray
    segments = 0
    order = 0

    @staticmethod
    def keys_of(order=0):
        return []

    def keys(self):
        return []

    def get(self, key):
        raise KeyError(f"a distribution as the file has it has no variable {key}")

    def with_keys(self, vals):
        return self

    def key(self):
        return (0, np.asarray(self.r, dtype=float).tobytes(), np.asarray(self.v, dtype=float).tobytes())

    def radii(self, r0, r1):
        """The rows' r/R on the span r0 .. r1."""
        r = np.asarray(self.r, dtype=float)
        return r0 + (r - r[0]) / (r[-1] - r[0]) * (r1 - r0)

    def ctrl(self, r0, r1):
        """The rows (r/R, value) on the span r0 .. r1."""
        return np.column_stack((self.radii(r0, r1), self.v))

    def weights(self):
        return np.ones(len(self.r))

    def scaled(self, f):
        """The curve with its values times f."""
        return FileCurve(np.array(self.r, dtype=float), np.asarray(self.v, dtype=float) * f)

    def prop(self, r0, r1):
        """The spline as a function of r/R on the span r0 .. r1 (linear beyond it); on the file's own span the
        same function as BladeParams.spline."""
        return _extended(CubicSpline(self.radii(r0, r1), np.asarray(self.v, dtype=float)), r0, r1)


CURVE_TYPES = {1: BladeCurve, 2: TwoSegmentCurve}


def curve_at(curve, r0, r1, r):
    """A curve's values at the r/R in r (clipped to [r0, r1]), any array shape:
    each segment is solved for the parameter where it passes r (a FileCurve:
    its spline; a pinned end: the original beyond it)."""
    r = np.clip(np.asarray(r, dtype=float), r0, r1)
    if curve.segments == 0:
        return np.asarray(curve.prop(r0, r1)(r), dtype=float).reshape(r.shape)
    flat = r.ravel()
    out = np.empty(flat.size)
    left = np.ones(flat.size, dtype=bool)
    if any(pins_of(curve)):                          # the original below start and above end
        rs, re = curve.span(r0, r1)
        orig = (flat < rs) if curve.start is not None else np.zeros(flat.size, dtype=bool)
        if curve.end is not None:
            orig |= flat > re
        if orig.any():
            out[orig] = np.asarray(curve.orig.prop(r0, r1)(flat[orig]), dtype=float)
        left &= ~orig
    segs = curve.beziers(r0, r1)
    for i, b in enumerate(segs):
        m = left if i == len(segs) - 1 else left & (flat <= b.ctrl[-1, 0])
        if m.any():
            out[m] = b.at(np.clip(flat[m], b.ctrl[0, 0], b.ctrl[-1, 0]))[:, 1]
        left &= ~m
    return out.reshape(r.shape)


def _pinned_prop(curve, r0, r1, samples):
    """The property function of a curve with pinned ends: the original's own spline (FileCurve.prop, continued
    linearly beyond the blade) below start and above end, between them the cubic spline through the curve's
    samples at N_SAMPLES evenly spaced r/R from P1 to P7 (continued linearly beyond an end that is not
    pinned); any array shape."""
    rs, re = curve.span(r0, r1)
    orig = curve.orig.prop(r0, r1)
    if not re > rs:                                  # pinned ends that cross: the original everywhere
        return orig
    bez = _extended(CubicSpline(np.linspace(rs, re, N_SAMPLES), samples), rs, re)
    has_s, has_e = pins_of(curve)

    def fn(r):
        a = np.asarray(r, dtype=float)
        if a.size == 1:                              # single values by the million (BladeSurface, the grids)
            x = float(a.reshape(-1)[0])
            v = float(orig(x) if (has_s and x < rs) or (has_e and x > re) else bez(x))
            return np.full(a.shape, v) if a.ndim else np.float64(v)
        out = np.asarray(bez(a), dtype=float)
        lo = (a < rs) if has_s else np.zeros(a.shape, dtype=bool)
        hi = (a > re) if has_e else np.zeros(a.shape, dtype=bool)
        return np.where(lo | hi, orig(a), out) if np.any(lo | hi) else out
    return fn


@dataclass
class BladeDesign:
    """A blade: its radius R and hub radius (m), the hub height (m, the CAD's
    hub), and one curve per distribution over r/R from the root (r0 = hub
    radius / R) to r1 (the tip). Positions along the curves are fractions of the
    span, so a change of either radius stretches them over the new span. A
    conic hub (prop_hub.py) has its base and top radii and base x (m) too; the
    hub radius is then the blade's root radius, where the table starts. A
    cylinder's hub_x is the x of its upstream end when it is not centred on
    x = 0 (None: centred)."""
    radius: float
    hub_radius: float
    hub_height: float
    r1: float
    curves: dict
    hub_base: float = None
    hub_top: float = None
    hub_x: float = None

    @property
    def r0(self):
        return self.hub_radius / self.radius

    @property
    def hub_cone(self):
        return self.hub_top is not None

    @property
    def hub_shape(self):
        return "cone" if self.hub_cone else "cylinder"

    @property
    def hub_front(self):
        """x of the hub's upstream end, its base plane (m): hub_x, else the cylinder centred on x = 0."""
        return -0.5 * float(self.hub_height) if self.hub_x is None else float(self.hub_x)

    @property
    def hub(self):
        """The hub's profile (prop_hub.HubProfile, m): the cylinder of the hub radius from hub_front (centred at
        x = 0 unless placed otherwise), or the cone."""
        if self.hub_cone:
            return HubProfile(self.hub_base, self.hub_top, self.hub_height, self.hub_x)
        return HubProfile(self.hub_radius, None, self.hub_height, self.hub_front)

    def hub_slots(self):
        """The global slots this design has: GLOBAL_SLOTS, and HUB_SLOTS with a conic hub."""
        return GLOBAL_SLOTS + (HUB_SLOTS if self.hub_cone else ())

    def with_hub(self, shape, base=None, top=None, x=None):
        """The same blade with its hub as a cylinder (centred on x = 0), or a cone of the base and top radii and
        base x given (defaults: the hub radius, half of it, the base plane where the hub's is now)."""
        d = self.copy()
        if shape == "cylinder":
            d.hub_base = d.hub_top = d.hub_x = None
        elif shape == "cone":
            d.hub_base = float(self.hub_radius if base is None else base)
            d.hub_top = float(0.5 * d.hub_base if top is None else top)
            d.hub_x = float(self.hub_front if x is None else x)
            d.hub                                                     # refused if impossible
        else:
            raise ValueError(f"a hub is a cylinder or a cone, not '{shape}'")
        return d

    @property
    def diameter(self):
        return 2.0 * self.radius

    def copy(self):
        return copy.deepcopy(self)

    def ctrl(self, name):
        """The control points (r/R, value), root first."""
        return self.curves[name].ctrl(self.r0, self.r1)

    def at(self, name, r):
        """Curve `name` at the r/R in r (clipped to the blade)."""
        return curve_at(self.curves[name], self.r0, self.r1, r)

    def prop(self, name):
        """The distribution as a function of r/R (any array shape), as para.py and
        BladeSurface take them: a cubic spline through the curve at N_SAMPLES
        evenly spaced r/R, continued linearly beyond the root and the tip."""
        cu = self.curves[name]
        key = (self.r0, self.r1, cu.key())
        fn = _PROPS.get(key)
        if fn is None:
            if cu.segments == 0:                    # as the file has it: its own spline
                fn = cu.prop(self.r0, self.r1)
            elif any(pins_of(cu)):                  # the original beyond a pinned end, its own spline there
                fn = _pinned_prop(cu, self.r0, self.r1, self.at(name, np.linspace(*cu.span(self.r0, self.r1),
                                                                                      N_SAMPLES)))
            else:
                rr = np.linspace(self.r0, self.r1, N_SAMPLES)
                fn = _extended(CubicSpline(rr, self.at(name, rr)), self.r0, self.r1)
            if len(_PROPS) > 200:
                _PROPS.clear()
            _PROPS[key] = fn
        return fn

    def props(self):
        """MaxCamber, Pitch, ChordLength, MaxThickness, SkewAngle, Rake: the
        property functions of x_blade_new / para.py, in that order."""
        return tuple(self.prop(c) for c in ("camber", "pitch", "chord", "thickness", "skew", "rake"))

    def values(self, r):
        """{curve: values at the r/R in r}."""
        r = np.atleast_1d(np.asarray(r, dtype=float))
        return {c: self.at(c, r) for c in CURVES}


def _held_values(x, r0, r1, n, held, tangents=(True, True)):
    """{index: value} of the control values a curve's pinned ends fix, for control points at the r/R x (P1 at r0,
    the last at r1, n values in all, the point on each tangent next to its end): held = (at start, at end), each
    None or the original's (value, slope) there; tangents: is the point on that end's tangent there (else the
    end's value alone: a 2-segment curve's first search, before its points are added)."""
    out = {}
    hs, he = held or (None, None)
    if hs is not None:
        out[0] = hs[0]
        if tangents[0]:
            out[1] = hs[0] + hs[1] * (x[1] - r0)
    if he is not None:
        out[n - 1] = he[0]
        if tangents[1]:
            out[n - 2] = he[0] + he[1] * (x[-2] - r1)
    return out


def _fit_positions(r, v, r0, r1, order, u_starts, held=None):
    """Least-squares control values for each start's positions, then the
    positions themselves by least squares (bounded fractions d); the best.
    held: the values pinned ends fix (_held_values); the points on their
    tangents then keep PIN_GAP of their stretch from the ends."""
    def solve(d):
        pos = r0 + positions_from_fractions(d) * (r1 - r0)
        vals, res = fit_values(pos, r, v, pinned=_held_values(pos, r0, r1, order + 1, held) if held else None)
        return vals, res
    bounds = D_BOUNDS
    if held and order > 1:                       # the points on the tangents not on top of their ends
        lo, hi = np.full(order - 1, D_BOUNDS[0]), np.full(order - 1, D_BOUNDS[1])
        if held[0] is not None:
            lo[0] = PIN_GAP
        if held[1] is not None:
            hi[-1] = 1.0 - PIN_GAP
        bounds = (lo, hi)
    best = None
    for u0 in u_starts:
        d0 = np.clip(fractions_from_positions(u0), bounds[0], bounds[1])
        if order > 1:
            sol = least_squares(lambda d: solve(d)[1], d0, bounds=bounds, xtol=1e-12, ftol=1e-12,
                                gtol=1e-12, max_nfev=200 * order)
            d0 = np.clip(sol.x, np.asarray(bounds[0]) + 1e-9, np.asarray(bounds[1]) - 1e-9)   # u -> d round-off
                                                                                               # stays inside
        vals, res = solve(d0)
        sse = float(np.sum(res ** 2))
        if best is None or sse < best[0]:
            best = (sse, positions_from_fractions(d0), vals, res)
    return best[1], best[2], best[3]


def fit_curve(r, v, r0, r1, order, held=None):
    """A 1-segment curve of the given order through the data (r, v): positions
    and values by least squares, from four starts (evenly spaced, clustered at
    both ends, at the tip, at the root). held = (at r0, at r1), each None or a
    (value, slope) the curve takes there: C0 that value and C1 on that
    tangent (Cm and C(m-1) at r1). Returns (curve, residuals at the data)."""
    order = int(order)
    if order < 1:
        raise ValueError("a curve needs at least 2 control points")
    k = np.arange(order + 1) / order
    starts = [k, 0.5 * (1.0 - np.cos(np.pi * k)), np.sin(0.5 * np.pi * k), 1.0 - np.cos(0.5 * np.pi * k)]
    u, vals, res = _fit_positions(np.asarray(r, dtype=float), np.asarray(v, dtype=float), r0, r1, order, starts,
                                  held if held and any(h is not None for h in held) else None)
    return BladeCurve(u, vals), res


def _two_segment_basis(r, r0, r1, u4, d1, d2, w23, w56, da=(), db=()):
    """The matrix A with v(r_i) = A[i] @ (v1, v4, v7) for the 2-segment form; with points added to its segments
    at the position fractions da and db, A[i] @ (v1, va_1 .., v4, vb_1 .., v7), TwoSegmentCurve.v's order."""
    m, n = len(da), len(db)
    cu = TwoSegmentCurve(0.0, d1, w23, u4, 0.0, d2, w56, 0.0, tuple((d, 0.0) for d in da),
                         tuple((d, 0.0) for d in db))
    x, w = cu.ctrl(r0, r1)[:, 0], cu.weights()
    a = np.zeros((len(r), 3 + m + n))
    left = r <= x[m + 3]                                            # up to P4
    if left.any():
        b = law_basis(x[:m + 4], r[left], w[:m + 4])                # P1, A1 .. Am, P2, P3, P4
        a[left, :m + 1], a[left, m + 1] = b[:, :m + 1], b[:, m + 1:].sum(axis=1)
    if (~left).any():
        b = law_basis(x[m + 3:], r[~left], w[m + 3:])               # P4, P5, P6, B1 .. Bn, P7
        a[~left, m + 1], a[~left, m + 2:] = b[:, :3].sum(axis=1), b[:, 3:]
    return a


def _even_fractions(k):
    """The fractions d that place k added points evenly along their stretch: 1/(k + 1), 1/k, .., 1/2."""
    return [1.0 / (k + 1 - i) for i in range(k)]


def _lstsq_held(a, v, held):
    """The values x of least |a x - v| with x[k] = held[k] for the keys of held: (x, a x - v)."""
    if not held:
        x = np.linalg.lstsq(a, v, rcond=None)[0]
        return x, a @ x - v
    x = np.zeros(a.shape[1])
    fixed = sorted(held)
    free = [k for k in range(a.shape[1]) if k not in held]
    for k in fixed:
        x[k] = held[k]
    if free:
        x[free] = np.linalg.lstsq(a[:, free], v - a[:, fixed] @ x[fixed], rcond=None)[0]
    return x, a @ x - v


def fit_two_segment(r, v, r0, r1, added=(0, 0), held=None):
    """A 2-segment curve through the data (r, v): u4, d1, d2 and the weights by
    bounded least squares from four starts (P4 at the data's largest departure
    from the line through its ends or at mid-span; weights 0.4 or 1), the values
    v1, v4, v7 by linear least squares at every step. added = (m, n): with m
    and n control points added to its segments (TwoSegmentCurve.a, .b), their
    position fractions searched with the others, from the fits with none added
    and the points placed evenly, and their values found with the others'.
    held = (at r0, at r1), each None or a (value, slope) the curve takes
    there: P1 that value and A1 on that tangent (P7 and the last B at r1;
    their segments need the point added). Returns (curve, residuals at the
    data)."""
    r, v = np.asarray(r, dtype=float), np.asarray(v, dtype=float)
    m, n = (int(q) for q in added)
    held = held if held and any(h is not None for h in held) else None
    if held and ((held[0] is not None and not m) or (held[1] is not None and not n)):
        raise ValueError("a pinned end needs a point added to its segment (the point on the original's tangent)")
    lo = [SEG_U_BOUNDS[0], SEG_D_BOUNDS[0], SEG_D_BOUNDS[0], SEG_W_BOUNDS[0], SEG_W_BOUNDS[0]]
    hi = [SEG_U_BOUNDS[1], SEG_D_BOUNDS[1], SEG_D_BOUNDS[1], SEG_W_BOUNDS[1], SEG_W_BOUNDS[1]]

    def solve(p):
        da, db = p[5:5 + m], p[5 + m:]
        a = _two_segment_basis(r, r0, r1, *p[:5], da, db)
        fix = None
        if held:                                 # the first search, with no point added yet: the ends' values
            cu = TwoSegmentCurve(0.0, p[1], p[3], p[0], 0.0, p[2], p[4], 0.0, tuple((d, 0.0) for d in da),
                                 tuple((d, 0.0) for d in db))
            fix = _held_values(cu.ctrl(r0, r1)[:, 0], r0, r1, 3 + len(da) + len(db), held, (len(da) > 0, len(db) > 0))
        return _lstsq_held(a, v, fix)
    i = int(np.argmax(np.abs(v - np.interp(r, [r[0], r[-1]], [v[0], v[-1]]))))
    u_ext = float(np.clip((r[i] - r0) / (r1 - r0), 0.05, 0.95))
    found = []
    for u0 in sorted({round(u_ext, 3), 0.5}):
        for w0 in (0.4, 1.0):
            sol = least_squares(lambda p: solve(p)[1], [u0, 0.5, 0.5, w0, w0], bounds=(lo, hi),
                                xtol=1e-8, ftol=1e-8, gtol=1e-8, max_nfev=300)
            vals, res = solve(sol.x)
            found.append((float(res @ res), sol.x, vals, res))
    best = min(found, key=lambda q: q[0])
    if m or n:                                   # the same search with the added points, from the two best fits
        starts = []                              # without them that differ (a budget of steps: a second or two)
        for q in sorted(found, key=lambda q: q[0]):
            if len(starts) < 2 and all(np.abs(q[1] - s).max() > 1e-3 for s in starts):
                starts.append(q[1])
        lo, hi = lo + [D_BOUNDS[0]] * (m + n), hi + [D_BOUNDS[1]] * (m + n)
        if held and held[0] is not None:         # the points on the tangents not on top of their ends
            lo[5] = PIN_GAP
        if held and held[1] is not None:
            hi[-1] = 1.0 - PIN_GAP
        d0 = _even_fractions(m) + _even_fractions(n)
        best = None
        for p0 in starts:
            sol = least_squares(lambda p: solve(p)[1], list(np.clip(p0, lo[:5], hi[:5])) + d0, bounds=(lo, hi),
                                xtol=1e-8, ftol=1e-8, gtol=1e-8, max_nfev=max(30, 480 // (6 + m + n)))
            vals, res = solve(sol.x)
            sse = float(res @ res)
            if best is None or sse < best[0]:
                best = (sse, sol.x, vals, res)
    _, p, vals, res = best
    u4, d1, d2, w23, w56 = (float(q) for q in p[:5])
    cu = TwoSegmentCurve(0.0, d1, w23, u4, 0.0, d2, w56, 0.0, tuple((float(d), 0.0) for d in p[5:5 + m]),
                         tuple((float(d), 0.0) for d in p[5 + m:]))
    return cu.with_values(vals), res


def fit_form(r, v, r0, r1, segments, order=DEFAULT_ORDER, held=None):
    """fit_two_segment (segments 2; order a pair, the two segments' orders: with control points added to them,
    added_points), fit_curve of the order (segments 1), or the data as it is (segments 0: a FileCurve through
    it). held: the values and slopes the curve takes at r0 and r1 (pinned ends; fit_pinned)."""
    if int(segments) == 0:
        return FileCurve(np.array(r, dtype=float), np.array(v, dtype=float)), np.zeros(len(r))
    if int(segments) == 2:
        return fit_two_segment(r, v, r0, r1, added_points(order), held)
    if int(segments) != 1:
        raise ValueError("a curve has 1 or 2 segments")
    return fit_curve(r, v, r0, r1, order, held)


def pinned_order(segments, order, start, end):
    """The order a curve of the form needs for its pinned ends: 2 segments a point added to each segment with a
    pinned end (the point on the original's tangent); 1 segment 3 control points with one end pinned, 4 with
    both. Unchanged when it has them."""
    if int(segments) == 2:
        m, n = added_points(order)
        return two_segment_order(max(m, 1) if start is not None else m, max(n, 1) if end is not None else n)
    if int(segments) == 1:
        return max(int(order), 1 + int(start is not None) + int(end is not None))
    return order


def fit_pinned(r, v, r0, r1, segments, order, orig, start=None, end=None):
    """A curve of the form (segments 1 or 2, order) with pinned ends through the data (r, v) on the span r0 ..
    r1: P1 (C0) on the original orig (a FileCurve, rows on its own span, carried onto r0 .. r1 as FileCurve
    does) at its r/R start, the curve leaving it along its tangent there; P7 (Cm) the same at end; the
    original beyond them. The data between the two ends are fitted (the order raised as pinned_order needs:
    a point added to a pinned end's segment, one more control point per pinned end). No end pinned: fit_form.
    Returns (curve, residuals at the data)."""
    r, v = np.asarray(r, dtype=float), np.asarray(v, dtype=float)
    if start is None and end is None:
        return fit_form(r, v, r0, r1, segments, order)
    if orig is None:
        raise ValueError("a pinned end needs the original it follows")
    order = pinned_order(segments, order, start, end)
    tmpl = BladeCurve(np.zeros(2), np.zeros(2), start, end, orig)
    tmpl.start, tmpl.end = _pin_ends(tmpl, start is not None, end is not None)
    rs, re = _pin_span(tmpl, r0, r1)
    if not re > rs:
        raise ValueError(f"the pinned start (r/R {tmpl.start:g}) must lie below the pinned end (r/R {tmpl.end:g})")
    cs = CubicSpline(orig.radii(r0, r1), np.asarray(orig.v, dtype=float))
    held = tuple(None if x is None else (float(cs(q)), float(cs(q, 1)))
                 for x, q in ((tmpl.start, rs), (tmpl.end, re)))
    inside = (r >= rs - 1e-12) & (r <= re + 1e-12)
    if inside.sum() < 2:
        raise ValueError(f"no data between the pinned ends (r/R {rs:.4g} .. {re:.4g}) to fit")
    cu, _ = fit_form(r[inside], v[inside], rs, re, segments, order, held)
    cu = dataclasses.replace(cu, start=tmpl.start, end=tmpl.end, orig=orig).pinned()
    return cu, curve_at(cu, r0, r1, r) - v


def fit_design(params, orders=None, segments=None):
    """The file's blade as a design: radius D/2, hub radius root r/R x R, the
    hub height of the file (default HUB_HEIGHT), and each distribution's rows
    from the root to the tip fitted by a curve of segments[name] segments
    (default DEFAULT_SEGMENTS; 1 segment of orders[name], default DEFAULT_ORDER;
    2 segments with orders[name] a pair: its segments' orders, control points
    added to them; 0: as the file has it, a FileCurve). A file with vary lines: the
    distributions flagged N as the file has them, those flagged Y fitted (1 or
    2 segments). Returns (design, {curve: residuals at the rows})."""
    orders, segments = dict(orders or {}), dict(segments or {})
    r, vals = params.rows()
    curves, res = {}, {}
    for c in CURVES:
        seg = int(segments.get(c, DEFAULT_SEGMENTS))
        if params.vary is not None:
            seg = (seg if seg in (1, 2) else DEFAULT_SEGMENTS) if params.vary[c].on else 0
        curves[c], res[c] = fit_form(r, vals[c], r[0], r[-1], seg, form_order(seg, orders.get(c)) if seg else None)
    radius = 0.5 * params.diameter
    hub_h = HUB_HEIGHT if params.hub_height is None else params.hub_height
    return BladeDesign(radius, float(r[0]) * radius, float(hub_h), float(r[-1]), curves,
                       params.hub_base, params.hub_top, params.hub_x), res


KEEP = "keep"                     # refit_curve, refit_to_file: the curve's own pinned ends


def _pins_given(cur, pins):
    """(start, end, orig) of a refit: the curve's own (KEEP), none (None) or those given."""
    if pins is None:
        return None, None, None
    if isinstance(pins, str) and pins == KEEP:
        return getattr(cur, "start", None), getattr(cur, "end", None), getattr(cur, "orig", None)
    start, end, orig = pins
    return start, end, orig


def refit_curve(design, name, order=None, segments=None, n_samples=None, pins=KEEP):
    """The design with curve `name` fitted again to its present shape: in
    another form (segments 1 or 2) or at another order (1 segment: its order;
    2 segments: a pair, its segments' orders with control points added to
    them, added_points; default: the curve's own while its form stays, else
    DEFAULT_ORDER, which for 2 segments is the form's own points). pins: the
    pinned ends, (start, end, orig) as fit_pinned takes them, the curve's own
    (KEEP, the default) or none (None); the order raised as they need it."""
    cur = design.curves[name]
    seg = cur.segments if segments is None else int(segments)
    if seg == 0:
        raise ValueError("the file's own distribution comes from the parameter file: refit_to_file")
    if order is None:
        order = cur.order if cur.segments == seg else DEFAULT_ORDER
    start, end, orig = _pins_given(cur, pins)
    out = design.copy()
    if start is None and end is None:
        n = n_samples or (121 if seg == 2 else 401)
        rr = np.linspace(design.r0, design.r1, n)
        out.curves[name], _ = fit_form(rr, design.at(name, rr), design.r0, design.r1, seg, order)
        return out
    rr = _pinned_samples(orig, start, end, design.r0, design.r1, n_samples or (121 if seg == 2 else 401))
    out.curves[name], _ = fit_pinned(rr, design.at(name, rr), design.r0, design.r1, seg, order, orig, start, end)
    return out


def _pinned_samples(orig, start, end, r0, r1, n):
    """n evenly spaced r/R from a pinned start to a pinned end (the span's ends where not pinned) on r0 .. r1."""
    tmpl = BladeCurve(np.zeros(2), np.zeros(2), start, end, orig)
    tmpl.start, tmpl.end = _pin_ends(tmpl, start is not None, end is not None)
    rs, re = _pin_span(tmpl, r0, r1)
    return np.linspace(rs, re, n) if re > rs else np.array([r0, r1])


def refit_to_file(params, design, name, segments, order=DEFAULT_ORDER, pins=KEEP):
    """The design with curve `name` fitted again to the parameter file's rows,
    as segments (1: of the order) segments, or as the file has it (segments
    0); the file's span mapped onto the design's (fractions of the span, as a
    change of the radii does). pins: the pinned ends (refit_curve; none for
    segments 0): the curve then fitted to the file's spline between them,
    evenly sampled (121 points for 2 segments, 401 for 1)."""
    r, vals = params.rows()
    rd = design.r0 + (r - r[0]) / (r[-1] - r[0]) * (design.r1 - design.r0)
    out = design.copy()
    start, end, orig = _pins_given(design.curves[name], pins) if int(segments) else (None, None, None)
    if start is None and end is None:
        out.curves[name], _ = fit_form(rd, vals[name], design.r0, design.r1, segments, order)
        return out
    rr = _pinned_samples(orig, start, end, design.r0, design.r1, 121 if int(segments) == 2 else 401)
    vv = CubicSpline(rd, vals[name])(rr)
    out.curves[name], _ = fit_pinned(rr, vv, design.r0, design.r1, segments, order, orig, start, end)
    return out


def fit_report(params, design):
    """{curve: (largest |design - file| at the rows, the same over the file's range)}."""
    r, vals = params.rows()
    got = design.values(r)
    out = {}
    for c in CURVES:
        e = float(np.abs(got[c] - vals[c]).max())
        out[c] = (e, e / max(float(np.ptp(vals[c])), 1e-300))
    return out


# --------------------------------------------------------------------------
# The design space
# --------------------------------------------------------------------------

def default_bounds(params, design):
    """Bounds by group: "d" (1-segment position fractions, and those of the
    points added to a 2-segment curve) D_BOUNDS, "seg.d"
    (2-segment d1, d2) SEG_D_BOUNDS, "seg.u" (P4's position) SEG_U_BOUNDS,
    "seg.w" (the weights) from SEG_W_BOUNDS[0] to 2, or 1.5 times the largest
    fitted weight; each curve's values from the lowest to the highest of its
    rows and control values, half that range again on either side (rounded
    outward), for chord, thickness and pitch not below 0 unless a fitted control
    value is; the blade radius 75 % to 125 %, the hub radius 50 % to 150 % and
    the hub height 50 % to 200 % of the design's (to the mm); a conic hub's
    base and top radii 50 % to 150 %, its base x half the hub height either
    way."""
    b = {"d": D_BOUNDS, "seg.d": SEG_D_BOUNDS, "seg.u": SEG_U_BOUNDS}
    w = [x for c in CURVES if design.curves[c].segments == 2 for x in (design.curves[c].w23, design.curves[c].w56)]
    b["seg.w"] = (SEG_W_BOUNDS[0], float(max([2.0] + [np.ceil(15.0 * x) / 10.0 for x in w])))
    _, vals = params.rows()
    for c in CURVES:
        allv = np.concatenate((vals[c], design.curves[c].v))
        lo, hi = float(allv.min()), float(allv.max())
        span = max(hi - lo, 1e-3 * max(abs(lo), abs(hi), 1e-6))
        lo, hi = lo - 0.5 * span, hi + 0.5 * span
        places = int(1 - np.floor(np.log10(span)))
        lo, hi = round(np.floor(lo * 10.0 ** places) / 10.0 ** places, places), \
            round(np.ceil(hi * 10.0 ** places) / 10.0 ** places, places)
        if c in ("chord", "thickness", "pitch"):                # positive, unless the fit put a control value below 0
            vmin = float(design.curves[c].v.min())
            lo = min(max(lo, 0.0), round(np.floor(vmin * 10.0 ** places) / 10.0 ** places, places))
        b[c] = (float(lo), float(hi))
    for g, (f0, f1) in (("radius", (0.75, 1.25)), ("hub_radius", (0.5, 1.5)), ("hub_height", (0.5, 2.0)),
                        ("hub_base", (0.5, 1.5)), ("hub_top", (0.5, 1.5))):
        if getattr(design, g) is None:
            continue
        x = float(getattr(design, g))
        b[g] = (float(np.floor(f0 * x * 1000.0) / 1000.0), float(np.ceil(f1 * x * 1000.0) / 1000.0))
    if design.hub_cone:
        x, h = float(design.hub_x), 0.5 * float(design.hub_height)
        b["hub_x"] = (float(np.floor((x - h) * 1000.0) / 1000.0), float(np.ceil((x + h) * 1000.0) / 1000.0))
    for c in CURVES:                                            # pinned ends: start in the inner half of the
        cu = design.curves[c]                                   # original's span, end in the outer half
        if not any(pins_of(cu)):
            continue
        o0, o1 = float(cu.orig.r[0]), float(cu.orig.r[-1])
        mid = round(o0 + 0.5 * (o1 - o0), 4)
        near = (f"{c}.da1", f"{c}.db{len(cu.b)}") if cu.segments == 2 else (f"{c}.d1", f"{c}.d{cu.order - 1}")
        if cu.start is not None:                                # and the points on their tangents PIN_GAP of
            b[f"{c}.start"] = (o0, max(mid, float(cu.start)))   # their stretch away from them at least
            b[near[0]] = (PIN_GAP, D_BOUNDS[1])
        if cu.end is not None:
            b[f"{c}.end"] = (min(mid, float(cu.end)), o1)
            b[near[1]] = (D_BOUNDS[0], 1.0 - PIN_GAP)
    return b


class BladeSpace(REL.SpaceRelations):
    """A flat design vector for an optimiser, and the BladeDesign it stands for.

    The slots: the globals radius, hub_radius, hub_height (m), with a conic
    hub hub_base, hub_top, hub_x (m), then curve by
    curve (CURVES order) its own: 1 segment d1 .. d(m-1) (the fractions that
    place the inner control points), v0 (root) .. vm (tip); 2 segments v1, d1,
    w23, u4, v4, d2, w56, v7, and for each control point added to a segment
    its fraction and its value, da1, va1 .. after v1 and db1, vb1 .. before v7
    (TwoSegmentCurve.keys_of); a distribution as the file has it (FileCurve)
    none; a curve with pinned ends start and end (r/R on the original, where
    it leaves and rejoins it) in the place of the values that follow the
    original. Names "radius", "pitch.d1", "pitch.v0", ... The curves' forms
    (segments, order; 0 the file's; a 2-segment curve with points added: the
    pair of its segments' orders; pinned ends and their original) are the
    design's.

    bounds   overrides of default_bounds by group ("d", "seg.d", "seg.u",
             "seg.w"), curve ("pitch": its values; "pitch.d", "pitch.u",
             "pitch.w": its fractions, P4 position, weights) or slot
             ("pitch.v3", "radius"); a slot beats its curve, a curve its group
    fixed    {slot: value} of the held slots (not in the vector); with free
             given instead (curve names and globals), every other slot is held
             at the design's value
    hub_extends  which end of the hub moves when hub_height changes (the
             setting, hub_extends_of(); None: the hub's own): the hub keeps the
             point of the axis that design gives it at that end (the base
             plane, the tip or the middle), unless the cone's hub_x is a free
             slot, which the vector then sets
    Dependent variables (xgeom_relations.SpaceRelations): set_relations
    (relations, dependent bounds), relations, dependent_bounds, violations(x),
    project(x). A free slot with a dependent bound is in the vector as its
    fraction between its bounds (factors; its row of bounds 0 .. 1): to_design
    places it, to_vector gives it back. A slot defined with '=' leaves the
    vector (full_vector works it out).
    """

    def __init__(self, params, design, bounds=None, fixed=None, free=None, hub_extends=None):
        self.params = params
        self.r1 = float(design.r1)
        self.hub_extends = hub_extends_of(design, hub_extends)
        self._hub_share = EXTEND_SHARE[self.hub_extends]
        self._hub_kept = design.hub_front + self._hub_share * float(design.hub_height)    # the point the hub keeps
        self.forms = {c: (design.curves[c].segments, design.curves[c].order) for c in CURVES}
        self.file_curves = {c: design.curves[c] for c in CURVES if design.curves[c].segments == 0}
        self.templates = {c: design.curves[c] for c in CURVES}     # each curve's form: orders, pinned ends, original
        b = {**default_bounds(params, design), **(bounds or {})}
        self._slots = [(None, g) for g in design.hub_slots()]
        for c in CURVES:
            self._slots += [(c, k) for k in design.curves[c].keys()]
        self.all_names = [k if c is None else f"{c}.{k}" for c, k in self._slots]
        self.all_bounds = np.array([self._bound(b, n, sl) for n, sl in zip(self.all_names, self._slots)], dtype=float)
        if fixed is None and free is not None:
            vals = self.values(design)
            fixed = {n: vals[n] for n, (c, k) in zip(self.all_names, self._slots) if (c or k) not in free}
        self.fixed = {str(n): float(v) for n, v in (fixed or {}).items()}
        unknown = sorted(set(self.fixed) - set(self.all_names))
        if unknown:
            raise ValueError(f"fixed slots that this space does not have: {unknown}")
        self._free = np.array([i for i, n in enumerate(self.all_names) if n not in self.fixed], dtype=int)
        self.names = [self.all_names[i] for i in self._free]
        self.bounds = self.all_bounds[self._free].reshape(-1, 2)

    def _bound(self, b, name, slot):
        c, k = slot
        if name in b:
            return b[name]
        if c is None:
            return b[k]
        if k[0] == "v":
            return b[c]
        if self.forms[c][0] == 1 or k[:2] in ("da", "db"):        # 1 segment's fractions; those of the points
            return b.get(f"{c}.d", b["d"])                         # added to a 2-segment curve
        return b.get(f"{c}.{k[0]}", b[f"seg.{k[0]}"])

    def __len__(self):
        return len(self.names)

    def to_design(self, x):
        return self._design_of(self.full_vector(x))

    def design_of(self, values):
        """The BladeDesign of {slot name: value} for every slot."""
        return self._design_of(np.array([float(values[n]) for n in self.all_names]))

    def _design_of(self, full):
        vals = dict(zip(self.all_names, (float(x) for x in full)))
        curves = {}
        for c in CURVES:
            seg, order = self.forms[c]
            if seg == 0:
                curves[c] = self.file_curves[c]
                continue
            tmpl = self.templates[c]
            curves[c] = tmpl.with_keys({k: vals[f"{c}.{k}"] for k in tmpl.keys()})
        height = vals["hub_height"]
        if "hub_x" in vals and "hub_x" not in self.fixed:     # the cone's base x a variable: as given
            x = vals["hub_x"]
        else:                                                 # the hub keeps its point: hub_extends' end moves
            x = self._hub_kept - self._hub_share * height
            if "hub_x" not in vals and abs(x + 0.5 * height) <= 1e-12 * max(1.0, abs(height)):
                x = None                                      # a cylinder centred on x = 0, as before
        return BladeDesign(vals["radius"], vals["hub_radius"], height, self.r1, curves,
                           vals.get("hub_base"), vals.get("hub_top"), x)

    def values(self, design):
        """{slot name: value} of a design, every slot."""
        return {name: float(getattr(design, k)) if c is None else design.curves[c].get(k)
                for (c, k), name in zip(self._slots, self.all_names)}

    def to_dict(self, design):
        vals = self.values(design)
        return {"forms": {c: f[0] for c, f in self.forms.items()}, "orders": {c: f[1] for c, f in self.forms.items()},
                "r1": self.r1, "hub_extends": self.hub_extends, "slots": self.slot_records(vals),
                "vector": self.vector_record(vals)}

    @classmethod
    def from_dict(cls, params, rec):
        """(space, design) from to_dict's output. A record from before the
        globals and the 2-segment form (no "forms", "r0" for the root): every
        curve 1 segment, the globals held at the file's (root r/R the record's).
        A curve of form 0 is the parameter file's (read again)."""
        slots = rec["slots"]
        forms = rec.get("forms", {})
        radius = 0.5 * params.diameter
        hub_h = HUB_HEIGHT if params.hub_height is None else params.hub_height

        def template(c):
            if int(forms.get(c, 1)) == 0:
                r, v = params.rows()
                return FileCurve(r, v[c])
            if int(forms.get(c, 1)) == 2:
                m, k = added_points(rec.get("orders", {}).get(c, 3))
                return TwoSegmentCurve(0.0, 0.5, 1.0, 0.5, 0.0, 0.5, 1.0, 0.0, ((0.5, 0.0),) * m, ((0.5, 0.0),) * k)
            n = int(rec["orders"][c])
            return BladeCurve(np.linspace(0.0, 1.0, n + 1), np.zeros(n + 1))
        vals = {q["name"]: q["value"] for q in slots}
        hub = [vals.get(g, getattr(params, g)) for g in HUB_SLOTS]          # a conic hub: the slots, else the file's
        tmpl = BladeDesign(radius, float(rec.get("r0", params.root_r)) * radius, float(vals.get("hub_height", hub_h)),
                           float(rec.get("r1", 1.0)), {c: template(c) for c in CURVES},
                           *(hub if all(v is not None for v in hub) else (None, None, params.hub_x)))
        bounds = {q["name"]: (q["lo"], q["hi"]) for q in slots}
        fixed = {q["name"]: q["value"] for q in slots if not q["free"]}
        for g in tmpl.hub_slots():
            if g not in vals:
                vals[g] = fixed[g] = float(getattr(tmpl, g))
        space = cls(params, tmpl, bounds, fixed, hub_extends=rec.get("hub_extends"))
        space.set_slot_relations(slots)
        return space, space.design_of(vals)


def file_space(params, design, free=None):
    """The design space as the parameter file sets it up: the parameters flagged Y free, within their ranges
    where the file gives them (default_bounds otherwise); free (names) when the file has no vary line."""
    names = vary_free(params)
    return BladeSpace(params, design, bounds=vary_bounds(params), free=names if names is not None else free)


def outside_bounds(space, design):
    """The slots whose value lies outside their bounds (a range in the file may leave the file's own blade
    outside it)."""
    vals = space.values(design)
    at = space.bounds_of(vals)                       # a dependent bound: where this design puts it
    return [n for n in space.all_names if not at[n][0] <= vals[n] <= at[n][1]]


# --------------------------------------------------------------------------
# The component file (xgeom_files.py)
# --------------------------------------------------------------------------

SETTING_TYPES = {"sections": int, "tip_band": float, "tip_sections": int, "clearance_mm": float, "hub": bool,
                 "part": str, "hub_extends": str}
TABLE_TOL = 1e-6                  # a column of a curve with var lines may differ from the curve by this times
                                  # max(1, the column's range) (the file writes 8 decimals)
GLOBAL_HEAD = {"radius": "diameter_m", "hub_radius": "root_r", "hub_height": "hub_height_m", **HUB_KEYS}


def _component_params(comp):
    """The BladeParams of a blade component: its geometry, its table and its vary lines. section: a section
    table (para.py's, comma-separated) or a coordinate file when such a file is there (relative to the
    component file), else an airfoil by name."""
    g, path = comp.geometry, comp.path
    missing = [k for k in ("diameter_m", "blades", "section") if k not in g]
    if missing:
        raise ValueError(f"{path}: the geometry misses {', '.join(missing)}")
    sec = g["section"]
    full = XF.resolve(sec, os.path.dirname(path))
    table, airfoil = "", None
    if os.path.isfile(full):
        table, airfoil = (sec, None) if XF.is_section_table(full) else ("", full)
    else:
        airfoil = sec
    r = comp.column("r/R")
    try:
        diameter, blades = float(g["diameter_m"]), int(g["blades"])
        root = float(g.get("root_r", r[0]))
        hub_h = float(g["hub_height_m"]) if "hub_height_m" in g else None
    except ValueError as exc:
        raise ValueError(f"{path}: {exc}") from None
    if len(r) < 4 or np.any(np.diff(r) <= 0.0):
        raise ValueError(f"{path}: r/R must rise from row to row, at least 4 rows")
    if not r[0] - ROW_TOL <= root < r[-1] or np.sum(r > root + ROW_TOL) < 3:
        raise ValueError(f"{path}: root_r {root:g} must lie in the table, with 4 rows from it to the tip")
    vary = None
    if comp.vary:
        bad = sorted(set(comp.vary) - set(VARY_NAMES))
        if bad:
            raise ValueError(f"{path}: vary lines for {', '.join(bad)}: not one of {', '.join(VARY_NAMES)}")
        vary = {n: Vary(*comp.vary[n]) if n in comp.vary else Vary(False) for n in VARY_NAMES}
    params = BladeParams(diameter, blades, root, table, r,
                         {c: comp.column(col) for c, col in XF.CURVE_COLUMNS["blade"].items()}, path, hub_h,
                         airfoil, vary, *_hub_values(g, path), g.get("section_tables"))
    if params.section_tables and not os.path.isfile(params.tables_path()):
        raise ValueError(f"{path}: section_tables {params.section_tables}: no such file")
    if params.airfoil:
        try:
            params.section_path()                    # the airfoil exists; its table is made
        except ValueError as exc:
            raise ValueError(f"{path}: section: {exc}") from None
    return params


def _component_curve(comp, c, form, n, r, v, segments=None, orders=None, vary=None):
    """One curve of a component: exactly as its var lines give it, else fitted to (r, v) in its form (no curve
    line: fit_design's choice from segments, orders and the vary lines)."""
    if form is None:
        seg = int((segments or {}).get(c, DEFAULT_SEGMENTS))
        if vary is not None:
            seg = (seg if seg in (1, 2) else DEFAULT_SEGMENTS) if vary[c].on else 0
        order = form_order(seg, (orders or {}).get(c)) if seg else DEFAULT_ORDER
    else:
        seg = XF.SEGMENTS[form]
        order = n - 1 if form == "bezier1" else DEFAULT_ORDER
        if form == "bezier2" and n is not None:                     # points added: the segments' orders
            order = tuple(q - 1 for q in n)
            try:
                added_points(order)
            except ValueError as exc:
                raise ValueError(f"{comp.path}: the {c} curve: {exc}") from None
    has_s, has_e = (seg in (1, 2) and f"{c}.{k}" in comp.vars for k in PIN_KEYS)
    orig = None
    if has_s or has_e:                                          # pinned ends: the original they follow
        if c not in comp.originals:
            raise ValueError(f"{comp.path}: the {c} curve has a pinned end ({c}.{'start' if has_s else 'end'}) but "
                             f"no '# original {c}' lines (its values at the table's rows)")
        ov = np.asarray(comp.originals[c], dtype=float)
        if len(ov) != len(r):
            raise ValueError(f"{comp.path}: the original of {c} has {len(ov)} values for the table's {len(r)} rows")
        orig = FileCurve(np.array(r, dtype=float), ov)
    elif c in comp.originals:
        raise ValueError(f"{comp.path}: '# original {c}' lines, but the {c} curve has no pinned end ({c}.start, "
                         f"{c}.end): delete them, or give it one")
    try:
        keys = CURVE_TYPES[seg].keys_of(order, has_s, has_e) if seg else []
    except ValueError as exc:
        raise ValueError(f"{comp.path}: the {c} curve: {exc}") from None
    given = [k for k in keys if f"{c}.{k}" in comp.vars]
    stray = [q for q in comp.vars if q.startswith(c + ".") and q.split(".", 1)[1] not in keys]
    if stray:
        follow = [q for q in stray if q in _follows(c, seg, order, has_s, has_e)]
        if follow:
            raise ValueError(f"{comp.path}: {', '.join(follow)}: no variables of the {c} curve, whose pinned end "
                             f"fixes them (on the original and its tangent); delete those var lines")
        raise ValueError(f"{comp.path}: {', '.join(stray)}: not variables of a {XF.FORM_OF[seg]} {c} curve"
                         + (f" of {order + 1} points" if seg == 1 else
                            f" of {order[0] + 1} and {order[1] + 1} points" if np.ndim(order) else ""))
    if given and len(given) < len(keys):
        raise ValueError(f"{comp.path}: the {c} curve has var lines for some of its variables only; missing: "
                         + ", ".join(f"{c}.{k}" for k in keys if k not in given))
    if given:
        return CURVE_TYPES[seg].from_keys({k: comp.vars[f"{c}.{k}"].value for k in keys}, order, orig), True
    return fit_form(r, v, r[0], r[-1], seg, order)[0], False


def _follows(c, seg, order, has_s, has_e):
    """The names of the values a curve's pinned ends fix (no variables then)."""
    if seg == 2:
        n = added_points(order)[1]
        keys = (["v1", "va1"] if has_s else []) + (["v7", f"vb{n}"] if has_e else [])
    else:
        keys = (["v0", "v1"] if has_s else []) + ([f"v{order}", f"v{order - 1}"] if has_e else [])
    return [f"{c}.{k}" for k in keys]


def check_columns(comp, design, exact, columns, position, at, from_root=()):
    """A component's table against its design: the column of each curve in exact (given by var lines) must be
    that curve at the rows, within TABLE_TOL times max(1, its range); ValueError otherwise. columns: curve ->
    column, position: the rows' column, at(curve, rows): the design's values; from_root: curves whose column
    counts from its root row."""
    rows = comp.column(position)
    for c in exact:
        want = comp.column(columns[c])
        if c in from_root:
            want = want - want[0]
        e = np.abs(np.asarray(at(c, rows), dtype=float) - want)
        if e.max() > TABLE_TOL * max(1.0, float(np.ptp(want))):
            i = int(np.argmax(e))
            raise ValueError(f"{comp.path}: the {columns[c]} column differs from the {c} curve of its var lines "
                             f"by {e[i]:.3g} at {position} {rows[i]:.6g}: the var lines define the curve (to "
                             f"change it in the table instead, delete its var lines and it is fitted to the "
                             f"column)")


def _component_design(comp, params, orders=None, segments=None):
    """The BladeDesign of a blade component: each curve exactly as its var lines give it, or fitted to its
    column (_component_curve); the radius, hub radius and hub height from their var lines, else the geometry
    (given in both: they must agree)."""
    r, vals = params.rows()
    curves, exact = {}, []
    for c in CURVES:
        form, n = comp.curves.get(c, (None, None))
        curves[c], given = _component_curve(comp, c, form, n, r, vals[c], segments, orders, params.vary)
        if given:
            exact.append(c)
    radius = 0.5 * params.diameter
    glob = {"radius": radius, "hub_radius": params.root_r * radius,
            "hub_height": HUB_HEIGHT if params.hub_height is None else params.hub_height}
    if params.hub_cone:
        glob.update({g: getattr(params, g) for g in HUB_SLOTS})
    elif any(g in comp.vars for g in HUB_SLOTS):
        raise ValueError(f"{comp.path}: var lines for a conic hub "
                         f"({', '.join(g for g in HUB_SLOTS if g in comp.vars)}) need the geometry keys "
                         f"{', '.join(HUB_KEYS.values())}")
    for g, v0 in list(glob.items()):
        if g not in comp.vars:
            continue
        v = comp.vars[g].value
        if GLOBAL_HEAD[g] in comp.geometry and abs(v - v0) > 1e-8 * max(abs(v0), 1e-6):
            raise ValueError(f"{comp.path}: var {g} {v:.10g} disagrees with the geometry's {GLOBAL_HEAD[g]} (which "
                             f"gives {v0:.10g}); change both, or delete the var line")
        glob[g] = v
    design = BladeDesign(glob["radius"], glob["hub_radius"], glob["hub_height"], float(r[-1]), curves,
                         glob.get("hub_base"), glob.get("hub_top"), glob.get("hub_x", params.hub_x))
    keep = comp.column("r/R") >= params.root_r - ROW_TOL
    if not keep.all():
        raise ValueError(f"{comp.path}: rows below root_r; the table starts at the root")
    check_columns(comp, design, exact, XF.CURVE_COLUMNS["blade"], "r/R", design.at)
    return design


def _component_space(comp, params, design, free=None, hub_extends=None):
    """The BladeSpace of a blade component: each variable's bounds (numbers, or a dependent bound's
    expression), free flag and relation from its var line; one with none: default_bounds (its curve's vary range
    for the values) and free as the vary lines say (with none: the names in free); the end of the hub that moves
    with its height, hub_extends."""
    bounds = {**vary_bounds(params), **{n: (q.lo, q.hi) for n, q in comp.vars.items()}}
    full = BladeSpace(params, design, bounds=bounds)
    unknown = [n for n in comp.vars if n not in full.all_names]
    if unknown:
        raise ValueError(f"{comp.path}: var lines for {', '.join(unknown)}, which this blade does not have (its "
                         f"variables: {', '.join(design.hub_slots())} and those of its curves)")
    names = vary_free(params)
    free0 = names if names is not None else tuple(free or ())
    vals = full.values(design)
    fixed = {n: vals[n] for n in full.all_names
             if not (comp.vars[n].free if n in comp.vars else n.split(".")[0] in free0)}
    return BladeSpace(params, design, bounds=bounds, fixed=fixed, hub_extends=hub_extends).set_relations(
        {n: q.relation for n, q in comp.vars.items() if q.relation}, comp.path,
        {n: (q.lo_expr, q.hi_expr) for n, q in comp.vars.items() if q.lo_expr or q.hi_expr}, vals)


def load_component(path, orders=None, segments=None, free=None):
    """A blade from a component file (xgeom_files.py, kind blade): an XF.Loaded with the parameters, the design
    (each curve as its var lines give it; a curve without them fitted to its column as fit_design fits it,
    orders and segments, or as the table has it), the design space (every variable, the held ones fixed; a
    variable without a var line free as the vary lines say, else as the names in free; the dependent ones with
    their relations and dependent bounds, ld.space.relations and ld.space.dependent_bounds; the hub's end that
    moves with its height, ld.space.hub_extends), the file's settings (SETTING_TYPES), its name, notes and extra
    geometry (section_tables). The design is the file's as it is: ld.space.design_violations(ld.design) says what
    it breaks.

        ld = load_component("msc_blade.txt")
        x0, bounds = ld.space.to_vector(ld.design), ld.space.bounds      # a variable with a dependent bound: its
        d = ld.space.to_design(x)                                        # fraction between its bounds, 0 .. 1
        broken = ld.space.violations(x)                # of the dependent variables' relations ([]: none)
    """
    comp = XF.read_component(path)
    if comp.kind != "blade":
        raise ValueError(f"{path}: a {comp.kind} file, not a blade's")
    params = _component_params(comp)
    design = _component_design(comp, params, orders, segments)
    settings = XF.typed_settings(comp, SETTING_TYPES)
    if "hub_extends" in settings:
        try:
            settings["hub_extends"] = hub_extends_of(design, settings["hub_extends"])
        except ValueError as exc:
            raise ValueError(f"{path}: {exc}") from None
    space = _component_space(comp, params, design, free, settings.get("hub_extends"))
    extra = {k: comp.geometry[k] for k in ("section_tables",) if k in comp.geometry}
    return XF.Loaded("blade", params, design, space, settings, comp.name, list(comp.notes), extra)


def _pins_on_span(design, rows):
    """(design, {curve: map}) for writing: each curve with pinned ends with its original at the table's rows (the
    parameter file's rows from the root, carried onto the design's span) and its start and end r/R on that span,
    the same curve; map carries an r/R of the original's own span onto it (the identity, and no entry, when the
    spans are the same). An original on other rows is first taken at the file's rows (its spline)."""
    out, carried = design, {}
    for c in CURVES:
        cu = design.curves[c]
        if not any(pins_of(cu)):
            continue
        o = cu.orig
        if len(o.r) != len(rows):                # another table's rows: the original's spline at these
            o = FileCurve(np.array(rows, dtype=float), CubicSpline(o.radii(rows[0], rows[-1]), o.v)(rows))
        o0, o1, r0, r1 = float(cu.orig.r[0]), float(cu.orig.r[-1]), design.r0, design.r1   # start's own span
        same = o0 == r0 and o1 == r1
        if o is cu.orig and same:
            continue
        rs, re = cu.span(r0, r1)
        if out is design:
            out = design.copy()
        out.curves[c] = dataclasses.replace(cu, start=None if cu.start is None else rs,
                                            end=None if cu.end is None else re,
                                            orig=FileCurve(o.radii(r0, r1), np.asarray(o.v, dtype=float)))
        if not same:
            carried[c] = (lambda x, o0=o0, o1=o1, r0=r0, r1=r1: r0 + (float(x) - o0) / (o1 - o0) * (r1 - r0))
    return out, carried


def write_component(path, params, design, space, settings=None, name=None, notes=(), extra=None):
    """Write the design as a component file, which load_component reads back exactly: the geometry (the
    design's D, root r/R and hub height; the blades, the section and extra of params), the settings
    (SETTING_TYPES), each curve's form, every variable of space (value, bounds, free, relation) and the distributions at
    the parameter file's rows (their fractions of the span on the design's span, rounded as written)."""
    folder = os.path.dirname(os.path.abspath(path))
    comp = XF.Component("blade", name or os.path.splitext(os.path.basename(path))[0], list(notes))
    g = comp.geometry
    g["diameter_m"] = XF.num(design.diameter)
    g["blades"] = str(int(params.blades))
    g["root_r"] = XF.num(design.r0)
    g["hub_height_m"] = XF.num(design.hub_height)
    if design.hub_cone:
        for slot, key in HUB_KEYS.items():
            g[key] = XF.num(getattr(design, slot))
    elif design.hub_x is not None:               # a cylinder off-centre: its upstream end
        g["hub_x_m"] = XF.num(design.hub_x)
    g.update(_section_keys(params, folder, extra))
    comp.settings = XF.settings_text(settings, SETTING_TYPES)
    for c in CURVES:
        cu = design.curves[c]
        comp.curves[c] = (XF.FORM_OF[cu.segments], form_points(cu))
    r, _ = params.rows()
    design, carried = _pins_on_span(design, r)   # pinned ends: start, end and the original on the table's rows
    comp.vars = XF.vars_of(space, design)
    for c, f in carried.items():                 # their bounds too (numbers; a dependent bound's expression stays)
        for k in PIN_KEYS:
            q = comp.vars.get(f"{c}.{k}")
            if q is not None:
                q.lo, q.hi = (q.lo if q.lo_expr else f(q.lo)), (q.hi if q.hi_expr else f(q.hi))
    for c in CURVES:                             # the originals' values at the table's rows
        cu = design.curves[c]
        if any(pins_of(cu)):
            comp.originals[c] = np.asarray(cu.orig.v, dtype=float)
    rn = design.r0 + (r - r[0]) / (r[-1] - r[0]) * (design.r1 - design.r0)
    rn = np.round(rn, XF.DECIMALS["blade"])      # the rows as written, so the values are the curves' there
    v = design.values(rn)
    for c in CURVES:                             # a table curve: its own values at its rows
        cu = design.curves[c]
        if cu.segments == 0 and len(cu.v) == len(rn):
            v[c] = np.asarray(cu.v, dtype=float)
    comp.columns = XF.COLUMNS["blade"]
    comp.table = np.column_stack([rn] + [v[c] for c in CURVES])
    return XF.write_component(path, comp)


# --------------------------------------------------------------------------
# Geometry (the MSc code)
# --------------------------------------------------------------------------

def r_stations(root_r):
    """The radial stations of x_blade_new.R_VALUES from another root: steps of
    0.018 up to the tip band, then 14 stations clustered towards r/R = 1. The
    clearance check uses them."""
    import x_blade_new as XB
    band = XB.R_TIP_BAND
    return np.concatenate([np.arange(float(root_r), band - 1e-9, 0.018),
                           band + (1.0 - band) * np.sin(np.linspace(0.0, np.pi / 2, 14))])


def section_stations(root_r, n=SECTIONS, tip_band=TIP_BAND, tip_n=TIP_SECTIONS):
    """The n radial stations (r/R) of the XCAD points file: the last tip_n from
    tip_band to the tip, closer together towards it (sine spacing, as
    x_blade_new.R_VALUES), the others evenly spaced from the root up to the band.
    The defaults are x_blade_new's layout with even steps below the band (its
    steps are 0.018 with a last one of 0.004)."""
    n, tip_n, root_r, tip_band = int(n), int(tip_n), float(root_r), float(tip_band)
    if not root_r < tip_band < 1.0:
        raise ValueError(f"the tip band must start between the root (r/R {root_r:.3f}) and the tip")
    if tip_n < 2 or n - tip_n < 1:
        raise ValueError("sections: at least 2 in the tip band and the root section below it")
    inner = root_r + (tip_band - root_r) * np.arange(n - tip_n) / (n - tip_n)
    return np.concatenate([inner, tip_band + (1.0 - tip_band) * np.sin(np.linspace(0.0, np.pi / 2, tip_n))])


def settings_stations(root_r, settings=None):
    """section_stations from the root r/R and a settings dict ('sections',
    'tip_band', 'tip_sections'; missing ones: the defaults)."""
    st = settings or {}
    return section_stations(root_r, st.get("sections", SECTIONS), st.get("tip_band", TIP_BAND),
                            st.get("tip_sections", TIP_SECTIONS))


def blade_points(design, params, stations=None):
    """para.py's blade points (m, the MSc frame), 53 per section, at the
    stations (default r_stations(root), x_blade_new's: the clearance check).
    Returns (points, stations)."""
    from para import para
    st = r_stations(design.r0) if stations is None else np.asarray(stations, dtype=float)
    pts = para(*design.props(), st, 0, write_dat=False, d=design.diameter, airfoil_path=params.section_path())
    return pts, st


def clearance(points, blades):
    """The smallest distance between the blade and its neighbour (the blade
    turned by 360/Z deg about x), m: the check of x_blade_new.X_blade."""
    from rot_axis import rot_axis
    turned = points @ rot_axis(np.array([1.0, 0.0, 0.0]), 2.0 * np.pi / int(blades))
    return float(min(cKDTree(turned).query(points, k=1)[0].min(), cKDTree(points).query(turned, k=1)[0].min()))


_TABLES = {}                          # a section tables file's tables, by its path and time (blade_surface)


def blade_surface(design, params, extension=None):
    """blade_surface_new.BladeSurface of the design (the DRDC CAD path), or blade_sections.SectionsBladeSurface
    when the parameters carry section tables (the shape per r/R); with a conic hub the blade runs
    root_extension below its root into the hub (extension: that depth, m, when it is known; 0 for the surface
    alone)."""
    from blade_surface_new import BladeSurface
    kw = dict(d=design.diameter, r_root=design.r0, airfoil_path=params.section_path(),
              root_extension=root_extension(design, params) if extension is None else float(extension))
    tables = params.tables_path()
    if tables:
        from blade_sections import SectionsBladeSurface, read_tables
        key = (os.path.abspath(tables), os.path.getmtime(tables))
        if key not in _TABLES:
            _TABLES.clear()
            _TABLES[key] = read_tables(tables)
        return SectionsBladeSurface(_TABLES[key], *design.props(), **kw)
    return BladeSurface(*design.props(), **kw)


def section_surface(design, params):
    """The design's blade surface with no root extension, for its sections at any radius (section_at): below
    the root the distributions run on linearly, as in the blade a conic hub's root extension builds."""
    return blade_surface(design, params, extension=0.0)


def section_at(surf, r, n=ROOT_POINTS):
    """The closed section of a blade surface at r/R r: (n, 3), m, the blade frame (para.py's), every point at
    the radius r R; from the TE round the section back to it (the last point short of the first)."""
    xi = np.arange(int(n)) / float(n)
    return surf.b(xi, np.full(int(n), float(surf.eta_of_r(r))))


def root_extent(design, params, points=None, r=None, surf=None):
    """(x_lo, x_hi) of the blade's root section along the axis (m, the blade frame), or of its section at r/R r
    (below the root: the distributions continued linearly). Taken on the blade's surface (section_surface:
    what the CAD is made from). Until 4 Dec 2026 it was para.py's root section, which para.py then built at
    skew 0 whatever the root's skew was, and below the root that extent scaled by the chord: a root with skew,
    or one whose pitch, skew or rake change under it, was then judged where it is not. points: not used (kept
    for the callers of before)."""
    surf = section_surface(design, params) if surf is None else surf
    x = section_at(surf, design.r0 if r is None else r)[:, 0]
    return float(x.min()), float(x.max())


def _root_depth(design, params, surf=None):
    """(depth, found) of a conic hub's root extension: how far (m) the blade runs below its root radius so that
    the section it ends on lies ROOT_MARGIN of the span (at least ROOT_MARGIN_M) under the hub's smallest
    radius along that section's own axial extent: the least depth that does. The section below the root is
    another one (its pitch angle grows towards the axis; its chord, skew and rake run on, so it can lie well
    forward or aft of the root), so the depth is searched from the root inwards in steps of a quarter of that
    margin, then by bisection. found False: no depth serves (the hub ends, or closes, under the root): the
    deepest tried."""
    hub, R = design.hub, design.radius
    surf = section_surface(design, params) if surf is None else surf
    margin = max(ROOT_MARGIN * (R - design.hub_radius), ROOT_MARGIN_M)

    def short(r):                       # <= 0: the section at the radius r (m) lies the margin inside the hub
        a, b = root_extent(design, params, r=r / R, surf=surf)
        return r + margin - hub.min_radius(a, b)

    r, step = design.hub_radius, 0.25 * margin
    if short(r) <= 0.0:
        return 0.0, True                                      # the root section itself is inside the hub
    while r - step > ROOT_FLOOR * design.hub_radius:
        if short(r - step) <= 0.0:
            lo, hi = r - step, r                              # inside at lo, not at hi
            for _ in range(24):
                mid = 0.5 * (lo + hi)
                lo, hi = (mid, hi) if short(mid) <= 0.0 else (lo, mid)
            return float(design.hub_radius - lo), True
        r -= step
    return float(design.hub_radius - r), False


def root_extension(design, params, points=None, surf=None):
    """How far (m) the blade runs below its root radius into a conic hub (0 for the cylinder, whose surface
    carries the root ring): down to ROOT_MARGIN of the span (at least ROOT_MARGIN_M) under the hub's smallest
    radius along the axial extent of the section it ends on (_root_depth; root_on_hub says whether that
    section is inside the hub). points: not used (kept for the callers of before)."""
    return _root_depth(design, params, surf)[0] if design.hub_cone else 0.0


def _footprint(surf, hub, r_lo, radius, n=ROOT_POINTS, steps=ROOT_SCAN):
    """Where a blade's surface leaves a conic hub, a point per station round the section: from the section at
    r/R r_lo (inside the hub) outwards along the blade to the first point outside the hub (steps up to the
    hub's largest radius, then bisection). Returns (points (n, 3) m, why): why None, or what is wrong at some
    station: the blade is not inside the hub at r_lo, it is still inside at the hub's largest radius, it comes
    back into the hub further out, or it leaves the hub through one of its ends (the base plane, the tip) and
    not through its surface."""
    xi = np.arange(int(n)) / float(n)
    r_hi = hub.r_max / radius * (1.0 + 1e-6) + 1e-9
    if r_hi >= surf.r_tip:
        return None, "the hub is as wide as the blade"

    def outside(r):                                           # > 0 outside the hub, m; r (n,) or (n, k)
        r = np.asarray(r, dtype=float)
        pts = surf.b(xi.reshape((-1,) + (1,) * (r.ndim - 1)) + 0.0 * r, surf.eta_of_r(r))
        return r * radius - hub.radius(pts[..., 0]), pts

    rr = np.linspace(r_lo, r_hi, int(steps) + 1)
    g = outside(np.broadcast_to(rr, (len(xi), len(rr))))[0]
    out = g > 0.0
    if out[:, 0].any():
        return None, "the section it ends on in the hub is not inside the hub"
    first = out.argmax(axis=1)                                # the top is outside everywhere
    if (~out & (np.arange(len(rr))[None, :] > first[:, None])).any():
        return None, "its surface enters the hub again above the root"
    lo, hi = rr[first - 1], rr[first]
    for _ in range(48):
        mid = 0.5 * (lo + hi)
        o = outside(mid)[0] > 0.0
        lo, hi = np.where(o, lo, mid), np.where(o, mid, hi)
    g_lo, pts = outside(lo)
    end = g_lo < -1e-7 * radius                               # still well inside: the hub ends there
    if end.any():
        x = float(pts[end, 0].mean())
        fore = abs(x - hub.x_base) < abs(x - hub.x_tip)
        return pts, (f"it runs over the hub's {'forward end (its base plane' if fore else 'aft end (its tip'}, x "
                     f"{1000.0 * (hub.x_base if fore else hub.x_tip):.0f} mm)")
    return pts, None


def sector_gap(footprint, hub, blades):
    """How far (deg) a blade's footprint on its hub stays inside its own 360/Z sector, the sector laid on the
    footprint's mid-line (hub_new._centred_centre_curve, as the CAD lays it: prop_hub.propeller_solid and
    hub_new's hub sector): 180/Z less the footprint's largest angle from that line. Below 0 the blades' roots
    overlap; the CAD wants hub_new.FOOT_MARGIN_DEG. RuntimeError (hub_new's) when the line cannot be laid."""
    import hub_new
    th = np.arctan2(footprint[:, 1], footprint[:, 2])
    th_ref = float(np.arctan2(np.sin(th).mean(), np.cos(th).mean()))
    p_h = hub_new._centred_centre_curve(footprint, th_ref, hub.x_base, hub.x_tip)[0]
    rel = np.arctan2(np.sin(th - th_ref), np.cos(th - th_ref)) - p_h(footprint[:, 0])
    return float(np.degrees(np.pi / int(blades) - np.abs(rel).max()))


def root_on_hub(design, params, surf=None):
    """How the blade's root meets its hub, on the surface the CAD is made from (4 Dec 2026, the user: a root
    section not completely on or inside the hub must never pass; every component added to a body gets this
    check). A dict:
        extension   m, how far the blade runs below its root into a conic hub (0: a cylinder)
        extent      (x_lo, x_hi) of the root section, m
        footprint   (n, 3) m, the blade frame: where the blade's surface leaves the hub (on a cylinder the root
                    section itself); None when it is not found
        gap_deg     how far the footprint stays inside its own 360/Z sector (sector_gap); None without it
        problems    what is wrong, as messages; []: the root lies completely on the hub
    The problems. A cylinder: the hub does not reach 2 % of the root's axial extent beyond it at both ends. A
    cone: it does not reach under the whole root; no depth of the root extension puts the section the blade
    ends on inside the hub; chord, thickness or pitch not positive down to that section; the blade leaves
    the hub through one of its ends, or comes back into it further out, or its footprint lies within 2 % of
    its extent of one of the hub's ends. Either: the footprint does not stay hub_new.FOOT_MARGIN_DEG inside
    its sector (the blades' roots overlap on the hub)."""
    import hub_new
    hub = design.hub
    surf = section_surface(design, params) if surf is None else surf
    a, b = root_extent(design, params, surf=surf)
    margin = 0.02 * (b - a)
    out = {"extension": 0.0, "extent": (a, b), "footprint": None, "gap_deg": None, "problems": []}
    mm = lambda v: f"{1000.0 * v:.0f}"
    ends = f"the hub (x from {mm(hub.x_base)} to {mm(hub.x_tip)} mm)"
    if design.hub_cone:
        need = max(ROOT_MARGIN * (design.radius - design.hub_radius), ROOT_MARGIN_M)
        if not hub.covers(a, b, margin) or hub.min_radius(a - margin, b + margin) <= need:
            out["problems"].append(f"{ends} does not reach under the whole blade root (x from {mm(a)} to {mm(b)} mm)")
            return out
        depth, found = _root_depth(design, params, surf)
        out["extension"] = depth
        r_ext = (design.hub_radius - depth) / design.radius
        if not found:
            out["problems"].append(f"{ends} does not hold the whole blade root (x from {mm(a)} to {mm(b)} mm): run "
                                   f"into the hub, the blade finds no section inside it (down to {mm(depth)} mm "
                                   f"under the root); the root is not completely on the hub")
            return out
        bad = [c for c in ("chord", "thickness", "pitch") if float(design.prop(c)(r_ext)) <= 0.0]
        if bad:
            out["problems"].append(f"{', '.join(bad)} not positive at the root extended into the hub (r/R {r_ext:.3f})")
            return out
        fp, why = _footprint(surf, hub, r_ext, design.radius)
        if why:
            out["problems"].append(f"the blade's root is not completely on the hub: {why}")
            return out
        fa, fb = float(fp[:, 0].min()), float(fp[:, 0].max())
        if not hub.covers(fa, fb, 0.02 * (fb - fa)):
            out["problems"].append(f"{ends} does not reach beyond the blade's footprint on it (x from {mm(fa)} to "
                                   f"{mm(fb)} mm): the root is not completely on the hub")
            return out
    else:
        if not hub.covers(a, b, margin):
            out["problems"].append(f"hub height {mm(design.hub_height)} mm does not cover the blade root (x from "
                                   f"{mm(a)} to {mm(b)} mm; the hub from {mm(hub.x_base)} to {mm(hub.x_tip)} mm)")
            return out
        fp = section_at(surf, design.r0)
    out["footprint"] = fp
    try:
        out["gap_deg"] = sector_gap(fp, hub, params.blades)
    except (RuntimeError, ValueError) as exc:                 # hub_new's centred curve, or its spline fit
        out["problems"].append(f"the hub's sector cannot be laid round the blade's root: {exc}")
        return out
    if out["gap_deg"] < hub_new.FOOT_MARGIN_DEG:
        out["problems"].append(f"the blades' roots overlap on the hub: with {params.blades} blades each has "
                               f"{360.0 / params.blades:.4g} deg of it, and the root's footprint clears its "
                               f"sector's edges by {out['gap_deg']:.1f} deg (at least "
                               f"{hub_new.FOOT_MARGIN_DEG:g} deg)")
    return out


def design_checks(design, params, clearance_mm=CLEARANCE_MM, points=None, gap_mm=None, hub=True):
    """(problems, warnings) of a design. Problems make it unbuildable: a hub
    radius not between 0 and 90 % of the blade radius; chord, thickness or
    pitch not positive inside the blade; with the hub, a root that does not
    lie completely on it (root_on_hub, on the surface the CAD is made from:
    a hub too short for the blade root; a conic hub that does not reach under
    the whole root, or the section the blade ends on inside it not inside the
    hub; chord, thickness or pitch not positive down to that section; the
    blades' roots overlapping on the hub); a curve whose pinned start does not
    lie below its pinned end. The warning: blades closer than
    clearance_mm (the MSc check), so neighbouring blades interfere; the design
    tool still builds the CAD then. points (blade_points at x_blade_new's
    stations) and gap_mm save computing them again."""
    if not 0.0 < design.r0 < 0.9 * design.r1:
        return [f"hub radius {design.hub_radius:.4g} m: it must lie between 0 and 90 % of the blade radius "
                f"({design.radius:.4g} m)"], []
    out = [f"{c}: its pinned start (r/R {cu.start:.4g}) does not lie below its pinned end (r/R {cu.end:.4g})"
           for c, cu in design.curves.items() if all(pins_of(cu)) and not cu.start < cu.end]
    if out:
        return out, []
    rr = np.linspace(design.r0, design.r0 + 0.999 * (design.r1 - design.r0), 400)
    for c in ("chord", "thickness", "pitch"):
        v = design.prop(c)(rr)
        if np.any(v <= 0.0):
            out.append(f"{c} not positive from r/R {rr[np.argmax(v <= 0.0)]:.3f}")
    if out:
        return out, []
    if gap_mm is None:
        pts = blade_points(design, params)[0] if points is None else points
        gap_mm = clearance(pts, params.blades) * 1000.0
    warnings = []
    if gap_mm < clearance_mm:
        warnings.append(f"blades {gap_mm:.1f} mm apart, less than {clearance_mm:g} mm (the clearance check): "
                        f"neighbouring blades interfere")
    if hub:
        out += root_on_hub(design, params)["problems"]
    return out, warnings


def design_problems(design, params, clearance_mm=CLEARANCE_MM, points=None, gap_mm=None, hub=True):
    """The MSc feasibility check, for the optimiser: design_checks' problems
    and its clearance warning together (a design with any is rejected)."""
    problems, warnings = design_checks(design, params, clearance_mm, points, gap_mm, hub)
    return problems + warnings


def write_points(path, points, per_section=53):
    """The blade points as an XCAD point file: '#k' before each section, then
    'x y z' per line, m, eight decimals (para.py's format)."""
    pts = np.asarray(points, dtype=float).reshape(-1, per_section, 3)
    lines = []
    for k, sec in enumerate(pts, start=1):
        lines.append(f"#{k}")
        lines += [f"{_clean(x):.8f} {_clean(y):.8f} {_clean(z):.8f}" for x, y, z in sec]
    with open(path, "w", newline="\r\n") as fh:
        fh.write("\n".join(lines) + "\n")
    return path


def design_params(design, params, n=101, vary=None):
    """The design as a BladeParams (its curves at n cosine-clustered stations,
    its radius, root and hub height; the airfoil, or the section table by its
    absolute path when it is found; vary, default the file's vary lines)."""
    r = cosine_stations(design.r0, design.r1, n)
    table = params.section_table
    if not params.airfoil:
        table = params.section_path()
        table = os.path.abspath(table) if os.path.exists(table) else params.section_table
    tables = params.tables_path()
    return BladeParams(design.diameter, params.blades, design.r0, table, r, design.values(r),
                       hub_height=design.hub_height, airfoil=params.airfoil,
                       vary=copy.deepcopy(params.vary if vary is None else vary),
                       hub_base=design.hub_base, hub_top=design.hub_top, hub_x=design.hub_x,
                       section_tables=os.path.abspath(tables) if tables and os.path.exists(tables) else tables)


def design_record(design, params, space=None, problems=(), gap_mm=None, settings=None, warnings=()):
    """The design as plain data: the parameter file it came from, the blade's
    globals, each curve's form, variables and control points (r/R, value) with
    their weights, the fit to the file, the checks."""
    rep = fit_report(params, design)
    rec = {"created": datetime.datetime.now().isoformat(timespec="seconds"), "params_file": params.path,
           "globals": {"radius_m": design.radius, "diameter_m": design.diameter, "hub_radius_m": design.hub_radius,
                       "root_r": design.r0, "hub_height_m": design.hub_height, "hub_shape": design.hub_shape,
                       "hub_base_m": design.hub_base, "hub_top_m": design.hub_top, "hub_x_m": design.hub_x,
                       "root_extension_m": root_extension(design, params), "blades": params.blades,
                       "section_table": params.section_table, "airfoil": params.airfoil},
           "curves": {c: {"segments": cu.segments, "variables": {k: cu.get(k) for k in cu.keys()},
                          "control_points": design.ctrl(c).tolist(), "weights": cu.weights().tolist(),
                          "max_diff_from_file": rep[c][0]} for c, cu in design.curves.items()},
           "problems": list(problems), "warnings": list(warnings), "clearance_mm": gap_mm,
           "settings": dict(settings or {})}
    if space is not None:
        rec["space"] = space.to_dict(design)
    return rec


def write_case(out_dir, case, design, params, space=None, cad=True, settings=None, plot=True, extra=None):
    """Write the case: <case>.txt (the design as a component file, with the variables of space, every one held
    without one, and the settings: write_component; load_component and the tool load it), <case>_xcad_m.dat
    (the blade points at the settings' sections, settings_stations), <case>_design.json, <case>_check.png
    (plot), and with cad the DRDC five-surface CAD: <case>.iges (blade and hub sector, X_CAD_new.X_CAD) and
    <case>.step (the same shape). extra: geometry keys kept in the component file (section_tables). Returns the
    paths and the checks."""
    os.makedirs(out_dir, exist_ok=True)
    st = dict(settings or {})
    pts, stations = blade_points(design, params, settings_stations(design.r0, st))
    check_pts = blade_points(design, params)[0]                                  # x_blade_new's stations
    gap = clearance(check_pts, params.blades) * 1000.0
    problems, warnings = design_checks(design, params, st.get("clearance_mm", CLEARANCE_MM), points=check_pts,
                                       gap_mm=gap, hub=st.get("hub", True))
    paths = {k: os.path.join(out_dir, f"{case}_{k}") for k in ("xcad_m.dat", "design.json")}
    held = space or BladeSpace(params, design, fixed=BladeSpace(params, design).values(design))
    paths["component"] = write_component(
        os.path.join(out_dir, f"{case}.txt"), params, design, held, st, case,
        [f"design {case} from {os.path.basename(params.path) or 'memory'}, {datetime.date.today().isoformat()}"],
        extra)
    write_points(paths["xcad_m.dat"], pts)
    with open(paths["design.json"], "w") as fh:
        json.dump(design_record(design, params, space, problems, gap, st, warnings), fh, indent=1)
    if plot:
        paths["check"] = plot_case(os.path.join(out_dir, f"{case}_check.png"), case, design, params)
    out = {"paths": paths, "problems": problems, "warnings": warnings, "clearance_mm": gap,
           "sections": len(stations)}
    if cad:
        if problems:
            raise ValueError(f"{case}: no CAD for a design with problems: {problems[0]}")
        out.update(write_cad(out_dir, case, design, params, st))
        paths.update(out.pop("cad_paths"))
    return out


def cad_part(settings, blades):
    """The part the CAD writes (PARTS; the settings' 'part', default 'sector'), and how many blades it has: the
    whole propeller Z, half of it Z / 2 (an even Z only), one blade on its 1/Z of the hub 1."""
    part = str((settings or {}).get("part", "sector") or "sector").strip().lower()
    if part not in PARTS:
        raise ValueError(f"the CAD part is one of {', '.join(PARTS)}, not '{part}'")
    z = int(blades)
    if part == "half" and z % 2:
        raise ValueError(f"half the propeller needs an even number of blades ({z} blades): the whole or 1/{z}")
    return part, {"whole": z, "half": z // 2, "sector": 1}[part]


def write_cad(out_dir, case, design, params, settings=None):
    """The CAD of the design as <case>.iges and <case>.step: the part the settings name (cad_part): 'sector'
    (default) with the cylindrical hub the DRDC five-surface blade and the hub sector of the design's hub
    height (tip_surfaces_new, X_CAD_new; the IGES the MSc pipeline writes, untrimmed surfaces); otherwise
    solids (prop_hub.propeller_solid): the whole propeller (Z blades fused with the hub), half of it or one
    blade on its 1/Z of the hub (the periodic sector), the blade closed at its root ring (vehicle_cad.
    blade_solid) and, with a conic hub, extended into the hub and trimmed by it; the STEP holds the solid, the
    IGES its faces one by one (prop_hub.write_iges_faces: each its own trimmed B-spline surface, as the DRDC
    IGES has them, so a mesher takes each as its own model; 27 Nov 2026). The settings' 'solids' (the Vehicle
    CAD, which fuses the parts): solids for the 1/Z sector with the cylindrical hub too. X_CAD names its file
    from an integer case id (pipeline_config.cad_output_paths), so it writes into a folder of its own, the file
    is moved out of it and the folder removed (also when X_CAD fails).
    The blade's five surfaces follow blade cuts, or lines of its planform when a cut cannot be traced or the
    cuts' surfaces lie too far off the blade (tip_surfaces_new.build_drdc_grids, 8 Dec 2026); the outcome says
    which (surface_rows: 'cuts' or 'lines'; surface_why: what sent it to the lines; surface_refined: what was
    added there) and how far the surfaces lie from the blade, or the blade's outline from their edges, at
    most (surface_error_mm). A blade whose
    surfaces cannot be brought within the tolerance (TipConfig.fit_tol of the diameter) gets no CAD:
    ValueError."""
    import tempfile
    import time
    from tip_surfaces_new import TipConfig, build_drdc_grids
    from X_CAD_new import X_CAD
    from pipeline_config import cad_output_paths
    import xcad_loft as XL
    st = dict(settings or {})
    part, k = cad_part(st, params.blades)
    solids = part != "sector" or design.hub_cone or bool(st.get("solids"))
    t0 = time.time()
    grids = build_drdc_grids(blade_surface(design, params), TipConfig(**st.get("tip_config", {})), verbose=False)
    t1 = time.time()
    tmp = tempfile.mkdtemp(prefix="x_cad_", dir=out_dir)
    iges, step = os.path.join(out_dir, f"{case}.iges"), os.path.join(out_dir, f"{case}.step")
    out = {"cad_paths": {"iges": iges, "step": step}, "part": part, "blades": k, "hub": design.hub.describe()}
    meta = grids["meta"]
    out.update(surface_rows=meta["rows"], surface_error_mm=1000.0 * meta["fit_error"], surface_why=meta["why"],
               surface_refined=list(meta["refined"]))
    try:
        shape = X_CAD(grids, 0, output_dir=tmp, hub=st.get("hub", True) and not solids, hub_height=design.hub_height,
                      hub_center=design.hub_front + 0.5 * design.hub_height, n_blades=params.blades)
        if not solids:
            os.replace(cad_output_paths(0, tmp)["iges"], iges)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    if solids:
        import prop_hub as PH
        import vehicle_cad as VC
        r_ring = 1000.0 * (design.hub_radius - root_extension(design, params))     # the ring the faces end on, mm
        blade = VC.blade_solid(shape, r_ring)
        shape, info = PH.propeller_solid(blade, design.hub.scaled(1000.0), params.blades, k)
        out.update(info, root_ring_mm=r_ring, valid=VC.is_valid(shape), volume_mm3=VC.volume(shape),
                   faces=len(VC._shapes(shape, "FACE")))
        PH.write_iges_faces(shape, iges)
    XL.write_step(shape, step)
    out.update(grid_seconds=t1 - t0, cad_seconds=time.time() - t1)
    return out


def plot_case(path, case, design, params):
    """Each distribution against r/R (on the x axis), the design against the file."""
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    fig = Figure(figsize=(13, 7.5))
    FigureCanvasAgg(fig)
    axs = fig.subplots(2, 3)
    r, vals = params.rows()
    rf = np.linspace(r[0], r[-1], 400)
    rr = np.linspace(design.r0, design.r1, 400)
    for ax, c in zip(axs.flat, CURVES):
        ax.plot(rf, params.spline(c)(rf), "-", color="#9a9994", lw=1, label="file")
        ax.plot(r, vals[c], ".", color="#52514e", ms=3)
        ax.plot(rr, design.prop(c)(rr), "-", color="#2a78d6", lw=1.8, label="design")
        seg = design.curves[c].segments
        if seg:
            p = design.ctrl(c)
            ax.plot(p[:, 0], p[:, 1], "o--", color="#2a78d6", lw=0.8, ms=4, mfc="white")
        ax.set_xlabel("r/R")
        ax.set_ylabel(f"{c} ({UNITS[c]}), " + ("as the file (N)" if seg == 0 else
                                               f"{seg} segment" + ("s" if seg == 2 else "")))
        ax.grid(True, color="#e4e3df")
    axs.flat[0].legend(fontsize=8)
    fig.suptitle(f"{case}: distributions, design (blue, control polygon dashed) and the parameter file (grey); "
                 f"R {design.radius:.4g} m, hub {design.hub_radius:.4g} m")
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    return path
