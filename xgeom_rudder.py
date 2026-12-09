"""
xgeom_rudder.py

The rudder in the XGeom design tool (xgeom_tool.py): the design space of
rudder_modify.py as the tool's variables, its live views and the XCAD build.
The files and the settings are modify_control.py's when the rudder starts
without a set-up; a set-up file (load_params) fixes every one the CAD uses,
those it leaves out taking rudder_modify.DEFAULT_SETTINGS, so nothing outside
the file changes the rudder's CAD (gap_mm and xcad_units are saved with the
set-up since 29 Nov 2026).

The shape below H: the x of the LE and every coordinate of the inner section
control points (P1x, P1z, P2x, ...) each follow a spanwise Bezier curve, the
value against the height; the section is a Bezier half-section of degree n
(P0 = (0, 0) the LE, Pn = (1, 0) the sharp TE). Adding a section control point
raises n by one and adds that point's two curves. P1x is held at 0 by default
(its slots unticked), which keeps the LE round.

The sections drawn and written are the extracted ones plus the change the
design makes to this model (rudder_modify.original_offsets): the model's fit
of the original lies about 0.1 mm off the extracted sections, so the model
alone would leave a step at H. The rudder as it starts is the extracted one
exactly, and the control polygons shown are the model's.

A curve may lie between a low law and a high law (set_laws; bounding laws,
rudder_modify.law_names): expressions of the other curves at the same height,
of the original's, of the TE line and of the sharp chords. Its variables are
then the fractions of the way from the low law to the high one (P2z.f1 ..,
0 .. 1), so it lies between its laws whatever they are; "orig.P2z*orig.chord/
chord" as the low law of P2z keeps that control point at least as high in mm as
the original's wherever the LE goes.

The original is the lower bound of the shape (the settings keep_inside,
inside_tol_mm; saved with the set-up): the preview measures how far the
modified rudder goes inside the original on the built sections
(rudder_modify.inside_original) and warns beyond the tolerance.

The full height (set_span) is the extracted rudder's to start with: a new one
stretches the whole rudder in height (the original's fits, its stack and loops,
H, its bounds and the curves' heights in proportion; x, the chords and the
section shapes kept). It is saved with the set-up (span_mm), not a design
variable.

The set-up is a component file of kind rudder_h (xgeom_files.py; 26 Nov 2026,
in place of the JSON set-up): save_file writes it, load_params (or
RudderAdapter(params=path)) takes it over, as every other component's adapter
does; rudder_modify.load_component reads it for an optimiser.

An adapter gives the tool:
    title, names, summary()                   what there is to edit, the line under the title
    describe(curve), order(curve), joins      a curve's text, its order, whether it has a join switch
    get / bounds / is_free / set / set_bounds / set_free        one variable
    relation / set_relation / limits / is_dependent             a dependent variable: its relation to others,
                                              the limits it has now (xgeom_relations.AdapterRelations)
    set_order / set_tangent / set_degree      the shape of the space (the last two rudder only; set_tangent_all
                                              and tangent_state for every curve at once)
    laws_of / set_laws / law_names            a curve's bounding laws (the rudder modified below H)
    set_keep_inside                           the original as the lower bound of the shape, measured (the same)
    curve_rows(curve), row_info(name), n_free()   the rows of one curve (xgeom_common.Row)
    preview()                                 everything the live views draw
    views(fig) / skeleton_view(fig)           the drawings
    build_label, build_task(case)             the build button: the case files and the CAD
    save_file(path) / load_params(path)       the set-up, a component file; file: the one in use
    reset()                                   every variable back to the value the file gives (9 Dec 2026); the
                                              curves' forms, the bounds, free flags and relations stay
The propeller blade (xgeom_blade.py) has the same methods; the tool's panel
function for each geometry (xgeom_tool.PANELS) adds what is particular to it.
"""

from __future__ import annotations

import copy
import os
import re
import time

import numpy as np

import bezier_section as BS
import rudder_modify as RM
import xgeom_files as XF
import xgeom_relations as REL
from xgeom_common import BLUE, GREY, GRID, INK2, RED, SECTION_COLORS, Row, fit_box, keep_fitted
MAX_DEGREE = 12
MAX_ORDER = 12
SPAN_RANGE = (0.25, 4.0)         # the full height, as a multiple of the extracted rudder's
INSIDE_TOL = 0.01                # mm: the modified rudder may lie this far inside the original (keep_inside)
LAW_STYLE = (("low", ":"), ("high", "-."))    # how the curve view draws a curve's low and high law
FILE_SETTINGS = {"sections": "n_sections", "points": "num_pts", "te_radius_mm": "te_radius_mm", "half": "half",
                 "strip_frac": "strip_frac", "tip_drop": "tip_drop", "keep_inside": "keep_inside",
                 "inside_tol_mm": "inside_tol_mm", "gap_mm": "gap_mm",
                 "xcad_units": "xcad_units"}             # a component file's settings -> the adapter's
SKELETON_UNCHANGED = 90          # original loops drawn above H, at most (the tip and cap loops always)
N_VIEW = 5                       # sections drawn in the Design tab's 3D view, from the root to H
Z_STRETCH = 3.0                  # the 3D view stretches the thickness by this, so the polygons show


def _same_file(a, b):
    """Are two paths the same file (None when either is missing)?"""
    if not a or not b:
        return None
    try:
        return os.path.samefile(a, b)
    except OSError:
        return os.path.normcase(os.path.abspath(a)) == os.path.normcase(os.path.abspath(b))


def _strip_frac(value):
    """modify_control's strip_frac (or tip_drop) as xcad_loft takes it: None (the strips as wide as their
    edges' rounding), one number or a pair (LE, TE)."""
    if value is None:
        return None
    return [float(v) for v in value] if np.ndim(value) else float(value)


class RudderAdapter(REL.AdapterRelations):
    joins = True                  # curves join the original at H: the tool offers the tangent switch
    build_label = "XCAD"

    def __init__(self, files=None, fit_orders=None, out_dir=None, params=None):
        """The rudder of modify_control.py's files and settings, or of other files (files: corner_points,
        section_table, xcad_original, stack, as an extraction and rudder_modify.fit_section_table write them;
        xgeom_from_cad.py) with the original's laws fitted at fit_orders (by name; default modify_control's),
        or of a set-up (params: a component file of kind rudder_h, load_params)."""
        import modify_control as MC
        s = MC.settings
        degree = getattr(MC, "DEGREE", RM.BASE_DEGREE)
        if params:                                            # its files and fit from the start
            p = RM.component_params(XF.read_component(params))[0]
            files, fit_orders, degree = p.files, p.fit_orders, p.degree
        self.out_dir = out_dir or MC.OUT_DIR
        self.settings = {"h_min": float(s.h_min), "h_max": float(s.h_max),
                         "n_sections": int(s.n_sections), "num_pts": int(s.num_pts),
                         "te_radius_mm": float(s.te_radius_mm), "gap_mm": s.gap_mm, "xcad_units": s.xcad_units,
                         "plot": bool(s.plot), "fit_orders": dict(MC.FIT_ORDERS if fit_orders is None else fit_orders),
                         "fit_free_heights": bool(p.fit_free_heights if params else s.fit_free_heights),
                         "half": bool(getattr(s, "half", False)),
                         "strip_frac": _strip_frac(getattr(s, "strip_frac", None)),
                         "tip_drop": _strip_frac(getattr(s, "tip_drop", 1.5)),
                         "keep_inside": True, "inside_tol_mm": INSIDE_TOL}
        self.title = "Rudder, modified below H"
        self.file, self.notes = None, []                      # the set-up (component file) loaded or saved last
        self.meta = {}
        self.laws = {}                                        # curve -> (low law, high law): its bounding laws
        self._load_files(files or {"corner_points": MC.CORNER_POINTS, "section_table": MC.SECTION_TABLE,
                                   "xcad_original": MC.XCAD_ORIGINAL, "stack": MC.STACK}, degree)
        H = min(max(float(MC.H), self.settings["h_min"]), self.settings["h_max"])
        self.orders = {c: int(MC.ORDERS.get(c, max(RM.DEFAULT_ORDER, self.orig.curves[c].order)))
                       for c in self.orig.names}                # at least the fit's order: the baseline exact
        self.join = {c: MC.JOIN for c in self.orig.names}
        self.design = RM.baseline_design(self.orig, H, self.orders, self.join)
        self._rebuild()
        self.mark_loaded()
        if params:
            self.load_params(params)

    def _load_files(self, files, degree):
        """The original shape from the files (fit_original at the settings' fit orders), the stack and the
        extracted loops; z_top and the H bounds follow them."""
        self.files = dict(files)
        self.orig = RM.fit_original(self.files["corner_points"], self.files["section_table"], None,
                                    self.settings["fit_orders"], free_heights=self.settings["fit_free_heights"],
                                    degree=degree)
        z_top = self.orig.z_top
        self.settings["z_top"] = z_top
        self.settings["h_max"] = min(float(self.settings["h_max"]), z_top)
        self.settings["h_min"] = min(float(self.settings["h_min"]), 0.5 * self.settings["h_max"])
        self.stack = self._stack0 = RM.read_stack(self.files["stack"])
        self.loops0 = self._loops00 = [RM.xcad_to_working(pts, "m")
                                       for _, pts in RM.read_xcad(self.files["xcad_original"])]
        self._offsets = None                                  # (orig, loops0, TE radius, Offsets), see offsets()
        self.span0 = float(max(lp[:, 1].max() for lp in self._loops00))     # the extracted rudder's full height

    # ---------------------------------------------------------------- state
    @property
    def names(self):
        return self.orig.names

    @property
    def degree(self):
        return self.orig.degree

    def _rebuild(self):
        """The space for the present degree, orders and joins, keeping the
        bounds, free flags and relations of every slot that is still there.
        New slots of P1x start held (unticked): P1x = 0 keeps the LE round.
        The dependent variables then follow (xgeom_relations)."""
        h = dict(h_min=self.settings["h_min"], h_max=self.settings["h_max"], laws=self.laws,
                 te_radius_mm=self.settings["te_radius_mm"])
        full = RM.DesignSpace(self.orig, self.orders, self.join, **h)
        self.meta = {n: self.meta.get(n, {"lo": float(lo), "hi": float(hi), "free": not n.startswith("P1x.")})
                     for n, (lo, hi) in zip(full.all_names, full.all_bounds)}
        self.meta["H"].update(lo=h["h_min"], hi=h["h_max"])
        self.space = RM.DesignSpace(self.orig, self.orders, self.join,
                                    bounds={n: (m["lo"], m["hi"]) for n, m in self.meta.items()}, **h)
        self.values = self.space.values(self.design)
        self.follow(note=True)

    def get(self, name):
        return self.values[name]

    def is_free(self, name):
        return self.meta[name]["free"]

    def set(self, name, value):
        """Set one variable; returns the value used (kept inside its limits: its bounds and, a dependent
        variable, its relations). The variables that depend on it follow."""
        vals, value, _ = self._moved(name, value)
        self.design = self.space.design_of(vals)
        self.values = self.space.values(self.design)
        return value

    def set_bounds(self, name, lo, hi):
        """A variable's bounds: each a number, or an expression of other variables (a dependent bound, such
        as '0.9*v0': xgeom_relations). Returns them as numbers at the present design."""
        lo, hi, keep = self._bounds_given(name, lo, hi)
        if name == "H":
            if keep.dependent:
                raise ValueError("the bounds of H are numbers (h_min, h_max)")
            top = self.settings["z_top"]
            if not 0.0 < lo < hi <= top + 1e-9:
                raise ValueError(f"H bounds must satisfy 0 < low < high <= {top:.4f} mm (the top horizontal section)")
            self.settings["h_min"], self.settings["h_max"] = lo, min(hi, top)
        elif not lo < hi:
            raise ValueError("the lower bound must be below the upper one")
        if re.search(r"\.d\d+$", name) and not 0.0 <= lo < hi <= 1.0:
            raise ValueError("a height fraction d lies in [0, 1]")
        keep()                                      # the dependent bounds' expressions (none: numbers)
        self.meta[name].update(lo=lo, hi=hi)
        self._rebuild()
        v = self.values[name]
        if not lo <= v <= hi:
            self.set(name, v)                       # clamps into the new bounds
        return lo, hi

    def set_free(self, name, free):
        self.meta[name]["free"] = bool(free)

    def set_order(self, curve, order):
        """Number of control points of a curve = order + 1; the curve keeps
        its shape as closely as that order allows."""
        order = int(order)
        if not 1 <= order <= MAX_ORDER:
            raise ValueError(f"the order must lie in 1 .. {MAX_ORDER}")
        self.design = RM.refit_curve(self.design, self.orig, curve, order,
                                     te_radius_mm=self.settings["te_radius_mm"])
        self.orders[curve] = order
        self._drop_meta(curve)
        self._rebuild()

    # ---------------------------------------------------------------- bounding laws
    def law_names(self):
        """The names a bounding law may use here (rudder_modify.law_names)."""
        return RM.law_names(self.orig.names)

    def laws_of(self, curve):
        """(low law, high law) of a curve that has bounding laws, else None."""
        return self.laws.get(curve)

    def law_defined(self, curve):
        """Is the curve defined by its laws (low and high the same: no variables of its own)?"""
        return curve in self.space.defined

    def set_laws(self, curve, low=None, high=None):
        """Put a curve between a low law and a high law, or take its laws off (both None or blank). A law is a
        number or an expression of the other curves at the same height (law_names: "P3z", "orig.P2z", "TE",
        "chord", "orig.chord"; + - * / brackets min( ) max( )). The curve keeps its shape as closely as the
        laws let it (rudder_modify.with_laws) and its variables become the fractions between them (P2z.f1 ..,
        0 .. 1, free); it then joins the original at H with its value only. Low and high the same define the
        curve: no variables. ValueError says what is wrong with a law and leaves the curve as it was."""
        design = RM.with_laws(self.design, self.orig, curve, low, high, self.settings["te_radius_mm"],
                              order=self.orders[curve])
        if design.laws == self.design.laws:
            return
        self.design, self.laws = design, dict(design.laws)
        self.join = {c: design.curves[c].join for c in self.orig.names}
        self._drop_meta(curve)
        self._rebuild()                                       # a curve its laws define keeps its order for later

    def set_keep_inside(self, on, tol_mm=None):
        """The original as the lower bound of the shape: on, the preview measures how far the modified rudder
        goes inside the original (rudder_modify.inside_original) and warns beyond tol_mm (the tolerance; kept
        when None). Saved with the set-up."""
        self.settings["keep_inside"] = bool(on)
        if tol_mm is not None:
            if not float(tol_mm) >= 0.0:
                raise ValueError("the tolerance is 0 or more (mm)")
            self.settings["inside_tol_mm"] = float(tol_mm)

    def set_tangent(self, curve, on):
        """C1 on the original's tangent at H (G1, slope matched) or free (G0): a design variable then, starting
        where it is. A design with any curve free there gets its CAD as two lofts (xcad_task)."""
        self.set_tangent_all(on, (curve,))

    def set_tangent_all(self, on, curves=None):
        """Every curve's C1 (or those named) on the original's tangent at H (G1) or free (G0), as set_tangent
        does for one. Off, a C1 keeps its value and becomes a design variable; on, it goes back onto the
        tangent."""
        d = self.design.copy()
        for c in (self.orig.names if curves is None else curves):
            if c in self.laws:                    # between its laws: it leaves H as they let it
                if on and curves is not None:
                    raise ValueError(f"{c} lies between bounding laws: it joins the original at H with its value "
                                     f"only (take its laws off for a tangent join)")
                continue
            d.curves[c].join = "G1" if on else "G0"
        self.design = RM.pin(d, self.orig, self.settings["te_radius_mm"])
        self.join = {c: self.design.curves[c].join for c in self.orig.names}
        self._rebuild()

    def tangent_state(self):
        """'all' (every curve's C1 on the original's tangent at H), 'none' or 'mixed'."""
        g1 = [self.design.curves[c].join == "G1" for c in self.orig.names]
        return "all" if all(g1) else "mixed" if any(g1) else "none"

    def set_degree(self, degree):
        """Add (or remove) section control points: the sections become Bezier
        curves of this degree, the design carried over (exactly when raising).
        Returns the largest change of a section coordinate it caused."""
        degree = int(degree)
        if not RM.BASE_DEGREE <= degree <= MAX_DEGREE:
            raise ValueError(f"the section degree must lie in {RM.BASE_DEGREE} .. {MAX_DEGREE} "
                             f"({RM.BASE_DEGREE + 1} .. {MAX_DEGREE + 1} control points)")
        if degree == self.degree:
            return 0.0
        self.design, self.orig, err = RM.change_degree(self.design, self.orig, degree)
        self.orders = {c: self.design.curves[c].order for c in self.orig.names}
        self.join = {c: self.design.curves[c].join for c in self.orig.names}
        for c in list(self.meta):
            if not (c == "H" or c.startswith("LE.")):
                del self.meta[c]
        self._rebuild()
        return err

    @property
    def span(self):
        """The full height (mm): the root to the top of the cap."""
        return self.span0 * self.orig.scale

    def set_span(self, span):
        """Stretch the whole rudder in height to a full height of `span` mm
        (SPAN_RANGE times the extracted rudder's): see the module docstring.
        Returns the stretch applied (new height over old)."""
        k = float(span) / self.span0
        lo, hi = SPAN_RANGE
        if not lo <= k <= hi:
            raise ValueError(f"the full height must lie between {lo * self.span0:.1f} and {hi * self.span0:.1f} mm "
                             f"({lo:g} to {hi:g} times the extracted rudder's {self.span0:.1f} mm)")
        return self._apply_scale(k)

    def _apply_scale(self, k):
        """The rudder at height scale k from the extracted one (orig, stack, loops, H and its bounds)."""
        r = float(k) / self.orig.scale
        if abs(r - 1.0) < 1e-12:
            return 1.0
        self.orig = self.orig.scaled(r)
        self.stack = RM.scaled_stack(self._stack0, k)
        self.loops0 = [lp * np.array([1.0, k, 1.0]) for lp in self._loops00]
        s = self.settings
        for key in ("z_top", "h_min", "h_max"):
            s[key] *= r
        if s["gap_mm"] is not None:
            s["gap_mm"] = float(s["gap_mm"]) * r
        d = self.design.copy()
        d.H *= r
        self.design = RM.pin(d, self.orig, s["te_radius_mm"])
        self._rebuild()
        return r

    def offsets(self):
        """What the extracted sections (the horizontal loops of the original
        XCAD file, at the present full height) have that the model of the
        original leaves out (rudder_modify.original_offsets). The sections
        drawn and written carry them, so they are the extracted sections plus
        the design's change to the model. Kept until the original, its height
        or the TE radius changes."""
        r = self.settings["te_radius_mm"]
        c = self._offsets
        if c is None or c[0] is not self.orig or c[1] is not self.loops0 or c[2] != r:
            c = self._offsets = (self.orig, self.loops0, r,
                                 RM.original_offsets(self.orig, RM.stack_of_loops(self.loops0), r))
        return c[3]

    def _drop_meta(self, curve):
        for name in [n for n in self.meta if n.startswith(curve + ".")]:
            del self.meta[name]

    # ---------------------------------------------------------------- rows
    def curve_rows(self, curve):
        """Rows for the control points C0 .. Cn of one curve, H to the root."""
        cd = self.design.curves[curve]
        n, H = cd.order, self.design.H
        le = curve == "LE"
        unit, digits = (" mm", 3) if le else ("", 5)
        if curve in self.laws:                    # between its laws: the fractions of the way from low to high
            if self.law_defined(curve):
                return [Row("pinned", "", text="set by its laws at every height: no variables")]
            rows = [Row("pinned", "C0", text=f"at H = {H:.2f} mm: {cd.v[0]:.4f} of the way from the low law to "
                                             f"the high one, on the original")]
            for k in range(1, n + 1):
                if k < n:
                    rows.append(Row("var", f"C{k} d", f"{curve}.d{k}", 4))
                rows.append(Row("var", f"C{k} fraction", f"{curve}.f{k}", 4))
            return rows
        rows = [Row("pinned", "C0", text=f"at H = {H:.2f} mm: {cd.v[0]:.{digits}f}{unit}, the original's value")]
        for k in range(1, n + 1):
            if k < n:
                rows.append(Row("var", f"C{k} d", f"{curve}.d{k}", 4))
            if k == 1 and cd.join == "G1":
                rows.append(Row("pinned", "C1 value", text=f"{cd.v[1]:.{digits}f}{unit}, on the original's "
                                                           f"tangent at H"))
            else:
                rows.append(Row("var", f"C{k} {'dx' if le else 'value'}" + (" (root)" if k == n else ""),
                                f"{curve}.{'dx' if le else 'v'}{k}", digits))
        return rows

    def row_info(self, name):
        """Where a variable's control point sits (height, mm)."""
        if name == "H":
            return f"max {self.settings['z_top']:.1f}"
        curve, slot = name.split(".")
        cd = self.design.curves[curve]
        k = int(slot.lstrip("dxvf"))
        return f"y {cd.s[k] * self.design.H:.2f}"

    def n_free(self, curve=None):
        names = [n for n in self.space.all_names if curve is None or n.startswith(curve + ".")]
        return sum(1 for n in names if self.varies(n)), len(names)

    def summary(self):
        """The line under the title."""
        st = self.settings
        return (f"{self.free_text()}; H {self.design.H:.2f} mm in [{st['h_min']:.4g}, {st['h_max']:.4g}]; "
                f"full height {self.span:.1f} mm; sections of degree {self.degree}")

    def describe(self, curve):
        return RM.describe(curve)

    def order(self, curve):
        return self.design.curves[curve].order

    # ---------------------------------------------------------------- preview
    def preview(self, skeleton=False):
        """What the live views draw: the pinned design, its problems, its
        warnings (the relations of dependent variables that do not hold, what
        the bounding laws leave open, the modified rudder inside the original
        by more than the tolerance), the curves and, for those between laws,
        their bands (low, high), N_VIEW sections from the root to H, the
        tracks of the section control points along the span, how far the
        rudder goes inside the original ("inside": rudder_modify.
        inside_original's result, None when not measured), and
        (skeleton=True) the loops of the 3D sections tab."""
        t0 = time.time()
        d = self.design
        s = self.settings
        r = s["te_radius_mm"]
        problems = RM.design_problems(d, self.orig, s["n_sections"], r)
        yy = np.linspace(0.0, d.H, 160)
        curves, bands, _ = RM.law_state(d, self.orig, yy, r)
        warnings = self.relation_warnings() + RM.law_warnings(d, self.orig, s["n_sections"], r)
        inside = None
        if s.get("keep_inside") and not problems:
            inside = RM.inside_original(d, self.orig, s["n_sections"], r)
            if inside["depth"] > s["inside_tol_mm"]:
                warnings.append(f"the modified rudder lies inside the original by up to {inside['depth']:.2f} mm "
                                f"(at {100.0 * inside['x_c']:.0f} % of the original's chord, height "
                                f"{inside['y']:.1f} mm)")
        try:
            sections = RM.build_sections(d, self.orig, np.linspace(0.0, d.H, N_VIEW), s["num_pts"],
                                         s["te_radius_mm"], offsets=self.offsets())
        except ValueError as exc:
            sections = str(exc)
            if not problems:                  # the model builds, the sections as written do not (too thin)
                problems = [sections]
        out = {"design": d, "problems": problems, "warnings": warnings, "yy": yy, "curves": curves,
               "bands": bands, "inside": inside, "sections": sections, "tracks": self.tracks(d)}
        if skeleton:
            out["skeleton"] = self.skeleton(problems)
        out["seconds"] = time.time() - t0
        return out

    def tracks(self, d, n=25):
        """Where each section control point P0 .. Pn sits along the span, at n
        heights from the root to H: (n, degree + 1, 3) as x, z (thickness) and
        y, mm (the polygon scaled by the sharp chord, from the LE)."""
        ys = np.linspace(0.0, d.H, n)
        val = RM.curve_values(d, ys, self.orig, self.settings["te_radius_mm"])
        ctrl = BS.polygon_from_values(val, d.degree)
        chord = self.orig.x_te(ys) - val["LE"]
        cs = RM.sharp_chord(ctrl, chord, self.settings["te_radius_mm"])   # a design with problems: its chord
        x = val["LE"][:, None] + ctrl[:, :, 0] * cs[:, None]
        return np.stack((x, ctrl[:, :, 1] * cs[:, None], np.repeat(ys[:, None], d.degree + 1, axis=1)), axis=2)

    def skeleton(self, problems=None):
        """The loops of the 3D view, working frame (mm): 'modified' (the
        n_sections sections from the root to H, as XCAD gets them; none while
        the design has problems), 'cut' (the section at H) and 'unchanged'
        (the original loops kept above H: every few horizontal ones, the tip
        section and the cap). A section that cannot be written is added to
        problems."""
        d, s = self.design, self.settings
        if problems is None:
            problems = RM.design_problems(d, self.orig, s["n_sections"], s["te_radius_mm"])
        mod = []
        if not problems:
            try:
                secs = RM.modified_sections(d, self.orig, s["n_sections"], s["num_pts"], s["te_radius_mm"],
                                            self.offsets())
                mod = [sec.loop() for sec in secs]
            except ValueError as exc:         # a section too thin to write: a problem like the others
                problems.append(str(exc))
        gap = d.H / (s["n_sections"] - 1) if s["gap_mm"] is None else float(s["gap_mm"])
        flat = [lp for lp in self.loops0 if np.ptp(lp[:, 1]) < 1e-9 and lp[0, 1] >= d.H + gap - 1e-9]
        tip = [lp for lp in self.loops0 if np.ptp(lp[:, 1]) >= 1e-9 and lp[:, 1].min() >= d.H - 1e-9]
        step = max(1, int(np.ceil(len(flat) / SKELETON_UNCHANGED)))
        flat = flat[::step] + ([flat[-1]] if flat and (len(flat) - 1) % step else [])
        if not mod:
            try:
                cut = [RM.section_at(d, self.orig, d.H, s["num_pts"], s["te_radius_mm"],
                                     offsets=self.offsets()).loop()]
            except ValueError:
                cut = []
            return {"modified": [], "cut": cut, "unchanged": flat + tip}
        return {"modified": mod[:-1], "cut": mod[-1:], "unchanged": flat + tip}

    def views(self, fig):
        return RudderViews(self, fig)

    def skeleton_view(self, fig):
        return SkeletonView(self, fig)

    # ---------------------------------------------------------------- output
    def free_space(self):
        """The design space with the unticked variables held fixed and the
        dependent ones' relations: the one an optimiser gets."""
        fixed = {n: self.values[n] for n in self.space.all_names if not self.meta[n]["free"]}
        return self.related(RM.DesignSpace(
            self.orig, self.orders, self.join,
            bounds={n: (self.meta[n]["lo"], self.meta[n]["hi"]) for n in self.space.all_names},
            h_min=self.settings["h_min"], h_max=self.settings["h_max"], fixed=fixed, laws=self.laws,
            te_radius_mm=self.settings["te_radius_mm"]))

    def _component(self, path, name=None):
        """The set-up as the component file at path would hold it (rudder_modify.component)."""
        st = self.settings
        params = RM.RudderParams({k: os.path.abspath(self.files[k]) for k in RM.FILE_KEYS}, self.degree, self.span,
                                 dict(st["fit_orders"]), bool(st["fit_free_heights"]))
        return RM.component(path, self.design, self.free_space(), params,
                            {k: st[q] for k, q in FILE_SETTINGS.items()}, name, self.notes)

    def save_file(self, path):
        """Write the set-up as a component file of kind rudder_h (xgeom_files.py): the original's files
        (relative to the file), the section degree, the full height, the settings (the number of sections and
        of points a section, the TE radius, the half body, the strips, the original as the lower bound, the gap
        above H to the original's first section kept, the XCAD file's units), each
        curve's points with its join at H or its two laws, and every variable's value, bounds, free flag and
        relation. load_params reads it back, rudder_modify.load_component for an optimiser; it is the file in
        use then. An unchanged set-up saves to the same bytes."""
        XF.write_component(path, self._component(path))
        self.file = os.path.abspath(path)
        return path

    def load_params(self, path):
        """Take over a set-up (a component file of kind rudder_h, written by save_file or an XCAD run),
        whatever the adapter holds now: the original's files and fit when they are others, the section degree,
        every curve's order and join or bounding laws, every variable's value, bounds and free flag, the H
        bounds, the full height, and the settings saved with it. A file that is not such a set-up raises a
        ValueError that says why (an old JSON set-up is named as one), and so does one that cannot be taken
        over; the adapter is then as it was."""
        comp = XF.read_component(path)
        p, st = RM.component_params(comp)
        name = os.path.basename(path)
        keep, settings, meta = dict(self.__dict__), dict(self.settings), copy.deepcopy(self.meta)
        try:
            for k, q in FILE_SETTINGS.items():           # the file's, else the defaults: not modify_control's
                self.settings[q] = st[k] if k in st else RM.DEFAULT_SETTINGS[k]
            fit = (dict(p.fit_orders), bool(p.fit_free_heights))
            other = any(_same_file(p.files[k], self.files.get(k)) is False for k in RM.FILE_KEYS)
            if other or fit != (dict(self.settings["fit_orders"]), bool(self.settings["fit_free_heights"])):
                self.settings["fit_orders"], self.settings["fit_free_heights"] = fit     # another rudder, or fit
                self.meta, self.laws = {}, {}
                self._load_files(p.files, p.degree)
                self.orders = {c: max(RM.DEFAULT_ORDER, self.orig.curves[c].order) for c in self.orig.names}
                self.join = {c: "G1" for c in self.orig.names}
                self.design = RM.baseline_design(self.orig, self.settings["h_max"], self.orders, self.join)
            self._apply_scale(1.0 if p.span is None else p.span / self.span0)            # its full height
            self.settings["gap_mm"] = st.get("gap_mm", RM.DEFAULT_SETTINGS["gap_mm"])    # saved at that height
            space, design = RM.component_design(comp, self.orig.at_degree(p.degree), self.settings["te_radius_mm"])
            self.orig = space.orig
            self.orders, self.join, self.design = dict(space.orders), dict(space.join), design
            self.laws = dict(space.laws)
            self.meta = self.meta_of(space)                  # bounds, free flags, the dependent ones' relations
            self.settings["h_min"], self.settings["h_max"] = self.meta["H"]["lo"], self.meta["H"]["hi"]
            self._rebuild()
            self.file, self.notes = os.path.abspath(path), list(comp.notes)
            self.mark_loaded()
        except Exception as exc:                             # as it was: nothing of the file is kept
            self.__dict__.clear()
            self.__dict__.update(keep)
            self.settings.clear()
            self.settings.update(settings)
            self.meta = meta
            raise ValueError(f"{name} could not be taken as a rudder set-up ({type(exc).__name__}: {exc}); "
                             f"the design is as it was") from exc

    def mark_loaded(self):
        """The design as it stands is what reset goes back to: the rudder as it starts, or as a set-up gives
        it (load_params)."""
        self._loaded = (self.design.copy(), self.orig)

    def reset(self):
        """Every variable back to the value the set-up gives (the design as it was loaded; without a set-up,
        the rudder as it started: the original), whatever was moved since. What was changed about the curves
        since stays, and the loaded design is carried over to it as each of those changes carries a design:
        the full height (H in proportion), the sections' degree (change_degree), a curve's bounding laws
        (with_laws), its number of control points (refit_curve) and its join at H. Bounds, free flags and
        relations stay as they are (the dependent variables follow), so a value may then lie outside bounds
        narrowed since. Returns what was done, for the status bar."""
        te = self.settings["te_radius_mm"]
        d, orig = self._loaded[0].copy(), self._loaded[1]
        changed = []
        r = self.orig.scale / orig.scale
        if abs(r - 1.0) > 1e-12:                             # stretched in height since
            orig = orig.scaled(r)
            d.H *= r
            d = RM.pin(d, orig, te)
        if orig.degree != self.degree:                       # section control points added or removed since
            for c in list(d.laws):                           # laws name the curves of a degree: off first
                d = RM.with_laws(d, orig, c, None, None, te)
            d = RM.change_degree(d, orig, self.degree)[0]
            changed += [c for c in self.orig.names if c != "LE"]
        orig = self.orig                                     # the same original now; the adapter's own from here
        for c in orig.names:
            if d.laws.get(c) != self.laws.get(c):
                d = RM.with_laws(d, orig, c, *self.laws.get(c, (None, None)), te, order=self.orders[c])
                changed.append(c)
        for c in orig.names:
            if c in self.space.defined:                      # its laws are the curve: no control points
                continue
            if d.curves[c].order != self.orders[c]:
                d = RM.refit_curve(d, orig, c, self.orders[c], te_radius_mm=te)
                changed.append(c)
            if c not in self.laws and d.curves[c].join != self.join[c]:
                d.curves[c].join = self.join[c]
                changed.append(c)
        self.design = RM.pin(d, orig, te)
        self._rebuild()
        return self.reset_text([c for c in orig.names if c in changed],
                               "the value the file gives" if self.file else "the value it started with")

    def xcad_task(self, case, plot=None, cad=True, half=None):
        """A function that writes the case as the design is now (rudder_modify.
        write_case: the XCAD file, its modified sections the extracted ones
        plus the design's change to the model; the section table, the thickness
        format when it applies, the design JSON, plus <case>.txt, the set-up
        as a component file), then lofts
        the XCAD file into a solid (xcad_loft) and writes it as STEP next to
        it: one loft through all the sections when every curve is tangent at H,
        else two (xcad_loft.loft_split: the sections up to H and those from H
        on, each lofted on its own and joined at the H section, so the surface
        keeps the turn the free curves make there; nine patches and the root).
        The state is copied here, so the function can run off the GUI
        thread while the sliders move on. It returns a dict: the case, its
        report, the loft result and the STEP path."""
        import xcad_loft as XL
        s = dict(self.settings)
        plot = s["plot"] if plot is None else bool(plot)
        half = bool(s.get("half", False)) if half is None else bool(half)
        design, space = self.design.copy(), self.free_space()
        orig, stack, out_dir, xcad0 = self.orig, self.stack, self.out_dir, self.files["xcad_original"]
        setup = os.path.join(out_dir, f"{case}.txt")
        comp = self._component(setup, case)                                # the set-up as it is now

        split = any(c.join == "G0" for c in design.curves.values())        # not tangent at H: two lofts

        def run():
            t0 = time.time()
            res = RM.write_case(out_dir, case, design, orig, xcad0, s["n_sections"], s["num_pts"],
                                s["te_radius_mm"], s["gap_mm"], s["xcad_units"], stack=stack, plot=plot,
                                space=space, h_min=s["h_min"], h_max=s["h_max"])
            res["paths"]["component"] = XF.write_component(setup, comp)
            out = {"case": res, "report": RM.case_report(res, orig, stack), "t_case": time.time() - t0,
                   "loft": None, "step": None, "cad_error": None}
            if not cad:
                return out
            if not XL.occ_available():
                out["cad_error"] = "no OCCT binding (pythonocc-core or cadquery-ocp): no solid"
                return out
            loops = XL.read_loops(res["paths"]["xcad"], s["xcad_units"])
            kw = dict(strip_frac=s.get("strip_frac"), half=half, tip_drop=s.get("tip_drop", XL.TIP_DROP))
            if split:                                                # two lofts joined at the H section
                try:
                    loft = XL.loft_split(loops, res["xcad"]["n_modified"] - 1, **kw)
                except ValueError as exc:
                    raise ValueError(f"not tangent at H, so the rudder is lofted below and above H on its own: "
                                     f"{exc} (lower H, or tick tangent at H for one loft)") from exc
            else:
                loft = XL.loft_loops(loops, **kw)
            step = os.path.splitext(res["paths"]["xcad"])[0] + ".step"
            XL.write_step(loft.shape, step)
            out.update(loft=loft, step=step)
            return out
        return run

    def build_xcad(self, case, plot=False, cad=True, half=None):
        """xcad_task(case, plot, cad, half)(), in one go."""
        return self.xcad_task(case, plot, cad, half)()

    def build_task(self, case, half=None):
        """xcad_task(case) for the tool's XCAD button: its result also carries
        the status line ('message', 'error') and the file the viewer opens
        ('view'). half overrides the half-body setting (the vehicle builds
        full bodies)."""
        run = self.xcad_task(case, half=half)

        def task():
            out = run()
            msg = os.path.basename(out["case"]["paths"]["xcad"])
            folded = False
            if out["loft"] is not None:
                lr = out["loft"]
                msg += (f", {os.path.basename(out['step'])} ({'half body, ' if lr.half else ''}solid "
                        f"{'valid' if lr.valid else 'NOT valid'}, {lr.volume / 1e3:.2f} cm^3"
                        + ("; not tangent at H: lofted below and above H on their own, joined there, nine "
                           "patches" if lr.joint else "") + "); OCC viewer shows it")
                for _, jump, lo, hi, _, _ in lr.steps:     # a step left in the loops (another TE radius, say)
                    msg += (f"; the {jump:.2f} mm step between the modified and the original sections eased out "
                            f"over " + " and ".join(t for t in (f"{lo:.0f} mm below it" if lo else "",
                                                                 f"{hi:.0f} mm above" if hi else "") if t))
                if lr.tip_blend[1] > 0.0:                  # the cap's edge rounding blended (xcad_loft.CAP_BLEND)
                    msg += f"; the cap's rounding blended, the cap moved by up to {lr.tip_blend[1]:.3f} mm"
                folded = lr.tip_angle <= 0.0               # the tip patch's lines cross (xcad_loft._lines_angle)
                if folded:
                    msg += "; the tip patch folds on itself somewhere: look at the tip before meshing"
            if out["cad_error"]:
                msg += "; " + out["cad_error"]
            out.update(message=msg, error=bool(out["cad_error"]), warn=folded, view=out["step"])
            return out
        return task


class RudderViews:
    """The Design tab: planform, the selected curve (both as the rudder
    stands: x, or the curve's value, across and the height up), and in 3D the
    sections from the root to H with their control polygons (labelled P0 ..
    Pn) and the track of each control point along the span."""

    def __init__(self, adapter, fig):
        self.a = adapter
        self.fig = fig
        gs = fig.add_gridspec(2, 2, width_ratios=[1.0, 1.0], height_ratios=[1.0, 1.3], wspace=0.22, hspace=0.38,
                              left=0.09, right=0.98, top=0.95, bottom=0.03)
        self.ax_plan = fig.add_subplot(gs[0, 0])
        self.ax_curve = fig.add_subplot(gs[0, 1])
        self.ax_sec = fig.add_subplot(gs[1, :], projection="3d")
        self.ax_sec.view_init(elev=28, azim=-58)
        self.box = None                                      # the 3D box's aspect, set when drawn
        keep_fitted(fig, self.ax_sec, lambda: self.box)
        for ax in (self.ax_plan, self.ax_curve):
            ax.grid(True, color=GRID, lw=0.6)
        ax = self.ax_plan
        self.o_le, = ax.plot([], [], "--", color=INK2, lw=1, label="original LE")
        self.o_te, = ax.plot([], [], "-", color=INK2, lw=1, label="TE line (kept)")
        self.sec_lines = [ax.plot([], [], "-", color=GRID, lw=0.8)[0] for _ in range(12)]
        self.le_line, = ax.plot([], [], "-", color=BLUE, lw=2.0, label="LE")
        self.le_poly, = ax.plot([], [], "o--", color=BLUE, lw=0.8, ms=5, mfc="white")
        self.h_line = ax.axhline(0.0, color=RED, ls=":", lw=1)
        self.bound_lines = [ax.axhline(0.0, color=INK2, ls="-.", lw=0.8) for _ in range(2)]   # h_min, h_max
        self.h_text = ax.text(0.5, 0.0, "H", transform=ax.get_yaxis_transform(), ha="center", va="bottom",
                              color=RED, fontsize=8)
        self.prob_text = ax.text(0.02, 0.98, "", transform=ax.transAxes, va="top", ha="left", color=RED, fontsize=8)
        ax.set_xlabel("x (mm)")
        ax.set_ylabel("y, height (mm)")
        ax.set_aspect("equal", adjustable="box")
        ax.legend(loc="upper center", fontsize=7)                 # between the LE and the TE line
        ax.set_title("planform", loc="left", fontsize=10)

        ax = self.ax_curve
        self.c_data, = ax.plot([], [], ".", color=INK2, ms=3, label="original (section fits)")
        self.c_orig, = ax.plot([], [], "-", color=INK2, lw=1)
        self.c_laws = [ax.plot([], [], ls, color=RED, lw=1.0)[0] for _, ls in LAW_STYLE]    # its low and high law
        self.c_banded = None                                 # whether the legend names the laws
        self.c_new, = ax.plot([], [], "-", color=BLUE, lw=2.0, label="design")
        self.c_poly, = ax.plot([], [], "--", color=BLUE, lw=0.8)
        self.c_free, = ax.plot([], [], "o", color=BLUE, ms=6, label="C1 ..: free")
        self.c_fixed, = ax.plot([], [], "o", color=BLUE, ms=6, mfc="white", label="held")
        self.c_pinned, = ax.plot([], [], "s", color=RED, ms=6, mfc="white", label="pinned at H")
        self.c_labels = []
        self.c_h = ax.axhline(0.0, color=RED, ls=":", lw=1)
        ax.set_ylabel("y, height (mm)")
        ax.legend(loc="best", fontsize=7)

    def _points(self, d, curve):
        """The curve's control points split into free / held / pinned, as (y, value); those of a curve between
        bounding laws where their fractions put them between the laws at their own heights."""
        pts = np.column_stack(RM.control_points(d, self.a.orig, curve, self.a.settings["te_radius_mm"]))
        kinds = []
        for k in range(len(pts)):
            vname = f"{curve}.{'f' if curve in d.laws else 'dx' if curve == 'LE' else 'v'}{k}"
            if k == 0 or vname not in self.a.meta:
                kinds.append("pinned")
            else:
                kinds.append("free" if self.a.varies(vname) else "fixed")
        kinds = np.array(kinds)
        return pts, {k: pts[kinds == k] for k in ("free", "fixed", "pinned")}

    def update(self, pv, curve):
        a, o, d = self.a, self.a.orig, pv["design"]
        yy, cv = pv["yy"], pv["curves"]
        m = o.y_rows <= o.z_top + 1e-9                       # the original (its full height may have changed)
        self.o_le.set_data(o.x_le_rows[m], o.y_rows[m])
        self.o_te.set_data(o.x_te_rows[m], o.y_rows[m])
        # planform, as the rudder stands: x across, the height up
        self.le_line.set_data(cv["LE"], yy)
        le_y, le_x = RM.control_points(d, o, "LE", a.settings["te_radius_mm"])
        self.le_poly.set_data(le_x, le_y)
        ys = np.linspace(0.0, d.H, len(self.sec_lines))
        for ln, y, xl in zip(self.sec_lines, ys, np.interp(ys, yy, cv["LE"])):
            ln.set_data([xl, o.x_te([y])[0]], [y, y])
        self.h_line.set_ydata([d.H, d.H])
        self.h_text.set_position((0.5, d.H))
        self.h_text.set_text(f"H = {d.H:.1f} ")
        for ln, key in zip(self.bound_lines, ("h_min", "h_max")):
            ln.set_ydata([a.settings[key]] * 2)
        self.prob_text.set_text("\n".join(p[:90] for p in pv["problems"][:4]))
        self.ax_plan.relim()
        self.ax_plan.autoscale_view()
        # the selected curve
        ax = self.ax_curve
        top = a.settings["h_max"]                            # the curve plot shows heights up to h_max
        if curve == "LE":
            keep = o.y_rows <= top
            self.c_data.set_data(o.x_le_rows[keep], o.y_rows[keep])
            self.c_orig.set_data([], [])
            ax.set_xlabel("x of the LE (mm)")
        else:
            yd, vd = o.data[curve]
            self.c_data.set_data(vd[yd <= top], yd[yd <= top])
            yz = np.linspace(0.0, top, 160)
            self.c_orig.set_data(o.value(curve, yz), yz)
            ax.set_xlabel(f"{curve[-1]} of P{curve[1:-1]} (fraction of the sharp chord)")
        self.c_new.set_data(cv[curve], yy)                   # as the rudder stands: the value across, the height up
        band = pv.get("bands", {}).get(curve)                # between bounding laws: the two drawn
        for ln, (side, _), k in zip(self.c_laws, LAW_STYLE, (0, 1)):
            ln.set_data((band[k], yy) if band else ([], []))
            ln.set_label(f"{side} law" if band else "_nolegend_")
        if bool(band) != self.c_banded:
            self.c_banded = bool(band)
            ax.legend(loc="best", fontsize=7)
        pts, P = self._points(d, curve)
        self.c_poly.set_data(pts[:, 1], pts[:, 0])
        for key, ln in (("free", self.c_free), ("fixed", self.c_fixed), ("pinned", self.c_pinned)):
            ln.set_data(P[key][:, 1], P[key][:, 0])
        for t in self.c_labels:
            t.remove()
        y_hi = 1.05 * top
        ax.set_ylim(-0.03 * top, y_hi)
        self.c_h.set_ydata([d.H, d.H])
        ax.set_title(f"curve {curve}" + ("" if curve == "LE" else f": {curve[-1]} of P{curve[1:-1]}")
                     + " against the height", loc="left", fontsize=10)
        shown = np.concatenate([np.asarray(ln.get_xdata(), dtype=float) for ln in
                                (self.c_data, self.c_orig, self.c_new, self.c_poly, *self.c_laws)
                                if len(ln.get_xdata())])
        shown = shown[np.isfinite(shown)]
        lo, hi = float(shown.min()), float(shown.max())
        pad = max(0.08 * (hi - lo), 0.5 if curve == "LE" else 0.005)    # a flat curve still gets a readable range
        ax.set_xlim(lo - pad, hi + pad)
        ax.ticklabel_format(axis="x", useOffset=False)
        from matplotlib.ticker import MaxNLocator
        ax.xaxis.set_major_locator(MaxNLocator(5))           # the values' long labels side by side
        self.c_labels = []                   # near the top below the point, near the right edge to its left
        for k, (y, v) in enumerate(pts):
            high, right = y > 0.8 * y_hi, v > hi - 0.15 * (hi - lo + 2 * pad)
            self.c_labels.append(ax.annotate(f"C{k}", (v, y), textcoords="offset points", fontsize=8, color=BLUE,
                                             xytext=(-6 if right else 6, -6 if high else 4),
                                             ha="right" if right else "left", va="top" if high else "bottom"))
        self._draw_sections(pv, curve)

    def _draw_sections(self, pv, curve):
        """The 3D panel: N_VIEW sections at their heights (dashed grey: the
        original there), each with its control polygon; the track of every
        control point along the span (grey), the one being edited in red with
        its position on each section and a bar along the coordinate (x or z)
        at the root."""
        ax, a, d = self.ax_sec, self.a, pv["design"]
        elev, azim, roll = ax.elev, ax.azim, ax.roll
        ax.cla()
        ax.view_init(elev=elev, azim=azim, roll=roll)
        ax.tick_params(labelsize=8)
        sel = 0 if curve == "LE" else int(curve[1:-1])
        tracks = pv["tracks"]
        from matplotlib.ticker import MaxNLocator
        for i in range(tracks.shape[1]):
            t = tracks[:, i]
            ax.plot(t[:, 0], t[:, 1], t[:, 2], color=RED if i == sel else GREY, lw=2.2 if i == sel else 0.8)
        pts = [tracks.reshape(-1, 3)]
        secs = pv["sections"]
        if isinstance(secs, str):
            ax.text2D(0.01, 0.97, secs[:150], transform=ax.transAxes, color=RED, fontsize=8, va="top")
        else:
            for sec, col in zip(secs, SECTION_COLORS):
                lp = sec.loop()                                   # working frame: x, y height, z
                ax.plot(lp[:, 0], lp[:, 2], lp[:, 1], color=col, lw=1.5)
                x_le_o, xy_o = RM.original_section_at(a.stack, sec.y)
                orig_pts = np.column_stack((x_le_o + xy_o[:, 0], xy_o[:, 1], np.full(len(xy_o), sec.y)))
                ax.plot(orig_pts[:, 0], orig_pts[:, 1], orig_pts[:, 2], "--", color=GREY, lw=0.7)
                pts.append(orig_pts)
                cp = np.column_stack((sec.x_le + sec.ctrl[:, 0] * sec.cs, sec.ctrl[:, 1] * sec.cs))
                ax.plot(cp[:, 0], cp[:, 1], np.full(len(cp), sec.y), "o:", color=col, lw=0.9, ms=3.5, mfc="white")
                ax.plot([cp[sel, 0]], [cp[sel, 1]], [sec.y], "o", color=RED, ms=6)
                pts.append(np.column_stack((lp[:, 0], lp[:, 2], lp[:, 1])))
            root = secs[0]
            cp = np.column_stack((root.x_le + root.ctrl[:, 0] * root.cs, root.ctrl[:, 1] * root.cs))
            for i, (x, z) in enumerate(cp):
                ax.text(x, z + 1.5, root.y, f"P{i}", color=RED if i == sel else BLUE, fontsize=9)
            x, z = cp[sel]
            if curve == "LE" or curve.endswith("x"):
                bar = np.array([[x - 10.0, z, root.y], [x + 10.0, z, root.y]])
            else:
                bar = np.array([[x, z - 6.0, root.y], [x, z + 6.0, root.y]])
            ax.plot(bar[:, 0], bar[:, 1], bar[:, 2], color=RED, lw=3)
            pts.append(bar)
        # 3D lines are not clipped: the limits take in everything drawn, and the box is fitted to the panel
        p = np.vstack(pts)
        lo, hi = p.min(axis=0), p.max(axis=0)
        pad = 0.03 * (hi - lo)
        lo, hi = lo - pad, hi + pad
        ax.set_xlim(lo[0], hi[0])
        ax.set_ylim(lo[1], hi[1])
        ax.set_zlim(lo[2], hi[2])
        self.box = np.maximum(hi - lo, 1e-9) * [1.0, Z_STRETCH, 1.0]
        fit_box(ax, self.fig, self.box)
        ax.yaxis.set_major_locator(MaxNLocator(4))
        ax.set_xlabel("x (mm)")
        ax.set_ylabel(f"z (mm, x{Z_STRETCH:g})")
        ax.set_zlabel("y (mm)")
        what = "LE x" if curve == "LE" else f"P{sel} {curve[-1]}"
        ax.set_title(f"sections 0 .. H with control polygons P0 .. P{d.degree} (dashed: the original)\n"
                     f"grey: each control point along the span, red: {what}; thickness x{Z_STRETCH:g}, drag to turn",
                     fontsize=9)


class SkeletonView:
    """The 3D tab: the rudder as its sections (XCAD frame: x chordwise, the
    height up), modified below H in blue, the section at H (the cut) in red,
    the unchanged original above in grey."""

    def __init__(self, adapter, fig):
        from mpl_toolkits.mplot3d.art3d import Line3DCollection
        self.a = adapter
        self.ax = ax = fig.add_subplot(111, projection="3d")
        fig.subplots_adjust(left=0, right=1, bottom=0, top=1)
        self.col = {k: Line3DCollection([np.zeros((2, 3))], colors=c, linewidths=w)
                    for k, c, w in (("unchanged", GREY, 0.6), ("modified", BLUE, 0.8), ("cut", RED, 2.0))}
        for c in self.col.values():
            ax.add_collection3d(c)
        ax.set_xlabel("x (mm)")
        ax.set_ylabel("z (mm)")
        ax.set_zlabel("y, height (mm)")
        ax.view_init(elev=22, azim=-55)
        from matplotlib.ticker import MaxNLocator
        ax.yaxis.set_major_locator(MaxNLocator(3))
        self.text = ax.text2D(0.02, 0.97, "", transform=ax.transAxes, fontsize=9, va="top")

    @staticmethod
    def _frame(lp, every=2):
        q = lp[::every]
        return np.column_stack((q[:, 0], -q[:, 2], q[:, 1]))

    def update(self, pv):
        sk = pv["skeleton"]
        segs = {k: [self._frame(lp) for lp in sk[k]] for k in self.col}
        for k, c in self.col.items():
            c.set_segments(segs[k])
        allp = np.vstack(self.a.loops0)                     # the whole rudder at its full height
        box = np.array([allp.min(axis=0), allp.max(axis=0)])
        f = np.vstack([s for v in segs.values() for s in v] + [self._frame(box, 1)])
        lo, hi = f.min(axis=0), f.max(axis=0)
        self.ax.set_xlim(lo[0], hi[0])
        self.ax.set_ylim(lo[1], hi[1])
        self.ax.set_zlim(lo[2], hi[2])
        self.ax.set_box_aspect(np.maximum(hi - lo, 1e-9))
        n = {k: len(sk[k]) for k in ("modified", "cut", "unchanged")}
        msg = (f"{n['modified'] + n['cut']} modified sections (blue, the cut at H in red), "
               f"{n['unchanged']} original loops above (grey)")
        if pv["problems"]:
            msg += "\nno modified sections: " + pv["problems"][0][:100]
        self.text.set_text(msg)
