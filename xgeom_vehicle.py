"""
xgeom_vehicle.py

The vehicle in the XGeom design tool (xgeom_tool.py, its Vehicle tab): the hull (xgeom_hull) with the propeller
(xgeom_blade) and the rudder (xgeom_rudder) mounted at its stern, the fins and the pair of wings (xgeom_wing) on
it, each drawn from its adapter's design as it stands. The frame is the hull's: x from the nose aft (m), y to
starboard, z up.

Placement (Placement, the Vehicle tab's settings). Positions along the hull are fractions of its length, x/L:
0 the nose (a body without a nose: its front, the cut), 1 the hull's aft end (13 Nov 2026, the user: "a lot more
intuitive, like hub starts at 1"):
    prop_x         where the propeller's hub starts (its forward end) on the axis, x/L; the blades follow at the
                   hub's own offset, scaled with the propeller. 1: the hub's base on the hull's aft end (a hull
                   that ends where the hub begins). Default where the hub sits flush on the hull: the last x
                   where the hull's section is as wide as the hub's forward end (1 when the hull ends at least
                   as wide; on a hull that closes on the axis, where the tail narrows to the hub's radius)
    prop_d         the propeller's diameter in the vehicle (m): the blade design is scaled to it (its hub too);
                   default the design's own diameter when it is no larger than the hull's depth or breadth (the
                   larger), else half of that
    props          1 (the propeller on the vehicle; default) or 0 (none: the hull and its appendages alone; 1 Dec
                   2026, the user: the propeller set to 0 as the rudders, fins and wings can be)
    rudder_x       where the rudder root's trailing edge sits on the hull (with rudder_rake set: where its TE
                   line meets the hull), x/L (0 to 1); default the end of the tail (the start of the cap; with no
                   cap 5 % of L ahead of the end), further forward if the blades reach there: a quarter of the
                   propeller's diameter clear of them
    rudder_angle   the first rudder's, around the axis from the top towards starboard (deg): 0 above, 90 to
                   starboard, 180 under the stern (default)
    rudders        how many, 0 (none) to MAX_RUDDERS (12), evenly spaced around the axis (360/N deg apart); default
                   4, a cross with one under the stern
    rudder_scale   the rudder (mm) to the hull's metres: 1 keeps its size (default)
    rudder_rake    None (default): each rudder pitched to the hull's slope (below); a number (deg): the rudder's
                   own angle, its TE line that far from square to the axis, positive with its top aft (0: the TE
                   square to the axis, as stern planes often are)
    fin_x          where the fins' root LE sits on the hull, x/L; default a tenth of the way along the middle body
    fins           how many, 0 (none) to MAX_RUDDERS, evenly spaced around the axis from fin_angle (deg, as
                   rudder_angle; default 1 at 0, on top)
    fin_scale      the fin (mm) to the hull's metres (default 1)
    wing_x         where the wings' root LE sits on the hull, x/L; default a quarter of the way along the middle
                   body
    wings          2 (the pair) or 0 (none)
    wing_angle     the starboard wing's angle around the axis from the top (deg, 0 to 180; default 90, level); the
                   port wing is its mirror image (y to -y): the same dihedral, camber and pitch on both sides
    wing_scale     the wing (mm) to the hull's metres (default 1)
    view           "vehicle" the whole of it, "stern" from the start of the tail
The propeller's frame (para.py's) has x downstream, as the hull's, so it is moved and scaled only. The rudder's
frame (x chordwise from the LE, y the height from the root, z the thickness) is turned so that its height points
away from the axis at its angle, and pitched in that half-plane so that its root follows the hull (place_rudder):
the root's TE sits on the hull at the x set and its LE on the hull one root chord ahead, along the hull's profile
at the rudder's angle (root_on_hull). The pitch, the angle of the root chord to the axis, is the hull's slope
under the root; it follows whenever the rudder is moved along x or scaled, or the hull changes. The flat root
still leaves gaps where the hull curves away under it (across its thickness, and along the chord where the
profile is concave): a copy of the root section is extruded inwards, along the rudder's height, by the largest
of them plus ROOT_OVERLAP of the root chord (root_gaps), so the rudder meets the hull with no opening. Where the
profile is convex the root dips a little into the hull between its LE and TE.
Every root is checked on the hull it is added to (4 Dec 2026, the user: a root section not completely on or
inside the body must never pass): the inner end of the root extrusion, the whole root section moved in by the
extrusion's depth, must lie inside the hull at every point (inside_hull). A root that reaches past the hull's
end, is wider than the hull there, or whose extrusion comes out of the hull again, is a problem (assemble's
info['problems']: the Vehicle tab says so in red and builds no Vehicle CAD). A propeller whose hub is not
joined to the hull, or is wider than the hull where it starts, is a warning (info['warnings']).
With rudder_rake set, the rudder's angle is the user's instead: its TE line (the rudder's TE line, which every
design keeps) stands at the rake from square to the axis in the half-plane and meets the hull's profile at the
x set; the rudder slides along that line until its root rests on the hull (the root's closest point on it, the
rest above), and the root section is extruded along the TE line by the largest gap under it plus ROOT_OVERLAP
of the root chord, so that it meets the hull fully and the TE runs straight into the hull at x. The pitch is then
the rake less the TE line's own angle in the rudder's frame.
Fins and wings sit on the hull the same way, their frame (x chordwise, y the span, z across, positive on the
cambered side) as the rudder's, the root's LE on the hull at the x set and its TE one root chord aft along the
profile (root_from_le); their own pitch (the root section's) comes on top of the hull's slope. A wing's z points
up for any angle between 0 and 180 deg, so the starboard wing's camber and pitch are a wing's; the port wing is
its mirror image.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

import hull_modify as HM
from xgeom_common import AQUA, BLUE, GREY, INK2, ORANGE, fit_box, keep_fitted
from xgeom_hull import short_ticks

EXTRUSION = "#a8461c"            # the rudders' root extrusions, a darker orange
VIOLET = "#7d52c6"               # the fins
COLLECTIONS = (("hull", GREY, 0.5), ("hub", INK2, 0.8), ("blades", BLUE, 0.6), ("rudders", ORANGE, 0.6),
               ("roots", EXTRUSION, 0.8), ("fins", VIOLET, 0.6), ("fin_roots", "#4a2d82", 0.8),
               ("wings", AQUA, 0.6), ("wing_roots", "#0b5e43", 0.8))
ROOT_OVERLAP = 0.02              # the root extrusion reaches this fraction of the root chord into the hull
THICKNESS_FRACTIONS = np.linspace(-1.0, 1.0, 9)    # across each rudder point's thickness, the chord line included
LOOPS = 30                       # rudder loops drawn, evenly from the root to the cap
MAX_RUDDERS = 12
BLADE_EVERY = 4                  # every 4th section of the XCAD points file (and the last) per blade
OWNS = {"hull": ("hull",), "blade": ("blades", "hub"), "rudder": ("rudders", "roots"), "fin": ("fins", "fin_roots"),
        "wing": ("wings", "wing_roots")}                                                    # a component's lines
COUNTS = {"blade": "props", "rudder": "rudders", "fin": "fins", "wing": "wings"}   # each one's count in the placement
PLACED = ("x_le", "x_te", "rho_le", "rho_te", "pitch", "gap", "depth", "dip", "rake", "x_hull",
          "slope")                                                       # per appendage, from place_rudder
MAX_RAKE = 60.0                  # a set TE rake lies within +- this (deg)
HUB_STEP = 0.01                  # a hub's forward end wider than the hull there by more than this: a warning


@dataclass
class Placement:
    prop_x: float = 1.0
    prop_d: float = 0.25
    props: int = 1
    rudder_x: float = 0.95
    rudder_angle: float = 180.0
    rudders: int = 4
    rudder_scale: float = 1.0
    rudder_rake: float | None = None
    fin_x: float = 0.3
    fins: int = 1
    fin_angle: float = 0.0
    fin_scale: float = 1.0
    wing_x: float = 0.4
    wings: int = 2
    wing_angle: float = 90.0
    wing_scale: float = 1.0
    view: str = "vehicle"


# --------------------------------------------------------------------------
# Each component's lines in its own frame, from its adapter
# --------------------------------------------------------------------------

def hull_part(ad, n=13, k=73, lines=8):
    """The hull (m): sections at n stations per curved part and `lines` lines along it."""
    d = ad.design
    secs = [np.vstack((s, s[:1])) for s in HM.section_points(d, HM.stations_x(d, n), k - 1)]
    x = HM.stations_x(d, 101)
    r, rp = d.radius("r", x), d.radius("rp", x)
    along = [np.column_stack((x, rp * np.cos(t), r * np.sin(t)))
             for t in np.linspace(0.0, 2.0 * np.pi, int(lines), endpoint=False)]
    return {"design": d, "lines": secs + along, "problems": HM.design_problems(d)}


def blade_part(ad, every=BLADE_EVERY):
    """One blade (m, the MSc frame): para.py's sections at every few stations of the XCAD points file and the
    last; the blade count, the diameter, the hub's radius and height; the design's problems and warnings."""
    import blade_modify as BM
    d, p = ad.design, ad.params
    out = {"design": d, "blades": int(p.blades), "diameter": float(d.diameter),
           "hub": (float(d.hub_radius), float(d.hub_height)), "hub_outline": d.hub.outline(),
           "hub_record": {"shape": d.hub_shape, "base_mm": 1000.0 * float(d.hub.base),
                          "top_mm": None if d.hub.top is None else 1000.0 * float(d.hub.top),
                          "height_mm": 1000.0 * float(d.hub_height), "x_base_mm": 1000.0 * float(d.hub.x_base),
                          "root_radius_mm": 1000.0 * float(d.hub_radius),
                          "root_extension_mm": 1000.0 * BM.root_extension(d, p)},
           "sections": [], "problems": [], "warnings": []}
    try:
        st = ad.stations()
        st = np.unique(np.r_[st[::every], st[-1]])
        out["sections"] = list(BM.blade_points(d, p, st)[0].reshape(-1, 53, 3))
        out["problems"], out["warnings"] = BM.design_checks(d, p, ad.settings["clearance_mm"], hub=ad.settings["hub"])
    except Exception as exc:
        out["problems"].append(f"{type(exc).__name__}: {exc}")
    return out


def rudder_part(ad, n=LOOPS, every=2):
    """The rudder (mm, its working frame: x chordwise, y the height, z the thickness): n of the loops of its
    3D sections tab (modified below H, the cut, the original above with the tip and the cap), evenly from the
    root to the top, every other point; the whole root loop (the lowest) and its x range; the slope dx/dy of
    its TE line (te_slope, the least-squares line through the original's TE rows); the design's problems. A
    planar rudder (xgeom_wing.PlanarRudderAdapter): wing_part, its TE line's slope from the design."""
    if getattr(ad, "role", None) is not None:
        return planar_rudder_part(ad, n)
    import rudder_modify as RM
    d, s = ad.design, ad.settings
    problems = RM.design_problems(d, ad.orig, s["n_sections"], s["te_radius_mm"])
    sk = ad.skeleton(problems)
    loops = sorted(sk["modified"] + sk["cut"] + sk["unchanged"], key=lambda lp: float(lp[:, 1].mean()))
    root = loops[0]
    keep = np.unique(np.linspace(0, len(loops) - 1, min(n, len(loops))).round().astype(int))
    loops = [np.vstack((loops[i][::every], loops[i][:1])) for i in keep]
    o = ad.orig                                                   # the TE line, kept by every design
    return {"design": d, "loops": loops, "root": root, "root_x": (float(root[:, 0].min()), float(root[:, 0].max())),
            "te_slope": float(np.polyfit(o.y_rows, o.x_te_rows, 1)[0]), "problems": problems}


def wing_part(ad, n=LOOPS):
    """A wing or a fin (mm, its frame: x chordwise, y the span, z across): n of its sections evenly from the
    root to the tip, the root section whole, its x range; the design's problems."""
    import wing_modify as WM
    d, p = ad.design, ad.params
    problems, warnings = WM.design_checks(d, p)
    loops = list(WM.section_loops(d, p, np.linspace(0.0, 1.0, n), 31))
    if p.cap is not None or p.tip_tilt > 0.0:                      # a tilted tip and a cap: a few of their loops
        loops += WM.tip_loops(d, p, 31, 6)
    root = WM.section_loops(d, p, [0.0])[0]
    return {"design": d, "loops": loops, "root": root, "root_x": (float(root[:, 0].min()), float(root[:, 0].max())),
            "problems": problems, "warnings": warnings}


def planar_rudder_part(ad, n=LOOPS):
    """A planar rudder (wing_modify): wing_part, and the slope dx/dy of its TE line (least squares over the
    span: the TE at sweep + the chord's projection, its pitch about ref_xc), which the TE rake rule keeps."""
    out = wing_part(ad, n)
    d, p = ad.design, ad.params
    eta = np.linspace(0.0, 1.0, 41)
    v = d.values(eta)
    th = np.deg2rad(v["pitch"])
    x_te = v["sweep"] + v["chord"] * p.ref_xc + v["chord"] * (1.0 - p.ref_xc) * np.cos(th)
    out["te_slope"] = float(np.polyfit(eta * d.span, x_te, 1)[0])
    return out


PARTS = {"hull": hull_part, "blade": blade_part, "rudder": rudder_part, "fin": wing_part, "wing": wing_part}


# --------------------------------------------------------------------------
# Placing them
# --------------------------------------------------------------------------

def surface_distance(design, x, phi):
    """Distance from the axis to the hull's surface at x (m) in the direction phi (rad, from +z towards +y):
    the elliptical section's r r' / sqrt((r sin phi)^2 + (r' cos phi)^2); 0 off the body."""
    r, rp = design.radius("r", x), design.radius("rp", x)
    den = np.hypot(r * np.sin(phi), rp * np.cos(phi))
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(den > 0.0, r * rp / np.where(den > 0.0, den, 1.0), 0.0)


def surface_height(design, x, w, phi):
    """Where the hull's surface lies along er = (0, sin phi, cos phi) at the lateral offset w along
    et = (0, -cos phi, sin phi), at x (m): the largest s with s er + w et on the elliptical section, the root of
    a s^2 + b s + c = 0 from (y / r')^2 + (z / r)^2 = 1; NaN where that line misses the section (off the body,
    or wider than it). For a circle of radius R: sqrt(R^2 - w^2)."""
    x, w = np.broadcast_arrays(np.asarray(x, dtype=float), np.asarray(w, dtype=float))
    r, rp = design.radius("r", x.ravel()).reshape(x.shape), design.radius("rp", x.ravel()).reshape(x.shape)
    sn, cs = np.sin(phi), np.cos(phi)
    with np.errstate(divide="ignore", invalid="ignore"):
        a = (sn / rp) ** 2 + (cs / r) ** 2
        b = 2.0 * w * sn * cs * (1.0 / r ** 2 - 1.0 / rp ** 2)
        c = w ** 2 * ((cs / rp) ** 2 + (sn / r) ** 2) - 1.0
        disc = b * b - 4.0 * a * c
        s = (-b + np.sqrt(np.where(disc >= 0.0, disc, 0.0))) / (2.0 * a)
    return np.where((r > 0.0) & (rp > 0.0) & (disc >= 0.0), s, np.nan)


def inside_hull(design, pts, tol=1e-9):
    """Which of the points (rows, the hull's frame, m) lie inside the hull or on it: within its length and
    within its elliptical section there ((y / r')^2 + (z / r)^2 <= 1)."""
    pts = np.asarray(pts, dtype=float)
    x = pts[:, 0]
    r, rp = design.radius("r", x), design.radius("rp", x)
    on = (x >= 0.0) & (x <= design.length) & (r > 0.0) & (rp > 0.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        q = (pts[:, 1] / np.where(on, rp, 1.0)) ** 2 + (pts[:, 2] / np.where(on, r, 1.0)) ** 2
    return on & (q <= 1.0 + tol)


def root_on_hull(design, x_te, chord, phi, n=400):
    """The root chord's ends on the hull, in the half-plane of a rudder at the angle phi (rad): the TE on the
    hull's profile there (surface_distance) at x_te (m), the LE the first point ahead of it along the profile a
    chord (m) away (n steps from the TE, then Brent's method). Returns (x_le, rho_le, rho_te), rho the distance
    from the axis. ValueError when x_te is off the hull or the hull ahead of it is shorter than the chord."""
    from scipy.optimize import brentq
    if not 0.0 <= x_te <= design.length:
        raise ValueError(f"the rudder's root TE at x {x_te:.4g} m is off the hull (x 0 to {design.length:.4g} m)")

    def prof(x):
        return surface_distance(design, np.atleast_1d(np.asarray(x, dtype=float)), phi)

    rho_te = float(prof(x_te)[0])

    def f(x):
        return (x_te - x) ** 2 + (prof(x) - rho_te) ** 2 - chord ** 2

    xs = np.linspace(x_te, max(x_te - 1.001 * chord, 0.0), n + 1)    # a little past a chord: a flat profile's LE
    k = np.flatnonzero(f(xs) >= 0.0)
    if not len(k):
        raise ValueError(f"the rudder's root chord ({1000 * chord:.1f} mm) is longer than the hull ahead of its TE")
    x_le = brentq(lambda x: float(f(x)[0]), xs[k[0]], xs[k[0] - 1], xtol=1e-14)
    return x_le, float(prof(x_le)[0]), rho_te


def root_from_le(design, x_le, chord, phi, n=400):
    """root_on_hull from the other end: the LE on the hull's profile at x_le (m), the TE the first point aft of
    it along the profile a chord away. Returns (x_te, rho_le, rho_te). ValueError when x_le is off the hull or
    the hull aft of it is shorter than the chord."""
    from scipy.optimize import brentq
    if not 0.0 <= x_le <= design.length:
        raise ValueError(f"the root LE at x {x_le:.4g} m is off the hull (x 0 to {design.length:.4g} m)")

    def prof(x):
        return surface_distance(design, np.atleast_1d(np.asarray(x, dtype=float)), phi)

    rho_le = float(prof(x_le)[0])

    def f(x):
        return (x - x_le) ** 2 + (prof(x) - rho_le) ** 2 - chord ** 2

    xs = np.linspace(x_le, min(x_le + 1.001 * chord, design.length), n + 1)
    k = np.flatnonzero(f(xs) >= 0.0)
    if not len(k):
        raise ValueError(f"the root chord ({1000 * chord:.1f} mm) is longer than the hull aft of its LE")
    x_te = brentq(lambda x: float(f(x)[0]), xs[k[0] - 1], xs[k[0]], xtol=1e-14)
    return x_te, rho_le, float(prof(x_te)[0])


def root_gaps(design, pts, phi, eh, n=64, iterations=32):
    """The gap under each point (rows, the hull's frame, m) of a rudder at phi (rad), along -eh (its height,
    inwards): the distance to the hull's surface (surface_height) for a point outside the hull, 0 for one on or
    inside it, NaN where the line meets no hull before the axis. The first crossing among n steps, then
    bisection."""
    er = np.array([0.0, np.sin(phi), np.cos(phi)])
    et = np.array([0.0, -np.cos(phi), np.sin(phi)])
    x0, rho0, w = pts[:, 0], pts @ er, pts @ et
    hx, hr = float(eh[0]), float(eh @ er)

    def g(t, i):                       # > 0 while the point moved by t is outside the hull (no hull: outside)
        t = np.asarray(t, dtype=float)
        if t.ndim == 2:
            v = rho0[i, None] - t * hr - surface_height(design, x0[i, None] - t * hx, w[i, None], phi)
        else:
            v = rho0[i] - t * hr - surface_height(design, x0[i] - t * hx, w[i], phi)
        return np.where(np.isnan(v), np.inf, v)

    allp = np.arange(len(pts))
    t = np.linspace(0.0, 1.0, n + 1)[None, :] * (np.maximum(rho0, 0.0) / hr)[:, None]
    inside = g(t, allp) < 0.0
    first = np.where(inside.any(axis=1), inside.argmax(axis=1), -1)
    gaps = np.full(len(pts), np.nan)
    gaps[first == 0] = 0.0
    i = np.flatnonzero(first > 0)
    lo, hi = t[i, first[i] - 1], t[i, first[i]]
    for _ in range(iterations):
        mid = 0.5 * (lo + hi)
        out = g(mid, i) >= 0.0
        lo, hi = np.where(out, mid, lo), np.where(out, hi, mid)
    gaps[i] = 0.5 * (lo + hi)
    return gaps


def te_slope(loops):
    """dx/dy of a rudder's TE line in its frame from its loops: the least-squares line through each loop's TE
    (its largest x) against the loop's height; 0 when the loops share one height."""
    y = np.array([float(lp[:, 1].mean()) for lp in loops])
    x = np.array([float(lp[:, 0].max()) for lp in loops])
    return float(np.polyfit(y, x, 1)[0]) if np.ptp(y) > 0.0 else 0.0


def rest_on_hull(design, root_at, along, phi, step):
    """How far along the line `along` (a unit vector in the rudder's half-plane at phi, pointing away from the
    axis) a root placed by root_at(lam) (its points, the hull's frame) rests on the hull: lam with the root's
    closest point on the hull (along that line) and the rest above it. Up the line until the whole root is clear
    of the hull (steps of at least `step`), then down by the smallest gap under it (root_gaps)."""
    er = np.array([0.0, np.sin(phi), np.cos(phi)])
    et = np.array([0.0, -np.cos(phi), np.sin(phi)])
    lam = 0.0
    for _ in range(100):
        pts = root_at(lam)
        h = pts @ er - surface_height(design, pts[:, 0], pts @ et, phi)
        h = h[np.isfinite(h)]
        if not len(h):
            raise ValueError("the rudder's root has no hull under it")
        if h.min() > 0.0:
            break
        lam += max(step, -1.5 * float(h.min())) / max(float(along @ er), 0.1)
    else:
        raise ValueError("the rudder's root does not clear the hull along its TE line")
    gaps = root_gaps(design, root_at(lam), phi, along)
    if not np.isfinite(gaps).any():
        raise ValueError("the rudder's root has no hull under it along its TE line")
    return lam - float(np.nanmin(gaps))


def place_rudder(design, loops, scale, x, phi, root=None, lead=False, rake=None, slope=None):
    """One rudder (or fin, or wing) at the angle phi (rad) on the hull: (its loops in the hull's frame (m), the
    root extrusion's lines, info). loops are the rudder's (mm, its frame), the lowest the root; root the whole
    root loop (mm; default loops[0]); scale is m per mm; x the hull's x of the root's TE (m), or with lead of
    its LE (root_from_le).

    The root chord (from the root's LE to its TE, the extreme x of the root, at z = 0) goes onto the hull's
    profile in the rudder's half-plane (root_on_hull): ec along it, eh square to it in that plane and pointing
    away from the axis (the rudder's height), et the thickness. The pitch is the angle of the root chord to the
    axis, positive when the hull tapers aft (the rudder then leans aft). The root section is then copied and
    extruded inwards along eh by the largest gap under it (root_gaps) plus ROOT_OVERLAP of the root chord: the
    inner copy and lines joining the two at every few points.

    With rake (deg) the rudder's own angle replaces the hull's slope: its TE line (slope: dx/dy of that line in
    the rudder's frame, the rudder's TE line; default te_slope of the loops) stands at rake from square to the
    axis in the half-plane, positive with its top aft, and meets the hull's profile at x; the rudder slides
    along that line until its root rests on the hull (rest_on_hull), and the root section is extruded along
    the TE line by the largest gap under it plus ROOT_OVERLAP of the root chord, so that the TE runs straight
    into the hull and meets it at x. The pitch is then rake - atan(slope). Not with lead.

    info: x_le, x_te, rho_le, rho_te (the root's LE and TE), pitch (deg), gap and depth (m, the root
    extrusion's, along eh or the TE line), dip (m, how far the root lies inside the hull at most, across its
    thickness), overhang (the fraction of the root with no hull under it), off (the fraction of the root
    extrusion's inner end that is not inside the hull: 0 when the root lies completely on the hull) and off_x
    (the x of those points, lowest and highest, m; None), rake (deg, the TE line's from square
    to the axis), x_hull (m, where the TE meets the hull), slope (dx/dy of the root extrusion in the rudder's
    frame: 0 down its height, the TE line's with rake), along (the extrusion's direction, up, the hull's frame),
    frame (the root LE a, ec, eh, et)."""
    root = loops[0] if root is None else np.asarray(root, dtype=float)
    er = np.array([0.0, np.sin(phi), np.cos(phi)])
    et = np.array([0.0, -np.cos(phi), np.sin(phi)])
    ex = np.array([1.0, 0.0, 0.0])
    xa, xb = float(root[:, 0].min()), float(root[:, 0].max())
    y0 = float(root[:, 1].mean())                           # the root's height in the rudder frame
    chord = scale * (xb - xa)
    b = te_slope(loops) if slope is None else float(slope)
    if rake is None:
        if lead:
            x_le = x
            x_te, rho_le, rho_te = root_from_le(design, x, chord, phi)
        else:
            x_te = x
            x_le, rho_le, rho_te = root_on_hull(design, x, chord, phi)
        a = x_le * ex + rho_le * er                         # the root's LE, on the hull
        ec = ((x_te - x_le) * ex + (rho_te - rho_le) * er) / chord
        eh = ((rho_le - rho_te) * ex + (x_te - x_le) * er) / chord
        along, extrude, x_hull = eh, 0.0, x_te
        rake = float(np.degrees(np.arctan2(rho_le - rho_te, x_te - x_le) + np.arctan(b)))
    else:
        if lead:
            raise ValueError("a TE rake places a rudder by its TE line, not by its LE (lead)")
        if not 0.0 <= x <= design.length:
            raise ValueError(f"the rudder's TE line meets the hull at x {x:.4g} m, off the hull (x 0 to "
                             f"{design.length:.4g} m)")
        rake = float(rake)
        th = np.deg2rad(rake) - np.arctan(b)                # the pitch
        ec = np.cos(th) * ex - np.sin(th) * er
        eh = np.sin(th) * ex + np.cos(th) * er
        along = np.sin(np.deg2rad(rake)) * ex + np.cos(np.deg2rad(rake)) * er    # the TE line, up
        on = x * ex + float(surface_distance(design, np.array([float(x)]), phi)[0]) * er

        def root_at(lam):                                   # the root with its TE lam up the TE line from the hull
            return (on + lam * along - chord * ec + np.outer(scale * (root[:, 0] - xa), ec)
                    + np.outer(scale * (root[:, 1] - y0), eh) + np.outer(scale * root[:, 2], et))
        lam = rest_on_hull(design, root_at, along, phi, 1e-3 * chord)
        a = on + lam * along - chord * ec
        x_le, rho_le = float(a @ ex), float(a @ er)
        x_te, rho_te = float((a + chord * ec) @ ex), float((a + chord * ec) @ er)
        extrude, x_hull = b, x

    def place(lp):
        return (a + np.outer(scale * (lp[:, 0] - xa), ec) + np.outer(scale * (lp[:, 1] - y0), eh)
                + np.outer(scale * lp[:, 2], et))

    placed = [place(lp) for lp in loops]
    whole = place(root)
    gaps = root_gaps(design, whole, phi, along)
    gap = float(np.nanmax(gaps)) if np.isfinite(gaps).any() else 0.0
    depth = gap + ROOT_OVERLAP * chord
    base = placed[0]
    inner = base - depth * along
    lines = [inner] + [np.array([base[i], inner[i]]) for i in np.linspace(0, len(base) - 1, 16, dtype=int)]
    f = THICKNESS_FRACTIONS
    w = whole @ et
    h = surface_height(design, whole[:, 0, None] + 0.0 * f[None, :], w[:, None] * f[None, :], phi)
    inside = h - (whole @ er)[:, None]
    off = ~inside_hull(design, whole - depth * along)       # the root extrusion's inner end, not in the hull
    info = {"x_le": x_le, "x_te": x_te, "rho_le": rho_le, "rho_te": rho_te,
            "pitch": float(np.degrees(np.arctan2(rho_le - rho_te, x_te - x_le))), "gap": gap, "depth": depth,
            "dip": max(0.0, float(np.nanmax(inside))) if np.isfinite(inside).any() else 0.0,
            "overhang": float(np.mean(np.isnan(surface_height(design, whole[:, 0], w, phi)))),
            "off": float(np.mean(off)),
            "off_x": (float(whole[off, 0].min()), float(whole[off, 0].max())) if off.any() else None,
            "rake": rake, "x_hull": x_hull, "slope": extrude, "along": along, "frame": (a, ec, eh, et)}
    return placed, lines, info


def _turn_x(angle):
    """Rotation about x for row vectors (p @ M)."""
    c, s = np.cos(angle), np.sin(angle)
    return np.array([[1.0, 0.0, 0.0], [0.0, c, s], [0.0, -s, c]])


POS_DIGITS = 5                  # the positions' decimals (x/L): 0.3 mm on a 33 m hull


def hub_front(b):
    """(x, radius) of the hub's forward end in the blade's frame (m, the design's size): its base plane."""
    outline = b.get("hub_outline")
    if outline is None:                                           # a part with the hub's radius and height only
        from prop_hub import HubProfile
        outline = HubProfile(b["hub"][0], None, b["hub"][1]).outline()
    outline = np.asarray(outline, dtype=float)
    i = int(np.argmin(outline[:, 0]))
    return float(outline[i, 0]), float(outline[:, 1][outline[:, 0] <= outline[i, 0] + 1e-12].max())


def hub_seat(d, radius, n=4001):
    """The last x (m) where the hull's section is as wide as a hub of this radius (its narrower half-axis, the
    hub being round): the hull's end when it ends at least that wide; 0 if the hull is nowhere that wide. On a
    grid of n, then by bisection."""
    def width(x):
        return np.minimum(d.radius("r", x), d.radius("rp", x))
    x = np.linspace(0.0, d.length, int(n))
    ok = np.nonzero(width(x) >= radius * (1.0 - 1e-12))[0]
    if not len(ok):
        return 0.0
    if ok[-1] == len(x) - 1:
        return float(d.length)
    a, b = float(x[ok[-1]]), float(x[ok[-1] + 1])
    for _ in range(64):
        m = 0.5 * (a + b)
        a, b = (m, b) if width(np.array([m]))[0] >= radius else (a, m)
    return a


def prop_plane(L, pl, b):
    """The propeller plane's x (m, where the blades sit, the blade frame's 0): the hub's forward end at
    prop_x L, the hub's own offset scaled with the propeller."""
    return pl.prop_x * L - pl.prop_d / b["diameter"] * hub_front(b)[0]


def default_placement(parts):
    """The placement of the docstring's defaults for these parts."""
    d = parts["hull"]["design"]
    L = d.length
    big = max(d.r, d.rp if d.rp is not None else d.r)
    b = parts.get("blade")
    own = float(b["diameter"]) if b else None
    pl = Placement(prop_d=round(own if own and own <= 2.0 * big else big, 3))
    te = L - d.cap if d.cap > 0 else 0.95 * L                 # the root's TE, x (m)
    if b:
        pl.prop_x = round(hub_seat(d, hub_front(b)[1] * pl.prop_d / b["diameter"]) / L, POS_DIGITS)
        if b["sections"]:
            front = prop_plane(L, pl, b) + pl.prop_d / b["diameter"] * min(float(sec[:, 0].min())
                                                                          for sec in b["sections"])
            te = min(te, front - 0.25 * pl.prop_d)
    pl.rudder_x = round(te / L, POS_DIGITS)
    j = d.joins                                               # off the joins of the hull's parts (vehicle_cad)
    pl.fin_x = round(float(j[1] + 0.1 * (j[2] - j[1])) / L, POS_DIGITS)
    pl.wing_x = round(float(j[1] + 0.25 * (j[2] - j[1])) / L, POS_DIGITS)
    return pl


def placement_problem(pl, length):
    """What is wrong with a placement (a Placement, or a dict of some of its fields) for a hull of this length
    (m), or None."""
    get = pl.get if isinstance(pl, dict) else lambda k: getattr(pl, k, None)
    for k in ("prop_d", "rudder_scale", "fin_scale", "wing_scale"):
        if get(k) is not None and not get(k) > 0.0:
            return "the propeller's D and the scales are positive"
    for k in ("rudders", "fins"):
        if get(k) is not None and not 0 <= get(k) <= MAX_RUDDERS:
            return f"0 to {MAX_RUDDERS} rudders or fins (0: none)"
    if get("wings") is not None and get("wings") not in (0, 2):
        return "wings: 2 (the pair) or 0 (none)"
    if get("props") is not None and get("props") not in (0, 1):
        return "propellers: 1 or 0 (none)"
    if get("prop_x") is not None and not 0.0 <= get("prop_x") <= 2.0:
        return "the propeller's hub starts on the hull or behind it: x/L from 0 to 2 (1: the hull's aft end)"
    for k, what in (("rudder_x", "rudder's root TE"), ("fin_x", "fins' root LE"), ("wing_x", "wings' root LE")):
        if get(k) is not None and not 0.0 <= get(k) <= 1.0:
            return f"the {what} sits on the hull: x/L from 0 (the nose) to 1 (the aft end)"
    if get("rudder_rake") is not None and not -MAX_RAKE <= get("rudder_rake") <= MAX_RAKE:
        return f"the rudders' TE rake lies within +-{MAX_RAKE:g} deg of square to the axis"
    if get("wing_angle") is not None and not 0.0 < get("wing_angle") < 180.0:
        return "the starboard wing's angle lies between 0 and 180 deg (the port wing mirrors it)"
    return None


def active(parts, pl):
    """The components the placement puts on the vehicle: the hull, and the propeller and each appendage when
    its count is not 0."""
    return [k for k in parts if k not in COUNTS or getattr(pl, COUNTS[k]) > 0]


def _ring(d, part, scale, x, n, angle, lead, rake=None):
    """n copies of an appendage evenly around the axis from angle (deg), each on the hull (place_rudder, with
    the TE rake if set; a round hull: the first turned about x). Returns (loops, lines, the infos)."""
    loops_all, lines_all, placed, first = [], [], [], None
    for k in range(int(n)):
        phi = np.deg2rad(angle + 360.0 * k / n)
        if first is not None and d.axisymmetric:
            turn = _turn_x(first[3] - phi)
            loops, lines = [p @ turn for p in first[0]], [p @ turn for p in first[1]]
            pi = dict(first[2], frame=tuple(v @ turn for v in first[2]["frame"]), along=first[2]["along"] @ turn)
        else:
            loops, lines, pi = place_rudder(d, part["loops"], scale, x, phi, part.get("root"), lead, rake,
                                            part.get("te_slope"))
            first = first or (loops, lines, pi, phi)
        loops_all += loops
        lines_all += lines
        placed.append(pi)
    return loops_all, lines_all, placed


def _record(info, kind, placed):
    """An appendage's place_rudder infos in the view's info: <kind>_frames, <kind>_<q> lists (PLACED),
    <kind>_overhang and <kind>_off the largest, <kind>_off_x where (the lowest and highest x, m; None)."""
    info[f"{kind}_frames"] = [q["frame"] for q in placed]
    info[f"{kind}_overhang"] = max(q["overhang"] for q in placed)
    info[f"{kind}_off"] = max(q["off"] for q in placed)
    xs = [v for q in placed if q["off_x"] for v in q["off_x"]]
    info[f"{kind}_off_x"] = (min(xs), max(xs)) if xs else None
    info.update({f"{kind}_{k}": [q[k] for q in placed] for k in PLACED})


def assemble(parts, pl):
    """The vehicle's lines in the hull's frame (m), by collection ('hull', 'hub', 'blades', 'rudders'), and
    what the view's text says (info)."""
    d = parts["hull"]["design"]
    L = d.length
    segs = {k: [] for k, _, _ in COLLECTIONS}
    segs["hull"] = list(parts["hull"]["lines"])
    info = {"length": L}
    b = parts.get("blade") if getattr(pl, "props", 1) > 0 else None
    if b:
        s = pl.prop_d / b["diameter"]
        x0 = prop_plane(L, pl, b)                             # the hub's forward end at prop_x L
        shift = np.array([x0, 0.0, 0.0])
        for k in range(b["blades"]):
            turn = _turn_x(2.0 * np.pi * k / b["blades"])
            segs["blades"] += [s * sec @ turn + shift for sec in b["sections"]]
        from xgeom_blade import hub_lines
        outline = b.get("hub_outline")
        if outline is None:                                           # a part with the hub's radius and height only
            from prop_hub import HubProfile
            outline = HubProfile(b["hub"][0], None, b["hub"][1]).outline()
        segs["hub"] += [s * seg + shift for seg in hub_lines(outline, n_rings=5)]
        info.update(prop_x=x0, prop_scale=s, prop_d=pl.prop_d, design_d=b["diameter"], blades=b["blades"])
        hx, hr = pl.prop_x * L, s * hub_front(b)[1]           # the hub's forward end and its radius
        on = hx <= L + 1e-9 and min(float(d.radius("r", min(hx, L))[0]), float(d.radius("rp", min(hx, L))[0])) > 0.0
        info.update(hub_x=hx, hub_r=hr, hub_gap=0.0 if on else max(hx - L, 0.0) if hx > L + 1e-9 else None)
    ru = parts.get("rudder")
    if ru and pl.rudders > 0:
        x_te = pl.rudder_x * L                                # the hull's x of the root's TE
        loops, lines, placed = _ring(d, ru, pl.rudder_scale / 1000.0, x_te, pl.rudders, pl.rudder_angle, False,
                                     getattr(pl, "rudder_rake", None))
        segs["rudders"] += loops
        segs["roots"] += lines
        _record(info, "rudder", placed)
        info["rudder_x_te"] = x_te
    fi = parts.get("fin")
    if fi and pl.fins > 0:
        loops, lines, placed = _ring(d, fi, pl.fin_scale / 1000.0, pl.fin_x * L, pl.fins, pl.fin_angle, True)
        segs["fins"] += loops
        segs["fin_roots"] += lines
        _record(info, "fin", placed)
    wi = parts.get("wing")
    if wi and pl.wings > 0:                                   # the starboard wing and its mirror image
        loops, lines, pi = place_rudder(d, wi["loops"], pl.wing_scale / 1000.0, pl.wing_x * L, np.deg2rad(pl.wing_angle),
                                        wi.get("root"), lead=True)
        mirror = np.diag([1.0, -1.0, 1.0])
        segs["wings"] += loops + [p @ mirror for p in loops]
        segs["wing_roots"] += lines + [p @ mirror for p in lines]
        _record(info, "wing", [pi])
    if segs["blades"] and segs["rudders"]:                     # the rudders' aft end inside the propeller's radius
        front = min(float(p[:, 0].min()) for p in segs["blades"])
        q = np.vstack(segs["rudders"])
        near = q[np.hypot(q[:, 1], q[:, 2]) <= 0.5 * pl.prop_d]
        info["gap"] = front - float(near[:, 0].max()) if len(near) else None
    info["problems"], info["warnings"] = root_checks(d, info)
    return segs, info


def root_checks(design, info):
    """(problems, warnings) of how the placed components meet the hull (assemble's info; 4 Dec 2026). A problem:
    an appendage whose root is not completely on the hull (place_rudder's off and overhang: part of its root, or
    of the root extrusion's inner end, has no hull round it). A warning: a propeller whose hub is not joined to
    the hull (it starts behind the hull's end, or where the hull has closed on the axis), or whose forward end is
    wider than the hull there by more than HUB_STEP of its radius (a step round it)."""
    problems, warnings = [], []
    for kind in ("rudder", "fin", "wing"):
        if f"{kind}_frames" not in info:
            continue
        part = max(info[f"{kind}_off"], info[f"{kind}_overhang"])
        if part > 0.0:
            x = info[f"{kind}_off_x"]
            problems.append(f"{kind}: its root is not completely on the hull: {max(1, round(100 * part))} % of it "
                            f"has no hull round it" + (f" (x {x[0]:.3f} to {x[1]:.3f} m)" if x else "")
                            + "; move it along the hull or make it smaller")
    if "hub_x" in info:
        gap, hx, hr = info["hub_gap"], info["hub_x"], info["hub_r"]
        if gap is None:
            warnings.append("propeller: its hub starts where the hull has closed on the axis: not joined to the hull")
        elif gap > 0.0:
            warnings.append(f"propeller: its hub starts {1000 * gap:.1f} mm behind the hull's end: not joined to "
                            f"the hull")
        else:
            x = np.array([min(hx, design.length)])
            wide = float(min(design.radius("r", x)[0], design.radius("rp", x)[0]))
            if hr > wide * (1.0 + HUB_STEP):
                warnings.append(f"propeller: its hub's forward end (radius {1000 * hr:.1f} mm) is wider than the "
                                f"hull there ({1000 * wide:.1f} mm): a step of {1000 * (hr - wide):.1f} mm round it")
    return problems, warnings


# --------------------------------------------------------------------------
# The view
# --------------------------------------------------------------------------

def _rng(v, k, digits):
    """The values v times k as one number, or as 'lowest to highest' when they differ at these digits."""
    v, fmt = k * np.asarray(v, dtype=float), f"{{:.{digits}f}}"
    return fmt.format(v[0]) if np.ptp(v) < 0.5 * 10.0 ** -digits else f"{fmt.format(v.min())} to {fmt.format(v.max())}"


class VehicleView:
    """The Vehicle tab's 3D view: the hull grey, the propeller blue with its hub, the rudders orange, the fins
    violet, the wings green; the component being edited thicker."""

    def __init__(self, fig):
        from mpl_toolkits.mplot3d.art3d import Line3DCollection
        self.fig = fig
        self.ax = ax = fig.add_subplot(111, projection="3d")
        fig.subplots_adjust(left=0, right=1, bottom=0, top=1)
        self.col = {k: Line3DCollection([np.zeros((2, 3))], colors=c, linewidths=w) for k, c, w in COLLECTIONS}
        self.width = {k: w for k, _, w in COLLECTIONS}
        for c in self.col.values():
            c.set_clip_on(False)              # a long vehicle overruns the 3D axes' square (fit_box fits it)
            ax.add_collection3d(c)
        from matplotlib.ticker import MaxNLocator
        ax.zaxis.set_major_locator(MaxNLocator(3))
        ax.set_xlabel("x (m)", labelpad=10)
        ax.set_ylabel("y (m)")
        ax.set_zlabel("z (m)")
        ax.view_init(elev=16, azim=-66)
        self.text = ax.text2D(0.02, 0.98, "", transform=ax.transAxes, fontsize=9, va="top")
        self.box = None
        keep_fitted(fig, ax, lambda: self.box)

    def note(self, text):
        """Nothing to draw (the Hull slot holds another body): the lines cleared, the text shown."""
        for c in self.col.values():
            c.set_segments([np.zeros((2, 3))])
        self.text.set_text(text)

    def update(self, parts, pl, current=None):
        segs, info = assemble(parts, pl)
        d = parts["hull"]["design"]
        if pl.view == "stern":            # from the start of the tail; 3D lines are not clipped, so they are cut
            x0 = min([d.joins[2]] + [float(p[:, 0].min()) for k in ("blades", "hub", "rudders", "roots")
                                     for p in segs[k]])
            x0 -= 0.02 * d.length
            segs = {k: [p[p[:, 0] >= x0] for p in v] for k, v in segs.items()}
            segs = {k: [p for p in v if len(p) > 1] for k, v in segs.items()}
        for k, c in self.col.items():
            c.set_segments(segs[k] or [np.zeros((2, 3))])
            c.set_linewidth(self.width[k] * (2.0 if current and k in OWNS.get(current, ()) else 1.0))
        allp = np.vstack([p for v in segs.values() for p in v])
        lo, hi = allp.min(axis=0), allp.max(axis=0)
        pad = 0.02 * (hi - lo)
        lo, hi = lo - pad, hi + pad
        ax = self.ax
        ax.set_xlim(lo[0], hi[0])
        ax.set_ylim(lo[1], hi[1])
        ax.set_zlim(lo[2], hi[2])
        short_ticks(ax.yaxis, max(-lo[1], hi[1], 1e-9) / 1.02)
        self.box = np.maximum(hi - lo, 1e-9)
        fit_box(ax, self.fig, self.box)
        size = f"D {2 * d.r:.3f} m" if d.axisymmetric else f"depth {2 * d.r:.3f} m, breadth {2 * d.rp:.3f} m"
        lines = [f"hull (grey): L {d.length:.3f} m, {size}"]
        L = d.length
        if "prop_x" in info:
            gap = info.get("hub_gap")
            if gap is None:
                seat = "where the hull has closed on the axis: not joined to it"
            elif gap > 0.0:
                seat = f"{1000 * gap:.1f} mm behind the hull's end: not joined to it"
            else:
                seat = "on the hull's aft end" if abs(info["hub_x"] - L) < 1e-9 else "on the hull"
            lines.append(f"propeller (blue): {info['blades']} blades, D {info['prop_d']:.3f} m (the design's "
                         f"{info['design_d']:.3g} m x {info['prop_scale']:.3f}); hub from x/L {info['hub_x'] / L:.5f} "
                         f"(x {info['hub_x']:.4f} m, {seat}), the blades' plane at x {info['prop_x']:.4f} m")
        rng = _rng
        if "rudder_x_te" in info:
            n = len(info["rudder_pitch"])
            where = (", ".join(f"{(pl.rudder_angle + 360.0 * k / n) % 360:g}" for k in range(n)) + " deg" if n <= 4
                     else f"{pl.rudder_angle % 360:g} deg and every {360.0 / n:.4g} deg from there")
            dip = max(info["rudder_dip"])
            rake = getattr(pl, "rudder_rake", None)
            if rake is None:
                lines.append(f"{n} rudder{'s' if n > 1 else ''} (orange) at {where}, on the hull: root LE at x "
                             f"{rng(info['rudder_x_le'], 1, 3)} m, {rng(info['rudder_rho_le'], 1000, 1)} mm from the "
                             f"axis; TE at x/L {info['rudder_x_te'] / L:.5f} (x {info['rudder_x_te']:.3f} m), "
                             f"{rng(info['rudder_rho_te'], 1000, 1)} mm")
                lines.append(f"pitched {rng(info['rudder_pitch'], 1, 1)} deg to the axis: the hull's slope under the "
                             f"root, also when moved (TE {rng(info['rudder_rake'], 1, 1)} deg from square to the axis)"
                             + (f"; the root dips up to {1000 * dip:.1f} mm into the hull" if dip >= 5e-5 else ""))
                along = "inwards"
            else:
                lines.append(f"{n} rudder{'s' if n > 1 else ''} (orange) at {where}: TE line {rake:g} deg from square "
                             f"to the axis (top aft +), meeting the hull at x/L {info['rudder_x_te'] / L:.5f} (x "
                             f"{info['rudder_x_te']:.3f} m); resting on "
                             f"the hull: root LE at x {rng(info['rudder_x_le'], 1, 3)} m, "
                             f"{rng(info['rudder_rho_le'], 1000, 1)} mm from the axis; root TE "
                             f"{rng(info['rudder_rho_te'], 1000, 1)} mm from the axis")
                lines.append(f"root chord {rng(info['rudder_pitch'], 1, 1)} deg to the axis (the rake less the TE "
                             f"line's own angle in the rudder)")
                along = "along the TE line"
            lines.append(f"root section extruded {rng(info['rudder_depth'], 1000, 1)} mm {along} (dark orange): the "
                         f"largest gap under the root, {rng(info['rudder_gap'], 1000, 1)} mm, and "
                         f"{100 * ROOT_OVERLAP:g} % of the chord into the hull"
                         + ("" if info["rudder_overhang"] == 0 else
                            f"; {100 * info['rudder_overhang']:.0f} % of the root has no hull under it"))
            gap = info.get("gap")
            if gap is not None:
                lines.append(f"rudder{'s' if n > 1 else ''} to the blades (within their radius): "
                             + (f"{1000 * gap:.0f} mm clear" if gap >= 0 else f"{-1000 * gap:.0f} mm overlap in x"))
        if "fin_frames" in info:
            n = len(info["fin_pitch"])
            where = (", ".join(f"{(pl.fin_angle + 360.0 * k / n) % 360:g}" for k in range(n)) + " deg" if n <= 4
                     else f"{pl.fin_angle % 360:g} deg and every {360.0 / n:.4g} deg from there")
            lines.append(f"{n} fin{'s' if n > 1 else ''} (violet) at {where}: root LE at x/L {pl.fin_x:.5f} (x "
                         f"{rng(info['fin_x_le'], 1, 3)} m), TE at x {rng(info['fin_x_te'], 1, 3)} m, pitched "
                         f"{rng(info['fin_pitch'], 1, 1)} deg with "
                         f"the hull; root extruded {rng(info['fin_depth'], 1000, 1)} mm")
        if "wing_frames" in info:
            a = pl.wing_angle
            lines.append(f"wings (green) at {a:g} and {360 - a:g} deg (port: the mirror image): root LE at x/L "
                         f"{pl.wing_x:.5f} (x {info['wing_x_le'][0]:.3f} m), TE at x {info['wing_x_te'][0]:.3f} m, pitched "
                         f"{info['wing_pitch'][0]:.1f} deg with the hull; root extruded "
                         f"{1000 * info['wing_depth'][0]:.1f} mm")
        lines.append("the component being edited is drawn thicker; drag to turn")
        self.text.set_text("\n".join(lines))
        return info
