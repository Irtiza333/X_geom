"""
prop_hub.py

The propeller hub of the XGeom blade, in two forms:

  cylinder   the DRDC hub of hub_new: the radius of the blade root ring, a
             height, centred at x = 0 (the generator line); flat ends.
  cone       (13 Nov 2026, the user's request: a hub as a drawing gives it)
             a cone from the base radius, the larger end upstream at the base
             plane x_base, to the top radius, closed there by a rounded nose:
             the sphere tangent to the cone that passes through the tip on the
             axis, height from the base. The three numbers base, top and
             height fix the nose. With a the cone's half angle the sphere's
             radius is rho = top / cos a (tangent at the top radius), its
             centre lies rho from the tip, and the cone passes through the
             tangent point:

                 height tan a - top sin a / (1 + sin a) = base - top,

             one root a in [0, pi/2) for top <= base (top = base: a cylinder
             with a hemispherical nose). The tangent point lies
             height - rho (1 - sin a) from the base, which must not be
             negative: the height is at least top sqrt((1 - sin a) / (1 + sin
             a)) (a nose on its own). The blade root ring (the table's first
             row, r = root_r R) lies inside the cone where the hub is wider
             and outside where it is narrower, so the blade is extended below
             its root into the hub (blade_modify.root_extension) and the hub
             trims it.

The frame is the blade frame (para.py, X_CAD_new): x the axis, downstream
positive, the hub's base upstream of its tip. Units are the caller's: the
design holds metres, the CAD millimetres (HubProfile.scaled).

    hub = HubProfile(0.80, 0.14, 1.57, x_base=-0.58)             # m: base and top radii, height, base x
    hub.radius(x)                 the hub's radius at x (0 outside the hub)
    hub.outline(n)                (x, r) along the profile, the base to the tip
    hub.nose                      (x of the sphere's centre, its radius)
    hub.x_tangent                 where the cone ends and the nose begins

CAD (pythonocc-core or cadquery-ocp through cad_kernel, 27 Nov 2026; mm):
    hub_solid(hub)                the hub as a solid of revolution
    propeller_solid(blade, hub, Z, k=Z)
                                  k of the Z blades (the blade solid of
                                  vehicle_cad.blade_solid, its root inside the
                                  hub) fused with the hub, or with the k/Z
                                  periodic sector of it (k < Z): TM 2013-178
                                  Sec. 10's wedge, theta within p_h(x) - pi/Z
                                  .. p_h(x) + (2k - 1) pi/Z about the mid-line
                                  of the first blade's footprint on the hub
                                  (hub_new._centred_centre_curve), the other
                                  blades turned towards larger theta (theta =
                                  atan2(y, z); vehicle_cad.turn_x turns y
                                  towards z, which is towards smaller theta,
                                  so the turns are negative), so k = 1 is
                                  one blade on its 1/Z of the hub and k = Z/2
                                  half the propeller; Z turned copies of the
                                  1/Z sector tile the whole.
    write_iges_faces(shape, path) IGES face by face (27 Nov 2026, Noah's request):
                                  each face its own trimmed B-spline surface,
                                  as the DRDC files of X_CAD_new, so a mesher
                                  takes each face as its own model; mm.
    write_iges_solids(shape, path) IGES in BRep mode (solids with their trimmed
                                  faces), mm.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

SECTOR_N = (41, 41, 321)      # the periodic wedge's grids: across the radius, across the sector, along the axis
SECTOR_PAD = 0.05             # the wedge reaches this fraction of the hub's height beyond its ends
SECTOR_OUT = 1.2              # ... and this times the hub's largest radius out from the axis
FUZZY_MM = 1.0e-4             # the booleans' fuzzy value
ROOT_OUT_MM = 0.1             # a blade's root ring may lie this far outside the hub (a cylinder's ring lies on it)
CUT_IN_MM = 0.1               # ... and the blade cut by a conic hub this far inside it (the cut's own tolerance)
FOOT_ON_MM = 0.01             # a face of the cut blade lies on the hub when its edges do, within this
SEAM_CLEAR_DEG = 0.5          # the hub's seam is turned away when it lies in the sector's wedge or this close to it
SECTOR_FACES = ("base", "cone", "side_lo", "side_hi", "nose",           # one blade on 1/Z of a conic hub: its
                "face_down", "edge_le", "face_up", "edge_te", "tip")    # faces, in the order every CAD has them


class KernelError(RuntimeError):
    """A boolean of the CAD kernel that failed, or whose result is not what a boolean gives. propeller_solid
    then builds a conic hub's sector again with the hub as NURBS surfaces."""


@dataclass
class HubProfile:
    """The hub's profile: base (the radius at the base plane), top (the cone's end radius; None: a cylinder of
    radius base), height (the base to the tip), x_base (the base plane on the axis; None: centred at 0)."""
    base: float
    top: float = None
    height: float = 1.0
    x_base: float = None

    def __post_init__(self):
        self.base, self.height = float(self.base), float(self.height)
        self.top = None if self.top is None else float(self.top)
        if self.x_base is None:
            self.x_base = -0.5 * self.height
        self.x_base = float(self.x_base)
        if not self.base > 0.0 or not self.height > 0.0:
            raise ValueError("the hub's base radius and height are positive")
        if self.top is not None:
            if not 0.0 < self.top <= self.base:
                raise ValueError(f"the hub's top radius ({self.top:.6g}) must lie between 0 and the base radius "
                                 f"({self.base:.6g})")
            self._solve()

    def _solve(self):
        """The cone's half angle a, the nose sphere and the tangent point (see the module docstring)."""
        from scipy.optimize import brentq
        b, t, h = self.base, self.top, self.height

        def f(a):
            return h * np.tan(a) - t * np.sin(a) / (1.0 + np.sin(a)) - (b - t)
        if b - t < 1e-12 * b:
            a = 0.0
        else:
            a = brentq(f, 0.0, 0.5 * np.pi - 1e-9)
        rho = t / np.cos(a)
        z_t = h - rho * (1.0 - np.sin(a))                  # the tangent point from the base
        if z_t < -1e-9 * h:
            least = t * np.sqrt((1.0 - np.sin(a)) / (1.0 + np.sin(a)))
            raise ValueError(f"the hub's height ({h:.6g}) is too short for its rounded nose: at least "
                             f"{least:.6g} for a top radius of {t:.6g}")
        self.half_angle = float(a)
        self.slope = float(np.tan(a))
        self.rho = float(rho)
        self.x_centre = self.x_base + h - rho
        self.x_tangent = self.x_base + max(z_t, 0.0)

    # ---------------------------------------------------------------- shape
    @property
    def cylinder(self):
        return self.top is None

    @property
    def shape(self):
        return "cylinder" if self.cylinder else "cone"

    @property
    def x_tip(self):
        return self.x_base + self.height

    @property
    def nose(self):
        """(x of the sphere's centre, its radius); None for the cylinder."""
        return None if self.cylinder else (self.x_centre, self.rho)

    @property
    def r_max(self):
        return self.base

    def radius(self, x):
        """The hub's radius at x (any array shape); 0 outside the hub."""
        x = np.asarray(x, dtype=float)
        if self.cylinder:
            return np.where((x >= self.x_base) & (x <= self.x_tip), self.base, 0.0)
        cone = self.base - self.slope * (x - self.x_base)
        sph = np.sqrt(np.clip(self.rho ** 2 - (x - self.x_centre) ** 2, 0.0, None))
        r = np.where(x <= self.x_tangent, cone, sph)
        return np.where((x >= self.x_base) & (x <= self.x_tip), r, 0.0)

    def outline(self, n=201):
        """(x, r) along the profile from the base plane to the tip: the base (x_base, 0) up the base plane, the
        cone (or the cylinder) and the nose; n points on the curved part."""
        if self.cylinder:
            return np.array([[self.x_base, 0.0], [self.x_base, self.base], [self.x_tip, self.base], [self.x_tip, 0.0]])
        n_arc = max(8, n // 4)
        xc = np.linspace(self.x_base, self.x_tangent, max(2, n - n_arc))
        a0 = np.arctan2(self.top, self.x_tangent - self.x_centre)
        ang = np.linspace(a0, 0.0, n_arc + 1)[1:]
        xs = self.x_centre + self.rho * np.cos(ang)
        rs = self.rho * np.sin(ang)
        return np.vstack(([[self.x_base, 0.0]], np.column_stack((xc, self.radius(xc))), np.column_stack((xs, rs))))

    def scaled(self, k):
        """The same hub in other units (k: the factor, 1000 for m to mm)."""
        return HubProfile(k * self.base, None if self.cylinder else k * self.top, k * self.height, k * self.x_base)

    def covers(self, x_lo, x_hi, margin=0.0):
        """Does the hub reach margin beyond x_lo .. x_hi along the axis?"""
        return self.x_base < x_lo - margin and x_hi + margin < self.x_tip

    def min_radius(self, x_lo, x_hi, n=401):
        """The hub's smallest radius over x_lo .. x_hi (0 where the hub is not)."""
        return float(self.radius(np.linspace(x_lo, x_hi, n)).min())

    def describe(self, unit="m"):
        if self.cylinder:
            return f"cylinder, radius {self.base:.4g} {unit}, {self.height:.4g} {unit} long from x {self.x_base:.4g}"
        return (f"cone, base radius {self.base:.4g} {unit} at x {self.x_base:.4g}, top radius {self.top:.4g} {unit} "
                f"{self.x_tangent - self.x_base:.4g} {unit} aft of it (half angle {np.degrees(self.half_angle):.2f} "
                f"deg), the nose a sphere of radius {self.rho:.4g} {unit} to the tip {self.height:.4g} {unit} from "
                f"the base")


# --------------------------------------------------------------------------
# CAD (mm)
# --------------------------------------------------------------------------

def _ck():
    import cad_kernel as CK                  # here, not at the top: HubProfile alone loads no OCCT binding
    return CK


def hub_solid(hub):
    """The hub (HubProfile in mm) as a solid of revolution about x: the cylinder (cad_kernel.cylinder), the
    cone with its nose the profile (the base plane, the cone, the nose arc, the axis) turned about x."""
    CK = _ck()
    if hub.cylinder:
        return CK.cylinder((hub.x_base, 0.0, 0.0), (1.0, 0.0, 0.0), hub.base, hub.height)
    x_c, rho = hub.nose
    p0, p1 = (hub.x_base, 0.0, 0.0), (hub.x_base, hub.base, 0.0)
    pt, ptip = (hub.x_tangent, hub.top, 0.0), (hub.x_tip, 0.0, 0.0)
    a = 0.5 * np.arctan2(hub.top, hub.x_tangent - x_c)            # the arc's middle point
    pm = (x_c + rho * np.cos(a), rho * np.sin(a), 0.0)
    arc = CK.arc_edge(pt, pm, ptip)
    edges = [CK.line_edge(p0, p1)]
    if hub.x_tangent - hub.x_base > 1e-9 * hub.height:
        edges.append(CK.line_edge(p1, pt))
    edges += [arc, CK.line_edge(ptip, p0)]
    face = CK.planar_face(CK.wire(edges))
    return CK.revolve(face, (0.0, 0.0, 0.0), (1.0, 0.0, 0.0), 2.0 * np.pi)


def _boolean(name, a, b, fuzzy=FUZZY_MM):
    """cad_kernel's Cut, Common or Fuse of a and b with the fuzzy value."""
    try:
        return getattr(_ck(), name.lower())(a, b, fuzzy)
    except RuntimeError:
        raise KernelError(f"the hub's boolean {name} failed") from None


def footprint(blade_out, n=400, hub=None):
    """Points (mm) of the blade's footprint on the hub: the boundary of the faces the hub's surface left on
    the blade cut by it: the hub's analytic faces, not the blade's B-spline ones; with hub (a blade cut by a
    hub of NURBS surfaces, every face a B-spline) the faces whose edges all lie on the hub's surface."""
    CK = _ck()
    import vehicle_cad as VC
    faces = VC._shapes(blade_out, "FACE")
    if hub is None:
        faces = [f for f in faces if CK.surface_kind(f) != "bspline"]
    else:
        edges = [np.vstack([CK.edge_points(e, 60) for e in VC._shapes(f, "EDGE")]) for f in faces]
        faces = [f for f, q in zip(faces, edges)
                 if np.abs(np.hypot(q[:, 1], q[:, 2]) - hub.radius(q[:, 0])).max() < FOOT_ON_MM]
    if not faces:
        raise RuntimeError("the blade cut by the hub has no face on the hub: does its root reach into the hub?")
    return np.vstack([CK.edge_points(e, n) for f in faces for e in VC._shapes(f, "EDGE")])


def sector_wedge(p_h, th_ref, x_lo, x_hi, r_out, n_blades, k=1):
    """The solid wedge theta in p_h(x) - pi/Z .. p_h(x) + (2k - 1) pi/Z about the axis (hub_new's angle:
    atan2(y, z) - th_ref), x_lo .. x_hi, radius 0 .. r_out (mm): its two periodic sides, outer face and end
    caps from grids sharing their edges point for point (X_CAD_new.grid_to_bspline_surface), sewn."""
    from X_CAD_new import grid_to_bspline_surface
    import vehicle_cad as VC
    CK = _ck()
    n_r, n_s, n_x = SECTOR_N
    x = np.linspace(x_lo, x_hi, n_x)
    s = np.linspace(0.0, 1.0, n_s)
    rho = np.linspace(0.0, r_out, n_r)
    ph = lambda xx: th_ref + p_h(np.clip(xx, p_h.x[0], p_h.x[-1]))
    lo, hi = -np.pi / n_blades, (2 * k - 1) * np.pi / n_blades

    def point(xx, rr, th):
        return np.stack(np.broadcast_arrays(xx, rr * np.sin(th), rr * np.cos(th)), axis=-1)

    grids = [point(x[None, :], rho[:, None], (ph(x) + lo)[None, :]),
             point(x[None, :], rho[:, None], (ph(x) + hi)[None, :]),
             point(x[None, :], r_out, ph(x)[None, :] + (lo + (hi - lo) * s)[:, None])]
    for xe in (x_lo, x_hi):
        grids.append(point(xe, rho[:, None], (ph(xe) + lo + (hi - lo) * s)[None, :]))
    faces = [CK.natural_face(grid_to_bspline_surface(g / 1000.0), 1.0e-6) for g in grids]
    solid, free = VC._sewn_solid(faces)
    if free:
        raise RuntimeError(f"the periodic wedge has {free} free edges")
    return solid


def propeller_solid(blade, hub, n_blades, k=None):
    """k of the Z blades on the hub (mm, the blade frame): the whole propeller (k = Z or None: Z copies of the
    blade solid fused with the hub) or the periodic k/Z sector (the blade cut by the hub, its footprint's
    mid-line the centre curve p_h, the hub within the wedge of sector_wedge, the k blades turned 2 pi j / Z
    towards larger theta, all fused). blade: vehicle_cad.blade_solid's solid, its root ring inside the hub
    (or on the cylinder's surface; RuntimeError when it is not: root_outside). Returns (solid, info): info has
    the footprint's clearance from the sector's edges (deg), and for a sector seam_turn_deg and, when it was
    needed, hub_surfaces 'nurbs' with kernel_note.

    A conic hub's sector has the same faces in every design (4 Dec 2026: a mesh script counts on them): the
    hub's seam, where its surfaces of revolution start and end, is turned out of the wedge when it lies inside
    it (the cone would come out in two faces; seam_turn_deg: by how much, 0 for the hub as it is), and one
    blade on it has its ten faces in SECTOR_FACES' order whatever order the booleans left them in (in_order;
    faces_in_order: True, or False when they could not be told apart). A cylinder hub's solid sector, the
    Vehicle CAD's part, is left as the booleans give it (a campaign meshes its DRDC surfaces, X_CAD_new's).
    A conic hub's cut of the blade is checked (_cut_blade); when OpenCascade gets it, or the fuse, wrong
    (KernelError), the sector is built again with the hub as NURBS surfaces: the same solid, the hub's faces
    B-splines (hub_surfaces 'nurbs'; kernel_note: what failed)."""
    import vehicle_cad as VC
    Z = int(n_blades)
    k = Z if k is None else int(k)
    if not 1 <= k <= Z:
        raise ValueError(f"k blades out of {Z}: k must lie in 1 .. {Z}")
    out = root_outside(blade, hub)
    if out > ROOT_OUT_MM:
        raise RuntimeError(f"the blade's root is not completely on the hub: its root ring lies up to {out:.1f} mm "
                           f"outside the hub ({hub.describe('mm')})")
    solid_hub = hub_solid(hub)
    turns = [VC.transformed(blade, VC.turn_x(-2.0 * np.pi * j / Z), np.zeros(3)) for j in range(k)]  # towards
    if k == Z:
        return _one_solid(VC.fuse([solid_hub] + turns), "the propeller"), {"blades": Z}
    try:
        return _sector(blade, hub, solid_hub, Z, k)
    except KernelError as exc:
        if hub.cylinder:                                      # its ring lies on the hub: no cut to get wrong
            raise
        try:
            solid, info = _sector(blade, hub, solid_hub, Z, k, nurbs=True)
        except KernelError as again:
            raise KernelError(f"{exc}; and with the hub as NURBS surfaces: {again}") from None
        return solid, dict(info, hub_surfaces="nurbs", kernel_note=str(exc))


def _sector(blade, hub, solid_hub, Z, k, nurbs=False):
    """propeller_solid's periodic k/Z sector on the hub solid (nurbs: the hub's surfaces converted to
    B-splines first, cad_kernel.nurbs): (solid, info)."""
    import hub_new
    import vehicle_cad as VC
    CK = _ck()

    def cut(turn):                      # the hub (its seam turned by turn), the blade outside it, its footprint
        shape = solid_hub if not turn else VC.transformed(solid_hub, VC.turn_x(turn), np.zeros(3))
        shape = CK.nurbs(shape) if nurbs else shape
        out = blade if hub.cylinder else _cut_blade(blade, shape, hub)
        fp = _root_ring(blade) if hub.cylinder else footprint(out, hub=hub if nurbs else None)
        th_fp = np.arctan2(fp[:, 1], fp[:, 2])
        th_ref = float(np.arctan2(np.sin(th_fp).mean(), np.cos(th_fp).mean()))
        p_h = hub_new._centred_centre_curve(fp, th_ref, hub.x_base, hub.x_tip)[0]
        rel = np.arctan2(np.sin(th_fp - th_ref), np.cos(th_fp - th_ref)) - p_h(fp[:, 0])
        return shape, out, th_ref, p_h, float(np.degrees(np.pi / Z - np.abs(rel).max()))

    shape, blade_out, th_ref, p_h, gap = cut(0.0)
    turn = 0.0 if hub.cylinder else seam_turn(seam_angle(solid_hub), p_h, th_ref, hub.x_base, hub.x_tip, Z, k)
    if turn:                            # the seam lies in the wedge: the hub turned about its axis, cut again
        shape, blade_out, th_ref, p_h, gap = cut(turn)
    if gap < hub_new.FOOT_MARGIN_DEG:
        raise RuntimeError(f"the blade's footprint on the hub clears its sector's edges by {gap:.2f} deg only "
                           f"(at least {hub_new.FOOT_MARGIN_DEG:g} deg): with {Z} blades they overlap at the root")
    pad = SECTOR_PAD * hub.height
    wedge = sector_wedge(p_h, th_ref, hub.x_base - pad, hub.x_tip + pad, SECTOR_OUT * hub.r_max, Z, k)
    hub_sector = _boolean("Common", shape, wedge)
    parts = [VC.transformed(blade_out, VC.turn_x(-2.0 * np.pi * j / Z), np.zeros(3)) for j in range(k)]  # larger
    solid = _one_solid(VC.fuse([hub_sector] + parts), f"the {k}/{Z} sector")
    info = {"footprint_gap_deg": gap, "blades": k, "theta_ref_deg": float(np.degrees(th_ref)),
            "seam_turn_deg": float(np.degrees(turn))}
    if k == 1 and not hub.cylinder:     # the faces in SECTOR_FACES' order, whatever order the booleans left them in
        solid, info["faces_in_order"] = in_order(solid, hub, th_ref, p_h)
    return solid, info


def sector_faces(solid, hub, th_ref, p_h):
    """The faces of one blade on its 1/Z of a conic hub, by what each is: {name: face} over SECTOR_FACES, or
    None when the solid is not these ten faces, one of each. The hub's: base (its base plane), cone, nose, and
    the sector's two periodic sides (side_lo at the smaller angle, p_h - pi/Z). The blade's five (the DRDC
    surfaces): tip (the one that starts highest), the two sides (their mean outward normal is the most axial:
    face_down looks downstream, +x, face_up upstream) and the two that wrap the edges (edge_le the one
    upstream, where the leading edge is, edge_te the other)."""
    import vehicle_cad as VC
    CK = _ck()
    tol, out, blades = 0.05, {}, []
    for f in VC._shapes(solid, "FACE"):
        q = np.vstack([CK.edge_points(e, 40) for e in VC._shapes(f, "EDGE")])
        r = np.hypot(q[:, 1], q[:, 2])
        on = np.abs(r - hub.radius(np.clip(q[:, 0], hub.x_base + 1e-6, hub.x_tip - 1e-6)))
        if np.abs(q[:, 0] - hub.x_base).max() < tol:
            name = "base"
        elif on.max() < tol:
            name = "nose" if q[:, 0].min() > hub.x_tangent - tol else "cone"
        elif (r - hub.radius(np.clip(q[:, 0], hub.x_base + 1e-6, hub.x_tip - 1e-6))).max() < tol:
            off = r > 1e-3 * hub.r_max                                # a side: inside the hub, off its surface
            rel = np.arctan2(q[off, 1], q[off, 2]) - th_ref - p_h(np.clip(q[off, 0], p_h.x[0], p_h.x[-1]))
            name = "side_lo" if np.arctan2(np.sin(rel), np.cos(rel)).mean() < 0.0 else "side_hi"
        else:
            blades.append((f, q, r))
            continue
        if name in out:
            return None
        out[name] = f
    if len(blades) != 5:
        return None
    top = int(np.argmax([r.min() for _, _, r in blades]))
    out["tip"] = blades.pop(top)[0]

    def axial(face):                    # the axial part of the face's mean outward normal, on coarse triangles
        copy = CK.transformed(face, np.eye(3), np.zeros(3))           # of a copy: triangles left on the solid's
        v, t = CK.tessellate(copy, 0.02 * hub.r_max, 0.8)             # own faces crash the IGES writer later
        n = np.cross(v[t[:, 1]] - v[t[:, 0]], v[t[:, 2]] - v[t[:, 0]])
        return float(n[:, 0].sum() / max(np.linalg.norm(n, axis=1).sum(), 1e-30))

    nx = [axial(f) for f, _, _ in blades]
    sides = sorted(range(4), key=lambda i: -abs(nx[i]))[:2]
    if nx[sides[0]] * nx[sides[1]] >= 0.0:
        return None                                                   # the two sides must look opposite ways
    wraps = [i for i in range(4) if i not in sides]
    out["face_down"], out["face_up"] = (blades[i][0] for i in sorted(sides, key=lambda i: -nx[i]))
    r_lo = max(blades[i][2].min() for i in wraps)                     # the radii both edge faces cover
    r_hi = min(blades[i][2].max() for i in wraps)
    both = [(blades[i][2] > r_lo + 0.25 * (r_hi - r_lo)) & (blades[i][2] < r_hi) for i in wraps]
    if not (both[0].any() and both[1].any()):
        return None
    xm = [blades[i][1][m, 0].mean() for i, m in zip(wraps, both)]
    if not abs(xm[0] - xm[1]) > 1e-4 * hub.r_max:
        return None
    out["edge_le"], out["edge_te"] = (blades[i][0] for i in (wraps if xm[0] < xm[1] else wraps[::-1]))
    return out if set(out) == set(SECTOR_FACES) else None


def in_order(solid, hub, th_ref, p_h):
    """(solid, True): the sector with its faces in SECTOR_FACES' order (a mesh script counts on the faces'
    number and order): the solid itself when they are in it already, else made again around the same faces
    (cad_kernel.reordered). (solid, False) when its faces cannot be told (sector_faces: not these ten), or
    the solid made again is not valid: then it stays as the booleans left it."""
    import vehicle_cad as VC
    CK = _ck()
    try:
        named = sector_faces(solid, hub, th_ref, p_h)
    except (RuntimeError, ValueError):
        named = None
    if named is None:
        return solid, False
    want = [named[n] for n in SECTOR_FACES]
    if all(CK.is_same(a, b) for a, b in zip(VC._shapes(solid, "FACE"), want)):
        return solid, True
    again = CK.reordered(solid, want)
    return (again, True) if CK.is_valid(again) else (solid, False)


def seam_angle(solid_hub):
    """The angle theta = atan2(y, z) (rad) of a hub solid's seam, the half-plane in which its surfaces of
    revolution start and end: that of its edges that run along the hub, not round it (hub_solid's cone: its
    profile's plane, 90 deg; the cylinder: 0)."""
    import vehicle_cad as VC
    for e in VC._shapes(solid_hub, "EDGE"):
        pts = _ck().edge_points(e, 9)
        r = np.hypot(pts[:, 1], pts[:, 2])
        off = r > 1e-6 * max(float(r.max()), 1e-12)           # the points off the axis
        if off.sum() > 1:
            th = np.unwrap(np.arctan2(pts[off, 1], pts[off, 2]))
            if np.ptp(th) < 1e-9:
                return float(th[0])
    raise RuntimeError("the hub solid has no edge along it: no seam found")


def seam_turn(seam, p_h, th_ref, x_lo, x_hi, n_blades, k=1, clear_deg=SEAM_CLEAR_DEG):
    """The turn about x (rad; vehicle_cad.turn_x's angle, which takes theta to theta - turn) that takes a hub's
    seam, at the angle seam, out of the k/Z sector's wedge (sector_wedge: theta within th_ref + p_h(x) - pi/Z
    .. th_ref + p_h(x) + (2k - 1) pi/Z along the hub, x_lo .. x_hi). 0.0 when the seam is outside the wedge
    already (the hub stays as it is), or when the wedge winds all the way round the hub (no place for the
    seam); else the turn that puts the seam opposite the middle of the angles the wedge covers."""
    x = np.linspace(x_lo, x_hi, 401)
    ph = np.asarray(p_h(np.clip(x, p_h.x[0], p_h.x[-1])), dtype=float)
    lo, hi = float(ph.min()) - np.pi / n_blades, float(ph.max()) + (2 * k - 1) * np.pi / n_blades
    clear = np.radians(clear_deg)
    if hi - lo + 2.0 * clear >= 2.0 * np.pi:
        return 0.0
    mid = 0.5 * (lo + hi)
    rel = (seam - th_ref - mid + np.pi) % (2.0 * np.pi) - np.pi       # the seam from the wedge's middle
    if abs(rel) > 0.5 * (hi - lo) + clear:
        return 0.0
    return float(rel - np.pi)


def root_outside(blade, hub, n=400):
    """How far (mm) the blade solid's root ring, the edge its faces end on, lies outside the hub at most: its
    points' distance from the axis less the hub's radius there (0 beyond the hub's ends). Not above 0: the
    blade ends inside the hub (on a cylinder: on it), so the hub closes the root everywhere (4 Dec 2026: no
    propeller is built with part of its root off the hub)."""
    ring = _root_ring(blade, n)
    return float((np.hypot(ring[:, 1], ring[:, 2]) - hub.radius(ring[:, 0])).max())


def inside_hub(shape, hub, n=60):
    """How far (mm) a shape reaches inside the hub at most, on its edges: the hub's radius there less the
    points' distance from the axis (the hub has none beyond its ends). Not above 0 for a blade cut by its hub,
    whose lowest edge is its footprint on the hub's surface."""
    import vehicle_cad as VC
    pts = np.vstack([_ck().edge_points(e, n) for e in VC._shapes(shape, "EDGE")])
    return float((hub.radius(pts[:, 0]) - np.hypot(pts[:, 1], pts[:, 2])).max())


def _cut_blade(blade, solid_hub, hub):
    """The blade outside a conic hub: the blade solid cut by the hub, and the cut checked (4 Dec 2026): one
    solid with nothing of it left inside the hub. OpenCascade can split the blade at the hub's surface and keep
    both parts (seen on a root deep inside a cone: the cut came back as the whole blade in two solids); that is
    no cut, and a sector built on it would carry the blade's end inside the hub: KernelError (propeller_solid
    then cuts with the hub as NURBS surfaces, which that sample's cut came out right with)."""
    import vehicle_cad as VC
    out = _boolean("Cut", blade, solid_hub)
    n, deep = len(VC._shapes(out, "SOLID")), inside_hub(out, hub)
    if n != 1 or deep > CUT_IN_MM:
        raise KernelError(f"the hub did not cut the blade at its root: the cut left {n} solid{'' if n == 1 else 's'} "
                          f"reaching {max(deep, 0.0):.1f} mm inside the hub (OpenCascade's boolean failed on this "
                          f"shape)")
    return out


def _one_solid(shape, what):
    """The shape, which must be one solid (a fuse that left pieces apart is an error, not a result)."""
    import vehicle_cad as VC
    n = len(VC._shapes(shape, "SOLID"))
    if n != 1:
        raise KernelError(f"{what} came out as {n} solids, not one: the blades and the hub did not fuse")
    return shape


def _root_ring(blade, n=400):
    """The blade solid's root ring (mm): the boundary of its face on the hub cylinder (the non-B-spline face)."""
    return footprint(blade, n)


def write_iges_faces(shape, path):
    """IGES face by face (Faces mode): each face its own trimmed surface (entity 144) on a B-spline surface
    (128), the planes, cones, spheres and cylinders converted, as X_CAD_new's DRDC files have them; not one
    solid, so a mesher takes each face as its own model. mm."""
    CK = _ck()
    return CK.write_iges(CK.nurbs(shape), path)


def write_iges_solids(shape, path):
    """IGES in BRep mode (manifold solids, shells, faces with their trim loops), mm."""
    return _ck().write_iges(shape, path, brep=True)
