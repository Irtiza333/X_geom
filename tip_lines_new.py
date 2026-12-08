"""
tip_lines_new.py

The five surfaces of a blade laid out along lines of its planform (8 Dec 2026), for the blades whose blade cuts
(TM 2013-178 Sec. 6, blade_cuts_new.py) cannot be traced, or leave surfaces that do not follow the blade:
tip_surfaces_new.build_drdc_grids goes over to this lay-out by itself. The surfaces, their grids and their
shared edges are those of the blade cuts' lay-out (te_strip, central_pressure, le_strip, central_suction, tip;
rows and columns the same way, the same points on the edges two surfaces share); only the curves the rows
follow are others.

A point of a face is given by its station along the chord, sigma (0 at the leading edge, 1 at the trailing
edge), and its radius r (r/R). The lay-out is written in those two, in closed form, so it exists for any blade:
no plane is intersected with the surface and nothing is solved for.

  the strips     next to each edge a band of one width along the chord (TipConfig.strip_width, at most WIDEST of
                 the smallest chord beside the strips, so a slender blade keeps its central surfaces), from the
                 root to the split points. A row runs from its point on the band's inner side to its point on
                 the edge, the radius linear along it, the station the same share of the band's width at every
                 radius: rows that cannot cross, on any chord distribution. The root row is the root section.
  the central    between the two bands: the same share of the way from one to the other at every radius.
  surfaces
  the tip        from the line c9 between the bands' upper ends, over the outline, to c9's mirror image on the
                 other face: straight lines of the planform, (sigma - 1/2) x chord against r, with the chord
                 made concave where it is not (its least concave majorant), so that every line stays on the
                 blade; the strips' top rows, which are the family's two ends, bend away from straight lines,
                 and that bend is blended in across the family. On a blade whose chord narrows steadily to the
                 tip they are, to the eye, the curves planes cut.

Both faces carry the same (sigma, r) curves, so a row passes over its edge smoothly, as a plane's cut does.
Each row is a blade_cuts_new.BladeCut (two halves joined on the edge, each sampled by its length), so the grids
are sampled as the blade cuts' are. On the MSc blade the surfaces follow the blade as closely as the blade
cuts' do (0.6 mm at most, at the tip), in about a second where the cuts take a minute: nothing is marched.
On a blade whose tip turns sharply (a fast change of skew), the rows fan round the tip: the row through it
turns back on its neighbours (tip_surfaces_new counts those as row reversals), with no cell folded over.

numpy only; no pythonOCC.
"""

import numpy as np

from blade_cuts_new import BladeCut, _half_spline_knots

WIDEST = 0.35          # a strip's width along the chord: at most this share of the smallest chord beside the strips
DENSE = 400            # points along half a row, before it is sampled by its length


def station(xi):
    """sigma of xi: 0 at the leading edge (xi 1/2), 1 at the trailing edge (xi 0 and 1)."""
    return 0.5 * (1.0 - np.cos(np.pi * np.abs(1.0 - 2.0 * np.mod(np.asarray(xi, dtype=float), 1.0))))


def xi_of(sigma):
    """xi of the station sigma on the xi < 1/2 face. The other face's is 1 - xi (-xi across the trailing edge)."""
    return 0.5 * (1.0 - np.arccos(np.clip(1.0 - 2.0 * np.asarray(sigma, dtype=float), -1.0, 1.0)) / np.pi)


def chord(blade, r):
    """The chord along the stations (m) at r/R, as the surface has it: tapered to the tip and floored."""
    c = np.maximum(np.asarray(blade.ChordLength(r), dtype=float), blade.chord_floor)
    return c * blade.d * blade.canon.s_end


def concave(r, c):
    """The least concave function above the points (r, c), r rising: its own points (the upper hull)."""
    keep = []
    for i in range(len(r)):
        while len(keep) >= 2:
            a, b = keep[-2], keep[-1]
            if (c[b] - c[a]) * (r[i] - r[a]) <= (c[i] - c[a]) * (r[b] - r[a]):
                keep.pop()
            else:
                break
        keep.append(i)
    return r[keep], c[keep]


def line_grids(blade, cfg, outline, s_te, s_le, u_rows, t_common, u_tip, log=None):
    """The five grids of the lay-out along lines (see the module docstring).

    blade     the blade surface (blade_surface_new.BladeSurface)
    cfg       tip_surfaces_new.TipConfig: strip_width, strip_width_te, ur (the eta of the strips' inner ends)
    outline   tip_surfaces_new.OutlineCurve; s_te, s_le its split points (the strips' ends on the two edges)
    u_rows    where the rows of the strips and the central surfaces are, 0 .. 1 from the root to the top
              (a number: that many, evenly)
    t_common  the samples across a row (tip_surfaces_new.cross_samples)
    u_tip     where the tip's rows meet c9 and the outline, 0 .. 1 from the trailing-edge strip to the other

    Returns ({name: grid (rows, cols, 3), m}, {name: (rows, cols, 2) the points' (xi, eta)}, info): the grids
    as build_drdc_grids returns them; xi runs on below 0 across the trailing edge, as the blade cuts' does.
    """
    log = log or (lambda *a, **k: None)
    eta0 = float(blade.eta_min)
    p_te, _ = outline.param_at_s(s_te)
    p_le, _ = outline.param_at_s(s_le)
    eta_h = float(cfg.ur[1])
    if not eta0 < eta_h < min(p_te[1], p_le[1]):
        raise ValueError(f"the strips' inner sides end at eta {eta_h:.3f}, which is not between the root "
                         f"({eta0:.3f}) and the split points ({min(p_te[1], p_le[1]):.3f})")
    r0, r_h = float(blade.r_of_eta(eta0)), float(blade.r_of_eta(eta_h))
    r_te, r_le = float(blade.r_of_eta(p_te[1])), float(blade.r_of_eta(p_le[1]))

    # ---- the bands beside the edges ---------------------------------------
    c_min = float(chord(blade, np.linspace(r0, max(r_te, r_le), 801)).min())
    w = 0.07 if cfg.strip_width is None else float(cfg.strip_width)
    w_le = min(w * blade.d, WIDEST * c_min)
    w_te = min((w if cfg.strip_width_te is None else float(cfg.strip_width_te)) * blade.d, WIDEST * c_min)
    if min(w_le, w_te) < w * blade.d:
        log(f"[tip_lines] strips {w_te:.4f} m (TE) and {w_le:.4f} m (LE) wide, not {w * blade.d:.4f} m: the "
            f"smallest chord beside them is {c_min:.4f} m")

    def side_te(r):                                  # sigma of the trailing-edge band's inner side
        return 1.0 - w_te / chord(blade, r)

    def side_le(r):
        return w_le / chord(blade, r)

    n_t = len(t_common)
    u_rows = (np.linspace(0.0, 1.0, int(u_rows)) if np.ndim(u_rows) == 0
              else np.asarray(u_rows, dtype=float))
    mu = np.linspace(0.0, 1.0, DENSE)
    a = 1.0 - (1.0 - mu) ** 2                        # along half a row: 0 on the inner side, 1 on the edge, where
                                                     # xi goes like the root of the station's distance to it

    def sample(pa, pb):
        """A row from its two halves' parameter points: (points, (xi, eta)) at t_common."""
        cut = BladeCut(blade, _half_spline_knots(blade, pa), _half_spline_knots(blade, pb))
        par = cut.param(t_common)
        par[:, 1] = np.clip(par[:, 1], eta0, 1.0)
        return blade.b(par[:, 0], par[:, 1]), par

    def side_radii(side):
        """Radii of the rows' points on a band's inner side: equal steps of its length (on the xi < 1/2 face)."""
        r = np.linspace(r0, r_h, 801)
        pts = blade.b(xi_of(side(r)), np.clip(blade.eta_of_r(r), eta0, 1.0))
        s = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(pts, axis=0), axis=1))])
        out = np.interp(u_rows * s[-1], s, r)
        out[0], out[-1] = r0, r_h
        return out

    def edge_radii(branch, s_edge, r_top):
        """Radii of the rows' points on an edge: at the outline's arclengths s_edge."""
        m = outline.branch == branch
        o = np.argsort(outline.s[m])
        out = np.asarray(blade.r_of_eta(np.interp(s_edge, outline.s[m][o], outline.params[m, 1][o])), dtype=float)
        out[0], out[-1] = r0, r_top
        return out

    def strip(te):
        side = side_te if te else side_le
        ra = side_radii(side)
        re = (edge_radii(0, u_rows * s_te, r_te) if te else
              edge_radii(2, 1.0 - u_rows * (1.0 - s_le), r_le))
        r = ra[:, None] + a[None, :] * (re - ra)[:, None]
        sg = side(r)
        sigma = sg + a[None, :] * (1.0 - sg) if te else sg * (1.0 - a[None, :])
        xi = xi_of(sigma)
        xi[:, -1] = 0.0 if te else 0.5               # the edge itself
        eta = np.clip(blade.eta_of_r(r), eta0, 1.0)
        rows, par = np.empty((len(u_rows), n_t, 3)), np.empty((len(u_rows), n_t, 2))
        for i in range(len(u_rows)):
            other = -xi[i] if te else 1.0 - xi[i]    # the same curve on the other face
            rows[i], par[i] = sample(np.stack([xi[i], eta[i]], axis=-1),
                                     np.stack([other[::-1], eta[i][::-1]], axis=-1))
        return rows, par, ra

    te_rows, te_par, ra_te = strip(True)
    le_rows, le_par, ra_le = strip(False)

    # ---- the tip: straight lines of the planform --------------------------
    rt = np.unique(np.concatenate([np.linspace(r_h, blade.r_tip, 2001),
                                   blade.r_tip - (blade.r_tip - r_h) * np.geomspace(1.0e-10, 1.0, 600)]))
    hull_r, hull_c = concave(rt, chord(blade, rt))

    def width(r):
        return np.interp(r, hull_r, hull_c)

    sg_a, sg_b = float(side_te(r_h)), float(side_le(r_h))            # c9: from one band's upper end to the other's
    bow = []                                         # how far the strips' top rows lie off their own chord lines
    for te, r_top in ((True, r_te), (False, r_le)):
        r = r_h + a * (r_top - r_h)
        sg = side_te(r) if te else side_le(r)
        x = ((sg + a * (1.0 - sg) if te else sg * (1.0 - a)) - 0.5) * width(r)
        bow.append(x - ((1.0 - a) * x[0] + a * x[-1]))

    tip_rows, tip_par = np.empty((len(u_tip), n_t, 3)), np.empty((len(u_tip), n_t, 2))
    tip_rows[0], tip_par[0] = te_rows[-1], te_par[-1]                # the strips' top rows are the tip's ends
    tip_rows[-1], tip_par[-1] = le_rows[-1], le_par[-1]
    for k in range(1, len(u_tip) - 1):
        u = float(u_tip[k])
        pe, br = outline.param_at_s(s_te + u * (s_le - s_te))
        r_o = float(blade.r_of_eta(pe[1]))
        sg_9 = sg_a + u * (sg_b - sg_a)
        r = r_h + a * (r_o - r_h)
        x = ((1.0 - a) * (sg_9 - 0.5) * width(r_h) + a * (float(station(pe[0])) - 0.5) * width(r_o)
             + (1.0 - u) * bow[0] + u * bow[1])
        xi = xi_of(np.clip(0.5 + x / width(r), 0.0, 1.0))
        eta = np.clip(blade.eta_of_r(r), eta0, 1.0)
        xi[0], eta[0] = xi_of(sg_9), eta_h
        xi[-1], eta[-1] = pe
        other = -xi if br == 0 else 1.0 - xi         # across the trailing edge xi runs on below 0
        tip_rows[k], tip_par[k] = sample(np.stack([xi, eta], axis=-1),
                                         np.stack([other[::-1], eta[::-1]], axis=-1))

    # ---- the central surfaces ----------------------------------------------
    r = ra_te[:, None] + u_tip[None, :] * (ra_le - ra_te)[:, None]
    sa, sb = side_te(r), side_le(r)
    xi = xi_of(sa + u_tip[None, :] * (sb - sa))
    eta = np.clip(blade.eta_of_r(r), eta0, 1.0)
    cp_par = np.stack([xi, eta], axis=-1)
    cs_par = np.stack([1.0 - xi, eta], axis=-1)
    cp = blade.b(cp_par[..., 0], cp_par[..., 1])
    cs = blade.b(cs_par[..., 0], cs_par[..., 1])
    for g, p, col in ((cp, cp_par, 0), (cs, cs_par, -1)):            # the edges shared with the wrap surfaces
        g[:, 0], p[:, 0] = te_rows[:, col], te_par[:, col]
        g[:, -1], p[:, -1] = le_rows[:, col], le_par[:, col]
        g[-1, :], p[-1, :] = tip_rows[:, col], tip_par[:, col]

    grids = dict(te_strip=te_rows, le_strip=le_rows, tip=tip_rows, central_pressure=cp, central_suction=cs)
    params = dict(te_strip=te_par, le_strip=le_par, tip=tip_par, central_pressure=cp_par, central_suction=cs_par)
    return grids, params, dict(width_te=w_te, width_le=w_le)
