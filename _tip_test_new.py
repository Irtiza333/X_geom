"""
_tip_test_new.py

Test driver for the DRDC five-surface tip pipeline (the *_new modules).

Stage 1 (no pythonOCC needed): builds the BladeSurface for a benign midpoint
design, verifies the geometric invariants, builds the five surface grids and
checks that all shared edges are identical point sets; then the lay-out along
lines of the planform (tip_lines_new.py, 8 Dec 2026): on the same blade, and
on that blade with its tip swept round, which blade cuts cannot follow.

Stage 2 (requires pythonocc-core or cadquery-ocp, i.e. your normal CAD
environment; through cad_kernel): converts the grids to B-spline faces, sews,
writes IGES and reports topology counts.

Run:  python _tip_test_new.py [--coarse] [--no-cad]
"""

import sys
import time
import numpy as np

COARSE = "--coarse" in sys.argv
NO_CAD = "--no-cad" in sys.argv

from x_blade_new import X_blade
from tip_surfaces_new import build_drdc_grids, TipConfig

# Midpoints of the Initial_sampling bounds (a benign, non-rejected design).
pitch_con = np.array([1.025, 0.525, 0.55, 0.325, 0.325, 0.55])
chord_con = np.array([0.25, 0.65, 0.325, 0.55, 0.2])
CASE_ID = 99999


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name} {detail}")
    return ok


def grid_checks(tag, blade, grids):
    """The checks any lay-out's grids must pass: finite, the shared edges the
    same points, every point on the blade, no reversals, the root ring."""
    ok = True
    te, le, tip = grids["te_strip"], grids["le_strip"], grids["tip"]
    cp, cs = grids["central_pressure"], grids["central_suction"]
    ok &= check(f"{tag}: grids finite",
                all(bool(np.all(np.isfinite(g))) for g in (te, le, tip, cp, cs)),
                f"te {te.shape} le {le.shape} tip {tip.shape} cp {cp.shape}")
    pairs = [(cp[:, 0], te[:, 0]), (cp[:, -1], le[:, 0]),
             (cs[:, 0], te[:, -1]), (cs[:, -1], le[:, -1]),
             (cp[-1, :], tip[:, 0]), (cs[-1, :], tip[:, -1]),
             (te[-1, :], tip[0, :]), (le[-1, :], tip[-1, :])]
    worst = max(np.abs(a - b).max() for a, b in pairs)
    ok &= check(f"{tag}: all shared edges identical", worst == 0.0,
                f"worst {worst:.2e} m")
    par = grids["meta"]["params"]
    off = max(np.abs(blade.b(par[k][..., 0], np.clip(par[k][..., 1], blade.eta_min, 1.0))
                     - grids[k]).max() for k in par)
    ok &= check(f"{tag}: every grid point on the blade", off < 1e-9,
                f"worst {off:.2e} m")
    root_pts = np.vstack([te[0], le[0], cp[0], cs[0]])
    rr = np.sqrt(root_pts[:, 1] ** 2 + root_pts[:, 2] ** 2)
    ok &= check(f"{tag}: root ring at (extended) r_root",
                np.allclose(rr, blade.r_root * blade.d / 2.0, atol=1e-6),
                f"radius range [{rr.min():.6f}, {rr.max():.6f}]")
    mid = te.shape[1] // 2
    edge = max(np.abs(blade.b(0.0, np.clip(par["te_strip"][:, mid, 1], blade.eta_min, 1.0))
                      - te[:, mid]).max(),
               np.abs(blade.b(0.5, np.clip(par["le_strip"][:, mid, 1], blade.eta_min, 1.0))
                      - le[:, mid]).max())
    ok &= check(f"{tag}: the strips' middle column on the edges", edge < 1e-9,
                f"worst {edge:.2e} m")
    return ok


def stage_lines(blade, cfg, pitch, chord):
    """Stage 1c: the lay-out along lines of the planform."""
    from blade_surface_new import blade_surface_from_functions
    from x_blade_new import BASE_SKEW_ANGLE
    from tip_surfaces_new import surface_error
    import dataclasses
    ok = True
    print("== Stage 1c: the lay-out along lines of the planform ==")
    t0 = time.time()
    grids = build_drdc_grids(blade, dataclasses.replace(cfg, rows="lines", n_iter=0), verbose=False)
    meta = grids["meta"]
    print(f"  built in {time.time()-t0:.1f} s: {meta['N']} rows on the strips, {meta['N_t']} on the tip")
    ok &= grid_checks("lines", blade, grids)
    ok &= check("lines: rows lines, no row-direction reversals",
                meta["rows"] == "lines" and all(v == 0 for v in meta["reversals"].values()),
                str(meta["reversals"]))
    ok &= check("lines: the surfaces follow the blade", meta["fit_error"] <= meta["fit_tol"],
                f"within {meta['fit_error']*1000:.3f} mm ({meta['fit_tol']*1000:.2f} mm allowed; "
                f"refined: {meta['refined'] or 'nothing'})")
    for name in ("te_strip", "le_strip", "tip"):
        g = grids[name]
        L = np.sum(np.linalg.norm(np.diff(g, axis=1), axis=-1), axis=1)
        jump = np.max(np.abs(np.diff(L)) / np.maximum(L[:-1], 1e-12))
        ok &= check(f"lines: {name} row lengths smooth", jump < 0.35,
                    f"max row-to-row change {jump*100:.1f}%")

    # a row moved off the blade is seen
    moved = dict(grids)
    moved["tip"] = grids["tip"].copy()
    k = moved["tip"].shape[0] // 2
    moved["tip"][k, 20:40] += 0.005 * np.array([1.0, 0.0, 0.0])
    fit = surface_error(blade, moved)
    ok &= check("a row moved 5 mm off the blade is found", fit["grid"] == "tip" and fit["error"] > 2e-3
                and abs(fit["row"] - k) <= 1, f"{fit['error']*1000:.2f} mm, {fit['where']}")

    # a tolerance the surfaces cannot meet: no grids
    for label, kw, word in (("a tolerance out of reach is refused", dict(rows="lines", fit_tol=1e-8, refine=0),
                             "off the blade"),
                            ("an unknown rows is refused", dict(rows="planes"), "rows must be")):
        try:
            build_drdc_grids(blade, dataclasses.replace(cfg, n_iter=0, **kw), verbose=False)
            said = "no error"
        except ValueError as exc:
            said = str(exc)
        ok &= check(label, word in said, said[:90])

    # a tip swept round: its blade cuts cannot be traced, the lines follow it
    def hook(r):
        t = np.clip((np.asarray(r, dtype=float) - 0.85) / 0.15, 0.0, None)
        return BASE_SKEW_ANGLE(r) - 70.0 * t ** 2
    swept = blade_surface_from_functions(pitch, chord, SkewAngle=hook)
    t0 = time.time()
    grids = build_drdc_grids(swept, dataclasses.replace(cfg, n_iter=0), verbose=False)
    meta = grids["meta"]
    print(f"  the tip swept round 70 deg: built in {time.time()-t0:.1f} s, {meta['N']} rows on the strips, "
          f"{meta['N_t']} on the tip")
    ok &= check("swept tip: its cuts fail and the lines take over",
                meta["rows"] == "lines" and "blade cut" in str(meta["why"]), f"{meta['rows']}: {meta['why']}")
    ok &= grid_checks("swept tip", swept, grids)
    ok &= check("swept tip: the surfaces follow the blade", meta["fit_error"] <= meta["fit_tol"],
                f"within {meta['fit_error']*1000:.3f} mm ({meta['fit_tol']*1000:.2f} mm allowed; "
                f"refined: {meta['refined'] or 'nothing'})")
    ok &= check("swept tip: the blade's outline within the tolerance of the CAD's edges",
                meta["fit_outline"] <= meta["fit_tol"], f"{meta['fit_outline']*1000:.3f} mm")
    for name in ("te_strip", "le_strip", "tip"):
        g = grids[name]
        mid = g.shape[1] // 2
        L = np.sum(np.linalg.norm(np.diff(g, axis=1), axis=-1), axis=1)
        span = (np.linalg.norm(g[:, mid] - g[:, 0], axis=1) + np.linalg.norm(g[:, -1] - g[:, mid], axis=1))
        # a row follows the blade round its hook (2.2 times here); a march gone astray left 9 to 50 times
        ok &= check(f"swept tip: {name} rows not many times as long as their ends' distance",
                    float((L / span).max()) < 3.0, f"at most {float((L / span).max()):.2f} times")
    return ok


def main():
    all_ok = True

    print("== Stage 1a: blade surface ==")
    res = X_blade(pitch_con, chord_con, CASE_ID,
                  return_blade_surface=True, write_dat=False)
    points, min_dis, cv = res[0], res[1], res[2]
    blade = res[-1]
    print(f"  aero points {points.shape}, min_dis={min_dis:.4f}, cv={cv}")
    all_ok &= check("design accepted", cv == 0 and points.size > 0)

    eta = np.linspace(blade.eta_min, 1.0, 40)
    te_gap = np.linalg.norm(blade.b(0.0, eta) - blade.b(1.0, eta),
                            axis=1).max()
    all_ok &= check("TE closed (periodic)", te_gap < 1e-12,
                    f"max gap {te_gap:.2e} m")

    xi = np.linspace(0.0, 0.5, 40)
    fold_gap = np.linalg.norm(blade.b(xi, 1.0) - blade.b(1.0 - xi, 1.0),
                              axis=1).max()
    all_ok &= check("tip closed (fold identification)", fold_gap < 1e-12,
                    f"max gap {fold_gap:.2e} m")

    n = blade.normal(np.array([0.1, 0.3, 0.6, 0.9]),
                     np.array([0.3, 0.6, 0.9, 0.99]))
    all_ok &= check("normals finite", bool(np.all(np.isfinite(n))))

    # legacy agreement at a mid-blade station (away from TE cap / tip zone)
    # Pick the design station nearest r/R 0.656 straight from R_VALUES, so
    # the section index and its radius cannot disagree when the first
    # station moves (a hardcoded 0.17 here picked the wrong section once
    # R_VALUES started at 0.18).
    from x_blade_new import R_VALUES
    i_sec = int(np.argmin(np.abs(np.asarray(R_VALUES) - 0.656)))
    r_chk = float(R_VALUES[i_sec])
    sec = points[i_sec * 53:(i_sec + 1) * 53]
    from scipy.spatial import cKDTree
    xi_d = np.linspace(0, 1, 4000)
    surf = blade.b(xi_d, np.full_like(xi_d, blade.eta_of_r(r_chk)))
    dmax = cKDTree(surf).query(sec)[0].max()
    all_ok &= check(f"matches legacy section (r={r_chk:.3f})", dmax < 5e-4,
                    f"max {dmax*1000:.3f} mm")

    print("== Stage 1b: five-surface grids ==")
    cfg = (TipConfig(delta_c=0.05, n_wrap=61, n_iter=20,
                     n_outline=1500, max_curves=16)
           if COARSE else TipConfig())
    t0 = time.time()
    grids = build_drdc_grids(blade, cfg)
    print(f"  built in {time.time()-t0:.1f} s")
    te, le, tip = grids["te_strip"], grids["le_strip"], grids["tip"]
    cp, cs = grids["central_pressure"], grids["central_suction"]

    for name, g in (("te_strip", te), ("le_strip", le), ("tip", tip),
                    ("central_pressure", cp), ("central_suction", cs)):
        all_ok &= check(f"{name} finite {g.shape}",
                        bool(np.all(np.isfinite(g))))

    def emax(a, b):
        return np.abs(a - b).max()

    pairs = [
        ("cp|te", cp[:, 0], te[:, 0]), ("cp|le", cp[:, -1], le[:, 0]),
        ("cs|te", cs[:, 0], te[:, -1]), ("cs|le", cs[:, -1], le[:, -1]),
        ("cp|tip", cp[-1, :], tip[:, 0]), ("cs|tip", cs[-1, :], tip[:, -1]),
        ("te|tip", te[-1, :], tip[0, :]), ("le|tip", le[-1, :], tip[-1, :]),
    ]
    worst = max(emax(a, b) for _, a, b in pairs)
    all_ok &= check("all shared edges identical", worst == 0.0,
                    f"worst {worst:.2e} m")

    # no folds/crossings in any grid
    rev = grids["meta"]["reversals"]
    all_ok &= check("no row-direction reversals",
                    all(v == 0 for v in rev.values()), str(rev))

    # no wildly oversized cut rows (the failure that produced spurious lobes)
    for name, g in (("te_strip", te), ("le_strip", le), ("tip", tip)):
        L = np.sum(np.linalg.norm(np.diff(g, axis=1), axis=-1), axis=1)
        jump = np.max(np.abs(np.diff(L)) / np.maximum(L[:-1], 1e-12))
        all_ok &= check(f"{name} row lengths smooth", jump < 0.35,
                        f"max row-to-row change {jump*100:.1f}%")

    # root ring lies at the root radius
    root_pts = np.vstack([te[0], le[0], cp[0], cs[0]])
    rr = np.sqrt(root_pts[:, 1] ** 2 + root_pts[:, 2] ** 2)
    r_expect = blade.r_root * blade.d / 2.0        # extended root radius
    all_ok &= check("root ring at (extended) r_root",
                    np.allclose(rr, r_expect, atol=1e-6),
                    f"radius range [{rr.min():.6f}, {rr.max():.6f}], "
                    f"expected {r_expect:.6f} "
                    f"(design root {blade.r_root_design * blade.d / 2:.6f})")

    # the rows are the blade cuts, and the surfaces through them follow the
    # blade (not judged with the Sec. 7 smoothing on: --coarse)
    meta = grids["meta"]
    all_ok &= check("rows: blade cuts", meta["rows"] == "cuts" and meta["why"] is None,
                    f"{meta['rows']}, {meta['why']}")
    if cfg.n_iter == 0:
        all_ok &= check("the cuts' surfaces follow the blade",
                        meta["fit_error"] <= meta["fit_tol"],
                        f"within {meta['fit_error']*1000:.3f} mm "
                        f"({meta['fit_tol']*1000:.2f} mm allowed; {meta['fit_where']})")

    all_ok &= stage_lines(blade, cfg, res[5], res[6])

    if NO_CAD:
        print("== Stage 2 skipped (--no-cad) ==")
    else:
        print("== Stage 2: OCC faces + IGES ==")
        import cad_kernel as CK
        if not CK.available():
            print("  no pythonocc-core or cadquery-ocp here; "
                  "run stage 2 in the CAD environment.")
        else:
            from X_CAD_new import X_CAD
            shape = X_CAD(grids, CASE_ID)
            nf = CK.count_faces(shape)
            all_ok &= check("eight faces (the five and the hub sector's three)",
                            nf == 8, f"got {nf}")
            all_ok &= check("BRepCheck valid", CK.is_valid(shape))

    print("== RESULT:", "ALL PASS" if all_ok else "FAILURES PRESENT", "==")
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
