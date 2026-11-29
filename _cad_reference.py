"""
_cad_reference.py

Reference results of the samples' CAD for the web app's browser kernel (29 Nov 2026, Eddie's request): each
sample built as the design tool builds it, its STEP (and the propeller's IGES) copied to reference/, and its
faces, validity, volume, area, centroid and bounding box in reference/reference.dat. Run it on the desktop
(pythonocc-core) and commit reference/ with the code it was made from.

    python _cad_reference.py                 reference/ beside this file (about 5 minutes)
    python _cad_reference.py OUT_DIR

The samples:
    fin, wing        fin.txt, wing.txt
    hull, hull_half  suboff_hull.txt, whole and the half body
    rudder           the rudder modified below H as modify_control.py sets it up, saved as reference/rudder.txt
                     (kind rudder_h), so the browser opens the same set-up
    propeller        msc_blade.txt (its part: one blade on 1/Z of the cylinder hub, the DRDC surfaces and the
                     hub sector's: an open shell, so its volume and centroid are not a solid's); STEP and IGES
    vehicle          the Vehicle tab with all five at its default placement (the hull, the propeller as the
                     blade's part, four rudders, a fin, the wing pair), fused; its assembly file reference/
                     vehicle.txt

Each is measured on its STEP file read back (mm; cad_kernel: volume and area by adaptive integration to the
relative error 1e-7, the centroid the volume's, the box on the surfaces), every number with all its digits.
The header names the binding and its version: results compare to about 1e-13 on one OCCT version only.
"""

import datetime
import os
import shutil
import sys
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
EPS = 1.0e-7
COLUMNS = ("sample", "faces", "valid", "volume_mm3", "area_mm2", "cx_mm", "cy_mm", "cz_mm",
           "xmin_mm", "ymin_mm", "zmin_mm", "xmax_mm", "ymax_mm", "zmax_mm")


def binding_text():
    import importlib.metadata
    import cad_kernel as CK
    if CK.binding() == "OCC.Core":
        import OCC
        return f"pythonocc-core {getattr(OCC, 'VERSION', '?')}"
    try:
        return f"cadquery-ocp {importlib.metadata.version('cadquery-ocp')}"
    except importlib.metadata.PackageNotFoundError:
        return str(CK.binding())


def measure(step):
    import cad_kernel as CK
    shape = CK.read_step(step)
    vol, area = CK.mass_properties(shape, EPS)
    return [CK.count_faces(shape), int(CK.is_valid(shape)), vol, area, *CK.centroid(shape, EPS),
            *CK.bounding_box(shape).ravel()]


def built(ad, case, out_dir, **kw):
    """The adapter's build (the tool's button) into out_dir; the CAD's paths."""
    ad.out_dir = out_dir
    ad.settings["plot"] = False
    res = ad.build_task(case, **kw)()
    if res.get("error") or not res.get("view"):
        raise RuntimeError(f"{case}: {res.get('message', 'no CAD')}")
    return res["view"]


def vehicle(ref, work):
    """The Vehicle tab's start with every component, fused as its Vehicle CAD does (in this process); writes
    the assembly file ref/vehicle.txt. The vehicle's STEP."""
    import vehicle_cad as VC
    import xgeom_blade as XBL
    import xgeom_files as XF
    import xgeom_hull as XH
    import xgeom_rudder as XR
    import xgeom_vehicle as XV
    import xgeom_wing as XW
    files = {"hull": "suboff_hull.txt", "blade": "msc_blade.txt", "rudder": os.path.join(ref, "rudder.txt"),
             "fin": "fin.txt", "wing": "wing.txt"}
    make = {"hull": XH.HullAdapter, "blade": XBL.BladeAdapter, "rudder": XR.RudderAdapter, "fin": XW.FinAdapter,
            "wing": XW.WingAdapter}
    ads = {k: make[k](params=os.path.join(HERE, f)) for k, f in files.items()}
    for k, ad in ads.items():
        ad.out_dir = os.path.join(work, "vehicle", k)
        ad.settings["plot"] = False
    parts = {k: XV.PARTS[k](ad) for k, ad in ads.items()}
    pl = XV.default_placement(parts)
    segs, info = XV.assemble(parts, pl)
    rel = {k: os.path.relpath(os.path.join(HERE, f), ref).replace(os.sep, "/") for k, f in files.items()}
    XF.write_assembly(os.path.join(ref, "vehicle.txt"), XF.Assembly(
        name="vehicle", notes=["the Vehicle tab's start with every component, its default placement "
                               "(_cad_reference.py)"],
        components=rel, placement={k: "none" if getattr(pl, k) is None else str(getattr(pl, k))
                                   for k in XF.PLACEMENT_KEYS}))
    tasks = {k: ads[k].build_task("vehicle", half=False) for k in XV.active(parts, pl)}
    rec = VC.run_vehicle(os.path.join(work, "vehicle"), "vehicle", tasks, parts, info, pl, lambda t: None,
                         separate=False)["record"]
    if rec["solids"] != 1 or not rec["valid"]:
        raise RuntimeError(f"the vehicle: {rec['solids']} solid(s), valid {rec['valid']}")
    return rec["files"]["vehicle"]


def main():
    ref = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else os.path.join(HERE, "reference")
    os.chdir(HERE)                                        # the samples' files are relative to this folder
    sys.path.insert(0, HERE)
    os.environ.setdefault("MPLBACKEND", "Agg")
    import cad_kernel as CK
    if not CK.available():
        raise SystemExit("no OCCT binding here: install pythonocc-core (or cadquery-ocp)")
    import xgeom_blade as XBL
    import xgeom_hull as XH
    import xgeom_rudder as XR
    import xgeom_wing as XW
    os.makedirs(ref, exist_ok=True)
    rows, t_all = [], time.time()
    with tempfile.TemporaryDirectory() as work:
        def keep(name, step, iges=None):
            shutil.copyfile(step, os.path.join(ref, f"{name}.step"))
            if iges:
                shutil.copyfile(iges, os.path.join(ref, f"{name}.iges"))
            rows.append([name] + measure(os.path.join(ref, f"{name}.step")))
            print(f"{name}: {rows[-1][1]} faces, valid {bool(rows[-1][2])}, volume {rows[-1][3]:.6f} mm^3 "
                  f"({time.time() - t_all:.0f} s)", flush=True)

        keep("fin", built(XW.FinAdapter(params=os.path.join(HERE, "fin.txt")), "fin", work))
        keep("wing", built(XW.WingAdapter(params=os.path.join(HERE, "wing.txt")), "wing", work))
        hull = os.path.join(HERE, "suboff_hull.txt")
        keep("hull", built(XH.HullAdapter(params=hull), "hull", work, half=False))
        keep("hull_half", built(XH.HullAdapter(params=hull), "hull_half", work, half=True))
        rudder = XR.RudderAdapter()                       # modify_control.py's set-up, saved for the browser
        rudder.save_file(os.path.join(ref, "rudder.txt"))
        keep("rudder", built(XR.RudderAdapter(params=os.path.join(ref, "rudder.txt")), "rudder", work))
        step = built(XBL.BladeAdapter(params=os.path.join(HERE, "msc_blade.txt")), "propeller", work)
        keep("propeller", step, os.path.splitext(step)[0] + ".iges")
        keep("vehicle", vehicle(ref, work))
    with open(os.path.join(ref, "reference.dat"), "w", newline="\n") as fh:
        fh.write(f"# XGeom CAD reference (_cad_reference.py), {datetime.date.today().isoformat()}; "
                 f"{binding_text()}\n")
        fh.write("# each sample as the design tool builds it, measured on its STEP file read back: mm; volume and "
                 f"area adaptive to {EPS:g}, the centroid the volume's, the box on the surfaces\n")
        fh.write("# " + " ".join(COLUMNS) + "\n")
        for r in rows:
            fh.write(" ".join([r[0], str(r[1]), str(r[2])] + [repr(float(v)) for v in r[3:]]) + "\n")
    print(f"{os.path.join(ref, 'reference.dat')}: {len(rows)} samples in {time.time() - t_all:.0f} s")


if __name__ == "__main__":
    main()
