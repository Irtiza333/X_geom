"""
xgeom_space.py

A set-up file as a design space, for the optimization workflow (3 Dec 2026): Initial_sampling.py samples it, the
infill code proposes designs in it, xgeom_headless.py builds a design's CAD. A set-up is a component file of any
kind as the design tool saves it (Save set-up; xgeom_files.py). Everything about the design space is in it: the
free variables (Y) are the design variables, with their bounds, dependent bounds and relations
(xgeom_relations.py); the held ones (N), the geometry and the settings are the same in every design.

    import xgeom_space as XS
    space = XS.Space("my_blade.txt")
    space.names, space.bounds          # the design vector: one entry per free variable and its bounds (n, 2).
                                       # A variable with a dependent bound is in it as the fraction of the way
                                       # between its bounds, 0 to 1 (space.fractions names those), so the
                                       # vectors inside the bounds are a box and give designs inside their bounds
    x0 = space.x0                      # the set-up's own design
    why = space.problems(x)            # [] when the design can be built, else what stops it: an entry outside
                                       # its bounds, a relation that does not hold, dependent bounds that
                                       # cross, a design its component cannot build (design_problems; a rudder
                                       # modified below H that must keep the original inside and does not)
    values = space.values(x)           # {free variable: value}: what a sample file holds
    space.write_sample("samples/initial/sample_12.txt", x, case=12)
    x = space.vector(values)           # back from a sample's values
    space.write_setup("geometry/initial/sample_blade12.txt", x)      # the design as a set-up of its own, which
                                                                     # the design tool opens

    space, x, sample = XS.load_sample("samples/initial/sample_12.txt")   # a sample file with its set-up

The design vector is the kind's own (load_component's ld.space: blade_modify, wing_modify, hull_modify,
rudder_modify). numpy and the kind's module only: no OCC, no window.
"""

from __future__ import annotations

import os

import numpy as np

import xgeom_files as XF

BOUND_TOL = 1e-9                 # an entry this far outside its bounds (of their width) still counts as inside
SAME = 1e-7                      # a sample file's value this near its design's (of the value's size plus its entry's
                                 # bounds' width) is that design's: a round's table carries 10 figures, the file 12
_SPACES = {}                     # Space by (set-up path, its modification time): load_sample's


class Space:
    """The design space of a set-up file (see the module docstring)."""

    def __init__(self, setup):
        self.setup = os.path.abspath(setup)
        self.ld = XF.load(self.setup)
        self.kind = self.ld.kind
        sp = self.ld.space
        if not len(sp.names):
            raise ValueError(f"{setup}: no free variable. Tick the variables to vary (the free box of their rows) "
                             f"in the design tool and save the set-up again")
        self.names = list(sp.names)
        self.bounds = np.array(sp.bounds, dtype=float).reshape(-1, 2)
        self.fractions = tuple(sp.factors)
        self.x0 = np.asarray(sp.to_vector(self.ld.design), dtype=float)

    def __len__(self):
        return len(self.names)

    def design(self, x):
        """The kind's design of a design vector."""
        return self.ld.space.to_design(np.asarray(x, dtype=float))

    def values(self, x):
        """{free variable: value} of a design vector, a variable with a dependent bound by its value."""
        sp = self.ld.space
        full = dict(zip(sp.all_names, sp.full_vector(np.asarray(x, dtype=float))))
        return {n: float(full[n]) for n in self.names}

    def vector(self, values):
        """The design vector of {free variable: value} (a sample file's values); ValueError when the names are
        not the set-up's free variables."""
        try:
            return self.ld.space.vector_given(values)
        except ValueError as exc:
            raise ValueError(f"{os.path.basename(self.setup)}: {exc}") from None

    def mismatch(self, path, x):
        """Why a sample file is not the design vector x of this set-up, in a few words ('' when it is): it
        names another set-up file, its variables are not the free ones, or its values are another design's (to
        the figures the files carry: SAME). A campaign's check that a sample file found in its folder is the
        design of its table's row."""
        try:
            sample = XF.read_sample(path)
        except (OSError, ValueError) as exc:
            return str(exc).replace(f"{path}: ", "")
        x = np.asarray(x, dtype=float).ravel()
        if not same_file(sample.setup_path(), self.setup):
            return f"its set-up is {sample.setup}"
        if sorted(sample.values) != sorted(self.names) or x.size != len(self):
            return "its variables are not the set-up's free ones"
        want = self.values(x)
        got, want = (np.array([d[n] for n in self.names], dtype=float) for d in (sample.values, want))
        near = SAME * (np.abs(want) + self.bounds[:, 1] - self.bounds[:, 0])
        return "" if np.all(np.abs(got - want) <= near) else "its values are another design's"

    def problems(self, x):
        """What stops the design of x, as messages ([]: it can be built)."""
        x = np.asarray(x, dtype=float)
        lo, hi = self.bounds[:, 0], self.bounds[:, 1]
        tol = BOUND_TOL * (hi - lo)
        out = [f"{n} = {v:.8g} is outside its bounds {a:.8g} .. {b:.8g}"
               + (" (the fraction of the way between its dependent bounds)" if n in self.fractions else "")
               for n, v, a, b, t in zip(self.names, x, lo, hi, tol) if not a - t <= v <= b + t]
        if out:
            return out
        out = [text for _, text, _ in self.ld.space.violations(x)]
        if out:
            return out
        try:
            return list(self._design_problems(self.design(x)))
        except Exception as exc:                               # noqa: BLE001 - a design that cannot even be made
            return [f"{type(exc).__name__}: {exc}"]

    def _design_problems(self, design):
        ld, st = self.ld, self.ld.settings
        if self.kind == "blade":
            import blade_modify as BM
            return BM.design_problems(design, ld.params, st.get("clearance_mm", BM.CLEARANCE_MM),
                                      hub=st.get("hub", True))
        if self.kind == "hull":
            import hull_modify as HM
            return HM.design_problems(design)
        if self.kind == XF.MODIFIED:
            import rudder_modify as RM
            out = list(RM.design_problems(design, ld.space.orig, st["sections"], st["te_radius_mm"]))
            if not out and st.get("keep_inside"):              # the original as the lower bound of the shape
                depth = RM.inside_original(design, ld.space.orig, st["sections"], st["te_radius_mm"])["depth"]
                if depth > st["inside_tol_mm"]:
                    out.append(f"the rudder goes {depth:.3f} mm inside the original (keep_inside: at most "
                               f"{st['inside_tol_mm']:g} mm)")
            return out
        import wing_modify as WM
        return WM.design_problems(design, ld.params, int(st.get("sections", WM.SECTIONS)))

    def sample(self, x, case=None, notes=(), folder=None):
        """The xgeom_files.Sample of a design vector: its free variables' values, the set-up's path relative to
        folder (the sample file's; default the set-up's own)."""
        folder = os.path.dirname(self.setup) if folder is None else os.path.abspath(folder)
        return XF.Sample(XF.rel(self.setup, folder), case, list(notes), self.values(x))

    def write_sample(self, path, x, case=None, notes=()):
        """Write the design vector as a sample file (xgeom_files.write_sample); returns the path."""
        return XF.write_sample(path, self.sample(x, case, notes, os.path.dirname(os.path.abspath(path))))

    def write_setup(self, path, x, name=None, notes=None):
        """Write the design of x as a set-up file of its own (the kind's write_component: the set-up's
        variables, bounds, flags, relations, settings and geometry, the files it names relative to the new
        file); returns the path."""
        ld, design = self.ld, self.design(x)
        name = name or os.path.splitext(os.path.basename(path))[0]
        notes = list(ld.notes if notes is None else notes)
        if self.kind == "blade":
            import blade_modify as BM
            return BM.write_component(path, ld.params, design, ld.space, ld.settings, name, notes, ld.extra)
        if self.kind == "hull":
            import hull_modify as HM
            return HM.write_component(path, ld.params, design, ld.space, name, notes, ld.settings)
        if self.kind == XF.MODIFIED:
            import rudder_modify as RM
            return RM.write_component(path, design, ld.space, ld.params, ld.settings, name, notes)
        import wing_modify as WM
        return WM.write_component(path, ld.params, design, ld.space, ld.settings, name, notes, self.kind)

    def table_text(self, start=None):
        """The design space as a table (design_space.dat): one line per entry of the design vector, in the
        order of the rounds' tables: its name, bounds, the set-up's own value and what the entry is, 'value' or
        'fraction' (of the way between the variable's dependent bounds). start: the folder the set-up's path
        is written relative to."""
        setup = XF.rel(self.setup, start) if start else self.setup
        w = max(len(n) for n in self.names + ["# name"])
        out = [f"# XGeom design space: {len(self)} variables of {setup} (kind {self.kind})",
               "# an entry of the design vector per line, in the order of the tables' columns; entry: the "
               "variable's value, or the fraction of the way between its dependent bounds",
               f"{'# name':<{w}s}  {'low':>16s}  {'high':>16s}  {'setup':>16s}  entry"]
        for n, (lo, hi), v in zip(self.names, self.bounds, self.x0):
            out.append(f"{n:<{w}s}  {XF.num(lo, 12):>16s}  {XF.num(hi, 12):>16s}  {XF.num(v, 12):>16s}  "
                       + ("fraction" if n in self.fractions else "value"))
        return "\n".join(out) + "\n"


def read_table(path):
    """(names, bounds (n, 2), the set-up's own vector, the names that are fractions) of a design_space.dat."""
    names, rows, fractions = [], [], []
    with open(path) as fh:
        for k, line in enumerate(fh, start=1):
            parts = line.split()
            if not parts or parts[0].startswith("#"):
                continue
            if len(parts) != 5 or parts[4] not in ("value", "fraction"):
                raise ValueError(f"{path}, line {k}: '<name> <low> <high> <setup> value|fraction'")
            names.append(parts[0])
            rows.append([float(v) for v in parts[1:4]])
            if parts[4] == "fraction":
                fractions.append(parts[0])
    rows = np.array(rows, dtype=float).reshape(-1, 3)
    return names, rows[:, :2], rows[:, 2], tuple(fractions)


def same_file(a, b):
    """Do two paths name one file (as written, or as the system finds them when both are there)?"""
    a, b = os.path.abspath(a), os.path.abspath(b)
    if os.path.normcase(a) == os.path.normcase(b):
        return True
    try:
        return os.path.samefile(a, b)
    except OSError:
        return False


def space_of(setup):
    """The Space of a set-up file, read once while the file stays as it is."""
    setup = os.path.abspath(setup)
    key = (setup, os.path.getmtime(setup))
    if key not in _SPACES:
        _SPACES.clear()                                        # one set-up at a time: no pile of old ones
        _SPACES[key] = Space(setup)
    return _SPACES[key]


def load_sample(path, setup=None):
    """(space, design vector, sample) of a sample file: its values put into its set-up's design space (setup:
    another copy of the set-up file to use instead of the one the sample names). ValueError when the sample's
    variables are not the set-up's free ones."""
    sample = XF.read_sample(path)
    file = os.path.abspath(setup) if setup else sample.setup_path()
    if not os.path.isfile(file):
        raise ValueError(f"{path}: its set-up {sample.setup} is not there ({file}); give it with --setup")
    space = space_of(file)
    try:
        x = space.vector(sample.values)
    except ValueError as exc:
        raise ValueError(f"{path}: {exc}") from None
    return space, x, sample
