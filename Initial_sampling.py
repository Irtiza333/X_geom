"""
Initial_sampling.py

The entry point of an optimization campaign on an XGeom set-up (3 Dec 2026; it replaces the MSc pitch-and-chord
script of this name, which also built the CAD). It reads the design space from a set-up file, the component file
the design tool saves (Save set-up): every free variable with its bounds, dependent bounds and relations
(xgeom_space.py). It draws the first designs by Latin hypercube sampling and writes each as a sample file, the
values of the free variables, which xgeom_headless.py builds the CAD from. It builds no CAD itself.

    python Initial_sampling.py my_blade.txt                  round 0: N_SAMPLES designs of the set-up
    python Initial_sampling.py my_blade.txt --samples 50 --seed 7
    python Initial_sampling.py --round 3                     round 3: the sample files of the designs the infill
                                                             code proposed (infill3_control_points.txt)
    python xgeom_headless.py --round 0                       then the CAD of a round's samples

Written, in the campaign folder (--root; default this file's folder) under pipeline_config's names, the Prop_hull
workflow's (round 0 is 'initial', round r 'infill<r>'; case number = 100 r + row):
    Training_3d/design_space.dat            the design vector, an entry per line: name, low, high, the set-up's
                                            own value, and 'value' or 'fraction' (a variable with a dependent
                                            bound is in the vector as the fraction of the way between its bounds,
                                            0 to 1); its first line names the set-up. What the infill code needs
    Training_3d/<tag>_control_points.txt    the round's designs, a design vector per row under the names (the
                                            table the infill code reads and, from round 1, writes)
    samples/<tag>/sample_<case>.txt         a sample file per design (xgeom_files.py, '# XGeom sample'): the
                                            set-up's path, the case and the free variables' values

Round 0: a Latin hypercube of N_SAMPLES points over the bounds (scipy.stats.qmc; LHS_OPTIMIZATION, LHS_SEED). A
point whose design cannot be built (xgeom_space.Space.problems: a relation that does not hold, dependent bounds
that cross, a design its component refuses, such as blades that touch) is no sample: when any point fails, a
hypercube OVERSAMPLE times larger is drawn and the N_SAMPLES most spread-out buildable points are kept (as the
Prop_hull optimizer's round 0). The vectors are rounded to FIGURES figures, so the table, the sample files and the
CAD hold the same numbers.
A later round: the infill code's table is read and its sample files written; a row that cannot be built is
reported and still written (the CAD step rejects it). So is a row of a round-0 table kept from an earlier run.
Nothing is overwritten: a round keeps its table and its sample files, and only the missing ones are written, so
the script can be run again. The set-up must stay as it is during a campaign: design_space.dat is checked against it.
A sample file that is there already must be its table's row of this set-up: one left from another table or
set-up stops the script (it would be built in the place of this round's design).
"""

from __future__ import annotations

import argparse
import os
import re
import sys
from pathlib import Path

import numpy as np

import xgeom_space as XS
from pipeline_config import case_id, infill_paths, round_tag
from pipeline_io import load_table, split_case_ids

# ============================== Settings ==============================

N_SAMPLES = 50                 # round-0 designs (--samples); at most 100: a case number is 100 r + row
LHS_SEED = 20261203
LHS_OPTIMIZATION = "random-cd"
OVERSAMPLE = 20                # when points fail: a hypercube this many times larger, the most spread-out kept
FIGURES = 10                   # figures of a design vector's entries (the tables, the sample files, the CAD)


# ============================== The round's files ==============================

def rounded(x):
    """Design vectors to FIGURES figures (what the table's text holds)."""
    return np.array([[float(f"{v:.{FIGURES}g}") for v in row] for row in np.atleast_2d(x)], dtype=float)


def table_text(names, x):
    return " ".join(names) + "\n" + "".join(" ".join(f"{v:.{FIGURES}g}" for v in row) + "\n" for row in x)


def read_designs(path, space):
    """(rows, design vectors) of a round's table: a design per row (after an optional line of names), an optional
    leading column of row numbers."""
    try:
        rows, x = split_case_ids(load_table(path), len(space))
    except ValueError as exc:
        raise SystemExit(f"{path}: {exc} (the set-up has {len(space)} free variables)") from None
    return [int(r) for r in rows], x


def check_space(space, path, say=print):
    """Write design_space.dat, or check that the one there is this set-up's (the campaign's design space must
    not change under its tables)."""
    path = Path(path)
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        with open(path, "w", newline="\n") as fh:
            fh.write(space.table_text(path.parent))
        say(f"written {path}")
        return
    names, bounds, _, fractions = XS.read_table(path)
    same = (names == space.names and set(fractions) == set(space.fractions)
            and np.allclose(bounds, space.bounds, rtol=1e-9, atol=1e-12))
    if not same:
        raise SystemExit(f"{path} is not the design space of {space.setup}: the campaign's set-up has changed (its "
                         f"free variables or their bounds). Use the set-up the campaign started with, or start a "
                         f"new campaign in another folder (--root)")


def setup_of(path):
    """The set-up a design_space.dat names in its first line."""
    with open(path) as fh:
        found = re.match(r"# XGeom design space: \d+ variables of (.+) \(kind \w+\)\s*$", fh.readline())
    if not found:
        raise SystemExit(f"{path}: its first line does not name the set-up")
    return os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(path)), found.group(1)))


def write_samples(space, rows, x, r, folder):
    """The sample files of a round's designs (the missing ones); returns how many were written. A sample file
    that is there already must be the table's row of this set-up: SystemExit when one is not (a folder left
    from another table or set-up: nothing is overwritten, and its files would be built in the place of this
    round's designs)."""
    tag, written, wrong = round_tag(r), 0, []
    for row, xi in zip(rows, x):
        path = Path(folder) / f"sample_{case_id(r, row)}.txt"
        why = space.mismatch(path, xi) if path.exists() else ""
        if why:
            wrong.append(f"{path.name}: {why}")
    if wrong:
        raise SystemExit(f"sample files that are not the designs of {tag}_control_points.txt and "
                         f"{os.path.basename(space.setup)}: {len(wrong)} in {folder} (" + "; ".join(wrong[:3])
                         + ("; ..." if len(wrong) > 3 else "") + "). They are left from another table or set-up "
                         "and nothing is overwritten: move or delete that folder, then run this again")
    for row, xi in zip(rows, x):
        case = case_id(r, row)
        path = Path(folder) / f"sample_{case}.txt"
        if path.exists():
            continue
        space.write_sample(path, xi, case, [f"round {r} ({tag}), row {row} of {tag}_control_points.txt"])
        written += 1
    return written


# ============================== Round 0: the Latin hypercube ==============================

def spread_out(u, n):
    """Indices of n points of u spread over the space: the one nearest the centre, then n - 1 times the one
    farthest from those already taken (the Prop_hull optimizer's)."""
    chosen = [int(np.argmin(np.sum((u - 0.5) ** 2, axis=1)))]
    nearest = np.sum((u - u[chosen[0]]) ** 2, axis=1)
    while len(chosen) < n:
        j = int(np.argmax(nearest))
        chosen.append(j)
        nearest = np.minimum(nearest, np.sum((u - u[j]) ** 2, axis=1))
    return np.array(chosen)


def to_vectors(space, u):
    """Unit coordinates -> design vectors, rounded to FIGURES figures inside the bounds."""
    lo, hi = space.bounds[:, 0], space.bounds[:, 1]
    return np.clip(rounded(lo + np.clip(u, 0.0, 1.0) * (hi - lo)), lo, hi)


def buildable(space, x):
    """(the rows of x that can be built, {reason: count} of the others)."""
    keep, why = [], {}
    for i, xi in enumerate(x):
        problems = space.problems(xi)
        if problems:
            key = re.sub(r"[-+]?\d+\.?\d*(?:e[-+]?\d+)?", "#", problems[0])[:70]      # the kind of problem
            why[key] = why.get(key, 0) + 1
        else:
            keep.append(i)
    return np.array(keep, dtype=int), why


def latin_hypercube(space, n, seed=LHS_SEED, oversample=OVERSAMPLE, optimization=LHS_OPTIMIZATION, say=print):
    """n buildable design vectors of the space: a Latin hypercube of n points, or, when some of them cannot be
    built, the n most spread out of the buildable points of one oversample times larger."""
    from scipy.stats import qmc
    d = len(space)
    u = qmc.LatinHypercube(d=d, optimization=optimization, seed=seed).random(n)
    x = to_vectors(space, u)
    keep, why = buildable(space, x)
    if len(keep) == n:
        say(f"Latin hypercube ({optimization}, seed {seed}): {n} designs, all buildable")
        return x
    say(f"Latin hypercube ({optimization}, seed {seed}): {n - len(keep)} of {n} designs cannot be built ("
        + "; ".join(f"{k}: {v}" for k, v in why.items()) + f"); drawing {oversample * n} to pick {n} from")
    u = qmc.LatinHypercube(d=d, optimization=optimization, seed=seed + 1).random(oversample * n)
    x = to_vectors(space, u)
    keep, why = buildable(space, x)
    if len(keep) < n:
        raise SystemExit(f"only {len(keep)} of {oversample * n} Latin-hypercube designs can be built ("
                         + "; ".join(f"{k}: {v}" for k, v in why.items()) + "): narrow the bounds in the set-up, "
                         "or raise OVERSAMPLE")
    lo, hi = space.bounds[:, 0], space.bounds[:, 1]
    unit = (x[keep] - lo) / (hi - lo)
    say(f"{len(keep)} of {oversample * n} can be built ({100.0 * len(keep) / (oversample * n):.0f} %); the {n} most "
        f"spread out kept")
    return x[keep][spread_out(unit, n)]


# ============================== Main ==============================

def run(setup=None, round_num=0, root=None, samples=N_SAMPLES, seed=LHS_SEED, say=print):
    """One round's designs as sample files (see the module docstring); returns (the Space, the design vectors,
    the round's paths)."""
    r = int(round_num)
    paths = infill_paths(r, root=root)
    if setup is None:
        if not paths["design_space"].exists():
            raise SystemExit(f"which set-up? Give the set-up file (round 0 writes {paths['design_space']}, which "
                             f"later rounds take it from)")
        setup = setup_of(paths["design_space"])
    try:
        space = XS.Space(setup)
    except (OSError, ValueError) as exc:
        raise SystemExit(str(exc)) from None
    say(f"{os.path.basename(space.setup)} (kind {space.kind}): {len(space)} free variables"
        + (f", {len(space.fractions)} of them as fractions between dependent bounds" if space.fractions else ""))
    check_space(space, paths["design_space"], say)
    table = paths["control_points"]
    existed = table.exists()
    if existed:
        rows, x = read_designs(table, space)
        say(f"{table.name}: {len(x)} designs" + (" (kept as it is: delete it to draw round 0 again)" if r == 0 else ""))
    elif r == 0:
        x = latin_hypercube(space, int(samples), int(seed), say=say)
        rows = list(range(len(x)))
        table.parent.mkdir(parents=True, exist_ok=True)
        with open(table, "x", newline="\n") as fh:                       # never overwrite
            fh.write(table_text(space.names, x))
        say(f"written {table}")
    else:
        raise SystemExit(f"{table} is not there: round {r}'s designs come from the infill code")
    if existed:                                # a table from before (the infill code's, or a round 0 kept): say
        for row, xi in zip(rows, x):           # which of its rows cannot be built (the CAD step rejects them)
            problems = space.problems(xi)
            if problems:
                say(f"  row {row} (case {case_id(r, row)}) cannot be built: {problems[0]}")
    n = write_samples(space, rows, x, r, paths["samples_dir"])
    say(f"{n} sample files written in {paths['samples_dir']} ({len(x) - n} were there); cases "
        f"{case_id(r, rows[0])} to {case_id(r, rows[-1])}. Next: python xgeom_headless.py --round {r}")
    return space, x, paths


def main(argv=None):
    ap = argparse.ArgumentParser(description="The designs of an optimization round as sample files, from an XGeom "
                                             "set-up file; round 0 by Latin hypercube sampling.")
    ap.add_argument("setup", nargs="?", help="the set-up file (a component file saved by the design tool); a later "
                                             "round takes it from design_space.dat")
    ap.add_argument("--round", type=int, default=0, dest="round_num",
                    help="0 (default): draw the first designs; r: the sample files of round r's table")
    ap.add_argument("--samples", type=int, default=N_SAMPLES, help=f"round-0 designs (default {N_SAMPLES})")
    ap.add_argument("--seed", type=int, default=LHS_SEED, help=f"the Latin hypercube's seed (default {LHS_SEED})")
    ap.add_argument("--root", default=None, help="the campaign folder (default: this file's folder)")
    args = ap.parse_args(argv)
    if not 1 <= args.samples <= 100:
        ap.error("--samples: 1 to 100 (pipeline_config.case_id: at most 100 designs a round)")
    run(args.setup, args.round_num, args.root, args.samples, args.seed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
