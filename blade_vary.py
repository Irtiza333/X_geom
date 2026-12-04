"""
blade_vary.py

What changes in a blade's component file (blade_modify.py, xgeom_files.py): its
vary lines, which parameters change and the range of their values, one line per
parameter in the header:

    # vary  pitch       Y  0.6  1.4      Y: a design variable, its values in 0.6 .. 1.4 (the range is optional)
    # vary  thickness   N                N: kept as the file has it

A name not listed is N. The vary lines are for hand-written files and table
files (no var lines); a set-up the tool saves has var lines instead, one per
variable with its free flag ('# var pitch.v1 1.24 0.6 1.4 Y'). xgeom_files.py
reads the lines; blade_modify.py takes them for the XGeom blade (blade_control.py,
the design tool). This module holds the names. (Until 3 Dec 2026 it also read
the lines for the MSc pipeline's Initial_sampling.py, read_vary and read_free;
the optimization workflow now takes the whole design space from the set-up:
xgeom_space.py.)
"""

from dataclasses import dataclass

CURVES = ("pitch", "chord", "thickness", "camber", "skew", "rake")   # the radial distributions
GLOBAL_SLOTS = ("radius", "hub_radius", "hub_height")             # the blade's own design variables, m
HUB_SLOTS = ("hub_base", "hub_top", "hub_x")                      # a conic hub's (prop_hub.py): its base and top
                                                                  # radii and the x of its base plane, m
VARY_NAMES = CURVES + GLOBAL_SLOTS + HUB_SLOTS                     # the parameters a '# vary' line names


@dataclass
class Vary:
    """A parameter's '# vary' line: changed (on, Y) or kept (N), and the range of its values (low, high) when
    given."""
    on: bool
    lo: float = None
    hi: float = None
