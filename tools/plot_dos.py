#!/usr/bin/env python3
"""Plot the density of states written by TASK: BANDS with DOS or PDOS.

Usage:
  python3 plot_dos.py FILE [out.png] [COLUMN ...]

FILE is one of
  DOS.dat          total density of states
  PDOS.dat         projected on species and shell, e.g. Si_3s, Si_3p
  PDOS_atoms.dat   projected on every atomic orbital, e.g. Si1_3px

Examples:
  python3 plot_dos.py DOS.dat
  python3 plot_dos.py PDOS.dat pdos.png
  python3 plot_dos.py PDOS.dat pdos.png Si_3p            one column only
  python3 plot_dos.py PDOS_atoms.dat o1.png O1_2px O1_2py O1_2pz

The highest occupied level is drawn at zero. It is read from the file. For an
open-shell run spin 1 is drawn upwards and spin 2 downwards. For PDOS files the
total density of states is added as a grey area if DOS.dat is in the same
folder.

Needs numpy and matplotlib (pip install numpy matplotlib).

What is in the files
  column 1        energy in eV, not shifted
  other columns   states/eV per cell; their names are in the "# E(eV)" line
  "# spin 2"      the table of the second spin starts (open-shell runs only)
"""

import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")          # write a file, no window needed
import matplotlib.pyplot as plt

# ---------------------------------------------------------------------------
# Settings you may want to change
# ---------------------------------------------------------------------------
EMIN, EMAX = None, None        # energy window in eV around the highest
                               # occupied level, e.g. -10, 5 (None = everything)
LINE_WIDTH = 1.3
FIG_SIZE = (6, 4)              # width, height in inches
DPI = 200                      # resolution of the picture


def read_dos(fname):
    """Return the column names, the highest occupied level (eV) and a list with
    one table (2D array) per spin."""
    names, evbm, tables, rows = [], 0.0, [], []
    for line in open(fname):
        if line.startswith("# E(eV)"):               # names of the columns
            names = line.split()[2:]
        elif line.startswith("# Highest occupied"):  # used as the zero of energy
            evbm = float(line.split("=")[1])
        elif line.startswith("#"):                   # any other comment
            continue
        elif line.strip():                           # a line of numbers
            rows.append([float(v) for v in line.split()])
        elif rows:                                   # blank line: this spin is complete
            tables.append(np.array(rows))
            rows = []
    if rows:
        tables.append(np.array(rows))
    return names, evbm, tables


# ---------------------------------------------------------------------------
# Command line
# ---------------------------------------------------------------------------
if len(sys.argv) < 2:
    sys.exit(__doc__)
fname = sys.argv[1]
out = sys.argv[2] if len(sys.argv) > 2 else os.path.splitext(fname)[0] + ".png"
wanted = sys.argv[3:]

names, evbm, tables = read_dos(fname)
is_total = "DOS" in names      # DOS.dat has a column called DOS

# ---------------------------------------------------------------------------
# Choose the columns
#   DOS.dat:  only the DOS, not the running number of electrons
#   PDOS:     all columns except the sum, unless the user gave names
# ---------------------------------------------------------------------------
if not wanted:
    wanted = ["DOS"] if is_total else [n for n in names if n != "sum"]
unknown = [n for n in wanted if n not in names]
if unknown:
    sys.exit("No such column: " + " ".join(unknown) + "\nAvailable: " + " ".join(names))

# ---------------------------------------------------------------------------
# Draw. sign = +1 for spin 1 (up) and -1 for spin 2 (down)
# ---------------------------------------------------------------------------
fig, ax = plt.subplots(figsize=FIG_SIZE)

# The total density of states behind the projections, as a grey area
total = os.path.join(os.path.dirname(fname), "DOS.dat")
if not is_total and os.path.exists(total):
    for table, sign in zip(read_dos(total)[2], (1, -1)):
        ax.fill_between(table[:, 0] - evbm, sign * table[:, 1], color="0.85", lw=0,
                        label="total" if sign == 1 else None)

palette = plt.get_cmap("tab10" if len(wanted) <= 10 else "tab20")
for table, sign in zip(tables, (1, -1)):
    for j, name in enumerate(wanted):
        col = names.index(name) + 1          # +1: column 0 is the energy
        ax.plot(table[:, 0] - evbm, sign * table[:, col], lw=LINE_WIDTH, color=palette(j % palette.N),
                label=name.replace("_", " ") if sign == 1 else None)   # one legend entry

# ---------------------------------------------------------------------------
# Axes
# ---------------------------------------------------------------------------
ax.axvline(0, color="0.4", lw=0.8, ls=":")   # highest occupied level
if len(tables) > 1:
    ax.axhline(0, color="0.4", lw=0.8)       # line between the two spins
else:
    ax.set_ylim(bottom=0)
ax.set_xlim(tables[0][0, 0] - evbm if EMIN is None else EMIN,
            tables[0][-1, 0] - evbm if EMAX is None else EMAX)
ax.set_xlabel("E − E$_{VBM}$ (eV)")
ax.set_ylabel("DOS (states/eV per cell)")
if not is_total or len(wanted) > 1:
    ax.legend(frameon=False, fontsize=9, ncol=1 + len(wanted) // 12)

fig.savefig(out, dpi=DPI, bbox_inches="tight")
print("Wrote", out)
