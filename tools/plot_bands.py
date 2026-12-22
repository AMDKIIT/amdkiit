#!/usr/bin/env python3
"""Plot the band structure in bands.dat (TASK: BANDS with KPOINTS: PATH).

Usage:
  python3 plot_bands.py bands.dat E_VBM [out.png]

E_VBM is the energy (eV) drawn as zero: the "Highest occupied (eV)" value in
the output of the run. The default output file is bands.png.

Example:
  python3 plot_bands.py bands.dat 4.397159 bands.png

Needs numpy and matplotlib (pip install numpy matplotlib).

What is in bands.dat
  column 1        position along the k path, in units of 2 pi / a
  columns 2, 3..  one band each, energy in eV, not shifted
  "# vertex"      position, k point and label of each corner of the path
  blank line      the path is interrupted here, for example at X|K
  "# spin"        a new spin block starts (open-shell runs only)
"""

import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")          # write a file, no window needed
import matplotlib.pyplot as plt

# ---------------------------------------------------------------------------
# Settings you may want to change
# ---------------------------------------------------------------------------
EMIN, EMAX = None, None        # energy window in eV around E_VBM, e.g. -5, 5
                               # (None = show everything)
COLORS = ("tab:blue", "tab:red")   # spin 1, spin 2
STYLES = ("-", "--")               # spin 1 solid, spin 2 dashed
LINE_WIDTH = 1.2
FIG_SIZE = (5, 4.5)            # width, height in inches
DPI = 200                      # resolution of the picture

# ---------------------------------------------------------------------------
# Command line
# ---------------------------------------------------------------------------
if len(sys.argv) not in (3, 4):
    sys.exit(__doc__)
fname, evbm = sys.argv[1], float(sys.argv[2])
out = sys.argv[3] if len(sys.argv) > 3 else "bands.png"

# ---------------------------------------------------------------------------
# Read the file
#   ticks: list of (position, label), one per corner of the path
#   spins: list with one table (list of rows) per spin
# ---------------------------------------------------------------------------
ticks, spins, rows = [], [], []
for line in open(fname):
    if line.startswith("# vertex"):          # after the colon: x, k1, k2, k3, label
        w = line.split(":")[1].split()
        ticks.append((float(w[0]), w[4] if len(w) > 4 else ""))
    elif line.startswith("# spin"):          # start a new table
        rows = []
        spins.append(rows)
    elif line.startswith("#"):               # any other comment
        continue
    elif line.strip():                       # a line of numbers
        if not spins:                        # closed shell: there is no "# spin" line
            spins.append(rows)
        rows.append([float(v) for v in line.split()])
    elif rows:                               # blank line: a row of NaN lifts the pen,
        rows.append([np.nan] * len(rows[0])) # so no line is drawn across the break

# ---------------------------------------------------------------------------
# Draw the bands: one line per column, shifted so that E_VBM is zero
# ---------------------------------------------------------------------------
fig, ax = plt.subplots(figsize=FIG_SIZE)
for i, rows in enumerate(spins):
    a = np.array(rows)
    lines = ax.plot(a[:, 0], a[:, 1:] - evbm, color=COLORS[i], ls=STYLES[i], lw=LINE_WIDTH)
    lines[0].set_label(f"spin {i + 1}")      # one legend entry per spin
if len(spins) > 1:
    ax.legend()

# ---------------------------------------------------------------------------
# Axes: labels of the path corners, vertical lines there, dotted line at E_VBM
# ---------------------------------------------------------------------------
names = {}                                   # position -> label
for x, name in ticks:
    name = "Γ" if name in ("G", "Gamma") else name
    # Two corners at the same position are a break of the path: write X|K.
    names[x] = names[x] + "|" + name if names.get(x) and name else name
ax.set_xticks(list(names), list(names.values()))
for x in names:
    ax.axvline(x, color="0.7", lw=0.8)
ax.axhline(0, color="0.5", lw=0.8, ls=":")
ax.set_xlim(min(names), max(names))
ax.set_ylim(EMIN, EMAX)
ax.set_ylabel("E − E$_{VBM}$ (eV)")

fig.savefig(out, dpi=DPI, bbox_inches="tight")
print("Wrote", out)
