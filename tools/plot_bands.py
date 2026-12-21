#!/usr/bin/env python3
"""Plot the band structure in bands.dat (TASK: BANDS with KPOINTS: PATH).

Usage:
  python3 plot_bands.py bands.dat E_VBM [out.png]

E_VBM is the energy (eV) drawn as zero: the "Highest occupied (eV)" value in
the output of the run. The default output file is bands.png.

Needs numpy and matplotlib.
"""

import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

if len(sys.argv) not in (3, 4):
    sys.exit(__doc__)
fname, evbm = sys.argv[1], float(sys.argv[2])
out = sys.argv[3] if len(sys.argv) > 3 else "bands.png"

ticks, spins, rows = [], [], []
for line in open(fname):
    if line.startswith("# vertex"):              # x, k1, k2, k3, label
        w = line.split(":")[1].split()
        ticks.append((float(w[0]), w[4] if len(w) > 4 else ""))
    elif line.startswith("# spin"):              # open shell: a new spin block
        rows = []
        spins.append(rows)
    elif line.startswith("#"):
        continue
    elif line.strip():
        if not spins:
            spins.append(rows)
        rows.append([float(v) for v in line.split()])
    elif rows:                                   # blank line: break in the path
        rows.append([np.nan] * len(rows[0]))

fig, ax = plt.subplots(figsize=(5, 4.5))
for i, (r, color) in enumerate(zip(spins, ("tab:blue", "tab:red"))):
    a = np.array(r)
    lines = ax.plot(a[:, 0], a[:, 1:] - evbm, color=color, lw=1.2, ls="-" if i == 0 else "--")
    lines[0].set_label(f"spin {i + 1}")
if len(spins) > 1:
    ax.legend()

names = {}                                       # two labels at a break: X|K
for x, name in ticks:
    name = "Γ" if name in ("G", "Gamma") else name
    names[x] = names[x] + "|" + name if names.get(x) and name else name
ax.set_xticks(list(names), list(names.values()))
for x in names:
    ax.axvline(x, color="0.7", lw=0.8)
ax.axhline(0, color="0.5", lw=0.8, ls=":")
ax.set_xlim(min(names), max(names))
ax.set_ylabel("E − E$_{VBM}$ (eV)")
fig.savefig(out, dpi=200, bbox_inches="tight")
