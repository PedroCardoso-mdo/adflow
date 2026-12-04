#!/usr/bin/env python
"""Cp and Cf of the seven laminar-bubble cases of 21_stall_charoff (NACA 0012, mesh L0, M 0.089, Tu 0.03 %, SA-GR,
matrix dissipation, converged with the two-stage recipe). Reads the ADflow slice of each case; writes
figs/bubble_cp_cf.png and prints the bubble extents.

    python figs/make_bubble_cp_cf.py
"""
import os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, "/home/mdo/.claude/skills/academic-mpl-plots/scripts")
from mesh_convergence_plot import applyStyle, mathrm  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
STAGE = os.path.join(HERE, "..", "21_stall_charoff")
ROWS = [("1e6", r"Re = 1 \times 10^6", ["4.0"]), ("5e5", r"Re = 5 \times 10^5", ["2.7", "4.0", "6.0"]),
        ("2e5", r"Re = 2 \times 10^5", ["2.7", "4.0", "6.0"])]
COL = {"2.7": "#0072B2", "4.0": "#D55E00", "6.0": "#009E73"}   # Okabe-Ito: distinguishable without colour vision


def readSlice(path):
    L = open(path).read().splitlines()
    n = int(L[3].split("=")[1].split()[0])
    return np.array([[float(v) for v in l.split()] for l in L[5:5 + n]])


def surface(a, upper):   # columns: 3 x/c, 4 y/c, 6 cp, 10 cfx
    b = a[(a[:, 4] >= 0) if upper else (a[:, 4] <= 0)]
    b = b[np.argsort(b[:, 3])]
    _, i = np.unique(b[:, 3], return_index=True)
    return b[i, 3], b[i, 6], b[i, 10]


applyStyle(figsize=(9.0, 12.5))
fig, axs = plt.subplots(3, 2)
print(f"{'case':16s} {'upper: sep':>10s} {'reattach':>9s} {'length':>7s} | {'lower: sep':>10s} {'reattach':>9s}")
for r, (reTag, reLab, alphas) in enumerate(ROWS):
    axP, axF = axs[r]
    for al in alphas:
        a = readSlice(os.path.join(STAGE, f"re{reTag}_a{al}_a2_soff", "case_000_slices.dat"))
        ext = []
        for upper, ls in ((True, "-"), (False, "--")):
            x, cp, cf = surface(a, upper)
            lab = f"$\\alpha = {al}^\\circ$" if upper else None
            axP.plot(x, -cp, ls, color=COL[al], lw=1.3, label=lab)
            axF.plot(x, 1e3 * cf, ls, color=COL[al], lw=1.3, label=lab)
            neg = np.where((cf < 0) & (x > 0.02) & (x < 0.95))[0]
            ext.append((x[neg[0]], x[neg[-1]]) if len(neg) else (np.nan, np.nan))
        print(f"Re {reTag} a {al:4s}  {ext[0][0]:10.3f} {ext[0][1]:9.3f} {ext[0][1] - ext[0][0]:7.3f} | {ext[1][0]:10.3f} {ext[1][1]:9.3f}")
    axF.axhline(0.0, color="0.4", lw=0.7)
    axP.set_ylabel(mathrm("-C_p")); axF.set_ylabel(mathrm("C_{f,x} x 10^3"))
    axF.set_ylim(-4.0, 14.0)
    for ax in (axP, axF):
        ax.set_xlim(0.0, 1.0); ax.set_xlabel(mathrm("x/c")); ax.set_box_aspect(0.8)
        ax.text(0.97, 0.95, "$\\mathrm{" + reLab.replace(" ", "\\ ") + "}$", transform=ax.transAxes, ha="right", va="top")
    axP.legend(loc="center right", frameon=False)
fig.suptitle(mathrm("NACA 0012, M 0.089, Tu 0.03\\%:  solid = upper surface,  dashed = lower surface"), y=0.995, fontsize=12)
fig.tight_layout()
out = os.path.join(HERE, "bubble_cp_cf.png")
fig.savefig(out, bbox_inches="tight", pad_inches=0.05, dpi=150)
print("wrote", out)
