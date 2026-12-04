"""Residual and drag history: base recipe against base recipe + recipes.LOW_MACH (NACA 0012, Mach 0.089, Tu 0.03 %).

Left: attached flow, Re 2.9e6, alpha 2.7. Right: laminar separation bubble, Re 5e5, alpha 4.
Logs: campaign 29_solver_lowmach (logs/00_baseline_*, 12_bubble_lowRe_*_old, 21_stall_charoff_*).

    python make_lowmach_convergence.py [LOGDIR]   -> ../lowmach_convergence.png
"""
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

LOGDIR = sys.argv[1] if len(sys.argv) > 1 else "/home/mdo/Desktop/Run/MDO_PhD/Transition/gama_rethetha/29_solver_lowmach/logs"
HERE = os.path.dirname(os.path.abspath(__file__))
CASES = [
    ("Attached flow: Re 2.9e6, α 2.7°", "00_baseline_m089_tu0.03_matrix.log", "21_stall_charoff_m089_tu0.03_matrix_a2_soff.log"),
    ("Laminar bubble: Re 5e5, α 4°", "12_bubble_lowRe_re5e5_a4.0_tu0.03_old.log", "21_stall_charoff_re5e5_a4.0_a2_soff.log"),
]


def read(path):
    """(Iter Tot, total residual / free-stream residual, cd in counts, list of (Iter Tot, message) stall events)."""
    tot, res, cd, events, r0 = [], [], [], [], None
    for line in open(path, errors="replace"):
        if "ANK stall switch" in line:
            events.append((tot[-1] if tot else 0, line.split("->")[-1].strip()))
            continue
        p = line.split()
        if len(p) < 17 or not p[0].isdigit() or not p[1].isdigit() or not p[2].isdigit():
            continue
        try:
            r, c = float(p[-1]), float(p[-4])
        except ValueError:
            continue
        if r0 is None:
            r0 = r                      # iteration 0 = free-stream state
            continue
        tot.append(int(p[2]))
        res.append(r / r0)
        cd.append(c * 1e4)
    return tot, res, cd, events


fig, axes = plt.subplots(2, 2, figsize=(11, 6.5), sharex="col", gridspec_kw=dict(height_ratios=[2, 1]))
for col, (title, old, new) in enumerate(CASES):
    for f, lab, colr in ((old, "base options", "0.55"), (new, "base options + low-Mach options", "#c0392b")):
        t, r, c, ev = read(os.path.join(LOGDIR, f))
        axes[0, col].semilogy(t, r, color=colr, lw=1.3, label=lab)
        axes[1, col].plot(t, c, color=colr, lw=1.3)
        if f == new:
            for x, msg in ev:
                axes[0, col].axvline(x, color=colr, lw=0.6, ls=":")
                axes[0, col].text(x, 3e-1, " " + msg, rotation=90, va="top", ha="left", fontsize=7, color=colr)
    axes[0, col].set_title(title, fontsize=10)
    axes[0, col].axhline(1e-8, color="k", lw=0.6, ls="--")
    axes[0, col].set_ylim(1e-13, 3)
    axes[0, col].grid(alpha=0.3)
    axes[1, col].grid(alpha=0.3)
    axes[1, col].set_xlabel("linear iterations (Iter Tot)")
axes[0, 0].set_ylabel("total residual / free stream")
axes[1, 0].set_ylabel("cd [counts]")
axes[1, 0].set_ylim(40, 60)
axes[1, 1].set_ylim(60, 110)
axes[0, 0].legend(loc="lower left", fontsize=8)
fig.suptitle("NACA 0012, Mach 0.089, Tu 0.03 %, GR, matrix dissipation", fontsize=11)
fig.tight_layout()
fig.savefig(os.path.join(HERE, "..", "lowmach_convergence.png"), dpi=130)
print("written lowmach_convergence.png")
