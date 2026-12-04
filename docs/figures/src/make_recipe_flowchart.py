#!/usr/bin/env python
"""Flow chart of the old (campaign-24) and the new (29_solver_lowmach) ADflow recipe for SA-GR. Writes
../solver_phases_old_new.png. Option values are the ones printed in the run logs (00_baseline, 21_stall_charoff).

    python make_recipe_flowchart.py
"""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

HERE = os.path.dirname(os.path.abspath(__file__))
INK, MUTED, NEW, NEWFILL, BOX = "#1a1a1a", "#555555", "#B34700", "#FFF1E6", "#F4F4F4"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9.5})
fig, ax = plt.subplots(figsize=(13.0, 10.2))
ax.set_xlim(0, 13); ax.set_ylim(0, 10.2); ax.axis("off")
W = 5.4


def box(x, y, h, title, lines, new=False):
    ax.add_patch(FancyBboxPatch((x, y - h), W, h, boxstyle="round,pad=0.02,rounding_size=0.08", lw=1.6 if new else 1.0,
                                ec=NEW if new else INK, fc=NEWFILL if new else BOX))
    ax.text(x + 0.15, y - 0.22, title, weight="bold", va="center", color=NEW if new else INK)
    for i, (t, isNew) in enumerate(lines):
        ax.text(x + 0.15, y - 0.52 - 0.27 * i, t, va="center", color=NEW if isNew else INK)
    return y - h


def arrow(x, y0, y1, label, new=False, newLabel=None):
    xm = x + W / 2
    ax.annotate("", xy=(xm, y1), xytext=(xm, y0), arrowprops=dict(arrowstyle="-|>", lw=1.2, color=INK))
    ax.text(xm + 0.12, 0.5 * (y0 + y1) + (0.12 if newLabel else 0), label, va="center", color=MUTED, fontsize=9)
    if newLabel:
        ax.text(xm + 0.12, 0.5 * (y0 + y1) - 0.14, newLabel, va="center", color=NEW, fontsize=9, weight="bold")


for x, name in ((0.5, "BASE options"), (7.1, "WITH the five low-Mach options")):
    ax.text(x + W / 2, 9.95, name, ha="center", weight="bold", fontsize=12)

# ---------------- old
x = 0.5
y = box(x, 9.6, 1.35, "1  ANK (segregated, first order)", [("flow by Newton-Krylov, turbulence by DADI", False),
        ("low-Mach time step (VLR) on, blend = CFL / 1e8", False), ("one global step factor for the whole field", False)])
arrow(x, y, y - 0.75, "total residual < 1e-5"); y -= 0.75
y = box(x, y, 1.1, "2  Coupled ANK (first order)", [("flow + turbulence in one Newton system", False),
        ("VLR on, global step factor", False)])
arrow(x, y, y - 0.75, "total residual < 1e-6"); y -= 0.75
y = box(x, y, 1.1, "3  Coupled ANK (second order)", [("CFL up to 1e8, VLR fully on", False),
        ("linear solve: 5 % or an absolute floor", False)])
arrow(x, y, y - 0.75, "total residual < 1e-8"); y -= 0.75
yOldEnd = box(x, y, 0.55, "STOP", [])
ax.text(x, yOldEnd - 0.35, "Where it failed", weight="bold", color=INK)
for i, t in enumerate(["- transition equations cycle just above a threshold: stuck in phase 1 or 2",
                       "- stop looks at the total only: flow converged, gamma / Re_theta not",
                       "- laminar bubble: cd cycles (global step factor throttles everything)",
                       "- laminar bubble: floor at 7-8 orders (VLR in cells with zero velocity)"]):
    ax.text(x, yOldEnd - 0.68 - 0.29 * i, t, color=MUTED, fontsize=9)

# ---------------- new
x = 7.1
y = box(x, 9.6, 1.35, "1  ANK (segregated, first order)", [("flow by Newton-Krylov, turbulence by DADI", False),
        ("low-Mach time step (VLR) on, blend = CFL / 1e8", False), ("", False)])
arrow(x, y, y - 0.75, "total residual < 1e-5", newLabel="or STALL  (ANKStallSwitchIters = 40)"); y -= 0.75
y = box(x, y, 1.1, "2  Coupled ANK (first order)", [("flow + turbulence in one Newton system", False),
        ("per-node damping of gamma / Re_theta, no global factor", True)], new=True)
arrow(x, y, y - 0.75, "total residual < 1e-6", newLabel="or STALL"); y -= 0.75
y = box(x, y, 1.1, "3  Coupled ANK (second order), VLR on", [("per-node damping, CFL up to 1e8", True),
        ("linear solve: purely relative  (ANKLinResMax = 0.9)", True)], new=True)
arrow(x, y, y - 0.75, "", newLabel="STALL  ->  VLR off  (ANKStallSwitchCharOff)"); y -= 0.75
y = box(x, y, 0.85, "4  Coupled ANK (second order), VLR off", [("only entered when phase 3 stalls (bubble cases)", True)], new=True)
arrow(x, y, y - 0.75, "total residual < 1e-8", newLabel="AND every turbulence equation < 1e-8"); y -= 0.75
yNewEnd = box(x, y, 0.55, "STOP", [], new=True)
ax.text(x, yNewEnd - 0.35, "STALL = 40 iterations without halving the residual, with the residual", color=NEW, fontsize=9)
ax.text(x, yNewEnd - 0.62, "already below 1e-3 and the last step accepted at half length or more.", color=NEW, fontsize=9)
ax.text(x, yNewEnd - 0.95, "Orange = added by the low-Mach options. At Re 2.9e6 (no bubble) phase 3 does not stall,", color=MUTED, fontsize=9)
ax.text(x, yNewEnd - 1.22, "so phase 4 is never entered and the cost is unchanged.", color=MUTED, fontsize=9)
out = os.path.join(HERE, "..", "solver_phases_old_new.png")
fig.savefig(out, dpi=150, bbox_inches="tight", pad_inches=0.1, facecolor="white")
print("wrote", out)
