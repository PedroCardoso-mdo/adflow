"""Two diagrams for the onboarding pages.

    analysis_chain.png      : geometry -> meshes -> ADflow run -> results
    troubleshooting_tree.png: "why is it not converging" decision tree, read from the log

    python make_diagrams.py   -> ../analysis_chain.png, ../troubleshooting_tree.png
"""
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..")
GREY, BLUE, ORANGE, GREEN, RED = "#f2f2f2", "#e3eef9", "#fdebd8", "#e4f3e1", "#f9e0de"


def box(ax, x, y, w, h, title, lines=(), fc=GREY, ec="0.2", fs=10):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.02,rounding_size=0.08", fc=fc, ec=ec, lw=1.2))
    ax.text(x + 0.12, y + h - 0.18, title, ha="left", va="top", fontsize=fs, weight="bold")
    for i, t in enumerate(lines):
        ax.text(x + 0.12, y + h - 0.52 - 0.3 * i, t, ha="left", va="top", fontsize=fs - 1.5, family="monospace" if t.startswith("$ ") else None)


def arrow(ax, x0, y0, x1, y1, text="", side="right", fs=8.5, color="0.15"):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0), arrowprops=dict(arrowstyle="-|>", lw=1.3, color=color))
    if text:
        xm, ym = (x0 + x1) / 2, (y0 + y1) / 2
        ax.text(xm + (0.08 if side == "right" else -0.08), ym, text, ha="left" if side == "right" else "right", va="center",
                fontsize=fs, color=color)


# ------------------------------------------------------------------------------------------------ analysis chain
fig, ax = plt.subplots(figsize=(13, 8.2))
ax.set_xlim(0, 13)
ax.set_ylim(0, 8.2)
ax.axis("off")
W, H = 3.7, 1.75
col = [0.2, 4.65, 9.1]
box(ax, col[0], 6.1, W, H, "1  Geometry", ["CAD or STL of the wing / aircraft", "sections, trailing edge, tip"], fc=GREY)
box(ax, col[1], 6.1, W, H, "2  Surface mesh", ["structured patches on the wall", "chordwise packing where transition",
                                               "and bubbles are expected"], fc=BLUE)
box(ax, col[2], 6.1, W, H, "3  Volume mesh (pyHyp)", ["hyperbolic extrusion to the far field", "first cell y+ < 1",
                                                      "overset: one grid per body + background"], fc=BLUE)
box(ax, col[2], 3.45, W, H, "4  ADflow run (MPI)", ["$ mpirun -np 256 python run.py", "options: solver_and_options.md",
                                                    "model GR, matrix dissipation", "stop at 8 orders of the residual"], fc=ORANGE)
box(ax, col[1], 3.45, W, H, "5  Check the log", ["git banner on top (which code ran)", "residual down 8 orders?",
                                                 "per-equation Res columns flat?", "cl, cd fixed to 4+ digits?"], fc=ORANGE)
box(ax, col[0], 3.45, W, H, "6  Results", ["result.json: cl, cd, cdp, cdv", "*_surf.cgns: Cp, Cf, y+",
                                           "*_vol.cgns: intermittency, eddy ratio", "ParaView / Tecplot"], fc=GREEN)
box(ax, col[0], 0.55, W + 4.45 + 0.0, 2.0, "If step 5 fails  ->  troubleshooting.md", [
    "Read the last 50-100 iterations: phase, CFL, Step, Lin Res, each Res column.",
    "Match the pattern in the troubleshooting tree and change ONE option.",
    "Restart from the saved volume (double precision).",
    "Mesh problems (front on 1-2 cells, y+ > 1): no solver option fixes them."], fc=RED)
box(ax, col[2], 0.55, W, 2.0, "Keep with every run", ["the log (git banner on top)", "the option dictionary",
                                                      "the volume file (double precision)", "result.json: forces, residual drop"], fc=GREY)
arrow(ax, col[0] + W, 6.97, col[1], 6.97)
arrow(ax, col[1] + W, 6.97, col[2], 6.97)
arrow(ax, col[2] + W / 2, 6.1, col[2] + W / 2, 3.45 + H)
arrow(ax, col[2], 4.32, col[1] + W, 4.32)
arrow(ax, col[1], 4.32, col[0] + W, 4.32)
ax.text((col[1] + col[0] + W) / 2, 4.5, "converged", ha="center", fontsize=8.5)
arrow(ax, col[1] + W / 2, 3.45, col[1] + W / 2, 2.55, "not converged", side="right", color="#b03a2e")
ax.text(6.5, 8.05, "From geometry to forces: the analysis chain", ha="center", fontsize=13, weight="bold")
fig.savefig(os.path.join(OUT, "analysis_chain.png"), dpi=130, bbox_inches="tight")
plt.close(fig)

# ------------------------------------------------------------------------------------------------ troubleshooting tree
fig, ax = plt.subplots(figsize=(14, 10))
ax.set_xlim(0, 14)
ax.set_ylim(0, 10)
ax.axis("off")
ax.text(7, 9.85, "Why is my run not converging?  Read the last 50-100 iterations of the log", ha="center", va="top",
        fontsize=13, weight="bold")


def q(x, y, w, h, t):
    box(ax, x, y, w, h, t, fc=BLUE, fs=9.5)


def a(x, y, w, h, t, lines):
    box(ax, x, y, w, h, t, lines, fc=ORANGE, fs=9.5)


q(4.3, 8.35, 5.4, 0.9, "Q1  Diverged or crashed (NaN, negative density)?")
a(9.9, 8.05, 3.95, 1.5, "Start-up problem", ["check y+ < 1, negative volumes,", "eddyVisInfRatio of the model,",
                                              "ANKCFLLimit 1e8, CFL0 small"])
arrow(ax, 9.7, 8.8, 9.9, 8.8)
ax.text(9.8, 9.0, "yes", ha="center", fontsize=8.5)
arrow(ax, 7.0, 8.35, 7.0, 7.85, "no")
q(4.3, 6.95, 5.4, 0.9, "Q2  Which phase is it in? (Iter Type column)")
# three branches
a(0.15, 4.5, 4.2, 2.0, "ANK / CANK, flat above a switch", ["a transition equation cycles, the phase",
                                                                       "switch never comes", "-> ANKStallSwitchIters = 40",
                                                                       "   (in the recommended set)"])
a(4.9, 4.5, 4.2, 2.0, "CSANK, CFL 1e8, Step 1, Lin Res ~0.05", ["rho residual wanders at 7-8 orders,", "cd fixed: low-Mach floor (bubble)",
                                                                 "-> ANKStallSwitchCharOff = True", "   or restart with char. step 'None'"])
a(9.65, 4.5, 4.2, 2.0, "Steps 0.01-0.3, CFL falling", ["gamma at the front limits the step,", "or inexact linear solves cut the CFL",
                                                       "-> ANKTransitionGlobalLambda = False", "-> ANKLinResMax = 0.9"])
arrow(ax, 5.6, 6.95, 2.25, 6.5)
arrow(ax, 7.0, 6.95, 7.0, 6.5)
arrow(ax, 8.4, 6.95, 11.75, 6.5)
q(4.3, 3.1, 5.4, 0.9, "Q3  Still not converged with the full option set?")
arrow(ax, 7.0, 4.5, 7.0, 4.0)
a(0.15, 0.3, 4.2, 2.2, "cd moves by counts, regular period", ["cycle: per-node damping off?", "check ANKTransitionGlobalLambda False",
                                                               "period 12-15 its at every CFL, forces", "fixed to 0.2 count -> MESH (refine", "the bubble along the chord)"])
a(4.9, 0.3, 4.2, 2.2, "Total at 8 orders, run does not stop", ["per-equation gate not met", "(turbL2Convergence)",
                                                                "3D and restarts: set it to 0", "stop with SIGUSR2: solution is saved"])
a(9.65, 0.3, 4.2, 2.2, "Gamma residual constant to 3-4 digits", ["cells clipped at gamma = 1e-10",
                                                                  "srcDtDeactivateIters must not be 0", "(200 in 3D); code must contain",
                                                                  "commit 4379375d"])
arrow(ax, 5.6, 3.1, 2.25, 2.5)
arrow(ax, 7.0, 3.1, 7.0, 2.5)
arrow(ax, 8.4, 3.1, 11.75, 2.5)
fig.savefig(os.path.join(OUT, "troubleshooting_tree.png"), dpi=130, bbox_inches="tight")
print("written analysis_chain.png, troubleshooting_tree.png")
