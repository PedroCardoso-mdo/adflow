"""GR with matrix dissipation against the paper (Piotrowski & Zingg 2020) and the experiment, 193 224-cell meshes, M 0.1.

    NLF(1)-0416, Re 4e6, Tu 0.15 %   and   S809, Re 2e6, Tu 0.07 %;  nu_inf ratio 2.79e-7, vis4 0.04, epsShear 0.
Panels: (a) NLF polar, (b) S809 polar, (c) NLF transition location against cl.
Data: showcase/1_airfoil_validation/article_polars (polars/matrix_L0/data/<foil>/gr_a*/result.json + slices, _common/ref_data).
x_tr = start of the Cf rise (the showcase's xtr.py, onset=True, 10 % of the rise).

    python make_validation_matrix.py [SHOWCASE_ARTICLE_POLARS]   -> ../val_gr_matrix.png
"""
import csv
import glob
import json
import math
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = sys.argv[1] if len(sys.argv) > 1 else "/home/mdo/MDOLab_3_v2/adflow_transition_clean/showcase/1_airfoil_validation/article_polars"
REF = os.path.join(SRC, "_common", "ref_data")
sys.path.insert(0, os.path.join(SRC, "_common"))
import xtr as xtrlib  # noqa: E402


def refRows(name):
    with open(os.path.join(REF, name)) as f:
        return list(csv.DictReader(r for r in f if not r.startswith("#")))


def polarRef(name):
    rows = [r for r in refRows(name) if r["kind"] == "polar" and r["cd"]]
    return [float(r["cd"]) * 1e4 for r in rows], [float(r["cl"]) for r in rows]


def gr(foil):
    pts = []
    for d in glob.glob(os.path.join(SRC, "polars", "matrix_L0", "data", foil, "gr_a*")):
        r = json.load(open(os.path.join(d, "result.json")))
        if -math.log10(r["resRel"]) < 6:
            continue
        xu, xl, _ = xtrlib.xtr(os.path.join(d, "case_000_slices.dat"), onset=True, frac=0.10)
        pts.append((r["alpha"], r["cl"], r["cd"] * 1e4, xu, xl))
    return sorted(pts)


fig, ax = plt.subplots(1, 3, figsize=(13, 4.6))
for k, (foil, title, exp, mod) in enumerate((("nlf0416", "NLF(1)-0416, Re 4e6, Tu 0.15 %", "reference_nlf0416_experiment.csv",
                                              "reference_nlf0416_model.csv"),
                                             ("s809", "S809, Re 2e6, Tu 0.07 %", "reference_s809_experiment_v2.csv",
                                              "reference_s809_model.csv"))):
    p = gr(foil)
    cdE, clE = polarRef(exp)
    cdM, clM = polarRef(mod)
    ax[k].plot(cdE, clE, "s", mfc="none", color="0.45", label="experiment")
    ax[k].plot(cdM, clM, "-", color="#1f77b4", lw=1.5, label="paper (same model, another code)")
    ax[k].plot([q[2] for q in p], [q[1] for q in p], "o-", mfc="none", color="#c0392b", lw=1.5, label="this code, GR, matrix")
    ax[k].set_xlabel("cd [counts]")
    ax[k].set_ylabel("cl")
    ax[k].set_title(title, fontsize=10)
    ax[k].set_xlim(40, 160)
    ax[k].grid(alpha=0.3)
    ax[k].legend(fontsize=8, loc="upper right" if foil == "nlf0416" else "lower right")
    if foil == "nlf0416":
        nlf = p

# (c) NLF transition location
m = refRows("reference_nlf0416_xtr_model.csv")
ex = [r for r in refRows("reference_nfl_xtrans_cl_digitized.APPROVED.csv") if r["series"] == "experiment"]
ax[2].plot([float(r["xtr"]) for r in ex], [float(r["Cl"]) for r in ex], "s", mfc="none", color="0.45", label="experiment")
ax[2].plot([float(r["xtr_upper"]) for r in m], [float(r["cl"]) for r in m], "-", color="#1f77b4", label="paper, upper")
ax[2].plot([float(r["xtr_lower"]) for r in m], [float(r["cl"]) for r in m], "--", color="#1f77b4", label="paper, lower")
ax[2].plot([q[3] for q in nlf], [q[1] for q in nlf], "o-", mfc="none", color="#c0392b", label="this code, upper")
ax[2].plot([q[4] for q in nlf], [q[1] for q in nlf], "o--", mfc="none", color="#c0392b", label="this code, lower")
ax[2].set_xlim(0, 1)
ax[2].set_xlabel("transition location x_tr / c")
ax[2].set_ylabel("cl")
ax[2].set_title("NLF(1)-0416: where transition happens", fontsize=10)
ax[2].grid(alpha=0.3)
ax[2].legend(fontsize=7, loc="lower left")
fig.suptitle("Validation of GR, matrix dissipation (M 0.1, 193 224 cells)", fontsize=11)
fig.tight_layout()
fig.savefig(os.path.join(HERE, "..", "val_gr_matrix.png"), dpi=130)
for q in nlf:
    print("nlf a=%5.1f cl=%.4f cd=%.2f xtr u/l %.3f %.3f" % q)
print("written val_gr_matrix.png")
