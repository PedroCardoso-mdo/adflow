# Does the model give the right answer?

Convergence is only half of the job; the converged answer must also be right. This page shows the
evidence for GR with matrix dissipation, the set-up of the recommended option set. All the numbers are in
[validation.md](validation.md).

## 1. Against the paper and the experiments (2D)

The model was implemented from Piotrowski & Zingg (AIAA Journal, 2020). The first check is that this
code gives the paper's results on the paper's cases:
- NLF(1)-0416 at Re 4e6, Tu 0.15 %;
- S809 at Re 2e6, Tu 0.07 %.

Both are at Mach 0.1, on 193 224-cell meshes.

![GR with matrix dissipation against the paper and the experiment](figures/val_gr_matrix.png)

| Quantity                               | This code                     | Paper                         |
| -------------------------------------- | ----------------------------- | ----------------------------- |
| NLF(1)-0416, α 4°, cd                  | 65.2 counts (cl 0.961)        | 65.4 counts (cl 0.964)        |
| S809 drag bucket, α 0–5°               | 63.7–65.2 counts              | 63–66 counts                  |

These are the runs of the figure (ν̃∞ ratio 2.79e-7). An earlier matrix series on the same airfoils, at
5e-7 and with S809 on a 98 736-cell mesh, differs from the paper by 1.1 counts (NLF) and 1.2 counts (S809)
on average ([validation.md](validation.md), §2).

How to read the figure:

- **Polars (left and middle).** The red curve (this code) lies on the blue one (the paper, same model,
  another code). Both sit near the experiment in the low-drag bucket, where the flow is mostly laminar.
- **The S809 corner.** At cl ≈ 0.8, where transition jumps to the leading edge, both codes put the
  corner at higher drag than the experiment. That is a property of the model, not of this
  implementation.
- **Transition location (right).**
  - The upper-surface transition moves forward as cl grows, and the lower-surface one moves aft. This
    code follows the paper's curves.
  - On the upper surface the measured transition is further forward than both codes predict between cl
    0.4 and 0.7. On the lower surface both codes match the measured band.

## 2. Three more checks

| Check                                  | Result                                                                                                      | Where                                                  |
| -------------------------------------- | ----------------------------------------------------------------------------------------------------------- | ------------------------------------------------------ |
| Plain SA (no transition) against upstream ADflow | Identical results: the branch does not change the fully turbulent solver                          | [verification.md](verification.md), §4                |
| Flat plate (zero pressure gradient)    | cd 19.5–20.1 counts on three grids against a reference band of 18.4–19.5; transition at x ≈ 1.0, as in the reference (upper edge of the band) | [validation.md](validation.md), §7                    |
| Derivatives (adjoint)                  | GR adjoint against complex step on a wing: α 2e-7, span 1e-8, shape median 6e-8 (largest 7.2e-4), limited by the depth of the complex-step solve. On this code the fixed-state checks pass | [verification.md](verification.md), §1–3              |

## 3. Mesh: what resolution transition needs

| Requirement                         | Value                                    | Why                                                                                     |
| ----------------------------------- | ---------------------------------------- | --------------------------------------------------------------------------------------- |
| First cell at the wall              | y⁺ < 1                                   | The laminar layer is thin; the model needs the wall gradient                            |
| Chordwise spacing where transition happens | fine enough to resolve a laminar bubble | With about 8 cells along a bubble a 3D case cycled; 2.5 times finer converged ([low_mach.md](low_mach.md), §2) |
| Mesh study in 2D                    | 6 levels of the NACA 0012                | cd of the 193 224-cell level is about 2 % below the extrapolated value; read it as "a few per cent" ([validation.md](validation.md), §3.1) |

## 4. What has not been validated

- **3D against experiment.** No 3D case has been compared with a corrected wind-tunnel measurement yet.
- **Crossflow transition.** It was validated on one swept wing ([validation.md](validation.md), §4), but
  it is off in the recommended option set.
- **Low Mach number against experiment.** The 2D low-Mach study checks that the answer does not drift
  with Mach number. No experiment below Mach 0.1 was compared.
