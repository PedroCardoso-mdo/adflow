# How the solver works

You do not need the theory to run a case, but you do need this page to read a log. Everything in
[troubleshooting.md](troubleshooting.md) refers to the quantities explained here.

## 1. What "converging" means

ADflow solves the steady equations by marching in **pseudo-time**: each iteration takes a step towards
the steady state, and the **residual** (how far the current field is from satisfying the equations)
falls. The run stops when the residual has fallen by `L2Convergence` (1e-8 = 8 orders) relative to the
free-stream state.

With a transition model the unknowns per cell are:
- the five flow variables (ρ, momentum, energy);
- ν̃ (the SA turbulence variable);
- γ (intermittency) and R̅eθt (transition Reynolds number).

γ and R̅eθt are what make the problem hard. They switch the boundary layer on and off between laminar and
turbulent. A small change in them moves the transition front by a cell, and the drag jumps.

## 1b. Why low Mach number, low Tu and laminar bubbles are hard

ADflow is a compressible solver. At Mach 0.05–0.1 three things go wrong together.

1. **Stiffness.** At Mach 0.07 sound travels 15 times faster than the flow, and the pseudo-time step is limited by
   the sound speed. The low-Mach time step (§3) fixes the start of the run, but inside laminar bubbles, where the
   velocity is near zero, it stops the solver from taking full Newton steps. The run stops on a floor at
   7–8 orders unless it is switched off at the end.
2. **Dissipation.** The scalar scheme adds dissipation proportional to the sound speed. At low Mach this
   is too much: the drag and the transition location drift as the Mach number falls. The matrix scheme
   does not drift, but it is harder to converge.
3. **Transition equations hide behind the flow.** The solver decides everything from the total residual,
   which is dominated by the flow equations. γ and R̅eθt can cycle while the total looks fine, so the
   solver never moves to the stronger phase that would fix them.

Low Tu makes all three worse: the laminar run is longer, and laminar separation bubbles appear.

Each of the three is answered by options in the recommended set ([options_explained.md](options_explained.md)).

## 2. The three phases

The solver is ANK, an approximate Newton–Krylov method. A run goes through up to three phases, each
stronger and more expensive than the one before. The `Iter Type` column of the log shows which one is
active.

| Log     | Phase                     | What it solves together                                     | Starts when the residual is below                 |
| ------- | ------------------------- | ----------------------------------------------------------- | ------------------------------------------------- |
| `ANK`   | segregated, first order   | flow by Krylov; ν̃, γ, R̅eθt by separate sweeps (DADI)        | start of the run                                  |
| `CANK`  | coupled, first order      | all eight unknowns in one linear system                     | `ANKCoupledSwitchTol` (1e-2 in the GR recipes)    |
| `CSANK` | coupled, second order     | the same, with the exact Jacobian (matrix-free)             | `ANKSecondOrdSwitchTol` (1e-4 in the GR recipes)  |

Why phases:
- far from the solution, the cheap segregated phase is robust;
- near it, only the exact coupled Jacobian gives the fast (Newton-like) final convergence;
- the first two phases cannot finish the job on their own.

NK (pure Newton, `useNKSolver`) is **off** in the 3D option set. It has no pseudo-time term and stalls on
these models.

![Solver phases: previous and recommended option set](figures/solver_phases_old_new.png)

The figure compares the option set used before (left) with the recommended one (right). The switch levels
drawn (1e-5, 1e-6) are those of the 2D NACA 0012 study; the 3D set of
[options_explained.md](options_explained.md) uses 1e-2 and 1e-4. The recommended set adds two kinds of switch:
- a **stall switch**: if the residual stops falling for 40 iterations, go to the next phase even though
  the threshold was not reached;
- a fourth stage: turn the low-Mach time step off when the last phase stalls.

[options_explained.md](options_explained.md) explains each option.

## 3. The low-Mach time step

At low Mach number the flow equations are stiff: sound travels about 15 times faster than the flow at
Mach 0.066. The plain pseudo-time step is limited by the speed of sound, and the flow converges slowly.
`ANKCharTimeStepType="VLR"` (in every GR recipe) rescales the pseudo-time term so that all waves move at
comparable speed. This is what makes the start of a low-Mach run work.

Two facts matter in practice:
- It fades in with the CFL. It is weak at low CFL and full when the CFL reaches `ANKCFLLimit` (1e8).
- Where the velocity is near zero (inside a laminar separation bubble, at the wall), the term stays large
  at any CFL. The solver can then never take a full Newton step in those cells, and the residual stops on
  a **floor** at 7–8 orders. The fix is to switch it off at the end (`ANKStallSwitchCharOff`), not from the
  start: switched off from the start, 3 of 6 bubble cases fail in the first iterations.

## 3b. Protecting the transition front: the source-term time-step restriction

Three options, all on by default for GR. You normally do not set them, but you will see their effect in
every run.

| Option                    | Default | 3D value  | Role                                                         |
| ------------------------- | ------- | --------- | ------------------------------------------------------------ |
| `transitionSrcDtRestrict` | `True`  | `True`    | Switches the restriction on (paper Eq. 59)                   |
| `transitionSrcDtLimit`    | 0.9     | 0.9       | How strong it is (the paper uses 0.8)                        |
| `srcDtDeactivateIters`    | 5       | 200       | When it is released near the end of the solve                |

**The problem it solves.**
- The transition equations have stiff source terms: production and destruction of γ and R̅eθt that change
  by orders of magnitude over a few cells at the transition front.
- With a large pseudo-time step, the linearised update in those cells overshoots. γ jumps below zero and is
  clipped to its bound (1e-10), or above 2. A clipped cell stops responding to the solver, and the run stalls.

**What it does.**
1. In each cell, ADflow computes the stiffness of the source terms: λ, the largest positive eigenvalue of the
   source-term Jacobian of (ν̃, γ, R̅eθt). The Jacobian is block-triangular, so λ is exact.
2. It then limits the **local** pseudo-time step of those three equations to Δt ≤ limit / λ
   (limit = `transitionSrcDtLimit`). In the linear system this means:
   - **Krylov phases (ANK turbulence solve, CANK, CSANK):** the diagonal entry of the ν̃, γ and R̅eθt rows
     becomes max(1/Δt_CFL, λ / 0.9). Where the CFL step is already small enough, nothing changes.
   - **DADI sweeps (segregated ANK phase):** λ / 0.9 is added to the diagonal.
3. The **flow rows are never touched.** The flow keeps its CFL (up to 1e8) and takes near-Newton steps.
   Only the transition variables in the stiff cells at the front take smaller, damped steps.

So the flow converges fast everywhere, while γ and R̅eθt move carefully where the model is switching
from laminar to turbulent.

**When it is released.**
- **Krylov phases:**
  - It stays on until the solver has made `srcDtDeactivateIters` consecutive clean steps in the second-order
    phase (CSANK). A clean step has no backtracking, and the residual stays below `ANKSecondOrdSwitchTol`.
  - Any backtrack, or any rise of the residual above that threshold, switches it on again and restarts the count.
  - Before CSANK it is always on.
- **DADI sweeps:** it is never released.
- **Why release it at all:** while it is on, the transition rows are damped instead of solved by Newton, so the
  last orders of convergence are slower. Releasing it lets the end of the solve be a true Newton phase.
- **What it does not change:** the converged solution. The damping only changes the path.

**Values.**
- **`transitionSrcDtRestrict=True`:** used in every validated run. A run with it off was never made, so there is
  no failure number to quote. Leave it on.
- **`transitionSrcDtLimit`:** 0.9 has been used throughout. 0.8 (the paper) was not compared.
- **`srcDtDeactivateIters`:**
  - 5 (paper) in 2D, 200 in 3D. The 200 comes from the AR5 3D recipe; 5 against 200 was never compared in 3D.
  - With 200 the restriction protects the front for practically the whole of a typical 3D solve, which
    needs a few hundred iterations.
  - Evidence that the restriction matters in 3D: a stalled 3D wing state restarted with it released from the
    start (`srcDtDeactivateIters=0`) kept hundreds of cells clipped at γ = 1e-10. With it on, they were
    released within 20 steps and the run converged.
  - Once released, a flat residual does not switch it on again; only a backtrack does. Raising
    `srcDtDeactivateIters` to 100000 on a run already stalled did not remove the stall.
- **History:** until commit 1e14f99e the stiffness λ was refreshed on only one mesh block per processor, so on
  the other blocks the restriction used stale values and γ cells were clipped. If your log banner shows an
  older commit, rebuild.

## 4. The CFL and the step

- **CFL** is the size of the pseudo-time step. It grows when iterations succeed and is cut when they fail.
  At CFL 1e8 the pseudo-time term is negligible and the iteration is close to a Newton step.
- **Step** (0–1) is the fraction of the computed update that was accepted. 1.00 means the full update.
  Small steps (0.01–0.3) mean something limits the update: usually γ near the transition front, or a
  quantity that would become non-physical.
- **Lin Res** is how well the linear system of that iteration was solved (0.05 = reduced 20×). Values
  of 0.3–0.9 deep in a 3D run are normal.

## 5. Reading the log

Use `monitorVariables=["resrho", "cl", "cd", "cdp", "cdv", "resturb", "totalr"]` (the recipes do).
Lines of the log, NACA 0012 with a laminar bubble (Re 5e5, α 6°, Mach 0.089; columns trimmed):

```
 Iter  Type     CFL       Step  LinRes  Res rho    Res gamma  Res retheta
  393  CSANK   1.00E+08  1.00  0.029   1.26E-05   5.56E-06   9.76E-03
 ANK stall switch: no progress in    40 iterations at rel  2.23E-08 -> characteristic time step off
  394 *CSANK   1.00E+08  1.00  0.050   5.76E-07   2.23E-06   1.78E-03
  395 *CSANK   1.00E+08  1.00  0.066   3.57E-08   2.45E-07   4.82E-04
```

How to judge it:
- **Total residual (`totalRes`)** is the number the solver stops on. It is dominated by the flow
  equations.
- **Each `Res` column** must also fall. Compare each one with its own largest value in the log, not with
  the total. A run can show 8 orders on the total while R̅eθt is only 4.7 orders below its peak (measured
  on a run that reported convergence). In that state the transition front can still be moving.
- **cl and cd** should be fixed to at least 4 digits over the last 100 iterations.
- **A `*`** before the type marks an iteration where the preconditioner was rebuilt. It is normal.

## 6. A converged run, and two that are not

![Residual and drag history: previous against recommended option set](figures/lowmach_convergence.png)

NACA 0012 at Mach 0.089, Tu 0.03 %:

- **Left, attached flow.** The previous option set (grey) stops at 1e-5 because the coupling threshold (1e-5) is
  never reached; cd keeps moving in the third digit. With the recommended set (red) the stall switch moves to the
  coupled and then the second-order phase, and the run reaches 1e-10. cd is 50.85 counts.
- **Right, laminar separation bubble (Re 5e5).** The previous set never gets below 1e-3, and cd oscillates
  by ±20 counts. That is a cycle, not a slow convergence. With the recommended set cd settles at 85.96 counts. The
  residual reaches a floor at 1e-8, where the low-Mach time step is switched off, and then drops to 1e-12.

The patterns to recognise are collected in [troubleshooting.md](troubleshooting.md).

## 7. Cost

- The solve's cost is counted in linear iterations (`Iter Tot` column). Wall time depends on the
  machine.
- Memory with the coupled phases is about 34 kB per cell plus 0.1 GB per MPI rank for GR. For example,
  an 8 M-cell mesh needs about 300 GB, which is 2 nodes of 128 cores.
- Time: a 2D airfoil (193 224 cells) takes 5–30 min on 8–32 ranks. A 3D wing of about 10 M cells takes
  1–3 h on 256 ranks.
