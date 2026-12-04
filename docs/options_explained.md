# Which options to use, what they do, and why they are on

This page explains the option set for a 3D wing at low Mach number and low turbulence intensity, with GR
and matrix dissipation. For airfoils the same set is used; the 2D studies coupled at 1e-5 and went to second order at 1e-6
([solver_tuning.md](solver_tuning.md)).

Only options that **differ from the ADflow default** are listed. Anything not here is left at the
default on purpose. The full list of options added by this branch is in [options.md](options.md).

This is the complete option dictionary of such a run, written out in full. Copy it into any
script that uses ADflow; it needs nothing else from this repository. The groups below explain each line.

```python
from adflow import ADFLOW

options = {
    # ---- input / output (group 3)
    "gridFile": "wing.cgns",
    "outputDirectory": "output",
    "surfaceVariables": ["cp", "mach", "cf", "cfx", "cfy", "cfz", "yplus", "blank"],
    "volumeVariables": ["intermittency", "fonset", "eddyratio"],
    "monitorVariables": ["resrho", "cl", "cd", "cdp", "cdv", "yplus", "resturb", "totalr"],
    "solutionPrecision": "double",
    "liftIndex": 3,
    # ---- model (group 1)
    "turbulenceModel": "SA-noft2-Gamma-Retheta",
    "useft2SA": False,
    "turbIntensityInf": 0.001,              # Tu 0.1 %
    "eddyVisInfRatio": 2.79e-7,
    # ---- spatial scheme (group 2)
    "discretization": "central plus matrix dissipation",
    "vis4": 0.04,
    "epsShear": 0.0,
    # ---- solver (group 4)
    "nCycles": 60000,
    "L2Convergence": 1e-8,
    "ANKCoupledSwitchTol": 1e-2,
    "ANKSecondOrdSwitchTol": 1e-4,
    "ANKCFLLimit": 1e8,
    "ANKCharTimeStepType": "VLR",
    "ANKPhysicalLSTol": 0.8,
    "ANKUnsteadyLSTol": 2.0,
    "ANKADPC": True,
    "srcDtDeactivateIters": 200,
    # ---- low Mach number, low Tu, laminar bubbles (group 5)
    "ANKStallSwitchIters": 40,
    "ANKStallSwitchCharOff": True,
    "turbL2Convergence": 0.0,               # 3D: 0;  2D: 1e-8
    "ANKTransitionGlobalLambda": False,
    "ANKLinResMax": 0.9,
}
CFD = ADFLOW(options=options)
```

Every option not in this dictionary stays at the ADflow default on purpose. ADflow itself sets
`turbResScale` for this model.

The options fall into five groups. Groups 1–2 define **what is solved**: changing them changes the
answer. Group 3 is output. Groups 4–5 define **how it is solved**: changing them changes only whether, and
how fast, the run converges.

Options added by this branch are marked **[branch]**. Each option below answers four questions: what it
does in the code, why it is set to this value, what the evidence is, and what happens if you change it.

## Group 1: the model (changes the answer)

### `turbulenceModel = "SA-noft2-Gamma-Retheta"` **[branch]**
- **What it does:** solves SA plus two transport equations, the intermittency γ and the transition
  Reynolds number R̅eθt (GR, Piotrowski & Zingg 2020). γ multiplies the SA production: where γ ≈ 0 no
  turbulence is produced and the boundary layer stays laminar. R̅eθt carries the onset criterion from the
  free stream into the boundary layer, so the transition point depends on the pressure gradient upstream,
  not only on the local value.
- **Why:** it is the model validated against the paper and the experiments
  ([validation_overview.md](validation_overview.md)).
- **If you change it:** `"SA"` gives a fully turbulent answer (S809: 116 counts instead of 64).

### `useft2SA = False`
- **What it does:** removes the ft2 term of SA, a built-in "trip" that holds ν̃ low near the wall at low
  eddy viscosity.
- **Why:** GR decides where the flow is laminar through γ. ft2 would also suppress turbulence, and the
  two would fight. The model is defined on SA without ft2 ("SA-noft2").

### `turbIntensityInf` = Tu / 100 **[branch]**
- **What it does:** the free-stream turbulence intensity. It sets the free-stream R̅eθt through the
  onset correlation: lower Tu means a higher critical Reynolds number, so transition happens later.
- **Why:** it is the main physical input of the model. Use the value of the wind tunnel or of the flight
  condition.
- **Evidence:** NACA 0012 at Mach 0.089, Re 2.9e6: cd 62.2 counts at Tu 0.5 %, 50.85 counts at Tu 0.03 %.

### `eddyVisInfRatio = 2.79e-7`
- **What it does:** the free-stream eddy viscosity ν_t / ν. The value 2.79e-7 corresponds to
  ν̃ / ν = 0.1 at the far field, the value of the paper.
- **Why:** a laminar boundary layer needs an almost turbulence-free free stream.
- **Evidence:** the ADflow default 0.009 feeds enough eddy viscosity into the boundary layer to make it
  turbulent (NLF(1)-0416 at α 4°: +17 % cd). On S809, 1e-7 made a laminar bubble cycle.

## Group 2: the spatial scheme (changes the answer)

### `discretization = "central plus matrix dissipation"`, `vis4 = 0.04`
- **What it does:** every central scheme needs artificial dissipation. The scalar scheme scales it with
  one number per face, |u| + c. The matrix scheme scales it separately for each wave (|u| for the
  convected waves, |u| ± c for the acoustic ones). vis4 is the fourth-difference coefficient.
- **Why:** at low Mach number c is much larger than |u|, so the scalar scheme puts far too much
  dissipation into the boundary layer. Results then depend on the Mach number.
- **Evidence:** NACA 0012 at Tu 0.5 %, scalar scheme:
  - from Mach 0.2 to 0.05, cdp grows from 13.6 to 17.8 counts;
  - over the same range, the upper transition point moves from 0.239 to 0.265 c.

  With the matrix scheme, x_tr and cdv do not change with the Mach number. vis4 0.04 is the paper's value.
- **If you change it:** scalar converges more easily but gives a Mach-dependent answer. Do not use it
  for low-Mach results.

### `epsShear = 0.0` **[branch: made an option]**
- **What it does:** the lower limit of the convective-wave eigenvalue in the matrix dissipation, as a
  fraction of |u| + c (V_l in the literature). Upstream ADflow had it fixed at 0.025.
- **Why:** 0 is the paper's value. A floor adds dissipation exactly where |u| is small (the boundary
  layer near the wall, bubbles), which is where transition is decided.
- **Note:** the adjoint of matrix-dissipation cases with bubbles in 3D does not converge yet
  ([low_mach.md](low_mach.md), §3). The interaction with this limiter is under study.

## Group 3: output (no effect on the solution)

| Option              | Value                                          | Why                                                                                      |
| ------------------- | ---------------------------------------------- | ---------------------------------------------------------------------------------------- |
| `surfaceVariables`  | cp, cf, cfx, cfy, cfz, yplus, mach, blank      | Cf shows where the flow is laminar (low Cf) and where bubbles are (Cf < 0); y⁺ checks the mesh |
| `volumeVariables`   | intermittency, fonset, eddyratio               | γ = 0 laminar, 1 turbulent; fonset shows where the model triggers transition             |
| `monitorVariables`  | resrho, cl, cd, cdp, cdv, resturb, totalr      | `resturb` prints one residual column per equation: **without it you cannot diagnose a stall** |
| `solutionPrecision` | `"double"`                                     | Single precision truncates γ at the front, so the file is useless for a restart          |
| `liftIndex`         | 3                                              | set it to the axis that points up in your mesh (the default 2 assumes y up; 3 = z up)    |

## Group 4: the solver (how it is solved)

These options change only whether, and how fast, the run converges. The converged answer is the same.

### `nCycles = 60000`
- **What it does:** caps the `Iter Tot` counter, which counts linear iterations and residual
  evaluations, not only nonlinear iterations.
- **Why:** the default 2000 stops a run after a few nonlinear iterations. A 10 M-cell 3D case used about
  18 000.

### `L2Convergence = 1e-8`
- **What it does:** the run stops when the total residual has dropped 8 orders from the free-stream
  state.
- **Why:** this is the standing target of every validated run. Forces are fixed to 4–6 digits there.

### `ANKCoupledSwitchTol = 1e-2`
- **What it does:** below this relative residual, flow and turbulence/transition are solved in one
  coupled linear system (CANK) instead of separately.
- **Why:** the transition equations are strongly coupled to the flow. Solving them separately makes
  them lag and cycle.
- **Evidence:** coupling early took 29 times fewer iterations in 2D than never coupling (the default).

### `ANKSecondOrdSwitchTol = 1e-4`
- **What it does:** below this level the linear system uses the exact (second-order, matrix-free)
  Jacobian (CSANK), which gives Newton-like final convergence.
- **Why:** the first-order phases cannot finish the job on these models.
- **Evidence:** at 1e-6 it never engaged, and S809 stalled at 2e-5. The default is never.

### `ANKCFLLimit = 1e8`
- **What it does:** the largest pseudo-time step. At 1e8 the pseudo-time term is negligible and each
  step is close to a Newton step.
- **Evidence:** with 1e6 a swept wing did not converge in 9282 iterations; with 1e8 it converged in 534.
- **If you change it:**
  - lower (1e4): bubble cases diverged;
  - higher (1e13): it acts as switching the low-Mach time step off from the start (see
    `ANKStallSwitchCharOff`).

### `ANKCharTimeStepType = "VLR"`
- **What it does:** low-Mach preconditioning of the pseudo-time term (not of the Krylov solver). It
  rescales the time step of the five flow equations so that acoustic and convective waves advance at
  comparable speed. It fades in with CFL / `ANKCFLLimit`.
- **Why:** without it, the start-up transient at Mach 0.05–0.1 is very slow or fails.
- **Evidence:** off from the start, 3 of 6 bubble cases failed in the start-up, and one landed on a wrong
  state (cd 176.7 instead of 111.1 counts). It is switched off at the end by `ANKStallSwitchCharOff`.

### `ANKPhysicalLSTol = 0.8`, `ANKUnsteadyLSTol = 2.0`
- **What they do:** two checks decide what fraction of each computed update is applied (the `Step`
  column).
  - **Physical (default 0.2):** the step is shrunk so that no cell changes density or energy by more than
    80 % of its value. One cell over the limit shrinks the step for the whole field.
  - **Unsteady (default 1.0):** after the step, the pseudo-time residual may grow at most 2×; otherwise
    the step is cut by 0.7, up to 12 times.
- **Why:** near a moving transition front some cells always want large changes, and the residual must
  rise before it falls. With the defaults those steps are cut and the front crawls.
- **Evidence:**
  - These values came with the 2D option set that converged 126 of 126 optimisation solves. They were
    not tested alone against the defaults.
  - On a 3D wing-body case, the unsteady value 1.0 removed the residual kick-backs but not the stall.

### `ANKADPC = True`
- **What it does:** builds the Krylov preconditioner from the Jacobian computed by automatic
  differentiation instead of the approximate (finite-difference) one.
- **Why:** the coupled flow-transition system is stiff, and the approximate preconditioner is too weak
  for it.

### `srcDtDeactivateIters = 200`, with `transitionSrcDtRestrict = True` **[branch]**
- **What it does:**
  - **The restriction (paper Eq. 59).** In the ν̃, γ and R̅eθt rows, the local pseudo-time step is limited
    to 0.9 / λ, where λ is the stiffness of the source terms. It acts only where the sources are stiff
    (the transition front). The flow rows are not touched.
  - **The release.** The restriction is released after this many consecutive clean steps in the
    second-order phase, and switched on again by any backtrack.
- **Why:** without it, γ overshoots at the front, is clipped to 1e-10, and the run stalls.
- **Evidence:** a stalled 3D wing state restarted with the restriction released kept hundreds of clipped
  cells. With it on, they were released within 20 steps.
- **The value:** 200 comes from the 3D wing recipe. The paper's 5 was not compared with it in 3D.
- **Details:** [solver_explained.md](solver_explained.md), §3b.

## Group 5: stall switch, convergence gate and step control (how it is solved)

These five options are part of the recommended set like every other option here. They are listed apart
because they were added for low Mach number, low Tu and laminar bubbles, which is every case this set is
for. None of them changes the residual, so none changes the converged answer. With all five at their
defaults, the code reproduces the earlier code in every printed digit. The results are in
[low_mach.md](low_mach.md).

### `ANKStallSwitchIters = 40` **[branch]**
- **What it does:** keeps a reference residual. If the residual has not halved in 40 iterations (once it
  is below 1e-3, and with steps of 0.5 or more), the solver goes to the next phase, even if that phase's
  threshold was not reached:
  - segregated → coupled;
  - first order → second order;
  - with `ANKStallSwitchCharOff`, a third stage (below).

  The log prints `ANK stall switch: no progress in 40 iterations ... -> coupled ANK`.
- **Why:** with low Tu, a transition equation cycles just above a switch threshold. The total residual,
  dominated by the flow, never reaches the threshold, so the stronger phase that would fix it never
  starts.
- **Evidence:** NACA 0012 at Mach 0.089, Tu 0.03 %:
  - without it, 707 iterations stuck at 4.9 orders, cd moving between 49.6 and 50.9 counts;
  - with it, converged in 196 iterations, cd 50.85.

  Lowering the thresholds by hand instead fails on other cases (4.4 and 5.2 orders).
- **If you change it:**
  - 20: +54 % cost at Mach 0.05.
  - 10: switches too early and converges to a wrong state (cd 41.24 instead of 50.85).

### `ANKStallSwitchCharOff = True` **[branch]**
- **What it does:** a third stage of the stall switch. If the last phase (coupled second order) stalls,
  `ANKCharTimeStepType` goes from `"VLR"` to `"None"` for the rest of the solve, and the preconditioner
  is rebuilt.
- **Why:** VLR's continuity row contains 1/M². In cells where the velocity is about 0 (inside a laminar
  bubble, at the wall), this term stays large at any CFL. Those cells can then never take a Newton step,
  and the residual sits on a floor at 7–8 orders. VLR is needed at the start and harmful at the end, so
  it is switched off exactly when the solver stalls.
- **Evidence:** 7 laminar-bubble cases (NACA 0012, Re 2e5–1e6):
  - without it, 0 of 7 converge (floor at 7–8 orders);
  - with it, 7 of 7 converge to 11–12 orders, with cd unchanged to 0.01 count.

  Other choices:
  - VLR off from the start: 2 of 6;
  - a Mach floor in VLR (`ANKCharMachFloor=1`): 5 of 7;
  - a pressure cut-off (`ANKCharPresCutoff=1`): 6 of 7.
- **After it fires, wait:** a 3D case can sit at 4–6 orders for 100–200 iterations before the residual
  drops.

### `turbL2Convergence` = 1e-8 in 2D, 0 in 3D **[branch]**
- **What it does:**
  - **The gate.** The run is converged only when the total residual meets `L2Convergence` **and** each
    turbulence and transition residual is below this factor times its own peak.
  - **A side effect that matters.** It removes the absolute tolerance of the ANK linear solver. That
    tolerance is tied to `L2Convergence`, and once the total residual is below it the Krylov solver
    returns at once and nothing converges further.
- **Why:** the total residual is a flow norm. A run reported as "8 orders" had R̅eθt only 4.7 orders below
  its peak.
- **Evidence:** in 2D, 1e-8 takes every equation to about 8 orders for 16 % more linear iterations, with
  cd unchanged.
- **3D:** use 0. On 3D cases the transition equations reached only 4.5–5.5 orders when the total was at
  8 and the forces were fixed to six digits, so a 1e-8 gate is never met.
- **Restarts:** use 0. The peak of a restart is small, so the same factor asks for much more.

### `ANKTransitionGlobalLambda = False` **[branch]**
- **What it does:**
  - **With `True` (default):** γ and R̅eθt take part in the global step limit. One cell at the transition
    front that wants a large change of γ shrinks the step for the whole field.
  - **With `False`:** they are left out of it and damped cell by cell instead (paper Algorithm 2). Each
    cell's update of γ and R̅eθt is backed off only as far as needed to stay within its bounds.
- **Why:** on a swept wing, γ set the global step in 7143 of about 7200 coupled iterations: a few cells
  throttled the whole field.
- **Evidence:** with a laminar bubble, cd cycled (Re 1e6, α 4°: 56 ± 6 counts). With `False` it settles to
  a fixed 66.75 counts. No effect on attached-flow cases.

### `ANKLinResMax = 0.9`
- **What it does:** if a step's linear solve ends above this value (`Lin Res` column), the step is
  **thrown away**, the CFL is halved and the Jacobian rebuilt.
- **Why:** deep in a 3D or bubble solve, linear solves often end at 0.1–0.9 because they reach the
  iteration cap. With the default 0.1, each such step is discarded and the CFL halved.
- **Evidence:** with 0.1 the CFL fell from 3.4e7 to 14 in 27 iterations, and the run stayed frozen at
  CFL about 10 for 900 iterations. 0.5 was also tried. With 0.9 the CFL stays at the limit.

## Options of a restart

To continue a run, or to rescue a stalled one, start from its volume file:

```python
options["restartFile"] = "output/case_000_vol.cgns"     # must be double precision
options["turbL2Convergence"] = 0                        # the gate is relative to the peak of THIS solve
```

Three more changes are the standard moves for a restart of a run that stalled late. They do not cure a
mesh problem ([low_mach.md](low_mach.md), §2):

| Option                                           | Value     | Why                                                                         |
| ------------------------------------------------ | --------- | --------------------------------------------------------------------------- |
| `ANKCoupledSwitchTol`, `ANKSecondOrdSwitchTol`   | 1e3       | The state is already deep: start directly in the coupled second-order phase |
| `ANKCharTimeStepType`                            | `"None"`  | Low-Mach time step off: the cure for the floor of a bubble state            |
| `ANKMaxIter`                                     | 80        | More linear iterations per step (default 40)                                |

## Options you should not touch

| Option                                       | Why                                                                                     |
| -------------------------------------------- | --------------------------------------------------------------------------------------- |
| `turbResScale`                               | Set automatically for GR to [1e4, 0.1, 1e-4]. The three transport variables differ by 13 orders of magnitude |
| `transitionFirstOrderUpwind`, `TurbDADICoupled` | Set by the model; the paper's discretisation and the solver it was validated with |
| `transitionSrcDtRestrict`, `transitionSrcDtLimit` | On by default (`True`, 0.9): they damp γ and R̅eθt at the transition front so they do not overshoot. Explained in [solver_explained.md](solver_explained.md), §3b |
| `MGCycle`                                    | `"sg"`: multigrid is not supported for the transition models                            |
| `ANKCFLLimit` above 1e8                      | 1e13 is the same as switching the low-Mach time step off from the start (see above)     |
| `ANKCFLLimit` below 1e8                      | 1e4 diverged on bubble cases; 1e3 was much slower                                       |
