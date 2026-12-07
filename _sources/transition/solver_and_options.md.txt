# Solver and options

The options mostly control the solver, so this page explains both together:
1. the complete option dictionary;
2. how the solver works, phase by phase, with the options that act in each phase;
3. the options that define the physics;
4. how to read the log.

Options added by this branch are marked **[branch]**.

## 1. The option dictionary

GR, matrix dissipation, low Mach number and low Tu: one set for 2D and 3D. Copy it into any script that
uses ADflow. Options not listed stay at the ADflow default on purpose.

```python
from adflow import ADFLOW

options = {
    # output
    "gridFile": "wing.cgns",
    "outputDirectory": "output",
    "surfaceVariables": ["cp", "mach", "cf", "cfx", "cfy", "cfz", "yplus", "blank"],
    "volumeVariables": ["intermittency", "fonset", "eddyratio"],
    "monitorVariables": ["resrho", "cl", "cd", "cdp", "cdv", "yplus", "resturb", "totalr"],
    "solutionPrecision": "double",
    "liftIndex": 3,                         # axis that points up in your mesh
    # physics (changes the answer)
    "turbulenceModel": "SA-noft2-Gamma-Retheta",
    "useft2SA": False,
    "turbIntensityInf": 0.001,              # Tu 0.1 %
    "eddyVisInfRatio": 2.79e-7,
    "discretization": "central plus matrix dissipation",
    "vis4": 0.04,
    "epsShear": 0.0,
    # solver (changes only how it converges)
    "nCycles": 60000,
    "L2Convergence": 1e-8,
    "ANKCoupledSwitchTol": 1e-2,            # 2D low-Mach tests: 1e-5
    "ANKSecondOrdSwitchTol": 1e-4,          # 2D low-Mach tests: 1e-6
    "ANKCFLLimit": 1e8,
    "ANKCharTimeStepType": "VLR",
    "ANKPhysicalLSTol": 0.8,
    "ANKUnsteadyLSTol": 2.0,
    "ANKADPC": True,
    "srcDtDeactivateIters": 200,            # 2D low-Mach tests: 5
    "ANKStallSwitchIters": 40,
    "ANKStallSwitchCharOff": True,
    "turbL2Convergence": 0.0,               # 2D low-Mach tests: 1e-8
    "ANKTransitionGlobalLambda": False,
    "ANKLinResMax": 0.9,
}
CFD = ADFLOW(options=options)
```

**The values in the comments.** The main values come from the 3D runs. The 23 2D low-Mach cases
([low_mach.md](low_mach.md)) were run with the values in the comments, and all of them converge. In 2D the
same switch levels (1e-2, 1e-4) are the validated set of the airfoil polars ([validation_overview.md](validation_overview.md)), but
that series ran without the five branch options, so the complete set with the main values has not been run
in 2D. Start every new case, 2D or 3D, from the main values. If a 2D case stalls in a way that
[troubleshooting.md](troubleshooting.md) does not cure, the values in the comments are the tested alternative.

**The outputs.** `intermittency` (γ) and `fonset` in the volume, `cf` on the surface, show where transition
happens: check them before trusting the forces. `eddyratio` shows where the flow is turbulent. `resturb`
and `totalr` in `monitorVariables` print the per-equation residuals that every diagnosis in
[troubleshooting.md](troubleshooting.md) needs.

## 2. How the solver works, and the options that drive it

ADflow marches in pseudo-time towards the steady state. The run stops when the total residual has fallen
by `L2Convergence` (1e-8, 8 orders) from the free stream, or when `nCycles` is reached.
- `nCycles` counts linear iterations too. The default of 2000 is far too low.
- A 10 M-cell 3D case used about 18 000.

Low Mach number, low Tu and laminar bubbles make three things hard:
- **Stiffness.** Sound travels about 15 times faster than the flow.
- **Dissipation.** The scalar scheme adds too much dissipation at low Mach number.
- **Hidden transition residuals.** γ and R̅eθt can cycle while the total residual, a flow norm, looks fine.

### Phases

| Log     | Phase                   | Linear system                                 | Entered below                  |
| ------- | ----------------------- | --------------------------------------------- | ------------------------------ |
| `ANK`   | segregated, first order | flow by Krylov; ν̃, γ, R̅eθt by separate sweeps | start                          |
| `CANK`  | coupled, first order    | all unknowns in one system                    | `ANKCoupledSwitchTol` = 1e-2   |
| `CSANK` | coupled, second order   | exact (matrix-free) Jacobian: Newton-like     | `ANKSecondOrdSwitchTol` = 1e-4 |

- **Coupling early** took 29 times fewer iterations in 2D than never coupling, the default.
- **Second order** must start early. At 1e-6 it never engaged, and S809 stalled at 2e-5.
- **NK is off.** It has no pseudo-time term and stalls on these models.
- **`ANKADPC=True`** builds the preconditioner of every phase from the exact (AD) Jacobian. With the
  default finite-difference one the Newton phases returned linear residuals near 0.99, that is, the
  linear solve does almost nothing.

![Phases: previous and recommended option set](figures/solver_phases_old_new.png)

The figure uses the 2D switch levels.

### Pseudo-time step

| Option | Value | What it does and why |
| --- | --- | --- |
| `ANKCFLLimit` | 1e8 | Largest pseudo-time step; at 1e8 each step is close to Newton. With 1e6 a swept wing took 9282 iterations without converging, with 1e8 534. 1e4 diverged on bubbles; 1e13 acts as VLR off |
| `ANKCharTimeStepType` | `"VLR"` | Low-Mach scaling of the pseudo-time term of the flow equations (not of the Krylov preconditioner), so acoustic and flow waves advance together. Needed for the start-up: off from the start, 3 of 6 bubble cases failed, one on a wrong state (cd 176.7 instead of 111.1) |
| `ANKStallSwitchCharOff` **[branch]** | `True` | Switches VLR off at the first stall of `CSANK`. VLR's 1/M² term stays large where the velocity is about 0 (bubble, wall), so those cells never take a Newton step: floor at 7–8 orders. Bubble cases: 0 of 7 without it, 7 of 7 with it, cd unchanged |

### Step acceptance

| Option | Value | What it does and why |
| --- | --- | --- |
| `ANKPhysicalLSTol` | 0.8 | Shrinks the step so that no cell changes ρ or energy by more than 80 % (default 20 %). One cell over the limit shrinks the step everywhere, and cells at a moving transition front always want large changes |
| `ANKUnsteadyLSTol` | 2.0 | After the step, the pseudo-time residual may at most double (default: no growth). Otherwise the step is cut ×0.7, up to 12 times. The residual must rise before it falls while a front moves |
| `ANKTransitionGlobalLambda` **[branch]** | `False` | γ and R̅eθt leave the global step limit and are damped cell by cell (paper Algorithm 2). With the default, a few cells at the front set the step for the whole field: on a swept wing γ set it in 7143 of about 7200 iterations. With a bubble, cd cycled 56 ± 6 counts; with `False` it is fixed at 66.75 |
| `ANKLinResMax` | 0.9 | If the linear solve ends above this, the step is thrown away and the CFL halved. With the default 0.1 the CFL fell from 3.4e7 to 14 in 27 iterations and froze for 900 |

The two line-search values came with the 2D set that converged 126 of 126 optimisation solves. They were
not tested alone against the defaults.

### Phase switching and stopping

| Option | Value | What it does and why |
| --- | --- | --- |
| `ANKStallSwitchIters` **[branch]** | 40 | If the residual has not halved in 40 iterations (below 1e-3, steps ≥ 0.5), go to the next phase without waiting for its threshold. The log says `ANK stall switch: ... -> coupled ANK`. At low Tu a transition equation cycles just above a threshold that is never reached. NACA 0012, Tu 0.03 %: 707 iterations stuck at 4.9 orders, against 196 iterations converged. 20 cost +54 %; 10 converged to a wrong state |
| `turbL2Convergence` **[branch]** | 0 (2D tests: 1e-8) | With a value above 0 the run is converged only when each turbulence and transition residual is also below this factor times its own peak. That also removes the absolute linear tolerance, which otherwise makes the linear solves stop once the total residual is met. Why it exists: a run reported "8 orders" with R̅eθt only 4.7 orders down. In 2D, 1e-8 takes every equation to about 8 orders for 16 % more iterations, with the same cd. In 3D the transition equations reach only about 5 orders when the forces are already fixed, so 1e-8 is never met: use 0, and always 0 on a restart (the peak is that of the restarted solve). With 0, read the `Res` columns yourself (§4) |

### Protecting the transition front

| Option | Value | What it does and why |
| --- | --- | --- |
| `transitionSrcDtRestrict` **[branch]** | `True` (default) | Paper Eq. 59: in the ν̃, γ, R̅eθt rows the local pseudo-time step is limited to 0.9 / (source-term stiffness). It acts only at the transition front; the flow rows are not touched. Without it γ overshoots, gets clipped at 1e-10 and the run stalls |
| `srcDtDeactivateIters` **[branch]** | 200 (2D tests: 5) | The restriction is released after this many consecutive clean `CSANK` steps (no backtrack), and re-armed by any backtrack. A stalled 3D state restarted with it released kept hundreds of clipped cells; with it on they were freed within 20 steps. 200 comes from the 3D runs; 200 and 5 were not compared on one case |

## 3. Options that define the physics

These change the answer.

| Option | Value | What it does and why |
| --- | --- | --- |
| `turbulenceModel` **[branch]** | `"SA-noft2-Gamma-Retheta"` | GR: SA plus γ (0 laminar, 1 turbulent; it multiplies SA production) and R̅eθt, which carries the onset criterion from the free stream, so transition depends on the pressure gradient upstream. Fully turbulent SA on S809: 116 counts instead of 64 |
| `useft2SA` | `False` | Removes SA's own laminar "trip" term, which would fight γ |
| `turbIntensityInf` **[branch]** | Tu / 100 | Main physical input: sets the onset correlation (lower Tu, later transition). NACA 0012: cd 62.2 counts at Tu 0.5 %, 50.85 at 0.03 % |
| `eddyVisInfRatio` | 2.79e-7 | Free-stream eddy viscosity (ν̃/ν = 0.1, the paper's value). The default 0.009 makes the boundary layer turbulent: +15 % cd on NLF(1)-0416 (65.58 → 75.51 counts) |
| `discretization`, `vis4` | matrix, 0.04 | Dissipation per wave (\|u\|, \|u\| ± c) instead of one scalar \|u\|+c. The scalar scheme makes results drift with Mach: NACA 0012 cdp 13.6 → 17.8 counts and x_tr 0.239 → 0.265 c from Mach 0.2 to 0.05. Matrix does not |
| `epsShear` **[branch: made an option]** | 0.0 | Floor on the convected-wave eigenvalue (V_l). 0 is the paper's value; a floor adds dissipation exactly where transition is decided. The 3D matrix-dissipation adjoint with bubbles does not converge yet, and this limiter is being studied |

Leave these at their defaults:
- `transitionCrossflow` (off);
- `turbResScale` (set by ADflow for GR);
- `MGCycle` (`"sg"`; no multigrid for transition).

## 4. Reading the log

`resturb` in `monitorVariables` prints one residual per equation. Without it no stall can be diagnosed.

**A healthy run, in order:**
1. The git banner on top, then `ANK` lines: the CFL grows, steps are often below 1, until the
   residual has fallen 2 orders.
2. `CANK` from 1e-2. Early on, `bind=gamma` and steps below 1 are normal: γ at the front limits the step
   for a while.
3. `CSANK` from 1e-4, the CFL reaches 1e8, steps 1.00. Here the residual falls fastest.
4. At low Tu or with a laminar bubble, one to three `ANK stall switch` lines. They are part of the
   method, not an error.
5. The run stops at 8 orders, with each `Res` column far below its peak.

For scale, NACA 0012 at Mach 0.089 on 193 224 cells: 120–230 iterations with attached flow, a few hundred
iterations (8 000–18 000 linear) with a laminar bubble. A 3D wing: see `nCycles` in §2.

```
 Iter  Type     CFL       Step  LinRes  Res rho    Res gamma  Res retheta
  393  CSANK   1.00E+08  1.00  0.029   1.26E-05   5.56E-06   9.76E-03
 ANK stall switch: no progress in    40 iterations at rel  2.23E-08 -> characteristic time step off
  394 *CSANK   1.00E+08  1.00  0.050   5.76E-07   2.23E-06   1.78E-03
  395 *CSANK   1.00E+08  1.00  0.066   3.57E-08   2.45E-07   4.82E-04
```

How to read it:
- **CFL:** size of the pseudo-time step.
- **Step:** fraction of the update accepted (1.00 = full).
- **LinRes:** how well the linear system was solved. 0.3–0.9 is normal deep in a 3D run.
- **`*`:** the preconditioner was rebuilt.
- **Each `Res` column:** compare it with its own peak, not with the total.
- **Converged:** total down 8 orders, each `Res` column flat or falling, and cl and cd fixed to 4+ digits
  over the last 100 iterations.

![Previous against recommended option set, NACA 0012, Mach 0.089, Tu 0.03 %](figures/lowmach_convergence.png)

- **Left (attached flow):** the previous set stops at 1e-5 below the coupling threshold. The recommended
  set switches phase on the stall and reaches 1e-10.
- **Right (laminar bubble):** the previous set cycles by ±20 counts. The recommended set fixes cd, sits on
  the floor at 1e-8, switches VLR off, and drops to 1e-12.

**Cost:**
- Memory is about 34 kB per cell plus 0.1 GB per rank (8 M cells is about 300 GB).
- A 2D airfoil takes 5–30 min on 8–32 ranks.
- A 10 M-cell wing takes 1–3 h on 256 ranks.

Patterns and fixes: [troubleshooting.md](troubleshooting.md). Every number: [solver_tuning.md](solver_tuning.md).
