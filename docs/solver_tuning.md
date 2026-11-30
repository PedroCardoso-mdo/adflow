# Solver tuning guide for the transition models

[recipes.md](recipes.md) lists the settings that were validated. This page explains how to tune a
solve that those settings do not converge: low Mach number, low turbulence intensity, a laminar
separation bubble, or a 3D mesh. It covers the five solver options that were added for these cases,
the existing options they depend on, how to tell from the log which one a case needs, and what was
tried and did not work. Every number names the run it comes from.

Only options that exist in this code are discussed. Options that were tested and removed are in
[tried_and_rejected.md](tried_and_rejected.md).

**Where the numbers come from**

| Set          | Cases                                                                                                               | Campaign                     |
| ------------ | ------------------------------------------------------------------------------------------------------------------- | ---------------------------- |
| 2D, attached | NACA 0012, 193 224 cells, α 2.7°, Re 2.9e6, Mach 0.05 / 0.089 / 0.125 / 0.2, Tu 0.5 / 0.3 / 0.1 / 0.03 % (16 cases) | `29_solver_lowmach`          |
| 2D, bubble   | same mesh, Mach 0.089, Tu 0.03 %, Re 1e6 / 5e5 / 2e5, α 2.7 / 4 / 6° (7 cases with a laminar separation bubble)     | `29_solver_lowmach`          |
| 3D           | wing and wing-body configurations at low Mach number (0.05–0.1), Tu 0.1–2 %, meshes of several million cells | not public |

All of them use the GR model (`SA-noft2-Gamma-Retheta`) with matrix dissipation and crossflow off.
"its" is the number of nonlinear ANK iterations; "lin" is the `Iter Tot` column of the log (linear
iterations plus residual evaluations), which is the fair measure of cost. Wall times are not compared:
the 2D runs shared a workstation, and the same run took 997 s and 630 s on two occasions.

## 1. The set-up to start from

Take a validated option set and add these five options:

```python
options.update({
    "ANKStallSwitchIters": 40,
    "ANKStallSwitchCharOff": True,
    "turbL2Convergence": 1e-8,          # 2D; use 0 in 3D
    "ANKTransitionGlobalLambda": False,
    "ANKLinResMax": 0.9,
})
```

A complete dictionary with them is in [options_explained.md](options_explained.md). (For developers: the
same block is `LOW_MACH` in `examples/transition/recipes.py`.)

| Option                      | Value in the block | Default | Role in one line                                                                              | Section |
| --------------------------- | ------------------ | ------- | --------------------------------------------------------------------------------------------- | ------- |
| `ANKStallSwitchIters`       | 40                 | 0 (off) | Advance to the next solver phase when the residual stalls, instead of waiting for a threshold | 3.1     |
| `ANKStallSwitchCharOff`     | `True`             | `False` | On a stall in the last phase, switch the low-Mach time step off                               | 3.2     |
| `turbL2Convergence`         | 1e-8 (2D)          | 0 (off) | Also require every transition equation to converge, not only the total residual               | 3.3     |
| `ANKTransitionGlobalLambda` | `False`            | `True`  | Limit the γ and R̅eθt updates cell by cell instead of shortening the whole step                | 4       |
| `ANKLinResMax`              | 0.9                | 0.1     | Do not cut the CFL because a linear solve was inexact                                         | 4       |

In 3D use `turbL2Convergence=0` (or about 1e-4, see 3.3): 1e-8 is never met there.

The block was tested on two ladders, and only on these:

| Base recipe           | Ladder                                                                  | Tested on             |
| --------------------- | ----------------------------------------------------------------------- | --------------------- |
| `gr_2d_scalar` ladder | couple at 1e-5, second order at 1e-6, no NK, matrix dissipation         | all 23 cases in 2D    |
| `gr_3d_wing_matrix`   | couple at 1e-2, second order at 1e-4, no NK, `srcDtDeactivateIters` 200 | 3D wing and wing-body |

**What the block buys.** Nonlinear iterations on the 16 attached cases, validated recipe → recipe with
the block. "n.c." means not converged, with the iterations spent before the run was stopped.

| Mach  | Tu 0.5 %  | Tu 0.3 %  | Tu 0.1 %   | Tu 0.03 %         |
| ----- | --------- | --------- | ---------- | ----------------- |
| 0.05  | 140 → 184 | — → 185   | 1129 → 202 | n.c. (1381) → 229 |
| 0.089 | 119 → 134 | 159 → 171 | 482 → 166  | n.c. (707) → 196  |
| 0.125 | 109 → 119 | 116 → 125 | 191 → 162  | n.c. (1342) → 193 |
| 0.2   | 111 → 117 | — → 135   | 116 → 150  | 294 → 162         |

- The three cases that did not converge stalled at 4.6–4.9 orders; all three converge with the block.
- Where the validated recipe already converged, cd, cdp and cdv are the same to 0.01 count.
- The 10–40 extra iterations at Tu ≥ 0.3 % are the price of the per-equation gate, which makes the run go
  to 9–11 orders of the total residual instead of 8. The stall switch itself does not fire at Tu 0.5 %
  at any Mach number.
- The Tu 0.1 % and 0.3 % columns ran with the stall switch, the gate and `ANKLinResMax` only
  (runs `11_proof_matrix`); the Tu 0.5 % and 0.03 % columns ran the whole block (`21_stall_charoff`).

On the seven bubble cases the validated recipe converges none (limit cycles in cd, or a floor at 7–8
orders); the block converges all seven (table in 3.2).

## 2. What you need to know about the solver

### 2.1 Phases

A solve goes through up to three ANK phases. The `Iter Type` column of the log shows the current one.

| Log     | Phase                 | Linear system                                                 | Entered when                                                        |
| ------- | --------------------- | ------------------------------------------------------------- | ------------------------------------------------------------------- |
| `ANK`   | segregated            | mean flow by Krylov, turbulence and transition by DADI sweeps | start                                                               |
| `CANK`  | coupled               | flow, ν̃, γ and R̅eθt in one first-order Krylov system          | total residual below `ANKCoupledSwitchTol` × free-stream residual   |
| `CSANK` | coupled, second order | the same, with the exact matrix-free second-order Jacobian    | total residual below `ANKSecondOrdSwitchTol` × free-stream residual |

Two details matter for tuning:

- Coupling is permanent. The second-order phase is not: if the residual climbs back above
  `ANKSecondOrdSwitchTol`, the solver returns to first order, and a run can bounce between the two.
- The first two phases use an approximate (first-order) Jacobian. On the cases of this page they do
  not finish the job: a run that sits for hundreds of iterations in `ANK` or `CANK` with the CFL at
  its limit is waiting for a phase switch that is not coming.

### 2.2 The total residual is a mean-flow norm

Every decision of the solver reads one number, the total residual relative to the free-stream state:
the stop test (`L2Convergence`), the CFL ramp and the two phase thresholds. That number is dominated by
the mean flow. Its reference is the free-stream flow residual, and the transition residuals enter
scaled by `turbResScale` (R̅eθt with a weight of 1e-4).

The consequence, measured on a run that reported convergence (Mach 0.089, Tu 0.5 %, validated recipe):

| Equation | Orders below its own peak at "8 orders converged" |
| -------- | ------------------------------------------------: |
| ρ        |                                               8.1 |
| ν̃        |                                               5.8 |
| γ        |                                               5.1 |
| R̅eθt     |                                               4.7 |

So a transition equation can cycle or stall while the total residual looks fine or sits just above a
threshold. This is the origin of two of the three failure modes below.

### 2.3 The low-Mach time step

`ANKCharTimeStepType="VLR"` (in every GR recipe) replaces the scalar pseudo-time term of the five flow
equations by a preconditioned block, which makes the start-up transient at low Mach number much easier.
Two facts about it:

- It is blended in with the factor CFL / `ANKCFLLimit`: weak while the CFL is low, full when the CFL
  reaches the limit. Raising `ANKCFLLimit` far above the CFL that the run reaches (1e13) is the same as
  switching it off.
- The block contains 1/M² on the continuity row, with the local Mach number cut off from below at
  M² ≥ K·M∞² (K = `ANKCharMachFloor`, 1e-4). In cells where the velocity goes to zero (wall cells,
  separation point, reversed flow) this term stays large at any CFL, so the pseudo-time term never
  becomes negligible there and that row is never solved exactly. This is the floor of section 3.2.

### 2.4 What to print

Use `monitorVariables=["resrho", "cl", "cd", "cdp", "cdv", "resturb", "totalr"]` (the recipes do).
`resturb` prints one column per turbulence and transition equation (`Res nuturb`, `Res gamma`,
`Res retheta`), and `totalr` the total residual. Without the per-equation columns none of the
diagnoses of section 5 can be made. The meaning of `CFL`, `Step` and `Lin Res` is in
`doc/solvers.rst`, "Interpreting the Output".

To judge a transition equation, compare its residual with its own largest value in the log, not with
the total residual.

## 3. The five options

All five default to the previous behaviour. With the defaults the code reproduces the code before
they were added in every printed digit of every iteration (three cases, 120 to 207 log lines each).
None of them changes the residual, so none changes the converged solution.

### 3.1 `ANKStallSwitchIters`

**What it does.** The solver keeps a reference residual and a counter. In every ANK iteration:

- if the total residual is below half of the reference, or the relative residual is still above 1e-3,
  or the last step was shorter than 0.5, the reference is set to the current residual and the counter
  to zero;
- otherwise the counter goes up by one.

When the counter reaches `ANKStallSwitchIters`, the solver advances one stage and the counter restarts:

1. not coupled yet → couple (unless `ANKCoupledSwitchTol` is below 1e-12, the "never couple" setting of
   the SA-γ recipes, which is respected);
2. coupled, first order → second order;
3. coupled, second order → stage 3, only with `ANKStallSwitchCharOff` (section 3.2).

A phase entered through the switch is kept for the rest of the solve (its threshold is set to 1e30, so
there is no fall-back to first order). Every new solve starts from the user's thresholds again, so in a
polar or an optimisation each point decides for itself. The factor 0.5 and the level 1e-3 are constants.

The log says when it fires:

```
 ANK stall switch: no progress in    40 iterations at rel  1.33E-05 -> coupled ANK
 ANK stall switch: no progress in    40 iterations at rel  2.29E-05 -> second-order ANK
```

**Why it is needed.** The natural-transition cases stall exactly on a threshold. Mach 0.089, Tu 0.03 %,
validated recipe: segregated ANK at CFL 1e8, relative residual 1.4e-5 and flat for 400 iterations, cd
moving between 49.6 and 50.9 counts from one iteration to the next. The coupling threshold is 1e-5 and
is never reached. At Tu 0.1 % the run crawls in first-order coupled ANK at 2e-6 with the second-order
threshold at 1e-6. The transition equations cycle, the mean-flow norm does not see it, and the phase
that could fix it never starts.

**Why not move the thresholds by hand.** Coupling and second order from 1e-4 is the remedy for S809 in
[recipes.md](recipes.md), section 5. On these cases it fails:

| Case (Mach 0.089) | Thresholds at 1e-4              | Stall switch, 40                                                   |
| ----------------- | ------------------------------- | ------------------------------------------------------------------ |
| Tu 0.03 %         | step pinned at 0.01, 4.4 orders | converged, 173 its, 4314 lin                                       |
| Tu 0.1 %          | 5.2 orders, cd 56.37            | converged, 167 its, 3662 lin (validated recipe: 482 its, 6733 lin) |

A fixed threshold is right for one case and wrong for the next; the stall test adapts.

**Values.** Tu 0.03 %, with `ANKLinResMax=0.9` and no gate (the Mach 0.05 run with 40 had the gate at
1e-8, so the penalty of 20 there is at least the figure shown):

| `ANKStallSwitchIters` | Mach 0.089                                       | Mach 0.05                   |
| --------------------: | ------------------------------------------------ | --------------------------- |
|                    40 | converged, 4096 lin                              | converged, 5818 lin         |
|                    20 | converged, 3302 lin (−19 %)                      | converged, 8976 lin (+54 %) |
|                    10 | **fails**: 3.8 orders, cd 41.24 instead of 50.85 | not run                     |

Use 40. A shorter wait advances the solver to the second-order operator too early and can leave it on
a wrong state. 40 was never the cause of a failure in the 23 cases in 2D or in the 3D runs.

**When it does not fire.** At Tu 0.5 % it stays silent at every Mach number: the thresholds are reached
before 40 flat iterations accumulate. At Tu 0.03 % stages 1 and 2 fire at relative residuals of 1e-5
to 2.3e-5 on the attached cases. It also stays silent while the steps are short (below 0.5): a stall
with small steps is a different problem, see section 5.

### 3.2 `ANKStallSwitchCharOff`

**What it does.** Third stage of the stall switch: a stall in the coupled second-order phase switches
the low-Mach time step (section 2.3) off for the rest of the solve and rebuilds the preconditioner at
once. It needs `ANKStallSwitchIters` > 0, a coupled solve, and `ANKCharTimeStepType` other than `"None"`.

**The problem it removes.** With a laminar separation bubble, the runs stop on a floor at 7–8 orders
of the total residual: second-order ANK at CFL 1e8, full steps, linear residual 0.04, and the ρ
residual does not fall. The cells that hold the residual are the reversed-flow cells (44 % of the ρ
norm in the 2 % of cells with u < 0) and the wall cell at the separation point. It is not
finite-difference noise in the matrix-free product (an exact product gives the same floor), not a
loose linear solve (tolerances of 1e-3 and 1e-6 do not move it), not a clipped γ cell, and the
residual is smooth there. It is the 1/M² term of the low-Mach time step in cells with no velocity.

The proof is one restart of a stuck state (Re 1e6, α 4°) with `ANKCharTimeStepType="None"` and nothing
else changed: ρ residual 1.2e-5 → 3.6e-7 in one step and → 3.7e-12 in 84 iterations, γ 1.8e-6 →
4.9e-11, R̅eθt 2.5e-3 → 4.9e-8, cd unchanged.

In the log, with `ANKStallSwitchCharOff` (Re 5e5, α 6°; columns trimmed and rounded):

```
 Iter  Type     CFL       Step  LinRes  Res rho    Res gamma  Res retheta
  390  CSANK   1.00E+08  1.00  0.038   1.76E-05   4.79E-06   4.74E-03
  391  CSANK   1.00E+08  1.00  0.050   1.26E-05   2.16E-06   4.03E-03
  392  CSANK   1.00E+08  1.00  0.049   5.43E-05   1.57E-05   2.83E-03
  393  CSANK   1.00E+08  1.00  0.029   1.26E-05   5.56E-06   9.76E-03
 ANK stall switch: no progress in    40 iterations at rel  2.23E-08 -> characteristic time step off
  394 *CSANK   1.00E+08  1.00  0.050   5.76E-07   2.23E-06   1.78E-03
  395 *CSANK   1.00E+08  1.00  0.066   3.57E-08   2.45E-07   4.82E-04
  396 *CSANK   1.00E+08  1.00  0.570   1.87E-08   1.22E-07   4.29E-04
```

The signature of the floor is the first four lines: everything looks healthy (CFL at the limit, full
steps, linear residual at its target) and the ρ residual wanders around 1e-5.

**Why a switch and not a different default.** Each fixed setting is good in one part of the solve only.
Bubble cases, from free stream; every row also has stages 1–2 of the stall switch, the gate at 1e-8,
`ANKLinResMax=0.9` and `ANKTransitionGlobalLambda=False`:

| Setting, fixed for the whole solve                      | Start-up transient                                                                                                             | Floor         | Bubble cases converged     |
| ------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------ | ------------- | -------------------------- |
| VLR, default cut-off                                    | easy                                                                                                                           | at 7–8 orders | 0 of 7                     |
| `ANKCharTimeStepType="None"`                            | fails in 3 cases: step 0.01, linear residual 0.5–0.9, 4.6–5.4 orders, one of them on a wrong state (cd 176.7 instead of 111.1) | none          | 2 of 6 (one stopped early) |
| VLR with `ANKCharMachFloor=1.0`                         | fails in 2 cases (5.2 and 5.7 orders, cd cycling)                                                                              | none          | 5 of 7                     |
| VLR with `ANKCharPresCutoff=1.0`                        | fails in 1 case                                                                                                                | none          | 6 of 7                     |
| VLR until the stall, then off (`ANKStallSwitchCharOff`) | easy                                                                                                                           | none          | **7 of 7**                 |

**Results** on the seven bubble cases, from free stream, with the block of section 1:

| Case           | Orders: total / γ / R̅eθt |   lin | cd / cdp / cdv [counts] | Same case without stage 3              |
| -------------- | ------------------------ | ----: | ----------------------- | -------------------------------------- |
| Re 1e6, α 4°   | 12.2 / 8.8 / 8.0         | 18409 | 66.75 / 26.38 / 40.36   | floor at 7.7 / 5.9 / 5.7 after 15008   |
| Re 5e5, α 2.7° | 11.9 / 8.7 / 8.0         | 10826 | 77.07 / 36.81 / 40.26   | floor at 7.5 / 5.4 / 5.1               |
| Re 5e5, α 4°   | 11.2 / 8.0 / 7.6         | 13208 | 85.96 / 40.18 / 45.77   | floor at 7.5 / 5.5 / 4.9               |
| Re 5e5, α 6°   | 11.5 / 8.3 / 7.6         | 13039 | 111.09 / 55.60 / 55.49  | floor at 6.9 / 6.2 / 6.0               |
| Re 2e5, α 2.7° | 11.8 / 8.2 / 8.1         |  8379 | 109.19 / 59.93 / 49.26  | floor at 7.4 / 5.2 / 5.5               |
| Re 2e5, α 4°   | 11.8 / 7.7 / 8.0         |  8048 | 116.83 / 63.68 / 53.14  | 8.0 / 5.8 / 6.0 after 15005            |
| Re 2e5, α 6°   | 11.9 / 8.6 / 8.1         | 16919 | 154.35 / 95.32 / 59.03  | cd cycling by ± 265 counts, 4.2 orders |

cd, cdp and cdv agree to 0.01 count with every earlier steady value of the same case. Stage 3 fired at
the floor (relative residual 1.7e-8 to 4.2e-8) in five cases and earlier in two (2.7e-5 and 2.6e-4),
where the stall was the bubble cycle itself. On the 8 attached cases run with it (Re 2.9e6) it never
fired.

**After the switch, wait.** With the low-Mach time step off the linear systems are harder and a bubble
case can sit on a plateau before it falls. In 2D the solves above need 8000–18000 linear iterations in
total. In 3D (a wing of about 11 M cells) stage 3 fired with the residual cycling at 4–5 orders, and the
run was stopped as "stalled" 72 iterations later. It was not: restarted with the low-Mach time step off,
it wandered between 4 and 5.5 orders for 165 iterations with full steps while the CFL climbed to 1e8,
then gained 7 orders in 140 iterations.
Before stopping a run in this state, check that the CFL is still rising or that γ and R̅eθt still change.

**A run that already sits on the floor.** Restart it from its volume file (written in double
precision) with `ANKCharTimeStepType="None"`. Re 1e6, α 4°: +6.6 orders (ρ +7.3), cd unchanged.

### 3.3 `turbL2Convergence`

**What it does.** With a value above zero the solve is converged only when the total residual meets
`L2Convergence` **and** the residual norm of every turbulence and transition equation is below
`turbL2Convergence` times its own largest value of this solve. It has one side effect, which is the
reason it works: the absolute tolerance of the ANK linear solver is removed (the solve becomes purely
relative). That tolerance is tied to `L2Convergence`; once the total residual is below it, the Krylov
solver returns almost at once (linear residual 0.4–0.7) and nothing converges further.

**Values in 2D** (Mach 0.089, Tu 0.03 %, stall switch 40):

| `turbL2Convergence` |  lin | Orders: total / ν̃ / γ / R̅eθt | cd [counts] |
| ------------------: | ---: | ---------------------------- | ----------: |
|             0 (off) | 4096 | 7.7 / 5.9 / 5.7 / 4.9        |       50.85 |
|                1e-6 | 4096 | 7.7 / 5.9 / 5.7 / 4.9        |       50.85 |
|                1e-7 | 4457 | 9.9 / 7.7 / 7.3 / 6.7        |       50.85 |
|                1e-8 | 4732 | 11.0 / 8.7 / 8.2 / 7.8       |       50.85 |

1e-6 is met as soon as the total residual reaches 8 orders, so it changes nothing; 1e-8 costs 16 % more
linear iterations and takes every equation to about 8 orders. The drag is the same in all four.

**Recommendation.**

| Use                              | Value            | Reason                                                                         |
| -------------------------------- | ---------------- | ------------------------------------------------------------------------------ |
| Optimisation solves              | 0                | cd does not change; the extra iterations are paid at every function evaluation |
| 2D validation, reference results | 1e-7 or 1e-8     | every equation demonstrably converged                                          |
| 3D                               | 0, or about 1e-4 | 1e-8 is never met (below)                                                      |

**3D.** On a 3D wing and a wing-body case at Tu 0.1 %, with the gate at 1e-8, the total residual reached
about 8 orders while the transition equations were 4.5 to 5.5 orders below their peaks, and both runs had
to be stopped by hand with the forces constant to six digits. From these two runs a gate of 1e-4 would
have stopped both where the total residual did. That value was read from the logs; no run was made with it.

**Two traps.**

- The reference is the peak of the current solve. A restart from a nearly converged state has a small
  peak, so the same factor asks for much more than in a cold start, and the run ends on `nCycles`
  instead (the restart of example C ran to its cap of 10000 with the gate at 1e-8). Set the gate to 0
  on restarts.
- A run stopped by a signal or by `nCycles` may report 8 orders of the total residual without having
  met the gate. Read the per-equation columns, not only the final message.

### 3.4 `ANKCharMachFloor`

**What it does.** K in the cut-off of the local Mach number in the low-Mach time step, M² ≥ K·M∞²
(section 2.3). The default 1e-4 is the value hard-coded upstream; K = 1 puts the cut-off at the
free-stream Mach number, K ≈ 1–3 is the classical global cut-off. The cut-off is capped at M² = 0.5.
Any value other than 1e-4 also makes the two off-diagonal 1/M terms of the block use the cut-off Mach
number; with the default they use the raw local value, as upstream.

**Results** (bubble cases, no `ANKStallSwitchCharOff`):

| Value    | From free stream                                                                                                                                                         | Restart of a state stuck on the floor         |
| -------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------ | --------------------------------------------- |
| 1e-4     | floor at 7–8 orders                                                                                                                                                      | —                                             |
| 1.0      | 5 of 7 converge (11.4–12.0 orders), including Re 2e5 α 6°, which cycled by ± 265 counts; Re 1e6 α 4° and Re 2e5 α 4° fail (5.7 and 5.2 orders, cd ± 11 and ± 211 counts) | not run                                       |
| 1.001e-4 | Re 1e6 α 4°: stuck at 5.9 orders after 20022 lin, γ residual flat                                                                                                        | +6.4 orders in 7915 lin, linear residual 0.05 |

The last row changes only the off-diagonal terms. On the attached cases at Mach 0.05 and 0.089
(Tu 0.03 %), K = 1 converges with unchanged cd.

**When to use it.** It is not part of the recommended set-up, because stage 3 of the stall switch
converges all seven cases and K = 1 converges five. Keep it for a case where stage 3 does not help:
K = 1 was the only setting, before stage 3 existed, that converged the hardest case (Re 2e5, α 6°).

### 3.5 `ANKCharPresCutoff`

**What it does.** A second, local cut-off of the Mach number in the low-Mach time step:
M² ≥ ε²·Δp / (ρa²), with Δp the largest pressure difference to a neighbouring cell. It acts where
the pressure varies and the velocity vanishes (stagnation point, bubble, wall cells) and leaves the
rest of the field with the default cut-off. 0 switches it off.

**Results** with ε = 1 (bubble cases):

| Use                                                   | Outcome                                                                                                        |
| ----------------------------------------------------- | -------------------------------------------------------------------------------------------------------------- |
| Restart of a state stuck on the floor (Re 1e6, α 4°)  | +6.6 orders (ρ +6.8) in 5860 lin, cd unchanged                                                                 |
| From free stream, with stages 1–2 of the stall switch | 6 of 7; Re 5e5 α 6° does **not** converge (4.1 orders, cd 133.6 instead of 111.09); +10 % lin on the other six |
| From free stream, with all three stages               | 6 of 7; stage 3 now fires in the start-up transient (1e-4 to 2e-5) instead of at the floor                     |
| From free stream, alone (`ANKStallSwitchIters=0`)     | 0 of 3: stays in segregated ANK at 4.1–4.7 orders, the coupling threshold is never reached                     |

ε = 10 was run for six iterations only (+2.7 orders on the restart); there is no result for it.

**When to use it.** Default off, and not together with `ANKStallSwitchCharOff`. Its one good use is the
restart of a state that sits on the floor when you want to keep the low-Mach time step on. It does not
replace the stall switch.

## 4. Options of the base recipe that the set-up relies on

| Option                      | Value              | What was measured                                                                                                                                                                                                                                                                                   |
| --------------------------- | ------------------ | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `ANKTransitionGlobalLambda` | `False`            | Per-cell limiting of the γ and R̅eθt updates. Turns the bubble cycles into fixed values: Re 1e6 α 4° cd 66.75 (56 ± 6 counts without), Re 5e5 α 6° 111.09, Re 2e5 α 2.7° 109.19, constant to 0.01 count. The runs then stop on the floor of 3.2 instead of cycling. No effect on the attached cases. |
| `ANKLinResMax`              | 0.9                | With the default 0.1 the CFL is halved every time a linear solve ends above 0.1. Deep in a solve that happens at CFL 1e8 (0.137): the CFL fell from 3.4e7 to 14 in 27 iterations and the run froze for 900 iterations at CFL about 10. 0.5 was also tried; 0.9 keeps the CFL at the limit.          |
| `ANKCFLLimit`               | 1e8                | Do not lower it to stabilise a bubble case: 1e4 diverged, 1e3 was much slower on earlier campaigns. Do not raise it either: 1e13 switches the low-Mach time step off (section 2.3).                                                                                                                 |
| `ANKCharTimeStepType`       | `"VLR"`            | Needed for the start-up transient at low Mach number (table in 3.2). `"Turkel"` was not tested.                                                                                                                                                                                                     |
| `ANKUnsteadyLSTol`          | 2.0                | Lets a step be accepted while the unsteady residual at most doubles. On a 3D wing-body case, 1.0 removed the residual kick-backs but not the plateau. Keep 2.0. |
| `srcDtDeactivateIters`      | 5 in 2D, 200 in 3D | Keeps the source-term time-step restriction on until that many consecutive clean second-order steps (see solver_explained.md, §3b). Restart of a stalled 3D wing state with it at 0: hundreds of cells clipped to γ = 1e-10 stay clipped; with it on they are released within 20 steps. |
| `solutionPrecision`         | `"double"`         | A single-precision volume is useless for a restart: γ residual 1.3e-5 after the restart against 1.0e-6 before.                                                                                                                                                                                      |
| `useNKSolver`               | `False`            | Second-order coupled ANK at CFL 1e8 is the final phase. NK has no pseudo-time term and stalled on these models ([recipes.md](recipes.md), section 5).                                                                                                                                               |
| `ANKMaxIter`                | 40 (default)       | The Krylov cap per step. A linear residual of 0.5–0.9 with the cap reached is normal on a 3D plateau (section 6, example D) and does not need a larger cap by itself.                                                                                                                               |

Dissipation is part of the answer at low Mach number, not only of the convergence. With the matrix
scheme the transition location and the viscous drag do not depend on the Mach number (Tu 0.03 %:
x_tr 0.33 / 0.83 and cdv 39.2 counts from Mach 0.05 to 0.2; only cdp drifts, 11.26 → 12.48 counts).
With the scalar scheme they do, and the cost grows as the Mach number falls (Tu 0.5 %, validated recipe):

|  Mach | cd [counts] |   cdp |   cdv | x_tr upper | x_tr lower |   lin |
| ----: | ----------: | ----: | ----: | ---------: | ---------: | ----: |
|   0.2 |       62.49 | 13.56 | 48.93 |      0.239 |      0.634 |  4020 |
| 0.125 |       62.19 | 14.24 | 47.95 |      0.248 |      0.654 |  5657 |
| 0.089 |       62.21 | 15.18 | 47.04 |      0.254 |      0.671 |  6618 |
|  0.05 |       62.81 | 17.77 | 45.04 |      0.265 |      0.702 | 11243 |

Use matrix dissipation at low Mach number. Raising the Mach number at fixed Reynolds number is not a
substitute with the scalar scheme.

## 5. From the log to the action

Find the row that matches what the last 50–100 iterations of the log show.

| What the log shows                                                                                                        | What it is                                                                              | Action                                                                                                                                                             |
| ------------------------------------------------------------------------------------------------------------------------- | --------------------------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| `ANK` or `CANK`, CFL at the limit, step 1.00, residual flat just above a switch threshold, cd moving in the 3rd–4th digit | A transition equation cycles and the phase switch never happens (3.1)                   | `ANKStallSwitchIters=40`                                                                                                                                           |
| `CSANK`, CFL 1e8, step 1.00, linear residual near 0.05, ρ residual wandering around a fixed level, 7–8 orders             | Floor of the low-Mach time step (3.2)                                                   | `ANKStallSwitchCharOff=True`; for a run already there, restart with `ANKCharTimeStepType="None"`                                                                   |
| cd oscillates by counts with a regular period; bubble visible in Cf                                                       | Bubble cycle of the global step limit                                                   | `ANKTransitionGlobalLambda=False`, with the stall switch and stage 3                                                                                               |
| CFL falling by a factor 2 per iteration deep in the solve, linear residual just above 0.1                                 | CFL controller reacting to an inexact linear solve                                      | `ANKLinResMax=0.9`                                                                                                                                                 |
| Total residual at 8 orders, run does not stop                                                                             | Gate not met (3.3)                                                                      | Check the per-equation columns; in 3D set `turbL2Convergence` to 0 or 1e-4; stop with `scancel --signal=USR2`                                                      |
| After "characteristic time step off": 4–6 orders, step 1.00, linear residual 0.5–0.9, CFL rising slowly                   | Plateau before the drop (3.2)                                                           | Wait. Stop only if the CFL has stopped rising and γ, R̅eθt no longer change                                                                                         |
| γ residual constant to 3–4 digits, residual flat at 4–7 orders                                                            | Cells clipped to γ = 1e-10                                                              | Check `srcDtDeactivateIters` is not 0 and that the build contains the fix of the restriction (commit 1e14f99e). `transitionGammaFloor` is not the cure (section 7) |
| Residual between 4 and 5.5 orders with a period of 12–15 iterations at any CFL, forces constant to 0.2 count              | The transition decision sits on its threshold in a few cells: mesh (example E)          | Refine the mesh along the chord in the bubble; no solver option fixed it                                                                                           |
| Steps of 0.01–0.3 throughout the coupled phases                                                                           | γ at the front limits the global step; the stall switch does not count these iterations | `ANKTransitionGlobalLambda=False`; see also [recipes.md](recipes.md), section 5                                                                                    |

Three checks that settle most doubts:

1. **Which equation?** Compare each `Res` column with its own peak. If ρ is 8 orders down and R̅eθt is 2,
   the problem is in the transition equations and the phase is too weak (3.1).
2. **Are the forces fixed?** cd constant to 0.01 count over 200 iterations with a flat residual is a
   floor (3.2). cd moving by counts is a cycle.
3. **Is a cell on a bound?** In the volume file, count cells with γ below 1e-8. None: not a clipping
   problem. Hundreds: the row on clipped cells.

## 6. Worked examples

### A. Natural transition, no bubble: NACA 0012, Mach 0.089, Tu 0.03 %, Re 2.9e6

Validated recipe: 707 iterations in segregated ANK, stopped at 4.9 orders with R̅eθt 1.6 orders below
its peak and cd between 49.6 and 50.9 counts. With the block: stage 1 fires at 1.33e-5, stage 2 at
2.29e-5, stage 3 never; 196 iterations, 4817 lin, total 10.4 orders, γ 8.2, R̅eθt 7.7; cd 50.85
(cdp 11.63, cdv 39.22).

The example script runs the same case at Mach 0.125 (validated recipe: not converged after 1342
iterations; with the block: 193 iterations, cd 50.54, cdp 11.36, cdv 39.18). Those numbers are from
the campaign runner with the same options; the command was not run as written here.

Options: the 2D matrix set with `ANKCoupledSwitchTol` 1e-5 and `ANKSecondOrdSwitchTol` 1e-6
(recipe `gr_2d_scalar` with matrix dissipation), `turbIntensityInf` 0.0003, plus the five options above.

### B. Laminar separation bubble: NACA 0012, Mach 0.089, Tu 0.03 %, Re 5e5, α 6°

Three stages of the stall switch, each one visible in the log.

1. Stages 1 and 2 fire at 8.39e-5 and 9.25e-5 and take the run to second-order coupled ANK. With
   `ANKTransitionGlobalLambda=False` cd settles at 111.09 counts and stays constant to 0.01 count.
2. Without stage 3 the run ends there: a floor at 6.9 orders (γ 6.2, R̅eθt 6.0) for as long as it is
   left running.
3. With stage 3, the switch fires after iteration 393 at 2.23e-8 (the log excerpt of 3.2). The ρ
   residual falls by 20× in the next step, and the run converges at iteration 405: total 11.5 orders,
   γ 8.3, R̅eθt 7.6, 13039 lin, cd 111.09 / 55.60 / 55.49.

### C. A run that is already stuck

Re 1e6, α 4°, stopped on the floor at 7.7 orders with its volume written in double precision. Three
restarts that work, all with unchanged cd (66.75 / 26.38 / 40.36):

| Restart with                         | Gain                         |
| ------------------------------------ | ---------------------------- |
| the block (stage 3 fires at 1.85e-8) | +6.6 orders in 10004 lin     |
| `ANKCharTimeStepType="None"`         | ρ 1.2e-5 → 3.7e-12 in 84 its |
| `ANKCharPresCutoff=1.0`              | +6.6 orders in 5860 lin      |

Set `turbL2Convergence=0` on a restart (3.3). The value is the string `"None"` (`options["ANKCharTimeStepType"] = "None"`), not Python's `None`, which
makes the run fail at start-up.

### D. 3D wing and wing-body cases

The 3D cases used recipe `gr_3d_wing_matrix` with the five options of section 1 (`turbL2Convergence=0`).
Wings converged 8–12 orders from the free stream; a wing-body case at Tu 0.1 % converged 8 orders.
Two observations:

- **The plateau.** For about 40 iterations the total residual did not move and R̅eθt went up; then the
  CFL opened by a factor of ten and R̅eθt fell three orders in about 24 iterations. The forces were
  already fixed to four digits on the plateau, which is why it is tempting to stop there.
- **Memory** with these options is that of the recipe: about 34 kB per cell plus 0.1 GB per rank.

### E. A case no option converges: a wing-body case at Tu 2 %

The residual cycles between 4.0 and 5.4 orders; cl and cd are constant to ± 0.16 count over 450
iterations. Fully turbulent SA converges on the same mesh in 74 iterations.

What was changed, one at a time, without curing it: the stall switch and stage 3; no fall-back to
first order (`ANKCoupledSwitchTol` = `ANKSecondOrdSwitchTol` = 1e3) with the low-Mach time step off
and `ANKMaxIter=80`, so that every linear solve reached 0.05; `ANKUnsteadyLSTol=1.0`.

What identifies it:
- the period is 12–15 iterations at every CFL from 1.5e3 to 1e8, so it is a cycle of the iteration and
  not of the flow;
- no cell has γ below 1e-4;
- between two states 87 minutes apart, the skin friction differs only on about 150 wall faces, at the edge
  of the turbulent region behind a lower-surface bubble.

The cause is the chordwise mesh spacing in that bubble, about 8 cells along it: the model's decision to
trigger turbulence sits on its threshold. On a wing mesh with 2.5 times finer spacing there, the same kind
of turbulent region converged to 12.6 orders. The wing-body mesh was rebuilt with the finer spacing, but the
Tu 2 % case has not been rerun on it, so the mesh explanation is supported and not proven.

## 7. Tested with existing options, and not recommended

| Setting                                                | Case                            | Outcome                                                                                                                                                                                                                                                             |
| ------------------------------------------------------ | ------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `ANKCoupledSwitchTol` = `ANKSecondOrdSwitchTol` = 1e-4 | Mach 0.089, Tu 0.03 % and 0.1 % | 4.4 and 5.2 orders (3.1)                                                                                                                                                                                                                                            |
| `ANKStallSwitchIters=10`                               | Mach 0.089, Tu 0.03 %           | 3.8 orders, wrong state (cd 41.24)                                                                                                                                                                                                                                  |
| `ANKStallSwitchIters=20`                               | Mach 0.05, Tu 0.03 %            | converges, +54 % linear iterations                                                                                                                                                                                                                                  |
| `ANKCharTimeStepType="None"` from free stream          | bubble cases                    | 2 of 6 converge (3.2)                                                                                                                                                                                                                                               |
| `ANKCFLLimit=1e13`                                     | bubble cases                    | same as the line above                                                                                                                                                                                                                                              |
| `ANKCFLLimit=1e4`                                      | bubble cases                    | diverged                                                                                                                                                                                                                                                            |
| `ANKCharPresCutoff=1.0` without the stall switch       | 3 bubble cases                  | 0 of 3 (3.5)                                                                                                                                                                                                                                                        |
| `ANKColScaleUnit=True`                                 | Mach 0.089, Tu 0.03 %           | 2.3 orders after 3.5 h                                                                                                                                                                                                                                              |
| `MFFDType="wp"` with `MFFDFunctionError=1e-12`         | Mach 0.089, Tu 0.03 %           | 3.7 orders after 3.5 h                                                                                                                                                                                                                                              |
| `ANKLinearSolveTol` 1e-3 and 1e-6 on the floor         | Re 1e6, α 4°                    | reached in 40–170 Krylov iterations, floor unchanged                                                                                                                                                                                                                |
| `transitionGammaFloor` 1e-2 and 1e-4                   | 3D wing, clipped γ cells        | No better than a control restart without it: the restart re-arms the source-term restriction, and that releases the cells. The cause was a bug in that restriction, fixed in commit 1e14f99e |
| `ANKUnsteadyLSTol=1.0`                                 | 3D wing-body                    | no kick-backs, same plateau (example E) |
| Scalar dissipation with `acousticScaleFactor` = Mach   | Mach 0.05 and 0.089, Tu 0.5 %   | converges every equation and gives Mach-independent answers (cd 62.91 / 12.07 / 50.85), but 8012 lin against 4732 for matrix                                                                                                                                        |
| Time-accurate run from a cycling state                 | Re 1e6, α 4°                    | no result: the dual-time coupled ANK never accepts a step (linear residual 1.000, CFL halved to 5e-22)                                                                                                                                                              |

## 8. Limits of this evidence

- 2D: one airfoil and one mesh (NACA 0012, 193 224 cells). 3D: one wing family and one wing-body configuration.
- GR only. The floor of 3.2 does not carry over to SA-BCM: a solve stalled at 1.3e-7 did not move in
  3000 iterations with `ANKCharTimeStepType="None"`. SA-γ was not run with these options; its recipes
  never couple, so stage 3 of the stall switch cannot fire for it.
- Matrix dissipation only, except where the scalar scheme is named.
- Crossflow off in every run of this page.
- The block was not used in an optimisation. The stall switch resets at every solve, so nothing
  prevents it, but the cost per function evaluation was not measured.
- `turbL2Convergence=1e-4` in 3D and `ANKCharPresCutoff=10` are untested values.
- One 3D wing-body case at Tu 2 % is not converged on any mesh so far (example E).
