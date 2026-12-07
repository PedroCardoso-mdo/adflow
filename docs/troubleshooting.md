# Troubleshooting: why is my run not converging?

Work through this page from the top. Each problem is described by what the log shows, the cause, and
what to change. Change **one** thing at a time, and restart from the last saved volume
(`restartFile`, double precision) rather than from the free stream: a restart costs minutes, a cold start
hours.

Before anything else, make sure the run can be diagnosed:
- `monitorVariables` must contain `resturb` and `totalr`. Without the per-equation `Res` columns, none of
  the diagnoses below can be made.
- Look at the **last 50–100 iterations**, not the last line.
- [solver_and_options.md](solver_and_options.md) explains the log columns.

![Decision tree](figures/troubleshooting_tree.png)

## 0. Is it actually not converged?

Three situations look like failures and are not.

| What you see | What it is | What to do |
| --- | --- | --- |
| After `ANK stall switch: ... -> characteristic time step off`, the residual sits at 4–6 orders for 100+ iterations; steps 1.00, CFL rising slowly | The plateau before the final drop. A 3D wing waited 165 iterations there, then gained 7 orders in 140 | **Wait.** Stop only when the CFL has stopped rising **and** γ, R̅eθt no longer change |
| Total residual at 8 orders, run continues | `turbL2Convergence` gate not met yet: a transition equation is still above its own target | 2D: let it run. 3D: use `turbL2Convergence=0`; stop with `scancel --signal=USR2` (the solution is saved) |
| Early `CANK` with `bind=gamma`, Step < 1 | Normal start of the coupled phase: γ near the front limits the step | Wait; it releases by itself |

## 1. The run diverges or crashes in the first iterations

| What you see | Cause | What to do |
| --- | --- | --- |
| NaN, negative density or pressure in the first 10–50 iterations | Mesh: negative or nearly flat cells, or first-cell y⁺ far above 1 | Check the mesh (pyHyp log: minimum quality; `cgns_utils` negative volumes). y⁺ must be below 1 for transition |
| Fully turbulent result (Cf high everywhere, γ = 1 everywhere) | `eddyVisInfRatio` at the ADflow default (9e-3) | Set it as in the option set (2.79e-7 for GR) |
| Diverges in the first iterations, while the CFL grows | Start-up CFL too large for the mesh | Check that `ANKCFLLimit` is 1e8 (option set). Then lower the start-up CFL `ANKCFL0` (default 5), for example to 1 |
| Crash at start-up with an option error on `ANKCharTimeStepType` | Python's `None` was passed instead of the string `"None"` | Write `options["ANKCharTimeStepType"] = "None"` |

## 2. The residual stalls

Find the row that matches. Phases (`ANK`, `CANK`, `CSANK`) are the `Iter Type` column.

| What the log shows | Cause | What to change |
| --- | --- | --- |
| `ANK` or `CANK`, CFL at the limit, Step 1.00, residual flat **just above** a switch level (1e-5, 2e-6…), cd moving in the 3rd–4th digit | A transition equation cycles; the next phase never starts because its threshold is never reached | `ANKStallSwitchIters=40` (in the recommended set) |
| `CSANK`, CFL 1e8, Step 1.00, Lin Res ~0.05, ρ residual wandering at 7–8 orders, cd fixed to 0.01 count | Floor caused by the low-Mach time step in cells with no velocity (laminar bubble) | `ANKStallSwitchCharOff=True`. For a run already there: restart with `ANKCharTimeStepType="None"` (+6.6 orders, cd unchanged) |
| cd oscillates by counts with a regular period; bubble visible in Cf | The global step limit makes the bubble cycle | `ANKTransitionGlobalLambda=False` |
| CFL halving every iteration deep in the solve, Lin Res just above 0.1 | CFL controller reacting to inexact linear solves | `ANKLinResMax=0.9` |
| Steps 0.01–0.3 for many iterations in the coupled phases | γ at the transition front limits the global step | `ANKTransitionGlobalLambda=False` |
| γ residual constant to 3–4 digits, total residual flat at 4–7 orders | Cells clipped at γ = 1e-10 | `srcDtDeactivateIters` must not be 0 (200 in 3D); the build must contain commit 4379375d (see the git banner) |
| Residual between 4 and 5.5 orders with a period of 12–15 iterations **at every CFL**; forces constant to 0.2 count | The transition decision sits on its threshold in a few cells: the mesh is too coarse along the chord in a bubble | No solver option fixes it. Refine the mesh along the chord in the bubble: about 8 cells along a bubble cycled, 2.5 times finer converged. See [low_mach.md](low_mach.md), §2 |

### Other cases: CFL ceiling, NK, crossflow, large 3D meshes

| What the log shows | Cause | What to change |
| --- | --- | --- |
| CFL equal to `ANKCFLLimit`, Step 1.00, healthy Lin Res, no progress | The CFL ceiling is saturated | Raise `ANKCFLLimit` to 1e8. A tighter linear tolerance does not help |
| NK at step 0.00, residual creeping in the 12th digit | NK engaged too early | Restart with `useNKSolver=False`; on a 3D wing this closed the last order in 2–27 iterations |
| Residual flat near 1–2e-5 on a shape with a laminar bubble (GR, matrix) | Second order starts too late | `ANKSecondOrdSwitchTol=1e-4` |
| Flat plateau for hours on a crossflow case, Step 1.00, Lin Res about 0.05 | The crossflow front still settling: the sickle wing sat at 4.8 orders for about 15 h, then dropped 20× in 80 iterations | Check that γ and R̅eθt still change before stopping |
| Limit cycle near 1e-5, a few cells with γ at its lower bound | Seen on S809 α 7° with matrix dissipation before the coupled-ANK bound fix (included) | If it persists, the flow may have no steady solution (low Tu, laminar bubble) |
| CSANK oscillates after about 3.5e-8 on a large 3D mesh | A small adjustment of the front kicks the residual | Accept the level (forces are fixed there) |
| Out of memory in the coupled phase | Memory is set by the preconditioner fill, not by the Krylov subspace | Estimate 34 kB per cell plus 0.1 GB per rank; add nodes rather than cutting the fill |

## 3. Three checks that settle most doubts

1. **Which equation is the problem?** Compare each `Res` column with its own largest value. ρ 8 orders
   down and R̅eθt 2: the transition equations are the problem, and the phase is too weak (row 1 of
   section 2).
2. **Are the forces fixed?**
   - cd constant to 0.01 count over 200 iterations with a flat residual is a floor (row 2).
   - cd moving by counts is a cycle (row 3, or the mesh row).
3. **Is a cell on a bound?** Open the volume file and count the cells with intermittency below 1e-8.
   None: not a clipping problem. Hundreds: the clipped-cells row.

## 4. When the forces are good enough before the residual is

On large 3D runs the forces often stop changing (6 digits) while the residual is still at 5–7 orders.
On one wing-body case:
- the residual never passed 5.5 orders;
- cl and cd changed only in the 4th digit over the last 450 iterations.

Such a result can be used, with two conditions:
- **say so** when you report it;
- **check the forces over the last few hundred iterations**, not over the last ten.

It cannot be used for an adjoint gradient: the adjoint needs at least 6 orders of the primal.

## 5. Stopping a run

Never kill an ADflow job outright: the flow state is lost. Send `SIGUSR2` instead:
- `scancel --signal=USR2 <jobid>` on Slurm;
- `kill -USR2` on the MPI processes.

ADflow then writes the volume and surface solution and returns, and the script still writes its
results. Use the volume to restart.

## 6. Restarting a stalled run

Restart from the last volume file, which must be in double precision:

```python
options["restartFile"] = "output/case_000_vol.cgns"
options["turbL2Convergence"] = 0          # the gate is relative to the peak of THIS solve
# for a run that stalled late, optionally:
options["ANKCoupledSwitchTol"] = 1e3      # start directly in the coupled second-order phase
options["ANKSecondOrdSwitchTol"] = 1e3
options["ANKCharTimeStepType"] = "None"   # VLR off: the cure for the floor of a bubble state
options["ANKMaxIter"] = 80                # more linear iterations per step (default 40)
```

These do not cure a mesh problem ([low_mach.md](low_mach.md), §2).

## 7. Where the evidence is

Every row above comes from runs. Numbers, logs and the options that were tried and did not work are in
[solver_tuning.md](solver_tuning.md) (sections 3, 4, 6 and 7) and [tried_and_rejected.md](tried_and_rejected.md).
