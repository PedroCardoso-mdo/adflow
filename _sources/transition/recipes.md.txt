# Validated solver recipes

Which solver settings converged which case of the earlier campaigns, to what level, and what happens
without them. For a new case start from the recommended option set of
[solver_and_options.md](solver_and_options.md) (recipe `gr_3d_wing_matrix` below); this page is the record.
The option dictionaries themselves are in `examples/transition/recipes.py` (`RECIPES[...]`, one comment
per recipe naming the run that proved it); this page uses the same recipe names and does not repeat every
key. Numbers come from `showcase/_manifest_2d.md` and `showcase/_manifest_3d.md`.

Stages: ANK (segregated turbulence, DADI) → CANK below `ANKCoupledSwitchTol` → CSANK below
`ANKSecondOrdSwitchTol` → NK below `NKSwitchTol`. Levels are relative to the free-stream residual.
The standing target is `L2Convergence=1e-8`.

## 1. Settings shared by the GR and SA-γ recipes

`eddyVisInfRatio`, `ANKCFLLimit`, the line-search tolerances, `ANKCharTimeStepType`, `solutionPrecision`, the
source-term restriction and the low-Mach options are explained in [solver_and_options.md](solver_and_options.md).
The remaining shared settings:

| Setting                                         | Value                                    | ADflow default  | What goes wrong without it                                                                                                                                 | Evidence (campaign)                    |
| ----------------------------------------------- | ---------------------------------------- | --------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------- | -------------------------------------- |
| `ANKADPC`, `NKADPC`                             | `True`                                   | `False`         | With the finite-difference preconditioner the Newton phases return linear residuals near 0.99.                                                             | `03_convergence_strategy`              |
| `MGCycle`                                       | `"sg"`                                   | —               | Multigrid is not supported for the transition models.                                                                                                      | —                                      |
| `transitionFirstOrderUpwind`, `TurbDADICoupled` | `True`, `"full"` (defaults)              | fork options    | Never switched off in a validated run.                                                                                                                     | —                                      |
| `turbResScale`                                  | GR `[1e4, 0.1, 1e-4]`, SA-γ `[1e4, 0.1]` | set by pyADflow | —                                                                                                                                                          | —                                      |
| `useNKSolver`                                   | `False` in 2D                            | `False`         | NK engaged at 1e-5 … 1e-6 pins at step 0.00 or grinds at a fixed step and stops near 6 orders; in one optimisation 96 of 99 solves were flagged as failed. | `08_optimization/2d`, `24_minmodel_2d` |

## 2. Dissipation

| Scheme (key in `recipes.DISSIPATION`) | Values                                                                                                   | Used for                                                     | What goes wrong otherwise                                                                                                                                                                                                |
| ------------------------------------- | -------------------------------------------------------------------------------------------------------- | ------------------------------------------------------------ | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| `scalar`                              | scalar JST, `vis2` 0.25, `vis4` 0.01, `acousticScaleFactor` 1.0                                          | 2D runs of campaign `24_minmodel_2d`                         | `acousticScaleFactor` = Mach: about 3× more cycles and GR limit cycles on S809. `vis4` halved again: limit cycle.                                                                                                        |
| `matrix`                              | matrix dissipation, `vis4` 0.04, `epsShear` 0.0, `epsAcoustic` 0.25 (the coefficients of the P&Z solver) | paper comparison, every crossflow case                       | With `epsShear` at its default 0.025: flat plate lands on an early-transition branch (x_tr 0.50–0.57 instead of about 1.0); SA-BCM gives about twice the transitional drag. Scalar dissipation shows no crossflow front. |
| `scalar_default`                      | scalar JST, `vis4` 0.0156                                                                                | an earlier 3D wing study, SA-BCM article (reproduction only) | —                                                                                                                                                                                                                        |

`epsShear` is the limiter of the convective eigenvalue; inside a boundary layer it sets the dissipation
of the shear wave, which is why the transition location responds to it.

## 3. Recipes per model and case type

| Recipe (`recipes.py`)            | Case type                           | Ladder and distinctive settings                                                                                                                  | Validated by                                                                                                  | Level reached                                                                                             | Without it                                                                                                                     |
| -------------------------------- | ----------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------ | ------------------------------------------------------------------------------------------------------------- | --------------------------------------------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------ |
| `gr_2d_scalar`                   | GR, 2D, scalar                      | CANK 1e-5 → CSANK 1e-6, no NK                                                                                                                    | NACA 0012 mesh study, 6 levels (jobs 1962375–79); optimisation with 126 of 126 solves converged (job 1927080) | 8 orders; 230–350 iterations per solve                                                                    | —                                                                                                                              |
| `gr_2d_scalar_polar`             | GR, 2D polars, scalar               | CANK 1e-2 → CSANK 1e-5, no NK                                                                                                                    | NLF(1)-0416 13/13 and S809 10/10 points (jobs 1961834–39)                                                     | 8 orders; 570–900 s per point on 32 ranks                                                                 | S809 α 1° and 2° needed `ANKSecondOrdSwitchTol=1e-4`.                                                                          |
| `gr_2d_matrix`                   | GR, 2D, matrix                      | CANK 1e-2 → CSANK 1e-4, no NK                                                                                                                    | 21 points (jobs 1827893, 1828015); 23 points (jobs 2201434, 2201491)                                          | 8 orders (one point at 1.03e-8)                                                                           | With CANK 1e-5 / CSANK 1e-6 the second-order stage never starts and S809 stalls near 2e-5.                                     |
| `gr_2d_matrix_opt`               | GR, 2D, matrix, optimisation solves | CSANK 1e-4 before coupling at 1e-5, `ANKMaxIter` 80, no NK                                                                                       | jobs 2219449, 2219697                                                                                         | 8 orders; cd 47.34 counts on the test shape                                                               | With `ANKSecondOrdSwitchTol=1e-6` the solve stalls at 1–2e-5 on laminar-bubble shapes (jobs 2215275, 2217571).                 |
| `gr_3d_crossflow_swept`          | GR, crossflow, infinite swept wing  | CANK 1e-2 → CSANK 1e-5 → NK 1e-6; `NKSubspaceSize` 400, `NKViscPC`, `NKUseEW=False`, `NKLinearSolveTol` 0.01                                     | 7 Reynolds numbers (job 1826778)                                                                              | 8 orders in 495–634 iterations; 36–72 min on 9 ranks                                                      | Default ladder with matrix dissipation: NK stalls at 4–5.5 orders (job 1818254).                                               |
| `gr_3d_crossflow_sickle`         | GR, crossflow, 3D wing              | CANK 1e-3 → CSANK 1e-6, no NK; `ANKTransitionGlobalLambda=False` (per-node damping); `ANKCFLMinCap` 1e3                                          | sickle wing, authors' grid, run v14                                                                           | 6.25 orders (target 8 not reached); 17.7 h on 64 ranks                                                    | CANK from 5e-4 diverged; the swept-wing recipe with NK stopped at 5.1 orders; either added option alone left the step at 0.01. |
| `gr_3d_wing_nk`                  | GR, 3D wing, no crossflow           | CANK 1e-4 → CSANK 3e-5 → NK 1e-6, then restart with `useNKSolver=False`; ILU fill 2 for both preconditioners                                     | 3D wing mesh family (jobs 1810888–92, 1810916–25)                                                             | 8 orders on 0.46–3.67 M cells; 7.61 on 7.42 M cells                                                       | Without the no-NK restart NK stays at step 0.00 near 1e-6. ILU(3) is worse than ILU(2) and runs out of memory.                 |
| `gr_3d_wing_matrix`              | GR, 3D wing, matrix, low Mach       | CANK 1e-2 → CSANK 1e-4, no NK, `srcDtDeactivateIters` 200; with the rest of the recommended set ([solver_and_options.md](solver_and_options.md)) | 3D wing and wing-body cases at low Mach number                                                                | wings 8–12 orders, wing-body 8 orders, from free stream ([solver_tuning.md](solver_tuning.md), example D) | —                                                                                                                              |
| `gr_3d_wing_opt`                 | GR, 3D optimisation                 | CANK 1e-2 → CSANK 1e-3, no NK, `L2Convergence` 1e-7; adjoint 1e-3 with additive Schwarz + GMRES                                                  | 3D wing optimisation attempt (jobs 1844851, 1931137, 1939946)                                                 | 7 orders per solve; optimisation unfinished                                                               | Field split did not fit 4 nodes on this 13.7 M-cell mesh (4 out-of-memory jobs).                                               |
| `sgamma_2d`                      | SA-γ, 2D                            | second order at 1e-2, never coupled (`ANKCoupledSwitchTol` 1e-20), no NK; adjoint additive Schwarz + GMRES                                       | NACA 0012 mesh study (6/6); polars (jobs 1961969–74)                                                          | 8 orders on 16–17 of 23 polar points, 3.2–6 on the others                                                 | Coupling at the GR level pinned the step (job 1942269).                                                                        |
| `sgamma_2d_tuned`                | SA-γ, 2D                            | couple at 1e-5, second order at 1e-4, `outerPreconIts` 3                                                                                         | NACA 0012 at Tu 0.3 %, cl 0.5 (jobs 2197279, 2199671)                                                         | 8 orders; wall time −44 %                                                                                 | One case only; run with `sgammaArtVisc` 10.                                                                                    |
| `bcm_2d` (= `sa_2d`)             | SA-BCM and SA, 2D                   | ANK with `ANKADPC`, second order at 1e-3, no NK, `nSubiterTurb` 3, residual-only monitor                                                         | mesh study, polars 23/23 (jobs 1961957–62, 2168686, 2201620/28)                                               | 8 orders (one point at 7.5)                                                                               | NK with a fixed step: wrong state, cd 86 instead of 65.8 counts. Coupled ANK: NaN on NLF(1)-0416 (older code).                 |
| `bcm_2d_tuned` (= `sa_2d_tuned`) | SA-BCM and SA, 2D                   | `bcm_2d` + VLR time step, line-search tolerances 2.0 / 0.8, `ANKCFLLimit` 1e8, second order at 1e-4                                              | job 2198926; all matrix optimisations of SA-BCM and SA                                                        | 8 orders; wall time −24 %                                                                                 | —                                                                                                                              |
| `bcm_3d_wing`                    | SA-BCM, 3D wing                     | ANK from `ANKCFL0` 1, second order at 1e-3, `L2Convergence` 1e-6 (NK switch 1e-7 is never reached)                                               | SA-BCM article wing (jobs 1904652, 1904793)                                                                   | 6 orders; 163 iterations, 312 s on 64 ranks                                                               | Neither SA-BCM form converged with a Newton recipe on this mesh (see [validation.md](validation.md)).                          |
| `sa_3d_wing`                     | SA, 3D wing                         | as `bcm_3d_wing`, `ANKCFLLimit` 3e5                                                                                                              | article baseline                                                                                              | —                                                                                                         | —                                                                                                                              |

Wall time of the three models with their tuned recipes on one case (NACA 0012, α 4.52°, Tu 0.3 %,
193 224 cells, 8 ranks, 8 orders; campaign `24_minmodel_2d`, 24-I):

| Model                          | Wall time [s] | Nonlinear iterations |     cl | cd [counts] |   cdp |   cdv |
| ------------------------------ | ------------: | -------------------: | -----: | ----------: | ----: | ----: |
| GR                             |          1858 |                  284 | 0.5000 |       65.06 | 21.21 | 43.85 |
| SA-γ (with `sgammaArtVisc` 10) |          1596 |                  262 | 0.5015 |       68.83 | 21.46 | 47.37 |
| SA-BCM (original)              |          1845 |                  247 | 0.5035 |       65.76 | 20.72 | 45.04 |
| SA                             |          1709 |                  242 | 0.5061 |      102.02 | 27.85 | 74.17 |

## 4. Optimisation

| Setting                       | Value                                                                                              | Reason / what goes wrong otherwise                                                                                                                                      |
| ----------------------------- | -------------------------------------------------------------------------------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `L2Convergence`               | 1e-8 (2D)                                                                                          | At 5e-8 cd repeats only to about 7e-7 and SLSQP wandered in noise from iteration 100 to 155 (`08_optimization`, job 1801548).                                           |
| `adjointL2Convergence`        | 1e-9 scalar, 1e-8 matrix (2D); 1e-3 on the 3D attempt                                              | The 3D value was read from an adjoint-history study on that mesh; it is not a general recommendation.                                                                   |
| Adjoint solver, GR            | field split + LGMRES, subspace 400, `ILUFill` 3, `ASMOverlap` 3 (the pyADflow defaults)            | Additive Schwarz is 29 % slower in 2D and 5.0–5.7× slower on a 1.48 M-cell wing. Field split stagnates with a subspace of 200 or less and needs about 50 % more memory. |
| Adjoint solver, SA-γ          | additive Schwarz + GMRES, `outerPreconIts` 3                                                       | Field split needed 7–10× the GR iteration count for this model. With 3 instead of 10 outer iterations the cd adjoint went from 457 s to 209 s.                          |
| Adjoint solver, SA-BCM and SA | additive Schwarz + GMRES, subspace 400, `ILUFill` 3, `ASMOverlap` 3                                | Field split does not help without transported transition variables.                                                                                                     |
| Failed solves                 | check the `fail` flag in the history; the example scripts reject diverged solves (`--divergedTol`) | SLSQP ignored the flag: a diverged solve with cd −139 counts was accepted as an iterate (job 1962682).                                                                  |
| `ANKMaxIter`                  | 80 (GR)                                                                                            | −7 to −8 % wall time.                                                                                                                                                   |
| Stopping                      | stall rule: less than 0.1 count over 10 major iterations                                           | The single-point optimisations of campaign `24_minmodel_2d` all reached the 48 h limit before the SLSQP criterion.                                                      |

Adjoint cost on the same NACA 0012 case (16 ranks, adjoint residual reduced 9 orders):

| Model             | Primal [s] | Adjoint cl [s] | Adjoint cd [s] | Krylov iterations (cl / cd) |
| ----------------- | ---------: | -------------: | -------------: | --------------------------: |
| SA                |        711 |             89 |             87 |                   319 / 313 |
| SA-BCM (original) |        788 |            184 |            170 |                   657 / 610 |
| GR                |        755 |            584 |            499 |                 2074 / 1800 |
| SA-γ              |        632 |           1017 |           1057 |                   571 / 594 |

## 5. Reading a run that does not converge

See [troubleshooting.md](troubleshooting.md), which also lists the crossflow, NK and memory cases.

## 6. Relation to the solver of the paper

| Aspect           | Piotrowski and Zingg (Newton–Krylov–Schur)                    | This code                                                                                                                                          |
| ---------------- | ------------------------------------------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------- |
| Globalisation    | fully coupled approximate Newton from the first iteration     | segregated ANK, then coupled ANK at `ANKCoupledSwitchTol`                                                                                          |
| Final phase      | inexact Newton                                                | CSANK (second-order Jacobian with a pseudo-time term); NK is the limit of that with no time term                                                   |
| Preconditioner   | approximate Schur                                             | ILU / additive Schwarz, assembled by AD (`ANKADPC`, `NKADPC`)                                                                                      |
| Step control     | per-node damping of γ and R̅eθt (Algorithm 2) and backtracking | global step from the physicality check and line search; per-node damping in DADI and NK, and in coupled ANK with `ANKTransitionGlobalLambda=False` |
| Source stiffness | time-step restriction (Eq. 59), released after clean steps    | same (`transitionSrcDtRestrict`, `srcDtDeactivateIters`); additive on the diagonal in DADI, maximum form in the Krylov paths                       |
| Scaling          | row and column scaling (Eq. 58)                               | `turbResScale` rows and matching column scaling of the Krylov systems                                                                              |

Iteration counts are therefore not comparable one to one with the paper; compare wall time.
On the 2D validation cases the runs took 287–1813 s (NLF(1)-0416) and 354–956 s (S809) on 7–32 ranks
(campaign `12_paper_conditions`).

## 7. Where the sources disagree

| Item                               | Source A                                                     | Source B                                                                                          | Used in `recipes.py`                          |
| ---------------------------------- | ------------------------------------------------------------ | ------------------------------------------------------------------------------------------------- | --------------------------------------------- |
| Sickle-wing ladder                 | earlier internal notes: CANK 1e-2 → CSANK 1e-4               | job script of the only finished run: CANK 1e-3 → CSANK 1e-6, per-node damping, `ANKCFLMinCap` 1e3 | the job script                                |
| Matrix coefficients                | campaign notes: V_l = V_n = 0                                | job scripts: `epsShear` 0, `epsAcoustic` 0.25                                                     | 0 and 0.25                                    |
| Final matrix series of campaign 12 | a later note: scalar `vis4` 0.01, ν̃_∞ 1.5e-3                 | job scripts: matrix `vis4` 0.04, ν̃_∞ 5e-7                                                         | the job scripts                               |
| GR scalar polar ladder             | campaign recipe file: CANK 1e-5 (as the optimisation recipe) | stored options of the runs: CANK 1e-2 → CSANK 1e-5                                                | the stored options                            |
| 3D optimisation ladder             | script defaults 1e-4 / 3e-5 (first job)                      | option dump of the later jobs: 1e-2 / 1e-3                                                        | 1e-2 / 1e-3                                   |
| SA-γ ν̃_∞                           | set-up file: 1e-7                                            | polars shown in the figures: 2.79e-7                                                              | 1e-7 by default; `--nuinf 2.79e-7` for polars |
| Swept-wing Reynolds length         | campaign notes: √2                                           | final job: 1.0 (chord normal to the leading edge)                                                 | 1.0                                           |
| GR ν̃_∞ on the paper cases          | 2.79e-7 (χ_∞ = 0.1 of the paper)                             | 5e-7 in the first matrix series and on the sickle wing                                            | 2.79e-7; the difference was not reconciled    |
| SA-BCM NK recommendation           | `doc/options.yaml` (`useSABCM`): late NK switch at 5e-8      | 2D campaigns: NK gives a wrong state or stalls; ANK only                                          | ANK only                                      |
| Tuned SA-γ and SA-BCM recipes      | not in the campaign recipe file                              | passed as overrides in the job scripts                                                            | included as `*_tuned`                         |

## 8. Running on a cluster

`examples/transition/job_template.sh` is the Slurm template (one node, one `srun` per case, each with its
own `timeout`). Points that matter for these models: one MPI rank per core and `OMP_NUM_THREADS=1`;
ADflow traps SIGUSR2, writes the solution and leaves the solve, so stop a job with
`scancel --signal=USR2 <jobid>` to keep the flow state; never set `writeSolutionEachIter=True`;
keep the ADflow banner line of each log (it identifies the build).
