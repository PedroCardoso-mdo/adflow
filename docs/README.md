# ADflow with laminar–turbulent transition models

This fork of [ADflow](https://github.com/mdolab/adflow) adds three transition models to the
Spalart–Allmaras (SA) RANS solver, the solver and adjoint extensions they need, and the
Tapenade-differentiated code that makes them usable in gradient-based optimisation.
With plain SA the code behaves as upstream (checked, see [verification.md](verification.md)).

> **New to this code? Read [start_here.md](start_here.md) first.** It explains the analysis chain from
> geometry to forces, and gives the order in which to read the getting-started pages:
> - how the solver works;
> - which options to use and why;
> - troubleshooting a run that does not converge;
> - the latest low-Mach work;
> - the validation in figures.
>
> The rest of this page is a summary for developers.

## The three models

| Short name     | How to select                                                      | Transport equations | Reference                                                                              | Status                                                                                                                                         |
| -------------- | ------------------------------------------------------------------ | ------------------- | -------------------------------------------------------------------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------- |
| GR             | `turbulenceModel="SA-noft2-Gamma-Retheta"`                         | 3 (ν̃, γ, R̅eθt)      | Piotrowski and Zingg, AIAA Journal, 2020 (doi:10.2514/1.J059784)                       | Validated in analysis (2D airfoils against the paper). Used in optimisation: 2D finished, 3D an unfinished attempt.                            |
| GR + crossflow | as GR, with `transitionCrossflow=True`                             | 3                   | same paper, Eqs. 15–26                                                                 | Validated on the NLF(2)-0415 infinite swept wing with matrix dissipation. Sickle wing: residual reduced 6.25 orders. Not used in optimisation. |
| SA-γ           | `turbulenceModel="SA-noft2-Gamma"`                                 | 2 (ν̃, γ)            | Menter et al. 2015 one-equation γ model, coupled to SA after Nichols 2019 and Lee 2021 | Final form: first onset form + `sgammaArtVisc`. Validated in 2D analysis; optimisation results mix settings (see validation.md)                |
| SA-BCM         | `turbulenceModel="SA"`, `useSABCM=True` (`SABCMSmooth` True/False) | 1 (ν̃), algebraic γ  | Mura and Cakmakcioglu, AIAA 2020-2714                                                  | Validated in 2D analysis. Used in optimisation; its optima must be re-analysed with GR. Earlier claims about the smooth form were withdrawn.   |

GR is the main model and the reference against which the other two are judged.

## What else the fork adds

| Area    | Addition                                                                                                                                                                                                    |
| ------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| Solver  | Coupled ANK for the transition unknowns, column scaling of the turbulence Krylov systems, block-coupled turbulence DADI, source-term time-step restriction, per-node update damping, relaxed NK line search |
| Scheme  | Run-time coefficients of the matrix-dissipation eigenvalue limiters (`epsAcoustic`, `epsShear`)                                                                                                             |
| Adjoint | Tapenade forward, reverse and fast-reverse code for both transported models and for SA-BCM; field-split preconditioner; LGMRES                                                                              |
| Output  | Transition diagnostics as volume and surface variables; a build stamp (git hash, branch, install time) printed at the top of every run                                                                      |

## Quick start

1. Build and install as upstream ADflow. Two notes are in developer.md: no OpenMP, and the Python version.
2. Take the complete option dictionary from [options_explained.md](options_explained.md) and pass it to
   `ADFLOW(options=...)` in your own script. Change only `gridFile`, `turbIntensityInf` and
   `liftIndex` for a new case.
3. Every log starts with a git banner (`| ADflow … | git <hash> (<branch>) |`), which tells which code
   ran.

Two settings matter more than any other:
- `eddyVisInfRatio` must be set per model. The ADflow default 0.009 removes the laminar region.
- `ANKCFLLimit` must be raised to 1e8.

Keep the whole dictionary: its stall switch, convergence gate and step-control options are what make
low-Mach, low-Tu and laminar-bubble cases converge. [options_explained.md](options_explained.md) explains
each option.

For developers: the validated option sets of every campaign are also collected as Python dictionaries
in `examples/transition/recipes.py`, with runnable case scripts (`run_airfoil.py`, `smoke_all.sh`).

## Pages

**Getting started** (for users):

| Page                                             | Content                                                                              |
| ------------------------------------------------ | ------------------------------------------------------------------------------------ |
| [start_here.md](start_here.md)                   | What the code is for, the analysis chain, reading order, five rules                  |
| [solver_explained.md](solver_explained.md)       | Solver phases, low-Mach time step, CFL and step, how to read the log                 |
| [options_explained.md](options_explained.md)     | The options of a 3D low-Mach run: what each does, why it is on, what fails without it |
| [troubleshooting.md](troubleshooting.md)         | Why a run is not converging: symptom in the log, cause, what to change               |
| [low_mach.md](low_mach.md)                       | Low Mach number and laminar bubbles in 2D; lessons from 3D runs; what is open        |
| [validation_overview.md](validation_overview.md) | GR with matrix dissipation against the paper and the experiments, in figures         |

**Reference** (for developers):

| Page                                           | Content                                                                                      |
| ---------------------------------------------- | -------------------------------------------------------------------------------------------- |
| [models.md](models.md)                         | Equations implemented, constants, boundary and free-stream conditions, model options, limits |
| [options.md](options.md)                       | Every option added over upstream: default, meaning, which model reads it                     |
| [recipes.md](recipes.md)                       | Validated solver settings per model and case type, and what fails without them               |
| [solver_tuning.md](solver_tuning.md)           | How to tune a solve that the recipes do not converge: low Mach, low Tu, laminar bubbles, 3D  |
| [validation.md](validation.md)                 | What was computed, against what, with the numbers and a status label per case                |
| [verification.md](verification.md)             | Derivative checks, comparison with upstream, smoke tests, and the state of each check        |
| [developer.md](developer.md)                   | Code map, non-dimensionalisation, AD wiring and Tapenade, differences from upstream, build   |
| [tried_and_rejected.md](tried_and_rejected.md) | Ideas and options that were tested and dropped, with the evidence                            |

Other material in the repository: `examples/transition/README.md` (runnable examples),
`showcase/_manifest_2d.md` and `showcase/_manifest_3d.md` (inventories of every campaign with file-level
provenance), `tests/reg_tests/README_transition.md` (derivative test suite), `doc/` (upstream ADflow documentation).

## Conventions used in these pages

- cd in drag counts (1 count = 1e-4), with the pressure / viscous split (cdp / cdv) where it was recorded.
- "Residual reduced N orders" refers to the total residual relative to the free-stream state.
- Campaign names (`12_paper_conditions`, `24_minmodel_2d`, …) are the folder names used in the two manifests.
  Cluster job numbers appear only as provenance.
- ANK = approximate Newton–Krylov with segregated turbulence. CANK = flow and turbulence in one Krylov system
  (below `ANKCoupledSwitchTol`). CSANK = coupled, with the second-order matrix-free Jacobian (below
  `ANKSecondOrdSwitchTol`). NK = Newton–Krylov (below `NKSwitchTol`). All switch levels are relative to the
  free-stream residual.
- Status labels: **validated** (compared with a reference and converged), **converged N orders** (no
  reference comparison, or target missed), **provisional** (will be redone), **attempt** (unfinished).
