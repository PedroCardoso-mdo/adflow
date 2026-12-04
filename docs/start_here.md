# Start here

This page is for an engineer who has to run this code without having been part of its development. Read the
pages in the order of the table below. After the first four you should be able to set up a case, run it,
tell from the log whether it converged, and fix it if it did not.

## What this code is, and why it exists

ADflow is a compressible RANS solver with a discrete adjoint, used for aerodynamic shape optimisation. Its
turbulence model, Spalart–Allmaras (SA), assumes the boundary layer is **turbulent everywhere**.

That is wrong for small aircraft. At their Reynolds numbers (a few 10⁵ to a few 10⁶) a large part of the
wing is laminar, and laminar skin friction is several times lower than turbulent. On the S809 airfoil at
Re 2e6 and α 0°, fully turbulent SA gives cd 116 counts, against 64 with transition, close to the
measured drag. That difference is larger than any design change you would be trying to measure.

This branch adds **transition models** to SA: extra equations that decide where the boundary layer is
laminar and where it becomes turbulent. The main one is **GR** (Piotrowski & Zingg 2020), selected with
`turbulenceModel="SA-noft2-Gamma-Retheta"`. It carries two more transported quantities:
- the intermittency γ (0 = laminar, 1 = turbulent);
- a transition Reynolds number R̅eθt that carries the memory of the pressure gradient upstream.

The price is a harder solve. The extra equations are stiff. At low Mach number (small aircraft fly at Mach 0.05–0.1),
with low free-stream turbulence and laminar separation bubbles, the standard solver settings stall. Most of
the solver options documented here exist to get those cases to converge.

## The analysis chain

![The analysis chain from geometry to forces](figures/analysis_chain.png)

This documentation explains what happens inside step 4 and how to act at step 5. The mesh generation
(steps 1–3) is done with pyHyp and is not covered here.

## Read in this order

| Order | Page                                           | You will learn                                                                          |
| ----: | ---------------------------------------------- | --------------------------------------------------------------------------------------- |
|     1 | [solver_explained.md](solver_explained.md)     | What the solver does in each phase, and how to read the convergence log                 |
|     2 | [options_explained.md](options_explained.md)   | Which options to set, what each one does, why it is on, what goes wrong without it      |
|     3 | [troubleshooting.md](troubleshooting.md)       | Why a run is not converging, from what the log shows, and what to change                |
|     4 | [low_mach.md](low_mach.md)                     | The latest work: low Mach number, laminar bubbles, lessons from 3D runs                 |
|     5 | [validation_overview.md](validation_overview.md) | Evidence that the model is right: comparison with the paper and with experiments     |

The other pages are reference material, written for the developers: every option
([options.md](options.md)), the equations ([models.md](models.md)), the validated recipes per case
([recipes.md](recipes.md)), the full solver study with all numbers ([solver_tuning.md](solver_tuning.md)),
and the code ([developer.md](developer.md)).

## Five rules that prevent most failed runs

1. **Start from the option dictionary in [options_explained.md](options_explained.md), never from an empty one.** The ADflow defaults are tuned for
   transonic, fully turbulent flow. Two of them destroy a transition run:
   - `eddyVisInfRatio` (0.009) wipes out the laminar region;
   - `ANKCFLLimit` (1e5) stalls the solver.
2. **Matrix dissipation at low Mach number.** With the scalar scheme the drag and transition location drift
   with Mach number. With the matrix scheme they do not ([low_mach.md](low_mach.md)).
3. **Keep the whole option set, including group 5** (stall switch, convergence gate, step control). Those
   five options are what makes low-Mach, low-Tu and laminar-bubble cases converge, and they do not change
   the converged answer.
4. **Check every log for the git banner on top** (`| ADflow … | git <hash> (<branch>) |`). It tells which
   code produced the result. A run without it cannot be traced.
5. **Write the volume solution in double precision** (`solutionPrecision="double"`, in every recipe). A
   restart is the cheapest cure for most stalled runs, and a single-precision file cannot be used for it.

## Words used in these pages

| Word              | Meaning                                                                                                   |
| ----------------- | --------------------------------------------------------------------------------------------------------- |
| orders            | how far the residual has dropped from the free-stream state: 8 orders = 1e-8 of the initial value         |
| counts            | drag unit, 1 count = 0.0001 in cd                                                                         |
| cdp / cdv         | pressure and viscous (friction) parts of cd                                                               |
| Tu                | free-stream turbulence intensity in %; lower Tu = longer laminar run = harder to converge                 |
| laminar bubble    | the laminar layer separates, becomes turbulent in the separated region and reattaches; hardest case      |
| ANK / CANK / CSANK | the three solver phases ([solver_explained.md](solver_explained.md))                                     |
| CFL               | size of the pseudo-time step; it grows as the solve converges, up to `ANKCFLLimit`                        |
| recipe            | a validated set of options; the complete one for a 3D wing is written out in [options_explained.md](options_explained.md) |
