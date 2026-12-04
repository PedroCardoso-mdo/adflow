# Results: low Mach number and laminar bubbles

This page holds the results only. The options are explained in [solver_and_options.md](solver_and_options.md)
and the solver in [solver_and_options.md](solver_and_options.md).

The recommended option set was built on the cases below. They are compared with the option set used before,
which had been validated at Mach 0.1 and above. The five options that differ are `ANKStallSwitchIters`,
`ANKStallSwitchCharOff`, `turbL2Convergence`, `ANKTransitionGlobalLambda` and `ANKLinResMax`. Every number
comes from a run; the complete study is in [solver_tuning.md](solver_tuning.md).

## 1. 2D: NACA 0012, Mach 0.05–0.2, Tu 0.03–0.5 %

The test set covers two families of case:
- **16 attached-flow cases:** 4 Mach numbers × 4 Tu values, Re 2.9e6;
- **7 laminar-bubble cases:** Mach 0.089, Tu 0.03 %, Re 2e5–1e6, α 2.7–6°.

All use one mesh (193 224 cells), GR, and matrix dissipation.

| Case set                   | Previous option set                           | Recommended option set                 |
| -------------------------- | --------------------------------------------- | -------------------------------------- |
| Attached, Tu ≥ 0.1 %       | converges                                     | converges, same cd to 0.01 count       |
| Attached, Tu 0.03 %        | 3 of 4 stall at 4.6–4.9 orders                | 4 of 4 converge, 10–11 orders          |
| Laminar bubble             | 0 of 7: cd cycles or stops at 7–8 orders      | 7 of 7 converge, 11–12 orders          |

Nonlinear iterations, previous → recommended option set ("n.c." = not converged):

| Mach  | Tu 0.5 %  | Tu 0.1 %   | Tu 0.03 %         |
| ----- | --------- | ---------- | ----------------- |
| 0.05  | 140 → 184 | 1129 → 202 | n.c. (1381) → 229 |
| 0.089 | 119 → 134 | 482 → 166  | n.c. (707) → 196  |
| 0.125 | 109 → 119 | 191 → 162  | n.c. (1342) → 193 |
| 0.2   | 111 → 117 | 116 → 150  | 294 → 162         |

At Tu 0.5 % the recommended set costs 10–40 extra iterations. That is the price of converging every transition
equation, not only the total residual (9–11 orders instead of 8).

![Residual and drag history, attached flow and laminar bubble](figures/lowmach_convergence.png)

The bubble cases: Cp and Cf of the converged solutions. A laminar separation bubble shows as a plateau
in Cp followed by a sharp recovery, and as negative Cf followed by the turbulent rise.

![Cp and Cf of the laminar-bubble cases](figures/lowmach_bubble_cp_cf.png)

**Why matrix and not scalar dissipation**, NACA 0012 at Tu 0.5 %:

| Scheme | From Mach 0.2 to Mach 0.05                                    |
| ------ | ------------------------------------------------------------- |
| scalar | cdp 13.6 → 17.8 counts, upper x_tr 0.239 → 0.265 c, cost ×2.8 |
| matrix | x_tr and cdv unchanged (Tu 0.03 %), cdp 11.3 → 12.5 counts    |

Raising the Mach number while keeping Re does not cure the scalar scheme.

## 2. What the 3D runs taught

The recommended option set was used on 3D wing and wing-body cases at low Mach number and Tu 0.1–2 %, on meshes
of several million cells. Four lessons carry over to any 3D case:

- **The plateau is not a stall.** After the low-Mach time step goes off, a 3D bubble case can sit at 4–6
  orders for 100–200 iterations before it drops by several more orders. One run was stopped as "stalled" in
  such a plateau; restarted, it converged. Before stopping a run, check that the CFL has stopped rising
  and that γ and R̅eθt no longer change.
- **`turbL2Convergence` must be 0 in 3D.** The transition equations reached only 4.5–5.5 orders below
  their peaks when the total residual reached 8 orders and the forces were fixed to six digits. The 1e-8
  gate is never met.
- **Clipped γ cells were a bug, now fixed (commit 1e14f99e).** The source-term time-step restriction was
  refreshed on only one block per processor, and hundreds of cells were held at γ = 1e-10. Since the fix,
  3D wings converge from the free stream with no extra option.
- **Some failures are the mesh.** A wing-body case cycled between 4 and 5.4 orders with a period of 12–15
  iterations at every CFL, and no solver option changed that. The cycle sat in a turbulent region behind a
  laminar bubble that had only about 8 cells along its length. On a wing mesh with about 2.5 times finer
  chordwise spacing in the bubble, the same kind of region converged to 12 orders.

## 3. Still open

| Item                                   | State                                                                                                      |
| -------------------------------------- | ---------------------------------------------------------------------------------------------------------- |
| Adjoint (gradients for optimisation)   | Converges in 2D, and in 3D with scalar dissipation. With matrix dissipation at low Mach number in 3D it does not converge yet. Under study |
| Recommended set in an optimisation     | Not yet used; the cost per evaluation was not measured                                                     |
| Other models                           | The recommended set was tested on GR only                                                                |
