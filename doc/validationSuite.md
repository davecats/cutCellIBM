# Validation suite: design

Started 2026-11-05. Principles: `doc/developerNotes.md`. Each case states which components it
**stresses** and which it **relies on**. A **gate** is a cheap check with a binary tolerance that
runs on every change; it must pass before the cases that rely on it are run or interpreted. A
**validation case** compares with an independent reference (exact solution, body-fitted solution
of the same problem, literature) with a stated tolerance and an error bar from mesh refinement.
Every check reports one of PASS, FAIL, or REPORT (no tolerance yet, or a known open defect whose
fix the case will accept).

## 1. Components

| id | component | where |
|---|---|---|
| K1 | geometry: cut fractions, wall area and normal, sub-sampling, closure Σ S_k = S_w; 2-D, 3-D; analytic, STL, alpha-field bodies; invert; several bodies | `cutCellGeometry.C`, `ibmBody` |
| K2 | linking: groups, shared value point, mergeAlpha | `cutCellGeometry.C` |
| K3 | no-slip wall traction ν(u − u_b)/d, second-order wall gradient | wall coefficients |
| K4 | free-slip wall; zero shear (curvature friction, normal viscous flux), `zeroShear` default on since 2190505 (`doc/freeSlipPlan.md`) | wall coefficients, `zeroShearSource` |
| K5 | pressure gradient in cut cells (linearly exact form) | `grad()` |
| K6 | continuity: cut-face fluxes, second-order continuity flux, p–U coupling (SIMPLEC, PIMPLE) | solvers, `cutCellGeometry` |
| K7 | convection at the wall (`ibmConvection`) | `cutCellGeometryTemplates.C` |
| K8 | wall force (and torque, C1) integration | `forces()` |
| K9 | moving bodies: wall-flux source, swept, absorbed and uncovered cells, rotation, minimum image | `cutCellGeometryMoving.C`, `bodyMotion` |
| K10 | flow-rate forcing | `ibmMeanVelocityForce` |
| K11 | passive scalars: fixedValue and zeroFlux walls, budget | `ibmScalarTransport` |
| K12 | turbulence near IBM walls: SA with the IBM wall distance | `ibmSpalartAllmaras`, `ibmWallDist` |
| K13 | wall law: SA law, sample at wallSampleDistance, blending in h+ | `cutCellGeometryWallFunction.C` |
| K14 | parallel: decomposition independence, groups and samples across processors | everywhere |
| K15 | AMR (after the merge of `feature_amr`): refinement, unrefinement, mapping, load balancing | `ibmRefineFvMesh` |

## 2. Inventory of what exists

| existing | stresses | reference today | becomes |
|---|---|---|---|
| `tutorials/order/laplaceDisk` (`ibmOrderTest` LD LN CD CN GL GQ, N = 20…320, + 3-D sphere GL) | K1 K3 K5 (K2) | manufactured solutions; `data/secondOrder/orderTest*.txt` | gate G2 |
| `tutorials/order/hydrostatic` | K5 K6 | rest state; `data/fixes/hydrostatic.txt` | gate G3 |
| `tutorials/order/taylorCouette` | K3 K5 K6 K2 (K8 torque) | exact; `taylorCouette_*.py` | validation V1 |
| `cylinderRe1` (+ `_stl`, `_alphaField`, `_parallel`), `richardson_drag.sh` | K1 K3 K5 K8 K14 | notebook (`reference_notebook.py`), Richardson | gate G7 (regression), validation V2 |
| `cylinderRe1_pimple`, `_pimple_freeSlip`, `twoCylinders` | K4 K6, several bodies | notebook | G7, V2 |
| `freeStreamTranslating` | K9 | exact (uniform flow preserved) | gate G4 |
| `rotatingCylinder`, `eccentricRotation` | K9 (source) | Σ S = 0, max \|S\| | gate G5 |
| `galileanTranslating`, `oscillatingCylinder` | K9 | notebook (`reference_moving.py`), Galilean equivalence with cylinderRe1 | validation V3 |
| `tutorials/scalar/*` | K11 | budget (`scalar_budget.py`) | gate G6, V4 |
| `tutorials/turbulence/channelSA` | K12 K13 K10 | body-fitted SA channel (same model) | validation V7 |
| `tutorials/turbulence/naca0012` | all of K1–K13 together | body-fitted TMR grid (same model); `data/naca0012` | validation V8 (integral, last) |
| `runs/ibmSA_study/freeslip_bf` (running) | — | body-fitted zero-shear periodic cylinder | reference of V2 free slip |

Gaps: no laminar case at moderate Re (convection at the wall, K7, is tested only inside the
turbulent NACA, where it cannot be separated from K12/K13); no 3-D flow case; no torque output; no
decomposition gate beyond `cylinderRe1_parallel`; regressions are checked by hand
(`data/secondOrder/tutorials_secondOrderDefault.txt`). The cases of §9–§11 (adopted 2026-11-06)
fill these gaps.

## 3. Gates (minutes each, all on every change)

| id | check | tolerance |
|---|---|---|
| G1 | geometry: Σ αV against the exact area/volume (cylinder 2-D, sphere 3-D, cylinder through the walls z = 0, L in 3-D straight and tilted (V14), inverted), closure Σ S_k = S_w, linear pressure exact | volume error converging at ≥ 1.8; closure and linear p ≤ 10⁻¹⁰ |
| G2 | operator orders, `ibmOrderTest` LD LN CD CN GL GQ, N = 20…160, mergeAlpha 0 and 0.5 | order ≥ 1.8 (LD LN CD CN GL), ≥ 0.9 (GQ); errors within 1 % of the stored baseline |
| G3 | hydrostatic container | max \|U\| ≤ stored baseline × 1.05 and converging at ≥ 1.8 |
| G4 | free stream around a translating body: the tutorial (backward, `ddtCorr`) and an Euler copy (`ddtCorr`) | max \|U − u_b\| ≤ 10⁻¹⁰ |
| G5 | rotation sources (`rotatingCylinder`, `eccentricRotation`) | \|Σ S\| ≤ 10⁻¹² ; max \|S\| ≤ stored × 1.05 |
| G6 | scalar budgets (`tutorials/scalar`; the moving cases also with Euler without `ddtCorr`, suffix `_euler`) | closure ≤ 10⁻¹⁰ relative |
| G7 | regression: forces and moments of every tutorial against the stored baseline | ≤ 10⁻⁶ of the body's load scale (larger = intended change, baseline updated in the same commit with a reason) |
| G8 | decomposition: cylinderRe1 and channelSA (linked, wall law) serial vs 4 and 6 ranks, cylinderRe1 on 5 slabs that split linked groups, converged | ≤ 10⁻⁸ relative in the forces |
| G9 | stagnation flow onto a plane wall, exact NS solution (Hiemenz 2-D: tan α = 0 at cut fractions 0.1, 0.5, 0.9 and tan α = 1/3, 1; Homann 3-D: tan α = 0, 1/3), §11 | order ≥ 1.8 (L2 of u and p), ≥ 1.5 (tangential wall shear); errors within 1 % of the stored baseline |
| G10 | turbulence model with a moving body: oscillating cylinder with ibmSpalartAllmaras (ν 0.01), continuous run against a restart at t 2.5, compared at 2.525 (the wall distance must follow the geometry; added 2026-12-01) | ν̃, ν_t ≤ 10⁻⁹ of their maximum; self-consistency, no baseline |
| G11 | hybrid RANS-LES (`ibmSpalartAllmarasIDDES`, `ibmSpalartAllmarasDDES`, branch `feature_sa_iddes`, iddesPlan §14): a) RANS limit (IDDES fe false, DDES with Δ > y) = ibmSpalartAllmaras to the bit; b) immersed = body-fitted dTilda on a 3-D channel slab, IDDES filter width = stock OpenFOAM; c) serial vs 4 ranks with linked cut cells, and a cylinder (curved wall, finding 63); d) G10 cylinder with IDDES, restart vs continuous; e) enhanced shielding `shielding ZDES2020` (Deck & Renard 2020): Cd3 0 = standard shielding, f_P = stock OpenFOAM v2412 away from the walls, immersed = body-fitted, serial vs 4 ranks (added 2026-12-02, e) 2026-12-04) | a) 0; b) 10⁻¹⁰, filter width 10⁻¹²; c), d) 10⁻⁹; e1) 10⁻¹⁴, e2) 10⁻¹⁰; no baseline |
| G12 | adaptive mesh refinement (`ibmRefineFvMesh`, 2-D, 2026-12-20, `doc/amrTier2Plan.md` §2): a) refined once (distance and box regions) = its state after the first step continued static on the written mesh, steady cylinderRe1 and transient cylinderRe1_pimple; b) adaptive Re 100 wake (vorticity region) against the fixed mesh of the same rules, and the force change at adaptation steps; c) free stream around a translating body with refinement and coarsening, and with boxes refined across both cyclic pairs (finding 55); d) oscillating cylinder against the uniform mesh at the finest level; e) 4 ranks with load balancing against serial, and the oscillating cylinder through refinement and coarsening on 4 ranks against serial (finding 56); f) restart; g) a) with IDDES; h) free cylinder (Re 20) with the band following it against the uniform mesh, the velocity change over the adaptation steps, restart after an adaptation (2026-12-21, finding 54) | a), g) 1e-10; b) St 1 %, C_D 0.5 %, C_L amplitude 3 %, adaptation-step change ≤ 5 × ordinary (user); c) 1e-10; d) 1 %; e) 1e-8; f) 1e-9; h) 1 %, 0.5 % (user), restart 1e-9 |

## 4. Validation cases

| id | case | stresses | relies on | reference | tier |
|---|---|---|---|---|---|
| V1 | Taylor–Couette, N = 40…320 | K3 K5 K6 K2, torque | G1 G2 | exact | 1 |
| V2 | periodic cylinder Re_D = 1, no slip and free slip, Richardson | K3 K4 K8 | G1–G3 | body-fitted Richardson (no slip: notebook; free slip: `freeslip_bf`) | 1 |
| V3 | translating and oscillating cylinder | K9 | G4 G5 | Galilean equivalence with V2, notebook | 1 |
| V4 | scalars, static and moving | K11 | G6 | body-fitted steady cylinder scalar | 1 |
| V5 | **new:** DFG 2D-1 (Re 20, steady) and 2D-2 (Re 100, periodic), cylinder in a channel, D/h = 20…160 (§11) | K7 K3 K5 K8, separation, small lift | V2, G9 | Nabh 1998 (spectral); FeatFlow 2D-2 reference files; body-fitted OpenFOAM as a diagnostic | 1 (D/h ≤ 80), 2 |
| V6 | **new:** MIG, sphere in a pipe (below) | 3-D K1 K3 K4 K7 K8 K10 | MIG-G1, MIG-G2, C1 C2 | Rivero-Rodriguez & Scheid 2018 | 2 |
| V7 | SA channel: cut fraction f sweep, tilt tan α, wall-resolved and wall-function, linked and unlinked | K12 K13 | V1 V2 V5 | body-fitted SA channel | 1 (wall-resolved), 2 (sweeps) |
| V8 | NACA 0012, α = 0, 10, wall-resolved and wall-function | integral | everything | body-fitted TMR grid | 2 |
| V9 | AMR: V5 (2D-1, 2D-2) and V3 (moving cylinders) with refinement against the uniform fine mesh | K15 | V3 V5 | the same solver on the uniform mesh | 2 |
| V10 | **new:** SPH, rigid sphere in uniform flow, Re 20–300 (§10) | 3-D K1 K3 K7 K8, separation | G1–G3, V2 | Johnson & Patel 1999; Magnaudet et al. 1995 | 2 |
| V11 | **new:** BUB, stress-free sphere in uniform flow, Re 50–300 (§10) | K4 in 3-D | V10 | Blanco & Magnaudet 1995; Moore; exact surface identity | 2 |
| V12 | **new:** ROT, cylinder rotating in a uniform stream, Re 200, α 0–4 (§10) | K3 with wall velocity, K8 torque, K7 | V2 V5, C1 (C2 for α ≥ 2 steady) | Mittal & Kumar 2003 | 1 (α = 0, 1, 2), 2 |
| V13 | **new:** OSC, cylinder oscillating in-line in fluid at rest, Re 100, KC 5 (§10) | K9, K8 (added mass) | V3 | Dütsch et al. 1998 | 1 |
| V14 | **new:** DFG 3D-1Z (Re 20) and 3D-3Z (Re(t) ≤ 100), cylinder across a square channel (§11) | 3-D K1 K3 K8, immersed wall meeting a body-fitted wall | V5 | Braack & Richter 2006; FeatFlow level 4 | 2 |
| V15 | **new:** TMR flat plate 2DZP, SA, Re 5·10⁶, wall-resolved (cut fraction sweep) and wall function (§11) | K12 K13 in a developing boundary layer | V7 | body-fitted OpenFOAM on the TMR grid; TMR CFL3D/FUN3D | 1 (wall-resolved, f = 0.5), 2 |
| V16 | **new:** TMR bump-in-channel 2DBC, SA, Re 3·10⁶, wall function (§11) | K13 with curvature and pressure gradient | V15 | body-fitted OpenFOAM, same wall function; TMR CFL3D/FUN3D | 2 |
| V17 | **new:** WMLES channel, IDDES in its wall-modelled LES branch, Re_τ 2003, wall-resolved (wr: body-fitted, immersed aligned and cut at 0.3) and wall-function (wf: body-fitted, immersed cut at 0.3) (iddesPlan §14) | K12 K13 with resolved turbulence | G11, V7 | body-fitted OpenFOAM (gate); DNS Hoyas & Jiménez 2006 (report) | 2 |
| V18 | **new:** IDDES/DDES shielding, NACA 0012 at α 10°, isotropic immersed mesh (wall-function mesh h 2·10⁻³ locally, wall-resolved on HoreKa 2), from the SA state; standard shielding and `shielding ZDES2020`; body-fitted control with stock OpenFOAM on the snapped background mesh (iddesPlan §14) | shielding of attached boundary layers on ambiguous grids | G11, V8 | SA on the same mesh (gates for ZDES2020: C_l 2 %, C_d 5 %, boundary-layer ν_t 5 %, wall shear 2 %, LES share at the start 0.15; standard shielding and the body-fitted control REPORT); wall-resolved: gated against the stock control of the same grid (C_l, C_d, lower layer), upper layer REPORT (finding 47); stock OpenFOAM body-fitted | 2 |
| W1 | **new:** Windsor body (AutoCFD case 1, no wheels, 2.5° yaw), Re 2.9·10⁶, steady SA and DDES with `shielding ZDES2020`; run by hand, `tutorials/turbulence/windsor`, no suite module (§12, W1) | STL body, wall functions, hybrid model with massive separation, K15 | V8 V9 V16 V18 G11 G12 | Loughborough experiment (forces, base and body pressure, PIV); body-fitted OpenFOAM on the workshop grid c1g1 (REPORT, no tolerances) | 3 |

Tier 1: hours in total on hydra, the baseline before the AMR merge. Tier 2: days. Tier 3 (vehicles): days per run.

Classes (user, 2026-12-17, `doc/hpcBudgetPlan.md` D1): the gates G1–G12 and the verification cases
V1–V5, V7, V12, V13, V15 are **strict**: tight solver tolerances, regression against the baseline gated,
rerun on every change. The **physics** cases V6, V6G, V10, V11, V14, V16, V17, V18 exercise verified
functionality on harder flows: they are judged on the references and the body-fitted runs, the regression
against the previous run is REPORT, and they rerun only at milestones or for new functionality, with the
budget settings (time step ×4, p 1e-7 / U 1e-8, 3 outer correctors for shedding flows, 2 for V14) and
their finest mesh only with `--finest` (V14 n48, V10 dh64; without it the checks judged there are REPORT).

## 5. Options

Every case runs with the defaults (secondOrder, ibmConvection, mergeAlpha 0.5, wall law SA,
wallSampleDistance 1.5, ibmConvectionWallLaw off). Off-default, one at a time, only where the
option acts: mergeAlpha 0 (G2, G9, V1, V2, V5, V7, V15), ibmConvection off (G9, V5, V7, V8,
V15, V16), wall law none (V7, V8, V15), ibmConvectionWallLaw on (V7, V8, V15, V16). Full product
only for interacting options: ibmConvection × mergeAlpha in G9, V5 and V7 (the NACA study showed
they interact). secondOrder false
only in G2 and V1 until first order is removed. nSubSamples (8, 32) only in G1.

## 6. Driver and report

- `validation/suite/`: one module per gate or case (setup from the tutorial or a generator,
  commands, extraction to a dict of metrics, reference, tolerance, components stressed and relied
  on), and `suite.py` (`run <ids> --tier --host hydra`, `report`). Case directories outside the
  repository (`runs/suite/<commit>/<id>/`); per-case results as small JSON in
  `validation/suite/results/<commit>/`, the accepted baseline in `validation/suite/baseline/`.
- Report: text summary (one line per check with value, reference, tolerance, status), a
  component × case matrix coloured by status, plots per case (convergence plots with the
  observed order; profiles and curves against the reference), as markdown + PNG in the results
  directory and one HTML page published as a private artifact.
- Run times (`timing.py`, 2026-11-16): per run from the solver logs, host, ranks, fluid cells,
  steps, the master's CPU time, pressure iterations per step and the cost per cell and step
  (core-µs, start-up excluded); the pairs of immersed and body-fitted runs of the same problem
  (G9, V2, V4, V5, V7, V12, V15). `latexreport.py <commit> V2=<commit>` writes
  `tables/timings*.tex` and `figures/cost_accuracy` (CPU time against the error). Stored times
  carry the load of their host: compare only runs on one host at one time; the transient pairs
  were re-timed on one host (`~/runs/timing_bench/bench.sh`, finding 16).
- One job per run (2026-12-17, D4): `suite.py run ID --reuse DIR --only NAME[,NAME]` runs only these
  runs of a case (the others must be done or are skipped) and writes no result; `suite.py run ID
  --reuse DIR` then evaluates. `validation/hpc/horeka2/split.py ID ROOT [--finest]` prints the Slurm
  chain from the case's `runs(ctx)` (V10, V14): the steady runs in one job, every transient run in its
  own job sized to its ranks with `afterok` on the run it starts from, a small evaluation job.

## 7. Order of work

1. Driver and gates G1–G9, tier 1 cases (V1–V5, V7 wall-resolved, V12 α = 0, 1, V13, V15
   wall-resolved f = 0.5) on the current branch: the baseline.
2. Merge `feature_amr`; accepted when the gates pass and tier 1 agrees with the baseline.
3. C1, C2 and the free-slip zero-shear fix, each accepted by its gates; then tier 2 (V10 SPH and
   V11 BUB before V6 MIG, V14 before V10, V7 sweeps, V15 complete and V16 before V8, V9, V12
   complete). C1, C2 done; zero shear done (`zeroShear`, default on since 2190505, 2026-11-15,
   §8 prerequisites).

## 8. Case MIG (V6): inertial migration of a sphere in a pipe (Rivero-Rodriguez & Scheid 2018)

Reference: J. Rivero-Rodriguez & B. Scheid, *Bubble dynamics in microchannels: inertial and
capillary migration forces*, J. Fluid Mech. 842 (2018) 215–247, doi:10.1017/jfm.2018.78 (steady
FEM, COMSOL, mesh-converged; the PDF is not in the repository).

### Problem

A periodic train of spheres of diameter d in a circular pipe of diameter d_h = 1, mean flow
J = 1, centre at transverse position ε (eps_* = (1 − d)/2 is contact), in the frame of the sphere:
pipe wall moving at −V e_x, mean flow J − V relative to the sphere, period L. Re = J d_h/ν, Ca = 0
(undeformed sphere). Two interfaces:

- **rigid** (infinite Marangoni, = solid sphere): no slip, the sphere rotates at Ω e_z,
  torque-free;
- **stress-free** (clean bubble, = inviscid drop): zero tangential stress, no penetration.

V (and Ω) follow from the force (torque) balance along x (about z). Output: the balanced transverse
force per unit sphere volume, f = L_y/V_B (f/Re in units ρ = J = d_h = 1 is L_y/V_B), V,
Ω, and the pressure correction factor β, Δ_s p_T/∂_x p_P = 1 + β α_G, α_G = V_B/(L π/4).

### Reference data (in the repository)

- `validation/reference_riveroScheid2018.py`: the polynomial fits of appendix C, pure linear
  inertial regime (Re → 0): f1 = f/Re, V0/V_P, β0, Ω0/8ε against (d, ε), 0.1 ≤ d ≤ 0.9,
  ε ≤ 0.95 eps_*, < 1 % error (paper). The captions of tables 3 and 4 are swapped (table 3 is the
  rigid interface); `check()` reproduces the text: centred position unstable for d < 0.727 rigid
  (text 0.73) and d < 0.829 stress-free (text ≈ 0.85), d = 0.4 rigid maximum f/Re 0.297 at
  0.44 eps_* and neutral position 0.745 eps_* (figure 4a).
- `validation/data/riveroScheid2018/` (from the vector graphics of the PDF,
  `validation/riveroScheid2018_extract.py`, ~0.3 % of the axis range):
  `fig9_rigid_d0.4.dat`, f/Re against ε/eps_*, d = 0.4 rigid, Re = 8, 16, 32, 64, 128 and the
  linear curve; `fig10b_rigid_neutral.dat`, `fig10d_stressFree_neutral.dat`, neutral equilibrium
  position against d for Re = 4…128.
- Cross-checks: the linear curve of figure 9 agrees with the fit to 0.007 up to 0.8 eps_*, but at
  0.95 eps_* the fit gives −0.81 against −0.96 (the fit is poor at the wall: use the figure
  there); figure 10b at Re = 4 agrees with the neutral positions of the fit to three digits
  (d = 0.2, 0.4, 0.6: 0.272, 0.224, 0.158).

Scope (decided 2026-11-05): the zero-capillary part only (§3.1, figures 4–10, tables 3–4).
Everything with Ca > 0 (§3.2–3.3, figures 11–19, table 5, eq. C2) needs a deformable interface
with surface tension. The setup below (IBM pipe, Re = 2 for the linear regime, gates, cases,
tolerances) was accepted the same day.

### Components

Stressed: three-dimensional cut cells on a doubly curved convex wall (first 3-D flow case; 3-D
so far only in the operator tests); no-slip traction with the wall velocity of a rotating body
(rigid); free slip on a doubly curved wall (stress-free: the zero-shear term of
`doc/freeSlipPlan.md`, fix 2, is missing, so a failure is expected until it is implemented, and
this is its 3-D acceptance case); pressure and viscous force integration in 3-D, where the lift is
small against the stresses (fore–aft cancellation); torque; convection at the body at Re = 2–128
(`ibmConvection`, `secondOrder`); linking in 3-D; `ibmMeanVelocityForce` with a body in the
domain.
Relies on: the pipe wall (gate MIG-G1), periodicity, symmetry plane.
Not involved: turbulence, wall functions, moving geometry, scalars.

### Setup

- Mesh: Cartesian, x periodic (L = 3; checked with L = 4 at Re = 2, ε/ε* = 0.9, finding 21), half
  domain z ≥ 0 with a symmetry plane through the sphere centre (as in the paper), mirror-symmetric
  in x about the sphere centre (so the creeping-flow lift vanishes discretely too). Base
  h = 1/32 (refined near the pipe wall if G1 asks for it), static refinement (refineMesh, hanging
  nodes) to h = d/32, d/48, d/64 in a box around the sphere containing the sphere and its gap to
  the wall. The gap must hold ≥ 3 fine cells: cells cut by both bodies attribute their force to
  one body only, so ε ≤ 0.9 eps_* at d = 0.4 on the finest mesh.
- Pipe: IBM cylinder with `invert true`, sliding at −V along its axis. Alternative considered:
  body-fitted O-grid pipe (no pipe error, wall velocity a plain patch value) — rejected as the
  primary because the sphere then sits in skewed cells near the wall, and IBM on non-Cartesian
  cells is untested; kept as a cross-check at one point if wanted.
- Sphere: `sphere` body, rigid: `noSlip`, rotation Ω e_z about its centre; stress-free:
  `freeSlip`.
- Flow rate: `ibmMeanVelocityForce` with Ubar = (J − V) A_f L/(A_f L − V_B), the fluid-volume
  average that corresponds to a flux A_f (J − V) through every cross-section (A_f: discrete pipe
  section from ibmAlpha in a slice away from the sphere). Δ_s p_T from its pressure gradient G;
  Δp = (G − G_0) L with G_0 of the empty pipe on the same mesh, so the pipe discretisation error
  cancels in β.
- ν = 1/Re, ρ = J = d_h = 1, steady SIMPLEC, ibmSimpleFoam.
- Force balance: x-force on the sphere = periodic-pressure + viscous force + G V_B (the mean
  pressure gradient acting on the sphere volume). Outer Newton iteration on (V, Ω) (rigid) or V
  (stress-free) until |F_x|/V_B and |T_z|/V_B are below 10⁻³ |f|_max of the configuration; the
  Jacobian from two perturbed runs at the first point, then Broyden updates, restarts from the
  previous solution. Linearity in Stokes flow makes this two to three outer steps.
- Linear regime: Re = 2 (f/Re = f1 + O(Re²); figure 9 shows < 0.003 between Re = 8 and the
  linear curve at mid ε, so Re = 2 is within 2·10⁻⁴); one check at Re = 1.

### Prerequisite code changes (general, not case-specific)

- **C1 torque output:** torque of pressure and viscous wall forces about the centre of rotation
  of each body, in `forces.dat` and the log. **Done (2026-11-10):** in `moments.dat` next to
  `forces.dat` (same columns; the readers of `forces.dat` assume six columns per body) and the
  log. It needed the transpose stress of a rotating wall (finding 10). V1 checks the exact
  Taylor-Couette torque on both cylinders, V12 the mean C_M against the body-fitted solution.
- **C2 tangential wall velocity on a static geometry:** a body whose motion leaves it invariant
  (sphere rotating about a diameter, body of revolution about its axis, cylinder sliding along its
  axis) keeps its geometry fixed, has no wall flux, and only supplies a wall velocity to the
  no-slip traction. Today such a body counts as moving and ibmSimpleFoam refuses it. The
  invariance is checked at start-up (level set at the cut points after a virtual small motion),
  fatal otherwise. Used here for the rotating sphere and the sliding pipe.
  **Done (8108c14, 2026-11-14):** opt-in key `invariant yes` in the motion dictionary (user
  decision), any motion type; checked at start-up (virtual motion moving the wall by one cell)
  and at every step (actual state), |Δφ|/h at the edge crossings ≤ `invarianceTolerance` (1e-6);
  fatal for alpha-field bodies. G1–G9 bit-identical to 8d416fd. Acceptance (scripts and runs in
  `~/runs/c2`): Taylor-Couette invariant = moving to 4–5 digits (ibmPimpleFoam), ibmSimpleFoam
  torque equal to 1e-6; sliding pipe (MIG-G1 prototype, Re 2, V = 0.7) = static pipe shifted by
  −V to round-off, u L2 and G order 2.0 (G −1.18, −0.28, −0.070 % at h = 1/16, 1/32, 1/64: G
  misses 0.2 % at the base h = 1/32, refine at the pipe wall); spherical Couette (user decision
  2026-11-14, in place of the periodic-box MIG-G2 for C2: R = 0.5 in Ro = 1, Stokes, exact
  torque 8πμΩR³Ro³/(Ro³ − R³)) torque −1.27, −0.30, −0.13 % at d/h = 16, 32, 48, order 2.07, u L2
  order 2.05; V12 α = 2 steady (ibmSimpleFoam, U relaxed 0.7; 0.9 cycles at D/h = 40, where the
  steady state is only weakly damped) C_L −5.124, −5.315, −5.360, C_D 0.3040, 0.2924, 0.2897,
  C_M 0.4922, 0.4709, 0.4646 at D/h = 40, 80, 160 against the transient means at t = 100–150
  −5.146, −5.321, −5.359; 0.3106, 0.2924, 0.2915; 0.4871, 0.4688, 0.4645 (body-fitted −5.375,
  0.2887, 0.4633). Non-invariant motions (sideways, tilted by 1e-3, rotation about a non-axis, a
  prescribed motion turning sideways later) are fatal. The periodic-box MIG-G2 (translating,
  stress-free and rotating sphere) stays a V6 gate, run with C3.
- **Zero-shear free slip** (`doc/freeSlipPlan.md`): **done; `zeroShear` default true since
  2190505 (f4f2366, 361c23c, 8d60565 on 2026-11-14 behind the switch; default and baselines
  2026-11-15)**. Wall flux of the Laplacian
  form ν (A_w/V)(H_w·w_t,w + ω × n + (∂u_n/∂n) n) on free-slip walls of smooth level-set bodies:
  curvature tensor from the level-set Hessian, Robin factor (I + d H_w)⁻¹ for the wall value,
  ∂u_n/∂n = −tr(P∇uP) explicit. G1–G9 bit-identical with the switch off. Exact rigid rotations
  (Taylor–Couette convex/concave, transient and steady; 3-D spherical shell) and a manufactured
  solution with a varying slip and a normal velocity gradient converge at second order; V2 free
  slip linked 3.9641, 3.9895, 3.9974, 3.9990 (N = 41 … 321) against the body-fitted stress-free
  limit ≈ 3.999 (−24.8 % before). Default on: G7 and V2 re-accepted from 2190505 (§12
  amendments). Open: unlinked with alphaMin > 0 (finding 13), triSurface and alpha-field
  bodies, V11.
- **C3 driver:** `validation/suite/mig/` setup, outer (V, Ω) iteration, extraction, report.

### Gates

- **MIG-G1 pipe:** empty pipe, IBM wall sliding at −V: exact u = −V + 2J(1 − 4r²),
  ∂_x p = 32/Re. Error of G and of the profile on the three base meshes, order ≥ 1.5, G within
  0.2 % on the base mesh used (otherwise refine at the pipe wall). Stresses the concave 3-D IBM
  wall and C2 (sliding).
- **MIG-G2 sphere, Stokes:** sphere in a large periodic box (Re = 0.01): drag of the translating
  rigid sphere 6πμRU, of the stress-free sphere 4πμRU (Hadamard–Rybczynski), torque of the
  rotating sphere 8πμR³Ω, two box sizes with extrapolation in R/L_box; d/h = 16, 32, 48. Rigid and
  torque within 1 % at d/h = 32 and converging; stress-free reported (expected to fail before the
  free-slip fix). Stresses force and torque integration (C1) and C2 (rotation) without the pipe.
- **Gate results (2026-11-17, 2190505, `validation/suite/v6.py`, runs `~/runs/suite/2190505/V6`): PASS.**
  G1 (Re 2, V = 0.7, plain pipe meshes of the MIG outer level h = 1/40, 1/60, 1/80): G −0.187,
  −0.080, −0.043 % (order 2.1), u_x L2 at the value points 1.37e-3, 5.97e-4, 3.22e-4 (order 2.1),
  cross flow at round-off; p is uniform to round-off in the empty pipe, so its normalised
  residual stays ~1e-4 and the run is judged by stationarity (G steady to 1e-10 from ~500
  iterations). G2 (Re 0.01, half box z ≥ 0, x and y periodic, L/d = 4, 6, 8, nested boxes to
  d/h 16, 32, 48; the drag of the array is the force on the sphere plus G V_B, U the superficial
  velocity; the array correction removed by 1/ratio = a0 − a1 s + a3 s³, s = R/L, torque
  t0 + t3 s³): rigid 0.99575, 0.99982, 1.00098 (each box at d/h 48 within 0.15 % of Sangani &
  Acrivos 1982: 0.99851, 0.99925, 0.99968); stress-free 0.99382, 0.99914, 1.00047; rotating
  0.98770, 0.99659, 0.99802. "Converging" is checked as a shrinking change between successive
  meshes (the rigid error crosses zero between d/h 32 and 48). Stress-free runs: the U residual
  of the zero-shear free slip has a floor at ~2e-10, the U smoother is capped at 50 sweeps and
  the residual control is 1e-9 (or a stationary G).
- **Case results (2026-11-20, points 2190505, Re 128 triplet and its mergeAlpha 0 point 8c6cc10,
  key 8c6cc10, runs `~/runs/suite/2190505/V6`, report §V6): PASS.** 65 balanced points, 229
  solves. R1 (d/h 64) f/Re within 0.0034 of figure 9 up to eps/eps* 0.75, V, Ω, β within 0.2, 0.7,
  1 % of figure 4 up to 0.9; f/Re order 1.85 (0.4), 2.04 (0.9), 2.53 (Re 128, 0.4); R2 within 0.003
  up to 0.75; R3 ε_eq within 0.001, S2 within 0.004; R4 signs as the fit; S1 f/Re within 0.0036 up
  to 0.75, V within 0.5 %. f/Re at eps/eps* 0.9 is REPORT (finding 21). Baseline accepted from 8c6cc10 (user, 2026-11-20).

### Cases

| id | interface | d | Re | ε/eps_* | reference | quantities |
|---|---|---|---|---|---|---|
| MIG-R1 | rigid | 0.4 | 2 (1) | 0, 0.2, 0.4, 0.6, 0.75, 0.9 | fit (table 3); β: fig. 4c | f/Re, V, Ω, β |
| MIG-R2 | rigid | 0.4 | 8, 32, 128 | 0.2, 0.4, 0.6, 0.75, 0.9 | fig. 9 | f/Re |
| MIG-R3 | rigid | 0.2, 0.6 | 2, 128 | neutral position (secant on ε) | fit, fig. 10b | ε_eq, V |
| MIG-R4 | rigid | 0.6, 0.8 | 2 | 0.1 | fit (slope at the centre) | sign and value of ∂_ε f |
| MIG-S1 | stress-free | 0.4 | 2 | 0, 0.2, 0.4, 0.6, 0.75, 0.9 | fit (table 4); β reported | f/Re, V, β |
| MIG-S2 | stress-free | 0.2 | 2, 32 | neutral position | fit, fig. 10d (→ √2/4 for small d) | ε_eq, V |

Convergence: MIG-R1 at ε/eps_* = 0.4 and 0.9 and MIG-R2 at Re = 128, ε/eps_* = 0.4 on all three
meshes (Richardson estimate gives the error bar of the other points). Options: the default
(secondOrder, ibmConvection, linking) everywhere; ibmConvection off and mergeAlpha 0 at MIG-R1
ε/eps_* = 0.4, 0.9 and MIG-R2 Re = 128.

Tolerances on the finest mesh (proposed): f/Re within 3 % of max |f/Re| of the curve (0.01 at
d = 0.4), V within 0.5 %, Ω within 1 %, ε_eq within 0.01. β within 5 % where |β α_G| > 10⁻⁴,
reported elsewhere; G and G_0 converged to 10⁻⁷ relative.
β reference (2026-11-17, from the arXiv text of the paper, eq. 2.7 and figures 4c, 7c): the
column "100 β0" of the fit tables holds β0 itself (β = O(1); the earlier reading β0 = value/100
gave β α_G = 3·10⁻⁵…4·10⁻⁴ here, in fact it is 0.003–0.05), and the rigid fit lies below the
paper's own figure 4c by a factor 1.22–1.24 up to 0.75 eps_* (1.31 at 0.9 eps_*), while V0 and
Ω0 agree with figures 4b, 4d to 0.3 %. MIG-R1 judges β on figure 4c
(`data/riveroScheid2018/fig4_rigid_d0.4.dat`, digitised from the arXiv PDF); for MIG-S1 the
stress-free fit is the only reference at d = 0.4 (figure 8c is a colour map), so β is reported
there. First point (rigid, d = 0.4, 0.4 eps_*, Re 2, d/h 16/32/48): β 0.601, 0.611, 0.614
(extrapolated 0.617) against 0.613 (figure) and 0.496 (fit); f/Re 0.318, 0.300, 0.296
(extrapolated 0.292, fit 0.293); V 1.6660 (fit 1.6647), Ω 0.9165 (fit 0.9129, figure 0.9145).

Report: tables of the points against the reference with the error and the Richardson bar; plots
in the form of figures 4a–d (f/Re, V, β, Ω against ε/eps_*, d = 0.4, both interfaces), figure 9
(f/Re at Re = 8–128) and figures 10b/d (neutral positions) with the reference curves.

Cost (estimate): finest mesh ~0.6 M cells half domain; about 40 converged points × 2–3 outer steps
plus the convergence and option runs: a few days on hydra, the linear and Re = 128 sets first.

## 9. Candidate cases for the gaps (proposed 2026-11-05, all adopted 2026-11-06)

Literature search for independent references, each case chosen to stress one gap. "Exact" and
"spectral" references allow an order-of-accuracy statement; correlations only plausibility.
The user supplied the papers of the sphere, bubble, rotating and oscillating cylinder on
2026-11-06: these four are specified in §10 (V10–V13). The user adopted the others on the same
day: Hiemenz/Homann as gate G9, DFG 2-D as the new V5, DFG 3-D as V14, TMR 2DZP and 2DBC as V15
and V16, specified in §11.

| gap | candidate | stresses | reference | remark |
|---|---|---|---|---|
| K7 at a flat wall | **Hiemenz stagnation flow** onto a plane IBM wall, tilted tan α = 0, 1/3, 1; 3-D: Homann flow | K7 K3 (no curvature, no separation) | exact NS solution: f''' + f f'' − f'² + 1 = 0, f''(0) = 1.232588 (Homann 1.311938); Dirichlet data from it on the outer boundary | 2-D, minutes: a gate (order of u, p, wall shear) |
| K7 at a curved wall, laminar | **DFG 2D-1** (Re 20, steady) and **2D-2** (Re 100, periodic), Schäfer & Turek 1996 | K7 K3 K5 K8, separation, small lift | 2D-1: C_D 5.57953523384, C_L 0.010618948146, Δp 0.11752016697 (Nabh 1998, spectral); 2D-2: official reference file of the FeatFlow page (C_D, C_L max, St ≈ 0.3) | replaces the body-fitted reference of V5 |
| 3-D, single curvature | **DFG 3D-1Z** (Re 20, cylinder in a square channel), 3D-3Z (Re(t) ≤ 100) | 3-D K1 K3 K8 | 3D-1Z: c_D 6.18533, c_L 0.009401 (Braack & Richter 2006); 3D-3Z: c_D max 3.2978 (FeatFlow level 4; the periodic 3D-2Z has no reference) | channel walls body-fitted, only the cylinder immersed |
| 3-D, double curvature | **sphere in uniform flow**, Re 20–300, Johnson & Patel 1999 (JFM 378) | 3-D K1 K3 K7 K8 | C_D, wake length, separation angle (steady axisymmetric up to Re ≈ 210), steady oblique wake 210–270, shedding at 300 | the tables need the paper |
| K4 free slip, finite Re | **spherical bubble** (stress-free sphere) in uniform flow, Re 1–300 | K4 in 3-D, no separation at all | Hadamard–Rybczynski C_D = 16/Re (Re → 0), Moore C_D = 48/Re (1 − 2.21/√Re) (Re ≫ 1), Mei & Klausner 1992 correlation, Blanco & Magnaudet 1995 (numerical) | acceptance case of the zero-shear fix with MIG-S; a spurious wake is the signature of the missing curvature shear |
| K8 torque, rotation with convection | **rotating cylinder in uniform flow**, Re 200, rotation rate 0–2 (Mittal & Kumar 2003, JFM 476) | K3 with wall velocity, K8 lift and torque, K7 | lift, drag, torque (power), shedding suppressed above α ≈ 1.9 | uses C1, C2 |
| K9 against an independent reference | **in-line oscillating cylinder** in fluid at rest, KC = 5, Re = 100 (Dütsch et al. 1998, JFM 360) | K9 | phase-averaged velocity profiles (LDA and computation), force; C_d 2.09, C_i 1.45 as quoted by later papers | today V3 is checked against the notebook, i.e. the same method |
| K12 K13 between channel and NACA | **NASA TMR 2-D flat plate (2DZP)** and **bump-in-channel (2DBC)**, SA | K13 in a developing layer (flat plate), K12 K13 with mild curvature and pressure gradient (bump) | grid-converged SA results of CFL3D and FUN3D on the TMR grid families | the same model as ours: compares wall treatment, not model |

Not needed from the literature: decomposition (G8) and regression (G7) are self-references.

## 10. Cases SPH, BUB, ROT, OSC (V10–V13, specified 2026-11-06)

Reference data in the repository: `validation/reference_sphere.py`, `reference_bubble.py`,
`reference_rotatingCylinder.py`, `reference_oscillatingCylinder.py` (tables of the papers, the
definitions, `check()`), and the figures that exist only as bitmaps digitised by
`validation/bitmapFigures_extract.py` into `validation/data/johnsonPatel1999/` and
`validation/data/mittalKumar2003/` (only the authors' computed markers; ~0.3 % of the axis range;
checks against the text: C_D(α = 0) 1.318 vs 1.316, St(0) 0.1932 vs 0.1934, |C_L|(Re 212) 0.0235
vs 0.024). The PDFs are not in the repository.

Cross-checks of independent references: sphere C_D at Re 50 and 100, Johnson & Patel (digitised)
1.583, 1.100 against Magnaudet et al. 1.581, 1.092 and Masliyah & Epstein 1.59, 1.08; Moore's
formula reproduces the Moore row of Blanco & Magnaudet table I to three digits and their numerical
bubble drag is within 1.5 % of it for Re ≥ 100; Mittal & Kumar C_M/α = (C_P − C_D)/α² is smooth
(0.238, 0.234, 0.234, 0.234, 0.233 for α = 1…3), so the two digitised curves are consistent.

Common setup: Cartesian background mesh with static refinement (refineMesh, hanging nodes) in
nested boxes around the body, D = 1, U = 1, ν = 1/Re; convergence on three levels of the finest
box, D/h given per case; outer-boundary distance checked once at the most sensitive point;
defaults (secondOrder, ibmConvection, linking), ibmConvection off and mergeAlpha 0 once per case.

### SPH (V10): rigid sphere in uniform flow

Reference: Johnson & Patel 1999 (JFM 378, 19–70): body-fitted FV, outer radius 15 D, order ≈ 1.7;
figures 4, 5, 10 digitised; Re = 300 values from the text. Magnaudet, Rivero & Fabre 1995 and
Masliyah & Epstein 1970 for C_D at Re = 1–100 (table II of Blanco & Magnaudet).

- Domain x ∈ [−10, 20], half domain z ≥ 0 with a symmetry plane through the centre (for Re ≤ 200
  a quarter domain with two planes is equivalent; the half domain keeps the planar symmetry of
  the Re = 250 and 300 wakes, which is the (x, y) plane in the paper), lateral boundaries at 10 D
  slip (checked at 15 D for Re = 50); inflow U e_x, outflow zero gradient / p = 0.
- D/h = 24, 32, 48 (Re ≤ 100), 32, 48, 64 (Re 150–300) in a box [−1, 3] × [0, 1.2]², coarsening
  by 2 per nested box.
- Steady ibmSimpleFoam for Re = 20, 50, 100, 150, 200, 250 (Re 250 started from Re 200 with a
  small lateral perturbation); ibmPimpleFoam for Re = 300 (Δt = 0.01 D/U, 30 shedding periods,
  statistics over the last 15). Since 2026-12-17 (HPC budget D2, D5): Δt = 0.04 D/U, 3 outer
  correctors; dh48 and dh64 start from the mapped Re 300 state of the next coarser mesh (t 0–149.5,
  statistics over t 40–149.5), dh64 only with `--finest`.
- Quantities: C_D; separation angle θ_s and bubble length x_s from the wall shear and the axis
  velocity; vortex centre (x_c, y_c); |C_L| at Re = 250; C_D, C_L mean and amplitude, St at 300.
- Tolerances (finest mesh): C_D within 1.5 % (J&P and Magnaudet et al. differ by 0.8 % at
  Re = 100); θ_s within 1.5°, x_s within 0.03 D, (x_c, y_c) within 0.02 D; |C_L|(250) within
  5 %; Re 300 C_D within 2 %, St within 2 %, |C_L| within 10 %. The onset Re of the non-axisymmetric
  wake (211, Natarajan & Acrivos 210) reported, not judged.
- Stresses: 3-D cut cells on a doubly curved convex wall, separation, convection at a curved wall,
  3-D force integration; the first 3-D flow case, and the rigid part of MIG without the pipe and
  without the small lift. Relies on G1–G3, V2.
- As implemented (`validation/suite/v10.py`, 2026-11-16): background h0 = 16/(D/h) (cubic cells on
  the spec domain), four boxes fixed in space, [−5.2, 11] × [−5.4, 5.4] × [0, 5.4], [−2.8, 6.5] ×
  [−3, 3] × [0, 3], [−1.6, 4.2] × [−1.8, 1.8] × [0, 1.8], [−1, 3] × [−1.2, 1.2] × [0, 1.2] (~7
  cells of the coarser level between them at D/h 24): 0.27, 0.64, 2.2, 5.1 M cells at D/h 24, 32,
  48, 64. Re 230 on D/h 64 for the onset (reported against the same two-point estimate from J&P's
  |C_L|: linear |C_L|² gives ~180 from their values too). Once at D/h 32: full domain (symmetry
  plane through the cut cells: +8e-5 in C_D at D/h 16), lateral 15 D, ibmConvection off,
  mergeAlpha 0. θ_s from the wall shear the solver applies (ν c V u_P/|S_w| per wall cell,
  area-averaged in 2° bands of θ, spread over 1–3° bands reported): the wall cells cluster on the
  grid planes x = const, ~h/(R sin θ) apart; least-squares u_θ at h and 2h was 1–1.5° low and did
  not converge. Re 50, 100 at D/h 48: θ_s 139.20°, 126.90° (J&P 139.39°, 127.03°).
- Cost: 5.1 M cells at D/h 64; the D/h 64 chain on HoreKa (4 nodes: SIMPLE 0.46 s per iteration,
  Re 250 converged in 4036 iterations; Re 300 4 s per step), D/h ≤ 48 on hydra.
- Mesh since 2026-12-21 (user; `doc/amrTier2Plan.md` step 2): the same background refined once by
  `ibmRefineFvMesh` (`refineInterval 0`): the three outer boxes as `box` regions at levels 1–3, the
  finest level in a 0.25 D shell around the sphere (cut-cell band plus a distance region) and, for
  Re 300 only, in the near wake x ∈ [0, 2.5], |y|, z ≤ 0.8 (Re 300 then starts from the Re 250
  solution mapped). 0.18, 0.39, 1.24 M cells at D/h 24, 32, 48 (Re 300: 0.49, 1.53 M). The nested
  boxes stay available with `--mesh nested`.
- References amended (user, 2026-11-18, finding 20): J&P give the steady C_D and wake only as
  figures, and read off them they run 2–3 % above the tabulated values at Re 150–200. Tabulated
  values first: C_D from Magnaudet et al. (Re 20–100) and Fornberg 1988 (JFM 190, tables 2 and 4,
  error < 1 %: Re 200 C_D 0.7683), x_s from Fornberg at Re 100 and 200 (0.8735, 1.4355 D; his wake
  length is from the centre in radii). Otherwise J&P's figure values, with the reading uncertainty
  (±0.01 on the 0–3 C_D axis) in the C_D tolerance: Re 150 within 3 %. Re 300: mean C_D within 2 %
  of the band of the published computations (0.656–0.671), St inside it (0.132–0.137; J&P,
  Tomboulides 1993, Kang et al. and Angelidis et al. as quoted in arXiv 2411.00272), J&P printed.
  `v10.steady_ref`, `reference_sphere.FORNBERG`, `RE300_PUBLISHED`.

### BUB (V11): stress-free sphere (clean bubble of fixed shape) in uniform flow

Reference: Blanco & Magnaudet 1995 (Phys. Fluids 7, 1265), table I (sphere, Re = 50–1000, drag to
< 0.5 % by their grid study), Moore's 48/Re (1 − 2.21/√Re); Hadamard–Rybczynski 16/Re for Re → 0
(in MIG-G2). Exact identity on a stress-free sphere at every Re: surface vorticity ω = 2 u_θ/a
(zero shear ∂u_θ/∂r = u_θ/r, u_r = 0); free slip ∂u_t/∂n = 0 gives u_θ/a.

- Mesh, domain and solver of SPH, `freeSlip` sphere; Re = 50, 100, 200, 300 (steady and
  axisymmetric: a clean spherical bubble has no separation at any Re).
- Quantities: C_D; tangential shear stress on the surface, max |μ(∂u_θ/∂r − u_θ/r)| over the
  sampled wall points, in units of μU/a; reversed flow on the axis behind the bubble.
- Tolerances: C_D within 2 % of table I; wall shear → 0 at the observed order; any recirculation
  is a FAIL. Expected to FAIL until the zero-shear term (`doc/freeSlipPlan.md`, fix 2) is
  implemented: this is its 3-D acceptance case at finite Re (with MIG-S at Re → 0).
- Optional after an ellipsoid body (STL or analytic): oblate spheroids χ = 1.5–1.95, table III
  (curvature-dependent shear, standing eddy for χ ≥ 1.65 in a range of Re).
- Stresses K4 in 3-D at a doubly curved wall, without separation, so the error is the boundary
  condition alone. Relies on SPH.
- As implemented (`validation/suite/v11.py`, 2026-11-17, code 2190505): `v10.setup` with
  `wall="freeSlip"`; D/h 24, 32, 48 for all Re (no separation), 8, 16, 32 ranks. Surface stress
  and vorticity from an alpha-weighted quadratic fit of u within 4 h of points on the sphere
  (θ 15–165°, four meridians). User decision (2026-11-17): C_D judged on the Richardson
  extrapolation within 2 % with an observed order ≥ 1.5 (D/h 48 does not resolve the surface
  layer: +8.5 % at Re 300; 2 % on one mesh would need D/h ≈ 128, ~40 M cells); the finest mesh
  reported; the tangential stress must decrease with the mesh. Once at D/h 32: Re 100
  ibmConvection off, mergeAlpha 0, zeroShear off; Re 50 lateral 15 D.

### ROT (V12): cylinder rotating in a uniform stream

Reference: Mittal & Kumar 2003 (JFM 476, 303–334): stabilised FEM, outer boundary 100 D, 160
points on the circumference, figure 11 digitised (time-averaged C_L, C_D, power coefficient C_P,
r.m.s. of C_L and C_D, St, for α = a ω/U = 0…4.3); text: St(0) = 0.1934, C_D(0) = 1.316, shedding
for α < 1.91, unsteady again for 4.34 < α < 4.70. Torque from C_M = (C_P − C_D)/α.

- 2-D, Re = 2aU/ν = 200, cylinder at the origin, square domain of half width L = 100 D (their
  L; checked with 50 D at α = 2); inflow U, outflow zero stress, slip at the sides, as in the
  paper. D/h = 40, 80, 160 in the finest box.
- α = 0, 0.5, 1, 1.5, 1.9 unsteady (ibmPimpleFoam, rotating cylinder as today, Δt such that
  CFL ≤ 0.5, 40 periods, statistics over the last 20); α = 2, 2.5, 3, 4 steady (ibmSimpleFoam
  with C2, `invariant yes`; SIMPLEC with U relaxed 0.7: 0.9 cycles at D/h = 40).
- Quantities: time-averaged C_L, C_D, C_M (needs C1), r.m.s. of C_L and C_D, St; the shedding
  threshold (C_L,rms at α = 1.9 vs 2).
- Tolerances: C_L and C_D means within 2 % or 0.02 absolute; St within 1 %; r.m.s. within 5 %;
  C_M within 5 % for α ≥ 1.5 (the digitised C_P − C_D is too uncertain below); shedding at 1.9
  (C_L,rms 0.069) and steady at 2.
- Stresses the no-slip traction with a tangential wall velocity up to 4U, the torque, the lift
  under convection; the steady part is the 2-D acceptance case of C2. Relies on V2, V5.
- Cost: 2-D, ~10⁵ cells; tier 1 runs α = 0, 1, 2 (hours), the rest in tier 2.

### OSC (V13): cylinder oscillating in-line in fluid at rest

Reference: Dütsch, Durst, Becker & Lienhart 1998 (JFM 360, 249–271): FV in the cylinder frame,
outer boundary at 60 D, grid and time-step study (table 1) and measured LDA profiles. x(t) =
−A sin(2πft), Re = U_max D/ν = 100, KC = 2πA/D = 5; Morison fit of the in-line force F(t) =
−½ρDc_d ẋ|ẋ| − ¼πρD²c_i ẍ gives c_d = 2.09, c_i = 1.45 on the finest set (C); 2.10/1.45 and
2.15/1.42 on the coarser sets. β = Re/KC = 35, KC = 1–4 (table 2, symmetric attached regimes A*,
A): c_d 5.39, 3.72, 2.98, 2.28, 1.97; c_i 1.36, 1.35, 1.34, 1.31, 1.30.

- 2-D, moving body in the inertial frame (ibmPimpleFoam, `oscillating` motion of V3), fluid at
  rest, domain half width 30 D (checked with 60 D), refined box covering the stroke ±A + 1 D;
  D/h = 40, 80, 160; Δt = T/720 (and T/360 once).
- Quantities: c_d, c_i from the least-squares Morison fit
  (`reference_oscillatingCylinder.morison_fit`) over cycles 5–10; force history against figure 10
  as a plot only. The force here is in the inertial frame and compares with c_i (c_m = c_i + 1
  belongs to the accelerated frame).
- Tolerances: c_d and c_i within 2 % (sets B1 and C of the paper differ by 0.5 %); converging with
  the mesh; KC = 1–4 at β = 35 within 3 %.
- Optional: the phase-averaged velocity profiles of figure 8 (x = −0.6, 0, 0.6, 1.2 D, phases
  180°, 210°, 330°) are bitmaps with overlapping markers and not digitised; the paper offers the
  LDA data on request.
- Stresses moving geometry (cells changing status, fresh cells, the force on an accelerating
  body: added mass from the pressure) against a reference computed with a different method.
  Relies on V3 (Galilean consistency).

## 11. Gate G9 and cases DFG, TMR (V5, V14–V16, specified 2026-11-06)

Reference data in the repository, all from public sources:

- `validation/reference_hiemenz.py`: Hiemenz and Homann solutions by `solve_bvp` (tolerance 10⁻¹⁰),
  `exact(points, a, nu, origin, normal)` for any wall orientation; `check()` gives f''(0) =
  1.232588 and 1.311938 and displacement constants 0.6479 and 0.5689, as in the literature, and a
  finite-difference residual of the momentum equations of 10⁻⁸ on a tilted wall.
- `validation/reference_dfg.py` with `validation/data/dfg/`: 2D-1 (Nabh 1998), 2D-2 (FeatFlow
  "new reference results" 2014, levels 4–6, one cycle of level 6), 3D-1Z (Braack & Richter 2006;
  FeatFlow levels 1–4), 3D-3Z (FeatFlow level 4 time series), `cycle_statistics()` for the 2D-2
  quantities of our force history.
- `validation/reference_tmr.py` with `validation/data/tmr/` (TMR files unchanged, README with the
  sources): convergence of C_f and forces on the five TMR grids, C_f(x), C_p(x), profiles, ν_t.

Cross-checks: 2D-2 levels 5 and 6 agree to 0.03 % in C_D,max and 0.01 % in St; their Δp(t0 + T/2)
= 2.483 is inside the 1996 interval 2.46–2.50, while C_L,max = 0.987 is just below the 1996 interval
0.99–1.01, so the new files, not the intervals, are the reference. FeatFlow level 4 of 3D-1Z
agrees with Braack & Richter to 0.01 % (C_D) and 0.04 % (C_L). The observed orders of the TMR
flat-plate C_f(0.97) from the files (1.98 CFL3D, 1.34 FUN3D) reproduce the TMR uncertainty table.

### G9: stagnation flow onto a plane wall (Hiemenz 2-D, Homann 3-D)

Exact steady NS solutions with a wall-normal inflow, no curvature and no separation: the
convection at the wall (K7) and the wall traction (K3) at a flat wall in isolation, where V2 has
no convection and the NACA case cannot separate K7 from K12/K13.

- a = 1, ν = 0.01 (99 % boundary-layer thickness ≈ 0.24 in 2-D), `plane` body (noSlip) through the
  origin, rho = 1. 2-D domain [−1, 1] × [−0.5, 1], N = 20, 40, 80, 160 cells per unit length
  (5–40 cells across the boundary layer); tan α = 0 with the wall at cut fractions f = 0.1, 0.5, 0.9
  of the first cell, and tan α = 1/3, 1 (normal (−sin α, cos α)).
- 3-D (Homann): [−0.5, 0.5]² × [−0.4, 0.6], N = 20, 40, 80, tan α = 0 (f = 0.5) and 1/3 (tilted
  about x).
- Outer boundary: U fixedValue from `exact()` on every face, p fixedFluxPressure with the exact
  value at one reference cell; steady ibmSimpleFoam (SIMPLEC), converged to 10⁻¹⁰.
- Body-fitted control (2-D, tan α = 0, wall as a mesh patch, same solver without bodies): the
  error of the outer boundary treatment and of the interior scheme alone, against which the IBM
  error is read.
- Metrics: L2 (α-weighted) and L∞ errors of u and p in the fluid cells; L2 error of the wall shear
  in the cut cells against a s √(aν) f''(0); the wall force against the exact integral of
  p0 − a²s²/2 and of the shear over the wall segment inside the domain.
- Tolerances: order ≥ 1.8 in L2 of u and p, ≥ 0.9 in the wall shear (as GQ in G2), errors within
  1 % of the stored baseline; L∞ and the ratio IBM/body-fitted error reported.
- Options: ibmConvection on/off × mergeAlpha 0/0.5 at every N (the place where K7 is seen alone).
- Cost: 2-D 77 k cells at N = 160 (minutes); 3-D 0.5 M cells at N = 80 (≈ 15 min on 8 cores).

### V5 DFG 2D-1 and 2D-2: cylinder in a channel

Reference: Schäfer & Turek 1996; 2D-1 C_D = 5.57953523384, C_L = 0.010618948146, Δp =
0.11752016697 (Nabh 1998, spectral), recirculation length L_a in [0.0842, 0.0852]; 2D-2 (FeatFlow
level 6): St 0.30184, C_D 3.16426–3.22739, C_L −1.02129–0.98657, Δp(t0 + T/2) 2.48322, and the
cycle C_D(t), C_L(t), Δp(t). Definitions in `reference_dfg.py` (U_mean = 2/3 U_m, D = 0.1).

- Channel walls and inflow/outflow are mesh patches (body-fitted), the cylinder is a `cylinder`
  body (noSlip) at (0.2, 0.2): only the cylinder is immersed. Inflow parabolic profile; outflow U
  zeroGradient, p = 0 (the do-nothing condition of the benchmark agrees for a developed profile;
  Δp is a difference and does not see the level).
- Mesh: background h = 0.01 (220 × 41), refinement by 2 in [0.05, 1.2] × [0, 0.41] (the channel
  walls and the near wake) and in nested boxes around the cylinder; D/h = 20, 40, 80 (tier 1), 160
  (tier 2) at the cylinder. The cylinder centre is not on a mesh line: the asymmetry that produces
  C_L is the benchmark's, and errors of the cut geometry show up in the small lift.
- 2D-1: ibmSimpleFoam to 10⁻¹⁰. 2D-2: ibmPimpleFoam from rest, Courant ≤ 0.5, to t = 30, the last
  cycle between minima of C_L evaluated by `cycle_statistics()`; Δt halved once at D/h = 80.
- Quantities: 2D-1 C_D, C_L, Δp, L_a (zero of u on the axis y = 0.2 behind the cylinder, minus
  0.25); 2D-2 St, C_D and C_L extremes, Δp(t0 + T/2), and the cycle against the FeatFlow cycle
  (plot).
- Tolerances at D/h = 80 (tier 1): 2D-1 C_D and Δp within 0.5 %, C_L within 5 %, L_a inside the
  interval, observed order of C_D ≥ 1.5 from 20, 40, 80; 2D-2 St within 0.5 %, C_D extremes within
  0.5 %, C_L extremes within 1 %, Δp within 1 %. At D/h = 160 (tier 2): C_D, Δp, St within 0.2 %.
- Diagnostic, not judged: pimpleFoam/simpleFoam on a body-fitted O-grid of the same resolution
  (the share of the deviation that belongs to the finite-volume scheme rather than to the IBM).
- Options: ibmConvection × mergeAlpha full product (§5).
- Stresses convection, traction and pressure at a curved wall with separation, the force
  integration, and the cut geometry through the lift. Relies on V2 and G9.
- Cost: 2-D, ≈ 0.1 M cells at D/h = 80; 2D-2 to t = 30 a few hours on 8 cores.

### V14 DFG 3D-1Z and 3D-3Z: cylinder across a square channel

Reference: 3D-1Z c_D = 6.18533, c_L = 0.009401 (Braack & Richter 2006); FeatFlow levels 1–4
(OpenFOAM in the same study, body-fitted, level 4: 0.06 % in c_D, 3.5 % in c_L). 3D-3Z: FeatFlow
level 4 c_D(t), c_L(t), c_D,max 3.2978, c_L,min −0.010999. c = 2F/(U_mean² D H), U_mean =
4/9 U_m.

- Channel [0, 2.5] × [0, 0.41]², all four walls body-fitted, cylinder axis z through (0.5, 0.2)
  spanning the full height: the immersed wall meets the body-fitted walls z = 0 and z = H. Cells
  with both a wall patch face and a cut face exist only here: before the run, G1 is extended by a
  cylinder crossing the domain boundary (Σ αV, closure Σ S_k = S_w in those cells).
- Mesh (as implemented, user 2026-11-15, finding 14): background H/n in y, z (n = 16, 24, 32, 48;
  2.5/round(2.5 n/H) in x), one level in [0.25, 1.4] × [0, H] × [0, H] and one more in the finest
  box [0.35, 0.85] × [0.05, 0.36] × [0, H], both symmetric about the channel centre: D/h = 15.6,
  23.4, 31.2, 46.8 (0.32, 1.06, 2.5, 8.5 M cells). Spec before: finest box [0.4, 0.75] × [0.1, 0.3]
  × [0, H], D/h = 16, 24, 32, 48 on HoreKa if the order is unclear.
- 3D-1Z steady ibmSimpleFoam; 3D-3Z ibmPimpleFoam t ∈ [0, 8], inflow 2.25 sin(πt/8), fixed Δt from
  Courant ≤ 0.5 at |u| = 3.75 (checked from the log; |u| = 3 gave Co 0.60), on D/h = 15.6, 23.4,
  46.8, and Δt/2 on 15.6 (user 2026-11-15: the Δt = 0.005 written before is Courant 2.3–3.5;
  D/h 46.8 user 2026-11-16, finding 15).
  Since 2026-12-17 (HPC budget D2, D3, D6): Courant ≤ 2, 2 outer correctors, p 1e-7 / U 1e-8;
  3D-3Z on D/h 46.8 only with `--finest` (its checks REPORT without it).
- Quantities: c_D, c_L; Δp between (0.45, 0.2, 0.205) and (0.55, 0.2, 0.205) reported (no sourced
  reference); 3D-3Z c_D(t), c_L(t), their extremes and the L2 difference to the FeatFlow series.
- Tolerances: 3D-1Z c_D within 1 %, c_L within 10 % at D/h = 46.8 (user 2026-11-15, finding 14;
  before: c_L within 5 % at D/h = 32); 3D-3Z c_D,max within 1 %, c_L,min within 10 % at D/h = 46.8
  (user 2026-11-16; FeatFlow level 2: 0.9 %, OpenFOAM level 3: 7.3 %), c_D,max order REPORT;
  c_L,min judged on the Richardson extrapolation from D/h 23.4 and 46.8 with the formal order 2,
  the finest mesh reported (user 2026-11-17, finding 18).
- Stresses 3-D cut cells on a singly curved wall, the junction of an immersed and a body-fitted
  wall, 3-D forces. Relies on V5; runs before V10 SPH (curvature in one direction before two).
- Cost: tier 2; 3D-3Z 6000 (D/h 15.6) to 28000 (D/h 46.8) steps, the finest on 8.5 M cells,
  128 ranks, about a day.

### V15 TMR 2DZP: turbulent flat plate (SA)

Reference: TMR SA verification (compressible M = 0.2: C_f(0.97) = 0.002706, C_D = 0.00286 on the
finest grid; incompressible FUN3D and SC/Tetra: C_f(0.97) = 0.002729, 0.9 % higher). TMR warns that
the SA of OpenFOAM (2014) did not match its equations: the primary reference is therefore
body-fitted OpenFOAM (simpleFoam + SpalartAllmaras, the model of ibmSpalartAllmaras) on the TMR
grids 137 × 97, 273 × 193, 545 × 385, and the TMR values check that reference.

- U = 1, ν = 2·10⁻⁷ (Re 5·10⁶ per unit length), plate x ∈ [0, 2], domain [−0.33333, 2] × [0, 1];
  inflow U = 1 and ν̃ = 3ν, top slip (TMR: moving it to 0.48 changes results < 0.2 %), outflow
  p = 0.
- IBM geometry on the TMR grid itself (tensor-product x_i, y_j): one copy of the first cell layer
  added below y = 0 and the grid shifted up by f Δy₁, so that the plate, a `box` body (noSlip) for
  x ≥ 0 below y = 0, cuts that cell with fluid fraction f = 0.25, 0.5, 0.75. The mesh bottom is a
  symmetry patch for x < 0, (1 − f)Δy₁ (≤ 2·10⁻⁶) below the plane of the plate. Body-fitted and IBM
  runs then share every mesh line but the wall row: the comparison isolates the wall treatment.
  Variant once: a freeSlip `box` for x < 0 at the height of the plate (two touching bodies; needs
  the G1 check that their common face is not a wall).
- Wall-resolved (y⁺ of the first fluid cell centre ≤ 1, wall law none and SA law) and wall
  function (the same grid coarsened in y to y⁺ ≈ 30–100 at the sample, SA law, compared with
  body-fitted Spalding/SA law at the same first-cell height). Tilted plate (STL body, freestream
  rotated by α, tan α = 1/10) with the wall function only, tier 2.
- Quantities: C_f(x), C_f(0.97), C_D (one side, reference length 2), u⁺(y⁺) at x = 0.97008 and
  1.90334, ν_t/ν at x = 0.97, max ν_t/ν(x).
- Tolerances, IBM against body-fitted on the same grid: wall-resolved C_f(0.97) and C_D within
  1 %, C_f(x) within 2 % on x ∈ [0.1, 1.9], max ν_t/ν within 2 %, spread over f within 1 %; wall
  function C_f within 3 %. Body-fitted against TMR incompressible C_f(0.97): REPORT (a model
  implementation difference, not an IBM error).
- Stresses the SA terms with the IBM wall distance and the wall law in a boundary layer whose
  thickness and sample y⁺ change along the wall (the channel V7 has neither), and the
  leading-edge singularity in a cut cell (excluded from the tolerance by x ≥ 0.1). Relies on V7.
- Cost: 545 × 385 = 0.2 M cells, steady SA, ≈ 1 h; tier 1 runs 273 × 193, f = 0.5, wall-resolved,
  IBM and body-fitted.

### V16 TMR 2DBC: turbulent bump in a channel (SA)

Reference: TMR SA verification on grids up to 1409 × 641: C_L = 0.02490, C_D = 0.003572 (C_Dp
0.000382, C_Dv 0.003191), C_f(0.6321975, 0.75, 0.8678025) = 0.005185, 0.006149, 0.002678 (CFL3D;
FUN3D within 0.3 %), C_p(x), C_f(x), u profiles at x = 0.75 and 1.20148, ν_t/ν at 0.75 (all
compressible M = 0.2). C_L, C_Dp and C_p of TMR are divided by the Prandtl–Glauert factor
1/√(1 − M²) = 1.0206 (user, 2026-11-28, finding 23; C_f and C_Dv raw): C_L 0.024397; the wall-resolved
body-fitted run then matches C_L to −0.03 % and C_p to 0.0011 (`reference_tmr.prandtl_glauert`).

- U = 1, ν = 1/(3·10⁶), wall x ∈ [0, 1.5] with the bump y = 0.05 sin⁴(πx/0.9 − π/3) on
  0.3 ≤ x ≤ 1.2 as an STL body (2-D extruded; leading edge as in V15), symmetry on the bottom for
  x ∈ [−25, 0) and (1.5, 26.5], top symmetry at y = 5, inflow ν̃ = 3ν, outflow p = 0. Immersed: the
  mesh bottom is a symmetry plane (1 − f) Δy below the cut flat wall; free-slip immersed boxes at the
  wall height ahead of x = 0 and behind x = 1.5 close the steps the wall ends would otherwise be
  (finding 23, user 2026-11-28); free-slip bodies are not in the SA wall distance.
- Wall-resolved IBM would need cells of 10⁻⁶ height following the bump (y⁺ ≤ 1 over a bump 0.05
  high): not feasible on a Cartesian mesh, so wall function only. Band around the wall
  x ∈ [−0.1, 1.6], 0 ≤ y − y_bump ≤ 0.08 with Δy = 4·10⁻⁴ (y⁺ ≈ 30–100 at the sample), Δx = 2·10⁻³,
  and Δy halved and doubled once (three meshes).
- Body-fitted reference: OpenFOAM with the same wall function on the TMR grid coarsened at the wall
  to the same first-cell height (as V8); body-fitted wall-resolved on the TMR 705 × 321 grid
  against the TMR values (REPORT, model implementation).
- Quantities: C_p(x), C_f(x), C_f at the three stations, C_L, C_Dp, C_Dv, u profiles, ν_t/ν at 0.75.
- Tolerances, IBM wall function against body-fitted wall function: C_p within 0.005 on
  x ∈ [0.1, 1.4], C_f at the three stations within 3 %, C_L within 2 %; C_Dp (≈ 10 % of the drag)
  reported. Against TMR wall-resolved: REPORT (wall-function model error).
- Stresses the wall law under curvature and favourable/adverse pressure gradient (the sample
  direction and distance on a curved wall, K13), between the flat plate and the NACA. Relies on
  V15.
- Cost: ≈ 0.2 M cells, steady SA, hours; tier 2.

## 12. Implementation (step 7.1, started 2026-11-06)

Driver `validation/suite/suite.py` (`list`, `run <ids>|gates|tier1 [--jobs n] [--quick]`,
`run <id> --reuse <case root>` to re-evaluate finished runs, `accept <ids>`, `report`); one
module per gate or case (`g1.py` … `v15.py`) with its setup, metrics, reference, tolerances,
the components stressed and relied on, and a regression tolerance against the accepted baseline
(`validation/suite/baseline/`). Results are keyed by the commit of the code under test (the last
commit touching `src`, `applications`, `tutorials`; suite-only commits keep the key), JSON in
`validation/suite/results/<commit>/`, case directories in `~/runs/suite/<commit>/<id>/` (never
overwritten: a rerun goes to `<id>.1`, …). Case copies take only the git-tracked files of a
tutorial (its directory may hold the output of a local run).

Errors against exact or reference fields are evaluated at the **value points** of the cells
(cell centre + `ibmValueOffset`: the group centroid of a linked cell; `ibmCentroidOffset` when
unlinked). Evaluating a linked cell at its own centroid shows an O(h) error that is not there
(Taylor–Couette linked u: order 1.39 at the centroids, 2.05 at the value points).

### Amendments to the tolerances of §3–§4 (after the first runs)

- **G1**: the fluid volume comes from sub-sampling (quadrature), not a discretisation:
  bounded (≤ 1e-4 of the body volume; observed 8e-5 2-D, 1.3e-5 3-D) instead of an order; the
  order ≥ 1.8 is required of the wall area (observed 1.9–4.0).
- **G2**: GL and GQ unlinked only (with linking a group has one gradient, the per-cell test of
  `ibmOrderTest` is undefined: a linking-aware GL check is missing; the linked pressure gradient
  is tested in the flow by G3 and V1). GQ (first order with geometric noise, pair orders 0.93,
  1.01, 0.73) fitted over all four meshes, ≥ 0.8.
- **G6**: the budget is judged per step; a step whose scalar solve hits maxIter is reported
  apart (`galilean_zeroFlux`, t = 11.925, the known case of `doc/secondOrderStudy.md`).
  Regression (2026-11-11, user decision): the budget errors are round-off (10⁻¹²–10⁻¹⁰), so a
  relative tolerance flags noise (2b1adc3: steady 9.1e-11 -> 4.1e-11 = 9 units at 5 % + 1e-12);
  tolerance 5 % + a tenth of the metric's gate (10⁻¹⁰ transient, 10⁻⁹ steady).
- **G7** (2026-11-11, user decision): force and moment per body, |F − F_base| ≤ 10⁻⁶
  max(|F_base|, |M_base|/L), |M − M_base| ≤ 10⁻⁶ max(|M_base|, L |F_base|), L the largest distance
  of the body's wall cells from their area centroid. The force-only relative check failed on
  Taylor–Couette, whose net force is a cancellation (|F| ≈ 4e-8 against a torque of 0.28: 2b1adc3
  changed it by 5e-13 = 1.3e-5 relative, 3e-12 of the load scale). Baselines from before store no
  moments: the moment is then reported, and this run's moment sets the force scale.
  G7 re-accepted from 8d416fd (2026-11-14, user decision) to store the moments; its forces equal
  the e7d742a baseline within 1e-8 of the load scale.
- **V12** (2026-11-12, user decision): St is regressed only where the wake sheds (α < 1.9, the
  rule of the St reference check); at α = 2 the lift decays (C_Lrms 0.005) and its dominant
  frequency jumped 0.364 -> 0.410 between 31d1827 and 2b1adc3 with C_Lrms equal to 4e-5.
- **V5, V12, V13 re-accepted from 8d416fd** (2026-11-14, user decision). At 5d9caa5, V12 α = 2
  D/h = 40 depended on the decomposition (C_Lrms 0.148 with the old one, 0.020 with the link
  constraint). The flux of a processor face between two linked-group masters is stored on both
  ranks; the projection cannot remove a difference between the two copies, and
  `cutCellGeometry::ddtCorr` fed it back with gain interpolate(rAU)/Δt > 1 (rAU ≈ Δt/(1.5 ᾱ) in a
  merged small-α group), so it grew from round-off by ~10 % per step. 8d416fd puts the old fluid
  fraction (group mean) in ddtCorr, the coefficient of U⁰ in ddt(α, U) as ρ in the compressible
  ddtCorr(ρ, U, φ), and makes the flux of processor and cyclic faces single-valued after the
  pressure correction (`syncCoupledFlux`, ibmPimpleFoam and ibmSimpleFoam). α = 2 D/h = 40 to
  t = 150: serial, old and constrained decomposition agree (C_D 0.31028, C_L −5.14907, C_Lrms
  0.04917). All transient results change at the discretisation level, every coarse-mesh value
  towards the reference: V5 2D-2 D/h = 40 C_Lmax 0.9946 -> 0.9904 (0.9866); V12 α = 1 D/h = 40
  C_D 1.140 -> 1.123 (1.084), α = 2 D/h = 40 C_D 0.355 -> 0.311, D/h = 80 0.2934 -> 0.2924 (0.29);
  V13 D/h = 40 c_d 2.141 -> 2.121 (2.09). Exception: V12 α = 1 D/h = 40 St 0.1923 -> 0.1928
  (0.1921). Changes are 1–2 % at D/h = 40 and below 1 % on the finer meshes; every check against
  the references passes. Gates, V1–V4, V7 and V15 pass against their baselines (steady and
  G7 tutorial results unchanged within 10⁻⁸).
- **G7 and V2 re-accepted from 2190505** (2026-11-15, user decision; 2194276): zero shear on by
  default. V2 free slip 2.8403, 2.9155, 2.9877, 3.0108 -> 3.9641, 3.9895, 3.9974, 3.9990
  (N = 41 … 321; body-fitted stress-free 4.00318 at M = 256, −0.105 % at N = 321, observed order
  2.4), no slip unchanged within 1e-12; the free-slip V2 check is now against the stress-free
  drag with the no-slip tolerance 0.3 %. G7: `cylinderRe1_pimple_freeSlip` Fx 0.3593 -> 0.4924
  (+37 %), `twoCylinders/smallFreeSlip` 0.1972 -> 0.2736 (+39 %) and its no-slip neighbour
  `bigNoSlip` 0.6425 -> 0.6243 (−2.8 %: Ubar fixed, driving gradient 0.07136 -> 0.07630, the
  summed Fx equals gradient × fluid volume before and after); the spanwise moment of the
  symmetric free-slip cylinder −3.4e-16 -> −3.9e-10 (1e-8 of its scale, solver tolerance); 11
  out-of-plane round-off values (≤ 1e-18) from 361c23c. G1–G6, G8, G9 bit-identical.
- **G7, G9, V2, V5, V12, V13 re-accepted from 8c6cc10** (2026-11-19, user decision; dc26911):
  ibmConvection upwind implicit on the corrected faces (finding 19, merged 34f4e3d). Every
  accuracy check passes; the regression shifts come from the convective diagonal in Rhie–Chow
  (rAU = α_U/A steady, 1/A transient) and fall about tenfold per refinement (finding 19 lists
  them). G1–G6, G8, V1, V3, V4, V7, V15 pass against their baselines.
- **V6 accepted from 8c6cc10** (2026-11-20, user decision): PASS, f/Re at eps/eps* 0.9 REPORT
  (finding 21). Mixed code versions: the points from 2190505, the Re 128 triplet (d/h 32, 48, 64,
  eps/eps* 0.4) and its mergeAlpha 0 point from 8c6cc10 (the fix moved f/Re there by ~1e-5
  relative); runs `~/runs/suite/2190505/V6`.
- **Tier 1 on HoreKa 2, OpenFOAM v2506; V12 re-accepted from it** (2026-11-21, user decision: tier 2
  runs on v2506). Every check against exact and reference data passes; regression PASS for G1–G9,
  V1–V5, V7, V13, V15 against the v2412 baselines (V1 0.97, identical to the v2412 run). V12 differs
  from v2412 by ~1e-3 relative in the shedding statistics (α = 2 C_L,rms 11× the rtol 1e-4) and in
  the α = 0 mean C_L, C_M (zero by symmetry, ~1e-4, relative tolerance). Baseline V12 from
  `results/8c6cc10_hk2v2506` (`accepted_from` in the baseline JSON); runs
  `hk2x86:/hfs2/work/workspace/scratch/ka_xt8786-ibm/suite_hk2/8c6cc10`.
- **V12 regression tolerance on the load scale** (2026-11-21, user decision, 991193b): the force and
  moment coefficients regress against |c − c_base| ≤ 1e-4 |c_base| + 1e-4 max(|C_D|, |C_L|, |C_M|)
  of their run, like G7; St keeps the relative 1e-4. The α = 0 mean C_L, C_M are zero by symmetry and
  a relative tolerance on them measured round-off. With it the v2412 run against the HoreKa 2
  baseline and the reverse both PASS (0.93, worst α = 0 D/h 80 St).
- **V7 tier 2** (2026-11-21, user decisions; `suite.py run V7 --tier2`, 365f197 … ef15810; run 8c6cc10
  on io2, v2412, `~/runs/suite/8c6cc10/V7.1`). Cut fractions f = 0.01…0.5 (wall-resolved) and
  0.05…0.5 (uniform wall-function meshes h⁺ ≈ 10, 30, 90), linked and unlinked; walls inclined at
  tan α = 1/8, 1/4, 1/2, 1 (three lattice offsets, unlinked only wall-resolved); options on the wall
  inclined at 1/4 (ibmConvection off, also unlinked; ibmConvectionWallLaw on; wallFunction none,
  also aligned): aligned, ibmConvection and ibmConvectionWallLaw are bit-identical to the defaults.
  Tolerances on u_τ against the wall-resolved body-fitted channel: wall-resolved 0.5 % (options
  included); h⁺ 30 and 90 defaults within 2 % and closer than the body-fitted Spalding wall function
  on the same mesh; h⁺ 10 (finding 22) and off-default options on wall-function meshes REPORT.
  Stationary in tier 2: u_τ changes ≤ 1e-4 over the last 10 % of the iterations (tier 1 keeps
  1e-10 over 100: round-off in 2-D). Inclined wall-resolved runs 200000 iterations without
  residualControl; the rest 60000 with it (200000 changed nothing on the wall-function meshes and
  cost 17 h against an unreachable 1e-14 solver tolerance). Result: 75 judged PASS, 35 REPORT;
  wall-resolved within 0.10 %, wall functions within 1.3 % (body-fitted 8.3 %, 4.3 %), h⁺ 10
  0.4–5.4 % (body-fitted 12.7 %). ibmConvection on is better on every mesh; ibmConvectionWallLaw
  helps at h⁺ 10 (+0.85 % against +4.5 %), hurts at h⁺ 30 (−2.84 %), stays off. Baseline: rerun on
  HoreKa 2 (v2506, job 140998, 16 cores, 1 h 57 min): same PASS/REPORT, all 115 u_τ within 1.1e-7
  relative of io2; V7 baseline (tier 1 + tier 2) accepted from it (user, 2026-11-22, 0d43d84). Same-host cost benchmark postponed until AMR.
- **V15 tier 2** (2026-11-22/23, user decisions; c22eaa6, 37fb138, 843c612; HoreKa 2, v2506, job
  141216 on 24 cores, 4 h 08 min). C_f(x) of the immersed plate from `ibmWallShear`, now a
  registered field written with the solution (87d4ddb; before, runs ended by `residualControl` never
  had it). Tilted plate dropped (user, 2026-11-22: V7's inclined walls and the V16 curved bump cover
  the wall function on walls not aligned with the mesh). Wall-function meshes: the 273 grid with a
  uniform layer ending on the first TMR line of spacing ≥ h, h⁺ 29.3 and 87.7 (V7 levels), stretch
  ≤ 1.069. Wall-function tolerance (user, 2026-11-22, as V7): C_f(0.97) and the drag within 3 % of
  the wall-resolved body-fitted 273 run and closer to it than body-fitted Spalding on the same mesh;
  C_f(x) on 0.1–1.9 REPORT. The drag check takes the **viscous** C_D (user, 2026-11-23): the
  body-fitted C_D is purely viscous, while the immersed plate box adds pressure drag on its
  leading-edge face, (1 − f)Δy₁ high in the fluid sliver ahead of the plate: 1.23, 0.55, 0.15 % of
  C_D at h⁺ 90 and f 0.25, 0.5, 0.75 (≤ 0.18 % at h⁺ 30), which made the total C_D at h⁺ 90, f 0.25
  +3.06 % (viscous +1.83 %). Total C_D with C_Dp and the comparison with body-fitted Spalding are
  REPORT: immersed and Spalding differ by 4–10 % (immersed C_f(0.97) +0.4–0.8 % against Spalding
  +5.5 % at h⁺ 90 and +11.8 % at h⁺ 30), a Spalding-on-this-mesh error, so the wall-resolved
  comparison stays the check (the user's rule: only if immersed and body-fitted wall functions were
  coherent would the deviation be a wall-function error and the check be against Spalding). The 545
  runs reached the 40000-iteration cap with Uy 1.5·10⁻⁸ against 10⁻⁸, residuals falling
  geometrically: cap 80000 on that grid (37fb138), rerun job 141394. HoreKa 2 down until
  2026-12-05: rerun locally instead (istmeridanus, v2506, code 22942d4, 24 cores, chunked 4 h run /
  4 h pause by SIGSTOP/SIGCONT, `~/Codes/tools/chunkrun.sh`; 61317 s CPU): all 37 runs converged
  (545 in 41500–41700 iterations), 110 PASS, 53 REPORT, within 1.4e-5 (C_f(0.97)) and 2.6e-5 (C_D)
  of job 141216. Baseline accepted from it (user, 2026-11-24, c911ae4).
- **V16** (2026-11-23/24; 535f80a, af52f90, 3beec86; local, v2506, HoreKa 2 down). The first pass
  capped SIMPLE at 40000 iterations and left 7 of 9 runs unconverged. Runs now continue from their
  latest time up to 120000 iterations and count as converged by `residualControl` **or** stationary
  (C_L and C_D within 1e-4 relative over the last 10 %, as V7 tier 2); the body-fitted forces are
  written every step for that history. At 120000: bf_h67, ibm_h67 (and its options) and ibm_h133
  converged; bf_h133 stationary (1e-8). ibm_h33 still converging geometrically (U residual ×0.7 per
  10000 iterations, C_D fixed to 3e-8, C_L moving 4.2e-4 over the last 10 %, extrapolated +0.3 %):
  cap 240000 on the h33 band (user, 2026-11-24, 3beec86). bf_h33 is a period-2 cycle of body-fitted
  `simpleFoam` with Spalding (C_D ±0.11 %, C_L ±3e-5, p residual 1.3e-3 flat). The wall-resolved 705
  run (bf_wr) is still converging slowly towards its 120000 cap. ibm_h33 then converged by
  `residualControl` at 225356 (C_L 0.024872, +0.1 % on 120000). bf_wr did not settle (C_L still
  falling ~3e-5 per 5000 at 120000, extrapolated −1.9 %; GAMG for U and nuTilda no faster: the outer
  SIMPLE iteration is the slow part). Decisions (user, 2026-11-24; 6f76f05, 5031316, 677fe61):
  the **TMR CFL3D finest-grid values are the wall-resolved reference**, bf_wr is REPORT and outside
  the convergence check; a **bounded cycle counts as stationary** (window-half means within 1e-4,
  swing < 0.5 %), evaluated at the window mean of C_L, C_Dp, C_Dv (bf_h33: swing 0.21 %); C_L (2 %),
  C_f at the three stations (3 %) and C_p (0.005, max over 0.1–1.4) of the immersed wall function
  must be **no worse than body-fitted Spalding**: PASS if within the tolerance of TMR, or closer to
  TMR than Spalding on the same band, or within the tolerance of Spalding (coherent: a wall-function
  error, the user's rule of 2026-11-23). Immersed vs TMR / Spalding vs TMR (%): h33 C_L −0.1/−1.6,
  C_f +6.8/+13.9, +2.7/+13.2, +13.8/+17.5; h67 C_L +1.9/−2.2, C_f +2.3/+7.1, +3.7/+9.3,
  +11.9/+16.6; h133 C_L +6.1/−2.8, C_f −2.2/+2.3, +2.8/+8.0, +19.1/+16.5; C_p 0.0177/0.0200,
  0.0177/0.0182, 0.0261/0.0170 (bf_wr 0.014). Result: all PASS except **h133 C_L and C_p** (h⁺ ≈ 133,
  the coarsest band: the immersed wall function is worse than Spalding there), a finding to
  investigate. Downstream of the bump (x = 0.87) both wall functions are 12–19 % off TMR and agree
  within 2–4 %: a wall-function limitation in the adverse pressure gradient. bf_wr (REPORT) was
  continued in the background to 480000 iterations (draco, chunked, finished 2026-11-27): stationary,
  C_L 0.024391 (−2.0 % from TMR), C_D 0.0036031 (+0.9 %). No V16 baseline (finding 23 open).
- **V16 rerun** (2026-11-28/29, key 4139c3c, suite b3c1c90, tree `~/Codes/openFoam.ibm.docs/v2506c`,
  `~/runs/suite_v2506/4139c3c/V16`, draco, chunked, 66647 s; the body-fitted runs copied from 87d4ddb
  without processor directories, as they use no IBM code). After finding 23 (Prandtl–Glauert reference,
  free-slip boxes, fixes e6d8b5e, 30050b4, 4139c3c): all checks PASS. Immersed / Spalding vs TMR (%,
  C_L with the PG factor): h33 C_L −0.50/+0.44, C_f +6.8/+13.9, +2.7/+13.2, +13.8/+17.5; h67 C_L
  −0.77/−0.23, C_f +2.3/+7.1, +3.7/+9.3, +11.9/+16.6; h133 C_L −1.05/−0.83, C_f −2.1/+2.3, +2.8/+8.0,
  +19.0/+16.5; max |C_p − C_p,TMR| 0.0056/0.0066, 0.0042/0.0047, 0.0052/0.0035 (bf_wr 0.0011): h67
  within 0.005 of TMR, h33 closer to TMR than Spalding, h133 within 0.0025 of Spalding (coherent).
  Iterations: ibm_h133 15997, ibm_h67 60201, ibm_h33 225882 (residualControl). Options at h67
  (REPORT): C_f(0.868) +18.5 % without ibmConvection, +3.1 % with the wall law in the convective flux.
  V7 and V15 tier 1 on 4139c3c (eridanus, v2506) PASS, regression ~0. **Baseline accepted from
  4139c3c** (user, 2026-11-29, cbcb8f0).
- **STL level set** (2026-11-30, c41af04, from the NeoN session): the nearest triangle of a
  `triSurfaceMesh` from a bounding-volume hierarchy (median split, 4 triangles per leaf) instead of the
  triSurfaceMesh octree, which on extruded (2-D) surfaces stays a few levels deep and searches nearly
  every triangle; moving bodies query in the body frame. Bit-identical old vs new (v2506: V16 h133 on
  8 ranks, the oscillating STL cylinder serial and on 4 ranks); setup of V16 h133 696 → 16 s. Tier 1
  at c41af04 (eridanus, v2412): G1–G9, V1–V4 PASS; the rest not run (eridanus down, the cases use no
  STL body).
- **Merge of feature_free_motion** (2026-11-30, b95fa3a, no conflicts; draco, v2412,
  `~/runs/merge_b95fa3a`): G1–G6, G8, G9 PASS; the V6G gate G1 reproduces its baseline exactly (static
  drag and the four terminal velocities). G7 FAIL by a hair: galileanTranslating force 1.20e-6 of
  the baseline (tolerance 1e-6; oscillatingCylinder 6.9e-7, cylinderRe1_pimple 2.6e-9, steady
  tutorials ≤ 1e-10). The feature_free_motion tree alone gives the same numbers, so it comes from that
  branch, most likely 13e83a8 (ibmMeanVelocityForce increments in H, effective in transient flow).
  **G7 re-accepted from b95fa3a** (user, 2026-11-30, f2f8050). Rest of tier 1 on HoreKa 2 after
  2026-12-05.
- **Parallel start-up and SA with moving bodies** (2026-12-01, found by the NeoN port session's
  reference runs): 500624f (halo values of H after the ibmMeanVelocityForce increments: mergeAlpha 0
  strip, 2 ranks against serial 3.7e-6 → round-off), 1deeb0d (patches of ν̃, the scalars and, with
  moving bodies, U and p evaluated after reading: decomposePar writes the serial face values on a
  processorCyclic patch), 538bf9f (f_w from max(ν̃, 0) with SA-neg: |r| > 4e8 overflowed pow6(g) in a
  just-covered cell), 69fa1cf (the wall distance of the turbulence models follows the geometry:
  OpenFOAM updates it only when the mesh moves; the oscillating cylinder with SA crashed at t 0.875,
  with the distance frozen ν̃ was 63 % off). New gate **G10** (bb577ba). Gates bit-identical.
- **Merge of feature_bdf2** (2026-12-02, aa49a6d; gates G3/G4/G6/G7/G9/G10 and the V6G gate
  bit-identical to before the merge). Backward (BDF2) for moving bodies: α^{n−1} = α^{n+1} −
  (Δt + Δt₀) S/V so that the backward coefficients reproduce Δt S; `ddtCorr` in backward form with
  the face fractions two steps back; free bodies with BDF2; `ddtPhiCoeff` (PIMPLE); faces whose wet
  fraction changed by more than 2× count as just opened (d0d7f9e: V6G Re 128 diverged without).
  Findings on the oscillating cylinder (`~/runs/bdf2`): the Rhie–Chow part of the face flux keeps
  backward first order unless `ddtCorr` carries the full old flux (`ddtPhiCoeff` 1), which moves the
  Δt → 0 limit after the impulsive start by a spatial error (20, 5.4, 1.3 % at R/h 8, 16, 24); the
  order then falls 2.05 → 1.78 → 1.53 at small Δt, held at ~6e-5 of the force by linked-cell switches
  (user, 2026-11-30: accepted, continuous linking is a spatial change). Follow-ups: 6f670bd (finding
  38), e8b845a (`ddtPhiCoeff` default 1 with backward, −1 with Euler as before), c04aea1 (scalar budget
  of the summed BDF2 equation; the Euler budget left 2e-7…1e-5 per step with backward), 10cced7
  (oscillatingCylinder, freeStreamTranslating, galileanTranslating and the three moving scalar
  tutorials on backward with `ddtCorr`; user, 2026-12-02), ffe90d4 (finding 39). Euler stays
  available and gated: G4 runs an Euler copy with `ddtCorr` (1.6e-13; the tutorial 1.1e-13), G6 runs
  the moving cases once more with Euler without `ddtCorr` (f15090a; ratio backward/Euler 1.08, 2.25,
  1.43, reported without verdict: both set by the solver tolerance, 100× smaller at 1e-14), V3 sets
  Euler without `ddtCorr` (`common.set_time_scheme`), V6G stays Euler. Gates G1–G10, V3 and the V6G
  gate PASS at ffe90d4. **G7 re-accepted from ffe90d4** (user, 8b4f628: oscillatingCylinder force
  2.2e-3 of its load scale, galileanTranslating 4.8e-4), **G6 and V3 re-accepted from ffe90d4**
  (user, 95e0c0b): the G6 FAIL (1.075) compared backward with the old Euler value under the same key;
  the Euler runs equal the old values within the tolerance (1.075e-10 vs 1.019e-10, 6.78e-11 vs
  6.15e-11, 3.48e-10 vs 3.71e-10). The V3 drift (finding 42) is 13e83a8.
- **V6G with BDF2** (Re 128, ε/ε* 0.4, from the settled Euler state at t 12 to 17, backward with
  `ddtCorr` and `ddtPhiCoeff` 1, draco 32 ranks, `~/runs/bdf2/v6g128/{dt,dth,dtq}`; before 6f670bd and
  ffe90d4, whose errors touched only the first steps and the dt/4 restart at t 13, outside the
  window): Ω 0.86398, 0.83637, 0.83260; f/Re 0.21527, 0.19994, 0.19883; β 0.73500, 0.71740, 0.71633;
  V 1.637140, 1.637748, 1.637806. Observed order Ω 2.9, f/Re 3.8, β 4.0, V 3.4: monotone from above,
  not yet asymptotic. Extrapolated Ω ≈ 0.832; BDF2 +3.8, +0.5, +0.07 %, Euler −7.1, −3.4 % at dt, dt/2
  (Euler Richardson 0.8356). Euler with `ddtPhiCoeff` 1 (dtE1) equals Euler within 0.03 %: the shift is
  the scheme. Time-converged lab frame against the steady sphere frame on the same mesh: Ω −1.1 %,
  β +2.4 % (finding 28). Settle drifts at dt/2, dt/4 0.13–0.20 of the tolerance in Ω, β. V6G itself
  stays Euler (baseline 554da12). Cost ≈ 640 core-hours (four runs).
- **V6G** (2026-11-25/28, branch `feature_free_motion`, module `v6g.py` there, OpenFOAM v2412; key
  72ee6a3, suite db7602b, `~/runs/suite/72ee6a3/V6G`, draco, chunked). V6 in the laboratory frame: the
  pipe still, the sphere free along x and about z (implicit coupling), transverse position held; the
  settled time average must reproduce the V6 balance at the same point and mesh. Points rigid d 0.4,
  d/h 32 (V6 h80 mesh refined over the whole length, 408480 cells): Re 2 ε/ε* 0.4, 0.9, Re 128 0.4,
  ρ_s/ρ 1; at Re 2 0.4 also ρ_s/ρ 0.5 implicit and 2 explicit. Gate G1 (V6G): free sphere under a
  constant force in the Stokes box, terminal velocity within 0.02 % of the static drag (implicit
  ρ_s/ρ 1, 0.5, 0.1, explicit 10), dt scan first order. User decisions: production half the V6 step at
  Re ≤ 8 (ν dt/h² ≈ 4), the V6 step at Re 128; outer correctors to a p residual 1e-5 (cap 60; 1e-4
  left 0.0024 in f/Re at Re 2), couplingTolerance 1e-6, finalOnLastPimpleIterOnly; settle-based end
  in segments, settled when the halves of the window (last third) of V, Ω, β (relative) and f/Re
  (absolute) agree to 0.1 of their tolerances (2026-11-27, db7602b; the first criterion, 5e-4 on the
  driving gradient, let β drift ~5 % and ended Re 128 at T 7.5); judged on the Richardson estimate
  2X(dt/2) − X(dt) (dt/2 from the settled production run) against the V6 balance recomputed on the
  V6G mesh (V6 refines only near the sphere: f/Re up to 0.01 apart); tolerances V, Ω 0.5 %, f/Re
  ±0.01, β 2 %; Re 128 Ω and β REPORT; BDF2 for the moving IBM later, as its own step. Result PASS
  (39 checks): Re 2 0.4 V 0.000 %, Ω −0.016 %, f/Re +0.0005, β +0.016 %; Re 2 0.9 V +0.008 %,
  Ω −0.015 %, f/Re −0.0027, β −0.019 %; Re 128 V −0.054 %, f/Re +0.0036, Ω −0.67 % (R), β +3.1 % (R:
  0.703 at dt, 0.712 at dt/2, towards the transient static frame 0.713, away from the steady 0.6996,
  finding 28). Variants within 5e-6 (V, Ω) and 4e-4 (f/Re) of production. Baseline accepted from
  72ee6a3 (user, 2026-11-28, 554da12 on feature_free_motion). Findings 24–30.
- **G8**: cylinder drag (the lift is zero by symmetry, solver noise) and the channel driving
  gradient u_τ², each run required stationary (the gradient changes ≤ 1e-10 over the last 100
  iterations): `residualControl` cannot trigger in this 1-D problem (the Uy and p residuals are
  normalised by ≈ 0 and stay O(0.1) at the converged state). Same criterion in V7.
- **G9**: u L2 over all fluid cells and p L2 in the interior (farther than 0.1 from the outer
  faces) ≥ 1.8; the pressure where the immersed wall meets the outer boundary, max norms and the
  options are reported. Outer boundary: exact U on every face (outflow faces scaled by 1 + O(h²)
  so that the θ-weighted boundary flux closes), p zeroGradient (fixedFluxPressure is evaluated
  before the solver sets it).
- **V1**: u L2 ≥ 1.8 linked and unlinked; p reported (the cut-cell pressure converges below
  second order, open: `doc/secondOrderStudy.md`).
- **V2**: no slip within 0.3 % of the body-fitted M = 256 drag (5.83958); free slip (zero
  shear, the default since 2190505) within 0.3 % of the body-fitted stress-free drag (4.00318,
  M = 256); before, reported against slip (3.04843) and zero shear. Richardson lines are nan:
  `common.richardson` needs equal refinement ratios (N = 41 … 321: 1.976, 1.988, 1.994).
- **V3**: the notebook implements the method of 2026-09 (first order, unlinked, no convective
  correction). With those options the force history now differs from it by 2.5e-3 (2e-5 on
  2026-09-08; finding 5): reported, as are the defaults and the Galilean equivalence, until the
  reference is regenerated; the independent moving-body reference is V13.
- **V5**: mesh family k (background 0.01/2^k, two nested levels: D/h = 40, 80, 160); 2D-2 from
  rest to t = 16 on 8 ranks, PCG (GAMG stalls on the linked cut-cell pressure: near 1e-6 with
  the default agglomeration, near 2e-9 with pair agglomeration), statistics over the last 3 s.
  2D-1: CG preconditioned by GAMG with the DICGaussSeidel smoother (DIC-PCG hits maxIter 1000 short of relTol
  0.01 at D/h = 160: 24 s per iteration against 3.5 s; 13 iterations per solve); D/h = 160 on 8
  ranks (5661 SIMPLE iterations at D/h = 80; 20335 at D/h = 160). Pressure difference from a
  quadratic least-squares fit over the fluid cells within 4 h of each point (within 2.5 h: ~10
  cells for 6 coefficients, 11 % low). 2D-2 with 3 PIMPLE outer correctors (finding 6).
- **Linear solvers of the immersed cases** (2026-11-11, `doc/crossProcessorLinksHandout.md`):
  the pressure of linked cells needs the incomplete-Cholesky smoother (DICGaussSeidel), not pair
  agglomeration; GAMG with Gauss-Seidel stalls. Steady immersed cases use CG preconditioned by
  GAMG(DICGaussSeidel) for p and smoothSolver for U and nuTilda, linked or not. Correction
  (2026-12-04): the point Gauss-Seidel smoother stalls on linked cells for nuTilda (and often U):
  NACA 0012 h 8·10⁻³, every nuTilda solve at the 1000-sweep limit (2 sweeps with mergeAlpha 0,
  2 with the DILU smoother, 1 with PBiCGStab-DILU); V15 at v2506 87d4ddb: every nuTilda
  solve on the wall-resolved h30 and h90 meshes, 2 % on the 137 mesh; V16 0.3–2.6 %. The NACA
  tutorial uses PBiCGStab with linkedGroup/DILU since then: converged SA at α 10°, h 8·10⁻³,
  C_l 0.731116 and C_d 0.0429685 as with Gauss-Seidel (differences 2·10⁻⁶ and 2·10⁻⁷ relative),
  2079 instead of 2286 iterations, 56 s instead of 296 s on 4 ranks. V15 and V16 (immersed)
  likewise since 2026-12-04 (user): V15 h90 viscous drag equal to 8·10⁻⁹, fields to 4·10⁻⁸, 38 s
  instead of 386 s; the IBM times of the cost chapter before that include the stalled sweeps.
  Stock simpleFoam body-fitted references on the smooth V15/V16 grids depend little on α_U
  (finding 43: wall shear integral ≤ 1.4·10⁻⁵, locally ≤ 3·10⁻⁴ for α_U 0.5–0.9). A linked group
  split over processors slows every solver (V5 D/h 80, 12 split groups: 46 instead of 6.5
  iterations per solve), so decomposed static cases (V5, V12, NACA) keep each group on one
  processor: `ibmSetGeometry -linkZone` and `preserveFaceZones` in decomposeParDict. All
  immersed cases with a Krylov solver (V5, V12, V13, V15, the cylinderRe1, AMR and NACA
  tutorials) wrap their preconditioners in `linkedGroup`, which is its base where no group is
  split. G8 and the moving-body V13 are decomposed without the constraint and rely on it
  (2026-11-11, README §4), with which split groups no longer cost iterations: V13 D/h = 40,
  DIC-PCG 206 to 207 iterations per solve with 1 to 10 split links (204 with none; 276 to 535
  and the limit of 1000 without the wrapper), PBiCGStab-DILU for U 4.3 to 4.9 (8.5 to 57; 3.1
  with none). V13 uses GAMG (coarsest level to relTol 0.01) as the base since
  2026-11-12: DIC-PCG ran into maxIter 1000 at D/h = 160, split groups or not. Its c_d and c_i
  move by up to 6e-5 with the base: at these tolerances the pressure solver sets the fifth
  digit (D/h = 40: DIC 2.14122, GAMG 2.14117, with tolerance 1e-12 and relTol 1e-4 2.14118 and
  2.14117).
- **V12, V13**: nested static refinement (h0 = 3.2, 7–9 levels), 8 ranks; V13 at Courant ≤ 0.8.
- **V15**: tier 1 judges C_D against body-fitted and reports the body-fitted C_f(0.97) against
  TMR; tier 2 (87d4ddb) has the immersed C_f(x) from `ibmWallShear`. Leading edge half a cell (5e-4)
  downstream of the mesh line x = 0.

### Findings

1. ~~G8: the linked wall-resolved SA channel depends on the decomposition~~ **resolved
   (5008932): not the method, the iteration.** With ν̃ relaxed by 0.9 SIMPLEC ends in an exact
   two-iteration cycle of the driving gradient, body-fitted (6.5e-5) and immersed (2e-4 to
   6.9e-4) alike; where it stops, and in parallel the cycle itself (the Gauss–Seidel smoothers
   act per processor), set the "result". With ν̃ 0.7 (U 0.9) both converge to round-off (Ux, ν̃
   residuals 1e-15), serial = 4 = 6 ranks to 12 digits (G = 0.00296311949746), and the
   immersed walls (f = 0.3) match the body-fitted channel to 1.8e-5 (0.16 % closer than the cycle
   values). `tutorials/turbulence/channelSA/makeCase.py` now writes ν̃ 0.7; its body-fitted
   cases had also been given the `cutCellCorrected` schemes since de164be (af25a0b).
2. ~~G9: pressure at the junction of an immersed wall with the outer boundary~~ **resolved
   (6619272 level wall, e7d742a 45° wall).** Did not
   converge (max |p − p_exact| ≈ 0.07 at N = 20…160 where the level wall meets the outflow
   boundary; body-fitted corner 2e-3 and converging). Relevant to V14 (cylinder spanning the
   channel walls) and V15 (plate meeting the outflow).
   **Level wall: the gate's boundary data.** A cut outer face carries theta U_b.S; G9 took U_b
   at the geometric face centre, which at f = 0.5 lies on the wall (U_b = 0: the wet half of the
   face carried no flux) and at f = 0.1 behind it: an O(1) mass defect of the corner cell at
   every N. With U_b at the centroid of the wet part the junction max converges (f = 0.5: 2.1e-2,
   8.0e-3, 4.0e-3, 2.3e-3; f = 0.1: 3.8e-2 ... 3.8e-3; was 0.07). A fixedValue on a cut face is
   the value over its wet part (README). **Open: the 45° wall** where it meets the top (inflow)
   boundary in an acute (45°) fluid wedge: one small cut cell (alpha 0.19 at N = 160) at
   -1.5e-2, -1.8e-2, -2.6e-2 (N = 40, 80, 160), the same without linking and without
   ibmConvection; with the exact p prescribed on the outer faces too (instead of zeroGradient)
   -1.1e-2 at every N. Its neighbours and the obtuse (135°) junction at the bottom converge
   (1.6e-3); the L2 norms and force orders are unaffected. Not V14/V15 (right-angle junctions).
   **45° wall: the boundary gradient of cut cells (e7d742a).** A fixedValue patch differences
   v_b − v_P over the mesh delta (cell centre to face centre), but v_b is the value at the
   wet-face centroid and v_P at the value point (fluid or group centroid): where the offset has a
   component normal to the boundary the viscous flux of the face is wrong by an O(1) factor
   (right-angle junctions: the offset is parallel to the boundary, no error). `cutCellCorrected`
   now corrects fixed-value faces of non-coupled patches like the internal ones, with
   d = x'_f − x_v. Junction cell: u error 6.6e-3, 1.9e-3, 3.9e-4 (N = 40, 80, 160; was 3.2e-2,
   1.7e-2, 7.8e-3), p error 1.8e-2, 1.2e-2, 5.4e-3 (first order like every zeroGradient-p
   boundary cell, e.g. the top-left corner 8.0e-3, 4.0e-3, 1.9e-3); with the exact p on the
   outer faces the junction is no longer the maximum (1.4e-2 ... 1.7e-3, top row). G1–G8 and
   every tutorial force bit-identical.
3. ~~G9: wall at 45°: interior p max norm stalls near 6e-3~~ **resolved (e2a9780): it is finding
   2.** The 45° wall meets the bottom of the Hiemenz box at x = -0.465, 0.135 from the left face;
   the "interior" excluded the faces other than the bottom, so the junction counted. The max
   error at N = 80, 160 sits within 0.007 of the bottom. Interior = 0.1 from every outer face but
   a body-fitted wall: p Linf 2.8e-2, 6.9e-3, 2.1e-3, 5.1e-4 (order 1.88, was 0.06).
4. ~~G1: the wall area depends on nSubSamples~~ **resolved (f562ca6): cut cells closed by the
   sampling.** The wall area comes from the exact face fractions (closure), not from the samples;
   but a cut cell whose fluid is smaller than one sample got alpha = 0 and was closed like a solid
   cell, which moved its wall segment onto the neighbours' faces and dropped its volume. Not only
   nSubSamples 8: the default 32 left 2-11 such cells per G1 mesh, 64 still 2-3. A candidate cell
   with a wet face now keeps half a sample's fraction (centroid: wet-area-weighted wet face
   centres). 2-D area independent of nSubSamples 8...64, second order (8.93e-4, 2.20e-4, 5.45e-5,
   1.41e-5). Static tutorials bit-identical; moving bodies change (c8c771f, G7: 2.0e-5
   oscillating, 5.8e-4 translating; G6 translating budget 6.5e-12 -> 3.7e-10 per step, within
   its 1e-9; not traced, presumably the cells with half a sample's fraction). No nSubSamples minimum needed
   for the area; the volume error still scales with h/nSubSamples. The inverted (concave)
   cylinder still varied by ~1e-5 of the area: f562ca6 looped over the wrong faces (a `point c`
   shadowed the cell; c8c771f), so for it no missed cell was caught. Since c8c771f the 2-D wall
   area is identical to 12 digits for nSubSamples 8...64, outside and inside, N = 20...160.
5. ~~V3: the first-order moving path no longer reproduces the notebook~~ **resolved (41e9947).**
   Bisect over 11 builds with fixed case files and every option pinned: the force difference
   (2.5e-3) is the same back to 38e21af, the commit that matched: V3 took the maximum over sampled
   steps including the impulsive first two (the first step differs by 0.19 % since 2026-09-08,
   README). The final fields changed at 7f50469: fillUncovered (intended; p of uncovered cells
   from the fluid neighbours). reference_moving.py --fillUncovered ports it (without it the stored
   references are reproduced bit for bit): force 1.8e-5 / 3.4e-5 after the first 10 steps, u
   2.5e-7 / 5.7e-7 (oscillating / translating); V3 checks 1e-4 and 1e-5. Galilean equivalence
   (translating vs fixed cylinder, N = 81): +0.55 % at first order, +0.08 % at the defaults.
6. **One PISO pass per step is first order in time** (V5 2D-2, V12) **resolved**. DFG 2D-2 at D/h = 40
   (nOuterCorrectors 1, Courant 0.8, backward): C_L amplitude +12.8 %, St −1.2 %; at dt/2
   +6.7 %, −0.7 %; with 3 outer correctors (same dt) +0.8 %, −0.3 % (the remaining spatial
   error). D/h = 80 with one pass (+5.9 %) carries the error of its time step, not of its mesh.
   The convecting flux of a single pass is that of the previous step. **Generic PISO, not the
   immersed wall** (D2, `bodyfitted.py dfg`, O-grid M = 64, 44k cells, same Δt): one pass
   C_Lmax +12.9 %, St −1.28 %; dt/2 +7.0 %, −0.82 %; 3 outer correctors +1.1 %, −0.34 % (C_Dmax
   +1.04 / +0.53 / +0.02 %). The one-pass error halves with Δt and matches the immersed one.
   V5 2D-2 and V12 use 3 outer correctors (V13: 2), so does the one time-resolved tutorial
   (`amr/cylinderRe100`); the others are Re = 1 marched to a steady state with Δt ≈ 1. With them V5
   passes at D/h = 80 (St −0.04 %, C_Dmax +0.14 %, C_Lmax −0.07 %, Δp −0.35 %).
7. ~~V12 α = 1: mean C_L −2.482 (D/h = 80) against −2.265 (figure 11 digitised)~~ **resolved
   (668471e): the reference.**, moving away
   on refinement (−2.452 at D/h = 40); α = 2 (steady) converges to its reference (−5.600,
   −5.469 → −5.351), α = 0 passes. **Not finding 6**: with 3 outer correctors (D/h = 80, to
   t = 150) the mean over the same 9 whole cycles is −2.464 (one pass −2.482); C_D, C_L r.m.s.
   and St agree at the same α. Remaining candidates: the reference (read off a bitmap curve; no
   independent tabulated value at Re = 200 found), the rotating-wall treatment at moderate α,
   domain and boundary conditions. Proposed: a body-fitted rotating cylinder at α = 1.
   Body-fitted pimpleFoam on O-grids, same domain and boundary conditions (`bodyfitted.py rot`,
   M = 64 / 128 cells per quarter circle, 61k / 243k cells): α = 1 mean C_L −2.4984 / −2.4994,
   C_D 1.083, C_Lrms 0.4946, St 0.1931; the IBM (3 outer correctors) converges to it: −2.375,
   −2.465 at D/h = 40, 80 (1.4 % short). Figure 11 is 10 % off both. α = 0: body-fitted C_D
   1.3206, St 0.1949, C_Lrms 0.4732 (IBM D/h = 80: 1.3229, 0.1949, 0.4734); α = 2: C_L −5.375,
   C_D 0.2887 (IBM D/h = 40, 80, 160: −5.073, −5.303, −5.358; C_D 0.354, 0.294, 0.292). V12
   checks α = 1 mean C_L against the body-fitted M 128 (`data/rotatingCylinder_bodyFitted`)
   and reports figure 11 and the body-fitted comparison for every α. Not checked: whether the
   shared domain/boundary setup or the digitisation separates both from Mittal & Kumar.
8. ~~V12 statistics over a window that is not a whole number of cycles~~ **resolved**: the last
   50 time units are 9.6 periods at α = 1; the partial period biased mean C_L by −0.021 (α = 1)
   and +0.015 (α = 0, reference 0, tolerance 0.02). `meshes.periodic_statistics` now averages
   over the whole C_L cycles inside the window; V12 re-evaluated, verdicts unchanged.
9. ~~G9: wall shear force order 0.91 for the tilted Homann wall (0.023 → 0.043 at N = 80 with
   the boundary data of 6619272)~~ **resolved: the metrics.** (a) The exact Homann force came from
   a staircase quadrature over the box, 0.85 % off (viscous) and 0.8 % (pressure); now the wall
   polygon, exact. (b) Most of the error was the wall-normal part ν u_n/d of the discrete wall
   flux: exact normal viscous stress on a no-slip wall is zero, the discrete one is first order
   (Homann −0.146, −0.076, −0.039 of |F_v| at N = 20, 40, 80); body-fitted the same (OpenFOAM's
   wall patch, level Hiemenz −0.037 … −0.0042; tangential error IBM / body-fitted 0.0323 /
   0.0305, 0.0088 / 0.0083, 0.0023 / 0.0023, 0.0006 / 0.0006). The old boundary data gave a
   positive normal error that partly cancelled it. G9 checks the tangential part (orders 1.79 to
   1.93; threshold raised from 0.9 to 1.5, 2026-11-10) and reports the normal part. (c) The pressure force depends on the pressure constant
   (fixed in one reference cell): now with the mean error removed as in the norms (finest
   errors 1e-5 … 2e-3; Homann was 4 %).
10. **The wall traction is ν ∂u/∂n, not the stress** (C1, 2026-11-10). The no-slip traction
   `ν (u_P − u_b)/d` is the wall flux of the Laplacian form of the momentum equation, which is
   right for the momentum (div (∇u)ᵀ = 0) and for the force on a closed rigid body, but the moment
   needs the stress `ν (∇u + (∇u)ᵀ)·n`. On the no-slip wall of a rigid body `(∇u)ᵀ·n = n × ω`;
   its moment on a rotating circular cylinder is `−2πνωR²` per unit length. Taylor-Couette
   (V1, inner cylinder rotating): torque −1.963 against the exact −3.534 (−45 %, at every N)
   without it, outer cylinder (at rest) second order already; with it both second order:
   inner 7.4e-3, 1.8e-3, 4.7e-4, 1.1e-4, outer 5.4e-3, 1.4e-3, 3.7e-4, 7.9e-5 (N = 40…320,
   linked); secondOrder false 1.8e-2, 7.7e-3 (inner) at N = 80, 160. `forces()` adds
   `ν ω × S_k` (zero sum on a closed body) and its moment `ω tr T − ω·T` exactly from the wall
   pieces. V12 body-fitted C_M (OpenFOAM forces, full stress): 0.2296 / 0.2295 (α = 1),
   0.4635 / 0.4633 (α = 2) at M = 64 / 128; figure 11 ((C_P − C_D)/α) 0.238 and 0.468.
11. ~~V12 α = 2, D/h = 40 depends on the decomposition (5d9caa5)~~ **resolved (8d416fd)**: the
   two copies of a processor-face flux drift apart, amplified by ddtCorr without the fluid
   fraction; ddtCorr with α⁰ and a single-valued coupled-face flux (§12 amendments, "V5, V12,
   V13 re-accepted from 8d416fd").
12. ~~2-D transient runs with a linked free-slip wall: U_z grows without bound~~ **resolved
   (361c23c)**. `fvMatrix::H()` sets the components in empty directions to zero; `mergeH`
   added the link-face terms back for every component, so the merged H_z of a group became its
   internal coupling. In a group of a small cut cell without a wall coefficient (free slip;
   α = 0.004 slave under a full master) H/A exceeded U_z by 1.28 per corrector sweep: round-off
   of grad(p)_z (1e-32) grew to U_z = 1e31 in 6 time units (Taylor-Couette, N = 160,
   ibmPimpleFoam, old and zero-shear free slip alike); it crashed a concave free-slip case at
   t = 22. No-slip walls hid it (A_w/(d V) in the merged A); the in-plane solution never
   depended on U_z. Found by elimination (convection, ddtCorr, ibmConvection, consistent,
   friction lag ruled out by fresh runs) and by printing H, A, the face coefficients of the
   growing group (`~/runs/zeroshear/root`). G7: 11 out-of-plane round-off metrics (Fz, Mx, My
   ≤ 1e-18) changed, everything else bit-identical.
13. **Open: unlinked free slip with alphaMin > 0** (2026-11-14). Absorbing slivers (α < 0.02)
   into the body closes faces across the slip flow: steps that drag on it. Concave
   Taylor-Couette with a zero-shear outer wall, unlinked: u L2 0.082 (N = 40), 0.059 (N = 80)
   with alphaMin 0.02, 4.3e-4 with alphaMin 1e-9; V2 zero shear unlinked 3.9747, 3.9936, 4.0032,
   4.0119 (N = 41 … 321), rising past the reference; with alphaMin 1e-9 3.9748, 3.9936, 3.9980,
   3.9991, as linked. The old free slip has the same defect.
   Linked runs (alphaMin 0) are not affected.
14. **V14 3D-1Z: the duct upstream sets C_D, the cut pattern sets C_L** (2026-11-15, 2190505,
   runs `~/runs/v14`, `~/runs/suite/2190505/V14`). With the boxes of the spec C_D = 6.1214,
   6.1625, 6.1705 at D/h 15.6, 23.4, 31.2 (order 3.6, extrapolated −0.17 %): 16–32 cells across
   the duct between the inlet and the boxes. Larger boxes symmetric about the channel centre:
   6.2204, 6.2000, 6.1928, order 1.96, extrapolated 6.18323 (−0.034 %; FeatFlow level 4
   6.18465). The junction of the cylinder with the walls z = 0, H needs nothing special: G1
   closure 0 there, second-order C_D. C_L is the same with both boxes (+142, −40, −19 %;
   −6.8 % at D/h 46.8): the lift, 0.15 % of the drag, follows the cut pattern; DFG 2D-1 on the
   same y-mesh (no junction) gives +114, −57, +29, +2.3, −4.8 % at D/h 15.6 … 62.4. Mesh,
   D/h 46.8 and the C_L tolerance of 10 % there decided by the user.
15. **V14 3D-3Z: the time-step dependence is the Rhie–Chow rAU, a resolution effect** (2026-11-16,
   2190505, runs `~/runs/v14/pimple3d`, `~/runs/v14/slicepimple`). V14.1 (Courant 0.60): c_D,max
   3.4512 (+4.65 %), 3.3760 (+2.37 %) at D/h 15.6, 23.4 (order 1.66), Δt/2 at 15.6 −0.47 %; c_L,min
   −0.0069, −0.0164 (−0.0110): the lift unresolved, as in 3D-1Z. ibmPimpleFoam run to the steady
   state differs from ibmSimpleFoam (SIMPLEC) by the rAU in the Rhie–Chow flux (Δt against the
   relaxation floor); the ddtCorr, the junction and the hanging nodes are excluded (ddtCorr off:
   −0.81 %; uniform mesh: −0.53 %). Re 44, PIMPLE − SIMPLE c_D at Co 0.6 / 0.3: 3-D −0.51 / −0.73 %
   (D/h 15.6), −0.17 % (23.4); 2-D slice −0.56 / −0.81, −0.055 / −0.091, −0.002 / −0.006 % at
   D/h 15.6, 31.2, 62.4: the same in 2-D and 3-D, order ≥ 3 in h, both solvers share the limit.
   Δt from |u| = 3.75; c_D,max and c_L,min judged at D/h 46.8 (user).
18. **V14 3D-3Z at D/h 46.8** (2026-11-17, 2190505, 8.5 M cells, 304 ranks on HoreKa, job
   5242766, 18.6 h; runs `~/runs/suite/2190505/V14.2`; the partial draco fallback moved to
   `3z_n48_dt1/draco_partial_aside`). c_D,max 3.4454, 3.3729, 3.3108 at D/h 15.6, 23.4, 46.8
   (+0.40 % against 3.2978, order 1.30); c_L,min −0.0062, −0.0162, −0.0127 against −0.0110
   (+15.6 % at 46.8; D/h 15.6 has the wrong shape: c_L > 0 until t ≈ 3.4); the C_L(t) curve at
   46.8 has the reference shape and the minimum at t ≈ 3.9 (reference 3.895), L2 difference of
   c_L(t) 1.43, 0.54, 0.147 and of c_D(t) 0.041, 0.020, 0.0040. Decision (user, 2026-11-17):
   c_L,min judged on the extrapolation (formal order 2, as the 3D-1Z lift: observed 1.95):
   −0.01155 (+5.0 %; order 1.5 / 2.5: −0.01080 / −0.01196), the finest mesh reported. V14 PASS;
   baseline accepted from 2190505 (user, 2026-11-17).
16. **Cost of the immersed wall against body-fitted runs** (2026-11-16, `timing.py`, report
   §Cost). Host and load dominate the stored times: the same work took 4.5–6.5× longer in the
   tier-1 run on eridanus than on io2/hydra (V4 vs V2). Same mesh and solver (G9): 0.8–1.5× per
   iteration, 11–25 % fewer SIMPLE iterations, 0.7–1.3× in total; V15 same grid 1.04× per
   iteration (2026-11-11: 3.9×, then 1.34× with the cached gradient); V7 (100 cells) 1.45×.
   Same host (cetus, v2412, continued from the final states): V12 α = 1 immersed D/h 80 21–22 µs
   per cell and step against body-fitted M 64 38 µs (829 against 1838 pressure iterations: the
   stretched O-grid), V5 2D-2 1.0×. Equal accuracy is what differs: steady cylinders (V2, V4)
   2–2.5× the CPU time of the O-grid; V12 mean C_L −1.20 % (α = 1, D/h 80, 27 core-h) and
   −0.30 % (α = 2, D/h 160, 286 core-h) against −0.04 % and −0.007 % of body-fitted M 64
   (35, 38 core-h). The steady immersed cases G9, V2, V4 use PCG/DIC, whose iterations double
   with N (V2: 21 … 208 per step), where V15 with a GAMG base needs 2: a case setting. Decision (user, 2026-11-16): the GAMG
   base stays as it is (V5, V13, V15), G9/V2/V4 and their baselines are not changed; the
   immersed cost is to come down with AMR (degrees of freedom only where needed).

17. **V11 BUB: the zero-shear free slip gives the clean-bubble drag in 3-D** (2026-11-17, 2190505,
   `~/runs/suite/2190505/V11.1`, report §V11). C_D at D/h 24, 32, 48: Re 50 0.6825, 0.6774,
   0.6748; Re 100 0.3978, 0.3858, 0.3782; Re 200 0.2403, 0.2229, 0.2102; Re 300 0.1841, 0.1645,
   0.1498; orders 3.1, 2.4, 1.9, 1.9; extrapolated +1.5, +1.2, −0.2, −1.0 % from Blanco &
   Magnaudet (PASS, user decision above). Max tangential stress (μU/a) at D/h 48: 0.095, 0.21,
   0.43, 0.64, order 0.9–1.5; surface vorticity/(2u_θ/a) at the equator 0.95 … 0.80; no reversed
   flow on the axis. Lateral 15 D −0.02 % (Re 50), ibmConvection off −0.07 %, zeroShear off
   C_D 0.216 (−44 %, vorticity ratio 0.41: the former free slip). mergeAlpha 0 (unlinked,
   alphaMin 0.02, 264 slivers absorbed) cycles with period 2 between 0.3787 and 0.3868 (mean
   −0.8 %) through 20000 iterations: finding 13 in 3-D, reported, not judged. Baseline accepted from
   2190505 (user, 2026-11-17).
19. **ibmConvection diverged in steady SIMPLE at high wall cut-cell Péclet numbers: implicit
   part now upwind on the corrected faces** (2026-11-17, branch `convection_upwind`; runs and the
   stability model in `~/runs/v6/re128div`, `model/stab.py`). V6 MIG R2conv at Re 128, d 0.4,
   d/h 32 and 48 diverged (HoreKa, reproduced bit-identically on eridanus): a mode of period two
   cells in x growing about 2.4× per 10 iterations in a row of wall cut cells (fluid fraction
   0.49) and the full cells next to them, drifting with the flow; without ibmConvection, with U
   relaxed by 0.7 or with linearUpwind the same cases converge. Cause: the case's scheme (Gauss
   linear) was implicit everywhere and ibmConvection added phi (e − v_scheme) explicitly on the
   faces of cut and linked cells, with e the upwind value extrapolated from the value point; for
   a sawtooth that is an explicit upwind term next to an implicit central one, which gives no
   convective diagonal. The SIMPLE factor of the mode, g = (−E + (1−a)/a A')/(A'/a + D) with
   A' the viscous diagonal plus the wall traction and E = Σ|phi| over the corrected faces,
   exceeds 1 at a wall-row cell Péclet number of about 3 (a = 0.9). Why this case: in the frame
   of the sphere the pipe wall moves at −V, so the fastest fluid sits in the wall cut cells (a
   static wall has Pe 0.17, |g| 0.08); the pipe is axis-aligned and periodic, so the cut cells
   repeat along x and the mode runs round the period; Re 128 with the background cell size at
   the wall gives Pe 4.9 (d/h 32, model |g| 1.11, sheet mode 1.33) and 3.35 (d/h 48, 0.74 / 0.91),
   against 2.9, 2.7 and 1.9 for the cases that converge (d 0.6; d/h 64; d 0.2; the model omits
   the amplification of the extrapolation, so it puts the threshold too high, but orders the cases
   as the solver does). Fix (one function, `cutCellGeometry::convection(phi, vf, nu)`, used by
   ibmSimpleFoam, ibmPimpleFoam, ibmScalarTransport, ibmSpalartAllmaras, ibmOrderTest and
   ibmTruncationTC; `convectionSource` removed): on the corrected faces (`convectionFlux`) the
   implicit part is upwind and the explicit part phiC (e − v_U); the case's scheme on the other
   faces; with a bounded case scheme the upwind part also removes div(phiC) vf. The convective
   face values at convergence are unchanged; the momentum diagonal A of the cut cells is not, and
   1/A enters the Rhie–Chow flux, so the solution moves by about 1e-6: Re 2, d/h 16: F_x
   −0.2699856 old, −0.2699858 new, both 395 iterations; G7 PIMPLE tutorials (free slip, moving)
   up to 8e-6 of max |F|, with 3 and with 30 outer correctors alike (galileanTranslating to
   t 5: new − old 3.8e-5 in the impulsive start, 7.5e-7 after t 0.5; 3 − 30 correctors 1.2e-5):
   not iteration error. The shift grows with the cell Péclet number of the cut cells (the Re 1
   tutorials barely move): G9 (stagnation flow, exact solution) errors change by up to 8.5 % at
   N 20 (p L2, f 0.1), 2.3 % at N 40, the change converging at order 4–5 in N (Rhie–Chow,
   not the discretisation); 93 of 122 errors smaller, one larger by more than 0.1 % (Homann
   p L2 N 20, +0.2 %); every exact-solution check and order unchanged. Consistency check
   (2026-11-17, `~/runs/v6/re128div/g9alpha`, `g7conv`): A and H are an exact split of the
   assembled matrix for any implicit part; flux(HbyA), the SIMPLEC terms and ibm.ddtCorr
   (interpolate(rAU alpha0), the alpha0/dt U0 of H) take rAU as in the standard Rhie–Chow form;
   A − H1 (SIMPLEC) is div(phi) plus the Sp terms for upwind and central alike; mergeA/mergeH
   cancel the link-face coefficients for any weights and the explicit correction cancels in the
   group sum. At a converged SIMPLE(C) state phi = flux(HbyA) − interpolate(rAU) snGrad p with
   rAU = α_U/A, so the only route is the Rhie–Chow coefficient: G9 N 20 f 0.1 new − old
   max |ΔU|/max |U| 5.7e-3 (α_U 0.9) and 2.6e-3 (0.5), ratio 0.45–0.55 against 0.56 predicted;
   1e-6 without linking (mergeAlpha 0). The change is largest where the wall meets the outflow
   boundary (x 1.375, y ≈ 0, linked cells). Underlying it, and as large in the old code: the
   steady solution depends on α_U (0.9 against 0.5: max |ΔU| 1.6 % without and 2.6 % with
   linking, RMS 0.26 %, in the column at the outflow boundary and at the junction), the
   relaxation dependence of OpenFOAM's Rhie–Chow interpolation. Decision (user, 2026-11-17):
   left as a documented property for now; we may want to change it later (relaxation-independent
   Rhie–Chow: (1 − α)(phi_old − flux(U_old)) added to phiHbyA). The G7 shift after the impulsive
   start is 3e-7 noise of the moving geometry (the same at dt/2 and with 30 correctors; at Re 1
   the viscous diagonal outweighs 1/dt, so dt does not test the mechanism). Re 128, d/h 32 now
   converges in 590 iterations. Gates on 8c6cc10 (eridanus): G1–G6, G8 PASS; G7 and G9 FAIL
   only their regression against the baselines, by these shifts. Tier 1 on HoreKa (jobs
   5246487, 5247961, 5249471, 2026-11-18/19; runs `<ws>/suite/8c6cc10`): G1–G6, G8, V1, V3, V4,
   V7, V15 PASS; G7, G9, V2, V5, V12, V13 pass every accuracy check and FAIL only their
   regression, by shifts that fall about tenfold per refinement (V2 free slip 4.5e-5 at N 41 to
   6.5e-8 at N 321; V5 Re 100 C_L 6.6e-4, 3e-5 at D/h 40, 80, Re 20 C_D 4e-6 to 3e-9 at D/h 160;
   V12 α 2 C_D −6.7e-3, −2.8e-4, −2.2e-5 at D/h 40, 80, 160, worst metric the near-zero α 2
   C_L rms at D/h 40, −10 %; V13 c_d −5.3e-4, −4.3e-5, 1.4e-5). Merged 34f4e3d and the six
   baselines re-accepted from 8c6cc10 (dc26911, user, 2026-11-19, §12 amendments); open: the V6
   R2conv Re 128 reruns with the fixed code.
20. **V10 SPH: the digitised J&P references, not the solver** (2026-11-18, 2190505,
   `~/runs/suite/2190505/V10.1`, report §V10). Against J&P's figure values four checks failed at
   the finest mesh: C_D Re 150 −1.7 %, Re 200 −2.2 %, x_s Re 200 −0.033 D, St Re 300 −2.3 %. All
   converge smoothly (C_D order 2.5; extrapolated 0.8899, 0.7726). Fornberg's table: Re 100 C_D
   1.0852, x_s 0.8735 (ours 1.0929, 0.8742); Re 200 C_D 0.7683, x_s 1.4355 (ours 0.7746, 1.4397,
   extrapolated C_D +0.56 %). Re 300: mean C_D 0.6761, 0.6665, 0.6635 and St 0.1332, 0.1337, 0.1339
   at D/h 32, 48, 64 (Δt/2: −0.14 %, +0.05 %), within the published 0.656–0.671 and 0.132–0.137.
   Re 250 |C_L| 0.0619 (J&P 0.0615). Half against full domain 5e-6, lateral 15 D −0.05 %,
   ibmConvection off +0.08 %, mergeAlpha 0 −0.22 % (D/h 32). With the tabulated references (above,
   user) V10 passes; baseline accepted from 2190505 (user, 2026-11-18). The Re 150 D/h 64 run was
   missing from the HoreKa chain and ran there on 2026-11-18 (304 ranks, 17 min).
21. **V6 MIG: the paper's f/Re at ε/ε* = 0.9 is inconsistent with its own V, Ω, β** (2026-11-20,
   points from 2190505, Re 128 triplet and chain from 8c6cc10, key 8c6cc10,
   `~/runs/suite/2190505/V6`). Every V6 check passes except f/Re at ε/ε* = 0.9 (d/h 64): R1 rigid
   Re 2 −0.5660 against figure 9 −0.5953 (tolerance ±0.0089 = 3 % of max f/Re); R2 Re 8 −0.5538
   against −0.5832, Re 32 −0.4362 against −0.4555 (Re 128 −0.2352 against −0.2435 passes); S1
   stress-free 0.3029 against the fit 0.3317. At the same points V, Ω and β agree with figure 4
   (R1: V 1.0531 against 1.051, Ω 1.7675 against 1.7554, β 3.2805 against 3.2937), and the paper's
   own fit (−0.536) and figure 9 (−0.5953) differ there by twice the tolerance; ours lies between.
   f/Re falls at about −6 per unit ε/ε* there, so 0.005 in ε/ε* is 0.03. Our f/Re converges:
   −0.55483, −0.56313, −0.56600 at d/h 32, 48, 64, order 2.04, extrapolated −0.5696. The period is
   not the cause: L = 4 against L = 3 at Re 2, ε/ε* 0.9 (8c6cc10, HoreKa job 5253243) gives f/Re
   −0.554838, −0.563150 at d/h 32, 48 (L = 3: −0.55483, −0.56313), V and Ω equal to 6 digits.
   ibmConvection off and mergeAlpha 0 move f/Re by ∓0.0011 (d/h 48). Decision (user, 2026-11-20):
   f/Re at ε/ε* = 0.9 is REPORT (R1, R2, S1); V, Ω, β there stay judged.
22. **V7 SA channel at h⁺ ≈ 10: no steady state, body-fitted alike** (2026-11-21, key 8c6cc10,
   `~/runs/suite/8c6cc10/V7`, relaxation tests `~/runs/v7t2/relax`). On the uniform wall-function
   mesh of 54 cells per half channel (first cell centre y⁺ ≈ 5) the body-fitted channel with
   nutUSpaldingWallFunction ends in a two-iteration cycle of the driving gradient, u_τ +12.7 % mean,
   half range 3.9 %; immersed walls cycle at f = 0.5 (half range 2.4 %) and unlinked at f = 0.05–0.3
   (0.3–2 %), linked f = 0.05–0.3 converge (+0.9…+1.1 %). Relaxation U 0.7 or 0.5, ν̃ 0.5 (instead
   of 0.9, 0.7) keeps the cycle in both. Decision (user, 2026-11-21): h⁺ ≈ 10 stays in V7 tier 2,
   REPORT only: the mean u_τ over the last 1000 iterations and the cycle half range, no tolerance.
23. **V16 at h⁺ ≈ 133: the immersed wall function is worse than body-fitted Spalding** (2026-11-24,
   key 87d4ddb, `~/runs/suite_v2506/87d4ddb/V16`). On the coarsest band (first cell 8e-4, 0.016 of
   the bump height) the immersed C_L is +6.1 % from TMR (Spalding −2.8 %) and max |C_p − C_p,TMR| on
   0.1–1.4 is 0.026 (Spalding 0.017); C_f at the stations passes. The bands h⁺ ≈ 33 and 67 pass.
   **Resolved 2026-11-28/29** (b3c1c90, e6d8b5e, 30050b4, 4139c3c; V16 PASS, baseline cbcb8f0); three
   causes, findings 31–34 (diagnostics `~/runs/v16_diag`).
31. **V16: the TMR values are compressible (M 0.2)** (2026-11-28). The wall-resolved body-fitted run
   (480000 iterations) was −2.05 % in C_L and 0.0146 in C_p off TMR; with the Prandtl–Glauert factor
   1.0206, −0.03 % and 0.0011. Decision (user): C_L, C_Dp, C_p of TMR divided by it, C_f, C_Dv raw
   (b3c1c90). Against the corrected reference the immersed C_L was +2.0, +4.0, +8.3 % at h33, 67, 133.
32. **V16: steps at the wall ends (setup, not IBM)** (2026-11-28). The symmetry plane (1 − f) Δy below
   the cut flat wall made the STL wall a raised plate: forward step at x = 0, backward step at 1.5,
   whose suction added lift growing with Δy (h133: +8.3 % at f 0.5, +3.6 % at f 0.75, −0.16 % at
   f 0.95). The user asked whether it is an IBM error at a boundary: no, the immersed geometry differs
   from TMR. Resolved by free-slip boxes at the wall height ahead and behind (user, b3c1c90).
33. **Free-slip immersed walls in RANS** (2026-11-28). (a) ibmLevelSet wall distance counted free-slip
   bodies: now `cutCellGeometry::noSlipWallDistance` (no-slip bodies only; bit-identical when all are
   no-slip, checked 20 iterations), e6d8b5e. (b) `fluidGrad` used the no-slip (Dirichlet) wall value
   at a free-slip wall: a wall vorticity U/d and a ν̃ gradient that do not exist, ν̃/ν 1e3 at iteration
   4 and 1e10 at 40 once (a) removed the wall distance there (laminar stable). Now the slip value of
   the cell (scalar: zero normal gradient; vector: tangential part relative to the wall), 30050b4;
   bit-identical without free-slip walls.
34. **Transpose viscous stress without the group average** (2026-11-28). At h133 the crest y = 0.05
   lies on a mesh line; linked slivers (α down to 1/2048) carried an odd–even p/U_y mode (C_p ±0.01).
   34k-cell reproduction (`~/runs/v16_diag/crest`, make.py/an.py): SA shows it, laminar is clean; not
   the wall function, convection or second order. Cause: `div(nuEff dev2(T(fluidGrad U)))` in UEqn of
   ibmSimpleFoam/ibmPimpleFoam built from the fluid gradient without `groupAverage` (ibmSpalartAllmaras
   averages it); in a near-empty slave the closure is ~u/(α h). Fixed 4139c3c (group average in both
   solvers): mode measure max |d2(2p)| 0.043 → 0.0009 (crest mid-cell 0.0009). Rejected remedies:
   alphaMin 1e-3 (spikes move), nSubSamples 128 (halves it), no linking (worse).
24. **V6G: the lab-frame lift at the V6 step is set by the unconverged PIMPLE outer loop**
   (2026-11-25, e92c145, branch feature_free_motion). f/Re −1.32 against −0.5625 at Re 2, ε/ε* 0.9:
   not the moving-wall scheme and not the coupling (prescribed motion alike) but the segregated outer
   iteration at ν dt/h² ≈ 8, contraction 0.93 per corrector (stock pimpleFoam on a body-fitted cavity
   0.993). Resolved by residual control of the outer loop (p to 1e-5, user) and half the step at
   Re ≤ 8; the p residual is a weak proxy. Accelerated outer iteration or coupled p–U solve noted.
25. **V6G: uncovered cells refilled their pressure at every coupling corrector** (2026-11-25): the
   pressure residual stayed at 0.87 and every step hit the 60-corrector cap. Fixed bca721e (the
   solid state of the step start updated at every geometry update; prescribed runs bit-identical).
26. **V6G: ibmMeanVelocityForce summed corrector increments** (2026-11-25): the pressure corrector
   keeps only H/A of the velocity shift, so the source drifted and diverged at Re 128 (and in a
   wall-less periodic box, ~2× per step). Fixed 13e83a8 (user: the consistent source, α flowDir dGradP
   added to H in the pressure equation of both solvers); V6 s00 unchanged to 1e-9.
27. **V6G: first-order time error of the moving geometry in the lab frame** (2026-11-25): the
   disturbance crosses the mesh at ~V, numerical diffusion ~V² dt/2 (40 % of ν at Re 128, 0.3 % at
   Re 2). Re 128 Ω −8.2 % at Courant 0.4, −4.4 % at half; a static frame on the same mesh and step
   keeps the balance (torque 1e-7). Decision (user): Richardson in dt, Ω and β at Re 128 REPORT; BDF2
   (backward, not Crank–Nicolson) for the moving IBM as a separate development step. BDF2 merged
   2026-12-02 (aa49a6d; §12 "V6G with BDF2": +3.8, +0.5, +0.07 % in Ω at dt, dt/2, dt/4); V6G stays Euler.
28. **V6G: the V6 mesh is not the V6G mesh, and steady ≠ transient** (2026-11-25/26): V6 refines only
   near the sphere, the V6G mesh over the whole length; on the latter the V6 balance gives f/Re up to
   0.01 different. At Re 128 the steady (SIMPLEC) and the transient static-frame β differ by 2 %
   (0.6996 against 0.713: the r_AU of the Rhie–Chow flux, finding 15). Decision (user): reference the
   V6 balance recomputed on the V6G mesh.
29. **V6G: settle criterion too weak for β** (2026-11-27): 5e-4 relative on the driving gradient G
   allows ~5 % in β (G/G0 − 1 ≈ 0.01); f/Re was not checked. Fixed db7602b (the judged quantities to
   0.1 of their tolerances; adaptive runs resume from their last segment). At Re 2, ε/ε* 0.9 the
   criterion then sees the ±0.002 alternation of the lift means (per-step scatter ±0.025 from cells
   covered and uncovered), not a drift.
30. **V6G side findings, open**: `consistent no` gives an FPE with a moving body; a `flowDir` that
   contradicts `Ubar` silently reverses the target of ibmMeanVelocityForce.
35. **Stale halo of H after the ibmMeanVelocityForce increments** (2026-12-01, NeoN port): 13e83a8
   changed only the internal field; without linking nothing refreshed the coupled values that
   `ibm.flux(HbyA)` reads. Fixed 500624f.
36. **Coupled patch values after decomposePar** (2026-12-01, NeoN port): a processorCyclic patch holds
   the serial cyclic face values, not the neighbour cell values, until evaluated; the first iteration
   used them (SA, 2 ranks cutting a cyclic pair, 1.7e-4 after 3 iterations). Fixed 1deeb0d.
37. **SA with moving bodies: wall distance of the first geometry** (2026-12-01): OpenFOAM updates
   `wallDist` only when the mesh moves; the f_w overflow of a negative ν̃ over the floored solid
   distance crashed the oscillating cylinder at t 0.875. Fixed 538bf9f, 69fa1cf; gate G10.
38. **Old flux levels created on first request** (2026-12-02): `phi.oldTime()` was first requested
   after `phi = ibm.flux(U)` had put the flux on the new geometry, and `ddtCorr` rescaled that to the
   new wet area again: free stream with `ddtCorr` 8.7e-4 after the first step (Euler and backward),
   hidden because the tutorials and G4 ran without `ddtCorr`. Fixed 6f670bd (old levels stored when
   phi is created; static bodies unchanged); G4 now runs with `ddtCorr`.
39. **Backward restart not exact** (2026-12-02): α^{n−1} was created by the backward ddt as a copy of
   α^n in the first step after a restart, and the face fractions of the previous geometry were not
   in the restart state. Fixed ffe90d4 (α^{n−1} from calcMovingTerms whenever U is backward;
   `ibmThetaOld` written): oscillating cylinder 5.0e-4 → 1.0e-12, G10 with backward 1.2e-2 → 1.2e-11.
40. **Backward and the Rhie–Chow flux** (2026-11-30): first order unless `ddtCorr` carries the full
   old flux; with `ddtPhiCoeff` 1 the impulsive-start limit moves by a spatial error (20, 5.4, 1.3 %
   at R/h 8, 16, 24). Decision (user, 2026-12-02): `ddtPhiCoeff` 1 the default with backward,
   documented; the relaxation-independent Rhie–Chow flux is not implemented.
41. **Linking floor of the time order** (2026-11-30): linked-cell switches hold the force error of the
   oscillating cylinder at ~6e-5 (order 2.05 → 1.78 → 1.53). Accepted (user): continuous linking
   would be a spatial change.
42. **V3 regression drift** (2026-12-02): the notebook-difference metrics (final u 7.93e-7 → 7.33e-7
   oscillating, 1.144e-6 → 1.162e-6 translating) left their 1e-5 relative regression tolerance;
   bisected (`~/runs/v3bisect`) to 13e83a8, not 500624f/1deeb0d. The notebook checks pass;
   re-accepted (user, 95e0c0b).
43. **Steady solutions depended on the momentum relaxation** (2026-12-04; finding 19 left it
   documented on 2026-11-17): at a converged SIMPLE(C) state the Rhie–Chow coefficient is
   rAU = α_U/A, in OpenFOAM's simpleFoam as in ibmSimpleFoam. V18 wall-function mesh (NACA 0012,
   10°, SA): pressure drag 0.01095 / 0.01219 / 0.01349 / 0.01415 at α_U 0.5 / 0.7 / 0.9 / 1,
   C_l 1.0285 / 1.0200 / 1.0113 / 1.0069; stock simpleFoam on the snapped body-fitted mesh
   ±6 % / ±1.2 % (0.5–0.9): OpenFOAM's interpolation, not the IBM. Plain SIMPLE has the same
   converged state as SIMPLEC; α_U = 1 converges slowly here (U residual 8e-6 after 6000
   iterations) and ends in limit cycles on the wall-resolved NACA. This was the gap between the
   transient and the steady SA in V18 (the transient is Δt-independent and drifts to the α_U = 1
   state). Fix in ibmSimpleFoam: (1 − α_U)(φ − flux(U)) of the start of the iteration added to
   the predicted flux (Majumdar 1988), and the link-face coefficients of merged groups relaxed
   with the rest of their merged diagonal (otherwise rAU of a group is not α_U times an
   α_U-independent coefficient: G9 residue 3.6e-3). G9 Hiemenz N 20 f 0.1, max |ΔU|/max |U| for
   α_U 0.9 against 0.5: 2.6e-2 before, 2.6e-8 after (no links: 8e-9; Homann 3.4e-8); V18 pressure
   drag 0.014134 / 0.014142 / 0.014150 at 0.5 / 0.7 / 0.9 (C_l 1.00701 / 1.00695 / 1.00690),
   equal to α_U 1. Unchanged at α_U = 1 and in the transient solvers (no relaxation of U).
   New G9 check (α_U 0.5 against 0.9, ≤ 1e-6). Every steady result with α_U < 1 changes: the
   baselines are re-accepted with the HoreKa 2 rerun. Body-fitted references with stock
   simpleFoam keep the dependence, small on smooth grids (V15 plate 137 and h30, V16 bump h67:
   wall shear integral ≤ 1.4·10⁻⁵, locally ≤ 3·10⁻⁴ for α_U 0.5–0.9), large on the snapped
   V18 control mesh (whose steady run is only the start of its transients).
44. **Pressure residual normalisation inflated by the solid rows** (2026-12-04, from the cost of
   the V18 body-fitted control): `constrainPressure` gave every solid cell the row −scale·p = 0 with
   scale the mean fluid diagonal. OpenFOAM's normalisation, Σ|A(p − p̄)| + |b − A p̄|, then takes
   2·scale·|p̄| from every solid row: it grows with the pressure level and the solid volume
   (V18 NACA wall-function mesh 4.9 against 7.7e-5 body-fitted on the same background mesh), so a
   tolerance meant up to 1e4–1e5 less than body-fitted; a case with pRefValue 1e5 would hardly
   converge. Transient V18 SA, t 5–5.1, against a tightly converged run: instantaneous C_d off by
   up to 2.8 %, step-to-step jitter 5.4 % (time means largely unaffected). Fix: the solid-row
   diagonal is 1e-12 of the fluid magnitude (p = 0 there as before). Then C_d smooth to 3e-4 per
   step; tolerance 1e-6 within 1.6e-5 and 1e-7 within 7e-7 of the 1e-8 run; the pressure solves of
   transient runs cost 5–8x more at the same tolerance (V18 wf), steady runs unchanged (V18 wf
   restart: same 2200 iterations, same forces). Over t 5–6 (1000 steps): time means equal
   (C_l 8e-7, C_d 1e-5), peak-to-peak C_l 6.3e-4 against 7.3e-3 and C_d 7.3e-5 against 1.4e-3 (the
   V18 ptp values were mostly solver noise), 0.56 s per step against 0.15 (3.9x). Case tolerances kept (user, 2026-12-04); costs
   measured on HoreKa 2 before the full rerun.
45. **Backward with the full old-flux correction unstable at refinement-box corners** (2026-12-04,
   HoreKa 2 rerun): all seven V12 runs (every D/h and rotation rate) and the two V10 Re 300 runs
   blew up between t 16.7 and 24 (max Courant 0.53 → 1e25 within ~20 steps, FPE). Not finding 44:
   with it reverted the run blows up at the same step (V12 α 0 D/h 40, t 18.52, 8 ranks, draco),
   as does the pre-SA main tree (78d0856). The mode sits at the upstream corners of a 2:1 refinement
   box, (x, y) = (−5.1, ±5.1), far from the body and the wake, and grows from the start (corner
   U_y 0.009 at t 1, 0.03 at 14, 0.29 at 18). Cause: `ddtPhiCoeff` 1, the default with backward
   since e8b845a (finding 40). From the t 18 state: `ddtPhiCoeff` −1 decays (max Co 0.528 → 0.525
   over t 18–19); stock pimpleFoam on the same mesh with `backward 1` blows up at the same step,
   with `backward` (−1) it runs on: OpenFOAM's full old-flux correction, not the IBM.
   Decision (user, 2026-12-04): `ddtPhiCoeff` −1 by default with backward too (OpenFOAM's
   default); 1 stays an option in the PIMPLE dictionary, and finding 40 (Rhie–Chow part first order
   in time) holds again by default. A stable full correction is investigated separately.
   Affected in the rerun (backward with `ddtCorr`): G4, G6 (ddtCorr cases), G7 (moving tutorials),
   G10, G11, V5, V10, V12, V14, V17, V18. Runs in `~/runs/v12_f44`.
   Mechanism (investigation on branch `ddtcorr_stab`, `~/runs/ddtcorr_stab`): with coefficient 1 the
   Rhie–Chow deviation d = φ − flux(U) is carried from step to step with the face gain
   G = b0·interpolate(rAU)/Δt, stable only for G ≤ 1. Linear convection at 2:1 faces where the flow
   enters the finer box (weights 2/3, 1/3) makes the convective diagonal negative (−Uh/6 on both
   sides), so G > 1 above a cell Péclet number of ~22–26: 757 faces on the upstream box sides, the
   largest at the corners (G 1.00228 → predicted growth 0.41 per time unit, measured 0.39–0.46, stock
   0.43). Not BDF2-specific: Euler with coefficient 1 blows up alike. −1 saturates the mode at
   |d|/|φ| ≈ 1 − 1/G. General fixes found: a gain cap, coefficient min(1, 1/G) (IBM PIMPLE switch
   `ddtCorrGainLimit` on that branch, default off; inactive where G ≤ 1, so uniform meshes and the
   oscillating cylinder are bit-identical; V12 stable to t 150 but with a slow linear corner drift),
   and K from 1/(A − min(convective diagonal, 0)) (stable everywhere, stock solver only). On a 2:1
   Taylor–Green test coefficient 1 and both caps have time order 1.96 → 1.54 (already in stock),
   −1 0.3–0.7. Neither is the default; −1 stays (user, 2026-12-04).
   Decision (user, 2026-12-13): the branch is parked as documented research (no merge, no default
   change); a separate investigation looks for a correction that is stable without drift, aiming at
   second order in time by default.
46. **Normalised residual polluted by the far field: a transient field frozen at its start**
   (2026-12-08, V18 HoreKa 2 rerun): the immersed wall-resolved SA reference showed a ν̃ initial
   residual ~1e-12 in all 24000 steps, below the tolerance 1e-10, so it did 0 iterations and kept its
   steady start. OpenFOAM normalises by Σ(|Aψ − A x̄| + |b − A x̄|) with x̄ the cell-count mean; with
   the time diagonal 1.5 V/Δt the far field (r > 20) makes 99.86 % of that factor, the region r < 0.6
   2e-6. A step from a converged state therefore looks converged near the airfoil, whatever it
   changes there. Fix 4ceab6a: ν̃ and ν̃Final get `minIter 1` in the V18 transients, immersed and
   body-fitted; the suite-wide log scan found no other case with a field skipped in most solves. The
   same normalisation makes the late-phase non-final pressure solves (relTol 0.01) ask for less than the
   attainable floor (~6e-8 on wr, ~2e-6 on the snapped control), so they run to the 1000-iteration cap
   (wr from t ≈ 5.55: 23 s instead of 1.3 s per step). That costs time only, since pFinal 1e-6 is met.
   Remedy (user, 2026-12-13): in the V18 transients the non-final p gets pFinal's absolute
   tolerance (immersed 1e-6 wr / 1e-7 wf, body-fitted 1e-6). Scan of the HoreKa 2 rerun logs: capped
   non-final solves only in V18 (wr_sa 1 852 of 144 000, the other V18 runs 18-117, mostly after the
   steady start); V5, V10, V12, V14, V17, V6G 0-4 per run, left unchanged. Applies from the next V18 run
   (V18 has no regression baseline).
47. **V18 wall-resolved: the leading-edge state is not time-step converged at Δt 2.5e-4**
   (2026-12-08 to 12-10; runs in `~/runs/iddes/v18_le`, HK2 150482). After finding 46 the wr
   DDES-ZDES2020 upper layer still failed against the stock body-fitted control of the same grid
   (eddy viscosity immersed − body-fitted 0.116, wall shear −0.035). Cause: the leading edge.
   - The steady SA has a laminar stagnation region. Max ν_t/ν at x = 0.002 is 0.87 immersed, 1.82 on
     the snapped control, and 1.30–1.37 on the clean TMR C-grid (449×129 and 897×257).
   - At the V18 Δt 2.5e-4 (max Courant 13.9 on the snapped leading-edge cells, with unconverged first
     pressure solves) the control's SA and DDES-Z transients turn it turbulent at t 0.035–0.05
     (ν_t/ν at x = 0.002: 1.8 → 14). This raises the upper-layer ν_t 5.6–7.6 % downstream and the
     viscous lift 13 %.
   - The immersed SA stays laminar at the same Δt, also when restarted from the turbulent immersed
     DDES-Z state (150482: 32.5 → 0.86 by t 6.5).
   - From the same steady state at max Courant 1 (Δt 1.8e-5) the control's SA stays laminar to
     t 0.1, with every leading-edge value equal to the steady one. So does stock SA on the clean
     C-grid at Courant 1.
   - The control's DDES-Z at Courant 1 does the opposite of the Δt 2.5e-4 run. Its leading-edge ν_t
     falls to 0.9 ν within t 0.01, presumably the DDES length scale in LES mode in the thin
     stagnation-region layer on the 4.5e-5 cells. The low-ν_t front advects downstream at about
     chord speed (x = 0.1 by t 0.09), and the viscous lift falls 5.1e-8 → 3.8e-8; its long-time
     state was not followed.
   - The 897×257 C-grid at max Courant 5 went unstable in the near-wake cells behind the trailing
     edge (|U| 26). Diagnostic transients needed capped intermediate pressure solves (finding 46);
     the final 1e-6 was met in every step.
   Consequence: at the V18 Δt the wr upper-layer state is a time-step artefact on both sides and is
   not a reference. Decision (user, 2026-12-10): the wr upper-layer eddy viscosity and wall shear
   against the control are REPORT (05088b5, `SAME_GRID_REPORT`). C_l, C_d and the lower layer stay
   gated against the control, and wf stays fully gated. The leading-edge model question (DDES at
   stagnation points on fine isotropic cells) is not pursued in V18. A wall-resolved transient
   comparison of the leading edge would need Courant ≲ 1 there (about 10x the wr cost). With both
   leading edges laminar the immersed upper-layer ν_t is 0.90 of the control's (steady 0.908,
   SA 0.902).
   That remaining difference was checked against clean body-fitted grids (2026-12-10,
   `steady_layer.py`): the steady SA Σ ν_t V over the upper side, y < 0.1, all slabs dz 6.25e-5,
   relative to the TMR C-grid 897×257. Over 0.05 < x < 0.95 the immersed run is 1.021, the C-grid
   449×129 0.992, and the snapped control 1.124. By chord bin (0–0.02, 0.02–0.05, 0.05–0.1, 0.1–0.3,
   0.3–0.6, 0.6–0.95) the immersed run is 1.03, 1.11, 1.08, 1.07, 1.02, 1.02 and the control 1.07,
   1.22, 1.24, 1.22, 1.14, 1.12. So the immersed upper layer agrees with the clean grids within the
   spread of the two C-grid levels near the leading edge and within 2 % downstream; the snapped control
   carries 12 % more eddy viscosity, most of it from the leading edge on. C_l: immersed 1.0421, C-grids
   1.0430 / 1.0473, control 1.0377. C_d: 0.01695, 0.01627 / 0.01583, 0.01761. The 0.90 is the control's
   excess, not an immersed deficit; the snapped mesh is a fair same-grid control for the lower-layer
   collapse and the forces, but not for the upper-layer level.
48. **Baseline shifts of the HoreKa 2 rerun, attributed** (2026-12-13; `~/runs/attrib`, draco and
   cetus, v2412). Every regression FAIL of the rerun (33fd1a6, and 8c37f28 for the backward +
   `ddtCorr` cases) was traced on one host with builds before and after the candidate commits:
   5e89b32 (`iddes_v17run`, before findings 43-45), 33fd1a6 with finding 44 reverted (`f44revert`),
   8c37f28 (`iddes`), 8c6cc10 (`convup`) and the BDF2 merge points bb577ba, 5af3b8c, aa49a6d, 6f670bd
   (`bisect/`). Steady runs to convergence; transients over their first 20-30 steps against the
   baseline force histories. The platform (HoreKa 2 v2506 against local v2412) is no cause: the
   builds before a change reproduce the baselines locally to round-off (V12 α 2 D/h 40: bb577ba on
   draco equals the HoreKa 2 baseline run over 19 steps to the printed digits).
   - **Finding 43** (steady Rhie-Chow flux independent of α_U): every steady case with α_U < 1. The
     pre-43 build equals the baseline (≤ 1.5e-6; V6 ≤ 1e-5) and the rerun differs by: G9 up to 5.8 %
     in the error norms (c333c9c = baseline, 1650c5e = rerun to all digits), G7 steady tutorials
     2e-6 to 3.6e-4 (cylinderRe1, _stl, _alphaField, twoCylinders; the PIMPLE ones 1e-12), V2
     −6.5e-4 (N 41) to −3e-5 (N 161), V3 fixed cylinder −6.6e-5, V4 immersed −8.3e-5 (N 41), V6
     −3.4e-4 in f/Re at D/h 32 (the large relative values at s 0 are f/Re ~ 1e-3), V7 inclined
     channels ~3e-5 in u_tau, V15 wall-function heights ≤ 8.5e-4 in ν_t, V16 immersed C_Dp +6.5e-3 (h133), C_L ≤ 2e-3, and the steady parts of V10, V11, V14 and V5 (Re 20 ≤ 6e-4; not rerun with the pre-43 build, its
     c41af04 run equals the baseline to 7e-12).
   - **Finding 19** (8c6cc10, ibmConvection upwind) in the cases whose baselines predate it (2190505:
     V10, V11, V14). The 8c6cc10 build equals the pre-43 build to all printed digits (V10 Re 100 D/h
     24, V11 Re 100 D/h 24, V14 3Z over 30 steps), so 19 is the whole difference to the baseline.
     The bubble V11 moves most: with 19 the recirculation u_min +13 % (Re 300 D/h 24), τ_max +6 %,
     C_D −1.8 %; 43 then takes back about half (rerun +6.4 %, +3.9 %, −0.9 %). The run without
     ibmConvection is unchanged by 19 and moves only with 43. V10 steady ≤ 1e-3 (C_D −6e-4 at
     Re 200), V14 Re 20 C_D −1.6e-4; first step of V14 3Z 4e-6.
   - **Backward `ddtCorr` for static bodies** (5af3b8c, BDF2 branch, merged in aa49a6d): every
     backward + `ddtCorr` case with a static or rotating-in-place body (V5 Re 100, V10 Re 300, V12,
     V14 3Z). Before, the IBM `ddtCorr` was the Euler form also with backward, inconsistent with the
     backward old-time terms in H; the merge note said only "Euler paths bit-identical", and no static
     backward case was rerun at the merge. First steps (relative to the force at that step): V5
     Re 100 bb577ba = baseline exactly, 5af3b8c 7e-2 at step 4, aa49a6d 4.1e-2 (d0d7f9e, below),
     unchanged from there to 8c37f28 apart from finding 44; V12 α 2 D/h 40 0.16; V14 3Z n16 7e-3.
     At the end: V5 Re 100 C_L amplitude 3.6e-3, St 6e-4; V12 α 2 D/h 40 C_Lrms 0.043 → 0.070 (the
     residual oscillation just above the shedding limit α 1.9), C_D +3.7 %, D/h 80 C_Lrms +7 %,
     D/h 160 ≤ 7e-3; V14 3Z n16 C_L min −0.005 → −0.011, C_D max +1.1 %; V10 Re 300 C_Drms +4 %,
     C_Lrms +2.8 % at D/h 32, ≤ 1e-2 at 48 and 64. Difference to OpenFOAM: the stock
     `backwardDdtScheme::fvcDdtPhiCorr` multiplies both old levels by one coupling coefficient,
     that of the first old level; since d0d7f9e the IBM computes the v1712 coefficient of the level
     two steps back from that level. With a constant `ddtPhiCoeff` the two agree.
     Test with the stock single coefficient (2026-12-13, throwaway tree `bisect/stockcoef`, full runs
     on draco): V5 Re 100 St 0.300966, C_Dmax 3.25524, C_Lmax 0.993288, C_Lmin −1.03013 against the
     current 0.300946, 3.25525, 0.993287, −1.03013; V12 α 2 D/h 40 C_Lrms 0.06982, C_D 0.320002,
     C_M 0.495848 against 0.069818, 0.319997, 0.495849. The coefficient form does not matter (≤ 7e-5);
     the shift is the change from the Euler to the backward form of `ddtCorr`. Both baselines and
     the rerun lie within the DFG 2D-2 tolerances (C_Lmax 0.9898 / 0.9933 against 0.98657 ± 1 %).
     Decision (user, 2026-12-13): the code stays as it is (backward form, own coefficient per level).
   - **Finding 44** (pressure normalisation): small in the transients (V5 Re 100: 7e-7 in the
     first step, 4e-7 of the lift history over t 0-2 against the 2.5e-3 shift above), but it is the
     whole shift of the V6G Stokes-box time-step scan: terminal velocity at Δt 0.005 1.0125 → 1.0084
     (the pre-43 build and `f44revert` give 1.011536 at t 1, 8c37f28 1.008489). The V6G Re 128
     rotation (+7e-4) and β (+0.58 %), both REPORT, were not separated (44, 6f670bd and 1deeb0d are
     the candidates); all gated V6G values agree with the baseline within 2e-4.
   - **Transpose viscous stress with the group-averaged gradient** (4139c3c, finding 23, after the
     V7 baseline 8c6cc10): V7 inclined channels, u_tau ≤ 9.4e-4 (h10 tilt 1:2: pressure gradient
     −1.8e-3 with 4139c3c, its parent 30050b4, the 8c6cc10 build and the free-motion branch equal to
     the baseline to 3e-10). The periodic strips (wall parallel to the mesh) are unchanged.
   - **Finding 45** (`ddtPhiCoeff` −1 with backward): G7 moving tutorials (oscillatingCylinder
     6.9e-5, galileanTranslating 1.0e-5), identical at 33fd1a6 and shifted at 8c37f28.
   - **Finding 23 free-slip fixes** (e6d8b5e, 30050b4, after the V15 baseline 87d4ddb): V15 `lead`
     (a free-slip box ahead of the plate) is already shifted with the pre-43 build (C_D +5.1e-4, ν_t
     +9.7e-4), and 43 adds < 1e-6; the plate without the box is unchanged by both.
   - **Not the code**: V16 bf_wr (stock simpleFoam) C_L +1.7 %. The suite runs 120 000 iterations;
     the baseline came from the chunked local run continued to 480 000 (stationary). At 120 000 the
     run is not stationary (C_L, C_D change 3.3e-3 over the last 10 %).
   - **Metrics without a usable relative tolerance**: V10 C_L of the steady axisymmetric sphere
     (|C_L| ≤ 3e-5, zero by symmetry: relative changes up to 21x), V12 α 0 mean C_L (has an atol),
     V14 3Z n16 C_L min.
   Nothing in the shifts is unexplained. 19, 43, 44, 45 and 4139c3c are documented fixes; the static
   backward `ddtCorr` is a consistency fix that was not recorded as a result change until now.
   **Baselines re-accepted from the HoreKa 2 rerun** (user, 2026-12-13): G9, V2, V3, V4, V6, V7, V11,
   V15, V6G from 33fd1a6 (`results/33fd1a6_hk2v2506`), G7, V5, V12, V14 from 8c37f28
   (`results/8c37f28_hk2v2506`). Every reference check keeps its status. V10: the regression of the
   force coefficients gets the load-scale absolute tolerance of V12 (RTOL times the run's max |C_D|,
   |C_L|; the C_L of the steady axisymmetric runs is zero by symmetry), then accepted from 8c37f28
   (user, 2026-12-13); against the old baseline the worst is then the Re 20 bubble length x_s at D/h
   48 (4.6e-3, findings 19 and 43). V16: bf_wr (REPORT against TMR since 2026-11-24, not settled at its
   120 000 cap) leaves the regression metrics (kept as `report_metrics`), then accepted from 33fd1a6
   (user, 2026-12-13; the record's bf_wr metrics moved the same way at acceptance).

49. **Three reports of the NeoN port session on the hybrid models** (2026-12-13, all confirmed on
   the reference, user decisions the same day):
   - G11 a) and c): the U and ν̃ `smoothSolver` (symGaussSeidel) stopped at its 1000-sweep cap in
     every solve (a 150/150, c 80/80; ν̃ final residual 2e-5); the gates passed because serial and
     parallel stalled alike. Now PBiCGStab + DILU (b560a74): ν̃ final residual ~1e-16, no capped
     solve, G11 29 PASS. G11 has no regression baseline.
   - The written f_d (`turbulenceFields fd`) in the standard shielding was OpenFOAM's, from
     fvc::grad(U), while the length scale uses the gradient over the fluid. `fd()` now takes the
     fluid gradient in both modes (DDES 1 − tanh((C_d1 r_d)^C_d2), IDDES max(1 − f_dt, f_B)); a
     diagnostic only: G11 U, p, ν̃, ν_t and d̃ bit-identical before and after.
   - OpenFOAM's `SpalartAllmarasDES::psi` returns 0 with `lowReCorrection false` (v2212 to v2506:
     the field starts at zero), so the LES length would be 0. ibmSpalartAllmarasDDES/IDDES now stop
     with a message in that case, as the port does; no case used it.

50. **V17 wall-function stress balance was sampling noise** (2026-12-13, `~/runs/attrib/V17ext`,
   draco): the HoreKa 2 wf runs (8c37f28) continued from t 260 to 660. Max outer-layer deviation
   (gate 0.05): stock 0.122 (t 60-260; halves 0.031 / 0.122) → 0.052 (60-660) → 0.029 (260-660
   alone); immersed 0.094 → 0.039 → 0.011. u_tau immersed/stock −1.04 % (gate 1.5 %). Decision (user):
   the wf runs average over t 60-660 (wr keeps 60-260), the gate stays 0.05, and the stock wf
   balance is REPORT (the reference, not the subject). v17.py continues reused runs to their window
   and keeps the earlier log as a segment (`log.<app>.t<a>-<b>`).
   HoreKa 2 record (continuation job 161242, evaluation 161329, v2506, key 7e11769, record in the clone
   `cutCellIBM_sa2_v17eval`): V17 PASS; wf balance immersed 0.036 (PASS), stock 0.036 (REPORT); u_tau
   immersed/stock −0.83 %; wr unchanged (balance 0.019–0.026, u_tau pairs +0.11 / −0.03 %).

51. **Backward with `ddtCorr`: second order in time and stable on 2:1 grids by default**
   (2026-12-13; research branch `ddtcorr_stab2`, note `doc/ddtcorrStab2.md`, runs
   `~/runs/ddtcorr_stab2`; merged f2fca63). User: backward exists for second order in time, so it must
   be second order and stable on the 2:1 interfaces an immersed mesh always has. Two parts, both needed:
   - The pressure part of the Rhie–Chow deviation, interpolate(rAU ∇p) against interpolate(rAU)
     interpolate(∇p), differs by O(Δt²) where the momentum diagonal jumps between neighbours (2:1 faces);
     the steady deviation then has a first-order part (2:1 Taylor–Green, coefficient 1: order 1.96 →
     1.54). `ddtCorrPressure`: the lagged pressure flux in the time-consistent form of Bartholomew et
     al. 2018 (JCP 375:177, eq. 47–51), written per fluid volume (rAU α, ∇p/α). Order 2.00 at every Δt.
   - The old deviation decays as dd/dt = −a d − P; at 2:1 inflow faces linear convection makes the
     convective diagonal negative and a < 0 (finding 45). The gain cap made a = 0 there (linear drift).
     `ddtCorrDiag positive`: the old-deviation coefficient from 1/(A − min(convective diagonal, 0)),
     acting only where that diagonal is negative. V12 α 0 and α 2, D/h 40, to t 150: corner deviation
     bounded (α 0 between −3e-5 and 1.4e-4; −1: 3.9e-4), no growth or drift.
   Defaults now: backward + `ddtCorr` → `ddtPhiCoeff 1`, `ddtCorrDiag positive`, `ddtCorrPressure yes`;
   Euler unchanged (v1712 coefficient, no new terms). The convective diagonal comes from the convection
   matrix of the momentum equation (one assembly; bit-identical to the research build over 20 steps of
   V5 Re 100). Cost about +3 %. Research results against −1: V5 Re 100 D/h 40 C_Lmax 0.99329 → 0.99540,
   St −1.6e-4; V12 α 0 C_D +0.08 %, C_Lrms +0.3 %; V12 α 2 D/h 40 C_Lrms 0.0698 → 0.0846 (+21 %, the
   residual oscillation just above the shedding limit), C_D +1.6 %; oscillating cylinder ≤ 2e-4.
   Gates at f2fca63 (draco): G4, G6, G10, G11 PASS (G10 restart 3.4e-12); G7 moving tutorials move
   (oscillatingCylinder force 5.5e-5, galileanTranslating 1.3e-5 of the load scale; steady ones unchanged).
   Validation to follow (user): V5, V12, V10 Re 300, V14 3Z; baselines re-accepted with the user.
   V5 (HoreKa 2 161322, f2fca63): all checks PASS; Re 20 bit-identical; Re 100 D/h 40 C_Lmax 0.99329 →
   0.99540, C_Lmin −1.03013 → −1.03230 (the research prediction; C_Lmin 1.08 % from DFG), D/h 80 C_Lmax
   0.98594, C_Lmin −1.02108 (0.06 % and 0.02 % from DFG, closer than before), St −1.6e-4 / −0.7e-4.
   Baseline re-accepted from results/f2fca63_hk2v2506 (user, 2026-12-13).
   V12 (HoreKa 2 161323, f2fca63, 12.6 h): 17 checks PASS, 15 REPORT. Gated meshes move ≤ 0.3 %: α 0
   D/h 80 C_D −0.04 %, C_Lrms +0.003 %, St −0.04 %; α 1 D/h 80 C_L +0.02 %, C_D −0.08 %; α 2 D/h 160
   C_D 0.2895 → 0.2886 (ref 0.29 ± 0.02), C_Lrms 0.00525 → 0.00527. Coarse α 2 D/h 40 C_Lrms 0.0698 →
   0.0846 (+21 %, just above the shedding limit), C_D +1.6 %; the residual oscillation decays with
   refinement (0.0846, 0.0087, 0.0053) and C_D converges to the reference (0.325, 0.291, 0.289).
   Baseline re-accepted from results/f2fca63_hk2v2506 (user, 2026-12-13).
   G7 (draco, v2412, f2fca63): only the moving tutorials shift (oscillatingCylinder F 5.5e-5, M 3.2e-6;
   galileanTranslating F 1.3e-5 of the load scale); the 19 other checks pass against the HoreKa 2
   v2506 baseline, so the platform difference is below the gate. Baseline re-accepted from
   results/f2fca63 (user, 2026-12-13).
   V14 (HoreKa 2 161324, f2fca63, 29.4 h, 3D-1Z reused): all reference checks PASS; only the
   regression check fails. 3D-1Z is steady and unchanged. 3D-3Z D/h 46.8: C_Dmax +0.03 %, C_Lmin
   −0.01268 → −0.01258, C_Lmax +0.07 %. The coarse D/h 15.6 mesh moves most: C_Lmin −0.0111 →
   −0.0217 at dt/2 and −0.0139 → −0.0217 at dt. It is now independent of the time step (dt/2 vs dt:
   C_Dmax 9e-6, C_Lmin 9e-4; before 3e-3 and 25 %). C_Lmin converges monotonically
   (−0.0217, −0.0170, −0.0126). Its Richardson estimate is −0.01111 vs FeatFlow −0.010999 (+1.0 %,
   was +2.7 %), and the C_L(t) L2 difference improves from 0.145 to 0.138. Baseline re-accepted from
   results/f2fca63_hk2v2506 (user, 2026-12-16).
   V10 (HoreKa 2 161325, f2fca63, Re 300 runs only, the steady cases reused): the user had D/h 64
   stopped at t = 216.7 after 48.7 h, because its statistics had been converged since t ≈ 170
   (C_D to 1e-6, St and C_Lrms to ~1e-4) and 16 h on 192 cores remained. It was evaluated with
   `suite.py --unfinished` (52c5b76, branch v10eval on HoreKa 2) in job 175854. The D/h 64
   statistics come over t 107–217 instead of 190–300 (≤ 4e-4 by the force history), and a REPORT
   check names the stopped run. The result key is f2fca63b (same commit; the short hash grew).
   All reference checks PASS, and the steady Re 20–250 runs are bit-identical. The Re 300 changes
   shrink with refinement: D/h 32 C_D +0.22 %, St −0.07 %, C_Lrms +2.4 %; D/h 48 C_D +0.05 %,
   C_Lrms +0.6 %; D/h 64 C_D 0.66373 → 0.66382, St 0.133899 → 0.133906, C_Lrms +0.16 %. The time
   step no longer matters: D/h 32 dt/2 vs dt differs by 2.3e-6 in C_D, against 7.9e-4 before.
   Baseline re-accepted from results/f2fca63_hk2v2506 (user, 2026-12-16). With V5, V12, G7 and V14,
   finding 51 is validated.

52. **V18 wall-function pressure: capped final solves from a start kick and parallel cuts through
   anisotropic cells** (2026-12-13, reported by the NeoN port, `~/runs/v18p`). HoreKa 2 run 153312 (8
   processes, PCG with linkedGroup over GAMG, pFinal 1e-7): pFinal reached the 1000-iteration cap in
   wf_sa 16, wf_iddes 47 and wf_ddesz 20 of 6000 steps. The first 5 steps stopped at 1e-3 to 5e-5; the rest
   stopped at 1.1e-7 to 7e-7.
   - Not the assembly: a dump of the first p matrix (diagnostic build outside the tree) is identical
     serial and on 8 processes. The two sides of each processor face agree to 5e-16; faces, diagonal
     including the coupled coefficients and source match serial to 3e-13, 1e-9 and 8.5e-11. Not the
     varying preconditioner either (the NeoN session: one fixed cycle stalls alike), nor linkedGroup
     (identical with plain GAMG). Global coarse levels (masterCoarsest, converged or direct coarsest)
     do not help.
   - Start kick: `v18.py` started the transients from the steady U, p, ν̃, ν_t without phi. The
     first step lifted the whole pressure field by +0.51 (about ½U∞², out to 660 chords; far-field face
     p −0.9 to 2.35, back to 1e-4 by t 6). The remaining error is this nearly uniform level. Fixed in
     5f817bb: phi is copied too. Initial residual 0.91 → 0.20; the suite solver reaches its tolerance.
   - Parallel hardness: the background mesh is a tensor-product grid graded from 0.002 to 500 chords,
     so the strips outside the core reach aspect ratios around 10⁴ (coupling ratio ~10⁸). Beyond
     r = 1, half of the scotch processor faces carry about half of their cell's diagonal: the cuts
     sever the strong couplings, and per-processor preconditioners cannot follow them. DIC-PCG
     iterations to 1e-11:

     | Decomposition | Iterations |
     |---|---|
     | serial | 616 |
     | 2 scotch | 2869 |
     | 8 scotch | 4533 |
     | 8 slabs (x / y) | 5213 / 3313 |
     | 8 hierarchical | 4966 |
     | 8 rings (core in 3, the graded region in 5 groups of whole index rings; no link face cut) | 636 |

     A far-field fixedValue p does not change the counts, so the anchoring is not the cause. The suite
     solver on the ring decomposition: 20 iterations to 7e-12 (3 s); on scotch it stops at 5.6e-9 after
     the 3000 cap (40 s).
   - Late caps in wf_iddes (t 3.9, 5.2, 5.8): not separate events. In the resolved flow the pFinal
     initial residual is 1e-3 to 4e-3 every step, rising with the unsteadiness, so reaching 1e-7 takes
     100 to 400 iterations on scotch and the tail hits the cap. wf_sa (steady flow) settles at 5.
   - Effect: cost and the first unconverged steps only. The solved system is the same as in serial,
     the verdict uses later averages and forces (a uniform p offset does not change them). The NeoN
     port's AMG (coarsening across ranks) solves the scotch case in 25 iterations.
   - Remedy (user, 2026-12-13): a decomposition constraint, not a solver change. `stiffFaceZone`
     (9069ee8, mesh only) writes the faceZone stiffFaces of the faces whose conductance |Sf|·δ is at
     least 10 times the weakest face of both cells (aspect ≳ 3). decomposePar keeps them on one processor
     through the same preserveFaceZones entry as the link faces, and ignores a missing zone (identical
     decomposition). V18 wf, 8 processes scotch: DIC 628 (serial 616), suite solver 29 and 22
     iterations; 268 glued groups, largest 3 % of a processor's share, cells per processor within 2 %.
     V18 bf (stock pimpleFoam): DIC 4259 (serial 4243, unconstrained 6684).
   - Not this cause: GAMG-PCG stalls on the body-fitted V18 C-grid also in serial (0.19 after 3000 at
     the first step; the HoreKa 2 runs average 7 iterations later). Probed 2026-12-21 (every
     agglomeration, smoother and coarsest-level variant stalls, DIC converges; `doc/hpcBudgetPlan.md`
     §5): negligible in cost, not pursued.
   - Suite (user: suite-wide): `common.LINK_CONSTRAINT` names both zones, `common.link_zone` also writes
     stiffFaces, `common.STIFF_CONSTRAINT` and `common.stiff_zone` for the body-fitted cases (V16, V17,
     `bodyfitted.py`); the NACA generator and the V18 snappy Allrun write the zone before decomposePar.
     Zones on the current meshes: V16 C-grids 76 000-189 000 faces (largest group 2-4 % of a share),
     V16 immersed h133 69 000; V5, V10, V14 and the V17 channels none, so their decomposition is
     unchanged. G8 and G11 (decomposition gates), V6G and V13 keep their own dictionaries.

53. **Adaptive mesh refinement: four defects found by the new gate G12** (2026-12-20,
   `doc/amrTier2Plan.md`, runs `~/runs/amrgate`). The AMR library had been exercised by no gate since
   its merge (b2fac56, 2026-11-07); G12 runs it with the current defaults. None of the fixes acts
   without a topology change, so no accepted result moves.
   - Old-old flux not rebuilt at the first refinement (`ibmRefineFvMesh::correctFluxes`): the flux
     of every stored level is rebuilt on the changed faces from the velocity of the same level, and
     the loop stopped where the velocity had no older level. At the first step the solver keeps the
     flux two steps back (backward `ddtCorr`), the velocity only one: that flux stayed as mapped.
     The AMR tutorial (backward, as the README recommends) ended in an FPE in its first step;
     Euler and backward without `ddtCorr` ran; G12 c) had 2.7e-2 instead of round-off. Now the
     deepest stored velocity serves the deeper flux levels (the start-up state). c) 5.8e-13.
   - Wall distance computed before the geometry: `wallDist::updateMesh` recomputes during the
     topology change, before `cutCellGeometry::updateMesh`, and clears its request, so the later
     `movePoints()` of `ibmRefineFvMesh` did nothing. `ibmLevelSet` now skips a call while the
     geometry has the old size, and `updateWallDistance` requests the recompute through
     `wallDist::updateMesh` with an identity map.
   - The wall-distance fields are not mapped: OpenFOAM's `wallDist` constructs y and n with
     `NO_REGISTER` (stock OpenFOAM does not resize them on topology changes either), so after a
     refinement they kept the old size and SA read past them (NaN in nuTilda in the first step).
     `ibmLevelSet::correct` brings y to the current mesh; n follows from grad(y). G12 g) (IDDES) now
     bit-identical to the static run.
   - Force jumps at adaptation steps: the fluxes rebuilt on the changed faces are not divergence
     free on the new mesh, and ddtCorr carries the old levels into the pressure equation as an
     impulse of order 1/Δt (C_D jumps up to 0.19 with backward, 0.03 with Euler; the zero-crossing
     St doubled). `ibmPimpleFoam/correctPhi.H` (static bodies) projects every stored flux level onto
     div(phi) = 0 after a topology change with the operator of the pressure equation (unit mobility,
     linked groups merged), the pressure unchanged. Median change at adaptation steps 2.8e-3 → 2.5e-4
     (ordinary step 2.2e-4), largest 0.19 → 3.2e-3.
   The AMR tutorial moved to backward, `consistent yes` and PBiCGStab with `linkedGroup` for U
   (README; Gauss-Seidel stalled at its sweep cap on linked cells). G12 PASS (d6b51ef-dirty, hydra,
   21 min on 8 cores): a), g) bit-identical; b) St 0.63 %, C_D 0.32 %, C_L amplitude 0.99 %, change
   ratio 2.4; c) 5.8e-13; d) 0.63 %; e) 8.5e-11; f) ≤ 7.8e-11. Tolerances of b) and d) set by the user
   from these runs (St 1 %, C_D 0.5 %, C_L amplitude 3 %, ratio 5, d) 1 %).

54. **Adaptive refinement following a moving body: momentum lost at every adaptation** (2026-12-21,
   `doc/amrTier2Plan.md` step 3 prerequisites, runs `~/runs/amrgate/{movkick,prolong,free,trans,final}`).
   Before adaptive V6G, G12 measured the moving-body path, which finding 53 had left without the flux
   projection.
   - Symptom: a free cylinder (Re 20, constant external force, zero net flux, the band following it)
     ended 1.8 % slower than on the uniform fine mesh after 20 time units, the loss summed over the
     adaptation steps (each one slowed the body; ordinary steps +1.7e-3), independent of the
     adaptation interval (every 5 or 10 steps: −1.0e-2, −1.1e-2). A prescribed translation at the same
     Re: the drag jumped by −0.10 (16 %) at every adaptation and relaxed over the next steps, mean drag
     +1.5 %. Without coarsening the jump stayed (−0.087); with the band 4 instead of 2 cells wide it
     dropped 20-fold: the cells refined ahead of the body, in the boundary layer.
   - Cause 1: a refined cell passed its velocity to its children (`polyAddCell` from a master cell; a
     coarsened cell takes the mean of its children, conservative). The step in the boundary layer
     ahead of the body acted at the next step. `ibmRefineFvMesh` now prolongates linearly: the fields
     of `prolongate` (default `(U)`, every stored time level) take the parent value plus its gradient
     (`cellLimited Gauss linear 1`) times the offset of the child centre, except at the walls (cut, or
     next to a cut or solid cell). Pressure prolongation changed nothing (solved again).
   - Cause 2: the flux projection after a change (finding 53) acted for static bodies only. For moving
     bodies it must keep the mass source of the wall in the cells the wall cut at each stored level:
     projecting onto the divergence each level had before the change (mapped) broke the free stream
     of G12 c) (2.7e-3; a refined cut cell gives its source to all its children); projecting onto
     div(phi) = 0 two layers away from the walls left out the cells refined ahead; with no margin the
     neighbours of the cut cells were projected (jump +0.30). Now: the fluid cells not next to a cut
     or solid cell, for all bodies (valid while a body moves less than half a cell per step).
   - Restart: the first update of a run always built the mesh, so a restart adapted once more at its
     first step; with a moving body the mesh changed (free cylinder restarted at t 10: 1e-5 to 4e-5).
     The forced first update is now that of a background mesh only, and the schedule counts the time
     index: restart against continuous 2e-11.
   - Now: translation jump +0.009 against ±0.013 per ordinary step, mean drag +0.06 %; free cylinder
     −0.24 to −0.41 % from t 5 on, not growing (a mesh difference; −0.26 % at t 20), the adaptation steps take 2.0e-3 (from 2.1e-2);
     at Re 0.1 within 0.09 %; the oscillating cylinder (Re 0.6) keeps a zero-mean one-step spike of
     1.8e-3 of the force rms (from 2.3e-3). G12 h) added: free cylinder against the uniform mesh, the
     velocity change over the adaptation steps, restart right after an adaptation.
   G12 at 65016a7 (draco, 17 min): every check PASS; b) St 0.61 %, C_D 0.28 %, C_L amplitude 0.87 %,
   change ratio 1.40 (from 2.4); c) 5.4e-13; d) 0.64 %; f) ≤ 1.8e-11; h) 0.26 %, 0.20 %, restart
   ≤ 2.2e-11; e) 1.0e-10. The regression against the 9072bc9 baseline moves with b), d) (intended).

55. **Adaptive refinement: a first refinement at a cyclic patch crashed** (2026-12-21, runs
   `~/runs/cyclicamr`). A box region crossing the cyclic patches of the free-cylinder box stopped
   at the first adaptation in the cyclic face ordering (`cyclicPolyPatch::order`: faces do not
   match).
   - Scope: every refinement that reached a cyclic patch at the first topology change, a strip, a
     box touching one side, the whole box; 2-D (hexRef4) and 3-D (hexRef3D); transform `unknown` or
     `translational`; one cyclic pair or two. Stock `dynamicRefineFvMesh` (hexRef8) of v2412
     with `pimpleFoam` crashes the same way, also when its first refinement is at step 3. G12 h)
     never hit it: its first refinement is away from the cyclics, the later ones cross them.
   - Cause: `dynamicFvMesh::New` builds a mesh registered with `doInit` in two steps, the
     constructor, then `init()`; only `polyMesh::init` computes the cyclic transforms. The
     refinement engine, built in the constructor, syncs over coupled patches and so cached the
     global coupling data with no transforms. Until the first topology change rebuilt it, positions
     synced over a cyclic took the other side's untransformed value: the midpoint of an edge of the
     patch at x = 0 came out at x = 10 (84 edges of the 21² box). A standalone sync on the read mesh
     moves no edge.
   - Fix (39728b8): `ibmRefineFvMesh` builds the engine in `init()`, after the base mesh. The
     transforms are there at the first adaptation, the sync moves no edge, and all the crash cases
     run. Free stream of G12 c) with a strip across both cyclic pairs and with crossing boxes:
     4.2e-13, 4.1e-13. G12 at 39728b8 (draco, 18 min): every check PASS, regression 0 against
     65016a7 (the fix acts only where the run crashed before).
     G12 c) gained the crossing boxes as a check (user, 2026-12-21, 1111a44, tolerance 1e-10 as c),
     not a regression metric): 4.1e-13 over 15 refinements; G12 at 1111a44 (draco, 17 min) PASS,
     regression 0.

56. **Force jumps at the steps after an adaptation in parallel runs: RESOLVED, a6a86fb** (2026-12-22, V9,
   DFG 2D-2 on 8 ranks). Diagnosis `~/runs/v9/jumps/`, runs `~/runs/suite/a6a86fb/{V9,G12}`.
   - Symptom: C_L departed from its periodic signal at the step after an adaptation by up to 1.8 % of the
     amplitude (uniform mesh 0.006 %). St and the mean amplitude were not affected.
   - Cause: coarsening left the values of the old neighbour cells on the coupled patches of the mapped fields
     (refinement and load balancing evaluated them). The solver does not evaluate the old levels of U
     again; `ddtCorr` took their face flux, different on the two sides of a processor face: a mass source
     ~1/Δt for two steps (continuity error 7e-7, then a third of it, then 1e-11). Without coarsening, no jumps.
     The mapped pressure and the number of outer correctors had no effect.
   - Fix: `ibmRefineFvMesh` evaluates all coupled patches after every topology change. Largest deviation of C_L
     1.8 % → 0.046 % (r.m.s. 0.4 % → 0.009 %; uniform 0.006 %, 0.002 %).
   - Two smaller defects of the same path, found by comparing 4 ranks with serial: a face only reversed by
     the adaptation counted as changed, so its flux was rebuilt in serial but not on a processor patch (it
     now keeps its flux, with the sign); the wet-face fraction two steps back on new faces was that of an
     arbitrary other face (now that of the rebuilt geometry; also registered, so it is resized after a restart).
   - Why G12 missed it: no parallel run of it coarsened. New check in e): oscillating cylinder through
     refinement and coarsening, 4 ranks against serial, 1e-8: 2.6e-12 (before the fix 4.0e-3, FAIL).
   - Effect on results: G1–G11 and V3 at a6a86fb PASS with their regressions. G12: every check PASS, regression
     moved in the adaptive runs only: b) St, C_D, C_L amplitude by 0.015, 0.012, 0.043 %; d) 0.00639 →
     0.00636; h) velocity against the uniform mesh −0.26 → −0.28 % (limit 1 %), its change summed over the
     adaptation steps 2.0e-3 → 5e-5. V9: every check PASS; the uniform
     runs unchanged to round-off, 2D-2 adaptive within 3.3e-5, the force differences of the moving cylinders
     by 0.1 and 0.6 %. G12 and V9 baselines re-accepted from a6a86fb (user, 2026-12-23).

57. **V12: the body-fitted reference was averaged over samples, not over time** (2026-12-22). `meshes.
   periodic_statistics` took the mean of the samples; the body-fitted runs followed a Courant number (maxCo
   0.5), so the phases with small steps counted more. α = 1: C_L −2.4994 → −2.4883 (0.45 %), C_D 1.0830 →
   1.0849; α = 0 ≤ 0.03 %, α = 2 unchanged. Now weighted by the time step. Runs with a fixed step (all
   immersed V12, V10, G12) are not affected. With the corrected value the immersed C_L at α = 1 is
   −0.81 % at D/h 80 and −0.08 % at D/h 160 (finding 7 quotes the old numbers).
58. **V12 α = 1.9 lies on the shedding threshold, and which side depends on the mesh** (2026-12-22). r.m.s. of
   C_L over the last 50 of 300 time units: body-fitted M 64 0.114, M 128 0.002; immersed D/h 40 0.335 (constant),
   80 0.106, 160 0.015 (the last two still decreasing). On the finest meshes of both methods the start-up
   oscillation dies out, C_D 0.3236 (D/h 160) against 0.3218 (M 128). Mittal & Kumar report shedding up to
   α = 1.91, C_Lrms 0.069 at 1.9; here the threshold is slightly below 1.9. The means are judged at D/h 160, the
   r.m.s. and St are REPORT and not in the regression.

59. **W1 Windsor body: drag of the hybrid runs too low, partly because of the wake grid** (2026-12-30, OPEN). With
   4.8 mm cells in the wake C_D is 0.251 (body-fitted) and 0.263 (immersed) against 0.330; the wake is 9–14 cm too long and the base suction
   too weak. `SLADelta` halves the eddy viscosity of the shear layer and leaves the drag (0.255): not a late switch from
   RANS to LES. Shear layers at 2.4 mm (immersed, refined once by `ibmRefineFvMesh`): 0.292, the wake length and the side force
   as measured. Left: 12 % in C_D, all of it base suction (0.040 in Cp); fluctuations too strong from x = 0.7 m on. The drag is not monotone in
   the wake cells (0.281, 0.263, 0.292 at 9.6, 4.8, 2.4 mm): no extrapolation. Next: 1.2 mm with half the time step on
   HoreKa 2 (user).
60. **W1: lift too negative in every run** (2026-12-30, OPEN). C_L −0.13 to −0.17 against −0.038, body-fitted and immersed, SA
   and hybrid. The measured suction on roof and sides is 0.03–0.05 stronger than in every run. Neither the immersed wall nor
   the wake grid; cause not known.
61. **The immersed solvers cannot start with an outlet condition that reads phi** (2026-12-24, OPEN). They evaluate U
   before phi exists, so `inletOutlet` stops with an error; W1 uses `zeroGradient`.
62. **G12 b), e): the tutorial `amr/cylinderRe100` ran with schemes that do not fit the second-order walls: RESOLVED, 917173a**
   (2026-12-31, found through the NeoN port). `secondOrder true` (default since 2026-11-03) needs `cutCellCorrected` in
   `laplacianSchemes` and `snGradSchemes`; the tutorial still had `corrected`. The solver warned in the logs, nobody read it. Of
   28,994 stored suite logs only the four runs of this tutorial in each G12 have the warning. Fixed in the tutorial; the suite now
   fails a run whose log has it (`common.check_schemes`). No solver source changed. G12 at 917173a (hydra, 21 min): every check PASS.

   | b) Re 100 | a6a86fb | 917173a | change |
   |---|---|---|---|
   | St adaptive / fixed | 0.16949 / 0.17056 | 0.16982 / 0.17086 | +0.19 / +0.17 % |
   | C_D adaptive / fixed | 1.5075 / 1.5119 | 1.4937 / 1.4989 | −0.91 / −0.86 % |
   | C_L amplitude adaptive / fixed | 0.3158 / 0.3188 | 0.3089 / 0.3141 | −2.2 / −1.5 % |
   | adaptive against fixed: St, C_D, C_L amplitude | 0.63, 0.29, 0.92 % | 0.61, 0.34, 1.65 % | limits 1, 0.5, 3 % |

   e) with load balancing 1.0e-10 → 4.9e-10 (limit 1e-8); the metrics of all other parts identical. Baseline re-accepted from
   917173a (user, 2026-12-31).
63. **Wall normal of the hybrid models wrong along processor cuts: RESOLVED, 6a4db16** (2027-01-01, found by the NeoN port: G12 g) on
   2 ranks 1.2e-7 from serial in the force; runs `~/runs/decomp`). `ibmLevelSet` stored on the processor patches the wall distance of
   the face centres; OpenFOAM expects the value of the neighbour cell there. grad(y), and with it the wall normal of the IDDES
   filter width and of the ZDES2020 shielding, was wrong in the cells along a cut. Now the coupled patches are evaluated.
   - Affected: parallel runs with IDDES or ZDES2020 and a curved (or oblique) immersed wall. Not: serial runs, SA, standard DDES (old and new
     bit-identical), walls parallel to the grid (only the length of grad y was wrong, not its direction). No AMR needed.
   - Size: cylinder on 21 x 21 cells, 2 and 4 ranks: dTilda up to 6 % off in cells along the cut, forces 6e-8 to 9e-7 from serial;
     now 1.6e-10. W1 (ibm5_ddes, 96 ranks, old against new library from t 1.2061): after one step dTilda > 1 % off in 0.023 % of the
     cells, nut in 0.0005 %; over 139 steps the force differs by at most 8e-6 of the drag (its own r.m.s. 3 %): W1 stands. V17: plane
     walls, not affected. V18 (airfoil, IDDES and ZDES2020): affected in principle, not measured.
   - Why G11 missed it: its serial/parallel checks had plane walls only. New in c): a cylinder on 2 x 2 ranks, standard and ZDES2020
     shielding, ≤ 4.0e-10 (limit 1e-9; before the fix up to 1.1e-1 in dTilda, 2.5e-2 in nut).
   - G1–G12 at 6a4db16 (draco): all PASS with their baselines, no re-acceptance.

### Decisions (2026-11-07)

- **D1** Tier-1 baseline accepted from 5008932 (`validation/suite/baseline/`), V12 with its FAIL;
  V12 is re-accepted after D3/D4.
  Done (2026-11-10): baseline re-accepted from e7d742a (G1–G9, V1–V5, V7, V13, V15; V1–V5, V7,
  V13, V15 bit-identical to c8c771f; G9 with the metrics of finding 9) and V12 from c8c771f
  (no cut cell touches an outer boundary, e7d742a cannot change it): every V12 check against
  the literature and the body-fitted references passes, α = 2 at D/h = 160 C_L −5.357 (the same
  case on 128 instead of 48 ranks agrees to 6 digits). G7 takes the moving-body change of
  finding 4.
- **D2** (finding 6) Body-fitted DFG 2D-2 with one pass at D/h = 40 first, to separate generic
  PISO from lagged wall terms; then 2–3 outer correctors in the transient tutorials and docs.
  Done: generic PISO (finding 6); `amr/cylinderRe100` to 3 outer correctors, README.
- **D3** (finding 7) Body-fitted rotating cylinder at α = 1 (O-grid, same domain, BCs and
  rotating-wall velocity) as independent reference; the check stays FAIL until then.
  Done (668471e): the IBM agrees with it, figure 11 does not (finding 7).
- **D4** V12 α = 2: add D/h = 160 (steady, locally).
  Done: −5.073, −5.303, −5.358 at D/h = 40, 80, 160 (body-fitted −5.375): converging.
- **D5** (finding 2) Junction pressure stays REPORT in G9; fixed before V14–V16 (tier 2).
- **D6** (finding 3) 45° wall: locate the cells of the max error and isolate the cut topology now.
- **D7** (finding 4) Minimum nSubSamples (16 in 2-D) in tutorials and docs with a warning below
  it now; wall area independent of the sub-sampling later.
- **D8** (finding 5) Bisect V3 over bc08f21, b01303a, 7f50469; regenerate the notebook reference
  if the change is intended.
- **D9** Merge feature_amr right after D1; rerun tier 1 on the merge against the baseline; the
  D2–D8 work continues on the merged branch.

### Decisions (2026-12-17): HPC budget (`doc/hpcBudgetPlan.md`)

User, 2026-12-16: the suite burns HPC hours that GPU projects could use, on relatively simple problems.
Levers measured locally (V14 n16, V10 dh32 probes), decisions accepted one at a time on 2026-12-17:

- **D1** Classes strict and physics (§4). Physics cases: references and body-fitted runs decide, the
  regression is REPORT (`Result.reported`).
- **D2** Time step ×4 for physics cases: V14 Courant ≤ 2 (was 0.5), V10 dt 0.04 (was 0.01). The half-step
  check runs stay. Probe: V14 n16 C_Dmax +1.7e-4, C_Lmin −0.37 %; V10 dh32 C_Lrms −0.07 %, St −0.05 %.
- **D3** Solver tolerances p 1e-7, U 1e-8 for physics cases; 3 outer correctors for shedding flows
  (V10, V6, V6G, V18; dt ×4 with 2 outer moved V10 C_Lrms by +0.45 %), 2 for V14. Gates and
  verification unchanged.
- **D4** One Slurm job per run (§6: `--only`, `split.py`); the HoreKa 2 cpu partition shares nodes, so a
  job is billed for its own cores only.
- **D5** V10 Re 300: dh32 from the Re 250 state to t 300 as before; dh48 (and dh64) start from the
  nearest-cell map of the next coarser Re 300 state (`v10.map_from`) and run t 0–149.5, statistics over
  t 40–149.5, with a REPORT of the drift between the window halves.
- **D6** Finest meshes only at milestones (`--finest`).

Implemented in 6232fd2, tested locally (3ccf022). First full runs at key d6b51ef (2026-12-19, HoreKa 2
down for a security issue, so on the workstations; user: up to 12 h running, then 4 h pause, resume only
if the machine is still free):

| case | host | wall | core-h | last HoreKa 2 round | against the f2fca63 baseline |
|---|---|---|---|---|---|
| V14 | istmdraco, --jobs 128 | 2.0 h | ~140 (steady n48 94) | 5 620 | 3Z C_Dmax ≤ 0.005 %, C_L ≤ 0.36 %; 1Z ≤ 0.012 %; max Co 1.92 |
| V10 | istmhydra, --jobs 96 | 5.8 h | ~400 | ~9 350 | Re 300 dh48 C_D −0.0005 %, C_Lrms +0.27 %, St −0.11 %; dh32 ≤ 0.05 %; steady ≤ 0.003 % |

Both PASS; every reference check that passed before passes. The V10 regression score (1861) comes from
the dh64 metrics that are no longer run, the noise-level C_L (1e-12 to 1e-5) of the axisymmetric steady
runs and the sign of the Re 300 dh48 mean C_L, which follows the dh32 state it is mapped from (|C_L|
−0.03 %). Baselines re-accepted by the user: V14 2002a5e, V10 37386c8 (2026-12-19). The NeoN port agrees
with both (V14 n16 C_Dmax 3.5039367 against 3.503939; V10 dh48 C_D 0.667400, St 0.133605). The other
physics cases keep their baselines and get the budget settings when they next run (user, 2026-12-20).

### Decisions (2026-12-21): AMR meshes for V10 (`doc/amrTier2Plan.md`)

User, 2026-12-20: "The tier 2 cases could profit from proper AMR". The AMR library is gated first
(G12, strict, finding 53); the tier-2 cases get meshes refined once at the first step, solution-adaptive
refinement later. V10 pilot (hydra, key 9072bc9) against the nested boxes (d6b51ef, same host and
settings): the steady runs equal them within the mesh effect (C_D ≤ 0.2 %, θ_s ≤ 0.1°, x_s −1 % at
D/h 48) at 0.56–0.67 of the cells and about half the time; at Re 300 the coarser near wake weakened the
shedding (C_Lrms −5.5 %, St −0.75 % at D/h 48). With the near wake at the finest level for Re 300 (user)
St, mean C_D, C_Lrms, |C_L| and C_Drms equal the nested boxes within 0.4 % at 0.70–0.78 of the cells and
0.61–0.77 of the solver time. The AMR meshes are the V10 default (user, 2026-12-21; `--mesh nested` for
the former mesh); V6/V6G and V14 follow, each after one comparison run.
V11 on the same meshes (user, 2026-12-21: default and baseline): Richardson-extrapolated C_D within
0.03 % of the nested boxes at every Re, observed orders within 0.003, at 0.56–0.67 of the cells.

### Decisions (2026-12-21): pressure solver of the unsteady V10 and V14 runs (`doc/hpcBudgetPlan.md` §5)

Probes on 128 ranks (HoreKa 2 down): V10 dh64 AMR needed 15 iterations per pFinal with the GAMG base of
`linkedGroup` (faceAreaPair agglomeration; factor 0.71 per iteration, 3 at dh48); `agglomerator
algebraicPair` needs 2 (5.3 → 2.1 s per step), masterCoarsest or nCellsInCoarsestLevel 1000 do not help.
V14 n48 3D-3Z: DIC 370 iterations per solve, GAMG 6, GAMG algebraicPair 3 (20.3 → 5.2 s per step). Forces
equal within 3e-8. User: V14 3D-3Z p uses GAMG algebraicPair (ae4d6b8), V10 unsteady p algebraicPair at
all resolutions (d2c108a; the steady solve unchanged). Physics class: the baselines change at the next
run. G12 c) also refines across the cyclic patches (finding 55, user, 1111a44).

### V9 AMR against the uniform fine mesh (2026-12-22, key 39728b8; baseline accepted by the user)

Judged against the mesh effect: |AMR − uniform fine| / |uniform fine − uniform coarse| ≤ 1 for every
quantity. All PASS with the finest level within one diameter of the body (channel level 1, wake level 2
following the vorticity in 2D-2):

| case | cells AMR / uniform | core-h AMR / uniform | ratio to the mesh effect |
|---|---|---|---|
| DFG 2D-1, D/h 80 | 67k / 577k | 0.06 / 6.4 | C_D 0.18, C_L 0.48, Δp 0.02, L_a 0.32 |
| DFG 2D-2, D/h 80 | 102k / 577k | 3.3 / 25.1 | St 0.29, C_D ≤ 0.01, C_L 0.11 |
| oscillating cylinder, 168 cells | 9.3k / 28k | 0.012 / 0.059 | r.m.s. of F_x 0.31 |
| translating cylinder, 168 cells | 9.3k / 28k | 0.039 / 0.18 | r.m.s. of F_x 0.10 |

- **Refinement rule.** With the finest level on the cut cells and two layers only, the 2D-2 lift amplitude
  was 2.6 % low (mesh effect 1.5 %) and the translating cylinder failed (1.27). Finest level within D/2:
  −1.0 %, within D: −0.15 %. A static level-2 box over the wake does not change the amplitude: the
  error comes from the shear layers next to the body.
- **Force jumps** (finding 56, resolved in a6a86fb): C_L departs from its periodic signal by at most
  0.046 % of the amplitude (r.m.s. 0.009 %; uniform 0.006 %, 0.002 %); at 39728b8 it was 1.8 %. The peaks and St
  of all meshes are taken from a harmonic fit (equal to the extremes of the history within 2e-5 on the
  uniform meshes); the deviation is a REPORT.
- 2D-1 needs far fewer cells and iterations than the uniform mesh, and runs serially.

### V12 complete (2026-12-22, key 39728b8; baseline accepted by the user)

α = 0, 0.5, 1, 1.5, 1.9 shedding, 2, 2.5, 3, 4 steady; cost settings in `doc/hpcBudgetPlan.md` §7. References: figure
11 for α = 0, 1 (C_D) and 2, the body-fitted solution (M 128) for the rest; tolerances 2 % or 0.02 for the
means, 5 % or 0.01 for the r.m.s., 1 % for St, 2 % or 0.005 for C_M. Every check PASS at the finest mesh.
Deviation from the body-fitted solution:

| α | D/h | C_L | C_D | C_Lrms | St | C_M |
|---|---|---|---|---|---|---|
| 0 | 80 | 3e-5 (abs.) | +0.22 % | +0.29 % | −0.12 % | −7e-5 (abs.) |
| 0.5 | 80 | −0.69 % | +0.54 % | +1.3 % | −0.08 % | +1.0 % |
| 1 | 160 | −0.08 % | +0.45 % | +1.0 % | −0.05 % | +0.18 % |
| 1.5 | 160 | −0.01 % | +1.5 % | +3.5 % | −0.10 % | +0.13 % |
| 1.9 | 160 | −0.21 % | +0.58 % | (finding 58) | (finding 58) | +0.14 % |
| 2 | 160 | −0.28 % | +0.29 % | steady | | +0.29 % |
| 2.5 | 160 | −0.18 % | +0.24 % | steady | | +0.32 % |
| 3 | 160 | −0.14 % | −0.17 % | steady | | +0.38 % |
| 4 | 160 | −0.12 % | +0.18 % | steady | | +0.57 % |

- The steady runs converge with order 2.3 to 2.6 in C_L. α = 2 as a transient at D/h 80 does not shed (C_Lrms
  0.007).
- α = 1.5: at D/h 80 C_D (+2.7 %) is just outside its tolerance, so it is judged at D/h 160. Its r.m.s. hardly changes
  from D/h 80 (+4.4 %) to 160 while the body-fitted value still falls by 2 % from M 64 to 128: accurate to a few percent.

### V8 complete (2026-12-22, key 39728b8; tolerances and baseline accepted by the user)

NACA 0012, Re = 10⁶, SA, far field at 500 chords, steady. Reference: simpleFoam on the TMR grid 897 × 257. Its own
uncertainty follows from 449 × 129: C_D +0.40 % at α = 0; C_L +0.47 % and C_D −2.6 % at α = 10 (extrapolated with order 2
the 897 grid itself is +0.13 %, +0.16 % and −0.86 % off). Deviation from the 897 grid:

| mesh | α = 0: C_D | α = 10: C_L | C_D | C_D pressure / viscous |
|---|---|---|---|---|
| wall-resolved, 6 levels (3.1·10⁻⁵) | +0.11 % | +0.27 % | +2.4 % | +5.0 / −0.6 % |
| wall-resolved, 5 levels (6.25·10⁻⁵) | +0.65 % | +0.11 % | +4.0 % | +7.3 / +0.3 % |
| wall function, h = 10⁻³ | +7.2 % | −0.37 % | +12.2 % | +13.5 / +10.7 % |
| wall function, h = 2·10⁻³ | +10.7 % | −3.4 % | +36 % | +66 / +3.6 % |
| body-fitted wall function, h = 2·10⁻³ | −7.3 % | stalls | stalls | |

- **Tolerances** (user, 2026-12-22): the mesh with 6 levels within 1 % for C_D at α = 0 and C_L at α = 10, 3 % for C_D at
  α = 10 (the reference is not known better, see above). All other meshes REPORT. Physics class: the regression is reported.

- **Stopping.** A run ends when C_D and C_L stay within 10⁻⁵ over 500 iterations. Residual limits are unreliable here: the
  finest immersed run had its C_D after 4000 iterations and continued beyond 11,000 at α = 0, and stopped too early at
  α = 10. Drift left in the forces, extrapolated from the histories: 0.05 % for the 897 grid at α = 0 (71,246
  iterations), 0.01 % or less elsewhere.
- **Relaxation.** SIMPLEC, U 0.9, nuTilda 0.7: a third of the iterations of U 0.7 with the same forces; nuTilda 0.9
  makes C_D of the wall-resolved runs flicker by 0.2 %.
- **Cost.** Immersed 87 core-h, body-fitted 44. The run with 5 levels at α = 10 took 36 of them because its C_D
  range stayed at 1.4·10⁻⁵, just above the limit; its cap is now 12,000 iterations (settled after 6000). The stalled run is
  capped at 5000 and left out of the regression metrics.

### W1 Windsor body (2026-12-24 to 2026-12-30, code a6a86fb; documented without tolerances or baseline, user)

Question: does the immersed wall give what a body-fitted grid gives on a vehicle, and how far are both from the
experiment? Runs `~/runs/windsor`; set-up, coefficients and comparison in `tutorials/turbulence/windsor/`
(`makeCase.py`, `coefficients.py`, `compare.py`); report chapter W1. Hybrid: DDES + ZDES2020 from the SA state, dt 10⁻⁴ s,
forces over 0.3–1.0 s.

| run | wake cells | C_D | C_L | C_S | base Cp | reversed flow to x |
|---|---|---|---|---|---|---|
| experiment | | 0.330 | −0.038 | 0.151 | −0.305 | 0.920 m |
| SA, body-fitted 6.3 M (bf1_sa) | 4.8 mm | 0.370 | −0.151 | 0.132 | −0.338 | 0.835 |
| SA, immersed 2.2 M (ibm4_sa) | 9.6 mm | 0.368 | −0.174 | 0.135 | −0.336 | 0.835 |
| SA, immersed 9.0 M (ibm5_sa) | 4.8 mm | 0.361 | −0.160 | 0.137 | −0.338 | 0.830 |
| hybrid, body-fitted (bf1_ddes) | 4.8 mm | 0.251 | −0.132 | 0.133 | −0.221 | 1.060 |
| the same with SLADelta (bf1_ddes_sla) | 4.8 mm | 0.255 | −0.135 | 0.131 | −0.224 | 1.040 |
| hybrid, immersed 2.2 M (ibm4_ddes) | 9.6 mm | 0.281 | −0.150 | 0.139 | −0.241 | 1.000 |
| hybrid, immersed 9.0 M (ibm5_ddes) | 4.8 mm | 0.263 | −0.139 | 0.135 | −0.236 | 1.010 |
| **hybrid, immersed 12.6 M (ibm6_ddes)** | 2.4 mm | **0.292** | −0.145 | 0.149 | −0.265 | 0.925 |

- **Immersed = body-fitted** on the same wake cells: C_D −2.5 % (SA), +4.7 % (hybrid), body pressure within about 0.02; the deviation
  from the experiment is four to six times larger. Findings 59 (drag) and 60 (lift) are open in both.
- **Instantaneous fields** (report Figs. 54, 55: |U|/U of bf1_ddes at 1.200 s and ibm5_ddes at 1.206 s, whole planes and zooms with the mesh;
  planes `~/runs/windsor/post/instant`): same attached flow and separation; the immersed shear layers break up earlier; the
  pins (10 mm) are close to the threshold of shedding: the immersed ones at y < 0 shed at 572 Hz, the others weakly or not; body-fitted ones do not, with
  SLADelta two of them weakly; ibm4_ddes does not. Eddy viscosity behind the pins 180–310 ν immersed, 330–560 ν body-fitted. Pin drag 0.0140 against 0.0119: 0.002 of the
  0.012 between the two runs.
- **Refining the shear layers** (`~/runs/windsor/post/mk6.sh`): the finished ibm5 mesh and fields, a field `meanShear` = |curl UMean|
  behind the body (0.45 < x < 1.25 m, z > 0.03 m, 0 elsewhere) read by the `readFields` function object, and in `dynamicMeshDict`
  `refineInterval 1; unrefine false; regions { shear { type field; field meanShear; lowerBound 200; level 5; } }` for one
  time step; then a static mesh. `refineInterval 0` refines only from a level-0 mesh.
- **Cost**: 7350 core-hours in all; the 12.6 M run 27.3 h on 96 cores of hydra (report, chapter Cost).
