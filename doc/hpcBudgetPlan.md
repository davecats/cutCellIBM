# HPC budget plan: fewer CPU-hours for the validation suite

User, 2026-12-16: "we have to find a strategy to reduce the amount of CPU hours that we need on the
HPC system ... we are computing way too long for the relatively simple problems we are addressing."
And: gates and verification keep strict tolerances; physics cases that exercise already verified
functionality only need to agree with the body-fitted run and stay close to the reference data on
small enough grids, not match the previous version of the code, in particular with turbulent
fluctuations. The user chose to measure the levers locally first (short probes, below) and decide
from this document, one decision at a time. Decisions D1-D6 accepted by the user on 2026-12-17 (§3); implementation in §6.

## 1. Where the hours went

HoreKa 2 since 2026-11-20: ~118 000 CPU-h billed (hardware threads; ~59 000 core-h). Two thirds are
three cases: V10 43 000, V6G 22 000, V14 22 000, then V18 11 000, V6 6 000. The finding-51 revalidation
alone cost ~40 000 CPU-h, 30 000 of them the V10 (161325) and V14 (161324) jobs.

One round of V10 and V14 at f2fca63 (per-run wall times from the HoreKa 2 logs, ranks in brackets):

| case | run | ranks | wall | rank-h |
|---|---|---|---|---|
| V14 | 3z n16 dt1 / dt0.5 | 16 / 16 | 1.3 h / 2.6 h | 63 |
| V14 | 3z n24 | 32 | 4.5 h | 144 |
| V14 | 3z n48 | 128 | 29.0 h | 3 710 |
| V14 | job (one node, 192 cores) | 192 | 29.3 h | 5 620, **30 % idle** |
| V10 | Re 300 dh32 dt1 / dt0.5 | 32 / 32 | 3.3 h / 6.2 h | 304 |
| V10 | Re 300 dh48 | 64 | 7.2 h | 460 |
| V10 | Re 300 dh64 (cancelled at t 217 of 300) | 128 | 41.0 h (57 h projected) | 5 240 (7 300) |
| V10 | job (one node) | 192 | 48.7 h | 9 350, **36 % idle** |

Four causes, all in the set-up, not in the solver:

1. **Time step.** Every transient run uses Courant <= 0.5 (V14, user 2026-11-15) or dt 0.01 fixed
   (V10; Courant 0.52, 0.78, 1.04 at dh32, 48, 64). The schemes are second order and implicit.
2. **Iterations per step.** 3 outer x 2 pressure correctors; absolute tolerances p 1e-9, U 1e-10.
3. **Idle cores.** One Slurm job per case holds a full node for its longest run; after the small
   levels finish, a third of the node idles for a day or more.
4. **V10 spin-up.** Re 300 starts on every mesh from the Re 250 solution and integrates 300 time
   units; the statistics window is the last 15 periods (109.5 units). The force history shows
   the statistics converged from t 150-170 (C_D to 1e-5, St and C_Lrms to 4e-4).

## 2. Measured levers

All probes on the local workstations (OpenFOAM v2412, same code f2fca63, `~/runs/cpubudget`), one
lever changed at a time, wall time against the reference run on the same host. Load: the V14 probes
ran three or four at a time on draco (16 ranks each, 128 cores), the combined one alone, so its
speed-up may be a few per cent optimistic. The
reference runs reproduce HoreKa 2 (V14 n16: C_Dmax 3.503770, C_Lmin -0.021705, identical digits).

### V14 3D-3Z n16 (320 k cells, 16 ranks, full t = 0-8, draco)

| probe | speed-up | Co | C_Dmax | C_Lmin | C_Lmax | L2 C_D / C_L to FeatFlow |
|---|---|---|---|---|---|---|
| reference (3 outer, DIC, 1e-9/1e-10) | 1 (5319 s) | 0.47 | 3.503770 | -0.021705 | 0.005813 | 0.0575 / 0.9225 |
| dt x 2 | 1.86 | 0.95 | +6.0e-5 | -0.15 % | +0.02 % | 0.0575 / 0.9223 |
| dt x 4 | 3.45 | 1.89 | +1.7e-4 | -0.37 % | +0.05 % | 0.0576 / 0.9223 |
| 1 outer corrector | 2.31 | 0.47 | -1.5e-5 | +0.03 % | +0.30 % | 0.0575 / 0.9231 |
| 2 outer correctors | 1.27 | 0.47 | -2.3e-7 | 0.00 % | 0.00 % | 0.0575 / 0.9225 |
| p GAMG-PCG instead of DIC-PCG | 0.94 | 0.47 | +7e-11 | 0.00 % | 0.00 % | 0.0575 / 0.9225 |
| tolerances p 1e-7, U 1e-8 | 1.45 | 0.47 | -1.0e-8 | 0.00 % | 0.00 % | 0.0575 / 0.9225 |
| **dt x 4 + 2 outer + 1e-7/1e-8** | **5.65** | 1.89 | +1.7e-4 | -0.36 % | +0.09 % | 0.0576 / 0.9225 |

For scale: the mesh error at n16 against n48 is ~6 % in C_Dmax and ~70 % in C_Lmin; Richardson
C_Lmin is +1.0 % off FeatFlow. The dt x 4 change is 1/200 of the n16 mesh error in C_Lmin, and with
backward (order 2) and dt proportional to h it shrinks ~9x more at n48. GAMG needs 26x fewer
pressure iterations but each costs ~26 DIC iterations at n16; DIC iterations grow with the mesh
(137 per solve at n16, 314 at n48), GAMG's do not, so GAMG should win at n48 (to be measured, §4).

### V10 Re 300 dh32 (629 k cells, 32 ranks, restart from t = 300, 30 units, eridanus)

Compared over t 309-330 (after the restart transient), reference 3776 s.

Changes relative to the reference run.

| probe | speed-up | C_D | C_Lrms | St |
|---|---|---|---|---|
| dt x 2 (Co 1.03) | 1.96 | 0.000 % | -0.034 % | -0.009 % |
| dt x 4 (Co 2.07) | 3.78 | 0.000 % | -0.073 % | -0.046 % |
| 1 outer corrector | 2.64 | +0.006 % | +1.9 % | -0.66 % |
| 2 outer correctors | 1.44 | 0.000 % | +0.021 % | -0.003 % |
| tolerances p 1e-7, U 1e-8 | 1.27 | 0.000 % | 0.000 % | 0.000 % |
| dt x 2 + 2 outer + 1e-7/1e-8 | 3.00 | -0.001 % | +0.12 % | -0.024 % |
| dt x 4 + 2 outer + 1e-7/1e-8 | 6.39 | -0.002 % | +0.45 % | -0.11 % |
| **dt x 4 + 3 outer + 1e-7/1e-8** | **4.53** | 0.000 % | -0.053 % | -0.049 % |

The large step and 2 outer correctors interact in the shedding flow (+0.45 % C_Lrms, against
+0.02 % and -0.07 % alone); with 3 outer correctors the large step costs nothing beyond its own
-0.05 %. In V14 (no shedding) the same combination showed no interaction.

For scale, from dh48 to dh64 (V10 baseline): C_D -0.54 %, C_Lrms -3.5 %, St +0.16 %. One outer
corrector moves St 4x more than the last refinement and is not proposed. The dt error is in physical time, so dt x 4 (0.04) gives the
dh32 error on every mesh, although the Courant number at dh64 becomes ~4 (to be watched in the first
hour of the first run: stability, pressure iterations per step).

## 3. Proposed policy and settings (for the user's decision, one at a time)

**D1. Classification** (user guidance 2026-12-16). **Accepted by the user, 2026-12-17.**

- *Gates* G1-G11 and *verification* V1-V5, V7, V12, V13, V15: strict regression tolerances, rerun
  for every change that can touch them. They are cheap (one round ~1 000 core-h).
- *Physics* V6, V6G, V8 (added 2026-12-22, user), V10, V11, V14, V16, V17, V18: judged on the reference bands and immersed vs
  body-fitted only; the regression against the previous run is reported, not gated. Not rerun for a
  change that the gates already cover (finding 51 would have been: gates + V5 + V12, ~40 000 CPU-h
  saved); rerun at milestones (merge to main, report) or when they exercise something new.

**D2. Time step for the physics cases: 4x.** **Accepted by the user, 2026-12-17.** V14 Courant <= 2 instead of <= 0.5 (replaces the user
decision of 2026-11-15; the dt/2 check run on n16 stays, now at Courant 1); V10 dt 0.04 instead of
0.01 (dh32 dt/2 check stays). Measured: V14 C_Lmin -0.37 % at n16 (1/200 of its mesh error), V10
St -0.05 %, C_Lrms -0.07 % (below the dh48-dh64 change).

**D3. Solver settings for the physics cases.** **Accepted by the user, 2026-12-17.** p 1e-7, U 1e-8 instead of 1e-9, 1e-10 everywhere
(no change above 1e-7 relative, 1.3-1.45x). Outer correctors: 3 kept for shedding flows (V10, V6,
V6G, V18 as a rule); 2 where a probe shows no interaction with the large step (V14: 5.65x instead
of ~5x). Gates and verification keep their settings.

**D4. One Slurm job per run** (**accepted by the user, 2026-12-17; to implement and test locally**), sized to its ranks (`--ntasks` = ranks, `--mem-per-cpu 1900M` above
80 tasks), all from the same build and the same results directory; a last short job evaluates with
`--reuse`. Removes the idle third of the node. Needs a small `suite.py` option to run a single run
of a case (it runs whole cases today) and a submit script.

**D5. V10 Re 300 spin-up.** **Accepted by the user, 2026-12-17** (chain dh32 -> dh48 -> dh64; wall-clock longer, CPU halved). Start dh64 (and dh48) from the developed dh48/dh32 shedding state mapped
onto the finer mesh instead of the Re 250 solution, run 40 units of transient plus the 15-period
window (~150 instead of 300 units, 2x). The force history decides when the window starts; the
--unfinished check already reports a shortened window.

**D6. Mesh levels in routine reruns.** **Accepted by the user, 2026-12-17.** Physics cases at the coarse and medium level only (V14 n16,
n24; V10 dh32, dh48), the finest level (V14 n48, V10 dh64) only at milestones. V14 C_D and C_L are
judged at D/h 46.8 (user, 2026-11-15/17), so for V14 this means: routine reruns REPORT, the
milestone run judges.

## 4. Expected savings

Per round of V10 and V14 (core-h; HoreKa 2 bills two CPU-h per core-h). The speed-ups are those
of the probes; they were measured on the coarse levels, and the share of the pressure solve grows
on the finer ones, so the finest runs are checked in their first hour.

| case | today (one node per case) | D2 + D3 + D4 | + D5 | routine rerun with D6 |
|---|---|---|---|---|
| V14 | 5 620 | ~730 (5.65x, no idle cores) | - | ~40 (n16, n24) |
| V10 | ~12 300 (dh64 to t 300) | ~2 100 (4.53x) | ~1 200 | ~170 (dh32, dh48) |
| **sum** | **~17 900** (~36 000 CPU-h) | **~2 800** | **~1 950** (~3 900 CPU-h) | **~210** |

D1 decides how often a round happens at all: under it, finding 51 would have cost gates + V5 + V12
(~1 000 core-h) instead of ~20 000 core-h. V6G (22 000 CPU-h since 2026-11-20) and V18 were not
probed; D2-D4 apply to them in the same way after one probe each.

## 5. Open leads (not pursued without the user)

Probed 2026-12-21 (HoreKa 2 down; probes in ~/runs/gamg). Every variant gives the same forces
(V10 dh64 after 50 steps: F_x within 3e-8 relative; V14 n48 after 20 steps: F_x within 1e-9), so
only the cost differs. Iterations per pressure solve (V10: pFinal; V14: all four per step) and wall
time per step:

| Case | p solver (CG with linkedGroup over) | iterations mean / median / max | factor / it | s/step |
|---|---|---|---|---|
| V10 dh64 AMR, 3.57 M cells, 128 ranks, hydra, steps 20-50 | GAMG faceAreaPair (suite) | 15.3 / 15 / 27 | 0.71 | 5.3 |
| | + processorAgglomerator masterCoarsest | 15.1 / 15 / 23 | 0.71 | 5.6 |
| | + nCellsInCoarsestLevel 1000 | 5.7 / 4 / 16 | 0.29 | 7.6 |
| | GAMG algebraicPair | 2.0 / 2 / 3 | 0.06 | 2.1 |
| | DIC | 260 / 246 / 348 | 0.98 | 3.7 |
| | GAMG smoother symGaussSeidel | 1000 (cap) | 0.995 | 90 |
| V14 n48, 8.5 M cells, 128 ranks, draco, 20 steps from t = 7.2 | DIC (suite) | 370 / 447 / 673 | | 20.3 |
| | GAMG faceAreaPair (as V10) | 6.2 / 6 / 13 | | 6.5 |
| | GAMG algebraicPair | 3.3 / 3 / 6 | | 5.2 |

- **V10 dh64.** The slow pFinal is the faceAreaPair agglomeration on the graded AMR mesh: dh48 AMR
  needs 3 (factor 0.19), dh64 15 (0.71) from similar initial residuals. algebraicPair agglomeration
  (by matrix coefficients) restores the dh48 rate: 2 iterations, 2.5x cheaper per step. A
  global coarsest level does not help. Decision (user, 2026-12-21): V10's unsteady p uses algebraicPair at all
  resolutions (v10.py; the steady solve unchanged); the baseline changes at its next run.
- **V14 n48.** DIC costs 370 iterations per solve; GAMG 6 (3.1x cheaper per step), algebraicPair 3
  (3.9x). Decision (user, 2026-12-21): V14's unsteady p uses CG with linkedGroup over
  GAMG with algebraicPair (v14.py); the baseline changes at its next run (physics class).
- **V18 body-fitted C-grid** (155 k cells, aspect ratio up to 3.3e4, serial, first step from the
  steady solution, finding 52): every GAMG variant stalls (residual 0.07-0.45 after 300 iterations:
  faceAreaPair, algebraicPair, smoothers DIC/symGaussSeidel, directSolveCoarsest, plain GAMG
  solver, with or without the steady flux); DIC-PCG converges in 4243 iterations (22 s). Only the
  first step meets the cap, the steps after it average 7 iterations on HK2, so the cost is
  negligible; not pursued.
- **V6G** (22 000 CPU-h) and **V18** were not probed; the same levers (dt, outer correctors,
  tolerances, job split) apply. V6G's half-step run was the long one (~20 h beyond its 62.7 h job).

## 6. Implementation (after the decisions of 2026-12-17)

1. Settings (D2, D3): physics cases get a time-step factor and the loose tolerances in their case
   modules; V14 2 outer correctors, the others 3. The half-step check runs stay (V14 n16, V10 dh32).
2. Levels (D6): a suite option `--finest` (milestones) adds V14 n48 and V10 dh64; without it the
   physics cases run their coarse and medium levels and REPORT the checks judged on the finest.
3. V10 chain (D5): Re 300 dh48 and dh64 start from the mapped state of the next coarser mesh,
   ~150 units; the window start is checked on the force history.
4. Jobs (D4): `suite.py run --only <run>` for a single run of a case, plus a HoreKa 2 submit script
   (one job per run, dependencies for the V10 chain, a final evaluation job with `--reuse`). Tested
   locally on V14 n16 and V10 dh32 before any HoreKa 2 use.
5. Baselines: the first run with the new settings gives new physics-case baselines, accepted by the
   user against references and body-fitted runs (D1), not against the old runs.

Status 2026-12-17: items 1-4 implemented in 6232fd2 and tested locally (hydra).

- V14 (`--quick`, n16): `re20_n16` and `3z_n16_dt1` as two concurrent `--only` runs, then the
  evaluation with `--reuse`. C_Dmax 3.503939, identical to the probe d_c; max Courant 1.89 <= 2;
  the n48-judged checks and the regression REPORT as intended.
- V10 mapped start (D5 with D2/D3): `re300_dh48_dt1` from the HoreKa 2 dh32 state at t = 300,
  dt 0.04, t = 0-149.5, 64 ranks on hydra, 6471 s (115 core-h). Window t = 40-149.5 against the
  HoreKa 2 dh48 baseline (dt 0.01, from Re 250, window t = 190-300):

  | | mapped, dt 0.04 | baseline | difference |
  |---|---|---|---|
  | C_D | 0.667396 | 0.667399 | -0.0005 % |
  | \|C_L\| | 0.068479 | 0.068493 | -0.02 % (sign follows dh32, see below) |
  | C_Lrms | 0.0109425 | 0.0109164 | +0.24 % |
  | C_Drms | 0.00213966 | 0.00214016 | -0.02 % |
  | St | 0.133555 | 0.133696 | -0.11 % |

  Drift between the window halves: C_D 0.0006 %, C_Lrms 0.17 %, St 0.08 %. The 10-unit means of
  C_D and C_L are periodic from t = 20 on (a slow modulation of period ~30 with C_L 0.065-0.071), so
  the 40-unit transient is enough. The differences are the size of the dt effect measured on dh32
  (C_Lrms -0.07 %, St -0.05 % for dt x4) and far below the mesh effect dh48 -> dh64 (C_Lrms -3.5 %).
  The mean side force takes the sign of the dh32 state it is mapped from (+0.068 here, -0.068 in the
  baseline); only |C_L| is judged.

First full runs with the budget set-up (2026-12-19, HoreKa 2 down for a security issue, so on the
workstations; key d6b51ef, no `--finest`), baselines accepted by the user (V14 2002a5e, V10 37386c8):

| case | host | wall | core-h | last HoreKa 2 round | physics against the old baseline |
|---|---|---|---|---|---|
| V14 | istmdraco, --jobs 128 | 2.0 h | ~140 (steady n48 94) | 5,620 (job, n48 3Z incl.) | 3Z within 0.36 %, 1Z within 0.012 % |
| V10 | istmhydra, --jobs 96 | 5.8 h | ~400 | ~9,350 (job, dh64 incl.) | Re 300 dh48 C_Lrms +0.27 %, St -0.11 %; steady within 0.003 % |

The NeoN port (Hunter GPUs, same set-up) agrees: V14 n16 C_Dmax to 1e-6, V10 dh48 C_D 0.667400,
St 0.133605. The steady 3D-1Z n48 run is now two thirds of the V14 cost (it carries the judged
3D-1Z reference checks).

The other physics cases (V6, V6G, V11, V16, V17, V18) are not rerun now (user, 2026-12-20): by D1 a
physics case reruns only at a milestone or for new functionality, the solver code is unchanged since
f2fca63 (finding 51) and their accepted results hold. Each gets the budget settings (D2, D3, D4) when
it is next needed, after a short probe on its coarse mesh in that run; their baselines stay until then.

## 7. V12 (2026-12-22, strict class)

Time step, pressure correctors, pressure solver and tolerances of the shedding runs probed at α = 1
(`~/runs/v12budget`), 16 ranks at D/h 80:

| D/h 80, α = 1 | C_L | C_D | C_Lrms | St | C_M |
|---|---|---|---|---|---|
| before (Courant 0.5) | -2.46774 | 1.09430 | 0.49892 | 0.19302 | 0.23215 |
| Courant 4, 1 corrector per outer, GAMG algebraicPair, p 1e-7, U 1e-8 | -2.46813 | 1.09437 | 0.49921 | 0.19295 | 0.23217 |

The largest change is 0.06 % (C_Lrms), against a mesh effect D/h 80 -> 160 of 0.7 % in C_L. At D/h 40 the run is about
16 times faster. The 3 outer correctors stay (finding 6). α >= 2 is steady: ibmSimpleFoam with `invariant` (SIMPLEC, U
0.9), minutes instead of 150 time units. Cost of the whole case: tier 1 9 core-h, tier 2 217 core-h more, of
which D/h 160 at α = 1.9 99, at 1.5 58 and at 1 26.
