# Handout: from the tier-1 baseline at 8d416fd to tier 2 (written 2026-11-14)

Branch `feature_iddes_from_scalar_secondOrder`, pushed to origin at 690bd53 (this handout comes
after). Main tree `~/Codes/openFoam.ibm`, built with OpenFOAM v2412 at 2190505 (2026-11-15; the last
commit touching src, applications or tutorials, so it is the suite key). Nothing is running.

## Status 2027-01-01 (latest; the sections below are the history)

- **Finding 63 fixed** (6a4db16, now the suite key, tree rebuilt with v2412): in parallel the wall normal of IDDES and ZDES2020 was wrong
  along processor cuts at curved immersed walls (`ibmLevelSet`, face-centre distance instead of the neighbour cell's). Found
  by the NeoN port. G11 c) has a cylinder check now; G1–G12 PASS, no baseline changed. Windsor: force within 8e-6, W1 stands.
- Open: V18 was run with the error (not measured; its next run has the fix).

## Status 2026-12-31

- **Finding 62 fixed** (917173a, now the suite key; no solver source changed, no rebuild needed): the tutorial
  `amr/cylinderRe100` (G12 b, e) lacked the `cutCellCorrected` schemes of the second-order walls. The suite now fails a run
  with that solver warning. G12 at 917173a passes every check; baseline re-accepted from it (user). b) moved by up to 0.9 % in
  C_D, 2.2 % in the C_L amplitude, 0.2 % in St; the NeoN port has to compare b) and e) with the new values.
- The threaded geometry library of the NeoN port (a5ba6e5) is not merged (user, 2026-12-30).

## Status 2026-12-30

- **Windsor body (W1, tier 3) documented** (user): immersed = body-fitted on the same wake cells (hybrid C_D 0.263 against 0.251), both
  below the measured 0.330; shear layers refined once to 2.4 mm give 0.292 and the measured wake length and side force. Open:
  the rest of the drag (finding 59) and the lift in every run (finding 60). No tolerances, no baseline.
- Runs and scripts `~/runs/windsor` (`v2/` run scripts, `post/` sampling and the refinement `mk6.sh`); set-up and
  comparison in `tutorials/turbulence/windsor/`. Pushed on `feature_sa_iddes` (2026-12-30), not merged.
- Next: on HoreKa 2, once it is back: W1 with 1.2 mm wake cells and half the time step (estimate 20–30 M cells), the
  V17 (161329) and V18 (153312) records; the same-host cost benchmark; the other physics cases at their next milestone; then
  DrivAer. Optional, ask first: the outlet conditions that read phi (finding 61).
- Local runs: from 2026-12-31 again 12 h with 4 h pauses.

## Status 2026-12-23

- **Finding 56 fixed** (a6a86fb, now the suite key): force jumps after adaptations in parallel runs. Coarsening left
  the coupled patches of the old velocities unevaluated; two smaller defects on reversed and new faces fixed with it
  (`doc/validationSuite.md`, finding 56). G12 e) gained a check of a moving body through coarsening on 4 ranks.
- Runs `~/runs/suite/a6a86fb`: G1–G11, V3 PASS with regressions; G12 and V9 pass every check, their regressions moved
  as intended in the adaptive runs only; both baselines re-accepted from a6a86fb (user, 2026-12-23).
- Report regenerated (106 pages): G12 and V9 chapters from a6a86fb, finding 56 resolved.
- The V9 run of a6a86fb shared eridanus (32 cores) between more than 70 ranks: its core-hours are not usable, the cost
  figures stay those of 39728b8.

## Status 2026-12-22

- **V8, V9, V12 complete** at suite key 39728b8 on the workstations (HoreKa 2 down), all PASS, baselines
  accepted by the user (6585dd1 V9, 1da79ef V12, 2501eed V8). Runs `~/runs/suite/39728b8/{V8,V9,V12}`. Local
  commits on `feature_sa_iddes`, not pushed.
- **V8** (`validation/suite/v8.py`, new): NACA 0012, Re 1e6, SA, α 0 and 10. Judged: 6 levels against the 897 grid
  (C_D 1 % at 0°, C_L 1 % and C_D 3 % at 10°); all other meshes REPORT; physics class. Runs stop on stationary
  forces, not on residuals. Wall-function drag 7–36 % too high (limitation, in the report).
- **V9** (`validation/suite/v9.py`, new): AMR against uniform meshes, limit 1 on the mesh effect; finest level
  within one diameter of the body. Finding 56 (force jumps after wake adaptations) is fixed, see above.
- **V12**: α 0 to 4 with cost settings (`doc/hpcBudgetPlan.md` §7), body-fitted reference corrected (finding 57),
  α 1.9 judged on its means (finding 58).
- **Report** regenerated (104 pages; chapters V8, V9 new, V12 rewritten, cost chapter). `latexreport.py` now stores
  PDF images with 8 bits: matplotlib 3.6 sheared images of 16 colours or fewer, which had spoiled the
  pictures of G2, G8, G10 and V18 in earlier PDFs (the PNGs were right).
- Next: HoreKa 2 records (V17 161329, V18 153312) once it is back; the same-host cost benchmark;
  V10/V14 with the new pressure solver at their next run; push and merge to main only with the user.

## Status 2026-12-21, afternoon

- **Branch `feature_sa_iddes`** pushed to origin (1e27b43; the report commit follows). Library
  `src/cutCellIBMAMR` rebuilt at 39728b8 (`wmake libso` there; the rest of the tree unchanged since 65016a7).
- **Finding 55** (39728b8): a first refinement that reached a cyclic patch crashed, also with stock
  `dynamicRefineFvMesh`: the refinement engine was built in the mesh constructor and cached the global
  coupling data before `polyMesh::init` computed the cyclic transforms. Now built in `init()`. G12 c) has a
  second free stream with boxes across both cyclic pairs (user, 1111a44): 4.1e-13; G12 at 39728b8 PASS,
  regression 0 (`~/runs/suite/39728b8/G12.1`). Probes: `~/runs/cyclicamr`.
- **GAMG leads** (`doc/hpcBudgetPlan.md` §5, probes `~/runs/gamg`): V14 3D-3Z p GAMG `algebraicPair` instead
  of DIC (ae4d6b8; 370 → 3 iterations, 3.9× per step at n48), V10 unsteady p `algebraicPair` at all
  resolutions (d2c108a; dh64 AMR 15 → 2, 2.5×); user decisions, baselines change at the next run. V18
  body-fitted: every GAMG variant stalls on the first step, negligible, not pursued.
- Next: HoreKa 2 records (V17 161329, V18 153312) once it is back; the same-host cost benchmark on the AMR
  meshes; V10/V14 next runs with the new pressure solver.

## Status 2026-12-21

- **Branch `feature_sa_iddes`** (worktree `~/Codes/openFoam.ibm.docs/iddes`, built with v2412 at 65016a7 on
  draco: `~/Codes/tools/buildtree_of.sh <tree> v2412`, not `buildtree.sh`, which sources v2106). Commits
  since f613bc7 were local at the time (pushed later the same day).
- **AMR for tier 2** (`doc/amrTier2Plan.md`, user 2026-12-20): new strict gate G12 (2-D, 17 min on draco):
  refined once, adaptive wake, moving body, decomposition, restart, IDDES, and h) a free cylinder (user
  tolerances 1 %, 0.5 %). Findings 53 (old-old flux, wall distance timing and size, flux projection after a
  change; 9072bc9) and 54 (moving bodies: linear prolongation `prolongate (U)`, projection one layer from
  the walls, restart-consistent schedule; aa6beb7, 65016a7). G12 baseline accepted from 65016a7; G1–G11
  unaffected (no topology change).
- **V10/V11 on AMR meshes** (refined once by `ibmRefineFvMesh`, `suite.py --mesh amr|nested`, default amr):
  V10 with the near wake at level 4 for Re 300 equals the nested boxes within 0.4 % at Re 300 and 0.2 % in
  steady C_D, 217 instead of 397 core-hours; V11 extrapolated C_D within 0.03 %. Baselines re-accepted
  (V10 from `results/9072bc9_amrwake`, V11 from `results/9072bc9_amr`; runs `~/runs/suite/9072bc9_amr*`).
- **V6G adaptive**: paused (user, 2026-12-21): cost set by the steps to settle; the pipe wall would be at the
  finest level (a per-body level would be needed). V6, V14 stay on their meshes.
- Side finding: a box region ending at cyclic patches crashed (fixed later the same day, finding 55).
- Diagnostics in `~/runs/amrgate` (pilot logs `~/runs/amrpilot`).
- **Report** regenerated 2026-12-21 (G12 chapter, V10/V11 chapters on AMR meshes, findings 53/54, cost).
- Next: unchanged below (HoreKa 2 records, open GAMG leads); the same-host cost benchmark on the AMR meshes.

## Status 2026-12-20

- **Branch `feature_sa_iddes`** (worktree `~/Codes/openFoam.ibm.docs/iddes`, built with v2412 at
  f2fca63 + `stiffFaceZone` 9069ee8; suite key d6b51ef), pushed to origin with this handout. Not merged
  into the development branch (only with the user).
- **Hybrid RANS–LES**: G11 PASS; V17 PASS (HoreKa 2 evaluation 161329, finding 50); V18 closed as PASS
  (153312; ZDES2020 gated against SA, wall-resolved against the stock control; findings 46, 47).
- **Solver findings since 2026-12-02**: 43 (relaxation-independent Rhie–Chow), 44 (pressure residual
  normalisation), 45 (ddtPhiCoeff −1, superseded by 51), 48 (baseline shifts attributed, 14 baselines
  re-accepted 2026-12-13 from the HoreKa 2 rerun), 51 (backward + `ddtCorr` second order and stable on
  2:1 grids, default since f2fca63; V5, V12, G7, V14, V10 re-validated and re-accepted), 52 (V18
  capped pressure solves: phi copied at the start 5f817bb, `stiffFaceZone` decomposition constraint
  9069ee8, suite-wide d6b51ef). Details in `doc/validationSuite.md` §12.
- **HPC budget** (user, 2026-12-17, `doc/hpcBudgetPlan.md`, D1–D6): strict gates/verification against
  physics cases (references and body-fitted decide, regression REPORT, rerun at milestones only); dt ×4,
  p 1e-7 / U 1e-8, 3 outer (shedding) or 2 (V14); `suite.py --only`, `--finest`,
  `validation/hpc/horeka2/split.py`; V10 Re 300 dh48/dh64 mapped from the coarser level. Implemented
  6232fd2. First runs 2026-12-19 on the workstations (`~/runs/suite/d6b51ef`, logs `~/runs/budget`):
  V14 2 h / ~140 core-h, V10 5.8 h / ~400 core-h (HoreKa 2 before: 5 620 and ~9 350), both PASS;
  baselines V14 2002a5e, V10 37386c8 (user). V6, V6G, V11, V16, V17, V18 keep their baselines and get
  the budget settings when they next run (user, 2026-12-20).
- **HoreKa 2** is down for a security issue (since 2026-12-19). Clone `$PROJECT/cutCellIBM_sa2` is at
  3ccf022 on `feature_sa_iddes` (branch `v10eval` kept; its d4e3945 = 52c5b76 here); build 176615 was
  queued, its result is unknown. Not yet copied from there: the V17 (161329) and V18 (153312) result
  JSONs and the case directories of the HoreKa 2 runs; the report shows the local runs for these
  chapters until then. Meanwhile local runs: up to 12 h running, 4 h pause, resume only if the machine
  is still free (user, 2026-12-19).
- **NeoN port** (other session): finding 51 ported; G1–G11, V5, V12 and, with the budget set-up, V10 and
  V14 PASS on Hunter GPUs against these baselines.
- **Report** regenerated 2026-12-20 (overview from the newest local results, V10/V14 chapters from
  d6b51ef, findings 45–52, HPC budget in the cost chapter).
- Next: when HoreKa 2 is back, copy the V17/V18 results and regenerate the report; the V17/V18 reruns
  with findings 51/52 under the budget only at the next milestone; open leads (ask the user first): V10
  dh64 GAMG pFinal 88–95 iterations against 10–11 at dh48, GAMG for V14 n48, GAMG stall on the V18
  body-fitted C-grid.

## Status 2026-12-02

- **Parallel and SA fixes** (2026-12-01, from the NeoN port session's reference runs): 500624f, 1deeb0d,
  538bf9f, 69fa1cf (findings 35–37); new gate **G10** (SA with the oscillating cylinder, restart
  against continuous run; bb577ba).
- **feature_bdf2 merged** (aa49a6d) and backward with `ddtCorr` the default of the moving tutorials
  (10cced7; `ddtPhiCoeff` 1 by default with backward, e8b845a). Fixes found on the way: old flux levels
  (6f670bd, finding 38), backward scalar budget (c04aea1), exact backward restart (ffe90d4, finding 39).
  Euler stays and is gated: G4 Euler copy, G6 `_euler` runs (f15090a), V3 and V6G on Euler.
- **Baselines** (user, 2026-12-02): G7 (8b4f628), G6 and V3 (95e0c0b) re-accepted from ffe90d4; gates
  G1–G10, V3 and the V6G gate PASS (`~/runs/suite/ffe90d4`, draco/io2, v2412).
- **V6G Re 128 BDF2 Δt study** done (`~/runs/bdf2/v6g128/{dt,dth,dtq,dtE1}`): Ω 0.8640, 0.8364, 0.8326,
  order 2.9 (pre-asymptotic); validationSuite.md §12, report §V6G.
- **Report** regenerated 2026-12-02 (G10 chapter, BDF2, findings 35–42; `latexreport.py` gained
  `chapter=c:IDs`). Worktrees `v3bisect` and `bdf2` removed (user; runs kept in `~/runs/v3bisect`,
  `~/runs/bdf2`, the bdf2 suite results in `~/runs/bdf2/suite_results_worktree`). README updated
  (branches, SA, free bodies, backward, limitations).
- Pushed: this branch up to 95e0c0b. Next: tier 1 on the merged state and V7/V15 tier 2 on HoreKa 2
  after 2026-12-05; V8, V9, V12 complete.

## Status 2026-11-30

- **STL level-set patch applied** (c41af04, from the NeoN session): `searchableSurfaceBody::levelSet`
  finds the nearest triangle of a `triSurfaceMesh` with its own bounding-volume hierarchy, the side from
  `triSurfaceTools::surfaceSide`; analytic bodies are untouched. Old vs new (v2506, tree `v2506c`,
  `~/runs/neon_patch_check`): bit-identical on V16 h133 (8 ranks, 322 files), the oscillating STL
  cylinder serial (46) and on 4 ranks (173). Setup 696 → 16 s (V16 linkZone), 10 iterations
  153 → 18 s, oscillating cylinder 147 → 9 s (serial), 47 → 5.4 s (4 ranks).
- **Tier 1 at c41af04** (eridanus, v2412, `~/runs/suite/c41af04`, log `~/runs/suite/T1_c41af04.log`):
  G1–G9 (G7 includes `cylinderRe1_stl`), V1–V4 PASS. V5 was cut off when eridanus stopped replying
  (2026-11-30; the user restarts it, the run counts as finished); V5, V7, V12, V13, V15 use analytic
  bodies only, so the patch does not reach them.
- **feature_free_motion merged** (b95fa3a, so db7602b and 554da12 are now pushed with it): gates
  G1–G9 and the V6G gate G1 PASS on draco after G7 was re-accepted (user; galileanTranslating 1.2e-6,
  from 13e83a8 of that branch). Tier 1 on the merged key: HoreKa 2 after 2026-12-05.
- **BDF2 for the moving IBM** in progress on branch `feature_bdf2` (worktree
  `~/Codes/openFoam.ibm.docs/bdf2`, time-step study `~/runs/bdf2`).
- Pushed: this branch up to the G7 baseline and this handout.

## Status 2026-11-29

- **V16 PASS, baseline accepted** from key 4139c3c (cbcb8f0; tree `~/Codes/openFoam.ibm.docs/v2506c`,
  runs `~/runs/suite_v2506/4139c3c/V16`, body-fitted runs copied from 87d4ddb). Finding 23 resolved
  (findings 31–34): TMR divided by Prandtl–Glauert (b3c1c90), free-slip boxes at the wall ends
  (b3c1c90), SA wall distance from no-slip bodies (e6d8b5e), slip value in `fluidGrad` (30050b4),
  group-averaged transpose stress in UEqn (4139c3c). V7, V15 tier 1 PASS on 4139c3c (eridanus).
  Tier 2 of V7, V15 not rerun on 4139c3c. Diagnostics in `~/runs/v16_diag`.
- **Report** regenerated with `V16=4139c3c` (V16.json copied into `validation/suite/results/4139c3c`).
- **Offered, not applied** (applied 2026-11-30 as c41af04): a fast STL level-set patch from the NeoN
  session (`~/runs/neon/patches/0001-searchableSurfaceBody-nearest-triangle-of-a-triSurfa.patch`).
- Unpushed on this branch: bd93171, b3c1c90, e6d8b5e, 30050b4, 4139c3c, cbcb8f0 and this report.

## Status 2026-11-28

- **HoreKa 2 is down until 2026-12-05**: local runs only, ≤ 100 cores in total, jobs above 4 h chunked
  (`~/Codes/tools/chunkrun.sh 4 4`), launched with `~/Codes/tools/launch.sh`.
- **V15 tier 2** PASS, baseline from the local rerun at 87d4ddb (eridanus, v2506; c911ae4).
- **V16** (key 87d4ddb, v2506 trees `~/Codes/openFoam.ibm.docs/v2506`, `v2506b`; runs
  `~/runs/suite_v2506/87d4ddb/V16`): two FAILs at h⁺ ≈ 133 (finding 23, open, no baseline); bf_wr
  finished its 480000-iteration continuation (C_L −2.0 % from TMR, REPORT).
- **V6G** PASS on branch `feature_free_motion` (pushed to origin up to 1490b05; db7602b and the
  baseline 554da12 are local), key 72ee6a3, worktrees `~/Codes/openFoam.ibm.docs/freemotion` (suite
  runs) and `freemotion_mb` (development, branch `feature_free_motion_multibody`, same commit). Run with
  `suite.py run V6G --jobs 64 [--reuse ~/runs/suite/72ee6a3/V6G]` (without `--reuse` the suite starts a
  fresh `V6G.1`). Findings 24–30. Next there: BDF2 for the moving IBM (user-accepted plan).
- **Report** regenerated with V15 tier 2, V16 and V6G chapters, overview and cost chapter
  (`latexreport.py ... V15=87d4ddb_eridanusv2506 V16=87d4ddb V6G=72ee6a3`; V6G.json and V16.json copied
  into `validation/suite/results/72ee6a3`, `87d4ddb`).

## Where things stand

- **Tier 1 passes at 8d416fd.** Every check against exact or reference data passes, and every case
  agrees with its stored baseline. Baselines: V5, V12, V13 from 8d416fd (user, 2026-11-14,
  `baa77b4`, `0b5a787`), G7 and V2 from 2190505 (zero shear on, user 2026-11-15, `2194276`), all
  others from e7d742a. Results in `validation/suite/results/8d416fd/`
  (untracked), cases in `~/runs/suite/8d416fd/<ID>`.
- **Consolidated report:** `validation/suite/results/8d416fd/report/report.{tex,pdf}` (35 pages;
  figures and tables by `latexreport.py 8d416fd`; the V2 figures and table and the G7 force table
  of 2190505 copied in as `V2zs_*`, `V2zs.tex`, `G7zs_forces.tex` from `latexreport.py 2190505`). The method document `doc/cutCellIBM.{tex,pdf}`
  describes the ddtCorr and coupled-face flux change (1994dc8).
- **Last code change, 8d416fd** (finding 11 in `doc/validationSuite.md`): the transient Rhie–Chow
  correction carries the old fluid fraction, `interpolate(rAU*alpha0)` with alpha0 the group mean
  in a linked group, and `ibm.syncCoupledFlux(phi)` makes the processor and cyclic face flux
  single-valued after every pressure correction (ibmPimpleFoam, ibmSimpleFoam). It removed a
  decomposition dependence of V12 α = 2, D/h = 40 (serial, old and link-constrained decomposition
  now agree to 5 digits over t = 100–150). Transient results moved 1–2 % at D/h = 40, below 1 %
  finer, all toward the references. Evidence runs: `~/runs/v12a2` (E*, F*, X*, L*, D*, N1/N3/N5).
- **linked_solvers** is merged (12178f8); its handout `doc/linkedSolversRemergeHandout.md` is
  closed (the V12 D/h 160 rerun is done, no pressure solve at maxIter).
- The worktree `~/Codes/openFoam.ibm.docs/ddtcorr` (branch `ddtcorr_alpha`, = 8d416fd) is merged
  and no longer needed; the `xlinks*` worktrees listed in the linked_solvers handout likewise. Ask the
  user before removing any of them.

## Next: tier 2 (`doc/validationSuite.md` §7 step 3)

Order fixed by the plan: the prerequisites C2 and the zero-shear free-slip wall first (both done; zero
shear the default since 2190505, G7 and V2 re-accepted from it), each accepted by its gates; then V14 before V10, V10 and V11 before V6, the V7 sweeps, V15 complete and V16
before V8, V9, V12 complete. Decision D5 (junction pressure before V14–V16) is done (finding 2).

Cost (user, 2026-11-21): the same-host benchmark of every immersed/body-fitted pair waits for AMR
(V9); the timing of immersed against body-fitted is judged with AMR. Until then the cost chapter
reports the stored runs as they are. V7 tier 2 runs with `suite.py run V7 --tier2`: PASS on io2
(2026-11-21/22, 75 judged PASS, 35 REPORT, tolerances by the user, `doc/validationSuite.md` §12);
rerun on HoreKa 2 (job 140998, `ibmjobs/v7t2.sh`, code sent as a git bundle; 1 h 57 min on 16 cores),
within 1.1e-7 of io2; V7 baseline accepted from it (user, 2026-11-22, 0d43d84). Next: V15 complete, V16.

### 1. C2: tangential wall velocity on a static geometry — DONE (8108c14, 2026-11-14)

Implemented and accepted as below; results in `doc/validationSuite.md` §8 (C2 entry), scripts
and runs in `~/runs/c2` (`scripts/c2_tc.py`, `c2_pipe.py`, `c2_sphcouette.py`, `c2_v12.py`; set
`IBM_TREE` to run them on another worktree). User decision 2026-11-14: spherical Couette
(exact torque) accepts the rotating part of C2 instead of the periodic-box MIG-G2, which stays a
V6 gate for C3. Side check, not adopted: the wall point of u_b is clipped to the cell's bounding
box, also for linked cells whose value point (group centroid) lies outside the cell (734 of 6018
wall cells at d/h = 16); removing the clip in second order (branch `wallpoint_fix`, commit fff0589)
changes TC only at N = 160 (4th digit) and makes the sphere errors 1–3 % larger, so the code
stays. The worktrees `c2run` and `wallpoint` were removed (user, 2026-11-14). The consolidated
report `validation/suite/results/8d416fd/report/report.{tex,pdf}` has a C2 section (§19) and
the C2 entries in its summary.
Still open for V6/V12 tier 2: MIG-G1 into the suite (C3), V12 α = 2.5, 3, 4 steady.

The text below is the plan as written before the implementation.

Spec: `doc/validationSuite.md` §8, "Prerequisite code changes". A body whose motion leaves it
invariant (cylinder or sphere rotating about its axis, body of revolution about its axis, cylinder
sliding along its axis) keeps its geometry fixed, has no wall flux and only supplies a wall velocity
to the no-slip traction, so ibmSimpleFoam can run it.

**User decision (2026-11-14): explicit opt-in key**, valid with any motion type:
`motion { type none; angularVelocity (0 0 2); invariant yes; }`. Checked at start-up by a small
virtual motion of the level set (at the cut points); fatal if the shape changes, and fatal for an
alpha-field body (no level set). Existing cases stay as they are: `rotatingCylinder` and G5 keep
testing the rotation sources of a moving body; V12 α ≥ 2 and MIG opt in.

What the code does today (read, not changed):
- `bodyMotion::moving()` (`src/cutCellIBM/ibmBody/bodyMotion.{H,C}`): `noMotion` is moving when
  |ω| > 0; every other type always.
- `cutCellGeometry` (`cutCellGeometry.C` ~l. 265–315): `moving_` = any body moving; only then is
  `UbPtr_` (field `ibmUb`) allocated, the mass source allocated, the geometry rebuilt every step and
  written with the solution.
- `moving()` is used for two different things, which C2 must separate:
  (a) *the geometry changes* (rebuild, mass source, old face fractions, ddtCorr rescaling,
  uncovered cells, `solidOld_`, scalar transport l. 187, ibmContinuityErrs, pEqn mass source);
  (b) *a wall velocity exists* (`Ub()`, the no-slip and blanking sources `movingWallSource`, the
  viscous force `U - Ub` in `calcForces` ~l. 3087, the wall functions
  `cutCellGeometryWallFunction.C` l. 76, 572, 636, 673, SA `ibmSpalartAllmaras.C` l. 69, the
  solvers' UEqn.H, `ibmTruncationTC`).
  Suggested: a second flag (e.g. `wallVelocity_`) for (b), true for moving or invariant bodies;
  `moving_` only for (a). Ub of an invariant body is evaluated at every time (the motion may be
  time-dependent, e.g. oscillating along the axis), without rebuilding the geometry.
- ibmSimpleFoam refuses `ibm.moving()` (`createFields.H` l. 32); with C2 it must accept invariant
  bodies (they are not moving) and pick up Ub in UEqn.H.

Acceptance (spec): MIG-G1 (empty pipe with a sliding IBM wall, exact profile) and MIG-G2 (rotating
sphere torque 8πμR³Ω) are the C2 gates in §8; in 2-D, V12 α ≥ 2 steady with ibmSimpleFoam against
the ibmPimpleFoam result at t = 150 (α = 2: C_L −5.359, C_D 0.2915, C_M 0.4645 at D/h 160) and the
body-fitted values. Also: an invariant body run with ibmPimpleFoam must equal the moving-body run of
the same case to discretisation level, and G1–G9 must stay bit-identical (no case opts in).

### 2. Zero-shear free slip on curved walls — DONE, `zeroShear` default on (2026-11-14/15)

Commits f4f2366 (switch), 361c23c (mergeH, finding 12), 8d60565 (normal viscous flux), 2190505
(default on, user 2026-11-15), 5272abf (fix 9: tutorial, notebook comparison on a copy with
`zeroShear false`, `cutCellIBM.tex` §9.5, §11.6, README), 2194276 (G7 and V2 baselines
re-accepted from 2190505, user 2026-11-15). Status,
decisions and numbers: `doc/freeSlipPlan.md` "Status"; `doc/validationSuite.md` §8 prerequisites,
findings 12 and 13; report `validation/suite/results/8d416fd/report` §ZS. Runs and scripts:
`~/runs/zeroshear` (`scripts/v2zs.py`, `tc_zs.py`, `sph_zs.py`, `mms_zs.py`, `cmp_metrics.py`).
Gates at f4f2366, 361c23c, 8d60565: PASS; all in-plane metrics bit-identical to 8d416fd. At
2190505 (default on): G1–G6, G8, G9 bit-identical; G7 changes only through the free-slip bodies
(+37 %, +39 %, the no-slip neighbour −2.8 %), V2 free slip 3.9990 at N = 321 (−0.105 %, PASS within
0.3 % of the body-fitted stress-free 4.00318); results in `validation/suite/results/2190505/`
(gates, V2), cases in `~/runs/suite/2190505`.

User decisions (2026-11-14): global key `zeroShear` (default false); curvature from the level-set
Hessian (triSurface/alpha-field fall back with a warning); Robin factor (I + d H)⁻¹ for the wall
value, kept after the V2 study ("keep Robin, investigate V2": the V2 error was the missing normal
viscous flux); U_z growth fixed at the source (mergeH), not by zeroing U_z.

Results: exact rigid rotations (Taylor–Couette convex and concave, transient and steady; 3-D
spherical shell) and a manufactured solution with a varying slip converge at second order; V2
free slip linked 3.9641, 3.9895, 3.9974, 3.9990 (N = 41 … 321) against the body-fitted
stress-free limit ≈ 3.999 (−24.8 % before).

Next:
- Finding 13 (unlinked free slip with alphaMin > 0: absorbed slivers block the slip flow).
- V14 PASS (2026-11-17, finding 18: D/h 46.8 on HoreKa, c_L,min judged on the extrapolation, user decision; baseline accepted 2026-11-17).
- V11 BUB done (2026-11-17, finding 17, PASS with C_D judged on the extrapolation, user decision; baseline accepted 2026-11-17); MIG-G2 stress-free sphere in V6.
- V6 MIG done (2026-11-20, finding 21): driver `mig.py`, module `v6.py`; gates G1, G2 PASS; cases
  R1–R4, S1, S2 ran on HoreKa with 2190505 (9 single-node jobs, driver `~/runs/v6/scripts/v6_hk.py`),
  the Re 128 triplet (d/h 32, 48, 64 at eps/eps* 0.4) and its mergeAlpha 0 point with 8c6cc10
  (finding 19). β is judged on figure 4c (the paper's fit is ~1.23× below it). At eps/eps* 0.9 the
  paper's f/Re (figure 9 and its fit) does not match its own V, Ω, β, which we match; L = 4 gives
  the same f/Re as L = 3 (HoreKa job 5253243, results `~/runs/suite/8c6cc10_horeka/V6_L4`), so f/Re
  at 0.9 is REPORT (user, e9746a3). `suite.py run V6 --reuse ~/runs/suite/2190505/V6` evaluates PASS
  (key 8c6cc10, post-processing only: every point has its result.json; full fields only for the
  figure case). Report §V6 written; baseline accepted from 8c6cc10 (user, 2026-11-20). MIG cache check:
  a cached solve must be the (V, Ω) asked for (d85fb9c).
- ibmConvection fix (finding 19 in the branch's `doc/validationSuite.md`): branch
  `convection_upwind`, worktree `openFoam.ibm.docs/convup` (code 8c6cc10, docs to fe86bec), HoreKa
  clone `<ws>/convup` (build `build_convup.sh`, tier 1 `tier1_convup.sh`). Implicit upwind on the
  corrected faces, the value-point face value as the explicit correction phiC (e − v_U), −Sp(div
  phiC) for a bounded scheme. Gates: G7 and G9 fail only their regression (Rhie–Chow rAU = α_U/A
  shift, ∝ α_U). Tier 1 on HoreKa: G7, G9, V2, V5, V12, V13 fail only their regression (shifts
  falling tenfold per refinement), the rest PASS; merged 34f4e3d and the six baselines re-accepted
  from 8c6cc10 (dc26911, user, 2026-11-19). The α_U dependence of steady solutions (also in the old code, 1.6–2.6 % max|U| at
  G9 N 20) stays a documented property for now (user, 2026-11-17); remedy if wanted later:
  relaxation-independent Rhie–Chow.
- V10 done (2026-11-18, finding 20): the missing Re 150 D/h 64 ran on HoreKa (job 5246721, 17 min);
  the failures against the digitised J&P figures were the references (Fornberg 1988 tabulated);
  references amended (user), PASS, baseline accepted from 2190505 (10b73ee), report §V10.
- Worktrees made this session (ask before removing): `openFoam.ibm.docs/zsdiag` (branch
  zeroshear_diag, diagnostic keys zsRobin, zsNormalFlux), `zsdiag2` (zeroshear_diag2,
  zsImplicit, zsLagTime), `zsroot` (detached, 361c23c + zeroShearNormalFlux/Mode). N = 641 V2
  runs: `~/runs/zeroshear/n641` (Robin 3.9932, no Robin 3.9980 at 40000 iterations, without
  the normal flux).

### 3. Tier-2 cases (§4, specs in §8, §10, §11)

New modules: V14 (DFG 3D), V10 (SPH), V11 (BUB), V6 (MIG, needs C2, the free-slip fix and the
driver C3), V16 (TMR bump), V8 (NACA), V9 (AMR). Extensions of tier-1 modules: V7 sweeps (cut
fraction, tilt, wall function), V15 complete (cut-fraction sweep, wall function), V12 complete
(α = 0.5, 1.5, 1.9, 2.5, 3, 4; steady ones with C2), V5 D/h 160 for 2D-2.

## Rules (user, still in force)

- Never `rm` case or result directories (mv is fine); scripts use `cd <dir> || exit 1`.
- Commit per step with the attribution lines; push only when the user asks.
- Never add the untracked `foulingmodel_ibmdavide/`; `validation/suite/results/` stays untracked.
- Do not remove first order. Numerical correctness first; no case-specific fixes; component-wise
  validation (`doc/developerNotes.md`).
- No baseline accepted or re-accepted without the user. Keep the link constraint; body-fitted cases
  never get the linkedGroup wrapper; nVcycles stays 2.
- Ask the user decisions one at a time, with context.
- At the end of every session, update the validation documents if anything changed: the
  consolidated report (`validation/suite/results/<key>/report/report.tex`, hand-written sections
  and the summary of findings, decisions, open items and next; rebuild the PDF and copy it to
  `doc/validationReport.pdf`, linked from the README with its status line) and
  `doc/validationSuite.md` (user, 2026-11-14). Always, every session (user, 2026-11-20): the
  overview at the beginning of the report (summary table and component matrix, every gate and
  case of tiers 1 and 2 with the commit of its run and its baseline, `latexreport.py`) and the
  chapter "Cost: immersed vs body-fitted" (pairs and tier-2 run cost, `timing.py`).
- Machines istmio2, istmhydra, istmeridanus, istmcetus (shared, keep load moderate), istmdraco;
  shared NFS. One build per worktree (`~/Codes/tools/buildtree_of.sh <tree> v2412`); never rebuild a
  tree whose binaries a running job uses; remote jobs detached (`ssh host 'cd ... || exit 1;
  setsid nohup ... &'`, istmio2 rebooted once and killed an attached run). Stop runs by session or
  PID, never a machine-wide pkill.
- Runs expected to take longer than 4 h go to HoreKa 2 (`hk2x86`, user 2026-11-17 / 2026-11-20), not
  the workstations. Legacy HoreKa ended 2026-11-20; its workspace `xt8786-ibm` (342 GB) is copied to
  `/hfs2/work/workspace/scratch/ka_xt8786-ibm`. Code `$PROJECT/cutCellIBM` (clone of a git bundle), built
  against `OpenFOAM/v2506-foss-2025b` (no v2412 module); jobs `$PROJECT/ibmjobs/` (`build.sh`, `gates.sh`:
  `module load OpenFOAM/v2506-foss-2025b`, `IBM_SUITE_FOAM="source $FOAM_BASH"`, the module's `python3`),
  suite runs `ka_xt8786-ibm/suite_hk2`. Gates G1–G9 PASS there (2026-11-20, job 137684). Notes `~/HOREKA.md`.
  Tier 1 there (`ibmjobs/tier1.sh ID ...`, one job per long case, `python3 -u`): every accuracy check
  passes; V12 re-accepted from it (user 2026-11-21: tier 2 on v2506); results copied home to
  `validation/suite/results/8c6cc10_hk2v2506`. V12 force and moment coefficients regress on the load scale
  of their run (991193b; the α = 0 lift and torque are zero by symmetry). The ssh master expires: if
  "Permission denied", ask the owner to renew it, never retry in a loop.
- Every case section of the report has a description of the flow case and a picture of the flow
  with the immersed wall (`flow3d.py` for the 3-D cases, `flowfield.py` for 2-D; user, 2026-11-17).

## Commands

```
cd ~/Codes/openFoam.ibm/validation/suite
~/.venv/ibm/bin/python suite.py run gates --jobs 24            # every code change
~/.venv/ibm/bin/python suite.py run tier1 --jobs 24
~/.venv/ibm/bin/python suite.py run V12 --reuse ~/runs/suite/<key>/V12   # re-evaluate
~/.venv/ibm/bin/python suite.py report --commit <key>
~/.venv/ibm/bin/python latexreport.py <key>   # then latexmk -pdf in results/<key>/report
```
