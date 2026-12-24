# AMR for the tier-2 cases: plan

User, 2026-12-20: "The tier 2 cases could profit from proper AMR". Decisions of the same day:
the AMR check is a **strict gate** (G12); tier 2 uses AMR first as a **fixed refinement** built
at the first step (`refineInterval 0`), solution-adaptive refinement only afterwards.

## 1. Why, and why a gate first

- Cost: the tier-2 meshes refine with nested boxes fixed in space (V10: four boxes, the finest
  [−1, 3] × [−1.2, 1.2] × [0, 1.2] holds most of the 0.27–5.1 M cells; V11 the same; V6/V6G a
  uniform pipe section; V14 two boxes). A band at the finest level around the cut cells plus
  graded regions puts the cells where the flow needs them. The Re 100 cylinder of
  `doc/amr.md` §7 needed 7 times fewer cells than the fixed reference for equal St and C_d
  within 0.5 %.
- The AMR library (`src/cutCellIBMAMR`, merged b2fac56, 2026-11-07) is exercised by no gate or
  case: G7 does not run `tutorials/amr/cylinderRe100`, V9 was never built. Untested with
  refinement since the merge:
  - the convection fix (finding 19) and the relaxation-independent Rhie–Chow flux (43);
  - backward with `ddtCorr` and the finding-51 terms (`ddtCorrPressure` uses the old pressure
    gradient, `ddtCorrDiag positive` the convective diagonal; the flux two steps back must be
    rebuilt on changed faces, which `correctFluxes` does "at every stored time level");
  - the pressure residual normalisation without the solid rows (44);
  - the link constraint (`linkZone`) and `stiffFaceZone` under the in-solver load balancing,
    which keeps refinement trees together but knows neither zone;
  - SA/IDDES wall distance and the IDDES filter width after a change (SA was tested once,
    before the hybrid models existed).
  The tier-2 results would carry any of these as a physics difference; a gate separates them.

## 2. Gate G12: AMR (strict, 2-D, minutes)

All with the current defaults (linking, `secondOrder`, `ibmConvection`, backward + `ddtCorr`
where the case is transient). Tolerances in brackets; those marked * are provisional and set
with the user after the first run, as for the other gates.

a. **Static refinement leaves no trace.** DFG 2D-1 cylinder (Re 20, steady, V5 geometry) refined
   once at the first iteration (`refineInterval 0`: cut-cell band at `maxLevel`, a distance
   region one level lower). Run again from the written refined mesh without `dynamicMeshDict`.
   C_D, C_L and the fields (≤ 1e-10 relative, converged SIMPLEC). The same for 20 PIMPLE steps of
   2D-2 (Re 100) from a uniform start (≤ 1e-10).
b. **Adaptive wake against the fixed mesh.** DFG 2D-2 with a vorticity region against the same
   rules at the wake level everywhere (the `doc/amr.md` reference construction), t long enough
   for converged statistics. St (≤ 0.2 %*), mean C_D (≤ 0.5 %*), C_L amplitude (≤ 3 %*). Force
   change at adaptation steps against ordinary steps: median ratio ≤ 5* (8e-5 against 3e-5 in
   `doc/amr.md`), no growth.
c. **Free stream with a moving body.** G4's translating cylinder with adaptation every 10 steps
   (backward + `ddtCorr`): max |U − u_b| ≤ 1e-10. Mapping of a uniform field is exact, so the
   exactness of G4 must survive refinement and coarsening.
d. **Moving body against the uniform fine mesh.** Oscillating cylinder (G7 tutorial) with AMR
   against the uniform mesh at the finest level: force rms difference ≤ 1 %* (1 % in
   `doc/amr.md` §7, before BDF2).
e. **Decomposition.** b) for its first 20 steps at linear-solver tolerance 1e-12: serial against 4
   ranks with balancing (scotch) and with linked groups split by the balancing (≤ 1e-8,
   as G8). Refinement identical cell for cell.
f. **Restart.** b) and c): continuous against a restart right after an adaptation, backward
   (≤ 1e-9, as G10; needs the refinement history and the two old time levels).
g. **Turbulence models.** SA cylinder (G10 set-up, static) and the G11 slab with IDDES, refined
   at the first step: wall distance and IDDES filter width equal to those of the static run
   on the written mesh (≤ 1e-10).

Implementation: `validation/suite/g12.py` from `tutorials/amr/cylinderRe100`, the V5 generator,
the G4/G10/G11 set-ups; components K15 (AMR), K9, K14. No regression baseline for a)–g)
(self-consistency); b) and d) get one. Expected cost: 1–3 core-hours, minutes on a workstation.
A failure of G12 is a code fix before tier 2 uses AMR.

## 3. Step 2: fixed AMR meshes in tier 2, pilot V10

- **Mesh families.** The ratios of the current families (D/h 24, 32, 48, 64) come from the
  background mesh at a fixed `maxLevel` (e.g. 3: background D/h 3, 4, 6, 8), so the observed
  orders stay comparable. Regions in body units, identical across the family.
- **Regions.** Cut-cell band at `maxLevel` (`nCutCellLayers` 2), a distance region one level
  lower around the sphere, and a wake region for Re ≥ 150. `ibmRefineFvMesh` has only
  `distance` and `field` regions; a fixed wake needs a geometric region. **Decision needed:**
  add a general `box` region type (and possibly `searchableSurface`) to `ibmRefineFvMesh`, or use
  a `field` region of a geometric indicator written by a function object. I recommend the
  `box` type (a few lines, documented, used by every tier-2 case).
- **Judgement** (physics case, D1 of `doc/hpcBudgetPlan.md`): the references and the current
  nested-box runs at the same finest h. Expected: the same C_D, separation, bubble and Re 300
  statistics within the mesh effect between D/h 48 and 64 (C_D 0.5 %, C_Lrms 3.5 %), at a
  fraction of the cells. Cell counts and core-hours against `d6b51ef`.
- **Order.** Steady Re 20–250 on all levels first (hours on hydra), then Re 300 on D/h 32 and 48
  with the budget settings. The suite keeps the nested boxes until the user accepts the AMR
  meshes for V10; then V11 (same layout), V6/V6G, V14 follow, each after one comparison run.
- V18 and the V15/V16/V17 channels and plates are left out: little gain on planar walls, and
  with IDDES a level change moves the filter width (grey area); revisit for the vehicles.

## 4. Step 3: solution-adaptive refinement (later)

Unsteady wakes (V10 Re 300, V12, V5 2D-2) with a vorticity region and `refineInterval` > 0,
judged against the step-2 runs. V6G: the refined band follows the travelling sphere, which
fixed meshes cannot do. The same-host cost benchmark of immersed against body-fitted runs
(postponed until AMR, user 2026-11-21) uses the step-2 and step-3 meshes.

## 5. Status

- 2026-12-20: plan written; decisions G12 strict, fixed refinement first (user). Nothing run.
- 2026-12-20 (user): wake region as a new general `box` region type of `ibmRefineFvMesh` to start
  with; refinement driven by fields (indicator or solution fields, the existing `field` type) will
  be needed later too (step 3). G12 check a) covers the `box` type.
- 2026-12-20: `box` region and `g12.py` implemented. G12 found four AMR defects, all fixed (finding
  53: old-old flux at the first refinement, wall distance before the geometry, unmapped wall-distance
  fields, force jumps at adaptations → flux projection `correctPhi.H`). G12 PASS; tolerances of b)
  and d) set by the user (St 1 %, C_D 0.5 %, C_L amplitude 3 %, ratio 5, d) 1 %). The AMR tutorial
  follows the README (backward, `consistent yes`, PBiCGStab with `linkedGroup`).
- 2026-12-20: G12 PASS at 9072bc9 with all gates; G12 baseline accepted (user, 744f9d7).
- V10 pilot layout (user, 2026-12-20): same background h0 = 16/(D/h) and finest h at the sphere;
  level 4 only in a 0.25 D shell around the sphere (cut-cell band plus a distance region); the
  former level-4 box (bubble and near wake) at level 3; the outer boxes as box regions at levels 1-3.
  The comparison with the nested-box runs (d6b51ef) shows what the coarser wake costs.
- 2026-12-20: V10 pilot on the AMR meshes (`suite.py run V10 --amr`, hydra, 65cec85, solver key
  9072bc9; result `validation/suite/results/9072bc9_amr/V10.json`) against the nested boxes
  (d6b51ef, hydra, same settings). PASS, 10,119 s against 20,955 s (2.1 times faster).

  | | AMR | nested | AMR / nested |
  |---|---|---|---|
  | cells D/h 24 / 32 / 48 | 0.18 / 0.39 / 1.24 M | 0.26 / 0.63 / 2.19 M | 0.67 / 0.62 / 0.56 |
  | steady iterations Re 200, D/h 48 | 1906 | 4321 | 0.44 |
  | steady iterations Re 250, D/h 32 | 1754 | 4593 | 0.38 |
  | C_D Re 20–200, all D/h | | | +0.02 to +0.17 % |
  | C_D Re 250, D/h 32 / 48 | | | +0.20 / +0.09 % |
  | θ_s, all Re and D/h | | | ≤ 0.1° |
  | x_s, x_c D/h 48 | | | −1.0 to −0.7 %, −0.6 to −0.3 % |
  | x_s, x_c D/h 24 | | | −2.4 %, −1.4 % |
  | Re 300 mean C_D D/h 32 / 48 | 0.6807 / 0.6678 | 0.6797 / 0.6674 | +0.14 / +0.06 % |
  | Re 300 St D/h 32 / 48 | 0.1307 / 0.1326 | 0.1328 / 0.1336 | −1.6 / −0.75 % |
  | Re 300 C_Lrms D/h 32 / 48 | 0.01066 / 0.01035 | 0.01237 / 0.01095 | −14 / −5.5 % |
  | Re 300 mean \|C_L\| D/h 32 / 48 | 0.0743 / 0.0701 | 0.0701 / 0.0685 | +6.0 / +2.4 % |

  Steady quantities: the AMR meshes reproduce the nested boxes within the mesh effect between D/h 48
  and 64 (C_D 0.5 %); the bubble is slightly shorter on the coarser near wake, most at D/h 24. Re
  300: mean C_D unchanged, but the shedding (St, C_Lrms, |C_L|) depends on the near wake at the finest
  level; the AMR differences at D/h 48 exceed the expected 3.5 % for C_Lrms. On the AMR meshes C_Lrms
  changes by −3 % from D/h 32 to 48, on the nested boxes by −12 %. St 0.1326 lies at the lower edge
  of the published band 0.132–0.137; the C_L amplitude 0.0146 against the reference 0.016 (nested
  0.0155). Regression against the V10 baseline 244 units (REPORT, physics case).
- 2026-12-21: Re 300 meshes with the near wake at level 4 as well (user, after the pilot): box x 0–2.5,
  |y|, z ≤ 0.8 (`AMR_WAKE`, 8b18d71); the Re 300 run on D/h 32 starts from the Re 250 solution
  mapped. The steady runs are those of the pilot (unchanged layout). hydra, 648473b, key 9072bc9;
  result `validation/suite/results/9072bc9_amrwake/V10.json`. PASS.

  | Re 300 | AMR + near wake | AMR pilot | nested | wake / nested |
  |---|---|---|---|---|
  | cells D/h 32 / 48 | 0.49 / 1.53 M | 0.39 / 1.24 M | 0.63 / 2.19 M | 0.78 / 0.70 |
  | solver time D/h 32 dt, dt/2, D/h 48 (s) | 3683, 7756, 4890 | 2841, 5583, 3309 | 5292, 10033, 8022 | 0.70, 0.77, 0.61 |
  | mean C_D D/h 32 / 48 | 0.67967 / 0.66735 | 0.68066 / 0.66777 | 0.67974 / 0.66740 | −0.01 / −0.01 % |
  | St D/h 32 / 48 | 0.13286 / 0.13354 | 0.13073 / 0.13255 | 0.13284 / 0.13355 | +0.02 / −0.01 % |
  | C_Lrms D/h 32 / 48 | 0.012348 / 0.010935 | 0.010655 / 0.010345 | 0.012374 / 0.010945 | −0.21 / −0.10 % |
  | mean \|C_L\| D/h 32 / 48 | 0.07013 / 0.06849 | 0.07434 / 0.07014 | 0.07012 / 0.06848 | +0.01 / +0.01 % |
  | C_Drms D/h 32 / 48 | 0.0025365 / 0.0021344 | 0.0020825 / 0.0019623 | 0.0025471 / 0.0021397 | −0.41 / −0.24 % |

  With the near wake at the finest level the shedding equals that of the nested boxes (≤ 0.4 %);
  the pilot's differences came from the coarser near wake alone. The rest of the former level-4 box
  (upstream, lateral, x > 2.5) does not matter. Same ranks per run, so the solver times compare
  core-hours: 0.61–0.77 of the nested boxes at Re 300, about 0.5 for the steady runs (pilot).
- 2026-12-21: AMR meshes are the V10 default (user); `suite.py --mesh nested` runs the former nested boxes
  (`--mesh amr|nested`).
  Next: V11 with the same layout, one comparison run against its nested-box result.
- 2026-12-21: V11 on the V10 AMR meshes (`suite.py run V11 --mesh amr`, hydra, 53c6e01, key 9072bc9;
  `validation/suite/results/9072bc9_amr/V11.json`) against its baseline (nested boxes, 33fd1a6,
  HoreKa 2). PASS in 1166 s. Cells 0.56–0.67 of the nested boxes, iterations 0.69–0.84.
  Richardson-extrapolated C_D (the judged quantity) within 0.03 % at every Re (Re 300 0.136182 against
  0.136205), observed orders within 0.003 (2.99, 2.45, 2.12, 1.96); finest-mesh C_D +0.02 to +0.10 %,
  D/h 24 up to +0.33 % (Re 300); maximum tangential stress and surface vorticity within 0.3 % and
  1.5e-4. Regression 33 units (REPORT). A clean bubble does not separate, so the coarser near wake does
  not matter; the code change between the two keys is not separated (the differences are within the
  V10 mesh effect, so no nested rerun).
- 2026-12-21: AMR meshes are the V11 default and its baseline is accepted from
  `results/9072bc9_amr/V11.json` (user). Next: V6/V6G and V14, each after one comparison run.
- 2026-12-21 (user): V6G is the case to gain from AMR (45 h on HoreKa 2, refined along the whole path);
  it needs solution-adaptive refinement (step 3), so V6/V14 stay on their meshes. Prerequisites:
  (1) flux projection for moving bodies, (2) a G12 check with a free body, (3) the V6G reference on
  an adaptive mesh (user decision). (1) and (2) done (finding 54): linear prolongation of U at
  refinement, the projection one layer from the walls for all bodies, restart-consistent schedule;
  G12 h) (free cylinder) PASS at 65016a7; tolerances 1 %, 0.5 % (user). Side finding: a box region
  ending at cyclic patches crashed with mismatched cyclic faces
  (`~/runs/amrgate/free_failed1/strip_cyclic_crash`).
- 2026-12-21 (user: go after the crash): finding 55, fixed in 39728b8 (`ibmRefineFvMesh` builds its
  engine after the base mesh). Any first refinement that reached a cyclic patch crashed, 2-D and
  3-D, stock `dynamicRefineFvMesh` too. Runs `~/runs/cyclicamr`; G12 at 39728b8 PASS, regression 0
  against 65016a7.
- 2026-12-22: V9 (AMR against uniform, solution-adaptive 2D-2 and moving cylinders) PASS at 39728b8, baseline
  accepted (user). The force jumps after wake adaptations (finding 56) are
  fixed in a6a86fb: coarsening did not evaluate the coupled patches. G12 and V9 baselines
  re-accepted from a6a86fb (user, 2026-12-23).
