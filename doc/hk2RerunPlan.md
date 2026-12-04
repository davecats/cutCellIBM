# HoreKa 2 rerun of the validation suite (feature_sa_iddes)

Agreed with the user on 2026-12-02: every gate and case is rerun from one commit of
`feature_sa_iddes` on HoreKa 2 (OpenFOAM v2506), so that all baselines come from that commit.
Baselines are accepted only by the user. HoreKa 2 is back since 2026-12-04 (`~/HOREKA.md` §9f);
the user wants the open problems clarified before production starts there.

## What changed since the last baselines

- SA-IDDES/DDES (`ibmSpalartAllmarasBase` template; SA bit-identical), G11, V17, V18.
- Finding 43 (1650c5e): `ibmSimpleFoam` is relaxation independent. Every steady result with
  α_U < 1 moves (G9: errors +1 to +6 %, orders unchanged). Transient runs and α_U = 1 are unchanged.
- 0c8f9de, 35d08f8: NACA tutorial, V15 and V16 solve U and nuTilda with PBiCGStab +
  linkedGroup/DILU; Gauss-Seidel stalled on linked cells. Same results, 5-10x faster.

- Finding 44: the pressure residual normalisation no longer depends on the solid rows. Tolerances
  now mean what they say, as on body-fitted meshes. Transient pressure solves cost more (V18 wf:
  5-8x per step at tolerance 1e-8), steady runs are unchanged. Case tolerances are kept (user,
  2026-12-04). Order: build, gates, then every job with its pace checked in the first hour against
  the old timings; a case whose cost explodes is stopped and its tolerance discussed with the user.

## Code transfer and build

1. On io2: `git -C ~/Codes/openFoam.ibm.docs/iddes bundle create <scratch>/sa.bundle feature_sa_iddes`;
   `scp` it to `hk2x86:$PROJECT/bundles/`.
2. On the login node: `git clone -b feature_sa_iddes $PROJECT/bundles/sa.bundle $PROJECT/cutCellIBM_sa`.
   This is a new clone. `$PROJECT/cutCellIBM` and `$PROJECT/cutCellIBM_v15` stay untouched; jobs of
   the old code may still use them.
3. `sbatch validation/hpc/horeka2/build.sh` (dev-cpu, 32 cores, about 5 min).
   Job scripts: `validation/hpc/horeka2/` (`suite.sh` is one suite job, `--jobs` = ntasks).

## Jobs

Results go to `ka_xt8786-ibm/suite_hk2/<commit>/<ID>`. Every job runs on one node (192 cores) and
starts with `afterok` on the build. Core-hours are from the last runs of each case (report cost chapter,
earlier HoreKa 2 jobs); billing counts two CPU-h per core-hour.

| job | `suite.sh` arguments | ntasks | time limit | basis | core-h |
|---|---|---|---|---|---|
| gates | `gates` (G1-G11) | 24 | 3 h | 52 min for G1-G9 on 24 cores (job 137684) | 24 |
| t1 | `V1 V2 V3 V4` | 48 | 8 h | 3.1 h with V7, V15 (job 138000) | 100 |
| V5 | `V5` | 64 | 10 h | 4.3 h (job 138866) | 275 |
| V12 | `V12` | 64 | 12 h | 5.7 h (job 138002) | 365 |
| V13 | `V13` | 32 | 8 h | 3.7 h (job 138003) | 118 |
| V7 | `V7 --tier2` | 16 | 6 h | 1.9 h (job 140998) | 31 |
| V15 | `V15 --tier2` | 24 | 24 h | 4.1 h + the 545 grid (job 141216); now 5-10x faster immersed | 100-200 |
| V16 | `V16` | 72 | 24 h | 359 core-h (4139c3c), 212 of them body-fitted 705 | 150-360 |
| V6 | `V6` | 128 | 3 d | 3 151 core-h | 3 150 |
| V6G | `V6G` | 128 | 2 d | 667 core-h; after V6 (its Galilean check reads V6) | 670 |
| V10 | `V10` | 192 | 3 d | 11 584 core-h | 11 600 |
| V11 | `V11` | 64 | 8 h | 104 core-h | 104 |
| V14 | `V14` | 192 | 3 d | 9 238 core-h | 9 240 |
| V17 | `V17` | 80 | 24 h | 5 runs x 16 ranks, 0.6-3.6 h (c333c9c); stresses averaged now | 300 |
| V18 | `V18 --tier2` | 192 | 24 h | wr mesh 774 532 cells (17 976 linked), 24 000 steps x 3 outer correctors, 32 ranks per model: 3-10 h; wf as before | 1 700 |
| **total** | | | | | **~28 000** (56 000 CPU-h billed, 2 % of the grant) |

## Open points before submitting

- **V10 and V14: full rerun** (user, 2026-12-04), so that every baseline comes from one commit,
  although their transient runs (no relaxation) are not moved by finding 43. V10 at D/h 64 "full"
  wants 256 ranks (`v10.NP` x 2) on a 192-core node; the suite has no multi-node launch (plain
  `mpirun -np`), so that run is oversubscribed (about a third slower).
- **Body-fitted references recomputed** (user, 2026-12-04): the stock OpenFOAM runs of V7, V15 and
  V16 run again in the rerun (V16 bf 705: 212 core-h; V15 bf 545: about 8 h), so every number comes
  from one run and one set-up; no copies of earlier runs.
- **Old jobs cancelled** (user, 2026-12-04): `v16` (141265) and `v15cap` (141394), queued before
  the downtime on the old clones (535f80a), started at 17:23 and were cancelled after 2 h 19 min.
- **V18 body-fitted control:** the pressure solver on the snapped mesh needs 400-950 iterations at an
  initial residual of 8e-5, against 1e-7 for the immersed solver (open; wf only, 0.5 s per step after
  nNonOrthogonalCorrectors 0).
