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

## Submitted (2026-12-04, clone at 4b60fef; build 141982 and gates 141983 at 33fd1a6)

Build 141982 (3.5 min). Gates 141983 (58 min): G1-G6, G10, G11 PASS (G11 627 s instead of 40: its
transient slab runs at the honest pressure tolerance); G7 and G9 FAIL only their regression against
the old baselines (findings 43, 44); G8 FAIL 1.59e-8 > 1e-8 by the marginal convergence of its
cylinder runs, fixed in 4b60fef (rerun: job 142114). Jobs: t1 142115, V5 142116, V12 142117,
V13 142118, V7 142119, V15 142120, V16 142121, V11 142125, V17 142127, V6 142130, V6G 142131,
V10 142132, V14 142133, V18 142134. Results: `suite_hk2/4b60fef/<ID>` (G1-G7, G9-G11 in
`suite_hk2/33fd1a6`; the code of the cases is the same, 4b60fef only changes g8.py and docs).

## Second round (2026-12-04 night): finding 45, clone at 8c37f28

First results of the round above: G8 PASS (142114); V13 PASS; V11 FAIL only its regression
(finding 43: C_D -0.1 to -1.5 %, towards the references; new baseline with the user); V17 wall-function
shear-stress balance 0.12 (stock bf) and 0.078 (immersed) against 0.05, the two channel halves differ
by up to 0.10 u_tau^2 (statistics; gate to be settled with the user); V12 all seven runs and V10
Re 300 blew up at t 17-24: finding 45 (`ddtPhiCoeff` 1 with backward unstable at refinement-box
corners, stock pimpleFoam as well). Fix 8c37f28: `ddtPhiCoeff` -1 by default (user). V18 final
pressure tolerance 1e-7 (0b21393, user): the 1e-8 run (142134) was cancelled, its transients moved
to `V18/stopped_pFinal1e-8`.

Resubmitted from the new clone `$PROJECT/cutCellIBM_sa2` (job dir `$PROJECT/ibmjobs_sa2`; the old
clone still serves V6, V6G, V7, V15, V16, V10): build 142439; gates 142440 (all G1-G11); V5 142441,
V12 142442, V14 142443, V17 142444 in full; V18 142445 (`--reuse 33fd1a6/V18`, steady start kept);
V10 142446 after 142132 (`--reuse 33fd1a6/V10`: the finished steady runs, ibmSimpleFoam code
unchanged; the crashed Re 300 runs moved to `V10/crashed_ddtPhiCoeff1`). V5 (142116) and V14 (142133)
of the first round were cancelled. Cases without backward + ddtCorr (V1-V4, V6, V6G, V7, V11, V13,
V15, V16) keep their 33fd1a6 results, which 8c37f28 cannot change (user: affected cases only).

Results of the second round (2026-12-05 morning): gates G1-G6, G8, G10, G11 PASS; G7 (per tutorial,
relative 1e-5 to 3.6e-4 against 1e-6) and G9 (5.8x the tolerance) FAIL only their regression
against the old baselines; V5 FAIL only its regression
(36x tolerance); V17 wall-function balance again 0.12 (bf) / 0.094 (wf_ibm3); V15 (first round) FAIL
only its regression (9.7x); V7 (first round) one inclined case failed in makeCase
(`inc_h90_t1-4_f0.4_ma0.5`; the same command passes on the login node, not resubmitted yet); V10 Re 300
past t 240 with `ddtPhiCoeff` -1 (blew up at 17-24 before). V18 142445 cancelled after 6.8 h: on the
wall-resolved mesh 1e-7 is the round-off floor of the final pressure solve (wr_iddes at the
1000-iteration cap, residuals 1-2e-7, projected 64 h). wr pFinal 1e-6 (dac7d4f, user); the wr
transients moved to `V18/stopped_pFinal1e-7` (forces kept for the 1e-6 vs 1e-7 comparison), V18
resubmitted as 143084 (`--reuse 33fd1a6/V18`, wf transients and steady starts kept).

2026-12-07: V6G 142131 cancelled at 62.7 h (its Re 128 half-step run needs ~20 h beyond the job), the
partial segment log moved to `V6G/cancelled_142131`, resubmitted with --reuse as 146516 (32 tasks, 2 d).
V18 143084: all runs finished, the evaluation crashed on wr (LES-onset column, fixed 019f7ca);
evaluation 146517: wf PASS; wr ZDES2020 FAIL on the lower layer (nut 0.008 of SA from t 1-2, wall shear
-54 %, C_d -9 to -10 %; standard DDES/IDDES the same). Body-fitted wall-resolved control bfwr (73fc24d,
user): job 146532.

2026-12-07 (later): bfwr 146532 finished in 5.1 h (slow start, ~18 s per step for the first 70 steps,
then ~0.8 s). Stock body-fitted DDES-ZDES2020 on the wr grid collapses like the immersed run: lower
eddy viscosity / SA 0.53 at t 1, 0.008 at t 2 (immersed 0.56, 0.008), time mean -0.992 (-0.992),
lower wall shear -0.548 (-0.541); stock SA stays 1.00. The model's behaviour on this grid, not the
immersed wall's. User: gate wr against the control (4d59588, SAME_GRID): C_l, C_d, lower eddy
viscosity and wall shear PASS; the upper layer FAILs (eddy viscosity +0.094 immersed vs -0.014
body-fitted, wall shear -0.035 vs -0.000); IDDES-ZDES2020 REPORT on wr (no stock control).

2026-12-08: the immersed wr SA reference was frozen at its steady start (ν̃ normalised residual below
tolerance in every step, finding 46); `minIter 1` for ν̃ (4ceab6a), wf_sa and wr_sa rerun in 147818.
Evaluation (harness on the HK2 results): wf all PASS; wr DDES-ZDES2020 C_l 0.0045, C_d 0.032, lower
eddy viscosity 1e-4, lower wall shear 0.0067 PASS; upper eddy viscosity 0.116 and wall shear -0.035
FAIL against bfwr. Restart diagnostic 150482 (`V18/diag_sa_from_ddesz`: immersed SA from the wr_ddesz
t 6 state): the leading edge returns to laminar (max ν_t/ν at x 0.002: 32.5 -> 0.86 by t 6.5).
V6G 146516 timed out at t 15.35 (not settled at t 15); the partial segment log moved aside
(`timeout146516_partial_15-15.35.log`), resubmitted as 151734 (48 h, --reuse; next settle check t 16.5).

2026-12-10: leading-edge diagnosis on hydra (`~/runs/iddes/v18_le`, finding 47): the bfwr leading-edge
transition is a time-step artefact of Δt 2.5e-4 (max Courant 13.9). At Courant 1 the bfwr SA stays
laminar, as does the clean TMR C-grid; the bfwr DDES-Z instead loses its leading-edge ν_t. User: the wr
upper-layer checks against bfwr are REPORT (05088b5), V18 closed with the remaining gates; the suite
record is written by evaluation job 153312 (`--reuse 33fd1a6/V18`, clone at 05088b5).
Evaluation 153312 (clone at 05088b5, 74 s): V18 PASS (wf all gates; wr ZDES2020 C_l, C_d, lower layer
and LES share at the start against bfwr / absolute; upper layer REPORT), record
`results/8c37f28/V18.json` in the HK2 clone. Steady check (finding 47): against clean TMR C-grids the
immersed upper-layer eddy viscosity is +2 %, the snapped bfwr control +12 %.

2026-12-12: V6G 151734 finished (45.1 h, settled at t 16.5) PASS; against the baseline 554da12 the
gated values agree within 2e-4, the Re 128 β (+0.58 %) and the time-step scan at Δt 0.005 (1.0125 →
1.0084, finding 44) are REPORT. Record `results/33fd1a6/V6G.json` in the clone `cutCellIBM_sa`.
2026-12-13: the regression shifts of the rerun attributed on draco/cetus (finding 48): findings 43, 19
(cases with 2190505 baselines), 44, 45, 4139c3c (V7 inclined), the free-slip fixes (V15 `lead`), and the
backward `ddtCorr` for static bodies from the BDF2 merge (V5, V10 Re 300, V12, V14 3Z); V16 bf_wr is the
iteration budget (120 000 against the 480 000 of the baseline). No baseline accepted yet (user).

2026-12-13 (later): V17 wall-function runs continued from t 260 to 660 (161242, clone at 20fe938; the
first evaluation failed on the reconstructed time, fixed 2ff175b/efafeb7), evaluated by 161329 from the
worktree `cutCellIBM_sa2_v17eval` (20fe938 + the fixes): **V17 PASS** (finding 50). Finding 51 (new
backward default, f2fca63): clone at 2ff175b, build 161321, V5 161322, V12 161323, V14 161324
(`--reuse 8c37f28/V14`, its 3Z runs moved to `ddtPhiCoeffm1_8c37f28/`), V10 161325 (`--reuse 33fd1a6/V10`,
its Re 300 runs moved to `ddtPhiCoeffm1_8c37f28/`).

## HPC budget (2026-12-17, doc/hpcBudgetPlan.md D1-D6)

Clone `$PROJECT/cutCellIBM_sa2` moved from branch `v10eval` (d4e3945, the same change as 52c5b76 here)
to `feature_sa_iddes` at 3ccf022 (bundle `bundles/sa2.bundle`); build 176615. Physics cases run one
Slurm job per run, written by `validation/hpc/horeka2/split.py` from the job directory
`$PROJECT/ibmjobs_sa2` (load the OpenFOAM module first: the case modules need numpy):

    module load OpenFOAM/v2506-foss-2025b
    python3 ../cutCellIBM_sa2/validation/hpc/horeka2/split.py V10 <commit>/V10 [--finest] \
        [--time re300_dh32_dt1=03:00:00 ...]            # prints the sbatch chain
    ... --submit                                         # only after the user's go-ahead

The cpu partition shares nodes (Exclusive=NO, OverSubscribe=NO): a job is billed for its own
cores (2 CPUs per task, hyperthreads), so small runs no longer hold a whole node. Gates and
verification cases keep the single `suite.sh` job.
