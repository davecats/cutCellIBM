# ddtcorr_stab2: a stable, second-order Rhie–Chow old-flux correction (research note)

Branch `ddtcorr_stab2` (from `ddtcorr_stab`, 2026-12-13), runs in `~/runs/ddtcorr_stab2` (istmhydra,
OpenFOAM v2412). Nothing merged, no default changed. Background: findings 40 and 45
(doc/validationSuite.md), branch `ddtcorr_stab` (59974b0, fa797b1).

## Question

With backward and `ddtPhiCoeff 1` (the full old-flux correction), the Rhie–Chow deviation
d = φ − flux(U) obeys, at convergence of the outer iterations,

    d^{n+1} = K/Δt (c0 d^n − c00 d^{n−1}) − P_d,     K = interpolate(rAU α0),
    P_d = interpolate(rAU) snGrad(p)|Sf| − interpolate(rAU ∇p)·Sf.

Two defects on meshes with 2:1 refinement:

1. **Stability** (finding 45): the face gain G = b0 K/Δt exceeds 1 where the spatial diagonal
   a = A − b0/Δt is negative. Linear (distance-weighted) convection at faces where the flow enters
   a finer box gives the convective diagonal −φ/6 on both sides (the symmetric part of the operator
   is anti-dissipative there: (1/2 − w_P)φ_f = φ/6 > 0 for the jump across the face). The deviation
   has no off-diagonal coupling to compensate, so it grows (V12 corner mode).
2. **Time order** (new): coefficient 1 is second order on a uniform mesh but only 1.96 → 1.54 on
   the 2:1 Taylor–Green test (finding 45 noted "already in stock").

## Finding A: the order loss is the pressure part, not K

2:1 Taylor–Green (`order/`, 32² with a 2:1 box, ν 0.01, t = 2, Δt 0.04 … 0.0025 against 0.000625,
rms of U; φ alike):

| variant (stock `pimpleDdtFoam`, coefficient 1) | orders Δt 0.04→0.0025 | e_U(0.0025) |
|---|---|---|
| uniform 32² (no 2:1) | 2.00 2.00 2.02 2.07 | 3.8e-6 |
| 2:1, stock | 1.96 1.87 1.70 1.54 | 8.0e-6 |
| 2:1, 12 outer correctors | 1.96 1.87 1.70 1.54 | 8.0e-6 |
| 2:1, K = 1/(b0/Δt + interpolate(a)) | 1.96 1.87 1.70 1.54 | 8.1e-6 |
| 2:1, pressure part corrected (E) | 2.00 2.00 2.01 2.06 | 3.9e-6 |
| 2:1, K from a⁺ and E (odePosE) | 2.00 2.00 2.02 2.07 | 3.9e-6 |

(The last digit 2.06–2.07 is the reference at only Δt/4.) Not the outer iterations, not the form
of K: the pressure part. interpolate(rAU ∇p) − interpolate(rAU) interpolate(∇p) = −w(1−w) ΔrAU Δ∇p,
and ΔrAU = O(Δt² Δa) where the diagonal jumps between neighbours (2:1 faces: coarse and fine
diffusion and convective diagonals differ). In the steady deviation, P_d/(1 − G) with
1 − G = O(a Δt), this is a part first order in Δt.

**Fix (E, `ddtCorrPressure`)**: add to φHbyA, with p of the previous corrector,

    E = rAUf snGrad(p)|Sf| − interpolate(rAU ∇p)·Sf − Kd (snGrad(p)|Sf| − interpolate(∇p)·Sf),

so that the pressure part becomes Kd (snGrad p − interpolate ∇p): the face coefficient times the
difference of compact and interpolated gradients, which is the transient momentum-weighted
interpolation of Bartholomew et al. (2018, eq. 51, with the same coefficient d̂_f on the pressure
and the transient term; their eq. 47–50 show that interpolating d ∇p instead leaves a term
∝ (d_P − d_F), which they require to vanish). The deviation is then exactly the backward (Euler)
discretisation of ∂d/∂t = −a_f d − P_f. With Kd = interpolate(rAU) the correction is
−w(1−w)ΔrAU Δ∇p, O(Δt²) and only where the diagonal jumps. The lag in p is harmless (smooth term,
converges with the correctors). In the IBM (`cutCellGeometry::ddtCorrPressure`) it is written in
the fluid variables rAU α and ∇p/α (ibm.grad is per cell volume), so that at cut faces only the
product interpolation of smooth quantities is corrected; it equals the stock E where α = 1.

The Δt → 0 limit is unchanged by E (difference to stock coefficient 1 at Δt 0.000625: 2.3e-6 in U,
the first-order part that E removes).

## Finding B: stability needs a positive face diagonal; the gain cap drifts

The deviation equation is stable for any a_f ≥ 0 (backward is A-stable), but a_f = 0 is neutral:
the steady deviation P_f/a_f then grows without bound (the gain cap, G := min(G, 1), is exactly
a_f = 0 at the capped faces: linear drift). A positive diagonal is needed. Used here: the diagonal
without the negative part of the convective diagonal,

    rAUd = 1/(A − min(convA, 0)),   K = interpolate(rAUd α0)   (`ddtCorrDiag positive`),

i.e. a_f from diffusion + max(convective, 0); changes only cells with a negative convective
diagonal. convA is the diagonal of ibm.convection (merged for linked groups like A). This is the
`gainDiff` of `ddtcorr_stab` (fa797b1) ported to the IBM. Note: the `s1_c1_gainDiff` run of
`ddtcorr_stab` (59974b0, before fa797b1's correction of convA) grew at the corner (−5.4, −1.6) after
t 19 with max gain 1.0016; the corrected `gainDiff2` keeps G ≤ 0.99999.

Combined with E, the pressure part uses Kd = interpolate(rAUd α) as well (otherwise the steady
deviation at modified faces carries rAUf/Kd = 1 + O(Δt (a⁺ − a)), again first order).

## Results

### Stock solver, V12 mesh (`s1_*`, ν 0.005, from t 1 to 100, 8 ranks)

Corner deviation d at the face nearest (−5.1, 5.1) and the global max:

| variant | blow-up | corner d, t 6 / 51 / 96 | max |d|, t 96 |
|---|---|---|---|
| coefficient 1 + E only | t 19.78 (as stock) | – | – |
| gain cap + E | no | 3.6e-4 / 8.8e-4 / 1.02e-3 (drift) | 3.4e-3 |
| gainDiff + E | no | 4.4e-5 / −8.6e-7 / 9.3e-7 | 3.4e-3 |
| odePos + E | no | 4.4e-5 / −8.6e-7 / 9.3e-7 | 3.4e-3 |

### IBM, V12 α 0 D/h 40 (`ibm_*`, Re 200, 8 ranks, t 0 to 150)

Corner deviation d (face nearest (−5.1, 5.1)), every 10 time units:

| variant | end | corner d, t 10 / 50 / 100 / 120 / 150 |
|---|---|---|
| −1 (current default; `ddtcorr_stab/ibm_cm1`) | 150 | 4.3e-4 / 3.8e-4 / 3.9e-4 / 3.9e-4 / 3.9e-4 |
| 1 (`ddtcorr_stab/ibm_c1`) | blow-up t 18.525 | – |
| 1 + `ddtCorrPressure` | blow-up t 18.525 | – |
| 1 + gain cap (`ddtcorr_stab/ibm_c1_gain`) | 150 | 6.5e-4 / 9.1e-3 / 1.9e-2 / 2.4e-2 / 3.1e-2 (linear drift) |
| 1 + gain cap + pressure | 150 | 6.5e-4 / 9.1e-3 / 1.9e-2 / 2.4e-2 / 3.1e-2 (linear drift) |
| 1 + `ddtCorrDiag positive` | 150 | 1.8e-5 / −2.9e-5 / 8.8e-5 / 1.18e-4 / 7.9e-5 (bounded) |
| 1 + positive + pressure | 150 | 1.8e-5 / −3.0e-5 / 8.6e-5 / 1.17e-4 / 8.1e-5 (bounded) |

The positive-diagonal runs: max |d| over the field 0.25–0.33 (at the cylinder, as with −1),
corner d between −3e-5 and 1.4e-4, rising to t 120 and falling after (no growth, no drift).
Force statistics over the last 50 time units (`v12stats.py`):

| variant | C_D | C_Lrms | C_Drms | St | C_Mrms |
|---|---|---|---|---|---|
| −1 | 1.3340 | 0.47590 | 0.031275 | 0.19444 | 0.0082136 |
| 1 + gain cap | 1.3352 | 0.47707 | 0.031413 | 0.19426 | 0.0082939 |
| 1 + positive | 1.3351 | 0.47728 | 0.031424 | 0.19425 | 0.0082966 |
| 1 + positive + pressure | 1.3350 | 0.47726 | 0.031422 | 0.19425 | 0.0082953 |

The coefficient-1 variants agree within 4e-4; against −1: C_D +0.08 %, C_Lrms +0.29 %, St −0.10 %
(the first-order Rhie–Chow part of −1, finding 40).

### IBM, V12 α 2 D/h 40 (`v12a2/`, setup of validation/suite/v12.py, t 0 to 150)

Coefficient 1 blew up in all seven V12 runs of the HoreKa 2 rerun (finding 45). Candidate
(1 + positive + pressure) against −1:

| variant | end | corner d t 10 / 50 / 100 / 150 | C_D | C_Lrms | C_Drms | St | C_M |
|---|---|---|---|---|---|---|---|
| −1 (= baseline values of finding 48) | 150 | 4.6e-5 / 1.7e-4 / 1.9e-4 / 1.9e-4 | 0.32000 | 0.06982 | 0.02701 | 0.18286 | 0.49585 |
| 1 + positive + pressure | 150 | 1.4e-3 / 1.0e-3 / 1.05e-3 / 1.05e-3 | 0.32521 | 0.08456 | 0.03261 | 0.18275 | 0.49990 |

Stable, the corner deviation constant (no drift). The residual oscillation of this case (just above
the shedding limit α ≈ 1.9; finding 48: the Euler → backward form of ddtCorr moved C_Lrms
0.043 → 0.070) is sensitive to the Rhie–Chow time treatment: C_Lrms +21 %, C_Drms +21 %,
C_D +1.6 %, C_M +0.8 %. Which is closer to the converged answer needs D/h 80/160 and a Δt study:
−1 adds a Rhie–Chow part proportional to Δt (finding 40), the candidate does not.
ExecutionTime 5879 s (−1) against 5106 s (candidate), concurrent on the same host.

### Time order, IBM

2:1 Taylor–Green with `ibmPimpleFoam` (no bodies, `order/r32i_*`): coefficient 1
1.95 1.87 1.69 1.53; + `ddtCorrPressure` 2.00 2.00 2.01 2.06; + `ddtCorrDiag positive` and
`ddtCorrPressure` 2.00 2.00 2.01 2.06 (e_U at Δt 0.0025: 8.2e-6 against 3.9e-6).

Oscillating cylinder (tutorial, A 0.01, f 1, ν 0.02, outer loop converged, `osc/`): F_x orders at
t = 2 2.50 / 1.85 / 1.43 for coefficient 1, + pressure part, + positive diagonal and pressure part,
identical (the linking floor of finding 41). F_x changes by 2e-5 relative (pressure part) and
2e-4 relative (positive diagonal: cut cells have negative convective diagonals too).

### V5 DFG 2D-2, Re 100, D/h 40 (`v5/`, setup of validation/suite/v5.py, 8 ranks, t 0–16)

| variant | St | C_Dmax | C_Dmin | C_Lmax | C_Lmin |
|---|---|---|---|---|---|
| −1 (= the current baseline values) | 0.300946 | 3.255248 | 3.191010 | 0.993287 | −1.030130 |
| 1 | 0.300892 | 3.256875 | 3.192598 | 0.995461 | −1.032349 |
| 1 + positive + pressure | 0.300897 | 3.256882 | 3.192609 | 0.995395 | −1.032299 |
| DFG 2D-2 reference | 0.30184 | 3.22739 | 3.16426 | 0.98657 | −1.02129 |

The candidate equals plain coefficient 1 within 7e-5 (no 2:1 corner instability in this run
length); against −1 the C_L amplitude grows by 0.22 % (C_Lmin −1.0323: +1.08 % from the reference,
just outside the 1 % tolerance at D/h 40; the suite checks D/h 80), St −1.6e-4 relative.

### Cost

Same host and load, run concurrently (ExecutionTime): V12 α 0 to t 150, positive 1895 s,
positive + pressure 1940 s, gain cap + pressure 1884 s (the extra convection matrix for the
positive diagonal ≈ +0.6 %, the pressure part ≈ +2.4 %); V5 2D-2 −1 2457 s, 1 2453 s,
1 + positive + pressure 2538 s (+3.5 %). The convective diagonal is assembled by calling
ibm.convection a second time per outer iteration (research code; it could be taken from the
momentum matrix assembly).

## Not pursued

- Fixing the source (the negative convective diagonal) in the momentum equation, e.g. equal
  weights at 2:1 faces: makes the convection operator skew-symmetric there but changes the spatial
  discretisation of every 2:1 case (local truncation O(1) at the hanging faces); the deviation only
  needs a positive decay rate, which (B) gives without touching the momentum equation.
- Limiting only the growing component: the growing component is the deviation at faces with a < 0;
  limiting its gain to 1 is the gain cap (neutral, drifts). Any non-drifting limiter has to choose a
  positive decay rate, i.e. a_f > 0: (B).

## Recommendation

**Both goals are met by the combination `ddtPhiCoeff 1; ddtCorrDiag positive; ddtCorrPressure yes;`**
(backward):

- stable without growth or drift: V12 α 0 and α 2, D/h 40, to t 150 (coefficient 1 alone: blow-up
  at t 18.5); stock solver on the V12 mesh to t 100;
- second order in time on the 2:1 Taylor–Green test: 2.00 at every Δt (coefficient 1: 1.96 → 1.54;
  −1: 0.3–0.7), stock and IBM;
- no harm on uniform meshes: the pressure part is O(Δt² Δa) and vanishes where the diagonal is
  smooth; the oscillating cylinder keeps its orders (linking floor, finding 41), F_x within 2e-4.

The two parts are independent and both needed: the pressure part alone does not stabilise (V12 and
stock blow up at the same step), the positive diagonal alone (or the gain cap) leaves the order at
1.54; the gain cap with the pressure part drifts like the gain cap.

Recommendation: **adopt as an option now** (default off: bit-identical paths), **viable as the
default for backward with `ddtCorr`** after these checks:

1. V12 all α and D/h and V10 Re 300 (the nine runs that blew up in finding 45) to their end times;
2. the decomposition-independence gate (G10) and the moving tutorials (G7) with the option on;
3. take the convective diagonal from the momentum assembly instead of a second ibm.convection
   (cost now +3 % on V5, ≈ +3 % on V12);
4. the Euler form (coefficient 1 with Euler) is implemented through the same code but not tested.

Cost of a default switch (−1 → the candidate): every backward + `ddtCorr` baseline moves, i.e. the
list of finding 45: G4, G6 (ddtCorr cases), G7 (moving tutorials), G10, G11, V5, V10, V12, V14, V17,
V18. Measured magnitudes: V5 Re 100 D/h 40 C_L amplitude +0.2 % (C_Lmin −1.0323, +1.08 % from
DFG at D/h 40; the suite checks D/h 80), St −1.6e-4; V12 α 0 C_D +0.08 %, C_Lrms +0.3 %, St
−0.1 %; V12 α 2 C_Lrms and C_Drms +21 %, C_D +1.6 % (the near-critical residual oscillation:
the largest shift and the one needing a user decision). Most of the shift is −1 → 1 itself
(V5: 1 and the candidate agree within 7e-5; V12 α 0 within 4e-4), i.e. removing the first-order
Rhie–Chow part of finding 40.

## References

- Bartholomew, P., Denner, F., Abdol-Azis, M.H., Marquis, A., van Wachem, B.G.M. (2018). Unified
  formulation of the momentum-weighted interpolation for collocated variable arrangements.
  J. Comput. Phys. 375, 177–208 (eq. 21, 47–52; doi 10.1016/j.jcp.2018.08.030).
- Choi, S.K. (1999). Note on the use of momentum interpolation method for unsteady flows.
  Numer. Heat Transfer A 36, 545–550 (the old-face-velocity term; as cited by Bartholomew et al.).
- Rhie, C.M., Chow, W.L. (1983). AIAA J. 21, 1525–1532.

## Code (commit b427796)

- `cutCellGeometry::ddtCorr(..., rAUdPtr)`: old-deviation coefficient from rAUd.
- `cutCellGeometry::ddtCorrPressure(rAU, rAUd, p, gradp)`: E in the fluid variables.
- `ibmPimpleFoam`: PIMPLE keys `ddtCorrDiag rAU|positive` (default rAU), `ddtCorrPressure`
  (default no); UEqn.H builds the merged convective diagonal only for `positive`.
- `pimpleDdtFoam` (stock test solver): `ddtCorrLimit ode|odePos`, `ddtCorrE`, `ddtCorrDiagInfo`.
- Defaults unchanged: with both keys off every path is bit-identical to `ddtcorr_stab`.
