"""V12 ROT: cylinder rotating in a uniform stream, Re = 200, alpha = a omega/U (Mittal & Kumar
2003; reference_rotatingCylinder.py; doc/validationSuite.md §10). D = 1, U = 1, nu = 1/200, square
domain of half width 102.4 (their L = 100 D), inflow U, outflow p = 0, slip sides. Background
h0 = 3.2 with 7 (D/h = 40) or 8 (D/h = 80) nested levels. The rotation is a tangential wall
velocity of an invariant geometry (motion none, angularVelocity 2 alpha).
The wake sheds for alpha < 1.91: ibmPimpleFoam from rest, statistics over the whole cycles in the last
50 time units. Above it the flow is steady: ibmSimpleFoam (C2, invariant), at D/h = 40, 80, 160.
Tier 1: alpha = 0, 1 (D/h 40, 80), 2 (steady). Tier 2 (--tier2): alpha = 0.5 (to D/h 80), 1, 1.5,
1.9 (to D/h 160), 2 as a transient (it must not shed), and 2.5, 3, 4 (steady). Torque C_M =
M/(U^2 a^2) (positive against the rotation; postProcessing/ibmForces moments.dat, C1).
References: figure 11 (digitised) and the body-fitted solution of the same problem
(suite/bodyfitted.py rot), to which the tier-2 rates are judged.
Cost (2026-12-22, doc/hpcBudgetPlan.md section 7): Courant 4 instead of 0.5, one pressure corrector in
each of the 3 outer ones, GAMG with algebraicPair agglomeration, p 1e-7 and U 1e-8 change the judged
D/h 80 values by <= 0.06 %; alpha = 2 steady instead of 150 time units."""
import re

import numpy as np

import common
import geometry
import meshes
import reference_rotatingCylinder as rot
from common import write_dict

ID, KIND, TIER = "V12", "case", 1
TITLE = "ROT: rotating cylinder in a stream, Re 200 (Mittal & Kumar 2003)"
STRESSES, RELIES = ["K3", "K7", "K8"], ["V2", "V5"]
RTOL = 1e-4


def load_atol(b):
    """absolute tolerance of the force and moment coefficients: RTOL times the load scale of their
    run, max |C_D|, |C_L|, |C_M| of the baseline (like G7). The alpha = 0 mean C_L and C_M are zero
    by symmetry; a relative tolerance on them measures round-off. St keeps the relative tolerance."""
    scale = {}
    for k, v in b.items():
        if v is not None and k.endswith(("_C_L", "_C_D", "_C_M")):
            run = k[:k.index("_C_")]
            scale[run] = max(scale.get(run, 0.0), abs(v))
    return {k: RTOL*scale.get(k[:k.index("_C_")], 0.0) for k in b if "_C_" in k}


REGRESSION = (RTOL, None, load_atol)

L, H0, NU = 102.4, 3.2, 1/200.0
CENTRE = (0.0123, 0.0071, 0.0)   # off the mesh lines
END, WINDOW = 150.0, 50.0
END_LONG = {1.9: 300.0}          # at the threshold the start-up oscillation decays slowly
COURANT = 4.0
SHEDDING = 1.9   # alpha below which the wake sheds (Mittal & Kumar 2003): St defined
NP = 8
GAMG = ("{ preconditioner linkedGroup; base { preconditioner GAMG; smoother DICGaussSeidel; "
        "agglomerator algebraicPair; nCellsInCoarsestLevel 10; tolerance 0; relTol 0.01; } }")
CYL = common.TUTORIALS / "cylinderRe1"


def ranks(levels):
    return {7: NP, 8: 2*NP, 9: 4*NP}[levels]


def setup(d, alpha, levels, steady=False):
    boxes = meshes.nested_boxes((-0.8, -0.8, 0), (3.0, 0.8, 0), H0, levels, (-L, -L, 0), (L, L, 0), wake=2.0)
    patches = {"inlet": ("patch", ["xmin"]), "outlet": ("patch", ["xmax"]), "sides": ("patch", ["ymin", "ymax"])}
    ncells = meshes.refined(d, (-L, -L, 0), (L, L, 0), H0, boxes, patches, thickness=0.1)
    geometry.ibm_properties(d, {"cylinder": {"type": "cylinder", "centre": CENTRE, "axis": (0, 0, 1), "radius": 0.5,
                                             "wallType": "noSlip",
                                             "motion": {"type": "none", "angularVelocity": (0, 0, 2.0*alpha),
                                                        "centreOfRotation": CENTRE, "invariant": steady}}})
    for x in ("transportProperties", "turbulenceProperties"):
        (d / "constant" / x).write_text((CYL / "constant" / x).read_text())
    common.set_keys(d / "constant" / "transportProperties", nu=NU)
    meshes.write_fields(d, {
        "U": ("volVectorField", "[0 1 -1 0 0 0 0]", "uniform (1 0 0)",
              {"inlet": "type fixedValue; value uniform (1 0 0);", "outlet": "type zeroGradient;", "sides": "type slip;"}),
        "p": ("volScalarField", "[0 2 -2 0 0 0 0]", "uniform 0",
              {"inlet": "type zeroGradient;", "outlet": "type fixedValue; value uniform 0;", "sides": "type slip;"})})
    t = (CYL / "system" / "fvSchemes").read_text()
    h = H0/2**levels
    if steady:
        (d / "system" / "fvSchemes").write_text(t)
        write_dict(d / "system" / "fvSolution", "dictionary", "fvSolution", """
solvers { p { solver PCG; preconditioner %s tolerance 1e-12; relTol 0.01; }
          U { solver PBiCGStab; preconditioner { preconditioner linkedGroup; base DILU; } tolerance 1e-12; relTol 0.1; } }
SIMPLE { nNonOrthogonalCorrectors 0; consistent yes; residualControl { p 1e-9; U 1e-10; } }
relaxationFactors { equations { U 0.9; } fields { p 1.0; } }
""" % GAMG)
        geometry.control_dict(d, "ibmSimpleFoam", endTime=40000, deltaT=1)
    else:
        (d / "system" / "fvSchemes").write_text(t.replace("default steadyState;", "default backward;"))
        write_dict(d / "system" / "fvSolution", "dictionary", "fvSolution", """
solvers { p { solver PCG; preconditioner %s tolerance 1e-7; relTol 0.01; }
          pFinal { $p; relTol 0; }
          U { solver PBiCGStab; preconditioner { preconditioner linkedGroup; base DILU; } tolerance 1e-8; relTol 0; }
          UFinal { $U; } }
PIMPLE { momentumPredictor yes; nOuterCorrectors 3; nCorrectors 1; nNonOrthogonalCorrectors 0;
         consistent yes; ddtCorr yes; }
""" % GAMG)
        # 3 outer correctors: one PISO pass per step (convection with the old flux) is first order in
        # time: DFG 2D-2, D/h = 40, C_L amplitude +12.8 %, +6.7 % at dt/2, +0.8 % with 3 (doc §12); 2
        # move C_L and its r.m.s. by 0.2 %, a second pressure corrector nothing (alpha = 1, D/h = 40)
        end = END_LONG.get(alpha, END)
        dt = COURANT*h/(1.5 + alpha)          # |u| <= 1.5 + alpha
        geometry.control_dict(d, "ibmPimpleFoam", endTime=end, deltaT=repr(float(dt)),
                              writeInterval=int(round(end/dt)))
    write_dict(d / "system" / "decomposeParDict", "dictionary", "decomposeParDict",
               "numberOfSubdomains %d;\nmethod scotch;\n%s" % (ranks(levels), common.LINK_CONSTRAINT))
    return ncells, h


def one(ctx, alpha, levels, steady):
    d = ctx.root / ("alpha%g_Dh%d%s" % (alpha, round(2**levels/H0), "_transient" if alpha >= 2 and not steady else ""))
    if not (common.REUSE and (d / "system").exists()):
        ncells, h = setup(d, alpha, levels, steady)
    else:
        ncells, h = None, H0/2**levels
    app = "ibmSimpleFoam" if steady else "ibmPimpleFoam"
    common.link_zone(d)      # the cylinder rotates in place: the links do not change
    common.sh("decomposePar", d, "log.decomposePar")
    common.sh(app, d, "log." + app, np_=ranks(levels))
    t, F = meshes.force_history(d, 0.1)
    tm, M = meshes.moment_history(d, 0.1)
    assert np.array_equal(t, tm), "forces.dat and moments.dat times differ"
    CL, CD, CM = 2*F[:, 1], 2*F[:, 0], -M[:, 2]/0.5**2
    r = {"alpha": alpha, "Dh": round(1/h), "cells": ncells, "steady": steady}
    if steady:
        converged = "SIMPLE solution converged" in (d / "log.ibmSimpleFoam").read_text()
        return {**r, "C_L": float(CL[-1]), "C_D": float(CD[-1]), "C_M": float(CM[-1]), "iterations": int(t[-1]),
                "converged": converged}
    st = meshes.periodic_statistics(t, CL, CD, WINDOW, CM)
    # stationary: the statistics of the window before against those of the last one
    n = t <= t[-1] - WINDOW
    before = meshes.periodic_statistics(t[n], CL[n], CD[n], WINDOW)
    return {**r, "St": st.pop("f"), **st, "C_Lrms_before": before["C_Lrms"], "C_L_before": before["C_L"]}


def tolerance(R):
    return max(0.02*abs(R), 0.02)


def run(ctx, res):
    lv = (7,) if ctx.quick else (7, 8)
    lvs = lv if ctx.quick else (7, 8, 9)
    jobs = [(a, x, False) for a in (0, 1) for x in lv] + [(2, x, True) for x in lvs]
    if ctx.tier2:
        jobs += [(0.5, x, False) for x in lv] + [(a, x, False) for a in (1.5, 1.9) for x in lvs]
        jobs += [(a, x, True) for a in (2.5, 3, 4) for x in lvs]
        if not ctx.quick:
            jobs += [(1, 9, False), (2, 8, False)]
    jobs.sort(key=lambda j: (j[2], -j[1], -j[0]))      # longest first
    rows = common.pmap(lambda j: one(ctx, *j), jobs, max(1, ctx.jobs // (2*NP)))
    res.data["rows"] = rows
    res.data["metrics"] = {
        "a%g_Dh%d%s_%s" % (r["alpha"], r["Dh"], "_transient" if r["alpha"] >= 2 and not r["steady"] else "", q): r[q]
        for r in rows for q in ("C_L", "C_D", "C_Lrms", "St", "C_M") if r.get(q) is not None and np.isfinite(r[q])
        and (q not in ("St", "C_Lrms") or r["alpha"] < SHEDDING)}   # no St, no r.m.s. without lasting shedding
    bf = rot.bodyFitted()
    for a in sorted({r["alpha"] for r in rows}):
        s = sorted([r for r in rows if r["alpha"] == a and r["steady"] == (a >= 2)], key=lambda r: r["Dh"])
        judge(res, a, s, bf[a])
    st = [r for r in rows if r["steady"]]
    res.le("steady runs (alpha >= 2) not converged", sum(not r["converged"] for r in st), 0,
           "iterations " + " ".join("%d" % r["iterations"] for r in st))
    for r in rows:
        if r["alpha"] == 2 and not r["steady"]:
            res.absolute("alpha 2: C_Lrms of the transient, D/h = %d (no shedding above 1.91)" % r["Dh"], r["C_Lrms"],
                         0.0, 0.01)


def judge(res, a, s, B):
    """the runs s of one alpha (coarse to fine), judged at the finest: tier 1 against figure 11 (the lift
    of alpha 1 and the torque against the body-fitted solution B, finding 7), tier 2 against B"""
    ref = rot.figure11()
    i = int(np.argmin(np.abs(ref["alpha"] - a)))
    g = s[-1]
    seq = lambda q: " ".join("%.4g" % r[q] for r in s)
    at = "alpha %g: %%s, D/h = %d" % (a, g["Dh"])
    for q in ("C_L", "C_D"):
        # figure 11 is digitised; its lift at alpha 1 (-2.265) is 10 % off the body-fitted solution of the
        # same problem (-2.488, mesh-converged), to which the IBM converges (finding 7, D3)
        if a in (0, 2) or (a == 1 and q == "C_D"):
            res.absolute(at % ("mean " + q), g[q], ref[q][i], tolerance(ref[q][i]), seq(q))
        else:
            res.report(at % ("mean " + q) + ", against figure 11 (digitised)", g[q], ref=ref[q][i], note=seq(q))
            res.absolute(at % ("mean " + q) + ", against body-fitted", g[q], B[q], tolerance(B[q]), seq(q))
    shed = ("C_Lrms", "St") if a < 2 else ()
    for q in ("C_L", "C_D") + shed:
        res.report(at % q + ", vs body-fitted (rel.; abs. where |ref| < 0.01)",
                   g[q]/B[q] - 1 if abs(B[q]) > 0.01 else g[q] - B[q], note=seq(q))
    if shed:
        for q in ("C_Lrms", "C_Drms"):
            # tier 2: against the body-fitted solution as the means. alpha = 1.9 (REPORT, with St): at the
            # threshold the start-up oscillation dies out on the finest meshes, body-fitted (r.m.s. 0.002
            # after 300 time units) and immersed (0.015); it lasts at D/h = 40
            R, what = (ref[q][i], "") if a in (0, 1) else (B[q], ", against body-fitted")
            if a in END_LONG:
                res.report(at % q + what, g[q], R, seq(q))
            else:
                res.absolute(at % q + what, g[q], R, max(0.05*abs(R), 0.01), seq(q))
        R, what = ((rot.TEXT["alpha=0"]["St"] if a == 0 else ref["St"][i]), "") if a in (0, 1) else (B["St"], ", against body-fitted")
        if a in END_LONG:
            res.report(at % "St" + what, g["St"], R, seq("St"))
        else:
            res.rel(at % "St" + what, g["St"], R, 0.01, seq("St"))
        res.report(at % "C_Lrms" + ": change from the window before", g["C_Lrms"]/g["C_Lrms_before"] - 1)
    elif len(s) >= 3:
        for q in ("C_L", "C_M"):
            Ce, p = common.richardson([1/r["Dh"] for r in s], [r[q] for r in s])
            res.report("alpha %g: observed order of %s (D/h = 40, 80, 160)" % (a, q), p,
                       note="extrapolated %.5g, body-fitted %.5g" % (Ce, B[q]))
    # torque: body-fitted (OpenFOAM forces, full stress) mesh-converged to 4 digits; figure 11
    # gives it only as (C_P - C_D)/alpha, uncertain by ~0.03/alpha
    R = B["C_M"]
    res.absolute(at % "mean C_M" + ", against body-fitted", g["C_M"], R, max(0.02*abs(R), 0.005), seq("C_M"))
    if a >= 0.5:
        res.report(at % "mean C_M" + ", against figure 11 ((C_P - C_D)/alpha)", g["C_M"], ref=ref["C_M"][i], note=seq("C_M"))
