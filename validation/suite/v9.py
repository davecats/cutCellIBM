"""V9 AMR: V5 (DFG cylinder in a channel) and V3 (moving cylinders) on meshes of ibmRefineFvMesh
against the same solver on the uniform mesh at the finest level (doc/validationSuite.md §4, §12).
G12 gates the AMR mechanics on coarse meshes; here the question is what AMR costs in accuracy on a
resolved case, and what it saves. The cut cells are the same in both meshes (the refined background
is the uniform mesh there), so the difference is the coarser far field and the adaptation alone.
Refinement rule of all cases: the finest level within one diameter of the body. With the cut cells
and two layers only (first trial, 2026-12-22) the lift amplitude of 2D-2 is 2.6 % low, with D/2 1.0 %,
with D 0.15 %; a static level-2 box over the whole wake does not help.
a) 2D-1 (Re 20, steady), D/h = 80: background D/h 10 refined once (channel level 1, level 3 near the
   cylinder);
b) 2D-2 (Re 100, periodic), D/h = 80: the same mesh with the wake followed by vorticity (level 2),
   adapted every ADAPT steps;
c) the oscillating and the translating cylinder of V3 at 10/168, background 10/21 (three levels),
   adapted every 10 steps.
The extremes and St of 2D-2 are those of a harmonic fit on all three meshes, which equal the extremes of
the history within 2e-5 on the uniform meshes. The largest deviation from the fit is reported on its own: it
shows force jumps after an adaptation (1.8 % of the lift amplitude before a6a86fb, finding 56, 0.05 % since).
The mesh effect of the uniform meshes (D/h 40 -> 80, 84 -> 168 cells) measures each difference: AMR
is accurate enough when it changes the result by less than the last uniform refinement does."""
import re

import numpy as np
from scipy.optimize import minimize_scalar

import common
import geometry
import meshes
import reference_dfg as dfg
import v5
from common import write_dict
from g12 import changes

ID, KIND, TIER = "V9", "case", 2
TITLE = "AMR against the uniform fine mesh: DFG 2D-1 and 2D-2, oscillating and translating cylinder"
STRESSES, RELIES = ["K15"], ["V3", "V5", "G12"]
REGRESSION = (1e-4,)

H, D, NU = v5.H, v5.D, v5.NU
UNIFORM_NP = {40: 8, 80: 32}
PERIOD = 0.33          # of 2D-2, close to the reference 0.3313
STEPS = 250            # per PERIOD: Courant 2.4 at D/h 80
ADAPT, BUFFER = 6, 4   # steps between adaptations (3 cells of the wake level at U_mean), buffer layers
END = 9.0              # from rest; the cycle is periodic within 2e-5 from t 9 on (V5, both meshes)
AMR_NP = 8             # of the periodic adaptive run, balanced (G12 e)
REGIONS = ("channel { type box; min (0.05 -1 -1); max (1.2 1 1); level 1; } "
           "near { type distance; distance 0.1; level 3; } ")
WAKE = "wake { type field; field vorticity; lowerBound 15; upperBound 1e15; level 2; }"   # the walls: 14.6
GAMG = ("{ preconditioner linkedGroup; base { preconditioner GAMG; smoother DICGaussSeidel; "
        "agglomerator algebraicPair; cacheAgglomeration %s; nCellsInCoarsestLevel 10; tolerance 0; relTol 0.01; } }")


def channel(d, Um, Dh, unsteady, adaptive):
    """the V5 channel on a uniform mesh of D/h, or on a background of D/h/8; the inflow is the face
    average of the parabola, so that the flow rate does not depend on the mesh"""
    h = D/Dh
    h0 = 8*h if adaptive else h
    patches = {"inlet": ("patch", ["xmin"]), "outlet": ("patch", ["xmax"]), "walls": ("wall", ["ymin", "ymax"])}
    ncells = meshes.refined(d, (0, 0, 0), (2.2, H, 0), h0, [], patches, thickness=0.01)
    geometry.ibm_properties(d, {"cylinder": {"type": "cylinder", "centre": (0.2, 0.2, 0), "axis": (0, 0, 1),
                                             "radius": D/2, "wallType": "noSlip"}})
    for x in ("transportProperties", "turbulenceProperties"):
        (d / "constant" / x).write_text((v5.CYL / "constant" / x).read_text())
    common.set_keys(d / "constant" / "transportProperties", nu=NU)
    y = meshes.face_centres(d)["inlet"][:, 1]
    Uin = np.zeros((len(y), 3))
    Uin[:, 0] = 4*Um*(y*(H - y) - h0**2/12)/H**2
    meshes.write_fields(d, {
        "U": ("volVectorField", "[0 1 -1 0 0 0 0]", "uniform (0 0 0)",
              {"inlet": "type fixedValue; value %s;" % meshes.vector_list(Uin), "walls": "type noSlip;",
               "outlet": "type zeroGradient;"}),
        "p": ("volScalarField", "[0 2 -2 0 0 0 0]", "uniform 0",
              {"inlet": "type zeroGradient;", "walls": "type zeroGradient;", "outlet": "type fixedValue; value uniform 0;"})})
    schemes = (v5.CYL / "system" / "fvSchemes").read_text()
    if not unsteady:
        if adaptive:
            ncells = meshes.amr(d, REGIONS, 3)
        (d / "system" / "fvSchemes").write_text(schemes)
        write_dict(d / "system" / "fvSolution", "dictionary", "fvSolution", """
solvers { p { solver PCG; preconditioner %s tolerance 1e-12; relTol 0.01; }
          U { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-12; relTol 0.1; } }
SIMPLE { nNonOrthogonalCorrectors 0; consistent yes; residualControl { p 1e-9; U 1e-9; } }
relaxationFactors { equations { U 0.9; } fields { p 1.0; } }
""" % (GAMG % "true"))
        geometry.control_dict(d, "ibmSimpleFoam", endTime=40000, deltaT=1)
        return ncells
    (d / "system" / "fvSchemes").write_text(schemes.replace("default steadyState;", "default backward;"))
    transient(d, 1e-7, 1e-8, adaptive)
    dt = PERIOD/STEPS
    n = int(np.ceil(END/dt))
    geometry.control_dict(d, "ibmPimpleFoam", endTime=repr(n*dt), deltaT=repr(dt), writeInterval=n,
                          extra="functions { vorticity { type vorticity; libs (fieldFunctionObjects); "
                                "executeControl timeStep; writeControl writeTime; } }" if adaptive else "")
    if adaptive:
        dynamic_mesh(d, 3, ADAPT, REGIONS + WAKE, BUFFER, balance=True)
    return ncells


def transient(d, tol_p, tol_U, changing):
    """changing: a matrix that changes with the mesh or the body, its agglomeration not kept"""
    write_dict(d / "system" / "fvSolution", "dictionary", "fvSolution", """
solvers { p { solver PCG; preconditioner %s tolerance %g; relTol 0.01; }
          pFinal { $p; relTol 0; }
          U { solver PBiCGStab; preconditioner { preconditioner linkedGroup; base DILU; } tolerance %g; relTol 0; }
          UFinal { $U; } }
PIMPLE { momentumPredictor yes; nOuterCorrectors 3; nCorrectors 1; nNonOrthogonalCorrectors 0;
         consistent yes; ddtCorr yes; pRefCell 0; pRefValue 0; }
""" % (GAMG % ("false" if changing else "true"), tol_p, tol_U))


def dynamic_mesh(d, max_level, interval, regions="", buffer=2, balance=False):
    write_dict(d / "constant" / "dynamicMeshDict", "dictionary", "dynamicMeshDict",
               "dynamicFvMesh ibmRefineFvMesh;\nibmRefineFvMeshCoeffs\n{\n    maxLevel %d;\n    nCutCellLayers 2;\n"
               "    refineInterval %d;\n    maxCells 1000000;\n    unrefine true;\n    nBufferLayers %d;\n"
               "    enableBalancing %s;\n    regions { %s }\n}\n"
               % (max_level, interval, buffer, "true" if balance else "false", regions))


def solve(d, app, np_):
    if np_ > 1:
        write_dict(d / "system" / "decomposeParDict", "dictionary", "decomposeParDict",
                   "numberOfSubdomains %d;\nmethod scotch;\n%s" % (np_, common.LINK_CONSTRAINT))
        common.link_zone(d)
        common.sh("decomposePar", d, "log.decomposePar")
    common.sh(app, d, "log." + app, np_=np_)


def harmonics(t, cd, cl, window=2.0, n=6):
    """2D-2 quantities of the least-squares fit of n harmonics to the last `window` time units (the
    frequency from C_L), and the residual of C_L (r.m.s., largest) in units of its amplitude"""
    s = t > t[-1] - window
    x = t[s] - t[-1]
    basis = lambda f, x: np.column_stack([np.ones_like(x)] + [g(2*np.pi*f*k*x) for k in range(1, n + 1)
                                                              for g in (np.cos, np.sin)])
    fit = lambda f, y: np.linalg.lstsq(basis(f, x), y, rcond=None)[0]
    misfit = lambda f: float(np.sum((basis(f, x) @ fit(f, cl[s]) - cl[s])**2))
    fs = np.linspace(0.8/PERIOD, 1.2/PERIOD, 241)
    f0, df = fs[np.argmin([misfit(f) for f in fs])], fs[1] - fs[0]
    f = float(minimize_scalar(misfit, bounds=(f0 - df, f0 + df), method="bounded", options={"xatol": 1e-9}).x)
    cycle = basis(f, np.linspace(-1/f, 0, 4001))
    CD, CL = cycle @ fit(f, cd[s]), cycle @ fit(f, cl[s])
    e = np.abs(cl[s] - basis(f, x) @ fit(f, cl[s]))/(0.5*(CL.max() - CL.min()))
    return {"St": f*D, "C_Dmax": float(CD.max()), "C_Dmin": float(CD.min()), "C_Lmax": float(CL.max()),
            "C_Lmin": float(CL.min()), "residual_rms": float(np.sqrt(np.mean(e**2))), "residual_max": float(e.max())}


def cost(d, app):
    """core-hours of the solver"""
    log = (d / ("log." + app)).read_text()
    T = common.last_match(log, r"ExecutionTime = ([\d.]+)", cast=float)
    n = common.last_match(log, r"nProcs : (\d+)", cast=int)
    return T*n/3600


def cells(d, ncells, app):
    """number of cells after the last change of the mesh ("refined from", "unrefined from")"""
    m = re.findall(r"refined from \d+ to (\d+)", (d / ("log." + app)).read_text())
    return int(m[-1]) if m else ncells


def steady(ctx, name, Dh, adaptive):
    d = ctx.root / ("re20_" + name)
    n = channel(d, 0.3, Dh, False, adaptive)
    np_ = 1 if adaptive else UNIFORM_NP[Dh]
    solve(d, "ibmSimpleFoam", np_)
    if np_ > 1:
        common.sh("reconstructPar -latestTime", d, "log.reconstructPar")
    common.sh("ibmSetGeometry", d, "log.ibmSetGeometry")
    if adaptive:             # channel() wrote the centres of the background mesh
        common.sh("postProcess -func writeCellCentres -time 0", d, "log.writeCellCentres.adapted")
    return {"cells": n, "core_h": cost(d, "ibmSimpleFoam"), **v5.steady_quantities(d, D/Dh, 0.01)}


def periodic(ctx, name, Dh, adaptive):
    d = ctx.root / ("re100_" + name)
    n = channel(d, 1.5, Dh, True, adaptive)
    solve(d, "ibmPimpleFoam", AMR_NP if adaptive else UNIFORM_NP[Dh])
    t, F = meshes.force_history(d, 0.01)
    return {"cells": cells(d, n, "ibmPimpleFoam"), "core_h": cost(d, "ibmPimpleFoam"),
            **harmonics(t, 2*F[:, 0]/D, 2*F[:, 1]/D)}


def moving(ctx, src, n, adaptive):
    """V3 tutorial with 10/n at the body: uniform, or a background of n/8 cells"""
    d = common.copy_case(common.TUTORIALS / src, ctx.root / ("%s_%s%d" % (src, "amr" if adaptive else "uniform", n)))
    nb = n//8 if adaptive else n
    common.set_keys(d / "system" / "blockMeshDict", nx=nb, ny=nb)
    transient(d, 1e-9, 1e-10, True)
    common.set_keys(d / "system" / "controlDict", writeInterval=1000)
    if adaptive:
        dynamic_mesh(d, 3, 10, "near { type distance; distance 2; level 3; } ")    # the radius is 1
    common.sh("blockMesh", d, "log.blockMesh")
    common.sh("ibmPimpleFoam", d, "log.ibmPimpleFoam")
    t, F = meshes.force_history(d, 10/nb)
    return {"t": t, "F": F[:, 0], "cells": cells(d, nb*nb, "ibmPimpleFoam"), "core_h": cost(d, "ibmPimpleFoam"),
            "changes": changes(d / "log.ibmPimpleFoam")[1:] if adaptive else (0, 0)}


def run(ctx, res):
    fine, coarse = 80, 40
    jobs = {}
    for f, tag in ((steady, "re20"), (periodic, "re100")):
        jobs[tag, "uniform_coarse"] = (f, "uniform_Dh%d" % coarse, coarse, False)
        jobs[tag, "uniform"] = (f, "uniform_Dh%d" % fine, fine, False)
        jobs[tag, "amr"] = (f, "amr_Dh%d" % fine, fine, True)
    for src, tag in (("oscillatingCylinder", "osc"), ("galileanTranslating", "gal")):
        jobs[tag, "uniform_coarse"] = (moving, src, 84, False)
        jobs[tag, "uniform"] = (moving, src, 168, False)
        jobs[tag, "amr"] = (moving, src, 168, True)
    keys = list(jobs)
    out = dict(zip(keys, common.pmap(lambda k: jobs[k][0](ctx, *jobs[k][1:]), keys, max(1, ctx.jobs//8))))

    metrics = {}
    for tag, what, qs in (("re20", "2D-1", ("C_D", "C_L", "dp", "L_a")),
                          ("re100", "2D-2", ("St", "C_Dmax", "C_Dmin", "C_Lmax", "C_Lmin"))):
        c, u, a = (out[tag, k] for k in ("uniform_coarse", "uniform", "amr"))
        res.data[tag] = {"uniform_coarse": c, "uniform": u, "amr": a}
        metrics.update({"%s_%s_%s" % (tag, k, q): r[q] for k, r in (("uniform", u), ("amr", a)) for q in qs})
        ref = dict(dfg.BENCH1, L_a=None) if tag == "re20" else dfg.bench2_summary()[6]
        for q in qs:
            res.le("%s %s: |AMR - uniform| / |uniform D/h 80 - uniform D/h 40|" % (what, q),
                   abs(a[q] - u[q])/abs(u[q] - c[q]), 1.0,
                   "uniform %.6g %.6g, AMR %.6g (%+.3g %%)%s" % (c[q], u[q], a[q], 100*(a[q]/u[q] - 1),
                   "; reference %.6g" % ref[q] if ref.get(q) else ""))
        saved(res, what, u, a)
    res.report("2D-2: largest deviation of C_L from its harmonic fit / amplitude, AMR (force jumps)", a["residual_max"],
               note="r.m.s. %.2g; uniform mesh %.2g, %.2g" % (a["residual_rms"], u["residual_max"], u["residual_rms"]))
    for tag, what in (("osc", "oscillating cylinder"), ("gal", "translating cylinder")):
        c, u, a = (out[tag, k] for k in ("uniform_coarse", "uniform", "amr"))
        assert np.allclose(u["t"], a["t"]) and np.allclose(u["t"], c["t"]), "different steps"
        s = u["t"] > 1.0       # after the impulsive start
        rms = lambda x: float(np.sqrt(np.mean((x["F"][s] - u["F"][s])**2)/np.mean(u["F"][s]**2)))
        ra, rc = rms(a), rms(c)
        res.data[tag] = {k: {q: v for q, v in r.items() if q not in ("t", "F")}
                         for k, r in (("uniform_coarse", c), ("uniform", u), ("amr", a))}
        metrics["%s_amr" % tag], metrics["%s_mesh" % tag] = ra, rc
        res.le("%s: rms(F_x) difference AMR - uniform / the same of the uniform 84 mesh" % what, ra/rc, 1.0,
               "%.3g and %.3g of rms F_x; %d refinements, %d coarsenings" % (ra, rc, *a["changes"]))
        saved(res, what, u, a)
    res.data["metrics"] = metrics


def saved(res, what, u, a):
    res.report("%s: core-hours AMR / uniform" % what, a["core_h"]/u["core_h"],
               note="%.3g against %.3g core-h, %d against %d cells" % (a["core_h"], u["core_h"], a["cells"], u["cells"]))
