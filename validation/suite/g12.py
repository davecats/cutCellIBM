"""G12 adaptive mesh refinement (ibmRefineFvMesh, doc/amr.md; doc/amrTier2Plan.md §2; user 2026-12-20:
a strict gate before tier 2 uses AMR). 2-D, the current defaults (backward with ddtCorr in the
transients):
a) a mesh refined once at the first step (refineInterval 0; distance and box regions) leaves no
   trace: the adaptive run equals its state after the first step continued as a static run on the
   written mesh (steady cylinderRe1, transient cylinderRe1_pimple);
b) the adaptive wake of the Re 100 cylinder (tutorials/amr/cylinderRe100, vorticity region) against
   the same rules as a fixed mesh; the force change at adaptation steps against ordinary steps;
c) free stream around a translating body (G4) through refinement and coarsening; and with boxes
   refined across the cyclic patches (finding 55: the first refinement at a cyclic patch crashed);
d) the oscillating cylinder against the uniform mesh at the finest level;
e) serial against 4 ranks with load balancing (b, first 30 steps, solvers to round-off); and d) on 4
   ranks through refinement and coarsening, without load balancing, which would hide it (finding 56:
   coarsening left old neighbour values of U on the processor patches, force jumps up to 2 % in V9);
f) d) restarted at t 5 against the continuous run;
g) a) with IDDES: the wall distance and the filter width after the refinement against those the
   static run computes afresh;
h) a free cylinder (Re 20, external force, zero net flux; tutorials/galileanTranslating) with the band
   following it against the uniform mesh at the finest level: its velocity, the momentum the
   adaptation steps take from it (finding 54), and a restart right after an adaptation.
Tolerances of b) and d) set with the user from the first runs (2026-12-20): the adaptive and the
fixed mesh differ by a mesh effect (St 0.63 %, C_D 0.32 %, C_L amplitude 0.99 %, d) 0.63 %)."""
import re
import shutil

import numpy as np

import common
import g10
import g11
import meshes
from common import write_dict
from v6g import free_lines
from foamio import latest_time, read_field

ID, KIND, TIER = "G12", "gate", 0
TITLE = "adaptive mesh refinement: refined once, adaptive wake, moving body, decomposition, restart"
STRESSES, RELIES = ["K15", "K9", "K12"], ["G4", "G8", "G10", "G11"]
REGRESSION = (1e-6,)   # b), d) and h) only; the other checks compare runs among themselves

TUT = common.TUTORIALS
TOL_SAME = 1e-10       # a), c), g): the same computation
TOL_PAR = 1e-8         # e), as G8
TOL_RESTART = 1e-9     # f), as G10
TOL_B = {"St": 0.01, "C_D": 0.005, "C_Lamp": 0.03, "kick": 5.0}
TOL_D = 0.01
TOL_H = {"V": 0.01, "taken": 0.005}   # user, 2026-12-21, from the first run (0.26 %, 0.20 %)
H_FORCE, H_NU, H_END, H_RESTART = 0.75, 0.05, 20.0, 10.0   # force per unit depth; Re = V D/nu ~ 20
WAKE_END, WINDOW = 100.0, 40.0


def amr(d, max_level, interval, regions="", balance=False):
    write_dict(d / "constant" / "dynamicMeshDict", "dictionary", "dynamicMeshDict",
               "dynamicFvMesh ibmRefineFvMesh;\nibmRefineFvMeshCoeffs\n{\n"
               "    maxLevel %d;\n    nCutCellLayers 2;\n    refineInterval %d;\n    maxCells 1000000;\n"
               "    unrefine true;\n    nBufferLayers 2;\n    enableBalancing %s;\n    regions { %s }\n}\n"
               % (max_level, interval, "true" if balance else "false", regions))


def controls(d, **keys):
    """ascii at full precision: the comparisons read the written fields"""
    common.set_keys(d / "system" / "controlDict", startFrom="latestTime", writeFormat="ascii",
                    writePrecision=17, **keys)


def solve(d, app, np_=1):
    common.sh("blockMesh", d, "log.blockMesh")
    if np_ > 1:
        common.sh("decomposePar", d, "log.decomposePar")
    common.sh(app, d, "log." + app, np_=np_)
    return d


def rel(a, b):
    a, b = np.asarray(a), np.asarray(b)
    return float(np.abs(a - b).max()/max(np.abs(b).max(), 1e-300))


def fields_rel(a, b, t, names):
    return {f: rel(read_field(a / t / f)[0], read_field(b / t / f)[0]) for f in names}


def changes(log):
    """the times of the steps that changed the mesh, and the numbers of refinements, coarsenings"""
    blocks = re.split(r"\nTime = ", log.read_text())[1:]
    t = [float(b.split()[0]) for b in blocks if "refined from" in b]
    return t, sum(b.count("    refined from") for b in blocks), sum(b.count("unrefined from") for b in blocks)


# ------------------------------------------------------------------- a), g): refined once
# cylinder R 1 at (5, 5) in the periodic 10 x 10 box, flow along x: background 21^2 (h 0.48),
# the wall at level 2, a distance band and the wake box at level 1
ONCE = ("near { type distance; distance 0.5; level 1; } "
        "wake { type box; min (5 4 -1); max (8 6 1); level 1; }")


def steady_once(d):
    common.copy_case(TUT / "cylinderRe1", d)
    common.set_keys(d / "system" / "blockMeshDict", nx=21, ny=21)
    amr(d, 2, 0, ONCE)
    return d, "ibmSimpleFoam", 1, 200


def pimple_once(d, iddes=False):
    common.copy_case(TUT / "cylinderRe1_pimple", d)
    common.set_keys(d / "system" / "blockMeshDict", nx=21, ny=21)
    if iddes:
        g10.setup(d)   # SA set-up of the periodic tutorials (nu 0.01, wallDist ibmLevelSet)
        g11.model(d, "ibmSpalartAllmarasIDDES")
    common.set_time_scheme(d, "backward", ddt_corr=True)
    common.set_keys(d / "system" / "fvSolution", nOuterCorrectors=3)
    amr(d, 2, 0, ONCE)
    return d, "ibmPimpleFoam", 0.05, 20


def once(ctx, name, make, names):
    """the run refined at its first step, continued to n steps, against its state after the first
    step continued as a static run (no dynamicMeshDict) on the written mesh"""
    root = ctx.root / name
    out = {}
    for tag, steps in (("first", 1), ("amr", None)):
        d, app, dt, n = make(root / tag)
        k = steps or n
        controls(d, deltaT=dt, endTime=k*dt, writeControl="timeStep", writeInterval=k, purgeWrite=0)
        out[tag] = solve(d, app)
    first, full = out["first"], out["amr"]
    t1, tn = latest_time(str(first)), latest_time(str(full))
    s = root / "static"
    if not (s / "system").exists():
        for x in ("constant", "system"):
            shutil.copytree(first / x, s / x, ignore=shutil.ignore_patterns("polyMesh", "dynamicMeshDict"))
        shutil.copytree(first / t1, s / t1, ignore=shutil.ignore_patterns("polyMesh"))
        shutil.copytree(first / t1 / "polyMesh", s / "constant" / "polyMesh")
        controls(s, endTime=n*dt, writeInterval=n)
    common.sh(app, s, "log." + app)
    return fields_rel(full, s, tn, names), changes(full / ("log." + app))[1]


# ------------------------------------------------------------------- b), e): the Re 100 cylinder
# tutorials/amr/cylinderRe100 one level coarser (cut cells D/16, wake D/8): the comparison, not
# the resolution, is the point
NEAR = "near { type distance; distance %g; level 2; }"
VORT = "wake { type field; field vorticity; lowerBound 0.5; upperBound 1e15; level 2; }"


def cylinder100(d, adaptive, steps=None, tight=False, balance=False):
    common.copy_case(TUT / "amr" / "cylinderRe100", d)
    if adaptive:
        amr(d, 3, 5 if steps else 10, NEAR % 0.5 + " " + VORT, balance)
    else:   # the same rules, the wake level everywhere, built once
        amr(d, 3, 0, NEAR % 100)
    end = steps*0.01 if steps else WAKE_END
    controls(d, endTime=end, writeControl="runTime", writeInterval=end)
    if tight:   # solvers to round-off: the decomposition must not show
        f = d / "system" / "fvSolution"
        t, n1 = re.subn(r"tolerance\s+1e-8;\s*relTol\s+0\.01;", "tolerance 1e-13; relTol 0;", f.read_text())
        t, n2 = re.subn(r"tolerance\s+1e-9;", "tolerance 1e-14;", t)
        assert n1 == n2 == 1 or "tolerance 1e-13;" in t, f   # (--reuse: already set)
        f.write_text(t)
    return d


def coefficients(d):
    t, F = meshes.force_history(d, 0.5)   # depth 0.5, D = U = 1
    return t, 2*F[:, 0], 2*F[:, 1]


def wake(ctx):
    a, f = common.pmap(lambda j: solve(cylinder100(ctx.root / "b" / j[0], j[1]), "ibmPimpleFoam"),
                       [("adaptive", True), ("fixed", False)], 2)
    st = {}
    for k, d in (("adaptive", a), ("fixed", f)):
        t, cd, cl = coefficients(d)
        s = meshes.periodic_statistics(t, cl, cd, WINDOW)
        st[k] = {"St": s["f"], "C_D": s["C_D"], "C_Lamp": np.sqrt(2)*s["C_Lrms"]}
    t, cd, _ = coefficients(a)
    tc = set(np.round(changes(a / "log.ibmPimpleFoam")[0], 6))
    w = t >= WAKE_END - WINDOW
    dcd = np.abs(np.diff(cd))[w[1:]]
    at = np.array([round(x, 6) in tc for x in t[1:][w[1:]]])
    st["kick"] = float(np.median(dcd[at])/np.median(dcd[~at]))
    return st


def decomposition(ctx):
    s = solve(cylinder100(ctx.root / "e" / "serial", True, 30, tight=True), "ibmPimpleFoam")
    p = cylinder100(ctx.root / "e" / "np4", True, 30, tight=True, balance=True)
    write_dict(p / "system" / "decomposeParDict", "dictionary", "decomposeParDict",
               "numberOfSubdomains 4;\nmethod simple;\ncoeffs { n (4 1 1); }\n")
    solve(p, "ibmPimpleFoam", 4)
    ts, Fs = meshes.force_history(s, 1.0)
    tp, Fp = meshes.force_history(p, 1.0)
    assert np.allclose(ts, tp), "different steps"
    log = (p / "log.ibmPimpleFoam").read_text()
    return {"F": float(np.max(np.linalg.norm(Fp - Fs, axis=1)/np.linalg.norm(Fs, axis=1))),
            "redistributions": log.count("load balance: redistributed"),
            "cells": [int(re.findall(r"refined from \d+ to (\d+)", (d / "log.ibmPimpleFoam").read_text())[-1])
                      for d in (s, p)]}


def coarsening(ctx):
    def case(name, np_):
        d = common.copy_case(TUT / "oscillatingCylinder", ctx.root / "e" / name)
        common.set_keys(d / "system" / "blockMeshDict", nx=21, ny=21)
        amr(d, 2, 10)
        controls(d, endTime=2.0, writeInterval=2.0)
        write_dict(d / "system" / "decomposeParDict", "dictionary", "decomposeParDict",
                   "numberOfSubdomains 4;\nmethod simple;\ncoeffs { n (2 2 1); }\n")
        return solve(d, "ibmPimpleFoam", np_)
    s, p = common.pmap(lambda j: case(*j), [("coarsen_serial", 1), ("coarsen_np4", 4)], 2)
    (ts, Fs), (tp, Fp) = (meshes.force_history(d, 10/21) for d in (s, p))
    assert np.allclose(ts, tp), "different steps"
    return {"F": rel(Fp[:, :2], Fs[:, :2]), "coarsenings": changes(p / "log.ibmPimpleFoam")[2],
            "continuity": max(float(x) for x in re.findall(r"sum local = ([\d.e+-]+)",
                                                           (p / "log.ibmPimpleFoam").read_text()))}


# ------------------------------------------------------------------- c), d), f): moving bodies
CYCLIC = ("sx { type box; min (-1 4 -1); max (11 6 1); level 1; } "
          "sy { type box; min (4 -1 -1); max (6 11 1); level 2; }")   # across both cyclic pairs


def free_stream(ctx, name="c", regions=""):
    d = common.copy_case(TUT / "freeStreamTranslating", ctx.root / name)
    common.set_keys(d / "system" / "blockMeshDict", nx=21, ny=21)
    amr(d, 2, 5, regions)
    controls(d, endTime=2.5, writeInterval=0.125)
    solve(d, "ibmPimpleFoam")
    worst = 0.0
    for t in (x.name for x in d.iterdir() if x.is_dir() and x.name.replace(".", "").isdigit() and x.name != "0"):
        U = read_field(d / t / "U")[0]
        fl = read_field(d / t / "ibmAlpha")[0] > 0
        worst = max(worst, float(np.abs(U[fl] - np.array([0.37, 0, 0])).max()))
    _, nr, nu = changes(d / "log.ibmPimpleFoam")
    return worst, nr, nu


def oscillating(ctx):
    a = common.copy_case(TUT / "oscillatingCylinder", ctx.root / "d" / "amr")
    common.set_keys(a / "system" / "blockMeshDict", nx=21, ny=21)
    amr(a, 2, 10)
    controls(a)
    u = common.copy_case(TUT / "oscillatingCylinder", ctx.root / "d" / "uniform")
    common.set_keys(u / "system" / "blockMeshDict", nx=84, ny=84)   # the finest AMR level everywhere
    common.pmap(lambda d: solve(d, "ibmPimpleFoam"), [a, u], 2)
    ta, Fa = meshes.force_history(a, 10/21)
    tu, Fu = meshes.force_history(u, 10/84)
    assert np.allclose(ta, tu), "different steps"
    d_rms = float(np.sqrt(np.mean((Fa[:, 0] - Fu[:, 0])**2)/np.mean(Fu[:, 0]**2)))
    # f) restart at t 5
    r = ctx.root / "f"
    if not (r / "system").exists():
        for x in ("constant", "system", "5"):
            shutil.copytree(a / x, r / x)
    common.sh("ibmPimpleFoam", r, "log.ibmPimpleFoam")
    tn = latest_time(str(a))
    f = fields_rel(a, r, tn, ("U", "p"))
    f["F"] = rel(meshes.force_history(r, 10/21)[1][-1], Fa[-1])
    return d_rms, f, changes(a / "log.ibmPimpleFoam")[1:]


# ------------------------------------------------------------------------------- h): free body
def free_case(d, n, adaptive):
    """the cylinder of galileanTranslating free along x under the external force H_FORCE (per unit
    depth; the 2-D slab is one cell, 10/n, deep), density 2, the total flux of fluid and body zero"""
    common.copy_case(TUT / "galileanTranslating", d)
    common.set_keys(d / "system" / "blockMeshDict", nx=n, ny=n)
    common.set_keys(d / "constant" / "transportProperties", nu=H_NU)
    dz = 10.0/n
    f = d / "constant" / "ibmProperties"
    prescribed = "motion    { type translating; velocity (0.5 0 0); }"
    free = ("motion    { type free; density 2; translation (1 0 0); rotation (0 0 0); coupling implicit; "
            "addedMass 1; volume %r; externalForce (%r 0 0); }" % (np.pi*dz, H_FORCE*dz))
    f.write_text(f.read_text().replace(prescribed, free))
    assert free in f.read_text(), "galileanTranslating: motion entry changed"
    f = d / "constant" / "fvOptions"
    if "includeMovingBodies" not in f.read_text():
        f.write_text(f.read_text().replace("relaxation      1.0;", "relaxation      1.0;\n    includeMovingBodies yes;"))
    if adaptive:
        amr(d, 2, 5)
    controls(d, endTime=H_END, writeInterval=H_RESTART)
    return d


def free_body(ctx):
    a = free_case(ctx.root / "h" / "amr", 21, True)
    u = free_case(ctx.root / "h" / "uniform", 84, False)
    common.pmap(lambda d: solve(d, "ibmPimpleFoam"), [a, u], 2)
    ha = free_lines((a / "log.ibmPimpleFoam").read_text(), "cylinder")
    hu = free_lines((u / "log.ibmPimpleFoam").read_text(), "cylinder")
    assert np.allclose(ha["t"], hu["t"]), "different steps"
    tc = set(np.round(changes(a / "log.ibmPimpleFoam")[0], 6))
    at = np.array([round(x, 6) in tc for x in ha["t"][1:]])
    dV = np.diff(ha["U"][:, 0] - hu["U"][:, 0])
    V, Vu = ha["U"][-1, 0], hu["U"][-1, 0]
    h = {"V": float(V), "V_uniform": float(Vu), "dV": float(V/Vu - 1), "taken": float(dV[at].sum()/Vu),
         "ordinary": float(dV[~at].sum()/Vu), "adaptations": int(at.sum())}
    r = ctx.root / "h" / "restart"
    t0 = "%g" % H_RESTART
    if not (r / "system").exists():
        for x in ("constant", "system", t0):
            shutil.copytree(a / x, r / x)
    common.sh("ibmPimpleFoam", r, "log.ibmPimpleFoam")
    tn = latest_time(str(a))
    f = fields_rel(a, r, tn, ("U", "p"))
    f["V"] = rel(free_lines((r / "log.ibmPimpleFoam").read_text(), "cylinder")["U"][-1], ha["U"][-1])
    return h, f


def run(ctx, res):
    parts = {"a_steady": lambda: once(ctx, "a_steady", steady_once, ("U", "p")),
             "a_pimple": lambda: once(ctx, "a_pimple", pimple_once, ("U", "p")),
             "g": lambda: once(ctx, "g", lambda d: pimple_once(d, iddes=True), ("U", "p", "nuTilda", "nut")),
             "b": lambda: wake(ctx), "c": lambda: free_stream(ctx),
             "c_cyclic": lambda: free_stream(ctx, "c_cyclic", CYCLIC), "d": lambda: oscillating(ctx),
             "h": lambda: free_body(ctx),
             "e": lambda: decomposition(ctx), "e_coarsen": lambda: coarsening(ctx)}
    out = dict(zip(parts, common.pmap(lambda k: parts[k](), list(parts), max(1, ctx.jobs//2))))

    for k, what in (("a_steady", "steady cylinderRe1, 200 iterations"),
                    ("a_pimple", "transient cylinderRe1_pimple, 20 steps"),
                    ("g", "IDDES, cylinderRe1_pimple, 20 steps")):
        m, nr = out[k]
        res.data[k] = m
        for f, v in m.items():
            res.le("%s) refined once, %s: max |adaptive - static| / max |%s|" % (k[0], what, f), v, TOL_SAME,
                   "the static run continues the state after the first step on the written mesh; "
                   "%d refinement passes" % nr)

    b = out["b"]
    res.data["b"] = b
    for q in ("St", "C_D", "C_Lamp"):
        res.le("b) adaptive wake against the fixed mesh: |%s/%s_fixed - 1|" % (q, q),
               abs(b["adaptive"][q]/b["fixed"][q] - 1), TOL_B[q],
               "adaptive %.6g, fixed %.6g, t %g-%g" % (b["adaptive"][q], b["fixed"][q], WAKE_END - WINDOW, WAKE_END))
    res.le("b) median |dC_D| per step: adaptation steps / ordinary steps", b["kick"], TOL_B["kick"],
           "before the flux projection after a change (finding 53): 32")

    worst, nr, nu = out["c"]
    res.le("c) free stream, translating cylinder with adaptation every 5 steps: max |U - u_b|", worst, TOL_SAME,
           "%d refinements, %d coarsenings" % (nr, nu))
    res.ge("c) the mesh was coarsened while the body moved", nu, 1)
    worst, nr, nu = out["c_cyclic"]
    res.le("c) free stream with boxes refined across the cyclic patches (finding 55): max |U - u_b|", worst,
           TOL_SAME, "%d refinements, %d coarsenings" % (nr, nu))

    d_rms, f, (nr, nu) = out["d"]
    res.le("d) oscillating cylinder, AMR against the uniform mesh at the finest level: rms(dF_x)/rms(F_x)",
           d_rms, TOL_D, "%d refinements, %d coarsenings" % (nr, nu))
    res.data["f"] = f
    for k, v in f.items():
        res.le("f) oscillating cylinder, restart at t 5 against the continuous run: %s" % k, v, TOL_RESTART)

    h, hf = out["h"]
    res.data["h"], res.data["h_restart"] = h, hf
    res.le("h) free cylinder, adaptive against the uniform mesh: |V/V_uniform - 1| at t %g" % H_END,
           abs(h["dV"]), TOL_H["V"], "V %.6g, uniform %.6g; %d adaptations" % (h["V"], h["V_uniform"], h["adaptations"]))
    res.le("h) velocity change of the free cylinder over the adaptation steps (rel., sum)", abs(h["taken"]),
           TOL_H["taken"], "ordinary steps %+.2e; before the prolongation (finding 54) -2.1e-2" % h["ordinary"])
    for k, v in hf.items():
        res.le("h) free cylinder, restart at t %g against the continuous run: %s" % (H_RESTART, k), v, TOL_RESTART)

    e = out["e"]
    res.data["e"] = e
    res.le("e) 4 ranks with load balancing against serial, 30 steps: max |dF|/|F|", e["F"], TOL_PAR,
           "%d redistributions; cells %d / %d" % (e["redistributions"], *e["cells"]))
    res.ge("e) the load balancing redistributed the mesh", e["redistributions"], 1)
    res.le("e) cells 4 ranks - serial", abs(e["cells"][0] - e["cells"][1]), 0)

    e = out["e_coarsen"]
    res.data["e_coarsen"] = e
    res.le("e) moving body, 4 ranks through refinement and coarsening against serial (finding 56): max |dF|/|F|",
           e["F"], TOL_PAR, "%d coarsenings, largest continuity error %.2g" % (e["coarsenings"], e["continuity"]))
    res.ge("e) the mesh was coarsened on 4 ranks", e["coarsenings"], 1)

    res.data["metrics"] = {"b_%s_%s" % (k, q): v for k in ("adaptive", "fixed") for q, v in b[k].items()}
    res.data["metrics"]["d_rms"] = d_rms
    res.data["metrics"]["h_dV"] = h["dV"]
