"""V18 IDDES shielding: NACA 0012 at alpha = 10 deg, Re = 1e6, immersed walls on a Cartesian mesh.

The attached boundary layer must stay in RANS mode (Spalart's shielding): on the isotropic cells of
a Cartesian immersed mesh the wall-parallel spacing is as small as the wall-normal one, the worst
case for grid-induced separation (modelled-stress depletion where the LES length scale cuts into
the boundary layer). IDDES (and DDES, REPORT) against SA RANS on the same mesh, the same solver
(ibmPimpleFoam, backward) and the same start (the converged ibmSimpleFoam SA state), 6 convective
times, statistics over the last 3.

2-D, one cell in z with the slab thickness equal to the finest in-plane cell: OpenFOAM's
maxDeltaxyz (hmax of IDDESDelta, the DDES width) counts the empty direction too, so the default
slab of the NACA tutorial (0.01 = 5 h) would test a wall-parallel width 5 times the cell.

  wf: uniform core h = 2e-3 (y+ ~ 50, the wall law; the setting of the vehicle cases), 175k cells.
  wr: 5 levels of refinement to 6.25e-5 at the wall (y+ ~ 1.5), ~0.8M cells: the finest filter
      width, the hardest shielding case (--tier2, HoreKa 2).

Checks (REPORT until the tolerances are set with the user after the first runs): C_l and C_d
IDDES / SA - 1; their fluctuation over the window (steady attached flow); the upper- and
lower-surface wall shear of the same wall cells; the eddy viscosity in the boundary layer
(IDDES / SA, cell-volume weighted); the shielding itself: one step from the SA state, the share of
the SA boundary layer in LES mode (dTilda < 0.99 y, geometric wall distance) and the lowest LES
height over the layer thickness at upper-surface stations; SA transient against SA steady. The context against the
body-fitted reference (V8, TMR grid: C_l 1.0477, C_d 0.01585 wall-resolved) is REPORT."""
import math
import re
import shutil
import subprocess
import sys

import numpy as np

import common
from foamio import read_field
import g11

ID, KIND, TIER = "V18", "validation", 2
TITLE = "IDDES shielding: NACA 0012 at alpha 10, isotropic immersed mesh"
STRESSES, RELIES = ["K9", "K12", "K13"], ["G11", "V17"]
REGRESSION = None

GEN = common.TUTORIALS / "turbulence" / "naca0012" / "makeCase.py"
ALPHA, RFAR, NU = 10.0, 500.0, 1e-6
T_END, T_AVG = 6.0, 3.0                 # convective times c/U; statistics over [T_AVG, T_END]
BF_REF = {"Cl": 1.0477, "Cd": 0.015852}  # body-fitted SA, TMR n0012_449-129 (validation/data/naca0012)

MESHES = {
    #        makeCase args            dz        dt      outer  np
    "wf": ([],                        2e-3,     1e-3,   1,     8),
    "wr": (["--levels", "5"],         6.25e-5,  2.5e-4, 3,     32),
}
MODELS = {"sa": "ibmSpalartAllmaras", "iddes": "ibmSpalartAllmarasIDDES", "ddes": "ibmSpalartAllmarasDDES"}
LES_CUT = 0.99                          # LES mode: dTilda < LES_CUT y
BL_NUT = 10.0                           # boundary layer: nut_SA > BL_NUT nu, 0 < x < 1, y < BL_Y
BL_Y = 0.1
STATIONS = (0.3, 0.5, 0.7, 0.9)         # upper-surface stations of the LES onset (fraction of the layer)


def meshes(ctx):
    return ["wf", "wr"] if ctx.tier2 else ["wf"]


def steady(d, mesh):
    """SA RANS with ibmSimpleFoam (SIMPLEC, residual control), the start of the transient runs"""
    args, dz, _, _, np_ = MESHES[mesh]
    if not (d / "Allrun").exists():
        subprocess.run([sys.executable, str(GEN), str(d), "--kind", "ibm", "--alpha", str(ALPHA),
                        "--R", str(RFAR), "--dz", repr(dz), "--np", str(np_), "--endTime", "30000"] + args,
                       check=True, capture_output=True)
        # U and nuTilda with the Krylov solver of linked cells (README section 4), not the
        # tutorial's Gauss-Seidel smoother: on this case it takes 1000 sweeps per nuTilda solve from
        # the first iteration without reaching relTol 0.1 (also serial, also with the default slab);
        # PBiCGStab with linkedGroup/DILU takes one
        f = d / "system" / "fvSolution"
        gs = '"(U|nuTilda)" { solver smoothSolver; smoother GaussSeidel; nSweeps 2; tolerance 1e-12; relTol 0.1; }'
        t = f.read_text()
        assert gs in t, f
        f.write_text(t.replace(gs, '"(U|nuTilda)" { solver PBiCGStab; preconditioner { preconditioner '
                                   'linkedGroup; base DILU; } tolerance 1e-12; relTol 0.1; }'))
    common.sh("./Allrun", d, "log.Allrun")   # Allrun changes to ${0%/*}: not "bash Allrun"
    if not any(t.name != "0" for t in times(d)):
        raise common.RunError("no converged time in %s" % d)


def times(d):
    out = []
    for p in d.iterdir():
        try:
            float(p.name)
            out.append(p)
        except ValueError:
            pass
    return sorted(out, key=lambda p: float(p.name))


def transient(src, d, mesh, model):
    """the converged SA state of src as the start of an ibmPimpleFoam run with the given model"""
    _, dz, dt, outer, np_ = MESHES[mesh]
    if not (d / "system").exists():
        d.mkdir(parents=True, exist_ok=True)
        for name in ("constant", "system", "0"):
            shutil.copytree(src / name, d / name)
        last = times(src)[-1]
        for f in ("U", "p", "nuTilda", "nut"):
            shutil.copy2(last / f, d / "0" / f)
    sch = d / "system" / "fvSchemes"
    sch.write_text(sch.read_text().replace("bounded Gauss", "Gauss"))
    common.set_time_scheme(d, "backward")
    fs = d / "system" / "fvSolution"
    pref = re.search(r"pRefPoint\s+(\([^)]*\));", fs.read_text()).group(1)
    gamg = "{ preconditioner GAMG; smoother DICGaussSeidel; nCellsInCoarsestLevel 10; tolerance 0; relTol 0.01; }"
    fs.write_text(common.header("dictionary", "fvSolution") + """
solvers
{
    p { solver PCG; preconditioner { preconditioner linkedGroup; base %s; } tolerance 1e-8; relTol 0.01; }
    pFinal { $p; relTol 0; }
    "(U|nuTilda)" { solver PBiCGStab; preconditioner { preconditioner linkedGroup; base DILU; } tolerance 1e-10; relTol 0.01; }
    "(U|nuTilda)Final" { $U; relTol 0; }
}
PIMPLE
{
    nOuterCorrectors %d;
    nCorrectors 2;
    nNonOrthogonalCorrectors 0;
    pRefPoint %s;
    pRefValue 0;
}
relaxationFactors { equations { ".*" 1; } }
""" % (gamg, outer, pref))
    if model == "sa":
        g11.model(d, MODELS[model])
    else:
        # IDDES with its filter width (hmax maxDeltaxyz); DDES with Spalart's max(dx, dy, dz)
        delta = ("delta IDDESDelta;\n    IDDESDeltaCoeffs { hmax maxDeltaxyz; maxDeltaxyzCoeffs { } }"
                 if model == "iddes" else "delta maxDeltaxyz;\n    maxDeltaxyzCoeffs { }")
        (d / "constant" / "turbulenceProperties").write_text(
            common.header("dictionary", "turbulenceProperties")
            + "simulationType LES;\nLES\n{\n    LESModel %s;\n    turbulence on;\n    printCoeffs on;\n    %s\n"
              "    %sCoeffs { writeLengthScale true; }\n}\n" % (MODELS[model], delta, MODELS[model]))
    cd = d / "system" / "controlDict"
    common.set_keys(cd, application="ibmPimpleFoam", startTime=0, deltaT=dt, endTime=T_END,
                    writeControl="runTime", writeInterval=1.0, purgeWrite=2, writePrecision=12,
                    timePrecision=8)
    t = cd.read_text()
    if "functions" not in t:
        fields = "U p nut ibmWallShear" + ("" if model == "sa" else " dTilda")
        t += """
functions
{
    average
    {
        type fieldAverage; libs (fieldFunctionObjects);
        timeStart %g; writeControl writeTime;
        fields ( %s );
    }
}
""" % (T_AVG, " ".join("%s { mean on; prime2Mean off; base time; }" % f for f in fields.split()))
        cd.write_text(t)
    common.sh("decomposePar -force", d, "log.decomposePar")
    common.sh("ibmPimpleFoam", d, "log.ibmPimpleFoam", np_=np_)


def wall_distance(P):
    """distance of the points P (n x 2) to the airfoil (the analytic NACA 0012 of the generator,
    40001 cosine-spaced points per side): the wall distance of full cells. 0/ibmWallDistance is no
    substitute, it is set to 1e15 beyond a band of cells near the wall"""
    sys.path.insert(0, str(GEN.parent))
    from makeCase import yt
    x = 0.5*(1 - np.cos(np.linspace(0, np.pi, 40001)))
    S = np.r_[np.c_[x, yt(x)], np.c_[x, -yt(x)]]
    try:
        from scipy.spatial import cKDTree
        return cKDTree(S).query(P)[0]
    except ImportError:
        out = np.empty(len(P))
        for i in range(0, len(P), 200):
            out[i:i + 200] = np.sqrt(((P[i:i + 200, None, :] - S[None, :, :])**2).sum(-1)).min(1)
        return out


def start(src, d, np_):
    """one step of the hybrid run src from the SA state: its length scale dTilda on the converged
    RANS boundary layer (the shielding before the flow can react to it)"""
    if not (d / "system").exists():
        d.mkdir(parents=True, exist_ok=True)
        for name in ("constant", "system", "0"):
            shutil.copytree(src / name, d / name)
        cd = d / "system" / "controlDict"
        t = cd.read_text()
        cd.write_text(t[:t.index("functions")] if "functions" in t else t)
        dt = float(re.search(r"deltaT\s+([^;]+);", t).group(1))
        common.set_keys(cd, endTime=dt, writeControl="timeStep", writeInterval=1)
    common.sh("decomposePar -force", d, "log.decomposePar")
    common.sh("ibmPimpleFoam", d, "log.ibmPimpleFoam", np_=np_)
    common.sh("reconstructPar -latestTime -fields '(dTilda nut)'", d, "log.reconstructPar")


def coefficients(d, dz):
    """time (or iteration) and C_l, C_d (pressure + viscous) of postProcessing/ibmForces, restarts joined"""
    rows = []
    base = d / "postProcessing" / "ibmForces"
    for t in sorted(base.iterdir(), key=lambda p: float(p.name)):
        for line in (t / "forces.dat").read_text().splitlines():
            if line.startswith("#") or not line.strip():
                continue
            v = [float(x) for x in re.sub(r"[()]", " ", line).split()]
            rows.append([v[0], v[1] + v[4], v[2] + v[5]])
    a = np.array(rows)
    ca, sa = math.cos(math.radians(ALPHA)), math.sin(math.radians(ALPHA))
    q = 0.5*dz
    return a[:, 0], (-sa*a[:, 1] + ca*a[:, 2])/q, (ca*a[:, 1] + sa*a[:, 2])/q


def fields(d):
    """the mean fields at T_END (reconstructed) and the static geometry"""
    t = "%g" % T_END
    names = [n for n in ("UMean", "nutMean", "ibmWallShearMean", "dTildaMean")
             if (d / "processor0" / t / n).exists()]
    common.sh("reconstructPar -latestTime -fields '(%s)'" % " ".join(names), d, "log.reconstructPar")
    common.sh("postProcess -func 'writeCellCentres' -time 0", d, "log.C")
    common.sh("postProcess -func 'writeCellVolumes' -time 0", d, "log.V")
    f = {"C": np.asarray(read_field(d / "0" / "C")[0]), "V": np.asarray(read_field(d / "0" / "V")[0]),
         "y": np.asarray(read_field(d / "0" / "ibmWallDistance")[0]),
         "alpha": np.asarray(read_field(d / "0" / "ibmAlpha")[0])}
    for n in names:
        f[n] = np.asarray(read_field(d / t / n)[0])
    return f


def evaluate(ctx, res, keys):
    out = {}
    for mesh in sorted({k.split("_")[0] for k in keys}):
        dz = MESHES[mesh][1]
        o = {}
        _, cl, cd = coefficients(ctx.root / ("%s_steady" % mesh), dz)
        o["steady"] = {"Cl": float(cl[-1]), "Cd": float(cd[-1]), "iterations": len(cl)}
        F = {}
        for model in MODELS:
            d = ctx.root / ("%s_%s" % (mesh, model))
            if not (d / "log.ibmPimpleFoam").exists():
                continue
            t, cl, cd = coefficients(d, dz)
            w = t >= T_AVG
            o[model] = {"Cl": float(cl[w].mean()), "Cd": float(cd[w].mean()),
                        "Cl_ptp": float(np.ptp(cl[w])), "Cd_ptp": float(np.ptp(cd[w])), "t_end": float(t[-1])}
            F[model] = fields(d)
        sa = F.get("sa")
        if sa is not None:
            C = sa["C"]
            y = wall_distance(C[:, :2])
            full = sa["alpha"] >= 1
            wall = sa["ibmWallShearMean"] > 0
            chord = (C[:, 0] > 0.05) & (C[:, 0] < 0.95)
            st = ctx.root / ("%s_steady" % mesh)
            nut0 = np.asarray(read_field(times(st)[-1] / "nut")[0])         # the SA start
            bl0 = full & (C[:, 0] > 0) & (C[:, 0] < 1) & (y < BL_Y) & (nut0 > BL_NUT*NU)
            bl = full & (C[:, 0] > 0) & (C[:, 0] < 1) & (y < BL_Y) & (sa["nutMean"] > BL_NUT*NU)
            o["bl_cells"] = int(bl0.sum())
            xs = np.unique(np.round(C[(C[:, 0] > 0) & (C[:, 0] < 1), 0], 7))
            for model in ("iddes", "ddes"):
                if model not in F:
                    continue
                m = F[model]
                ds = ctx.root / ("%s_%s_start" % (mesh, model))
                dT0 = np.asarray(read_field(times(ds)[-1] / "dTilda")[0])
                les0 = dT0 < LES_CUT*y
                for side, s in (("upper", C[:, 1] > 0), ("lower", C[:, 1] < 0)):
                    b0, b = bl0 & s, bl & s
                    o[model]["les_start_" + side] = float(np.average(les0[b0], weights=nut0[b0]))
                    o[model]["les_mean_" + side] = float(np.average(m["dTildaMean"][b] < LES_CUT*y[b],
                                                                    weights=sa["nutMean"][b]))
                    o[model]["nut_ratio_" + side] = float((m["nutMean"][b]*sa["V"][b]).sum()
                                                          / (sa["nutMean"][b]*sa["V"][b]).sum())
                    c = wall & chord & s
                    o[model]["tau_ratio_" + side] = float(m["ibmWallShearMean"][c].sum()
                                                          / sa["ibmWallShearMean"][c].sum())
                onset = {}
                for x0 in STATIONS:
                    col = np.abs(C[:, 0] - xs[np.argmin(np.abs(xs - x0))]) < 1e-7
                    col &= (C[:, 1] > 0) & full & (y < BL_Y)
                    delta = y[col & (nut0 > BL_NUT*NU)].max()
                    l = y[col & les0 & (y < delta)]
                    onset["%g" % x0] = float(l.min()/delta) if len(l) else 1.0
                o[model]["les_onset"] = onset
        out[mesh] = o
    res.data["cases"] = out
    for mesh, o in out.items():
        st = o["steady"]
        res.report("%s SA steady: C_l vs body-fitted - 1" % mesh, st["Cl"]/BF_REF["Cl"] - 1,
                   note="C_l %.4f, C_d %.5f (body-fitted %.4f, %.5f); context, V8" % (
                       st["Cl"], st["Cd"], BF_REF["Cl"], BF_REF["Cd"]))
        if "sa" in o:
            res.report("%s SA transient vs steady: C_l - 1" % mesh, o["sa"]["Cl"]/st["Cl"] - 1,
                       note="C_d %+.3g %%" % (100*(o["sa"]["Cd"]/st["Cd"] - 1)))
        for model in ("iddes", "ddes"):
            if model not in o or "sa" not in o:
                continue
            m, sa = o[model], o["sa"]
            res.report("%s %s vs SA: C_l - 1" % (mesh, model.upper()), m["Cl"]/sa["Cl"] - 1,
                       note="mean over t %g-%g; peak-to-peak %.2g (SA %.2g)" % (T_AVG, T_END, m["Cl_ptp"], sa["Cl_ptp"]))
            res.report("%s %s vs SA: C_d - 1" % (mesh, model.upper()), m["Cd"]/sa["Cd"] - 1,
                       note="peak-to-peak %.2g (SA %.2g)" % (m["Cd_ptp"], sa["Cd_ptp"]))
            if "les_start_upper" in m:
                for side in ("upper", "lower"):
                    res.report("%s %s: LES-mode share of the boundary layer at the start, %s" % (mesh, model.upper(), side),
                               m["les_start_" + side],
                               note="one step from the SA state, nut-weighted, cells with nut_SA > %g nu; time mean %.3g"
                               % (BL_NUT, m["les_mean_" + side]))
                    res.report("%s %s: boundary-layer eddy viscosity / SA - 1, %s" % (mesh, model.upper(), side),
                               m["nut_ratio_" + side] - 1, note="time means, cell-volume weighted")
                    res.report("%s %s: wall shear / SA - 1, %s" % (mesh, model.upper(), side),
                               m["tau_ratio_" + side] - 1, note="time means summed over the wall cells, 0.05 < x < 0.95")
                res.report("%s %s: LES onset in the upper layer at the start / its thickness" % (mesh, model.upper()),
                           min(m["les_onset"].values()),
                           note="lowest y in LES mode over the layer thickness (nut_SA > %g nu) at x = %s: %s"
                           % (BL_NUT, ", ".join(m["les_onset"]),
                              ", ".join("%.2f" % v for v in m["les_onset"].values())))


def run(ctx, res):
    keys = []
    for mesh in meshes(ctx):
        steady(ctx.root / ("%s_steady" % mesh), mesh)
        ks = ["%s_%s" % (mesh, m) for m in MODELS]
        np_ = MESHES[mesh][4]
        common.pmap(lambda k: transient(ctx.root / ("%s_steady" % mesh), ctx.root / k, mesh, k.split("_")[1]),
                    ks, max(1, ctx.jobs // np_))
        common.pmap(lambda k: start(ctx.root / k, ctx.root / (k + "_start"), np_),
                    [k for k in ks if not k.endswith("_sa")], max(1, ctx.jobs // np_))
        keys += ks
    evaluate(ctx, res, keys)
