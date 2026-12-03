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
lower-surface skin friction of the same wall cells; the eddy viscosity in the boundary layer
(IDDES / SA, cell-volume weighted) and the share of boundary-layer cells in LES mode
(dTilda < 0.99 y); SA transient against SA steady (the start). The context against the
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
BL_NUT = 2.0                            # boundary layer: nut_SA > BL_NUT nu, 0 < x < 1, y < BL_Y
BL_Y = 0.1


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
            C, y = sa["C"], sa["y"]
            bl = (sa["alpha"] > 0) & (C[:, 0] > 0) & (C[:, 0] < 1) & (y < BL_Y) & (sa["nutMean"] > BL_NUT*NU)
            wall = sa["ibmWallShearMean"] > 0
            chord = (C[:, 0] > 0.05) & (C[:, 0] < 0.95)
            for model in ("iddes", "ddes"):
                if model not in F:
                    continue
                m = F[model]
                for side, s in (("upper", C[:, 1] > 0), ("lower", C[:, 1] < 0)):
                    b = bl & s
                    o[model]["nut_ratio_" + side] = float((m["nutMean"][b]*sa["V"][b]).sum()
                                                          / (sa["nutMean"][b]*sa["V"][b]).sum())
                    o[model]["les_share_" + side] = float(np.mean(m["dTildaMean"][b] < LES_CUT*y[b]))
                    c = wall & chord & s
                    r = m["ibmWallShearMean"][c]/sa["ibmWallShearMean"][c] - 1
                    o[model]["Cf_mean_" + side] = float(r.mean())
                    o[model]["Cf_max_" + side] = float(np.abs(r).max())
            o["bl_cells"] = int(bl.sum())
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
            if "nut_ratio_upper" in m:
                for side in ("upper", "lower"):
                    res.report("%s %s: boundary-layer eddy viscosity / SA - 1, %s" % (mesh, model.upper(), side),
                               m["nut_ratio_" + side] - 1,
                               note="LES-mode share of the boundary-layer cells %.3g (dTilda < %g y)"
                               % (m["les_share_" + side], LES_CUT))
                    res.report("%s %s: skin friction / SA - 1, %s, max" % (mesh, model.upper(), side),
                               m["Cf_max_" + side], note="mean %+.3g; wall cells 0.05 < x < 0.95"
                               % m["Cf_mean_" + side])


def run(ctx, res):
    keys = []
    for mesh in meshes(ctx):
        steady(ctx.root / ("%s_steady" % mesh), mesh)
        ks = ["%s_%s" % (mesh, m) for m in MODELS]
        np_ = MESHES[mesh][4]
        common.pmap(lambda k: transient(ctx.root / ("%s_steady" % mesh), ctx.root / k, mesh, k.split("_")[1]),
                    ks, max(1, ctx.jobs // np_))
        keys += ks
    evaluate(ctx, res, keys)
