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
the SA boundary layer in LES mode (dTilda < 0.99 y, the model's own wall distance) and the lowest LES
height over the layer thickness at upper-surface stations; SA transient against SA steady. The context against the
body-fitted reference (V8, TMR grid: C_l 1.0477, C_d 0.01585 wall-resolved) is REPORT.

On wr the enhanced shielding loses the lower boundary layer on the stock body-fitted control of the
same grid as well (bfwr), so there the ratios to SA are gated against the control's (SAME_GRID);
the upper-layer ones are REPORT: at the V18 time step the control's leading edge turns turbulent
(a time-step artefact, SAME_GRID_REPORT)."""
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
MODELS = {"sa": "ibmSpalartAllmaras", "iddes": "ibmSpalartAllmarasIDDES", "ddes": "ibmSpalartAllmarasDDES",
          "iddesz": "ibmSpalartAllmarasIDDES", "ddesz": "ibmSpalartAllmarasDDES"}
# the enhanced shielding of Deck & Renard (shielding ZDES2020, ibmZDESShielding.H; user 2026-12-04)
ZDES = ("iddesz", "ddesz")
LABEL = {"sa": "SA", "iddes": "IDDES", "ddes": "DDES", "iddesz": "IDDES-ZDES2020", "ddesz": "DDES-ZDES2020"}


def kind(model):
    """the model without its shielding option: sa, iddes or ddes"""
    return model[:-1] if model in ZDES else model


def coeffs(model):
    return " shielding ZDES2020;" if model in ZDES else ""
# body-fitted control (user 2026-12-03): stock SA and IDDES on the immersed run's own Cartesian
# background mesh (h = 2e-3) snapped to the same STL with snappyHexMesh (no layers): the same isotropic
# cells with a body-fitted wall. If the shielding fails there too, the failure is the model's on such
# grids, not the immersed walls'. (A C-mesh with uniform 2e-3 wall cells reached 65 deg
# non-orthogonality in the boundary layer ahead of x = 0.3 and diverged; the snapped mesh: 24 deg.)
BF = (["--mesh", "wf"], 2e-3, 1e-3, 8)                           # makeCase args, dz, dt, np
SNAPPY = """FoamFile { version 2.0; format ascii; class dictionary; object snappyHexMeshDict; }
castellatedMesh true;
snap            true;
addLayers       false;
geometry { naca0012.stl { type triSurfaceMesh; name airfoil; } }
castellatedMeshControls
{
    maxLocalCells 10000000; maxGlobalCells 20000000; minRefinementCells 0; nCellsBetweenLevels 1;
    maxLoadUnbalance 0.1;
    features ( { file "naca0012.eMesh"; level 0; } );
    refinementSurfaces { airfoil { level (0 0); patchInfo { type wall; } } }
    resolveFeatureAngle 30;
    refinementRegions { }
    locationInMesh (2 2 %g);
    allowFreeStandingZoneFaces true;
}
snapControls
{
    nSmoothPatch 3; tolerance 2.0; nSolveIter 50; nRelaxIter 5; nFeatureSnapIter 10;
    implicitFeatureSnap false; explicitFeatureSnap true; multiRegionFeatureSnap false;
}
addLayersControls { relativeSizes true; layers { } expansionRatio 1; finalLayerThickness 0.3; minThickness 0.1;
    nGrow 0; featureAngle 60; nRelaxIter 3; nSmoothSurfaceNormals 1; nSmoothNormals 3; nSmoothThickness 10;
    maxFaceThicknessRatio 0.5; maxThicknessToMedialRatio 0.3; minMedialAxisAngle 90; nBufferCellsNoExtrude 0;
    nLayerIter 50; }
meshQualityControls
{
    maxNonOrtho 65; maxBoundarySkewness 20; maxInternalSkewness 4; maxConcave 80; minVol 1e-13;
    minTetQuality 1e-15; minArea -1; minTwist 0.02; minDeterminant 0.001; minFaceWeight 0.05;
    minVolRatio 0.01; minTriangleTwist -1; nSmoothScale 4; errorReduction 0.75;
    relaxed { maxNonOrtho 75; }
}
mergeTolerance 1e-6;
"""
BF_MODELS = {"sa": "SpalartAllmaras", "iddes": "SpalartAllmarasIDDES", "ddesz": "SpalartAllmarasDDES"}
# stock OpenFOAM v2412 has the enhanced shielding for DDES only (shielding ZDES2020)
BF_NP = {}                              # ranks per body-fitted model other than BF[3]
# the body-fitted controls by prefix: makeCase args, dz, dt, np, outer correctors, the immersed mesh
# whose background is snapped, the stock models. bfwr (user, 2026-12-07): on the wall-resolved mesh the
# lower layer of every immersed hybrid run lost its eddy viscosity (ZDES2020 included; HK2 143084); the
# refined immersed wr mesh itself is the snappyHexMesh background (no blockMesh: the same cells with a
# body-fitted wall), with the time step and outer correctors of the immersed wr runs
BFS = {"bf": BF + (1, "wf", tuple(BF_MODELS)),
       "bfwr": (["--mesh", "wf"], MESHES["wr"][1], MESHES["wr"][2], MESHES["wr"][4], MESHES["wr"][3], "wr",
                ("sa", "ddesz"))}
REGIONS = """
functions
{
    regions { type DESModelRegions;   // writes the field "regions" whatever the object is named
              libs (fieldFunctionObjects); writeControl timeStep; writeInterval 1; }
}
"""
# at least one nuTilda iteration per solve in the transients: OpenFOAM normalises the residual by
# sum(|A psi - A xRef| + |b - A xRef|) with xRef the cell-count mean; with the time diagonal 1.5 V/dt
# the large far-field cells (nuTilda at the free stream, xRef ~3x that, biased by the refined cells)
# make 99.86 % of the factor (r > 20; r < 0.6: 2e-6), so near the airfoil the normalised residual of
# a step from a converged state is ~1e-12 on wr, below the tolerance: the wr SA reference did 0
# iterations in all 24000 steps (frozen at its steady start; wf SA in 447 of 6000), while the
# iterating runs moved the upper-layer eddy viscosity +6-9 % above theirs (HK2 146532, 2026-12-07).
# The runs that iterate already are unchanged by it
NUTILDA_MINITER = "nuTilda { $U; minIter 1; }\n    nuTildaFinal { $U; relTol 0; minIter 1; }"
LES_CUT = 0.99                          # LES mode: dTilda < LES_CUT y
# gates of the enhanced shielding against SA on the same mesh (user 2026-12-04; wf at 5e89b32:
# C_l -0.7 %, C_d -2.8 %, eddy viscosity 0.25 %, wall shear 0.45 %, LES share 0.07); the standard
# shielding and the body-fitted control are REPORT (documented limitation, iddesPlan 14.1)
TOL_CL, TOL_CD, TOL_NUT, TOL_TAU, TOL_LES = 0.02, 0.05, 0.05, 0.02, 0.15
# wr: the enhanced shielding loses the lower layer on the stock body-fitted control of the same grid as
# well (bfwr, HK2 146532: lower-layer eddy viscosity 0.008 of SA from t 2 on, immersed 0.008; the
# model on this grid, not the immersed wall), so there the immersed ratios to SA are gated against the
# control's, |immersed - body-fitted| with the tolerances above (user 2026-12-07). The LES share at the
# start stays absolute; a model without a control on the grid is REPORT
SAME_GRID = {"wr": "bfwr"}
# wr upper layer (eddy viscosity, wall shear): REPORT. The transients of the bfwr control at dt 2.5e-4
# (max Courant 13.9 on the snapped leading-edge cells, unconverged first p solves) turn the laminar
# stagnation region of the steady SA turbulent at t 0.035-0.05 (SA and DDES-Z; max nut/nu at x 0.002
# 1.8 -> 14, upper-layer nut +5.6-7.6 % downstream). From the same steady state at max Courant 1 the
# bfwr SA transient stays laminar to t 0.1 (nut/nu 1.81 at x 0.002, unchanged), as does stock SA on
# a clean TMR C-grid (449x129) at Courant 1 and the immersed SA at dt 2.5e-4 (also when restarted from
# the turbulent DDES-Z state, HK2 150482). The control's upper-layer ratios at this dt are therefore a
# time-step artefact of the leading edge, not a reference (2026-12-10, user: upper-layer checks REPORT;
# diagnostics in ~/runs/iddes/v18_le). With both leading edges laminar the immersed upper-layer eddy
# viscosity is 0.90 of the body-fitted one (steady 0.908, SA 0.902): the control's excess, since
# against a clean TMR C-grid (897x257, same slab) the immersed steady layer is +2 %, the control +12 %
# (validationSuite.md finding 47)
SAME_GRID_REPORT = {"wr": ("nut_upper", "tau_upper")}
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
    if not common.done(d, "log.reconstructPar"):   # Allrun writes its own logs: log.Allrun stays empty
        common.sh("./Allrun", d, "log.Allrun")    # Allrun changes to ${0%/*}: not "bash Allrun"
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
        # phi too: without the converged flux the first step starts from the interpolated
        # velocity and lifts the whole pressure field by ~0.5 (finding 52)
        for f in ("U", "p", "nuTilda", "nut", "phi"):
            shutil.copy2(last / f, d / "0" / f)
    sch = d / "system" / "fvSchemes"
    sch.write_text(sch.read_text().replace("bounded Gauss", "Gauss"))
    common.set_time_scheme(d, "backward")
    fs = d / "system" / "fvSolution"
    pref = re.search(r"pRefPoint\s+(\([^)]*\));", fs.read_text()).group(1)
    gamg = "{ preconditioner GAMG; smoother DICGaussSeidel; nCellsInCoarsestLevel 10; tolerance 0; relTol 0.01; }"
    # final pressure tolerance 1e-7 (user, 2026-12-04): with the honest normalisation of finding 44,
    # 1e-8 is round-off for this system (final solves at the 1000-iteration cap on HoreKa 2, 4.6 s
    # per step instead of 0.15); forces at 1e-7 within 7e-7 of the 1e-8 run (wf, t 5-5.1).
    # wr 1e-6 (user, 2026-12-05): on the wall-resolved mesh 1e-7 is the round-off floor (wr_iddes
    # final solves at the 1000-iteration cap with residuals 1-2e-7; wr_iddes 64 h, wr_ddes 39 h
    # projected), as the body-fitted transients
    # the non-final solves get the final absolute tolerance (user, 2026-12-13, finding 46): with
    # relTol 0.01 they asked for less than the attainable floor late in the run and took the
    # 1000-iteration cap (wr_sa from t 5.5: 23 s per step instead of 1.3)
    ptol = "1e-6" if mesh == "wr" else "1e-7"
    fs.write_text(common.header("dictionary", "fvSolution") + """
solvers
{
    p { solver PCG; preconditioner { preconditioner linkedGroup; base %s; } tolerance %s; relTol 0.01; }
    pFinal { $p; relTol 0; }
    "(U|nuTilda)" { solver PBiCGStab; preconditioner { preconditioner linkedGroup; base DILU; } tolerance 1e-10; relTol 0.01; }
    "(U|nuTilda)Final" { $U; relTol 0; }
    %s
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
""" % (gamg, ptol, NUTILDA_MINITER, outer, pref))
    if model == "sa":
        g11.model(d, MODELS[model])
    else:
        # IDDES with its filter width (hmax maxDeltaxyz); DDES with Spalart's max(dx, dy, dz)
        delta = ("delta IDDESDelta;\n    IDDESDeltaCoeffs { hmax maxDeltaxyz; maxDeltaxyzCoeffs { } }"
                 if kind(model) == "iddes" else "delta maxDeltaxyz;\n    maxDeltaxyzCoeffs { }")
        (d / "constant" / "turbulenceProperties").write_text(
            common.header("dictionary", "turbulenceProperties")
            + "simulationType LES;\nLES\n{\n    LESModel %s;\n    turbulence on;\n    printCoeffs on;\n    %s\n"
              "    %sCoeffs { writeLengthScale true;%s }\n}\n" % (MODELS[model], delta, MODELS[model],
                                                                coeffs(model)))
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


def start(src, d, np_, ywall=False, regions=False):
    """one step of the hybrid run src from the SA state: its length scale dTilda on the converged
    RANS boundary layer (the shielding before the flow can react to it). ywall: DDES with
    CDES 1e10, whose dTilda is the model's own wall distance y (wallDist registers no field): the
    reference of the LES-mode test (the geometric distance differs by up to 25 % in the first layer,
    where a linked group shares one distance)"""
    if not (d / "system").exists():
        d.mkdir(parents=True, exist_ok=True)
        for name in ("constant", "system", "0"):
            shutil.copytree(src / name, d / name)
        if ywall:
            f = d / "constant" / "turbulenceProperties"
            t = f.read_text()
            assert "writeLengthScale true;" in t and "DDES" in t, f
            f.write_text(t.replace("writeLengthScale true;", "writeLengthScale true; CDES 1e10;"))
        cd = d / "system" / "controlDict"
        t = cd.read_text()
        # regions: OpenFOAM's LES-region indicator (DESModelRegions, dTilda < y) for the stock
        # models; not for the immersed ones: its stock length scale takes the square root of a
        # negative number where SA-neg has nuTilda < 0 (FPE), and their own dTilda gives the same
        # indicator exactly (dTilda = y to the bit in RANS mode)
        cd.write_text((t[:t.index("functions")] if "functions" in t else t) + (REGIONS if regions else ""))
        dt = float(re.search(r"deltaT\s+([^;]+);", t).group(1))
        common.set_keys(cd, endTime=dt, writeControl="timeStep", writeInterval=1)
    app = re.search(r"application\s+(\w+);", (d / "system" / "controlDict").read_text()).group(1)
    common.sh("decomposePar -force", d, "log.decomposePar")
    common.sh(app, d, "log." + app, np_=np_)
    common.sh("reconstructPar -latestTime -fields '(dTilda nut regions)'", d, "log.reconstructPar")


def bf_steady(d, bg, prefix="bf"):
    """body-fitted control: stock SA with simpleFoam (Spalding wall function) on the background mesh
    of the immersed case bg snapped to its STL (bfwr: bg's refined mesh itself)"""
    args, dz, _, np_, _, bgmesh, _ = BFS[prefix]
    if not (d / "Allrun").exists():
        subprocess.run([sys.executable, str(GEN), str(d), "--kind", "bf", "--alpha", str(ALPHA),
                        "--R", str(RFAR), "--dz", repr(dz), "--np", str(np_), "--endTime", "30000"] + args,
                       check=True, capture_output=True)
        shutil.copy2(bg / "system" / "blockMeshDict", d / "system" / "blockMeshDict")
        if bgmesh == "wr":
            # the refined immersed mesh (refineMesh bands); its zones (link zone) not
            (d / "constant" / "polyMesh").mkdir(parents=True, exist_ok=True)
            for f in ("points", "faces", "owner", "neighbour", "boundary"):
                shutil.copy2(bg / "constant" / "polyMesh" / f, d / "constant" / "polyMesh" / f)
        (d / "constant" / "triSurface").mkdir(exist_ok=True)
        shutil.copy2(bg / "constant" / "triSurface" / "naca0012.stl", d / "constant" / "triSurface")
        (d / "system" / "surfaceFeatureExtractDict").write_text(
            common.header("dictionary", "surfaceFeatureExtractDict")
            + "naca0012.stl { extractionMethod extractFromSurface; includedAngle 150; writeObj no; }\n")
        (d / "system" / "snappyHexMeshDict").write_text(SNAPPY % (0.5*dz))
        (d / "Allrun").write_text("""#!/bin/bash
cd "${0%%/*}" || exit 1
%ssurfaceFeatureExtract > log.surfaceFeatureExtract 2>&1 &&
decomposePar -force > log.decomposeBackground 2>&1 &&
mpirun --oversubscribe -np %d snappyHexMesh -overwrite -parallel > log.snappyHexMesh 2>&1 &&
reconstructParMesh -constant > log.reconstructParMesh 2>&1 && checkMesh > log.checkMesh 2>&1;
stiffFaceZone > log.stiffFaceZone 2>&1 &&
decomposePar -force > log.decomposePar 2>&1 &&
mpirun --oversubscribe -np %d simpleFoam -parallel > log.simpleFoam 2>&1 &&
reconstructPar -latestTime > log.reconstructPar 2>&1
""" % ("" if bgmesh == "wr" else "blockMesh > log.blockMesh 2>&1 && ", np_, np_))
    if not common.done(d, "log.reconstructPar"):
        common.sh("./Allrun", d, "log.Allrun")
    if not any(t.name != "0" for t in times(d)):
        raise common.RunError("no converged time in %s" % d)


def bf_transient(src, d, model, prefix="bf"):
    """the converged body-fitted SA state as the start of a stock pimpleFoam run (SA or IDDES)"""
    _, dz, dt, np_, outer, _, _ = BFS[prefix]
    np_ = BF_NP.get(model, np_) if prefix == "bf" else np_
    if not (d / "system").exists():
        d.mkdir(parents=True, exist_ok=True)
        for name in ("constant", "system", "0"):
            shutil.copytree(src / name, d / name)
        common.set_keys(d / "system" / "decomposeParDict", numberOfSubdomains=np_)
        last = times(src)[-1]
        for f in ("U", "p", "nuTilda", "nut", "phi"):  # phi: finding 52
            shutil.copy2(last / f, d / "0" / f)
        sch = d / "system" / "fvSchemes"
        sch.write_text(sch.read_text().replace("bounded Gauss", "Gauss"))
        common.set_time_scheme(d, "backward")
        fs = d / "system" / "fvSolution"
        pref = re.search(r"pRefPoint\s+(\([^)]*\));", fs.read_text()).group(1)
        fs.write_text(common.header("dictionary", "fvSolution") + """
solvers
{
    // the immersed runs' p solver without the linked groups: GAMG with Gauss-Seidel as the
    // solver stalls near 3e-6 on this mesh and takes the 1000-iteration cap in most final solves
    // (first runs of f9ab9a2, kept as *.nonorth1); with PCG the cost sat in the non-orthogonal
    // corrector's solve (185 iterations for two orders, 3.9 s per step on 16 ranks); without it,
    // as in the immersed runs (non-orthogonality at most 24 deg, mean 0.7), 0.42 s per step on 8.
    // Final tolerance 1e-6, below the ~3e-6 the capped GAMG solves reached; the non-final solves
    // get the same absolute tolerance (finding 46: relTol 0.01 asked for less than the floor)
    p { solver PCG; preconditioner { preconditioner GAMG; smoother DICGaussSeidel; nCellsInCoarsestLevel 10; tolerance 0; relTol 0.01; } tolerance 1e-6; relTol 0.01; }
    pFinal { $p; relTol 0; }
    "(U|nuTilda)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-10; relTol 0.01; }
    "(U|nuTilda)Final" { $U; relTol 0; }
    %s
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
""" % (NUTILDA_MINITER, outer, pref))
        if model == "sa":
            body = "simulationType RAS;\nRAS { RASModel SpalartAllmaras; turbulence on; printCoeffs on; }\n"
        else:
            delta = ("delta IDDESDelta;\n    IDDESDeltaCoeffs { hmax maxDeltaxyz; maxDeltaxyzCoeffs { } }"
                     if kind(model) == "iddes" else "delta maxDeltaxyz;\n    maxDeltaxyzCoeffs { }")
            body = ("simulationType LES;\nLES\n{\n    LESModel %s;\n    turbulence on;\n    printCoeffs on;\n"
                    "    %s\n    %sCoeffs {%s }\n}\n" % (BF_MODELS[model], delta, BF_MODELS[model], coeffs(model)))
        (d / "constant" / "turbulenceProperties").write_text(common.header("dictionary", "turbulenceProperties") + body)
        cd = d / "system" / "controlDict"
        common.set_keys(cd, application="pimpleFoam", startTime=0, deltaT=dt, endTime=T_END,
                        writeControl="runTime", writeInterval=1.0, purgeWrite=2, writePrecision=12,
                        timePrecision=8)
        t = cd.read_text()
        i = t.index("functions")
        i = t.index("{", i) + 1
        cd.write_text(t[:i] + """
    average
    {
        type fieldAverage; libs (fieldFunctionObjects);
        timeStart %g; writeControl writeTime;
        fields ( U { mean on; prime2Mean off; base time; } nut { mean on; prime2Mean off; base time; } );
    }
""" % T_AVG + t[i:])
    common.sh("decomposePar -force", d, "log.decomposePar")
    common.sh("pimpleFoam", d, "log.pimpleFoam", np_=np_)


def wall_distance(P):
    """distance of the points P (n x 2) to the airfoil (the generator's NACA 0012, 40001 cosine-spaced
    points per side): the wall distance of the body-fitted cell centres"""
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


def coefficients(d, dz):
    """time (or iteration) and C_l, C_d (pressure + viscous) of postProcessing/ibmForces, restarts joined"""
    rows = []
    ibm = (d / "postProcessing" / "ibmForces").is_dir()
    base = d / "postProcessing" / ("ibmForces" if ibm else "forces")
    for t in sorted(base.iterdir(), key=lambda p: float(p.name)):
        for line in (t / ("forces.dat" if ibm else "force.dat")).read_text().splitlines():
            if line.startswith("#") or not line.strip():
                continue
            v = [float(x) for x in re.sub(r"[()]", " ", line).split()]
            # immersed: time, pressure, viscous; forces function object: time, total, pressure, viscous
            rows.append([v[0], v[1] + v[4], v[2] + v[5]] if ibm else [v[0], v[1], v[2]])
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


def bf_wall_shear(st, dirs):
    """the time-mean wall shear of wall-resolved body-fitted runs, summed over the airfoil faces at
    0.05 < x < 0.95 per side: nu |U_t| / d of UMean in the wall cell (y+ ~ 1, the viscous sublayer),
    n and d from the face centre to the cell centre. Only the ratio between runs on the same mesh is
    used (the immersed tau_ratio: ibmWallShearMean of the same wall cells)"""
    if not (st / "0" / "C").exists():
        common.sh("postProcess -func 'writeCellCentres' -time 0", st, "log.C")
    C, Cb = read_field(st / "0" / "C")
    C, Cf = np.asarray(C)[:, :2], np.asarray(Cb["airfoil"])[:, :2]
    pm = st / "constant" / "polyMesh"
    m = re.search(r"airfoil\s*\{[^}]*nFaces\s+(\d+);\s*startFace\s+(\d+);", (pm / "boundary").read_text())
    nf, s0 = int(m.group(1)), int(m.group(2))
    t = (pm / "owner").read_text()
    assert re.search(r"format\s+ascii;", t), "owner: ascii expected"
    t = re.sub(r"//.*", "", t[t.index("}", t.index("FoamFile")) + 1:])
    cells = np.array(t[t.index("(") + 1:t.rindex(")")].split(), dtype=int)[s0:s0 + nf]
    r = C[cells] - Cf
    d = np.linalg.norm(r, axis=1)
    n = r/d[:, None]
    chord = (Cf[:, 0] > 0.05) & (Cf[:, 0] < 0.95)
    out = {}
    for k, dk in dirs.items():
        U = np.asarray(read_field(times(dk)[-1] / "UMean")[0])[cells, :2]
        tw = np.linalg.norm(U - (U*n).sum(1)[:, None]*n, axis=1)/d
        out[k] = {side: float(tw[chord & s].sum()) for side, s in (("upper", Cf[:, 1] > 0), ("lower", Cf[:, 1] < 0))}
    return out


def evaluate_bf(root, prefix="bf"):
    """the body-fitted control: forces of SA and the hybrid models, the LES region at the start, the
    boundary-layer eddy viscosity of the time means against SA's"""
    dz, models = BFS[prefix][1], BFS[prefix][6]
    o = {}
    _, cl, cd = coefficients(root / ("%s_steady" % prefix), dz)
    o["steady"] = {"Cl": float(cl[-1]), "Cd": float(cd[-1]), "iterations": len(cl)}
    for model in models:
        d = root / ("%s_%s" % (prefix, model))
        if not (d / "log.pimpleFoam").exists():
            continue
        t, cl, cd = coefficients(d, dz)
        w = t >= T_AVG
        o[model] = {"Cl": float(cl[w].mean()), "Cd": float(cd[w].mean()),
                    "Cl_ptp": float(np.ptp(cl[w])), "Cd_ptp": float(np.ptp(cd[w])), "t_end": float(t[-1])}
    sa = root / ("%s_sa" % prefix)
    for model in [m for m in models if m != "sa"]:
        ds = root / ("%s_%s_start" % (prefix, model))
        if model not in o or not ds.exists():
            continue
        common.sh("postProcess -func 'writeCellCentres' -time 0", ds, "log.C")
        common.sh("postProcess -func 'writeCellVolumes' -time 0", ds, "log.V")
        C = np.asarray(read_field(ds / "0" / "C")[0])[:, :2]
        V = np.asarray(read_field(ds / "0" / "V")[0])
        y = wall_distance(C)
        nut0 = np.asarray(read_field(times(root / ("%s_steady" % prefix))[-1] / "nut")[0])
        reg = np.asarray(read_field(times(ds)[-1] / "regions")[0]) > 0.5
        bl0 = (C[:, 0] > 0) & (C[:, 0] < 1) & (y < BL_Y) & (nut0 > BL_NUT*NU)
        mean, tau = {}, {}
        if "sa" in o and o["sa"]["t_end"] >= T_END - 1e-9 and o[model]["t_end"] >= T_END - 1e-9:
            dirs = {"sa": sa, model: root / ("%s_%s" % (prefix, model))}
            for k, dk in dirs.items():
                common.sh("reconstructPar -latestTime -fields '(nutMean UMean)'", dk, "log.reconstructPar")
                mean[k] = np.asarray(read_field(times(dk)[-1] / "nutMean")[0])
            if BFS[prefix][5] == "wr":
                tau = bf_wall_shear(root / ("%s_steady" % prefix), dirs)
        for side, s in (("upper", C[:, 1] > 0), ("lower", C[:, 1] < 0)):
            b0 = bl0 & s
            o[model]["region_start_" + side] = float(np.average(reg[b0], weights=nut0[b0]))
            if mean:
                # as the immersed runs' nut_ratio: the layer of the SA time mean, volume weighted
                b = (C[:, 0] > 0) & (C[:, 0] < 1) & (y < BL_Y) & (mean["sa"] > BL_NUT*NU) & s
                o[model]["nut_ratio_" + side] = float((mean[model][b]*V[b]).sum()/(mean["sa"][b]*V[b]).sum())
            if tau:
                o[model]["tau_ratio_" + side] = float(tau[model][side]/tau["sa"][side])
        onset = {}
        up = (C[:, 1] > 0) & (y < BL_Y)
        for x0 in STATIONS:
            # cells of the wall-normal grid line nearest x0: the surface point nearest each cell
            col = up & (np.abs(C[:, 0] - x0) < 1e-3)
            delta = y[col & (nut0 > BL_NUT*NU)].max()
            l = y[col & reg & (y < delta)]
            onset["%g" % x0] = float(l.min()/delta) if len(l) else 1.0
        o[model]["les_onset"] = onset
    return o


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
            y = np.asarray(read_field(times(ctx.root / ("%s_ywall" % mesh))[-1] / "dTilda")[0])
            full = sa["alpha"] >= 1
            wall = sa["ibmWallShearMean"] > 0
            chord = (C[:, 0] > 0.05) & (C[:, 0] < 0.95)
            st = ctx.root / ("%s_steady" % mesh)
            nut0 = np.asarray(read_field(times(st)[-1] / "nut")[0])         # the SA start
            bl0 = full & (C[:, 0] > 0) & (C[:, 0] < 1) & (y < BL_Y) & (nut0 > BL_NUT*NU)
            bl = full & (C[:, 0] > 0) & (C[:, 0] < 1) & (y < BL_Y) & (sa["nutMean"] > BL_NUT*NU)
            o["bl_cells"] = int(bl0.sum())
            # the wall-normal column at x0: every cell whose x-extent holds x0 (h from the cell volume
            # of the one-cell slab). Not the grid line nearest x0: on the refined wr mesh that line
            # holds only the finest near-wall band (no cell reached the layer edge: crash on HK2,
            # 2026-12-06), on wf only the uniform band, not the graded cells above it
            h = np.sqrt(sa["V"]/dz)
            for model in [m for m in MODELS if m != "sa"]:
                if model not in F:
                    continue
                m = F[model]
                ds = ctx.root / ("%s_%s_start" % (mesh, model))
                dT0 = np.asarray(read_field(times(ds)[-1] / "dTilda")[0])
                les0 = dT0 < LES_CUT*y
                for side, s in (("upper", C[:, 1] > 0), ("lower", C[:, 1] < 0)):
                    b0, b = bl0 & s, bl & s
                    o[model]["les_start_" + side] = float(np.average(les0[b0], weights=nut0[b0]))
                    o[model]["region_start_" + side] = float(np.average(dT0[b0] < y[b0], weights=nut0[b0]))
                    o[model]["les_mean_" + side] = float(np.average(m["dTildaMean"][b] < LES_CUT*y[b],
                                                                    weights=sa["nutMean"][b]))
                    o[model]["nut_ratio_" + side] = float((m["nutMean"][b]*sa["V"][b]).sum()
                                                          / (sa["nutMean"][b]*sa["V"][b]).sum())
                    c = wall & chord & s
                    o[model]["tau_ratio_" + side] = float(m["ibmWallShearMean"][c].sum()
                                                          / sa["ibmWallShearMean"][c].sum())
                onset = {}
                for x0 in STATIONS:
                    col = (C[:, 0] - h/2 <= x0) & (x0 < C[:, 0] + h/2) & (C[:, 1] > 0) & full & (y < BL_Y)
                    delta = y[col & (nut0 > BL_NUT*NU)].max()
                    l = y[col & les0 & (y < delta)]
                    onset["%g" % x0] = float(l.min()/delta) if len(l) else 1.0
                o[model]["les_onset"] = onset
        out[mesh] = o
    for prefix in BFS:
        if (ctx.root / ("%s_steady" % prefix)).exists():
            out[prefix] = evaluate_bf(ctx.root, prefix)
    res.data["cases"] = out
    ctl = {}                                    # the controls' ratios to their SA, for SAME_GRID
    for prefix in [p for p in BFS if p in out]:
        o = out.pop(prefix)
        for model in [k for k in o if k in BF_MODELS and k != "sa" and "sa" in o]:
            m = o[model]
            if min(m["t_end"], o["sa"]["t_end"]) < T_END - 1e-9:
                continue
            r = {"Cl": m["Cl"]/o["sa"]["Cl"] - 1, "Cd": m["Cd"]/o["sa"]["Cd"] - 1}
            for side in ("upper", "lower"):
                for q in ("nut", "tau"):
                    if "%s_ratio_%s" % (q, side) in m:
                        r["%s_%s" % (q, side)] = m["%s_ratio_%s" % (q, side)] - 1
            ctl[(prefix, model)] = r
        st = o["steady"]
        im = BFS[prefix][5]                     # the immersed mesh it is compared with
        res.report("%s SA steady: C_l vs TMR body-fitted - 1" % prefix, st["Cl"]/BF_REF["Cl"] - 1,
                   note="snapped Cartesian mesh (the immersed %s mesh), Spalding: C_l %.4f, C_d %.5f"
                   % (im, st["Cl"], st["Cd"]))
        if "sa" in o:
            res.report("%s SA transient vs steady: C_l - 1" % prefix, o["sa"]["Cl"]/st["Cl"] - 1,
                       note="C_d %+.3g %%; peak-to-peak C_l %.2g" % (100*(o["sa"]["Cd"]/st["Cd"] - 1), o["sa"]["Cl_ptp"]))
        for model in [k for k in BFS[prefix][6] if k != "sa" and k in o and "sa" in o]:
            m = o[model]
            res.report("%s %s vs SA: C_l - 1" % (prefix, LABEL[model]), m["Cl"]/o["sa"]["Cl"] - 1,
                       note="stock models, snapped Cartesian mesh; peak-to-peak %.2g (SA %.2g)"
                       % (m["Cl_ptp"], o["sa"]["Cl_ptp"]))
            res.report("%s %s vs SA: C_d - 1" % (prefix, LABEL[model]), m["Cd"]/o["sa"]["Cd"] - 1,
                       note="peak-to-peak %.2g (SA %.2g)" % (m["Cd_ptp"], o["sa"]["Cd_ptp"]))
            if "region_start_upper" not in m:
                continue
            for side in ("upper", "lower"):
                res.report("%s %s: LES-region share of the boundary layer at the start, %s" % (prefix, LABEL[model], side),
                           m["region_start_" + side], note="DESModelRegions (dTilda < y), nut-weighted, "
                           "cells with nut_SA > %g nu; immersed (%s): %s" % (BL_NUT, im, ", ".join(
                               "%s %.3g" % (LABEL[k], out.get(im, {}).get(k, {}).get("region_start_" + side, float("nan")))
                               for k in dict.fromkeys((model, kind(model))))))
                if "nut_ratio_" + side in m:
                    res.report("%s %s: boundary-layer eddy viscosity / SA - 1, %s" % (prefix, LABEL[model], side),
                               m["nut_ratio_" + side] - 1, note="time means, cell-volume weighted; immersed (%s) %.3g"
                               % (im, out.get(im, {}).get(model, {}).get("nut_ratio_" + side, float("nan")) - 1))
                if "tau_ratio_" + side in m:
                    res.report("%s %s: wall shear / SA - 1, %s" % (prefix, LABEL[model], side),
                               m["tau_ratio_" + side] - 1, note="time means, nu |U_t| / d of the wall cells, "
                               "0.05 < x < 0.95; immersed (%s) %.3g"
                               % (im, out.get(im, {}).get(model, {}).get("tau_ratio_" + side, float("nan")) - 1))
            res.report("%s %s: LES onset in the upper layer at the start / its thickness" % (prefix, LABEL[model]),
                       min(m["les_onset"].values()), note="DESModelRegions at x = %s: %s" % (
                           ", ".join(m["les_onset"]), ", ".join("%.2f" % v for v in m["les_onset"].values())))
        res.data["cases"][prefix] = o
    for mesh, o in out.items():
        if mesh in BFS:   # reported above (res.data["cases"] is out)
            continue
        st = o["steady"]
        res.report("%s SA steady: C_l vs body-fitted - 1" % mesh, st["Cl"]/BF_REF["Cl"] - 1,
                   note="C_l %.4f, C_d %.5f (body-fitted %.4f, %.5f); context, V8" % (
                       st["Cl"], st["Cd"], BF_REF["Cl"], BF_REF["Cd"]))
        if "sa" in o:
            res.report("%s SA transient vs steady: C_l - 1" % mesh, o["sa"]["Cl"]/st["Cl"] - 1,
                       note="C_d %+.3g %%" % (100*(o["sa"]["Cd"]/st["Cd"] - 1)))
        for model in [m for m in MODELS if m != "sa"]:
            if model not in o or "sa" not in o:
                continue
            m, sa = o[model], o["sa"]
            ref = ctl.get((SAME_GRID.get(mesh), model))
            def check(name, value, tol, note, key=None):
                """gate |value| for the enhanced shielding, REPORT the signed value otherwise; on a
                SAME_GRID mesh the quantities with a key are gated against the body-fitted control"""
                if model in ZDES and key is not None and mesh in SAME_GRID:
                    if ref is not None and key in ref and key in SAME_GRID_REPORT.get(mesh, ()):
                        res.report("%s, immersed - body-fitted" % name, value - ref[key],
                                   note=note + "; immersed %+.3g, body-fitted (%s, stock) %+.3g; REPORT: the "
                                   "control's leading edge turns turbulent at this dt (Courant 13.9), not at "
                                   "Courant 1 (SAME_GRID_REPORT)" % (value, SAME_GRID[mesh], ref[key]))
                    elif ref is not None and key in ref:
                        res.le("|%s, immersed - body-fitted|" % name, abs(value - ref[key]), tol,
                               note + "; immersed %+.3g, body-fitted (%s, stock) %+.3g"
                               % (value, SAME_GRID[mesh], ref[key]))
                    else:
                        res.report(name, value, note=note + "; no body-fitted control of this model on the grid")
                elif model in ZDES:
                    res.le("|%s|" % name, abs(value), tol, note + "; signed %+.3g" % value)
                else:
                    res.report(name, value, note=note)
            check("%s %s vs SA: C_l - 1" % (mesh, LABEL[model]), m["Cl"]/sa["Cl"] - 1, TOL_CL,
                  "mean over t %g-%g; peak-to-peak %.2g (SA %.2g)" % (T_AVG, T_END, m["Cl_ptp"], sa["Cl_ptp"]),
                  "Cl")
            check("%s %s vs SA: C_d - 1" % (mesh, LABEL[model]), m["Cd"]/sa["Cd"] - 1, TOL_CD,
                  "peak-to-peak %.2g (SA %.2g)" % (m["Cd_ptp"], sa["Cd_ptp"]), "Cd")
            if "les_start_upper" in m:
                for side in ("upper", "lower"):
                    check("%s %s: LES-mode share of the boundary layer at the start, %s" % (mesh, LABEL[model], side),
                          m["les_start_" + side], TOL_LES,
                          "one step from the SA state, nut-weighted, cells with nut_SA > %g nu; time mean %.3g"
                          % (BL_NUT, m["les_mean_" + side]))
                    check("%s %s: boundary-layer eddy viscosity / SA - 1, %s" % (mesh, LABEL[model], side),
                          m["nut_ratio_" + side] - 1, TOL_NUT, "time means, cell-volume weighted", "nut_" + side)
                    check("%s %s: wall shear / SA - 1, %s" % (mesh, LABEL[model], side),
                          m["tau_ratio_" + side] - 1, TOL_TAU, "time means summed over the wall cells, 0.05 < x < 0.95",
                          "tau_" + side)
                res.report("%s %s: LES onset in the upper layer at the start / its thickness" % (mesh, LABEL[model]),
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
        probes = [(k, k + "_start", False) for k in ks if not k.endswith("_sa")] + \
                 [("%s_ddes" % mesh, "%s_ywall" % mesh, True)]
        common.pmap(lambda p: start(ctx.root / p[0], ctx.root / p[1], np_, p[2]), probes,
                    max(1, ctx.jobs // np_))
        keys += ks
    bf_steady(ctx.root / "bf_steady", ctx.root / "wf_steady")
    common.pmap(lambda m: bf_transient(ctx.root / "bf_steady", ctx.root / ("bf_" + m), m), list(BF_MODELS),
                max(1, ctx.jobs // BF[3]))
    for m in BF_MODELS:
        if m != "sa":
            start(ctx.root / ("bf_" + m), ctx.root / ("bf_%s_start" % m), BF_NP.get(m, BF[3]), regions=True)
    if ctx.tier2:
        np_ = BFS["bfwr"][3]
        bf_steady(ctx.root / "bfwr_steady", ctx.root / "wr_steady", "bfwr")
        common.pmap(lambda m: bf_transient(ctx.root / "bfwr_steady", ctx.root / ("bfwr_" + m), m, "bfwr"),
                    list(BFS["bfwr"][6]), max(1, ctx.jobs // np_))
        for m in BFS["bfwr"][6]:
            if m != "sa":
                start(ctx.root / ("bfwr_" + m), ctx.root / ("bfwr_%s_start" % m), np_, regions=True)
    evaluate(ctx, res, keys)
