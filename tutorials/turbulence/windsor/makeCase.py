#!/usr/bin/env python3
"""Windsor body (squareback, no wheels) at 2.5 deg yaw in the Loughborough wind tunnel, Re 2.9e6:
case 1 of the Automotive CFD Prediction Workshops (AutoCFD4/5, description v0.7 by G. J. Page).

    makeCase.py CASE --kind ibm --geometry DIR [--finest 5]     immersed, Cartesian mesh with 2:1 levels
    makeCase.py CASE --kind bf  --mesh POLYMESH                 the workshop grid (c1g1), stock models
    makeCase.py CASE --kind ... --from STEADY [--model iddes]   transient started from the steady SA state

Domain and boundary conditions of the workshop: x -5..6, y -0.96..0.96, z 0..1.32 m; only the floor and
the model are walls, the sides and the roof are slip (symmetry); inlet 40 m/s. The model is yawed by
-2.5 deg in the STL (positive side force). DIR holds windsor.stl and pins.stl (closed surfaces; the
four mounting pins count in the forces). Coefficients: area 0.112 m2, velocity and pressure of the
probe at (-2 0 1.3), axes of the yawed model (coefficients.py).

Immersed mesh: background cubes of 76.8 mm refined once by ibmRefineFvMesh (doc/amr.md); h = 76.8 mm /
2^finest at the walls (5: 2.4 mm, 4: 4.8 mm), 2 h below the body and in the near wake (x < 2 m), 4 h
in the far wake (x < 3 m), 9.6 mm on the floor."""
import argparse
import shutil
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[2] / "validation" / "suite")]
import common      # noqa: E402
import geometry    # noqa: E402
import meshes      # noqa: E402
from common import write_dict   # noqa: E402

LO, HI, N = (-5.0, -0.96, 0.0), (6.0, 0.96, 1.32), (143, 25, 17)   # cells 76.9 x 76.8 x 77.6 mm
U, NU = 40.0, 40.0*1.044/2.9e6
NUT_INF = 3*NU                          # free-stream nuTilda: fully turbulent
PROBE = "(-2 0 1.3)"
WALLS = {"ibm": '"floor"', "bf": '".*(Body|Base|Pins|Floor).*"'}
PATCH = {"ibm": ("inlet", "outlet", '"(sides|roof)"'),
         "bf": ('".*CFDWT.In"', '".*CFDWT.Out"', '".*CFDWT.(Left|Right|Roof)"')}


def regions(L):
    """refinement regions of ibmRefineFvMesh, L the finest level"""
    floor = max(L - 2, 3)
    dist = "".join("d%d { type distance; distance %g; level %d; } " % (i, d, L - i)
                   for i, d in enumerate((0.010, 0.035, 0.10, 0.30)))
    box = lambda n, a, b, lev: "%s { type box; min (%g %g %g); max (%g %g %g); level %d; } " % ((n,) + a + b + (lev,))
    return (dist + box("under", (-0.60, -0.25, 0), (0.55, 0.25, 0.05), L - 1)
            + box("wakeNear", (0.45, -0.27, 0), (2.0, 0.27, 0.42), L - 1)
            + box("wakeFar", (2.0, -0.40, 0), (3.0, 0.40, 0.50), L - 2)
            + box("floor", (-5, -0.96, 0), (6, 0.96, 0.03), floor)
            + box("floor2", (-5, -0.96, 0), (6, 0.96, 0.10), floor - 1))


def fields(d, kind):
    inlet, outlet, slip = PATCH[kind]
    f = {"U": ("volVectorField", "[0 1 -1 0 0 0 0]", "uniform (%g 0 0)" % U, "noSlip;",
               "zeroGradient;"),   # not inletOutlet: the ibm solvers evaluate U before phi exists
         "p": ("volScalarField", "[0 2 -2 0 0 0 0]", "uniform 0", "zeroGradient;", "fixedValue; value uniform 0;"),
         "nuTilda": ("volScalarField", "[0 2 -1 0 0 0 0]", "uniform %g" % NUT_INF, "fixedValue; value uniform 0;",
                     "zeroGradient;"),
         "nut": ("volScalarField", "[0 2 -1 0 0 0 0]", "uniform 0", "nutUSpaldingWallFunction; value uniform 0;",
                 "calculated; value uniform 0;")}
    for name, (cls, dims, val, wall, out) in f.items():
        inl = {"p": "zeroGradient;", "nut": "calculated; value uniform 0;"}.get(name, "fixedValue; value %s;" % val)
        write_dict(d / "0" / name, cls, name, "dimensions %s;\ninternalField %s;\nboundaryField\n{\n"
                   "    %s { type %s }\n    %s { type %s }\n    %s { type symmetry; }\n    %s { type %s }\n}\n"
                   % (dims, val, inlet, inl, outlet, out, slip, WALLS[kind], wall))


def ibm_properties(d, wall_function):
    body = {"type": "triSurfaceMesh", "wallType": "noSlip"}
    if wall_function:
        body["wallFunction"] = "spalartAllmaras"
    geometry.ibm_properties(d, {n: dict(body, file='"%s.stl"' % n) for n in ("windsor", "pins")},
                            mergeAlpha=0.5, secondOrder=True, nSubSamples=8)


def numerics(d, kind, steady, dt=None):
    ibm = kind == "ibm"
    lap = "cutCellCorrected" if ibm else "limited corrected 0.5"
    # the convection of the hybrid runs: LUST, as V17 (channel)
    conv = "bounded Gauss linearUpwind grad(U)" if steady else "Gauss LUST grad(U)"
    write_dict(d / "system" / "fvSchemes", "dictionary", "fvSchemes", """
ddtSchemes      { default %s; }
gradSchemes     { default Gauss linear; }
divSchemes
{
    default         none;
    div(phi,U)      %s;
    div(phi,nuTilda) %sGauss linearUpwind grad(nuTilda);
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear %s; }
interpolationSchemes { default linear; }
snGradSchemes   { default %s; }
wallDist        { method %s; }
""" % ("steadyState" if steady else "backward", conv, "bounded " if steady else "", lap, lap,
       "ibmLevelSet" if ibm else "meshWave"))
    gamg = ("{ preconditioner GAMG; smoother DICGaussSeidel; agglomerator algebraicPair; "
            "nCellsInCoarsestLevel 10; tolerance 0; relTol 0.01; }")
    p = "{ preconditioner linkedGroup; base %s; }" % gamg if ibm else gamg
    u = "{ preconditioner linkedGroup; base DILU; }" if ibm else "DILU"
    # tolerances: p in m2/s2, U in m/s, normalised residuals as in the hybrid cases V17, V18
    write_dict(d / "system" / "fvSolution", "dictionary", "fvSolution", """
solvers
{
    p { solver PCG; preconditioner %s; tolerance 1e-7; relTol %s; }
    pFinal { $p; relTol 0; }
    "(U|nuTilda)" { solver PBiCGStab; preconditioner %s; tolerance 1e-9; relTol 0.1; %s}
    "(U|nuTilda)Final" { $U; relTol 0; }
}
SIMPLE { nNonOrthogonalCorrectors 0; consistent yes; residualControl { p 1e-6; U 1e-7; nuTilda 1e-7; } }
PIMPLE { nOuterCorrectors 2; nCorrectors 2; nNonOrthogonalCorrectors 0; }
relaxationFactors { %s }
""" % (p, "0.05" if steady else "0.01", u, "" if steady else "minIter 1; ",
       'fields { p 1; } equations { U 0.7; nuTilda 0.7; }' if steady else 'equations { ".*" 1; }'))


def functions(kind, steady, t_avg):
    f = ("probe { type probes; libs (sampling); fields (U p); probeLocations (%s); writeControl timeStep; "
         "writeInterval 1; }\n" % PROBE)
    if kind == "bf":
        for name, pat in (("body", ".*(Body|Base).*"), ("pins", ".*Pins.*"), ("base", ".*Base.*")):
            f += ('%s { type forces; libs (forces); patches ("%s"); rho rhoInf; rhoInf 1; CofR (0 0 0); '
                  "writeControl timeStep; writeInterval 1; log false; }\n" % (name, pat))
    if not steady:
        mean = "U p nut" + (" ibmWallShear" if kind == "ibm" else "")
        f += ("average { type fieldAverage; libs (fieldFunctionObjects); timeStart %g; writeControl writeTime; "
              "fields ( %s ); }\n" % (t_avg, " ".join("%s { mean on; prime2Mean %s; base time; }"
                                                    % (x, "on" if x in "Up" else "off") for x in mean.split())))
    return "functions\n{\n%s}\n" % f


def turbulence(d, kind, model, hmax="maxDeltaxyz"):
    pre = "ibmSpalartAllmaras" if kind == "ibm" else "SpalartAllmaras"
    if model == "sa":
        s = "simulationType RAS;\nRAS { RASModel %s; turbulence on; printCoeffs on; }\n" % pre
    else:   # stock OpenFOAM v2412 has the enhanced shielding (ZDES2020) for DDES only
        m = pre + {"iddes": "IDDES", "ddes": "DDES"}[model]
        delta = ("delta IDDESDelta;\n    IDDESDeltaCoeffs { hmax %s; %sCoeffs { } }" if model == "iddes"
                 else "delta %s;\n    %sCoeffs { }") % (hmax, hmax)
        s = ("simulationType LES;\nLES\n{\n    LESModel %s;\n    turbulence on;\n    printCoeffs on;\n    %s\n"
             "    %sCoeffs { shielding ZDES2020; }\n}\n" % (m, delta, m))
    write_dict(d / "constant" / "turbulenceProperties", "dictionary", "turbulenceProperties", s)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("case", type=Path)
    ap.add_argument("--kind", choices=("ibm", "bf"), required=True)
    ap.add_argument("--geometry", type=Path, help="ibm: directory of windsor.stl, pins.stl")
    ap.add_argument("--mesh", type=Path, help="bf: polyMesh directory of the workshop grid")
    ap.add_argument("--finest", type=int, default=5, help="ibm: level of the wall cells (76.8 mm/2^finest)")
    ap.add_argument("--from", dest="src", type=Path, help="reconstructed steady case: a transient from its last time")
    ap.add_argument("--model", choices=("sa", "iddes", "ddes"), default="sa")
    ap.add_argument("--delta", choices=("maxDeltaxyz", "SLADelta"), default="maxDeltaxyz",
                    help="LES length; SLADelta (Shur et al. 2015): vorticity oriented, reduced in quasi-2D shear layers")
    ap.add_argument("--iterations", type=int, default=3000)
    ap.add_argument("--dt", type=float, default=1e-4)
    ap.add_argument("--end", type=float, default=1.3, help="transient: end time [s]; L/U = 0.0261 s")
    ap.add_argument("--average", type=float, default=0.3, help="transient: start of the statistics [s]")
    ap.add_argument("--np", type=int, default=64)
    a = ap.parse_args()
    d, steady = a.case, a.src is None
    d.mkdir(parents=True, exist_ok=True)

    if steady:
        write_dict(d / "constant" / "transportProperties", "dictionary", "transportProperties",
                   "transportModel Newtonian;\nnu %r;\n" % NU)
        fields(d, a.kind)
        if a.kind == "ibm":
            (d / "constant" / "triSurface").mkdir(exist_ok=True)
            for n in ("windsor", "pins"):
                shutil.copy2(a.geometry / (n + ".stl"), d / "constant" / "triSurface")
            # the mesh: one laminar iteration of ibmSimpleFoam on the background mesh (meshes.amr)
            geometry.box(d, LO, HI, N, {"inlet": ("patch", ["xmin"]), "outlet": ("patch", ["xmax"]),
                                        "sides": ("symmetry", ["ymin", "ymax"]), "roof": ("symmetry", ["zmax"]),
                                        "floor": ("wall", ["zmin"])})
            geometry.control_dict(d)
            numerics(d, a.kind, True)
            write_dict(d / "constant" / "turbulenceProperties", "dictionary", "turbulenceProperties",
                       "simulationType laminar;\n")
            ibm_properties(d, False)
            common.sh("blockMesh", d, "log.blockMesh")
            print("cells", meshes.amr(d, regions(a.finest), a.finest))
            ibm_properties(d, True)
        else:
            (d / "constant" / "polyMesh").mkdir(exist_ok=True)
            for f in ("points", "faces", "owner", "neighbour", "boundary"):
                shutil.copy2(a.mesh / f, d / "constant" / "polyMesh" / f)
    else:
        for n in ("constant", "0"):
            shutil.copytree(a.src / n, d / n, ignore=shutil.ignore_patterns("polyMesh.background"))
        last = common_latest(a.src)
        for f in ("U", "p", "nuTilda", "nut", "phi"):
            src = [last / (f + e) for e in ("", ".gz") if (last / (f + e)).exists()][0]
            shutil.copy2(src, d / "0" / src.name)
    turbulence(d, a.kind, a.model, a.delta)
    numerics(d, a.kind, steady)
    app = {("ibm", True): "ibmSimpleFoam", ("ibm", False): "ibmPimpleFoam",
           ("bf", True): "simpleFoam", ("bf", False): "pimpleFoam"}[a.kind, steady]
    geometry.control_dict(d, app, endTime=a.iterations if steady else a.end, deltaT=1 if steady else a.dt,
                          extra=('libs ("libcutCellIBMTurbulence.so");\n' if a.kind == "ibm" else "")
                          + functions(a.kind, steady, a.average))
    common.set_keys(d / "system" / "controlDict", writeFormat="binary", startFrom="latestTime",
                    purgeWrite=2, runTimeModifiable="true",
                    **({"writeInterval": 500} if steady else {"writeControl": "runTime", "writeInterval": 0.1}))
    write_dict(d / "system" / "decomposeParDict", "dictionary", "decomposeParDict",
               "numberOfSubdomains %d;\nmethod scotch;\n%s" % (a.np, common.LINK_CONSTRAINT if a.kind == "ibm" else ""))


def common_latest(d):
    from foamio import latest_time
    return Path(d) / latest_time(str(d))


if __name__ == "__main__":
    main()
