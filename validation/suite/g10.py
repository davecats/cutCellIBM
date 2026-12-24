"""G10 turbulence model with moving bodies: the oscillating cylinder (tutorials/oscillatingCylinder,
prescribed motion, cells change status every few steps) with ibmSpalartAllmaras (nu 0.01). The
model state depends on the geometry only through the wall distance, which must follow the body:
a run restarted at t = 2.5 (its wall distance computed from the geometry at 2.5) and the
continuous run agree one step later to the precision of the written restart state. With the
wall distance of the first geometry (before 69fa1cf) the run crashed at t 0.875 (FPE in the SA
function fw); with it frozen after the first step nuTilda differed by 63 %."""
import re
import shutil

import numpy as np

import common
from foamio import read_field

ID, KIND, TIER = "G10", "gate", 0
TITLE = "turbulence model with moving bodies: wall distance follows the geometry"
STRESSES, RELIES = ["K9", "K12"], ["G7"]
REGRESSION = None   # self-consistency, no baseline

SRC = common.TUTORIALS / "oscillatingCylinder"
T_RESTART, T_END = "2.5", "2.525"
TOL = 1e-9          # relative to max |field|; observed ~3e-12 (12 written digits)


def setup(d):
    common.set_keys(d / "constant" / "transportProperties", nu=0.01)
    (d / "constant" / "turbulenceProperties").write_text(
        common.header("dictionary", "turbulenceProperties")
        + "simulationType RAS;\nRAS { RASModel ibmSpalartAllmaras; turbulence on; printCoeffs on; }\n")
    bc = ("{ left { type cyclic; } right { type cyclic; } bottom { type cyclic; } "
          "top { type cyclic; } frontAndBack { type empty; } }")
    for f, v in (("nuTilda", 0.03), ("nut", 0)):
        (d / "0" / f).write_text(common.header("volScalarField", f)
                                 + "dimensions [0 2 -1 0 0 0 0];\ninternalField uniform %g;\n"
                                 "boundaryField %s\n" % (v, bc))
    s = d / "system" / "fvSchemes"
    t = s.read_text()
    t = t.replace("div(phi,U) Gauss linear;",
                  "div(phi,U) Gauss linear; div(phi,nuTilda) bounded Gauss linearUpwind grad(nuTilda); "
                  "div((nuEff*dev2(T(grad(U))))) Gauss linear;")
    assert "div(phi,nuTilda)" in t
    s.write_text(t + "\nwallDist { method ibmLevelSet; }\n")
    s = d / "system" / "fvSolution"
    t, n = re.subn(r"(\n\s*UFinal[^\n]*\n)", r"\1    nuTilda { $U; }\n    nuTildaFinal { $U; }\n",
                   s.read_text(), count=1)
    assert n == 1
    s.write_text(t)
    common.set_keys(d / "system" / "controlDict", libs="(cutCellIBMTurbulence)", endTime=T_END,
                    writeControl="timeStep", writeInterval=1, purgeWrite=2)


def run(ctx, res):
    a = common.copy_case(SRC, ctx.root / "continuous")
    setup(a)
    for cmd in ("blockMesh", "ibmSetGeometry", "ibmPimpleFoam"):
        common.sh(cmd, a, "log." + cmd)
    b = ctx.root / "restart"
    if not (b / T_END).exists():
        b.mkdir(parents=True, exist_ok=True)
        for x in ("constant", "system", T_RESTART):
            shutil.copytree(a / x, b / x, dirs_exist_ok=True)
        common.set_keys(b / "system" / "controlDict", startFrom="latestTime")
    common.sh("ibmPimpleFoam", b, "log.ibmPimpleFoam")
    m = {}
    for f in ("nuTilda", "nut", "U"):
        fa = np.asarray(read_field(a / T_END / f)[0])
        fb = np.asarray(read_field(b / T_END / f)[0])
        m["d_" + f] = float(np.abs(fa - fb).max()/max(np.abs(fa).max(), 1e-300))
    res.data["metrics"] = m
    note = "continuous run vs restart at t %s, at t %s" % (T_RESTART, T_END)
    res.le("nuTilda: max |continuous - restart| / max |nuTilda|", m["d_nuTilda"], TOL, note)
    res.le("nut: max |continuous - restart| / max |nut|", m["d_nut"], TOL, note)
    res.report("U: max |continuous - restart| / max |U|", m["d_U"], note=note)
