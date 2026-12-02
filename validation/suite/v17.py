"""V17 IDDES plane channel at Re_tau = 2003 (Hoyas & Jimenez 2006 DNS), body-fitted vs immersed walls.

Periodic channel 2 pi x 2 x pi (half-height 1), bulk velocity 1 held by the mean-velocity force,
nu = 2.296e-5 (U_b+ = 21.748 of the DNS: u_tau = 0.04598). SA-IDDES (Shur et al. 2008) in its
wall-modelled LES branch: RANS near the wall, resolved turbulence above it.

  wr: wall-resolved graded mesh (first cell 5e-4, y+ 1, 64 cells per half-height), dx = 0.1,
      dz = 0.05: body-fitted (stock pimpleFoam + SpalartAllmarasIDDES, wallDist meshWave) and
      immersed planes on grid faces (offset 0) and cut at fluid fraction 0.3 (ibmPimpleFoam +
      ibmSpalartAllmarasIDDES, linked cut cells).
  wf: uniform isotropic cells 0.05 (y+ about 100 at the first cell): body-fitted with the
      Spalding wall function and immersed planes cut at 0.3 with the IBM wall law (the setting
      of the vehicle cases).

Statistics: the driving gradient G = u_tau^2 (time mean over the averaging window) and the
plane-averaged mean velocity (fieldAverage) against the DNS profile; resolved Reynolds shear
stress. Tolerances are set with the user after the first runs (all REPORT until then)."""
import re
import shutil
import subprocess
import sys

import numpy as np

import common
from foamio import read_field
import g11

ID, KIND, TIER = "V17", "validation", 2
TITLE = "IDDES channel Re_tau 2003: immersed vs body-fitted walls, DNS"
STRESSES, RELIES = ["K9", "K12", "K13"], ["G11", "V7"]
REGRESSION = None

GEN = common.TUTORIALS / "turbulence" / "channelSA" / "makeCase.py"
DNS = common.VALIDATION / "data" / "channel_hj2006" / "Re2000.prof"
NU = 2.296e-5
RE_TAU, UB_PLUS = 2003.0, 21.748
LX, LZ = 2*np.pi, np.pi
T_START, T_END = 60.0, 260.0            # averaging window [T_START, T_END] (bulk time units h/U_b)

CASES = {
    #  name       kind   mesh args                         offset  dt      nx   nz   np
    "wr_bf":   ("bf",  ["--mesh", "wr", "--nh", "64", "--h1", "5e-4"], None,  0.02,   63,  63,  16),
    "wr_ibm0": ("ibm", ["--mesh", "wr", "--nh", "64", "--h1", "5e-4"], "0",   0.02,   63,  63,  16),
    "wr_ibm3": ("ibm", ["--mesh", "wr", "--nh", "64", "--h1", "5e-4"], "0.3", 0.02,   63,  63,  16),
    "wf_bf":   ("bf",  ["--mesh", "wf", "--nh", "20", "--h1", "0.05"], None,  0.0125, 126, 63,  16),
    "wf_ibm3": ("ibm", ["--mesh", "wf", "--nh", "20", "--h1", "0.05"], "0.3", 0.0125, 126, 63,  16),
}


def schemes(d, ibm):
    lap = "cutCellCorrected" if ibm else "corrected"
    (d / "system" / "fvSchemes").write_text(common.header("dictionary", "fvSchemes") + """
ddtSchemes      { default backward; }
gradSchemes     { default Gauss linear; }
divSchemes
{
    default         none;
    div(phi,U)      Gauss LUST grad(U);
    div(phi,nuTilda) Gauss linearUpwind grad(nuTilda);
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear %s; }
interpolationSchemes { default linear; }
snGradSchemes   { default %s; }
wallDist        { method %s; nRequired true; }
""" % (lap, lap, "ibmLevelSet" if ibm else "meshWave"))


def solution(d, pref, ibm):
    """immersed: linked cells need an incomplete-Cholesky smoother for the pressure (GAMG with
    Gauss-Seidel stalls on the linked pairs: 1000 iterations at 4e-4 in the first smoke test)
    and the linkedGroup wrapper for groups split over processors (README section 4); U and
    nuTilda with PBiCGStab, the safe choice for time-accurate runs. Body-fitted: the same
    solvers without the wrapper"""
    def pre(base):
        return "{ preconditioner linkedGroup; base %s; }" % base if ibm else base
    gamg = "{ preconditioner GAMG; smoother DICGaussSeidel; nCellsInCoarsestLevel 10; tolerance 0; relTol 0.01; }"
    (d / "system" / "fvSolution").write_text(common.header("dictionary", "fvSolution") + """
solvers
{
    p { solver PCG; preconditioner %s; tolerance 1e-7; relTol 0.01; }
    pFinal { $p; relTol 0; }
    "(U|nuTilda)" { solver PBiCGStab; preconditioner %s; tolerance 1e-8; relTol 0; }
    "(U|nuTilda)Final" { $U; }
}
PIMPLE
{
    nOuterCorrectors 1;
    nCorrectors 2;
    nNonOrthogonalCorrectors 0;
%s}
relaxationFactors { equations { ".*" 1; } }
""" % (pre(gamg), pre("DILU"), ("    pRefPoint %s;\n    pRefValue 0;\n" % pref) if pref else ""))


def control(d, app, dt, ibm):
    common.set_keys(d / "system" / "controlDict", application=app, deltaT=dt, endTime=T_END,
                    writeControl="runTime", writeInterval=20, purgeWrite=3, writePrecision=10,
                    timePrecision=8)
    t = (d / "system" / "controlDict").read_text()
    if not ibm:
        t = re.sub(r"libs\s*\([^)]*\);", "", t)
    t += """
functions
{
    average
    {
        type fieldAverage; libs (fieldFunctionObjects);
        timeStart %g; writeControl writeTime;
        fields ( U { mean on; prime2Mean on; base time; } nut { mean on; prime2Mean off; base time; } );
    }
}
""" % T_START
    (d / "system" / "controlDict").write_text(t)


def initial(d):
    """mean profile (Reichardt's law with the DNS u_tau) plus a divergence-free disturbance: the
    curl of a vector potential of a few modes with the envelope (1 - y^2)^2, 0.15 U_b"""
    common.sh("postProcess -func writeCellCentres -time 0", d, "log.C")
    C = np.asarray(read_field(d / "0" / "C")[0])
    x, y, z = C[:, 0], C[:, 1], C[:, 2]
    ut = 1/UB_PLUS

    def up(e):
        yp = e*RE_TAU
        return np.log(1 + 0.4*yp)/0.41 + 7.8*(1 - np.exp(-yp/11) - yp/11*np.exp(-yp/3))
    eta = np.clip(1 - np.abs(y), 0, None)
    e = np.linspace(0, 1, 20001)
    u = up(eta)/np.mean(up(e))                              # bulk velocity 1 (Reichardt's law)
    rng = np.random.default_rng(17)
    U = np.zeros_like(C)
    inside = np.abs(y) < 1
    yy = np.clip(y, -1, 1)
    g = (1 - yy**2)**2
    dg = -4*yy*(1 - yy**2)
    for _ in range(8):
        kx, kz = 2*np.pi/LX*rng.integers(1, 5), 2*np.pi/LZ*rng.integers(1, 5)
        ph = rng.uniform(0, 2*np.pi, 3)
        a = rng.normal(size=3)
        s = np.sin(kx*x + ph[0])*np.sin(kz*z + ph[1])
        sx = kx*np.cos(kx*x + ph[0])*np.sin(kz*z + ph[1])
        sz = kz*np.sin(kx*x + ph[0])*np.cos(kz*z + ph[1])
        # A = a g(y) s(x, z); u = curl A
        A1, A2, A3 = a
        U[:, 0] += A3*dg*s - A2*g*sz
        U[:, 1] += A1*g*sz - A3*g*sx
        U[:, 2] += A2*g*sx - A1*dg*s
    U *= 0.15/max(np.abs(U[inside]).max(), 1e-30)
    U[:, 0] += u
    U[~inside] = 0
    f = d / "0" / "U"
    t = f.read_text()
    body = "\n".join("(%.12g %.12g %.12g)" % tuple(v) for v in U)
    t = re.sub(r"internalField\s+uniform[^;]*;",
               "internalField nonuniform List<vector> %d\n(\n%s\n);" % (len(U), body), t)
    f.write_text(t)


def setup(d, key):
    kind, mesh, off, dt, nx, nz, np_ = CASES[key]
    args = ["--kind", kind] + mesh + (["--offset", off] if off is not None else [])
    subprocess.run([sys.executable, str(GEN), str(d)] + args, check=True, capture_output=True)
    pref = re.search(r"pRefPoint\s+(\([^)]*\));", (d / "system" / "fvSolution").read_text())
    common.set_keys(d / "constant" / "transportProperties", nu=NU)
    g11.vertices_scale(d, LX, LZ)
    f = d / "system" / "blockMeshDict"
    t = f.read_text()
    t, k = re.subn(r"(hex \([\d ]+\)\s*)\(1 (\d+) 1\)", r"\g<1>(%d \2 %d)" % (nx, nz), t)
    assert k >= 1
    m = re.search(r"frontAndBack\s*\{\s*type empty;\s*faces\s*\((.*)\);\s*\}", t)
    faces = re.findall(r"\([\d ]+\)", m.group(1))
    half = len(faces)//2
    t = t.replace(m.group(0), "front { type cyclic; neighbourPatch back; faces (%s); }\n"
                  "    back { type cyclic; neighbourPatch front; faces (%s); }"
                  % (" ".join(faces[:half]), " ".join(faces[half:])))
    f.write_text(t)
    for fld in (d / "0").iterdir():
        if fld.is_file() and "frontAndBack" in fld.read_text():
            fld.write_text(fld.read_text().replace("frontAndBack { type empty; }",
                                                   "front { type cyclic; } back { type cyclic; }"))
    ibm = kind == "ibm"
    schemes(d, ibm)
    solution(d, pref.group(1) if pref else None, ibm)
    g11.model(d, "ibmSpalartAllmarasIDDES" if ibm else "SpalartAllmarasIDDES")
    if not ibm:
        (d / "constant" / "fvOptions").write_text(
            common.header("dictionary", "fvOptions") + "momentumSource { type meanVelocityForce; "
            "selectionMode all; fields (U); Ubar (1 0 0); relaxation 1.0; }\n")
    control(d, "ibmPimpleFoam" if ibm else "pimpleFoam", dt, ibm)
    common.sh("blockMesh", d, "log.blockMesh")
    initial(d)
    # static walls: the linked groups kept on one processor (the link constraint)
    if ibm:
        common.link_zone(d)
    common.write_dict(d / "system" / "decomposeParDict", "dictionary", "decomposeParDict",
                      "numberOfSubdomains %d;\nmethod scotch;\n%s" % (np_, common.LINK_CONSTRAINT if ibm else ""))
    common.sh("decomposePar -force", d, "log.decomposePar")


def plane_average(d, t, field, ibm):
    """mean over x and z of a cell field at the distinct y of the fluid cells; y measured from
    the lower wall (eta = 1 - |y| folded onto one half)"""
    C = np.asarray(read_field(d / "0" / "C")[0])
    v = np.asarray(read_field(d / t / field)[0])
    keep = np.abs(C[:, 1]) < 1
    if ibm:
        a = np.asarray(read_field(d / t / "ibmAlpha")[0]) if (d / t / "ibmAlpha").exists() else None
        if a is not None:
            keep &= a > 0.999
    yv = np.round(C[keep, 1], 9)
    ys = np.unique(yv)
    prof = np.array([v[keep][yv == q].mean(axis=0) for q in ys])
    eta = 1 - np.abs(ys)
    return eta, prof, ys


def evaluate(ctx, res, keys):
    dns = np.loadtxt(DNS, comments="%")
    out = {}
    for key in keys:
        d = ctx.root / key
        ibm = CASES[key][0] == "ibm"
        log = (d / ("log.%s" % ("ibmPimpleFoam" if ibm else "pimpleFoam"))).read_text()
        # per time step its time and the last driving gradient (after the pressure correction)
        tt, gg = [], []
        for it in re.split(r"\nTime = ", log)[1:]:
            g = re.findall(r"pressure gradient = ([-+0-9.eE]+)", it)
            if g:
                tt.append(float(it.split()[0]))
                gg.append(float(g[-1]))
        tt, gg = np.array(tt), np.array(gg)
        n = len(tt)
        w = tt >= T_START
        G = float(gg[w].mean()) if w.any() else float("nan")
        ut = np.sqrt(abs(G))
        out[key] = {"G": G, "u_tau": ut, "Re_tau": ut/NU, "t_end": float(tt[-1]) if n else 0.0}
    res.data["cases"] = out
    ut_dns = 1/UB_PLUS
    for key in keys:
        o = out[key]
        res.report("%s: u_tau / u_tau,DNS - 1" % key, o["u_tau"]/ut_dns - 1,
                   note="mean driving gradient over t %g-%g (reached %g)" % (T_START, T_END, o["t_end"]))
    for a, b in (("wr_ibm0", "wr_bf"), ("wr_ibm3", "wr_bf"), ("wf_ibm3", "wf_bf")):
        if a in out and b in out:
            res.report("%s vs %s: u_tau ratio - 1" % (a, b), out[a]["u_tau"]/out[b]["u_tau"] - 1)


def run(ctx, res):
    keys = list(CASES)

    def one(key):
        d = ctx.root / key
        ibm = CASES[key][0] == "ibm"
        if not (d / "processor0").exists():
            setup(d, key)
        app = "ibmPimpleFoam" if ibm else "pimpleFoam"
        common.sh(app, d, "log." + app, np_=CASES[key][6])
    common.pmap(one, keys, max(1, ctx.jobs // 16))
    evaluate(ctx, res, keys)
