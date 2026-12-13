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

Statistics over t 60-260, wall-function runs 60-660 (fieldAverage of U, nut and the modelled stress R):
  u_tau = sqrt(mean G) of the driving gradient, standard error from 8 batch means;
  plane-averaged profiles of full fluid cells per half of the channel (cut cells left out);
  against the DNS: u_tau, U_c / U_b (independent of u_tau) and U+ at y+ 300 (log layer);
  immersed vs body-fitted: u_tau ratio and the largest mean-velocity difference;
  noise and convergence: the difference of the two halves (independent samples of one mean)
  and the outer-layer shear-stress balance resolved + modelled + viscous = u_tau^2 (1 - eta).
Gates (user 2026-12-03): TOL_UTAU, TOL_PROFILE (wall-resolved pairs), TOL_BALANCE (runs with R averaged)."""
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
# the wall-function runs average to t 660 (user, 2026-12-13): over 60-260 their outer-layer balance was
# sampling noise (halves of the stock run 0.03 / 0.12; t 260-660 alone 0.029 stock, 0.011 immersed)
T_END_WF = 660.0


def t_end(key):
    """the end of the averaging window of a case"""
    return T_END_WF if key.startswith("wf") else T_END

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


def control(d, app, dt, ibm, end=T_END):
    common.set_keys(d / "system" / "controlDict", application=app, deltaT=dt, endTime=end,
                    writeControl="runTime", writeInterval=20, purgeWrite=3, writePrecision=10,
                    timePrecision=8)
    t = (d / "system" / "controlDict").read_text()
    if not ibm:
        t = re.sub(r"libs\s*\([^)]*\);", "", t)
    # the modelled stress R of the turbulence model is averaged itself: nutMean dUMean/dy misses the
    # correlation of eddy-viscosity and strain fluctuations, 7-12 % of u_tau^2 where the wall law
    # hands over to the resolved stress (first runs, 51de2e5); with RMean the balance closes up to
    # the statistics
    t += """
functions
{
    modelStress
    {
        type turbulenceFields; libs (fieldFunctionObjects);
        fields (R); executeControl timeStep; writeControl none;
    }
    average
    {
        type fieldAverage; libs (fieldFunctionObjects);
        timeStart %g; writeControl writeTime;
        fields ( U { mean on; prime2Mean on; base time; } nut { mean on; prime2Mean off; base time; }
                 %s { mean on; prime2Mean off; base time; } );
    }
}
""" % (T_START, R_MODEL)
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
    control(d, "ibmPimpleFoam" if ibm else "pimpleFoam", dt, ibm, t_end(key))
    common.sh("blockMesh", d, "log.blockMesh")
    initial(d)
    # static walls: the linked groups kept on one processor (the link constraint)
    if ibm:
        common.link_zone(d)
    else:
        common.stiff_zone(d)
    common.write_dict(d / "system" / "decomposeParDict", "dictionary", "decomposeParDict",
                      "numberOfSubdomains %d;\nmethod scotch;\n%s"
                      % (np_, common.LINK_CONSTRAINT if ibm else common.STIFF_CONSTRAINT))
    common.sh("decomposePar -force", d, "log.decomposePar")


# gates (user 2026-12-03): immersed vs body-fitted u_tau (~5 standard errors of the first runs),
# wall-resolved mean-velocity difference (wall-law pairs REPORT: two wall models), outer-layer stress
# balance once the modelled stress is averaged; the DNS comparisons REPORT (model and resolution
# error, the same for both walls); no regression baseline (each machine gives another realisation)
TOL_UTAU, TOL_PROFILE, TOL_BALANCE = 0.015, 0.015, 0.05
R_MODEL = "turbulenceProperties:R"     # turbulenceFields name of the modelled stress
NB = 8                                  # batches of the averaging window for the standard error
# profile comparisons: the halves and the immersed/body-fitted pairs, at the body-fitted cell centres
PAIRS = (("wr_ibm0", "wr_bf"), ("wr_ibm3", "wr_bf"), ("wf_ibm3", "wf_bf"))
Y_PLUS_LOG = 300.0                      # log-layer probe of U+ against the DNS
ETA_BALANCE = (0.2, 0.9)                # outer layer of the shear-stress balance


def logs(d, app):
    """the solver log of a case, earlier segments first (log.<app>.t<a>-<b> of continued runs)"""
    seg = sorted(d.glob("log.%s.t*-*" % app), key=lambda f: float(f.name.split(".t")[-1].split("-")[0]))
    return "".join(f.read_text() for f in seg + [d / ("log." + app)])


def latest(d):
    """the latest time directory of processor0"""
    ts = [float(x.name) for x in (d / "processor0").iterdir() if re.fullmatch(r"[0-9.e+-]+", x.name)]
    return max(ts) if ts else 0.0


def friction(log, end=T_END):
    """time series of the driving gradient G (the last of each step) and its mean over the averaging
    window; u_tau = sqrt(G) and its standard error from NB batch means of equal duration"""
    tt, gg = [], []
    for it in re.split(r"\nTime = ", log)[1:]:
        g = re.findall(r"pressure gradient = ([-+0-9.eE]+)", it)
        if g:
            tt.append(float(it.split()[0]))
            gg.append(float(g[-1]))
    tt, gg = np.array(tt), np.array(gg)
    w = tt >= T_START
    G = float(gg[w].mean()) if w.any() else float("nan")
    edges = np.linspace(T_START, end, NB + 1)
    bm = np.array([gg[(tt >= a) & (tt < b)].mean() for a, b in zip(edges[:-1], edges[1:])
                   if ((tt >= a) & (tt < b)).any()])
    se = float(np.sqrt(bm).std(ddof=1)/np.sqrt(len(bm))) if len(bm) > 1 else float("nan")
    return {"G": G, "u_tau": float(np.sqrt(abs(G))), "u_tau_se": se, "t_end": float(tt[-1]) if len(tt) else 0.0}


def layers(y, tol=1e-7):
    """cell-centre heights merged into layers: blocks of the graded mesh give the same layer centres
    that differ in the last digits (rounding is not enough: 135 distinct heights for 128 layers),
    and a gradient over such a pair divides by ~1e-10. Each height is replaced by its layer's mean"""
    o = np.argsort(y)
    ys = y[o]
    lab = np.concatenate([[0], np.cumsum(np.diff(ys) > tol)])
    mean = np.bincount(lab, ys)/np.bincount(lab)
    out = np.empty_like(y)
    out[o] = mean[lab]
    return out


def halves(d, t):
    """plane averages (mean over x and z at each distinct cell-centre y) of the mean velocity, the
    resolved shear stress and the mean eddy viscosity, for each half of the channel as functions of
    the wall distance eta = 1 - |y| (walls at y = -1, 1). Only full fluid cells: centres inside the
    channel and, with immersed walls, fluid fraction 1 (0/ibmAlpha; the walls are static). The cut
    cells are left out because their geometric centre is not where their value sits: the generator
    shifts the lattice up by the offset, so offset 0.3 cuts the lower wall cell to fluid fraction 0.3
    (centre in the body) and the upper one to 0.7 (centre in the fluid, 0.0001 from the wall against
    its fluid centroid at 0.000175). Resolved shear stress folded to the lower wall's sign
    (-u'v' > 0); the modelled and viscous stress nu dU/deta - R_xy (lower wall's sign) from the averaged modelled stress
    (runs since its averaging) or (nu + nutMean) dU/deta (the first runs)"""
    C = np.asarray(read_field(d / "0" / "C")[0])
    U = np.asarray(read_field(d / t / "UMean")[0])[:, 0]
    R = np.asarray(read_field(d / t / "UPrime2Mean")[0])
    nut = np.asarray(read_field(d / t / "nutMean")[0])
    fR = d / t / (R_MODEL + "Mean")
    Rm = np.asarray(read_field(fR)[0]) if fR.exists() else None
    keep = np.abs(C[:, 1]) < 1
    if (d / "0" / "ibmAlpha").exists():
        keep &= np.asarray(read_field(d / "0" / "ibmAlpha")[0]) > 1 - 1e-9
    yv = layers(C[keep, 1])
    out = {}
    for name, side in (("lower", -1), ("upper", 1)):
        ys = np.unique(yv[np.sign(yv) == side])
        sel = [yv == q for q in ys]
        eta = 1 - np.abs(ys)
        o = np.argsort(eta)
        u = np.array([U[keep][m].mean() for m in sel])[o]
        uv = np.array([R[keep][m, 1].mean() for m in sel])[o]*side
        nt = np.array([nut[keep][m].mean() for m in sel])[o]
        eta = eta[o]
        tau = (NU + nt)*np.gradient(u, eta)
        if Rm is not None:
            tau = NU*np.gradient(u, eta) + np.array([Rm[keep][m, 1].mean() for m in sel])[o]*side
        out[name] = {"eta": eta, "U": u, "tau_res": uv, "tau_mod": tau, "nut": nt}
    return out, Rm is not None


def _at(h, eta, f="U"):
    """the mean of both halves interpolated at eta (nan outside the sampled range of either)"""
    v = [np.interp(eta, h[k]["eta"], h[k][f], left=np.nan, right=np.nan) for k in ("lower", "upper")]
    return 0.5*(v[0] + v[1])


def evaluate(ctx, res, keys):
    dns = np.loadtxt(DNS, comments="%")
    yp_d, Up_d = dns[:, 1], dns[:, 2]
    out, prof = {}, {}
    for key in keys:
        d = ctx.root / key
        t = "%g" % t_end(key)
        ibm = CASES[key][0] == "ibm"
        o = friction(logs(d, "ibmPimpleFoam" if ibm else "pimpleFoam"), t_end(key))
        o["Re_tau"] = o["u_tau"]/NU
        # the end of the window by name: -latestTime takes the latest reconstructed time when the
        # case directory has one (a continued run keeps the earlier window's end, 260)
        # (and its own log: common.sh skips a command whose log has finished, so a reused case with
        # the log of t 260 would not reconstruct t 660)
        common.sh("reconstructPar -time %s -fields '(UMean UPrime2Mean nutMean %sMean)'" % (t, R_MODEL), d,
                  "log.reconstructPar" + ("" if t_end(key) == T_END else ".t" + t))
        h, o["R_averaged"] = halves(d, t)
        prof[key] = h
        ut, G = o["u_tau"], o["G"]
        # centreline velocity over the bulk velocity (1): independent of the u_tau estimate
        o["Uc"] = float(np.mean([h[k]["U"][-1] for k in h]))
        # log-layer U+ at y+ 300 with the run's own u_tau
        o["Up_log"] = float(_at(h, Y_PLUS_LOG*NU/ut)/ut)
        # outer-layer balance: resolved + modelled + viscous = u_tau^2 (1 - eta) in a converged mean
        dev = []
        for k in h:
            e = h[k]["eta"]
            m = (e >= ETA_BALANCE[0]) & (e <= ETA_BALANCE[1])
            dev.append(np.abs((h[k]["tau_res"][m] + h[k]["tau_mod"][m])/G - (1 - e[m])))
        o["balance"] = float(np.concatenate(dev).max())
        # sampling noise of the profile: the two halves are independent samples of the same mean
        e = h["lower"]["eta"]
        o["dU_halves"] = float(np.nanmax(np.abs(np.interp(e, h["upper"]["eta"], h["upper"]["U"],
                                                          left=np.nan, right=np.nan) - h["lower"]["U"])))
        o["tau_res_peak"] = float(max(h[k]["tau_res"].max() for k in h)/G)
        out[key] = o
    res.data["cases"] = out
    res.data["profiles"] = {k: {s: {f: v for f, v in h[s].items()} for s in h} for k, h in prof.items()}
    res.data["dns"] = {"y_plus": yp_d, "U_plus": Up_d, "uv_plus": dns[:, 10]}
    ut_dns = 1/UB_PLUS
    Uc_dns = float(np.interp(RE_TAU, yp_d, Up_d))/UB_PLUS
    Up_log_dns = float(np.interp(Y_PLUS_LOG, yp_d, Up_d))
    for key in keys:
        o = out[key]
        res.report("%s: u_tau / u_tau,DNS - 1" % key, o["u_tau"]/ut_dns - 1,
                   note="mean driving gradient over t %g-%g (reached %g); standard error %.2g %% (%d batch means)"
                   % (T_START, t_end(key), o["t_end"], 100*o["u_tau_se"]/o["u_tau"], NB))
        res.report("%s: U_c / U_b vs DNS - 1" % key, o["Uc"]/Uc_dns - 1, note="DNS U_c/U_b %.4f" % Uc_dns)
        res.report("%s: U+ at y+ %g - DNS" % (key, Y_PLUS_LOG), o["Up_log"] - Up_log_dns,
                   note="own u_tau; DNS U+ %.2f" % Up_log_dns)
        # the stock wall-function run is the reference, not the subject: REPORT (user, 2026-12-13;
        # 0.052 over t 60-660 against the immersed 0.039)
        gate = o["R_averaged"] and key != "wf_bf"
        (res.le if gate else lambda n, v, tol, note: res.report(n, v, note=note))(
                   "%s: shear-stress balance, max |tau/u_tau^2 - (1 - eta)|" % key, o["balance"], TOL_BALANCE,
                   note="resolved + modelled + viscous, eta %g-%g; %s" % (ETA_BALANCE + (
                       "averaged modelled stress: the deviation is the statistics" if o["R_averaged"] else
                       "modelled stress from the mean eddy viscosity: the deficit includes the correlation "
                       "of eddy-viscosity and strain fluctuations where the modelled part is large",)))
        res.report("%s: mean-velocity difference of the halves / U_b" % key, o["dU_halves"],
                   note="sampling noise of the profile")
    for a, b in PAIRS:
        if a in out and b in out:
            se = np.hypot(out[a]["u_tau_se"]/out[a]["u_tau"], out[b]["u_tau_se"]/out[b]["u_tau"])
            res.rel("%s vs %s: u_tau" % (a, b), out[a]["u_tau"], out[b]["u_tau"], TOL_UTAU,
                    note="combined standard error %.2g %%" % (100*se))
            hb = prof[b]
            e = hb["lower"]["eta"]
            dU = np.abs(_at(prof[a], e) - _at(hb, e))
            i = int(np.nanargmax(dU))
            note = ("" if a.startswith("wr") else "two wall models (Spalding at the first cell, the IBM wall "
                                                   "law): REPORT; ")
            (res.le if a.startswith("wr") else lambda n, v, tol, note: res.report(n, v, note=note))(
                "%s vs %s: max mean-velocity difference / U_b" % (a, b), float(dU[i]), TOL_PROFILE,
                note=note + "at eta %.3g (y+ %.0f), body-fitted cell centres in the range of both; "
                       "rms %.2g" % (e[i], e[i]*RE_TAU, float(np.sqrt(np.nanmean(dU**2)))))


def run(ctx, res):
    keys = list(CASES)

    def one(key):
        d = ctx.root / key
        ibm = CASES[key][0] == "ibm"
        app = "ibmPimpleFoam" if ibm else "pimpleFoam"
        if not (d / "processor0").exists():
            setup(d, key)
        else:
            # a reused case: continue to the end of its window, the earlier log kept as a segment
            t0 = latest(d)
            if t0 >= t_end(key) - 1e-9:
                return
            common.set_keys(d / "system" / "controlDict", endTime=t_end(key), startFrom="latestTime")
            if (d / ("log." + app)).exists() and t0 > 0:
                first = re.search(r"\nTime = (\S+)", (d / ("log." + app)).read_text())
                (d / ("log." + app)).rename(d / ("log.%s.t%g-%g" % (app, float(first.group(1)) if first else 0, t0)))
        common.sh(app, d, "log." + app, np_=CASES[key][6])
    common.pmap(one, keys, max(1, ctx.jobs // 16))
    evaluate(ctx, res, keys)
