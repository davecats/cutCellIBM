"""G11 hybrid RANS-LES models (ibmSpalartAllmarasIDDES, ibmSpalartAllmarasDDES) with immersed walls.

a) RANS limit, exact. The SA plane channel with immersed walls cut at fluid fraction 0.3 (linked
   cut cells, wall-resolved, tutorials/turbulence/channelSA) run transient with ibmPimpleFoam,
   with a single cell of length 4 along the channel (hmax = 4 > 2 half-heights): IDDES with
   fe false has f_B = 1 for y <= 0.5275 hmax, so its blending function is exactly 1 and its
   length scale exactly y; DDES has the LES length psi C_DES Delta above y everywhere, so its
   length scale is exactly y as well. Both must reproduce ibmSpalartAllmaras to the bit (the
   same equation through ibmSpalartAllmarasBase): this checks the wiring of the template (the
   length scale, S-tilde, nut, the solver path of an LES model). IDDES with fe true differs by
   the elevating function only (reported).

b) Immersed wall = body-fitted wall, a priori. A 3-D slab of the same channel (8 x 8 cells of
   0.1 along the walls: the core is in the LES branch, the wall region in the RANS branch),
   once with the walls as mesh patches and once as immersed planes on grid faces (the same
   fluid cells, the immersed mesh extended into the solid). Both run ibmPimpleFoam with
   ibmSpalartAllmarasIDDES (the body-fitted case with an immersed plane far outside the
   domain, so the distance is the meshWave distance to the wall patches) for one step of 1e-9
   from identical fields (a perturbed turbulent profile, divergence-free); dTilda
   (writeLengthScale) is compared cell by cell: the wall distance, hmax and the velocity
   gradient over the fluid in the blending functions. Reported per region (dTilda = y, RANS
   branch; dTilda < y, LES branch). The step changes dTilda by O(dt) (1.1e-9 at dt 1e-7,
   1.1e-11 at 1e-9, 2026-12-02). In addition the IDDES filter width of the immersed case is
   compared with stock OpenFOAM (pimpleFoam, SpalartAllmarasIDDES, wallDist meshWave, whose
   wall normal is the nearest wall face's; ibmLevelSet takes the normalised grad y).

c) Decomposition: the slab of b) with the walls cut at fluid fraction 0.3 (linked cut cells),
   20 steps of IDDES serial and on 4 ranks (2 x 2 along the walls: processor faces through the
   cut cells; 4 slabs across the channel), every solve converged (relTol 0): U, nuTilda, nut,
   dTilda equal to the solver tolerance (with relTol 0.01 in the first pressure corrector the
   decomposition-dependent partial solve gave 8e-8 in U, SA and IDDES alike). The same for a
   curved wall: a cylinder in a periodic 2-D box on 2 x 2 ranks, standard and ZDES2020
   shielding. Along a plane wall a wrong neighbour value of y changes the length of grad y and
   not its direction, which hid finding 63 (the filter width off by 6 % at processor faces).

d) Moving body, restart: G10 (oscillating cylinder, cells change status every few steps) with
   ibmSpalartAllmarasIDDES: continuous run and restart at t 2.5 agree at t 2.525 to the precision
   of the written state (the model state is nuTilda; y, its normal and the filter width are
   recomputed from the geometry). OpenFOAM recomputes the IDDES filter width only when the mesh
   changes: without the update for moving bodies (ibmSpalartAllmarasDES.H, correctFilterWidth)
   the continuous run kept the width of the first geometry, 9.7e-3 in nuTilda against the
   restart (2026-12-02).

e) Enhanced shielding (shielding ZDES2020, Deck & Renard 2020, ibmZDESShielding.H), on the slab of b):
   e1) wiring: with Cd3 0 the second shielding is 1 and f_P = f_d, so DDES and IDDES (fe false
       and true) must give the length scale of the standard shielding (one step from the fields
       of b); a NaN in a sensor would show (0 x NaN).
   e2) against stock OpenFOAM (v2412 and later: SpalartAllmarasDDES, shielding ZDES2020, wallDist meshWave,
       whose normal points into the wall; ours is grad y/|grad y|, away from it) on the
       body-fitted slab: the shielding function f_P (turbulenceFields fd) away from the walls;
       the wall cells differ by construction (|omega| on the wall: the cell value here, the
       wall-gradient extrapolation of fvc::curl in OpenFOAM), reported. The share of cells where
       the second shielding acts (f_P < f_d) is reported to show that the test covers it.
   e3) decomposition: c) with IDDES and ZDES2020 (gradients of |omega| and y over processor
       faces and linked groups), serial vs 4 ranks."""
import re
import shutil
import subprocess
import sys

import numpy as np

import common
from foamio import read_field
import g10

ID, KIND, TIER = "G11", "gate", 0
TITLE = "hybrid RANS-LES (IDDES, DDES): RANS limit = SA to the bit, immersed = body-fitted length scale, enhanced shielding"
STRESSES, RELIES = ["K9", "K12"], ["G10"]
REGRESSION = None   # exact identities and a priori comparisons, no baseline

GEN = common.TUTORIALS / "turbulence" / "channelSA" / "makeCase.py"
NU = 1e-4
TOL_B = 1e-10       # b): relative to max dTilda (1.1e-11 at dt 1e-9; round-off near the walls)
TOL_C = 1e-9        # c): relative to max |field|, every solve converged (U 6e-12, nuTilda 2e-10)
TOL_D = 1e-9        # d): as G10
TOL_DELTA = 1e-12   # b): filter width against stock OpenFOAM, relative (4.5e-15)
TOL_E1 = 1e-14      # e1): ZDES2020 with Cd3 0 = standard shielding, relative to max dTilda
TOL_E2 = 1e-10      # e2): f_P against stock OpenFOAM away from the walls
FD = "turbulenceProperties:fd"
TF = ("functions { tf { type turbulenceFields; libs (fieldFunctionObjects); fields (fd); "
      "writeControl timeStep; writeInterval 1; } }\n")


def make(d, *args):
    subprocess.run([sys.executable, str(GEN), str(d)] + list(args), check=True, capture_output=True)


def to_pimple(d, deltaT, endTime, nWrite):
    """the steady channel case as a transient ibmPimpleFoam case (backward, 2 pressure correctors)"""
    s = d / "system" / "fvSolution"
    t = s.read_text()
    m = re.search(r"pRefPoint\s+(\([^)]*\));", t)
    pref = m.group(1) if m else None
    t = t[:t.index("solvers")]
    t += ("solvers\n{\n"
          "    p { solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0.01; }\n"
          "    pFinal { $p; relTol 0; }\n"
          # PBiCGStab with DILU (user, 2026-12-13): symGaussSeidel stopped at its 1000-sweep cap in
          # every U and nuTilda solve of a) and c) (linked pairs, as in V16). Plain DILU: the stock
          # run of b) shares this dictionary, and the link constraint keeps every group on one rank
          "    \"(U|nuTilda)\" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0.1; }\n"
          "    \"(U|nuTilda)Final\" { $U; relTol 0; }\n}\n"
          "PIMPLE\n{\n    nOuterCorrectors 1;\n    nCorrectors 2;\n    nNonOrthogonalCorrectors 0;\n"
          + ("    pRefPoint %s;\n    pRefValue 0;\n" % pref if pref else "")
          + "}\nrelaxationFactors { equations { \".*\" 1; } }\n")
    s.write_text(t)
    common.set_time_scheme(d, "backward")
    common.set_keys(d / "system" / "controlDict", application="ibmPimpleFoam", deltaT=deltaT,
                    endTime=endTime, writeControl="timeStep", writeInterval=nWrite,
                    writePrecision=17, timePrecision=10)


def model(d, name, **coeffs):
    """constant/turbulenceProperties: the RAS model or an LES model with the IDDES filter width"""
    c = " ".join("%s %s;" % (k, common.foam_value(v)) for k, v in coeffs.items())
    if name == "ibmSpalartAllmaras":
        body = "simulationType RAS;\nRAS { RASModel %s; turbulence on; printCoeffs on; %sCoeffs { %s } }\n" \
               % (name, name, c)
    else:
        body = ("simulationType LES;\nLES\n{\n    LESModel %s;\n    turbulence on;\n    printCoeffs on;\n"
                "    delta IDDESDelta;\n    IDDESDeltaCoeffs { hmax maxDeltaxyz; maxDeltaxyzCoeffs { } }\n"
                "    %sCoeffs { %s }\n}\n" % (name, name, c))
    (d / "constant" / "turbulenceProperties").write_text(common.header("dictionary", "turbulenceProperties")
                                                         + body)


def vertices_scale(d, lx, lz):
    """blockMeshDict: the vertex x and z coordinates 0.2 (the one-cell channel) set to lx, lz"""
    f = d / "system" / "blockMeshDict"
    t = f.read_text()
    i0 = t.index("vertices")
    i1 = t.index(");", i0)

    def fix(m):
        x, y, z = m.group(1), m.group(2), m.group(3)
        x = repr(lx) if float(x) > 0 else x
        z = repr(lz) if float(z) > 0 else z
        return "(%s %s %s)" % (x, y, z)
    num = r"([-+]?[\d.]+(?:[eE][-+]?\d+)?)"
    v = re.sub(r"\(\s*%s\s+%s\s+%s\s*\)" % (num, num, num), fix, t[i0:i1])
    f.write_text(t[:i0] + v + t[i1:])


def slab(d, n, lxz):
    """3-D slab: n x n cells of lxz/n along the walls, periodic in x and z"""
    vertices_scale(d, lxz, lxz)
    f = d / "system" / "blockMeshDict"
    t = f.read_text()
    t, k = re.subn(r"(hex \([\d ]+\)\s*)\(1 (\d+) 1\)", r"\g<1>(%d \2 %d)" % (n, n), t)
    assert k >= 1
    m = re.search(r"frontAndBack\s*\{\s*type empty;\s*faces\s*\((.*)\);\s*\}", t)
    faces = re.findall(r"\([\d ]+\)", m.group(1))
    half = len(faces) // 2
    t = t.replace(m.group(0), "front { type cyclic; neighbourPatch back; faces (%s); }\n"
                  "    back { type cyclic; neighbourPatch front; faces (%s); }"
                  % (" ".join(faces[:half]), " ".join(faces[half:])))
    f.write_text(t)
    for fld in (d / "0").iterdir():
        if fld.is_file():
            s = fld.read_text()
            if "frontAndBack" in s:
                fld.write_text(s.replace("frontAndBack { type empty; }", "front { type cyclic; } back { type cyclic; }"))


def write_initial(d):
    """identical analytic fields on both meshes: a turbulent mean profile with a 3-D perturbation
    (U), and nuTilda of a mixing length; at the cell centres (the solid cells get values too)"""
    common.sh("postProcess -func writeCellCentres -time 0", d, "log.C")
    C = np.asarray(read_field(d / "0" / "C")[0])
    x, y, z = C[:, 0], C[:, 1], C[:, 2]
    eta = np.clip(1 - np.abs(y), 0, None)                 # distance to the nearer wall (y in [-1, 1])
    u = 1.15*(1 - (1 - eta)**8)
    k = 2*np.pi/0.8
    # divergence-free, also discretely: u' depends on z only, w' on x only, v = 0
    g = 0.4*eta*(1 - eta)
    U = np.stack([u + g*np.cos(k*z), 0*u, g*np.cos(k*x)], 1)
    nut = np.maximum(0.41*0.05*eta*(1 - 0.8*eta), 0) + 3*NU*(eta > 0)
    for name, cls, vals in (("U", "volVectorField", U), ("nuTilda", "volScalarField", nut)):
        f = d / "0" / name
        t = f.read_text()
        if cls == "volVectorField":
            body = "\n".join("(%.17g %.17g %.17g)" % tuple(v) for v in vals)
        else:
            body = "\n".join("%.17g" % v for v in vals)
        t = re.sub(r"internalField\s+uniform[^;]*;",
                   "internalField nonuniform List<%s> %d\n(\n%s\n);" % (
                       "vector" if cls == "volVectorField" else "scalar", len(vals), body), t)
        f.write_text(t)


def run_a(ctx, res):
    base = ctx.root / "a"
    cases = {"sa": ("ibmSpalartAllmaras", {}),
             "iddes": ("ibmSpalartAllmarasIDDES", {"fe": False, "writeLengthScale": True}),
             "ddes": ("ibmSpalartAllmarasDDES", {"writeLengthScale": True}),
             "iddes_fe": ("ibmSpalartAllmarasIDDES", {"fe": True})}
    end, n = 2.5, 50

    def one(key):
        d = base / key
        if not (d / ("%g" % end)).exists():
            make(d, "--kind", "ibm", "--mesh", "wr", "--offset", "0.3")
            vertices_scale(d, 4.0, 0.2)
            to_pimple(d, end/n, end, n)
            name, coeffs = cases[key]
            model(d, name, **coeffs)
            common.sh("blockMesh", d, "log.blockMesh")
        common.sh("ibmPimpleFoam", d, "log.ibmPimpleFoam")
    common.pmap(one, list(cases), ctx.jobs)
    t = "%g" % end
    ref = {f: np.asarray(read_field(base / "sa" / t / f)[0]) for f in ("U", "p", "nuTilda", "nut")}
    m = {}
    for key in ("iddes", "ddes", "iddes_fe"):
        for f, r in ref.items():
            v = np.asarray(read_field(base / key / t / f)[0])
            m["%s_%s" % (key, f)] = float(np.abs(v - r).max()/max(np.abs(r).max(), 1e-300))
    res.data["metrics_a"] = m
    note = "%d steps of %g, against ibmSpalartAllmaras (written with 17 digits)" % (n, end/n)
    for key, lab in (("iddes", "IDDES fe false"), ("ddes", "DDES")):
        for f in ("U", "nuTilda", "nut", "p"):
            res.le("a) %s = SA: max |%s - %s_SA| / max |%s_SA|" % (lab, f, f, f), m["%s_%s" % (key, f)], 0.0, note)
    res.report("a) IDDES fe true vs SA: max |nut - nut_SA| / max |nut_SA|", m["iddes_fe_nut"],
               note=note + "; not a RANS limit: y/hmax reaches 0.25 at the centreline, where the "
               "elevating function f_e1 = 2 (OpenFOAM's IDDES, Shur et al. 2008)")


def run_b(ctx, res):
    base = ctx.root / "b"
    dt = 1e-9

    def one(kind):
        d = base / kind
        if not (d / ("%g" % dt)).exists():
            if kind == "bf":
                make(d, "--kind", "bf", "--mesh", "wr")
            else:
                make(d, "--kind", "ibm", "--mesh", "wr", "--offset", "0")
            slab(d, 8, 0.8)
            to_pimple(d, dt, dt, 1)
            model(d, "ibmSpalartAllmarasIDDES", writeLengthScale=True)
            if kind == "bf":
                # the IBM solver needs a body: an immersed plane far below the domain; the
                # schemes of the immersed case (only the wall treatment differs), the distance
                # through ibmLevelSet (= meshWave to the wall patches here), nut 0 on the walls
                ib = base / "ibm"
                src = (ib / "constant" / "ibmProperties").read_text()
                src = re.sub(r"bodies\s*\{.*\}\s*$",
                             "bodies\n{\n    far { type plane; point (0 -50 0); normal (0 1 0); "
                             "wallType noSlip; wallFunction none; }\n}\n", src, flags=re.S)
                (d / "constant" / "ibmProperties").write_text(src)
                (d / "system" / "fvSchemes").write_text((ib / "system" / "fvSchemes").read_text())
                common.set_keys(d / "system" / "controlDict", libs='("libcutCellIBMTurbulence.so")')
                f = d / "0" / "nut"
                f.write_text(f.read_text().replace("nutUSpaldingWallFunction", "fixedValue"))
            # after set_keys (which would match the libs entry of the function object)
            with open(d / "system" / "controlDict", "a") as fh:
                fh.write("functions { wdelta { type writeObjects; libs (utilityFunctionObjects); "
                         "objects (delta); writeOption anyWrite; writeControl timeStep; writeInterval 1; } }\n")
            common.sh("blockMesh", d, "log.blockMesh")
            write_initial(d)
        common.sh("ibmPimpleFoam", d, "log.ibmPimpleFoam")
    one("ibm")
    one("bf")
    # stock OpenFOAM IDDES on the body-fitted mesh (filter width with the meshWave normal)
    st = base / "stock"
    if not (st / ("%g" % dt)).exists():
        shutil.copytree(base / "bf" / "0", st / "0", dirs_exist_ok=True)
        for x in ("constant", "system"):
            shutil.copytree(base / "bf" / x, st / x, dirs_exist_ok=True)
        (st / "constant" / "ibmProperties").unlink()
        f = st / "constant" / "turbulenceProperties"
        f.write_text(f.read_text().replace("ibmSpalartAllmarasIDDES", "SpalartAllmarasIDDES")
                     .replace("writeLengthScale true;", ""))
        f = st / "system" / "fvSchemes"
        f.write_text(f.read_text().replace("method ibmLevelSet", "method meshWave")
                     .replace("cutCellCorrected", "corrected"))
        (st / "constant" / "fvOptions").write_text(
            common.header("dictionary", "fvOptions") + "momentumSource { type meanVelocityForce; "
            "selectionMode all; fields (U); Ubar (1 0 0); relaxation 1.0; }\n")
        f = st / "system" / "controlDict"
        f.write_text(f.read_text().replace('libs ("libcutCellIBMTurbulence.so");', ""))
        common.set_keys(f, application="pimpleFoam")
    common.sh("pimpleFoam", st, "log.pimpleFoam")
    t = "%g" % dt
    out = {}
    for kind in ("bf", "ibm"):
        d = base / kind
        C = np.asarray(read_field(d / "0" / "C")[0])
        dT = np.asarray(read_field(d / t / "dTilda")[0])
        a = np.asarray(read_field(d / "0" / "ibmAlpha")[0]) if kind == "ibm" else np.ones(len(C))
        keep = a > 0.5
        out[kind] = {tuple(np.round(c, 9)): v for c, v in zip(C[keep], dT[keep])}
        Dl = np.asarray(read_field(d / t / "delta")[0])
        out[kind + "_delta"] = {tuple(np.round(c, 9)): v for c, v in zip(C[keep], Dl[keep])}
    C = np.asarray(read_field(base / "bf" / "0" / "C")[0])
    Dl = np.asarray(read_field(st / t / "delta")[0])
    out["stock_delta"] = {tuple(np.round(c, 9)): v for c, v in zip(C, Dl)}
    keys = sorted(out["bf"])
    missing = [k for k in keys if k not in out["ibm"]]
    assert not missing, "fluid cells differ: %d" % len(missing)
    bf = np.array([out["bf"][k] for k in keys])
    ib = np.array([out["ibm"][k] for k in keys])
    y = np.array([1 - abs(k[1]) for k in keys])
    rans = np.abs(bf - y) <= 1e-12*np.abs(y).max()
    scale = np.abs(bf).max()
    m = {"dTilda_all": float(np.abs(ib - bf).max()/scale),
         "dTilda_rans": float(np.abs(ib - bf)[rans].max()/scale) if rans.any() else 0.0,
         "dTilda_les": float(np.abs(ib - bf)[~rans].max()/scale) if (~rans).any() else 0.0,
         "rans_fraction": float(rans.mean()), "ncells": len(keys)}
    ds = np.array([out["stock_delta"][k] for k in keys])
    di = np.array([out["ibm_delta"][k] for k in keys])
    m["delta_stock"] = float((np.abs(di - ds)/ds).max())
    res.data["metrics_b"] = m
    note = "%d fluid cells, %.0f %% in the RANS branch (dTilda = y)" % (len(keys), 100*m["rans_fraction"])
    res.report("b) max |dTilda_IBM - dTilda_bf| / max dTilda, RANS branch", m["dTilda_rans"], note=note)
    res.report("b) max |dTilda_IBM - dTilda_bf| / max dTilda, LES branch", m["dTilda_les"], note=note)
    res.le("b) max |dTilda_IBM - dTilda_bf| / max dTilda, all fluid cells", m["dTilda_all"], TOL_B, note)
    res.le("b) IDDES filter width: max |Delta_IBM - Delta_stock| / Delta_stock", m["delta_stock"], TOL_DELTA,
           "stock OpenFOAM SpalartAllmarasIDDES with wallDist meshWave, body-fitted mesh")


def run_c(ctx, res):
    base = ctx.root / "c"
    end, n = 0.1, 20
    cases = {"np1": None, "np4_xz": "2 1 2", "np4_y": "1 4 1"}

    def one(key):
        d = base / key
        np_ = 1 if cases[key] is None else 4
        if not (d / ("%g" % end)).exists() and not (d / "processor0" / ("%g" % end)).exists():
            make(d, "--kind", "ibm", "--mesh", "wr", "--offset", "0.3")
            slab(d, 8, 0.8)
            to_pimple(d, end/n, end, n)
            # every solve converged: a pressure corrector stopped at relTol 0.01 depends on the
            # decomposition (DIC), 8e-8 in U after 20 steps for SA and IDDES alike
            f = d / "system" / "fvSolution"
            f.write_text(re.sub(r"relTol 0\.\d+;", "relTol 0;", f.read_text()))
            model(d, "ibmSpalartAllmarasIDDES", writeLengthScale=True)
            common.sh("blockMesh", d, "log.blockMesh")
            write_initial(d)
            if np_ > 1:
                common.write_dict(d / "system" / "decomposeParDict", "dictionary", "decomposeParDict",
                                  "numberOfSubdomains 4;\nmethod simple;\ncoeffs { n (%s); }\n" % cases[key])
                common.sh("decomposePar -force", d, "log.decomposePar")
        common.sh("ibmPimpleFoam", d, "log.ibmPimpleFoam", np_=np_)
        if np_ > 1:
            common.sh("reconstructPar -latestTime", d, "log.reconstructPar")
    common.pmap(one, list(cases), max(1, ctx.jobs // 4))
    t = "%g" % end
    m = {}
    for f in ("U", "nuTilda", "nut", "dTilda"):
        r = np.asarray(read_field(base / "np1" / t / f)[0])
        for key in ("np4_xz", "np4_y"):
            v = np.asarray(read_field(base / key / t / f)[0])
            m["%s_%s" % (key, f)] = float(np.abs(v - r).max()/max(np.abs(r).max(), 1e-300))
    res.data["metrics_c"] = m
    for key, lab in (("np4_xz", "2 x 2 along the walls"), ("np4_y", "4 slabs across")):
        for f in ("U", "nuTilda", "nut", "dTilda"):
            res.le("c) %s: max |%s_np4 - %s_serial| / max |%s|" % (lab, f, f, f), m["%s_%s" % (key, f)],
                   TOL_C, "%d steps of %g, linked cut cells at fluid fraction 0.3" % (n, end/n))

    # curved wall: cylinder (radius 1, periodic 10 x 10 box, 21 x 21 cells), processor faces through it
    dt, n = 0.05, 20
    shieldings = {"standard": {}, "ZDES2020": {"shielding": "ZDES2020"}}

    def curved(job):
        sh, np_ = job
        d = base / ("curved_%s_np%d" % (sh, np_))
        if not (d / "system").exists():
            common.copy_case(common.TUTORIALS / "cylinderRe1_pimple", d)
            common.set_keys(d / "system" / "blockMeshDict", nx=21, ny=21)
            g10.setup(d)
            model(d, "ibmSpalartAllmarasIDDES", writeLengthScale=True, **shieldings[sh])
            common.set_time_scheme(d, "backward", ddt_corr=True)
            common.set_keys(d / "system" / "fvSolution", nOuterCorrectors=3)
            common.set_keys(d / "system" / "controlDict", deltaT=dt, endTime=n*dt, writeControl="timeStep",
                            writeInterval=n, writeFormat="ascii", writePrecision=17)
            common.write_dict(d / "system" / "decomposeParDict", "dictionary", "decomposeParDict",
                              "numberOfSubdomains 4;\nmethod simple;\ncoeffs { n (2 2 1); }\n")
        common.sh("blockMesh", d, "log.blockMesh")
        if np_ > 1:
            common.sh("decomposePar", d, "log.decomposePar")
        common.sh("ibmPimpleFoam", d, "log.ibmPimpleFoam", np_=np_)
        if np_ > 1:
            common.sh("reconstructPar -latestTime", d, "log.reconstructPar")
        return {f: np.asarray(read_field(d / ("%g" % (n*dt)) / f)[0]) for f in ("U", "nuTilda", "nut", "dTilda")}
    jobs = [(sh, k) for sh in shieldings for k in (1, 4)]
    F = dict(zip(jobs, common.pmap(curved, jobs, max(1, ctx.jobs // 4))))
    for sh in shieldings:
        for f, v in F[sh, 1].items():
            m["curved_%s_%s" % (sh, f)] = float(np.abs(F[sh, 4][f] - v).max()/np.abs(v).max())
            res.le("c) cylinder, shielding %s, 2 x 2 ranks: max |%s_np4 - %s_serial| / max |%s|" % (sh, f, f, f),
                   m["curved_%s_%s" % (sh, f)], TOL_C, "curved wall (finding 63), %d steps of %g" % (n, dt))


def run_d(ctx, res):
    import shutil as sht
    a = common.copy_case(g10.SRC, ctx.root / "d" / "continuous")
    g10.setup(a)
    model(a, "ibmSpalartAllmarasIDDES")
    for cmd in ("blockMesh", "ibmSetGeometry", "ibmPimpleFoam"):
        common.sh(cmd, a, "log." + cmd)
    b = ctx.root / "d" / "restart"
    if not (b / g10.T_END).exists():
        b.mkdir(parents=True, exist_ok=True)
        for x in ("constant", "system", g10.T_RESTART):
            sht.copytree(a / x, b / x, dirs_exist_ok=True)
        common.set_keys(b / "system" / "controlDict", startFrom="latestTime")
    common.sh("ibmPimpleFoam", b, "log.ibmPimpleFoam")
    m = {}
    for f in ("nuTilda", "nut", "U"):
        fa = np.asarray(read_field(a / g10.T_END / f)[0])
        fb = np.asarray(read_field(b / g10.T_END / f)[0])
        m["d_" + f] = float(np.abs(fa - fb).max()/max(np.abs(fa).max(), 1e-300))
    res.data["metrics_d"] = m
    note = "IDDES, continuous run vs restart at t %s, at t %s" % (g10.T_RESTART, g10.T_END)
    res.le("d) moving cylinder: max |nuTilda_cont - nuTilda_restart| / max |nuTilda|", m["d_nuTilda"], TOL_D, note)
    res.le("d) moving cylinder: max |nut_cont - nut_restart| / max |nut|", m["d_nut"], TOL_D, note)
    res.report("d) moving cylinder: max |U_cont - U_restart| / max |U|", m["d_U"], note=note)


def slab_case(d, kind, name, coeffs, ib=None, functions=""):
    """the slab of b) for one model, one step of 1e-9 from the fields of b): kind ibm (immersed
    walls on grid faces) or bf (wall patches; the IBM solver gets an immersed plane far below the
    domain and the schemes of the immersed case ib)"""
    if (d / "1e-09").exists():
        return
    make(d, "--kind", kind, "--mesh", "wr", *([] if kind == "bf" else ["--offset", "0"]))
    slab(d, 8, 0.8)
    to_pimple(d, 1e-9, 1e-9, 1)
    model(d, name, **coeffs)
    if kind == "bf":
        src = (ib / "constant" / "ibmProperties").read_text()
        src = re.sub(r"bodies\s*\{.*\}\s*$",
                     "bodies\n{\n    far { type plane; point (0 -50 0); normal (0 1 0); "
                     "wallType noSlip; wallFunction none; }\n}\n", src, flags=re.S)
        (d / "constant" / "ibmProperties").write_text(src)
        (d / "system" / "fvSchemes").write_text((ib / "system" / "fvSchemes").read_text())
        common.set_keys(d / "system" / "controlDict", libs='("libcutCellIBMTurbulence.so")')
        f = d / "0" / "nut"
        f.write_text(f.read_text().replace("nutUSpaldingWallFunction", "fixedValue"))
    with open(d / "system" / "controlDict", "a") as fh:
        fh.write(functions)
    common.sh("blockMesh", d, "log.blockMesh")
    write_initial(d)


def run_e(ctx, res):
    base = ctx.root / "e"
    t = "1e-09"
    zd = {"shielding": "ZDES2020"}
    m = {}
    # e1) Cd3 0: f_P = f_d
    cases = {}
    for lab, name, extra in (("ddes", "ibmSpalartAllmarasDDES", {}),
                             ("iddes", "ibmSpalartAllmarasIDDES", {"fe": False}),
                             ("iddes_fe", "ibmSpalartAllmarasIDDES", {"fe": True})):
        cases[lab] = (name, dict(extra, writeLengthScale=True))
        cases[lab + "_z0"] = (name, dict(extra, writeLengthScale=True, Cd3=0, **zd))

    def one(key):
        d = base / "e1" / key
        slab_case(d, "ibm", *cases[key])
        common.sh("ibmPimpleFoam", d, "log.ibmPimpleFoam")
    common.pmap(one, list(cases), ctx.jobs)
    for lab, txt in (("ddes", "DDES"), ("iddes", "IDDES fe false"), ("iddes_fe", "IDDES fe true")):
        r = np.asarray(read_field(base / "e1" / lab / t / "dTilda")[0])
        v = np.asarray(read_field(base / "e1" / (lab + "_z0") / t / "dTilda")[0])
        m["e1_" + lab] = float(np.abs(v - r).max()/np.abs(r).max()) if np.isfinite(v).all() else float("inf")
        res.le("e1) %s, ZDES2020 with Cd3 0 = standard: max |dTilda - dTilda_std| / max dTilda" % txt,
               m["e1_" + lab], TOL_E1, "immersed slab of b), one step of 1e-9")
    # e2) DDES ZDES2020 against stock OpenFOAM, body-fitted slab
    ib = base / "e2" / "ibm"
    slab_case(ib, "ibm", "ibmSpalartAllmarasDDES", dict(writeLengthScale=True, **zd), functions=TF)
    common.sh("ibmPimpleFoam", ib, "log.ibmPimpleFoam")
    for key, coeffs in (("bf", dict(writeLengthScale=True, **zd)), ("bf_std", dict(writeLengthScale=True))):
        d = base / "e2" / key
        slab_case(d, "bf", "ibmSpalartAllmarasDDES", coeffs, ib=ib, functions=TF)
        common.sh("ibmPimpleFoam", d, "log.ibmPimpleFoam")
    st = base / "e2" / "stock"
    if not (st / t).exists():
        for x in ("0", "constant", "system"):
            shutil.copytree(base / "e2" / "bf" / x, st / x, dirs_exist_ok=True)
        (st / "constant" / "ibmProperties").unlink()
        f = st / "constant" / "turbulenceProperties"
        f.write_text(f.read_text().replace("ibmSpalartAllmarasDDES", "SpalartAllmarasDDES")
                     .replace("writeLengthScale true;", ""))
        f = st / "system" / "fvSchemes"
        f.write_text(f.read_text().replace("method ibmLevelSet", "method meshWave")
                     .replace("cutCellCorrected", "corrected"))
        (st / "constant" / "fvOptions").write_text(
            common.header("dictionary", "fvOptions") + "momentumSource { type meanVelocityForce; "
            "selectionMode all; fields (U); Ubar (1 0 0); relaxation 1.0; }\n")
        f = st / "system" / "controlDict"
        f.write_text(f.read_text().replace('libs ("libcutCellIBMTurbulence.so");', ""))
        common.set_keys(f, application="pimpleFoam")
    common.sh("pimpleFoam", st, "log.pimpleFoam")
    C = np.asarray(read_field(base / "e2" / "bf" / "0" / "C")[0])
    eta = 1 - np.abs(C[:, 1])
    wall = eta <= np.unique(np.round(eta, 12))[0] + 1e-12
    fp = np.asarray(read_field(base / "e2" / "bf" / t / FD)[0])
    fs = np.asarray(read_field(st / t / FD)[0])
    fd0 = np.asarray(read_field(base / "e2" / "bf_std" / t / FD)[0])
    fi = np.asarray(read_field(ib / t / FD)[0])
    a = np.asarray(read_field(ib / "0" / "ibmAlpha")[0]) > 0.5
    Ci = np.asarray(read_field(ib / "0" / "C")[0])[a]
    imm = {tuple(np.round(c, 9)): v for c, v in zip(Ci, fi[a])}
    fib = np.array([imm[tuple(np.round(c, 9))] for c in C])
    m["e2_stock_interior"] = float(np.abs(fp - fs)[~wall].max())
    m["e2_stock_wall"] = float(np.abs(fp - fs)[wall].max())
    m["e2_ibm_bf"] = float(np.abs(fib - fp).max())
    m["e2_active"] = float(np.mean(fp < fd0 - 1e-6))
    m["e2_fd_range"] = [float(fp.min()), float(fp.max())]
    note = "%d cells, %d wall cells; f_P < f_d - 1e-6 in %.0f %% of the cells (second shielding active)" % (
        len(C), wall.sum(), 100*m["e2_active"])
    res.le("e2) DDES ZDES2020 vs stock OpenFOAM: max |f_P - f_P,stock|, away from the walls",
           m["e2_stock_interior"], TOL_E2, note)
    res.report("e2) DDES ZDES2020 vs stock OpenFOAM: max |f_P - f_P,stock|, wall cells",
               m["e2_stock_wall"], note="|omega| on the wall: cell value here, fvc::curl extrapolation in OpenFOAM")
    res.le("e2) DDES ZDES2020, immersed = body-fitted: max |f_P,IBM - f_P,bf|", m["e2_ibm_bf"], TOL_B,
           "walls on grid faces (b)")
    res.report("e2) share of cells where the second shielding acts (f_P < f_d - 1e-6)", m["e2_active"])
    # e3) decomposition, IDDES with ZDES2020, linked cut cells
    end, n = 0.1, 20
    dec = {"np1": None, "np4_xz": "2 1 2"}

    def one3(key):
        d = base / "e3" / key
        np_ = 1 if dec[key] is None else 4
        if not (d / ("%g" % end)).exists() and not (d / "processor0" / ("%g" % end)).exists():
            make(d, "--kind", "ibm", "--mesh", "wr", "--offset", "0.3")
            slab(d, 8, 0.8)
            to_pimple(d, end/n, end, n)
            f = d / "system" / "fvSolution"
            f.write_text(re.sub(r"relTol 0\.\d+;", "relTol 0;", f.read_text()))
            model(d, "ibmSpalartAllmarasIDDES", writeLengthScale=True, **zd)
            common.sh("blockMesh", d, "log.blockMesh")
            write_initial(d)
            if np_ > 1:
                common.write_dict(d / "system" / "decomposeParDict", "dictionary", "decomposeParDict",
                                  "numberOfSubdomains 4;\nmethod simple;\ncoeffs { n (%s); }\n" % dec[key])
                common.sh("decomposePar -force", d, "log.decomposePar")
        common.sh("ibmPimpleFoam", d, "log.ibmPimpleFoam", np_=np_)
        if np_ > 1:
            common.sh("reconstructPar -latestTime", d, "log.reconstructPar")
    common.pmap(one3, list(dec), max(1, ctx.jobs // 4))
    te = "%g" % end
    for f in ("U", "nuTilda", "nut", "dTilda"):
        r = np.asarray(read_field(base / "e3" / "np1" / te / f)[0])
        v = np.asarray(read_field(base / "e3" / "np4_xz" / te / f)[0])
        m["e3_" + f] = float(np.abs(v - r).max()/max(np.abs(r).max(), 1e-300))
        res.le("e3) IDDES ZDES2020, 2 x 2 along the walls: max |%s_np4 - %s_serial| / max |%s|" % (f, f, f),
               m["e3_" + f], TOL_C, "%d steps of %g, linked cut cells at fluid fraction 0.3" % (n, end/n))
    res.data["metrics_e"] = m


def run(ctx, res):
    run_a(ctx, res)
    run_b(ctx, res)
    run_c(ctx, res)
    run_d(ctx, res)
    run_e(ctx, res)
