"""V8 NACA 0012, Re = 1e6, Spalart-Allmaras, alpha = 0 and 10 deg: lift and drag of the immersed airfoil
against the body-fitted solution of the same model (tutorials/turbulence/naca0012; the integral case,
everything together).

Reference: simpleFoam on the TMR C-grid 897 x 257 and on its every second line (449 x 129), far field at
500 chords. TMR publishes values at Re = 6e6 only, so the reference is this solution, not TMR's.
Immersed: Cartesian mesh, far field at 500 chords,
  wall functions: h = 2e-3 (y+ ~ 50 at the first cell) and 1e-3 (one level);
  wall-resolved: 5 and 6 levels, 6.25e-5 and 3.1e-5 at the wall (y+ ~ 1.5 and 0.8).
Body-fitted with Spalding's wall function at the same first cell (2e-3, the 897 grid without its lines next
to the wall): the error of the wall function without immersed walls. At alpha = 10 it stalls, so REPORT.
Judged (user, 2026-12-22): the finest wall-resolved mesh (TOL); all others REPORT. Physics case (regression reported).

Steady: SIMPLEC with U 0.9, nuTilda 0.7 (2026-12-22). U 0.7 needs three times the
iterations for the same C_l and C_d (1e-5, wall-function mesh); with nuTilda 0.9 C_d of the wall-resolved
run flickers by 0.2 %, with 0.7 it converges from there within a few iterations. A run stops when its
forces are stationary (STATIONARY over DRIFT iterations), not on residuals: with the residual control of the
tutorial the finest wall-resolved run had C_d to 6 digits after 4000 iterations and went on after 11000 at
alpha 0, and stopped with C_d still falling by 0.1 % per 500 iterations at alpha 10."""
import math
import re
import subprocess
import sys
import threading

import numpy as np

import common

ID, KIND, TIER = "V8", "validation", 2
TITLE = "NACA 0012, SA, alpha 0 and 10: immersed (wall-resolved, wall function) vs body-fitted"
STRESSES, RELIES = ["K%d" % k for k in range(1, 14)], ["V7", "V15", "V16"]
REGRESSION = (1e-3,)

GEN = common.TUTORIALS / "turbulence" / "naca0012" / "makeCase.py"
GRID = common.RUNS / "tmr_grids" / "naca0012" / "n0012_897-257.p2dfmt"
RFAR, DZ = 500.0, 0.01
ALPHAS = (0, 10)
# finest wall-resolved mesh against the 897 grid (user, 2026-12-22); C_D at alpha 10: the 449 grid is 2.6 % off
JUDGED = "wr_L6"
TOL = {("C_D", 0): 0.01, ("C_L", 10): 0.01, ("C_D", 10): 0.03}
RELAX = (0.9, 0.7)                      # U, nuTilda
DRIFT = 500                             # iterations over which the final drift is taken
STATIONARY = 1e-5                       # range of C_D (relative) and C_L (absolute) over them at which a run stops
CASES = {
    #          kind   mesh  makeCase args                        np  iterations
    "bf449":  ("bf",  "wr", [],                                  8, 40000),
    "bf897":  ("bf",  "wr", [],                                  24, 100000),
    "bfwf":   ("bf",  "wf", [],                                  8, 5000),
    "wf_h2":  ("ibm", "wf", [],                                  8, 15000),
    "wf_h1":  ("ibm", "wf", ["--levels", "1", "--nFine", "25"],  8, 15000),
    "wr_L5":  ("ibm", "wr", ["--levels", "5"],                   16, 12000),
    "wr_L6":  ("ibm", "wr", ["--levels", "6"],                   32, 30000),
}


def coarsen(src, dst):
    """every second line of a single-block .p2dfmt grid (the TMR grids are nested)"""
    sys.path.insert(0, str(GEN.parent))
    from tmrGrid import read
    x, y = read(str(src))
    x, y = x[::2, ::2], y[::2, ::2]
    with open(dst, "w") as f:
        f.write("1\n%d %d\n" % x.shape[::-1])
        for a in (x, y):
            f.write("\n".join("%.15e" % v for v in a.ravel()) + "\n")


def setup(d, name, alpha):
    kind, mesh, args, np_, end = CASES[name]
    args = list(args)
    if kind == "bf":
        grid = GRID
        if name == "bf449":
            grid = d.parent / ("%s.p2dfmt" % d.name)
            coarsen(GRID, grid)
        args += ["--grid", str(grid), "--mesh", mesh]
    subprocess.run([sys.executable, str(GEN), str(d), "--kind", kind, "--alpha", str(alpha), "--R", str(RFAR),
                    "--np", str(np_), "--endTime", str(end)] + args, check=True, capture_output=True)
    f = d / "system" / "fvSolution"
    s, n = re.subn(r"equations \{ U [\d.]+; nuTilda [\d.]+; \}", "equations { U %g; nuTilda %g; }" % RELAX,
                   f.read_text())
    assert n == 1, "relaxation factors not found in %s" % f
    s, n = re.subn(r"residualControl \{[^}]*\}", "residualControl { p 1e-14; }", s)
    assert n == 1, "residual control not found in %s" % f
    f.write_text(s)
    a = d / "Allrun"
    a.write_text(a.read_text().replace("mpirun -np", "mpirun --oversubscribe -np"))


def forces(d, alpha):
    """iterations x (C_lp, C_lv, C_dp, C_dv)"""
    ibm = (d / "postProcessing" / "ibmForces").is_dir()
    base = d / "postProcessing" / ("ibmForces" if ibm else "forces")
    rows = []
    for t in sorted(base.iterdir(), key=lambda p: float(p.name)):
        for line in (t / ("forces.dat" if ibm else "force.dat")).read_text().splitlines():
            if line.strip() and not line.startswith("#"):
                v = [float(x) for x in re.sub(r"[()]", " ", line).split()]
                # immersed: time, pressure, viscous; forces function object: time, total, pressure, viscous
                rows.append(v[1:3] + v[4:6] if ibm else v[4:6] + v[7:9])
    F = np.array(rows)/(0.5*DZ)
    c, s = math.cos(math.radians(alpha)), math.sin(math.radians(alpha))
    return np.column_stack([F[:, :2] @ (-s, c), F[:, 2:] @ (-s, c), F[:, :2] @ (c, s), F[:, 2:] @ (c, s)])


def drift(f):
    """range over the last DRIFT iterations of C_D (relative) and C_L"""
    f = f[-DRIFT:]
    cl, cd = f[:, 0] + f[:, 1], f[:, 2] + f[:, 3]
    return float(np.ptp(cd)/abs(cd[-1])), float(np.ptp(cl))


def stop_when_stationary(d, alpha, ended):
    """stopAt writeNow as soon as the forces of the running case are stationary"""
    control = d / "system" / "controlDict"
    while not ended.wait(20):
        try:
            f = forces(d, alpha)
        except (OSError, ValueError, IndexError):      # not started, or a line half written
            continue
        if len(f) > 3*DRIFT and max(drift(f)) < STATIONARY:
            control.write_text(re.sub(r"(stopAt\s+)\w+;", r"\1writeNow;", control.read_text()))
            return


def one(ctx, name, alpha):
    d = ctx.root / ("%s_a%g" % (name, alpha))
    if not (common.REUSE and (d / "Allrun").exists()):
        setup(d, name, alpha)
    if not common.done(d, "log.reconstructPar"):    # Allrun writes its own logs: log.Allrun stays empty
        ended = threading.Event()
        threading.Thread(target=stop_when_stationary, args=(d, alpha, ended), daemon=True).start()
        try:
            common.sh("./Allrun", d, "log.Allrun")
        finally:
            ended.set()
    if CASES[name][0] == "bf":                      # the immersed cases have 0/C (naca0012_surface.py)
        common.sh("postProcess -func writeCellCentres -time 0", d, "log.writeCellCentres")
    app = "ibmSimpleFoam" if CASES[name][0] == "ibm" else "simpleFoam"
    log = (d / ("log." + app)).read_text()
    f = forces(d, alpha)
    cl, cd = f[:, 0] + f[:, 1], f[:, 2] + f[:, 3]
    drift_cd, drift_cl = drift(f)
    return {"name": name, "alpha": alpha, "C_L": float(cl[-1]), "C_D": float(cd[-1]), "C_Dp": float(f[-1, 2]),
            "C_Dv": float(f[-1, 3]), "iterations": len(cd),
            "drift_C_D": drift_cd, "drift_C_L": drift_cl,
            "seconds": common.last_match(log, r"ExecutionTime = ([\d.]+)"), "np": CASES[name][3]}


def run(ctx, res):
    jobs = [(n, a) for a in ALPHAS for n in (("bf449", "wf_h2") if ctx.quick else CASES)]
    rows = []
    for np_ in sorted({CASES[n][3] for n, a in jobs}, reverse=True):     # largest first, ctx.jobs ranks at a time
        rows += common.pmap(lambda j: one(ctx, *j), [j for j in jobs if CASES[j[0]][3] == np_], max(1, ctx.jobs//np_))
    res.data["rows"] = rows
    res.data["metrics"] = {"%s_a%g_%s" % (r["name"], r["alpha"], q): r[q] for r in rows for q in ("C_L", "C_D")
                           if (q == "C_D" or r["alpha"]) and (r["name"], r["alpha"]) != ("bfwf", 10)}     # stalled
    R = {(r["name"], r["alpha"]): r for r in rows}
    st = [r for r in rows if r["name"] != "bfwf"]
    res.le("runs not steady (range of C_D over the last %d iterations > 1e-4)" % DRIFT,
           sum(r["drift_C_D"] > 1e-4 for r in st), 0,
           " ".join("%s_a%g:%d" % (r["name"], r["alpha"], r["iterations"]) for r in rows))
    for a in ALPHAS:
        b = R.get(("bf897", a)) or R[("bf449", a)]
        for n in CASES:
            r = R.get((n, a))
            if r is None or r is b:
                continue
            for q in ("C_L", "C_D") if a else ("C_D",):
                if n == JUDGED:
                    res.rel("alpha %g, %s: %s" % (a, n, q), r[q], b[q], TOL[q, a])
                    continue
                res.report("alpha %g, %s: %s" % (a, n, q), r[q], b[q], "deviation %+.2f %% (C_Dp %+.2f %%, C_Dv %+.2f %%)" % (
                    100*(r[q]/b[q] - 1), 100*(r["C_Dp"]/b["C_Dp"] - 1), 100*(r["C_Dv"]/b["C_Dv"] - 1)))
    res.report("core-hours of the immersed runs", sum(r["seconds"]*r["np"] for r in rows if not r["name"].startswith("bf"))/3600,
               note="body-fitted %.1f" % (sum(r["seconds"]*r["np"] for r in rows if r["name"].startswith("bf"))/3600))
