#!/usr/bin/env python3
"""Force coefficients of the Windsor cases (makeCase.py) as the workshop defines them.

    coefficients.py [--from T] [--to T] CASE ...

F (body and pins) in the axes of the yawed model, C = 2 F/(A Uref^2) with A = 0.112 m2 and Uref the
velocity magnitude at the probe (-2 0 1.3), its mean over the same window; no blockage correction.
Transients (time in s): mean, r.m.s. and the standard error of the mean from 5 batches. Steady runs:
mean and r.m.s. over the last fifth of the iterations. Experiment: Varney 2020 (Loughborough data
repository, doi 10.17028/rd.lboro.13161284), no wheels, 2.5 deg yaw, 300 s, uncorrected."""
import argparse
import re
from pathlib import Path

import numpy as np

AREA, YAW = 0.112, np.radians(-2.5)
EXP = {"C_D": 0.3298, "C_L": -0.0382, "C_S": 0.1509}
AXES = np.array([[np.cos(YAW), np.sin(YAW), 0], [0, 0, 1], [-np.sin(YAW), np.cos(YAW), 0]])   # drag, lift, side


def table(files):
    """rows of numbers of the files in time order; a restart replaces what follows its start"""
    out = np.empty((0, 0))
    for f in sorted(files, key=lambda p: float(p.parent.name)):
        t = [re.sub(r"[()]", " ", x).split() for x in f.read_text().splitlines() if x.strip() and x[0] != "#"]
        n = min(map(len, t))
        a = np.array([x[:n] for x in t if len(x) >= n], float)
        out = a if not out.size else np.vstack([out[out[:, 0] < a[0, 0]], a])
    return out


def forces(case):
    """t, {part: (n, 3)} per unit density in the tunnel axes"""
    pp = Path(case) / "postProcessing"
    ibm = sorted(pp.glob("ibmForces/*/forces.dat"))
    if ibm:   # t, then pressure and viscous force of each body: windsor, pins
        h = table(ibm)
        return h[:, 0], {b: h[:, 1 + 6*i:4 + 6*i] + h[:, 4 + 6*i:7 + 6*i] for i, b in enumerate(("body", "pins"))}
    h = {b: table(pp.glob(b + "/*/force.dat")) for b in ("body", "pins", "base")}
    n = min(map(len, h.values()))
    return h["body"][:n, 0], {b: x[:n, 1:4] for b, x in h.items()}


def coefficients(case, t0=None, t1=None):
    t, F = forces(case)
    u = table((Path(case) / "postProcessing").glob("probe/*/U"))
    sel = (t >= (t[-1] - 0.2*(t[-1] - t[0]) if t0 is None else t0)) & (t <= (np.inf if t1 is None else t1))
    w = (u[:, 0] >= t[sel][0]) & (u[:, 0] <= t[sel][-1])
    Uref = np.linalg.norm(u[w, 1:4].mean(0))
    C = {b: 2*f@AXES.T/(AREA*Uref**2) for b, f in F.items()}
    c = (C["body"] + C["pins"])[sel]
    r = {"t": t[sel], "Uref": Uref, "series": c}
    for i, q in enumerate(("C_D", "C_L", "C_S")):
        b = [x.mean() for x in np.array_split(c[:, i], 5)]
        r[q] = (c[:, i].mean(), c[:, i].std(), np.std(b, ddof=1)/np.sqrt(5))
    r["pins C_D"] = C["pins"][sel, 0].mean()
    if "base" in C:
        r["base C_D"] = C["base"][sel, 0].mean()
    return r


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cases", nargs="+")
    ap.add_argument("--from", dest="t0", type=float)
    ap.add_argument("--to", dest="t1", type=float)
    a = ap.parse_args()
    print("%-24s %s" % ("experiment", "  ".join("%s %+.4f" % x for x in EXP.items())))
    for case in a.cases:
        if not any((Path(case) / "postProcessing").glob("probe/*/U")):
            print("%-24s no output yet" % Path(case).name)
            continue
        r = coefficients(case, a.t0, a.t1)
        print("%-24s %s  Uref %.2f  pins %.4f%s  t %g-%g" % (
            Path(case).name, "  ".join("%s %+.4f (rms %.4f, se %.4f)" % ((q,) + r[q]) for q in EXP), r["Uref"],
            r["pins C_D"], "  base %.4f" % r["base C_D"] if "base C_D" in r else "", r["t"][0], r["t"][-1]))
