"""Flow-field pictures of the 3-D cases for the report: the cells cut by an axis-aligned plane of the
(reconstructed, Cartesian) mesh drawn as their bounding rectangles, coloured by a cell field; solid
cells (ibmAlpha = 0) grey, cut cells (0 < ibmAlpha < 1) outlined, the exact section of the immersed
wall as a line, streamlines of the in-plane velocity.

    flow3d.figures(out, R)   (from latexreport.py; R: result dictionaries by id)"""
import sys
from pathlib import Path

import numpy as np
import matplotlib
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection

import common
import flowfield as ff
from flowfield import _faces, _tokens

sys.path.insert(0, str(common.VALIDATION))
from foamio import read_field, latest_time   # noqa: E402

CUT = "#202020"


class Slice:
    """cells of case whose bounding box contains the plane x[axis] = c (within the window
    (u0, u1, v0, v1) of the two in-plane axes, in increasing order)"""

    def __init__(self, case, axis, c, window, time="latest"):
        self.case = Path(case)
        self.time = latest_time(str(self.case)) if time == "latest" else str(time)
        m = self.case / "constant" / "polyMesh"
        pts = _tokens(m / "points", float)[1:].reshape(-1, 3)
        off, verts = _faces(m / "faces")
        own = _tokens(m / "owner", np.int64)[1:]
        nei = _tokens(m / "neighbour", np.int64)[1:]
        n = max(own.max(), nei.max()) + 1
        lo, hi = np.full((n, 3), np.inf), np.full((n, 3), -np.inf)
        size = np.diff(off)
        for s in np.unique(size):
            f = np.flatnonzero(size == s)
            P = pts[verts[off[f][:, None] + np.arange(s)]]
            fl, fh = P.min(axis=1), P.max(axis=1)
            np.minimum.at(lo, own[f], fl)
            np.maximum.at(hi, own[f], fh)
            k = f < len(nei)
            np.minimum.at(lo, nei[f[k]], fl[k])
            np.maximum.at(hi, nei[f[k]], fh[k])
        self.ij = [i for i in range(3) if i != axis]
        i, j = self.ij
        u0, u1, v0, v1 = window
        sel = ((lo[:, axis] <= c) & (hi[:, axis] > c) & (hi[:, i] >= u0) & (lo[:, i] <= u1) &
               (hi[:, j] >= v0) & (lo[:, j] <= v1))
        self.cells = np.flatnonzero(sel)
        L, H = lo[self.cells][:, [i, j]], hi[self.cells][:, [i, j]]
        self.rect = np.stack([L, np.column_stack([H[:, 0], L[:, 1]]), H, np.column_stack([L[:, 0], H[:, 1]])], axis=1)
        self.C = 0.5*(L + H)
        self.window, self.axis, self.c = window, axis, c
        self.alpha = self.field("ibmAlpha")

    def field(self, name):
        for t in (self.time, "0"):
            f = self.case / t / name
            if f.exists():
                v, _ = read_field(str(f))
                return np.asarray(v)[self.cells]
        return None

    def draw(self, ax, v, cmap=ff.SEQ, norm=None, edges=False):
        a = self.alpha
        fl = a > 0
        style = dict(edgecolors="#ffffff", linewidths=0.25) if edges else dict(linewidths=0, antialiaseds=False)
        pc = PolyCollection(self.rect[fl], array=v[fl], cmap=cmap, norm=norm, rasterized=True, **style)
        ax.add_collection(pc)
        if (~fl).any():
            ax.add_collection(PolyCollection(self.rect[~fl], facecolors=ff.SOLID, rasterized=True, **style))
        cut = fl & (a < 1 - 1e-9)
        if edges and cut.any():
            ax.add_collection(PolyCollection(self.rect[cut], facecolors="none", edgecolors=CUT, linewidths=0.5))
        u0, u1, v0, v1 = self.window
        ax.set_xlim(u0, u1)
        ax.set_ylim(v0, v1)
        ax.set_aspect("equal")
        ax.grid(False)
        return pc

    def streamlines(self, ax, U, n=200, density=1.0):
        from scipy.interpolate import griddata
        i, j = self.ij
        u0, u1, v0, v1 = self.window
        f = self.alpha > 0
        ny = max(int(n*(v1 - v0)/(u1 - u0)), 20)
        X, Y = np.meshgrid(np.linspace(u0, u1, n), np.linspace(v0, v1, ny))
        u = griddata(self.C[f], U[f, i], (X, Y))
        v = griddata(self.C[f], U[f, j], (X, Y))
        solid = griddata(self.C, self.alpha, (X, Y), method="nearest") < 0.5
        u[solid] = np.nan
        v[solid] = np.nan
        ax.streamplot(X, Y, np.ma.masked_invalid(u), np.ma.masked_invalid(v), color=ff.WALL, linewidth=0.45,
                      density=density, arrowsize=0.5, broken_streamlines=True)


def sphere_section(ax, centre, R, axis, c, ij, **kw):
    d = c - centre[axis]
    if abs(d) >= R:
        return
    r = np.sqrt(R*R - d*d)
    t = np.linspace(0, 2*np.pi, 300)
    ax.plot(centre[ij[0]] + r*np.cos(t), centre[ij[1]] + r*np.sin(t), **{"color": ff.WALL, "lw": 0.8, **kw})


def mag(U):
    return np.linalg.norm(U, axis=1)


# ---------------------------------------------------------------------------------------- figures

def v11(out, r):
    """symmetry plane z = 0: |U| and streamlines at Re 100, 300 (D/h 48), the cut cells at D/h 24"""
    root = Path(r["cases"])
    fig, ax = plt.subplots(1, 3, figsize=(10.0, 3.0), layout="constrained",
                           gridspec_kw={"width_ratios": [1.5, 1.5, 1.0]})
    w = (-1.2, 2.8, 0.0, 1.5)
    for a_, Re in zip(ax[:2], (100, 300)):
        s = Slice(root / ("re%d_dh48" % Re), 2, 1e-9, w)
        U = s.field("U")
        pc = s.draw(a_, mag(U), norm=matplotlib.colors.Normalize(0, 1.15))
        s.streamlines(a_, U, density=0.9)
        sphere_section(a_, (0, 0, 0), 0.5, 2, 0.0, s.ij)
        a_.set_title("Re %d, D/h 48" % Re)
        a_.set_xlabel("x/D")
    ax[0].set_ylabel("y/D")
    wz = (-0.62, -0.22, 0.12, 0.52)
    s = Slice(root / "re100_dh24", 2, 1e-9, wz)
    U = s.field("U")
    s.draw(ax[2], mag(U), norm=matplotlib.colors.Normalize(0, 1.15), edges=True)
    sphere_section(ax[2], (0, 0, 0), 0.5, 2, 0.0, s.ij, lw=1.0)
    ax[2].set_title("cut cells, D/h 24 (Re 100)")
    ax[2].set_xlabel("x/D")
    fig.colorbar(pc, ax=ax, fraction=0.02, pad=0.01).set_label("|U|/U")
    out.save(fig, "V11_flow")


R10 = 0.5   # V10 sphere radius (D = 1)


def v10(out, r):
    """symmetry plane z = 0 (the plane of the lateral force): |U| and streamlines at Re 100 and 250
    (steady) and Re 300 (the last time, shedding) on D/h 48, the cut cells at D/h 24"""
    root = Path(r["cases"])
    norm = matplotlib.colors.Normalize(0, 1.2)
    fig = plt.figure(figsize=(10.0, 5.2), layout="constrained")
    g = fig.add_gridspec(2, 3, width_ratios=[1.5, 1.5, 1.0])
    w = (-1.2, 3.8, -1.5, 1.5)
    for k, (case, title) in enumerate((("re100_dh48", "Re 100, D/h 48"), ("re250_dh48", "Re 250, D/h 48 (steady, oblique)"))):
        a_ = fig.add_subplot(g[0, k])
        s = Slice(root / case, 2, 1e-9, w)
        U = s.field("U")
        pc = s.draw(a_, mag(U), norm=norm)
        s.streamlines(a_, U, density=0.9)
        sphere_section(a_, (0, 0, 0), R10, 2, 0.0, s.ij)
        a_.set_title(title)
        a_.set_xlabel("x/D")
        a_.set_ylabel("y/D")
    a_ = fig.add_subplot(g[0, 2])
    s = Slice(root / "re100_dh24", 2, 1e-9, (-0.62, -0.22, 0.12, 0.52))
    s.draw(a_, mag(s.field("U")), norm=norm, edges=True)
    sphere_section(a_, (0, 0, 0), R10, 2, 0.0, s.ij, lw=1.0)
    a_.set_title("cut cells, D/h 24 (Re 100)")
    a_.set_xlabel("x/D")
    a_ = fig.add_subplot(g[1, :])
    s = Slice(root / "re300_dh48_dt1", 2, 1e-9, (-1.2, 9.0, -1.5, 1.5))
    U = s.field("U")
    s.draw(a_, mag(U), norm=norm)
    s.streamlines(a_, U, n=400, density=1.2)
    sphere_section(a_, (0, 0, 0), R10, 2, 0.0, s.ij)
    a_.set_title("Re 300, D/h 48: instantaneous, t U/D = %s" % s.time)
    a_.set_xlabel("x/D")
    a_.set_ylabel("y/D")
    fig.colorbar(pc, ax=fig.axes, fraction=0.02, pad=0.01).set_label("|U|/U")
    out.save(fig, "V10_flow")


def v14(out, r):
    """3D-1Z (Re 20) on D/h 23.4: mid-plane z = H/2 (|U|, streamlines, cut cells) and the plane
    y = 0.2 through the cylinder axis, where the immersed cylinder meets the channel walls"""
    root = Path(r["cases"])
    case = root / "re20_n24"
    H = 0.41
    fig = plt.figure(figsize=(10.0, 4.6), layout="constrained")
    g = fig.add_gridspec(2, 3, width_ratios=[2.2, 1.0, 1.0], height_ratios=[1, 1])
    a0 = fig.add_subplot(g[0, :])
    s = Slice(case, 2, 0.5*H, (0.25, 1.6, 0.0, H))
    U = s.field("U")
    pc = s.draw(a0, mag(U), norm=matplotlib.colors.Normalize(0, 0.5))
    s.streamlines(a0, U, n=300, density=1.2)
    sphere_section(a0, (0.5, 0.2, 0.0), 0.05, 2, 0.0, s.ij)   # cylinder: the section is the circle
    a0.set_title("3D-1Z, Re 20, D/h 23.4: mid-plane z = H/2")
    a0.set_xlabel("x")
    a0.set_ylabel("y")
    fig.colorbar(pc, ax=a0, fraction=0.02, pad=0.01).set_label("|U|")
    a1 = fig.add_subplot(g[1, 0])
    s = Slice(case, 1, 0.2, (0.3, 0.8, 0.0, H))
    U = s.field("U")
    s.draw(a1, mag(U), norm=matplotlib.colors.Normalize(0, 0.5))
    for xx in (0.45, 0.55):
        a1.axvline(xx, color=ff.WALL, lw=0.8)
    a1.set_title("plane y = 0.2 through the cylinder axis")
    a1.set_xlabel("x")
    a1.set_ylabel("z")
    a2 = fig.add_subplot(g[1, 1])
    s = Slice(case, 2, 0.5*H, (0.43, 0.53, 0.18, 0.28))
    s.draw(a2, mag(s.field("U")), norm=matplotlib.colors.Normalize(0, 0.5), edges=True)
    sphere_section(a2, (0.5, 0.2, 0.0), 0.05, 2, 0.0, s.ij, lw=1.0)
    a2.set_title("cut cells, z = H/2")
    a2.set_xlabel("x")
    a3 = fig.add_subplot(g[1, 2])
    s = Slice(case, 1, 0.2, (0.43, 0.57, 0.0, 0.07))
    s.draw(a3, mag(s.field("U")), norm=matplotlib.colors.Normalize(0, 0.5), edges=True)
    for xx in (0.45, 0.55):
        a3.axvline(xx, color=ff.WALL, lw=1.0)
    a3.set_title("junction with the wall z = 0")
    a3.set_xlabel("x")
    a3.set_ylabel("z")
    out.save(fig, "V14_flow")


def v6_case(r, dh=None, epsr=0.4):
    """the last (balanced) solve of the rigid d 0.4, Re 2 point at eps/eps* epsr on the finest mesh"""
    pts = [p for p in r["data"]["points"] if p["interface"] == "rigid" and p["d"] == 0.4 and p["Re"] == 2.0
           and not p["tag"] and abs(p["epsr"] - epsr) < 1e-6]
    p = max(pts, key=lambda p: p["dh"]) if dh is None else [p for p in pts if p["dh"] == dh][0]
    d = Path(r["cases"]) / "cases" / p["name"]
    return sorted(d.glob("s[0-9][0-9]"))[-1], p


def v6_figure(out, case, p, name="V6_flow"):
    """MIG, sphere frame (pipe wall sliding at -V): the cross-section x = 0 (axial velocity, in-plane
    streamlines of the secondary flow), the symmetry plane z = 0 (|U|, streamlines), the cut cells in
    the gap between the sphere and the pipe wall"""
    R, e, RP = 0.5*p["d"], p["e"], 0.5
    fig, ax = plt.subplots(1, 3, figsize=(10.0, 3.1), layout="constrained",
                           gridspec_kw={"width_ratios": [1.0, 2.0, 0.9]})
    s = Slice(case, 0, 1e-9, (-RP, RP, 0.0, RP))
    U = s.field("U")
    pc = s.draw(ax[0], U[:, 0], cmap=ff.DIV, norm=matplotlib.colors.TwoSlopeNorm(0.0))
    s.streamlines(ax[0], U, density=0.8)
    t = np.linspace(0, np.pi, 200)
    ax[0].plot(RP*np.cos(t), RP*np.sin(t), color=ff.WALL, lw=0.8)
    sphere_section(ax[0], (0, e, 0), R, 0, 0.0, s.ij)
    ax[0].set_title("cross-section x = 0: $U_x$")
    ax[0].set_xlabel("y/$d_h$")
    ax[0].set_ylabel("z/$d_h$")
    fig.colorbar(pc, ax=ax[0], location="bottom", fraction=0.05, pad=0.02).set_label("$U_x/J$ (sphere frame)")
    s = Slice(case, 2, 1e-9, (-1.0, 1.0, -RP, RP))
    U = s.field("U")
    pc = s.draw(ax[1], mag(U), norm=matplotlib.colors.Normalize(0, None))
    s.streamlines(ax[1], U, n=300, density=1.0)
    for yy in (-RP, RP):
        ax[1].axhline(yy, color=ff.WALL, lw=0.8)
    sphere_section(ax[1], (0, e, 0), R, 2, 0.0, s.ij)
    ax[1].set_title("symmetry plane z = 0: |U|, streamlines")
    ax[1].set_xlabel("x/$d_h$")
    ax[1].set_ylabel("y/$d_h$")
    fig.colorbar(pc, ax=ax[1], location="bottom", fraction=0.05, pad=0.02).set_label("|U|/J (sphere frame)")
    g = RP - e - R
    w = (-0.6*R, 0.6*R, e + R - 0.6*g - 0.05, RP + 0.03)
    s = Slice(case, 2, 1e-9, w)
    s.draw(ax[2], mag(s.field("U")), norm=pc.norm, edges=True)
    sphere_section(ax[2], (0, e, 0), R, 2, 0.0, s.ij, lw=1.0)
    ax[2].axhline(RP, color=ff.WALL, lw=1.0)
    ax[2].set_title("cut cells, z = 0")
    ax[2].set_xlabel("x/$d_h$")
    fig.suptitle("MIG, rigid sphere d = %g, $\\epsilon/\\epsilon_*$ = %.2f, Re %g, d/h %d (V = %.4f, $\\Omega$ = %.4f)"
                 % (p["d"], p["epsr"], p["Re"], p["dh"], p["V"], p["Om"]), fontsize=9)
    out.save(fig, name)


def v6(out, r):
    case, p = v6_case(r)
    v6_figure(out, case, p)


def wrap_x(s, xc, L):
    """shift the cells of a slice of a periodic (in x, length L) domain to x - xc in [-L/2, L/2) by
    their centres (the seam at xc + L/2 lies outside the windows drawn)"""
    i = s.ij.index(0)
    w = (s.C[:, i] - xc + 0.5*L) % L - 0.5*L
    sh = w - s.C[:, i]
    s.C[:, i] += sh
    s.rect[:, :, i] += sh[:, None]


def v6g_flow(out, r):
    """V6G, Re 128 eps/eps* 0.4 at the end of the dt run: the free sphere in the still pipe, symmetry
    plane z = 0 around the sphere (lab frame): the axial disturbance U_x - u_Poiseuille with the
    streamlines of the disturbance; the sphere frame U - V e_x (comparable with V6); the cut cells of
    the moving sphere in the gap to the pipe wall"""
    import re
    root = Path(r["cases"])
    D = r["data"]
    c = next(x for x in D["cases"][:3] if x["Re"] > 8)
    d = root / c["name"]
    fs = sorted(d.glob("log.ibmPimpleFoam*"), key=lambda f: int(f.suffix[1:]) if f.suffix[1:].isdigit() else 0)
    m = re.findall(r"IBM free body sphere final: t (\S+) displacement \((\S+) ", fs[-1].read_text())
    L, RP, R, e = 3.0, 0.5, 0.2, c["e"]
    xc = (float(m[-1][1]) + 0.5*L) % L - 0.5*L
    fig, ax = plt.subplots(1, 3, figsize=(10.0, 2.9), layout="constrained",
                           gridspec_kw={"width_ratios": [1.6, 1.6, 0.8]})
    w = (-1.0, 1.0, -RP, RP)
    s = Slice(d, 2, 1e-9, (-L/2, L/2, -RP, RP))
    wrap_x(s, xc, L)
    s.window = w
    U = s.field("U")
    y = s.C[:, 1]
    uP = np.where(np.abs(y) < RP, 2.0*(1 - 4*y*y), 0.0)
    dU = U.copy()
    dU[:, 0] -= uP
    pc = s.draw(ax[0], dU[:, 0], cmap=ff.DIV, norm=matplotlib.colors.TwoSlopeNorm(0.0))
    s.streamlines(ax[0], dU, n=300, density=1.0)
    for a in ax[:2]:
        for yy in (-RP, RP):
            a.axhline(yy, color=ff.WALL, lw=0.8)
        sphere_section(a, (0, e, 0), R, 2, 0.0, s.ij)
        a.set_xlabel("(x - $x_s$)/$d_h$")
    ax[0].set_ylabel("y/$d_h$")
    ax[0].set_title("lab frame: $U_x - u_P$, disturbance streamlines")
    fig.colorbar(pc, ax=ax[0], location="bottom", fraction=0.05, pad=0.02).set_label("$(U_x - u_P)/J$")
    Us = U.copy()
    Us[:, 0] -= c["V"]
    pc = s.draw(ax[1], mag(Us), norm=matplotlib.colors.Normalize(0, None))
    s.streamlines(ax[1], Us, n=300, density=1.0)
    ax[1].set_title("sphere frame: |U - V $e_x$|, streamlines")
    fig.colorbar(pc, ax=ax[1], location="bottom", fraction=0.05, pad=0.02).set_label("|U - V $e_x$|/J")
    g = RP - e - R
    w2 = (-0.6*R, 0.6*R, e + R - 0.6*g - 0.05, RP + 0.03)
    s2 = Slice(d, 2, 1e-9, (-L/2, L/2, w2[2], w2[3]))
    wrap_x(s2, xc, L)
    keep = (s2.C[:, 0] >= w2[0] - 0.02) & (s2.C[:, 0] <= w2[1] + 0.02)
    s2.cells, s2.rect, s2.C, s2.alpha = s2.cells[keep], s2.rect[keep], s2.C[keep], s2.alpha[keep]
    s2.window = w2
    s2.draw(ax[2], mag(s2.field("U")), norm=matplotlib.colors.Normalize(0, None), edges=True)
    sphere_section(ax[2], (0, e, 0), R, 2, 0.0, s2.ij, lw=1.0)
    ax[2].axhline(RP, color=ff.WALL, lw=1.0)
    ax[2].set_title("cut cells of the moving sphere, |U|")
    ax[2].set_xlabel("(x - $x_s$)/$d_h$")
    fig.suptitle("V6G: free sphere d = 0.4 in the still pipe, $\\epsilon/\\epsilon_*$ = %.1f, Re %g, d/h 32, t = %g "
                 "(V = %.4f, $\\Omega$ = %.4f, travelled %.1f $d_h$)" % (c["epsr"], c["Re"], c["T"], c["V"], c["Om"],
                                                                     float(m[-1][1])), fontsize=9)
    out.save(fig, "V6G_flow")


def v16_flow(out, r):
    """V16 immersed h67 (converged): U_x over the bump, the cut cells of the immersed wall at the crest"""
    import reference_tmr as tmr
    d = Path(r["cases"]) / "ibm_h67"
    pts = _tokens(d / "constant" / "polyMesh" / "points", float)[1:].reshape(-1, 3)
    zc = 0.5*(pts[:, 2].min() + pts[:, 2].max())
    fig, ax = plt.subplots(2, 1, figsize=(7.0, 3.6), layout="constrained", gridspec_kw={"height_ratios": [1.0, 1.2]})
    w = (0.0, 1.5, 0.0, 0.15)
    s = Slice(d, 2, zc, (w[0], w[1], -0.01, w[3]))
    s.window = w
    U = s.field("U")
    pc = s.draw(ax[0], U[:, 0], norm=matplotlib.colors.Normalize(0, None))
    ax[0].set_aspect("auto")
    xb = np.linspace(0, 1.5, 600)
    ax[0].plot(xb, tmr.bump_y(xb), color=ff.WALL, lw=0.8)
    ax[0].set_title("immersed $h^+ \\approx 67$: $U_x/U_\\infty$ (y stretched)")
    ax[0].set_ylabel("y")
    fig.colorbar(pc, ax=ax[0], fraction=0.03, pad=0.01).set_label("$U_x/U_\\infty$")
    yc = float(tmr.bump_y(0.75))
    w2 = (0.70, 0.80, yc - 0.004, yc + 0.006)
    s = Slice(d, 2, zc, w2)
    s.draw(ax[1], s.field("U")[:, 0], norm=pc.norm, edges=True)
    ax[1].set_aspect("auto")
    ax[1].plot(xb, tmr.bump_y(xb), color=ff.WALL, lw=1.0)
    ax[1].set_title("cut cells at the crest (immersed wall: line; solid cells grey)")
    ax[1].set_xlabel("x")
    ax[1].set_ylabel("y")
    out.save(fig, "V16_flow")


FIGURES = {"V6": v6, "V10": v10, "V11": v11, "V14": v14, "V16": v16_flow, "V6G": v6g_flow}


def figures(out, R, only=None):
    for k, fn in FIGURES.items():
        if k not in R or (only and k not in only):
            continue
        try:
            fn(out, R[k])
        except Exception as e:   # noqa: BLE001
            print("  flow figure %s skipped: %s: %s" % (k, type(e).__name__, e))
