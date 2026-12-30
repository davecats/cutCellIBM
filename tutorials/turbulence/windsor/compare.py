#!/usr/bin/env python3
"""Windsor runs against the Loughborough measurements: base pressure, wake at z = 0.194 m, body taps.

    compare.py dict EXP STL OUT          write OUT/sampleWindsor (and OUT/taps.npz)
    postProcess -dict system/sampleWindsor -time T -fields "(p U pMean UMean UPrime2Mean)"  (in each case)
    compare.py plot EXP OUT NAME=CASE ... numbers to stdout, figures Windsor_*.{pdf,png} in OUT

EXP: the directory "Set B - Yawed Flow" of the data set (doi 10.17028/rd.lboro.13161284); STL: windsor.stl of
the runs. Steady cases have no averages: their p and U are used. At most three hybrid cases in the line plots.
coarse=CASE fine=CASE add the flow picture from the vtk cutting planes y0 and z194 (U, UMean) of the surfaces
function object `planes`; instantBf=CASE instantIbm=CASE compare instantaneous |U| on the planes y0, z194 and z25
of the function object `instant` (body-fitted, immersed)."""
import csv
import sys
from pathlib import Path

import numpy as np

from coefficients import EXP as FORCE, forces

YAW = np.radians(-2.5)
C, S = np.cos(YAW), np.sin(YAW)
UREF, ZPIV = 40.18, 0.194
FIELDS = "p U pMean UMean UPrime2Mean"
SHEAR = (0.60, 0.70, 0.80)                       # stations of the shear layer on the +y side


def turn(p):
    """model axes to tunnel axes"""
    return np.c_[C*p[:, 0] - S*p[:, 1], S*p[:, 0] + C*p[:, 1], p[:, 2]]


def rows(f):
    r = list(csv.reader(open(f)))
    return r[0], [x for x in r[1:] if x and x[0]]


def taps(exp):
    """x y z group number (model axes), measured mean Cp"""
    m = np.array([[float(v) for v in r[:5]] for r in rows(exp / "Pressure_Mean/SquareBack_Pressure_Tapping_Map.csv")[1]])
    h, v = rows(exp / "Pressure_Mean/SquareBack_NW_2_5yaw_Pressures_Averages.csv")
    cp = {int(n.split()[-1]): float(q) for n, q in zip(h[1:], v[0][1:]) if n.startswith("Tapping") and q}
    return m, np.array([cp.get(int(n), np.nan) for n in m[:, 4]])


def normals(stl, P):
    """outward normals of the triangles nearest to the points P (binary STL)"""
    raw = Path(stl).read_bytes()
    v = np.frombuffer(raw[84:], np.dtype([("n", "<3f4"), ("v", "<9f4"), ("a", "<u2")]))["v"].reshape(-1, 3, 3).astype(float)
    n = np.cross(v[:, 1] - v[:, 0], v[:, 2] - v[:, 0])
    A = np.linalg.norm(n, axis=1)
    v, n = v[A > 0], n[A > 0]/A[A > 0, None]
    out = []
    for p in P:
        i = np.where(np.all((p > v.min(1) - 1.5e-3) & (p < v.max(1) + 1.5e-3), axis=1))[0]
        i = i if len(i) else np.argsort(((v.mean(1) - p)**2).sum(1))[:5]
        out.append(n[i[np.argmin(abs(np.einsum("ij,ij->i", p - v[i, 0], n[i])))]])
    return np.sign(np.einsum("ij,ij->i", v[:, 0], np.cross(v[:, 1], v[:, 2])).sum())*np.array(out)


def grid():
    X, Y = np.meshgrid(np.linspace(0.50, 1.18, 137), np.linspace(-0.29, 0.29, 117), indexing="ij")
    return X, Y


def dictionary(exp, stl, out):
    m, _ = taps(exp)
    b = m[:, 0] > 0.47                           # the base; its points 4 mm behind it, the others 5 mm off the wall
    N = normals(stl, turn(m[:, :3]))
    Q = np.where(b[:, None], turn(m[:, :3] + [0.004, 0, 0]), turn(m[:, :3]) + 0.005*N)
    np.savez(Path(out) / "taps.npz", Q=Q, N=N)
    X, Y = grid()
    y = np.arange(0.10, 0.24, 2.5e-4)
    sets = {"taps": Q, "wake": np.c_[X.ravel(), Y.ravel(), np.full(X.size, ZPIV)], "ref": np.array([[-2, 0, 1.3]]),
            **{"shear%d" % (100*x): np.c_[np.full(y.size, x), y, np.full(y.size, ZPIV)] for x in SHEAR}}
    s = "".join("  %s { type cloud; axis xyz; points (%s); }\n" % (k, " ".join("(%.6f %.6f %.6f)" % tuple(q) for q in p))
                for k, p in sets.items())
    (Path(out) / "sampleWindsor").write_text(
        "FoamFile { version 2.0; format ascii; class dictionary; object sampleWindsor; }\nfunctions { sampleWindsor {\n"
        "type sets; libs (sampling); writeControl writeTime; interpolationScheme cell; setFormat raw; fields (%s);\n"
        "sets (\n%s); } }\n" % (FIELDS, s))


def sampled(case, name):
    """positions and {field: values} of a sampled set at the last time"""
    f = max(Path(case).glob("postProcessing/sampleWindsor/*/%s_*.xy" % name), key=lambda p: float(p.parent.name))
    a, k, out = np.atleast_2d(np.loadtxt(f)), 3, {}
    for n in f.stem.split("_")[1:]:
        w = {"p": 1, "pMean": 1, "U": 3, "UMean": 3, "UPrime2Mean": 6}[n]
        out[n], k = a[:, k:k + w], k + w
    return a[:, :3], out


def nearest(P, Q, tol=1e-4):
    from scipy.spatial import cKDTree
    d, i = cKDTree(P).query(Q)
    return np.where(d < tol, i, -1)


def evaluate(case, Q):
    """Cp at the taps, u/U on the PIV grid, peak rms u'/U of the shear layer"""
    from scipy.interpolate import griddata
    P, r = sampled(case, "ref")
    p, U = ("pMean", "UMean") if "UMean" in r else ("p", "U")
    q = 0.5*(r[U]**2).sum()
    A, a = sampled(case, "taps")
    i = nearest(A, Q)
    cp = np.where(i < 0, np.nan, (a[p][i, 0] - r[p][0, 0])/q)
    W, w = sampled(case, "wake")
    u = griddata(W[:, :2], w[U][:, 0]/np.sqrt(2*q), grid())
    rms = []
    for x in SHEAR if U == "UMean" else ():
        h = sampled(case, "shear%d" % (100*x))[1]
        v = h[U][:, 0]/np.sqrt(2*q)
        rms.append(np.sqrt(h["UPrime2Mean"][(v > 0.1) & (v < 0.9), 0].max()/(2*q)))
    return cp, u, rms


def measured(exp, cp):
    from scipy.interpolate import griddata
    d = np.array([[float(v) for v in r] for r in rows(exp / "FlowField_Mean/SquareBack_NW_2_5yaw_Z=0194m_FlowField.csv")[1]])
    d = d[d[:, 3] > -999]
    rms = [d[(abs(d[:, 0] - x) < 2e-3) & (d[:, 1] > 0.10) & (d[:, 1] < 0.205), 6].max()/40. for x in SHEAR]
    return cp, griddata(d[:, :2], d[:, 3]/40., grid()), rms


def closure(u):
    """end of the reversed flow"""
    x = grid()[0][:, 0]
    return x[np.where((np.nan_to_num(u, nan=1.) < 0).any(1))[0].max()]


def numbers(exp, out, cases):
    m, cpe = taps(exp)
    z = np.load(Path(out) / "taps.npz")
    N, base = z["N"], m[:, 0] > 0.47
    roof, side = ~base & (N[:, 2] > 0.95), ~base & (abs(N[:, 1]) > 0.95)
    under = ~base & (N[:, 2] < -0.95)
    R = {"experiment": measured(exp, cpe), **{n: evaluate(c, z["Q"]) for n, c in cases.items()}}
    print("%-26s base Cp  left   right | reversed to x, umin/U | rms u'/U at x %s | Cp - exp: roof sides underbody"
          % ("", " ".join("%.2f" % x for x in SHEAR)))
    for n, (cp, u, rms) in R.items():
        print("%-26s %.4f %.4f %.4f | %.3f %.3f | %-17s | %s" % (
            n, np.nanmean(cp[base]), np.nanmean(cp[base & (m[:, 1] < -.05)]), np.nanmean(cp[base & (m[:, 1] > .05)]),
            closure(u), np.nanmin(u), " ".join("%.3f" % v for v in rms),
            " ".join("%+.3f" % np.nanmean((cp - cpe)[k]) for k in (roof, side, under))))
    return m, base, R


def figures(exp, out, cases):
    planes = {n: cases.pop(n) for n in ("coarse", "fine", "instantBf", "instantIbm") if n in cases}
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8, "legend.fontsize": 7})
    BLUE, ORANGE, GREEN, INK = "#2a78d6", "#eb6834", "#1baf7a", "#3b3b3b"
    m, base, R = numbers(exp, out, cases)

    def save(f, name, dpi=200):
        for e in ("pdf", "png"):
            f.savefig(Path(out) / (name + "." + e), dpi=dpi)

    # base pressure and wake
    X, Y = grid()
    f, ax = plt.subplots(2, len(R), figsize=(1.75*len(R), 3.6), constrained_layout=True, sharey="row")
    for j, (n, (cp, u, _)) in enumerate(R.items()):
        h = ax[0, j].tricontourf(m[base, 1], m[base, 2], cp[base], levels=np.linspace(-.38, -.18, 11), cmap="Blues_r", extend="both")
        ax[0, j].plot(m[base, 1], m[base, 2], ".", c=INK, ms=1.5)
        ax[0, j].set(title=n, aspect="equal", xlabel="y [m]")
        q = ax[1, j].contourf(X, Y, u, levels=np.linspace(-1.1, 1.1, 23), cmap="RdBu_r", extend="both")
        ax[1, j].contour(X, Y, u, [0], colors=INK, linewidths=0.9)
        ax[1, j].axvline(closure(R["experiment"][1]), c=INK, lw=0.7, ls=":")
        ax[1, j].set(aspect="equal", xlabel="x [m]")
    ax[0, 0].set_ylabel("z [m]")
    ax[1, 0].set_ylabel("y [m]")
    f.colorbar(h, ax=ax[0, :], label="base $C_p$", ticks=[-.38, -.33, -.28, -.23, -.18])
    f.colorbar(q, ax=ax[1, :], label="mean $u/U$", ticks=[-1, -.5, 0, .5, 1])
    save(f, "Windsor_wake")

    # drag history, pressure along the roof and the +y side
    f, ax = plt.subplots(1, 3, figsize=(7.1, 2.5), constrained_layout=True)
    N = np.load(Path(out) / "taps.npz")["N"]
    lines = ((ax[1], ~base & (abs(m[:, 1]) < 1e-3) & (N[:, 2] > 0.5) & (m[:, 0] > -0.45), "roof, centre line"),
             (ax[2], ~base & (m[:, 1] > 0.19) & (abs(m[:, 2] - 0.259) < 2e-3), "side y > 0, z = 0.259 m"))

    def along(n, **kw):
        for a, k, _ in lines:
            o = np.argsort(m[k, 0])
            a.plot(m[k, 0][o], R[n][0][k][o], ms=4, lw=1, label=n, **kw)

    hybrid = [n for n in cases if "steady" not in n]
    for n, col, mk in zip(hybrid, ("#eb6834", "#1baf7a", "#2a78d6"), "s^o"):
        t, F = forces(cases[n])
        cd = 2*((F["body"] + F["pins"]) @ [C, S, 0])/(0.112*UREF**2)
        w = int(round(0.05/np.median(np.diff(t))))
        ax[0].plot(t[w//2:][:len(t) - w + 1], np.convolve(cd, np.ones(w)/w, "valid"), c=col, lw=1.3, label=n)
        along(n, c=col, marker=mk)
    along("experiment", c=INK, marker="D", ls="--")
    ax[0].axhline(FORCE["C_D"], c=INK, lw=1, ls="--", label="experiment")
    ax[0].axvspan(0.3, 1.3, color="0.94", zorder=0)
    ax[0].set(xlabel="t [s]", ylabel="$C_D$, running mean over 0.05 s", title="drag", xlim=(0, 1.3), ylim=(0.23, 0.40))
    for a, _, t in lines:
        a.set(xlabel="x [m]", ylabel="mean $C_p$", title=t)
    ax[0].legend(frameon=False, loc="upper right", ncol=1)
    save(f, "Windsor_lines")

    if {"coarse", "fine"} <= set(planes):
        flow(planes, save, plt)
    if {"instantBf", "instantIbm"} <= set(planes):
        instant(planes, save, plt)


def surface(case, name, ax, window, functionObject="planes"):
    """polygons and cell values of a vtk cutting plane inside the window"""
    import vtk
    from vtk.util.numpy_support import vtk_to_numpy
    r = vtk.vtkXMLPolyDataReader()
    r.SetFileName(str(max(Path(case).glob("postProcessing/%s/*/%s.vtp" % (functionObject, name)))))
    r.Update()
    d = r.GetOutput()
    P = vtk_to_numpy(d.GetPoints().GetData())[:, ax]
    i, c = (vtk_to_numpy(x) for x in (d.GetPolys().GetOffsetsArray(), d.GetPolys().GetConnectivityArray()))
    lo = np.array([P[c[a:b]].mean(0) for a, b in zip(i[:-1], i[1:])])
    w = np.array(window) + [-0.05, 0.05, -0.05, 0.05]
    k = np.where((lo[:, 0] > w[0]) & (lo[:, 0] < w[1]) & (lo[:, 1] > w[2]) & (lo[:, 1] < w[3]))[0]
    D = d.GetCellData()
    return [P[c[i[j]:i[j + 1]]] for j in k], {n: vtk_to_numpy(D.GetArray(n))[k] for n in ("U", "UMean") if D.HasArray(n)}


def outline(stl, normal, at):
    """closed curves in which a plane cuts an STL surface"""
    import vtk
    from vtk.util.numpy_support import vtk_to_numpy
    r = vtk.vtkSTLReader()
    r.SetFileName(str(stl))
    q = vtk.vtkCutter()
    q.SetInputConnection(r.GetOutputPort())
    p = vtk.vtkPlane()
    p.SetNormal(*normal)
    p.SetOrigin(*at)
    q.SetCutFunction(p)
    s = vtk.vtkStripper()
    s.SetInputConnection(q.GetOutputPort())
    s.JoinContiguousSegmentsOn()
    s.Update()
    d = s.GetOutput()
    if not d.GetNumberOfCells():
        return []
    P = vtk_to_numpy(d.GetPoints().GetData())
    return [P[[d.GetCell(j).GetPointId(k) for k in range(d.GetCell(j).GetNumberOfPoints())]]
            for j in range(d.GetNumberOfCells())]


def flow(planes, save, plt):
    """instantaneous |U| on y = 0 and z = 0.194 m (fine), mesh and mean u/U behind the edge of the base (both)"""
    from matplotlib.collections import PolyCollection

    f = plt.figure(figsize=(7.1, 5.6), constrained_layout=True)
    g = f.add_gridspec(3, 2, height_ratios=[1.0, 1.3, 1.6])
    for row, (name, ax2, normal, win, lab) in enumerate((("y0", (0, 2), (0, 1, 0), (-0.75, 1.75, 0, 0.5), "z [m]"),
                                                         ("z194", (0, 1), (0, 0, 1), (-0.75, 1.75, -0.33, 0.33), "y [m]"))):
        a = f.add_subplot(g[row, :])
        v, d = surface(planes["fine"], name, list(ax2), win)
        h = a.add_collection(PolyCollection(v, array=np.linalg.norm(d["U"], axis=1)/UREF, cmap="Blues", clim=(0, 1.3),
                                            edgecolors="face", lw=0.1, rasterized=True))
        for part in ("windsor", "pins"):
            for o in outline(Path(planes["fine"]) / "constant/triSurface" / (part + ".stl"), normal, (0, 0.0003, ZPIV + 0.0003)):
                a.fill(o[:, 0], o[:, ax2[1]], fc="#a8a8a8", ec="#3b3b3b", lw=0.8)
        a.set(xlim=win[:2], ylim=win[2:], aspect="equal", xlabel="x [m]", ylabel=lab,
              title="instantaneous |U|/U, " + ("y = 0" if name == "y0" else "z = 0.194 m"))
        f.colorbar(h, ax=a, ticks=[0, .5, 1])
    win = (0.42, 0.68, 0.10, 0.22)
    for j, (n, t) in enumerate((("coarse", "4.8 mm behind the body"), ("fine", "2.4 mm in the shear layer"))):
        a = f.add_subplot(g[2, j])
        v, d = surface(planes[n], "z194", [0, 1], win)
        h = a.add_collection(PolyCollection(v, array=d["UMean"][:, 0]/UREF, cmap="RdBu_r", clim=(-1.1, 1.1),
                                            edgecolors="0.35", lw=0.15))
        for o in outline(Path(planes[n]) / "constant/triSurface/windsor.stl", (0, 0, 1), (0, 0, ZPIV + 0.0003)):
            a.fill(o[:, 0], o[:, 1], fc="#a8a8a8", ec="#3b3b3b", lw=1.2)
        a.set(xlim=win[:2], ylim=win[2:], aspect="equal", xlabel="x [m]", ylabel="y [m]", title="mean u/U and mesh, " + t)
    f.colorbar(h, ax=a, ticks=[-1, 0, 1])
    save(f, "Windsor_flow")


def instant(pair, save, plt):
    """instantaneous |U|/U, body-fitted against immersed: whole planes, and the mesh where the immersed wall is hardest"""
    from matplotlib.collections import PolyCollection
    planes = {"y0": ([0, 2], (0, 1, 0), "z [m]", "y = 0"), "z194": ([0, 1], (0, 0, 1), "y [m]", "z = 0.194 m"),
              "z25": ([0, 1], (0, 0, 1), "y [m]", "z = 0.025 m")}

    def draw(a, case, name, win, **kw):
        ax2, normal, lab, _ = planes[name]
        v, d = surface(case, name, ax2, win, "instant")
        h = a.add_collection(PolyCollection(v, array=np.linalg.norm(d["U"], axis=1)/UREF, cmap="Blues", **{"clim": (0, 1.3), **kw}))
        at = (0, 0.0003, 0.0253 if name == "z25" else ZPIV + 0.0003)
        for part in ("windsor", "pins"):
            for o in outline(Path(pair["instantIbm"]) / "constant/triSurface" / (part + ".stl"), normal, at):
                a.fill(o[:, 0], o[:, ax2[1]], fc="#a8a8a8", ec="#3b3b3b", lw=0.8)
        a.set(xlim=win[:2], ylim=win[2:], aspect="equal", xlabel="x [m]", ylabel=lab)
        return h

    who = (("body-fitted", pair["instantBf"]), ("immersed", pair["instantIbm"]))
    wins = {"y0": (-0.7, 1.4, 0, 0.45), "z194": (-0.7, 1.4, -0.33, 0.33), "z25": (-0.7, 1.4, -0.33, 0.33)}
    f, ax = plt.subplots(3, 2, figsize=(7.1, 4.6), constrained_layout=True, gridspec_kw={"height_ratios": [0.45, 0.66, 0.66]})
    for i, (name, win) in enumerate(wins.items()):
        for j, (n, c) in enumerate(who):
            h = draw(ax[i, j], c, name, win, edgecolors="face", lw=0.1, rasterized=True)
            ax[i, j].set_title(n + ", " + planes[name][3])
            ax[i, j].label_outer()
    f.colorbar(h, ax=ax, ticks=[0, .5, 1], label="|U|/U", location="bottom", shrink=0.4, aspect=30)
    save(f, "Windsor_instant", 400)

    zooms = (("y0", (-0.59, -0.51, 0.0, 0.08), "nose and floor"), ("y0", (-0.23, -0.15, 0.29, 0.37), "front of the roof"),
             ("z194", (0.45, 0.53, 0.13, 0.21), "edge of the base"), ("z25", (0.13, 0.19, 0.13, 0.19), "mounting pin"))
    f, ax = plt.subplots(2, 4, figsize=(7.1, 4.0), constrained_layout=True)
    for j, (name, win, t) in enumerate(zooms):
        for i, (n, c) in enumerate(who):
            h = draw(ax[i, j], c, name, win, edgecolors="0.35", lw=0.15, clim=(0, 1.5))
            ax[i, j].set(xticks=np.round(win[0] + np.array([0.01, win[1] - win[0] - 0.01]), 2),
                         yticks=np.round(win[2] + np.array([0.01, win[3] - win[2] - 0.01]), 2))
            ax[i, j].set_title("%s\n%s, %s" % (n, t, planes[name][3]), fontsize=7)
    f.colorbar(h, ax=ax, ticks=[0, .5, 1, 1.5], label="|U|/U", location="bottom", shrink=0.4, aspect=30)
    save(f, "Windsor_zoom", 300)


if __name__ == "__main__":
    if sys.argv[1] == "dict":
        dictionary(Path(sys.argv[2]), sys.argv[3], sys.argv[4])
    else:
        figures(Path(sys.argv[2]), sys.argv[3], dict(a.split("=", 1) for a in sys.argv[4:]))
