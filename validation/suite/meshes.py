"""Cartesian background meshes with static refinement in nested boxes (topoSet + refineMesh,
hanging nodes), boundary data from patch face centres, sampling helpers."""
import os
import re
import shutil
from pathlib import Path

import numpy as np

import common
import geometry
from common import write_dict
from foamio import read_field


def refined(d, lo, hi, h0, boxes, patches, two_d=True, thickness=None, cells=None):
    """blockMesh of lo..hi with cells of size h0, then one level of refinement (by 2 in x, y and,
    in 3-D, z) per box of `boxes` (list of (lo, hi), applied in order: nested boxes give nested
    levels). cells: the background cell numbers (nx, ny, nz) instead (cells not quite cubic, for a
    domain whose sides have no convenient common divisor; h0 is then not used). Returns the number
    of cells."""
    d = Path(d)
    lo, hi = np.array(lo, float), np.array(hi, float)
    n = list(cells) if cells else [int(round((hi[i] - lo[i])/h0)) for i in range(3)]
    if two_d:
        hi[2] = lo[2] + (thickness or h0)
        n[2] = 1
    assert cells or all(abs((hi[i] - lo[i])/n[i] - h0) < 1e-9*h0 for i in range(2)), "domain not a multiple of h0"
    geometry.box(d, lo, hi, n, patches)
    if not (d / "system" / "controlDict").exists():
        geometry.control_dict(d, "blockMesh")
    for f in ("fvSchemes", "fvSolution"):
        if not (d / "system" / f).exists():
            (d / "system" / f).write_text((common.TUTORIALS / "cylinderRe1" / "system" / f).read_text())
    common.sh("blockMesh", d, "log.blockMesh")
    dirs = "(tan1 tan2)" if two_d else "(tan1 tan2 normal)"
    write_dict(d / "system" / "refineMeshDict", "dictionary", "refineMeshDict", """
set refine; coordinateSystem global;
globalCoeffs { tan1 (1 0 0); tan2 (0 1 0); }
directions %s; useHexTopology true; geometricCut false; writeMesh false;
""" % dirs)
    for i, (blo, bhi) in enumerate(boxes):
        blo, bhi = np.array(blo, float), np.array(bhi, float)
        if two_d:
            blo[2], bhi[2] = lo[2] - 1, hi[2] + 1
        write_dict(d / "system" / "topoSetDict", "dictionary", "topoSetDict", """
actions ( { name refine; type cellSet; action new; source boxToCell; box %s %s; } );
""" % (common.foam_value(blo), common.foam_value(bhi)))
        common.sh("topoSet", d, "log.topoSet.%d" % i)
        common.sh("refineMesh -overwrite -dict system/refineMeshDict", d, "log.refineMesh.%d" % i)
    common.sh("checkMesh -constant", d, "log.checkMesh")
    return common.last_match((d / "log.checkMesh").read_text(), r"cells:\s+(\d+)", cast=int)


def amr(d, regions, max_level, n_cut=2):
    """refine the blockMesh of case d once with ibmRefineFvMesh (refineInterval 0: the cut cells and
    n_cut cell layers at max_level, raised by the given regions) and make the result the mesh of d:
    one ibmSimpleFoam iteration in d/amrMesh with the case's ibmProperties and fields, its mesh then
    in d/constant/polyMesh (the background kept as polyMesh.background). A mesh refined once runs as
    a static case (gate G12 a: bit-identical), so the case continues as with any other mesh.
    Returns the number of cells (doc/amrTier2Plan.md step 2)."""
    d, m = Path(d), Path(d) / "amrMesh"
    if not (m / "1" / "polyMesh").exists():
        for x in ("0", "constant", "system"):
            shutil.copytree(d / x, m / x, dirs_exist_ok=True)
        for f in ("fvSchemes", "fvSolution"):
            (m / "system" / f).write_text((common.TUTORIALS / "cylinderRe1" / "system" / f).read_text())
        geometry.control_dict(m, "ibmSimpleFoam", endTime=1, deltaT=1, writeInterval=1)
        write_dict(m / "constant" / "dynamicMeshDict", "dictionary", "dynamicMeshDict",
                   "dynamicFvMesh ibmRefineFvMesh;\nibmRefineFvMeshCoeffs\n{\n    maxLevel %d;\n"
                   "    nCutCellLayers %d;\n    refineInterval 0;\n    regions { %s }\n}\n"
                   % (max_level, n_cut, regions))
        common.sh("ibmSimpleFoam", m, "log.ibmSimpleFoam")
    if not (d / "constant" / "polyMesh.background").exists():
        (d / "constant" / "polyMesh").rename(d / "constant" / "polyMesh.background")
        shutil.copytree(m / "1" / "polyMesh", d / "constant" / "polyMesh")
    return int(re.findall(r"refined from \d+ to (\d+)", (m / "log.ibmSimpleFoam").read_text())[-1])


def face_centres(d):
    """{patch: (n, 3) face centres} from writeCellCentres at time 0"""
    (Path(d) / "0").mkdir(exist_ok=True)
    common.sh("postProcess -func writeCellCentres -time 0", d, "log.writeCellCentres")
    _, pc = read_field(os.path.join(d, "0", "C"))
    return pc


def vector_list(U):
    return "nonuniform List<vector> %d (%s)" % (len(U), " ".join("(%r %r %r)" % tuple(map(float, u)) for u in U))


def write_fields(d, fields, two_d=True):
    """fields: name -> (class, dimensions, internal, {patch: entries})"""
    for name, (cls, dims, internal, bcs) in fields.items():
        bc = "\n".join("    %s { %s }" % (p, e) for p, e in bcs.items())
        if two_d:
            bc += "\n    frontAndBack { type empty; }"
        write_dict(Path(d) / "0" / name, cls, name, "dimensions %s;\ninternalField %s;\nboundaryField\n{\n%s\n}\n"
                   % (dims, internal, bc))


def fluid_cells(d, t):
    """centroids, alpha, cell volume weights of the fluid cells (geometry at time 0 or t)"""
    C, _ = read_field(os.path.join(d, "0", "C"))
    geo = t if os.path.exists(os.path.join(d, t, "ibmAlpha")) else "0"
    a, _ = read_field(os.path.join(d, geo, "ibmAlpha"))
    return common.value_points(d, t, C), a


def point_value(xc, a, f, x0, h, radius=2.5, quadratic=False):
    """value at x0 (e.g. a wall point) by a least-squares fit (linear or quadratic, in x and y) over
    the fluid cells within radius*h, weighted by alpha"""
    dx = xc[:, :2] - np.asarray(x0, float)[:2]
    m = (a > 0) & (np.hypot(dx[:, 0], dx[:, 1]) < radius*h)
    X = dx[m]/h
    cols = [np.ones(len(X)), X[:, 0], X[:, 1]]
    if quadratic:
        cols += [X[:, 0]**2, X[:, 0]*X[:, 1], X[:, 1]**2]
    A = np.column_stack(cols)*np.sqrt(a[m])[:, None]
    c, *_ = np.linalg.lstsq(A, f[m]*np.sqrt(a[m]), rcond=None)
    return float(c[0])


def nested_boxes(fine_lo, fine_hi, h0, n, dom_lo, dom_hi, margin=12, wake=0.0):
    """boxes of refinement levels 1..n (coarse to fine) around the finest box: each coarser box is
    the next finer one grown by `margin` cells of its own level (x-max by (1 + wake) times that, for
    a wake), clipped to the domain"""
    boxes = [(np.array(fine_lo, float), np.array(fine_hi, float))]
    for i in range(n - 1, 0, -1):
        lo, hi = boxes[0]
        w = margin*h0/2**i
        lo, hi = lo - w, hi + w
        hi[0] += wake*w
        boxes.insert(0, (np.maximum(lo, dom_lo), np.minimum(hi, dom_hi)))
    out = []
    for lo, hi in boxes:   # snap to the mesh lines of the level being refined (h0/2^(i-1))
        out.append((lo, hi))
    return [(tuple(lo), tuple(hi)) for lo, hi in out]


def force_history(d, depth):
    """t, total force per unit depth (n, 3) from postProcessing/ibmForces (all restarts)"""
    rows = []
    for f in sorted(Path(d).glob("postProcessing/ibmForces/*/forces.dat"), key=lambda p: float(p.parent.name)):
        rows.append(np.loadtxt(f, ndmin=2))
    h = np.vstack(rows)
    return h[:, 0], (h[:, 1:4] + h[:, 4:7])/depth


def moment_history(d, depth):
    """t, total moment per unit depth (n, 3) about the centre of the first body, from
    postProcessing/ibmForces/*/moments.dat (all restarts; C1)"""
    rows = []
    for f in sorted(Path(d).glob("postProcessing/ibmForces/*/moments.dat"), key=lambda p: float(p.parent.name)):
        rows.append(np.loadtxt(f, ndmin=2))
    h = np.vstack(rows)
    return h[:, 0], (h[:, 1:4] + h[:, 4:7])/depth


def periodic_statistics(t, cl, cd, window, cm=None):
    """means and r.m.s. of the fluctuations over the whole C_L cycles in the last `window` time units
    (the whole window if not oscillating), Strouhal frequency (per time unit) from the up-crossings
    of C_L through its mean (nan if not oscillating). A window that is not a whole number of cycles
    biases the mean by up to amplitude/(pi * cycles): 0.02 in C_L for V12, alpha = 1. cm (optional,
    same times): moment coefficient, mean and r.m.s. over the same cycles. The averages weight each
    sample by its time step: averages over the samples are biased where the step follows the Courant
    number (C_L of the body-fitted V12, alpha = 1: 0.45 %)."""
    s = t >= t[-1] - window
    t, cl, cd = t[s], cl[s], cd[s]
    cm = cm[s] if cm is not None else None
    dt = np.gradient(t)
    x = cl - np.average(cl, weights=dt)
    i = np.where((x[:-1] < 0) & (x[1:] >= 0))[0]
    tc = t[i] - x[i]*(t[i + 1] - t[i])/(x[i + 1] - x[i])
    oscillating = len(tc) >= 3 and np.sqrt(np.mean(x**2)) > 1e-3
    if oscillating:
        w = (t >= t[i[0] + 1]) & (t <= t[i[-1]])
        cl, cd, dt = cl[w], cd[w], dt[w]
        cm = cm[w] if cm is not None else None
    mean = lambda x: float(np.average(x, weights=dt))
    rms = lambda x: float(np.sqrt(mean((x - mean(x))**2)))
    m = {"C_L": mean(cl), "C_D": mean(cd), "C_Lrms": rms(cl), "C_Drms": rms(cd)}
    m["f"] = float((len(tc) - 1)/(tc[-1] - tc[0])) if oscillating else float("nan")
    if cm is not None:
        m.update(C_M=mean(cm), C_Mrms=rms(cm))
    return m
