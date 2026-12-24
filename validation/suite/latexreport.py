"""Figures and LaTeX tables of one commit's results, for the consolidated report:
results/<commit>/figures/<ID>_<what>.{pdf,png} from the result JSONs and the case directories
they name (flow pictures of the 2-D cases: flowfield.py), results/<commit>/tables/<ID>.tex (every check: status, value, reference, tolerance,
note). The narrative (results/<commit>/report/report.tex) includes them.

    latexreport.py <commit> [ID=commit ...] [status=c]   (ID=commit: that case from another commit's runs;
    status=c[,c...]: the newest full runs; the overview takes the newest of each gate and case;
    overview=ID:c[,ID:c...]: the overview shows the run of c for these IDs (a newer run that was
    superseded by one not available here, e.g. a continued run evaluated elsewhere);
    chapter=c:ID,ID,...[;c2:ID,...]: the chapters of these tier-1 gates and cases show the runs of c)

Diagnostic runs outside the suite (V5 time step / outer correctors, V12 outer correctors) are
read from ~/runs/suite/diag_V5 and diag_V12 when present."""
import json
import re
import sys
from pathlib import Path

import numpy as np

import matplotlib
matplotlib.use("Agg")   # before flowfield imports pyplot (a stale DISPLAY hangs the default backend)
import matplotlib.pyplot as plt   # noqa: E402
from matplotlib.backends.backend_pdf import PdfFile   # noqa: E402

import common
import flowfield
import report

sys.path.insert(0, str(common.VALIDATION))
from foamio import latest_time, read_field   # noqa: E402

# categorical slots in fixed order (validated palette), markers as the second channel
C = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]
M = ["o", "s", "^", "D", "v", "P", "X", "*"]
REF = "#3b3b3b"
STATUS = {"PASS": "passc", "FAIL": "failc", "REPORT": "reportc"}

plt.rcParams.update({"font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8, "legend.fontsize": 7,
                     "xtick.labelsize": 7, "ytick.labelsize": 7, "lines.linewidth": 1.4, "lines.markersize": 4,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
                     "grid.color": "#e4e4e4", "grid.linewidth": 0.5, "legend.frameon": False,
                     "savefig.bbox": "tight", "savefig.dpi": 160})


class _Bits8:
    """an image saved with 8 bits per pixel: matplotlib (3.6) stores images of 16 colours or fewer with 1 to 4 bits
    and does not declare it in the decode parameters, so that every PDF viewer shears them"""

    def __init__(self, img):
        self.img = img

    def save(self, buffer, **kw):
        self.img.save(buffer, **kw, **({"bits": 8} if self.img.mode == "P" else {}))


_writePng = PdfFile._writePng
PdfFile._writePng = lambda self, img: _writePng(self, _Bits8(img))


class Out:
    def __init__(self, d):
        self.d = d
        (d / "figures").mkdir(exist_ok=True)
        (d / "tables").mkdir(exist_ok=True)

    def save(self, fig, name):
        for ax in fig.axes:   # log abscissae of mesh sequences: label the meshes themselves
            if ax.get_xscale() != "log" or getattr(ax, "keep_ticks", False):
                continue
            x = sorted({float(v) for ln in ax.get_lines() for v in np.atleast_1d(ln.get_xdata())
                        if np.isfinite(v) and v > 0})
            if 1 < len(x) <= 10:
                ax.xaxis.set_major_locator(matplotlib.ticker.FixedLocator(x))
                ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: "%g" % v))
                ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
        for ext in ("pdf", "png"):
            fig.savefig(self.d / "figures" / ("%s.%s" % (name, ext)))
        plt.close(fig)
        print("  figure", name)


def slope(ax, x0, y0, p, x1, label=None):
    """guide line of order p through (x0, y0) for h = 1/N plotted against N"""
    x = np.array([x0, x1])
    ax.plot(x, y0*(x/x0)**(-p), color=REF, lw=0.8, ls=":")
    ax.annotate(label or "order %g" % p, (x1, y0*(x1/x0)**(-p)), fontsize=6.5, color=REF,
                xytext=(0, -3), textcoords="offset points", va="top", ha="right")


def loglog(ax, xlabel="N", ylabel=None):
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(xlabel)
    if ylabel:
        ax.set_ylabel(ylabel)


def series(ax, i, x, y, label, ls="-", **kw):
    ax.plot(x, y, ls, color=C[i], marker=M[i], label=label, **kw)


# ---------------------------------------------------------------------------------------- tables

TEX = {"\\": r"\textbackslash{}", "&": r"\&", "%": r"\%", "#": r"\#", "_": r"\_", "^": r"\^{}", "~": r"\~{}",
       "{": r"\{", "}": r"\}", "|": r"\textbar{}", "<=": r"$\le$", ">=": r"$\ge$", "±": r"$\pm$", "<": r"$<$",
       ">": r"$>$"}


def tex(s):
    # one pass: a replacement must not be escaped again (the braces of \^{} were)
    return re.sub(r"<=|>=|[\\&%#_^~{}|±<>]", lambda m: TEX[m.group()], str(s))


def brk(s):
    """tex() with break points after underscores and slashes (long case and metric names)"""
    return tex(s).replace(r"\_", r"\_\allowbreak{}").replace("/", r"/\allowbreak{}")


# fixed column widths that add up to less than the text width (status box ~1.2 cm, 10 x 3 pt
# column separation): check, value, reference, tolerance, note
COLS = (r"@{}l p{0.36\textwidth} >{\raggedleft\arraybackslash}p{0.09\textwidth} "
        r">{\raggedleft\arraybackslash}p{0.09\textwidth} >{\raggedright\arraybackslash}p{0.10\textwidth} "
        r">{\raggedright\arraybackslash}p{0.20\textwidth}@{}")


def fmt(v):
    if v is None:
        return "--"
    if isinstance(v, float):
        return "%.4g" % v
    return str(v)


def baseline_of(r):
    """the baseline stored now, {} without one"""
    f = common.SUITE / "baseline" / ("%s.json" % r["id"])
    return json.loads(f.read_text()) if f.exists() else {}


def regression_badge(r, status):
    """badge of a regression check. A FAIL against a baseline that has since been replaced by this run or a
    later one is a change the user has accepted: CHANGED, not FAIL"""
    if status == "FAIL" and baseline_of(r).get("started", "") >= r["started"]:
        return r"\stchanged"
    return r"\st" + status.lower()


def table(out, r, name=None, keep=lambda c: True, notes=True):
    L = [r"\begin{longtable}{%s}" % COLS, r"\toprule",
         r"status & check & value & reference & tol. & note\\", r"\midrule", r"\endhead"]
    for c in r["checks"]:
        if not keep(c) or c["name"] == "baseline":
            continue
        note = (c["note"] or "") if notes else ""
        new = re.search(r"not in baseline: (.*)", note)   # one row must fit on a page
        if new and new.group(1).count(",") >= 6:
            note = note[:new.start()] + "not in baseline: %d metrics" % (new.group(1).count(",") + 1)
        badge = regression_badge(r, c["status"]) if report.is_regression(c) else r"\st" + c["status"].lower()
        L.append(r"%s & %s & %s & %s & {\scriptsize %s} & {\scriptsize %s}\\" % (
            badge, brk(c["name"]), tex(fmt(c["value"])), tex(fmt(c["ref"])),
            brk(c["tol"] or "--"), brk(note)))
    L += [r"\bottomrule", r"\end{longtable}"]
    (out.d / "tables" / ("%s.tex" % (name or r["id"]))).write_text("\n".join(L) + "\n")


def current(commit, other, status, pin=None):
    """the newest run of every gate and case (tiers 1 and 2) among the report commit, its ID=commit
    overrides and the status commit: what the overview shows; pin {ID: c}: that run instead"""
    ids = ["G%d" % i for i in range(1, 13)] + ["V%d" % i for i in range(1, 19)] + ["V6G"]
    res = []
    for k in ids:
        dirs = [pin[k]] if pin and k in pin else [commit, other.get(k, commit), *(status or commit).split(",")]
        cand = [common.SUITE / "results" / c / ("%s.json" % k) for c in dirs]
        cand = [dict(json.loads(f.read_text()), _dir=f.parent.name) for f in cand if f.exists()]
        if cand:
            # a run copied into two directories (_hk2, _hk2v2506): the one that names its platform in full
            res.append(max(cand, key=lambda r: (r["started"], len(r["_dir"]))))
    # gates, then tier 1, then tier 2
    return sorted(res, key=lambda r: (r["id"][0] == "V", str(r["TIER"]), int(re.match(r"\d+", r["id"][1:]).group()),
                                      r["id"]))


def run_label(r):
    """the commit of a run, and the platform of a results directory <commit>_<platform> (hk2v2506: HoreKa 2,
    OpenFOAM v2506)"""
    d = r.get("_dir", r["commit"])
    plat = {"hk2v2506": "HK2 v2506"}.get(d[len(r["commit"]) + 1:], tex(d[len(r["commit"]) + 1:]))
    return r"\texttt{%s}%s" % (r["commit"], r" {\scriptsize %s}" % plat if d != r["commit"] else "")


def summary_table(out, res):
    """overview: the checks against exact and reference data of the newest run of every gate and case,
    and separately its baseline (baseline/<ID>.json): accepted from this run, or the change against it
    (a FAIL there is a change, intended or not, not a wrong result)"""
    L = [r"\setlength{\tabcolsep}{4pt}\begin{tabular}{@{}l >{\raggedright\arraybackslash}p{0.38\textwidth} l c r r r "
         r">{\raggedright\arraybackslash}p{0.19\textwidth}@{}}", r"\toprule",
         r"id & title & run & checks & P & F & R & baseline\\"]
    group = None
    for r in res:
        g = "gates" if r["id"].startswith("G") else "tier %s" % r["TIER"]
        if g != group:
            L += [r"\midrule", r"\multicolumn{8}{@{}l}{\itshape %s}\\" % g]
        group = g
        cs = [c for c in r["checks"] if c["name"] != "baseline" and not report.is_regression(c)]
        n = {s: sum(c["status"] == s for c in cs) for s in STATUS}
        st = "\\st" + report.reference_status(r).lower()
        bj = baseline_of(r)
        b = bj.get("commit")
        if b is None:
            base = "none"
        elif bj["started"] == r["started"] or bj.get("accepted_from", b) == r["_dir"]:   # the same run, also a copy of it
            base = r"accepted from this run"
        elif not any(report.is_regression(c) for c in r["checks"]):
            base = r"\texttt{%s}, not compared" % b
        else:
            bs = report.baseline_status(r)   # against the baseline at evaluation time, which may since have changed
            was = sorted({m for c in r["checks"] if report.is_regression(c)
                          for m in re.findall(r"baseline (\w+)", c["name"] + " " + str(c.get("note") or ""))})
            base = r"%s vs.\ \texttt{%s}" % (regression_badge(r, bs), ", ".join(was) or "?") if bs else ""
            base += (r" (now \texttt{%s})" % b) if was != [b] else ""
        L.append(r"\hyperref[sec:%s]{%s} & %s & %s & %s & %d & %d & %d & {\scriptsize %s}\\" % (
            r["id"], r["id"], tex(r["TITLE"]), run_label(r), st, n["PASS"], n["FAIL"], n["REPORT"], base))
    L += [r"\bottomrule", r"\end{tabular}"]
    (out.d / "tables" / "summary.tex").write_text("\n".join(L) + "\n")


# ---------------------------------------------------------------------------------------- gates

def g1(out, r):
    rows = r["data"]["rows"]
    fig, ax = plt.subplots(1, 2, figsize=(6.6, 2.5))
    groups = [(2, False, 32, "2-D cylinder, outside, nSub 32"), (2, True, 32, "2-D cylinder, inside, nSub 32"),
              (2, False, 8, "2-D cylinder, outside, nSub 8"), (3, False, 16, "3-D sphere, outside, nSub 16"),
              (3, True, 16, "3-D sphere, inside, nSub 16")]
    for i, (dim, inv, ns, lab) in enumerate(groups):
        s = sorted([x for x in rows if (x["dim"], x["invert"], x["ns"]) == (dim, inv, ns)], key=lambda x: x["N"])
        if not s:
            continue
        N = [x["N"] for x in s]
        series(ax[0], i, N, [abs(x["eA"]) for x in s], lab, ls="--" if ns == 8 else "-")
        series(ax[1], i, N, [abs(x["eV"]) for x in s], lab, ls="--" if ns == 8 else "-")
    loglog(ax[0], ylabel="rel. wall-area error")
    loglog(ax[1], ylabel="rel. volume error")
    slope(ax[0], 20, 3e-3, 2, 160)
    ax[1].axhline(1e-4, color=REF, lw=0.8, ls="--")
    ax[1].annotate("tolerance 1e-4", (20, 1.15e-4), fontsize=6.5, color=REF)
    ax[0].set_title("wall area (order $\\geq$ 1.8)")
    ax[1].set_title("fluid volume (bounded)")
    ax[1].legend(loc="upper left", bbox_to_anchor=(1.02, 1))
    out.save(fig, "G1_geometry")


def g2(out, r):
    rows = [x for x in r["data"]["rows"] if x["dim"] == 2 and x["L2"] is not None]
    probs = ["LD", "LN", "CD", "CN", "GQ"]
    fig, ax = plt.subplots(1, 5, figsize=(9.5, 2.3), sharey=True)
    for a, p in zip(ax, probs):
        for i, (ma, so, lab) in enumerate(((0, 1, "unlinked"), (0.5, 1, "mergeAlpha 0.5"),
                                           (0, 0, "unlinked, secondOrder off"))):
            s = sorted([x for x in rows if x["prob"] == p and x["ma"] == ma and x["so"] == so], key=lambda x: x["N"])
            if s:
                series(a, i, [x["N"] for x in s], [x["L2"] for x in s], lab, ls="--" if so == 0 else "-")
        loglog(a)
        a.set_title(p)
        slope(a, 20, 1.2e-3 if p != "GQ" else 1e-2, 2 if p != "GQ" else 1, 160)
    ax[0].set_ylabel("L2 error")
    ax[0].legend(*ax[0].get_legend_handles_labels(), loc="upper left", bbox_to_anchor=(0, -0.25), ncol=3)
    out.save(fig, "G2_operators")


def g3(out, r):
    rows = r["data"]["rows"]
    fig, ax = plt.subplots(1, 2, figsize=(5.8, 2.4), layout="constrained")
    for i, ma in enumerate((0.0, 0.5)):
        s = sorted([x for x in rows if float(x["ma"]) == ma], key=lambda x: x["N"])
        lab = "mergeAlpha %g" % ma
        series(ax[0], i, [x["N"] for x in s], [x["maxU"] for x in s], lab)
        series(ax[1], i, [x["N"] for x in s], [x["maxEp"] for x in s], lab)
    loglog(ax[0], ylabel="max |U| (spurious)")
    loglog(ax[1], ylabel="max |p + y| (pressure error)")
    slope(ax[0], 40, 1.5e-4, 2, 160)
    slope(ax[1], 40, 3e-2, 1, 160)
    ax[0].legend()
    out.save(fig, "G3_hydrostatic")


def g6(out, r):
    m = r["data"]["metrics"]
    k = list(m)
    v = [m[x] for x in k]
    tol = [1e-8 if x.startswith("steady") else 1e-9 for x in k]
    fig, ax = plt.subplots(figsize=(5.5, 0.6 + 0.2*len(k)))
    y = np.arange(len(k))
    eu = np.array(["_euler" in x for x in k])
    ax.barh(y[~eu], np.array(v)[~eu], color=C[0], height=0.55,
            label="tutorial scheme (moving: backward + ddtCorr)" if eu.any() else None)
    if eu.any():   # the moving cases once more with Euler without ddtCorr (since f15090a)
        ax.barh(y[eu], np.array(v)[eu], color=C[1], height=0.55, label="moving, Euler without ddtCorr")
    ax.scatter(tol, y, marker="|", s=120, color=REF, label="tolerance", zorder=3)
    ax.set_yticks(y)
    ax.set_yticklabels([x.replace("_budget", "") for x in k])
    ax.set_xscale("log")
    ax.set_xlim(1e-13, 1e-7)
    ax.set_xlabel("budget error per step (relative)")
    ax.invert_yaxis()
    ax.legend(loc="upper center", bbox_to_anchor=(0.4, -0.18), ncol=3)
    out.save(fig, "G6_budgets")


def g8(out, r):
    F = r["data"]["forces"]
    lab, val = [], []
    for n in (4, 6):
        lab.append("cylinder drag, %d ranks" % n)
        val.append(abs(F["cylinder_np%d" % n][0]/F["cylinder_np1"][0] - 1))
        lab.append("channel $G$, %d ranks" % n)
        val.append(abs(F["channel_np%d" % n][0]/F["channel_np1"][0] - 1))
    fig, ax = plt.subplots(figsize=(5.0, 1.8))
    y = np.arange(len(lab))
    floor = 1e-16
    ax.barh(y, [max(v, floor) for v in val], color=C[0], height=0.55)
    for yi, v in zip(y, val):
        if v == 0:
            ax.annotate("identical (0)", (floor, yi), xytext=(4, 0), textcoords="offset points", va="center",
                        fontsize=6.5)
    ax.axvline(1e-8, color=REF, ls="--", lw=0.8)
    ax.annotate("tolerance", (1e-8, len(lab) - 0.6), fontsize=6.5, color=REF, xytext=(3, 0),
                textcoords="offset points")
    ax.set_yticks(y)
    ax.set_yticklabels(lab)
    ax.set_xscale("log")
    ax.set_xlim(floor/3, 1e-6)
    ax.set_xlabel("|parallel / serial - 1|")
    ax.invert_yaxis()
    out.save(fig, "G8_decomposition")


def g9(out, r):
    rows = r["data"]["rows"]
    base = dict(ma=0.5, conv=True)
    grp = [("Hiemenz level, f 0.1", dict(kind="hiemenz", tan=0, f=0.1, bf=False)),
           ("Hiemenz level, f 0.5", dict(kind="hiemenz", tan=0, f=0.5, bf=False)),
           ("Hiemenz level, f 0.9", dict(kind="hiemenz", tan=0, f=0.9, bf=False)),
           ("Hiemenz tan 1/3", dict(kind="hiemenz", tan=1/3, bf=False)),
           ("Hiemenz 45°", dict(kind="hiemenz", tan=1, bf=False)),
           ("Hiemenz body-fitted", dict(kind="hiemenz", bf=True)),
           ("Homann 3-D, level", dict(kind="homann", tan=0, bf=False)),
           ("Homann 3-D, tan 1/3", dict(kind="homann", tan=1/3, bf=False))]
    fig, ax = plt.subplots(1, 4, figsize=(10, 2.6))
    for i, (lab, kw) in enumerate(grp):
        s = [x for x in rows if all(abs(x[k] - v) < 1e-6 if isinstance(v, float) else x[k] == v
                                    for k, v in {**kw, **base}.items())]
        s.sort(key=lambda x: x["N"])
        if not s:
            continue
        N = [x["N"] for x in s]
        series(ax[0], i, N, [x["uL2"] for x in s], lab)
        series(ax[1], i, N, [x["pL2i"] for x in s], lab)
        series(ax[2], i, N, [x["pLinfi"] for x in s], lab)
        series(ax[3], i, N, [x["pLinf"] for x in s], lab)
    for a, t in zip(ax, ("u, L2 (all fluid cells)", "p, L2 (interior)", "p, max (interior)",
                         "p, max (all, incl. the junction)")):
        loglog(a)
        a.set_title(t)
        slope(a, 20, 1e-2, 2, 160)
    ax[0].set_ylabel("error")
    ax[3].legend(loc="upper left", bbox_to_anchor=(1.02, 1))
    out.save(fig, "G9_stagnation")


# ---------------------------------------------------------------------------------------- cases

def v1(out, r):
    rows = r["data"]["rows"]
    fig, ax = plt.subplots(1, 2, figsize=(6.2, 2.5))
    for i, (ma, so, lab) in enumerate(((0.5, 1, "linked (mergeAlpha 0.5)"), (0.0, 1, "unlinked"),
                                       (0.0, 0, "unlinked, secondOrder off"))):
        s = sorted([x for x in rows if float(x["ma"]) == ma and x["so"] == so], key=lambda x: x["N"])
        N = [x["N"] for x in s]
        series(ax[0], i, N, [x["uL2"] for x in s], lab, ls="--" if so == 0 else "-")
        series(ax[1], i, N, [x["pL2"] for x in s], lab, ls="--" if so == 0 else "-")
    loglog(ax[0], ylabel="u error, L2")
    loglog(ax[1], ylabel="p error, L2")
    slope(ax[0], 40, 8e-4, 2, 320)
    slope(ax[1], 40, 3e-3, 2, 320)
    slope(ax[1], 40, 1.5e-2, 1, 320)
    ax[0].set_title("velocity: second order")
    ax[1].set_title("pressure: below second order (open)")
    ax[1].legend(loc="upper left", bbox_to_anchor=(1.02, 1))
    out.save(fig, "V1_taylorCouette")


def v2(out, r):
    rows = r["data"]["rows"]
    fig, ax = plt.subplots(1, 2, figsize=(6.4, 2.5))
    for i, (w, ma, lab) in enumerate((("noSlip", 0.5, "no slip, mergeAlpha 0.5"), ("noSlip", 0.0, "no slip, unlinked"))):
        s = sorted([x for x in rows if x["wall"] == w and float(x["ma"]) == ma], key=lambda x: x["N"])
        series(ax[0], i, [x["N"] for x in s], [x["F"] for x in s], lab)
    ax[0].axhline(5.83958, color=REF, ls="--", lw=0.9)
    ax[0].annotate("body-fitted M = 256", (41, 5.8405), fontsize=6.5, color=REF)
    s = sorted([x for x in rows if x["wall"] == "freeSlip"], key=lambda x: x["N"])
    series(ax[1], 2, [x["N"] for x in s], [x["F"] for x in s], "free slip, mergeAlpha 0.5")
    ax[1].axhline(4.00318, color=REF, ls="--", lw=0.9)
    ax[1].annotate("body-fitted zero shear M = 256", (41, 4.0037), fontsize=6.5, color=REF)
    for a in ax:
        a.set_xscale("log")
        a.set_xlabel("N")
        a.set_ylabel("drag")
        a.legend(loc="lower right")
    ax[0].set_title("no slip")
    ax[1].set_title("free slip (stress-free wall, zeroShear)")
    out.save(fig, "V2_cylinderRe1")


def v3(out, r):
    root = Path(r["cases"])

    def fx(d):
        dat = np.loadtxt(sorted(d.glob("postProcessing/ibmForces/*/forces.dat"))[-1])
        Cf, _ = read_field(str(d / "0" / "Cf"))
        return dat[:, 0], (dat[:, 1] + dat[:, 4])/(2*Cf[:, 2].max())

    fig, ax = plt.subplots(1, 2, figsize=(9.0, 2.5), layout="constrained")
    h = np.load(common.VALIDATION / "ref_osc_fill.npz", allow_pickle=True)["history"]
    s = h[:, 0] > 0.3
    ax[0].plot(h[s, 0], h[s, 5], color=REF, lw=2.6, alpha=0.35, label="notebook (--fillUncovered)")
    for i, opt in enumerate(("notebook", "default")):
        t, F = fx(root / ("osc_" + opt))
        s = t > 0.3
        ax[0].plot(t[s], F[s], color=C[i], lw=0.9, label="OpenFOAM, %s options" % opt)
    ax[0].set_xlabel("t")
    ax[0].set_ylabel("$F_x$")
    ax[0].set_title("oscillating cylinder, after the impulsive start")
    ax[0].legend(loc="lower right")
    for i, (case, ref, lab) in enumerate((("osc_notebook", "ref_osc_fill.npz", "oscillating"),
                                          ("gal_notebook", "ref_gal_seamFix_fill.npz", "translating"))):
        h = np.load(common.VALIDATION / ref, allow_pickle=True)["history"]
        t, F = fx(root / case)
        n = min(len(t), len(h))
        e = (F[:n] - h[:n, 5])/np.abs(h[10:n, 5]).max()   # after the impulsive start (first 10 steps)
        ax[1].plot(t[10:n]/t[n - 1], e[10:], color=C[[0, 2][i]], lw=0.9,
                   label="%s (steps 1-2: %.1e of the peak)" % (lab, np.abs(F[:3] - h[:3, 5]).max()/np.abs(h[:n, 5]).max()))
    ax[1].set_xlabel("$t / t_{end}$")
    ax[1].set_ylabel("$(F_x - F_{x,nb})$ / max$|F_{x,nb}|$")
    ax[1].set_title("OpenFOAM $-$ notebook, notebook options, after step 10")
    ax[1].legend(loc="upper left", bbox_to_anchor=(1.02, 1))
    out.save(fig, "V3_moving")


def v4(out, r):
    rows = r["data"]["rows"]
    ib = sorted([x for x in rows if x["kind"] == "ibm"], key=lambda x: x["N"])
    bf = sorted([x for x in rows if x["kind"] == "bf"], key=lambda x: x["M"])
    fig, ax = plt.subplots(figsize=(3.4, 2.4))
    series(ax, 0, [x["N"] for x in ib], [x["ratio"] for x in ib], "immersed wall")
    series(ax, 1, [x["M"] for x in bf], [x["ratio"] for x in bf], "body-fitted (cells per side)")
    ax.axhspan(bf[-1]["ratio"]*0.99, bf[-1]["ratio"]*1.01, color="#e8e8e8", lw=0, label="±1 % of body-fitted M = 128")
    ax.set_xscale("log")
    ax.set_xlabel("N, M")
    ax.set_ylabel("scalar content / source rate")
    ax.legend()
    out.save(fig, "V4_scalar")


def v5_history(d, hmin):
    rows = [np.loadtxt(f) for f in sorted(Path(d).glob("postProcessing/ibmForces/*/forces.dat"),
                                          key=lambda p: float(p.parent.name))]
    h = np.vstack(rows)
    t, F = h[:, 0], (h[:, 1:4] + h[:, 4:7])/(4*hmin)
    return t, 2*F[:, 0]/0.1, 2*F[:, 1]/0.1


def v5(out, r, diag):
    import reference_dfg as dfg
    st = r["data"]["steady"]
    B = dfg.BENCH1
    fig, ax = plt.subplots(1, 3, figsize=(8.4, 2.4), layout="constrained")
    for a, q, lab in zip(ax, ("C_D", "C_L", "dp"), ("$C_D$", "$C_L$", "$\\Delta p$")):
        Dh = [x["Dh"] for x in st]
        series(a, 0, Dh, [x[q] for x in st], "immersed")
        a.axhline(B[q], color=REF, ls="--", lw=0.9, label="reference (Nabh 1998)")
        a.set_xscale("log")
        a.set_xlabel("D/h")
        a.set_title("2D-1, " + lab)
    Ce, p = common.richardson([1/x["Dh"] for x in st], [x["C_D"] for x in st])
    ax[0].plot([st[-1]["Dh"]*2], [Ce], "x", color=C[1], label="Richardson (order %.2f)" % p)
    ax[0].legend()
    out.save(fig, "V5_2D1_convergence")

    # 2D-2: the last cycle of each run against FeatFlow level 6
    root = Path(r["cases"])
    # the one-pass runs are the diagnostic of finding 6 (code d05799c, before the sliver fix, which
    # changes V5 by 4e-4)
    one = common.RUNS / "d05799c" / "V5"
    runs = [(one / "re100_k0.nOuter1", 0.0025, "D/h 40, 1 pass, $\\Delta t$ (d05799c)"),
            (diag / "dt2", 0.0025, "D/h 40, 1 pass, $\\Delta t/2$ (d05799c)"),
            (root / "re100_k0", 0.0025, "D/h 40, 3 outer correctors"),
            (one / "re100_k1.nOuter1", 0.00125, "D/h 80, 1 pass (d05799c)"),
            (root / "re100_k1", 0.00125, "D/h 80, 3 outer correctors")]
    tr, cdr, clr, _ = dfg.bench2_cycle()
    R = dfg.bench2_summary()[6]
    fig, ax = plt.subplots(1, 3, figsize=(9.6, 2.5), gridspec_kw={"width_ratios": [1.2, 1.2, 1]})
    ax[0].plot(tr*R["St"]/0.1, clr, color=REF, lw=2.6, alpha=0.35, label="FeatFlow level 6")
    ax[1].plot(tr*R["St"]/0.1, cdr, color=REF, lw=2.6, alpha=0.35)
    dev, names, done = [], [], []
    for i, (d, hmin, lab) in enumerate(runs):
        if not d.exists():
            continue
        t, cd, cl = v5_history(d, hmin)
        complete = t[-1] > 16 - 1e-3
        s = t > t[-1] - 3.0
        c = dfg.cycle_statistics(t[s], cd[s], cl[s])
        T = 0.1/c["St"]
        w = (t >= c["t0"]) & (t <= c["t0"] + T)
        lab2 = lab + ("" if complete else " (running, t = %.1f)" % t[-1])
        ax[0].plot((t[w] - c["t0"])/T, cl[w], color=C[i], lw=1.0, label=lab2)
        ax[1].plot((t[w] - c["t0"])/T, cd[w], color=C[i], lw=1.0)
        dev.append([100*(c[q]/R[q] - 1) for q in ("St", "C_Dmax", "C_Lmax")])
        names.append(lab2)
        done.append(bool(complete))
    ax[0].set_xlabel("phase $(t - t_0)/T$")
    ax[1].set_xlabel("phase $(t - t_0)/T$")
    ax[0].set_ylabel("$C_L$")
    ax[1].set_ylabel("$C_D$")
    ax[0].set_title("2D-2: last cycle, $C_L$")
    ax[1].set_title("2D-2: last cycle, $C_D$")
    dev = np.array(dev)
    y = np.arange(len(names))
    w = 0.26
    for j, (q, lab) in enumerate((("St", "St"), ("C_Dmax", "$C_{D,max}$"), ("C_Lmax", "$C_{L,max}$"))):
        ax[2].barh(y + (j - 1)*w, dev[:, j], height=w*0.9, color=C[[6, 2, 3][j]], label=lab, zorder=3)
    ax[2].axvline(0, color=REF, lw=0.6)
    ax[2].set_yticks(y)
    ax[2].set_yticklabels([str(k + 1) for k in y])
    ax[2].invert_yaxis()
    ax[2].set_xlabel("deviation from FeatFlow [%]")
    ax[2].set_title("runs 1-%d (legend order)" % len(names))
    ax[2].legend(loc="upper left", bbox_to_anchor=(1.02, 1))
    ax[0].legend(loc="upper left", bbox_to_anchor=(0, -0.28), ncol=2)
    out.save(fig, "V5_2D2_time_accuracy")
    return list(zip(names, dev.tolist(), done))


def v7(out, r):
    from channelSA_compare import load, NU
    root = Path(r["cases"])
    names = [("bf_wr", "body-fitted"), ("ibm_wr_f0.05_ma0.5", "immersed, f 0.05"),
             ("ibm_wr_f0.3_ma0.5", "immersed, f 0.3"), ("ibm_wr_f0.5_ma0.5", "immersed, f 0.5"),
             ("ibm_wr_f0.3_ma0", "immersed, f 0.3, unlinked")]
    fig, ax = plt.subplots(1, 2, figsize=(7.0, 2.6))
    bf = None
    for i, (n, lab) in enumerate(names):
        d = load(str(root / n))
        m = d["bottom"]
        o = np.argsort(d["yp"][m])
        yp, up = d["yp"][m][o], d["up"][m][o]
        if bf is None:
            bf, Re_tau = (yp, up), d["utau"]/NU
            ax[0].plot(yp, up, color=REF, lw=2.6, alpha=0.35, label=lab)
            continue
        ax[0].plot(yp, up, color=C[i - 1], lw=0, marker=M[i - 1], ms=2.5, label=lab)
        ax[1].plot(yp, up - np.interp(yp, *bf), color=C[i - 1], marker=M[i - 1], ms=2.5, lw=0.8, label=lab)
    yy = np.logspace(0, 3, 50)
    ax[0].plot(yy, np.log(yy)/0.41 + 5.0, color=REF, ls=":", lw=0.8, label="log law (0.41, 5.0)")
    for a in ax:
        a.set_xscale("log")
        a.set_xlabel("$y^+$")
    ax[0].set_ylabel("$u^+$")
    ax[1].set_ylabel("$u^+ - u^+_{bf}$")
    ax[0].set_title("lower wall, $Re_\\tau \\approx$ %.0f" % Re_tau)
    ax[1].set_title("difference to the body-fitted profile")
    ax[0].legend(loc="lower right", fontsize=6)
    out.save(fig, "V7_channel")


def v7t2(out, r):
    """V7 tier 2: u_tau error against the wall-resolved body-fitted channel per mesh, wall angle and
    cut fraction (figure V7_tier2), ranges per mesh (table V7_tier2), the options (table V7_options)"""
    import v7 as mod
    rows = [x for x in r["data"]["rows"] if x.get("mesh")]
    bfwr = [x for x in rows if x["name"] == "bf_wr"][0]["utau"]
    err = lambda x: 100*(mod.value_of(x)/bfwr - 1)
    bfm = {x["mesh"]: err(x) for x in rows if x["kind"] == "bf"}
    tilts = [None] + [tuple(t) for t in mod.TILTS]
    tl = ["aligned"] + ["%d/%d" % t for t in mod.TILTS]
    meshes = ["wr", "h10", "h30", "h90"]
    mlab = {"wr": "resolved ($h^+\\approx$ 1)", "h10": "$h^+\\approx$ 10", "h30": "$h^+\\approx$ 30",
            "h90": "$h^+\\approx$ 90"}
    tol = {"wr": 100*mod.RTOL_WR, "h30": 100*mod.RTOL_WF, "h90": 100*mod.RTOL_WF}
    fig, axs = plt.subplots(1, 4, figsize=(7.2, 2.5), sharey=False)
    for ax, m in zip(axs, meshes):
        if m in tol:
            ax.axhspan(-tol[m], tol[m], color="#e6e6e6", zorder=0, lw=0)
        if m in bfm and m != "wr":
            ax.axhline(bfm[m], color=REF, ls="--", lw=0.9, label="body-fitted wall function")
        ax.axhline(0, color=REF, lw=0.6)
        for ma, fill, lab in ((0.5, True, "linked"), (0.0, False, "unlinked")):
            for i, t in enumerate(tilts):
                xs = [x for x in rows if x["kind"] == "ibm" and x["mesh"] == m and not x.get("opt")
                      and (tuple(x["tilt"]) if x.get("tilt") else None) == t and x["ma"] == ma]
                if not xs:
                    continue
                fs = sorted({x["f"] for x in xs})
                for x in xs:
                    dx = 0.36*(fs.index(x["f"])/max(1, len(fs) - 1) - 0.5) + (0.06 if ma == 0 else -0.06)
                    st = x.get("stationary", True)
                    ax.plot(i + dx, err(x), marker="o" if st else "x", ms=3.2, lw=0, color=C[0] if ma else C[1],
                            mfc=(C[0] if ma else "none") if st else None,
                            label=lab if (i == 0 or t == mod.TILTS[0]) and x is xs[0] else None)
        ax.set_xticks(range(len(tilts)))
        ax.set_xticklabels(tl, rotation=45, fontsize=7)
        ax.set_title(mlab[m], fontsize=8)
        ax.set_xlim(-0.6, len(tilts) - 0.4)
    axs[0].set_ylabel("$u_\\tau/u_{\\tau,bf} - 1$ [\\%]")
    h, l = [], []
    for ax in axs:
        for hh, ll in zip(*ax.get_legend_handles_labels()):
            if ll not in l:
                h.append(hh)
                l.append(ll)
    fig.legend(h, l, loc="lower center", ncol=3, fontsize=7, frameon=False, bbox_to_anchor=(0.5, -0.04))
    fig.subplots_adjust(bottom=0.33, wspace=0.42)
    out.save(fig, "V7_tier2")

    def rng(xs):
        e = [err(x) for x in xs if np.isfinite(mod.value_of(x))]
        return "--" if not e else ("$%+.2f$" % e[0] if len(e) == 1 else "$%+.2f\\ldots%+.2f$" % (min(e), max(e)))
    sel = lambda m, ma, inc: [x for x in rows if x["kind"] == "ibm" and x["mesh"] == m and not x.get("opt")
                              and x["ma"] == ma and bool(x.get("tilt")) == inc]
    L = [r"\begin{tabular}{@{}l r l l l l l@{}}", r"\toprule",
         r"mesh & BF wall & \multicolumn{2}{c}{aligned} & \multicolumn{2}{c}{inclined} & judged \\",
         r" & function & linked & unlinked & linked & unlinked & \\", r"\midrule"]
    checks = {c["name"]: c["status"] for c in r["checks"]}
    for m in meshes:
        j = [checks.get("tier 2 u_tau %s" % x["name"]) for x in rows if x["kind"] == "ibm" and x["mesh"] == m]
        npass, nj = sum(s == "PASS" for s in j), sum(s in ("PASS", "FAIL") for s in j)
        L.append(r"%s & %s & %s & %s & %s & %s & %s\\" % (
            mlab[m], "--" if m == "wr" else "$%+.2f$" % bfm[m], rng(sel(m, 0.5, False)), rng(sel(m, 0.0, False)),
            rng(sel(m, 0.5, True)), rng(sel(m, 0.0, True)), "%d/%d" % (npass, nj) if nj else "REPORT"))
    L += [r"\bottomrule", r"\end{tabular}"]
    (out.d / "tables" / "V7_tier2.tex").write_text("\n".join(L) + "\n")

    o = [x for x in rows if x["kind"] == "ibm"]
    ref = {m: [x for x in o if x["mesh"] == m and x.get("tilt") and tuple(x["tilt"]) == mod.OPT_TILT
               and x["f"] == mod.OPT_OFFSET and x["ma"] == 0.5 and not x.get("opt")] for m in meshes}
    L = [r"\begin{tabular}{@{}l r r r r@{}}", r"\toprule", r"wall inclined at 1/4, offset %g & %s\\" % (
        mod.OPT_OFFSET, " & ".join(mlab[m] for m in meshes)), r"\midrule"]
    for lab, pick in (("defaults", lambda x: not x.get("opt") and x["ma"] == 0.5),
                      ("\\texttt{ibmConvection} off", lambda x: x.get("opt") == "noConv" and x["ma"] == 0.5),
                      ("\\texttt{ibmConvection} off, unlinked", lambda x: x.get("opt") == "noConv" and x["ma"] == 0),
                      ("\\texttt{ibmConvectionWallLaw} on", lambda x: x.get("opt") == "convLaw"),
                      ("no wall law", lambda x: x.get("opt") == "noLaw")):
        cells = []
        for m in meshes:
            xs = [x for x in o if x["mesh"] == m and x.get("tilt") and tuple(x["tilt"]) == mod.OPT_TILT
                  and x["f"] == mod.OPT_OFFSET and pick(x)]
            cells.append("$%+.2f$" % err(xs[0]) if xs else "--")
        L.append("%s & %s\\\\" % (lab, " & ".join(cells)))
    xs = {m: [x for x in o if x["mesh"] == m and not x.get("tilt") and x.get("opt") == "noLaw"] for m in meshes}
    L.append("no wall law, aligned, $f$ = 0.3 & %s\\\\" % " & ".join("$%+.2f$" % err(xs[m][0]) if xs[m] else "--" for m in meshes))
    L += [r"\bottomrule", r"\end{tabular}"]
    (out.d / "tables" / "V7_options.tex").write_text("\n".join(L) + "\n")


def v12_history(d):
    rows = [np.loadtxt(f, ndmin=2) for f in sorted(Path(d).glob("postProcessing/ibmForces/*/forces.dat"),
                                                   key=lambda p: float(p.parent.name))]
    h = np.vstack(rows)
    t, F = h[:, 0], (h[:, 1:4] + h[:, 4:7])/0.1
    return t, 2*F[:, 0], 2*F[:, 1]


def v12(out, r, diag):
    import reference_rotatingCylinder as rot
    ref = rot.figure11()
    bf = rot.bodyFitted()
    rows = [x for x in r["data"]["rows"] if x.get("steady", False) == (x["alpha"] >= 2)]
    fig, ax = plt.subplots(1, 3, figsize=(9.6, 2.6))
    ok = np.isfinite(ref["C_L"]) & (ref["alpha"] <= 4.05)
    A = sorted(bf)
    for a, q, lab in ((ax[0], "C_L", "mean $C_L$"), (ax[1], "C_D", "mean $C_D$")):
        a.plot(ref["alpha"][ok], ref[q][ok], color=REF, lw=2.4, alpha=0.35, label="Mittal & Kumar 2003, fig. 11")
        a.plot(A, [bf[x][q] for x in A], lw=0, color=REF, marker="o", mfc="none", ms=8,
               label="body-fitted, M 128")
        for i, Dh in enumerate((40, 80, 160)):
            s = sorted([x for x in rows if x["Dh"] == Dh], key=lambda x: x["alpha"])
            if s:
                a.plot([x["alpha"] for x in s], [x[q] for x in s], lw=0, color=C[i], marker=M[i], ms=4,
                       label="D/h %d" % Dh)
        a.set_xlabel("$\\alpha = a\\omega/U$")
        a.set_title(lab)
    # alpha = 1, D/h = 80: history and its mean over whole shedding cycles in the last 50 time units
    t, cd, cl = v12_history(Path(r["cases"]) / "alpha1_Dh80")
    T = 1/r["data"]["metrics"]["a1_Dh80_St"]
    w0 = t[-1] - T*np.floor(50/T)
    m = [x for x in rows if (x["alpha"], x["Dh"]) == (1, 80)][0]["C_L"]
    ax[2].plot(t[t >= w0 - 10], cl[t >= w0 - 10], color=C[1], lw=0.7, label="IBM D/h 80: mean %.3f" % m)
    ax[2].plot([w0, t[-1]], [m, m], color=C[1], lw=1.6)
    ax[2].axhline(bf[1.0]["C_L"], color=REF, lw=1.2, label="body-fitted M 128: mean %.3f" % bf[1.0]["C_L"])
    ax[2].axhline(-2.265, color=REF, ls="--", lw=0.9, label="fig. 11 (digitised): -2.265")
    ax[2].set_ylim(-3.3, -1.5)
    ax[2].set_xlabel("t U/D")
    ax[2].set_ylabel("$C_L$")
    ax[2].set_title("$\\alpha$ = 1, D/h 80 (finding 7: the reference)")
    ax[0].legend(loc="lower left")
    ax[2].legend(loc="upper left", bbox_to_anchor=(1.02, 1))
    out.save(fig, "V12_rotating")


def v13(out, r):
    import reference_oscillatingCylinder as osc
    rows = r["data"]["rows"]
    fig, ax = plt.subplots(1, 3, figsize=(9.2, 2.5))
    for a, q, lab in ((ax[0], "c_d", "$c_d$"), (ax[1], "c_i", "$c_i$")):
        Dh = [x["Dh"] for x in rows]
        series(a, 0, Dh, [x[q] for x in rows], "immersed")
        a.axhline(osc.REFERENCE[q], color=REF, ls="--", lw=0.9, label="Dütsch et al. set C")
        a.axhspan(osc.REFERENCE[q]*0.98, osc.REFERENCE[q]*1.02, color="#ececec", lw=0, label="±2 %")
        e, p = common.richardson([1/x["Dh"] for x in rows], [x[q] for x in rows])
        a.plot([Dh[-1]*2], [e], "x", color=C[1], label="Richardson (order %.2f)" % p)
        a.set_xscale("log")
        a.set_xlabel("D/h")
        a.set_title(lab)
    ax[0].legend(loc="lower left")
    A, F = 5/(2*np.pi), 0.2
    d = Path(r["cases"]) / ("Dh%d" % rows[-1]["Dh"])
    rows_ = [np.loadtxt(f, ndmin=2) for f in sorted(d.glob("postProcessing/ibmForces/*/forces.dat"),
                                                    key=lambda p: float(p.parent.name))]
    h = np.vstack(rows_)
    t, Fx = h[:, 0], (h[:, 1] + h[:, 4])/0.1
    w = 2*np.pi*F
    xd, xdd = -A*w*np.cos(w*t), A*w*w*np.sin(w*t)
    cd, ci = rows[-1]["c_d"], rows[-1]["c_i"]
    ax[2].plot(t*F, Fx, color=C[0], lw=0.8, label="D/h %d" % rows[-1]["Dh"])
    ax[2].plot(t*F, -0.5*cd*xd*np.abs(xd) - 0.25*np.pi*ci*xdd, color=REF, ls="--", lw=0.8, label="Morison fit")
    ax[2].set_xlim(4, 10)
    w = t*F >= 4
    ax[2].set_ylim(1.15*Fx[w].min(), 1.15*Fx[w].max())
    ax[2].set_xlabel("t/T")
    ax[2].set_ylabel("$F_x$")
    ax[2].set_title("in-line force (fit over cycles 5-10)")
    ax[2].legend(loc="upper left", bbox_to_anchor=(1.02, 1))
    out.save(fig, "V13_oscillating")


def v15(out, r):
    import reference_tmr as tmr
    d = Path(r["cases"]) / "bf_273"
    t = latest_time(str(d))
    _, pt = read_field(str(d / t / "wallShearStress"))
    _, pc = read_field(str(d / "0" / "C"))
    x, cf = pc["plate"][:, 0], 2*np.abs(pt["plate"][:, 0])
    o = np.argsort(x)
    rows = r["data"]["rows"]
    fig, ax = plt.subplots(1, 2, figsize=(6.6, 2.4), gridspec_kw={"width_ratios": [1.6, 1]})
    ax[0].plot(x[o], cf[o], color=C[0], label="body-fitted 273 x 193")
    inc = tmr.flatplate_cf()["FUN3D incompressible SA"]
    ax[0].plot([tmr.FLATPLATE["x_cf"]], [inc[1][0]], "o", color=REF, ms=5, mfc="none",
               label="TMR FUN3D incompressible, $C_f(0.97)$")
    ax[0].set_ylim(0.002, 0.006)
    ax[0].set_xlabel("x")
    ax[0].set_ylabel("$C_f$")
    ax[0].set_title("skin friction (IBM: no wall-shear output yet)")
    ax[0].legend()
    lab = ["body-fitted", "immersed f 0.5"]
    v = [next(x["C_D"] for x in rows if not x["ibm"]), next(x["C_D"] for x in rows if x["ibm"])]
    ax[1].axhspan(v[0]*0.99, v[0]*1.01, color="#ececec", lw=0, label="±1 % of body-fitted")
    for i, vi in enumerate(v):
        ax[1].plot([i], [vi], marker=M[i], color=C[i], ms=6, lw=0)
        ax[1].annotate("%.5f" % vi, (i, vi), xytext=(8, 0), textcoords="offset points", va="center", fontsize=6.5)
    ax[1].set_xticks([0, 1])
    ax[1].set_xticklabels(lab)
    ax[1].set_xlim(-0.5, 1.8)
    ax[1].legend(loc="lower left")
    ax[1].set_ylabel("plate $C_D$")
    ax[1].set_title("drag, 273 x 193")
    out.save(fig, "V15_flatPlate")


def v10(out, r):
    """steady runs against D/h: C_D, bubble length and separation angle against the references of the
    checks (v10.steady_ref: Magnaudet et al., Fornberg 1988, else J&P's figures)"""
    import v10 as case
    st = [x for x in r["data"]["steady"] if not x["tag"]]
    fig, ax = plt.subplots(1, 3, figsize=(6.8, 2.6))
    for i, Re in enumerate(case.RES_LOW + case.RES_HIGH):   # the axisymmetric steady range
        q = sorted([x for x in st if x["Re"] == Re], key=lambda x: x["Dh"])
        dh = [x["Dh"] for x in q]
        cref = case.steady_ref(Re, "C_D")[1]
        series(ax[0], i, dh, [abs(100*(x["C_D"]/cref - 1)) for x in q], "Re %d" % Re)
        if Re >= 50:
            series(ax[1], i, dh, [x["x_s"] - case.steady_ref(Re, "x_s")[1] for x in q], "Re %d" % Re)
            series(ax[2], i, dh, [x["theta_s"] - case.steady_ref(Re, "theta_s")[1] for x in q], "Re %d" % Re)
    slope(ax[0], 24, 1.0, 2, 64)
    loglog(ax[0], "D/h")
    ax[0].yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: "%g" % v))
    for a in ax[1:]:
        a.set_xscale("log")
        a.set_xlabel("D/h")
        a.axhline(0.0, color=REF, ls="--", lw=0.9)
    ax[0].set_title("$|C_D$ / ref. $- 1|$ [%]")
    ax[1].set_title("$x_s/D$ $-$ ref.")
    ax[2].set_title(r"$\theta_s$ $-$ J&P fig. [deg]")
    ax[0].legend(loc="lower left", fontsize=6)
    fig.tight_layout()
    out.save(fig, "V10_convergence")


def v11(out, r):
    import reference_bubble as rb
    st = [x for x in r["data"]["steady"] if not x["tag"]]
    fig, ax = plt.subplots(1, 3, figsize=(6.8, 2.5))
    for i, Re in enumerate(sorted({x["Re"] for x in st})):
        s = sorted([x for x in st if x["Re"] == Re], key=lambda x: x["Dh"])
        dh = [x["Dh"] for x in s]
        series(ax[0], i, dh, [100*(x["C_D"]/rb.drag(Re) - 1) for x in s], "Re %d" % Re)
        series(ax[1], i, dh, [x["tau_max"] for x in s], "Re %d" % Re)
        series(ax[2], i, dh, [x["omega_ratio_eq"] for x in s], "Re %d" % Re)
    slope(ax[0], 24, 50, 2, 48)
    slope(ax[1], 24, 1.6, 1, 48)
    for a in ax[:2]:
        loglog(a, "D/h")
        a.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: "%g" % v))
        a.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax[0].set_yticks([1, 2, 5, 10, 20, 50])
    ax[1].set_yticks([0.1, 0.2, 0.5, 1])
    ax[2].set_xscale("log")
    ax[2].set_xlabel("D/h")
    ax[2].axhline(1.0, color=REF, ls="--", lw=0.9)
    ax[0].set_title("$C_D$ / table I $- 1$ [%]")
    ax[1].set_title(r"max tangential stress [$\mu U/a$]")
    ax[2].set_title(r"$\omega/(2u_\theta/a)$ at the equator")
    ax[2].legend(loc="lower right")
    fig.tight_layout()
    out.save(fig, "V11_bubble")


def v15t2(out, r):
    """V15 tier 2: C_f(x) of the immersed plate (ibmWallShear) against the wall-resolved body-fitted
    273 run and body-fitted Spalding on the wall-function meshes; C_f(0.97) per mesh and cut fraction"""
    import reference_tmr as tmr
    rows = {x["name"]: x for x in r["data"]["rows"]}
    ref = rows["bf_273"]
    fig, ax = plt.subplots(1, 3, figsize=(7.2, 3.1), gridspec_kw={"width_ratios": [1.2, 1.2, 1]})
    for a, mesh, title in ((ax[0], "273", "wall-resolved 273 x 193"), (ax[1], "h90", "wall function, $h^+ \\approx 90$")):
        a.plot(ref["cfx"], ref["cf"], color=REF, lw=1.0, label="body-fitted 273 (wall-resolved)")
        if mesh != "273":
            b = rows["bf_" + mesh]
            a.plot(b["cfx"], b["cf"], color=C[3], ls="--", label="body-fitted Spalding")
        for i, f in enumerate((0.25, 0.5, 0.75)):
            q = rows.get("ibm_%s_f%g_ma0.5" % (mesh, f))
            if q:
                a.plot(q["cfx"], q["cf"], color=C[i], lw=1.0, label="immersed, f %g" % f)
        a.set_xlim(0, 2)
        a.set_ylim(0.002, 0.0055)
        a.set_xlabel("x")
        a.set_title(title)
    ax[0].set_ylabel("$C_f$")
    ax[0].legend(fontsize=6, loc="upper center", bbox_to_anchor=(0.5, -0.22))
    ax[1].legend(fontsize=6, loc="upper center", bbox_to_anchor=(0.5, -0.22))
    meshes = ["137", "273", "545", "h30", "h90"]
    for i, f in enumerate((0.25, 0.5, 0.75)):
        y = [100*(rows["ibm_%s_f%g_ma0.5" % (m, f)]["cf097"]/ref["cf097"] - 1) for m in meshes]
        ax[2].plot(range(len(meshes)), y, color=C[i], marker=M[i], lw=0.8, label="immersed f %g" % f)
    y = [100*(rows["bf_" + m]["cf097"]/ref["cf097"] - 1) for m in meshes]
    ax[2].plot(range(len(meshes)), y, color=C[3], marker=M[3], ls="--", lw=0.8, label="body-fitted")
    ax[2].axhspan(-3, 3, color="#ececec", lw=0, zorder=0)
    ax[2].set_xticks(range(len(meshes)))
    ax[2].set_xticklabels(["137", "273", "545", "$h^+$30", "$h^+$90"])
    ax[2].set_ylabel("vs body-fitted 273 [%]")
    ax[2].set_title("$C_f$ at x = 0.97 (band: 3 %)")
    ax[2].legend(fontsize=6, loc="upper center", bbox_to_anchor=(0.5, -0.22))
    fig.tight_layout()
    out.save(fig, "V15_cf")


def v16(out, r):
    """V16: C_p and C_f along the bump, TMR CFL3D finest grid, body-fitted wall-resolved (705) and
    Spalding, immersed on the three first-cell bands"""
    import reference_tmr as tmr
    rows = {x["name"]: x for x in r["data"]["rows"]}
    fig, ax = plt.subplots(1, 3, figsize=(7.2, 3.1))
    xt, cpt = tmr.bump_cp()
    cpt = cpt/tmr.prandtl_glauert(tmr.BUMP["mach"])   # the incompressible reference, as v16.py judges it
    for a in ax[:2]:
        a.axvspan(0.3, 1.2, color="#f2f2f2", lw=0, zorder=0)
    ax[0].plot(xt, cpt, color=REF, lw=1.0, label="TMR CFL3D finest / Prandtl-Glauert")
    q = rows["bf_wr"]
    ax[0].plot(q["x"], q["cp"], color=REF, ls=":", lw=1.0, label="body-fitted 705 (wall-resolved)")
    for i, band in enumerate(("h33", "h67", "h133")):
        q = rows["ibm_" + band]
        ax[0].plot(q["x"], q["cp"], color=C[i], lw=1.0, label="immersed %s" % band)
        b = rows["bf_" + band]
        ax[1].plot(b["x"], b["cf"], color=C[i], ls="--", lw=0.8)
        ax[1].plot(q["x"], q["cf"], color=C[i], lw=1.0, label="%s: immersed (solid), Spalding (dashed)" % band)
    ax[0].invert_yaxis()
    ax[0].set_xlim(0, 1.5)
    ax[0].set_xlabel("x")
    ax[0].set_ylabel("$C_p$")
    ax[0].set_title("wall pressure")
    ax[0].legend(fontsize=5.5, loc="upper center", bbox_to_anchor=(0.5, -0.22))
    q = rows["bf_wr"]
    ax[1].plot(q["x"], q["cf"], color=REF, ls=":", lw=1.0, label="body-fitted 705")
    cf = tmr.bump_cf()
    for x0 in tmr.BUMP["x_cf"]:
        k = min((k for k in cf if k[0].startswith("CFL3D")), key=lambda k: abs(k[1] - x0))
        hh, vv = cf[k]
        ax[1].plot([x0], [vv[np.argmin(hh)]], "o", color=REF, mfc="none", ms=5)
    ax[1].plot([], [], "o", color=REF, mfc="none", label="TMR CFL3D finest")
    ax[1].set_xlim(0, 1.5)
    ax[1].set_ylim(0, 0.0085)
    ax[1].set_xlabel("x")
    ax[1].set_ylabel("$C_f$")
    ax[1].set_title("skin friction")
    ax[1].legend(fontsize=5.5, loc="upper center", bbox_to_anchor=(0.5, -0.22))
    ref = rows["bf_wr"]
    labels = ["$C_L$"] + ["$C_f$(%.3g)" % x for x in tmr.BUMP["x_cf"]]
    keys = ["C_L"] + ["cf_%g" % x for x in tmr.BUMP["x_cf"]]
    for i, band in enumerate(("h33", "h67", "h133")):
        q, b = rows["ibm_" + band], rows["bf_" + band]
        tm = [c for c in r["checks"] if c["name"].startswith("ibm_%s " % band) and "vs TMR" in c["name"]]
        refs = [c["ref"] for c in tm if "C_p" not in c["name"]]
        ax[2].plot(np.arange(4) + 0.18*(i - 1), [100*(q[k]/v - 1) for k, v in zip(keys, refs)], color=C[i],
                   marker=M[i], lw=0, label="immersed %s" % band)
        ax[2].plot(np.arange(4) + 0.18*(i - 1), [100*(b[k]/v - 1) for k, v in zip(keys, refs)], color=C[i],
                   marker=M[i], mfc="none", lw=0)
    ax[2].plot([], [], "o", color=REF, mfc="none", lw=0, label="open: body-fitted Spalding")
    ax[2].axhline(0, color=REF, lw=0.8)
    ax[2].set_xticks(range(4))
    ax[2].set_xticklabels(labels, fontsize=6)
    ax[2].set_ylabel("vs TMR [%]")
    ax[2].set_title("$C_L$ and $C_f$ at the stations")
    ax[2].legend(fontsize=5.5, loc="upper center", bbox_to_anchor=(0.5, -0.22))
    fig.tight_layout()
    out.save(fig, "V16_bump")


def v17(out, r):
    """V17: mean velocity in wall units against the DNS (Hoyas & Jimenez, Re_tau 2003), lower half of
    each run with its own u_tau; the shear-stress balance of the wall-resolved pair; the cut lower wall
    of the immersed runs (fluid fraction of the cells, the wall plane)"""
    import v17 as mod
    D = r["data"]
    fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.5), layout="constrained")
    ax[0].plot(D["dns"]["y_plus"], D["dns"]["U_plus"], color=REF, lw=1.0, label="DNS Re$_\\tau$ 2003")
    lab = {"wr_bf": "wall-resolved, body-fitted", "wr_ibm0": "wall-resolved, immersed f 1",
           "wr_ibm3": "wall-resolved, immersed f 0.3", "wf_bf": "wall function, body-fitted",
           "wf_ibm3": "wall function, immersed f 0.3"}
    for i, k in enumerate(lab):
        if k not in D["profiles"]:
            continue
        h, ut = D["profiles"][k]["lower"], D["cases"][k]["u_tau"]
        e, u = np.asarray(h["eta"]), np.asarray(h["U"])
        ls = "-" if k.startswith("wr") else "--"
        ax[0].plot(e*ut/mod.NU, u/ut, ls, color=C[i], marker=M[i], ms=2.5, markevery=4, lw=0.9, label=lab[k])
    ax[0].set_xscale("log")
    ax[0].set_xlabel("$y^+$")
    ax[0].set_ylabel("$U^+$")
    ax[0].set_title("mean velocity, lower wall")
    ax[0].legend(fontsize=5.2)
    for i, k in enumerate(("wr_bf", "wr_ibm3")):
        h, G = D["profiles"][k]["lower"], D["cases"][k]["G"]
        e = np.asarray(h["eta"])
        ax[1].plot(e, np.asarray(h["tau_res"])/G, color=C[2*i], lw=1.0, label="resolved, " + lab[k].split(", ")[1])
        ax[1].plot(e, np.asarray(h["tau_mod"])/G, color=C[2*i], ls="--", lw=1.0, label="modelled + viscous")
    ax[1].plot([0, 1], [1, 0], color=REF, ls=":", lw=0.8, label="total $1 - y$")
    ax[1].set_xlabel("$y/h$")
    ax[1].set_ylabel("$\\tau/u_\\tau^2$")
    ax[1].set_title("shear stress, wall-resolved")
    ax[1].legend(fontsize=5.2)
    root = Path(r["cases"])
    for i, (k, t_) in enumerate((("wr_ibm3", "wall-resolved"), ("wf_ibm3", "wall function"))):
        d = root / k
        if not (d / "0" / "ibmAlpha").exists():
            continue
        Cc = np.asarray(read_field(str(d / "0" / "C"))[0])
        a = np.asarray(read_field(str(d / "0" / "ibmAlpha"))[0])
        ys = np.unique(np.round(Cc[:, 1], 9))
        ys = ys[ys < -0.9 if k.startswith("wf") else ys < -0.985]
        fr = [a[np.abs(Cc[:, 1] - y) < 1e-9].mean() for y in ys]
        ax[2].step(fr, ys, where="mid", color=C[2 + 2*i], lw=1.0, label=t_)
        ax[2].plot(fr, ys, "o", color=C[2 + 2*i], ms=2.5)
    ax[2].axhline(-1.0, color=REF, lw=0.8, label="immersed wall $y = -1$")
    ax[2].set_xlabel("fluid fraction of the cell row")
    ax[2].set_ylabel("cell centre $y$")
    ax[2].set_title("cut lower wall (offset 0.3)")
    ax[2].legend(fontsize=5.2)
    out.save(fig, "V17_profiles")


def v18(out, r):
    """V18: C_l and C_d histories of the transient runs on the immersed wall-function mesh; the mean eddy
    viscosity around the immersed airfoil for SA, IDDES and IDDES-ZDES2020; the LES region (dTilda below
    the wall distance) one step after the SA start, standard shielding against ZDES2020"""
    import v18 as mod
    root = Path(r["cases"])
    dz = mod.MESHES["wf"][1]
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.3), layout="constrained")
    for i, m in enumerate(mod.MODELS):
        d = root / ("wf_" + m)
        if not (d / "postProcessing").exists():
            continue
        t_, cl, cd = mod.coefficients(d, dz)
        ax[0].plot(t_, cl, color=C[i], lw=0.8, label=mod.LABEL[m])
        ax[1].plot(t_, cd, color=C[i], lw=0.8, label=mod.LABEL[m])
    st = r["data"]["cases"]["wf"]["steady"]
    for a_, q, lab in ((ax[0], "Cl", "$C_l$"), (ax[1], "Cd", "$C_d$")):
        a_.axhline(st[q], color=REF, ls=":", lw=0.8, label="SA steady")
        a_.axvspan(mod.T_AVG, mod.T_END, color="#f2f2f2", lw=0, zorder=0)
        a_.set_xlabel("$t\\,U/c$")
        a_.set_ylabel(lab)
    ax[1].set_yscale("log")
    ax[0].set_title("lift (statistics over the shaded window)")
    ax[1].set_title("drag")
    ax[0].legend(fontsize=5.2, ncol=2)
    out.save(fig, "V18_forces")
    nu = mod.NU
    win = (-0.08, 1.12, -0.2, 0.22)
    fig, ax = plt.subplots(3, 1, figsize=(6.6, 5.6), layout="constrained")
    norm = matplotlib.colors.LogNorm(1, 3e3)
    for a_, m in zip(ax, ("sa", "iddes", "iddesz")):
        cs = flowfield.Case2D(root / ("wf_" + m))
        pc = cs.draw(a_, np.maximum(cs.field("nutMean")/nu, 1e-3), win, cmap=flowfield.SEQ, norm=norm)
        flowfield.tidy(a_, "%s: mean $\\nu_t/\\nu$, $t$ %g-%g" % (mod.LABEL[m], mod.T_AVG, mod.T_END),
                       xlabel=a_ is ax[-1])
    flowfield.colorbar(fig, pc, ax, "$\\nu_t/\\nu$", extend="both")
    out.save(fig, "V18_flow")
    win = (-0.03, 0.45, -0.04, 0.12)
    fig, ax = plt.subplots(2, 1, figsize=(6.6, 3.6), layout="constrained")
    cmap = matplotlib.colors.ListedColormap(["#dcebf7", "#e34948"])
    for a_, m in zip(ax, ("iddes", "iddesz")):
        cs = flowfield.Case2D(root / ("wf_%s_start" % m))
        y = cs.field("yWall")
        les = (cs.field("dTilda") < 0.999*y).astype(float)
        cs.draw(a_, les, win, cmap=cmap, norm=matplotlib.colors.Normalize(0, 1))
        flowfield.tidy(a_, "%s, one step after the SA start: LES mode ($\\tilde d < y$) red" % mod.LABEL[m],
                       xlabel=a_ is ax[-1])
    out.save(fig, "V18_les")


V6G_VEC = r"\(([^)]*)\)"


def v6g_series(d, G0):
    """t, V, Omega, f/Re, beta per time step of a free V6G run (its logs in order)"""
    fs = sorted(Path(d).glob("log.ibmPimpleFoam*"), key=lambda f: int(f.suffix[1:]) if f.suffix[1:].isdigit() else 0)
    log = "".join(f.read_text() for f in fs)
    pat = r"IBM free body sphere final: t (\S+) displacement %s velocity %s angularVelocity %s force %s" % ((V6G_VEC,)*4)
    rows = np.array([[float(m[0]), float(m[2].split()[0]), float(m[3].split()[2]), float(m[4].split()[1])]
                     for m in re.findall(pat, log)])
    g = [re.findall(r"pressure gradient = ([-+0-9.eE]+)", it) for it in re.split(r"\nTime = ", log)[1:]]
    g = np.array([float(x[-1]) for x in g if x])
    n = min(len(g), len(rows))
    rows, g = rows[-n:], g[-n:]
    VB = np.pi*0.4**3/6
    aG = VB/(3.0*np.pi/4)
    return rows[:, 0], rows[:, 1], rows[:, 2], 2*rows[:, 3]/VB, (g/G0 - 1)/aG


def v6g(out, r):
    """V6G, Re 128: V, Omega, f/Re, beta of the free sphere against time at dt and dt/2 (means over
    0.25), the sphere-frame balance on the same mesh and the Richardson estimate"""
    root = Path(r["cases"])
    D = r["data"]
    i = next(k for k, c in enumerate(D["cases"][:3]) if c["Re"] > 8)
    c, h, b = D["cases"][i], D["half"][i], D["balance"][i]
    x = D["metrics"]["Re %g eps/eps* %g" % (c["Re"], c["epsr"])]["richardson"]
    fig, ax = plt.subplots(1, 4, figsize=(7.4, 2.2))
    lab = {"V": "V/J", "Om": r"$\Omega d_h/J$", "fRe": "f/Re", "beta": r"$\beta$"}
    for j, (q, lbl) in enumerate(((c, "dt %g" % c["dt"]), (h, "dt/2"))):
        t, V, Om, fRe, beta = v6g_series(root / q["name"], q["G0"])
        edges = np.arange(np.floor(t[0]*4)/4, t[-1] + 1e-9, 0.25)
        k = np.digitize(t, edges)
        tm = [t[k == m].mean() for m in np.unique(k) if (k == m).sum() > 5]
        for a, y in zip(ax, (V, Om, fRe, beta)):
            a.plot(tm, [y[k == m].mean() for m in np.unique(k) if (k == m).sum() > 5], color=C[j], lw=1.0, label=lbl)
            if j == 0:
                a.axvspan(q["T"] - (q["T"] - t[0])/3, q["T"], color="#f0f0f0", lw=0, zorder=0)
    for a, key in zip(ax, ("V", "Om", "fRe", "beta")):
        a.axhline(b[key], color=REF, ls="--", lw=0.9, label="sphere frame (same mesh)")
        a.plot([h["T"] + 0.6], [x[key]], "*", color=C[2], ms=7, label="Richardson")
        a.set_title(lab[key])
        a.set_xlabel("t J/$d_h$")
    for a, lim in zip(ax, ((1.63, 1.67), (0.76, 0.86), (0.185, 0.21), (0.6, 0.75))):
        a.set_ylim(*lim)
    ax[0].legend(fontsize=5.5, loc="upper right")
    fig.tight_layout()
    out.save(fig, "V6G_history")


def v8(out, r):
    """V8: surface pressure and skin friction at alpha 10 (naca0012_surface.py; immersed: averaged over the arc
    length of 4 wall cells) and the drag against the mesh"""
    import naca0012_surface as surf
    root = Path(r["cases"])
    rows = {(x["name"], x["alpha"]): x for x in r["data"]["rows"]}
    fig, ax = plt.subplots(1, 3, figsize=(9.6, 2.7), layout="constrained")
    for i, (n, lab, w) in enumerate((("bf897", "body-fitted 897", 0), ("wr_L6", "wall-resolved, 6 levels", 4*3.1e-5),
                                     ("wf_h1", "wall function, h = 1e-3", 4e-3))):
        x, y, cp, cf = surf.surface(str(root / (n + "_a10")), w)
        for m, ls in ((y >= 0, "-"), (y < 0, "--")):
            o = np.argsort(x[m])
            kw = dict(ls=ls, color=REF if n == "bf897" else C[i - 1], lw=2.2 if n == "bf897" else 1.0,
                      alpha=0.45 if n == "bf897" else 1.0, label=lab if ls == "-" else None)
            ax[0].plot(x[m][o], -cp[m][o], **kw)
            ax[1].plot(x[m][o], 1e3*cf[m][o], **kw)
    ax[0].set_title("$-C_p$, $\\alpha$ = 10 (lower side dashed)")
    ax[1].set_title("$10^3 C_f$, $\\alpha$ = 10")
    ax[1].set_ylim(-1, 25)
    for a in ax[:2]:
        a.set_xlabel("x/c")
    ax[0].legend(fontsize=6)
    names = [("wf_h2", "wf 2e-3"), ("wf_h1", "wf 1e-3"), ("wr_L5", "wr, 5 lev."), ("wr_L6", "wr, 6 lev."), ("bf449", "bf 449")]
    for i, (q, a, lab) in enumerate((("C_D", 0, "$C_D$, $\\alpha$ 0"), ("C_L", 10, "$C_L$, $\\alpha$ 10"), ("C_D", 10, "$C_D$, $\\alpha$ 10"))):
        d = [100*(rows[n, a][q]/rows["bf897", a][q] - 1) for n, _ in names]
        ax[2].bar(np.arange(len(names)) + 0.26*(i - 1), d, 0.24, color=C[i], label=lab)
    ax[2].set_yscale("symlog", linthresh=1)
    ax[2].axhline(0, color=REF, lw=0.6)
    ax[2].set_yticks([-10, -1, 0, 1, 10], ["-10", "-1", "0", "1", "10"])
    ax[2].set_xticks(range(len(names)), [lab for _, lab in names], rotation=25)
    ax[2].set_title("deviation from body-fitted 897 [%]")
    ax[2].legend(fontsize=6)
    out.save(fig, "V8_surface")


def v9(out, r):
    """V9: the AMR error in units of the mesh effect, and the lift of 2D-2 against its harmonic fit"""
    import meshes
    import v9 as V9
    d = r["data"]
    fig, ax = plt.subplots(1, 2, figsize=(9.0, 2.7), layout="constrained", width_ratios=(1.2, 1))
    bars = []
    for tag, what, qs in (("re20", "2D-1", (("C_D", "$C_D$"), ("C_L", "$C_L$"), ("dp", "$\\Delta p$"), ("L_a", "$L_a$"))),
                          ("re100", "2D-2", (("St", "St"), ("C_Dmax", "$C_{D,max}$"), ("C_Dmin", "$C_{D,min}$"),
                                             ("C_Lmax", "$C_{L,max}$"), ("C_Lmin", "$C_{L,min}$")))):
        c, u, a = (d[tag][k] for k in ("uniform_coarse", "uniform", "amr"))
        bars += [("%s %s" % (what, lab), abs(a[q] - u[q])/abs(u[q] - c[q])) for q, lab in qs]
    bars += [(lab, d["metrics"][t + "_amr"]/d["metrics"][t + "_mesh"]) for t, lab in (("osc", "oscillating $F_x$"), ("gal", "translating $F_x$"))]
    ax[0].barh(range(len(bars)), [b for _, b in bars], color=C[0], height=0.6)
    ax[0].set_yticks(range(len(bars)), [n for n, _ in bars])
    ax[0].invert_yaxis()
    ax[0].axvline(1, color=REF, lw=0.9, ls="--")
    ax[0].set_title("|AMR - uniform fine| / |uniform fine - uniform coarse| (limit 1)")
    for i, (n, lab) in enumerate((("re100_amr_Dh80", "AMR"), ("re100_uniform_Dh80", "uniform"))):
        t, F = meshes.force_history(Path(r["cases"]) / n, 0.01)
        cl, s = 2*F[:, 1]/V9.D, t > t[-1] - 2.0
        x = t[s] - t[-1]
        f = d["re100"]["amr" if i == 0 else "uniform"]["St"]/V9.D
        B = np.column_stack([np.ones_like(x)] + [g(2*np.pi*f*k*x) for k in range(1, 7) for g in (np.cos, np.sin)])
        amp = 0.5*(cl[s].max() - cl[s].min())
        ax[1].plot(t[s], 100*(cl[s] - B @ np.linalg.lstsq(B, cl[s], rcond=None)[0])/amp, color=C[i], lw=0.7, label=lab)
    ax[1].set_xlabel("t")
    ax[1].set_title("2D-2: $C_L$ minus its harmonic fit [% of the amplitude]")
    ax[1].legend(fontsize=6)
    out.save(fig, "V9_amr")


def cost(out, R, commit, other):
    """tables/timings*.tex (timing.py) and the CPU time against the error of the immersed runs and of the
    body-fitted runs of the same problem, each against the finest body-fitted solution"""
    import timing
    import reference_rotatingCylinder as rot
    timing.write_tex(out.d / "tables", commit, other)
    timing.write_tier2(out.d / "tables", commit, other)
    runs = common.RUNS
    v2c = other.get("V2", commit)
    v2 = json.loads((common.SUITE / "results" / v2c / "V2.json").read_text()) if v2c != commit else R.get("V2")
    panels = []
    if v2:
        import v2 as V2
        ref = V2.BF["noSlip"][256]
        ib = [(timing.parse(runs / v2c / "V2" / ("noSlip_N%d_ma0.5" % x["N"])), x["F"]) for x in v2["data"]["rows"]
              if x["wall"] == "noSlip" and x["ma"] == 0.5]
        bf = [(timing.parse(Path.home() / ("runs/ibmSA_study/freeslip_bf/m%d_noSlip" % M)), V2.BF["noSlip"][M]) for M in (64, 128)]
        panels.append(("V2 no slip: drag\nref. body-fitted M 256", ib, bf, ref))
    if "V4" in R:
        rows = R["V4"]["data"]["rows"]
        ref = next(x["ratio"] for x in rows if x["kind"] == "bf" and x["M"] == 128)
        d = Path(R["V4"]["cases"])
        ib = [(timing.parse(d / ("ibm_N%d" % x["N"])), x["ratio"]) for x in rows if x["kind"] == "ibm"]
        bf = [(timing.parse(d / "bf_M64"), next(x["ratio"] for x in rows if x["kind"] == "bf" and x["M"] == 64))]
        panels.append(("V4: scalar content\nref. body-fitted M 128", ib, bf, ref))
    if "V12" in R:
        d = Path(R["V12"]["cases"])
        for a in (1, 2):   # alpha 2: the steady solutions of both methods
            ref = rot.bodyFitted(128)[a]["C_L"]
            ib = sorted([(timing.parse(d / ("alpha%d_Dh%d" % (a, x["Dh"]))), x["C_L"]) for x in R["V12"]["data"]["rows"]
                         if x["alpha"] == a and x["steady"] == (a >= 2)], key=lambda z: z[0]["fluid"])
            bf = [(timing.parse(timing.V12_STEADY[0] if a == 2 else runs / "bodyfitted" / ("rot_a%d_M64" % a)),
                   rot.bodyFitted(64)[a]["C_L"])]
            panels.append(("V12 $\\alpha$ = %d: mean $C_L$\nref. body-fitted M 128" % a, ib, bf, ref))
    fig, ax = plt.subplots(1, len(panels), figsize=(1.8*len(panels) + 0.4, 2.5))
    for a_, (title, ib, bf, ref) in zip(np.atleast_1d(ax), panels):
        for i, (lab, S) in enumerate((("immersed", ib), ("body-fitted", bf))):
            S = [(r, v) for r, v in S if r]
            x = [r["exec"]*r["ranks"] for r, _ in S]
            y = [abs(v/ref - 1) for _, v in S]
            hosts = sorted({r["host"] for r, _ in S})
            a_.loglog(x, y, marker=M[i], color=C[i], label="%s (%s)" % (lab, ", ".join(hosts)))
        a_.set_title(title, fontsize=7)
        a_.set_xlabel("CPU time x ranks [s]")
        a_.keep_ticks = True
        a_.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        a_.legend(fontsize=5.5, loc="lower left")
    np.atleast_1d(ax)[0].set_ylabel("relative error")
    fig.tight_layout()
    out.save(fig, "cost_accuracy")


def main():
    commit = sys.argv[1]
    other = dict(a.split("=") for a in sys.argv[2:] if "=" in a)   # ID=commit: that case's runs from another commit
    status = other.pop("status", None)   # status=c: the newest full run, for the overview
    pin = dict(a.split(":") for a in other.pop("overview", "").split(",") if a)   # overview=ID:c,...
    d = common.SUITE / "results" / commit
    out = Out(d)
    import report
    _, res = report.load(commit)
    chapter = other.pop("chapter", None)   # chapter=c:ID,ID: these tier-1 chapters show the runs of c
    for part in (chapter or "").split(";") if chapter else []:   # c1:IDs;c2:IDs
        c, ids = part.split(":")
        for k in ids.split(","):
            f = common.SUITE / "results" / c / ("%s.json" % k)
            res = [r for r in res if r["id"] != k] + [json.loads(f.read_text())]
    res.sort(key=lambda r: report.order(r["id"]))
    now = current(commit, other, status, pin)
    summary_table(out, now)
    report.matrix(d, now)
    R = {r["id"]: r for r in res}
    for r in res:
        if r["id"] == "G9":
            table(out, r, keep=lambda c: "(mergeAlpha" not in c["name"])
            table(out, r, "G9_options", keep=lambda c: "(mergeAlpha" in c["name"])
        else:
            table(out, r)
    if "G7" in R:
        L = [r"\begin{tabular}{@{}l l r r@{}}", r"\toprule", r"tutorial & body & $F_x$ & $F_y$\\", r"\midrule"]
        for case, bodies in R["G7"]["data"]["forces"].items():
            for body, F in bodies.items():
                L.append(r"%s & %s & %.9g & %.4g\\" % (tex(case), tex(body), F[0], F[1]))
        L += [r"\bottomrule", r"\end{tabular}"]
        (d / "tables" / "G7_forces.tex").write_text("\n".join(L) + "\n")
    diag5, diag12 = common.RUNS / "diag_V5", common.RUNS / "diag_V12"
    for k, fn in (("G1", g1), ("G2", g2), ("G3", g3), ("G6", g6), ("G8", g8), ("G9", g9), ("V1", v1), ("V2", v2),
                  ("V3", v3), ("V4", v4), ("V7", v7), ("V8", v8), ("V9", v9), ("V13", v13), ("V15", v15)):
        if k in R:
            fn(out, R[k])
    flowfield.figures(out, R)
    cost(out, R, commit, other)
    T2 = {}
    for k, fn in (("V6", None), ("V10", v10), ("V11", v11), ("V14", None), ("V15", v15t2), ("V16", v16),
                  ("V17", v17), ("V18", v18), ("V6G", v6g)):   # tier-2 cases from the commit given as ID=commit
        if k in ("V15", "V16", "V17", "V18", "V6G") and k not in other:
            continue
        f = common.SUITE / "results" / other.get(k, commit) / ("%s.json" % k)
        if f.exists():
            r = T2[k] = json.loads(f.read_text())
            table(out, r)
            if fn:
                fn(out, r)
    if "V2" in other:   # the V2 chapter shows this run (zero shear)
        table(out, json.loads((common.SUITE / "results" / other["V2"] / "V2.json").read_text()), "V2zs")
    if "V7t2" in other:   # V7 tier 2: the run with --tier2 (V7t2=commit)
        f = common.SUITE / "results" / other["V7t2"] / "V7.json"
        if f.exists():
            r7 = json.loads(f.read_text())
            v7t2(out, r7)
            flowfield.v7t2(out, r7)
    import flow3d
    flow3d.figures(out, T2)   # sections of the 3-D cases: the flow with the immersed wall
    if "V12" in R:
        v12(out, R["V12"], diag12)
    if "V5" in R:
        runs = v5(out, R["V5"], diag5)
        (d / "tables" / "V5_runs.json").write_text(json.dumps(runs, indent=1))
        L = [r"\begin{tabular}{@{}r l r r r@{}}", r"\toprule",
             r"run & & St [\%] & $C_{D,max}$ [\%] & $C_{L,max}$ [\%]\\", r"\midrule"]
        for i, (n, dv, _) in enumerate(runs):
            L.append(r"%d & %s & %+.2f & %+.2f & %+.2f\\" % (i + 1, n.replace("$\\Delta t$", "$\\Delta t$"), *dv))
        L += [r"\bottomrule", r"\end{tabular}"]
        (d / "tables" / "V5_runs.tex").write_text("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
