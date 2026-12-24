#!/usr/bin/env python3
"""One Slurm job per run of a case on HoreKa 2 (doc/hpcBudgetPlan.md D4, user 2026-12-17).

    split.py V10 ROOT [--finest] [--script suite.sh] [--time NAME=HH:MM:SS ...] [--submit]

The steady runs of the case share one job (they are short; the dependencies among them are handled
inside it), every transient run gets its own job with --ntasks = its ranks, started after the job of
the run it starts from; a last small job evaluates the case (suite.py run ID --reuse ROOT). All jobs
write into ROOT (e.g. $IBM_SUITE_RUNS/<commit>/V10). Prints the sbatch commands; --submit runs them.
--script: the job script (suite.sh of the clone the jobs should use). Needs the case module to
provide runs(ctx) -> [(name, ranks, dependencies, steady)] (V10, V14)."""
import argparse
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "suite"))

NODE = 192   # cores per HoreKa 2 node


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("id")
    ap.add_argument("root")
    ap.add_argument("--finest", action="store_true")
    ap.add_argument("--script", default="suite.sh")
    ap.add_argument("--time", action="append", default=[], help="NAME=HH:MM:SS (run name, 'steady' or 'eval')")
    ap.add_argument("--submit", action="store_true")
    a = ap.parse_args()
    import importlib
    mod = importlib.import_module(a.id.lower())
    runs = mod.runs(SimpleNamespace(quick=False, finest=a.finest))
    limit = dict(t.split("=", 1) for t in a.time)
    fin = ["--finest"] if a.finest else []
    jobid, order = {}, []

    def sbatch(name, ntasks, time, deps, args):
        cmd = ["sbatch", "--parsable", "-J", "%s_%s" % (a.id, name), "--ntasks=%d" % ntasks, "-t", time]
        if ntasks > 80:
            cmd.append("--mem-per-cpu=1900M")
        if deps:
            cmd.append("--dependency=afterok:" + ":".join(deps))
        cmd += [a.script] + args
        print(" ".join(cmd), flush=True)
        if not a.submit:
            return "<%s>" % name
        j = subprocess.run(cmd, capture_output=True, text=True, check=True).stdout.strip().split(";")[0]
        print("  -> %s" % j, flush=True)
        return j

    steady = [r for r in runs if r[3]]
    if steady:
        n = max(r[1] for r in steady)
        assert n <= NODE, "a steady run needs more than one node"
        j = sbatch("steady", n, limit.get("steady", "06:00:00"), [],
                   [a.id, "--reuse", a.root, "--only", ",".join(r[0] for r in steady)] + fin)
        for r in steady:
            jobid[r[0]] = j
        order.append(j)
    pending = [r for r in runs if not r[3]]
    while pending:   # in dependency order
        r = next(r for r in pending if all(d in jobid for d in r[2]))
        pending.remove(r)
        assert r[1] <= NODE, "%s needs more than one node" % r[0]
        deps = sorted({jobid[d] for d in r[2]})
        jobid[r[0]] = sbatch(r[0], r[1], limit.get(r[0], "24:00:00"), deps,
                             [a.id, "--reuse", a.root, "--only", r[0]] + fin)
        order.append(jobid[r[0]])
    sbatch("eval", 8, limit.get("eval", "02:00:00"), order, [a.id, "--reuse", a.root] + fin)


if __name__ == "__main__":
    main()
