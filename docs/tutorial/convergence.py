#!/usr/bin/env python3
"""The two checks of the tutorial, worked on the two-dimensional network.

Check 1  shorten Nevery until the reported observable stops moving.
Check 2  tighten ratecap until it stops moving.

Each is run twice: once on the model as written, where neither parameter
turns out to matter, and once with every rate multiplied by 20, where both
do.  That pair is the point: the checks are cheap and their answer is not
predictable from the rates alone.

The observable is the mean number of dynamic bonds (bond types 1 and 2,
so the total minus the 432 permanent arms) over the second half of the
reacting run, averaged over three reaction seeds, with the standard error
of that mean across seeds.

Usage:  python convergence.py [OUTDIR [LMP [SWEEP ...]]]
Run it in the folder that holds network2d.data.  OUTDIR defaults to
convergence in the current folder.  LMP defaults to $LMP, then to lmp on
the PATH.  SWEEP is one or more of nevery, nevery_fast, cap_slow, cap_fast;
the default is all four, and results are merged into
OUTDIR/convergence.json.
"""
import json
import os
import shutil
import subprocess
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
INPUT = os.path.join(HERE, "in.network2d")
LMP = sys.argv[2] if len(sys.argv) > 2 else os.environ.get("LMP", "lmp")
OUT = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else "convergence")
DATA = "network2d.data"
WHICH = sys.argv[3:] or ["nevery", "nevery_fast", "cap_slow", "cap_fast"]

PERMANENT = 432                 # bond type 3, never touched by the fix
SEEDS = [40210, 5551212, 99001]
RUNTAU = 100.0

NEVERY_SWEEP = [1, 2, 5, 10, 20, 50, 100]
CAP_SWEEP = [0.3, 0.1, 0.02, 0.01]


def one(tag, nevery, cap, seed, kscale):
    """Run one case and return (mean dynamic bonds in the 2nd half, RESULT dict)."""
    t0 = time.time()
    cmd = [LMP, "-in", INPUT, "-log", f"{tag}.log",
           "-var", "tag", tag, "-var", "nevery", str(nevery),
           "-var", "cap", str(cap), "-var", "seed", str(seed),
           "-var", "kscale", str(kscale), "-var", "runtau", str(RUNTAU)]
    p = subprocess.run(cmd, cwd=OUT, capture_output=True, text=True,
                       env=dict(os.environ, OMP_NUM_THREADS="1"))
    if p.returncode != 0:
        raise SystemExit(f"{tag} failed:\n" + (p.stdout + p.stderr)[-2000:])
    line = [l for l in p.stdout.splitlines() if l.startswith("RESULT")][0]
    f = line.split()
    res = {f[i]: f[i + 1] for i in range(1, len(f) - 1, 2)}
    res["wall_seconds"] = round(time.time() - t0, 2)
    s = np.loadtxt(os.path.join(OUT, f"{tag}.series"))
    t, nb = s[:, 0], s[:, 1] - PERMANENT
    half = t >= t[0] + 0.5 * (t[-1] - t[0])
    return float(nb[half].mean()), res


def sweep(name, values, key, fixed):
    """Run one sweep over `key` and return the rows."""
    rows = []
    for v in values:
        kw = dict(fixed)
        kw[key] = v
        per_seed, meta = [], []
        for s in SEEDS:
            tag = f"{name}_{key}{v}_s{s}"
            m, res = one(tag, kw["nevery"], kw["cap"], s, kw["kscale"])
            per_seed.append(m)
            meta.append(res)
        a = np.array(per_seed)
        row = {key: v, "mean": float(a.mean()),
               "sem": float(a.std(ddof=1) / np.sqrt(len(a))),
               "per_seed": [round(x, 3) for x in per_seed],
               "subwindows": int(meta[0]["subwindows"]),
               "windows": int(round(RUNTAU / 0.005 / kw["nevery"])),
               "on_events": int(meta[0]["on"]), "off_events": int(meta[0]["off"]),
               "thermal": int(meta[0]["thermal"]), "assisted": int(meta[0]["assisted"]),
               "wall_seconds": round(float(np.mean([float(m["wall_seconds"])
                                                    for m in meta])), 2)}
        rows.append(row)
        print(f"  {key}={v:<6} bonds {row['mean']:7.2f} +- {row['sem']:.2f}   "
              f"subwindows {row['subwindows']:6d} / {row['windows']} windows   "
              f"[{row['wall_seconds']:.1f} s/run]")
    return rows


PLAN = {
    # name          prefix values         key       fixed
    "nevery":      ("n", NEVERY_SWEEP, "nevery", {"cap": 0.02, "kscale": 1},
                    "check 1a: Nevery at ratecap 0.02, rates as written"),
    "nevery_fast": ("N", NEVERY_SWEEP, "nevery", {"cap": 0.01, "kscale": 20},
                    "check 1b: Nevery at ratecap 0.01, rates x 20"),
    "cap_slow":    ("c", CAP_SWEEP,    "cap",    {"nevery": 10,  "kscale": 1},
                    "check 2a: ratecap at Nevery 10, rates as written"),
    "cap_fast":    ("f", CAP_SWEEP,    "cap",    {"nevery": 100, "kscale": 20},
                    "check 2b: ratecap at Nevery 100, rates x 20"),
}


def main():
    os.makedirs(OUT, exist_ok=True)
    if not os.path.exists(os.path.join(OUT, DATA)):
        if not os.path.exists(DATA):
            raise SystemExit(f"{DATA} not found: build it first with twod_build.py")
        shutil.copy(DATA, OUT)
    jpath = os.path.join(OUT, "convergence.json")
    out = json.load(open(jpath)) if os.path.exists(jpath) else {}
    out.update({"lmp": LMP, "seeds": SEEDS, "runtau": RUNTAU,
                "permanent_bonds": PERMANENT,
                "observable": "mean dynamic bonds over the second half of the run"})
    for name in WHICH:
        prefix, values, key, fixed, title = PLAN[name]
        print(title)
        kw = {"nevery": 10, "cap": 0.02, "kscale": 1}
        kw.update(fixed)
        out[name] = sweep(prefix, values, key, kw)
    json.dump(out, open(jpath, "w"), indent=1)
    print("wrote", jpath)


if __name__ == "__main__":
    main()
