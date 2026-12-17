#!/usr/bin/env python3
"""Two-dimensional demonstration of the four reaction processes.

One common starting state, four branches, one process each:

    formation     on + off      the number of dynamic bonds changes
    exchange      exch          number conserved, partners change
    conversion    conv 1 <-> 2  topology frozen, bond state changes
    twobond       swap2         number conserved, partners change, no free
                                site needed

Model: the flat crosslink network of `twod_build.py` (centres with three
permanent arms, tips that carry at most one dynamic bond, free tips as
attackers), `dimension 2`, `pair_style lj/cut`, Langevin at T = 1,
`fix enforce2d`.  Full Lennard-Jones is kept between bonded pairs, so
forming or breaking a dynamic bond does not switch a pair interaction on
or off.  Prescribed rates in `mode direct` under the default subcycle
solver: an illustration of what each process does to a network, not an
equilibrium calculation.

The common start is that network equilibrated without reactions and then
given a partial set of dynamic bonds by a shared on/off pre-run, so every
branch begins from the same coordinates, velocities and bonds.

Usage:  python four_processes_2d.py [OUTDIR]
OUTDIR defaults to out_four_processes in the current directory.
Set LMP to the LAMMPS executable built with DYNBOND if `lmp` on the PATH
is not it.
"""
import hashlib
import json
import os
import subprocess
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import twod_build                                                # noqa: E402

LMP = os.environ.get("LMP", "lmp")
OUT = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else "out_four_processes")

# ----------------------------------------------------------------- the model
NCELL, SPACING, NFREE = 9, 3.2, 1.0
DT = 0.005
T0 = 1.0
DAMP = 0.5
SEED_BUILD = 20260911
SEED_V = 8472
SEED_FIX = 40210
GATE_LO, GATE_HI = 0.85, 1.25
RC_EXCH = 1.25
RC_SWAP = 1.50             # a swap needs all four pairs inside rc, so it is
                           # far more selective than an exchange at the same rc
NEVERY = 10

EQUIL_TAU = 20.0           # no reactions
PRE_TAU = 25.0             # shared on/off pre-run: the start network
RUN_TAU = 60.0             # each branch
DUMP_TAU = 0.25            # 241 frames: smooth motion at 12 fps

PRE_ON, PRE_OFF = 0.25, 0.12          # builds a partly bonded start network
RATE = {"on": 0.100, "off": 0.015,    # the branches; the on/off ratio is well
        "exch": 0.060,                # above the pre-run's, so the bond number
        "conv12": 0.050, "conv21": 0.017,   # grows over the window
        "swap2": 0.600}

BRANCHES = {
    "formation": f'on btype 1 itype 2 jtype 2 gate {GATE_LO} {GATE_HI} maxbond 1 1 '
                 f'rate expr "{RATE["on"]}" off btype 1 rate expr "{RATE["off"]}"',
    "exchange":  f'exch btype 1 ktype 2 rc {RC_EXCH} rate expr "{RATE["exch"]}"',
    "conversion": f'conv btype 1 to 2 rate expr "{RATE["conv12"]}" '
                  f'conv btype 2 to 1 rate expr "{RATE["conv21"]}"',
    "twobond":   f'swap2 btype 1 rc {RC_SWAP} rate expr "{RATE["swap2"]}"',
}
KINDS = {"formation": ("on", "off"), "exchange": ("exch",),
         "conversion": ("conv",), "twobond": ("swap2",)}
MANAGED = (1, 2)

HEAD = """units           lj
dimension       2
atom_style      bond
boundary        p p p
"""
COMMON = f"""pair_style      lj/cut 1.6
pair_coeff      * * 1.0 1.0 1.6
bond_style      harmonic
bond_coeff      1 12.0 1.05
bond_coeff      2 12.0 0.95
bond_coeff      3 40.0 1.00
special_bonds   lj 1.0 1.0 1.0
neighbor        0.5 bin
neigh_modify    every 1 delay 0 check yes
# twice the longest bond with a margin: a parallel run needs the 1-3 span
# through a crosslink.  The longest bond of this network at T = 1 is 2.111
# over 1000 tau, and at 2.8 an eight-rank run stops midway
comm_modify     cutoff 4.4
fix             integ all nve
fix             therm all langevin {T0} {T0} {DAMP} 48279
fix             twod all enforce2d
timestep        {DT}
"""
READ = "read_data       {f} extra/bond/per/atom 4 extra/special/per/atom 25\n"


def run(name, script):
    path = os.path.join(OUT, f"in.{name}")
    open(path, "w").write(script)
    env = dict(os.environ, OMP_NUM_THREADS="1")
    t0 = time.time()
    p = subprocess.run([LMP, "-in", path, "-log", os.path.join(OUT, f"{name}.log")],
                       cwd=OUT, capture_output=True, text=True, env=env)
    open(os.path.join(OUT, f"{name}.out"), "w").write(p.stdout + p.stderr)
    if p.returncode != 0:
        raise SystemExit(f"{name} failed:\n" + (p.stdout + p.stderr)[-1800:])
    return time.time() - t0, p.stdout


def build_common_start():
    box, types, xy, bonds = twod_build.build(NCELL, SPACING, NFREE, SEED_BUILD)
    twod_build.write_data(os.path.join(OUT, "network2d.data"), box, types, xy, bonds)
    pre = (f'on btype 1 itype 2 jtype 2 gate {GATE_LO} {GATE_HI} maxbond 1 1 '
           f'rate expr "{PRE_ON}" off btype 1 rate expr "{PRE_OFF}"')
    s = HEAD + READ.format(f="network2d.data") + COMMON + f"""velocity        all create {T0} {SEED_V} mom yes
# the built network has overlaps where neighbouring stars meet; push them
# apart with a soft repulsion ramped from zero before the real potential
pair_style      soft 1.3
pair_coeff      * * 0.0
variable        pf equal ramp(0,80)
fix             push all adapt 1 pair soft a * * v_pf
thermo          2000
run             {int(10.0 / DT)}
unfix           push
pair_style      lj/cut 1.6
pair_coeff      * * 1.0 1.0 1.6
run             {int(EQUIL_TAU / DT)}
fix             dyn all bond/kinetic {NEVERY} rngseed {SEED_FIX} temp target {T0} &
                mode direct {pre}
thermo_style    custom step temp pe ebond bonds f_dyn[1] f_dyn[2]
run             {int(PRE_TAU / DT)}
thermo_style    one
unfix           dyn
write_data      common_start.data nocoeff
print           "START bonds $(bonds) temp $(temp) atoms $(count(all))"
"""
    wall, out = run("common", s)
    return wall, [l for l in out.splitlines() if l.startswith("START")][0], box


def branch(name):
    s = HEAD + READ.format(f="common_start.data") + COMMON + f"""fix             dyn all bond/kinetic {NEVERY} rngseed {SEED_FIX} temp target {T0} &
                mode direct elog events_{name}.elog {BRANCHES[name]}
compute         bl all property/local btype batom1 batom2
dump            bd all local {int(DUMP_TAU / DT)} bonds_{name}.dump index c_bl[1] c_bl[2] c_bl[3]
dump            ad all custom {int(DUMP_TAU / DT)} atoms_{name}.dump id type x y
dump_modify     ad sort id
fix             rec all print {int(DUMP_TAU / DT)} "$(step) $(temp) $(bonds)" &
                file series_raw_{name}.txt screen no title "# step temp bonds"
thermo          4000
thermo_style    custom step temp pe ebond bonds
run             {int(RUN_TAU / DT)}
print           "BRANCH {name} bonds $(bonds) temp $(temp) audit $(f_dyn)"
"""
    wall, out = run(name, s)
    return wall, [l for l in out.splitlines() if l.startswith("BRANCH")][0]


# -------------------------------------------------------------- dump reading

def read_atoms(path):
    frames, box = [], None
    lines = open(path).read().splitlines()
    i = 0
    while i < len(lines):
        if lines[i].startswith("ITEM: TIMESTEP"):
            step = int(lines[i + 1]); i += 2
        elif lines[i].startswith("ITEM: NUMBER OF ATOMS"):
            n = int(lines[i + 1]); i += 2
        elif lines[i].startswith("ITEM: BOX BOUNDS"):
            lo, hi = (float(v) for v in lines[i + 1].split())
            box = hi - lo
            i += 4
        elif lines[i].startswith("ITEM: ATOMS"):
            b = np.array([[float(v) for v in ln.split()] for ln in lines[i + 1:i + 1 + n]])
            b = b[np.argsort(b[:, 0])]
            frames.append((step, b[:, 0].astype(np.int32), b[:, 1].astype(np.int8),
                           b[:, 2:4].astype(np.float32)))
            i += 1 + n
        else:
            i += 1
    return frames, box


def read_bonds(path):
    frames = []
    lines = open(path).read().splitlines()
    i = 0
    while i < len(lines):
        if lines[i].startswith("ITEM: TIMESTEP"):
            step = int(lines[i + 1]); i += 2
        elif lines[i].startswith("ITEM: NUMBER OF ENTRIES"):
            n = int(lines[i + 1]); i += 2
        elif lines[i].startswith("ITEM: ENTRIES"):
            rows = []
            for ln in lines[i + 1:i + 1 + n]:
                f = ln.split()
                bt, a, b = int(float(f[1])), int(float(f[2])), int(float(f[3]))
                rows.append((bt, min(a, b), max(a, b)))
            frames.append((step, sorted(rows)))
            i += 1 + n
        else:
            i += 1
    return frames


def read_events(path, kinds):
    steps = []
    for ln in open(path):
        if ln.startswith("#"):
            continue
        f = ln.split()
        if len(f) > 1 and f[1] in kinds:
            steps.append(int(f[0]))
    return np.array(sorted(steps), dtype=np.int64)


def analyse(name):
    af, box = read_atoms(os.path.join(OUT, f"atoms_{name}.dump"))
    bf = read_bonds(os.path.join(OUT, f"bonds_{name}.dump"))
    raw = np.loadtxt(os.path.join(OUT, f"series_raw_{name}.txt"))
    ev = read_events(os.path.join(OUT, f"events_{name}.elog"), KINDS[name])
    n = min(len(af), len(bf), len(raw))
    ids0, types0 = af[0][1], af[0][2]
    ntip = int((types0 == 2).sum())
    orig = {(a, b) for bt, a, b in bf[0][1] if bt in MANAGED}
    rows, frames = [], []
    for k in range(n):
        step, allbonds = bf[k]
        _, ids, types, xy = af[k]
        t = (step - bf[0][0]) * DT
        dyn = [(bt, a, b) for bt, a, b in allbonds if bt in MANAGED]
        n2 = sum(1 for bt, _, _ in dyn if bt == 2)
        here = {(a, b) for _, a, b in dyn}
        overlap = len(here & orig) / max(1, len(orig))
        bonded = np.zeros(int(ids.max()) + 1, dtype=bool)
        for _, a, b in dyn:
            bonded[a] = bonded[b] = True
        free = int(ntip - bonded[ids[types == 2]].sum())
        nev = int(np.searchsorted(ev, step, side="right"))
        rows.append((t, len(dyn), n2, overlap, nev, free, raw[k, 1]))
        frames.append((np.mod(xy, box), np.array(allbonds, dtype=np.int32)))
    with open(os.path.join(OUT, f"series_{name}.txt"), "w") as fh:
        fh.write("# t  dynamic_bonds  state2_bonds  original_pair_overlap  events  "
                 "free_tips  temperature\n")
        for r in rows:
            fh.write(f"{r[0]:.2f} {r[1]} {r[2]} {r[3]:.6f} {r[4]} {r[5]} {r[6]:.4f}\n")
    np.savez_compressed(
        os.path.join(OUT, f"frames_{name}.npz"), box=box, types=types0, ids=ids0,
        t=np.array([r[0] for r in rows], dtype=np.float32),
        xy=np.stack([f[0] for f in frames]),
        nb=np.array([len(f[1]) for f in frames], dtype=np.int32),
        bonds=np.concatenate([f[1] for f in frames]))
    return rows, box


def main():
    os.makedirs(OUT, exist_ok=True)
    man = {"figure": "four processes",
           "model": "2D crosslink network (twod_build.py): centres with three permanent "
                    "arms, tips carrying at most one dynamic bond, free tips as attackers; "
                    "lj/cut 1.6, Langevin T = 1, fix enforce2d, full LJ between bonded pairs",
           "claim": "an illustration of what each process does to a network under "
                    "prescribed rates in mode direct; not an equilibrium calculation",
           "ncell": NCELL, "spacing": SPACING, "free_tips_per_cell": NFREE,
           "dt": DT, "T": T0, "nevery": NEVERY, "rc_exch": RC_EXCH, "rc_swap2": RC_SWAP, "gate": [GATE_LO, GATE_HI],
           "equil_tau": EQUIL_TAU, "pre_tau": PRE_TAU, "run_tau": RUN_TAU,
           "dump_tau": DUMP_TAU, "pre_rates": {"on": PRE_ON, "off": PRE_OFF},
           "rates": RATE, "rules": BRANCHES,
           "seeds": {"build": SEED_BUILD, "velocity": SEED_V, "fix": SEED_FIX},
           "branches": {}}
    wall, line, box = build_common_start()
    print(line, f"[{wall:.1f} s]")
    man["common_start"] = line
    man["box"] = box
    man["common_start_md5"] = hashlib.md5(
        open(os.path.join(OUT, "common_start.data"), "rb").read()).hexdigest()
    for name in BRANCHES:
        wall, line = branch(name)
        rows = analyse(name)[0]
        a, z = rows[0], rows[-1]
        man["branches"][name] = {
            "rules": BRANCHES[name], "wall_seconds": round(wall, 1), "frames": len(rows),
            "dynamic_bonds_first": a[1], "dynamic_bonds_last": z[1],
            "state2_first": a[2], "state2_last": z[2],
            "overlap_last": round(z[3], 4), "events": z[4],
            "free_tips_first": a[5], "free_tips_last": z[5],
            "mean_temperature": round(float(np.mean([r[6] for r in rows])), 4),
            "events_per_frame": round(z[4] / max(1, len(rows) - 1), 2)}
        print(f"{name:11s} bonds {a[1]}->{z[1]}  state2 {a[2]}->{z[2]}  "
              f"overlap {z[3]:.3f}  free {a[5]}->{z[5]}  events {z[4]} "
              f"({z[4] / max(1, len(rows) - 1):.1f}/frame)  [{wall:.1f} s]")
    try:
        man["lammps"] = subprocess.check_output([LMP, "-h"], text=True).strip().splitlines()[0]
    except Exception as exc:                      # noqa: BLE001
        man["lammps"] = f"unavailable: {exc}"
    json.dump(man, open(os.path.join(OUT, "manifest.json"), "w"), indent=1)
    print("wrote", OUT)


if __name__ == "__main__":
    main()
