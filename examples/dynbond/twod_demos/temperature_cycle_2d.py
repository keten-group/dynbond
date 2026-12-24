#!/usr/bin/env python3
"""Temperature cycle: one network, two competing linkers.

A flat network is heated and cooled once.  Two linker species compete for
the same sticky ends:

    A  the tips on the arms of the crosslink centres, capped at one bond
    B  binds exothermically, so cooling favours it
    C  binds endothermically, so heating favours it

Both linkers are bifunctional, so a bonded linker bridges two A tips and
the network hangs together through them.  Because the valence cap counts
every managed bond, an A tip holding a B cannot also hold a C: the two
species genuinely compete for the same site.

Arrhenius rates, `mode gate`, with the rate temperature read from the
running system (`temp ema`).  Cold, the A-B network forms and most C
linkers float unused.  Hot, A-B melts and A-C forms.  Cold again, A-C
breaks and the A-B network returns, since the equilibrium constants of
the two linkers cross between the two hold temperatures.

Usage:  python temperature_cycle_2d.py [OUTDIR [overrides.json]]
OUTDIR defaults to out_temperature_cycle in the current directory.
Set LMP to the LAMMPS executable built with DYNBOND if `lmp` on the PATH
is not it.
"""
import json
import math
import os
import subprocess
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import twod_build                                                 # noqa: E402

LMP = os.environ.get("LMP", "lmp")
OUT = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else "out_temperature_cycle")

# ----------------------------------------------------------------- the model
NCELL, SPACING = 11, 3.5
NLINK = 200                # of each species
SEED_BUILD = 20260911
SEED_V = 8472
SEED_FIX = 40211
DT = 0.005
DAMP = 0.5
NEVERY = 10
GATE_LO, GATE_HI = 0.90, 1.25

T_COLD, T_HOT = 0.50, 2.00
STAGES = [("cold", T_COLD, T_COLD, 40.0),
          ("heating", T_COLD, T_HOT, 25.0),
          ("hot", T_HOT, T_HOT, 50.0),
          ("cooling", T_HOT, T_COLD, 25.0),
          ("cold", T_COLD, T_COLD, 70.0)]
DUMP_TAU = 0.6

# Arrhenius k = A exp(-Ea / kT), so K = k_on / k_off = (A_on / A_off)
# exp((Ea_off - Ea_on) / kT).  Linker B binds exothermically and at an
# entropy cost, so cooling favours it; linker C binds endothermically with a
# large attempt entropy, so heating favours it.  Their equilibrium constants
# cross between the two hold temperatures, which makes the cycle
# reversible: cold gives A-B, hot gives A-C, and cold gives A-B again.  The
# crossing temperature is computed from the rates by cross_temperature() and
# written into the manifest, so an override of RATE moves it.
# The A-C bond lives 22 tau when cold, short enough to relax inside the
# final hold.
RATE = {"onB": (1.5, 0.3), "offB": (60.0, 4.3),
        "onC": (300.0, 5.6), "offC": (16.5, 3.0)}


def cross_temperature(rate=None):
    """Temperature at which the two equilibrium constants are equal."""
    r = rate or RATE
    pre_B, dEa_B = r["onB"][0] / r["offB"][0], r["offB"][1] - r["onB"][1]
    pre_C, dEa_C = r["onC"][0] / r["offC"][0], r["offC"][1] - r["onC"][1]
    return (dEa_B - dEa_C) / math.log(pre_C / pre_B)


TIP, BLINK, CLINK = 2, 3, 4          # atom types
BT_AB, BT_AC, BT_ARM = 1, 2, 3       # bond types

HEAD = """units           lj
dimension       2
atom_style      bond
boundary        p p p
"""
COMMON = f"""pair_style      lj/cut 1.6
pair_coeff      * * 1.0 1.0 1.6
bond_style      harmonic
bond_coeff      1 12.0 1.05
bond_coeff      2 16.0 1.00
bond_coeff      3 40.0 1.00
special_bonds   lj 1.0 1.0 1.0
neighbor        0.5 bin
neigh_modify    every 1 delay 0 check yes
# twice the longest bond with a margin: a parallel run needs the 1-3 span
# through a crosslink.  Over this script's own cycle the longest bond is
# 2.171, so twice is 4.34, and the same network family held at T = 2.0
# reached 2.409 in 100 tau
comm_modify     cutoff 5.0
fix             integ all nve
fix             twod all enforce2d
timestep        {DT}
"""


def arr(name, T):
    A, Ea = RATE[name]
    return A * np.exp(-Ea / T)


def run(name, script):
    path = os.path.join(OUT, f"in.{name}")
    open(path, "w").write(script)
    env = dict(os.environ, OMP_NUM_THREADS="1")
    t0 = time.time()
    p = subprocess.run([LMP, "-in", path, "-log", os.path.join(OUT, f"{name}.log")],
                       cwd=OUT, capture_output=True, text=True, env=env)
    open(os.path.join(OUT, f"{name}.out"), "w").write(p.stdout + p.stderr)
    if p.returncode != 0:
        raise SystemExit(f"{name} failed:\n" + (p.stdout + p.stderr)[-2000:])
    return time.time() - t0, p.stdout


def build_start():
    """Centres with three arms ending in A tips, plus free B and C linkers."""
    box, types, xy, bonds = twod_build.build(NCELL, SPACING, 0.0, SEED_BUILD)
    rng = np.random.default_rng(SEED_BUILD + 5)
    placed = [np.mod(p, box) for p in xy]
    types, xy = list(types), list(xy)
    for species in (BLINK, CLINK):
        for _ in range(NLINK):
            best, gap_best = None, -1.0
            for _try in range(300):
                p = rng.uniform(0, box, 2)
                d = np.asarray(placed) - p
                d -= box * np.round(d / box)
                gap = float(np.min(np.hypot(d[:, 0], d[:, 1])))
                if gap > gap_best:
                    best, gap_best = p, gap
                if gap > 1.0:
                    break
            types.append(species)
            xy.append(best)
            placed.append(np.mod(best, box))
    twod_build.write_data(os.path.join(OUT, "network.data"), box, np.array(types),
                          np.array(xy), bonds, natomtype=4, nbondtype=3)
    return box, np.array(types)


def rules():
    aB, eB = RATE["onB"]
    aBo, eBo = RATE["offB"]
    aC, eC = RATE["onC"]
    aCo, eCo = RATE["offC"]
    return (f'on  btype {BT_AB} itype {TIP} jtype {BLINK} gate {GATE_LO} {GATE_HI} '
            f'maxbond 1 2 A {aB} n 0 Ea {eB} '
            f'off btype {BT_AB} A {aBo} n 0 Ea {eBo} '
            f'on  btype {BT_AC} itype {TIP} jtype {CLINK} gate {GATE_LO} {GATE_HI} '
            f'maxbond 1 2 A {aC} n 0 Ea {eC} '
            f'off btype {BT_AC} A {aCo} n 0 Ea {eCo}')


def simulate():
    every = int(DUMP_TAU / DT)
    s = HEAD + "read_data       network.data extra/bond/per/atom 4 " \
               "extra/special/per/atom 30\n" + COMMON
    s += f"""mass            * 1.0
velocity        all create {T_COLD} {SEED_V} mom yes
pair_style      soft 1.3
pair_coeff      * * 0.0
variable        pf equal ramp(0,80)
fix             push all adapt 1 pair soft a * * v_pf
fix             therm all langevin {T_COLD} {T_COLD} {DAMP} 48279
thermo          4000
run             {int(10.0 / DT)}
unfix           push
pair_style      lj/cut 1.6
pair_coeff      * * 1.0 1.0 1.6
run             {int(40.0 / DT)}
reset_timestep  0
fix             dyn all bond/kinetic {NEVERY} rngseed {SEED_FIX} temp ema 1.0 &
                mode gate elog events.elog {rules()}
compute         bl all property/local btype batom1 batom2
dump            bd all local {every} bonds.dump index c_bl[1] c_bl[2] c_bl[3]
dump            ad all custom {every} atoms.dump id type x y
dump_modify     ad sort id
fix             rec all print {every} "$(step) $(temp) $(bonds)" &
                file series_raw.txt screen no title "# step temp bonds"
thermo_style    custom step temp pe ebond bonds f_dyn[1] f_dyn[2]
thermo          4000
"""
    for k, (label, t0, t1, tau) in enumerate(STAGES):
        s += (f"# stage {k}: {label}\n"
              f"fix             therm all langevin {t0} {t1} {DAMP} 48279\n"
              f"run             {int(tau / DT)}\n")
    s += 'print           "DONE bonds $(bonds) temp $(temp)"\n'
    return run("cycle", s)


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


def analyse():
    af, box = read_atoms(os.path.join(OUT, "atoms.dump"))
    bf = read_bonds(os.path.join(OUT, "bonds.dump"))
    raw = np.loadtxt(os.path.join(OUT, "series_raw.txt"))
    n = min(len(af), len(bf), len(raw))
    types0 = af[0][2]
    rows, frames = [], []
    for k in range(n):
        step, allb = bf[k]
        _, ids, types, xy = af[k]
        t = step * DT
        nAB = sum(1 for bt, _, _ in allb if bt == BT_AB)
        nAC = sum(1 for bt, _, _ in allb if bt == BT_AC)
        bonded = np.zeros(int(ids.max()) + 1, dtype=bool)
        for bt, a, b in allb:
            if bt in (BT_AB, BT_AC):
                bonded[a] = bonded[b] = True
        freeB = int((~bonded[ids[types == BLINK]]).sum())
        freeC = int((~bonded[ids[types == CLINK]]).sum())
        rows.append((t, nAB, nAC, freeB, freeC, raw[k, 1]))
        frames.append((np.mod(xy, box), np.array(allb, dtype=np.int32)))
    with open(os.path.join(OUT, "series.txt"), "w") as fh:
        fh.write("# t  n_AB_bonds  n_AC_bonds  free_B  free_C  temperature\n")
        for r in rows:
            fh.write(f"{r[0]:.2f} {r[1]} {r[2]} {r[3]} {r[4]} {r[5]:.4f}\n")
    np.savez_compressed(
        os.path.join(OUT, "frames.npz"), box=box, types=types0, ids=af[0][1],
        t=np.array([r[0] for r in rows], dtype=np.float32),
        xy=np.stack([f[0] for f in frames]),
        nb=np.array([len(f[1]) for f in frames], dtype=np.int32),
        bonds=np.concatenate([f[1] for f in frames]))
    return rows, box


def main():
    # a second argument is a JSON file of overrides, so a variant needs no
    # copy of this script: {"NCELL": 13, "RATE": {...}, "STAGES": [...]}
    if len(sys.argv) > 2:
        for key, value in json.load(open(sys.argv[2])).items():
            globals()[key] = value
            print("override", key, "=", value)
    os.makedirs(OUT, exist_ok=True)
    box, types = build_start()
    print(f"{len(types)} atoms in a {box:.1f} box: "
          f"{int((types == 1).sum())} centres, {int((types == TIP).sum())} A tips, "
          f"{int((types == BLINK).sum())} B linkers, {int((types == CLINK).sum())} C linkers")
    wall, out = simulate()
    print([l for l in out.splitlines() if l.startswith("DONE")][0], f"[{wall:.0f} s]")
    rows, box = analyse()
    man = {"figure": "temperature cycle",
           "model": "2D crosslink network with two competing bifunctional linkers; "
                    "A tips capped at one managed bond, so B and C compete for the "
                    "same site",
           "claim": "an illustration of Arrhenius kinetics under a temperature "
                    "cycle: two linkers whose equilibrium constants cross at "
                    f"T = {cross_temperature():.2f}, so the network switches "
                    "from one to the other and back",
           "cross_temperature": round(cross_temperature(), 3),
           "mode": "gate, subcycle solver, rate temperature from temp ema 1.0",
           "rates_arrhenius_A_Ea": RATE, "T_cold": T_COLD, "T_hot": T_HOT,
           "stages": [[s[0], s[1], s[2], s[3]] for s in STAGES],
           "stage_edges": list(np.cumsum([0.0] + [s[3] for s in STAGES])),
           "dt": DT, "nevery": NEVERY, "dump_tau": DUMP_TAU, "box": box,
           "gate": [GATE_LO, GATE_HI], "n_linker_each": NLINK,
           "atoms": int(len(types)), "frames": len(rows),
           "AB_first": rows[0][1], "AB_last": rows[-1][1],
           "AC_first": rows[0][2], "AC_last": rows[-1][2],
           "freeB_first": rows[0][3], "freeB_last": rows[-1][3],
           "freeC_first": rows[0][4], "freeC_last": rows[-1][4]}
    peak = max(r[1] for r in rows)
    man["AB_peak"] = peak
    try:
        man["lammps"] = subprocess.check_output([LMP, "-h"], text=True).strip().splitlines()[0]
    except Exception as exc:                       # noqa: BLE001
        man["lammps"] = f"unavailable: {exc}"
    json.dump(man, open(os.path.join(OUT, "manifest.json"), "w"), indent=1)
    print(f"A-B bonds {rows[0][1]} -> peak {peak} -> {rows[-1][1]};  "
          f"A-C bonds {rows[0][2]} -> {rows[-1][2]};  "
          f"free B {rows[0][3]} -> {rows[-1][3]};  free C {rows[0][4]} -> {rows[-1][4]}")
    print("wrote", OUT)


if __name__ == "__main__":
    main()
