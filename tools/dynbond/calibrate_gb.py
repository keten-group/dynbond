#!/usr/bin/env python3
"""Calibration of the offset g_b of fix bond/kinetic mode equilibrium.

For one site pair, A of type I and B of type J, dilute, at the target of
mode equilibrium (pi ~ exp(-Phi/kT), Phi = U + sum_b g_b N_b), bound
meaning a managed bond of type b in the graph,

    K_c = [AB] / ([A][B]) = exp(-g_b/kT) v_b / s,
    g_b = Delta G0 + kT ln(c0 v_b / s),    Delta G0 = -kT ln(K0),  K0 = K_c c0

with s = 2 when the on rule's itype equals its jtype (identical sites,
counted once per pair) and 1 otherwise, c0 the standard concentration in
the model's units (1 M by default) and v_b the configurational volume of
the bound state,

    v_b = exp(-(w12 - 1) d/kT) int d^3r exp(-[u_bond(r) + w12 u_s(r)]/kT)
    u_s(r) = u_pair(r) - d    inside the pair cutoff, 0 outside

where w12 is the special_bonds lj 1-2 weight and d the value of the pair
energy at its cutoff: zero with pair_modify shift yes, the size of the
step otherwise.  The step enters because the forces never see it, so the
dynamics samples u_s while the fix books the energy the pair style's
single() returns, u_pair.  The gate shell does not enter: it is the
kinetic support, not the target.

Two routes:

  volume  The analytic route.  The potentials are tabulated by LAMMPS
          itself (bond_write, pair_write, run by the lmp binary on the
          input's definitions up to its first run), so any bond and pair
          style the mode admits works.  Valid when the formation energy
          depends on the pair distance alone: it refuses, naming the
          reason, for declared angle, dihedral or improper terms, newtype,
          orient and per-site rules.  Under mode direct it prints the
          reaction-limited relation K_c = (k_on/k_off) v_shell / s instead,
          an approximation that needs the unbound pair to keep its
          equilibrium distribution (diffusion fast against k_on), for
          per-candidate rules without modifiers only.

  shift   The measured route, valid for any model of the mode.  Phi is
          linear in g_b and N_b is the only quantity g_b multiplies, so a
          run at g0 gives every other g by reweighting,
          P(N_b; g) ~ P(N_b; g0) exp(-(g - g0) N_b / kT), exact up to
          sampling.  It reads the series of the bonds of type b, the fix
          vector element f_ID[10+Nslot+4Nrule+b] (Nslot = Nrule in this
          mode, which refuses pathways), from the run's log or a fix
          ave/time file, and returns the g that gives a target mean bond
          count or bound fraction.  It warns when the target lies outside
          what the run sampled.

What the tool cannot establish: the relation is per site pair in the
dilute limit.  A dense system, a site with several possible partners or a
per-site rule needs the shift route, whose result is the model's own
effective constant.  Exactness of the relation also needs the MD to sample
the target at fixed topology: a finite timestep biases it (about -1 % in the
bound fraction at dt 0.005 on a test pair), and the tool does not correct
for that.

usage:
  calibrate_gb.py volume IN [--lmp LMP] [--var NAME VALUE] [--btype B]
                  [--K0 K | --dG0 G | --Kc K] [--c0 C | --sigma-nm S]
  calibrate_gb.py shift LOG [--series FILE] [--btype B] [--column NAME]
                  (--target-mean N | --target-fraction F --nmax M | --g G)
"""
import argparse
import math
import os
import re
import shlex
import subprocess
import sys
import tempfile
from pathlib import Path

AVOGADRO = 6.02214076e23

# force->boltz of LAMMPS update.cpp, and the number of molecules per cubic
# length unit at 1 mol/L (None: lj units need sigma in nm)
UNITS = {
    "lj": (1.0, None),
    "real": (0.0019872067, AVOGADRO * 1e3 * 1e-30),
    "metal": (8.617343e-5, AVOGADRO * 1e3 * 1e-30),
    "si": (1.3806504e-23, AVOGADRO * 1e3),
    "cgs": (1.3806504e-16, AVOGADRO * 1e3 * 1e-6),
    "electron": (3.16681534e-6, AVOGADRO * 1e3 * (0.529177210903e-10) ** 3),
    "micro": (1.3806504e-8, AVOGADRO * 1e3 * 1e-18),
    "nano": (0.013806504, AVOGADRO * 1e3 * 1e-27),
}

RULES = ("on", "off", "exch", "conv", "swap2")
# keywords after which the formation energy no longer depends on the pair
# distance alone, so that the volume route does not apply
NOT_VOLUME = {
    "angle": "a declared angle term on the managed bond",
    "dihedral": "a declared dihedral term on the managed bond",
    "improper": "a declared improper term on the managed bond",
    "termmix": "declared terms of mixed bond types",
    "newtype": "a type change at the event (newtype)",
    "orient": "an orientation gate (orient)",
    "site": "a per-site rule (site), which weights a pair by its site's candidates",
    "choose": "a per-site rule (choose)",
    # the first bond of each end carries its count offset on top of g_b,
    # which the volume route does not add
    "gcount": "a count offset (gcount), which weighs a bond by the bonds its ends hold",
}
# and in mode direct, besides those, rates that depend on the neighbourhood
NOT_DIRECT = {
    "catalyst": "a catalyst modifier, which makes the rate depend on the neighbourhood",
    "coop": "a coop modifier, which makes the rate depend on the neighbourhood",
}


class CalError(Exception):
    pass


# ------------------------------------------------------------ the fix line

def parse_fix(line):
    """The fields of a fix bond/kinetic command the calibration needs"""
    tok = shlex.split(line)
    if len(tok) < 4 or tok[0] != "fix" or tok[3] != "bond/kinetic":
        raise CalError(f"not a fix bond/kinetic command: {line}")
    f = {"id": tok[1], "mode": "gate", "solver": "subcycle", "T": None, "g0": None,
         "gb": {}, "rules": [], "keywords": set(), "text": line}
    i = 5
    while i < len(tok) and tok[i] not in RULES:
        k = tok[i]
        if k == "mode":
            f["mode"] = tok[i + 1]
        elif k == "solver":
            f["solver"] = tok[i + 1]
        elif k == "temp":
            if tok[i + 1] == "target":
                f["T"] = float(tok[i + 2])
        elif k == "g0":
            f["g0"] = float(tok[i + 1])
        elif k == "gb":
            f["gb"][int(tok[i + 1])] = float(tok[i + 2])
        elif k == "gcount":
            f["keywords"].add("gcount")
        i += 1
    rule = None
    while i < len(tok):
        t = tok[i]
        if t in RULES:
            rule = {"kind": t, "tokens": []}
            f["rules"].append(rule)
        else:
            rule["tokens"].append(t)
            if t in NOT_VOLUME or t in NOT_DIRECT:
                f["keywords"].add(t)
        i += 1
    for r in f["rules"]:
        tk = r["tokens"]

        def val(name, n=1):
            if name in tk:
                j = tk.index(name)
                return tk[j + 1:j + 1 + n]
            return None
        r["btype"] = int(val("btype")[0]) if val("btype") else None
        r["itype"] = int(val("itype")[0]) if val("itype") else None
        r["jtype"] = int(val("jtype")[0]) if val("jtype") else None
        r["gate"] = tuple(float(x) for x in val("gate", 2)) if val("gate", 2) else None
        r["rc"] = float(val("rc")[0]) if val("rc") else None
        rate = val("rate", 2)
        r["rate"] = None
        if rate and rate[0] == "expr":
            try:
                r["rate"] = float(rate[1])
            except ValueError:
                pass
    return f


def nrule(fix):
    return len(fix["rules"])


def bond_index(fix, b):
    """1-based vector element of the bonds of type b: 10 + Nslot + 4 Nrule + b,
    with Nslot = Nrule since mode equilibrium refuses pathways"""
    if any("pathways" in r["tokens"] or "path" in r["tokens"] for r in fix["rules"]):
        raise CalError("the fix defines pathways, which mode equilibrium refuses")
    return 10 + 5 * nrule(fix) + b


def on_rule(fix, btype=None):
    ons = [r for r in fix["rules"] if r["kind"] == "on" and (btype is None or r["btype"] == btype)]
    if not ons:
        raise CalError("the fix has no on rule" + (f" of bond type {btype}" if btype else ""))
    return ons[0]


def route_reasons(fix, route):
    """Why the volume route (or the direct relation) does not apply, empty if it does"""
    out = [NOT_VOLUME[k] for k in sorted(fix["keywords"]) if k in NOT_VOLUME]
    if route == "direct":
        out += [NOT_DIRECT[k] for k in sorted(fix["keywords"]) if k in NOT_DIRECT]
    return out


# ------------------------------------------------------- running LAMMPS

# commands that define fixes and computes or write files, which the tool's
# run leaves out (print, info and the *_write commands can write files
# beside the input)
DROP = re.compile(r"^(fix|unfix|compute|uncompute|dump|undump|dump_modify|thermo|thermo_style|"
                  r"thermo_modify|restart|write_data|write_restart|write_dump|write_coeff|shell|"
                  r"log|echo|fix_modify|reset_timestep|print|info|pair_write|bond_write|"
                  r"angle_write|dihedral_write|python)\b")
STOP = re.compile(r"^(run|minimize|rerun|jump|next|label|clear|quit)\b")


def _logical_lines(text, base):
    """the input's commands, continuation lines joined and include files
    with a literal name read in place"""
    buf = ""
    for raw in text.splitlines():
        line = raw.split("#", 1)[0].rstrip() if '"' not in raw else raw.rstrip()
        if line.endswith("&"):
            buf += line[:-1] + " "
            continue
        line = (buf + line).strip()
        buf = ""
        if not line:
            continue
        m = re.match(r"^include\s+(\S+)\s*$", line)
        if m:
            name = m.group(1).strip("\"'")
            if "$" in name:
                raise CalError(f"the include file {name} is named through a variable, which the "
                               "tool cannot follow: give its name literally")
            path = (base / name)
            yield from _logical_lines(path.read_text(), path.parent)
            continue
        yield line


def definitions(text, base=Path(".")):
    """The input up to its first run, without commands that write files or
    define fixes and computes.  A fix bond/kinetic command becomes a print of
    itself, so that LAMMPS substitutes its variables"""
    lines = []
    for line in _logical_lines(text, base):
        if STOP.match(line):
            break
        if re.match(r"^fix\s+\S+\s+\S+\s+bond/kinetic\b", line):
            if '"""' in line:
                raise CalError("a fix bond/kinetic line with triple quotes cannot be read")
            # the space keeps a closing quote of the line apart from the triple quote
            lines.append(f'print """BKFIX {line} """')
            continue
        if DROP.match(line):
            continue
        lines.append(line)
    return "\n".join(lines) + "\n"


def run_lmp(lmp, inp_dir, text, variables, work):
    """Run LAMMPS on text in inp_dir (for its data files), logging to work"""
    work = Path(work)
    (work / "in.cal").write_text(text)
    cmd = [lmp, "-in", str(work / "in.cal"), "-log", str(work / "log.cal"), "-screen", "none",
           "-echo", "log"]
    for k, v in variables:
        cmd += ["-var", k, v]
    r = subprocess.run(cmd, cwd=inp_dir, capture_output=True, text=True)
    log = (work / "log.cal").read_text() if (work / "log.cal").exists() else ""
    if r.returncode != 0:
        tail = "\n".join(log.splitlines()[-15:]) or r.stderr[-1500:]
        raise CalError(f"LAMMPS stopped on the input's definitions:\n{tail}")
    return log


def model_from_log(log):
    """units, the 1-2 lj weight, the box lengths and the fix line from a log
    that echoes its commands"""
    units, w12, box, fixline = "lj", 0.0, None, None
    fixline_printed = False
    for line in log.splitlines():
        s = line.strip()
        if s.startswith("units "):
            units = s.split()[1]
        elif s.startswith("special_bonds "):
            w12 = special_w12(s.split()[1:], w12)
        elif s.startswith("BKBOX "):
            box = [float(x) for x in s.split()[1:4]]
        elif s.startswith("BKFIX "):
            fixline = s[6:].strip()
            fixline_printed = True
        elif re.match(r"fix\s+\S+\s+\S+\s+bond/kinetic\s", s) and not fixline_printed:
            # LAMMPS echoes a command, then again after substituting its
            # variables: the last one is the substituted command
            fixline = s
    return units, w12, box, fixline


def special_w12(args, w12):
    """the special_bonds lj 1-2 weight after a special_bonds command"""
    presets = {"fene": 0.0, "charmm": 0.0, "amber": 0.0, "dreiding": 0.0}
    i = 0
    while i < len(args):
        a = args[i]
        if a in presets:
            w12 = presets[a]
            i += 1
        elif a in ("lj", "lj/coul"):
            w12 = float(args[i + 1])
            i += 4
        elif a == "coul":
            i += 4
        elif a in ("angle", "dihedral", "one/five"):
            i += 2
        else:
            i += 1
    return w12


def read_table(path, key):
    """r and energy of the section key of a pair_write or bond_write file"""
    rs, es, on = [], [], False
    for line in Path(path).read_text().splitlines():
        s = line.strip()
        if s == key:
            on = True
            continue
        if not on or not s or s.startswith("N "):
            continue
        p = s.split()
        if s.startswith("#") or len(p) < 4:
            if rs:
                break    # the next section
            continue
        rs.append(float(p[1]))
        es.append(float(p[2]))
    return rs, es


# --------------------------------------------------------- the integrals

def shell_integral(rs, ws):
    """int 4 pi r^2 w(r) dr over the table, by the trapezoid rule"""
    tot = 0.0
    for k in range(1, len(rs)):
        a = 4 * math.pi * rs[k - 1] ** 2 * ws[k - 1]
        b = 4 * math.pi * rs[k] ** 2 * ws[k]
        tot += 0.5 * (a + b) * (rs[k] - rs[k - 1])
    return tot


def boltz(e, kT):
    x = -e / kT
    return math.exp(x) if x > -700 else 0.0


class Model:
    """the tabulated bond and pair energies of one formation"""

    def __init__(self, bond_r, bond_e, pair_r, pair_e, kT, w12, box, d=None):
        self.kT, self.w12, self.box = kT, w12, box
        self.bond_r, self.bond_e = bond_r, bond_e
        # the pair cutoff: the last nonzero value of the table, and the step
        # d there, unless a finer table at the cutoff gave it
        nz = [k for k, e in enumerate(pair_e) if e != 0.0]
        self.rc = pair_r[nz[-1]] if nz else 0.0
        self.d = (pair_e[nz[-1]] if nz else 0.0) if d is None else d
        # a shifted style leaves the slope times the fine grid spacing, which
        # changes the factor by less than 1e-6: no step
        if abs(self.d) < 1e-6 * kT:
            self.d = 0.0
        self.pair_r, self.pair_e = pair_r, pair_e

    def u_s(self, r_index):
        """the sampled pair energy at the k-th pair table point"""
        e = self.pair_e[r_index]
        return e - self.d if self.pair_r[r_index] <= self.rc and e != 0.0 else 0.0

    def pair_sampled(self, r):
        """the sampled pair energy at r, interpolated in the pair table"""
        pr = self.pair_r
        if r <= pr[0]:
            return float("inf")
        if r > self.rc:
            return 0.0
        k = min(int((r - pr[0]) / (pr[1] - pr[0])), len(pr) - 2)
        t = (r - pr[k]) / (pr[k + 1] - pr[k])
        return (1 - t) * self.u_s(k) + t * self.u_s(k + 1)

    def v_b(self):
        """the configurational volume of the bound state, with the step factor"""
        ws = []
        for r, eb in zip(self.bond_r, self.bond_e):
            up = self.pair_sampled(r)
            ws.append(0.0 if math.isinf(up) and self.w12 != 0.0 else
                      boltz(eb + (self.w12 * up if not math.isinf(up) else 0.0), self.kT))
        tail = ws[-1] / max(ws) if max(ws) > 0 else 0.0
        return math.exp(-(self.w12 - 1.0) * self.d / self.kT) * shell_integral(self.bond_r, ws), tail

    def v_shell(self, r1, r2):
        """int over the shell of exp(-u_s/kT): the volume of the reaction support"""
        n = 4001
        rs = [r1 + (r2 - r1) * k / (n - 1) for k in range(n)]
        ws = [boltz(self.pair_sampled(r), self.kT) if r > 0 else 0.0 for r in rs]
        return shell_integral(rs, ws)

    def v_u(self):
        """int over the box of exp(-u_s/kT): the unbound volume of one pair,
        None when the pair cutoff exceeds half the box, where the pair would
        see its own periodic images"""
        if self.rc > 0.5 * min(self.box):
            return None
        inside = [k for k, r in enumerate(self.pair_r) if r <= self.rc]
        rs = [self.pair_r[k] for k in inside]
        ws = [boltz(self.u_s(k), self.kT) for k in inside]
        vin = shell_integral(rs, ws) if len(rs) > 1 else 0.0
        vol = self.box[0] * self.box[1] * self.box[2]
        return vin + vol - 4.0 / 3.0 * math.pi * (rs[-1] ** 3 if rs else 0.0)


def tabulate(args):
    inp = Path(args.input).resolve()
    text = definitions(inp.read_text(), inp.parent)
    with tempfile.TemporaryDirectory() as work:
        log = run_lmp(args.lmp, inp.parent, text + 'print "BKBOX $(lx) $(ly) $(lz)"\n',
                      args.var, work)
        units, w12, box, fixline = model_from_log(log)
        if fixline is None:
            raise CalError(f"no fix bond/kinetic command before the first run of {inp}")
        fix = parse_fix(fixline)
        if fix["T"] is None:
            raise CalError("the relation needs temp target, which the fix does not give")
        if units not in UNITS:
            raise CalError(f"units {units} are not known to the tool")
        route = "direct" if fix["mode"] == "direct" else "volume"
        why = route_reasons(fix, route)
        if why:
            raise CalError("the volume route does not apply: the formation energy does not "
                           "depend on the pair distance alone here (" + ", ".join(why) + ").  "
                           "Use the shift route on a run of this model")
        ron = on_rule(fix, args.btype)
        b, it, jt = ron["btype"], ron["itype"], ron["jtype"]
        rmax = 0.5 * min(box)
        bmax = rmax
        styles = [l.split()[1] for l in log.splitlines() if l.strip().startswith("bond_style ")]
        coeffs = [l.split() for l in log.splitlines()
                  if l.strip().startswith("bond_coeff ") and l.split()[1] in (str(b), "*")]
        if styles and styles[-1].startswith("fene") and coeffs:
            # FENE diverges at R0, and single() caps its logarithm above
            # sqrt(0.9) R0: the weight beyond is below exp(-1.15 K R0^2 / kT)
            bmax = min(rmax, math.sqrt(0.9) * float(coeffs[-1][3]) * (1 - 1e-9))
        n = args.points
        # the pair to its own cutoff, which can exceed half the box: a coarse
        # table out to 20 half boxes brackets it first
        coarse = Path(work) / "coarse.txt"
        run_lmp(args.lmp, inp.parent, text + f"pair_write {it} {jt} 20001 r {rmax * 1e-4:.10g} "
                f"{20 * rmax:.10g} {coarse} COARSE\n", args.var, work)
        cr, ce = read_table(coarse, "COARSE")
        cnz = [k for k, e in enumerate(ce) if e != 0.0]
        if cnz and cnz[-1] == len(cr) - 1:
            raise CalError(f"the pair energy of types {it} {jt} is not zero at {cr[-1]:.6g}, 20 "
                           "times half the box: the tool needs a pair style with a cutoff")
        pmax = max(rmax, cr[cnz[-1] + 1]) if cnz else rmax
        tbl = Path(work) / "tables.txt"
        extra = (f"bond_write {b} {n} {bmax * 1e-4:.10g} {bmax:.10g} {tbl} BOND {it} {jt}\n"
                 f"pair_write {it} {jt} {n} r {rmax * 1e-4:.10g} {pmax:.10g} {tbl} PAIR\n")
        log2 = run_lmp(args.lmp, inp.parent, text + extra, args.var, work)
        br, be = read_table(tbl, "BOND")
        pr, pe = read_table(tbl, "PAIR")
        # the step at the cutoff, from a table 1e4 times finer across the
        # last grid interval, so that a shifted style reads d = 0
        d = None
        nz = [k for k, e in enumerate(pe) if e != 0.0]
        if nz and nz[-1] + 1 < len(pr):
            lo, hi = pr[nz[-1]], pr[nz[-1] + 1]
            zoom = Path(work) / "zoom.txt"
            run_lmp(args.lmp, inp.parent, text + f"pair_write {it} {jt} 10001 r {lo:.15g} "
                    f"{hi:.15g} {zoom} ZOOM\n", args.var, work)
            zr, ze = read_table(zoom, "ZOOM")
            d = [e for e in ze if e != 0.0][-1]
    return fix, ron, units, w12, box, Model(br, be, pr, pe, UNITS[units][0] * fix["T"], w12,
                                            box, d), log2


# ---------------------------------------------------------------- volume

def c0_of(args, units):
    if args.c0 is not None:
        return args.c0, "given"
    if UNITS[units][1] is not None:
        return UNITS[units][1], "1 M"
    if args.sigma_nm is not None:
        return AVOGADRO * 1e3 * (args.sigma_nm * 1e-9) ** 3, f"1 M with sigma = {args.sigma_nm} nm"
    return None, "lj units: give --sigma-nm or --c0 for a standard concentration"


def cmd_volume(args):
    fix, ron, units, w12, box, m, _ = tabulate(args)
    route = "direct" if fix["mode"] == "direct" else "volume"
    kT = m.kT
    s = 2 if ron["itype"] == ron["jtype"] else 1
    vb, tail = m.v_b()
    vu = m.v_u()
    print(f"model: units {units}, T {fix['T']}, kT {kT:.6g}, bond type {ron['btype']} between "
          f"atom types {ron['itype']} and {ron['jtype']} (s = {s}), special_bonds lj 1-2 "
          f"weight {w12}")
    if m.d != 0.0:
        print(f"pair energy at its cutoff {m.rc:.6g}: d = {m.d:.6g}.  The dynamics samples the "
              f"energy shifted by d, the fix books the unshifted one: factor "
              f"exp(-(w12 - 1) d / kT) = {math.exp(-(w12 - 1) * m.d / kT):.6g} in v_b "
              f"(pair_modify shift yes removes it)")
    print(f"v_b = {vb:.8g} (length^3), the configurational volume of the bound state")
    if tail > 1e-10:
        print(f"WARNING: the bound weight at r = {m.bond_r[-1]:.6g} is {tail:.2e} of its "
              f"maximum, so v_b depends on where the integral stops")
    if route == "direct":
        r1, r2 = ron["gate"] if ron["gate"] else (0.0, ron["rc"])
        vsh = m.v_shell(r1, r2)
        off = [r for r in fix["rules"] if r["kind"] == "off" and r["btype"] == ron["btype"]]
        print(f"mode direct: v_shell = {vsh:.8g} over [{r1}, {r2}].  Reaction-limited "
              f"approximation, for a pair whose unbound distribution stays at equilibrium "
              f"(diffusion fast against k_on): K_c = (k_on / k_off) v_shell / s")
        kon = args.kon if args.kon is not None else ron["rate"]
        koff = args.koff if args.koff is not None else (off[0]["rate"] if off else None)
        if kon is not None and koff is not None:
            print(f"k_on {kon:.6g}, k_off {koff:.6g}: K_c = {kon / koff * vsh / s:.8g} (length^3)")
        return 0
    g = fix["gb"].get(ron["btype"], fix["g0"])
    if g is not None:
        kc = math.exp(-g / kT) * vb / s
        if vu is None:
            print(f"at g = {g}: K_c = {kc:.8g} (length^3).  NOT GIVEN: the bound fraction of "
                  f"one such pair alone in this box, since the pair cutoff {m.rc:.6g} exceeds "
                  f"half the box {0.5 * min(box):.6g} and the pair would see its own images")
        else:
            rr = math.exp(-g / kT) * vb / vu
            print(f"at g = {g}: K_c = {kc:.8g} (length^3).  One such pair alone in this box "
                  f"(V_u = {vu:.8g}): bound fraction {rr / (1 + rr):.6f}")
    c0, how = c0_of(args, units)
    if c0 is None:
        print(how)
    else:
        print(f"c0 = {c0:.10g} per length^3 ({how})")
    target = None
    if args.Kc is not None:
        target = args.Kc
    elif args.K0 is not None or args.dG0 is not None:
        if c0 is None:
            raise CalError("a K0 or Delta G0 needs a standard concentration: " + how)
        k0 = args.K0 if args.K0 is not None else math.exp(-args.dG0 / kT)
        target = k0 / c0
    if target is not None:
        gnew = -kT * math.log(target * s / vb)
        print(f"target K_c = {target:.8g} (length^3): g_b = {gnew:.8g} (energy units)")
        if c0 is not None:
            print(f"  = Delta G0 + kT ln(c0 v_b / s), Delta G0 = {-kT * math.log(target * c0):.8g}")
    return 0


# ----------------------------------------------------------------- shift

def read_series(path, column):
    """the values of column from the thermo blocks of a log or a fix ave/time
    file.  A row counts only when it has the header's number of fields and
    an integer step first, so that a warning or an error printed inside a
    thermo block is neither a sample nor the end of the block"""
    vals, idx, nfield = [], None, 0
    for line in Path(path).read_text().splitlines():
        p = line.split()
        if not p:
            continue
        if p[0] == "#" and column in p:
            idx, nfield = p.index(column) - 1, len(p) - 1
            continue
        if p[0] == "Step" and column in p:
            idx, nfield = p.index(column), len(p)
            continue
        if p[0] == "Loop":
            idx = None    # the end of a thermo block
            continue
        if idx is None or len(p) != nfield or not re.fullmatch(r"\d+", p[0]):
            continue
        try:
            vals.append(float(p[idx]))
        except ValueError:
            continue
    if not vals:
        raise CalError(f"no column {column} in {path}")
    return vals


def reweight(ns, dg, kT):
    """mean bond count and Kish effective sample size at g0 + dg"""
    a = [-dg * n / kT for n in ns]
    amax = max(a)
    w = [math.exp(x - amax) for x in a]
    sw = sum(w)
    mean = sum(wi * n for wi, n in zip(w, ns)) / sw
    ess = sw * sw / sum(wi * wi for wi in w)
    return mean, ess


def cmd_shift(args):
    log = Path(args.log).read_text()
    _, _, _, fixline = model_from_log(log)
    if fixline is None:
        raise CalError(f"no fix bond/kinetic command echoed in {args.log}")
    fix = parse_fix(fixline)
    if fix["mode"] != "equilibrium":
        raise CalError("the shift route needs mode equilibrium, where g_b is defined")
    units = "lj"
    for line in log.splitlines():
        if line.strip().startswith("units "):
            units = line.split()[1]
    kT = UNITS[units][0] * fix["T"]
    b = args.btype or on_rule(fix)["btype"]
    g0 = fix["gb"].get(b, fix["g0"])
    col = args.column or f"f_{fix['id']}[{bond_index(fix, b)}]"
    srcs = args.series or [args.log]
    ns = []
    for src in srcs:
        try:
            one = read_series(src, col)
        except CalError:
            raise CalError(f"no column {col} in {src}: output the bonds of type {b}, the vector "
                           f"element {col} (10 + Nslot + 4 Nrule + b with Nslot = Nrule = "
                           f"{nrule(fix)}), with thermo_style or fix ave/time")
        ns += one[int(len(one) * args.discard):]
    src = ", ".join(srcs)
    nmin, nmax_s = min(ns), max(ns)
    mean0, _ = reweight(ns, 0.0, kT)
    print(f"series {col} from {src}: {len(ns)} samples after the first {args.discard:.0%} of each, "
          f"bond count {nmin:g} to {nmax_s:g}, mean {mean0:.6g} at g = {g0}")
    if args.g is not None:
        mean, ess = reweight(ns, args.g - g0, kT)
        print(f"at g = {args.g}: mean bond count {mean:.6g} (effective samples {ess:.0f})")
        return warn_ess(ess, len(ns))
    if args.target_fraction is not None:
        if args.nmax is None:
            raise CalError("a target fraction needs --nmax, the largest possible bond count")
        target = args.target_fraction * args.nmax
    else:
        target = args.target_mean
    if not (nmin < target < nmax_s):
        print(f"WARNING: the target mean {target:.6g} lies outside the sampled bond counts "
              f"{nmin:g} to {nmax_s:g}, so reweighting cannot reach it.  Run at a g closer to it")
        return 1
    lo, hi = -50.0 * kT, 50.0 * kT
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        mean, _ = reweight(ns, mid, kT)
        if mean > target:
            lo = mid
        else:
            hi = mid
    dg = 0.5 * (lo + hi)
    mean, ess = reweight(ns, dg, kT)
    print(f"target mean bond count {target:.6g}: g = {g0 + dg:.8g} (g0 {g0}, shift {dg:+.6g}), "
          f"effective samples {ess:.0f}")
    return warn_ess(ess, len(ns))


def warn_ess(ess, n):
    if ess < 0.1 * n or ess < 100:
        print(f"WARNING: only {ess:.0f} effective samples of {n}: the reweighted value rests on "
              f"the tail of the sampled histogram.  Run at a g closer to the target")
        return 1
    return 0


# ------------------------------------------------------------------ main

def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="route", required=True)
    v = sub.add_parser("volume", help="g_b from the potentials of the input")
    v.add_argument("input")
    v.add_argument("--lmp", default=os.environ.get("LMP_BINARY", "lmp"))
    v.add_argument("--var", nargs=2, action="append", default=[], metavar=("NAME", "VALUE"))
    v.add_argument("--btype", type=int)
    v.add_argument("--points", type=int, default=20001)
    t = v.add_mutually_exclusive_group()
    t.add_argument("--K0", type=float, help="standard equilibrium constant, dimensionless")
    t.add_argument("--dG0", type=float, help="standard binding free energy, energy units")
    t.add_argument("--Kc", type=float, help="equilibrium constant in length^3")
    v.add_argument("--c0", type=float, help="standard concentration per length^3")
    v.add_argument("--sigma-nm", type=float, help="the lj length unit in nm")
    v.add_argument("--kon", type=float)
    v.add_argument("--koff", type=float)
    s = sub.add_parser("shift", help="g_b by reweighting a run of the model")
    s.add_argument("log")
    s.add_argument("--series", nargs="+",
                   help="fix ave/time files or logs of runs of the same input (seeds)")
    s.add_argument("--column")
    s.add_argument("--btype", type=int)
    s.add_argument("--discard", type=float, default=0.05)
    t = s.add_mutually_exclusive_group(required=True)
    t.add_argument("--target-mean", type=float)
    t.add_argument("--target-fraction", type=float)
    t.add_argument("--g", type=float, help="predict the mean bond count at this g")
    s.add_argument("--nmax", type=float)
    args = ap.parse_args(argv)
    try:
        return cmd_volume(args) if args.route == "volume" else cmd_shift(args)
    except CalError as e:
        print(f"calibrate_gb: {e}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
