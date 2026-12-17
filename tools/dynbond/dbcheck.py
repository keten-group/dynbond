#!/usr/bin/env python3
"""Detailed-balance diagnostic for fix bond/kinetic.

Reads accepted event rates that the engine exported (``eqdump``) and checks,
for every reciprocal edge it can see,

    R_xy = log h_xy - log h_yx - (log pi_y - log pi_x)

with the target log-weight difference taken from the dPhi column that the
engine wrote, log pi_y - log pi_x = -dPhi_xy / kT.  A zero residual means
the two accepted event rates are consistent with the stated target on that
edge.

This tool deliberately does NOT reimplement eligibility.  It consumes what
the engine enumerated, so it cannot disagree with production about which
moves exist; it can only disagree about whether their rates are balanced.

What it can and cannot establish
--------------------------------
It verifies the edges present in the input.  For a small fixture whose
every state is visited, that is exhaustive *for that fixture*.  For a large
run it is a check at the sampled configurations, nothing more.  Neither is
a proof that an arbitrary rate expression is consistent over its whole
domain, and a balanced event count is not an equilibrium certificate.  The
tool never reports one.

Against a production export of ``mode equilibrium`` the residual is an
identity: the engine writes the same dPhi it used to build log h.  The
residual then verifies the construction (the min(0,.) identity, the
symmetric attempt scale, the antisymmetry of dPhi), not the correctness of
dU.  That is checked separately, against an independent potential energy.

Verdict categories, kept separate all the way to the final line
---------------------------------------------------------------
    balanced          reciprocal edge, residual within tolerance
    IMBALANCED        reciprocal edge, residual outside tolerance
    NO-REVERSE        the reverse state was visited but admits no reverse
    NUMERICAL-DOMAIN  an event rate below DBL_MIN: outside the numerical domain
                      of the engine, which refuses it in mode equilibrium.
                      This is a precision restriction, not a claim that the
                      rate is zero, and it is reported whether or not the
                      reverse state was ever visited
    both-excluded     a candidate edge admitted in neither direction at a
                      visited state: detailed balance there reads 0 = 0
    not-observed      a forward move whose destination state this trajectory
                      never visited, so its reverse could not be checked.
                      That is INCOMPLETE COVERAGE, not an absent move
    MULTIPLICITY      the same transition x -> y enumerated more than once
                      from one state: the event rates would add

Exit status: 0 when every checked edge balances and the coverage is
complete (or the export admits no move at all, which is said explicitly);
2 when nothing failed but some forward move was never checked against a
reverse; 1 when anything failed.

Probabilities and currents
--------------------------
Target probabilities are integrated from the dPhi column along a spanning
tree and NORMALIZED within each connected component of the observed
transition graph.  When the export has several components their relative
weights are unknown, so the numbers are conditional on the component and
are labelled as such; no global normalization is invented.  The
probability current on an edge is then J_xy = pi_x h_xy - pi_y h_yx with
those normalized probabilities, so for the three-state fixture with rates
10 and 1 and uniform target it is (1/3)(10 - 1) = 3.

Input formats
-------------
``.eqd`` version 1, untyped edges and the on and off families:

    S <block> <step> <kT> <state>     state = "a-b,c-d" or "-"
    H <block> on|off <id1> <id2> <logk> <dU> <dPhi> <log_h>

``.eqd`` version 2, typed edges and five event families:

    S <block> <step> <kT> <state>     state = "a-b:t,c-d:t" or "-"
    H <block> <kind> <id1> <id2> <id3> <id4> <bt_from> <bt_to> <logk> <dU> <dPhi> <log_h>

    on    adds id1-id2 of type bt_to
    off   removes id1-id2 (type bt_from)
    conv  retypes id1-id2 from bt_from to bt_to
    exch  removes id1-id2, adds id1-id3 (id1 keeper, id2 departing, id3 attacker),
          and the attacker keeps any other bonds it has
    swap2 removes id1-id2 and id3-id4, adds id1-id3 and id2-id4.  id1-id2 has
          type bt_from and id1-id3 takes bt_to.  id3-id4 has the type the
          source state gives it, and id2-id4 takes the other of the two
          removed types: a swap between two bond types keeps the count of
          each, and on one type every edge has that type

The destination graph of every row is derived from the row, so two rows
of one block that reach the same destination are the same transition
enumerated twice (MULTIPLICITY).  Two coloured graphs that differ only in
an edge type are two states.  The version is read from the header line;
a file without one is version 1.

``.graph``, a hand-written transition graph, for counterexamples that no
production mode is meant to produce:

    K <kT>
    E <from> <to> <log_h> <dPhi>

Usage:  python dbcheck.py FILE [--tol 1e-9] [--quiet]
"""
import argparse
import math
import sys

(BALANCED, IMBALANCED, NO_REVERSE, EXCLUDED, UNOBSERVED, NUMERICAL,
 MULTIPLICITY) = range(7)
LABEL = {BALANCED: "balanced",
         IMBALANCED: "IMBALANCED",
         NO_REVERSE: "NO-REVERSE",
         EXCLUDED: "both-excluded",
         UNOBSERVED: "not-observed",
         NUMERICAL: "NUMERICAL-DOMAIN",
         MULTIPLICITY: "MULTIPLICITY"}
FAILING = (IMBALANCED, NO_REVERSE, NUMERICAL, MULTIPLICITY)

# The numerical domain of the engine for a required event rate in mode
# equilibrium: a NORMAL positive double.  sys.float_info.min is DBL_MIN,
# the smallest normal double, which is exactly the threshold the engine
# applies; subnormal values below it are representable but are refused by
# the engine as a precision restriction.  This threshold mirrors that
# policy.  It is not a claim that exp(log_h) evaluates to zero.
LOG_TINY = math.log(sys.float_info.min)

EXIT_OK, EXIT_FAIL, EXIT_INCOMPLETE = 0, 1, 2


# --------------------------------------------------------------- reading

def _sset(key):
    return frozenset() if key == "-" else frozenset(key.split(","))


def _skey(s):
    return "-" if not s else ",".join(sorted(s))


class Move:
    """One enumerated move out of a state: destination, event rate, dPhi,
    and a label for printing."""
    __slots__ = ("dest", "logh", "dphi", "label", "kind")

    def __init__(self, dest, logh, dphi, label, kind):
        self.dest, self.logh, self.dphi, self.label, self.kind = (
            dest, logh, dphi, label, kind)


def _edges_v2(key):
    """'a-b:t,c-d:t' -> {(edge, type)}"""
    if key == "-":
        return frozenset()
    out = set()
    for tok in key.split(","):
        e, t = tok.rsplit(":", 1)
        out.add((e, int(t)))
    return frozenset(out)


def _key_v2(edges):
    return "-" if not edges else ",".join(sorted(f"{e}:{t}" for e, t in edges))


def _dest_v2(src, kind, ids, bf, bt):
    """destination graph of one version-2 row, or None with a reason"""
    a, b, c3, d = ids
    e = lambda p, q: f"{min(p, q)}-{max(p, q)}"
    es = set(src)
    if kind == "on":
        if any(ed == e(a, b) for ed, _ in es):
            return None, "on: pair already bonded"
        es.add((e(a, b), bt))
    elif kind == "off":
        if (e(a, b), bf) not in es:
            return None, "off: edge not present with that type"
        es.discard((e(a, b), bf))
    elif kind == "conv":
        if (e(a, b), bf) not in es:
            return None, "conv: edge not present with the source type"
        es.discard((e(a, b), bf))
        es.add((e(a, b), bt))
    elif kind == "exch":
        if (e(a, b), bf) not in es:
            return None, "exch: removed edge not present"
        if any(ed == e(a, c3) for ed, _ in es):
            return None, "exch: product pair already bonded"
        # the attacker may carry other bonds (exch maxbond): the move
        # removes a-b and adds a-c3 and nothing else.
        # Whether the attacker was admitted is the engine's question
        es.discard((e(a, b), bf))
        es.add((e(a, c3), bt))
    elif kind == "swap2":
        b34 = [t for ed, t in es if ed == e(c3, d)]
        if (e(a, b), bf) not in es or not b34:
            return None, "swap2: a removed edge is not present"
        b34 = b34[0]
        if bt not in (bf, b34):
            return None, "swap2: a made edge takes a type neither removed edge had"
        if len({a, b, c3, d}) != 4:
            return None, "swap2: participants not distinct"
        if any(ed in (e(a, c3), e(b, d)) for ed, _ in es):
            return None, "swap2: a product pair is already bonded"
        es.discard((e(a, b), bf))
        es.discard((e(c3, d), b34))
        es.add((e(a, c3), bt))
        es.add((e(b, d), bf + b34 - bt))
    else:
        return None, f"unknown kind {kind}"
    return frozenset(es), ""


def read_eqd(path):
    """-> kT, {state: {dest: Move}}, conflicts

    Repeated visits to one state must agree: coordinates are frozen for a
    window, so the same state carries the same event rates.  A disagreement is
    reported, never averaged away.  Moves are keyed by destination; a
    second move to the same destination inside ONE enumeration block is a
    multiplicity error, because the two event rates would add."""
    states, kT, cur, conflicts = {}, None, None, []
    block_dests = set()    # destinations enumerated in the current block
    version = 1
    for ln, raw in enumerate(open(path), 1):
        f = raw.split()
        if not f:
            continue
        if f[0].startswith("#"):
            if "eqdump version" in raw:
                version = int(raw.split("version")[1].split()[0])
            continue
        if f[0] == "S":
            kt = float(f[3])
            if kT is None:
                kT = kt
            elif abs(kt - kT) > 1e-12 * max(1.0, abs(kT)):
                sys.exit(f"{path}:{ln}: kT changes ({kT} -> {kt}); this tool "
                         "assumes one constant temperature")
            cur = f[4]
            states.setdefault(cur, {})
            block_dests = set()
        elif f[0] == "H":
            if cur is None:
                sys.exit(f"{path}:{ln}: H line before any S line")
            if version == 1:
                chan, a, b = f[2], int(f[3]), int(f[4])
                dPhi, logh = float(f[7]), float(f[8])
                edge = f"{min(a, b)}-{max(a, b)}"
                src = _sset(cur)
                dst = (src | {edge}) if chan == "on" else (src - {edge})
                dk = _skey(dst)
                label = edge
            else:
                chan = f[2]
                ids = tuple(int(v) for v in f[3:7])
                bf, bt = int(f[7]), int(f[8])
                dPhi, logh = float(f[11]), float(f[12])
                dst, why = _dest_v2(_edges_v2(cur), chan, ids, bf, bt)
                if dst is None:
                    sys.exit(f"{path}:{ln}: row is not a valid move from state "
                             f"{cur}: {why}")
                dk = _key_v2(dst)
                label = chan + ":" + "-".join(str(v) for v in ids if v)
            mv = Move(dk, logh, dPhi, label, chan)
            old = states[cur].get(dk)
            if dk in block_dests:
                conflicts.append(("MULTIPLICITY", cur, dk, old.logh, logh))
            elif old is not None and (
                    abs(old.logh - logh) > 1e-12 * max(1.0, abs(logh))
                    or abs(old.dphi - dPhi) > 1e-12 * max(1.0, abs(dPhi))):
                conflicts.append(("CONFLICT", cur, dk, (old.logh, old.dphi),
                                  (logh, dPhi)))
            block_dests.add(dk)
            states[cur][dk] = mv
    if kT is None:
        sys.exit(f"{path}: no S line, so no temperature")
    return kT, states, conflicts


def read_graph(path):
    """A synthetic transition graph.  States are the names on the E lines;
    a move is keyed by its destination."""
    states, kT, conflicts = {}, None, []
    for ln, raw in enumerate(open(path), 1):
        f = raw.split()
        if not f or f[0].startswith("#"):
            continue
        if f[0] == "K":
            kT = float(f[1])
        elif f[0] == "E":
            if kT is None:
                sys.exit(f"{path}:{ln}: E line before the K line")
            a, b = f[1], f[2]
            states.setdefault(a, {})
            states.setdefault(b, {})
            mv = Move(b, float(f[3]), float(f[4]), f"{a}~{b}", "E")
            if b in states[a]:
                conflicts.append(("MULTIPLICITY", a, b, states[a][b].logh, mv.logh))
            states[a][b] = mv
    if kT is None:
        sys.exit(f"{path}: no K line")
    return kT, states, conflicts


# --------------------------------------------------------------- checking

def reverse_of(states, x, y):
    return states.get(y, {}).get(x)


def check_edges(kT, states, tol, infer_excluded=True):
    """One row per forward move.  Reciprocal pairs are reported once, from
    the first direction met.  A numerical-domain failure is reported for
    the forward event rate by itself, before any reverse is looked for, so it
    does not depend on the destination having been visited."""
    rows, seen = [], set()
    for x, out in states.items():
        for y, mv in out.items():
            if (x, y) in seen:
                continue
            seen.add((x, y))
            delta = -mv.dphi / kT
            if mv.logh < LOG_TINY:
                rows.append([NUMERICAL, x, y, mv.label, mv.logh, None, delta, None,
                             "forward hazard below DBL_MIN"])
                seen.add((y, x))
                continue
            rev = reverse_of(states, x, y)
            if rev is None:
                kind = NO_REVERSE if y in states else UNOBSERVED
                rows.append([kind, x, y, mv.label, mv.logh, None, delta, None, ""])
                continue
            seen.add((y, x))
            if rev.logh < LOG_TINY:
                rows.append([NUMERICAL, x, y, mv.label, mv.logh, rev.logh, delta,
                             None, "reverse hazard below DBL_MIN"])
                continue
            R = mv.logh - rev.logh - delta
            kind = BALANCED if (math.isfinite(R) and abs(R) <= tol) else IMBALANCED
            note = ""
            if abs(mv.dphi + rev.dphi) > max(tol, tol * abs(mv.dphi)):
                kind, note = IMBALANCED, "dPhi not antisymmetric"
            rows.append([kind, x, y, mv.label, mv.logh, rev.logh, delta, R, note])

    # a candidate edge is any edge the export ever mentions.  Where a
    # visited state admits neither direction of one, both are excluded by
    # the declared support and detailed balance there reads 0 = 0.
    if not infer_excluded:
        return rows
    candidates = {mv.label for st in states.values() for mv in st.values()}
    for x in states:
        present = {mv.label for mv in states[x].values()}
        for e in sorted(candidates - present):
            rows.append([EXCLUDED, x, "(no move)", e, float("nan"), None,
                         float("nan"), None, ""])
    return rows


def components_and_logweights(kT, states):
    """log pi integrated from the dPhi column along a spanning tree of each
    connected component of the observed transition graph, then checked
    against every remaining edge.  An inconsistency means dPhi is not a
    state function, so no Boltzmann target exists for it.

    Returns (component index per state, log-weights, inconsistencies)."""
    if not states:
        return {}, {}, []
    link = {x: [] for x in states}
    for x, out in states.items():
        for y, mv in out.items():
            if y not in states:
                continue
            link[x].append((y, -mv.dphi / kT))
            link[y].append((x, +mv.dphi / kT))

    comp, logw, incons = {}, {}, []
    ncomp = 0
    for root in sorted(states):
        if root in logw:
            continue
        logw[root] = 0.0
        comp[root] = ncomp
        stack = [root]
        while stack:
            x = stack.pop()
            for y, drop in link[x]:
                cand = logw[x] + drop
                if y not in logw:
                    logw[y] = cand
                    comp[y] = ncomp
                    stack.append(y)
                elif abs(logw[y] - cand) > max(1e-9, 1e-9 * abs(cand)):
                    incons.append((x, y, logw[y], cand))
        ncomp += 1
    return comp, logw, incons


def normalized_probabilities(comp, logw):
    """Probabilities normalized WITHIN each component.  Shifted by the
    maximum of the component before exponentiating, so a target spanning
    more than about 709 in log space cannot raise OverflowError."""
    prob = {}
    for c in sorted(set(comp.values())):
        members = [s for s in comp if comp[s] == c]
        top = max(logw[s] for s in members)
        z = sum(math.exp(logw[s] - top) for s in members)
        for s in members:
            prob[s] = math.exp(logw[s] - top) / z
    return prob


def currents(states, prob):
    """J_xy = pi_x h_xy - pi_y h_yx with the (component-)normalized
    probabilities.  Not scale free: this is the probability current."""
    out, seen = [], set()
    for x, o in states.items():
        for y, mv in o.items():
            if (x, y) in seen or x not in prob or y not in prob:
                continue
            seen.add((x, y))
            seen.add((y, x))
            rev = reverse_of(states, x, y)
            if rev is None:
                continue
            out.append((x, y, mv.label,
                        prob[x] * math.exp(mv.logh) - prob[y] * math.exp(rev.logh)))
    return out


def cycle_sums(states, tol):
    """Sum of log(h_forward / h_reverse) around each fundamental cycle of
    the undirected reciprocal graph.  A nonzero sum rules out detailed
    balance for that graph whatever the target is.  A zero sum does NOT
    establish agreement with the target of the user."""
    nodes = sorted(states)
    idx = {n: i for i, n in enumerate(nodes)}
    und, ratio = {}, {}
    for x, out in states.items():
        for y, mv in out.items():
            if y not in states:
                continue
            rev = reverse_of(states, x, y)
            if rev is None:
                continue
            a, b = sorted((x, y))
            key = (a, b)
            und[key] = (a, b)
            ratio[key] = (mv.logh - rev.logh) if x == a else (rev.logh - mv.logh)

    parent = list(range(len(nodes)))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    tree, extra = [], []
    for key in sorted(und):
        a, b = und[key]
        ra, rb = find(idx[a]), find(idx[b])
        if ra != rb:
            parent[ra] = rb
            tree.append(key)
        else:
            extra.append(key)

    adj = {n: [] for n in nodes}
    for key in tree:
        a, b = key
        adj[a].append((b, key, +1))
        adj[b].append((a, key, -1))

    def path(a, b):
        seen, stack = {a: []}, [a]
        while stack:
            u = stack.pop()
            if u == b:
                return seen[u]
            for v, key, sgn in adj[u]:
                if v not in seen:
                    seen[v] = seen[u] + [(key, sgn)]
                    stack.append(v)
        return None

    out = []
    for key in extra:
        a, b = key
        p = path(b, a)
        if p is None:
            continue
        total = ratio[key] + sum(s * ratio[k] for k, s in p)
        out.append(([key] + [k for k, _ in p], total, abs(total) <= tol))
    return out


# ------------------------------------------------------------------ main

def main(argv=None):
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("path")
    ap.add_argument("--tol", type=float, default=1e-9,
                    help="absolute tolerance on the log-space residual")
    ap.add_argument("--quiet", action="store_true")
    a = ap.parse_args(argv)

    is_graph = a.path.endswith(".graph")
    reader = read_graph if is_graph else read_eqd
    kT, states, conflicts = reader(a.path)
    # the both-excluded inference reads candidate edges off on/off moves and
    # is a version-1 notion; a typed export carries other families
    typed = (not is_graph) and any(":" in st for st in states)

    print(f"file            {a.path}")
    print(f"kT              {kT:.10g}")
    print(f"states seen     {len(states)}")
    nmult = sum(1 for c in conflicts if c[0] == "MULTIPLICITY")
    nconf = len(conflicts) - nmult
    if nconf:
        print(f"\n!! {nconf} state(s) gave different hazards on different "
              "visits; the frozen-coordinate assumption does not hold here")
        for c in [c for c in conflicts if c[0] != "MULTIPLICITY"][:5]:
            print(f"   {c[1:]}")
    if nmult:
        print(f"\n!! MULTIPLICITY: {nmult} transition(s) enumerated more than "
              "once from one state; their hazards would add")
        for c in [c for c in conflicts if c[0] == "MULTIPLICITY"][:5]:
            print(f"   {c[1]} -> {c[2]}  log_h {c[3]:.6g} and {c[4]:.6g}")

    rows = check_edges(kT, states, a.tol, infer_excluded=not (is_graph or typed))
    counts, worst = {k: 0 for k in LABEL}, 0.0
    for kind, x, y, edge, hf, hr, delta, R, note in rows:
        counts[kind] += 1
        if R is not None and math.isfinite(R):
            worst = max(worst, abs(R))
    counts[MULTIPLICITY] += nmult

    if not a.quiet:
        print("\nreciprocal edges")
        w = 16 if not typed else 22
        print(f"  {'from':<{w}}{'to':<{w}}{'move':<14}{'log h_fwd':>12}"
              f"{'log h_rev':>12}{'delta':>12}{'residual':>13}  verdict")
        for kind, x, y, edge, hf, hr, delta, R, note in sorted(
                rows, key=lambda r: (r[1], r[2], r[3])):
            f_ = f"{hf:12.6f}" if hf == hf else f"{'--':>12}"
            r_ = f"{hr:12.6f}" if hr is not None else f"{'--':>12}"
            d_ = f"{delta:12.6f}" if delta == delta else f"{'--':>12}"
            R_ = f"{R:13.3e}" if R is not None else f"{'--':>13}"
            tail = f"  {LABEL[kind]}" + (f" ({note})" if note else "")
            print(f"  {x:<{w}}{y:<{w}}{edge:<14}{f_}{r_}{d_}{R_}{tail}")

    comp, logw, incons = components_and_logweights(kT, states)
    if incons:
        print(f"\n!! the dPhi column is not a state function: {len(incons)} "
              "inconsistent path(s), so no Boltzmann target exists for it")
        for c in incons[:5]:
            print(f"   {c}")

    if logw and not incons:
        prob = normalized_probabilities(comp, logw)
        ncomp = len(set(comp.values()))
        if ncomp == 1:
            print("\ntarget probabilities from the dPhi column")
        else:
            print(f"\ntarget probabilities from the dPhi column, CONDITIONAL on "
                  f"each of {ncomp} disconnected components (their relative "
                  "weights are not determined by this export)")
        for s in sorted(prob, key=lambda k: (comp[k], -prob[k])):
            tag = f"  [component {comp[s]}]" if ncomp > 1 else ""
            print(f"  {s:<20}{prob[s]:12.8f}{tag}")
        js = [] if counts[NUMERICAL] else currents(states, prob)
        if counts[NUMERICAL]:
            print("\nprobability currents not evaluated: a hazard lies outside the "
                  "numerical domain, so the generator they would describe is not "
                  "the one the engine samples")
        if js:
            mx = max(abs(j) for *_, j in js)
            qual = "" if ncomp == 1 else " (per component)"
            print(f"\nlargest |probability current| pi_x h_xy - pi_y h_yx{qual}  "
                  f"{mx:.3e}   ({'zero to tolerance' if mx <= a.tol else 'NONZERO'})")

    cy = cycle_sums(states, a.tol)
    if cy:
        print(f"\ncycle check ({len(cy)} independent cycle(s))")
        for loop, total, ok in cy:
            names = " ".join(f"{k[0]}~{k[1]}" for k in loop)
            print(f"  sum log(h_fwd/h_rev) = {total:12.6f}   "
                  f"{'zero' if ok else 'NONZERO -> detailed balance ruled out'}"
                  f"   [{names}]")

    print("\nsummary")
    for k in (BALANCED, IMBALANCED, NO_REVERSE, NUMERICAL, MULTIPLICITY,
              EXCLUDED, UNOBSERVED):
        if counts[k]:
            print(f"  {LABEL[k]:<18}{counts[k]}")
    print(f"  worst |residual| {worst:.3e}   tolerance {a.tol:.1e}")

    bad = (sum(counts[k] for k in FAILING) + nconf + len(incons)
           + sum(0 if ok else 1 for _, _, ok in cy))
    checked = counts[BALANCED] + counts[IMBALANCED]
    nmoves = sum(len(o) for o in states.values())
    if bad:
        verdict, code = f"{bad} problem(s) found; see above", EXIT_FAIL
    elif nmoves == 0:
        # nothing was wrong because nothing was testable.  Saying that is
        # not the same as saying detailed balance was verified.
        verdict = ("no admitted move: this export enumerates no event at any "
                   "visited state, so there was nothing to test")
        code = EXIT_OK
    elif counts[UNOBSERVED]:
        verdict = (f"INCOMPLETE COVERAGE: detailed balance holds on the {checked} "
                   f"reciprocal edge(s) checked, but {counts[UNOBSERVED]} forward "
                   "move(s) lead to states this trajectory never visited, so their "
                   "reverses were not checked")
        code = EXIT_INCOMPLETE
    else:
        verdict = (f"detailed balance holds on all {checked} reciprocal edge(s) "
                   "checked, and every enumerated move had its reverse checked")
        code = EXIT_OK
    print("\nVERDICT: " + verdict)
    return code


if __name__ == "__main__":
    sys.exit(main())
