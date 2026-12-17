#!/usr/bin/env python3
"""Build the two-dimensional network used by the demonstrations in this folder.

Architecture:

    crosslink centre   atom type 1, large, three permanent arms
    strand tip         atom type 2, small, one permanent arm to its centre
    free tip           atom type 2, small, no permanent bond: the attacker

    permanent arm      bond type 3, never touched by the fix
    dynamic bond       bond type 1 (state 1) or 2 (state 2), tip to tip,
                       at most one per tip

Connectivity comes from the permanent arms, so the dynamic bonds are
monovalent: a tip carries at most one.  That is what keeps every process
running for the whole window.  In particular a free-attacker exchange
turns the attacker into a bonded tip and the departing tip into a free
one, so the number of free tips is conserved exactly and the exchange
never runs out of attackers.

Writes a LAMMPS data file with no dynamic bonds; the shared pre-run of
`four_processes_2d.py` creates them.
"""
import numpy as np

NARM = 3
ARM = 1.00


def build(ncell=12, spacing=3.2, nfree_per_cell=1.0, seed=20260911, jitter=0.30):
    """Return (box, types, xy, bonds) for a 2D crosslink network.

    ncell x ncell crosslink centres on a jittered square lattice, each with
    NARM arms at a random orientation, plus nfree_per_cell free tips per
    cell placed in the gaps.
    """
    rng = np.random.default_rng(seed)
    box = ncell * spacing
    types, xy, bonds = [], [], []

    def add(t, p):
        types.append(t)
        xy.append(np.asarray(p, dtype=float))  # unwrapped: a star stays whole
        return len(types)                      # 1-based id

    def nearest(p, pts):
        if len(pts) == 0:
            return 1e9
        d = np.asarray(pts) - p
        d -= box * np.round(d / box)
        return float(np.min(np.hypot(d[:, 0], d[:, 1])))

    placed = []                                # every position so far, wrapped
    for i in range(ncell):
        for j in range(ncell):
            c = np.array([(i + 0.5) * spacing, (j + 0.5) * spacing])
            c = c + rng.uniform(-jitter, jitter, 2) * spacing
            # orient the star so that its arms sit as far as possible from
            # what is already there: an overlap here would blow the run up
            best, best_gap = None, -1.0
            for _try in range(40):
                phi0 = rng.uniform(0, 2 * np.pi)
                tips = [c + ARM * np.array([np.cos(phi0 + 2 * np.pi * k / NARM),
                                            np.sin(phi0 + 2 * np.pi * k / NARM)])
                        for k in range(NARM)]
                gap = min([nearest(np.mod(t, box), placed) for t in tips]
                          + [nearest(np.mod(c, box), placed)])
                if gap > best_gap:
                    best, best_gap = tips, gap
                if gap > 0.95:
                    break
            cid = add(1, c)
            placed.append(np.mod(c, box))
            for t in best:
                tid = add(2, t)
                placed.append(np.mod(t, box))
                bonds.append((3, cid, tid))

    nfree = int(round(nfree_per_cell * ncell * ncell))
    for _ in range(nfree):
        best, best_gap = None, -1.0
        for _try in range(400):
            p = rng.uniform(0, box, 2)
            gap = nearest(p, placed)
            if gap > best_gap:
                best, best_gap = p, gap
            if gap > 1.00:
                break
        add(2, best)
        placed.append(np.mod(best, box))

    return box, np.array(types), np.array(xy), bonds


def write_data(path, box, types, xy, bonds, natomtype=2, nbondtype=3):
    with open(path, "w") as fh:
        fh.write("2D crosslink network\n\n")
        fh.write(f"{len(types)} atoms\n{len(bonds)} bonds\n")
        fh.write(f"{natomtype} atom types\n{nbondtype} bond types\n\n")
        fh.write(f"0.0 {box:.6f} xlo xhi\n0.0 {box:.6f} ylo yhi\n-0.1 0.1 zlo zhi\n\n")
        fh.write("Masses\n\n")
        for t in range(1, natomtype + 1):
            fh.write(f"{t} 1.0\n")
        fh.write("\n")
        fh.write("Atoms # bond\n\n")
        for k, (t, p) in enumerate(zip(types, xy), 1):
            fh.write(f"{k} 1 {t} {p[0]:.6f} {p[1]:.6f} 0.0\n")
        fh.write("\nBonds\n\n")
        for k, (bt, a, b) in enumerate(bonds, 1):
            fh.write(f"{k} {bt} {a} {b}\n")


if __name__ == "__main__":
    import sys
    box, types, xy, bonds = build()
    out = sys.argv[1] if len(sys.argv) > 1 else "network2d.data"
    write_data(out, box, types, xy, bonds)
    ntip = int((types == 2).sum())
    narm = sum(1 for b in bonds if b[0] == 3)
    w = np.mod(xy, box)
    d = w[:, None, :] - w[None, :, :]
    d -= box * np.round(d / box)
    r = np.hypot(d[:, :, 0], d[:, :, 1])
    np.fill_diagonal(r, 1e9)
    print(f"{len(types)} atoms in a {box:.2f} box: {int((types == 1).sum())} centres, "
          f"{ntip} tips ({ntip - narm} of them free), {len(bonds)} permanent arms; "
          f"number density {len(types) / box**2:.3f}; closest approach {r.min():.3f}")
