#!/usr/bin/env python3
"""Generate data.fe_coordination: a coarse-grained poly(thioctic acid) melt
with Fe(III) crosslinkers.

Bead-spring chains (backbone type 1) carry carboxylate side beads (type 2,
one per four backbone beads, valence 1); free Fe beads (type 3, maximum
coordination 3) bind them through dynamic bonds of type 2 managed by
fix bond/kinetic.  Permanent topology (backbone + side attachment) uses
bond type 1.  See README for the physical context.

Usage: python make_fe_system.py  (writes data.fe_coordination)
"""

import numpy as np

rng = np.random.default_rng(20260816)

NCHAIN = 24
NBACK = 16
SIDE_EVERY = 4          # a carboxylate side bead on every 4th backbone bead
NFE = 32
BOX = 16.0
BL = 0.97               # permanent bond length

atoms = []              # (id, mol, type, x, y, z)
bonds = []              # (id, type, a, b)


def wrap(p):
    return p % BOX


aid = 0
bid = 0
for ic in range(NCHAIN):
    mol = ic + 1
    pos = rng.uniform(0.0, BOX, size=3)
    prev = None
    chain_ids = []
    for ib in range(NBACK):
        if ib > 0:
            step = rng.normal(size=3)
            step *= BL / np.linalg.norm(step)
            pos = wrap(pos + step)
        aid += 1
        atoms.append((aid, mol, 1, *pos))
        chain_ids.append(aid)
        if prev is not None:
            bid += 1
            bonds.append((bid, 1, prev, aid))
        prev = aid
        if ib % SIDE_EVERY == 1:
            step = rng.normal(size=3)
            step *= BL / np.linalg.norm(step)
            spos = wrap(pos + step)
            aid += 1
            atoms.append((aid, mol, 2, *spos))
            bid += 1
            bonds.append((bid, 1, prev, aid))

for _ in range(NFE):
    aid += 1
    atoms.append((aid, 0, 3, *rng.uniform(0.0, BOX, size=3)))

with open("data.fe_coordination", "w") as fh:
    fh.write("poly(TA)/Fe3+ coordination network demo for fix bond/kinetic\n\n")
    fh.write(f"{len(atoms)} atoms\n{len(bonds)} bonds\n\n")
    fh.write("3 atom types\n2 bond types\n\n")
    fh.write(f"0.0 {BOX} xlo xhi\n0.0 {BOX} ylo yhi\n0.0 {BOX} zlo zhi\n\n")
    fh.write("Masses\n\n1 1.0\n2 1.0\n3 1.0\n\n")
    fh.write("Atoms # bond\n\n")
    for a in atoms:
        fh.write(f"{a[0]} {a[1]} {a[2]} {a[3]:.6f} {a[4]:.6f} {a[5]:.6f}\n")
    fh.write("\nBonds\n\n")
    for b in bonds:
        fh.write(f"{b[0]} {b[1]} {b[2]} {b[3]}\n")

print(f"wrote data.fe_coordination: {len(atoms)} atoms "
      f"({NCHAIN * NBACK} backbone, {sum(1 for a in atoms if a[2] == 2)} "
      f"carboxylate, {NFE} Fe), {len(bonds)} permanent bonds")
