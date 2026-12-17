#!/usr/bin/env python3
"""Generate data.vitrimer: a percolating exchange network.

Crosslink beads (type 1) sit on a periodic cubic lattice with six permanent
arms each (bond type 1); the arm tips (type 2, the "sulfur" beads) meet along
every lattice edge in an exchangeable S-S bond (bond type 2).  A pool of free
type-2 monomers provides exchange partners for fix bond/kinetic's exch
channel, mimicking dynamic disulfide exchange in a poly(thioctic acid)
network.  The box is written triclinic (xy xz yz = 0) so the input can apply
a step shear via change_box.

Usage: python make_vitrimer.py  (writes data.vitrimer)
"""

import numpy as np

rng = np.random.default_rng(6021023)

A_LAT = 2.0
NCELL = 4
BOX = A_LAT * NCELL
NFREE = 90

atoms = []    # (id, mol, type, x, y, z)
bonds = []    # (id, type, a, b)

xl_id = {}
aid = 0
for i in range(NCELL):
    for j in range(NCELL):
        for k in range(NCELL):
            aid += 1
            xl_id[(i, j, k)] = aid
            atoms.append((aid, 1, 1, i * A_LAT, j * A_LAT, k * A_LAT))

bid = 0
for i in range(NCELL):
    for j in range(NCELL):
        for k in range(NCELL):
            v = np.array([i, j, k], dtype=float) * A_LAT
            for d, e in enumerate(np.eye(3)):
                pa = (v + 0.7 * e) % BOX
                pb = (v + (A_LAT - 0.7) * e) % BOX
                aid += 1
                ida = aid
                atoms.append((aid, 1, 2, *pa))
                aid += 1
                idb = aid
                atoms.append((aid, 1, 2, *pb))
                nb = [i, j, k]
                nb[d] = (nb[d] + 1) % NCELL
                bid += 1
                bonds.append((bid, 1, xl_id[(i, j, k)], ida))
                bid += 1
                bonds.append((bid, 1, xl_id[tuple(nb)], idb))
                bid += 1
                bonds.append((bid, 2, ida, idb))

for _ in range(NFREE):
    aid += 1
    atoms.append((aid, 2, 2, *rng.uniform(0.0, BOX, size=3)))

with open("data.vitrimer", "w") as fh:
    fh.write("exchange-network (vitrimer) demo for fix bond/kinetic\n\n")
    fh.write(f"{len(atoms)} atoms\n{len(bonds)} bonds\n\n")
    fh.write("2 atom types\n2 bond types\n\n")
    fh.write(f"0.0 {BOX} xlo xhi\n0.0 {BOX} ylo yhi\n0.0 {BOX} zlo zhi\n")
    fh.write("0.0 0.0 0.0 xy xz yz\n\n")
    fh.write("Masses\n\n1 1.0\n2 1.0\n\n")
    fh.write("Atoms # bond\n\n")
    for a in atoms:
        fh.write(f"{a[0]} {a[1]} {a[2]} {a[3]:.6f} {a[4]:.6f} {a[5]:.6f}\n")
    fh.write("\nBonds\n\n")
    for b in bonds:
        fh.write(f"{b[0]} {b[1]} {b[2]} {b[3]}\n")

nss = sum(1 for b in bonds if b[1] == 2)
print(f"wrote data.vitrimer: {len(atoms)} atoms, {len(bonds)} bonds "
      f"({nss} exchangeable S-S), {NFREE} free monomers")
