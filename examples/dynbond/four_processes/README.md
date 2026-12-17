# The four reaction processes

Runnable inputs for the rules `on`, `off`, `conv`, `exch` and `swap2`.
Run them from this directory with the DYNBOND executable; every atom is
held still, so what they show is the reaction process at frozen
coordinates.

| Input | Mode / solver | What it shows |
|---|---|---|
| `in.conversion` (+ `data.pair`) | direct; `-var solver ssa` or `subcycle` | one bond converting between two types at rates 3 and 1 (state-2 fraction 3/4, relaxation rate 4) |
| `in.swap2` (+ `data.square`) | direct, ssa | four fully bonded sites: two-bond exchange among the three perfect matchings, two exits per state at rate 2 |
| `in.mixed_direct` (+ `data.tetrahedron`) | direct; subcycle or ssa | on, off, conversion, free-attacker exchange and swap2 competing with prescribed rates |
| `in.mixed_equilibrium` (+ `data.tetrahedron`) | equilibrium, ssa | the same families with every event rate derived from `Phi = U + g1 N1 + g2 N2`; `eqdump` for `tools/dynbond/dbcheck.py` |

Every rate here is synthetic.  The equilibrium example verifies the
construction of the reaction generator at frozen coordinates; it is not a
coupled-MD equilibrium result, a rheology result, or a calibration.
