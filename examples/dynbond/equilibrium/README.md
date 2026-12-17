# `mode equilibrium` examples

Small runnable inputs for `mode equilibrium`.
Run them from this directory with the DYNBOND executable.

| Input | What it does |
|---|---|
| `in.two_state` (+ `data.two_state`) | Two beads at a frozen separation, one possible bond, harmonic bond with dU = 0.1; `g0 = -(ln 9 + 0.1)`, `nu = 9` give event rates 9 and 1 and bound probability 0.9. `-var eqd 1` writes `two_state.eqd` for the diagnostic. |
| `in.three` (+ `data.three`) | A hub with two partners at different separations; `-var cap 2` (four admissible graphs) or `-var cap 1` (three). |
| `in.energy_support` | `-var mode energy`: the mechanical dU as a difference of two LAMMPS potential energies at identical coordinates. `-var mode support`: a shell that excludes the actual separation admits neither direction. |
| `in.restart` | Write, continue with the same definition, and be refused with a changed `g0`. |
| `in.refuse` (+ `k_flat.tab`) | Every combination the mode must refuse, one `-var case NAME` at a time. |
| `*.graph` | Hand-written transition graphs for the diagnostic: a wrong ratio, a missing reverse, and the driven triangle (rates 10 and 1, uniform target). None is something the production mode can produce. |
| `*.eqd` | Reference exports of the runs above, compacted to one block per distinct state. `underflow.eqd` is the exception: its `off` event rate is below `DBL_MIN`, which the engine refuses, so no run writes it; the diagnostic reports it as `NUMERICAL-DOMAIN`. |

Numerical-domain probes: `lmp -in in.two_state -var g0 -800.0 -var nsteps 200`
and `-var g0 800.0` are both refused at the first enumeration, with or
without `-var eqd 1`; `-var g0 -712.2972245773362` (a subnormal reverse
event rate) is refused as a precision restriction; `-var g0 -710.6` runs.
