# `fix bond/kinetic` examples

Runnable inputs for the DYNBOND package.  Each reads its data and tables
from this directory, so run them from here:

```
cd examples/dynbond
lmp -in in.vf_protocol
```

| Input | What it shows |
|---|---|
| `in.vf_protocol` | A synthetic non-Arrhenius (Vogel-Fulcher) dissociation rate supplied as an expression, under a prescribed rate-temperature ramp, in `mode direct` |
| `in.vf_table` | The same law read from `vf_lograte.tab`, which interpolates in `lograte` |
| `in.pressure_barrier` | An effective barrier shifted by a prescribed pressure control read from `p_of_t.tab` |

`data.dimers` is 200 isolated, immobile dimers on a wide lattice.  The
geometry is deliberately inert: these inputs are about whether the rate that
was typed is the rate the run realizes, not about a physical system.

All three laws are **synthetic**.  None is a fit to experimental data.

Two things worth repeating, because they are easy to assume otherwise:

* `temp protocol` moves the **rate** temperature.  It is not a thermostat.
  An input where the MD system should heat along with it has to ramp its
  thermostat as well; the fix makes no claim about the second.
* `press` is a **supplied control value**, not a barostat command and not an
  inferred local stress.

Each input writes an `rxlog`.  Its `M` line names the solver, the mode and
the rate-temperature source; its `S` lines name every rate source, including
a table's content hash; and one `W` line per window records the frozen `T`
and `p` and the start time of the interval that window represents.  That is
enough to recompute the survival curve by hand from the log alone.

The catch-bond and competing-pathway examples are on the command page,
`doc/src/fix_bond_kinetic.rst`.
