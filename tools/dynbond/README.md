# DYNBOND tools

| Script | Purpose |
|---|---|
| `dbcheck.py` | Detailed-balance diagnostic. Reads the per-state export of accepted event rates written by `fix bond/kinetic ... eqdump FILE` (or a hand-written `.graph`) and checks every reciprocal edge, the normalized probability currents and the cycle sums. Verdicts keep balanced, imbalanced, no-reverse, numerical-domain, both-excluded, not-observed (incomplete coverage) and multiplicity apart; exit 0 = pass with complete coverage (or an export with no admitted move, said explicitly), 2 = nothing failed but coverage is incomplete, 1 = a problem. |
| `compact_eqd.py` | Keeps the first block of each distinct state of an `eqdump` file, for storage after `dbcheck.py` has passed on the full file. |
| `calibrate_gb.py` | The offset g_b of `mode equilibrium` from a measured constant. `volume` integrates the bond and pair energies, tabulated by the lmp binary on the input's definitions, into the bound volume v_b, with the factor of a pair energy that steps at its cutoff, and converts K0 or Delta G0 to g_b. It refuses declared terms, `newtype`, `orient` and per-site rules, and under `mode direct` prints the shell volume of the reaction-limited relation. `shift` reweights a run's series of bonds of the type, `f_ID[10+5Nrule+b]`, to the g_b of a target count or fraction. The relation and its limits are in the manual, "Calibrating g_b". |

```
python tools/dynbond/dbcheck.py examples/dynbond/equilibrium/three_cap2.eqd
python tools/dynbond/dbcheck.py examples/dynbond/equilibrium/triangle.graph
```

What the diagnostic can and cannot establish is in its docstring. Against
a production export of `mode equilibrium` the edge residual is an identity
(the engine writes the same dPhi it used); the independent check of the
mechanical energy is `examples/dynbond/equilibrium/in.energy_support`.
