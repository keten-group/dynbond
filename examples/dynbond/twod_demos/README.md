# Two-dimensional demonstrations

Three scripts that drive `fix bond/kinetic` in a flat system, because in
two dimensions the bond graph is visible.  They are illustrations of what
the rules do, not equilibrium calculations and not material results:
every rate here is a number chosen to make a process legible.

    python four_processes_2d.py   [OUT]        one network, four processes
    python temperature_cycle_2d.py [OUT [J]]   one network, two linkers, heated

Set the environment variable `LMP` to the LAMMPS executable built with
DYNBOND if `lmp` on the PATH is not it.  `OUT` defaults to
`out_four_processes` and `out_temperature_cycle` in the current directory.
`J` is an optional JSON file of overrides, so a variant needs no copy of
the script:
`{"NCELL": 13, "NLINK": 330, "STAGES": [...], "RATE": {...}}`.

The inputs the scripts write also run on several ranks.  Their
`comm_modify cutoff`, 4.4 and 5.0, is twice the longest bond each network
reaches, with a margin, because a parallel run stops when a 1-3 span
through a crosslink leaves the ghost atoms.

`temperature_cycle_2d.py` warns once, after the hot stage, that the window
is not small against the residence of an A-B candidate (the judged ratio is
0.113 at `NEVERY` 10).  It is a genuine reading of this model, not a
transient.  With `{"NEVERY": 5}` the ratio stays at or below 0.057 and no
warning appears, and in that one realization the final counts move by a
few bonds (A-B 275 to 272, A-C 17 to 23).

## The model

`twod_build.py` builds the network both demonstrations use: crosslink
centres with three permanent arms ending in a sticky tip, plus free
linkers.  Connectivity comes from the arms, so the dynamic bonds are
monovalent and a tip carries at most one.  That is what keeps every
process running instead of stalling: an exchange turns the attacker into
a bonded tip and the departing tip into a free one, so the number of free
tips is conserved exactly.

`dimension 2` with `fix enforce2d`, `pair_style lj/cut`, harmonic bonds
and a Langevin thermostat.  Full Lennard-Jones is kept between bonded
pairs, so forming or breaking a bond does not switch a pair interaction
on or off and the only energy change is the bond term itself.

## What each one shows

**`four_processes_2d.py`** writes one common starting state and then runs
four branches from it that differ only in their rules: `on`+`off`,
`exch`, `conv 1<->2`, and `swap2`.  Over 60 time units, with 405 beads:

| branch | dynamic bonds | original pairs still bonded | free tips | events |
|---|---|---|---|---|
| formation | 95 to 116 | 0.611 | 134 to 92 | 189 |
| exchange | 95 to 95 | 0.200 | 134 to 134 | 256 |
| conversion | 95 to 95 | 1.000 | 134 to 134 | 172 |
| two-bond | 95 to 95 | 0.463 | 134 to 134 | 144 |

Only formation changes the number of bonds; only conversion leaves every
bond on its original pair; both exchanges renew partners while conserving
the bond count and the free-tip count.

**`temperature_cycle_2d.py`** gives the same sticky end two competing
linkers and heats the system once.  Arrhenius rates in `mode gate`, with
the rate temperature read from the run (`temp ema`).  B binds
exothermically and at an entropy cost, so cooling favours it; C binds
endothermically with a larger attempt entropy, so heating favours it.
Their equilibrium constants cross between the two hold temperatures, so
the network switches from one linker to the other and back.  With 884
beads over 210 time units:

| | A-B bonds | A-C bonds | free C |
|---|---|---|---|
| cold, before heating | 259 | 18 | 182 |
| hot | 22 | 218 | 50 |
| cold again | 275 | 17 | 184 |

Each run writes `atoms.dump`, `bonds.dump`, an event log, a `series.txt`
of the counts against time, a `frames.npz` for a renderer, and a
`manifest.json` recording every parameter and the version line of the
LAMMPS executable.
