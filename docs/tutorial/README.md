# A tutorial for `fix bond/kinetic`

This tutorial is for a colleague or a student who has a LAMMPS model and
wants dynamic bonds in it, without reading the paper first. It covers the
shipped demonstrations, a model of your own, the files a run writes, the
choice of a mode and a solver, the two checks a new model has to pass
before a number is worth quoting, and the parallel settings.

The numbers below are from DYNBOND 0.1.2 with the serial executable, unless
stated otherwise. The syntax and the restrictions of every keyword are on
the command page, `doc/src/fix_bond_kinetic.rst` (as one HTML file in
`docs/manual.html`).

| file here | what it is |
|---|---|
| `in.network2d` | the worked model of sections 4 to 7 |
| `in.parallel`, `in.hubspan` | the two parallel checks of section 8 |
| `in.equilibrium` | `mode equilibrium` on the same network, section 6 |
| `convergence.py` | the driver for the two checks of section 7 |
| `analyze_logs.ipynb` | reads the `elog`, the `rxlog` and the fix vector of the run of section 4 |

---

## 1. What you need

- A LAMMPS executable with the DYNBOND package (section 2). Section 8 needs
  one built with MPI.
- Python with `numpy` for the demonstration scripts and `convergence.py`.
- `matplotlib` and Jupyter for the notebook.

---

## 2. Building

The Installation section of the repository `README.md` has the commands:
clone LAMMPS, copy the package into it, add `DYNBOND` to the package list
of CMake with one `sed` line, configure, and build. The inputs of this
tutorial need the `MOLECULE` package next to `DYNBOND`, since it supplies
`atom_style bond` and `bond_style harmonic`.

Confirm that the executable has the fix:

```bash
lmp -h | grep -A3 "Installed packages"
lmp -h | tr ' ' '\n' | grep -x bond/kinetic
```

The first command must list `DYNBOND` and `MOLECULE`, and the second must
print `bond/kinetic`. Without the `sed` line, CMake ignores `PKG_DYNBOND`
and builds an `lmp` without the fix, with no error.

The commands below are run from `docs/tutorial/` of the repository and call
the executable as `lmp`, so put the build folder on the `PATH` (e.g.,
`export PATH=/path/to/lammps/build:$PATH`). The two demonstration scripts
and `convergence.py` take another executable from the environment variable
`LMP`.

---

## 3. The shipped demonstrations

`examples/dynbond/twod_demos/` holds two scripts that drive the fix in a
flat system, where the bond graph is visible. They illustrate what the
rules do. Every rate in them was chosen to make a process visible, and none
is a material result.

```bash
cd ../../examples/dynbond/twod_demos
python four_processes_2d.py
python temperature_cycle_2d.py
cd ../../../docs/tutorial
```

The scripts call `lmp`, or the executable named in `LMP`, and write into
`out_four_processes` and `out_temperature_cycle` in the current folder, or
into the folder given as the first argument. Each takes less than half a
minute. The first writes one common starting state and runs four branches
from it that differ only in their rules:

```
formation   bonds 95->116  state2 0->0   overlap 0.611  free 134->92   events 189
exchange    bonds 95->95   state2 0->0   overlap 0.200  free 134->134  events 256
conversion  bonds 95->95   state2 0->74  overlap 1.000  free 134->134  events 172
twobond     bonds 95->95   state2 0->0   overlap 0.463  free 134->134  events 144
```

Only formation changes the number of bonds, only conversion leaves every
bond on its original pair, and both exchanges renew partners while
conserving the bond count and the free-tip count.

The second gives one sticky end two competing linkers and heats the system
once. B binds exothermically and at an entropy cost, C endothermically with
a larger attempt entropy, so their equilibrium constants cross between the
two hold temperatures and the network switches linker and switches back.
Averaged over the last ten time units of each hold (from `series.txt`):

| | A-B bonds | A-C bonds | free C |
|---|---|---|---|
| cold, before heating | 287 | 0 | 200 |
| hot | 53 | 160 | 76 |
| cold again | 279 | 40 | 161 |

This run prints one residence warning after the hot stage. Section 5
describes the diagnostic, and the README of the demonstrations gives the
shorter `Nevery` that removes it.

Both scripts write a `manifest.json`, time series, dumps and event logs
into their output folder.

Read `examples/dynbond/twod_demos/README.md` for the model. A second set of
runnable inputs, one per feature, is under `examples/dynbond/` and is
listed in the "Complete inputs" table of the command page.

---

## 4. A model of your own: `in.network2d`

`in.network2d` is the smallest input that uses the parts you will need: a
geometric selector, a valence cap, competing named pathways, both logs, and
the fix vector in the thermo output. It runs on the same two-dimensional
network, built by the script that ships with the package:

```bash
python ../../examples/dynbond/twod_demos/twod_build.py network2d.data
# 720 atoms in a 38.40 box: 144 centres, 576 tips (144 of them free),
# 432 permanent arms; number density 0.488; closest approach 0.627
lmp -in in.network2d -var tag base -log base.log
```

The run takes about five seconds. The fix command is the part worth
reading:

```
fix  dyn all bond/kinetic ${nevery} rngseed ${seed} temp target 1.0 &
     mode direct solver ${solver} ratecap ${cap} &
     elog ${tag}.elog rxlog ${tag}.rxlog &
     on  btype 1 itype 2 jtype 2 gate 0.85 1.25 maxbond 1 1 &
         rate expr ${kon} &
     off btype 1 pathways 2 &
         path thermal  rate expr ${kthm} &
         path assisted rate expr ${kass}
```

Four things in it decide what the run means.

- `mode direct` says that the numbers are event rates per eligible
  candidate (i.e., nothing is multiplied onto them). Section 6 has the
  other modes.
- `gate 0.85 1.25` is the separation window in which a bond may form.
  `maxbond 1 1` caps each tip at one managed bond, counting the managed
  bonds of every bond type of this fix.
- `pathways 2` makes one `off` rule with two competing children. Their
  rates add, the bond breaks at the total rate, and the pathway is drawn
  in proportion. The parent owns everything that decides whether the rule
  applies, and the children own only a rate and a label.
- `Nevery` and `ratecap` are the two numerical parameters of section 7.
  Neither is a physical input. The input sets `Nevery` 10 and the default
  `ratecap` of 0.02.

**One trap in writing rates.** The LAMMPS parser does not substitute
`$(...)` inside a quoted string, so `rate expr "$(v_kon)"` reaches the fix
with the dollar sign still in it:

```
ERROR: Fix bond/kinetic on rate expression: unexpected character '$'
```

Use an equal-style variable outside quotes, `rate expr ${kon}`, or write the
number. The `S` line of the `rxlog` records what the fix received, so check
it there.

**If your model has an `exch` rule, name the keeper.** The network here has
none, but an exchange rule needs this first. An `exch` rule names the free
attacker with `ktype` and the bond with `btype`. It does not say which end
of that bond keeps it, so the fix offers both ends and fires both
orientations. Where the two bonded ends are the same type, that is what
you want. Where they differ (e.g., a transesterification, a vinylogous
urethane exchange or a thiol-disulfide exchange), the mirror orientation is
a different reaction, which makes a product your chemistry does not have.
The run does not complain, because the product is a legal edit of the right
bond type. `keeper I` gives the atom type of the end that keeps the bond
and restricts the rule to that one orientation.

For example, put an exchange on the permanent arms of this network, where a
free tip (type 2) attacks the bond between a centre (type 1) and a tip:
`exch btype 3 ktype 2 rc 1.25 rate expr 0.06`. With `keeper 1`, all 432
arms still join a centre to a tip after 20 time units and 92 exchanges.
Without the keyword, 148 exchanges leave 89 arms that join two tips.
`keeper 2` names the wrong end, is accepted, and leaves 76 such arms, so
check the keeper against your chemistry. The fix refuses a keeper type
that no bond of that type can carry (e.g., `exch btype 1 ktype 2 keeper 1`
after an `on` rule whose bonds of type 1 join two tips):

```
ERROR: Fix bond/kinetic exch rule 1 names keeper 1, but no bond of type 1
has an end of that type: not in the initial graph, and not in the on rules
for it, which join types 2 2.  The rule could never fire
```

---

## 5. Reading what the run wrote

The run writes an `elog`, an `rxlog` and a time series, and the notebook
`analyze_logs.ipynb` reads all three. Open it from this folder after the
run of section 4 and it reads `base.*`. Set `RUN` and `TAG` in the first
code cell to read another run.

**`elog`, one line per executed event.**

```
# step channel id1 id2 id3 dU
6010 on 199 246 0 0.07176182039
```

The ids are canonical: `on`, `off` and `conv` with id1 < id2, `exch` with
id1 the keeper, id2 the departing and id3 the attacking atom, `swap2`
removing id1-id2 and id3-id4 and creating id1-id3 and id2-id4. A `conv` line
appends the bond types before and after `dU`, a `swap2` line appends the
fourth id. Binning the steps gives the rate of each channel, which is the
quickest way to see a model that has stalled or run away.

**`rxlog`, the record of what the fix was told to do.** Read its
declaration lines first, every time:

```
M subcycle direct target 10 0.005 lj
S -1 - control temperature const 1
S -1 - control pressure const 0
S 0 - on rate final-hazard expr "0.3" uses_t 0
S 1 thermal off rate final-hazard expr "0.05" uses_t 0
S 1 assisted off rate final-hazard expr "0.03" uses_t 0
```

The `M` line names the solver, the mode, the source of the rate
temperature, `Nevery`, the timestep and the unit style. One `S` line per
prescribed control, per rule and per named pathway names the rate source
and says whether the number is a `proposal-rate` or a `final-hazard` (i.e.,
the event rate itself), which is the distinction that `mode direct` makes.
A run whose `M` and `S` lines differ from the ones you intended is not
worth analysing further.

The file continues with one `W` line per window with the frozen controls,
one `E` line per event, and one `P` line per rule and pathway per window:

```
P step channel rule path exposure_kind nevents_this_window candidate_time \
  accepted_hazard_exposure input_hazard_field input_hazard_value
```

`candidate_time` is the eligible-candidate exposure of that window, in
candidates times time. Windows in which nothing happened are included, so a
rate estimated from these is not biased. Over a stretch of the run,

    realized per-candidate rate = sum(nevents_this_window) / sum(candidate_time)
    mean accepted event rate    = sum(accepted_hazard_exposure) / sum(candidate_time)

The first is what the run did and the second is what it was told to do. On
the worked run (notebook section 4):

| slot | events | exposure | realized rate | mean event rate | typed |
|---|---|---|---|---|---|
| `on` | 1609 | 5306.72 | 0.3032 ± 0.0076 | 0.3000 | 0.30 |
| `off:thermal` | 865 | 18367.26 | 0.0471 ± 0.0016 | 0.0500 | 0.050 |
| `off:assisted` | 565 | 18367.26 | 0.0308 ± 0.0013 | 0.0300 | 0.030 |

The errors are counting errors, and the realized rates agree with the typed
ones within two of them. Under `solver ssa` the exposures are exact
integrals and are labelled `exact-accepted`. Under `subcycle` they are a
subwindow quadrature of the proposal rates and are labelled
`approx-proposal`, which is why only counting errors are quoted here.

**The fix vector.** `f_ID` is the energy audit (i.e., the cumulative
potential energy change caused by the events of the fix). `f_ID[...]` is a
vector of length `11 + Nslot + 4 Nrule + Nbt`, with one slot per rule that
has no pathways and one per named pathway, in command order. For this
input `Nslot` is 3, with 2 rules and 3 bond types:

| element | meaning |
|---|---|
| `f_dyn` | cumulative energy change of every accepted event |
| `f_dyn[1]`, `[2]`, `[3]` | cumulative `on`, `off`, `exch` events |
| `f_dyn[4]` | rejected `metropolis` proposals, zero under `ssa` |
| `f_dyn[5]`, `[6]` | subwindows in total, and in the last window |
| `f_dyn[7]` to `[9]` | the `on` slot, then `off:thermal`, then `off:assisted` |
| `f_dyn[10]`, `[11]` | cumulative `conv` and `swap2` events |
| `f_dyn[12]`, `[13]` | reaction entropy production, and events with no declared reverse |
| `f_dyn[14]` to `[21]` | residence diagnostic, four elements per rule |
| `f_dyn[22]` to `[24]` | bonds of bond types 1, 2 and 3 now |
| `f_dyn[25]` | neighbour builds that the fix requested one step early |

The notebook makes two checks, and you should too. The pathway slots sum to
the total of their rule, 865 + 565 = 1430, and the branch fraction 0.605
matches the typed 0.050 / 0.080 = 0.625 within two counting errors. And
`f_dyn[5]` against the number of windows shows what `ratecap` did: 6800
subwindows over 2000 windows, so the default cap splits a window of this
model into three or four subwindows.

`f_dyn[12]`, the reaction entropy production, is a graph log-ratio per event
and is meaningful in `mode equilibrium`. In the other modes it depends on
whether the rules you wrote declare the reverse of each other. The section
"Reaction entropy production" of the command page gives the conditions.

**The residence summary.** At the end of a run, the fix prints one line per
rule to the screen and to the log:

```
fix bond/kinetic dyn residence over 2000 windows since the fix was defined, 2000 in this run, D = 0.05: rule kind now new lost mean exits D D/W threshold judged
bond/kinetic residence 0 on 55 8 3 0.499723 10585 0.05 0.100055 0.1 0.0995383
bond/kinetic residence 1 off 181 0 0 -1 0 0.05 none none none
```

`mean` is the mean time that a candidate stays within the reach of its
rule, and `judged` is the window `D` (i.e., `Nevery` times the timestep)
over that time. The fix warns when `judged` exceeds 0.1, since candidates
then enter and leave the reach within one window. Here the `on` rule is at
0.0995, just below the threshold (section 7). The `off` rule has no
geometric condition in `mode direct` and is not judged.

---

## 6. Choosing a mode and a solver

Work down the list. Each answer either fixes a choice or moves you on.

1. **Is the equilibrium of a stated free energy the point of the run?**
   Then `mode equilibrium solver ssa` with `nu` and `g0`. No rule carries a
   rate. Both event rates of every reciprocal pair are derived from one
   target, so `log h_xy - log h_yx = -(Phi_y - Phi_x)/k_B T` exactly. The
   domain is narrow and enforced at setup: one `on` and one `off` rule on
   the formation type with a gate shell, no `pathways`, `coord`, `state` or
   `bell`, `temp target`, and the pair styles that `ssa` supports. The
   Restrictions of the command page list it in full. On the network of
   section 4, with `nu` 1.0 and 100 time units:

   ```bash
   for g in -1.0 -2.0 -3.0; do
     lmp -in in.equilibrium -var g0 $g -var tag eq$g -log eq$g.log
   done
   ```

   | `g0` | dynamic bonds | `on` events | `off` events |
   |---|---|---|---|
   | -1.0 | 177 | 5984 | 5807 |
   | -2.0 | 216 | 2776 | 2560 |
   | -3.0 | 244 | 1302 | 1058 |

   The dynamic bonds are the `bonds` of the last line of the log minus the
   432 permanent arms. The population follows the offset, and the turnover
   falls as bonding gets more favourable. `nu` sets the turnover and leaves
   the population unchanged.

2. **Is the number you have already an event rate?** (e.g., a measured
   rate, a rate from enhanced sampling, a rate law in a table) Then
   `mode direct`. Nothing is multiplied onto it.

3. **Otherwise the number is a proposal rate.** If the bonded potential of
   the managed type equals the pair potential inside a shell, use `mode
   gate` with that shell, where an event changes no energy and the audit
   stays at zero. If they differ and the Boltzmann weight of `dU` should
   enter the acceptance, use `mode metropolis`.

4. **Solver.** Production runs use `subcycle`, then check `ratecap`. Use
   `ssa` when you need the exact process at frozen geometry: as a reference
   for the production solver on the same input, for `mode equilibrium`, and
   for any run whose exposure integrals must be exact. On the worked model
   the two agree and take the same time (run the second with
   `-var solver ssa -var tag ssa`):

   | solver | dynamic bonds | `on` | `off` | thermal | assisted |
   |---|---|---|---|---|---|
   | `subcycle` | 179 | 1609 | 1430 | 865 | 565 |
   | `ssa` | 185 | 1654 | 1469 | 923 | 546 |

   The cost of `ssa` grows with the number of reacting pairs. In the paper,
   it is about 1.2 times slower than `subcycle` for 50 pairs and up to
   about 30 times slower for 1200 pairs, so measure it on your own model.
   `solver ssa` and `mode direct` accept only the pair styles listed in
   the Restrictions of the command page and refuse `pair_style hybrid`. A
   network that needs `hybrid` runs in `mode gate` or `mode metropolis`
   under `subcycle`, or is rewritten with a `table` pair style.

5. **Temperature source.** `temp target` when the thermostat setpoint is the
   rate temperature. `temp protocol` for a prescribed `T(t)` of the rates,
   which is not a thermostat. `temp ema` or `temp chunk` only with Arrhenius
   sources, when a local temperature is the point.

6. **Rate law.** Arrhenius `A`, `n`, `Ea` with an optional `bell`, or a
   supplied `barrier`, `rate` or `lograte` given as an expression or a table
   of `T`, `p` or `t`. A Bell factor and a supplied source cannot be
   combined, and a supplied source needs a uniform rate temperature.

Two consequences of these choices surprise people. In `gate` mode an `off`
rule takes its shell from the `on` rule of the same bond type, so a bond
made by an exchange with a distant partner cannot break until it drifts
back into the shell. And an `exch` rule written without `keeper` does not
say which end keeps the bond: A-B plus C can also give B-C whenever C lies
inside `rc` of B (section 4). Both are described in the Restrictions of the
command page.

---

## 7. The two checks

`Nevery` and `ratecap` are numerical parameters. `Nevery` sets the window
over which the geometry and the controls are frozen. `ratecap` sets how
finely the production solver subdivides that window, and so how much of the
double occupancy of a subwindow it truncates. Before quoting a number from
a new model, run it twice more.

> **Check 1.** Halve `Nevery` until the observable you intend to report stops
> moving within its statistical error.
>
> **Check 2.** Tighten `ratecap` until it stops moving.

`convergence.py` does both on the network of section 4, with three reaction
seeds per point. The observable is the mean number of dynamic bonds over
the second half of a run of 100 time units:

```bash
python convergence.py
```

It makes 66 runs, one after the other, in about a quarter of an hour, and
writes them and `convergence.json` into the folder `convergence`.

**On the model as written**, both checks come back flat. `Nevery` 1 to 100
at the default `ratecap` of 0.02, with the `judged` ratio of the residence
summary (section 5):

| `Nevery` | dynamic bonds | subwindows / windows | `judged` | s per run |
|---|---|---|---|---|
| 1 | 188.6 ± 0.2 | 20000 / 20000 | 0.01 | 17 |
| 10 | 186.1 ± 1.3 | 6800 / 2000 | 0.10 | 6 |
| 20 | 186.3 ± 0.6 | 6782 / 1000 | 0.19 | 5 |
| 100 | 187.8 ± 1.3 | 6632 / 200 | 0.49 | 4 |

and `ratecap` 0.3, 0.1, 0.02 and 0.01 at `Nevery` 10 give 186.5 ± 1.1,
186.5 ± 1.1, 186.1 ± 1.3 and 187.9 ± 1.2. The `Nevery` column has no trend
(188.6, 187.2, 186.8, 186.1, 186.3, 187.6, 187.8), and its two ends differ
by less than one combined standard error. Both parameters may stay where
they are for this observable, and `Nevery` 100 runs about four times faster
than `Nevery` 1. The fix prints the residence warning at `Nevery` 20 and
longer, where `judged` exceeds 0.1 (i.e., candidates enter and leave the
reach within one window). Whether this moves the observable depends on the
rates, and here it does not.

**With every rate multiplied by twenty**, both parameters matter. `ratecap`
at `Nevery` 100:

| `ratecap` | dynamic bonds | subwindows / 200 windows | s per run |
|---|---|---|---|
| 0.3 | 175.5 ± 0.8 | 8678 | 4 |
| 0.1 | 177.7 ± 0.7 | 26186 | 5 |
| 0.02 | 178.2 ± 0.7 | 130080 | 12 |
| 0.01 | 177.8 ± 0.6 | 264760 | 20 |

The coarsest cap sits about two combined standard errors low. The count has
converged at 0.1, so the default of 0.02 is safe here, and a tighter cap
only adds cost. `Nevery` at `ratecap` 0.01, so that the cap is not the
limit:

| `Nevery` | 1 | 2 | 5 | 10 | 20 | 50 | 100 |
|---|---|---|---|---|---|---|---|
| dynamic bonds | 181.6 | 181.7 | 183.9 | 182.8 | 181.0 | 180.4 | 177.8 |
| ± | 0.8 | 0.6 | 0.1 | 0.7 | 0.4 | 0.9 | 0.6 |
| `judged` | 0.01 | 0.02 | 0.05 | 0.09 | 0.16 | 0.31 | 0.36 |

`Nevery` 100 sits about 2 % below the band in which 1 to 20 scatter, which
the three seeds separate at four to five standard errors. `Nevery` 50 is
marginal, and 20 or shorter is safe. The residence warning appears at 20
and longer, so it comes before the bond count moves. The cost varies by a
factor of two across the row (19 to 44 seconds), and the subwindow count
hardly moves (258 000 to 267 000 at every `Nevery`), because at a tight cap
the rates set the subdivision.

Four things to take from these tables.

- The rates alone do not predict the answer. Both checks came back flat on
  one model and failed on the same model with rates twenty times higher.
  They take minutes, so run them.
- The two checks are independent. A tighter `ratecap` does nothing about
  the frozen window, and a shorter `Nevery` does nothing about the
  truncation inside a subwindow.
- `f_dyn[5]` against the number of windows shows how far the cap subdivides
  the window, before you sweep it.
- The residence warning is the check on `Nevery` that the fix makes during
  the run. When it appears, run check 1.

The frozen window matters most when the geometry changes while a bond
reacts (e.g., a pair that is pulled apart). No `ratecap` corrects for this,
and only a shorter `Nevery` does.

---

## 8. Running in parallel

Two settings matter, and both are about the communication cutoff.

**`exch` and `swap2` need a communication cutoff of at least twice their
`rc` plus the neighbour skin.** The departing partner of an exchange, or the
fourth participant of a swap, can be 2 `rc` from the atom whose owner has
to see the whole event, and the atoms move between two neighbour builds. The
fix stops at setup when the cutoff is shorter, so no candidate is lost at a
rank boundary. `in.parallel` only defines one `exch` rule at `rc` 1.25,
with a skin of 0.5, so it needs 3.0:

```bash
for cc in 2.8 3.0 4.4; do for np in 1 2; do
  mpirun -np $np lmp -in in.parallel -var ccut $cc -log par_${cc}_${np}.log
done; done
```

| `comm_modify cutoff` | 1 rank | 2 ranks |
|---|---|---|
| 2.8 | accepted | refused |
| 3.0 | accepted | accepted |
| 4.4 | accepted | accepted |

```
ERROR: Fix bond/kinetic needs a communication cutoff of at least 3: the
reach of its rules, 2.5 (2 rc of exch or swap2 in parallel), plus the
neighbor skin 0.5, so that every atom within that reach of an owned atom is
present at each window start.  Use comm_modify cutoff 3.01
```

One rank accepts 2.8, so make this check on the rank count of the
production runs.

**A managed bond must keep its 1-3 partners inside the cutoff too.** The fix
cannot check this at setup, because it depends on how far the bonds stretch
during the run. `in.hubspan` runs the same network with only `on` and `off`
rules on tips that hang off three-armed centres:

```bash
for cc in 2.3 2.8; do
  mpirun -np 2 lmp -in in.hubspan -var ccut $cc -log hub_${cc}.log
done
```

At 2.8 it runs, with 619 bonds after 464 formations and 277 dissociations.
At 2.3 it stops in the middle of the run:

```
ERROR: Fix bond/kinetic needs ghost atoms from further away (e.g. special
neighbor 265 of atom 647 is not present locally; step 6360, natoms 720,
1 rank(s) affected). A frequent cause is a 1-3 span through a multivalent
hub: two bonds of maximum thermal extension b_max place 1-3 partners up to
2 b_max apart, and the communication cutoff must cover that distance
```

An arm of length 1.0 plus a dynamic bond of length 1.05, both stretched,
span more than 2.3. The reaction cutoffs alone do not set
`comm_modify cutoff`: it must also cover the largest 1-3 span that the
topology can produce.

**2.8 is too short as well, and the failure is only rarer.** The `in.hubspan`
run is 4000 steps on two ranks. `in.network2d` with a cutoff of 2.8
completes its 100 time units on two and on four ranks, but with
`-var runtau 1000` on four ranks it stops at step 59930 with the same
error, where the same run at 4.4 completes. Smaller subdomains and longer
runs give a rare long span more chances to cross a boundary, so a short run
on a few ranks that survives says little about the cutoff.

**Choosing the cutoff from the longest bond.** A 1-3 pair is joined by two
bonds that meet at the atom between them, so it can sit as far apart as the
two bonds are long together, and the cutoff has to be at least twice the
longest bond that the run produces. A bond with a hard limit gives a bound
(e.g., FENE with R_max = 1.5 keeps a span under 3.0). A harmonic bond has
no limit, so measure it by adding

```
compute         bl all bond/local dist
fix             h all ave/histo 1 1 1 0.0 3.0 150 c_bl mode vector ave running
```

before the run and reading `f_h[4]`, the longest bond seen on any step,
after it. On this network it is 1.97 over the 100 time units of
`in.network2d` and 2.07 over 1000 time units, so twice the longest bond
reaches 4.14 and 4.4 covers it. Measure over a run as long as the
production run and at its highest temperature, because the longest bond
grows with both: at T = 2.0 the same network reaches 2.64 in 100 time
units, and 4.4 is too short there. Then take the largest of twice the
longest bond, twice any `exch` or `swap2` `rc` plus the skin, and every
reaction cutoff. The larger cutoff costs little, because the pair cutoff
and the skin stay the same and only the ghost shell grows.

`in.network2d` and `in.equilibrium` carry 4.4, and both complete on two and
on four ranks. In serial the value changes nothing: `in.network2d` gives
the same run at 2.8 and at 4.4, to the last digit of the energy audit. On
two and on four ranks it also gives the same run at both values, as long as
the run at 2.8 completes.

Two more points on parallel runs.

The random stream is keyed on the atom ids and the timestep, so it does
not depend on the decomposition. For identical candidate inputs, the event
logs on 1, 2 and 4 ranks are byte-identical (e.g., for this network frozen
after its equilibration, with `on`, `off` and `exch` rules, over 768
events). A moving simulation does not give the same bond history on another
rank count, because the floating-point sums over another decomposition make
the trajectories diverge: the 100 time units of `in.network2d` end with
179, 195 and 182 dynamic bonds on 1, 2 and 4 ranks. The same keying has a
consequence for replicates. Two runs that differ only in a rate share their
random numbers, so independent replicates need different `rngseed` values,
which is why `convergence.py` sweeps three of them.

The shell or `rc` of an `on` rule must not exceed the pairwise cutoff of
its two atom types, and the fix refuses a longer one at setup. An `exch` or
`swap2` `rc` has no such limit, because the fix bins the atoms itself for
these rules.

---

## 9. Before you trust a number

A checklist, in the order in which the failures happen.

1. The configure output lists `DYNBOND` under the enabled packages, and
   `lmp -h` lists `bond/kinetic`.
2. The `M` and `S` lines of the `rxlog` are the run you meant to launch.
3. The observable has reached a plateau inside the stretch you average over.
4. No channel is empty in the `elog`.
5. The realized per-candidate rate of each pathway matches its mean accepted
   event rate within the counting error.
6. `Nevery` halved does not move the observable beyond its error, and the
   run prints no residence warning.
7. `ratecap` tightened does not move it either.
8. The communication cutoff is at least twice the longest bond and twice any
   `exch` or `swap2` `rc` plus the skin, and the run was done on the rank
   count you intend to publish from, or the checks of section 8 were run
   there.
9. New bonds have room: `extra/bond/per/atom` and `extra/special/per/atom`
   in `read_data`.

## 10. Where to go next

| question | where |
|---|---|
| syntax, defaults and restrictions of every keyword | `doc/src/fix_bond_kinetic.rst`, as one HTML file in `docs/manual.html` |
| complete inputs, one per feature | `examples/dynbond/`, listed under "Complete inputs" on the command page |
| a vitrimer network with bond exchange, and a network with Fe(3+) coordination crosslinks | `examples/PACKAGES/dynbond/` |
| the detailed-balance check and the calibration of `mode equilibrium` | `tools/dynbond/` |
| the validation against published studies | the Validation section of the repository `README.md` |
