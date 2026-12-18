# DYNBOND: rate-based dynamic bonds in LAMMPS

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25395445.svg)](https://doi.org/10.5281/zenodo.25395445)

DYNBOND (`fix bond/kinetic`, version 0.1.0) is a LAMMPS package for
polymer networks with dynamic bonds (e.g., exchangeable crosslinks in
vitrimers and reversible stickers in associating networks). Bond
formation, breaking, exchange, conversion, and two-bond swaps are
stochastic events with rates in inverse time.

The bonding fixes of LAMMPS
([`fix bond/create`](https://docs.lammps.org/fix_bond_create.html),
[`fix bond/break`](https://docs.lammps.org/fix_bond_break.html), and
[`fix bond/swap`](https://docs.lammps.org/fix_bond_swap.html)) change the
topology with a probability per check, such that the kinetics depend on
the check interval. In DYNBOND, the rate is the input. The kinetics are
independent of the check interval if the interval is short compared with
(i) the reaction times and (ii) the residence time of a candidate pair
within reach, and the fix checks both conditions during the run.

```
fix dyn all bond/kinetic 20 rngseed 84297 temp target 1.0 mode gate &
    on   btype 2 itype 3 jtype 4 gate 1.05 1.25 A 0.5  n 0 Ea 6.0 maxbond 1 3 &
    off  btype 2                 A 2.0e-2 n 0 Ea 11.0 bell 0.4 &
    exch btype 2 ktype 4 rc 1.25 A 0.1    n 0 Ea 8.0
```

## Features

| Rule | Event |
|---|---|
| `on` | A + B → A-B within a cutoff or a shell, with a bond cap per site |
| `off` | A-B → A + B, with an optional Bell factor and parallel pathways |
| `exch` | A-B + C → A-C + B |
| `conv` | A-B changes its bond type |
| `swap2` | A-B + C-D → A-C + B-D |

| Setting | Options |
|---|---|
| rate law | An Arrhenius law with a Bell factor, or an expression or a table in temperature, prescribed pressure, or time. An expression can also read the pair separation and the bond counts. |
| rate modifiers | coordination of a site (`coord`), a per-atom state (`state`), nearby beads and bonds (`catalyst`, `coop`), orientation of the two ends (`director`, `orient`) |
| `mode` | `direct`: the input rate is the event rate. `gate`: a bond switches inside a shell where the bonded and nonbonded energies are equal. `metropolis`: an event is accepted with the Metropolis criterion on its energy change. `equilibrium`: all rates follow from one free-energy target, such that detailed balance holds. |
| `solver` | `subcycle` for production runs, and `ssa`, which is exact at frozen geometry and serves as the reference |
| checks | `ratecap` sets the subwindow from the fastest rate (default 0.02), and `residence` warns when a candidate pair does not stay within reach long enough |
| topology | Angle, dihedral, and improper terms are added and removed with the bonds, the atom types can change at an event (`newtype`), and ring closure and ring opening can be separate events (`unit`, `class`). |
| output | an event log (`elog`, `rxlog`) and the accumulated energy change of the events (fix scalar) |

The command page is
[`doc/src/fix_bond_kinetic.rst`](doc/src/fix_bond_kinetic.rst), and
[`docs/manual.html`](docs/manual.html) is the same page as a single HTML
file. [`docs/tutorial/`](docs/tutorial/) goes from the first run to a
network model, the choice of mode and solver, and parallel runs.

## Validation

We validated the fix against eight published studies covering sticker
melts (Hoy and Fredrickson), patchy colloids (Wilcoxson et al.),
linker-mediated networks (Lei et al.), catch bonds (Pereverzev et al.),
vitrimers (Xia et al.; Branham-Ferrari et al.), and the stress relaxation
of reversible networks (Wagner and Silberstein; Parada and Zhao). The fix
reproduces the published equilibrium constants, bond lifetimes, and
exchange times with deviations that are typically below 10 %. In a
vitrimer network, the realized exchange rate follows the input rate within
about 3 % over nearly three orders of magnitude.

## Installation

The repository holds the package with the folder structure of a LAMMPS
checkout, so the installation is a copy:

```bash
git clone https://github.com/lammps/lammps.git
git clone https://github.com/keten-group/dynbond.git
cp -r dynbond/src/DYNBOND                  lammps/src/
cp    dynbond/doc/src/fix_bond_kinetic.rst lammps/doc/src/
cp -r dynbond/examples/dynbond             lammps/examples/
cp -r dynbond/examples/PACKAGES/dynbond    lammps/examples/PACKAGES/
cp -r dynbond/tools/dynbond                lammps/tools/

# add DYNBOND to the package list of CMake
sed -i '/^  DRUDE$/a\  DYNBOND' lammps/cmake/CMakeLists.txt

cd lammps && mkdir build && cd build
cmake -D PKG_DYNBOND=on -D PKG_MOLECULE=on ../cmake
cmake --build . -j
```

The package and its examples need `MOLECULE`, and the `dipole` director
also needs `DIPOLE`. No external library is required. We developed the
package with the LAMMPS development version of 4 July 2026 (commit
`4db85d8`).

The configure output must list `DYNBOND` under `Enabled packages`. Without
the `sed` line, CMake ignores `PKG_DYNBOND` and builds an `lmp` without the
fix. After the build, `./lmp -h | grep bond/kinetic` confirms that the fix
is in the executable.

## Repository

| Path | Content |
|---|---|
| `src/DYNBOND/` | source of the package |
| `doc/src/fix_bond_kinetic.rst` | command page (syntax, defaults, examples, restrictions) |
| `docs/manual.html` | the command page as a single HTML file |
| `docs/tutorial/` | tutorial with its inputs |
| `examples/dynbond/` | inputs for rate laws from expressions and tables, the equilibrium mode, the five rules, and two-dimensional demonstrations |
| `examples/PACKAGES/dynbond/` | a vitrimer network with bond exchange and a network with Fe(3+) coordination crosslinks |
| `tools/dynbond/` | detailed-balance check (`dbcheck.py`) and calibration of the equilibrium mode (`calibrate_gb.py`) |

## Citation

If you use DYNBOND, please cite it with the metadata in
[`CITATION.cff`](CITATION.cff) (GitHub shows it under "Cite this
repository").

## License

DYNBOND is distributed under the GNU General Public License v2 (see
`LICENSE`), the license of LAMMPS. It is not part of an official LAMMPS release.
LAMMPS is a trademark of Sandia Corporation (see
[lammps.org](https://www.lammps.org)).
