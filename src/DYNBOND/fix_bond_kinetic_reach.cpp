/* ----------------------------------------------------------------------
   LAMMPS - Large-scale Atomic/Molecular Massively Parallel Simulator
   https://www.lammps.org/, Sandia National Laboratories
   LAMMPS development team: developers@lammps.org

   Copyright (2003) Sandia Corporation.  Under the terms of Contract
   DE-AC04-94AL85000 with Sandia Corporation, the U.S. Government retains
   certain rights in this software.  This software is distributed under
   the GNU General Public License.

   See the README file in the top-level LAMMPS directory.
------------------------------------------------------------------------- */

/* ----------------------------------------------------------------------
   fix bond/kinetic: the reach of the atom types under newtype, narrowed
   for the departing and keeper roles of exch.

   In the full reach a map on the departing atom of an exch rule, or on
   the keeper of one without the keeper keyword, starts from every atom
   type, so after the closure every type reaches its target and whatever
   the target enables, and every bead's bound carries those rates.  But the
   departing atom and the keeper are the ends of a live bond of the rule's
   bond type b, so their types lie in E(b), the end types a bond of type b
   can carry: those of the bonds of the run's start, the itype and jtype of
   an on rule making b, the ktype of an exch rule of b (the attacker
   becomes an end), closed under conv (a conversion keeps its atoms) and
   under the reach (a bonded bead can be retyped).  In the narrowed reach
   these maps start from the types of E(b) only.  The reach and E depend on
   each other and are iterated to a fixed point.

   Inside a run only this fix may then change bonds or types: setup()
   keeps the full reach when another fix that can (bond/create,
   bond/react, bond/swap, atom/swap or a second bond/kinetic) is defined,
   and every window start checks the live bonds against E, stopping the run
   when another command has made one E does not hold.
------------------------------------------------------------------------- */

#include "fix_bond_kinetic.h"

#include "atom.h"
#include "comm.h"
#include "error.h"
#include "modify.h"
#include "update.h"
#include "utils.h"

#include <cstring>

using namespace LAMMPS_NS;

/* ----------------------------------------------------------------------
   the reach: an edge t -> T for every map whose source can be t, then the
   transitive closure.  The named type on on, off, conv and swap2; on exch
   the attacker is of ktype, the keeper of the keeper type when one is
   given, and otherwise the keeper and the departing atom are an end of a
   bond of the rule's type: any type when ends is null (the full reach),
   the types ends holds for that bond type otherwise (the narrowed reach)
------------------------------------------------------------------------- */

void FixBondKinetic::tc_build_reach(const std::vector<char> *ends)
{
  const int nt1 = atom_ntypes1;
  tc_reach.assign((size_t) nt1 * nt1, 0);
  for (int t = 1; t < nt1; t++) tc_reach[(size_t) t * nt1 + t] = 1;
  for (auto &ch : channels)
    for (const auto &p : ch.newtype) {
      for (int t = 1; t < nt1; t++) {
        bool src;
        if (p.first > 0) src = (t == p.first);
        else if (p.first == NT_ATTACKER) src = (t == ch.ktype);
        else if (p.first == NT_KEEPER && ch.keeper > 0) src = (t == ch.keeper);
        else src = !ends || (*ends)[(size_t) ch.btype * nt1 + t];
        if (src) tc_reach[(size_t) t * nt1 + p.second] = 1;
      }
    }
  for (int k = 1; k < nt1; k++)
    for (int a = 1; a < nt1; a++)
      if (tc_reach[(size_t) a * nt1 + k])
        for (int b = 1; b < nt1; b++)
          if (tc_reach[(size_t) k * nt1 + b]) tc_reach[(size_t) a * nt1 + b] = 1;
}

/* ----------------------------------------------------------------------
   setup(): narrow the reach for this run, or keep the full reach.  The
   ghost atoms are current here, so the far end of a bond is held.  The
   per-type tables of the modifiers read canreach() and are formed again.

   E only grows over the fix's life: a later setup() takes the union with
   the E it had, and once the reach was kept full it stays full, so a run
   split in two, or continued from a restart file (which carries E), takes
   the bound of the uninterrupted run
------------------------------------------------------------------------- */

// the fixes that can make bonds or change atom types during a run, the
// window then closed over their changes too, which E cannot know; a second
// fix bond/kinetic is checked by name
static const char *const WIDE_STYLES[] = {"^bond/create", "^bond/react", "^bond/swap",
                                          "^atom/swap",   "^mol/swap",   "^neighbor/swap",
                                          "^sgcmc",       "^deposit",    "^pour",
                                          "^gcmc"};
static const char *WIDE_LIST = "fix bond/create, bond/react, bond/swap, atom/swap, mol/swap, "
                               "neighbor/swap, sgcmc, deposit, pour, gcmc and a second fix "
                               "bond/kinetic";

void FixBondKinetic::tc_narrow_setup()
{
  tc_narrow = false;
  if (!tc_on || !tc_wide_src) return;

  // another fix that can make bonds or change atom types during the run:
  // the window would be closed over its changes too, which E cannot know
  const Fix *other = nullptr;
  for (const Fix *f : modify->get_fix_list()) {
    if (f == this) continue;
    bool wide = strcmp(f->style, "bond/kinetic") == 0;
    for (const char *w : WIDE_STYLES) wide = wide || utils::strmatch(f->style, w);
    if (wide) {
      other = f;
      break;
    }
  }
  if (other || tc_state == 2) {
    tc_state = 2;
    tc_build_reach(nullptr);
    mod_init();
    if (!tc_widelog && comm->me == 0) {
      if (other)
        utils::logmesg(lmp,
                       "Fix bond/kinetic {}: fix {} ({}) can make bonds or change atom types "
                       "during the run, so the departing and keeper maps of exch keep the "
                       "full reach, from every atom type, for the rest of this "
                       "fix's life.  The reach is narrowed only without {}\n",
                       id, other->id, other->style, WIDE_LIST);
      else
        utils::logmesg(lmp,
                       "Fix bond/kinetic {}: the run this fix continues kept the full "
                       "reach, so the departing and keeper maps of exch keep it\n",
                       id);
    }
    tc_widelog = true;
    return;
  }

  const int nbt = atom->nbondtypes, nt1 = atom_ntypes1;
  std::vector<int> loc((size_t) (nbt + 1) * nt1, 0), all(loc.size(), 0);
  auto mark = [&](int b, int t) {
    if (b < 1 || b > nbt) return;
    if (t < 1) {
      for (int u = 1; u < nt1; u++) loc[(size_t) b * nt1 + u] = 1;
    } else if (t < nt1) {
      loc[(size_t) b * nt1 + t] = 1;
    }
  };
  // the bonds of the run's start, each from the atom that stores it; a far
  // end this rank does not hold counts as every type
  int *type = atom->type;
  for (int i = 0; i < atom->nlocal; i++)
    for (int m = 0; m < atom->num_bond[i]; m++) {
      const int bt = abs(atom->bond_type[i][m]);
      const int j = atom->map(atom->bond_atom[i][m]);
      mark(bt, type[i]);
      mark(bt, (j >= 0) ? type[j] : -1);
    }
  // what this fix can join to a bond of a type
  for (const Channel &ch : channels) {
    if (ch.ctype == CHAN_ON) {
      mark(ch.btype, ch.itype);
      mark(ch.btype, ch.jtype);
    } else if (ch.ctype == CHAN_EXCH) {
      mark(ch.btype, ch.ktype);
    } else if (ch.ctype == CHAN_SWAP2 && !ch.allow.empty()) {
      // a cross-type swap with a table joins each type to its table's
      // types; without one the two types unite below
      for (const auto &e : ch.allow) {
        mark(e[2], e[0]);
        mark(e[2], e[1]);
      }
    }
  }
  MPI_Allreduce(loc.data(), all.data(), (int) loc.size(), MPI_INT, MPI_MAX, world);
  std::vector<char> ends(all.begin(), all.end());
  // E only grows: the union with the E of the earlier runs of this fix, or
  // of the run a restart file continues
  if (tc_state == 1 && tc_ends.size() == ends.size())
    for (size_t k = 0; k < ends.size(); k++) ends[k] = ends[k] || tc_ends[k];
  auto E = [&](int b, int t) -> char & { return ends[(size_t) b * nt1 + t]; };

  // the reach from these ends, and the ends closed under conv and the
  // reach, until neither grows
  while (true) {
    tc_build_reach(&ends);
    bool grew = false;
    for (const Channel &ch : channels) {
      // a conversion, or a cross-type swap without a table, which moves a
      // bond of one type onto the ends of the other
      int bo = 0;
      if (ch.ctype == CHAN_CONV) bo = ch.bt_to;
      else if (ch.ctype == CHAN_SWAP2 && ch.cross() && ch.allow.empty()) bo = ch.btype2;
      if (bo)
        for (int t = 1; t < nt1; t++)
          if (E(ch.btype, t) != E(bo, t)) {
            E(ch.btype, t) = E(bo, t) = 1;
            grew = true;
          }
    }
    for (int b = 1; b <= nbt; b++)
      for (int t = 1; t < nt1; t++)
        if (E(b, t))
          for (int u = 1; u < nt1; u++)
            if (!E(b, u) && canreach(t, u)) {
              E(b, u) = 1;
              grew = true;
            }
    if (!grew) break;
  }
  tc_ends = ends;
  tc_state = 1;
  tc_narrow = true;
  mod_init();
}

/* ----------------------------------------------------------------------
   window start: every live managed bond ends on types E holds for its
   bond type.  This fix's own events keep that by construction, so a bond
   that does not was made, or an end retyped, by another command during the
   run, and the narrowed bound would not cover what follows from it
------------------------------------------------------------------------- */

void FixBondKinetic::tc_ends_check()
{
  if (!tc_narrow) return;
  const int nt1 = atom_ntypes1;
  int *type = atom->type;
  tagint *tag = atom->tag;
  for (int i = 0; i < atom->nlocal; i++)
    for (int m = 0; m < npartner[i]; m++) {
      const int bt = partner_btype[i][m];
      if (!managed_btype[bt]) continue;
      const int j = atom->map(partner_tag[i][m]);
      const int bad = !tc_ends[(size_t) bt * nt1 + type[i]]
          ? type[i]
          : (j >= 0 && !tc_ends[(size_t) bt * nt1 + type[j]]) ? type[j] : 0;
      if (bad)
        error->one(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic: at step {} the bond {}-{} of type {} ends on atom type "
                   "{}, which no bond of that type could carry under this fix's rules and "
                   "the bonds of its runs so far.  Another fix or command made the bond or retyped its "
                   "end during the run (a fix external callback, for example), and "
                   "the reach of the newtype "
                   "maps on the departing and keeper roles of exch, narrowed "
                   "to the end types of each bond type, does not cover it.  The reach stays "
                   "full with {} defined",
                   update->ntimestep, tag[i], partner_tag[i][m], bt, bad, WIDE_LIST);
    }
}
