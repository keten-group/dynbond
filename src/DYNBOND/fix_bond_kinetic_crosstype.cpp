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
   fix bond/kinetic: a two-bond exchange between two bond types.

   swap2 btype B1 B2 ... [allow I J B ...] takes one bond of type B1 and one
   of type B2 and makes one of each, so the count of every bond type is
   kept.  Each admitted product matching offers every admitted assignment
   of the two types to its two product edges, and each (matching,
   assignment) is a distinct exit at the rule's rate.  An edge, removed or
   made, must pass itype/jtype as on a one-type rule, and with a table also
   the table of its own type.  Without a table both assignments pass.

   The candidate list holds one entry per (matching, assignment), so every
   loop over it counts exits: the live counts, the residence lists and the
   per-site sets.  The type of t1-t3 joins the clock key, the tentative
   identity and the dedup key on a cross-type rule only; the keys of a
   one-type rule do not hold it.

   The bound multiplies the rule's rate by its assignment factor: 2 when
   some atom-type pair admits both types, so that both assignments of one
   matching can pass, and 1 otherwise.
------------------------------------------------------------------------- */

#include "fix_bond_kinetic.h"

#include "atom.h"
#include "error.h"

#include <algorithm>
#include <string>

using namespace LAMMPS_NS;

/* ----------------------------------------------------------------------
   the type the other edge of a pair takes: on a cross-type rule the type
   that is not b, on a one-type rule b itself
------------------------------------------------------------------------- */

int FixBondKinetic::swap2_other(int rule, int b) const
{
  const Channel &ch = channels[rule];
  if (!ch.cross()) return b;
  return (b == ch.btype) ? ch.btype2 : ch.btype;
}

/* ----------------------------------------------------------------------
   may an edge of bond type b join atom types ta and tb under swap2 rule
   ch?  itype/jtype on every edge, then the table of type b when there is
   one
------------------------------------------------------------------------- */

bool FixBondKinetic::swap2_edge_ok(const Channel &ch, int ta, int tb, int b) const
{
  if (ch.itype > 0 &&
      !((ta == ch.itype && tb == ch.jtype) || (ta == ch.jtype && tb == ch.itype)))
    return false;
  if (ch.allow.empty()) return true;
  const int lo = std::min(ta, tb), hi = std::max(ta, tb);
  for (const auto &e : ch.allow)
    if (e[2] == b && e[0] == lo && e[1] == hi) return true;
  return false;
}

/* ----------------------------------------------------------------------
   the same through canreach(): could atoms now of types ta and tb join an
   edge of type b at some type each can take inside the window
------------------------------------------------------------------------- */

bool FixBondKinetic::swap2_reach_ok(const Channel &ch, int ta, int tb, int b) const
{
  auto pair = [&](int i, int j) {
    return (canreach(ta, i) && canreach(tb, j)) || (canreach(ta, j) && canreach(tb, i));
  };
  if (ch.itype > 0 && !pair(ch.itype, ch.jtype)) return false;
  if (ch.allow.empty()) return true;
  for (const auto &e : ch.allow)
    if (e[2] == b && pair(e[0], e[1])) return true;
  return false;
}

/* ----------------------------------------------------------------------
   the assignments one matching of rule ch can offer at most: 1 on a
   one-type rule.  On a cross-type rule both assignments of a matching pass
   only if each product edge admits both types at the types its atoms have
   at that instant, so 2 when some atom-type pair admits both, 1 otherwise.
   That test is sufficient for 2 (it does not ask whether both edges of one
   matching can admit both at once) and exact for 1.  The factor is a
   property of the table over every atom-type pair, which holds every type
   an atom can carry at any instant, so it stays valid across a newtype
   change inside the window; canreach() would only loosen it
------------------------------------------------------------------------- */

int FixBondKinetic::swap2_factor(const Channel &ch) const
{
  if (!ch.cross()) return 1;
  if (ch.allow.empty()) return 2;
  const int nt = atom->ntypes;
  for (int ta = 1; ta <= nt; ta++)
    for (int tb = ta; tb <= nt; tb++)
      if (swap2_edge_ok(ch, ta, tb, ch.btype) && swap2_edge_ok(ch, ta, tb, ch.btype2))
        return 2;
  return 1;
}

/* ----------------------------------------------------------------------
   the refusals that need the whole command, after every rule is parsed
------------------------------------------------------------------------- */

void FixBondKinetic::swap2_cross_check()
{
  any_cross = false;
  for (const Channel &ch : channels)
    if (ch.ctype == CHAN_SWAP2 && ch.cross()) any_cross = true;
  if (!any_cross) return;

  // a Bell factor reads the frozen tension of one bond type, and a swap
  // inside the window can move a bond onto the other's potential, as a
  // conversion does
  for (const Channel &ch : channels) {
    bool bell = ch.bellx != 0.0;
    for (const auto &p : ch.paths) bell = bell || p.bellx != 0.0;
    if (bell)
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic swap2 rules between two bond types cannot be combined "
                 "with a bell factor: the frozen bond tension refers to one bond type");
  }
}
