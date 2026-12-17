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
   fix bond/kinetic: an exchange whose attacker already carries a bond.

   exch btype B ktype K rc RC [keeper I] maxbond MC admits an attacker C
   carrying fewer than MC managed bonds, of any managed type.  The event
   removes A-B and makes A-C and nothing else: C keeps every bond it has,
   so A keeps its degree, B loses one and C gains one.  Without the keyword
   MC is 1, a free attacker.

   Three places admit an attacker, and all call exch_att_ok(): the build of
   the exchange candidates, the live check of the subcycle pass, and the
   live candidate counts.  A C already bonded to A by a managed bond is
   skipped explicitly, which a free attacker never needed.

   The bound: nmax(a), the most managed bonds a can carry inside the
   window, takes the largest MC of the exch rules whose ktype a can reach,
   with an on cap or without one, and so does the d_max of the rate
   modifiers.  The entropy reverse admits the departing atom as an
   attacker of a rule when it carries fewer than that rule's MC bonds
   after the event, and the forward total counts a rule only when the
   attacker carries fewer than its MC before it.
------------------------------------------------------------------------- */

#include "fix_bond_kinetic.h"

#include "atom.h"
#include "comm.h"
#include "error.h"

#include <string>

using namespace LAMMPS_NS;

/* ----------------------------------------------------------------------
   may atom c (local index) attack a bond of the keeper with tag ta under
   exch rule ch, at the live state?  Fewer than MC managed bonds, and none
   of them to the keeper
------------------------------------------------------------------------- */

bool FixBondKinetic::exch_att_ok(const Channel &ch, int c, tagint ta) const
{
  if (live_np[c] >= ch.xmaxbond) return false;
  // with MC 1 the attacker is free, so it holds no bond to the keeper
  if (ch.xmaxbond > 1)
    for (int m = 0; m < live_np[c]; m++)
      if (live_tag[c][m] == ta) return false;
  return true;
}

/* ----------------------------------------------------------------------
   the largest attacker cap of the exch rules whose ktype type t can
   reach: the most bonds t can carry through exchanges alone.  0 when t
   attacks under no rule
------------------------------------------------------------------------- */

int FixBondKinetic::exch_mcmax(int t) const
{
  int mc = 0;
  for (const Channel &ch : channels)
    if (ch.ctype == CHAN_EXCH && canreach(t, ch.ktype)) mc = MAX(mc, ch.xmaxbond);
  return mc;
}

/* ----------------------------------------------------------------------
   constructor: an attacker cap above every on cap of the attacker's type
   is accepted with a warning outside mode equilibrium, since a kinetic
   model may want exchange to reach valences formation cannot
------------------------------------------------------------------------- */

void FixBondKinetic::exch_cap_setup()
{
  if (mode == MODE_EQUIL || comm->me != 0) return;
  for (int c = 0; c < (int) channels.size(); c++) {
    const Channel &ch = channels[c];
    if (ch.ctype != CHAN_EXCH || !ch.xmaxbond_set) continue;
    int cap = -1;
    bool any = false, unlimited = false;
    for (const Channel &on : channels) {
      if (on.ctype != CHAN_ON) continue;
      if (on.itype == ch.ktype) {
        any = true;
        if (on.imaxbond == 0) unlimited = true;
        cap = MAX(cap, on.imaxbond);
      }
      if (on.jtype == ch.ktype) {
        any = true;
        if (on.jmaxbond == 0) unlimited = true;
        cap = MAX(cap, on.jmaxbond);
      }
    }
    if (any && !unlimited && ch.xmaxbond > cap)
      error->warning(FLERR,
                     "Fix bond/kinetic exch rule {} admits attackers of type {} with up to {} "
                     "managed bonds after the exchange, above the largest on cap {} of that "
                     "type.  Exchanges can then give it valences formation cannot",
                     c, ch.ktype, ch.xmaxbond, cap);
  }
}

/* ----------------------------------------------------------------------
   mode equilibrium: may the on rule's caps differ from 1 1?  Only
   with exch rules alone besides on and off, one managed bond type, finite
   caps, and every exch rule's MC equal to the on cap of its ktype end.
   Returns the first condition that fails, or an empty string
------------------------------------------------------------------------- */

std::string FixBondKinetic::eq_cap_relax(int onrow, int nmt) const
{
  const Channel &on = channels[onrow];
  bool exch = false;
  for (const Channel &ch : channels) {
    if (ch.ctype == CHAN_CONV) return "a conv rule is present";
    if (ch.ctype == CHAN_SWAP2) return "a swap2 rule is present";
    if (ch.ctype == CHAN_EXCH) exch = true;
  }
  if (nmt > 1) return "two bond types are managed";
  if (!exch) return "there is no exch rule";
  if (on.imaxbond == 0 || on.jmaxbond == 0)
    return "the on rule leaves a valence unlimited (maxbond 0)";
  return "";
}

/* ----------------------------------------------------------------------
   mode equilibrium: the attacker cap of every exch rule must equal the on
   cap of its ktype end, or the reverse of an exchange from a departing
   atom at that cap would not exist.  With maxbond 1 1 that is MC 1
------------------------------------------------------------------------- */

void FixBondKinetic::eq_cap_check(int onrow) const
{
  const Channel &on = channels[onrow];
  for (int c = 0; c < (int) channels.size(); c++) {
    const Channel &ch = channels[c];
    if (ch.ctype != CHAN_EXCH) continue;
    const int capk = (ch.ktype == on.itype) ? on.imaxbond : on.jmaxbond;
    if (ch.xmaxbond != capk)
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic mode equilibrium: exch rule {} admits attackers below "
                 "maxbond {}, but the on rule caps its ktype end {} at {}.  The reverse of "
                 "an exchange needs the two equal",
                 c, ch.xmaxbond, ch.ktype, capk);
  }
}
