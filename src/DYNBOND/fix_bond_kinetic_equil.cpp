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
   fix bond/kinetic: mode equilibrium with type change.

   With newtype the state is the positions, the bond graph and the atom
   types.  The construction needs the target exp(-Phi/kT) to be a function
   of the state and every move to have its reverse.  Both hold when the
   types are a function of the graph: a reactive site has its free type,
   the on rule's itype or jtype, and one bound type per managed bond type,
   the on map's image for the formation type and its image under the
   conversions for the other.  Each rule's map must then be exactly the
   change its move makes:

     on b, off b          free to bound(b), and back
     conv b1 to b2        bound(b1) to bound(b2), and back
     exch b               departing to free, attacker to bound(b), no keeper map
     swap2 b              none

   Then Phi(q, G) = U(q, G, tau(G)) + sum_b g_b N_b(G), with no new input
   (a free energy of the retyping is per bond, so g_b absorbs it), and the
   reverse of every move is the paired rule, whose map restores the types.
   The forward dU is the topology term at the old types plus the type term
   at the new topology, and the reverse goes round the same square the other
   way, so dPhi_yx = -dPhi_xy to rounding, not bitwise.
------------------------------------------------------------------------- */

#include "fix_bond_kinetic.h"

#include "atom.h"
#include "comm.h"
#include "error.h"
#include "force.h"
#include "pair.h"

#include <cmath>
#include <set>

using namespace LAMMPS_NS;

/* ----------------------------------------------------------------------
   setup warning: a pair energy that is not zero at its cutoff.  The
   dynamics samples the potential whose gradient is the force, the event
   rates book the energy single() returns, and the two differ by that value
   inside the cutoff, so the run samples exp(-Phi/kT) only up to it.  It
   matters for the pairs whose 1-2 weight a move switches (when that weight
   is not 1) and, with newtype, for every pair a retyped bead takes part
   in.  One line per pair type, the count of the rest last
------------------------------------------------------------------------- */

void FixBondKinetic::eq_cutoff_warning()
{
  if (eq_rc_warned || !force->pair || comm->me != 0) return;
  eq_rc_warned = true;
  const int nt = atom->ntypes;
  std::set<int> react = {eq_itype, eq_jtype};
  if (eq_tc)
    for (int b = 1; b <= atom->nbondtypes; b++)
      if (eq_bnd_i[b] > 0) {
        react.insert(eq_bnd_i[b]);
        react.insert(eq_bnd_j[b]);
      }
  std::set<std::pair<int, int>> pairs;
  if (force->special_lj[1] != 1.0)
    for (int a : react)
      for (int b : react) pairs.insert({MIN(a, b), MAX(a, b)});
  // with 1-3 or 1-4 weights other than 1 a move re-weights pairs of any
  // types within three bonds of it
  if (sp_on)
    for (int a = 1; a <= nt; a++)
      for (int b = a; b <= nt; b++) pairs.insert({a, b});
  if (tc_on) {
    std::set<int> mapped = react;
    for (const Channel &ch : channels)
      for (const auto &p : ch.newtype) {
        if (p.first > 0) mapped.insert(p.first);
        mapped.insert(p.second);
      }
    for (int a : mapped)
      for (int b = 1; b <= nt; b++) pairs.insert({MIN(a, b), MAX(a, b)});
  }
  const double kT = kB * t_target;
  std::vector<std::string> lines;
  for (const auto &ab : pairs) {
    const double cs = force->pair->cutsq[ab.first][ab.second];
    if (!(cs > 0.0)) continue;
    double ff;
    const double e =
        force->pair->single(0, 0, ab.first, ab.second, cs * (1.0 - 1.0e-12), 1.0, 1.0, ff);
    if (std::isfinite(e) && std::fabs(e) > 1.0e-6 * kT)
      lines.push_back(fmt::format(
          "Fix bond/kinetic mode equilibrium: the pair energy of atom types {} {} at its "
          "cutoff {:.6g} is {:.6g} ({:.3g} kT).  The dynamics samples the potential whose "
          "gradient is the force and the hazards book the energy the pair style returns, so "
          "the run samples exp(-Phi/kT) only up to that step.  Use pair_modify shift yes",
          ab.first, ab.second, std::sqrt(cs), e, e / kT));
  }
  const size_t nshow = 10;
  for (size_t q = 0; q < lines.size() && q < nshow; q++) error->warning(FLERR, lines[q]);
  if (lines.size() > nshow)
    error->warning(FLERR,
                   "Fix bond/kinetic mode equilibrium: {} further pair types have a nonzero "
                   "pair energy at their cutoff",
                   lines.size() - nshow);
}

/* ----------------------------------------------------------------------
   the table of free and bound types, checked against every rule's map
------------------------------------------------------------------------- */

void FixBondKinetic::eq_type_table(int onrow, int offrow, int ftype)
{
  static const char *kind[] = {"on", "off", "exch", "conv", "swap2"};
  const int nbt = atom->nbondtypes, nt = atom->ntypes;
  const Channel &on = channels[onrow], &off = channels[offrow];
  eq_tc = true;
  // the table reads a site's type as bonded or free, which holds only with
  // one managed bond per site.  Other caps, which this mode admits with
  // exch rules alone, are refused here before that test
  if (on.imaxbond != 1 || on.jmaxbond != 1)
    error->all(FLERR, Error::NOLASTLINE,
               "Fix bond/kinetic mode equilibrium with newtype requires maxbond 1 1 on the "
               "on rule (got {} {}): with newtype a site's type says whether it is bonded, "
               "which needs one managed bond per site",
               on.imaxbond, on.jmaxbond);
  eq_bnd_i.assign(nbt + 1, 0);
  eq_bnd_j.assign(nbt + 1, 0);
  eq_freeof.assign(nt + 1, 0);

  // the bound types of the formation type, then of the types conversions
  // reach (at most one more managed type in this mode)
  eq_bnd_i[ftype] = nt_by_type(on, eq_itype);
  eq_bnd_j[ftype] = nt_by_type(on, eq_jtype);
  for (bool grew = true; grew;) {
    grew = false;
    for (const Channel &cv : channels)
      if (cv.ctype == CHAN_CONV && eq_bnd_i[cv.btype] > 0 && eq_bnd_i[cv.bt_to] == 0) {
        eq_bnd_i[cv.bt_to] = nt_by_type(cv, eq_bnd_i[cv.btype]);
        eq_bnd_j[cv.bt_to] = nt_by_type(cv, eq_bnd_j[cv.btype]);
        grew = true;
      }
  }

  auto refuse = [&](int q, const std::string &what) {
    error->all(FLERR, Error::NOLASTLINE,
               "Fix bond/kinetic mode equilibrium with newtype: {} rule {} {}.  In this mode "
               "the atom types must be a function of the bond graph, a free type for an "
               "unbonded site and a bound type per managed bond type, so that every move "
               "has its reverse",
               kind[channels[q].ctype], q, what);
  };

  // off maps the bound types of its bond type back to the free ones
  for (int s = 0; s < 2; s++) {
    const int fr = s ? eq_jtype : eq_itype;
    const int bd = s ? eq_bnd_j[ftype] : eq_bnd_i[ftype];
    if (nt_by_type(off, bd) != fr)
      refuse(offrow, fmt::format("maps type {} to {}, but the on rule makes {} of {}, so the "
                                 "dissociation must give {} back",
                                 bd, nt_by_type(off, bd), bd, fr, fr));
  }
  // every conversion maps the bound types of its two bond types onto each
  // other, in both directions
  for (int q = 0; q < (int) channels.size(); q++) {
    const Channel &cv = channels[q];
    if (cv.ctype != CHAN_CONV) continue;
    for (int s = 0; s < 2; s++) {
      const int from = s ? eq_bnd_j[cv.btype] : eq_bnd_i[cv.btype];
      const int to = s ? eq_bnd_j[cv.bt_to] : eq_bnd_i[cv.bt_to];
      if (nt_by_type(cv, from) != to)
        refuse(q, fmt::format("maps type {} to {}, but a site bonded by type {} has type {} "
                              "and by type {} type {}",
                              from, nt_by_type(cv, from), cv.btype, from, cv.bt_to, to));
    }
  }
  // exch: the departing atom becomes free, the attacker bound, the keeper
  // stays as it is
  for (int q = 0; q < (int) channels.size(); q++) {
    const Channel &ch = channels[q];
    if (ch.ctype == CHAN_SWAP2 && !ch.newtype.empty())
      refuse(q, "carries newtype, but a swap keeps every site bonded by the same bond type, "
                "so no type may change");
    if (ch.ctype != CHAN_EXCH) continue;
    const int k = ch.ktype;
    if (k != eq_itype && k != eq_jtype) continue;    // refused by the caller, with its message
    const int bk = (k == eq_itype) ? eq_bnd_i[ch.btype] : eq_bnd_j[ch.btype];
    for (const auto &p : ch.newtype)
      if (p.first == NT_KEEPER)
        refuse(q, "maps the keeper, which keeps its bond and so its type");
    if (nt_by_role(ch, NT_DEPARTING, bk) != k)
      refuse(q, fmt::format("leaves the departing atom of type {} as {}, but a released site "
                            "is free and has type {}: give newtype departing {}",
                            bk, nt_by_role(ch, NT_DEPARTING, bk), k, k));
    if (nt_by_role(ch, NT_ATTACKER, k) != bk)
      refuse(q, fmt::format("leaves the attacker of type {} as {}, but a site bonded by type "
                            "{} has type {}: give newtype attacker {}",
                            k, nt_by_role(ch, NT_ATTACKER, k), ch.btype, bk, bk));
  }

  // the free and bound types of the two species must not meet, or a type
  // would not say which site it is and whether it is bonded
  eq_freeof[eq_itype] = eq_itype;
  eq_freeof[eq_jtype] = eq_jtype;
  for (int b = 1; b <= nbt; b++) {
    if (eq_bnd_i[b] == 0) continue;
    for (int s = 0; s < 2; s++) {
      const int fr = s ? eq_jtype : eq_itype;
      const int bd = s ? eq_bnd_j[b] : eq_bnd_i[b];
      if (eq_freeof[bd] > 0 && eq_freeof[bd] != fr)
        refuse(onrow, fmt::format("makes type {} the type of a site of free type {} bonded by "
                                  "type {}, which is already a type of the site of free type {}",
                                  bd, fr, b, eq_freeof[bd]));
      eq_freeof[bd] = fr;
    }
  }
}

/* ----------------------------------------------------------------------
   gcount: the count table of a type ends at the on cap of its end, so an
   atom of that type that starts above the cap would carry bonds with no
   offset.  Refused at every setup, as the domain checks are
------------------------------------------------------------------------- */

void FixBondKinetic::eq_count_check()
{
  build_partner_lists();
  const int nlocal = atom->nlocal;
  int *type = atom->type;
  tagint bad[3] = {0, 0, 0};    // atom, its count, its type
  for (int i = 0; i < nlocal && bad[0] == 0; i++) {
    const int t = type[i];
    if (t >= (int) eq_dk.size() || eq_dk[t].empty()) continue;
    int nm = 0;
    for (int m = 0; m < npartner[i]; m++)
      if (managed_btype[partner_btype[i][m]]) nm++;
    if (nm > (int) eq_dk[t].size()) {
      bad[0] = atom->tag[i];
      bad[1] = nm;
      bad[2] = t;
    }
  }
  tagint all[3];
  MPI_Allreduce(bad, all, 3, MPI_LMP_TAGINT, MPI_MAX, world);
  if (all[0] > 0) {
    // the reductions of the three fields may come from different atoms, so
    // the message names the atom of the rank that holds the largest tag
    tagint mine[3] = {0, 0, 0};
    if (bad[0] == all[0]) {
      mine[0] = bad[0];
      mine[1] = bad[1];
      mine[2] = bad[2];
    }
    MPI_Allreduce(mine, all, 3, MPI_LMP_TAGINT, MPI_MAX, world);
    error->all(FLERR, Error::NOLASTLINE,
               "Fix bond/kinetic gcount: atom {} of type {} starts with {} managed bonds, above "
               "the on cap {}, where its count table ends.  The initial graph must lie within "
               "the caps",
               all[0], all[2], all[1], eq_dk[all[2]].size());
  }
}
