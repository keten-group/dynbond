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
   fix bond/kinetic: live counts in rate expressions.

   A rate expression (rate, lograte, barrier) may read

     nbK   the live managed bonds of bond type K
     ncQ   the candidates of rule Q, rules numbered from 0 in command order
     nc    the candidates of the rule the expression belongs to

   as global integers, the same on every rank.  A candidate of rule Q is one
   that rule Q would give its rate to at that state, whatever the rate: the
   row that matches first, with its shell, caps, coord and state, as the
   residence diagnostic lists them.  Each is counted once, by the owner of
   its smallest atom id.

   The counts are live: read at every enumeration of the ssa solver and at
   the start of every subwindow of the subcycle solver, so a per-move
   scheme is exact.  The subcycle window bound is built with each counting
   rule at its last known rate g_hat, and every subwindow is cut to that
   bound times rho = max(1, g / g_hat) with g the rate at its start.  A
   count-reading rule is evaluated only while it has a candidate.
------------------------------------------------------------------------- */

#include "fix_bond_kinetic.h"

#include "atom.h"
#include "comm.h"
#include "error.h"
#include "force.h"
#include "update.h"

#include <cmath>
#include <cstring>

using namespace LAMMPS_NS;

static constexpr double CBIG = 1.0e300;

/* ----------------------------------------------------------------------
   constructor, once every rule is parsed: which slots read counts, and
   whether every count they name exists
------------------------------------------------------------------------- */

void FixBondKinetic::counts_setup()
{
  const int nrule = (int) channels.size();
  slot_counts.assign(npathslot, 0);
  slot_reads_nc.assign(npathslot, 0);
  slot_rule.assign(npathslot, -1);
  slot_ghat.assign(npathslot, 0.0);
  slot_glast.assign(npathslot, 0.0);
  any_count = false;
  for (int c = 0; c < nrule; c++) {
    const Channel &ch = channels[c];
    const int np = ch.paths.empty() ? 1 : (int) ch.paths.size();
    for (int q = 0; q < np; q++) {
      const int slot = pathslot(c, ch.paths.empty() ? -1 : q);
      slot_rule[slot] = c;
      const RateSourceNS::Source &src = ch.paths.empty() ? ch.src : ch.paths[q].src;
      if (src.kind == RateSourceNS::SRC_ARRHENIUS || src.use_table) continue;
      if (!src.expr.uses_counts()) continue;
      std::vector<int> nbk, ncq;
      bool self = false;
      src.expr.count_refs(nbk, ncq, self);
      for (int k : nbk) {
        if (k < 1 || k > atom->nbondtypes)
          error->all(FLERR, Error::NOLASTLINE,
                     "Fix bond/kinetic rule {} expression \"{}\" reads nb{}, but there is no "
                     "bond type {}",
                     c, src.expr.source(), k, k);
        if (!managed_btype[k])
          error->all(FLERR, Error::NOLASTLINE,
                     "Fix bond/kinetic rule {} expression \"{}\" reads nb{}, but no rule "
                     "manages bond type {}, so its count never changes.  Write the number",
                     c, src.expr.source(), k, k);
      }
      for (int r : ncq)
        if (r < 0 || r >= nrule)
          error->all(FLERR, Error::NOLASTLINE,
                     "Fix bond/kinetic rule {} expression \"{}\" reads nc{}, but the rules are "
                     "numbered 0 to {}",
                     c, src.expr.source(), r, nrule - 1);
      slot_counts[slot] = 1;
      slot_reads_nc[slot] = src.expr.uses_candidates() ? 1 : 0;
      any_count = true;
      // the families whose candidates must be counted: the rules read, and
      // this rule itself
      ncq.push_back(c);
      for (int r : ncq) {
        const int t = channels[r].ctype;
        if (t == CHAN_EXCH) cnt_need_exch = true;
        else if (t == CHAN_SWAP2) cnt_need_swap2 = true;
        else cnt_need_pair = true;
      }
    }
  }
  cnt_nb.assign(atom->nbondtypes + 1, 0.0);
  cnt_nc.assign(nrule, 0.0);
}

/* ----------------------------------------------------------------------
   the log rate of a count-reading slot at the given counts and this
   window's T, p and t, as evaluate_window_sources() forms the others.
   NaN, with err filled, when the expression cannot be evaluated or gives
   a value its kind does not allow
------------------------------------------------------------------------- */

double FixBondKinetic::count_slot_logk(int slot, const double *nb, const double *nc,
                                       std::string &err) const
{
  const int c = slot_rule[slot];
  const Channel &ch = channels[c];
  const int path = ch.paths.empty() ? -1 : slot - pathslot(c, 0);
  const RateSourceNS::Source &src = (path < 0) ? ch.src : ch.paths[path].src;
  const double A = (path < 0) ? ch.prefac : ch.paths[path].prefac;
  const double ne = (path < 0) ? ch.nexp : ch.paths[path].nexp;
  double v;
  if (!src.expr.eval(win_temp, win_press, win_time, nb, atom->nbondtypes + 1, nc,
                     (int) channels.size(), c, v, err))
    return NAN;
  if (src.kind == RateSourceNS::SRC_BARRIER) {
    if (!std::isfinite(v)) {
      err = fmt::format("the barrier is {:.10g}", v);
      return NAN;
    }
    double lk = log(A) - v / (kB * win_temp);
    if (ne != 0.0) lk += ne * log(win_temp);
    return lk;
  }
  if (src.kind == RateSourceNS::SRC_RATE) {
    if (!std::isfinite(v) || v < 0.0) {
      err = fmt::format("the rate is {:.10g}; it must be finite and nonnegative", v);
      return NAN;
    }
    return (v > 0.0) ? log(v) : -CBIG;
  }
  if (!std::isfinite(v)) {
    err = fmt::format("the lograte is {:.10g}", v);
    return NAN;
  }
  return v;
}

/* ----------------------------------------------------------------------
   the live counts, global: every managed bond once, from the owned atom of
   the smaller id, and every candidate once, from the owner of its smallest
   id.  support: the pair candidates of the solver (cands under subcycle,
   ssa_pairs under ssa); the exch and swap2 lists are those just built
------------------------------------------------------------------------- */

void FixBondKinetic::count_live(const std::vector<Cand> &support)
{
  const int nlocal = atom->nlocal;
  const int nrule = (int) channels.size();
  const int nbt = atom->nbondtypes;
  tagint *tag = atom->tag;
  int *type = atom->type;
  std::vector<double> loc(nbt + 1 + nrule, 0.0);
  double *lnb = loc.data();
  double *lnc = loc.data() + nbt + 1;

  auto owned = [&](tagint t) {
    const int i = atom->map(t);
    return i >= 0 && i < nlocal;
  };
  auto live_find = [&](int slot, tagint ptag) {
    for (int m = 0; m < live_np[slot]; m++)
      if (live_tag[slot][m] == ptag) return m;
    return -1;
  };

  // bonds: the live lists hold managed bonds only
  for (int i = 0; i < nlocal; i++)
    for (int m = 0; m < live_np[i]; m++)
      if (tag[i] < live_tag[i][m]) lnb[live_bt[i][m]] += 1.0;

  // only the families some expression needs are counted.  A pair joined by
  // a bond this fix does not manage exists only when some bond type is
  // unmanaged
  const bool any_unmanaged = nmanaged_btypes < nbt;

  // pair candidates: on, off and conv, with the row the solvers resolve.
  // i is the owned copy of the tagmin atom whenever this rank owns it.
  // Under subcycle the pairs whose rates are all zero are not in the
  // support and are read from cands_zero, unless a later stage of the
  // enumeration made the pair a candidate after all
  auto count_pair = [&](const Cand &cd) {
    if (cd.i >= nlocal) return;
    const int ci = live_np[cd.i], cj = live_np[cd.jslot];
    const int si = atom_state(cd.i), sj = atom_state(cd.jslot);
    const int mfound = live_find(cd.i, cd.tagmax);
    if (mfound >= 0) {
      const int bt = live_bt[cd.i][mfound];
      const int row = find_off_row(bt, type[cd.i], type[cd.j], ci, cj, si, sj);
      if (row >= 0) {
        const Channel &ch = channels[row];
        if (!((mode == MODE_GATE || mode == MODE_EQUIL) &&
              !in_shell(ch, cd.rsq, type[cd.i], type[cd.j], cd.cos_lo, cd.cos_hi)))
          lnc[row] += 1.0;
      }
      for (int q = 0; q < nrule; q++)
        if (channels[q].ctype == CHAN_CONV && channels[q].btype == bt) lnc[q] += 1.0;
      return;
    }
    {
      // a pair joined by a bond this fix does not manage is never a candidate
      if (any_unmanaged) {
        auto it = bonded_now.find(pairkey(cd.tagmin, cd.tagmax));
        if (it != bonded_now.end() && !managed_btype[it->second]) return;
      }
      int orient = 0;
      const int row = find_on_row(type[cd.i], type[cd.j], ci, cj, si, sj, orient);
      if (row < 0) return;
      const Channel &ch = channels[row];
      if (!in_shell(ch, cd.rsq, type[cd.i], type[cd.j], cd.cos_lo, cd.cos_hi)) return;
      const int capi = orient ? ch.jmaxbond : ch.imaxbond;
      const int capj = orient ? ch.imaxbond : ch.jmaxbond;
      if ((capi > 0 && ci >= capi) || (capj > 0 && cj >= capj)) return;
      lnc[row] += 1.0;
    }
  };
  if (cnt_need_pair) {
    for (const Cand &cd : support) count_pair(cd);
    if (solver != SOLVER_SSA)
      for (const Cand &cd : cands_zero)
        if (!cand_of_pair.count(pairkey(cd.tagmin, cd.tagmax))) count_pair(cd);
  }
  // exch: the live triples, A-B still bonded with the rule's type, C below
  // the rule's attacker cap (free, without maxbond)
  if (cnt_need_exch)
  for (const ExchCand &xc : xcands) {
    if (!owned(MIN(xc.taga, MIN(xc.tagb, xc.tagc)))) continue;
    const int m = live_find(xc.ia, xc.tagb);
    if (m < 0 || live_bt[xc.ia][m] != xc.btype) continue;
    // C below the rule's attacker cap, as the solvers admit it
    if (!exch_att_ok(channels[xc.chan], xc.icslot, xc.taga)) continue;
    lnc[xc.chan] += 1.0;
  }
  // swap2: the quartets of this build
  if (cnt_need_swap2)
    for (const Swap2Cand &sc : scands)
      if (owned(sc.t1)) lnc[sc.chan] += 1.0;

  std::vector<double> all(loc.size(), 0.0);
  MPI_Allreduce(loc.data(), all.data(), (int) loc.size(), MPI_DOUBLE, MPI_SUM, world);
  for (int b = 0; b <= nbt; b++) cnt_nb[b] = all[b];
  for (int q = 0; q < nrule; q++) cnt_nc[q] = all[nbt + 1 + q];
}

/* ----------------------------------------------------------------------
   the bond counts the reverse of an event reads in the entropy column:
   those of the state after it.  on makes a bond of bt_to, off breaks one
   of bt_from, conv retypes bt_from to bt_to, exch and swap2 keep the type.
   The caller clears rev_nb when the lookup is done
------------------------------------------------------------------------- */

void FixBondKinetic::rev_counts_set(int channel, int bt_from, int bt_to) const
{
  rev_buf = cnt_nb;
  const int n = (int) rev_buf.size();
  if (channel == CHAN_ON && bt_to > 0 && bt_to < n) rev_buf[bt_to] += 1.0;
  if (channel == CHAN_OFF && bt_from > 0 && bt_from < n) rev_buf[bt_from] -= 1.0;
  if (channel == CHAN_CONV) {
    if (bt_from > 0 && bt_from < n) rev_buf[bt_from] -= 1.0;
    if (bt_to > 0 && bt_to < n) rev_buf[bt_to] += 1.0;
  }
  rev_nb = rev_buf.data();
}

/* ----------------------------------------------------------------------
   the vector's elements: the bonds of every bond type now, managed or
   not, from the bond arrays.  Not from the live lists, which hold managed
   bonds only and are rebuilt from the bond arrays at every window anyway
------------------------------------------------------------------------- */

void FixBondKinetic::count_bond_types()
{
  const int nbt = atom->nbondtypes;
  std::vector<double> loc(nbt + 1, 0.0);
  vec_nb.assign(nbt + 1, 0.0);
  if (atom->num_bond) {
    const int nlocal = atom->nlocal;
    const bool newton_bond = force->newton_bond;
    tagint *tag = atom->tag;
    for (int i = 0; i < nlocal; i++)
      for (int m = 0; m < atom->num_bond[i]; m++) {
        const int bt = atom->bond_type[i][m];
        if (bt <= 0 || bt > nbt) continue;
        if (!newton_bond && tag[i] > atom->bond_atom[i][m]) continue;
        loc[bt] += 1.0;
      }
  }
  MPI_Allreduce(loc.data(), vec_nb.data(), nbt + 1, MPI_DOUBLE, MPI_SUM, world);
}

/* ----------------------------------------------------------------------
   the count-reading slots at the counts just read: their log rates into
   src_logk, and rho = max(1, g / g_hat) over the slots whose rule has a
   candidate.  A rule without a candidate is not evaluated, since none of
   its rates can be drawn: 1/nb1 with no bond of type 1 left is not an
   error.  Any other expression that cannot be evaluated is, naming it
------------------------------------------------------------------------- */

double FixBondKinetic::count_slots_eval()
{
  double rho = 1.0;
  for (int s = 0; s < npathslot; s++) {
    if (!slot_counts[s]) continue;
    const int c = slot_rule[s];
    if (cnt_nc[c] < 0.5) {
      src_logk[s] = -CBIG;
      continue;
    }
    std::string err;
    const double lk = count_slot_logk(s, cnt_nb.data(), cnt_nc.data(), err);
    if (std::isnan(lk)) {
      const Channel &ch = channels[c];
      const int path = ch.paths.empty() ? -1 : s - pathslot(c, 0);
      const std::string &text =
          (path < 0) ? ch.src.expr.source() : ch.paths[path].src.expr.source();
      std::string counts;
      for (int b = 1; b < (int) cnt_nb.size(); b++)
        if (managed_btype[b]) counts += fmt::format(" nb{} = {:.0f}", b, cnt_nb[b]);
      // the candidates of the families that are counted
      for (int q = 0; q < (int) cnt_nc.size(); q++) {
        const int t = channels[q].ctype;
        if ((t == CHAN_EXCH) ? cnt_need_exch
                             : (t == CHAN_SWAP2) ? cnt_need_swap2 : cnt_need_pair)
          counts += fmt::format(" nc{} = {:.0f}", q, cnt_nc[q]);
      }
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic rule {} expression \"{}\" at step {} with{}: {}", c, text,
                 update->ntimestep, counts, err);
    }
    src_logk[s] = lk;
    if (lk > -CBIG) {
      rho = MAX(rho, exp(lk - slot_ghat[s]));
      slot_glast[s] = lk;
    }
  }
  return rho;
}
