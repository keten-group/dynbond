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
   fix bond/kinetic: local rate modifiers.

   Two optional per-rule multipliers on the rate of a candidate, read at the
   frozen window geometry and the live state:

     catalyst T R a    rate times (1 + a n)
     coop R b          rate times (1 + b m)

   S is every atom within R of a reference bead of the candidate, less the
   candidate's own participants.  The reference beads are both ends of an
   on, off or conv candidate, the keeper of an exch candidate and all four
   beads of a swap2 candidate, so no reference depends on the atom ids.
   Membership is by tag: an atom reached through two images, or within R of
   two reference beads, is counted once.  Every atom counts, in the fix
   group or not, since a catalyst need not react.

     n = atoms of S whose live type is T
     m = distinct live managed bonds with at least one end in S

   Every bond an event makes, breaks, moves or retypes joins two
   participants, and S holds none, so the candidate's own bond is never in
   m, and n and m are the same before and after the event and for its
   reverse.  S is frozen per window; n and m are live, read at every
   subwindow start under subcycle and at every enumeration under ssa, as
   the coord key is.
------------------------------------------------------------------------- */

#include "fix_bond_kinetic.h"

#include "atom.h"
#include "comm.h"
#include "domain.h"
#include "error.h"
#include "neighbor.h"
#include "update.h"

#include <algorithm>
#include <cmath>
#include <cstring>

using namespace LAMMPS_NS;

static constexpr double MBIG = 1.0e300;

/* ----------------------------------------------------------------------
   parse catalyst T R a or coop R b at arg[iarg]; on return iarg points
   past it.  The keyword belongs to the rule wherever it is written,
   parent block or path block
------------------------------------------------------------------------- */

void FixBondKinetic::mod_parse(Channel &ch, int &iarg, int narg, char **arg, const char *chname)
{
  if (strcmp(arg[iarg], "catalyst") == 0) {
    if (iarg + 4 > narg) utils::missing_cmd_args(FLERR, "fix bond/kinetic catalyst", error);
    if (ch.mcat_type > 0)
      error->all(FLERR, iarg, "Fix bond/kinetic {} block gives catalyst twice", chname);
    const int t = utils::expand_type_int(FLERR, arg[iarg + 1], Atom::ATOM, lmp);
    if (t < 1 || t > atom->ntypes)
      error->all(FLERR, iarg + 1, "Fix bond/kinetic catalyst {} is not an atom type",
                 arg[iarg + 1]);
    const double r = utils::numeric(FLERR, arg[iarg + 2], false, lmp);
    if (!(r > 0.0) || !std::isfinite(r))
      error->all(FLERR, iarg + 2, "Fix bond/kinetic catalyst radius must be positive, not {}",
                 arg[iarg + 2]);
    // a < 0 is an inhibitor: the factor is clamped at zero
    const double a = utils::numeric(FLERR, arg[iarg + 3], false, lmp);
    if (!std::isfinite(a))
      error->all(FLERR, iarg + 3, "Fix bond/kinetic catalyst factor must be finite, not {}",
                 arg[iarg + 3]);
    ch.mcat_type = t;
    ch.mcat_r = r;
    ch.mcat_a = a;
    iarg += 4;
  } else {
    if (iarg + 3 > narg) utils::missing_cmd_args(FLERR, "fix bond/kinetic coop", error);
    if (ch.mcoop_r > 0.0)
      error->all(FLERR, iarg, "Fix bond/kinetic {} block gives coop twice", chname);
    const double r = utils::numeric(FLERR, arg[iarg + 1], false, lmp);
    if (!(r > 0.0) || !std::isfinite(r))
      error->all(FLERR, iarg + 1, "Fix bond/kinetic coop radius must be positive, not {}",
                 arg[iarg + 1]);
    // b < 0 is an anti-cooperative environment, clamped at zero
    const double b = utils::numeric(FLERR, arg[iarg + 2], false, lmp);
    if (!std::isfinite(b))
      error->all(FLERR, iarg + 2, "Fix bond/kinetic coop factor must be finite, not {}",
                 arg[iarg + 2]);
    ch.mcoop_r = r;
    ch.mcoop_b = b;
    iarg += 3;
  }
}

/* ----------------------------------------------------------------------
   constructor, after every rule is parsed.  A part with a zero factor is
   present (the records carry F, the restart digest the keyword) but never
   counted, since it multiplies by exactly 1, so it costs nothing and needs
   no ghost cutoff
------------------------------------------------------------------------- */

void FixBondKinetic::mod_init_rules()
{
  mod_any = mod_on = false;
  mod_rmax = 0.0;
  for (const Channel &ch : channels) {
    if (ch.has_mod()) mod_any = true;
    if (ch.cat_active()) mod_rmax = MAX(mod_rmax, ch.mcat_r);
    if (ch.coop_active()) mod_rmax = MAX(mod_rmax, ch.mcoop_r);
  }
  mod_on = mod_rmax > 0.0;
  // mode equilibrium: F multiplies the attempt scale, and a move and its
  // reverse see the same neighbourhood less the same participants, so F is
  // the same both ways when the rules that can admit the reverse carry the
  // same keywords: the on and the off rule, the conv rules between two
  // types, the exch rules of one bond type and the swap2 rules of one bond
  // type.  The target does not depend on F
  if (mod_any && mode == MODE_EQUIL) {
    static const char *kind[] = {"on", "off", "exch", "conv", "swap2"};
    auto same = [](const Channel &x, const Channel &y) {
      return x.mcat_type == y.mcat_type && x.mcat_r == y.mcat_r && x.mcat_a == y.mcat_a &&
          x.mcoop_r == y.mcoop_r && x.mcoop_b == y.mcoop_b;
    };
    auto reverse_of = [](const Channel &x, const Channel &y) {
      if (x.ctype == CHAN_ON || x.ctype == CHAN_OFF)
        return (y.ctype == CHAN_ON || y.ctype == CHAN_OFF) && y.btype == x.btype;
      if (x.ctype == CHAN_CONV)
        return y.ctype == CHAN_CONV && y.btype == x.bt_to && y.bt_to == x.btype;
      return y.ctype == x.ctype && y.btype == x.btype;
    };
    for (int q = 0; q < (int) channels.size(); q++)
      for (int r = q + 1; r < (int) channels.size(); r++) {
        const Channel &a = channels[q], &b = channels[r];
        if (reverse_of(a, b) && !same(a, b))
          error->all(FLERR, Error::NOLASTLINE,
                     "Fix bond/kinetic mode equilibrium: {} rule {} and {} rule {} can admit "
                     "each other's reverse moves but carry different catalyst or coop "
                     "keywords.  The construction needs the same multiplier on a move and "
                     "its reverse, so give both rules the same catalyst and coop",
                     kind[a.ctype], q, kind[b.ctype], r);
      }
  }
  mod_bsize = 0.0;
}

/* ----------------------------------------------------------------------
   init(): the per-type valence data the bound reads.  d_max(s), the most
   managed bonds s can carry inside a window: an on row it can reach is the
   only way to gain bonds, beyond those an exch attacker gains, so with caps
   on every such row it is the largest cap (or its current count, or the
   largest attacker cap MC of the exch rules it can attack under, 1 without
   maxbond), and with an uncapped row it is bond_per_atom, which the live
   lists cannot exceed without the partner-list overflow error.  The
   candidate count of the atom is not used: an atom of S can sit at the edge
   of a rank's ghost region, where the rank does not hold all its pairs, and
   the bound must agree on every rank that owns a participant
------------------------------------------------------------------------- */

void FixBondKinetic::mod_init()
{
  if (!mod_on) return;
  const int nt1 = atom->ntypes + 1;
  mod_capmax.assign(nt1, -1);
  mod_unlim.assign(nt1, 0);
  mod_mcx.assign(nt1, 0);
  for (int t = 1; t < nt1; t++) {
    for (const Channel &ch : channels) {
      if (ch.ctype == CHAN_ON) {
        if (canreach(t, ch.itype)) {
          if (ch.imaxbond == 0) mod_unlim[t] = 1;
          else mod_capmax[t] = MAX(mod_capmax[t], ch.imaxbond);
        }
        if (canreach(t, ch.jtype)) {
          if (ch.jmaxbond == 0) mod_unlim[t] = 1;
          else mod_capmax[t] = MAX(mod_capmax[t], ch.jmaxbond);
        }
      }
      if (ch.ctype == CHAN_EXCH && canreach(t, ch.ktype))
        mod_mcx[t] = MAX(mod_mcx[t], ch.xmaxbond);    // the attacker's cap
    }
  }
}

/* ----------------------------------------------------------------------
   setup(): the ghost cutoff the counting needs.  Every ball is read to the
   largest radius of any counted part, R.  A ball around an owned atom needs
   R plus the skin (in serial too: periodic images are ghosts).  In
   parallel a rank that owns one participant reads the balls of the
   others, which lie up to the reach of the rule away: r2 for on and for an
   off rule that inherits a gate shell, rc for exch, 2 rc for swap2.  An off
   or conv rule outside gate mode reaches as far as its bond is stretched,
   so only the run-time check applies to it, with a warning
------------------------------------------------------------------------- */

void FixBondKinetic::mod_setup()
{
  if (!mod_on) return;
  const double commcut = comm->get_comm_cutoff();
  const double skin = neighbor->skin;
  static const char *kind[] = {"on", "off", "exch", "conv", "swap2"};
  bool warn = false;
  for (int q = 0; q < (int) channels.size(); q++) {
    const Channel &ch = channels[q];
    if (!ch.mod_active()) continue;
    const double R = mod_rmax;
    double reach = 0.0;
    if (comm->nprocs > 1) {
      if (ch.ctype == CHAN_ON) reach = ch.r2;
      else if (ch.ctype == CHAN_EXCH) reach = ch.rc;
      else if (ch.ctype == CHAN_SWAP2) reach = 2.0 * ch.rc;
      else if (ch.ctype == CHAN_OFF && (mode == MODE_GATE || mode == MODE_EQUIL)) reach = ch.r2;
      else warn = true;
    }
    const double need = reach + R + skin;
    if (commcut < need - 1.0e-9 * MAX(1.0, need))
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic {} rule {}: the catalyst and coop counts need every atom "
                 "within R = {} of {} on the ranks that own a participant, which takes a ghost "
                 "cutoff of {:.6g}{}, more than the {} in force.  Use comm_modify cutoff {:.6g} "
                 "or larger",
                 kind[ch.ctype], q, R,
                 (ch.ctype == CHAN_EXCH) ? "the keeper" : "every reference bead", need,
                 (comm->nprocs > 1) ? " (the reach of the rule plus R plus the skin)"
                                    : " (R plus the skin)",
                 commcut, ceil(need * 100.0 + 0.5) / 100.0);
  }
  if (warn && !mod_cutwarned && comm->me == 0)
    error->warning(FLERR,
                   "Fix bond/kinetic: an off or conv rule with catalyst or coop reaches as far "
                   "as its bond is stretched, so the ghost cutoff it needs is not known at "
                   "setup.  An event whose counting atoms lie beyond the ghost atoms of a rank "
                   "that owns a participant stops the run with an error naming the cutoff");
  mod_cutwarned = true;
}

/* ----------------------------------------------------------------------
   once per window, after the partner lists and before the candidates: the
   binning of every owned and ghost atom at the frozen geometry, with bins
   no smaller than R, and empty caches
------------------------------------------------------------------------- */

void FixBondKinetic::mod_begin_window()
{
  if (!mod_on) return;
  const int nall = atom->nlocal + atom->nghost;
  mod_pool.clear();
  mod_bstart.clear();
  mod_blen.clear();
  mod_ball_ok.clear();
  mod_ball_need.clear();
  mod_ball_of.assign(nall, -1);
  mod_stamp.assign(nall, 0);
  mod_memb.assign(nall, 0);
  mod_cur = 0;
  mod_memo.valid = false;
  double **x = atom->x;
  double hi[3];
  for (int d = 0; d < 3; d++) {
    mod_lo[d] = MBIG;
    hi[d] = -MBIG;
  }
  for (int i = 0; i < nall; i++)
    for (int d = 0; d < 3; d++) {
      mod_lo[d] = MIN(mod_lo[d], x[i][d]);
      hi[d] = MAX(hi[d], x[i][d]);
    }
  if (nall == 0)
    for (int d = 0; d < 3; d++) mod_lo[d] = hi[d] = 0.0;
  const double cut = mod_rmax;
  for (int d = 0; d < 3; d++) mod_nb[d] = MAX(1, (int) floor((hi[d] - mod_lo[d]) / cut));
  const double limit = 8.0 * nall + 64.0;
  while ((double) mod_nb[0] * mod_nb[1] * mod_nb[2] > limit) {
    int d = 0;
    if (mod_nb[1] > mod_nb[d]) d = 1;
    if (mod_nb[2] > mod_nb[d]) d = 2;
    mod_nb[d] = MAX(1, (mod_nb[d] + 1) / 2);
  }
  for (int d = 0; d < 3; d++) {
    const double ext = hi[d] - mod_lo[d];
    mod_binv[d] = (ext > 0.0) ? mod_nb[d] / ext : 0.0;
  }
  mod_head.assign((size_t) mod_nb[0] * mod_nb[1] * mod_nb[2], -1);
  mod_next.assign(nall, -1);
  for (int i = 0; i < nall; i++) {
    int c[3];
    for (int d = 0; d < 3; d++)
      c[d] = MIN(mod_nb[d] - 1, MAX(0, (int) floor((x[i][d] - mod_lo[d]) * mod_binv[d])));
    const size_t b = ((size_t) c[2] * mod_nb[1] + c[1]) * mod_nb[0] + c[0];
    mod_next[i] = mod_head[b];
    mod_head[b] = i;
  }
  mod_bsize = cut;

  // window-start managed coordination, for d_max
  mod_npm.assign(nall, 0);
  for (int i = 0; i < nall; i++)
    for (int m = 0; m < npartner[i]; m++)
      if (managed_btype[partner_btype[i][m]]) mod_npm[i]++;
}

/* ----------------------------------------------------------------------
   is every atom within R of image i on this rank?  Ghost atoms are those
   within the ghost cutoff of the subdomain at the last reneighbouring;
   since then every atom has moved by at most half the skin.  So the ball
   is complete when i lies no further outside the subdomain than the ghost
   cutoff less R and half the skin (an owned atom can lie outside by up to
   half the skin, which the same test covers).  need: the cutoff that would
   do.  The measure is tc_complete()'s, triclinic included
------------------------------------------------------------------------- */

bool FixBondKinetic::mod_ball_complete(int i, double R, double &need) const
{
  need = 0.0;
  const double margin = R + 0.5 * neighbor->skin;
  const int dim = domain->dimension;
  bool ok = true;
  if (!domain->triclinic) {
    for (int d = 0; d < dim; d++) {
      const double xd = atom->x[i][d];
      const double ex = MAX(0.0, MAX(domain->sublo[d] - xd, xd - domain->subhi[d]));
      if (ex > comm->cutghost[d] - margin) ok = false;
      need = MAX(need, ex + margin);
    }
  } else {
    const double *h_inv = domain->h_inv;
    const double len[3] = {sqrt(h_inv[0] * h_inv[0] + h_inv[5] * h_inv[5] + h_inv[4] * h_inv[4]),
                           sqrt(h_inv[1] * h_inv[1] + h_inv[3] * h_inv[3]), h_inv[2]};
    double lam[3];
    domain->x2lamda(atom->x[i], lam);
    for (int d = 0; d < dim; d++) {
      const double ex =
          MAX(0.0, MAX(domain->sublo_lamda[d] - lam[d], lam[d] - domain->subhi_lamda[d]));
      if (ex > comm->cutghost[d] - margin * len[d]) ok = false;
      need = MAX(need, ex / len[d] + margin);
    }
  }
  return ok;
}

/* ----------------------------------------------------------------------
   the ball of atom t: every other atom within R, with the map slot every
   per-atom array is read from and its squared distance, in the flat pool
   mod_pool.  An atom held as two images within R appears twice; a count
   takes each slot once, through the stamps of mod_F.  Read around
   geom_image(t), the owned copy or the ghost image nearest the subdomain,
   so the set does not depend on which images a rank holds as long as it is
   complete.  decisive: this rank owns a participant of the candidate, so
   its count decides an event or a bound, and an incomplete ball stops the
   run.  Returns the ball's index (mod_bstart, mod_blen)
------------------------------------------------------------------------- */

int FixBondKinetic::mod_ball(tagint t, bool decisive)
{
  const int key = atom->map(t);
  int idx = (key >= 0 && key < (int) mod_ball_of.size()) ? mod_ball_of[key] : -1;
  if (idx < 0) {
    idx = (int) mod_bstart.size();
    if (key >= 0 && key < (int) mod_ball_of.size()) mod_ball_of[key] = idx;
    mod_bstart.push_back((int) mod_pool.size());
    mod_blen.push_back(0);
    mod_ball_ok.push_back(0);
    mod_ball_need.push_back(MBIG);
    const int g = geom_image(t);
    if (g >= 0) {
      double need = 0.0;
      mod_ball_ok[idx] = mod_ball_complete(g, mod_rmax, need) ? 1 : 0;
      mod_ball_need[idx] = need;
      double **x = atom->x;
      tagint *tag = atom->tag;
      const int dim = domain->dimension;
      const double rsqmax = mod_rmax * mod_rmax;
      int c[3];
      for (int d = 0; d < 3; d++)
        c[d] = MIN(mod_nb[d] - 1, MAX(0, (int) floor((x[g][d] - mod_lo[d]) * mod_binv[d])));
      for (int bz = MAX(0, c[2] - 1); bz <= MIN(mod_nb[2] - 1, c[2] + 1); bz++)
        for (int by = MAX(0, c[1] - 1); by <= MIN(mod_nb[1] - 1, c[1] + 1); by++)
          for (int bx = MAX(0, c[0] - 1); bx <= MIN(mod_nb[0] - 1, c[0] + 1); bx++)
            for (int k = mod_head[((size_t) bz * mod_nb[1] + by) * mod_nb[0] + bx]; k >= 0;
                 k = mod_next[k]) {
              if (tag[k] == t) continue;    // the atom itself, or an image of it
              const double dx = x[g][0] - x[k][0], dy = x[g][1] - x[k][1];
              const double dz = (dim == 3) ? x[g][2] - x[k][2] : 0.0;
              const double rsq = dx * dx + dy * dy + dz * dz;
              if (rsq > rsqmax) continue;
              mod_pool.push_back({atom->map(tag[k]), rsq});
            }
      mod_blen[idx] = (int) mod_pool.size() - mod_bstart[idx];
    }
  }
  if (decisive && !mod_ball_ok[idx]) {
    const double need = mod_ball_need[idx];
    if (need >= MBIG)
      error->one(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic catalyst or coop: atom {} is a reference bead of a "
                 "candidate this rank decides at step {}, and the rank does not hold it.  "
                 "Raise comm_modify cutoff",
                 t, update->ntimestep);
    error->one(FLERR, Error::NOLASTLINE,
               "Fix bond/kinetic catalyst or coop: the atoms within R = {} of atom {} at step "
               "{} are not all on a rank that decides a candidate of it.  Use comm_modify "
               "cutoff {:.6g} or larger",
               mod_rmax, t, update->ntimestep, ceil(need * 100.0 + 0.5) / 100.0);
  }
  return idx;
}

/* ----------------------------------------------------------------------
   the multiplier of rule ch over S: the balls of the reference beads refs,
   less the excluded tags ex (the participants).  bound = false: the live
   counts n and m, and F = (1 + a n)(1 + b m).  bound = true: the largest F
   the window can reach, with n_max the atoms whose window-start type can
   reach T and m_max the sum of d_max over the atoms within the coop radius
   (a bond with both ends there is counted from each end, which only
   loosens the bound).  A part with a zero factor is not counted.

   Each count takes every slot once: the participants' slots are stamped
   first, then a slot is stamped as it is visited, so an atom inside two
   balls, or held as two images within one, is counted once
------------------------------------------------------------------------- */

double FixBondKinetic::mod_F(const Channel &ch, int nref, const tagint *refs, int nex,
                             const tagint *ex, bool decisive, bool bound, int *nout, int *mout)
{
  if (nout) *nout = 0;
  if (mout) *mout = 0;
  if (!ch.mod_active()) return 1.0;
  mod_ref.resize(nref);
  for (int r = 0; r < nref; r++) mod_ref[r] = mod_ball(refs[r], decisive);

  int n = 0, m = 0;
  // the bound counts depend on the window-start state only, and on the rule
  // only through T and the two radii, not the factors: the rows of one
  // candidate, and the terms of one keeper, share them.  One entry suffices,
  // since those calls come one after another
  ModMemo key;
  const bool memo = bound && nref <= 4 && nex <= 4;
  if (memo) {
    key.nref = nref;
    key.nex = nex;
    for (int r = 0; r < nref; r++) key.refs[r] = refs[r];
    for (int q = 0; q < nex; q++) key.ex[q] = ex[q];
    key.ctype = ch.cat_active() ? ch.mcat_type : -1;
    key.cr = ch.cat_active() ? ch.mcat_r : -1.0;
    key.br = ch.coop_active() ? ch.mcoop_r : -1.0;
    if (mod_memo.valid && mod_memo.same(key)) {
      n = mod_memo.n;
      m = mod_memo.m;
      if (nout) *nout = n;
      if (mout) *mout = m;
      return mod_factor(ch, n, m, bound);
    }
  }
  const int bpa = MAX(1, atom->bond_per_atom);
  int *type = atom->type;
  // visit every slot of S within radius r once; returns the stamp used
  auto visit = [&](double r, auto &&f) {
    const double rsq = r * r;
    const int cur = ++mod_cur;
    for (int q = 0; q < nex; q++) {
      const int s = atom->map(ex[q]);
      if (s >= 0) mod_stamp[s] = cur;
    }
    for (int i = 0; i < nref; i++) {
      const BallNb *b = mod_pool.data() + mod_bstart[mod_ref[i]];
      const int len = mod_blen[mod_ref[i]];
      for (int k = 0; k < len; k++) {
        const int s = b[k].slot;
        if (s < 0 || b[k].rsq > rsq || mod_stamp[s] == cur) continue;
        mod_stamp[s] = cur;
        f(s);
      }
    }
    return cur;
  };
  // the live counts read the subcycle snapshot when there is one, so that
  // every count of a subwindow, pass 1 and pass 2 alike, is of its start
  // state (the types of that state are tc_type0 under newtype)
  const int *ltype = (mod_snap && tc_on) ? tc_type0.data() : type;
  if (ch.cat_active()) {
    visit(ch.mcat_r, [&](int s) {
      if (bound ? canreach(type[s], ch.mcat_type) : ltype[s] == ch.mcat_type) n++;
    });
  }
  if (ch.coop_active()) {
    int twice = 0;
    if (bound) {
      visit(ch.mcoop_r, [&](int s) {
        const int t = type[s];
        twice += 2 * (mod_unlim[t] ? bpa : MAX(MAX(mod_capmax[t], mod_npm[s]), mod_mcx[t]));
      });
    } else {
      // the members first, then their live bonds: a bond with both ends in S
      // counts once, each end adding one half.  A participant carries the
      // stamp too but is not a member
      mod_mlist.clear();
      const int cur = visit(ch.mcoop_r, [&](int s) { mod_mlist.push_back(s); });
      for (int s : mod_mlist) mod_memb[s] = cur;
      for (int s : mod_mlist) {
        const int np = mod_snap ? mod_snp[s] : live_np[s];
        const tagint *pt = mod_snap ? &mod_snt[(size_t) s * mod_snbpa] : live_tag[s];
        for (int q = 0; q < np; q++) {
          const int p = atom->map(pt[q]);
          twice += (p >= 0 && mod_memb[p] == cur) ? 1 : 2;
        }
      }
    }
    m = twice / 2;
  }
  if (memo) {
    mod_memo = key;
    mod_memo.n = n;
    mod_memo.m = m;
    mod_memo.valid = true;
  }
  if (nout) *nout = n;
  if (mout) *mout = m;
  return mod_factor(ch, n, m, bound);
}

/* ----------------------------------------------------------------------
   the multiplier at counts n and m.  Each factor is clamped at zero by
   itself: an inhibitor's 1 + a n falls to 0 and stays there, and two
   negative factors never multiply to a positive F.  For the bound a
   negative factor is taken as 1, its value at a count of 0, which is the
   largest it can take: the bound term stays a rate times factors that do
   not depend on any rate, so the bound stays monotone and subadditive in
   the rates
------------------------------------------------------------------------- */

double FixBondKinetic::mod_factor(const Channel &ch, int n, int m, bool bound) const
{
  double f = 1.0;
  if (ch.cat_active()) {
    if (bound) f *= (ch.mcat_a > 0.0) ? 1.0 + ch.mcat_a * n : 1.0;
    else f *= MAX(0.0, 1.0 + ch.mcat_a * n);
  }
  if (ch.coop_active()) {
    if (bound) f *= (ch.mcoop_b > 0.0) ? 1.0 + ch.mcoop_b * m : 1.0;
    else f *= MAX(0.0, 1.0 + ch.mcoop_b * m);
  }
  return f;
}

// the live multiplier of a pair candidate (on, off, conv): S around both
// ends, less both
double FixBondKinetic::mod_pair_F(const Channel &ch, tagint ta, tagint tb, bool decisive)
{
  const tagint t[2] = {ta, tb};
  return mod_F(ch, 2, t, 2, t, decisive, false);
}

// of an exchange: S around the keeper, less the departing atom and the
// attacker (the keeper is not in its own ball)
double FixBondKinetic::mod_exch_F(const Channel &ch, tagint ta, tagint tb, tagint tc,
                                  bool decisive)
{
  const tagint ex[2] = {tb, tc};
  return mod_F(ch, 1, &ta, 2, ex, decisive, false);
}

// of a two-bond exchange: S around all four, less the four
double FixBondKinetic::mod_swap2_F(const Channel &ch, const tagint *t4, bool decisive)
{
  return mod_F(ch, 4, t4, 4, t4, decisive, false);
}

/* ----------------------------------------------------------------------
   subcycle solver, at the start of a subwindow: a copy of the live bond
   lists of every atom, which the live counts read until the next one.  The
   forward rate of an event is counted in pass 1 at that state, and the
   reverse rule's multiplier in the entropy column is counted in pass 2,
   after earlier events of the subwindow have changed the live lists, so
   without the copy the two halves of the log ratio would come from two
   states.  Only a fix with a counted modifier takes it (mod_on)
------------------------------------------------------------------------- */

void FixBondKinetic::mod_snapshot()
{
  mod_snap = false;
  if (!mod_on) return;
  const int nall = atom->nlocal + atom->nghost;
  mod_snbpa = MAX(1, atom->bond_per_atom);
  mod_snp.assign(live_np, live_np + nall);
  mod_snt.resize((size_t) nall * mod_snbpa);
  for (int i = 0; i < nall; i++)
    for (int q = 0; q < live_np[i]; q++) mod_snt[(size_t) i * mod_snbpa + q] = live_tag[i][q];
  mod_snap = true;
}
