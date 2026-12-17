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
   fix bond/kinetic: per-site proposals.

   A rule with the site keyword names atoms that attempt at the rule's rate
   k_s and pick one of their live candidates C_s, with weights w(c | C_s)
   that sum to 1.  As an event rate, candidate c of the rule fires at

       h_c = sum over the sites s holding c of k_s w(c | C_s) F_c,

   where F_c is the catalyst and coop multiplier of the candidate, and a
   candidate at F = 0 is not in C_s.  An empty C_s does nothing.

   Sites: on site i|j|both (the itype end, the jtype end, or each end; with
   itype equal to jtype the three coincide and both ends are sites), off
   site atom (each end of a bond picks one of its bonds), exch site
   keeper|attacker (the keeper picks one of its triples, or the attacker
   does), swap2 site atom (each of the four atoms picks one of its
   quartets).  Weights: choose uniform (1/|C_s|), nearest R0 (the
   candidate whose separation from the site lies nearest R0) and lowest
   (the lowest partner tag).  Ties go to the lower partner tag, then to the
   rest of the candidate's tags, so a choice never depends on the order in
   which a rank found the candidates.

   Both solvers read the weights from the live state: the subcycle solver
   at every subwindow start, the ssa solver at every enumeration.  The
   events, the records and the audit are those of the per-candidate rule.
------------------------------------------------------------------------- */

#include "fix_bond_kinetic.h"

#include "atom.h"
#include "error.h"
#include "force.h"
#include "pair.h"
#include "update.h"
#include "utils.h"

#include <algorithm>
#include <cmath>
#include <cstring>

using namespace LAMMPS_NS;

// separations under choose nearest closer than this (times max(1, R0)) to
// the smallest one count as equal to it
static constexpr double SITETIE = 1.0e-10;

/* ----------------------------------------------------------------------
   the site and choose keywords of one rule.  iarg points at the keyword
------------------------------------------------------------------------- */

void FixBondKinetic::site_parse(Channel &ch, int &iarg, int narg, char **arg,
                                const char *chname)
{
  if (strcmp(arg[iarg], "site") == 0) {
    if (ch.site != SITE_NONE)
      error->all(FLERR, iarg, "Fix bond/kinetic {} block gives site twice", chname);
    const char *nx = (iarg + 1 < narg) ? arg[iarg + 1] : "";
    if (ch.ctype == CHAN_ON) {
      // on site alone means both: each end is a site
      if (strcmp(nx, "i") == 0) ch.site = SITE_I;
      else if (strcmp(nx, "j") == 0) ch.site = SITE_J;
      else if (strcmp(nx, "both") == 0) ch.site = SITE_BOTH;
      else {
        ch.site = SITE_BOTH;
        iarg += 1;
        return;
      }
    } else if (ch.ctype == CHAN_OFF || ch.ctype == CHAN_SWAP2) {
      ch.site = SITE_ATOM;
      if (strcmp(nx, "atom") != 0) {
        iarg += 1;
        return;
      }
    } else if (ch.ctype == CHAN_EXCH) {
      if (strcmp(nx, "keeper") == 0) ch.site = SITE_KEEPER;
      else if (strcmp(nx, "attacker") == 0) ch.site = SITE_ATTACKER;
      else
        error->all(FLERR, iarg + 1,
                   "Fix bond/kinetic exch site must be keeper or attacker, the atom that "
                   "picks one of its triples, not {}",
                   nx[0] ? nx : "nothing");
    } else
      error->all(FLERR, iarg,
                 "Fix bond/kinetic conv has no site form: a conversion retypes one bond, "
                 "which no atom chooses among");
    iarg += 2;
    return;
  }

  // choose uniform | nearest R0 | lowest
  if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix bond/kinetic choose", error);
  if (ch.choose >= 0)
    error->all(FLERR, iarg, "Fix bond/kinetic {} block gives choose twice", chname);
  if (strcmp(arg[iarg + 1], "uniform") == 0) {
    ch.choose = CHOOSE_UNIFORM;
    iarg += 2;
    // choose uniform self: the keeper's departing partners join the draw
    // as null outcomes.  Which exch rules may carry it is checked at setup
    if (iarg < narg && strcmp(arg[iarg], "self") == 0) {
      if (ch.ctype != CHAN_EXCH)
        error->all(FLERR, iarg,
                   "Fix bond/kinetic choose uniform self belongs to a per-site exch rule: "
                   "its null entries are a keeper's departing partners");
      ch.chself = true;
      iarg += 1;
    }
  } else if (strcmp(arg[iarg + 1], "lowest") == 0) {
    ch.choose = CHOOSE_LOWEST;
    iarg += 2;
  } else if (strcmp(arg[iarg + 1], "nearest") == 0) {
    if (iarg + 3 > narg) utils::missing_cmd_args(FLERR, "fix bond/kinetic choose nearest", error);
    ch.choose = CHOOSE_NEAREST;
    ch.r0 = utils::numeric(FLERR, arg[iarg + 2], false, lmp);
    if (!(ch.r0 >= 0.0) || !std::isfinite(ch.r0))
      error->all(FLERR, iarg + 2, "Fix bond/kinetic choose nearest needs a separation >= 0");
    iarg += 3;
  } else
    error->all(FLERR, iarg + 1,
               "Fix bond/kinetic choose must be uniform, nearest R0 or lowest, not {}",
               arg[iarg + 1]);
  // one member of a nearest or lowest set takes weight 1, so a null entry
  // has no share there
  if (ch.choose != CHOOSE_UNIFORM && iarg < narg && strcmp(arg[iarg], "self") == 0)
    error->all(FLERR, iarg,
               "Fix bond/kinetic self needs choose uniform: under nearest or lowest one "
               "member takes the whole weight, so a null entry has no share");
}

/* ----------------------------------------------------------------------
   constructor, after r_setup(): the refusals and the flags
------------------------------------------------------------------------- */

void FixBondKinetic::site_setup()
{
  static const char *kindname[] = {"on", "off", "exch", "conv", "swap2"};
  site_any = site_pairs = site_exch = site_swap2 = false;
  for (int c = 0; c < (int) channels.size(); c++) {
    Channel &ch = channels[c];
    if (ch.site == SITE_NONE) {
      if (ch.choose >= 0)
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic rule {} ({}) gives choose without site: a candidate "
                   "of a per-candidate rule is not chosen by anyone",
                   c, kindname[ch.ctype]);
      continue;
    }
    if (ch.choose < 0) ch.choose = CHOOSE_UNIFORM;
    if (!ch.paths.empty())
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic rule {} ({}) carries both site and path blocks.  A site "
                 "with competing pathways is not defined",
                 c, kindname[ch.ctype]);
    if (ch.ctype == CHAN_OFF && ch.bellx != 0.0)
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic rule {} (off) carries both site and bell.  A Bell factor "
                 "reads the tension of one bond, and a site attempts at one rate for all "
                 "of its bonds, so the site has no single tension",
                 c);
    if (any_r && slot_reads_r[pathslot(c, -1)] && !slot_cos[pathslot(c, -1)])
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic rule {} ({}) carries site and its rate reads r.  A site "
                 "attempts at one rate and has no single separation.  choose nearest is "
                 "how a separation enters a per-site rule",
                 c, kindname[ch.ctype]);
    // cos_i and cos_j are read per pair, as r is
    if (any_r && slot_cos[pathslot(c, -1)])
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic rule {} ({}) carries site and its rate reads cos_i or "
                 "cos_j.  A site attempts at one rate and has no single pair whose ends "
                 "they could be",
                 c, kindname[ch.ctype]);
    if (mode == MODE_EQUIL)
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic rule {} ({}) carries site, which mode equilibrium does "
                 "not support: the weights break the reciprocity of the construction",
                 c, kindname[ch.ctype]);
    // choose uniform self: which exch rules may carry it
    if (ch.chself) {
      if (ch.site != SITE_KEEPER)
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic rule {} (exch): choose uniform self needs site keeper.  "
                   "Its null entries are the keeper's departing partners, and an attacker "
                   "has none of its own",
                   c);
      if (ch.has_mod())
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic rule {} (exch): choose uniform self with catalyst or coop "
                   "is not supported.  A null entry has no multiplier of its own",
                   c);
      if (!ch.newtype.empty())
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic rule {} (exch): choose uniform self with newtype is not "
                   "supported.  A released atom would change type, which the null outcome "
                   "does not do",
                   c);
    }
    site_any = true;
    if (ch.ctype == CHAN_ON || ch.ctype == CHAN_OFF) site_pairs = true;
    if (ch.ctype == CHAN_EXCH) site_exch = true;
    if (ch.ctype == CHAN_SWAP2) site_swap2 = true;
  }
}

/* ----------------------------------------------------------------------
   the farthest a member of a per-site rule's set can lie from its site:
   the shell of an on rule, the bond of an off rule (held at the shell of
   the on rule of its type, or at the rc of an exch or swap2 rule of it, or
   at the pair cutoff, with a stretched bond caught by site_pair_prepass),
   rc for an exch keeper, 2 rc for an exch attacker (its keepers lie within
   rc and their departing atoms within rc of those), 2 rc for a swap2 atom
   (the far end of a quartet lies two edges away)
------------------------------------------------------------------------- */

double FixBondKinetic::site_reach() const
{
  double r = 0.0;
  for (const Channel &ch : channels) {
    if (ch.site == SITE_NONE) continue;
    if (ch.ctype == CHAN_ON) r = MAX(r, ch.r2);
    if (ch.ctype == CHAN_EXCH) r = MAX(r, (ch.site == SITE_ATTACKER) ? 2.0 * ch.rc : ch.rc);
    if (ch.ctype == CHAN_SWAP2) r = MAX(r, 2.0 * ch.rc);
    if (ch.ctype == CHAN_OFF) {
      double rb = -1.0;
      for (const Channel &on : channels)
        if (on.ctype == CHAN_ON && on.btype == ch.btype) rb = MAX(rb, on.r2);
      if (rb < 0.0)
        for (const Channel &ex : channels)
          if ((ex.ctype == CHAN_EXCH || ex.ctype == CHAN_SWAP2) &&
              (ex.btype == ch.btype || (ex.ctype == CHAN_SWAP2 && ex.btype2 == ch.btype)))
            rb = MAX(rb, ex.rc);
      if (rb < 0.0) rb = force->pair->cutforce;
      r = MAX(r, rb);
    }
  }
  return r;
}

/* ----------------------------------------------------------------------
   the live state a membership is read in
------------------------------------------------------------------------- */

void FixBondKinetic::site_snapshot()
{
  const int nall = atom->nlocal + atom->nghost;
  site_bpa = MAX(1, atom->bond_per_atom);
  site_snp.assign(live_np, live_np + nall);
  site_snt.resize((size_t) nall * site_bpa);
  site_snb.resize((size_t) nall * site_bpa);
  for (int i = 0; i < nall; i++)
    for (int q = 0; q < live_np[i]; q++) {
      site_snt[(size_t) i * site_bpa + q] = live_tag[i][q];
      site_snb[(size_t) i * site_bpa + q] = live_bt[i][q];
    }
}

int FixBondKinetic::sv_np(const SiteView &v, int s) const
{
  int n = v.snap ? site_snp[s] : live_np[s];
  if (v.edit != 0 && (atom->tag[s] == v.ea || atom->tag[s] == v.eb)) n += v.edit;
  return n;
}

int FixBondKinetic::sv_bond(const SiteView &v, int s, tagint ptag) const
{
  const tagint ts = atom->tag[s];
  if (v.edit != 0 && ((ts == v.ea && ptag == v.eb) || (ts == v.eb && ptag == v.ea)))
    return (v.edit > 0) ? v.bt_edit : 0;
  if (v.snap) {
    const size_t o = (size_t) s * site_bpa;
    for (int q = 0; q < site_snp[s]; q++)
      if (site_snt[o + q] == ptag) return site_snb[o + q];
    return 0;
  }
  for (int q = 0; q < live_np[s]; q++)
    if (live_tag[s][q] == ptag) return live_bt[s][q];
  return 0;
}

int FixBondKinetic::sv_type(const SiteView &v, int s) const
{
  if (!tc_on) return atom->type[s];
  if (v.edit != 0 && atom->tag[s] == v.ea) return v.ta;
  if (v.edit != 0 && atom->tag[s] == v.eb) return v.tb;
  return v.snap ? tc_type0[s] : atom->type[s];
}

/* ----------------------------------------------------------------------
   the row that applies to a pair candidate in a view, as pass 1 of the
   subcycle solver and the ssa enumeration resolve it: the off row of a
   bonded pair inside its shell (gate), the on row of an unbonded one
   inside its shell with both caps open.  row -1: none applies
------------------------------------------------------------------------- */

void FixBondKinetic::site_resolve(const Cand &cd, const SiteView &v, PairRes &r) const
{
  r = PairRes();
  const int bt = sv_bond(v, cd.i, cd.tagmax);
  const int ci = sv_np(v, cd.i), cj = sv_np(v, cd.jslot);
  const int si = atom_state(cd.i), sj = atom_state(cd.jslot);
  const int ti = sv_type(v, cd.i), tj = sv_type(v, cd.jslot);
  if (bt > 0) {
    const int row = find_off_row(bt, ti, tj, ci, cj, si, sj);
    if (row < 0) return;
    const Channel &ch = channels[row];
    if ((mode == MODE_GATE || mode == MODE_EQUIL) &&
        !in_shell(ch, cd.rsq, ti, tj, cd.cos_lo, cd.cos_hi))
      return;
    r.row = row;
    r.channel = CHAN_OFF;
    r.bt = bt;
    return;
  }
  // a bond this fix does not manage is permanent here
  auto it = bonded_now.find(pairkey(cd.tagmin, cd.tagmax));
  if (it != bonded_now.end() && !managed_btype[it->second]) return;
  int orient = 0;
  const int row = find_on_row(ti, tj, ci, cj, si, sj, orient);
  if (row < 0) return;
  const Channel &ch = channels[row];
  if (!in_shell(ch, cd.rsq, ti, tj, cd.cos_lo, cd.cos_hi)) return;
  const int capi = orient ? ch.jmaxbond : ch.imaxbond;
  const int capj = orient ? ch.imaxbond : ch.jmaxbond;
  if (!((capi == 0 || ci < capi) && (capj == 0 || cj < capj))) return;
  r.row = row;
  r.channel = CHAN_ON;
  r.bt = ch.btype;
  r.orient = orient;
}

/* ----------------------------------------------------------------------
   is end 0 (the tagmin atom) or end 1 (the tagmax atom) of a pair a site
   of its row?  orient is that of find_on_row(): 0 when the tagmin atom
   matched itype
------------------------------------------------------------------------- */

bool FixBondKinetic::site_end(const Channel &ch, int orient, int end) const
{
  if (ch.site == SITE_NONE) return false;
  if (ch.ctype == CHAN_OFF) return true;
  if (ch.site == SITE_BOTH || ch.itype == ch.jtype) return true;
  const int iend = orient ? 1 : 0;    // the end that matched itype
  return (ch.site == SITE_I) ? (end == iend) : (end != iend);
}

/* ----------------------------------------------------------------------
   the weights of the members of every site's set.  mem is sorted in
   place by (site tag, rule, key), and w[k] is the weight of mem[k] after
   the sort.  A set is keyed by the site's tag, not by the slot a candidate
   reached it through, so a periodic image of the site never forms a second,
   partial set.  Within a set the order is by tags only, so every rank that
   holds the whole set forms the same weights
------------------------------------------------------------------------- */

void FixBondKinetic::site_weights(std::vector<SiteMem> &mem, std::vector<double> &w) const
{
  const tagint *tag = atom->tag;
  auto keyless = [](const SiteMem &a, const SiteMem &b) {
    for (int q = 0; q < 6; q++)
      if (a.key[q] != b.key[q]) return a.key[q] < b.key[q];
    return false;
  };
  std::sort(mem.begin(), mem.end(), [&](const SiteMem &a, const SiteMem &b) {
    if (tag[a.slot] != tag[b.slot]) return tag[a.slot] < tag[b.slot];
    if (a.rule != b.rule) return a.rule < b.rule;
    return keyless(a, b);
  });
  w.assign(mem.size(), 0.0);
  size_t g0 = 0;
  while (g0 < mem.size()) {
    size_t g1 = g0 + 1;
    while (g1 < mem.size() && tag[mem[g1].slot] == tag[mem[g0].slot] &&
           mem[g1].rule == mem[g0].rule)
      g1++;
    const int choose = channels[mem[g0].rule].choose;
    if (choose == CHOOSE_UNIFORM) {
      // choose uniform self: every distinct departing atom a member names
      // as drawable back is one null entry of the draw.  Without self n0 is
      // 0 and the weight is that of plain choose uniform, bit for bit
      int n0 = 0;
      if (channels[mem[g0].rule].chself) {
        std::vector<tagint> nul;
        for (size_t k = g0; k < g1; k++)
          if (mem[k].nulltag > 0) nul.push_back(mem[k].nulltag);
        std::sort(nul.begin(), nul.end());
        n0 = (int) (std::unique(nul.begin(), nul.end()) - nul.begin());
      }
      const double wu = 1.0 / (double) (g1 - g0 + n0);
      for (size_t k = g0; k < g1; k++) w[k] = wu;
    } else {
      // the set is sorted by key, so the first member within reach of the
      // smallest separation is the one with the lowest partner tag among
      // them.  Separations equal in real arithmetic differ in their last
      // bits with the image a rank reads them around, so those within
      // SITETIE of the smallest count as equal: a tie of a symmetric
      // geometry then goes to the lower tag on every rank
      size_t best = g0;
      if (choose == CHOOSE_NEAREST) {
        double smin = mem[g0].sep;
        for (size_t k = g0 + 1; k < g1; k++) smin = MIN(smin, mem[k].sep);
        const double tol = SITETIE * MAX(1.0, channels[mem[g0].rule].r0);
        for (size_t k = g0; k < g1; k++)
          if (mem[k].sep <= smin + tol) {
            best = k;
            break;
          }
      }
      w[best] = 1.0;
    }
    g0 = g1;
  }
}

/* ----------------------------------------------------------------------
   the rate of a candidate from the weights its sites give it: the sum
   over its positions of k(T_s) w_s, linear for the subcycle clock and in
   log space for the logs and the ssa rates.  With one site of weight 1
   the two are the per-candidate rule's numbers bit for bit
------------------------------------------------------------------------- */

double FixBondKinetic::site_klin(const Channel &ch, int rule, int n, const int *slots,
                                 const double *w) const
{
  double k = 0.0;
  for (int p = 0; p < n; p++)
    if (w[p] > 0.0) k += slot_rate(ch, rule, -1, cand_temp(slots[p], slots[p]), 0.0, nullptr) * w[p];
  return k;
}

double FixBondKinetic::site_logk(const Channel &ch, int rule, int n, const int *slots,
                                 const double *w) const
{
  double lk[4];
  double lmax = -INFINITY;
  for (int p = 0; p < n; p++) {
    lk[p] = -INFINITY;
    if (!(w[p] > 0.0)) continue;
    lk[p] = ssa_logk(ch, rule, -1, cand_temp(slots[p], slots[p]), 0.0);
    if (w[p] != 1.0) lk[p] += log(w[p]);
    lmax = MAX(lmax, lk[p]);
  }
  if (!std::isfinite(lmax)) return lmax;
  int nt = 0;
  for (int p = 0; p < n; p++)
    if (lk[p] > -INFINITY) nt++;
  if (nt == 1) return lmax;
  double s = 0.0;
  for (int p = 0; p < n; p++)
    if (lk[p] > -INFINITY) s += exp(lk[p] - lmax);
  return lmax + log(s);
}

/* ----------------------------------------------------------------------
   every pair candidate's row and multiplier in a view, and the weights of
   those whose row is per-site, in site_pres, site_pf and site_wp
------------------------------------------------------------------------- */

void FixBondKinetic::site_pair_prepass(const std::vector<Cand> &pc, const SiteView &v)
{
  const int n = (int) pc.size();
  const int nlocal = atom->nlocal;
  site_pres.assign(n, PairRes());
  site_pf.assign(n, 1.0);
  site_wp.assign(2 * (size_t) n, 0.0);
  std::vector<SiteMem> mem;
  for (int c = 0; c < n; c++) {
    const Cand &cd = pc[c];
    PairRes &r = site_pres[c];
    site_resolve(cd, v, r);
    if (r.row < 0) continue;
    const Channel &ch = channels[r.row];
    if (ch.has_mod())
      site_pf[c] = mod_pair_F(ch, cd.tagmin, cd.tagmax, cd.i < nlocal || cd.jslot < nlocal);
    if (ch.site == SITE_NONE || !(site_pf[c] > 0.0)) continue;
    const double sep = (ch.choose == CHOOSE_NEAREST) ? fabs(sqrt(cd.rsq) - ch.r0) : 0.0;
    const bool decisive = cd.i < nlocal || cd.jslot < nlocal;
    for (int e = 0; e < 2; e++) {
      if (!site_end(ch, r.orient, e)) continue;
      // an off site's set is its bonds, which reach as far as a bond is
      // stretched, past the reach setup holds: a rank that decides a
      // candidate of a ghost site must hold every partner of that site
      const int s = e ? cd.jslot : cd.i;
      if (ch.ctype == CHAN_OFF && decisive && s >= nlocal)
        for (int q = 0; q < npartner[s]; q++)
          if (managed_btype[partner_btype[s][q]] && atom->map(partner_tag[s][q]) < 0)
            error->one(FLERR, Error::NOLASTLINE,
                       "Fix bond/kinetic per-site off rule {}: atom {} has a bond to atom {}, "
                       "which this rank does not hold, so the atom's set of bonds is "
                       "incomplete at step {}.  Raise comm_modify cutoff past the longest "
                       "bond",
                       r.row, atom->tag[s], partner_tag[s][q], update->ntimestep);
      SiteMem m;
      m.slot = s;
      m.rule = r.row;
      m.cand = c;
      m.pos = e;
      m.sep = sep;
      m.key[0] = e ? cd.tagmin : cd.tagmax;    // the partner
      m.key[1] = m.key[2] = m.key[3] = m.key[4] = m.key[5] = 0;
      mem.push_back(m);
    }
  }
  std::vector<double> w;
  site_weights(mem, w);
  for (size_t k = 0; k < mem.size(); k++) site_wp[2 * (size_t) mem[k].cand + mem[k].pos] = w[k];
}

/* ----------------------------------------------------------------------
   the weights of the exch candidates of per-site rules (site_wx) and
   their multipliers (fx, 1 for a rule without one).  A triple has one
   site: its keeper or its attacker
------------------------------------------------------------------------- */

void FixBondKinetic::site_exch_prepass(std::vector<double> &fx)
{
  const int n = (int) xcands.size();
  const int nlocal = atom->nlocal;
  fx.assign(n, 1.0);
  site_wx.assign(n, 0.0);
  std::vector<SiteMem> mem;
  for (int e = 0; e < n; e++) {
    const ExchCand &xc = xcands[e];
    const Channel &ch = channels[xc.chan];
    if (ch.site == SITE_NONE) continue;
    if (ch.has_mod())
      fx[e] = mod_exch_F(ch, xc.taga, xc.tagb, xc.tagc,
                         xc.ia < nlocal || xc.ibslot < nlocal || xc.icslot < nlocal);
    if (!(fx[e] > 0.0)) continue;
    SiteMem m;
    m.rule = xc.chan;
    m.cand = e;
    m.pos = 0;
    m.sep = (ch.choose == CHOOSE_NEAREST) ? fabs(sqrt(xc.rsq_ac) - ch.r0) : 0.0;
    if (ch.site == SITE_KEEPER) {
      m.slot = xc.ia;
      m.key[0] = xc.tagc;    // the new partner, then the departing atom
      // choose uniform self: the departing atom can be drawn back when it
      // would be an attacker of the rule once released, of type ktype and
      // below the attacker cap without its bond to the keeper.  It lies in
      // the zone, since the triple exists, and holds no bond to the keeper
      // after the release
      if (ch.chself && atom->type[xc.ibslot] == ch.ktype &&
          live_np[xc.ibslot] - 1 < ch.xmaxbond)
        m.nulltag = xc.tagb;
    } else {
      m.slot = xc.icslot;
      m.key[0] = xc.taga;
    }
    m.key[1] = xc.tagb;
    m.key[2] = m.key[3] = m.key[4] = m.key[5] = 0;
    mem.push_back(m);
  }
  std::vector<double> w;
  site_weights(mem, w);
  for (size_t k = 0; k < mem.size(); k++) site_wx[mem[k].cand] = w[k];
}

/* ----------------------------------------------------------------------
   the same for swap2 candidates: four sites per quartet, s1 to s4, each
   with its new partner (t1 with t3, t2 with t4) and that separation
------------------------------------------------------------------------- */

void FixBondKinetic::site_swap2_prepass(std::vector<double> &fs)
{
  const int n = (int) scands.size();
  const int nlocal = atom->nlocal;
  fs.assign(n, 1.0);
  site_ws.assign(4 * (size_t) n, 0.0);
  std::vector<SiteMem> mem;
  for (int s = 0; s < n; s++) {
    const Swap2Cand &sc = scands[s];
    const Channel &ch = channels[sc.chan];
    if (ch.site == SITE_NONE) continue;
    if (ch.has_mod()) {
      const tagint t4[4] = {sc.t1, sc.t2, sc.t3, sc.t4};
      fs[s] = mod_swap2_F(ch, t4,
                          sc.s1 < nlocal || sc.s2 < nlocal || sc.s3 < nlocal || sc.s4 < nlocal);
    }
    if (!(fs[s] > 0.0)) continue;
    const int slot[4] = {sc.s1, sc.s2, sc.s3, sc.s4};
    const tagint partner[4] = {sc.t3, sc.t4, sc.t1, sc.t2};
    const double rsq[4] = {sc.rsq_13, sc.rsq_24, sc.rsq_13, sc.rsq_24};
    for (int p = 0; p < 4; p++) {
      SiteMem m;
      m.slot = slot[p];
      m.rule = sc.chan;
      m.cand = s;
      m.pos = p;
      m.sep = (ch.choose == CHOOSE_NEAREST) ? fabs(sqrt(rsq[p]) - ch.r0) : 0.0;
      m.key[0] = partner[p];
      m.key[1] = sc.t1;
      m.key[2] = sc.t2;
      m.key[3] = sc.t3;
      m.key[4] = sc.t4;
      // the two assignments of a cross-type rule tie on every tag
      m.key[5] = ch.cross() ? sc.bt13 : 0;
      mem.push_back(m);
    }
  }
  std::vector<double> w;
  site_weights(mem, w);
  for (size_t k = 0; k < mem.size(); k++) site_ws[4 * (size_t) mem[k].cand + mem[k].pos] = w[k];
}

/* ----------------------------------------------------------------------
   subcycle: the pair candidates of every atom slot, once per window
------------------------------------------------------------------------- */

void FixBondKinetic::site_index()
{
  const int nall = atom->nlocal + atom->nghost;
  site_cstart.assign(nall + 1, 0);
  for (const Cand &cd : cands) {
    site_cstart[cd.i + 1]++;
    if (cd.jslot != cd.i) site_cstart[cd.jslot + 1]++;
  }
  for (int i = 0; i < nall; i++) site_cstart[i + 1] += site_cstart[i];
  site_clist.assign(site_cstart[nall], 0);
  std::vector<int> fill(site_cstart.begin(), site_cstart.end() - 1);
  for (int c = 0; c < (int) cands.size(); c++) {
    site_clist[fill[cands[c].i]++] = c;
    if (cands[c].jslot != cands[c].i) site_clist[fill[cands[c].jslot]++] = c;
  }
}

/* ----------------------------------------------------------------------
   subcycle, entropy column: log of the rate a per-site pair rule gives
   the pair tgt in a view, sum over its sites of k(T_s) w_s, without F.
   Each site's set is formed in that view from the candidates of the site
   atom.  -inf when tgt is not a candidate of the rule there, or its
   weight is 0 at every site (nearest or lowest picking another partner)
------------------------------------------------------------------------- */

double FixBondKinetic::site_pair_logh(int rule, const Cand &tgt, const SiteView &v)
{
  const Channel &ch = channels[rule];
  PairRes r;
  site_resolve(tgt, v, r);
  if (r.row != rule) return -INFINITY;
  if (ch.has_mod() && !(mod_pair_F(ch, tgt.tagmin, tgt.tagmax, false) > 0.0)) return -INFINITY;
  double w[2] = {0.0, 0.0};
  const int slots[2] = {tgt.i, tgt.jslot};
  std::vector<SiteMem> mem;
  std::vector<double> ww;
  for (int e = 0; e < 2; e++) {
    if (!site_end(ch, r.orient, e)) continue;
    const int s = slots[e];
    mem.clear();
    for (int q = site_cstart[s]; q < site_cstart[s + 1]; q++) {
      const Cand &cd = cands[site_clist[q]];
      PairRes rk;
      site_resolve(cd, v, rk);
      if (rk.row != rule) continue;
      const int es = (cd.i == s) ? 0 : 1;
      if (!site_end(ch, rk.orient, es)) continue;
      if (ch.has_mod() && !(mod_pair_F(ch, cd.tagmin, cd.tagmax, false) > 0.0)) continue;
      SiteMem m;
      m.slot = s;
      m.rule = rule;
      m.cand = site_clist[q];
      m.pos = es;
      m.sep = (ch.choose == CHOOSE_NEAREST) ? fabs(sqrt(cd.rsq) - ch.r0) : 0.0;
      m.key[0] = es ? cd.tagmin : cd.tagmax;
      m.key[1] = m.key[2] = m.key[3] = m.key[4] = m.key[5] = 0;
      mem.push_back(m);
    }
    site_weights(mem, ww);
    const tagint partner = e ? tgt.tagmin : tgt.tagmax;
    for (size_t k = 0; k < mem.size(); k++)
      if (mem[k].key[0] == partner) w[e] = ww[k];
  }
  return site_logk(ch, rule, 2, slots, w);
}
