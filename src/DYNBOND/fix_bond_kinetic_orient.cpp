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
   fix bond/kinetic: an orientation gate for directional bonds.

   A director n per atom type, declared once per fix:

     director T bisector BT    n = sum over the bonds of type BT of the
                               unit vector from the partner to the atom
     director T dipole         n = mu

   computed once per window at the frozen geometry, by each owner from its
   atoms' bond partners, and sent to the ghosts.  BT is a bond type the fix
   does not manage, so n is a function of the positions alone.

   orient THI THJ on an on rule gives the itype end the angle THI and the
   jtype end THJ, in degrees or none.  The angles form theta(b, T), one per
   bond type b and atom type T, so that every test of the shell of a rule
   of bond type b reads the same cone for an end of type T, whichever rule
   it is (on, the off rule that inherits the shell in gate and equilibrium
   mode, each edge of a gate-mode swap2).  A type that a newtype map of an
   on or conv rule makes from a named type takes that type's angle, so a
   bonded end keeps the cone of the free type it came from.  An end is inside its cone when
   n . u >= cos(theta) |n|, u the unit vector to the other end, and a weak
   bisector, shorter than 0.1 times its bond count, is inside none.

   The directors do not change inside a window, so a pair's gate result
   does not either, except through a type change (newtype), where theta
   follows the live type.  Admission and the bound then test the distance
   alone, which only loosens the bound.
------------------------------------------------------------------------- */

#include "fix_bond_kinetic.h"

#include "atom.h"
#include "comm.h"
#include "domain.h"
#include "error.h"
#include "math_const.h"
#include "memory.h"

#include <cmath>
#include <cstring>

using namespace LAMMPS_NS;

// below this fraction of its bond count a bisector has no direction
static constexpr double WEAKFRAC = 0.1;

/* ----------------------------------------------------------------------
   director T bisector BT | director T dipole, a fix keyword
------------------------------------------------------------------------- */

void FixBondKinetic::orient_parse_director(int &iarg, int narg, char **arg)
{
  if (iarg + 3 > narg) utils::missing_cmd_args(FLERR, "fix bond/kinetic director", error);
  const int t = utils::expand_type_int(FLERR, arg[iarg + 1], Atom::ATOM, lmp);
  if (t < 1 || t > atom->ntypes)
    error->all(FLERR, iarg + 1, "Fix bond/kinetic director names atom type {}, not one of "
               "the {} atom types", arg[iarg + 1], atom->ntypes);
  if (dir_kind.empty()) {
    dir_kind.assign(atom->ntypes + 1, DIR_NONE);
    dir_bt.assign(atom->ntypes + 1, 0);
  }
  if (dir_kind[t] != DIR_NONE)
    error->all(FLERR, iarg + 1, "Fix bond/kinetic declares two directors for atom type {}",
               t);
  if (strcmp(arg[iarg + 2], "bisector") == 0) {
    if (iarg + 4 > narg)
      utils::missing_cmd_args(FLERR, "fix bond/kinetic director bisector", error);
    const int bt = utils::expand_type_int(FLERR, arg[iarg + 3], Atom::BOND, lmp);
    if (bt < 1 || bt > atom->nbondtypes)
      error->all(FLERR, iarg + 3, "Fix bond/kinetic director bisector names bond type {}, "
                 "not one of the {} bond types", arg[iarg + 3], atom->nbondtypes);
    dir_kind[t] = DIR_BISECTOR;
    dir_bt[t] = bt;
    iarg += 4;
  } else if (strcmp(arg[iarg + 2], "dipole") == 0) {
    dir_kind[t] = DIR_DIPOLE;
    iarg += 3;
  } else
    error->all(FLERR, iarg + 2, "Fix bond/kinetic director needs bisector BT or dipole, got {}",
               arg[iarg + 2]);
  dir_any = true;
}

/* ----------------------------------------------------------------------
   orient THI THJ on an on rule, each an angle in (0, 180] or none
------------------------------------------------------------------------- */

void FixBondKinetic::orient_parse(Channel &ch, int &iarg, int narg, char **arg,
                                  const char *chname)
{
  if (ch.ctype != CHAN_ON)
    error->all(FLERR, iarg,
               "Fix bond/kinetic orient is written on on rules only, not on {}.  In gate and "
               "equilibrium mode an off rule, and in gate mode a swap2 rule, take the angles "
               "of the on rules of their bond type, as they take the shell",
               chname);
  if (iarg + 3 > narg) utils::missing_cmd_args(FLERR, "fix bond/kinetic orient", error);
  auto angle = [&](int k) -> double {
    if (strcmp(arg[k], "none") == 0) return -1.0;
    const double a = utils::numeric(FLERR, arg[k], false, lmp);
    if (!(a > 0.0 && a <= 180.0))
      error->all(FLERR, k, "Fix bond/kinetic orient angle {} is outside (0, 180] degrees",
                 arg[k]);
    return a;
  };
  ch.othi = angle(iarg + 1);
  ch.othj = angle(iarg + 2);
  if (ch.othi < 0.0 && ch.othj < 0.0)
    error->all(FLERR, iarg, "Fix bond/kinetic orient none none sets no angle; leave orient out");
  if (ch.has_orient) error->all(FLERR, iarg, "Fix bond/kinetic rule gives orient twice");
  ch.has_orient = true;
  iarg += 3;
}

/* ----------------------------------------------------------------------
   constructor, after the rules are read: theta(b, T) and the refusals
------------------------------------------------------------------------- */

void FixBondKinetic::orient_setup()
{
  const int nt1 = atom->ntypes + 1;
  const int nbt = atom->nbondtypes;
  for (const Channel &ch : channels)
    if (ch.has_orient) orient_any = true;
  // commflag 9 sends 4 values per atom, and with residence commflag 6 sends
  // the recorded director and type after the position, 9 in all
  // the comm sizes of the directors are set in comm_sizes()
  if (dir_kind.empty()) {
    dir_kind.assign(nt1, DIR_NONE);
    dir_bt.assign(nt1, 0);
  }
  // cos_i and cos_j in rate expressions
  orient_cos_setup();
  if (!dir_any && !orient_any) return;
  if (orient_any && !dir_any)
    error->all(FLERR, Error::NOLASTLINE,
               "Fix bond/kinetic orient needs a director for the atom types it gives an "
               "angle, and the fix declares none");

  for (int t = 1; t < nt1; t++) {
    if (dir_kind[t] == DIR_BISECTOR && managed_btype[dir_bt[t]])
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic director {} bisector {}: bond type {} is managed by the "
                 "fix.  A director must not depend on the bonds the fix makes and breaks",
                 t, dir_bt[t], dir_bt[t]);
    if (dir_kind[t] == DIR_DIPOLE && !atom->mu_flag)
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic director {} dipole needs an atom style with a dipole "
                 "moment (dipole, or hybrid with it)",
                 t);
  }

  // theta(b, T): -2 unset, -1 none, else the angle in degrees
  th_deg.assign((size_t) (nbt + 1) * nt1, -2.0);
  th_cos.assign((size_t) (nbt + 1) * nt1, -1.0);
  orient_bt.assign(nbt + 1, 0);
  for (int c = 0; c < (int) channels.size(); c++) {
    const Channel &ch = channels[c];
    if (ch.ctype != CHAN_ON || !ch.has_orient) continue;
    const int ends[2] = {ch.itype, ch.jtype};
    const double ang[2] = {ch.othi, ch.othj};
    for (int e = 0; e < 2; e++) {
      const int t = ends[e];
      if (ang[e] > 0.0 && dir_kind[t] == DIR_NONE)
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic rule {} gives atom type {} the orient angle {}, but "
                   "type {} has no director",
                   c, t, ang[e], t);
    }
  }
  // every on rule of b with orient names its two ends.  An on rule of b
  // without orient names them as none, so that a type is not gated by one
  // rule of b and free under another
  for (int c = 0; c < (int) channels.size(); c++) {
    const Channel &ch = channels[c];
    if (ch.ctype != CHAN_ON) continue;
    bool borient = false;
    for (const Channel &o : channels)
      if (o.ctype == CHAN_ON && o.btype == ch.btype && o.has_orient) borient = true;
    if (!borient) continue;
    const int ends[2] = {ch.itype, ch.jtype};
    const double ang[2] = {ch.has_orient ? ch.othi : -1.0, ch.has_orient ? ch.othj : -1.0};
    for (int e = 0; e < 2; e++) {
      const size_t k = (size_t) ch.btype * nt1 + ends[e];
      if (th_deg[k] == -2.0) th_deg[k] = ang[e];
      else if (th_deg[k] != ang[e]) {
        auto say = [](double a) { return a > 0.0 ? fmt::format("{}", a) : std::string("none"); };
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic gives atom type {} two orient angles under bond type {}, "
                   "{} and {} (rule {}).  An end's cone is chosen by its atom type, so the on "
                   "rules of one bond type must give a type one angle",
                   ends[e], ch.btype, say(th_deg[k]), say(ang[e]), c);
      }
    }
  }
  // a bonded end keeps the cone of the free type it came from.  newtype on
  // an on rule of b, or on a conv rule into or out of b, can give a bonded
  // end a type no on rule names, whose theta would stay unset, and then the
  // off rule of b tests no cone at that end.  So theta(b, T') takes
  // theta(b, T) for every T' such a map makes from T, closed over chains of
  // maps, and two cones reaching one type are refused, naming the free
  // types they come from
  {
    std::vector<int> from((size_t) (nbt + 1) * nt1, 0);
    for (int b = 1; b <= nbt; b++)
      for (int t = 1; t < nt1; t++)
        if (th_deg[(size_t) b * nt1 + t] != -2.0) from[(size_t) b * nt1 + t] = t;
    bool grew = true;
    while (grew) {
      grew = false;
      for (const Channel &ch : channels) {
        if ((ch.ctype != CHAN_ON && ch.ctype != CHAN_CONV) || ch.newtype.empty()) continue;
        const int bts[2] = {ch.btype, ch.ctype == CHAN_CONV ? ch.bt_to : -1};
        for (int bb : bts) {
          if (bb < 1 || bb > nbt) continue;
          for (const auto &p : ch.newtype) {
            if (p.first < 1 || p.first >= nt1) continue;
            const size_t ks = (size_t) bb * nt1 + p.first, kd = (size_t) bb * nt1 + p.second;
            if (th_deg[ks] == -2.0 || p.second == p.first) continue;
            if (th_deg[kd] == -2.0) {
              th_deg[kd] = th_deg[ks];
              from[kd] = from[ks];
              grew = true;
            } else if (th_deg[kd] != th_deg[ks]) {
              auto say = [](double a) {
                return a > 0.0 ? fmt::format("{}", a) : std::string("none");
              };
              error->all(FLERR, Error::NOLASTLINE,
                         "Fix bond/kinetic: newtype makes atom type {} from types {} and {}, "
                         "whose orient angles under bond type {} are {} and {}.  A bonded "
                         "end keeps the cone of the free type it came from, so the types a "
                         "map joins must have one angle",
                         p.second, from[kd], from[ks], bb, say(th_deg[kd]), say(th_deg[ks]));
            }
          }
        }
      }
    }
  }
  for (int b = 1; b <= nbt; b++)
    for (int t = 1; t < nt1; t++) {
      const size_t k = (size_t) b * nt1 + t;
      if (th_deg[k] > 0.0) {
        th_cos[k] = cos(th_deg[k] * MathConst::MY_PI / 180.0);
        orient_bt[b] = 1;
      }
    }

  // a gate on dissociation: in gate and equilibrium mode the off rules of
  // b take the cone with the shell
  if (orient_any && (mode == MODE_GATE || mode == MODE_EQUIL) && comm->me == 0)
    for (const Channel &ch : channels)
      if (ch.ctype == CHAN_OFF && orient_bt[ch.btype]) {
        error->warning(FLERR,
                       "Fix bond/kinetic {} mode: the off rules of bond type {} take the "
                       "orient cones of its on rules with the shell, so a bond turned out of "
                       "its cone cannot break until it turns back.  Lifetimes can be several "
                       "times those without orient",
                       mode == MODE_GATE ? "gate" : "equilibrium", ch.btype);
        break;
      }

}

/* ----------------------------------------------------------------------
   setup(), after the reach of this run is known: a bead must not change
   to a type whose director is declared differently inside a window, or its
   frozen director would be that of another declaration
------------------------------------------------------------------------- */

void FixBondKinetic::orient_check_newtype()
{
  if (!dir_any || !tc_on) return;
  // both directions of every edge: a type without a director that can
  // become one with a director is refused as well, since its bead would
  // carry no director, or one of the old declaration, for the window
  auto decl = [&](int t) -> std::string {
    if (dir_kind[t] == DIR_BISECTOR) return fmt::format("bisector {}", dir_bt[t]);
    if (dir_kind[t] == DIR_DIPOLE) return std::string("dipole");
    return std::string("no director");
  };
  for (int a = 1; a <= atom->ntypes; a++)
    for (int b = 1; b <= atom->ntypes; b++) {
      if (a == b || !canreach(a, b)) continue;
      if (dir_kind[a] != dir_kind[b] ||
          (dir_kind[a] == DIR_BISECTOR && dir_bt[a] != dir_bt[b]))
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic: newtype lets a bead of atom type {} ({}) become "
                   "type {} ({}).  A director is frozen for the window, so every type a "
                   "bead can reach must declare the director of the type it starts from",
                   a, decl(a), b, decl(b));
    }
}

/* ----------------------------------------------------------------------
   window start: each owner computes the directors of its group atoms from
   their bonds or dipoles at the frozen positions, then sends them to the
   ghosts.  Partner lists are complete for owned atoms here
------------------------------------------------------------------------- */

void FixBondKinetic::orient_window()
{
  if (!dir_any) return;
  const int nlocal = atom->nlocal;
  const int nall = nlocal + atom->nghost;
  odir.assign((size_t) 4 * nall, 0.0);
  for (int i = 0; i < nall; i++) odir[4 * (size_t) i + 3] = -1.0;
  int *type = atom->type;
  int *mask = atom->mask;
  double **x = atom->x;
  for (int i = 0; i < nlocal; i++) {
    if (!(mask[i] & groupbit)) continue;
    const int kind = dir_kind[type[i]];
    if (kind == DIR_NONE) continue;
    double *n = &odir[4 * (size_t) i];
    if (kind == DIR_DIPOLE) {
      double **mu = atom->mu;
      n[0] = mu[i][0];
      n[1] = mu[i][1];
      n[2] = mu[i][2];
      n[3] = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2] > 0.0) ? 1.0 : 0.0;
      continue;
    }
    const int bt = dir_bt[type[i]];
    int nb = 0;
    for (int m = 0; m < npartner[i]; m++) {
      if (partner_btype[i][m] != bt) continue;
      const int k = atom->map(partner_tag[i][m]);
      if (k < 0)
        error->one(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic needs ghost atoms from further away");
      const int kk = domain->closest_image(i, k);
      const double d[3] = {x[i][0] - x[kk][0], x[i][1] - x[kk][1], x[i][2] - x[kk][2]};
      const double l = sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
      if (!(l > 0.0)) continue;
      for (int c = 0; c < 3; c++) n[c] += d[c] / l;
      nb++;
    }
    if (nb == 0)
      error->one(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic: atom {} of type {} has no bond of type {}, from which "
                 "its bisector director is built",
                 atom->tag[i], type[i], bt);
    const double len = sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
    n[3] = (len < WEAKFRAC * nb) ? 0.0 : 1.0;
  }
  commflag = 9;
  comm->forward_comm(this);
}

/* ----------------------------------------------------------------------
   the cosines at the two ends of a pair from the displacement d, a to b
------------------------------------------------------------------------- */

void FixBondKinetic::ends_cos(const double *na, double sa, const double *nb, double sb,
                              const double *d, double &ca, double &cb)
{
  const double dl = sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
  auto one = [&](const double *n, double s, double sign) -> double {
    if (s < 0.0) return COS_NODIR;
    if (s == 0.0 || !(dl > 0.0)) return COS_WEAK;
    const double nl = sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
    double c = sign * (n[0] * d[0] + n[1] * d[1] + n[2] * d[2]) / (nl * dl);
    if (c > 1.0) c = 1.0;
    if (c < -1.0) c = -1.0;
    return c;
  };
  ca = one(na, sa, 1.0);
  cb = one(nb, sb, -1.0);
}

/* ----------------------------------------------------------------------
   the cosines at the ends of the pair (ta, tb) at the frozen geometry,
   read around the images pair_rsq() reads.  COS_NODIR at both ends when an
   atom is not on this rank or no director is declared
------------------------------------------------------------------------- */

void FixBondKinetic::pair_cos(tagint ta, tagint tb, double &ca, double &cb) const
{
  ca = cb = COS_NODIR;
  if (!dir_any) return;
  int ia, ib;
  if (pair_rsq(ta, tb, &ia, &ib) < 0.0) return;
  double **x = atom->x;
  const double d[3] = {x[ib][0] - x[ia][0], x[ib][1] - x[ia][1], x[ib][2] - x[ia][2]};
  const double *na = &odir[4 * (size_t) ia];
  const double *nb = &odir[4 * (size_t) ib];
  ends_cos(na, na[3], nb, nb[3], d, ca, cb);
}

/* ----------------------------------------------------------------------
   is each end of a pair of bond type b inside the cone theta(b, its type)?
   An end of a type no on rule of b gives an angle is not tested
------------------------------------------------------------------------- */

bool FixBondKinetic::gate_pass(int b, int ta, int tb, double ca, double cb) const
{
  if (!orient_bt[b]) return true;
  const size_t nt1 = (size_t) atom->ntypes + 1;
  auto ok = [&](int t, double c) {
    const size_t k = (size_t) b * nt1 + t;
    if (!(th_deg[k] > 0.0)) return true;
    return c <= 1.0 && c >= th_cos[k];
  };
  return ok(ta, ca) && ok(tb, cb);
}

/* ----------------------------------------------------------------------
   cos_i and cos_j in the rate expressions of on, off and conv rules.
   r_setup() has marked the slots that read them, and given them r's path
   and r's refusals.  Here: the directors the ends need, and the symmetry
   an expression needs where the ends cannot be told apart
------------------------------------------------------------------------- */

// is an expression the same with cos_i and cos_j exchanged?  Sampled, at
// one temperature, p = 1, t = 0 and r = 1, on a grid of step 0.01 over
// [-1, 1] and at 64 points at irrational offsets (k times the golden ratio,
// modulo 2, less 1), so that a window of asymmetry narrower than the grid
// step can still meet a point.  A sample is not a proof: the manual says
// the expression must be symmetric by construction
static bool cos_symmetric(const RateSourceNS::Expr &e, double T)
{
  static std::vector<double> g;
  if (g.empty()) {
    for (int k = 0; k <= 200; k++) g.push_back(-1.0 + 0.01 * k);
    const double phi = 0.5 * (1.0 + sqrt(5.0));
    for (int k = 1; k <= 64; k++) g.push_back(fmod(k * phi, 2.0) - 1.0);
  }
  for (double a : g)
    for (double b : g) {
      if (b <= a) continue;
      double u, v;
      std::string err;
      const bool ok1 = e.eval_r(T, 1.0, 0.0, 1.0, u, err, a, b);
      const bool ok2 = e.eval_r(T, 1.0, 0.0, 1.0, v, err, b, a);
      if (ok1 != ok2) return false;
      if (!ok1) continue;
      if (std::isnan(u) && std::isnan(v)) continue;
      if (!(fabs(u - v) <= 1.0e-12 * MAX(1.0, MAX(fabs(u), fabs(v))))) return false;
    }
  return true;
}

void FixBondKinetic::orient_cos_setup()
{
  static const char *kindname[] = {"on", "off", "exch", "conv", "swap2"};
  const int nrule = (int) channels.size();
  rule_cos.assign(nrule, 0);
  rule_cos_sym.assign(nrule, 1);
  const double Tprobe = (t_target > 0.0) ? t_target : 1.0;
  for (int c = 0; c < nrule; c++) {
    const Channel &ch = channels[c];
    const int np = ch.paths.empty() ? 1 : (int) ch.paths.size();
    for (int q = 0; q < np; q++) {
      const int slot = pathslot(c, ch.paths.empty() ? -1 : q);
      if (!slot_cos[slot]) continue;
      rule_cos[c] |= slot_cos[slot];
      const RateSourceNS::Source &src = ch.paths.empty() ? ch.src : ch.paths[q].src;
      if (!cos_symmetric(src.expr, Tprobe)) rule_cos_sym[c] = 0;
    }
    if (rule_cos[c]) any_cos = true;
  }
  if (!any_cos) return;
  if (!dir_any)
    error->all(FLERR, Error::NOLASTLINE,
               "Fix bond/kinetic rate expression reads cos_i or cos_j, but the fix declares "
               "no director");
  for (int c = 0; c < nrule; c++) {
    const Channel &ch = channels[c];
    if (!rule_cos[c]) continue;
    if (ch.ctype == CHAN_ON) {
      if ((rule_cos[c] & 1) && dir_kind[ch.itype] == DIR_NONE)
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic rule {} reads cos_i, but its itype {} has no director",
                   c, ch.itype);
      if ((rule_cos[c] & 2) && dir_kind[ch.jtype] == DIR_NONE)
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic rule {} reads cos_j, but its jtype {} has no director",
                   c, ch.jtype);
      if (ch.itype == ch.jtype && !rule_cos_sym[c])
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic rule {} has itype = jtype = {}, so its two ends cannot "
                   "be told apart, and its expression is not symmetric in cos_i and cos_j",
                   c, ch.itype);
      continue;
    }
    // off and conv: the ends are told apart by the on rules of the bond type
    bool anyon = false, same = false;
    for (const Channel &on : channels)
      if (on.ctype == CHAN_ON && on.btype == ch.btype) {
        anyon = true;
        if (on.itype == on.jtype) same = true;
      }
    if ((!anyon || same) && !rule_cos_sym[c])
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic rule {} ({}) reads cos_i or cos_j, and bond type {} has {}, "
                 "so the two ends of its bonds cannot be told apart.  Its expression must "
                 "then be symmetric in cos_i and cos_j, and it is not",
                 c, kindname[ch.ctype], ch.btype,
                 anyon ? "an on rule with itype = jtype" : "no on rule");
  }
}

/* ----------------------------------------------------------------------
   cos_i and cos_j of rule ch for a pair: the tagmin end has type tlo and
   cosine clo, the tagmax end thi and chi.  On an on rule, i is the itype
   end (orient as find_on_row() gives it, or -1 to read it from the types).
   On off and conv, i is the end whose type is the itype of the on rule of
   the bond type that matches the pair's types.  Where no such rule tells
   the ends apart, the expression must be symmetric (setup refuses what it
   can see), and the run stops here otherwise, naming the pair
------------------------------------------------------------------------- */

void FixBondKinetic::cos_ij(const Channel &ch, int orient, int tlo, int thi, double clo,
                            double chi, tagint lo, tagint hi, double &ci, double &cj) const
{
  const int c = (int) (&ch - &channels[0]);
  if (!any_cos || !rule_cos[c]) {
    ci = clo;
    cj = chi;
    return;
  }
  int o = 0;
  if (ch.ctype == CHAN_ON) {
    if (orient >= 0) o = orient;
    else if (ch.itype != ch.jtype && thi == ch.itype && tlo == ch.jtype) o = 1;
  } else {
    bool told = false;
    for (const Channel &on : channels) {
      if (on.ctype != CHAN_ON || on.btype != ch.btype) continue;
      if (!((tlo == on.itype && thi == on.jtype) || (thi == on.itype && tlo == on.jtype)))
        continue;
      if (on.itype != on.jtype) {
        o = (tlo == on.itype) ? 0 : 1;
        told = true;
      }
      break;
    }
    if (!told && !rule_cos_sym[c])
      error->one(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic rule {} reads cos_i or cos_j, and its expression is not "
                 "symmetric in them, but no on rule of bond type {} tells the ends of the "
                 "pair {} {} (atom types {} and {}) apart",
                 c, ch.btype, lo, hi, tlo, thi);
  }
  ci = o ? chi : clo;
  cj = o ? clo : chi;
  if ((rule_cos[c] & 1) && ci == COS_NODIR)
    error->one(FLERR, Error::NOLASTLINE,
               "Fix bond/kinetic rule {} reads cos_i at atom {} of the pair {} {}, whose type "
               "{} has no director",
               c, o ? hi : lo, lo, hi, o ? thi : tlo);
  if ((rule_cos[c] & 2) && cj == COS_NODIR)
    error->one(FLERR, Error::NOLASTLINE,
               "Fix bond/kinetic rule {} reads cos_j at atom {} of the pair {} {}, whose type "
               "{} has no director",
               c, o ? lo : hi, lo, hi, o ? tlo : thi);
}

/* ----------------------------------------------------------------------
   end of a run: how many rate evaluations read a weak end as cos = 0
------------------------------------------------------------------------- */

void FixBondKinetic::orient_post_run()
{
  if (!any_cos) return;
  bigint n = cos_weak_n, nall = 0;
  MPI_Allreduce(&n, &nall, 1, MPI_LMP_BIGINT, MPI_SUM, world);
  if (nall > 0 && comm->me == 0)
    error->warning(FLERR,
                   "Fix bond/kinetic: {} rate evaluations in this run read cos_i or cos_j at "
                   "an end whose bisector was weak (below 0.1 of its bond count), as 0, no "
                   "preferred direction.  The orient gate counts such an end as outside "
                   "every cone",
                   nall);
  cos_weak_n = 0;
}

// the live type of a local atom, for the inline helpers of the header
int FixBondKinetic::atom_type(int i) const
{
  return atom->type[i];
}
