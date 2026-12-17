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
   fix bond/kinetic: r in rate expressions and the bond-only acceptance.

   r is the separation of the candidate pair at the frozen geometry of the
   window, on on, off and conv rules.  A slot that reads it is evaluated
   per candidate, at the pair's squared separation that every rate lookup
   of the pair family passes down, in the bound as in both solvers.  A
   candidate's r is fixed for the window, so its rate at that r is its own
   bound term, as a Bell tension is, and a bond made inside the window
   breaks at the frozen r of its pair in the support.

   accept bond takes the Metropolis dU from the bond terms of the bonds
   made and broken alone, leaving out the 1-2 pair switch.  The records
   and the energy audit keep the full dU.
------------------------------------------------------------------------- */

#include "fix_bond_kinetic.h"

#include "atom.h"
#include "compute.h"
#include "error.h"
#include "modify.h"
#include "update.h"

#include <cmath>

using namespace LAMMPS_NS;

static constexpr double RBIG = 1.0e300;

/* ----------------------------------------------------------------------
   constructor, after counts_setup(): which slots read r, and the refusals
------------------------------------------------------------------------- */

void FixBondKinetic::r_setup()
{
  static const char *kindname[] = {"on", "off", "exch", "conv", "swap2"};
  slot_reads_r.assign(npathslot, 0);
  slot_cos.assign(npathslot, 0);
  any_r = false;
  if (temp_expr.uses_r() || press_expr.uses_r())
    error->all(FLERR, Error::NOLASTLINE,
               "Fix bond/kinetic {} expression reads r, the separation of a candidate "
               "pair.  A control is one number per window and has no pair",
               temp_expr.uses_r() ? "temp protocol" : "press");
  if (temp_expr.uses_cos() || press_expr.uses_cos())
    error->all(FLERR, Error::NOLASTLINE,
               "Fix bond/kinetic {} expression reads cos_i or cos_j, the orientation of the "
               "ends of a candidate pair.  A control is one number per window and has no pair",
               temp_expr.uses_cos() ? "temp protocol" : "press");
  for (int c = 0; c < (int) channels.size(); c++) {
    const Channel &ch = channels[c];
    const int np = ch.paths.empty() ? 1 : (int) ch.paths.size();
    for (int q = 0; q < np; q++) {
      const RateSourceNS::Source &src = ch.paths.empty() ? ch.src : ch.paths[q].src;
      if (src.kind == RateSourceNS::SRC_ARRHENIUS || src.use_table) continue;
      // cos_i and cos_j are read per candidate as r is, so a slot reading
      // them takes r's path and r's refusals
      const bool rcos = src.expr.uses_cos();
      if (rcos && !src.expr.uses_r()) {
        if (ch.ctype == CHAN_EXCH || ch.ctype == CHAN_SWAP2)
          error->all(FLERR, Error::NOLASTLINE,
                     "Fix bond/kinetic rule {} ({}) expression \"{}\" reads cos_i or cos_j, "
                     "the orientation of the two ends of the pair of an on, off or conv rule.  "
                     "{} {} event has {} pairs, and a rate expression cannot name them",
                     c, kindname[ch.ctype], src.expr.source(),
                     (ch.ctype == CHAN_EXCH) ? "An" : "A", kindname[ch.ctype],
                     (ch.ctype == CHAN_EXCH) ? "two" : "four");
        if (src.expr.uses_counts())
          error->all(FLERR, Error::NOLASTLINE,
                     "Fix bond/kinetic rule {} expression \"{}\" reads both cos_i or cos_j "
                     "and a count.  The rate then differs per candidate and changes inside "
                     "the window, which needs a bound per candidate that the fix does "
                     "not have",
                     c, src.expr.source());
      }
      if (rcos)
        slot_cos[pathslot(c, ch.paths.empty() ? -1 : q)] =
            (src.expr.uses_cos_i() ? 1 : 0) | (src.expr.uses_cos_j() ? 2 : 0);
      if (!src.expr.uses_r() && !rcos) continue;
      if (ch.ctype == CHAN_EXCH || ch.ctype == CHAN_SWAP2)
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic rule {} ({}) expression \"{}\" reads r.  r is the "
                   "separation of the pair of an on, off or conv rule.  {} {} event has "
                   "{} distances, and a rate expression cannot name them",
                   c, kindname[ch.ctype], src.expr.source(),
                   (ch.ctype == CHAN_EXCH) ? "An" : "A", kindname[ch.ctype],
                   (ch.ctype == CHAN_EXCH) ? "two" : "four");
      if (src.expr.uses_counts())
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic rule {} expression \"{}\" reads both r and a count.  "
                   "The rate then differs per candidate and changes inside the window, "
                   "which needs a bound per candidate that the fix does not have",
                   c, src.expr.source());
      slot_reads_r[pathslot(c, ch.paths.empty() ? -1 : q)] = 1;
      any_r = true;
    }
  }

  if (accept_mode == ACCEPT_BOND) {
    if (mode != MODE_METROPOLIS)
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic accept bond needs mode metropolis, the only mode with an "
                 "acceptance");
    if (tc_on)
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic accept bond cannot be used with newtype.  The pair "
                 "energy of a type change is part of the MD energy as much as the 1-2 "
                 "pair switch is, and accept bond would leave it out without saying so");
    for (const auto &ch : channels)
      if (ch.tdecl[0] > 0 || ch.tdecl[1] > 0 || ch.tdecl[2] > 0 || ch.tdecl2[0] > 0 ||
          ch.tdecl2[1] > 0 || ch.tdecl2[2] > 0)
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic accept bond cannot be used with declared angle, "
                   "dihedral or improper types.  Their energy is part of the MD energy as "
                   "much as the 1-2 pair switch is, and accept bond would leave it out "
                   "without saying so");
  }
}

/* ----------------------------------------------------------------------
   the log rate of a slot that reads r, for a pair at squared separation
   rsq, as evaluate_window_sources() forms the others at this window's T,
   p and t.  rsq < 0 means a caller passed no pair, which is a missing
   argument in this file's callers, never an input error
------------------------------------------------------------------------- */

double FixBondKinetic::r_slot_logk(int slot, double rsq, double ci, double cj) const
{
  // slot_rule is filled for every slot by counts_setup()
  const int c = slot_rule[slot];
  const Channel &ch = channels[c];
  const int path = ch.paths.empty() ? -1 : slot - pathslot(c, 0);
  const RateSourceNS::Source &src = (path < 0) ? ch.src : ch.paths[path].src;
  if (rsq < 0.0)
    error->one(FLERR, Error::NOLASTLINE,
               "Fix bond/kinetic internal error: rule {} reads r, but its rate was asked "
               "for without a pair separation",
               c);
  const double A = (path < 0) ? ch.prefac : ch.paths[path].prefac;
  const double ne = (path < 0) ? ch.nexp : ch.paths[path].nexp;
  const double r = sqrt(rsq);
  // cos_i and cos_j: cos_ij() has ordered them and refused an end with no
  // director, so what is left outside [-1, 1] is a weak director, no
  // preferred direction, which reads 0
  if (slot_cos[slot]) {
    if (((slot_cos[slot] & 1) && ci == COS_UNSET) || ((slot_cos[slot] & 2) && cj == COS_UNSET))
      error->one(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic internal error: rule {} reads cos_i or cos_j, but its rate "
                 "was asked for without them",
                 c);
    const bool wi = (slot_cos[slot] & 1) && ci > 1.0;
    const bool wj = (slot_cos[slot] & 2) && cj > 1.0;
    if (wi) ci = 0.0;
    if (wj) cj = 0.0;
    if (wi || wj) cos_weak_n++;
  }
  double v;
  std::string err;
  if (!src.expr.eval_r(win_temp, win_press, win_time, r, v, err, ci, cj))
    error->one(FLERR, Error::NOLASTLINE,
               "Fix bond/kinetic rule {} expression \"{}\" at r = {:.10g}: {}", c,
               src.expr.source(), r, err);
  if (src.kind == RateSourceNS::SRC_BARRIER) {
    if (!std::isfinite(v))
      error->one(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic rule {} expression \"{}\" gives the barrier {:.10g} at "
                 "r = {:.10g}",
                 c, src.expr.source(), v, r);
    double lk = log(A) - v / (kB * win_temp);
    if (ne != 0.0) lk += ne * log(win_temp);
    return lk;
  }
  if (src.kind == RateSourceNS::SRC_RATE) {
    if (!std::isfinite(v) || v < 0.0)
      error->one(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic rule {} expression \"{}\" gives the rate {:.10g} at "
                 "r = {:.10g}.  It must be finite and nonnegative",
                 c, src.expr.source(), v, r);
    return (v > 0.0) ? log(v) : -RBIG;
  }
  if (!std::isfinite(v))
    error->one(FLERR, Error::NOLASTLINE,
               "Fix bond/kinetic rule {} expression \"{}\" gives the lograte {:.10g} at "
               "r = {:.10g}",
               c, src.expr.source(), v, r);
  return v;
}

/* ----------------------------------------------------------------------
   the bond terms alone of a two-bond exchange at frozen coordinates: the
   two created bonds less the two removed ones (swap2_energy() without the
   pair terms), for accept bond
------------------------------------------------------------------------- */

double FixBondKinetic::swap2_bond_energy(const Swap2Cand &sc)
{
  double tn;
  // each edge at its own bond type
  return bond_energy(sc.bt13, sc.s1, sc.s3, sc.rsq_13, tn) +
      bond_energy(sc.bt24, sc.s2, sc.s4, sc.rsq_24, tn) -
      bond_energy(sc.bt12, sc.s1, sc.s2, sc.rsq_12, tn) -
      bond_energy(sc.bt34, sc.s3, sc.s4, sc.rsq_34, tn);
}

/* ----------------------------------------------------------------------
   mtemp ID: the temperature of the Metropolis acceptance from a compute
   temp, as fix bond/swap takes it, read once per window at its start.
   The proposal rates do not read it and the acceptance is at most 1, so
   no bound term changes.  A reproduction option, not a default
------------------------------------------------------------------------- */

void FixBondKinetic::mtemp_setup()
{
  if (mtemp_id.empty()) return;
  if (mode == MODE_EQUIL)
    error->all(FLERR, Error::NOLASTLINE,
               "Fix bond/kinetic mtemp is not supported in mode equilibrium, whose hazards "
               "come from one target at one temperature");
  if (mode != MODE_METROPOLIS)
    error->all(FLERR, Error::NOLASTLINE,
               "Fix bond/kinetic mtemp needs mode metropolis, the only mode with an "
               "acceptance");
}

void FixBondKinetic::mtemp_init()
{
  if (mtemp_id.empty()) return;
  mtemp_c = modify->get_compute_by_id(mtemp_id);
  if (!mtemp_c)
    error->all(FLERR, Error::NOLASTLINE, "Fix bond/kinetic mtemp compute {} does not exist",
               mtemp_id);
  if (!mtemp_c->scalar_flag || !utils::strmatch(mtemp_c->style, "^temp"))
    error->all(FLERR, Error::NOLASTLINE,
               "Fix bond/kinetic mtemp compute {} is not a temperature compute (style {})",
               mtemp_id, mtemp_c->style);
}

void FixBondKinetic::mtemp_window()
{
  if (mtemp_id.empty()) return;
  if (mtemp_c->invoked_scalar != update->ntimestep) mtemp_c->compute_scalar();
  mtemp_value = mtemp_c->scalar;
  if (!(mtemp_value > 0.0) || !std::isfinite(mtemp_value))
    error->all(FLERR, Error::NOLASTLINE,
               "Fix bond/kinetic mtemp compute {} gives the temperature {:.10g} at step {}; "
               "the Metropolis acceptance needs a positive, finite temperature",
               mtemp_id, mtemp_value, update->ntimestep);
}
