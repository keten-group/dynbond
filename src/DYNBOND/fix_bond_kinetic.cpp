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
   fix bond/kinetic: rate-based, temperature-dependent dynamic bonding.

   Every candidate event is a Poisson process with a physical rate
   k = A T^n exp(-Ea/kB T) (optional Bell factor on off-events).  Each
   Nevery window of length D = Nevery*dt is processed with the first-
   reaction method: every candidate draws a tentative time tau = -ln(u)/k
   from a counter-based RNG keyed on (min ID, max ID, timestep, channel,
   subcycle), fires if tau <= D_sub, and conflicts are resolved per atom
   by the smallest draw.  If max_i K_i * D exceeds ratecap the window is
   subcycled automatically so realized kinetics are Nevery-invariant.

   The counter-based keying makes every rank that can see a candidate
   draw bitwise-identical numbers with zero communication.
------------------------------------------------------------------------- */

#include "fix_bond_kinetic.h"


#include "atom.h"
#include "bond.h"
#include "comm.h"
#include "compute_chunk_atom.h"
#include "domain.h"
#include "error.h"
#include "fix_bond_history.h"
#include "label_map.h"
#include "force.h"
#include "memory.h"
#include "modify.h"
#include "neigh_list.h"
#include "neigh_request.h"
#include "neighbor.h"
#include "pair.h"
#include "update.h"

#include "counter_rng.h"

#include <algorithm>
#include <cfloat>
#include <climits>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>

using namespace LAMMPS_NS;
using namespace FixConst;

static constexpr double BIG = 1.0e300;
static constexpr double RATECAP = 0.02;    // max K_i * D_sub per subwindow
// at most this many subwindows per window: at the default cap of 0.02 a
// window with K_hat D above 10^4 is refused
static constexpr int MAXSUBCYCLE = 500000;
// SSA guard: an exact reaction loop has no built-in bound on the number of
// events in one window.  Runaway rates must abort with diagnostics, never
// clip a rate or truncate the window silently.
static constexpr bigint MAXSSAEVENTS = 10000000;
// rxlog format: an equilibrium-mode rule declares its construction (nu, g0,
// kT) on its S line, E lines carry id4 bt_from bt_to, and the channel names
// include conv and swap2
static constexpr int RXLOG_VERSION = 5;
// layout of the small global restart record written by this fix: the
// definition digest covers every rule field (types, cutoffs, caps,
// selectors), g0, nu and the per-type equilibrium offsets, and the reaction
// entropy accumulator and the count of undefined events travel as global
// totals, placed on rank 0 by the reading run
static constexpr int FIXRESTART_VERSION = 5;
// sentinel: this (rule, path) slot has no cached source and takes the Arrhenius path
static constexpr double NOT_CACHED = 1.0e308;
// residence diagnostic.  The window should be short against the time a
// candidate stays inside its reach: the convergence rule is D/W <= RESRATIO,
// with W the running mean residence.  The warning waits for RESMINEXITS
// geometric exits, and for at least as many exits as the list holds now,
// before it judges.  The reasons for both numbers are in the manual.
static constexpr double RESRATIO = 0.1;
static constexpr bigint RESMINEXITS = 100;
// W of a rule with no geometric condition (off outside gate and
// equilibrium, conv): there is no reach to stay in
static constexpr double RESNONE = -1.0;

// The pair styles whose energy is a sum of independent pair terms that
// single() reproduces: the energy domain of solver ssa and mode direct, and
// the domain in which the pair energy of a type change is computed.  Exact
// names plus the accelerator suffixes, which are the same physics
static bool pairstyle_listed(const char *name)
{
  static const char *ok[] = {"zero", "lj/cut", "lj/expand", "soft", "morse",
                             "table", "harmonic/cut", "yukawa", "lj96/cut",
                             "lj/gromacs", "nm/cut", nullptr};
  static const char *accel[] = {"/omp", "/intel", "/opt", "/gpu", "/kk", nullptr};
  for (int q = 0; ok[q]; q++) {
    const size_t n = strlen(ok[q]);
    if (strncmp(name, ok[q], n) != 0) continue;
    if (name[n] == 0) return true;
    for (int r = 0; accel[r]; r++)
      if (strcmp(name + n, accel[r]) == 0) return true;
  }
  return false;
}

static inline bool is_channel_name(const char *s)
{
  return strcmp(s, "on") == 0 || strcmp(s, "off") == 0 || strcmp(s, "exch") == 0 ||
      strcmp(s, "conv") == 0 || strcmp(s, "swap2") == 0;
}

/* ---------------------------------------------------------------------- */

FixBondKinetic::FixBondKinetic(LAMMPS *lmp, int narg, char **arg) :
    Fix(lmp, narg, arg), elogname(nullptr), elogfp(nullptr), rxlogname(nullptr),
    rxlogfp(nullptr), statevar_name(nullptr),
    state_index(-1), chunk_id(nullptr), cchunk(nullptr), pertemp(nullptr), nmax_atoms(0),
    npartner(nullptr), partner_tag(nullptr), partner_btype(nullptr), live_np(nullptr),
    live_tag(nullptr), live_bt(nullptr), ratesum(nullptr), wtau(nullptr), wid(nullptr),
    changedflag(nullptr), npathslot(0), resx(nullptr), list(nullptr)
{
  if (narg < 8) utils::missing_cmd_args(FLERR, "fix bond/kinetic", error);

  nevery = utils::inumeric(FLERR, arg[3], false, lmp);
  if (nevery <= 0) error->all(FLERR, 3, "Illegal fix bond/kinetic nevery value {}", nevery);

  force_reneighbor = 1;
  // a small global record: what the sources were, so a restart that
  // restates the fix cannot silently continue a different process
  restart_global = 1;
  next_reneighbor = -1;
  scalar_flag = 1;
  vector_flag = 1;
  size_vector = 6;    // grown by npathslot once the channels are parsed
  sigma_local = 0.0;
  nsigma_undef = 0;
  global_freq = 1;
  extscalar = 0;
  extvector = 0;
  dynamic_group_allow = 1;

  mode = MODE_GATE;
  tempmode = TEMP_TARGET;
  solver = SOLVER_SUBCYCLE;
  temp_ctrl = press_ctrl = CTRL_CONST;
  press_const = 0.0;
  win_temp = win_press = win_time = 0.0;
  proto_dt = -1.0;
  proto_nevery = -1;
  proto_last_t = -1.0;
  any_new_source = any_protocol = false;
  rxlog_declared = false;
  t_target = -1.0;
  ema_tau = 0.0;
  rngseed = 0;
  eq_g0 = eq_nu = 0.0;
  eq_g0_set = eq_nu_set = false;
  eq_extended = false;
  eq_itype = eq_jtype = -1;
  any_conv_chan = any_swap2_chan = false;
  eqdumpname = nullptr;
  eqdumpfp = nullptr;
  eqdump_block = 0;
  unit_src = 0;
  unit_name = nullptr;
  unit_index = -1;
  unit_on = uterm_on = sp_on = sp_walk = mol_on = false;
  uterm_maxatoms = 64;
  for (int k = 0; k < 3; k++) ttab_kind[k] = uterm_kind[k] = false;
  res_on = true;
  ratecap = RATECAP;
  maxevents = MAXSSAEVENTS;

  // global keywords, then channel blocks

  int iarg = 4;
  while (iarg < narg) {
    if (strcmp(arg[iarg], "rngseed") == 0) {
      if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix bond/kinetic rngseed", error);
      rngseed = utils::inumeric(FLERR, arg[iarg + 1], false, lmp);
      if (rngseed <= 0) error->all(FLERR, iarg + 1, "Fix bond/kinetic rngseed must be positive");
      iarg += 2;
    } else if (strcmp(arg[iarg], "temp") == 0) {
      if (iarg + 3 > narg) utils::missing_cmd_args(FLERR, "fix bond/kinetic temp", error);
      if (strcmp(arg[iarg + 1], "target") == 0) {
        tempmode = TEMP_TARGET;
        t_target = utils::numeric(FLERR, arg[iarg + 2], false, lmp);
        if (t_target <= 0.0)
          error->all(FLERR, iarg + 2, "Fix bond/kinetic target temperature must be positive");
      } else if (strcmp(arg[iarg + 1], "ema") == 0) {
        tempmode = TEMP_EMA;
        ema_tau = utils::numeric(FLERR, arg[iarg + 2], false, lmp);
        if (ema_tau <= 0.0)
          error->all(FLERR, iarg + 2, "Fix bond/kinetic ema time constant must be positive");
      } else if (strcmp(arg[iarg + 1], "chunk") == 0) {
        tempmode = TEMP_CHUNK;
        chunk_id = utils::strdup(arg[iarg + 2]);
      } else if (strcmp(arg[iarg + 1], "protocol") == 0) {
        // a prescribed, uniform T(t); NOT a thermostat, it moves rates only
        tempmode = TEMP_PROTOCOL;
        any_protocol = true;
        std::string err;
        if (strcmp(arg[iarg + 2], "expr") == 0) {
          if (iarg + 4 > narg)
            utils::missing_cmd_args(FLERR, "fix bond/kinetic temp protocol expr", error);
          temp_ctrl = CTRL_EXPR;
          if (!temp_expr.compile(arg[iarg + 3], err))
            error->all(FLERR, iarg + 3, "Fix bond/kinetic temp protocol expression: {}",
                       err);
          // live counts belong to the rate sources of rules.  A control is
          // evaluated once per window without them, where every count would
          // read 1
          if (temp_expr.uses_counts())
            error->all(FLERR, iarg + 3,
                       "Fix bond/kinetic temp protocol expression \"{}\" reads a count.  "
                       "nbK, ncQ and nc are read only by the rate sources of rules",
                       arg[iarg + 3]);
          // a constant protocol is still a protocol for bookkeeping
          iarg += 1;
        } else if (strcmp(arg[iarg + 2], "table") == 0) {
          if (iarg + 4 > narg)
            utils::missing_cmd_args(FLERR, "fix bond/kinetic temp protocol table", error);
          temp_ctrl = CTRL_TABLE;
          if (!temp_table.load(arg[iarg + 3], update->unit_style, err))
            error->all(FLERR, iarg + 3, "Fix bond/kinetic temp protocol table: {}", err);
          if (temp_table.axis != "t" || temp_table.ordinate != "temperature")
            error->all(FLERR, iarg + 3,
                       "Fix bond/kinetic temp protocol table needs axis t and ordinate "
                       "temperature, got axis {} ordinate {}",
                       temp_table.axis, temp_table.ordinate);
          iarg += 1;
        } else
          error->all(FLERR, iarg + 2,
                     "Fix bond/kinetic temp protocol needs expr or table, got {}",
                     arg[iarg + 2]);
      } else
        error->all(FLERR, iarg + 1, "Unknown fix bond/kinetic temp option {}", arg[iarg + 1]);
      iarg += 3;
    } else if (strcmp(arg[iarg], "mode") == 0) {
      if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix bond/kinetic mode", error);
      if (strcmp(arg[iarg + 1], "gate") == 0) mode = MODE_GATE;
      else if (strcmp(arg[iarg + 1], "metropolis") == 0) mode = MODE_METROPOLIS;
      else if (strcmp(arg[iarg + 1], "direct") == 0) mode = MODE_DIRECT;
      else if (strcmp(arg[iarg + 1], "equilibrium") == 0) mode = MODE_EQUIL;
      else error->all(FLERR, iarg + 1, "Unknown fix bond/kinetic mode {}", arg[iarg + 1]);
      iarg += 2;
    } else if (strcmp(arg[iarg], "elog") == 0) {
      if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix bond/kinetic elog", error);
      elogname = utils::strdup(arg[iarg + 1]);
      iarg += 2;
    } else if (strcmp(arg[iarg], "rxlog") == 0) {
      // opt-in versioned per-event diagnostic log; the elog format is
      // untouched by it
      if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix bond/kinetic rxlog", error);
      rxlogname = utils::strdup(arg[iarg + 1]);
      iarg += 2;
    } else if (strcmp(arg[iarg], "press") == 0) {
      // a prescribed pressure CONTROL value seen by rate sources.  It is not
      // a barostat command and it is not an inferred local stress.
      if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix bond/kinetic press", error);
      std::string err;
      if (strcmp(arg[iarg + 1], "expr") == 0) {
        if (iarg + 3 > narg)
          utils::missing_cmd_args(FLERR, "fix bond/kinetic press expr", error);
        press_ctrl = CTRL_EXPR;
        any_protocol = true;
        if (!press_expr.compile(arg[iarg + 2], err))
          error->all(FLERR, iarg + 2, "Fix bond/kinetic press expression: {}", err);
        // live counts: as for the temp protocol above
        if (press_expr.uses_counts())
          error->all(FLERR, iarg + 2,
                     "Fix bond/kinetic press expression \"{}\" reads a count.  nbK, ncQ "
                     "and nc are read only by the rate sources of rules",
                     arg[iarg + 2]);
        iarg += 3;
      } else if (strcmp(arg[iarg + 1], "table") == 0) {
        if (iarg + 3 > narg)
          utils::missing_cmd_args(FLERR, "fix bond/kinetic press table", error);
        press_ctrl = CTRL_TABLE;
        any_protocol = true;
        if (!press_table.load(arg[iarg + 2], update->unit_style, err))
          error->all(FLERR, iarg + 2, "Fix bond/kinetic press table: {}", err);
        if (press_table.axis != "t" || press_table.ordinate != "pressure")
          error->all(FLERR, iarg + 2,
                     "Fix bond/kinetic press table needs axis t and ordinate pressure, "
                     "got axis {} ordinate {}",
                     press_table.axis, press_table.ordinate);
        iarg += 3;
      } else {
        press_ctrl = CTRL_CONST;
        press_const = utils::numeric(FLERR, arg[iarg + 1], false, lmp);
        iarg += 2;
      }
    } else if (strcmp(arg[iarg], "solver") == 0) {
      if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix bond/kinetic solver", error);
      if (strcmp(arg[iarg + 1], "subcycle") == 0) solver = SOLVER_SUBCYCLE;
      else if (strcmp(arg[iarg + 1], "ssa") == 0) solver = SOLVER_SSA;
      else error->all(FLERR, iarg + 1, "Unknown fix bond/kinetic solver {}", arg[iarg + 1]);
      iarg += 2;
    } else if (strcmp(arg[iarg], "residence") == 0) {
      // the residence diagnostic changes no event, so the keyword is not
      // part of the restart digest: a run may turn it on or off on restart
      if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix bond/kinetic residence", error);
      res_on = utils::logical(FLERR, arg[iarg + 1], false, lmp);
      iarg += 2;
    } else if (strcmp(arg[iarg], "termmix") == 0) {
      // the type of a term through differently declared bond types
      termmix_parse(iarg, narg, arg);
    } else if (strcmp(arg[iarg], "mtemp") == 0) {
      // the Metropolis temperature from a compute temp
      if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix bond/kinetic mtemp", error);
      mtemp_id = arg[iarg + 1];
      iarg += 2;
    } else if (strcmp(arg[iarg], "accept") == 0) {
      // the energy of the Metropolis test: full, or the bond term of the
      // bonds made and broken alone
      if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix bond/kinetic accept", error);
      if (strcmp(arg[iarg + 1], "full") == 0) accept_mode = ACCEPT_FULL;
      else if (strcmp(arg[iarg + 1], "bond") == 0) accept_mode = ACCEPT_BOND;
      else
        error->all(FLERR, iarg + 1, "Fix bond/kinetic accept must be full or bond, not {}",
                   arg[iarg + 1]);
      iarg += 2;
    } else if (strcmp(arg[iarg], "maxevents") == 0) {
      if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix bond/kinetic maxevents", error);
      maxevents = utils::bnumeric(FLERR, arg[iarg + 1], false, lmp);
      if (maxevents <= 0)
        error->all(FLERR, iarg + 1, "Fix bond/kinetic maxevents must be positive");
      iarg += 2;
    } else if (strcmp(arg[iarg], "ratecap") == 0) {
      // ceiling on max_i K_i * D_sub: the one-event-per-atom-per-subwindow
      // truncation biases realized grid-flip probabilities at first order
      // in D_sub (relative rate bias ~ K D_sub / 2), so the cap bounds the
      // discretization error of realized rates at ~ratecap/2
      if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix bond/kinetic ratecap", error);
      ratecap = utils::numeric(FLERR, arg[iarg + 1], false, lmp);
      if (ratecap <= 0.0 || ratecap > 1.0)
        error->all(FLERR, iarg + 1, "Fix bond/kinetic ratecap must be in (0, 1]");
      iarg += 2;
    } else if (strcmp(arg[iarg], "g0") == 0) {
      // free-energy offset per managed bond, energy units.  Negative
      // favours bonding.  Only mode equilibrium reads it.
      if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix bond/kinetic g0", error);
      eq_g0 = utils::numeric(FLERR, arg[iarg + 1], false, lmp);
      if (!std::isfinite(eq_g0))
        error->all(FLERR, iarg + 1, "Fix bond/kinetic g0 must be finite");
      eq_g0_set = true;
      iarg += 2;
    } else if (strcmp(arg[iarg], "nu") == 0) {
      // symmetric attempt scale, inverse time units.  It is NOT a promise
      // that either accepted rate equals it: only the downhill one does.
      if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix bond/kinetic nu", error);
      eq_nu = utils::numeric(FLERR, arg[iarg + 1], false, lmp);
      if (!(eq_nu > 0.0) || !std::isfinite(eq_nu))
        error->all(FLERR, iarg + 1, "Fix bond/kinetic nu must be positive and finite");
      eq_nu_set = true;
      iarg += 2;
    } else if (strcmp(arg[iarg], "gb") == 0) {
      // free-energy offset of ONE managed bond type; with two managed types
      // every type needs one.  Validated once the rules are known.
      if (iarg + 3 > narg) utils::missing_cmd_args(FLERR, "fix bond/kinetic gb", error);
      const int bt = utils::expand_type_int(FLERR, arg[iarg + 1], Atom::BOND, lmp);
      const double g = utils::numeric(FLERR, arg[iarg + 2], false, lmp);
      if (!std::isfinite(g)) error->all(FLERR, iarg + 2, "Fix bond/kinetic gb value must be finite");
      gb_args.emplace_back(bt, g);
      iarg += 3;
    } else if (strcmp(arg[iarg], "gcount") == 0) {
      // gcount T d_1 ... d_m: the k-th managed bond of an atom of type T adds
      // d_k to Phi.  The values run to the next token that is not a number;
      // their count is checked against the on cap at setup
      if (iarg + 3 > narg || !utils::is_double(arg[iarg + 2]))
        error->all(FLERR, iarg,
                   "Fix bond/kinetic gcount needs an atom type and at least one value");
      const int t = utils::expand_type_int(FLERR, arg[iarg + 1], Atom::ATOM, lmp);
      std::vector<double> d;
      int k = iarg + 2;
      while (k < narg && utils::is_double(arg[k])) {
        d.push_back(utils::numeric(FLERR, arg[k], false, lmp));
        if (!std::isfinite(d.back()))
          error->all(FLERR, k, "Fix bond/kinetic gcount values must be finite");
        k++;
      }
      gcount_args.emplace_back(t, d);
      iarg = k;
    } else if (strcmp(arg[iarg], "eqdump") == 0) {
      // every eligible event of every SSA enumeration, with its accepted
      // rate, for the offline detailed-balance diagnostic
      if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix bond/kinetic eqdump", error);
      eqdumpname = utils::strdup(arg[iarg + 1]);
      iarg += 2;
    } else if (strcmp(arg[iarg], "director") == 0) {
      // the director of an atom type
      orient_parse_director(iarg, narg, arg);
    } else if (strcmp(arg[iarg], "statevar") == 0) {
      if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix bond/kinetic statevar", error);
      if (!utils::strmatch(arg[iarg + 1], "^i_"))
        error->all(FLERR, iarg + 1,
                   "Fix bond/kinetic statevar must name a custom integer vector (i_name)");
      statevar_name = utils::strdup(arg[iarg + 1]);
      iarg += 2;
    } else if (strcmp(arg[iarg], "unit") == 0) {
      // the repeat unit of an atom
      unit_parse(iarg, narg, arg);
    } else if (strcmp(arg[iarg], "termtype") == 0) {
      // a term type by the atom types of its path
      termtype_parse(iarg, narg, arg);
    } else if (is_channel_name(arg[iarg])) {
      break;
    } else
      error->all(FLERR, iarg, "Unknown fix bond/kinetic keyword {}", arg[iarg]);
  }

  // channel blocks

  while (iarg < narg) {
    Channel ch;
    ch.btype = ch.itype = ch.jtype = ch.ktype = ch.bt_to = -1;
    ch.keeper = -1;
    ch.r1 = ch.r2 = ch.rc = -1.0;
    ch.prefac = -1.0;
    ch.nexp = 0.0;
    ch.ea = -1.0;
    ch.bellx = 0.0;
    ch.imaxbond = ch.jmaxbond = 0;
    ch.coordi = ch.coordj = -1;
    ch.statei = ch.statej = INT_MIN;

    const char *chname = arg[iarg];
    if (strcmp(chname, "on") == 0) ch.ctype = CHAN_ON;
    else if (strcmp(chname, "off") == 0) ch.ctype = CHAN_OFF;
    else if (strcmp(chname, "exch") == 0) ch.ctype = CHAN_EXCH;
    else if (strcmp(chname, "conv") == 0) ch.ctype = CHAN_CONV;
    else if (strcmp(chname, "swap2") == 0) ch.ctype = CHAN_SWAP2;
    else error->all(FLERR, iarg, "Unknown fix bond/kinetic channel {}", chname);
    iarg++;

    int npath_declared = -1;    // set by the pathways keyword
    bool parent_rate = false;   // parent carried its own A / n / Ea / bell
    bool rmin_given = false;    // exch rmin, and where its value was
    int rmin_arg = -1;

    while (iarg < narg) {
      if (is_channel_name(arg[iarg])) break;
      if (strcmp(arg[iarg], "btype") == 0) {
        if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix bond/kinetic btype", error);
        ch.btype = utils::expand_type_int(FLERR, arg[iarg + 1], Atom::BOND, lmp);
        iarg += 2;
        // swap2 btype B1 B2: a second bond type makes the rule a cross-type
        // one, which takes one bond of each type
        if (ch.ctype == CHAN_SWAP2 && iarg < narg &&
            (utils::is_integer(arg[iarg]) ||
             (atom->labelmapflag && atom->lmap->find_type(arg[iarg], Atom::BOND) > 0))) {
          ch.btype2 = utils::expand_type_int(FLERR, arg[iarg], Atom::BOND, lmp);
          iarg++;
        }
      } else if (strcmp(arg[iarg], "allow") == 0 && ch.ctype == CHAN_SWAP2) {
        // allow I J B: an edge of bond type B may join atom types I and J.
        // Given at least once, every edge of the rule must be listed
        if (iarg + 4 > narg) utils::missing_cmd_args(FLERR, "fix bond/kinetic allow", error);
        const int ti = utils::expand_type_int(FLERR, arg[iarg + 1], Atom::ATOM, lmp);
        const int tj = utils::expand_type_int(FLERR, arg[iarg + 2], Atom::ATOM, lmp);
        const int b = utils::expand_type_int(FLERR, arg[iarg + 3], Atom::BOND, lmp);
        if (ti < 1 || ti > atom->ntypes || tj < 1 || tj > atom->ntypes)
          error->all(FLERR, iarg + 1, "Fix bond/kinetic swap2 allow {} {}: not atom types",
                     arg[iarg + 1], arg[iarg + 2]);
        ch.allow.push_back({MIN(ti, tj), MAX(ti, tj), b});
        iarg += 4;
      } else if (strcmp(arg[iarg], "itype") == 0 &&
                 (ch.ctype == CHAN_ON || ch.ctype == CHAN_SWAP2)) {
        if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix bond/kinetic itype", error);
        ch.itype = utils::expand_type_int(FLERR, arg[iarg + 1], Atom::ATOM, lmp);
        iarg += 2;
      } else if (strcmp(arg[iarg], "jtype") == 0 &&
                 (ch.ctype == CHAN_ON || ch.ctype == CHAN_SWAP2)) {
        if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix bond/kinetic jtype", error);
        ch.jtype = utils::expand_type_int(FLERR, arg[iarg + 1], Atom::ATOM, lmp);
        iarg += 2;
      } else if (strcmp(arg[iarg], "ktype") == 0 && ch.ctype == CHAN_EXCH) {
        if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix bond/kinetic ktype", error);
        ch.ktype = utils::expand_type_int(FLERR, arg[iarg + 1], Atom::ATOM, lmp);
        iarg += 2;
      } else if (strcmp(arg[iarg], "keeper") == 0 && ch.ctype == CHAN_EXCH) {
        // which END of the bond keeps it.  ktype names the attacker C; this
        // names A in A-B + C -> A-C + B.  Without it both endpoints are
        // offered as A, which is right for a symmetric chemistry
        if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix bond/kinetic keeper", error);
        ch.keeper = utils::expand_type_int(FLERR, arg[iarg + 1], Atom::ATOM, lmp);
        if (ch.keeper < 1)
          error->all(FLERR, iarg + 1, "Fix bond/kinetic keeper {} is not an atom type",
                     arg[iarg + 1]);
        iarg += 2;
      } else if (strcmp(arg[iarg], "to") == 0 && ch.ctype == CHAN_CONV) {
        if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix bond/kinetic to", error);
        ch.bt_to = utils::expand_type_int(FLERR, arg[iarg + 1], Atom::BOND, lmp);
        iarg += 2;
      } else if (strcmp(arg[iarg], "gate") == 0 && ch.ctype == CHAN_ON) {
        if (iarg + 3 > narg) utils::missing_cmd_args(FLERR, "fix bond/kinetic gate", error);
        ch.r1 = utils::numeric(FLERR, arg[iarg + 1], false, lmp);
        ch.r2 = utils::numeric(FLERR, arg[iarg + 2], false, lmp);
        if (ch.r1 < 0.0 || ch.r2 <= ch.r1)
          error->all(FLERR, iarg + 1, "Invalid fix bond/kinetic gate shell [{}, {}]", ch.r1,
                     ch.r2);
        iarg += 3;
      } else if (strcmp(arg[iarg], "rc") == 0 &&
                 (ch.ctype == CHAN_ON || ch.ctype == CHAN_EXCH || ch.ctype == CHAN_SWAP2)) {
        // an off or conv rule has no cutoff of its own, so rc is an unknown
        // keyword there
        if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix bond/kinetic rc", error);
        ch.rc = utils::numeric(FLERR, arg[iarg + 1], false, lmp);
        if (ch.rc <= 0.0) error->all(FLERR, iarg + 1, "Invalid fix bond/kinetic rc {}", ch.rc);
        iarg += 2;
      } else if (strcmp(arg[iarg], "rmin") == 0 && ch.ctype == CHAN_EXCH) {
        // the inner radius of the exchange zone, checked against rc once the
        // block is read
        if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix bond/kinetic rmin", error);
        if (rmin_given) error->all(FLERR, iarg, "Fix bond/kinetic exch rule gives rmin twice");
        ch.rmin = utils::numeric(FLERR, arg[iarg + 1], false, lmp);
        rmin_given = true;
        rmin_arg = iarg + 1;
        iarg += 2;
      } else if (strcmp(arg[iarg], "A") == 0) {
        if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix bond/kinetic A", error);
        ch.prefac = utils::numeric(FLERR, arg[iarg + 1], false, lmp);
        if (ch.prefac <= 0.0)
          error->all(FLERR, iarg + 1, "Fix bond/kinetic rate prefactor must be positive");
        parent_rate = true;
        iarg += 2;
      } else if (strcmp(arg[iarg], "n") == 0) {
        if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix bond/kinetic n", error);
        ch.nexp = utils::numeric(FLERR, arg[iarg + 1], false, lmp);
        parent_rate = true;
        iarg += 2;
      } else if (strcmp(arg[iarg], "Ea") == 0) {
        if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix bond/kinetic Ea", error);
        ch.ea = utils::numeric(FLERR, arg[iarg + 1], false, lmp);
        if (ch.ea < 0.0)
          error->all(FLERR, iarg + 1, "Fix bond/kinetic activation energy must be >= 0");
        parent_rate = true;
        iarg += 2;
      } else if (strcmp(arg[iarg], "bell") == 0 && ch.ctype == CHAN_OFF) {
        if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix bond/kinetic bell", error);
        ch.bellx = utils::numeric(FLERR, arg[iarg + 1], false, lmp);
        parent_rate = true;
        iarg += 2;
      } else if ((strcmp(arg[iarg], "barrier") == 0 || strcmp(arg[iarg], "rate") == 0 ||
                  strcmp(arg[iarg], "lograte") == 0)) {
        if (ch.ea >= 0.0)
          error->all(FLERR, iarg,
                     "Fix bond/kinetic {} block gives both Ea and {}; only one rate "
                     "source is allowed",
                     chname, arg[iarg]);
        parse_source(ch.src, iarg, narg, arg, chname);
      } else if (strcmp(arg[iarg], "pathways") == 0 && ch.ctype == CHAN_OFF) {
        if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix bond/kinetic pathways", error);
        npath_declared = utils::inumeric(FLERR, arg[iarg + 1], false, lmp);
        if (npath_declared < 1)
          error->all(FLERR, iarg + 1, "Fix bond/kinetic pathways count must be >= 1");
        iarg += 2;
      } else if (strcmp(arg[iarg], "path") == 0 && ch.ctype == CHAN_OFF) {
        // one named child pathway: label, then its own rate keywords, up to
        // the next path or the next channel block
        if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix bond/kinetic path", error);
        Pathway pw;
        pw.label = arg[iarg + 1];
        pw.prefac = -1.0;
        pw.nexp = 0.0;
        pw.ea = -1.0;
        pw.bellx = 0.0;
        const int label_arg = iarg + 1;
        if (pw.label.empty() || pw.label == "A" || pw.label == "n" || pw.label == "Ea" ||
            pw.label == "bell" || pw.label == "path")
          error->all(FLERR, label_arg, "Fix bond/kinetic path needs a label before its rate");
        for (const auto &q : ch.paths)
          if (q.label == pw.label)
            error->all(FLERR, label_arg, "Duplicate fix bond/kinetic path label {}", pw.label);
        iarg += 2;
        while (iarg < narg) {
          if (strcmp(arg[iarg], "path") == 0 || is_channel_name(arg[iarg])) break;
          if (strcmp(arg[iarg], "A") == 0) {
            if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix bond/kinetic path A", error);
            pw.prefac = utils::numeric(FLERR, arg[iarg + 1], false, lmp);
            if (pw.prefac <= 0.0)
              error->all(FLERR, iarg + 1,
                         "Fix bond/kinetic path rate prefactor must be positive");
            iarg += 2;
          } else if (strcmp(arg[iarg], "n") == 0) {
            if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix bond/kinetic path n", error);
            pw.nexp = utils::numeric(FLERR, arg[iarg + 1], false, lmp);
            iarg += 2;
          } else if (strcmp(arg[iarg], "Ea") == 0) {
            if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix bond/kinetic path Ea", error);
            pw.ea = utils::numeric(FLERR, arg[iarg + 1], false, lmp);
            if (pw.ea < 0.0)
              error->all(FLERR, iarg + 1,
                         "Fix bond/kinetic path activation energy must be >= 0");
            iarg += 2;
          } else if (strcmp(arg[iarg], "bell") == 0) {
            if (iarg + 2 > narg)
              utils::missing_cmd_args(FLERR, "fix bond/kinetic path bell", error);
            pw.bellx = utils::numeric(FLERR, arg[iarg + 1], false, lmp);
            iarg += 2;
          } else if (strcmp(arg[iarg], "barrier") == 0 ||
                     strcmp(arg[iarg], "rate") == 0 ||
                     strcmp(arg[iarg], "lograte") == 0) {
            if (pw.ea >= 0.0)
              error->all(FLERR, iarg,
                         "Fix bond/kinetic path {} gives both Ea and {}; only one rate "
                         "source is allowed",
                         pw.label, arg[iarg]);
            parse_source(pw.src, iarg, narg, arg, pw.label.c_str());
          } else if (strcmp(arg[iarg], "angle") == 0 || strcmp(arg[iarg], "dihedral") == 0 ||
                     strcmp(arg[iarg], "improper") == 0) {
            // a declaration belongs to the rule, wherever it is written
            term_parse(ch, iarg, narg, arg, chname);
          } else if (strcmp(arg[iarg], "catalyst") == 0 || strcmp(arg[iarg], "coop") == 0) {
            // so does a rate modifier: it multiplies every child
            mod_parse(ch, iarg, narg, arg, chname);
          } else
            error->all(FLERR, iarg, "Unknown fix bond/kinetic path keyword {}", arg[iarg]);
        }
        {
          const int k = pw.src.kind;
          if (k == RateSourceNS::SRC_ARRHENIUS) {
            if (pw.prefac < 0.0 || pw.ea < 0.0)
              error->all(FLERR, label_arg, "Fix bond/kinetic path {} needs A and Ea",
                         pw.label);
          } else if (k == RateSourceNS::SRC_BARRIER) {
            if (pw.prefac < 0.0)
              error->all(FLERR, label_arg,
                         "Fix bond/kinetic path {} with a barrier source still needs A",
                         pw.label);
          } else {
            if (pw.prefac >= 0.0 || pw.nexp != 0.0 || pw.ea >= 0.0)
              error->all(FLERR, label_arg,
                         "Fix bond/kinetic path {} gives A, n or Ea together with a "
                         "direct rate source; a rate is already the whole number",
                         pw.label);
          }
          if (k == RateSourceNS::SRC_BARRIER && pw.ea >= 0.0)
            error->all(FLERR, label_arg,
                       "Fix bond/kinetic path {} gives both Ea and a barrier source; the "
                       "barrier already is the activation term",
                       pw.label);
          if (k != RateSourceNS::SRC_ARRHENIUS && pw.bellx != 0.0)
            error->all(FLERR, label_arg,
                       "Fix bond/kinetic path {} combines bell with a supplied rate "
                       "source; that would multiply two descriptions of the same force "
                       "dependence.  Put the force dependence in the source",
                       pw.label);
        }
        ch.paths.push_back(pw);
      } else if (strcmp(arg[iarg], "newtype") == 0) {
        // newtype WHO T: the atom type a reacting bead takes at the event.
        // WHO is a role on exch, whose roles are positional, and an atom
        // type on every other rule, whose beads differ only by type
        if (iarg + 3 > narg) utils::missing_cmd_args(FLERR, "fix bond/kinetic newtype", error);
        int who;
        if (ch.ctype == CHAN_EXCH) {
          if (strcmp(arg[iarg + 1], "keeper") == 0) who = NT_KEEPER;
          else if (strcmp(arg[iarg + 1], "departing") == 0) who = NT_DEPARTING;
          else if (strcmp(arg[iarg + 1], "attacker") == 0) who = NT_ATTACKER;
          else
            error->all(FLERR, iarg + 1,
                       "Fix bond/kinetic exch newtype names a role, keeper, departing or "
                       "attacker, not {}: one atom type can sit in two roles of an exchange",
                       arg[iarg + 1]);
        } else {
          who = utils::expand_type_int(FLERR, arg[iarg + 1], Atom::ATOM, lmp);
          if (who < 1 || who > atom->ntypes)
            error->all(FLERR, iarg + 1, "Fix bond/kinetic newtype {} is not an atom type",
                       arg[iarg + 1]);
        }
        const int nt = utils::expand_type_int(FLERR, arg[iarg + 2], Atom::ATOM, lmp);
        if (nt < 1 || nt > atom->ntypes)
          error->all(FLERR, iarg + 2, "Fix bond/kinetic newtype {} is not an atom type",
                     arg[iarg + 2]);
        if (who == nt)
          error->all(FLERR, iarg + 2,
                     "Fix bond/kinetic newtype {} {} changes nothing", arg[iarg + 1],
                     arg[iarg + 2]);
        for (const auto &p : ch.newtype)
          if (p.first == who)
            error->all(FLERR, iarg + 1, "Fix bond/kinetic {} block gives newtype {} twice",
                       chname, arg[iarg + 1]);
        ch.newtype.emplace_back(who, nt);
        iarg += 3;
      } else if (strcmp(arg[iarg], "maxbond") == 0 && ch.ctype == CHAN_EXCH) {
        // the attacker's cap: one value, at least 1
        if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix bond/kinetic maxbond", error);
        ch.xmaxbond = utils::inumeric(FLERR, arg[iarg + 1], false, lmp);
        if (ch.xmaxbond < 1)
          error->all(FLERR, iarg + 1,
                     "Fix bond/kinetic exch maxbond {} is not a cap: an exch rule takes one "
                     "value, the managed bonds an attacker may carry before the exchange "
                     "plus one, and it must be finite, at least 1.  maxbond 0 means "
                     "unlimited only on on rules",
                     arg[iarg + 1]);
        if (ch.xmaxbond_set) error->all(FLERR, iarg, "Fix bond/kinetic exch rule gives maxbond twice");
        ch.xmaxbond_set = true;
        iarg += 2;
      } else if (strcmp(arg[iarg], "maxbond") == 0 && ch.ctype == CHAN_ON) {
        if (iarg + 3 > narg) utils::missing_cmd_args(FLERR, "fix bond/kinetic maxbond", error);
        ch.imaxbond = utils::inumeric(FLERR, arg[iarg + 1], false, lmp);
        ch.jmaxbond = utils::inumeric(FLERR, arg[iarg + 2], false, lmp);
        if (ch.imaxbond < 0 || ch.jmaxbond < 0)
          error->all(FLERR, iarg + 1, "Fix bond/kinetic maxbond values must be >= 0");
        iarg += 3;
      } else if (strcmp(arg[iarg], "coord") == 0 &&
                 (ch.ctype == CHAN_ON || ch.ctype == CHAN_OFF)) {
        if (iarg + 3 > narg) utils::missing_cmd_args(FLERR, "fix bond/kinetic coord", error);
        ch.coordi = (strcmp(arg[iarg + 1], "*") == 0)
                        ? -1
                        : utils::inumeric(FLERR, arg[iarg + 1], false, lmp);
        ch.coordj = (strcmp(arg[iarg + 2], "*") == 0)
                        ? -1
                        : utils::inumeric(FLERR, arg[iarg + 2], false, lmp);
        iarg += 3;
      } else if (strcmp(arg[iarg], "state") == 0 &&
                 (ch.ctype == CHAN_ON || ch.ctype == CHAN_OFF)) {
        if (iarg + 3 > narg) utils::missing_cmd_args(FLERR, "fix bond/kinetic state", error);
        ch.statei = (strcmp(arg[iarg + 1], "*") == 0)
                        ? INT_MIN
                        : utils::inumeric(FLERR, arg[iarg + 1], false, lmp);
        ch.statej = (strcmp(arg[iarg + 2], "*") == 0)
                        ? INT_MIN
                        : utils::inumeric(FLERR, arg[iarg + 2], false, lmp);
        iarg += 3;
      } else if (strcmp(arg[iarg], "class") == 0 && ch.ctype == CHAN_EXCH) {
        // the unit contexts of the removed and the made bond
        if (iarg + 3 > narg) utils::missing_cmd_args(FLERR, "fix bond/kinetic class", error);
        auto ctx = [&](int at) {
          if (strcmp(arg[at], "any") == 0) return (int) CTX_ANY;
          if (strcmp(arg[at], "intra") == 0) return (int) CTX_INTRA;
          if (strcmp(arg[at], "inter") == 0) return (int) CTX_INTER;
          error->all(FLERR, at, "Fix bond/kinetic class takes intra, inter or any, not {}",
                     arg[at]);
          return 0;
        };
        ch.cls_from = ctx(iarg + 1);
        ch.cls_to = ctx(iarg + 2);
        iarg += 3;
      } else if (strcmp(arg[iarg], "molecule") == 0 &&
                 (ch.ctype == CHAN_EXCH || ch.ctype == CHAN_SWAP2)) {
        // same or different connected piece of the bond graph
        if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix bond/kinetic molecule", error);
        if (strcmp(arg[iarg + 1], "same") == 0) ch.molfilt = MOL_SAME;
        else if (strcmp(arg[iarg + 1], "diff") == 0) ch.molfilt = MOL_DIFF;
        else if (strcmp(arg[iarg + 1], "any") == 0) ch.molfilt = MOL_ANY;
        else
          error->all(FLERR, iarg + 1, "Fix bond/kinetic molecule takes same, diff or any, not {}",
                     arg[iarg + 1]);
        iarg += 2;
      } else if (strcmp(arg[iarg], "angle") == 0 || strcmp(arg[iarg], "dihedral") == 0 ||
                 strcmp(arg[iarg], "improper") == 0) {
        // angle, dihedral, improper T|none
        term_parse(ch, iarg, narg, arg, chname);
      } else if (strcmp(arg[iarg], "catalyst") == 0 || strcmp(arg[iarg], "coop") == 0) {
        // local rate modifiers
        mod_parse(ch, iarg, narg, arg, chname);
      } else if (strcmp(arg[iarg], "site") == 0 || strcmp(arg[iarg], "choose") == 0) {
        // per-site proposals
        site_parse(ch, iarg, narg, arg, chname);
      } else if (strcmp(arg[iarg], "orient") == 0) {
        // the orientation gate
        orient_parse(ch, iarg, narg, arg, chname);
      } else
        error->all(FLERR, iarg, "Unknown fix bond/kinetic {} keyword {}", chname, arg[iarg]);
    }

    // per-block validation

    if (ch.btype < 1 || ch.btype > atom->nbondtypes)
      error->all(FLERR, Error::NOLASTLINE, "Invalid bond type {} in fix bond/kinetic {} block",
                 ch.btype, chname);

    // pathways: a parent owns the selector, its children own the rates.
    // Mixed parent/child rate definitions are ambiguous and are rejected,
    // never merged.
    if (!ch.paths.empty()) {
      if (parent_rate)
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic off block with pathways must not also carry A, n, Ea "
                   "or bell; put every rate on a path");
      if (npath_declared < 0)
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic off block has path blocks but no pathways count");
      if ((int) ch.paths.size() != npath_declared)
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic off block declares pathways {} but supplies {} path "
                   "blocks",
                   npath_declared, ch.paths.size());
    } else {
      if (npath_declared >= 0)
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic off block declares pathways {} but supplies no path "
                   "blocks",
                   npath_declared);
      const int k = ch.src.kind;
      if (k == RateSourceNS::SRC_ARRHENIUS) {
        // mode equilibrium derives both rates, so its rules are REQUIRED
        // to carry no rate; the check below rejects one that does
        if (mode != MODE_EQUIL && (ch.prefac < 0.0 || ch.ea < 0.0))
          error->all(FLERR, Error::NOLASTLINE, "Fix bond/kinetic {} block needs A and Ea",
                     chname);
      } else if (k == RateSourceNS::SRC_BARRIER) {
        if (ch.prefac < 0.0)
          error->all(FLERR, Error::NOLASTLINE,
                     "Fix bond/kinetic {} block with a barrier source still needs A",
                     chname);
      } else {
        if (ch.prefac >= 0.0 || ch.nexp != 0.0 || ch.ea >= 0.0)
          error->all(FLERR, Error::NOLASTLINE,
                     "Fix bond/kinetic {} block gives A, n or Ea together with a direct "
                     "rate source; a rate is already the whole number",
                     chname);
      }
      // Ea AFTER a barrier source reaches here rather than the parser's
      // one-source test, and it is two descriptions of the same activation
      if (k == RateSourceNS::SRC_BARRIER && ch.ea >= 0.0)
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic {} block gives both Ea and a barrier source; the "
                   "barrier already is the activation term",
                   chname);
      if (k != RateSourceNS::SRC_ARRHENIUS && ch.bellx != 0.0)
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic {} block combines bell with a supplied rate source; "
                   "that would multiply two descriptions of the same force dependence.  "
                   "Put the force dependence in the source",
                   chname);
    }
    // mode equilibrium DERIVES both rates, so a rule that also supplies
    // one is ambiguous.  Refuse it rather than silently overriding it, and
    // then write the attempt scale into the Arrhenius fields so the
    // rest of the rate machinery needs no special case at all.
    if (mode == MODE_EQUIL) {
      if (!ch.paths.empty())
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic mode equilibrium does not support pathways: "
                   "competing named exits have no single reverse");
      if (ch.prefac >= 0.0 || ch.nexp != 0.0 || ch.ea >= 0.0 || ch.bellx != 0.0 ||
          ch.src.kind != RateSourceNS::SRC_ARRHENIUS)
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic {} block supplies a rate (A, n, Ea, bell, barrier, "
                   "rate or lograte) under mode equilibrium, which derives both hazards "
                   "from g0 and nu.  Remove the rate keywords from the rule",
                   chname);
      if (ch.coordi >= 0 || ch.coordj >= 0 || ch.statei != INT_MIN ||
          ch.statej != INT_MIN)
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic mode equilibrium does not support coord or state "
                   "selectors: a selector can change value across the move, so the "
                   "reverse would be governed by a different rule.  A step whose weight "
                   "depends on how many bonds a site holds is written with gcount");
      ch.prefac = 1.0;    // replaced by nu once the global keywords are known
      ch.ea = 0.0;
      ch.nexp = 0.0;
      ch.bellx = 0.0;
    }

    if (ch.ctype == CHAN_ON) {
      if (ch.itype < 1 || ch.itype > atom->ntypes || ch.jtype < 1 || ch.jtype > atom->ntypes)
        error->all(FLERR, Error::NOLASTLINE, "Fix bond/kinetic on block needs valid itype/jtype");
      if (ch.r2 < 0.0 && ch.rc < 0.0)
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic on block needs a gate shell or rc cutoff");
      if (ch.r2 < 0.0 && ch.rc > 0.0) {    // metropolis-style proposal sphere
        ch.r1 = 0.0;
        ch.r2 = ch.rc;
      }
    }
    if (ch.ctype == CHAN_EXCH && (ch.ktype < 1 || ch.ktype > atom->ntypes || ch.rc <= 0.0))
      error->all(FLERR, Error::NOLASTLINE, "Fix bond/kinetic exch block needs ktype and rc");
    if (rmin_given) {
      if (!(ch.rmin > 0.0) || !(ch.rmin < ch.rc))
        error->all(FLERR, rmin_arg,
                   "Fix bond/kinetic exch rmin {} must lie between 0 and rc {}: it is the "
                   "inner radius of the zone",
                   ch.rmin, ch.rc);
      // the support stays reciprocal, but the mode's own checks have no test
      // with an inner radius
      if (mode == MODE_EQUIL)
        error->all(FLERR, rmin_arg,
                   "Fix bond/kinetic exch rmin is not supported in mode equilibrium");
    }
    if (ch.ctype == CHAN_EXCH && ch.keeper != -1 &&
        (ch.keeper < 1 || ch.keeper > atom->ntypes))
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic exch keeper {} is not an atom type", ch.keeper);
    if (ch.ctype == CHAN_ON && ch.itype == ch.jtype && ch.imaxbond != ch.jmaxbond)
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic maxbond values must match when itype equals jtype");

    if (ch.ctype == CHAN_CONV) {
      if (ch.bt_to < 1 || ch.bt_to > atom->nbondtypes)
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic conv block needs a valid destination bond type (to)");
      if (ch.bt_to == ch.btype)
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic conv block converts bond type {} to itself", ch.btype);
    }
    if (ch.ctype == CHAN_SWAP2) {
      if (ch.rc <= 0.0)
        error->all(FLERR, Error::NOLASTLINE, "Fix bond/kinetic swap2 block needs rc");
      if ((ch.itype < 0) != (ch.jtype < 0))
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic swap2 block needs itype and jtype together, or neither");
      if (ch.itype >= 0 &&
          (ch.itype < 1 || ch.itype > atom->ntypes || ch.jtype < 1 || ch.jtype > atom->ntypes))
        error->all(FLERR, Error::NOLASTLINE, "Fix bond/kinetic swap2 block needs valid itype/jtype");
      // cross-type
      if (ch.cross()) {
        if (ch.btype2 > atom->nbondtypes)
          error->all(FLERR, Error::NOLASTLINE, "Fix bond/kinetic swap2 btype {} {}: {} is not a "
                     "bond type", ch.btype, ch.btype2, ch.btype2);
        if (ch.btype2 == ch.btype)
          error->all(FLERR, Error::NOLASTLINE,
                     "Fix bond/kinetic swap2 btype {} {} names one bond type twice; a one-type "
                     "rule gives it once",
                     ch.btype, ch.btype2);
        static const char *tkind[3] = {"angle", "dihedral", "improper"};
        for (int k = 0; k < 3; k++)
          if ((ch.tdecl[k] != -1) != (ch.tdecl2[k] != -1))
            error->all(FLERR, Error::NOLASTLINE,
                       "Fix bond/kinetic swap2 btype {} {} gives one {} value; a rule between "
                       "two bond types declares each, {} T1 T2 in the order of its bond types "
                       "(none for a type without them)",
                       ch.btype, ch.btype2, tkind[k], tkind[k]);
        if (!ch.newtype.empty())
          error->all(FLERR, Error::NOLASTLINE,
                     "Fix bond/kinetic swap2 btype {} {} cannot carry newtype: "
                     "which atom of the four a map acts on is not defined across two bond types",
                     ch.btype, ch.btype2);
      }
      if (!ch.cross())
        for (int k = 0; k < 3; k++)
          if (ch.tdecl2[k] != -1)
            error->all(FLERR, Error::NOLASTLINE,
                       "Fix bond/kinetic swap2 btype {} gives two {} values; a rule of one bond "
                       "type declares one",
                       ch.btype, k == 0 ? "angle" : (k == 1 ? "dihedral" : "improper"));
      if (!ch.allow.empty()) {
        if (!ch.cross())
          error->all(FLERR, Error::NOLASTLINE,
                     "Fix bond/kinetic swap2 allow is for a rule between two bond types (btype "
                     "B1 B2); a one-type swap2 names its atom types with itype and jtype");
        std::sort(ch.allow.begin(), ch.allow.end());
        ch.allow.erase(std::unique(ch.allow.begin(), ch.allow.end()), ch.allow.end());
        bool has1 = false, has2 = false;
        for (const auto &e : ch.allow) {
          if (e[2] != ch.btype && e[2] != ch.btype2)
            error->all(FLERR, Error::NOLASTLINE,
                       "Fix bond/kinetic swap2 allow {} {} {}: bond type {} is not one of the "
                       "rule's types {} and {}",
                       e[0], e[1], e[2], e[2], ch.btype, ch.btype2);
          has1 = has1 || e[2] == ch.btype;
          has2 = has2 || e[2] == ch.btype2;
        }
        if (!has1 || !has2)
          error->all(FLERR, Error::NOLASTLINE,
                     "Fix bond/kinetic swap2 allow lists no atom types for bond type {}, so "
                     "the rule could never apply",
                     has1 ? ch.btype2 : ch.btype);
      }
    }
    // a rule whose beads carry types names only those types: anything else
    // would never apply, which is a typo, not a model
    if ((ch.ctype == CHAN_ON || (ch.ctype == CHAN_SWAP2 && ch.itype > 0)))
      for (const auto &p : ch.newtype)
        if (p.first != ch.itype && p.first != ch.jtype)
          error->all(FLERR, Error::NOLASTLINE,
                     "Fix bond/kinetic {} block gives newtype {}, which is not one of its "
                     "atom types {} and {}, so it could never apply",
                     chname, p.first, ch.itype, ch.jtype);
    // conv and swap2 are graph moves with a prescribed or derived rate.
    // metropolis mode's acceptance extends to swap2, on the swap's audited
    // dU, and to conv, on the bond terms of the two types at the frozen r.
    // conv in gate is refused: two bond types are two potentials at one r,
    // not gate's matched pair and bond
    if (ch.ctype == CHAN_CONV && mode == MODE_GATE)
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic conv rules are not supported in mode gate: the two bond "
                 "types are two potentials at one separation, not the matched pair and bond "
                 "a gate shell stands for");
    // swap2 runs in gate mode on the shell of the on rule of its bond type,
    // with every edge it removes or makes inside it

    channels.push_back(ch);
  }

  // duplicate transitions would add their rates silently; refuse them
  for (int a = 0; a < (int) channels.size(); a++)
    for (int b = a + 1; b < (int) channels.size(); b++) {
      const Channel &p = channels[a], &q = channels[b];
      if (p.ctype == CHAN_CONV && q.ctype == CHAN_CONV && p.btype == q.btype &&
          p.bt_to == q.bt_to)
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic has two conv rules for bond type {} to {}; one "
                   "transition takes one rule",
                   p.btype, p.bt_to);
      if (p.ctype == CHAN_SWAP2 && q.ctype == CHAN_SWAP2 && !p.cross() && !q.cross() &&
          p.btype == q.btype)
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic has two swap2 rules for bond type {}; one "
                   "transition takes one rule",
                   p.btype);
      if (p.ctype == CHAN_SWAP2 && q.ctype == CHAN_SWAP2 && p.cross() && q.cross() &&
          MIN(p.btype, p.btype2) == MIN(q.btype, q.btype2) &&
          MAX(p.btype, p.btype2) == MAX(q.btype, q.btype2))
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic has two swap2 rules between bond types {} and {}; one "
                   "transition takes one rule",
                   MIN(p.btype, p.btype2), MAX(p.btype, p.btype2));
    }
  for (auto &ch : channels) {
    if (ch.ctype == CHAN_CONV) any_conv_chan = true;
    if (ch.ctype == CHAN_SWAP2) any_swap2_chan = true;
  }
  swap2_cross_check();
  // catalyst and coop: which rules carry one, and the refusals that need
  // the whole command
  mod_cutwarned = false;
  mod_init_rules();

  // newtype: which atom types can a bead reach through the maps of all
  // rules?  An edge t -> T for every map whose source can be t: the named
  // type on on, off, conv and swap2; on exch the attacker is of ktype, the
  // keeper of the keeper type when one is given, and otherwise the keeper
  // and the departing atom can be of any type.  Then the transitive closure.
  // Without the keyword reach is the identity and every test that reads it
  // is an equality
  tc_on = false;
  for (auto &ch : channels)
    if (!ch.newtype.empty()) tc_on = true;
  atom_ntypes1 = atom->ntypes + 1;
  if (tc_on) {
    // the reach of all maps, which setup() may narrow
    tc_build_reach(nullptr);
    for (auto &ch : channels)
      for (const auto &p : ch.newtype)
        if (p.first == NT_DEPARTING || (p.first == NT_KEEPER && ch.keeper <= 0))
          tc_wide_src = true;
    // mode equilibrium admits newtype when the types are a function of the
    // bond graph, which the mode's own block below checks
  }
  tc_energy = false;
  tc_cutwarned = false;
  gate_term_warned = false;
  prox_own = false;
  prox_reach = 0.0;
  list_cut = 0.0;
  n_early = n_early_said = 0;
  need_cut = 0.0;
  for (int d = 0; d < 3; d++) hold_lo[d] = hold_hi[d] = hold_sublo[d] = hold_subhi[d] = 0.0;
  tc_bsize = 0.0;

  // ---- mode equilibrium: the restricted domain ----------------------------
  if (mode == MODE_EQUIL) {
    if (!eq_nu_set || (!eq_g0_set && gb_args.empty()))
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic mode equilibrium requires both g0 (or gb per managed "
                 "bond type) and nu");
    int non = 0, noff = 0, onrow = -1, offrow = -1;
    for (int q = 0; q < (int) channels.size(); q++) {
      if (channels[q].ctype == CHAN_ON) { non++; onrow = q; }
      if (channels[q].ctype == CHAN_OFF) { noff++; offrow = q; }
    }
    if (non != 1 || noff != 1)
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic mode equilibrium needs exactly one on rule and one "
                 "off rule (got {} and {}); they are the reciprocal formation pair.  A "
                 "formation whose weight depends on how many bonds a site already holds "
                 "is written with gcount",
                 non, noff);
    if (channels[onrow].btype != channels[offrow].btype)
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic mode equilibrium needs the on and off rules to manage "
                 "the same bond type (got {} and {})",
                 channels[onrow].btype, channels[offrow].btype);
    const int ftype = channels[onrow].btype;

    // managed types: the formation type and at most one conversion type
    std::vector<int> mt(atom->nbondtypes + 1, 0);
    for (auto &ch : channels) {
      mt[ch.btype] = 1;
      if (ch.ctype == CHAN_CONV) mt[ch.bt_to] = 1;
      if (ch.ctype == CHAN_SWAP2 && ch.cross()) mt[ch.btype2] = 1;
      // the table chooses which atom types each bond type joins, a second
      // reactive pair, which the domain below does not hold
      if (ch.ctype == CHAN_SWAP2 && !ch.allow.empty())
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic mode equilibrium does not support swap2 allow: a table "
                   "of atom types per bond type makes a second reactive pair, outside the one "
                   "this mode's domain holds.  A swap2 between two bond types on the reactive "
                   "pair takes itype and jtype");
    }
    int nmt = 0;
    for (int b = 1; b <= atom->nbondtypes; b++) nmt += mt[b];
    if (nmt > 2)
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic mode equilibrium supports at most two managed bond "
                 "types (got {})",
                 nmt);
    // every conversion needs its inverse, at the same coordinates
    for (auto &a : channels) {
      if (a.ctype != CHAN_CONV) continue;
      bool rev = false;
      for (auto &b : channels)
        if (b.ctype == CHAN_CONV && b.btype == a.bt_to && b.bt_to == a.btype) rev = true;
      if (!rev)
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic mode equilibrium: conv btype {} to {} has no reverse "
                   "rule conv btype {} to {}; every conversion needs its inverse",
                   a.btype, a.bt_to, a.bt_to, a.btype);
    }
    eq_extended = (nmt > 1) || tc_on;
    for (auto &ch : channels)
      if (ch.ctype == CHAN_CONV || ch.ctype == CHAN_EXCH || ch.ctype == CHAN_SWAP2)
        eq_extended = true;
    // the one reactive atom-type pair
    eq_itype = channels[onrow].itype;
    eq_jtype = channels[onrow].jtype;
    if (tc_on) eq_type_table(onrow, offrow, ftype);
    for (auto &ch : channels) {
      if (ch.ctype == CHAN_EXCH && ch.ktype != eq_itype && ch.ktype != eq_jtype)
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic mode equilibrium: exch ktype {} is not one of the "
                   "reactive atom types {} and {} of the on rule, so the released "
                   "partner could not act in the reverse exchange",
                   ch.ktype, eq_itype, eq_jtype);
      // With a keeper the created edge is exactly (keeper, ktype).  The
      // reverse move keeps the same atom A and hands the bond back to the
      // departing partner, so it is admitted only if that edge is the
      // reactive pair; otherwise the forward move would have no reverse in
      // a mode whose whole construction is reciprocity.  With newtype the
      // keeper is named by its bound type, read through its free type
      if (ch.ctype == CHAN_EXCH && ch.keeper > 0 &&
          !((eq_free(ch.keeper) == eq_itype && ch.ktype == eq_jtype) ||
            (eq_free(ch.keeper) == eq_jtype && ch.ktype == eq_itype)))
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic mode equilibrium: exch keeper {} with ktype {} makes "
                   "a bond between types {} and {}, which is not the reactive pair {} and "
                   "{} of the on rule, so the reverse exchange could not be admitted",
                   ch.keeper, ch.ktype, ch.keeper, ch.ktype, eq_itype, eq_jtype);
      if (ch.ctype == CHAN_SWAP2) {
        // a swap acts on bonded sites, which carry their bound types under
        // newtype
        const int si = eq_tc ? eq_bnd_i[ch.btype] : eq_itype;
        const int sj = eq_tc ? eq_bnd_j[ch.btype] : eq_jtype;
        if (ch.itype < 0) {
          ch.itype = si;
          ch.jtype = sj;
        } else if (!((ch.itype == si && ch.jtype == sj) || (ch.itype == sj && ch.jtype == si)))
          error->all(FLERR, Error::NOLASTLINE,
                     "Fix bond/kinetic mode equilibrium: swap2 itype/jtype {} {} must be "
                     "the reactive pair {} {} of the on rule{}",
                     ch.itype, ch.jtype, si, sj,
                     eq_tc ? fmt::format(", as the bound types of bond type {}", ch.btype)
                           : std::string());
      }
    }
    // ...unless the only other rules are exch rules on one managed bond
    // type, whose attacker caps then equal the on caps
    if (eq_extended &&
        !(channels[onrow].imaxbond == 1 && channels[onrow].jmaxbond == 1)) {
      const std::string why = eq_cap_relax(onrow, nmt);
      if (!why.empty())
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic mode equilibrium with conv, exch, swap2 or newtype rules, or "
                   "with two managed bond types, requires maxbond 1 1 on the on rule: one "
                   "managed bond per reactive site is what makes every reverse move "
                   "available.  Other caps are admitted with exch rules "
                   "alone on one managed bond type, but here {}",
                   why);
    }
    eq_cap_check(onrow);
    // offsets: g0 for the one-type case, gb per type otherwise
    eq_g.assign(atom->nbondtypes + 1, 0.0);
    eq_gset.assign(atom->nbondtypes + 1, 0);
    if (eq_g0_set && !gb_args.empty())
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic: give either g0 (a single managed bond type) or gb "
                 "per managed bond type, not both");
    if (eq_g0_set) {
      if (nmt != 1)
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic g0 names one offset but {} bond types are managed; "
                   "give gb B value for each of them",
                   nmt);
      eq_g[ftype] = eq_g0;
      eq_gset[ftype] = 1;
    }
    for (auto &p : gb_args) {
      if (p.first < 1 || p.first > atom->nbondtypes)
        error->all(FLERR, Error::NOLASTLINE, "Fix bond/kinetic gb names an invalid bond type {}",
                   p.first);
      if (!mt[p.first])
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic gb names bond type {}, which no rule manages", p.first);
      if (eq_gset[p.first])
        error->all(FLERR, Error::NOLASTLINE, "Fix bond/kinetic gb is given twice for bond type {}",
                   p.first);
      eq_g[p.first] = p.second;
      eq_gset[p.first] = 1;
    }
    for (int b = 1; b <= atom->nbondtypes; b++)
      if (mt[b] && !eq_gset[b])
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic managed bond type {} has no free-energy offset; give "
                   "gb {} value",
                   b, b);
    // count offsets: one table per reactive atom type, as many values as
    // the on rule's finite cap at that end
    eq_dk.assign(atom->ntypes + 1, std::vector<double>());
    eq_dk_any = false;
    for (auto &p : gcount_args) {
      const int t = p.first;
      const Channel &on = channels[onrow];
      if (t < 1 || t > atom->ntypes || (t != eq_itype && t != eq_jtype))
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic gcount names atom type {}, which is neither end of the "
                   "on rule (types {} and {}): only a reactive site's count enters Phi",
                   t, eq_itype, eq_jtype);
      if (tc_on)
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic gcount with newtype is not supported: the mode then "
                   "keeps one managed bond per site, where a count offset only shifts g0");
      if (!eq_dk[t].empty())
        error->all(FLERR, Error::NOLASTLINE, "Fix bond/kinetic gcount is given twice for atom type {}",
                   t);
      const int cap = (t == eq_itype) ? on.imaxbond : on.jmaxbond;
      if (cap == 0)
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic gcount {}: the on rule leaves that end unlimited (maxbond "
                   "0), so the count has no last value",
                   t);
      if ((int) p.second.size() != cap)
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic gcount {} gives {} value(s), but the on rule caps type {} at "
                   "{}: give one value per bond, the k-th for the k-th bond",
                   t, p.second.size(), t, cap);
      eq_dk[t] = p.second;
      eq_dk_any = true;
    }
    if (statevar_name)
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic mode equilibrium does not support statevar");
    for (auto &ch : channels) ch.prefac = eq_nu;
  } else if (eq_g0_set || eq_nu_set || !gb_args.empty() || !gcount_args.empty()) {
    error->all(FLERR, Error::NOLASTLINE,
               "Fix bond/kinetic g0, gb, gcount and nu are only meaningful with mode equilibrium");
  }

  if (channels.empty())
    error->all(FLERR, Error::NOLASTLINE, "Fix bond/kinetic needs at least one channel block");
  if (rngseed <= 0)
    error->all(FLERR, Error::NOLASTLINE, "Fix bond/kinetic requires the rngseed keyword");
  if (tempmode == TEMP_TARGET && t_target <= 0.0)
    error->all(FLERR, Error::NOLASTLINE, "Fix bond/kinetic requires the temp keyword");

  if (atom->molecular != Atom::MOLECULAR)
    error->all(FLERR, Error::NOLASTLINE,
               "Cannot use fix bond/kinetic with non-molecular systems");

  // managed bond types

  managed_btype.assign(atom->nbondtypes + 1, 0);
  for (auto &ch : channels) {
    managed_btype[ch.btype] = 1;
    if (ch.ctype == CHAN_CONV) managed_btype[ch.bt_to] = 1;
    if (ch.ctype == CHAN_SWAP2 && ch.cross()) managed_btype[ch.btype2] = 1;
  }
  nmanaged_btypes = 0;
  for (int i = 1; i <= atom->nbondtypes; i++) nmanaged_btypes += managed_btype[i];

  term_on = term_check_on = false;
  for (int k = 0; k < 3; k++) {
    term_style[k] = term_kind_on[k] = false;
    term_type[k] = 0;
  }
  tm_missing = false;
  tm_missing_tag = 0;
  tm_cut_tau = 0.0;
  tm_cut_kid = 0;


  non_total = noff_total = nexch_total = nreject_total = nsub_total = 0;
  nconv_total = nswap2_total = 0;
  nsub_last = 0;
  du_local = 0.0;
  lastcheck = -1;
  kB = force->boltz;
  ssa_nevents_total = 0;
  ssa_time_local = 0.0;

  // one statistic slot per (rule, pathway); a rule without pathways owns one
  npathslot = 0;
  for (auto &ch : channels)
    npathslot += ch.paths.empty() ? 1 : (int) ch.paths.size();
  // 6 fixed elements, one per pathway slot, then the conv and swap2 totals
  // ...and after the entropy pair, four residence elements per rule
  size_vector = 10 + npathslot + 4 * (int) channels.size();
  // ...and after those, the bonds of each bond type now
  size_vector += atom->nbondtypes;
  // ...and last, the neighbor builds requested early
  size_vector += 1;
  // live counts: which rate expressions read them, and whether the counts
  // they name exist
  counts_setup();
  // r and accept bond: which slots read r, and the refusals
  r_setup();
  // mtemp: the refusals
  mtemp_setup();
  // site and choose: the refusals, after r_setup() has marked the slots
  // that read r
  site_setup();
  // orient and director: theta(b, T) and the refusals
  orient_setup();
  // the communication sizes, once every rule and director is known
  comm_sizes();
  // the attacker cap of exch above every on cap
  exch_cap_setup();
  path_count.assign(npathslot, 0);
  ssa_expo.assign(npathslot, 0.0);
  ssa_kexpo.assign(npathslot, 0.0);
  ssa_klogmax.assign(npathslot, -BIG);
  ssa_cexpo.assign(npathslot, 0.0);

  if (elogname && comm->me == 0) {
    elogfp = fopen(elogname, "w");
    if (!elogfp)
      error->one(FLERR, Error::NOLASTLINE, "Cannot open fix bond/kinetic elog file {}: {}",
                 elogname, utils::getsyserror());
    fputs("# step channel id1 id2 id3 dU\n"
          "# conv lines append bt_from bt_to after dU; swap2 lines append id4 after dU\n"
          "# (removed id1-id2 and id3-id4, created id1-id3 and id2-id4)\n", elogfp);
    // only when a rule carries one
    if (mod_any)
      fputs("# lines of a rule with catalyst or coop append F, the multiplier its hazard "
            "carried\n", elogfp);
  }

  if (eqdumpname && comm->me == 0) {
    eqdumpfp = fopen(eqdumpname, "w");
    if (!eqdumpfp)
      error->one(FLERR, Error::NOLASTLINE,
                 "Cannot open fix bond/kinetic eqdump file {}: {}", eqdumpname,
                 utils::getsyserror());
    fputs("# fix bond/kinetic eqdump version 2\n"
          "# One block per SSA enumeration, i.e. per reaction state visited.\n"
          "# S <block> <step> <kT> <state>      state = sorted managed bonds "
          "a-b:type,... or '-'\n"
          "# H <block> <kind> <id1> <id2> <id3> <id4> <bt_from> <bt_to> <logk> <dU> "
          "<dPhi> <log_h>\n"
          "# kind on: adds id1-id2 of type bt_to; off: removes id1-id2 of type bt_from;\n"
          "# conv: retypes id1-id2 from bt_from to bt_to; exch: removes id1-id2, adds\n"
          "# id1-id3 (id1 keeper, id2 departing, id3 attacker); swap2: removes id1-id2\n"
          "# and id3-id4, adds id1-id3 and id2-id4.  dPhi = dU + sum_b g_b dN_b in\n"
          "# mode equilibrium (dU otherwise); log_h is the accepted hazard.\n", eqdumpfp);
  }

  if (rxlogname && comm->me == 0) {
    rxlogfp = fopen(rxlogname, "w");
    if (!rxlogfp)
      error->one(FLERR, Error::NOLASTLINE,
                 "Cannot open fix bond/kinetic rxlog file {}: {}", rxlogname,
                 utils::getsyserror());
    fprintf(rxlogfp, "# fix bond/kinetic rxlog version %d\n", RXLOG_VERSION);
    fputs("# the time column is a reaction-block offset inside the window, not a\n"
          "# coordinate-resolved MD reaction time: every event of one window is\n"
          "# applied to the configuration at that timestep (operator split).\n"
          "# E step solver window index time channel rule path id1 id2 id3 dU T "
          "tension log_input_hazard accepted_hazard log_accepted_hazard id4 bt_from bt_to "
          "sigma_react\n"
          "# sigma_react is the reaction contribution to entropy production of that\n"
          "# one event, in units of kB: log[h(x->y)/h(y->x)] at the frozen\n"
          "# coordinates of the window and the controls of that instant.  It is nan\n"
          "# when no rule declares the reverse move or the geometry does not enable\n"
          "# it.  It is NOT the total entropy production: the thermostat\n"
          "# contribution and the system term -log p are not in it.\n"
          "# channel is on, off, exch, conv or swap2; ids are canonical: on/off/conv\n"
          "# id1<id2; exch id1 keeper, id2 departing, id3 attacker; swap2 removes\n"
          "# id1-id2 and id3-id4 and creates id1-id3 and id2-id4.\n"
          "# P step channel rule path exposure_kind nevents_this_window candidate_time "
          "accepted_hazard_exposure input_hazard_field input_hazard_value\n"
          "# under solver ssa the P exposures are exact integrals; under subcycle\n"
          "# they are a subwindow quadrature and are labelled approx.  ssa samples\n"
          "# accepted hazards and therefore draws no rejected proposals: its\n"
          "# rejection count is not a measured quantity and stays zero.\n"
          "# One M line states the fix-wide semantics and one S line names the rate\n"
          "# source of every rule and pathway; both are written once, at the first\n"
          "# window, so they carry the timestep actually in force.  One W line per\n"
          "# window records the frozen control values and the START time of the\n"
          "# interval that window stands for.\n"
          "# M solver mode temp_source nevery dt units\n"
          "# S rule path channel source semantics detail\n"
          "# under mode equilibrium the S line of a rule gives source equilibrium\n"
          "# with nu (the common attempt scale, inverse time), g0 (energy) and kT;\n"
          "# the accepted hazard of every event is nu*exp(min(0,-dPhi/kT)) with\n"
          "# dPhi = dU + g0*dNb, dNb = +1 (on) or -1 (off).  nu itself is not a\n"
          "# hazard; only the downhill direction of a pair is drawn at nu.\n"
          "# W step window_start_time T p\n",
          rxlogfp);
    if (mod_any)
      fputs("# an E line of a rule with catalyst or coop appends F, the multiplier its\n"
            "# hazard carried; its log_input_hazard is log(k F), so the typed rate is\n"
            "# exp(log_input_hazard) / F, and the P exposures of that rule include F.\n"
            "# Its S line names the modifiers after the source.\n",
            rxlogfp);
    if (dir_any)
      fputs("# an S -1 director line names the director of an atom type, bisector BT\n"
            "# or dipole, after the controls, and the S line of an on rule with orient\n"
            "# ends with orient THI THJ, in degrees or none.\n",
            rxlogfp);
  }

  // per-atom rate temperature (used by ema/chunk): migrates with atoms

  atom->add_callback(Atom::GROW);
  FixBondKinetic::grow_arrays(atom->nmax);
  for (int i = 0; i < atom->nmax; i++) FixBondKinetic::set_arrays(i);
  // pertemp, the residence position with its window step, and the count
  // of the tuples the atom carries (none yet)
  maxexchange = 6;
  // ...and the director and type of the last window
  if (resd) maxexchange += 5;

  // residence diagnostic: which rules have a reach to stay in.  An off
  // rule has one in gate and equilibrium mode, where it is proposed only
  // inside the shell it inherits; a conv rule never has one
  const int nrule = (int) channels.size();
  res_geo.assign(nrule, 0);
  for (int q = 0; q < nrule; q++) {
    const int ct = channels[q].ctype;
    res_geo[q] = (ct == CHAN_ON || ct == CHAN_EXCH || ct == CHAN_SWAP2 ||
                  (ct == CHAN_OFF && (mode == MODE_GATE || mode == MODE_EQUIL)));
  }
  maxexchange_dynamic = 1;    // the tuples an atom carries vary in number
  res_now.assign(nrule, 0);
  res_new.assign(nrule, 0);
  res_lost.assign(nrule, 0);
  res_exits.assign(nrule, 0);
  res_expo.assign(nrule, 0.0);
  res_mean.assign(nrule, 0.0);
  // with residence no every count stays 0 and every mean reads -1
  for (int q = 0; q < nrule; q++)
    if (!res_geo[q] || !res_on) res_mean[q] = RESNONE;
  res_base = false;
  res_capture = false;
  res_last_step = -1;
  res_run_windows = 0;
  res_total_windows = 0;
  res_warned = false;
  res_window = 0.0;
}

/* ---------------------------------------------------------------------- */

FixBondKinetic::~FixBondKinetic()
{
  atom->delete_callback(id, Atom::GROW);
  memory->destroy(pertemp);
  memory->destroy(resx);
  memory->destroy(resd);
  delete[] statevar_name;
  delete[] unit_name;
  delete[] chunk_id;
  memory->destroy(npartner);
  memory->destroy(partner_tag);
  memory->destroy(partner_btype);
  memory->destroy(live_np);
  memory->destroy(live_tag);
  memory->destroy(live_bt);
  memory->destroy(ratesum);
  memory->destroy(wtau);
  memory->destroy(wid);
  memory->destroy(changedflag);
  delete[] elogname;
  if (elogfp) fclose(elogfp);
  delete[] rxlogname;
  if (rxlogfp) fclose(rxlogfp);
  delete[] eqdumpname;
  if (eqdumpfp) fclose(eqdumpfp);
}

/* ---------------------------------------------------------------------- */

// the advised cutoff of an error message, defined further down
static double tc_advice(double need);

int FixBondKinetic::setmask()
{
  int mask = 0;
  mask |= POST_INTEGRATE;
  mask |= POST_NEIGHBOR;
  return mask;
}

/* ----------------------------------------------------------------------
   per-atom EMA temperature persistence (FixPropertyAtom callback pattern)
   ...and the residence position: where the atom was at the last window,
   which has to travel with the atom so that a migration between two
   windows is neither an exit on the old rank nor an entry on the new one
------------------------------------------------------------------------- */

void FixBondKinetic::grow_arrays(int nmax)
{
  memory->grow(pertemp, nmax, "bond/kinetic:pertemp");
  memory->grow(resx, nmax, 4, "bond/kinetic:resx");
  if ((int) resl.size() < nmax) resl.resize(nmax);
  // the directors of the last window, kept only when read
  if (resd_on()) memory->grow(resd, nmax, 5, "bond/kinetic:resd");
}

void FixBondKinetic::copy_arrays(int i, int j, int /*delflag*/)
{
  pertemp[j] = pertemp[i];
  for (int k = 0; k < 4; k++) resx[j][k] = resx[i][k];
  resl[j] = resl[i];
  if (resd)
    for (int k = 0; k < 5; k++) resd[j][k] = resd[i][k];
}

void FixBondKinetic::set_arrays(int i)
{
  pertemp[i] = 0.0;    // 0 = no average yet: see update_pertemp()
  resx[i][0] = resx[i][1] = resx[i][2] = 0.0;
  resx[i][3] = -1.0;    // seen at no window yet
  resl[i].clear();
  if (resd) {
    resd[i][0] = resd[i][1] = resd[i][2] = 0.0;
    resd[i][3] = -1.0;    // no director
    resd[i][4] = 0.0;
  }
}

int FixBondKinetic::pack_exchange(int i, double *buf)
{
  buf[0] = pertemp[i];
  for (int k = 0; k < 4; k++) buf[1 + k] = resx[i][k];
  int m = 5;
  buf[m++] = (double) resl[i].size();
  for (const ResRec &r : resl[i]) {
    buf[m++] = (double) r.rule;
    for (int k = 0; k < 4; k++) buf[m++] = ubuf(r.t[k]).d;
  }
  if (resd)
    for (int k = 0; k < 5; k++) buf[m++] = resd[i][k];
  return m;
}

int FixBondKinetic::unpack_exchange(int nlocal, double *buf)
{
  pertemp[nlocal] = buf[0];
  for (int k = 0; k < 4; k++) resx[nlocal][k] = buf[1 + k];
  int m = 5;
  const int n = (int) buf[m++];
  resl[nlocal].resize(n);
  for (ResRec &r : resl[nlocal]) {
    r.rule = (int) buf[m++];
    for (int k = 0; k < 4; k++) r.t[k] = (tagint) ubuf(buf[m++]).i;
  }
  if (resd)
    for (int k = 0; k < 5; k++) resd[nlocal][k] = buf[m++];
  return m;
}

/* ---------------------------------------------------------------------- */

/* ----------------------------------------------------------------------
   the per-atom sizes of forward and reverse comm, from the current
   bond_per_atom and maxspecial.  Called by the constructor and again by
   init(), which runs before Comm::init() sizes its buffers: maxspecial can
   grow after the fix is defined (create_bonds, read_data add), and a size
   fixed in the constructor would then be short.  bond_per_atom cannot grow
   while a box exists
------------------------------------------------------------------------- */

void FixBondKinetic::comm_sizes()
{
  const int bpa = MAX(1, atom->bond_per_atom);
  // partner lists (commflag 1) and 1-2 special lists (2); winners travel as
  // tau + 4 tags + rule = 6 values (3).  With newtype the live state
  // carries the atom type (4), and a subwindow's type changes travel as
  // type, old type and order key (7, four values, inside the six above)
  comm_forward = MAX(MAX(1 + 2 * bpa + (tc_on ? 1 : 0), 2 + atom->maxspecial), 6);
  // a declared term type adds the live state with the order key of the
  // subwindow's events (8): the lists, then tau and key0
  bool any_t = false;
  for (auto &ch : channels)
    for (int k = 0; k < 3; k++)
      if (ch.tdecl[k] > 0 || ch.tdecl2[k] > 0) any_t = true;
  // ...and the same state serves the 1-3 and 1-4 energy and the unit terms
  if (!ttab_args.empty() || force->special_lj[2] != 1.0 || force->special_lj[3] != 1.0 ||
      force->special_coul[2] != 1.0 || force->special_coul[3] != 1.0)
    any_t = true;
  if (any_t) comm_forward = MAX(comm_forward, 3 + 2 * bpa);
  // directors (9), with residence the recorded director and type too (6)
  if (dir_any) comm_forward = MAX(comm_forward, resd_on() ? 9 : 4);
  comm_reverse = 1 + 2 * bpa;
}

void FixBondKinetic::init()
{
  comm_sizes();
  if (utils::strmatch(update->integrate_style, "^respa"))
    error->all(FLERR, Error::NOLASTLINE, "Fix bond/kinetic does not support r-RESPA");

  if (atom->map_style == Atom::MAP_NONE)
    error->all(FLERR, Error::NOLASTLINE, "Fix bond/kinetic requires an atom map");

  if (force->pair == nullptr)
    error->all(FLERR, Error::NOLASTLINE, "Fix bond/kinetic requires a pair style");
  if (force->pair->single_enable == 0)
    error->all(FLERR, Error::NOLASTLINE,
               "Pair style does not support the single() call needed by fix bond/kinetic");
  if (force->bond == nullptr)
    error->all(FLERR, Error::NOLASTLINE, "Fix bond/kinetic requires a bond style");

  if (tempmode == TEMP_EMA && ema_tau < 10.0 * nevery * update->dt && comm->me == 0)
    error->warning(FLERR,
                   "Fix bond/kinetic ema time constant is shorter than 10 event windows; "
                   "the per-atom temperature will be noisy");

  mtemp_init();

  if (tempmode == TEMP_CHUNK) {
    auto *compute = modify->get_compute_by_id(chunk_id);
    if (!compute)
      error->all(FLERR, Error::NOLASTLINE, "Fix bond/kinetic chunk compute {} does not exist",
                 chunk_id);
    cchunk = dynamic_cast<ComputeChunkAtom *>(compute);
    if (!cchunk)
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic temp chunk requires a compute chunk/atom ID");
  }

  // per-atom integer state vector (created by fix property/atom, set by set)

  bool any_state = false;
  for (auto &ch : channels)
    if (ch.statei != INT_MIN || ch.statej != INT_MIN) any_state = true;
  if (any_state && !statevar_name)
    error->all(FLERR, Error::NOLASTLINE,
               "Fix bond/kinetic state keywords require the statevar keyword");
  if (statevar_name) {
    int flag, cols, ghost;
    state_index = atom->find_custom_ghost(&statevar_name[2], flag, cols, ghost);
    if (state_index < 0)
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic statevar {} not found; create it with fix property/atom",
                 statevar_name);
    if (flag != 0 || cols != 0)
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic statevar {} must be an integer per-atom vector",
                 statevar_name);
    if (!ghost)
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic statevar {} needs fix property/atom with ghost yes",
                 statevar_name);
  }

  // on rows sharing an unordered type pair must create the same bond type
  // (a pair candidate carries one prospective bond type)

  for (auto &a : channels) {
    if (a.ctype != CHAN_ON) continue;
    for (auto &b : channels) {
      if (b.ctype != CHAN_ON) continue;
      const bool same = (a.itype == b.itype && a.jtype == b.jtype) ||
          (a.itype == b.jtype && a.jtype == b.itype);
      if (same && a.btype != b.btype)
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic on rows for the same type pair must share btype");
    }
  }

  // pairs with an exactly zero special weight are deleted from neighbor
  // lists, and ghost neighbor rows carry no special filtering.  A zero 1-3
  // or 1-4 weight is accepted: the pairs the neighbor list leaves out are
  // added from a walk of the bond graph, on owned and ghost rows alike
  // (enumerate_candidates, sp_walk), and the energy of the pairs whose class
  // an event changes is booked (special_delta in fix_bond_kinetic_graph.cpp).
  // 1-2 exclusion is handled internally through the communicated
  // bond-partner lists.

  // model parameters must be finite in both solvers

  for (auto &ch : channels) {
    auto chk = [&](double A, double nexp, double ea, double bx, const char *what) {
      if (!std::isfinite(A) || !std::isfinite(nexp) || !std::isfinite(ea) ||
          !std::isfinite(bx))
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic {} carries a nonfinite rate parameter", what);
    };
    if (ch.paths.empty()) chk(ch.prefac, ch.nexp, ch.ea, ch.bellx, "rate row");
    for (auto &p : ch.paths) chk(p.prefac, p.nexp, p.ea, p.bellx, p.label.c_str());
  }

  // A Bell factor is evaluated at the frozen window-start tension of the
  // bond type the candidate carries; a conversion inside the window would
  // then apply that tension to a different potential.  Not supported.
  if (any_conv_chan)
    for (auto &ch : channels) {
      bool bell = ch.bellx != 0.0;
      for (auto &p : ch.paths) bell = bell || p.bellx != 0.0;
      if (bell)
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic conv rules cannot be combined with a bell factor: "
                   "the frozen bond tension refers to one bond type");
    }

  // which bond types break with a Bell factor (on the rule or a pathway):
  // only for those does the frozen tension enter a rate
  bell_bt.assign(atom->nbondtypes + 1, 0);
  for (auto &ch : channels) {
    if (ch.ctype != CHAN_OFF) continue;
    if (ch.bellx != 0.0) bell_bt[ch.btype] = 1;
    for (auto &p : ch.paths)
      if (p.bellx != 0.0) bell_bt[ch.btype] = 1;
  }

  // ---- combinations ------------------------------------------------------

  if (any_new_source && tempmode != TEMP_TARGET && tempmode != TEMP_PROTOCOL)
    error->all(FLERR, Error::NOLASTLINE,
               "Fix bond/kinetic barrier/rate/lograte sources need a uniform rate "
               "temperature (temp target or temp protocol); temp ema and temp chunk are "
               "per-atom and remain available for Arrhenius inputs");

  // mode equilibrium proves a property of the SSA generator at one fixed
  // beta.  The subcycled solver truncates events, and a per-atom or
  // time-dependent temperature makes beta state- or time-dependent, so
  // neither is inside the proof.
  if (eqdumpname && comm->nprocs > 1)
    error->all(FLERR, Error::NOLASTLINE,
               "Fix bond/kinetic eqdump is a serial diagnostic: on several ranks the "
               "per-state blocks of one file would interleave");

  if (mode == MODE_EQUIL) {
    if (solver != SOLVER_SSA)
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic mode equilibrium requires solver ssa: the subcycled "
                 "solver executes at most one event per atom per subwindow, which "
                 "perturbs stationary ratios, and no equilibrium claim is made for it");
    if (tempmode != TEMP_TARGET)
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic mode equilibrium requires temp target: the "
                 "construction uses one constant beta, and ema, chunk and protocol "
                 "temperatures are per-atom or time-dependent");
    for (auto &ch : channels)
      if (ch.ctype == CHAN_ON && !(ch.r2 > ch.r1 && ch.r1 >= 0.0))
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic mode equilibrium needs a gate shell on the on rule: "
                   "it is the shared reaction support of both directions");
  }

  // Angle, dihedral and improper terms on managed bonds.  Every rule that
  // makes, breaks or moves a bond declares what its bonds carry, the events
  // add and remove the terms and book their energy, and a model with such
  // a style and a rule without the declaration is refused
  // (fix_bond_kinetic_terms.cpp)
  // units, term types by position, the 1-3 and 1-4 energy, class and
  // molecule filters (fix_bond_kinetic_graph.cpp).  Before term_init(),
  // which switches the term machinery on for them
  graph_init();
  term_init();
  // the per-type valence data of the catalyst and coop bound
  mod_init();

  // A supplied rate is the final event rate in direct mode, so the energy
  // domain that bounds the SSA solver bounds direct mode as well, under
  // BOTH solvers: the mode must not widen any force-field claim.
  if (mode == MODE_DIRECT || solver == SOLVER_SSA) {
    if (tempmode != TEMP_TARGET && tempmode != TEMP_PROTOCOL)
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic solver ssa and mode direct require a uniform rate temperature "
                 "(temp target or temp protocol); use solver subcycle for ema or chunk");
    // angle, dihedral and improper styles: the declaration is required and
    // their energy enters the event dU (term_init above)
    if (force->kspace)
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic solver ssa supports only pair plus bond energies; a "
                 "long-range solver contributes an energy change it cannot see");
    if (force->pair && force->pair->single_enable == 0)
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic solver ssa needs a pair style with a single() energy");

    // Making or breaking a bond also re-weights the 1-3 and 1-4 pairs
    // around it, and unless those weights are 1 that change is real energy.
    // The event energy books it (special_delta), so any 1-3 and 1-4 weights
    // are accepted here.

    // A small documented set of pair styles, not a compatibility project.
    // single_enable alone does NOT establish that the pair energy is a sum
    // of independent pair terms, which is exactly what pair_du assumes:
    // pair_eam.cpp sets manybody_flag but leaves single_enable at its
    // default of 1, and its single() reads cached whole-system embedding
    // information and ignores the special-weight arguments.  So test the
    // model flags, not the presence of a single() method.
    if (force->pair) {
      if (force->pair->manybody_flag)
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic solver ssa cannot use the many-body pair style {}: "
                   "the energy of one pair is not independent of the others, so the "
                   "energy change of an event cannot be evaluated pairwise",
                   force->pair_style);
      if (force->pair->ewaldflag || force->pair->pppmflag || force->pair->msmflag ||
          force->pair->dispersionflag || force->pair->tip4pflag)
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic solver ssa cannot use pair style {}: it expects a "
                   "long-range or special-model companion whose contribution to the "
                   "event energy is not seen",
                   force->pair_style);

      // Exact names only, plus the accelerator suffixes, which are the same
      // physics.  A prefix match would silently admit lj/cut/coul/long as
      // though it were lj/cut, which is a different model.
      auto allowed = [&](const char *name) { return pairstyle_listed(name); };

      // hybrid gets no exception.  It aggregates manybody_flag, so the tests
      // above already refuse a many-body sub-style, but nothing here can
      // enumerate the remaining sub-styles from outside PairHybrid, so their
      // suitability cannot be established.  Use solver subcycle for hybrid.
      if (!allowed(force->pair_style))
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic solver ssa or mode direct does not support pair "
                   "style {}.  The "
                   "supported set is exactly zero, lj/cut, lj/expand, soft, morse, "
                   "table, harmonic/cut, yukawa, lj96/cut, lj/gromacs and nm/cut, with "
                   "the usual accelerator suffixes, because the event energy assumes a "
                   "sum of independent pair terms.  hybrid styles are not accepted, "
                   "because their sub-styles cannot be inspected from here.  Use "
                   "solver subcycle instead",
                   force->pair_style);
    }
  }

  // mode equilibrium: a pair energy that steps at its cutoff makes the
  // dynamics sample another target than the one the rates book
  if (mode == MODE_EQUIL) eq_cutoff_warning();

  // ---- newtype ---------------------------------------------------------
  if (tc_on) {
    // With per-type masses a type change between types of different mass
    // would change the kinetic energy and the momentum without a word.
    // Every map whose source type the rule fixes is checked here; the two
    // exch roles it does not fix (departing, and keeper without a keeper
    // type) are checked at the event
    if (!atom->rmass_flag && atom->mass) {
      for (auto &ch : channels)
        for (const auto &p : ch.newtype) {
          int src = -1;
          if (p.first > 0) src = p.first;
          else if (p.first == NT_ATTACKER) src = ch.ktype;
          else if (p.first == NT_KEEPER && ch.keeper > 0) src = ch.keeper;
          if (src > 0 && atom->mass[src] != atom->mass[p.second])
            error->all(FLERR, Error::NOLASTLINE,
                       "Fix bond/kinetic newtype changes atom type {} (mass {}) into type {} "
                       "(mass {}): with per-type masses that would change the kinetic "
                       "energy and the momentum of the bead.  Give both types one mass",
                       src, atom->mass[src], p.second, atom->mass[p.second]);
        }
    }

    // The pair energy of a type change is computed where the energy is a sum
    // of independent pair terms that single() reproduces and the 1-3 and 1-4
    // pairs keep their full weight, so that only the 1-2 weight depends on
    // the topology.  That is the energy domain of solver ssa
    tc_energy = force->pair && force->pair->single_enable && !force->kspace &&
        !force->pair->manybody_flag && pairstyle_listed(force->pair_style) &&
        force->special_lj[2] == 1.0 && force->special_lj[3] == 1.0 &&
        (!atom->q_flag || (force->special_coul[2] == 1.0 && force->special_coul[3] == 1.0));
    if (!tc_energy) {
      if (mode == MODE_METROPOLIS || mode == MODE_EQUIL)
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic newtype with mode {} needs the pair energy of "
                   "the type change, which is computed only for the pair styles of solver "
                   "ssa, without kspace, and with unit 1-3 and 1-4 special_bonds weights; "
                   "pair style {} with this setup is outside that domain",
                   mode == MODE_EQUIL ? "equilibrium" : "metropolis", force->pair_style);
      if (comm->me == 0)
        error->warning(FLERR,
                       "Fix bond/kinetic newtype: pair style {} with this setup is outside "
                       "the domain where the pair energy of a type change is computed (the "
                       "pair styles of solver ssa, no kspace, unit 1-3 and 1-4 special_bonds "
                       "weights).  The energy audit and the dU of every event leave the type "
                       "change out",
                       force->pair_style);
    }

    // newtype with a Bell factor when the on rules make several bond types
    // is admitted: frozen_tension() reads the tension of the bond type the
    // pair carries live, in the bound (the off term of every type in
    // pairbt, which under newtype holds every type the pair can reach), in
    // pass 1 and in ssa
  }

  // gate mode: every off block inherits the shell of the on block managing
  // the same bond type (switching is only allowed inside the shell)

  if (mode == MODE_GATE || mode == MODE_EQUIL) {
    for (auto &ch : channels) {
      if (ch.ctype != CHAN_OFF) continue;
      bool found = false;
      for (auto &on : channels) {
        if (on.ctype == CHAN_ON && on.btype == ch.btype) {
          ch.r1 = on.r1;
          ch.r2 = on.r2;
          found = true;
          break;
        }
      }
      if (!found)
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic gate mode requires an on block for the bond type of "
                   "every off block (the on gate defines the switching shell)");
    }

    // swap2 in gate mode: a swap is inside gate's matched-potential argument
    // when the two bonds it removes and the two it makes all lie in the shell
    // of its bond type, which it takes from the on rule of that type, as off
    // does.  Its reverse then lies in the same shell
    if (mode == MODE_GATE)
      for (auto &ch : channels) {
        if (ch.ctype != CHAN_SWAP2) continue;
        bool found = false, found2 = !ch.cross();
        for (auto &on : channels)
          if (on.ctype == CHAN_ON && on.btype == ch.btype) {
            ch.r1 = on.r1;
            ch.r2 = on.r2;
            found = true;
            break;
          }
        // a cross-type rule: each edge in the shell of its own type
        if (ch.cross())
          for (auto &on : channels)
            if (on.ctype == CHAN_ON && on.btype == ch.btype2) {
              ch.r1b = on.r1;
              ch.r2b = on.r2;
              found2 = true;
              break;
            }
        if (!found || !found2)
          error->all(FLERR, Error::NOLASTLINE,
                     "Fix bond/kinetic swap2 in mode gate needs an on rule of bond type {}, "
                     "whose gate shell the swap's four edges must lie in",
                     found ? ch.btype2 : ch.btype);
      }

    // A bond made by an exchange can land outside the shell its off row just
    // inherited, and it is then unbreakable for good.  That is the gate rule
    // working as specified, but it is silent and it can freeze a model after
    // a single event, so say so once at setup.
    for (auto &ex : channels) {
      if (ex.ctype != CHAN_EXCH) continue;
      for (auto &on : channels) {
        if (on.ctype != CHAN_ON || on.btype != ex.btype) continue;
        if (ex.rc > on.r2)
          error->warning(FLERR,
                         "Fix bond/kinetic gate mode: exch rc {} for bond type {} reaches "
                         "beyond the on gate shell [{}, {}], so an exchange can make a bond "
                         "that lies outside the shell and can then never break; use mode "
                         "metropolis if that is not intended",
                         ex.rc, ex.btype, on.r1, on.r2);
        break;
      }
    }
    for (auto &ch : channels)
      if (ch.ctype == CHAN_ON && ch.rc > 0.0 && ch.r1 == 0.0)
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic gate mode requires a gate shell, not rc, in on blocks");
  }

  // reaction cutoffs must fit inside the pairwise cutoff (the communication
  // cutoff is only known once comm->setup() has run; checked in setup())

  for (auto &ch : channels) {
    if (ch.ctype != CHAN_ON) continue;
    const double cutpair = sqrt(force->pair->cutsq[ch.itype][ch.jtype]);
    if (ch.r2 > cutpair)
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic reaction cutoff {} exceeds pairwise cutoff {} for types "
                 "{} {}",
                 ch.r2, cutpair, ch.itype, ch.jtype);
  }

  // newton-off listing so that every rank sees every candidate pair of the
  // atoms it owns: with newton on, a cross-rank pair is stored on only one
  // of the two ranks, and the owner of the other atom would compute its
  // conflict winner without that candidate (silently dropping boundary
  // events, i.e. decomposition-dependent kinetics).  With an exch channel
  // the departing partner B participates in conflict resolution although
  // the (A, C) proximity pair may consist of two atoms B's owner only hosts
  // as ghosts: that needs ghost neighbor lists, which LAMMPS only supports
  // as perpetual lists, so the request switches to a perpetual full+ghost
  // list in that case (candidate deduplication handles the double listing).

  bool any_exch_chan = false;
  for (auto &ch : channels)
    if (ch.ctype == CHAN_EXCH || ch.ctype == CHAN_SWAP2) any_exch_chan = true;
  // With newtype a pair can become a candidate by types it does not have
  // yet, so it must be listed whatever its current types: one cutoff, the
  // largest pair cutoff (plus the skin, which LAMMPS adds to a perpetual
  // list itself), for every type pair.
  //
  // A perpetual list with ghost rows holds every pair out to the pair
  // cutoff plus the skin, and LAMMPS rebuilds it at every reneighbouring,
  // which an event forces in each window that has one.  The fix reads it
  // only inside the reach of its rules, the outer edge of each on rule's
  // shell and each exch and swap2 rc, and LAMMPS cannot narrow a list below
  // its default cutoff.  So the fix bins its group's owned and ghost atoms
  // itself at each window and visits every pair of them inside the reach
  // (prox_own).  A per-type list would also miss pairs: with an rc past the
  // pair cutoff of a type pair it holds a pair only if the pair was inside
  // the neighbour cutoff at the last rebuild.  The own binning holds every
  // pair inside the reach whenever the ghost atoms do, which setup() and
  // check_reach() make sure of.  Only with neigh_modify exclude or include,
  // which remove pairs the own binning would not, is a list requested, at
  // the reach: LAMMPS honours a custom cutoff above its default, and below
  // it every type pair's own cutoff already holds the reach plus the skin
  prox_reach = 0.0;
  for (auto &ch : channels) {
    if (ch.ctype == CHAN_ON) prox_reach = MAX(prox_reach, ch.r2);
    if (ch.ctype == CHAN_EXCH || ch.ctype == CHAN_SWAP2) prox_reach = MAX(prox_reach, ch.rc);
  }
  // ...and per-site on and off rules: a rank that holds a candidate of a
  // site forms the site's whole set, so it needs the site's pairs with every
  // atom it holds, ghost with ghost included, which the owned rows of the
  // occasional list never give.  The own binning visits those pairs
  const bool own_pairs = any_exch_chan || site_pairs;
  prox_own = own_pairs && neighbor->nex_type == 0 && neighbor->nex_group == 0 &&
      neighbor->nex_mol == 0 && !neighbor->includegroup;
  list_cut = 0.0;

  NeighRequest *req;
  if (own_pairs && prox_own) {
    occasional_list = 0;
    list = nullptr;
  } else if (own_pairs) {
    occasional_list = 0;
    req = neighbor->add_request(this, NeighConst::REQ_FULL | NeighConst::REQ_GHOST);
    list_cut = tc_on ? MAX(force->pair->cutforce, prox_reach) : prox_reach;
    req->set_cutoff(list_cut);
  } else {
    occasional_list = 1;
    req = neighbor->add_request(this, NeighConst::REQ_OCCASIONAL | NeighConst::REQ_NEWTON_OFF);
    if (tc_on) req->set_cutoff(force->pair->cutforce + neighbor->skin);
  }
}

/* ---------------------------------------------------------------------- */

void FixBondKinetic::init_list(int /*id*/, NeighList *ptr)
{
  list = ptr;
}

/* ---------------------------------------------------------------------- */

void FixBondKinetic::setup(int /*vflag*/)
{
  res_run_windows = 0;

  // newtype: narrow the reach of the departing and keeper maps of exch for
  // this run, before anything below reads it
  tc_narrow_setup();
  // directors closed under the reach of this run
  orient_check_newtype();
  cos_weak_n = 0;

  // Every atom inside the reach of an owned atom must be present, owned or
  // ghost, at every window start.  The ghost atoms are those within the
  // communication cutoff of the subdomain at the last neighbor build, and
  // since then each atom has moved by some delta: an atom within the reach
  // now was within the reach plus two such moves then.  So the ghost cutoff
  // must cover the reach plus the skin, twice the most an atom moves between
  // two builds with check yes, and check_reach() verifies the moves actually
  // made at every window.  The reach is that of the rules, and in parallel
  // 2 rc for exch and swap2: the owner of any participant must see all of
  // them, and the fourth atom of a swap can lie 2 rc from the first.  The
  // reach alone would not be enough, since it leaves out those moves
  const double commcut = comm->get_comm_cutoff();
  {
    double rcx = 0.0;
    for (auto &ch : channels)
      if (ch.ctype == CHAN_EXCH || ch.ctype == CHAN_SWAP2) rcx = MAX(rcx, ch.rc);
    need_cut = prox_reach;
    if (comm->nprocs > 1) need_cut = MAX(need_cut, 2.0 * rcx);
    // per-site rules: a rank that holds a candidate of a site forms the
    // site's whole set, whose members can lie as far from the site as the
    // site's own reach, and the rank's owned atom of the candidate as far
    // again: twice the reach of the set in parallel (site_reach())
    const double sr = (comm->nprocs > 1 && site_any) ? 2.0 * site_reach() : 0.0;
    const bool by_site = sr > MAX(need_cut, 0.0);
    need_cut = MAX(need_cut, sr);
    const double need = need_cut + neighbor->skin;
    if (need_cut > 0.0 && commcut < need - 1.0e-9 * MAX(1.0, need))
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic needs a communication cutoff of at least {:.6g}: the reach "
                 "of its rules, {:.6g}{}, plus the neighbor skin {:.6g}, so that every atom "
                 "within that reach of an owned atom is present at each window start.  Use "
                 "comm_modify cutoff {:.6g}",
                 need, need_cut,
                 by_site ? " (twice the reach of a per-site rule's sets in parallel)"
                 : (need_cut > prox_reach) ? " (2 rc of exch or swap2 in parallel)" : "",
                 neighbor->skin, tc_advice(need));
  }

  // The pair energy of a type change is computed on the rank that counts
  // the event (and under metropolis on every rank that owns a
  // participant), which may hold a retyped bead only as a ghost.  Its
  // whole pair neighbourhood must then be on that rank: the reach of the
  // rule plus the largest pair cutoff plus the skin.  The event checks it
  // and stops the run if not; say so once, in parallel, where it can happen
  if (tc_on && tc_energy && !tc_cutwarned && comm->nprocs > 1) {
    double reach = 0.0;
    for (const Channel &ch : channels) {
      if (ch.newtype.empty()) continue;
      if (ch.ctype == CHAN_ON) reach = MAX(reach, ch.r2);
      if (ch.ctype == CHAN_EXCH || ch.ctype == CHAN_SWAP2) reach = MAX(reach, 2.0 * ch.rc);
    }
    const double need = reach + force->pair->cutforce + neighbor->skin;
    if (commcut < need - 1.0e-9 * MAX(1.0, need) && comm->me == 0)
      error->warning(FLERR,
                     "Fix bond/kinetic newtype: the ghost cutoff {} is below the reach of the "
                     "retyping rules plus the largest pair cutoff plus the skin, {:.6g}.  The pair "
                     "energy of a type change needs the whole neighbourhood of the retyped "
                     "bead, and an event whose bead lies further out stops the run with an "
                     "error.  Use comm_modify cutoff {:.6g} or larger (an off or conv rule reaches "
                     "as far as its bond is stretched)",
                     commcut, need, need);
    tc_cutwarned = true;
  }

  // A keeper names one END of the managed bond, so a rule whose keeper type
  // no bond of that type can ever carry never fires, which is a typo worth
  // an error rather than a silent nothing.  A bond of type B carries the
  // endpoint types of the on rules that make it and of the graph the run
  // started from; without newtype atom types do not change, and exch and
  // swap2 preserve the bond type, so those two sources are the whole set.
  // A conv rule into B is not, since the types then come from wherever that
  // bond came from, so the check is skipped when one exists.
  for (int q = 0; q < (int) channels.size(); q++) {
    const Channel &ex = channels[q];
    if (ex.ctype != CHAN_EXCH || ex.keeper < 0) continue;
    int ok = 0;
    std::string pairs;
    // ...and with newtype atom types can change: a keeper type that some
    // rule produces can turn up at the end of any bond
    for (const Channel &ch : channels)
      for (const auto &p : ch.newtype)
        if (p.second == ex.keeper) ok = 1;
    for (const Channel &ch : channels) {
      if (ch.ctype == CHAN_CONV && ch.bt_to == ex.btype) ok = 1;
      if (ch.ctype != CHAN_ON || ch.btype != ex.btype) continue;
      if (ex.keeper == ch.itype || ex.keeper == ch.jtype) ok = 1;
      if (!pairs.empty()) pairs += ", ";
      pairs += fmt::format("{} {}", ch.itype, ch.jtype);
    }
    if (!ok) {
      // the graph the run starts from: every bond of this type, read once
      // from the atom that stores it, with the partner through the map
      int *type = atom->type;
      for (int i = 0; i < atom->nlocal && !ok; i++)
        for (int m = 0; m < atom->num_bond[i]; m++) {
          if (abs(atom->bond_type[i][m]) != ex.btype) continue;
          const int j = atom->map(atom->bond_atom[i][m]);
          if (type[i] == ex.keeper || (j >= 0 && type[j] == ex.keeper)) {
            ok = 1;
            break;
          }
        }
      int okall = 0;
      MPI_Allreduce(&ok, &okall, 1, MPI_INT, MPI_MAX, world);
      ok = okall;
    }
    if (!ok)
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic exch rule {} names keeper {}, but no bond of type {} "
                 "has an end of that type: not in the initial graph, and not in the on "
                 "rules for it{}{}.  The rule could never fire",
                 q, ex.keeper, ex.btype, pairs.empty() ? "" : ", which join types ",
                 pairs);
  }

  // the extended equilibrium domain is stated for admissible graphs only
  if (mode == MODE_EQUIL && eq_extended) check_initial_graph();
  // gcount: its table ends at the on cap, so no atom of a type that has
  // one may start above that cap
  if (mode == MODE_EQUIL && eq_dk_any) eq_count_check();

  // the fix edits 1-2 special lists incrementally, so they must agree with
  // the bond topology at the start.  Stale lists typically result from
  // create_bonds with 'special no' followed by a special_bonds command
  // whose 1-3/1-4 settings did not change (that command rebuilds the lists
  // only when those settings change).

  for (int i = 0; i < atom->nlocal; i++) {
    for (int m = 0; m < atom->num_bond[i]; m++) {
      if (atom->bond_type[i][m] <= 0) continue;
      const tagint p = atom->bond_atom[i][m];
      bool found = false;
      for (int k = 0; k < atom->nspecial[i][0]; k++)
        if (atom->special[i][k] == p) {
          found = true;
          break;
        }
      if (!found)
        error->one(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic: special 1-2 list of atom {} is missing bonded partner "
                   "{}; the special lists are inconsistent with the bond topology.  After "
                   "create_bonds with 'special no', rebuild them with a special_bonds "
                   "command whose 1-3/1-4 settings differ from the current ones (or avoid "
                   "'special no')",
                   atom->tag[i], p);
    }
  }

  // the angle, dihedral and improper terms on managed bonds must be the
  // ones the declarations derive from this graph
  term_setup_check();

  // the ghost cutoff the catalyst and coop counts need
  mod_setup();
}

/* ----------------------------------------------------------------------
   rate law k = A T^n exp(-Ea / kB T)
------------------------------------------------------------------------- */

static inline double rate_arrhenius(double prefac, double nexp, double ea, double T,
                                    double kB)
{
  double k = prefac * exp(-ea / (kB * T));
  if (nexp != 0.0) k *= pow(T, nexp);
  return k;
}

/* ----------------------------------------------------------------------
   parse one rate source: barrier / rate / lograte, each expr or table.

   iarg points at the source keyword.  On return it points past the source.
------------------------------------------------------------------------- */

void FixBondKinetic::parse_source(RateSourceNS::Source &src, int &iarg, int narg,
                                  char **arg, const char *what)
{
  const char *kw = arg[iarg];
  int kind;
  const char *want_ord;
  if (strcmp(kw, "barrier") == 0) {
    kind = RateSourceNS::SRC_BARRIER;
    want_ord = "barrier";
  } else if (strcmp(kw, "rate") == 0) {
    kind = RateSourceNS::SRC_RATE;
    want_ord = "rate";
  } else {
    kind = RateSourceNS::SRC_LOGRATE;
    want_ord = "lograte";
  }
  if (src.kind != RateSourceNS::SRC_ARRHENIUS)
    error->all(FLERR, iarg, "Fix bond/kinetic {} already has a rate source; only one of "
                            "Ea, barrier, rate or lograte may be given", what);
  if (iarg + 3 > narg)
    utils::missing_cmd_args(FLERR, "fix bond/kinetic rate source", error);

  std::string err;
  if (strcmp(arg[iarg + 1], "expr") == 0) {
    src.use_table = false;
    if (!src.expr.compile(arg[iarg + 2], err))
      error->all(FLERR, iarg + 2, "Fix bond/kinetic {} {} expression: {}", what, kw, err);
    if (src.expr.uses_time()) any_protocol = true;
  } else if (strcmp(arg[iarg + 1], "table") == 0) {
    src.use_table = true;
    if (!src.table.load(arg[iarg + 2], update->unit_style, err))
      error->all(FLERR, iarg + 2, "Fix bond/kinetic {} {} table: {}", what, kw, err);
    if (src.table.ordinate != want_ord)
      error->all(FLERR, iarg + 2,
                 "Fix bond/kinetic {} {} table declares ordinate {}, expected {}", what,
                 kw, src.table.ordinate, want_ord);
    src.axisvar = (src.table.axis == "T") ? 0 : (src.table.axis == "p" ? 1 : 2);
    if (src.axisvar == 2) any_protocol = true;
  } else
    error->all(FLERR, iarg + 1, "Fix bond/kinetic {} {} needs expr or table, got {}", what,
               kw, arg[iarg + 1]);

  src.kind = kind;
  any_new_source = true;
  iarg += 3;
}

/* ----------------------------------------------------------------------
   one prescribed control value at protocol time t
------------------------------------------------------------------------- */

double FixBondKinetic::control_value(int ctrl, double konst, const RateSourceNS::Expr &e,
                                     const RateSourceNS::Table &tb, double t,
                                     const char *what)
{
  double v = konst;
  std::string err;
  if (ctrl == CTRL_EXPR) {
    if (!e.eval(0.0, 0.0, t, v, err))
      error->all(FLERR, Error::NOLASTLINE, "Fix bond/kinetic {} expression at t = {:.10g}: {}",
                 what, t, err);
  } else if (ctrl == CTRL_TABLE) {
    if (!tb.at(t, v, err))
      error->all(FLERR, Error::NOLASTLINE, "Fix bond/kinetic {}: {}", what, err);
  }
  if (!std::isfinite(v))
    error->all(FLERR, Error::NOLASTLINE,
               "Fix bond/kinetic {} is not finite at t = {:.10g}", what, t);
  return v;
}

/* ----------------------------------------------------------------------
   freeze this window's inputs and every supplied rate source.

   Called once per invocation with the START time of the interval the
   window represents.  Everything here is a pure function of (T, p, t), so
   every rank computes the same numbers with no communication.
------------------------------------------------------------------------- */

void FixBondKinetic::evaluate_window_sources(double tstart)
{
  win_time = tstart;
  win_press = control_value(press_ctrl, press_const, press_expr, press_table, tstart,
                            "press control");
  if (tempmode == TEMP_PROTOCOL) {
    win_temp = control_value(temp_ctrl, t_target, temp_expr, temp_table, tstart,
                             "temp protocol");
    if (win_temp <= 0.0)
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic temp protocol gives a nonpositive temperature "
                 "{:.10g} at t = {:.10g}",
                 win_temp, tstart);
    t_target = win_temp;    // the uniform rate temperature of this window
  } else if (tempmode == TEMP_TARGET) {
    win_temp = t_target;
  }

  if (npathslot <= 0) return;
  src_logk.assign(npathslot, NOT_CACHED);
  if (!any_new_source) return;

  auto one = [&](const RateSourceNS::Source &src, double A, double nexp, int slot,
                 const char *what) {
    if (src.kind == RateSourceNS::SRC_ARRHENIUS) return;    // Arrhenius path
    // live counts: the window bound is built at g_hat, the last rate
    // this slot had, and the solvers read the live value
    if (any_count && slot_counts[slot]) {
      slot_ghat[slot] = slot_glast[slot];
      src_logk[slot] = slot_ghat[slot];
      return;
    }
    // r: evaluated per candidate at its pair separation, never here
    if (any_r && slot_reads_r[slot]) {
      src_logk[slot] = 0.0;
      return;
    }
    double v;
    std::string err;
    if (src.use_table) {
      const double q = (src.axisvar == 0) ? win_temp : (src.axisvar == 1 ? win_press : tstart);
      if (!src.table.at(q, v, err))
        error->all(FLERR, Error::NOLASTLINE, "Fix bond/kinetic {}: {}", what, err);
    } else if (!src.expr.eval(win_temp, win_press, tstart, v, err))
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic {} expression at T = {:.10g}, p = {:.10g}, "
                 "t = {:.10g}: {}",
                 what, win_temp, win_press, tstart, err);

    double lk;
    if (src.kind == RateSourceNS::SRC_BARRIER) {
      if (!std::isfinite(v))
        error->all(FLERR, Error::NOLASTLINE, "Fix bond/kinetic {} barrier is not finite",
                   what);
      lk = log(A) - v / (kB * win_temp);
      if (nexp != 0.0) lk += nexp * log(win_temp);
    } else if (src.kind == RateSourceNS::SRC_RATE) {
      if (!std::isfinite(v) || v < 0.0)
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic {} rate is {:.10g}; it must be finite and "
                   "nonnegative",
                   what, v);
      // an explicit zero is a legitimate rate, and is NOT invalid arithmetic
      lk = (v > 0.0) ? log(v) : -BIG;
    } else {
      if (!std::isfinite(v))
        error->all(FLERR, Error::NOLASTLINE, "Fix bond/kinetic {} lograte is not finite",
                   what);
      lk = v;
    }
    src_logk[slot] = lk;
  };

  for (int c = 0; c < (int) channels.size(); c++) {
    const Channel &ch = channels[c];
    if (ch.paths.empty()) {
      one(ch.src, ch.prefac, ch.nexp, pathslot(c, -1), "rate row");
    } else {
      for (int q = 0; q < (int) ch.paths.size(); q++)
        one(ch.paths[q].src, ch.paths[q].prefac, ch.paths[q].nexp, pathslot(c, q),
            ch.paths[q].label.c_str());
    }
  }
}

/* ----------------------------------------------------------------------
   does this rule (or any of its pathways) take its rate from a supplied
   source rather than the Arrhenius fields?
------------------------------------------------------------------------- */

bool FixBondKinetic::rule_is_supplied(int rule) const
{
  if (rule < 0 || rule >= (int) channels.size()) return any_new_source;
  const Channel &ch = channels[rule];
  if (ch.src.kind != RateSourceNS::SRC_ARRHENIUS) return true;
  for (const Pathway &pw : ch.paths)
    if (pw.src.kind != RateSourceNS::SRC_ARRHENIUS) return true;
  return false;
}

/* ----------------------------------------------------------------------
   what to tell a user whose linear rate is not representable.

   The two causes need different words.  A Bell factor that cancels a
   barrier really can be rescaled, and the SSA solver really does form that
   rate in log space and succeed.  A supplied rate of exp(1000) is simply
   not a number, and solver ssa refuses it too, so suggesting either escape
   would send the user somewhere that does not exist.
------------------------------------------------------------------------- */

const char *FixBondKinetic::overflow_advice(bool supplied)
{
  if (supplied)
    return "the supplied barrier, rate or lograte gives a value that is not "
           "representable as a linear number, so the reaction could never be drawn.  "
           "Scale the supplied law down; solver ssa refuses it as well";
  return "a Bell factor and a barrier that cancel mathematically can still overflow "
         "separately in linear arithmetic.  Rescale A and Ea, or use solver ssa, "
         "which forms this hazard in log space";
}

/* ----------------------------------------------------------------------
   proposal rate of one (rule, path) slot.

   An Arrhenius slot is evaluated in linear arithmetic, including its Bell
   factor.  A supplied source was already evaluated for this window in log
   space.
------------------------------------------------------------------------- */

double FixBondKinetic::slot_rate(const Channel &ch, int rule, int path, double T,
                                 double tension, double *logk, double rsq, double ci,
                                 double cj) const
{
  const bool child = (path >= 0 && path < (int) ch.paths.size());
  const double A = child ? ch.paths[path].prefac : ch.prefac;
  const double ne = child ? ch.paths[path].nexp : ch.nexp;
  const double ea = child ? ch.paths[path].ea : ch.ea;
  const double bx = child ? ch.paths[path].bellx : ch.bellx;
  const int kind = child ? ch.paths[path].src.kind : ch.src.kind;

  // live counts: the count part of the window bound sees only the rates
  // that read a count
  if (bound_mask && (rule < 0 || !slot_counts[pathslot(rule, child ? path : -1)])) {
    if (logk) *logk = -BIG;
    return 0.0;
  }
  // r: a source that reads the pair separation, at this pair's
  if (any_r && kind != RateSourceNS::SRC_ARRHENIUS) {
    const int rs = pathslot(rule, child ? path : -1);
    if (slot_reads_r[rs]) {
      const double lk = r_slot_logk(rs, rsq, ci, cj);
      if (logk) *logk = lk;
      return (lk <= -BIG) ? 0.0 : exp(lk);
    }
  }

  if (kind == RateSourceNS::SRC_ARRHENIUS) {
    double k = rate_arrhenius(A, ne, ea, T, kB);
    if (bx != 0.0) k *= exp(tension * bx / (kB * T));
    if (logk) *logk = log(k);
    return k;
  }
  const int slot = pathslot(rule, child ? path : -1);
  if (slot >= (int) src_logk.size() || src_logk[slot] == NOT_CACHED)
    error->one(FLERR, Error::NOLASTLINE,
               "Fix bond/kinetic internal error: rate source of rule {} path {} was "
               "used before this window evaluated it",
               rule, path);
  const double lk = src_logk[slot];
  if (logk) *logk = lk;
  return (lk <= -BIG) ? 0.0 : exp(lk);
}

/* ----------------------------------------------------------------------
   total rate of one off rule at temperature T and frozen bond tension.

   An off rule without pathways is one rule with one implicit pathway: the
   total is its own rate and *which is -1.  A rule with named children is a
   set of parallel competing pathways whose rates add.  When sel is a
   uniform in [0,1) and which is supplied, the pathway is chosen with
   probability k_p / K.
------------------------------------------------------------------------- */

double FixBondKinetic::rule_total(const Channel &ch, double T, double tension, double sel,
                                  int *which, double rsq, double ci, double cj) const
{
  // the rule index is needed to reach this window's cached source values
  int rule = -1;
  for (int c = 0; c < (int) channels.size(); c++)
    if (&channels[c] == &ch) {
      rule = c;
      break;
    }

  if (ch.paths.empty()) {
    if (which) *which = -1;
    return slot_rate(ch, rule, -1, T, tension, nullptr, rsq, ci, cj);
  }

  const int np = (int) ch.paths.size();
  double K = 0.0;
  for (int q = 0; q < np; q++) K += slot_rate(ch, rule, q, T, tension, nullptr, rsq, ci, cj);

  if (which) {
    int idx = np - 1;    // last pathway also absorbs any rounding shortfall
    if (sel >= 0.0 && K > 0.0) {
      const double target = sel * K;
      double acc = 0.0;
      for (int q = 0; q < np; q++) {
        acc += slot_rate(ch, rule, q, T, tension, nullptr, rsq, ci, cj);
        if (target < acc) {
          idx = q;
          break;
        }
      }
    } else if (sel < 0.0) {
      idx = -1;    // caller only wanted the total
    }
    *which = idx;
  }
  return K;
}

/* ----------------------------------------------------------------------
   per-atom rate temperatures for the ema and chunk modes, refreshed once
   per window and forward-communicated to ghosts
------------------------------------------------------------------------- */

void FixBondKinetic::update_pertemp(double window)
{
  // TEMP_PROTOCOL is uniform too: its value is frozen per window, not per atom
  if (tempmode == TEMP_TARGET || tempmode == TEMP_PROTOCOL) return;

  const int nlocal = atom->nlocal;
  double **v = atom->v;
  int *type = atom->type;
  double *rmass = atom->rmass;
  double *massv = atom->mass;

  // kinetic temperature mvv2e m v^2 / (dim kB), dim the dimension of the run
  const double tfactor = force->mvv2e / (domain->dimension * kB);

  auto kinetic_temp = [&](int i) {
    const double m = rmass ? rmass[i] : massv[type[i]];
    const double vsq = v[i][0] * v[i][0] + v[i][1] * v[i][1] + v[i][2] * v[i][2];
    return m * vsq * tfactor;
  };

  if (tempmode == TEMP_EMA) {
    // an atom without an average yet (a new fix, a restart, a new atom)
    // starts from the global kinetic temperature of this window
    double sum[2] = {0.0, (double) nlocal}, all[2];
    for (int i = 0; i < nlocal; i++) sum[0] += kinetic_temp(i);
    MPI_Allreduce(sum, all, 2, MPI_DOUBLE, MPI_SUM, world);
    const double tglobal = (all[1] > 0.0) ? all[0] / all[1] : 0.0;
    const double alpha = 1.0 - exp(-window / ema_tau);
    for (int i = 0; i < nlocal; i++) {
      const double told = (pertemp[i] <= 0.0) ? tglobal : pertemp[i];
      pertemp[i] = (1.0 - alpha) * told + alpha * kinetic_temp(i);
    }
  } else {    // TEMP_CHUNK: per-chunk kinetic temperature, dim N degrees of freedom
    const int nchunk = cchunk->setup_chunks();
    cchunk->compute_ichunk();
    const int *ichunk = cchunk->ichunk;
    std::vector<double> mv2(nchunk + 1, 0.0), cnt(nchunk + 1, 0.0);
    for (int i = 0; i < nlocal; i++) {
      const int c = ichunk[i];
      if (c <= 0) continue;
      const double m = rmass ? rmass[i] : massv[type[i]];
      mv2[c] += m * (v[i][0] * v[i][0] + v[i][1] * v[i][1] + v[i][2] * v[i][2]);
      cnt[c] += 1.0;
    }
    chunktemp.assign(2 * (nchunk + 1), 0.0);
    MPI_Allreduce(mv2.data(), chunktemp.data(), nchunk + 1, MPI_DOUBLE, MPI_SUM, world);
    MPI_Allreduce(cnt.data(), chunktemp.data() + nchunk + 1, nchunk + 1, MPI_DOUBLE,
                  MPI_SUM, world);
    for (int i = 0; i < nlocal; i++) {
      const int c = ichunk[i];
      const double n = (c > 0) ? chunktemp[nchunk + 1 + c] : 0.0;
      // -1 = no chunk, no temperature: see need_temp()
      pertemp[i] = (n > 0.0) ? chunktemp[c] * tfactor / n : -1.0;
    }
  }

  commflag = 5;
  comm->forward_comm(this);
}

/* ----------------------------------------------------------------------
   temperature entering the rate law of one candidate: the mean over its
   participants (never the raw few-atom instantaneous temperature)
------------------------------------------------------------------------- */

double FixBondKinetic::cand_temp(int i, int j, int k, int l) const
{
  if (tempmode == TEMP_TARGET || tempmode == TEMP_PROTOCOL) return t_target;
  double t = pertemp[i] + pertemp[j];
  double n = 2.0;
  if (k >= 0) {
    t += pertemp[k];
    n = 3.0;
  }
  if (l >= 0) {    // swap2: the four atoms of the quartet
    t += pertemp[l];
    n = 4.0;
  }
  t /= n;
  return (t > 0.0) ? t : 1.0e-30;
}

/* ----------------------------------------------------------------------
   temp chunk: every participant of a candidate needs a chunk.  Called
   where a rule is known to apply, so that atoms which take part in no
   candidate may stay outside the chunks
------------------------------------------------------------------------- */

void FixBondKinetic::need_temp(int i, int j, int k, int l) const
{
  if (tempmode != TEMP_CHUNK) return;
  for (int a : {i, j, k, l})
    if (a >= 0 && !has_temp(a))
      error->one(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic temp chunk: atom {} can react but is in no chunk of "
                 "compute {}, so it has no rate temperature.  Define the chunks so that "
                 "they hold every atom that can react",
                 atom->tag[a], chunk_id);
}

int FixBondKinetic::atom_state(int idx) const
{
  if (state_index < 0) return 0;
  return atom->ivector[state_index][idx];
}

/* ----------------------------------------------------------------------
   log of the total rate of one rule at the frozen window inputs.  A rule
   with named pathways is one graph transition whose clock runs on the sum
   of its children, so the rate the entropy production compares is that
   sum, not the child the draw selected.  Formed in log space, so a Bell
   factor that overflows in linear form still combines.  A singleton rule
   returns exactly the log rate of its one slot.
------------------------------------------------------------------------- */

double FixBondKinetic::rule_total_logk(const Channel &ch, int rule, double T,
                                       double tension, double rsq, double ci, double cj) const
{
  if (ch.paths.empty()) return ssa_logk(ch, rule, -1, T, tension, rsq, ci, cj);
  const int np = (int) ch.paths.size();
  double lmax = -INFINITY;
  for (int q = 0; q < np; q++)
    lmax = MAX(lmax, ssa_logk(ch, rule, q, T, tension, rsq, ci, cj));
  if (!(lmax > -BIG) || !std::isfinite(lmax)) return lmax;    // no positive rate
  double s = 0.0;
  for (int q = 0; q < np; q++) s += exp(ssa_logk(ch, rule, q, T, tension, rsq, ci, cj) - lmax);
  return lmax + log(s);
}

/* ----------------------------------------------------------------------
   log of the total exchange rate of the triple (keeper, departing,
   attacker) at the frozen inputs: the sum over every exch rule whose bond
   type, attacker type, keeper type and cutoff admit it.  Used for both directions of
   an executed exchange, so that a reciprocal move declared by ANOTHER
   exch rule than the one that fired is found, and two rules that admit
   the same triple add as their clocks do.  rsq_bond is the separation of
   the bond that breaks, rsq_att that of the bond the attacker makes; both
   must lie inside a rule's rc for it to count.  false when no rule admits
   the triple.
------------------------------------------------------------------------- */

bool FixBondKinetic::exch_total_logk(int btype, int tkeep, int tatt, double rsq_bond,
                                     double rsq_att, double T, double &logk, const int *from,
                                     const int *to, const tagint *xt, bool reverse,
                                     int deg_att, int ctx_rm, int ctx_mk)
{
  // live counts: the reverse reads the counts after the event.  An exchange
  // keeps its bond type, so they are the live ones, and only a term that
  // reads a candidate count changes (to NaN)
  struct RevGuard {
    const FixBondKinetic *f;
    ~RevGuard() { f->rev_nb = nullptr; }
  } rev_guard{this};
  if (reverse && any_count) rev_counts_set(CHAN_EXCH, btype, btype);
  // each rule's log rate, with its catalyst and coop multiplier
  auto lk_of = [&](int c) {
    double lk = ssa_logk(channels[c], c, -1, T, 0.0);
    if (xt && channels[c].has_mod()) {
      const double f = mod_exch_F(channels[c], xt[0], xt[1], xt[2], false);
      if (f != 1.0) lk += log(f);
    }
    return lk;
  };
  // a rule carrying keeper admits the triple in one orientation only, so
  // it contributes to the rate of this triple only when the atom that
  // keeps the bond is of its keeper type.  The forward and the reverse of
  // one exchange share the keeper, so the same test serves both
  // ...and with newtype a rule makes this transition only if its map
  // takes the types before to the types after: two rules that admit the
  // triple but retype it differently lead to different states
  auto admits = [&](const Channel &ch) {
    if (ch.ctype != CHAN_EXCH || ch.btype != btype || ch.ktype != tatt) return false;
    if (ch.keeper > 0 && ch.keeper != tkeep) return false;
    // the class of this direction
    if ((ch.cls_from || ch.cls_to) && !class_ok(ch, ctx_rm, ctx_mk)) return false;
    // the attacker of this direction below the rule's cap
    if (deg_att >= ch.xmaxbond) return false;
    const double rcsq = ch.rc * ch.rc;
    if (rsq_bond > rcsq || rsq_att > rcsq) return false;
    // ...and outside its inner radius, on both separations
    const double rminsq = ch.rmin * ch.rmin;
    if (rsq_bond < rminsq || rsq_att < rminsq) return false;
    if (from && to) {
      static const int roles[3] = {NT_KEEPER, NT_DEPARTING, NT_ATTACKER};
      for (int b = 0; b < 3; b++)
        if (nt_by_role(ch, roles[b], from[b]) != to[b]) return false;
    }
    return true;
  };
  double lmax = -INFINITY;
  int nadmit = 0;
  for (int c = 0; c < (int) channels.size(); c++) {
    if (!admits(channels[c])) continue;
    // a per-site rule gives the triple a weight this lookup does not
    // form, so the exchange is undefined in the entropy column
    if (channels[c].site != SITE_NONE) return false;
    // ...and so is one a molecule filter admits: whether the reverse passes
    // it depends on labels after the event
    if (channels[c].molfilt != MOL_ANY) return false;
    lmax = MAX(lmax, lk_of(c));
    nadmit++;
  }
  if (nadmit == 0 || !(lmax > -BIG) || !std::isfinite(lmax)) return false;
  double s = 0.0;
  for (int c = 0; c < (int) channels.size(); c++) {
    if (!admits(channels[c])) continue;
    s += exp(lk_of(c) - lmax);
  }
  logk = lmax + log(s);
  // live counts: a reverse term that reads a candidate count is NaN
  return std::isfinite(logk);
}

/* ----------------------------------------------------------------------
   rate-table row lookup: rows are tried in command order; the first row
   whose types, live coordination numbers, and state values all match (in
   a consistent orientation) supplies the rate
------------------------------------------------------------------------- */

int FixBondKinetic::find_on_row(int ti, int tj, int ci, int cj, int si, int sj,
                                int &orient) const
{
  for (int c = 0; c < (int) channels.size(); c++) {
    const Channel &ch = channels[c];
    if (ch.ctype != CHAN_ON) continue;
    if (ti == ch.itype && tj == ch.jtype && (ch.coordi < 0 || ci == ch.coordi) &&
        (ch.coordj < 0 || cj == ch.coordj) && (ch.statei == INT_MIN || si == ch.statei) &&
        (ch.statej == INT_MIN || sj == ch.statej)) {
      orient = 0;
      return c;
    }
    if (tj == ch.itype && ti == ch.jtype && (ch.coordi < 0 || cj == ch.coordi) &&
        (ch.coordj < 0 || ci == ch.coordj) && (ch.statei == INT_MIN || sj == ch.statei) &&
        (ch.statej == INT_MIN || si == ch.statej)) {
      orient = 1;
      return c;
    }
  }
  return -1;
}

int FixBondKinetic::find_off_row(int btype, int ti, int tj, int ci, int cj, int si,
                                 int sj) const
{
  for (int c = 0; c < (int) channels.size(); c++) {
    const Channel &ch = channels[c];
    if (ch.ctype != CHAN_OFF || ch.btype != btype) continue;
    const bool o0 = (ch.coordi < 0 || ci == ch.coordi) && (ch.coordj < 0 || cj == ch.coordj) &&
        (ch.statei == INT_MIN || si == ch.statei) && (ch.statej == INT_MIN || sj == ch.statej);
    const bool o1 = (ch.coordi < 0 || cj == ch.coordi) && (ch.coordj < 0 || ci == ch.coordj) &&
        (ch.statei == INT_MIN || sj == ch.statei) && (ch.statej == INT_MIN || si == ch.statej);
    (void) ti;
    (void) tj;
    if (o0 || o1) return c;
  }
  return -1;
}

/* ----------------------------------------------------------------------
   log of the rate of the reverse of an executed event.

   The reaction contribution to entropy production of one jump x -> y is
   log[h(x->y) / h(y->x)], in units of k_B.  Both event rates are read at the
   frozen coordinates of the window and at the controls of that instant, so
   the only thing this has to supply is the RATE of the reverse move; the
   caller adds the acceptance terms, which cancel to -dU/kT under
   metropolis and to nothing under gate and direct.

   What the reverse is, per family:

     on    the off rule for the bond that was just made, looked up at the
           coordination the two atoms have AFTER the formation, with the
           tension of the new bond, so that a Bell factor is included
     off   the on rule for the pair, at the coordination AFTER the break,
           and only if the frozen separation lies in that rule's gate shell
           and the valence caps admit the pair.  One slot on each atom was
           just freed, so the caps are the ones that matter
     conv  the reciprocal conv rule, bt_to -> bt_from, same pair, same
           coordination, no geometric condition beyond the forward one
     exch  the departing partner attacks the new bond.  Not looked up
           here but by exch_total_logk(): every exch rule whose bond type,
           attacker type, keeper type and cutoff admit that triple
           contributes, not only the rule that fired, and the departing
           atom must be free of other managed bonds, as any attacker must
           be
     swap2 the same rule on the product matching, enabled for the same
           reason

   Every rate here is formed in log space, as the exact solver forms its
   event rates, so a reverse whose linear rate would underflow or overflow
   a double still gives the finite log ratio it has in exact arithmetic.
   Undefined therefore means: no rule declares the move, the geometry or
   the valence forbids it, or the declared rate is zero.

   Returns false when no rule declares the reverse or the geometry does not
   enable it.  That is reported as undefined rather than as an infinite
   entropy production, because a missing reverse rule is a statement about
   the model the user wrote, not about the physics.
------------------------------------------------------------------------- */

bool FixBondKinetic::reverse_logk(int channel, int bt_from, int bt_to, int fwd_rule,
                                  int ti, int tj, int tk, int ci, int cj, int si,
                                  int sj, double rsq, double tension, double T,
                                  double &logk_rev, int ti2, int tj2,
                                  int *rev_rule, double cos_lo, double cos_hi,
                                  tagint tag_lo, tagint tag_hi) const
{
  logk_rev = 0.0;
  // which rule the reverse is, so that a caller can add its catalyst and
  // coop multiplier
  if (rev_rule) *rev_rule = -1;

  // live counts: every rate below is read at the bond counts after the
  // event, and the forward lookups of the caller again at the live ones
  struct RevGuard {
    const FixBondKinetic *f;
    ~RevGuard() { f->rev_nb = nullptr; }
  } rev_guard{this};
  if (any_count) rev_counts_set(channel, bt_from, bt_to);

  // newtype: the reverse starts from the types after the event and must
  // end at the types before it.  A reverse rule that undoes the graph
  // change but not the types is not the reverse, and the event is
  // undefined.  Without the keyword ti2 = ti, tj2 = tj and this always holds
  auto maps_back = [&](const Channel &ch) {
    return !tc_on || (nt_by_type(ch, ti2) == ti && nt_by_type(ch, tj2) == tj);
  };

  if (channel == CHAN_ON) {
    // after the formation both atoms carry one more managed bond
    const int row = find_off_row(bt_to, ti2, tj2, ci + 1, cj + 1, si, sj);
    if (row < 0) return false;
    const Channel &ch = channels[row];
    if (!maps_back(ch)) return false;
    // the shell, and the cones of the types after the event
    if ((mode == MODE_GATE || mode == MODE_EQUIL) &&
        !in_shell(ch, rsq, ti2, tj2, cos_lo, cos_hi))
      return false;
    // the whole rule, whichever of its pathways would fire: the same total
    // an off event of that rule reports as its forward rate
    double oci, ocj;
    cos_ij(ch, -1, ti2, tj2, cos_lo, cos_hi, tag_lo, tag_hi, oci, ocj);
    const double lk = rule_total_logk(ch, row, T, tension, rsq, oci, ocj);
    if (!(lk > -BIG) || !std::isfinite(lk)) return false;
    logk_rev = lk;
    if (rev_rule) *rev_rule = row;
    return true;
  }

  if (channel == CHAN_OFF) {
    // after the break both atoms carry one fewer
    int orient = 0;
    const int row = find_on_row(ti2, tj2, ci - 1, cj - 1, si, sj, orient);
    if (row < 0) return false;
    const Channel &ch = channels[row];
    if (ch.btype != bt_from) return false;          // it would remake a different bond
    if (!maps_back(ch)) return false;
    if (!in_shell(ch, rsq, ti2, tj2, cos_lo, cos_hi)) return false;
    const int capi = orient ? ch.jmaxbond : ch.imaxbond;
    const int capj = orient ? ch.imaxbond : ch.jmaxbond;
    if (!((capi == 0 || ci - 1 < capi) && (capj == 0 || cj - 1 < capj))) return false;
    double oci, ocj;
    cos_ij(ch, orient, ti2, tj2, cos_lo, cos_hi, tag_lo, tag_hi, oci, ocj);
    const double lk = ssa_logk(ch, row, -1, T, 0.0, rsq, oci, ocj);
    if (!(lk > -BIG) || !std::isfinite(lk)) return false;
    logk_rev = lk;
    if (rev_rule) *rev_rule = row;
    return true;
  }

  if (channel == CHAN_CONV) {
    for (int c = 0; c < (int) channels.size(); c++) {
      const Channel &ch = channels[c];
      if (ch.ctype != CHAN_CONV) continue;
      if (ch.btype != bt_to || ch.bt_to != bt_from) continue;
      if (!maps_back(ch)) return false;
      double oci, ocj;
      cos_ij(ch, -1, ti2, tj2, cos_lo, cos_hi, tag_lo, tag_hi, oci, ocj);
      const double lk = ssa_logk(ch, c, -1, T, 0.0, rsq, oci, ocj);
      if (!(lk > -BIG) || !std::isfinite(lk)) return false;
      logk_rev = lk;
      if (rev_rule) *rev_rule = c;
      return true;
    }
    return false;
  }

  // CHAN_EXCH is not handled here: the reverse of an exchange is the
  // departing atom attacking the new bond, and its rate is a total over
  // every exch rule that admits that triple, which needs both separations
  // of the event.  See exch_total_logk() and the exch branch of
  // run_subcycles().
  if (channel == CHAN_EXCH) return false;

  if (channel == CHAN_SWAP2) {
    if (fwd_rule < 0) return false;
    const double lk = ssa_logk(channels[fwd_rule], fwd_rule, -1, T, 0.0);
    if (!(lk > -BIG) || !std::isfinite(lk)) return false;
    logk_rev = lk;
    if (rev_rule) *rev_rule = fwd_rule;
    return true;
  }

  return false;
}

/* ----------------------------------------------------------------------
   the event window
------------------------------------------------------------------------- */

void FixBondKinetic::post_integrate()
{
  if (update->ntimestep % nevery == 0) window_start();
  // the step before a window: a neighbor build here, if the moves at the
  // window would otherwise leave the reach uncovered
  if ((update->ntimestep + 1) % nevery == 0) reach_ahead();
}

void FixBondKinetic::window_start()
{
  if (update->ntimestep % nevery) return;

  // refresh ghost positions (post-integrate, pre-communication)

  comm->forward_comm();

  build_partner_lists();
  // the narrowed newtype reach still holds every live bond
  tc_ends_check();

  if (lastcheck < neighbor->lastcall) check_ghosts();
  check_reach();
  // the directors of this window, before anything reads the shell
  orient_window();

  const double window = nevery * update->dt;

  // Freeze this window's prescribed controls and rate sources BEFORE the
  // candidates are enumerated, because the subcycle bound uses them.
  //
  // The invocation at step S represents the interval of length D that STARTS
  // at t_start below, so the intervals tile with no gap and no overlap and
  // the first one begins at the run's start.  update->atime is used rather
  // than step*dt so that a reset_timestep cannot silently shift a protocol.
  {
    const double now = update->atime +
        (double) (update->ntimestep - update->atimestep) * update->dt;
    const double tstart = now - window;
    if (any_protocol) {
      if (proto_dt < 0.0) {
        proto_dt = update->dt;
        proto_nevery = nevery;
      } else if (update->dt != proto_dt || nevery != proto_nevery)
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic: dt or Nevery changed while a time-dependent "
                   "protocol is active ({} -> {} and {} -> {}); the represented "
                   "interval would no longer tile.  Redefine the fix instead",
                   proto_dt, update->dt, proto_nevery, nevery);
      // The intervals have to tile.  Reading update->atime keeps a protocol
      // off the step*dt failure mode, but it does not make the clock
      // reset-proof: a backward reset_timestep zeroes atime and replays the
      // same interval with the same temperatures, a forward one jumps the
      // clock ahead.  Both are refused.  A restart is unaffected: atime is
      // carried by LAMMPS and proto_last_t travels in this fix's own record.
      if (proto_last_t >= 0.0 &&
          fabs(tstart - (proto_last_t + window)) > 1.0e-9 * MAX(1.0, fabs(tstart)))
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic: the protocol clock jumped to {:.10g}, but the "
                   "interval after the one starting at {:.10g} starts at {:.10g}.  A "
                   "reset_timestep while a time-dependent source is active replays or "
                   "skips part of the protocol; redefine the fix instead",
                   tstart, proto_last_t, proto_last_t + window);
      proto_last_t = tstart;
    }
    evaluate_window_sources(tstart);
    // mtemp: the acceptance temperature of this window
    mtemp_window();
  }

  update_pertemp(window);
  // catalyst and coop: bin the frozen geometry before the bound reads it
  mod_begin_window();
  // live counts: first the bound of the count-reading rates alone.  Every
  // term of the bound is a sum or a maximum of rates times factors that do
  // not depend on them, so the bound K is monotone, subadditive and
  // positively homogeneous in the slot rates.  With the counting rates at
  // most rho g_hat, K <= K(r_nc + r_c) + (rho - 1) K(r_c), the full bound
  // plus (rho - 1) times this one.  A future bound term that is not
  // monotone or not subadditive in the rates breaks this argument, and the
  // subwindow cut of run_subcycles() with it.  One pass computes both
  // bounds (bound_two): every contribution is evaluated with and without
  // the mask, in ratesum and ratesum_c
  // A per-site rule adds to the bound through site_bnd, xself, xkeep and
  // its swap2 term, which the one pass does not mirror, so with one a
  // separate masked pass of the enumeration computes this bound
  const bool persite = site_pairs || site_exch || site_swap2;
  bound_two = false;
  if (any_count && solver != SOLVER_SSA && persite) {
    bound_mask = true;
    enumerate_candidates();
    bound_mask = false;
    double mk = 0.0;
    for (int i = 0; i < atom->nlocal; i++) mk = MAX(mk, ratesum[i]);
    MPI_Allreduce(&mk, &maxk_cnt, 1, MPI_DOUBLE, MPI_MAX, world);
  }
  bound_two = any_count && solver != SOLVER_SSA && !persite;
  enumerate_candidates();
  if (bound_two) {
    double mk = 0.0;
    for (int i = 0; i < atom->nlocal; i++) mk = MAX(mk, ratesum_c[i]);
    MPI_Allreduce(&mk, &maxk_cnt, 1, MPI_DOUBLE, MPI_MAX, world);
  }
  residence_begin();
  if (tc_on) {
    const int nallt = atom->nlocal + atom->nghost;
    tc_build_bins();
    tc_type0.assign(atom->type, atom->type + nallt);
    tc_old.assign(nallt, -1);
    tc_key.assign(nallt, BIG);
    tc_kid.assign(nallt, 0);
  }
  if (term_on) {
    const int nallt = atom->nlocal + atom->nghost;
    tm_sv.assign(nallt, -1);
    tm_pool.clear();
    tm_used.clear();
    tm_tau.assign(nallt, BIG);
    tm_kid.assign(nallt, 0);
  }

  // per-window exposure integrals start empty in both solvers
  if (rxlogname && npathslot > 0) {
    ssa_expo.assign(npathslot, 0.0);
    ssa_kexpo.assign(npathslot, 0.0);
    ssa_cexpo.assign(npathslot, 0.0);
    ssa_klogmax.assign(npathslot, -BIG);
  }

  // the SSA solver needs no subcycle bound: it resolves every event
  // exactly inside the window instead of discretizing it

  if (solver == SOLVER_SSA) {
    events.clear();
    n_executed_window = 0;
    {
      const int nallc = atom->nlocal + atom->nghost;
      for (int i = 0; i < nallc; i++) changedflag[i] = 0.0;
    }
    nsub_last = 1;
    nsub_total += 1;
    run_ssa(window);
  } else {

  // global subcycle count from the largest per-atom total rate

  double maxk = 0.0;
  const int nlocal = atom->nlocal;
  for (int i = 0; i < nlocal; i++) maxk = MAX(maxk, ratesum[i]);
  double maxkall = 0.0;
  MPI_Allreduce(&maxk, &maxkall, 1, MPI_DOUBLE, MPI_MAX, world);

  int nsub = 1;
  if (maxkall * window > ratecap) {
    // compare in double before the int cast: a runaway rate (e.g. a Bell
    // factor at extreme tension) must give this error, not int overflow
    const double nsub_d = ceil(maxkall * window / ratecap);
    if (nsub_d > (double) MAXSUBCYCLE)
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic rates require {:.3g} subcycles in one window, more than "
                 "the limit of {}; reduce rates, Nevery, dt, or Bell activation lengths, "
                 "or raise ratecap (this run's is {:.3g})",
                 nsub_d, MAXSUBCYCLE, ratecap);
    nsub = (int) nsub_d;
  }
  // with live counts run_subcycles() counts the subwindows it runs
  if (!any_count) {
    nsub_total += nsub;
    nsub_last = nsub;
  }

  events.clear();
  n_executed_window = 0;
  {
    const int nall = atom->nlocal + atom->nghost;
    for (int i = 0; i < nall; i++) changedflag[i] = 0.0;
  }
  run_subcycles(nsub, window / nsub, maxkall);
  }

  // the events change topology only, so the window-start lists and the
  // positions the diagnostic reads are the same after the solver as before
  residence_end(window);

  // synchronize outcome across ranks

  int nglobal_events = 0;
  MPI_Allreduce(&n_executed_window, &nglobal_events, 1, MPI_INT, MPI_SUM, world);
  if (nglobal_events == 0) {
    // a window with no event still carries exposure: it is the interval in
    // which nothing happened, and leaving it out would bias every rate
    // estimated from these logs
    write_rxlog();
    return;
  }

  // net change in global bond count (events counted once, by the owner of
  // the smallest participating ID)

  bigint delta[2] = {0, 0};
  for (auto &ev : events) {
    if (ev.channel == CHAN_ON) delta[0]++;
    else if (ev.channel == CHAN_OFF) delta[1]++;
  }
  bigint deltaall[2];
  MPI_Allreduce(delta, deltaall, 2, MPI_LMP_BIGINT, MPI_SUM, world);
  atom->nbonds += deltaall[0] - deltaall[1];

  next_reneighbor = update->ntimestep;

  update_topology_special();
  // the stored angle, dihedral and improper terms follow the new graph
  if (term_on) term_store();
  write_elog();
  write_rxlog();
}

/* ----------------------------------------------------------------------
   per-atom lists of managed-bond partners, complete on every rank for
   owned + ghost atoms:  local scan of stored bonds, reverse comm to merge
   ghost knowledge into owners, forward comm to broadcast owner lists
------------------------------------------------------------------------- */

void FixBondKinetic::build_partner_lists()
{
  const int nlocal = atom->nlocal;
  const int nall = nlocal + atom->nghost;
  const int bpa = MAX(1, atom->bond_per_atom);

  if (atom->nmax > nmax_atoms || bpa != bpa_alloc) {
    memory->destroy(npartner);
    memory->destroy(partner_tag);
    memory->destroy(partner_btype);
    memory->destroy(live_np);
    memory->destroy(live_tag);
    memory->destroy(live_bt);
    memory->destroy(ratesum);
    memory->destroy(wtau);
    memory->destroy(wid);
    memory->destroy(changedflag);
    nmax_atoms = MAX(nmax_atoms, atom->nmax);
    bpa_alloc = bpa;
    memory->create(npartner, nmax_atoms, "bond/kinetic:npartner");
    memory->create(partner_tag, nmax_atoms, bpa, "bond/kinetic:partner_tag");
    memory->create(partner_btype, nmax_atoms, bpa, "bond/kinetic:partner_btype");
    memory->create(live_np, nmax_atoms, "bond/kinetic:live_np");
    memory->create(live_tag, nmax_atoms, bpa, "bond/kinetic:live_tag");
    memory->create(live_bt, nmax_atoms, bpa, "bond/kinetic:live_bt");
    memory->create(ratesum, nmax_atoms, "bond/kinetic:ratesum");
    memory->create(wtau, nmax_atoms, "bond/kinetic:wtau");
    memory->create(wid, nmax_atoms, 5, "bond/kinetic:wid");
    memory->create(changedflag, nmax_atoms, "bond/kinetic:changedflag");
  }

  for (int i = 0; i < nall; i++) npartner[i] = 0;

  tagint *tag = atom->tag;
  int *num_bond = atom->num_bond;
  int **bond_type = atom->bond_type;
  tagint **bond_atom = atom->bond_atom;

  auto addpartner = [&](int idx, tagint ptag, int btype) {
    for (int m = 0; m < npartner[idx]; m++)
      if (partner_tag[idx][m] == ptag) return;
    if (npartner[idx] == bpa_alloc)
      error->one(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic partner list overflow: atom {} takes part in more than "
                 "{} bonds (every bond counts, managed or not, whichever atom stores it), "
                 "the bonds per atom this run allocates.  Raise extra/bond/per/atom in "
                 "read_data or create_box",
                 atom->tag[idx], bpa);
    partner_tag[idx][npartner[idx]] = ptag;
    partner_btype[idx][npartner[idx]] = btype;
    npartner[idx]++;
  };

  // track ALL bonds, managed or not: the non-managed entries make the
  // 1-2-exclusion of the candidate scan tag-based and rank-invariant

  for (int i = 0; i < nlocal; i++) {
    for (int m = 0; m < num_bond[i]; m++) {
      const int bt = bond_type[i][m];
      if (bt <= 0 || bt > atom->nbondtypes) continue;
      const tagint ptag = bond_atom[i][m];
      addpartner(i, ptag, bt);
      const int j = atom->map(ptag);
      if (j < 0)
        error->one(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic needs ghost atoms from further away");
      addpartner(j, tag[i], bt);
    }
  }

  // merge ghost-side knowledge into owners, then broadcast owner lists

  commflag = 1;
  comm->reverse_comm(this);
  commflag = 1;
  comm->forward_comm(this);
}

/* ----------------------------------------------------------------------
   all 1-2 and 1-3 special partners of owned atoms must be present locally
   (the loop runs to nspecial[i][1], which counts both), or the influence
   scan and special rebuild would silently miss topology updates
------------------------------------------------------------------------- */

void FixBondKinetic::check_ghosts()
{
  int **nspecial = atom->nspecial;
  tagint **special = atom->special;
  const int nlocal = atom->nlocal;

  int flag = 0;
  tagint bad_atom = 0, bad_entry = 0;
  for (int i = 0; i < nlocal; i++) {
    const int n = nspecial[i][1];
    for (int j = 0; j < n; j++)
      if (atom->map(special[i][j]) < 0) {
        flag = 1;
        bad_atom = atom->tag[i];
        bad_entry = special[i][j];
      }
  }

  int flagall;
  MPI_Allreduce(&flag, &flagall, 1, MPI_INT, MPI_SUM, world);
  if (flagall) {
    // report an actual offender: without this reduction error->all would
    // print rank 0's (possibly untouched) local values
    tagint bad[2] = {bad_atom, bad_entry}, badall[2];
    MPI_Allreduce(bad, badall, 2, MPI_LMP_TAGINT, MPI_MAX, world);
    error->all(FLERR, Error::NOLASTLINE,
               "Fix bond/kinetic needs ghost atoms from further away (e.g. special "
               "neighbor {} of atom {} is not present locally; step {}, natoms {}, "
               "{} rank(s) affected). A frequent cause is a 1-3 span through a "
               "multivalent hub: two bonds of maximum thermal extension b_max place "
               "1-3 partners up to 2 b_max apart, and the communication cutoff must "
               "cover that distance",
               badall[1], badall[0], update->ntimestep, atom->natoms, flagall);
  }
  lastcheck = update->ntimestep;
}

/* ----------------------------------------------------------------------
   the positions, the box and the subdomain at the last neighbor build,
   and the ghost region of every rank then, against which reach_covered()
   tests the atoms at a window start
------------------------------------------------------------------------- */

void FixBondKinetic::post_neighbor()
{
  const int nlocal = atom->nlocal;
  double **x = atom->x;
  hold_x.resize(3 * (size_t) nlocal);
  for (int i = 0; i < nlocal; i++)
    for (int d = 0; d < 3; d++) hold_x[3 * (size_t) i + d] = x[i][d];
  const double *lo = domain->triclinic ? domain->boxlo_bound : domain->boxlo;
  const double *hi = domain->triclinic ? domain->boxhi_bound : domain->boxhi;
  double reg[6];
  for (int d = 0; d < 3; d++) {
    hold_lo[d] = lo[d];
    hold_hi[d] = hi[d];
    hold_sublo[d] = domain->sublo[d];
    hold_subhi[d] = domain->subhi[d];
    reg[d] = domain->sublo[d] - comm->cutghost[d];
    reg[3 + d] = domain->subhi[d] + comm->cutghost[d];
  }
  if (need_cut > 0.0) {
    ghost_reg.resize(6 * (size_t) comm->nprocs);
    MPI_Allgather(reg, 6, MPI_DOUBLE, ghost_reg.data(), 6, MPI_DOUBLE, world);
  }
}

void FixBondKinetic::setup_post_neighbor()
{
  post_neighbor();
}

/* ----------------------------------------------------------------------
   is every atom inside the reach of an owned atom present?  pos
   holds the owned positions to test (now, or predicted), pad a margin per
   atom (nullptr for none) and boxpad one for the box.  The ghost atoms of a
   rank are the images that lay in its ghost region, its subdomain widened
   by the ghost cutoff, at the last neighbor build.  So an atom is missing
   where an image of it lay outside a rank's ghost region then and lies now
   within the reach of an atom that rank owns.  On an orthogonal box with
   brick communication that is tested exactly: every owned atom, every image
   of it (26 shifts in a fully periodic box) and every rank, against the
   bounding box of that rank's owned atoms now.  Elsewhere, and where a box
   is too short for the images of one shift to be the only ones that matter,
   the bound by the largest move and the largest out_a is used:
   an owned atom then lay inside its subdomain and lies now at most out_a
   outside, so an image within the reach of it lay at most the reach plus
   out_a plus its own move from the subdomain then.  The box moves count the
   way Neighbor::check_distance() takes them.  A list requested at the reach
   holds a pair if its two atoms together moved no more than the slack of
   the list.  Every rank returns the same answer
------------------------------------------------------------------------- */

bool FixBondKinetic::reach_covered(const double *pos, const double *pad, double boxpad,
                                   double *why)
{
  const int nlocal = atom->nlocal;
  const int nprocs = comm->nprocs;
  const double commcut = comm->get_comm_cutoff();
  const double tol = 1.0e-9 * MAX(1.0, commcut);
  const double *lo = domain->triclinic ? domain->boxlo_bound : domain->boxlo;
  const double *hi = domain->triclinic ? domain->boxhi_bound : domain->boxhi;

  // the largest move, the largest out_a and the largest pad, and this rank's
  // extent of owned atoms
  double mv[3] = {0.0, 0.0, 0.0}, mvall[3];
  double ext[6] = {BIG, BIG, BIG, -BIG, -BIG, -BIG};
  for (int i = 0; i < nlocal; i++) {
    double m2 = 0.0, o2 = 0.0;
    const double *pp = pos + 3 * (size_t) i;
    for (int d = 0; d < 3; d++) {
      const double dx = pp[d] - hold_x[3 * (size_t) i + d];
      m2 += dx * dx;
      const double o = MAX(0.0, MAX(hold_sublo[d] - pp[d], pp[d] - hold_subhi[d]));
      o2 += o * o;
      ext[d] = MIN(ext[d], pp[d]);
      ext[3 + d] = MAX(ext[3 + d], pp[d]);
    }
    const double e = pad ? pad[i] : 0.0;
    mv[0] = MAX(mv[0], sqrt(m2) + e);
    mv[1] = MAX(mv[1], (domain->triclinic ? sqrt(m2) : sqrt(o2)) + e);
    mv[2] = MAX(mv[2], e);
  }
  MPI_Allreduce(mv, mvall, 3, MPI_DOUBLE, MPI_MAX, world);
  double l2 = 0.0, h2 = 0.0;
  for (int d = 0; d < 3; d++) {
    l2 += (lo[d] - hold_lo[d]) * (lo[d] - hold_lo[d]);
    h2 += (hi[d] - hold_hi[d]) * (hi[d] - hold_hi[d]);
  }
  const double dbox = sqrt(l2) + sqrt(h2) + boxpad;
  if (why) {
    why[0] = mvall[0];
    why[1] = mvall[1];
    why[2] = dbox;
  }

  bool ok = true;
  if (list_cut > 0.0) ok = prox_reach + 2.0 * mvall[0] + dbox <= list_eff() + tol;
  // the bound is sufficient: where it holds, as in nearly every window, the
  // exact test is not needed
  const bool bound = need_cut + mvall[1] + mvall[0] + dbox <= commcut + tol;
  if (!ok || bound) return ok;

  // can the exact test be used?  The images of one shift are the only ones
  // that can come within the reach when every periodic length exceeds the
  // ghost cutoff (LAMMPS then makes no image of a second shift) and the
  // reach plus twice the largest out_a plus the pad
  bool exact = !domain->triclinic && comm->style == Comm::BRICK &&
      ghost_reg.size() == 6 * (size_t) nprocs;
  double Lthen[3], Lnow[3];
  for (int d = 0; d < 3; d++) {
    Lthen[d] = hold_hi[d] - hold_lo[d];
    Lnow[d] = hi[d] - lo[d];
    if (domain->periodicity[d] &&
        (comm->cutghost[d] >= Lthen[d] || need_cut + 2.0 * mvall[1] + mvall[2] + dbox >= Lnow[d]))
      exact = false;
  }
  if (!exact) return false;

  // the exact test
  std::vector<double> eall(6 * (size_t) nprocs);
  {
    double e6[6];
    for (int d = 0; d < 6; d++) e6[d] = ext[d];
    MPI_Allgather(e6, 6, MPI_DOUBLE, eall.data(), 6, MPI_DOUBLE, world);
  }
  int fail = 0;
  const int me = comm->me;
  int smax[3];
  for (int d = 0; d < 3; d++) smax[d] = domain->periodicity[d] ? 1 : 0;
  for (int i = 0; i < nlocal && !fail; i++) {
    const double *pp = pos + 3 * (size_t) i;
    const double *hh = hold_x.data() + 3 * (size_t) i;
    const double lim = need_cut + (pad ? pad[i] : 0.0) + mvall[2] + dbox;
    const double lim2 = lim * lim;
    for (int r = 0; r < nprocs && !fail; r++) {
      const double *g = ghost_reg.data() + 6 * (size_t) r;
      const double *e = eall.data() + 6 * (size_t) r;
      if (e[0] > e[3]) continue;    // a rank that owns no atom
      // per dimension and shift, how far the image lies from the atoms that
      // rank owns: a shift is tested only if every dimension is within reach
      double gap[3][3];
      for (int d = 0; d < 3; d++)
        for (int k = -1; k <= 1; k++) {
          const double nw = pp[d] + k * Lnow[d];
          gap[d][k + 1] = MAX(0.0, MAX(e[d] - nw, nw - e[3 + d]));
        }
      for (int sx = -smax[0]; sx <= smax[0] && !fail; sx++) {
        if (gap[0][sx + 1] > lim) continue;
        for (int sy = -smax[1]; sy <= smax[1] && !fail; sy++) {
          if (gap[1][sy + 1] > lim) continue;
          for (int sz = -smax[2]; sz <= smax[2] && !fail; sz++) {
            if (gap[2][sz + 1] > lim) continue;
            if (r == me && sx == 0 && sy == 0 && sz == 0) continue;
            const int sh[3] = {sx, sy, sz};
            bool absent = false;
            for (int d = 0; d < 3; d++) {
              const double th = hh[d] + sh[d] * Lthen[d];
              if (th < g[d] || th > g[3 + d]) absent = true;
            }
            if (!absent) continue;
            const double d2 = gap[0][sx + 1] * gap[0][sx + 1] + gap[1][sy + 1] * gap[1][sy + 1] +
                gap[2][sz + 1] * gap[2][sz + 1];
            if (d2 <= lim2) fail = 1;
          }
        }
      }
    }
  }
  int failall = 0;
  MPI_Allreduce(&fail, &failall, 1, MPI_INT, MPI_MAX, world);
  return ok && !failall;
}

/* ----------------------------------------------------------------------
   at every window start: stop the run if an atom inside the reach of an
   owned atom may be missing.  setup() asks the ghost cutoff for
   the reach plus the skin, which covers every move check yes allows
   between builds except in the step whose move crosses half the skin, at
   whose end the build comes after this point of the step; reach_ahead()
   requests the build one step early there.  Under neigh_modify check no, or
   every N without check, the schedule is the user's, and this stops the run
------------------------------------------------------------------------- */

void FixBondKinetic::check_reach()
{
  if (need_cut <= 0.0) return;
  const int nlocal = atom->nlocal;
  if (hold_x.size() < 3 * (size_t) nlocal) return;
  double **x = atom->x;
  std::vector<double> pos(3 * (size_t) nlocal);
  for (int i = 0; i < nlocal; i++)
    for (int d = 0; d < 3; d++) pos[3 * (size_t) i + d] = x[i][d];
  double why[3];
  if (reach_covered(pos.data(), nullptr, 0.0, why)) return;
  const double commcut = comm->get_comm_cutoff();
  error->all(FLERR, Error::NOLASTLINE,
             "Fix bond/kinetic: at step {} an atom has moved {:.6g} since the last neighbor "
             "build, an owned atom lies {:.6g} outside its subdomain of then and the box moved "
             "{:.6g}, so an atom within the reach {:.6g} of an owned atom is no longer certain "
             "to be present with the communication cutoff {:.6g}.  Rebuild more often "
             "(neigh_modify every 1 delay 0 check yes), or use comm_modify cutoff {:.6g}",
             update->ntimestep, why[0], why[1], why[2], need_cut, commcut,
             tc_advice(need_cut + neighbor->skin + why[0] + why[1] + why[2]));
}

// the cutoff a list requested at the reach holds every pair within: LAMMPS
// takes a custom cutoff (plus the skin) only above its smallest per-type
// neighbor cutoff, and builds the list with the per-type cutoffs otherwise
// (Neighbor::morph_unique()), so the list holds at least the larger of the two
double FixBondKinetic::list_eff() const
{
  double m = BIG;
  for (int i = 1; i <= atom->ntypes; i++)
    for (int j = 1; j <= atom->ntypes; j++) m = MIN(m, neighbor->cutneighsq[i][j]);
  return MAX(list_cut + neighbor->skin, sqrt(m));
}

/* ----------------------------------------------------------------------
   the step before a window, in post_integrate and so before
   LAMMPS decides whether to build in this step: the positions at the
   window are predicted from the velocity Verlet update with the last
   forces, each with a margin for the change of the forces, and if
   reach_covered() could fail on them the build is requested in this step.
   The schedule changes only where the window would have failed or come
   within that margin.  Only under check yes.  The margin is a heuristic:
   it bounds nothing about the coming forces (a thermostat's random force
   or rescaling, a stiff collision), and check_reach() at the window backs
   it, so a run where it falls short stops rather than missing an atom
------------------------------------------------------------------------- */

void FixBondKinetic::reach_ahead()
{
  if (need_cut <= 0.0 || !neighbor->dist_check) return;
  if (next_reneighbor == update->ntimestep) return;    // a build comes in this step
  const int nlocal = atom->nlocal;
  if (hold_x.size() < 3 * (size_t) nlocal) return;
  double **x = atom->x;
  // under every 1 delay 0 check yes LAMMPS builds in this step if a move
  // has passed half the skin, as Neighbor::check_distance() decides, and
  // then the window is one step from that build: nothing to request
  if (neighbor->every == 1 && neighbor->delay == 0) {
    double m2 = 0.0, mall = 0.0;
    for (int i = 0; i < nlocal; i++) {
      double r2 = 0.0;
      for (int d = 0; d < 3; d++) {
        const double dx = x[i][d] - hold_x[3 * (size_t) i + d];
        r2 += dx * dx;
      }
      m2 = MAX(m2, r2);
    }
    MPI_Allreduce(&m2, &mall, 1, MPI_DOUBLE, MPI_MAX, world);
    if (mall > 0.25 * neighbor->skin * neighbor->skin) return;
  }
  double **v = atom->v;
  double **f = atom->f;
  const double *rmass = atom->rmass;
  const double *mass = atom->mass;
  const int *type = atom->type;
  const double dt = update->dt;
  std::vector<double> pos(3 * (size_t) nlocal), pad(nlocal);
  for (int i = 0; i < nlocal; i++) {
    // force to acceleration, in the units of the run
    const double im = force->ftm2v / (rmass ? rmass[i] : mass[type[i]]);
    double fn = 0.0, vn = 0.0;
    for (int d = 0; d < 3; d++) {
      pos[3 * (size_t) i + d] = x[i][d] + dt * v[i][d] + dt * dt * f[i][d] * im;
      fn += f[i][d] * f[i][d];
      vn += v[i][d] * v[i][d];
    }
    // the forces of the coming step are not known yet: twice the step the
    // last ones make, and a quarter of the velocity step, on top
    pad[i] = 2.0 * dt * dt * sqrt(fn) * im + 0.25 * dt * sqrt(vn);
  }
  // the box moves on at most as far as it moved since the build
  const double *lo = domain->triclinic ? domain->boxlo_bound : domain->boxlo;
  const double *hi = domain->triclinic ? domain->boxhi_bound : domain->boxhi;
  double l2 = 0.0, h2 = 0.0;
  for (int d = 0; d < 3; d++) {
    l2 += (lo[d] - hold_lo[d]) * (lo[d] - hold_lo[d]);
    h2 += (hi[d] - hold_hi[d]) * (hi[d] - hold_hi[d]);
  }
  if (!reach_covered(pos.data(), pad.data(), sqrt(l2) + sqrt(h2), nullptr)) {
    next_reneighbor = update->ntimestep;
    n_early++;
  }
}

/* ----------------------------------------------------------------------
   build the candidate table for this window (geometry frozen at the
   window start).  A candidate is a PAIR: it acts as an on-event while the
   pair is unbonded and as an off-event while it is bonded, so bonds may
   break and re-form across subcycles without grid artifacts.
------------------------------------------------------------------------- */

void FixBondKinetic::enumerate_candidates()
{
  // live counts: every per-atom bound term below must stay monotone
  // and subadditive in the rates slot_rate() returns, a sum or a maximum
  // of rates times factors that do not depend on them.  post_integrate()
  // relies on that to cut subwindows from a masked second pass
  const int nlocal = atom->nlocal;
  const int nall = nlocal + atom->nghost;

  cands.clear();
  cands_zero.clear();
  zero_keys.clear();
  xcands.clear();
  res_pairs.clear();
  res_bonds.clear();
  bonded_now.clear();
  cand_of_pair.clear();

  double **x = atom->x;
  tagint *tag = atom->tag;
  int *type = atom->type;
  int *mask = atom->mask;

  for (int i = 0; i < nall; i++) ratesum[i] = 0.0;
  // the count part of the bound, in the same pass (see post_integrate)
  const bool two = bound_two;
  if (two) ratesum_c.assign(nall, 0.0);
  // each candidate's bound under the mask, as the masked pass admits it
  std::vector<double> cands_kc;
  // a rate evaluated under the mask, as the masked pass reads it
  auto masked = [&](auto &&f) {
    bound_mask = true;
    const double k = f();
    bound_mask = false;
    return k;
  };

  // canonical representation of a pair, always in (tagmin, tagmax) order:
  // map-resolved indices (owned copy when the atom is owned) serve as
  // conflict slots and mutation targets; the closest image of the second
  // atom provides the geometry.  Ghost images of the same atoms would
  // otherwise create duplicate candidates with inconsistent winner slots.

  auto canonical = [&](tagint ta, tagint tb, int &ci, int &cjgeom, int &cjslot,
                       double &rsq) -> bool {
    if (ta > tb) std::swap(ta, tb);
    ci = atom->map(ta);
    cjslot = atom->map(tb);
    if (ci < 0 || cjslot < 0) return false;
    // the slots stay the map images (every per-atom array the solvers read
    // is complete on each image); the geometry is read around an owned
    // member of the pair (around the map image of a ghost with several
    // images, a pair could get a wrong distance on the rank that owns only
    // its larger tag)
    int gi;
    rsq = pair_rsq(ta, tb, &gi, &cjgeom);
    return true;
  };

  // admission: does any on row match this type pair with rsq in its shell?
  // (coordination/state requirements are checked live, per subcycle)

  // With newtype the support must hold every pair that can become eligible
  // inside the window, so the types are those the two beads can REACH, not
  // only the ones they have (the window must stay closed under type
  // changes as it is under exchange).  Without the keyword canreach() is
  // equality.  The rule actually applied is still resolved per subwindow
  // from the live types.
  // ...and with orient the cones of the two ends, ca at the end of
  // type ti, except under newtype, where theta follows the live type
  auto on_admit = [&](int ti, int tj, double rsq, double ca, double cb, int &bt) -> bool {
    for (auto &ch : channels) {
      if (ch.ctype != CHAN_ON) continue;
      if (!((canreach(ti, ch.itype) && canreach(tj, ch.jtype)) ||
            (canreach(tj, ch.itype) && canreach(ti, ch.jtype))))
        continue;
      if (!in_shell(ch, rsq, ti, tj, ca, cb, !tc_on)) continue;
      bt = ch.btype;
      return true;
    }
    return false;
  };

  std::vector<char> pairbt(atom->nbondtypes + 1, 0);    // scratch of add_candidate
  // bond types an exch or swap2 rule could give this pair inside the window,
  // set only while the product pairs of the exchange closure are added below
  std::vector<char> prodbt;
  // the bond types a pair can carry inside the window, into the scratch
  // pairbt.  with_prod adds the exch and swap2 product types of prodbt
  auto fill_pairbt = [&](int ti, int tj, double rsq, double ca, double cb, int bond_bt,
                         bool with_prod) {
    // the bond types this pair can carry inside the window: the one it has
    // or was admitted for, and every bond type an on rule for the pair's
    // types makes (with newtype, the types it can reach), since the pair
    // may break and re-form as another type in the same window.  With the
    // type of a bonded pair alone, a pair bonded as a type with no on rule,
    // broken and re-formed, would form again at an on rate and break again
    // at an off rate (with its Bell factor) the bound does not cover.  For
    // an unbonded pair it is bond_bt alone, because on rules for one type
    // pair must share their bond type (init)
    std::fill(pairbt.begin(), pairbt.end(), 0);
    pairbt[bond_bt] = 1;
    if (with_prod)
      for (int b = 1; b < (int) prodbt.size(); b++)
        if (prodbt[b]) pairbt[b] = 1;
    for (auto &ch : channels)
      if (ch.ctype == CHAN_ON &&
          ((canreach(ti, ch.itype) && canreach(tj, ch.jtype)) ||
           (canreach(tj, ch.itype) && canreach(ti, ch.jtype))) &&
          in_shell(ch, rsq, ti, tj, ca, cb, !tc_on))
        pairbt[ch.btype] = 1;
  };

  // per-site rules: the largest rate a site's own attempts reach, per
  // (slot, rule), added to the site's bound once the pairs are done.  A
  // site fires its candidates at k_s sum_c w_c F_c <= k_s max F, however
  // many it has
  const int nrule_s = (int) channels.size();
  if (site_pairs) site_bnd.assign((size_t) nall * nrule_s, 0.0);
  auto site_flush = [&]() {
    if (!site_pairs) return;
    for (int a = 0; a < nall; a++)
      for (int q = 0; q < nrule_s; q++) ratesum[a] += site_bnd[(size_t) a * nrule_s + q];
    site_bnd.clear();
  };

  // upper bound on a candidate's rate over every row it could match, for
  // the bond types in pairbt (see add_candidate).  kb_i and kb_j are its
  // share of the bound of each end, which differ only under a per-site
  // rule: there the candidate adds to an end the rate of the OTHER
  // end as a site (w <= 1), and the end's own attempts are its site part
  auto pair_bound = [&](const Cand &cd, double rsq, bool &any_row, double &kb_i,
                        double &kb_j) -> double {
    const double Tc = cand_temp(cd.i, cd.jslot);
    const int ti = type[cd.i];
    const int tj = type[cd.j];
    double kmax = 0.0;
    kb_i = kb_j = 0.0;
    // a per-site row q at frozen factor f: the partner part for the end
    // that is not the site, and the site part of the site end
    auto site_row = [&](const Channel &ch, int q, double f, bool i_site, bool j_site,
                        double &ki, double &kj) {
      const double kri = slot_rate(ch, q, -1, cand_temp(cd.i, cd.i), 0.0, nullptr) * f;
      const double krj = slot_rate(ch, q, -1, cand_temp(cd.jslot, cd.jslot), 0.0, nullptr) * f;
      if (j_site) {
        ki = MAX(ki, krj);
        double &b = site_bnd[(size_t) cd.jslot * nrule_s + q];
        b = MAX(b, krj);
      }
      if (i_site) {
        kj = MAX(kj, kri);
        double &b = site_bnd[(size_t) cd.i * nrule_s + q];
        b = MAX(b, kri);
      }
    };
    // can end 0 (tagmin) or end 1 (tagmax) be the site of on row ch?
    auto on_site_end = [&](const Channel &ch, int end) -> bool {
      if (ch.site == SITE_BOTH || ch.itype == ch.jtype) return true;
      const int ta = end ? tj : ti, tb = end ? ti : tj;
      if (ch.site == SITE_I) return canreach(ta, ch.itype) && canreach(tb, ch.jtype);
      return canreach(ta, ch.jtype) && canreach(tb, ch.itype);
    };
    auto carries = [&](int bt) { return pairbt[bt] != 0; };
    // catalyst and coop: every row's term times the largest multiplier
    // the window can reach over the pair's S.  A rank that owns an end
    // decides this pair's share of the bound, so its counts must be complete
    const bool pdec = cd.i < nlocal || cd.jslot < nlocal;
    auto Fb = [&](const Channel &ch) -> double {
      // a rank that owns neither end does not decide this share of any
      // owned atom's bound, so it is not counted there
      if (!pdec || !ch.mod_active()) return 1.0;
      const tagint t2[2] = {cd.tagmin, cd.tagmax};
      return mod_F(ch, 2, t2, 2, t2, true, true);
    };
    // cos_i and cos_j: a rate that reads them, at this pair's
    // frozen cosines in the order the solvers resolve.  Under newtype a type
    // change can swap which end is i inside the window, so the bound then
    // takes the larger of the two orders
    auto krate = [&](const Channel &ch, auto f) -> double {
      if (!any_cos || !rule_cos[&ch - &channels[0]]) return f(COS_UNSET, COS_UNSET);
      if (tc_on) return MAX(f(cd.cos_lo, cd.cos_hi), f(cd.cos_hi, cd.cos_lo));
      double a, b;
      cos_ij(ch, -1, ti, tj, cd.cos_lo, cd.cos_hi, cd.tagmin, cd.tagmax, a, b);
      return f(a, b);
    };
    for (auto &ch : channels) {
      if (ch.ctype == CHAN_ON) {
        if (!carries(ch.btype)) continue;
        if (!((canreach(ti, ch.itype) && canreach(tj, ch.jtype)) ||
              (canreach(tj, ch.itype) && canreach(ti, ch.jtype))))
          continue;
        if (!in_shell(ch, rsq, ti, tj, cd.cos_lo, cd.cos_hi, !tc_on)) continue;
        any_row = true;
        if (ch.site != SITE_NONE) {
          site_row(ch, (int) (&ch - &channels[0]), Fb(ch), on_site_end(ch, 0),
                   on_site_end(ch, 1), kb_i, kb_j);
          continue;
        }
        kmax = MAX(kmax, krate(ch, [&](double a, double b) {
                     return slot_rate(ch, (int) (&ch - &channels[0]), -1, Tc, 0.0, nullptr,
                                      rsq, a, b);
                   }) * Fb(ch));
      } else if (ch.ctype == CHAN_OFF && carries(ch.btype)) {
        if ((mode == MODE_GATE || mode == MODE_EQUIL) &&
            !in_shell(ch, rsq, ti, tj, cd.cos_lo, cd.cos_hi, !tc_on))
          continue;
        any_row = true;
        if (ch.site != SITE_NONE) {
          // off site atom: each end of the bond is a site
          site_row(ch, (int) (&ch - &channels[0]), Fb(ch), true, true, kb_i, kb_j);
          continue;
        }
        // the bound is the largest RULE TOTAL, not the largest child rate:
        // competing pathways of one rule fire from a single clock at their
        // sum.  The max over rules is right because first-match selection
        // makes exactly one rule active at a time, and coord/state are
        // deliberately ignored here so the bound also covers rules that
        // only become applicable after a coordination change or after a
        // bond forms or exchanges inside this same window.
        // ...and its Bell factor at the frozen tension of THIS bond type
        kmax = MAX(kmax, krate(ch, [&](double a, double b) {
                     return rule_total(ch, Tc, frozen_tension(cd, ch.btype), -1.0, nullptr,
                                       rsq, a, b);
                   }) * Fb(ch));
      }
    }
    // conversion: a live bond of this type may convert, and once converted
    // it carries the off and conversion exits of its new type inside the
    // same window.  Bound over every type reachable through conv rules,
    // the source type included.  (Equilibrium mode runs the SSA solver and
    // never reads this bound; direct mode gates no off rule, so no shell
    // test is needed here.)
    if (any_conv_chan) {
      std::vector<char> reach(atom->nbondtypes + 1, 0);
      // from every bond type the pair can carry, not only the one it has
      for (int b = 1; b <= atom->nbondtypes; b++)
        if (pairbt[b]) reach[b] = 1;
      bool grew = true;
      while (grew) {
        grew = false;
        for (auto &cv : channels)
          if (cv.ctype == CHAN_CONV && reach[cv.btype] && !reach[cv.bt_to]) {
            reach[cv.bt_to] = 1;
            grew = true;
          }
      }
      for (int bt = 1; bt <= atom->nbondtypes; bt++) {
        if (!reach[bt]) continue;
        double offmax = 0.0, conv = 0.0;
        double offi = 0.0, offj = 0.0;    // per-site off rows, per end
        for (int q = 0; q < (int) channels.size(); q++) {
          const Channel &ch = channels[q];
          if (ch.ctype == CHAN_OFF && ch.btype == bt) {
            any_row = true;
            if (ch.site != SITE_NONE) site_row(ch, q, Fb(ch), true, true, offi, offj);
            else
              offmax = MAX(offmax, krate(ch, [&](double a, double b) {
                             return rule_total(ch, Tc, cd.tension, -1.0, nullptr, rsq, a, b);
                           }) * Fb(ch));
          } else if (ch.ctype == CHAN_CONV && ch.btype == bt) {
            any_row = true;
            conv += krate(ch, [&](double a, double b) {
                      return slot_rate(ch, q, -1, Tc, 0.0, nullptr, rsq, a, b);
                    }) * Fb(ch);
          }
        }
        kmax = MAX(kmax, offmax + conv);
        if (site_pairs) {
          kb_i = MAX(kb_i, MAX(offmax, offi) + conv);
          kb_j = MAX(kb_j, MAX(offmax, offj) + conv);
        }
      }
    }
    // one row of either kind applies at a time, so each end takes the
    // larger of the per-candidate bound and its per-site share
    kb_i = MAX(kb_i, kmax);
    kb_j = MAX(kb_j, kmax);
    return MAX(kb_i, kb_j);
  };

  // a candidate pair's fields, and for Bell its frozen-geometry tension
  auto make_cand = [&](int i, int jgeom, int jslot, double rsq, int bond_bt) {
    Cand cd;
    cd.i = i;
    cd.j = jgeom;
    cd.jslot = jslot;
    cd.tagmin = MIN(tag[i], tag[jgeom]);
    cd.tagmax = MAX(tag[i], tag[jgeom]);
    cd.rsq = rsq;
    cd.bond_bt = bond_bt;
    cd.tension = 0.0;
    // the cosines at the two ends, frozen for the window
    if (cos_need()) pair_cos(cd.tagmin, cd.tagmax, cd.cos_lo, cd.cos_hi);
    // Bell factors need the frozen-geometry bond tension (a child pathway
    // can carry one even when its parent row does not)
    bool bell = false;
    for (auto &ch : channels) {
      if (ch.ctype != CHAN_OFF || ch.btype != bond_bt) continue;
      if (ch.bellx != 0.0) bell = true;
      for (const auto &p : ch.paths)
        if (p.bellx != 0.0) bell = true;
    }
    if (bell) bond_energy(bond_bt, cd.i, cd.j, rsq, cd.tension);
    return cd;
  };

  auto add_candidate = [&](int i, int jgeom, int jslot, double rsq, int bond_bt) {
    const PairKey key = pairkey(MIN(tag[i], tag[jgeom]), MAX(tag[i], tag[jgeom]));
    if (cand_of_pair.count(key)) return;    // pair already enumerated
    Cand cd = make_cand(i, jgeom, jslot, rsq, bond_bt);

    // upper bound on this candidate's rate over all rows it could match
    // (any coordination/state), used only for the subcycle count.  The Bell
    // factor is evaluated at the frozen window-start tension for every
    // candidate that could carry a Bell-active bond, bonded now or not: a
    // bond formed mid-window breaks with exactly that amplified rate
    // (pass 1 uses the same frozen tension), so the subwindow must resolve
    // it.  A gate that admits formation far from the bond minimum therefore
    // demands many subwindows; the subcycle guard reports that as an error
    // instead of silently under-resolving the re-break.

    bool any_row = false;    // does ANY row apply, whatever its linear rate?
    fill_pairbt(type[cd.i], type[cd.j], rsq, cd.cos_lo, cd.cos_hi, bond_bt, true);
    double kb_i, kb_j;
    const double kmax = pair_bound(cd, rsq, any_row, kb_i, kb_j);
    if (any_row) need_temp(cd.i, cd.jslot);
    double kc = 0.0;
    if (two) {
      bool unused = false;
      double ci, cj;
      kc = masked([&] { return pair_bound(cd, rsq, unused, ci, cj); });
    }

    // Admission must not depend on the LINEAR value of the bound.  A rate
    // like A = 1e300 with Ea = 800 underflows to zero here while its
    // accepted rate, formed in log space by the SSA solver, is a perfectly
    // ordinary 2.17.  Dropping the pair on kmax <= 0 would delete that
    // reaction silently.  Admit on whether any row APPLIES; the subcycle
    // solver needs a positive bound, so it tests kmax <= 0.
    if (solver == SOLVER_SSA) {
      if (!any_row) return;
    } else {
      if (!std::isfinite(kmax))
        error->one(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic: the subcycle rate bound for atoms {} {} is not "
                   "finite in linear arithmetic.  {}",
                   cd.tagmin, cd.tagmax, overflow_advice(any_new_source));
      if (kmax <= 0.0) {    // no row can ever fire for this pair
        // live counts: it is still a candidate of the row that applies,
        // as under ssa and in the residence diagnostic, so the count reads it
        if (any_count && any_row && !bound_mask && zero_keys.insert(key).second)
          cands_zero.push_back(cd);
        return;
      }
    }

    cand_of_pair[key] = (int) cands.size();
    ratesum[cd.i] += kb_i;
    ratesum[cd.jslot] += kb_j;
    // the masked pass admits the pair only where kc > 0, and a zero adds
    // nothing, so the count part gains kc in either case (the one pass runs
    // without per-site rules only, where both shares are the bound)
    if (two) {
      ratesum_c[cd.i] += kc;
      ratesum_c[cd.jslot] += kc;
    }
    cands.push_back(cd);
    cands_kc.push_back(kc);
  };

  // existing managed bonds: off candidates + dormant on candidates

  const int nlocal_atoms = atom->nlocal;
  for (int iat = 0; iat < nall; iat++) {
    for (int m = 0; m < npartner[iat]; m++) {
      const tagint ptag = partner_tag[iat][m];
      if (ptag < tag[iat]) continue;    // enumerate each pair once
      const int bt = partner_btype[iat][m];
      bonded_now[pairkey(tag[iat], ptag)] = bt;

      int i, j, jslot;
      double rsq;
      if (!canonical(tag[iat], ptag, i, j, jslot, rsq)) {
        // a ghost atom at the edge of the ghost shell may have partners
        // outside this rank's view; those candidates belong to other ranks
        if (iat < nlocal_atoms)
          error->one(FLERR, Error::NOLASTLINE,
                     "Fix bond/kinetic needs ghost atoms from further away");
        continue;
      }

      if (!(mask[i] & groupbit) || !(mask[j] & groupbit)) continue;
      if (!managed_btype[bt]) continue;    // non-managed bonds only mark the pair

      // the residence diagnostic's off and conv lists: each bond once, from
      // the canonical slot of its smaller tag when this rank owns it
      if (res_on && iat == i && i < nlocal_atoms) {
        res_bonds.push_back({i, jslot, bt, rsq});
        ResPair &rb = res_bonds.back();
        if (cos_need()) pair_cos(tag[i], tag[jslot], rb.cos_lo, rb.cos_hi);
      }

      add_candidate(i, j, jslot, rsq, bt);
    }
  }

  // exchange A-B + C -> A-C + B.  A frozen proximity graph (every pair
  // inside the largest exch cutoff, by canonical slot) is built once per
  // window; the live exchange candidates are generated from it in every
  // subwindow by build_exch_candidates(): A-B must be bonded with the
  // row's bond type and C free of managed bonds AT THAT SUBWINDOW, exactly
  // as the on/off roles of pair candidates are resolved live.  The reverse
  // move of an executed exchange, and attacks on a bond formed or exchanged
  // during the window, are therefore proposed from the next subwindow on,
  // with the same frozen geometry.  1-2 pairs are absent from the neighbor
  // list (zero 1-2 weight), so bonded pairs enter the graph from the
  // partner lists.

  bool any_on = false, any_exch = false, any_swap2 = false;
  double rcmax_sq = 0.0;
  for (auto &ch : channels) {
    if (ch.ctype == CHAN_ON) any_on = true;
    if (ch.ctype == CHAN_EXCH) any_exch = true;
    if (ch.ctype == CHAN_SWAP2) any_swap2 = true;
    if (ch.ctype == CHAN_EXCH || ch.ctype == CHAN_SWAP2)
      rcmax_sq = MAX(rcmax_sq, ch.rc * ch.rc);
  }
  // the proximity graph serves both the free-attacker and the two-bond
  // exchange: every pair inside the largest rc of either kind of rule
  const bool any_prox = any_exch || any_swap2;
  prox.clear();
  if ((!any_on && !any_prox) || (list == nullptr && !prox_own)) {
    site_flush();
    return;
  }

  std::unordered_set<PairKey, PairKeyHash> prox_seen;
  auto add_prox = [&](int ci, int cjslot, int cjgeom, double rsq) {
    const PairKey key = pairkey(tag[ci], tag[cjslot]);
    if (prox_seen.count(key)) return;
    prox_seen.insert(key);
    prox[ci].push_back({tag[cjslot], cjslot, cjgeom, rsq});
    prox[cjslot].push_back({tag[ci], ci, domain->closest_image(cjslot, ci), rsq});
  };

  // the atom types a pair the visit can act on may have:
  // a type no on, exch or swap2 rule names, even as one it can reach under
  // newtype, takes part in no candidate and no proximity pair the events
  // read, so its atoms are left out of the proximity graph and the visit.  A
  // rule that names no type (swap2 without itype) admits every type, and so
  // does an exch rule, whose departing partner can be of any type
  //
  // canreach() has a narrower reach only for a fix with a departing map, or
  // a keeper map on an exch rule without keeper, so only where an exch rule
  // sets tany and canreach() is not read here.  If exch ever stops setting
  // tany, tuse must hold, for every exch rule of bond type b, the types of
  // tc_ends for b (its keepers and departing atoms, to which that reach is
  // narrowed) and its ktype, or a keeper retyped by a map into a type no
  // rule names would leave the graph
  std::vector<char> tuse(atom->ntypes + 1, 0);
  bool tany = false;
  for (const Channel &ch : channels)
    if (ch.ctype == CHAN_EXCH || (ch.ctype == CHAN_SWAP2 && ch.itype < 0 && ch.allow.empty()))
      tany = true;
  for (int t = 1; t <= atom->ntypes; t++)
    if (tany) tuse[t] = 1;
    else
    for (const Channel &ch : channels) {
      bool u = false;
      if (ch.ctype == CHAN_ON) u = canreach(t, ch.itype) || canreach(t, ch.jtype);
      else if (ch.ctype == CHAN_SWAP2) {
        // itype/jtype hold on every edge; without them the table's types
        if (ch.itype > 0) u = canreach(t, ch.itype) || canreach(t, ch.jtype);
        else
          for (const auto &e : ch.allow) u = u || canreach(t, e[0]) || canreach(t, e[1]);
      }
      if (u) {
        tuse[t] = 1;
        break;
      }
    }

  if (any_prox) {
    prox.resize(nall);
    for (int iat = 0; iat < nall; iat++) {
      for (int m = 0; m < npartner[iat]; m++) {
        const tagint ptag = partner_tag[iat][m];
        if (ptag < tag[iat]) continue;
        int i, j, jslot;
        double rsq;
        if (!canonical(tag[iat], ptag, i, j, jslot, rsq)) continue;
        if (rsq > rcmax_sq) continue;
        if (!(mask[i] & groupbit) || !(mask[jslot] & groupbit)) continue;
        if (!tuse[type[i]] || !tuse[type[jslot]]) continue;
        add_prox(i, jslot, j, rsq);
      }
    }
  }

  // unbonded pairs from the occasional neighbor list: on candidates (which
  // also serve as dormant off candidates once the bond forms) and the
  // unbonded part of the exchange proximity graph

  // one listed pair of group atoms (il, jl), in either order: the visit
  // reads only the tags and types of the two, so it is symmetric, and a
  // pair visited twice adds nothing the second time
  auto visit = [&](int il, int jl) {
    // bonded pairs (managed or not) were registered from the partner
    // lists: this skip is tag-based and therefore identical on every
    // rank, unlike per-row special bits, which ghost rows do not carry
    if (bonded_now.count(pairkey(tag[il], tag[jl]))) return;

    // canonical geometry, not the listed image: candidates must be
    // identical objects no matter which image or rank saw them
    int i, j, jslot;
    double rsq;
    if (!canonical(tag[il], tag[jl], i, j, jslot, rsq)) return;

    if (any_prox && rsq <= rcmax_sq) add_prox(i, jslot, j, rsq);

    if (!any_on) return;
    int bt;
    // the cosines at the tagmin and tagmax ends
    double ca = COS_NODIR, cb = COS_NODIR;
    if (cos_need()) pair_cos(tag[i], tag[jslot], ca, cb);
    if (!on_admit(type[i], type[jslot], rsq, ca, cb, bt)) return;

    // the residence diagnostic's on lists: every admitted unbonded pair
    // whose smaller tag this rank owns, whatever its rate (the list can
    // name a pair twice; the diagnostic keeps it once)
    if (res_on && i < nlocal_atoms) res_pairs.push_back({i, jslot, bt, rsq, ca, cb});

    add_candidate(i, j, jslot, rsq, bt);
  };

  if (prox_own) {
    // the fix's own binning (see init()): every pair of group atoms
    // among the owned and ghost atoms closer than the reach, once.  The
    // canonical image pair of every pair the visit acts on is such a pair,
    // since its separation is the one the visit compares with the reach.
    // The cells are at least the reach wide, so the 27 around an atom hold
    // all its partners, and the slack only admits pairs the visit rejects
    const double cutsq = prox_reach * prox_reach * (1.0 + 1.0e-10);
    own_mem.clear();
    for (int a = 0; a < nall; a++)
      if ((mask[a] & groupbit) && tuse[type[a]]) own_mem.push_back(a);
    if (!own_mem.empty()) {
      double lo[3], hi[3];
      for (int d = 0; d < 3; d++) lo[d] = hi[d] = x[own_mem[0]][d];
      for (int a : own_mem)
        for (int d = 0; d < 3; d++) {
          lo[d] = MIN(lo[d], x[a][d]);
          hi[d] = MAX(hi[d], x[a][d]);
        }
      int nb[3];
      double binv[3];
      for (int d = 0; d < 3; d++) {
        const double span = hi[d] - lo[d];
        nb[d] = (span > prox_reach) ? (int) MIN(span / prox_reach, 1.0e6) : 1;
      }
      // never more cells than a few per atom: wider cells only cost time
      const double maxcell = 4.0 * own_mem.size() + 64.0;
      while ((double) nb[0] * nb[1] * nb[2] > maxcell) {
        int dm = 0;
        for (int d = 1; d < 3; d++)
          if (nb[d] > nb[dm]) dm = d;
        nb[dm] = MAX(1, nb[dm] / 2);
      }
      for (int d = 0; d < 3; d++) {
        const double span = hi[d] - lo[d];
        binv[d] = (span > 0.0) ? nb[d] / span : 0.0;
      }
      auto cell_of = [&](int a, int d) {
        return MIN(nb[d] - 1, MAX(0, (int) ((x[a][d] - lo[d]) * binv[d])));
      };
      own_head.assign((size_t) nb[0] * nb[1] * nb[2], -1);
      own_next.assign(nall, -1);
      for (int a : own_mem) {
        const size_t c =
            ((size_t) cell_of(a, 2) * nb[1] + cell_of(a, 1)) * nb[0] + cell_of(a, 0);
        own_next[a] = own_head[c];
        own_head[c] = a;
      }
      for (int a : own_mem) {
        const int cx = cell_of(a, 0), cy = cell_of(a, 1), cz = cell_of(a, 2);
        for (int bz = MAX(0, cz - 1); bz <= MIN(nb[2] - 1, cz + 1); bz++)
          for (int by = MAX(0, cy - 1); by <= MIN(nb[1] - 1, cy + 1); by++)
            for (int bx = MAX(0, cx - 1); bx <= MIN(nb[0] - 1, cx + 1); bx++)
              for (int b = own_head[((size_t) bz * nb[1] + by) * nb[0] + bx]; b >= 0;
                   b = own_next[b]) {
                if (b <= a) continue;
                const double dx = x[a][0] - x[b][0], dy = x[a][1] - x[b][1],
                             dz = x[a][2] - x[b][2];
                if (dx * dx + dy * dy + dz * dz <= cutsq) visit(a, b);
              }
      }
    }
  } else {
    if (occasional_list) neighbor->build_one(list);
    const int inum = list->inum;
    int *ilist = list->ilist;
    int *numneigh = list->numneigh;
    int **firstneigh = list->firstneigh;

    // ghost lists append ghost-atom rows after the inum owned rows; the
    // exchange channel needs them (the departing partner's owner may host
    // both members of the (A, C) proximity pair only as ghosts)

    const int itotal = occasional_list ? inum : inum + list->gnum;

    for (int ii = 0; ii < itotal; ii++) {
      const int il = ilist[ii];
      if (!(mask[il] & groupbit) || !tuse[type[il]]) continue;
      int *jlist = firstneigh[il];
      const int jnum = numneigh[il];
      for (int jj = 0; jj < jnum; jj++) {
        const int jl = jlist[jj] & NEIGHMASK;
        if (!(mask[jl] & groupbit)) continue;
        visit(il, jl);
      }
    }
    // with a zero 1-3 or 1-4 weight the list leaves those pairs out
    // of owned rows (ghost rows keep them).  Walk the window-start bond graph
    // from every owned and ghost atom so that both kinds of row give the same
    // pairs.  The visit is symmetric and adds nothing the second time
    if (sp_walk) {
      const bool w13 = force->special_lj[2] == 0.0 && force->special_coul[2] == 0.0;
      const bool w14 = force->special_lj[3] == 0.0 && force->special_coul[3] == 0.0;
      std::vector<tagint> d1, d2, d3;
      auto nb_of = [&](tagint t, std::vector<tagint> &out) {
        const int m = atom->map(t);
        if (m < 0) return;
        for (int q = 0; q < npartner[m]; q++) out.push_back(partner_tag[m][q]);
      };
      for (int a = 0; a < nall; a++) {
        if (!(mask[a] & groupbit) || !tuse[type[a]]) continue;
        d1.clear();
        d2.clear();
        d3.clear();
        for (int q = 0; q < npartner[a]; q++) d1.push_back(partner_tag[a][q]);
        for (tagint t : d1) nb_of(t, d2);
        if (w14)
          for (tagint t : d2) nb_of(t, d3);
        auto try_pair = [&](tagint t) {
          if (t == tag[a] || t < tag[a]) return;
          const int m = atom->map(t);
          if (m < 0 || !(mask[m] & groupbit) || !tuse[type[m]]) return;
          if (pair_excluded(a, m)) return;    // as the neighbor list
          visit(a, m);
        };
        if (w13 || w14)
          for (tagint t : d2) try_pair(t);
        if (w14)
          for (tagint t : d3) try_pair(t);
      }
    }
  }

  if (!any_prox) {
    site_flush();
    return;
  }

  // Exchange closure under the subcycle solver.  A bond made by an
  // exch or swap2 event inside the window must be able to break, convert or
  // be retyped in the same window, so its pair must be a pair candidate.
  // The candidates so far are the bonds of the window start and the pairs an
  // on row admits; add every proximity pair an exch rule (keeper with
  // attacker, either orientation, inside rc) or a swap2 rule (a created
  // edge inside rc whose types it admits) could make, with the bond types it
  // could make, so that the bound covers their off and conv rates.  A pair
  // already a candidate is not added again, but its bound is raised to cover
  // the product types, and a pair joined by a bond this fix does not manage
  // is skipped, as in ssa_build_support().  ssa has the whole proximity
  // graph in its support already
  if (solver == SOLVER_SUBCYCLE) {
    prodbt.assign(atom->nbondtypes + 1, 0);
    for (int a = 0; a < nall && a < (int) prox.size(); a++) {
      for (const ProxNb &p : prox[a]) {
        if (tag[a] > p.ptag) continue;    // each pair once, from its smaller tag
        const PairKey key = pairkey(tag[a], p.ptag);
        int live_bt = 0;
        {
          auto it = bonded_now.find(key);
          if (it != bonded_now.end()) {
            if (!managed_btype[it->second]) continue;
            live_bt = it->second;
          }
        }
        const int ta = type[a], tb = type[p.slot];
        std::fill(prodbt.begin(), prodbt.end(), 0);
        int first = 0;
        for (const Channel &ch : channels) {
          if ((ch.ctype != CHAN_EXCH && ch.ctype != CHAN_SWAP2) || p.rsq > ch.rc * ch.rc)
            continue;
          // swap2: every type the rule can make on the pair, both on a
          // cross-type rule whose edges admit them
          if (ch.ctype == CHAN_SWAP2) {
            for (int k = 0; k < (ch.cross() ? 2 : 1); k++) {
              const int b = k ? ch.btype2 : ch.btype;
              if (!swap2_reach_ok(ch, ta, tb, b)) continue;
              prodbt[b] = 1;
              if (!first) first = b;
            }
            continue;
          }
          const bool ok =
              (canreach(tb, ch.ktype) && (ch.keeper < 0 || canreach(ta, ch.keeper))) ||
              (canreach(ta, ch.ktype) && (ch.keeper < 0 || canreach(tb, ch.keeper)));
          if (!ok) continue;
          prodbt[ch.btype] = 1;
          if (!first) first = ch.btype;
        }
        if (!first) continue;
        auto cit = cand_of_pair.find(key);
        if (cit != cand_of_pair.end() && two && !(cands_kc[cit->second] > 0.0)) {
          // the masked pass does not admit this pair, its bound there being
          // zero, so it enters it here as a new candidate, of its live type
          // or the first product type, whatever the full pass does below
          int i, j, jslot;
          double rsq;
          if (canonical(tag[a], p.ptag, i, j, jslot, rsq)) {
            const Cand cn = make_cand(i, j, jslot, rsq, live_bt ? live_bt : first);
            fill_pairbt(type[cn.i], type[cn.j], rsq, cn.cos_lo, cn.cos_hi, cn.bond_bt, true);
            bool unused = false;
            double ci, cj;
            const double kn = masked([&] { return pair_bound(cn, rsq, unused, ci, cj); });
            if (kn > 0.0) {
              ratesum_c[cn.i] += kn;
              ratesum_c[cn.jslot] += kn;
            }
          }
        }
        if (cit != cand_of_pair.end()) {
          // already a candidate, bonded at the window start or admitted by an
          // on row: its bound must cover the product types too.  Both atoms
          // gain the difference, which is zero when no product type is new
          const Cand &cd = cands[cit->second];
          const bool cd_c = two && cands_kc[cit->second] > 0.0;
          bool unused = false;
          fill_pairbt(type[cd.i], type[cd.j], cd.rsq, cd.cos_lo, cd.cos_hi, cd.bond_bt, false);
          bool grows = false;
          for (int b = 1; b < (int) prodbt.size(); b++)
            if (prodbt[b] && !pairbt[b]) grows = true;
          if (!grows) continue;
          double k0i, k0j, k1i, k1j;
          pair_bound(cd, cd.rsq, unused, k0i, k0j);
          double ci, cj;
          const double k0c =
              cd_c ? masked([&] { return pair_bound(cd, cd.rsq, unused, ci, cj); }) : 0.0;
          fill_pairbt(type[cd.i], type[cd.j], cd.rsq, cd.cos_lo, cd.cos_hi, cd.bond_bt, true);
          pair_bound(cd, cd.rsq, unused, k1i, k1j);
          if (k1i > k0i) ratesum[cd.i] += k1i - k0i;
          if (k1j > k0j) ratesum[cd.jslot] += k1j - k0j;
          // the masked pass takes this branch only for a pair it admits
          if (cd_c) {
            const double k1c = masked([&] { return pair_bound(cd, cd.rsq, unused, ci, cj); });
            if (k1c > k0c) {
              ratesum_c[cd.i] += k1c - k0c;
              ratesum_c[cd.jslot] += k1c - k0c;
            }
          }
          continue;
        }
        int i, j, jslot;
        double rsq;
        if (!canonical(tag[a], p.ptag, i, j, jslot, rsq)) continue;
        add_candidate(i, j, jslot, rsq, live_bt ? live_bt : first);
      }
    }
    prodbt.clear();
  }

  // total-rate bound of the exchange channel, valence-aware and linear
  // in the local degree.  At any subwindow atom i takes part as the
  // keeper A in at most n_i^max bonds, each attacked by the attackers
  // inside rc of i; as the departing B in at most n_i^max bonds, each
  // attacked by the attackers around its keeper; and as the attacker C in
  // the bonds of every keeper around it.  n_i^max is the largest number of
  // managed bonds i can carry during the window: the valence cap of its
  // on rows, or, without on rows, its current count (one bond can be
  // gained as an attacker); never more than its possible partners.

  // With newtype every type test below reads "can reach" (canreach), so
  // that the bound covers every type an atom can take inside the window, as
  // the Bell bound covers bonds formed during it.  Without the keyword
  // canreach() is equality.
  auto could_pair = [&](int ta, int tb, int btype) -> bool {
    for (auto &ch : channels) {
      if (ch.btype != btype && !(ch.ctype == CHAN_SWAP2 && ch.btype2 == btype)) continue;
      if (ch.ctype == CHAN_ON &&
          ((canreach(ta, ch.itype) && canreach(tb, ch.jtype)) ||
           (canreach(tb, ch.itype) && canreach(ta, ch.jtype))))
        return true;
      if (ch.ctype == CHAN_EXCH && (canreach(ta, ch.ktype) || canreach(tb, ch.ktype)))
        return true;
      if (ch.ctype == CHAN_SWAP2 && swap2_reach_ok(ch, ta, tb, btype)) return true;
    }
    return false;
  };

  // The rate of an exchange is read at the mean temperature of its three
  // atoms, keeper, departing partner and attacker (cand_temp(a, b, c)).
  // With a uniform temperature (target, protocol) that is the one value
  // every term below reads.  With a per-atom one (ema, chunk) both the
  // partner and the attacker lie inside rc of the keeper, so the mean lies
  // between the coldest and the hottest temperature of the keeper and its
  // proximity neighbours, and the bound takes the largest rate over that
  // interval.  Under ema and chunk every rate is Arrhenius (a supplied rate
  // needs a uniform temperature), A T^n exp(-Ea / kB T), whose maximum over
  // an interval lies at an end or at T = -Ea / (n kB).  An atom without a
  // temperature (temp chunk, in no chunk) can take part in no event
  // (need_temp()), so it is left out, and an empty interval, lo > hi, has
  // the bound 0
  const bool uniform_temp = (tempmode == TEMP_TARGET || tempmode == TEMP_PROTOCOL);
  std::vector<double> tlo, thi;
  if (!uniform_temp) {
    tlo.assign(nall, 0.0);
    thi.assign(nall, 0.0);
    for (int a = 0; a < nall; a++) {
      tlo[a] = has_temp(a) ? cand_temp(a, a) : BIG;
      thi[a] = has_temp(a) ? tlo[a] : 0.0;
      for (const ProxNb &p : prox[a]) {
        if (!has_temp(p.slot)) continue;
        const double t = cand_temp(p.slot, p.slot);
        tlo[a] = MIN(tlo[a], t);
        thi[a] = MAX(thi[a], t);
      }
    }
  }
  // the largest rate of rule ch for a temperature in [lo, hi]
  auto rate_over = [&](const Channel &ch, double lo, double hi) -> double {
    if (lo > hi) return 0.0;
    const int q = (int) (&ch - &channels[0]);
    double k = MAX(slot_rate(ch, q, -1, lo, 0.0, nullptr), slot_rate(ch, q, -1, hi, 0.0, nullptr));
    if (ch.src.kind == RateSourceNS::SRC_ARRHENIUS && ch.nexp != 0.0) {
      const double ts = -ch.ea / (ch.nexp * kB);
      if (ts > lo && ts < hi) k = MAX(k, slot_rate(ch, q, -1, ts, 0.0, nullptr));
    }
    return k;
  };
  // the assignments one matching of each swap2 rule can offer: 1, or 2 on a
  // cross-type rule whose edges can admit both types
  std::vector<int> s2fac(channels.size(), 1);
  for (int q = 0; q < (int) channels.size(); q++)
    if (channels[q].ctype == CHAN_SWAP2) s2fac[q] = swap2_factor(channels[q]);
  auto exch_rate = [&](const Channel &ch, int keeper, int other) -> double {
    if (uniform_temp)
      return slot_rate(ch, (int) (&ch - &channels[0]), -1, cand_temp(keeper, other), 0.0,
                       nullptr);
    return rate_over(ch, tlo[keeper], thi[keeper]);
  };
  // A swap2 event reads the mean temperature of its four atoms.
  // swap2 meets a per-atom temperature only in mode metropolis, the one
  // mode that admits both.  In a quartet A-B, C-D with the product edges
  // A-C and B-D every atom lies at most two proximity hops from any other
  // (A to D through B or C), so the interval of atom a is that of a and its
  // neighbours, two hops out.  The quartets are generated from the same
  // proximity graph, so the interval sees every atom they can contain
  std::vector<double> tlo2, thi2;
  if (!uniform_temp && any_swap2) {
    tlo2.assign(nall, 0.0);
    thi2.assign(nall, 0.0);
    for (int a = 0; a < nall; a++) {
      tlo2[a] = tlo[a];
      thi2[a] = thi[a];
      for (const ProxNb &p : prox[a]) {
        tlo2[a] = MIN(tlo2[a], tlo[p.slot]);
        thi2[a] = MAX(thi2[a], thi[p.slot]);
      }
    }
  }

  // catalyst and coop: an exchange's S is the keeper's ball less the
  // departing atom and the attacker, so the whole ball bounds it.  Every
  // keeper term carries that bound.  It decides the bound of an owned atom
  // when the keeper is owned or has an owned proximity neighbour (as the
  // departing atom or the attacker), and its ball must then be complete
  bool any_xmod = false, any_smod = false;
  for (const Channel &ch : channels) {
    if (ch.ctype == CHAN_EXCH && ch.mod_active()) any_xmod = true;
    if (ch.ctype == CHAN_SWAP2 && ch.mod_active()) any_smod = true;
  }
  // each keeper's value per rule is computed once, since the terms below
  // ask for it from every proximity neighbour
  std::vector<double> fkc;
  if (any_xmod) fkc.assign((size_t) nall * channels.size(), -1.0);
  auto Fk = [&](const Channel &ch, int keeper) -> double {
    if (!ch.mod_active()) return 1.0;
    double &c = fkc[(size_t) keeper * channels.size() + (size_t) (&ch - &channels[0])];
    if (c >= 0.0) return c;
    bool dec = keeper < nlocal;
    for (const ProxNb &p : prox[keeper]) dec = dec || p.slot < nlocal;
    const tagint tk = tag[keeper];
    // a keeper that feeds no owned atom's bound on this rank is not counted
    c = dec ? mod_F(ch, 1, &tk, 0, nullptr, true, true) : 1.0;
    return c;
  };

  std::vector<double> sc(nall, 0.0);    // sum over exch rows and attackers of k
  std::vector<double> sc_c;             // the same under the mask
  if (two) sc_c.assign(nall, 0.0);
  std::vector<int> nmax(nall, 0);
  for (int a = 0; a < nall; a++) {
    if (prox[a].empty()) continue;
    const int ta = type[a];
    int nb = 0;
    for (const ProxNb &p : prox[a]) {
      bool partner = false;
      for (const auto &ch : channels) {
        // a neighbour counts as a possible partner for the exch AND the
        // swap2 rules: counted for exch alone, a swap-only input would have
        // nmax[a] zero, the swap2 bound below would vanish and the window
        // would never be subdivided
        if ((ch.ctype != CHAN_EXCH && ch.ctype != CHAN_SWAP2) || p.rsq > ch.rc * ch.rc)
          continue;
        auto it = bonded_now.find(pairkey(tag[a], p.ptag));
        if ((it != bonded_now.end() && it->second == ch.btype) ||
            could_pair(ta, type[p.slot], ch.btype))
          partner = true;
        // a cross-type swap2 moves bonds of its second type too: an atom
        // that carries only those, or can join only those, would otherwise
        // count no partner, and its bound would vanish
        if (ch.ctype == CHAN_SWAP2 && ch.cross() &&
            ((it != bonded_now.end() && it->second == ch.btype2) ||
             could_pair(ta, type[p.slot], ch.btype2)))
          partner = true;
        if (ch.ctype == CHAN_EXCH && ch.site == SITE_NONE && canreach(type[p.slot], ch.ktype)) {
          sc[a] += exch_rate(ch, a, p.slot) * Fk(ch, a);
          if (two) sc_c[a] += masked([&] { return exch_rate(ch, a, p.slot); }) * Fk(ch, a);
        }
      }
      if (partner) nb++;
    }
    int cap = -1;
    bool unlimited = false;
    for (const auto &ch : channels) {
      if (ch.ctype != CHAN_ON) continue;
      if (canreach(ta, ch.itype)) {
        if (ch.imaxbond == 0) unlimited = true;
        else cap = MAX(cap, ch.imaxbond);
      }
      if (canreach(ta, ch.jtype)) {
        if (ch.jmaxbond == 0) unlimited = true;
        else cap = MAX(cap, ch.jmaxbond);
      }
    }
    // an attacker gains bonds up to the largest cap of the exch rules it
    // can attack under, 1 for a free attacker, and above any on cap
    const int mcx = exch_mcmax(ta);
    int npm = 0;
    for (int m = 0; m < npartner[a]; m++)
      if (managed_btype[partner_btype[a][m]]) npm++;
    int n;
    if (unlimited) n = nb;
    else if (cap >= 0) n = MIN(nb, MAX(MAX(cap, npm), mcx));
    else n = MIN(nb, MAX(npm, mcx));
    nmax[a] = n;
  }

  // per-site exch rules.  A triple fires at k(T_s) w F, with s its
  // keeper or its attacker, and a site's triples sum to at most k(T_s) F,
  // however many it has.  Per rule and atom x: xself[x], the most x's own
  // attempts reach (as keeper, or as attacker), and under site attacker
  // xkeep[x], the most the triples x keeps receive from their attackers
  // (each attacker around x at most its own rate).  Atom a's total rate is
  //   site keeper:   xself[a] + nmax[a] max_p xself[p] + sum_p xself[p]
  //                  (its own, as the departing atom of a keeper partner,
  //                  as the attacker of keepers around it)
  //   site attacker: xself[a] + xkeep[a] + nmax[a] max_p xkeep[p]
  // p over a's proximity neighbours inside rc
  std::vector<std::vector<double>> xself, xkeep;
  if (site_exch) {
    xself.assign(channels.size(), std::vector<double>());
    xkeep.assign(channels.size(), std::vector<double>());
    for (int q = 0; q < (int) channels.size(); q++) {
      const Channel &ch = channels[q];
      if (ch.ctype != CHAN_EXCH || ch.site == SITE_NONE) continue;
      const double rcsq = ch.rc * ch.rc;
      std::vector<double> &xs = xself[q], &xk = xkeep[q];
      xs.assign(nall, 0.0);
      xk.assign(nall, 0.0);
      auto can_keep = [&](int x) { return ch.keeper < 0 || canreach(type[x], ch.keeper); };
      auto can_att = [&](int x) { return canreach(type[x], ch.ktype); };
      auto kx = [&](int x) {
        return has_temp(x) ? slot_rate(ch, q, -1, cand_temp(x, x), 0.0, nullptr) : 0.0;
      };
      for (int a = 0; a < nall; a++) {
        if (prox[a].empty()) continue;
        if (ch.site == SITE_KEEPER) {
          if (!can_keep(a)) continue;
          bool att = false;
          for (const ProxNb &p : prox[a])
            if (p.rsq <= rcsq && can_att(p.slot)) att = true;
          if (att) xs[a] = kx(a) * Fk(ch, a);
        } else {
          double fmax = 0.0;
          for (const ProxNb &p : prox[a]) {
            if (p.rsq > rcsq) continue;
            if (can_att(a) && can_keep(p.slot)) fmax = MAX(fmax, Fk(ch, p.slot));
            if (can_keep(a) && can_att(p.slot)) xk[a] += kx(p.slot) * Fk(ch, a);
          }
          if (fmax > 0.0) xs[a] = kx(a) * fmax;
        }
      }
    }
  }

  for (int a = 0; a < nall; a++) {
    if (prox[a].empty()) continue;
    const int ta = type[a];
    double scmax = 0.0;    // as the departing partner B
    double asc = 0.0;      // as the attacker C
    double scmax_c = 0.0, asc_c = 0.0;
    for (const ProxNb &p : prox[a]) {
      scmax = MAX(scmax, sc[p.slot]);
      if (two) scmax_c = MAX(scmax_c, sc_c[p.slot]);
      for (const auto &ch : channels) {
        if (ch.ctype != CHAN_EXCH || ch.site != SITE_NONE || !canreach(ta, ch.ktype) ||
            p.rsq > ch.rc * ch.rc)
          continue;
        asc += nmax[p.slot] * exch_rate(ch, p.slot, a) * Fk(ch, p.slot);
        if (two)
          asc_c += nmax[p.slot] * masked([&] { return exch_rate(ch, p.slot, a); }) * Fk(ch, p.slot);
      }
    }
    ratesum[a] += nmax[a] * sc[a] + nmax[a] * scmax + asc;
    if (site_exch) {
      for (int q = 0; q < (int) channels.size(); q++) {
        const Channel &ch = channels[q];
        if (ch.ctype != CHAN_EXCH || ch.site == SITE_NONE) continue;
        const double rcsq = ch.rc * ch.rc;
        const std::vector<double> &xs = xself[q], &xk = xkeep[q];
        double pmax = 0.0, psum = 0.0;
        for (const ProxNb &p : prox[a]) {
          if (p.rsq > rcsq) continue;
          if (ch.site == SITE_KEEPER) {
            pmax = MAX(pmax, xs[p.slot]);
            if (canreach(ta, ch.ktype)) psum += xs[p.slot];
          } else {
            pmax = MAX(pmax, xk[p.slot]);
          }
        }
        if (ch.site == SITE_KEEPER) ratesum[a] += xs[a] + nmax[a] * pmax + psum;
        else ratesum[a] += xs[a] + xk[a] + nmax[a] * pmax;
      }
    }
    if (two) ratesum_c[a] += nmax[a] * sc_c[a] + nmax[a] * scmax_c + asc_c;

    // two-bond exchange: in every matching that involves atom a, a takes
    // exactly one new partner from its proximity neighbours inside rc, for
    // one of the at most nmax[a] bonds it can carry, so its swap2 total
    // rate is bounded by nmax[a] * (neighbours inside rc) * (summed rates)
    if (any_swap2) {
      double ks = 0.0, rcs = 0.0, ks_c = 0.0;
      for (int q = 0; q < (int) channels.size(); q++) {
        const Channel &ch = channels[q];
        if (ch.ctype != CHAN_SWAP2) continue;
        rcs = MAX(rcs, ch.rc * ch.rc);
      }
      // catalyst and coop: a quartet a joins has its other three atoms
      // among a's proximity neighbours inside rc and theirs, the two hops of
      // the temperature interval above, so the union of the balls of that
      // set bounds its S (only for an owned atom: a ghost's bound decides
      // nothing here)
      std::vector<tagint> hop;
      if (any_smod && a < nlocal) {
        hop.push_back(tag[a]);
        for (const ProxNb &p : prox[a]) {
          if (p.rsq > rcs) continue;
          hop.push_back(p.ptag);
          for (const ProxNb &p2 : prox[p.slot])
            if (p2.rsq <= rcs) hop.push_back(p2.ptag);
        }
        std::sort(hop.begin(), hop.end());
        hop.erase(std::unique(hop.begin(), hop.end()), hop.end());
      }
      double kss = 0.0;    // the per-site rules
      for (int q = 0; q < (int) channels.size(); q++) {
        const Channel &ch = channels[q];
        if (ch.ctype != CHAN_SWAP2) continue;
        auto rate = [&] {
          return uniform_temp ? slot_rate(ch, q, -1, cand_temp(a, a), 0.0, nullptr)
                              : rate_over(ch, tlo2[a], thi2[a]);
        };
        double k = rate();
        double kq = (two && ch.site == SITE_NONE) ? masked(rate) : 0.0;
        if (!hop.empty() && ch.mod_active()) {
          const double f = mod_F(ch, (int) hop.size(), hop.data(), 0, nullptr, true, true);
          k *= f;
          kq *= f;
        }
        // a per-site rule's sites fire at most at their own rate in all,
        // whatever the assignments; a per-candidate rule offers each matching
        // as s2fac exits
        if (ch.site != SITE_NONE) kss += k;
        else {
          ks += s2fac[q] * k;
          ks_c += s2fac[q] * kq;
        }
      }
      // A swap that involves atom a removes one of a's bonds (a-x), gives a
      // one new partner y inside rc and removes one of y's bonds (y-z), and
      // (x, y, z) fixes the quartet.  So a's exit is at most nmax[a] times
      // the bonds its neighbours inside rc can carry, summed.  Counting each
      // neighbour once (nnb) would truncate the rate, since a neighbour with
      // two or more bonds exceeds it.  With every nmax at most 1 the sum
      // never exceeds nnb, and the term takes the larger of the two
      int nnb = 0, nbsum = 0;
      for (const ProxNb &p : prox[a])
        if (p.rsq <= rcs) {
          nnb++;
          nbsum += nmax[p.slot];
        }
      ratesum[a] += nmax[a] * MAX(nnb, nbsum) * ks;
      // per-site swap2 rules: every site fires its quartets at most at
      // its own rate in all, and the sites of a quartet that holds a are a,
      // its old and new partners (neighbours inside rc) and the old partner
      // of the new one (a bond of a neighbour), at most 1 + nnb + nbsum
      // atoms at any instant.  The rate bound covers the temperature of
      // every one of them (two hops, as above)
      if (kss > 0.0) ratesum[a] += (1.0 + nnb + nbsum) * kss;
      if (two) ratesum_c[a] += nmax[a] * MAX(nnb, nbsum) * ks_c;
    }
  }
  site_flush();
}

/* ----------------------------------------------------------------------
   live two-bond exchange candidates of one subwindow (or SSA enumeration):
   A-B + C-D -> A-C + B-D, generated from the frozen proximity graph and
   the live bond state.  Each distinct product matching is entered ONCE, by
   its canonical identity, whatever endpoint order, bond listing order,
   ghost image or traversal produced it.
------------------------------------------------------------------------- */

void FixBondKinetic::build_swap2_candidates()
{
  scands.clear();
  if (!any_swap2_chan || prox.empty()) return;
  const int nall = atom->nlocal + atom->nghost;
  int *type = atom->type;
  tagint *tag = atom->tag;
  double **x = atom->x;

  struct Key4 {
    tagint t1, t2, t3, t4;
    int chan, b13;    // b13: the type t1-t3 takes, which tells apart the two
                      // assignments of a cross-type rule
    bool operator==(const Key4 &o) const
    {
      return t1 == o.t1 && t2 == o.t2 && t3 == o.t3 && t4 == o.t4 && chan == o.chan &&
          b13 == o.b13;
    }
  };
  struct Key4Hash {
    std::size_t operator()(const Key4 &k) const
    {
      uint64_t h = (uint64_t) k.t1 * 0x9E3779B97F4A7C15ull;
      h ^= (uint64_t) k.t2 + 0x9E3779B97F4A7C15ull + (h << 6) + (h >> 2);
      h ^= (uint64_t) k.t3 * 0xC2B2AE3D27D4EB4Full;
      h ^= (uint64_t) k.t4 + (h << 7) + (h >> 3);
      h ^= (uint64_t) k.chan * 0x165667B19E3779F9ull;
      h ^= (uint64_t) k.b13 * 0x27D4EB2F165667C5ull;
      return (std::size_t) h;
    }
  };
  std::unordered_set<Key4, Key4Hash> seen;

  auto live_find = [&](int slot, tagint ptag) {
    for (int m = 0; m < live_np[slot]; m++)
      if (live_tag[slot][m] == ptag) return m;
    return -1;
  };
  // read around an owned member of the pair
  auto rsq_of = [&](int si, int sj) { return pair_rsq(tag[si], tag[sj]); };
  // a product pair must be joined by no bond of any type: live managed
  // bonds through the live lists, unmanaged ones through the window-start
  // registry (they never change inside a window)
  auto free_pair = [&](int sa, tagint ta, int sb, tagint tb) {
    if (live_find(sa, tb) >= 0 || live_find(sb, ta) >= 0) return false;
    auto it = bonded_now.find(pairkey(ta, tb));
    return !(it != bonded_now.end() && !managed_btype[it->second]);
  };

  for (int a = 0; a < nall; a++) {
    if (live_np[a] == 0 || prox[a].empty()) continue;
    for (int m = 0; m < live_np[a]; m++) {
      const tagint tb = live_tag[a][m];
      const int bt = live_bt[a][m];
      const ProxNb *pb = nullptr;
      for (const ProxNb &p : prox[a])
        if (p.ptag == tb) {
          pb = &p;
          break;
        }
      if (!pb) continue;    // partner beyond every exchange range
      const int b = pb->slot;
      for (int q = 0; q < (int) channels.size(); q++) {
        const Channel &ch = channels[q];
        if (ch.ctype != CHAN_SWAP2 || (ch.btype != bt && ch.btype2 != bt)) continue;
        // the type of the other removed bond: bt again on a one-type rule,
        // the rule's other type on a cross-type one
        const int bo = swap2_other(q, bt);
        const double rcsq = ch.rc * ch.rc;
        if (pb->rsq > rcsq) continue;
        if (!swap2_edge_ok(ch, type[a], type[b], bt)) continue;
        for (const ProxNb &pc : prox[a]) {
          if (pc.rsq > rcsq || pc.ptag == tb) continue;
          const int cs = pc.slot;
          const tagint tc = pc.ptag;
          for (int n = 0; n < live_np[cs]; n++) {
            if (live_bt[cs][n] != bo) continue;
            const tagint td = live_tag[cs][n];
            if (td == tag[a] || td == tb) continue;
            const int ds = atom->map(td);
            if (ds < 0) continue;    // beyond this rank's view: not its event
            if (!swap2_edge_ok(ch, type[cs], type[ds], bo)) continue;
            const double rsq_cd = rsq_of(cs, ds);
            if (rsq_cd > rcsq) continue;
            const double rsq_bd = rsq_of(b, ds);
            if (rsq_bd > rcsq) continue;
            // product matching {a-c, b-d}: both pairs unbonded
            if (!free_pair(a, tag[a], cs, tc) || !free_pair(b, tb, ds, td)) continue;
            // the two bonds in the same molecule or not
            if (ch.molfilt && !mol_ok(ch, a, cs)) continue;

            // canonical identity: removed edges (p,q), (r,s) with p<q, r<s,
            // p<r; then (t3, t4) so that the created edges are t1-t3, t2-t4
            tagint e1lo = MIN(tag[a], tb), e1hi = MAX(tag[a], tb);
            tagint e2lo = MIN(tc, td), e2hi = MAX(tc, td);
            int s1lo = (tag[a] < tb) ? a : b, s1hi = (tag[a] < tb) ? b : a;
            int s2lo = (tc < td) ? cs : ds, s2hi = (tc < td) ? ds : cs;
            bool e1_is_ab = true;
            if (e2lo < e1lo) {
              std::swap(e1lo, e2lo);
              std::swap(e1hi, e2hi);
              std::swap(s1lo, s2lo);
              std::swap(s1hi, s2hi);
              e1_is_ab = false;
            }
            // new partner of t1 (= e1lo): whichever of e2lo/e2hi pairs with it
            // in this matching.  The matching pairs a with c and b with d.
            tagint t3, t4;
            int s3, s4;
            const bool t1_is_a = (e1lo == tag[a]);
            // partner of a is c, partner of b is d (or the same with the
            // roles of the two removed edges swapped after the ordering)
            tagint pa = t1_is_a ? tc : td;    // new partner of t1 when e1 is (a,b)
            if (e1lo != tag[a] && e1lo != tb) {
              // e1 is the (c,d) edge after the swap: t1 is c or d
              pa = (e1lo == tc) ? tag[a] : tb;
            }
            if (pa == e2lo) {
              t3 = e2lo; t4 = e2hi; s3 = s2lo; s4 = s2hi;
            } else {
              t3 = e2hi; t4 = e2lo; s3 = s2hi; s4 = s2lo;
            }
            // t1-t3 is the product a-c when t1 is a or c, b-d otherwise
            const bool t1_in_ac = (e1lo == tag[a] || e1lo == tc);

            // every admitted assignment of the types to a-c and b-d: one on a
            // one-type rule, both on a cross-type one that the edges pass
            const int nasg = ch.cross() ? 2 : 1;
            for (int asg = 0; asg < nasg; asg++) {
              const int bac = asg ? bo : bt, bbd = asg ? bt : bo;
              if (!swap2_edge_ok(ch, type[a], type[cs], bac) ||
                  !swap2_edge_ok(ch, type[b], type[ds], bbd))
                continue;
              const int b13 = t1_in_ac ? bac : bbd;
              const Key4 key{e1lo, e1hi, t3, t4, q, b13};
              if (seen.count(key)) continue;
              seen.insert(key);

              Swap2Cand sc;
              sc.t1 = e1lo; sc.t2 = e1hi; sc.t3 = t3; sc.t4 = t4;
              sc.s1 = s1lo; sc.s2 = s1hi; sc.s3 = s3; sc.s4 = s4;
              sc.chan = q;
              sc.bt12 = e1_is_ab ? bt : bo;
              sc.bt34 = e1_is_ab ? bo : bt;
              sc.bt13 = b13;
              sc.bt24 = t1_in_ac ? bbd : bac;
              sc.rsq_12 = rsq_of(sc.s1, sc.s2);
              sc.rsq_34 = rsq_of(sc.s3, sc.s4);
              sc.rsq_13 = rsq_of(sc.s1, sc.s3);
              sc.rsq_24 = rsq_of(sc.s2, sc.s4);
              // gate mode: all four edges inside the shell, or the swap is
              // not a candidate, with orient each end of each edge inside the
              // cone of its type, and on a rule of two bond types each edge in
              // the shell and the cones of its own bond type.  This only
              // removes candidates, so the swap2 bound term stays an upper
              // bound
              if (mode == MODE_GATE) {
                auto in = [&](int sa, int sb, double r2, int bty) {
                  double ca = COS_NODIR, cb = COS_NODIR;
                  if (cos_need()) pair_cos(tag[sa], tag[sb], ca, cb);
                  return in_shell_bt(ch, bty, r2, type[sa], type[sb], ca, cb);
                };
                if (!(in(sc.s1, sc.s2, sc.rsq_12, sc.bt12) && in(sc.s3, sc.s4, sc.rsq_34, sc.bt34) &&
                      in(sc.s1, sc.s3, sc.rsq_13, sc.bt13) && in(sc.s2, sc.s4, sc.rsq_24, sc.bt24)))
                  continue;
              }
              need_temp(sc.s1, sc.s2, sc.s3, sc.s4);
              sc.k = slot_rate(ch, q, -1, cand_temp(sc.s1, sc.s2, sc.s3, sc.s4), 0.0, nullptr);
              scands.push_back(sc);
            }
          }
        }
      }
    }
  }
}

/* ----------------------------------------------------------------------
   mechanical energy of a two-bond exchange at frozen coordinates: the four
   bond terms and the four direct pair terms whose 1-2 weight switches
------------------------------------------------------------------------- */

double FixBondKinetic::swap2_energy(const Swap2Cand &sc)
{
  int *type = atom->type;
  double tn;
  // each edge at its own bond type
  auto term = [&](int si, int sj, double rsq, int bt) {
    return bond_energy(bt, si, sj, rsq, tn) + pair_du(si, sj, type[si], type[sj], rsq, 1);
  };
  return term(sc.s1, sc.s3, sc.rsq_13, sc.bt13) + term(sc.s2, sc.s4, sc.rsq_24, sc.bt24) -
      term(sc.s1, sc.s2, sc.rsq_12, sc.bt12) - term(sc.s3, sc.s4, sc.rsq_34, sc.bt34);
}

/* ----------------------------------------------------------------------
   live exchange candidates of one subwindow, generated from the frozen
   proximity graph and the live bond state: A-B bonded with the row's bond
   type and inside rc of A, C of ktype inside rc of A and free of managed
   bonds.  Each rank generates the triples of every canonical slot in its
   view; with a communication cutoff >= 2 rc the owner of every
   participant sees all of its triples.
------------------------------------------------------------------------- */

void FixBondKinetic::build_exch_candidates()
{
  xcands.clear();
  if (prox.empty()) return;
  const int nall = atom->nlocal + atom->nghost;
  int *type = atom->type;
  tagint *tag = atom->tag;
  for (int a = 0; a < nall; a++) {
    if (live_np[a] == 0 || prox[a].empty()) continue;
    for (int m = 0; m < live_np[a]; m++) {
      const tagint tb = live_tag[a][m];
      const int bt = live_bt[a][m];
      const ProxNb *pb = nullptr;
      for (const ProxNb &p : prox[a])
        if (p.ptag == tb) {
          pb = &p;
          break;
        }
      if (!pb) continue;    // partner beyond the exchange range
      for (int c = 0; c < (int) channels.size(); c++) {
        const Channel &ch = channels[c];
        if (ch.ctype != CHAN_EXCH || ch.btype != bt) continue;
        // a rule carrying keeper fires in one orientation only: the atom
        // that keeps the bond must be of that type.  Without the keyword
        // every endpoint is offered as A
        if (ch.keeper > 0 && type[a] != ch.keeper) continue;
        const double rcsq = ch.rc * ch.rc;
        // rmin: the zone is a shell on both separations
        const double rminsq = ch.rmin * ch.rmin;
        if (pb->rsq > rcsq || pb->rsq < rminsq) continue;
        for (const ProxNb &pc : prox[a]) {
          if (pc.ptag == tb || type[pc.slot] != ch.ktype || pc.rsq > rcsq || pc.rsq < rminsq)
            continue;
          // C carries fewer than the rule's attacker cap, and no bond to A
          // (without maxbond, free of managed bonds)
          if (!exch_att_ok(ch, pc.slot, tag[a])) continue;
          // the class of the event: the unit contexts of A-B, which it
          // removes, and of A-C, which it makes
          if ((ch.cls_from || ch.cls_to) &&
              !class_ok(ch, unit_ctx(unit_of(a), unit_of(pb->slot)),
                        unit_ctx(unit_of(a), unit_of(pc.slot))))
            continue;
          // keeper and attacker in the same molecule or not
          if (ch.molfilt && !mol_ok(ch, a, pc.slot)) continue;
          // mode equilibrium: the reverse of this move must exist under the
          // same rule, so the released partner B must be an attacker of it
          // and the created edge A-C must be an admissible pair
          // (with newtype B and A carry bound types: their sites' free types
          // are read)
          if (mode == MODE_EQUIL) {
            if (eq_free(type[pb->slot]) != ch.ktype) continue;
            const int ta = eq_free(type[a]), tc = type[pc.slot];
            if (!((ta == eq_itype && tc == eq_jtype) || (ta == eq_jtype && tc == eq_itype)))
              continue;
          }
          // ...and A-C must not already be joined by a bond this fix does
          // not manage, or the exchange would put a second bond on that
          // pair.  Only UNMANAGED bonds are tested: bonded_now is a
          // window-START snapshot, so a managed A-C bond recorded there may
          // well have broken since, and excluding on that would forbid
          // legitimate exchanges.  The managed case is tested from the live
          // lists by exch_att_ok(), since a bonded attacker can hold a bond
          // to A.
          {
            auto ex = bonded_now.find(pairkey(tag[a], pc.ptag));
            if (ex != bonded_now.end() && !managed_btype[ex->second]) continue;
          }
          ExchCand xc;
          xc.taga = tag[a];
          xc.tagb = tb;
          xc.tagc = pc.ptag;
          xc.ia = a;
          xc.ibslot = pb->slot;
          xc.icslot = pc.slot;
          xc.cgeom = pc.geom;
          xc.chan = c;
          xc.btype = bt;
          xc.rsq_ac = pc.rsq;
          xc.rsq_ab = pb->rsq;
          need_temp(a, pb->slot, pc.slot);
          xc.k = slot_rate(ch, c, -1, cand_temp(a, pb->slot, pc.slot), 0.0, nullptr);
          xcands.push_back(xc);
        }
      }
    }
  }
}

/* ----------------------------------------------------------------------
   residence diagnostic, once per window, in three parts: begin after the
   candidates are enumerated and before any event, capture where a solver
   first builds its exchange and swap lists, end after the solver.

   Per rule, the list holds the tuples the rule could fire on at the
   window-start geometry and topology, whatever their rate, identified by
   their tags: the pair for on, off and conv, keeper-departing-attacker for
   exch, the canonical quartet for swap2.  A tuple is counted once, by the
   owner of its smallest tag, as events are.

   An entry is GEOMETRIC when the tuple's geometric condition did not hold
   at the previous window's positions.  An exit is GEOMETRIC when the
   condition fails at this window's positions, or an atom of the tuple is
   not present on the rank that owns its smallest-tag atom now, which
   carries the tuple from the last window.  Every other appearance or
   disappearance is a topology change (the pair bonded, a cap filled, the
   attacker bonded elsewhere).  Such an episode is censored, not ended, so
   a fast reaction at frozen geometry does not read as a short residence.

   The running mean residence is
       W = (sum over windows of N_now * D) / (geometric exits + N_now),
   the exposure over the exits with the tuples still in the list counted
   as if they left now.  W equals the elapsed time when nothing moves and
   tends to the exposure over the exits in a long run.

   Nothing here is read by the solvers, and nothing the solvers use is
   written.  The on, off and conv lists are read off enumerate_candidates()
   as it runs (res_pairs, res_bonds), and the exch and swap2 lists are
   copied from the solver's own first build of the window, before any
   event.  So the diagnostic walks no neighbor list and builds no candidate
   of its own, and the events and the random numbers are the same as
   without it.
------------------------------------------------------------------------- */

void FixBondKinetic::residence_begin()
{
  const int nrule = (int) channels.size();
  res_capture = false;
  if (!res_on || nrule == 0) return;
  res_cur.assign(nrule, {});
  tagint *tag = atom->tag;
  int *type = atom->type;

  // the owners' positions of the previous window, onto the ghosts
  commflag = 6;
  comm->forward_comm(this);

  // managed coordination at the window start, where both solvers begin,
  // counted only for the atoms that need it
  auto nman = [&](int k) {
    int n = 0;
    for (int m = 0; m < npartner[k]; m++)
      if (managed_btype[partner_btype[k][m]]) n++;
    return n;
  };

  for (const auto &ch : channels)
    if (ch.ctype == CHAN_EXCH || ch.ctype == CHAN_SWAP2) res_capture = true;

  // on: the unbonded pairs enumerate_candidates() admitted to some on row,
  // read as it went.  The row is the one the solvers resolve, the first on
  // row that matches the types, the coordination and the states, and the
  // pair must lie in that row's shell with both valence caps open
  {
    for (const ResPair &p : res_pairs) {
      const int ci = nman(p.i), cj = nman(p.j);
      int orient = 0;
      const int row =
          find_on_row(type[p.i], type[p.j], ci, cj, atom_state(p.i), atom_state(p.j), orient);
      if (row < 0) continue;
      const Channel &ch = channels[row];
      if (!in_shell(ch, p.rsq, type[p.i], type[p.j], p.cos_lo, p.cos_hi)) continue;
      const int capi = orient ? ch.jmaxbond : ch.imaxbond;
      const int capj = orient ? ch.imaxbond : ch.jmaxbond;
      if ((capi > 0 && ci >= capi) || (capj > 0 && cj >= capj)) continue;
      res_cur[row].push_back({tag[p.i], tag[p.j], 0, 0});
    }
    // a pair the neighbor list holds twice (two images in a small box, or
    // a full list) is kept once
    for (int q = 0; q < nrule; q++)
      if (channels[q].ctype == CHAN_ON) {
        auto &l = res_cur[q];
        std::sort(l.begin(), l.end());
        l.erase(std::unique(l.begin(), l.end()), l.end());
      }
  }

  // off and conv: the managed bonds, read the same way.  An off bond
  // belongs to the first off row that matches, as in the solvers, and in
  // gate and equilibrium mode only inside the shell that row inherits
  for (const ResPair &b : res_bonds) {
    const std::array<tagint, 4> t = {tag[b.i], tag[b.j], 0, 0};
    const int row = find_off_row(b.bt, type[b.i], type[b.j], nman(b.i), nman(b.j),
                                 atom_state(b.i), atom_state(b.j));
    if (row >= 0) {
      const Channel &ch = channels[row];
      if (!res_geo[row] || in_shell(ch, b.rsq, type[b.i], type[b.j], b.cos_lo, b.cos_hi))
        res_cur[row].push_back(t);
    }
    for (int q = 0; q < nrule; q++)
      if (channels[q].ctype == CHAN_CONV && channels[q].btype == b.bt) res_cur[q].push_back(t);
  }
}

/* ----------------------------------------------------------------------
   exch and swap2: the triples and quartets of the solver's first build in
   this window, made from the window-start bond state before any event.
   Both solvers call this right after that build.  It only reads
------------------------------------------------------------------------- */

void FixBondKinetic::residence_capture()
{
  if (!res_capture) return;
  res_capture = false;
  const int nlocal = atom->nlocal;
  auto owned = [&](tagint t) {
    const int i = atom->map(t);
    return i >= 0 && i < nlocal;
  };
  for (const ExchCand &xc : xcands)
    if (owned(MIN(xc.taga, MIN(xc.tagb, xc.tagc))))
      res_cur[xc.chan].push_back({xc.taga, xc.tagb, xc.tagc, 0});
  // t1 is the smallest of the four by construction
  for (const Swap2Cand &sc : scands)
    if (owned(sc.t1)) res_cur[sc.chan].push_back({sc.t1, sc.t2, sc.t3, sc.t4});
}

/* ----------------------------------------------------------------------
   count, accumulate and keep this window's lists.  Events change only the
   topology, so the positions and the atom map read here are those of the
   window start
------------------------------------------------------------------------- */

void FixBondKinetic::residence_end(double window)
{
  const int nrule = (int) channels.size();
  if (!res_on || nrule == 0) return;
  const int nlocal = atom->nlocal;
  double **x = atom->x;
  const auto &cur = res_cur;

  // count: the list now, its geometric entries and its geometric exits.
  // The first window sets the baseline and counts neither.  The previous
  // list is judged by the rank that owns each tuple's smallest-tag atom
  // now, which sees every atom of a tuple still inside its reach
  std::vector<bigint> loc(3 * nrule, 0), all(3 * nrule, 0);
  for (int q = 0; q < nrule; q++) {
    loc[3 * q] = (bigint) cur[q].size();
    if (!res_base || !res_geo[q]) continue;
    for (const auto &t : cur[q])
      if (!res_inside(q, t, true)) loc[3 * q + 1]++;
  }
  if (res_base)
    for (int i = 0; i < nlocal; i++)
      for (const ResRec &r : resl[i])
        if (!res_inside(r.rule, r.t, false)) loc[3 * r.rule + 2]++;
  MPI_Allreduce(loc.data(), all.data(), 3 * nrule, MPI_LMP_BIGINT, MPI_SUM, world);

  for (int q = 0; q < nrule; q++) {
    res_now[q] = all[3 * q];
    res_new[q] = all[3 * q + 1];
    res_lost[q] = all[3 * q + 2];
    res_exits[q] += res_lost[q];
    res_expo[q] += (double) res_now[q] * window;
    // with the list empty and no exit seen yet there is nothing to divide
    // by, and W keeps the value it last had
    const bigint denom = res_exits[q] + res_now[q];
    if (res_geo[q] && denom > 0) res_mean[q] = res_expo[q] / (double) denom;
  }

  // this window's list becomes the previous one, each tuple on its
  // smallest-tag atom, which this rank owns.  A rule with no geometric
  // condition has no exit to judge, so its tuples are not kept
  for (int i = 0; i < nlocal; i++) {
    resl[i].clear();
    resx[i][0] = x[i][0];
    resx[i][1] = x[i][1];
    resx[i][2] = x[i][2];
    resx[i][3] = (double) update->ntimestep;
    // the director and the type the cones of this window read
    if (resd) {
      for (int k = 0; k < 4; k++) resd[i][k] = odir[4 * (size_t) i + k];
      resd[i][4] = (double) atom->type[i];
    }
  }
  int nrec = 0;
  for (int q = 0; q < nrule; q++) {
    if (!res_geo[q]) continue;
    for (const auto &t : cur[q]) {
      tagint lo = t[0];
      for (int k = 1; k < 4; k++)
        if (t[k] > 0) lo = MIN(lo, t[k]);
      const int i = atom->map(lo);
      resl[i].push_back({q, t});
      nrec = MAX(nrec, (int) resl[i].size());
    }
  }
  // an atom's record can pass through several ranks in one exchange, so
  // every rank's buffer slack must hold the largest one anywhere
  int nrecall = 0;
  MPI_Allreduce(&nrec, &nrecall, 1, MPI_INT, MPI_MAX, world);
  maxexchange = 6 + 5 * nrecall + (resd ? 5 : 0);
  res_last_step = update->ntimestep;
  res_base = true;
  res_window = window;
  res_run_windows++;
  res_total_windows++;
}

/* ----------------------------------------------------------------------
   minimum image of a separation.  The orthogonal case, the common one, is
   done here, because the FLERR form of Domain::minimum_image() builds a
   std::string on every call and this runs once per tuple per window
------------------------------------------------------------------------- */

void FixBondKinetic::res_minimage(double *d) const
{
  if (domain->triclinic) {
    domain->minimum_image(FLERR, d);
    return;
  }
  const int per[3] = {domain->xperiodic, domain->yperiodic, domain->zperiodic};
  const double prd[3] = {domain->xprd, domain->yprd, domain->zprd};
  for (int k = 0; k < 3; k++) {
    if (!per[k]) continue;
    const double half = 0.5 * prd[k];
    while (fabs(d[k]) > half) d[k] += (d[k] < 0.0) ? prd[k] : -prd[k];
  }
}

/* ----------------------------------------------------------------------
   does tuple t meet rule q's geometric condition?  previous = false: at
   this window's positions.  previous = true: at the positions recorded at
   the last window.  Every distance is the minimum image of the coordinate
   difference.  Not closest_image() from one end: on a rank that holds an
   atom only as some of its ghost images, the image closest to one end can
   be missing, and the answer would depend on the end and the rank.  false
   when an atom is not present on this rank, or (previous) was not present
   at the last window.
------------------------------------------------------------------------- */

bool FixBondKinetic::res_inside(int q, const std::array<tagint, 4> &t, bool previous) const
{
  const Channel &ch = channels[q];
  double **x = atom->x;
  bool ok = true;
  // with orient the types and the cosines at the two ends too, at
  // the window's directors, or at those recorded with the positions
  int ta = 0, tb = 0;
  double ca = COS_NODIR, cb = COS_NODIR;
  auto rsq = [&](tagint a, tagint b) -> double {
    const int ia = atom->map(MIN(a, b));
    const int ib = atom->map(MAX(a, b));
    if (ia < 0 || ib < 0) {
      ok = false;
      return 0.0;
    }
    double d[3];
    if (previous) {
      const double stamp = (double) res_last_step;
      if (resx[ia][3] != stamp || resx[ib][3] != stamp) {
        ok = false;
        return 0.0;
      }
      for (int k = 0; k < 3; k++) d[k] = resx[ia][k] - resx[ib][k];
    } else {
      for (int k = 0; k < 3; k++) d[k] = x[ia][k] - x[ib][k];
    }
    res_minimage(d);
    if (orient_any) {
      // d runs from the larger tag to the smaller; the cosines want a to b
      const double dab[3] = {-d[0], -d[1], -d[2]};
      if (previous) {
        ta = (int) resd[ia][4];
        tb = (int) resd[ib][4];
        ends_cos(resd[ia], resd[ia][3], resd[ib], resd[ib][3], dab, ca, cb);
      } else {
        ta = atom->type[ia];
        tb = atom->type[ib];
        const double *na = &odir[4 * (size_t) ia], *nb = &odir[4 * (size_t) ib];
        ends_cos(na, na[3], nb, nb[3], dab, ca, cb);
      }
    }
    return d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
  };
  // one edge in the shell of the rule and, with orient, in its cones
  auto shell = [&](tagint a, tagint b) {
    const double r = rsq(a, b);
    return ok && in_shell(ch, r, ta, tb, ca, cb);
  };
  auto shell_bt = [&](tagint a, tagint b, int bt) {
    const double r = rsq(a, b);
    return ok && in_shell_bt(ch, bt, r, ta, tb, ca, cb);
  };

  switch (ch.ctype) {
    case CHAN_ON:
    case CHAN_OFF: return shell(t[0], t[1]);
    case CHAN_EXCH: {
      // keeper-departing and keeper-attacker, inside the shell of rmin
      const double rc2 = ch.rc * ch.rc;
      const double rm2 = ch.rmin * ch.rmin;
      const double ab = rsq(t[0], t[1]);
      const double ac = rsq(t[0], t[2]);
      return ok && ab <= rc2 && ac <= rc2 && ab >= rm2 && ac >= rm2;
    }
    case CHAN_SWAP2: {
      // the two removed and the two created edges
      const double rc2 = ch.rc * ch.rc;
      const double r12 = rsq(t[0], t[1]);
      const double r34 = rsq(t[2], t[3]);
      const double r13 = rsq(t[0], t[2]);
      const double r24 = rsq(t[1], t[3]);
      if (!(ok && r12 <= rc2 && r34 <= rc2 && r13 <= rc2 && r24 <= rc2)) return false;
      // in gate mode every edge must also lie in the shell of the on rule,
      // as candidate building asks
      if (mode != MODE_GATE) return true;
      if (!ch.cross())
        return shell(t[0], t[1]) && shell(t[2], t[3]) && shell(t[0], t[2]) && shell(t[1], t[3]);
      // a rule of two bond types: the tuple does not carry the
      // types of its edges, so it is inside when some assignment of the two
      // types puts every edge in the shell and the cones of its own type
      for (int x = 0; x < 2; x++)
        for (int y = 0; y < 2; y++) {
          const int b12 = x ? ch.btype2 : ch.btype, b13 = y ? ch.btype2 : ch.btype;
          if (shell_bt(t[0], t[1], b12) && shell_bt(t[2], t[3], swap2_other(q, b12)) &&
              shell_bt(t[0], t[2], b13) && shell_bt(t[1], t[3], swap2_other(q, b13)))
            return true;
        }
      return false;
    }
    default:
      return true;
  }
}

/* ----------------------------------------------------------------------
   end of a run command: one residence line per rule on screen and in the
   log, and the convergence warning, at most once in the life of the fix
------------------------------------------------------------------------- */

void FixBondKinetic::post_run()
{
  // weak directors read as cos = 0 in rate expressions
  orient_post_run();
  // the neighbor builds requested early, log only
  if (n_early > n_early_said && comm->me == 0)
    utils::logmesg(lmp, "fix bond/kinetic {}: {} neighbor builds requested one step early "
                        "so that the reach stayed covered at a window start\n",
                   id, n_early - n_early_said);
  n_early_said = n_early;
  if (!res_on) return;
  if (res_run_windows == 0) return;
  const int nrule = (int) channels.size();
  static const char *kind[] = {"on", "off", "exch", "conv", "swap2"};

  // the reported ratio uses W, which counts the tuples still listed as
  // leaving now.  The judged ratio uses the exposure per geometric exit,
  // the maximum-likelihood mean, which carries no such term: early in a
  // run, while the list is large against the exits, W runs low and D/W
  // high, and a warning judged on it would fire on a transient that the
  // run later leaves behind
  auto ratio = [&](int q) { return (res_mean[q] > 0.0) ? res_window / res_mean[q] : -1.0; };
  auto judged = [&](int q) {
    return (res_exits[q] > 0 && res_expo[q] > 0.0)
        ? res_window * (double) res_exits[q] / res_expo[q]
        : -1.0;
  };

  if (comm->me == 0) {
    // the counts and W below cover every window since the fix was defined
    // (or redefined after a restart); this run command's share is given
    // too, and both read the same under run ... pre yes and pre no
    std::string mesg = fmt::format(
        "fix bond/kinetic {} residence over {} windows since the fix was defined, {} in this "
        "run, D = {:.6g}: rule kind now new lost mean exits D D/W threshold judged\n",
        id, res_total_windows, res_run_windows, res_window);
    for (int q = 0; q < nrule; q++) {
      if (res_geo[q])
        mesg += fmt::format(
            "bond/kinetic residence {} {} {} {} {} {:.6g} {} {:.6g} {:.6g} {} {:.6g}\n", q,
            kind[channels[q].ctype], res_now[q], res_new[q], res_lost[q], res_mean[q],
            res_exits[q], res_window, ratio(q), RESRATIO, judged(q));
      else
        mesg += fmt::format("bond/kinetic residence {} {} {} 0 0 {} 0 {:.6g} none none none\n",
                            q, kind[channels[q].ctype], res_now[q], RESNONE, res_window);
    }
    utils::logmesg(lmp, mesg);
  }
  // the next run command counts its own windows, whether or not it calls
  // setup(), which run ... pre no skips
  res_run_windows = 0;

  // the rule can only be judged once the mean rests on enough exits, and
  // on at least as many exits as the list holds now.  A frozen run has no
  // geometric exit and is never judged
  if (res_warned) return;
  std::string bad;
  for (int q = 0; q < nrule; q++) {
    if (!res_geo[q]) continue;
    if (res_exits[q] < MAX(RESMINEXITS, res_now[q])) continue;
    if (judged(q) <= RESRATIO) continue;
    if (!bad.empty()) bad += ", ";
    // "judged", the summary header's name of the column, with the value
    // of the last field of the rule's summary line, so that a parser finds
    // one keyword in both
    bad += fmt::format("rule {} ({}) judged {:.6g}", q, kind[channels[q].ctype], judged(q));
  }
  if (bad.empty()) return;
  res_warned = true;
  if (comm->me == 0)
    error->warning(FLERR,
                   "Fix bond/kinetic {}: the window D = {:.6g} is not small against the mean "
                   "residence of a candidate in its reach: {}, above {}.  Candidates enter "
                   "and leave the reach within one window, which the frozen geometry does "
                   "not see.  Lower Nevery until the judged ratio is below {} (manual, "
                   "Residence diagnostic).  Given once per fix",
                   id, res_window, bad, RESRATIO, RESRATIO);
}

/* ----------------------------------------------------------------------
   the subcycle loop: draws, per-atom winners, execution.

   Without live counts the window is nsub subwindows of dsub.  With an
   expression that reads a count, every subwindow starts by reading
   the counts and the rates they give, and is cut to the bound at those
   rates: rho times the window bound maxkall, which was built with every
   counting rule at g_hat.  The number of subwindows then varies
------------------------------------------------------------------------- */

void FixBondKinetic::run_subcycles(int nsub, double dsub, double maxkall)
{
  const double window = nevery * update->dt;
  const int nall = atom->nlocal + atom->nghost;
  tagint *tag = atom->tag;
  int *type = atom->type;
  const bigint step = update->ntimestep;
  const int npair = (int) cands.size();

  // live in-window bond state: owner-authoritative copies of the partner
  // lists, mutated by executed events and forward-communicated between
  // subcycles, so every rank arbitrates later subcycles with identical
  // state even for events beyond its own view

  const int bpa = MAX(1, atom->bond_per_atom);
  for (int i = 0; i < nall; i++) {
    live_np[i] = 0;
    for (int m = 0; m < npartner[i]; m++) {
      if (!managed_btype[partner_btype[i][m]]) continue;    // live state = managed bonds
      live_tag[i][live_np[i]] = partner_tag[i][m];
      live_bt[i][live_np[i]] = partner_btype[i][m];
      live_np[i]++;
    }
  }
  // the molecule filter reads the labels of the window start
  mol_label();

  auto live_find = [&](int slot, tagint ptag) {
    for (int m = 0; m < live_np[slot]; m++)
      if (live_tag[slot][m] == ptag) return m;
    return -1;
  };
  // per-site rules: the pair candidates of every atom, for the sets
  // the entropy column forms after an event
  if (site_pairs) site_index();
  // with declared term types the subwindow-start lists of a slot are kept
  // before its first edit: every event of a subwindow takes its terms from
  // that graph, whatever this rank has already executed (term_save)
  auto live_add = [&](int slot, tagint ptag, int bt) {
    if (term_on) term_save(slot);
    if (live_np[slot] == bpa_alloc)
      error->one(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic partner list overflow: an event at step {} would give "
                 "atom {} more than {} managed bonds, the bonds per atom this run "
                 "allocates.  Raise extra/bond/per/atom in read_data or create_box",
                 update->ntimestep, atom->tag[slot], bpa);
    live_tag[slot][live_np[slot]] = ptag;
    live_bt[slot][live_np[slot]] = bt;
    live_np[slot]++;
  };
  auto live_remove = [&](int slot, tagint ptag) {
    const int m = live_find(slot, ptag);
    if (m < 0) return;
    if (term_on) term_save(slot);
    for (int q = m; q < live_np[slot] - 1; q++) {
      live_tag[slot][q] = live_tag[slot][q + 1];
      live_bt[slot][q] = live_bt[slot][q + 1];
    }
    live_np[slot]--;
  };
  // the order key of the event that edited an atom in this subwindow
  auto term_key = [&](int slot, double tau, tagint kid) {
    if (!term_on) return;
    tm_tau[slot] = tau;
    tm_kid[slot] = kid;
  };

  struct Tent {
    int idx;    // < npair: pair candidate; < npair + nxc: xcands; else scands
    double tau;
    double uacc;
    int channel;
    int bt;     // resolved bond type of the event (source type for conv)
    int bt2;    // destination bond type (conv), else 0
    int rule;   // channel table row that supplied the rate
    int path;   // selected off pathway (-1 = singleton row / not an off)
    double ksel;    // uniform reserved for the pathway draw
    double tension = 0.0;    // frozen tension of the live bond type (on/off)
    double fmod = 1.0;       // catalyst and coop multiplier in the rate
    double ci = COS_UNSET, cj = COS_UNSET;    // cos_i and cos_j in the rate
    double lsite = 0.0;      // per-site rule: log sum_s k_s w_s, without F
    tagint id[5];   // canonical identity: four tags and the rule
  };
  std::vector<Tent> tent;

  // rank-invariant event identity for deterministic tie-breaking: the
  // canonical participants AND the rule, so that an off and a conversion of
  // the same pair, or the two product matchings of one quartet, are told
  // apart by exact equality, never by a hash
  auto ident_less5 = [](const tagint a[5], const tagint b[5]) {
    for (int q = 0; q < 5; q++)
      if (a[q] != b[q]) return a[q] < b[q];
    return false;
  };
  auto consider = [&](int slot, double tau, const tagint id[5]) {
    if (tau < wtau[slot] ||
        (tau == wtau[slot] && wid[slot][0] > 0 && ident_less5(id, wid[slot]))) {
      wtau[slot] = tau;
      for (int q = 0; q < 5; q++) wid[slot][q] = id[q];
    }
  };
  auto is_winner = [&](int slot, const tagint id[5]) {
    for (int q = 0; q < 5; q++)
      if (wid[slot][q] != id[q]) return false;
    return true;
  };
  auto set_id = [](Tent &t, tagint a, tagint b, tagint c3, tagint d, int rule) {
    t.id[0] = a;
    t.id[1] = b;
    t.id[2] = c3;
    t.id[3] = d;
    t.id[4] = rule;
  };
  auto expose = [&](int sl, double k) {
    ssa_kexpo[sl] += k * dsub;
    ssa_expo[sl] += k * dsub;
    ssa_cexpo[sl] += dsub;
    ssa_klogmax[sl] = MAX(ssa_klogmax[sl], log(k));
  };

  double t_done = 0.0;
  int nrun = 0;
  for (int isub = 0; any_count ? (t_done < window * (1.0 - 1.0e-9)) : (isub < nsub); isub++) {

    // refresh ghost copies of the live bond state from the owners

    if (isub > 0) {
      commflag = 4;
      comm->forward_comm(this);
    }

    build_exch_candidates();
    build_swap2_candidates();
    residence_capture();
    const int nxc = (int) xcands.size();

    // live counts: the rates of this subwindow at the counts of its
    // start, and its length from the bound at those rates
    if (any_count) {
      count_live(cands);
      const double rho = count_slots_eval();
      for (Swap2Cand &sc : scands)
        if (slot_counts[pathslot(sc.chan, -1)])
          sc.k = slot_rate(channels[sc.chan], sc.chan, -1,
                           cand_temp(sc.s1, sc.s2, sc.s3, sc.s4), 0.0, nullptr);
      const double kb = maxkall + (rho - 1.0) * maxk_cnt;
      const double nd = MAX(1.0, ceil(kb * window / ratecap));
      if (nd > (double) MAXSUBCYCLE || nrun >= MAXSUBCYCLE)
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic rates read from live counts require {:.3g} subcycles "
                   "at step {}, more than the limit of {}; reduce rates, Nevery or dt, or "
                   "raise ratecap (this run's is {:.3g})",
                   MAX(nd, (double) nrun), update->ntimestep, MAXSUBCYCLE, ratecap);
      dsub = MIN(window / nd, window - t_done);
      t_done += dsub;
      nrun++;
    }

    // newtype: the types every event of this pass reads for the beads
    // outside it, and the record of which atoms the pass retypes
    const size_t ev_begin = events.size();
    if (tc_on) {
      std::copy(type, type + nall, tc_type0.begin());
      std::fill(tc_old.begin(), tc_old.end(), -1);
      std::fill(tc_key.begin(), tc_key.end(), BIG);
      std::fill(tc_kid.begin(), tc_kid.end(), 0);
    }
    if (term_on) term_reset_saved();
    // catalyst and coop: every count of this subwindow reads its start
    mod_snapshot();
    // per-site rules: every weight of this subwindow from its start,
    // and the lists of that state, which the entropy column edits
    std::vector<double> site_fx, site_fs;
    if (site_pairs) {
      site_snapshot();
      SiteView v0;
      v0.snap = true;
      site_pair_prepass(cands, v0);
    }
    if (site_exch) site_exch_prepass(site_fx);
    if (site_swap2) site_swap2_prepass(site_fs);

    for (int i = 0; i < nall; i++) {
      wtau[i] = BIG;
      wid[i][0] = 0;
    }
    tent.clear();

    // pass 1: tentative times and per-atom winners

    for (int c = 0; c < (int) cands.size(); c++) {
      Cand &cd = cands[c];
      const int mfound = live_find(cd.i, cd.tagmax);
      const bool bonded = (mfound >= 0);

      // resolve the applicable rate-table row from the live coordination
      // numbers and per-atom states

      const double Tc = cand_temp(cd.i, cd.jslot);
      const int ci = live_np[cd.i];
      const int cj = live_np[cd.jslot];
      const int si = atom_state(cd.i);
      const int sj = atom_state(cd.jslot);

      double k = 0.0;
      int chanidx = -1;
      int channel = -1;
      int bt = 0;
      bool off_pathways = false;
      // the frozen tension of the LIVE bond type, which a Bell factor reads:
      // the pair may have re-formed in this window as another bond type
      // than the one it was enumerated with
      double tens = 0.0;
      double lsite = 0.0;
      double oci = COS_UNSET, ocj = COS_UNSET;    // cos_i and cos_j
      if (site_pairs) {
        // the row the prepass resolved at the start of this subwindow, which
        // is the live state here, and under a per-site row the weights
        const PairRes &pr = site_pres[c];
        if (pr.row >= 0) {
          const Channel &ch = channels[pr.row];
          chanidx = pr.row;
          channel = pr.channel;
          bt = pr.bt;
          tens = frozen_tension(cd, bt);
          if (ch.site != SITE_NONE) {
            const int sl[2] = {cd.i, cd.jslot};
            k = site_klin(ch, pr.row, 2, sl, &site_wp[2 * (size_t) c]);
            lsite = site_logk(ch, pr.row, 2, sl, &site_wp[2 * (size_t) c]);
          } else if (channel == CHAN_OFF) {
            cand_cos(ch, -1, cd, oci, ocj);
            k = rule_total(ch, Tc, tens, -1.0, nullptr, cd.rsq, oci, ocj);
            off_pathways = !ch.paths.empty();
          } else {
            cand_cos(ch, pr.orient, cd, oci, ocj);
            k = slot_rate(ch, pr.row, -1, Tc, 0.0, nullptr, cd.rsq, oci, ocj);
          }
        }
      } else if (bonded) {
        bt = live_bt[cd.i][mfound];
        const int row = find_off_row(bt, type[cd.i], type[cd.j], ci, cj, si, sj);
        if (row >= 0) {
          const Channel &ch = channels[row];
          // gate mode: off events only inside the shell (and the cones)
          if (!((mode == MODE_GATE || mode == MODE_EQUIL) &&
                !in_shell(ch, cd.rsq, type[cd.i], type[cd.j], cd.cos_lo, cd.cos_hi))) {
            // one clock for the whole rule: competing pathways add, and the
            // pair never enters arbitration more than once
            tens = frozen_tension(cd, bt);
            cand_cos(ch, -1, cd, oci, ocj);
            k = rule_total(ch, Tc, tens, -1.0, nullptr, cd.rsq, oci, ocj);
            off_pathways = !ch.paths.empty();
            chanidx = row;
            channel = CHAN_OFF;
          }
        }
      } else {
        int orient = 0;
        const int row = find_on_row(type[cd.i], type[cd.j], ci, cj, si, sj, orient);
        if (row >= 0) {
          const Channel &ch = channels[row];
          if (in_shell(ch, cd.rsq, type[cd.i], type[cd.j], cd.cos_lo, cd.cos_hi)) {
            const int capi = orient ? ch.jmaxbond : ch.imaxbond;
            const int capj = orient ? ch.imaxbond : ch.jmaxbond;
            if ((capi == 0 || ci < capi) && (capj == 0 || cj < capj)) {
              cand_cos(ch, orient, cd, oci, ocj);
              k = slot_rate(ch, row, -1, Tc, 0.0, nullptr, cd.rsq, oci, ocj);
              chanidx = row;
              channel = CHAN_ON;
              bt = ch.btype;
              // the bond this makes, whose Bell factor the reverse reads
              tens = frozen_tension(cd, bt);
            }
          }
        }
      }
      // catalyst and coop: the rule's rate times its multiplier at the
      // subwindow-start state.  A rule without one is never touched
      double fmod = 1.0;
      if (chanidx >= 0 && channels[chanidx].has_mod()) {
        fmod = site_pairs ? site_pf[c]
                          : mod_pair_F(channels[chanidx], cd.tagmin, cd.tagmax,
                                       cd.i < atom->nlocal || cd.jslot < atom->nlocal);
        k *= fmod;
      }
      // The subcycle solver works in linear rates, and a Bell factor can make
      // that arithmetic meaningless where the mathematics is fine: A = 1,
      // Ea = 800 with tension 800 at kBT = 1 is the ordinary rate
      // exp(-800 + 800) = 1, but evaluated as exp(-800) * exp(800) it is
      // 0 * infinity = NaN.  A NaN compares false against everything, so the
      // candidate silently never fires and the rule is suppressed without a
      // word.  Refuse, and name the way out.  SSA forms the same rate in
      // log space and is unaffected.
      if (!std::isfinite(k))
        error->one(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic: the rate of {} row {} for atoms {} {} is not "
                   "finite in linear arithmetic.  {}",
                   (channel == CHAN_OFF) ? "off" : "on", chanidx, cd.tagmin, cd.tagmax,
                   overflow_advice(rule_is_supplied(chanidx)));
      if (k <= 0.0) continue;

      // exposure of this eligible candidate over the subwindow, counted
      // once by the owner of the smallest ID.  The subcycle solver runs a
      // proposal clock, so this is a proposal exposure and a subwindow
      // quadrature: the rxlog labels it approximate on both counts.
      if (rxlogname) {
        const int ownr = atom->map(cd.tagmin);
        if (ownr >= 0 && ownr < atom->nlocal) {
          const Channel &ch = channels[chanidx];
          if (channel == CHAN_OFF && !ch.paths.empty()) {
            for (int q = 0; q < (int) ch.paths.size(); q++)
              expose(pathslot(chanidx, q),
                     slot_rate(ch, chanidx, q, Tc, tens, nullptr, cd.rsq, oci, ocj) * fmod);
          } else {
            expose(pathslot(chanidx, -1), k);
          }
        }
      }

      double u[4];
      CounterRNG::event_uniforms((uint64_t) cd.tagmin, (uint64_t) cd.tagmax,
                                 (uint64_t) step, chanidx, isub, rngseed, 0, u);
      const double tau = -log(u[0]) / k;
      if (tau > dsub) continue;

      // u[2] is reserved for the pathway draw; a singleton row does not
      // read it
      Tent t;
      t.idx = c;
      t.tau = tau;
      t.uacc = u[1];
      t.channel = channel;
      t.bt = bt;
      t.bt2 = 0;
      t.rule = chanidx;
      t.path = off_pathways ? 0 : -1;
      t.ksel = off_pathways ? u[2] : -1.0;
      t.tension = tens;
      t.fmod = fmod;
      t.lsite = lsite;
      t.ci = oci;
      t.cj = ocj;
      set_id(t, cd.tagmin, cd.tagmax, 0, 0, chanidx);
      tent.push_back(t);
      consider(cd.i, tau, t.id);
      consider(cd.jslot, tau, t.id);
    }

    // conversions: every live bond whose type has a conv rule draws its own
    // clock, keyed on the pair and the conv rule.  An off clock of the same
    // pair belongs to a different rule and is a separate competing exit
    // with its own stream, and the smallest draw per atom decides, as for
    // any two channels.

    if (any_conv_chan) {
      for (int c = 0; c < (int) cands.size(); c++) {
        Cand &cd = cands[c];
        const int mfound = live_find(cd.i, cd.tagmax);
        if (mfound < 0) continue;
        const int bt = live_bt[cd.i][mfound];
        const double Tc = cand_temp(cd.i, cd.jslot);
        for (int q = 0; q < (int) channels.size(); q++) {
          const Channel &cv = channels[q];
          if (cv.ctype != CHAN_CONV || cv.btype != bt) continue;
          double oci, ocj;
          cand_cos(cv, -1, cd, oci, ocj);
          double k = slot_rate(cv, q, -1, Tc, 0.0, nullptr, cd.rsq, oci, ocj);
          double fmod = 1.0;
          if (cv.has_mod()) {
            fmod = mod_pair_F(cv, cd.tagmin, cd.tagmax,
                              cd.i < atom->nlocal || cd.jslot < atom->nlocal);
            k *= fmod;
          }
          if (!std::isfinite(k))
            error->one(FLERR, Error::NOLASTLINE,
                       "Fix bond/kinetic: the rate of conv rule {} for atoms {} {} is not "
                       "finite in linear arithmetic.  {}",
                       q, cd.tagmin, cd.tagmax, overflow_advice(rule_is_supplied(q)));
          if (k <= 0.0) continue;
          if (ratesum[cd.i] <= 0.0 || ratesum[cd.jslot] <= 0.0)
            error->one(FLERR, Error::NOLASTLINE,
                       "Fix bond/kinetic internal error: a conv candidate of atoms {} {} sits "
                       "on an atom whose subcycle rate bound is zero",
                       cd.tagmin, cd.tagmax);
          if (rxlogname) {
            const int ownr = atom->map(cd.tagmin);
            if (ownr >= 0 && ownr < atom->nlocal) expose(pathslot(q, -1), k);
          }
          double u[4];
          CounterRNG::event_uniforms((uint64_t) cd.tagmin, (uint64_t) cd.tagmax,
                                     (uint64_t) step, q, isub, rngseed, 0, u);
          const double tau = -log(u[0]) / k;
          if (tau > dsub) continue;
          Tent t;
          t.idx = c;
          t.tau = tau;
          t.uacc = u[1];
          t.channel = CHAN_CONV;
          t.bt = bt;
          t.bt2 = cv.bt_to;
          t.rule = q;
          t.path = -1;
          t.ksel = -1.0;
          t.fmod = fmod;
          t.ci = oci;
          t.cj = ocj;
          set_id(t, cd.tagmin, cd.tagmax, 0, 0, q);
          tent.push_back(t);
          consider(cd.i, tau, t.id);
          consider(cd.jslot, tau, t.id);
        }
      }
    }

    // exchange candidates: A-B must still be bonded, C still free

    for (int e = 0; e < (int) xcands.size(); e++) {
      const ExchCand &xc = xcands[e];
      const int mfound = live_find(xc.ia, xc.tagb);
      if (mfound < 0 || live_bt[xc.ia][mfound] != xc.btype) continue;
      // C still below the rule's attacker cap
      if (!exch_att_ok(channels[xc.chan], xc.icslot, xc.taga)) continue;

      const Channel &ch = channels[xc.chan];
      double kx, lsx = 0.0;
      double fmod = 1.0;
      if (ch.site != SITE_NONE) {
        // per-site rule: the site's rate times the weight it gives
        // this triple, and the multiplier the prepass formed
        const int sl = (ch.site == SITE_KEEPER) ? xc.ia : xc.icslot;
        kx = site_klin(ch, xc.chan, 1, &sl, &site_wx[e]);
        lsx = site_logk(ch, xc.chan, 1, &sl, &site_wx[e]);
        fmod = site_fx[e];
        kx *= fmod;
      } else
        kx = slot_rate(ch, xc.chan, -1, cand_temp(xc.ia, xc.ibslot, xc.icslot), 0.0, nullptr);
      // catalyst and coop: around the keeper, less the departing atom
      // and the attacker
      if (ch.site == SITE_NONE && ch.has_mod()) {
        fmod = mod_exch_F(ch, xc.taga, xc.tagb, xc.tagc,
                          xc.ia < atom->nlocal || xc.ibslot < atom->nlocal ||
                              xc.icslot < atom->nlocal);
        kx *= fmod;
      }

      if (rxlogname && kx > 0.0) {
        const tagint tmn = MIN(xc.taga, MIN(xc.tagb, xc.tagc));
        const int ownr = atom->map(tmn);
        if (ownr >= 0 && ownr < atom->nlocal) expose(pathslot(xc.chan, -1), kx);
      }

      double u[4];
      const tagint t1 = MIN(xc.taga, xc.tagc);
      const tagint t2 = MAX(xc.taga, xc.tagc);
      CounterRNG::event_uniforms((uint64_t) t1, (uint64_t) t2, (uint64_t) step, xc.chan,
                                 isub, rngseed, (uint64_t) xc.tagb, u);
      const double tau = -log(u[0]) / kx;
      if (tau > dsub) continue;

      const int tidx = npair + e;
      Tent t;
      t.idx = tidx;
      t.tau = tau;
      t.uacc = u[1];
      t.channel = CHAN_EXCH;
      t.bt = xc.btype;
      t.bt2 = 0;
      t.rule = xc.chan;
      t.path = -1;
      t.ksel = -1.0;
      t.fmod = fmod;
      t.lsite = lsx;
      set_id(t, xc.taga, xc.tagb, xc.tagc, 0, xc.chan);
      tent.push_back(t);
      consider(xc.ia, tau, t.id);
      consider(xc.ibslot, tau, t.id);
      consider(xc.icslot, tau, t.id);
    }

    // two-bond exchange candidates: generated from the live state of this
    // subwindow, each product matching once; all four atoms are reserved

    for (int s = 0; s < (int) scands.size(); s++) {
      const Swap2Cand &sc = scands[s];
      double kx = sc.k;
      double fmod = 1.0, lss = 0.0;
      if (channels[sc.chan].site != SITE_NONE) {
        // per-site rule: the sum over the four sites of k_s w_s, and
        // the multiplier the prepass formed
        const int sl[4] = {sc.s1, sc.s2, sc.s3, sc.s4};
        kx = site_klin(channels[sc.chan], sc.chan, 4, sl, &site_ws[4 * (size_t) s]);
        lss = site_logk(channels[sc.chan], sc.chan, 4, sl, &site_ws[4 * (size_t) s]);
        fmod = site_fs[s];
        kx *= fmod;
      }
      // catalyst and coop: around all four beads, less the four
      if (channels[sc.chan].site == SITE_NONE && channels[sc.chan].has_mod()) {
        const tagint t4[4] = {sc.t1, sc.t2, sc.t3, sc.t4};
        fmod = mod_swap2_F(channels[sc.chan], t4,
                           sc.s1 < atom->nlocal || sc.s2 < atom->nlocal ||
                               sc.s3 < atom->nlocal || sc.s4 < atom->nlocal);
        kx *= fmod;
      }
      // the subcycle count came from the per-atom bounds; a candidate on an
      // atom whose bound is zero means the bound missed a family, which
      // would silently under-resolve it
      if (kx > 0.0 && (ratesum[sc.s1] <= 0.0 || ratesum[sc.s2] <= 0.0 ||
                       ratesum[sc.s3] <= 0.0 || ratesum[sc.s4] <= 0.0))
        error->one(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic internal error: a swap2 candidate of atoms {} {} {} {} "
                   "sits on an atom whose subcycle rate bound is zero",
                   sc.t1, sc.t2, sc.t3, sc.t4);
      if (!std::isfinite(kx))
        error->one(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic: the rate of swap2 rule {} for atoms {} {} {} {} is "
                   "not finite in linear arithmetic.  {}",
                   sc.chan, sc.t1, sc.t2, sc.t3, sc.t4, overflow_advice(rule_is_supplied(sc.chan)));
      if (kx <= 0.0) continue;
      if (rxlogname) {
        const int ownr = atom->map(sc.t1);    // t1 is the smallest of the four
        if (ownr >= 0 && ownr < atom->nlocal) expose(pathslot(sc.chan, -1), kx);
      }
      double u[4];
      // a cross-type rule offers two assignments of one matching, which
      // draw apart through the type of t1-t3; the salt of a one-type rule
      // leaves the type out
      const bool xc2 = channels[sc.chan].cross();
      uint64_t salt = ((uint64_t) sc.t3) * 0x9E3779B97F4A7C15ull ^ (uint64_t) sc.t4;
      if (xc2) salt ^= ((uint64_t) sc.bt13) * 0xD6E8FEB86659FD93ull;
      CounterRNG::event_uniforms((uint64_t) sc.t1, (uint64_t) sc.t2, (uint64_t) step, sc.chan,
                                 isub, rngseed, salt, u);
      const double tau = -log(u[0]) / kx;
      if (tau > dsub) continue;
      Tent t;
      t.idx = npair + nxc + s;
      t.tau = tau;
      t.uacc = u[1];
      t.channel = CHAN_SWAP2;
      t.bt = sc.bt12;
      t.bt2 = 0;
      t.rule = sc.chan;
      t.path = -1;
      t.ksel = -1.0;
      t.fmod = fmod;
      t.lsite = lss;
      // the second assignment of a cross-type rule takes an id past every
      // rule's, so the two never compare equal
      set_id(t, sc.t1, sc.t2, sc.t3, sc.t4,
             (xc2 && sc.bt13 == channels[sc.chan].btype2) ? sc.chan + (int) channels.size()
                                                          : sc.chan);
      tent.push_back(t);
      consider(sc.s1, tau, t.id);
      consider(sc.s2, tau, t.id);
      consider(sc.s3, tau, t.id);
      consider(sc.s4, tau, t.id);
    }

    // ghosts receive the authoritative winners computed by their owners
    // (a rank cannot see every candidate of the atoms it only hosts as
    // ghosts, so its locally computed winners for them are not decisive)

    commflag = 3;
    comm->forward_comm(this);

    // pass 2: execute mutually agreed winners (deterministic order)

    std::sort(tent.begin(), tent.end(), [&](const Tent &a, const Tent &b) {
      if (a.tau != b.tau) return a.tau < b.tau;
      return ident_less5(a.id, b.id);
    });

    for (auto &t : tent) {
      if (t.channel == CHAN_EXCH) {
        const ExchCand &xc = xcands[t.idx - npair];
        if (!is_winner(xc.ia, t.id) || !is_winner(xc.ibslot, t.id) ||
            !is_winner(xc.icslot, t.id))
          continue;

        Event ev;
        ev.tau = t.tau;
        ev.isub = isub;
        ev.channel = CHAN_EXCH;
        ev.tag1 = xc.taga;
        ev.tag2 = xc.tagb;
        ev.tag3 = xc.tagc;
        ev.rule = t.rule;
        ev.path = -1;
        ev.bt_from = ev.bt_to = xc.btype;
        ev.temp = cand_temp(xc.ia, xc.ibslot, xc.icslot);
        ev.loghaz = (channels[xc.chan].site != SITE_NONE)
            ? t.lsite
            : ssa_logk(channels[xc.chan], xc.chan, -1, ev.temp, 0.0);
        // catalyst and coop: the input rate is k F, F recorded
        ev.has_mod = channels[xc.chan].has_mod() ? 1 : 0;
        ev.fmod = t.fmod;
        if (t.fmod != 1.0) ev.loghaz += log(t.fmod);

        double tension;
        // the bond terms apart, which accept bond reads alone
        const double b_ac = bond_energy(xc.btype, xc.ia, xc.cgeom, xc.rsq_ac, tension);
        const double b_ab = bond_energy(xc.btype, xc.ia, xc.ibslot, xc.rsq_ab, tension);
        const double e_ac =
            b_ac + pair_du(xc.ia, xc.cgeom, type[xc.ia], type[xc.cgeom], xc.rsq_ac, 1);
        const double e_ab =
            b_ab + pair_du(xc.ia, xc.ibslot, type[xc.ia], type[xc.ibslot], xc.rsq_ab, 1);
        ev.du = e_ac - e_ab;
        ev.key0 = t.id[0];
        // newtype: keeper, departing, attacker, their new types, and the
        // pair energy of the change after the bond moved from A-B to A-C.
        // Computed where it is used: by the rank that counts the event, and
        // under metropolis by every rank that owns a participant and so
        // takes the acceptance decision
        const int x_slot[3] = {xc.ia, xc.ibslot, xc.icslot};
        const tagint x_tag[3] = {xc.taga, xc.tagb, xc.tagc};
        int x_old[3] = {0, 0, 0}, x_new[3] = {0, 0, 0};
        if (tc_on) {
          for (int b = 0; b < 3; b++) x_old[b] = type[x_slot[b]];
          tc_map_event(xc.chan, CHAN_EXCH, 3, x_old, x_new);
          const int ownr = atom->map(MIN(xc.taga, MIN(xc.tagb, xc.tagc)));
          const bool cnt = (ownr >= 0 && ownr < atom->nlocal);
          bool own = false;
          for (int b = 0; b < 3; b++) own = own || x_slot[b] < atom->nlocal;
          if (cnt || (mode == MODE_METROPOLIS && own)) {
            const tagint ea[2] = {xc.taga, xc.taga}, eb[2] = {xc.tagb, xc.tagc};
            const int es[2] = {-1, +1};
            ev.du += tc_event_energy(3, x_slot, x_tag, x_old, x_new, tc_type0.data(), 2, ea,
                                     eb, es);
          }
        }
        // angle, dihedral and improper terms through A-B removed and through
        // A-C added, from the subwindow-start graph; computed where dU is
        // used, as the type term above
        if (term_on) {
          const int ownr = atom->map(MIN(xc.taga, MIN(xc.tagb, xc.tagc)));
          const bool cnt = (ownr >= 0 && ownr < atom->nlocal);
          const bool own =
              xc.ia < atom->nlocal || xc.ibslot < atom->nlocal || xc.icslot < atom->nlocal;
          if (cnt || (mode == MODE_METROPOLIS && own)) {
            TermEdit ted[4];
            const int nte = term_event_edits(ev, ted);
            ev.du += term_delta(TV_LIVE0, nte, ted, term_anchor(3, x_tag));
          }
        }
        // the dU the Metropolis test reads: all of it, or under accept bond
        // the bond terms alone.  dU itself stays the full audit
        ev.du_acc = (accept_mode == ACCEPT_BOND) ? b_ac - b_ab : ev.du;
        // the accepted rate of the event that fired: the subcycle solver
        // runs a proposal clock, but once dU is known the acceptance of THIS
        // event is exactly min(1, exp(-dU/kT)), so the log can report k*a
        // rather than repeating the proposal rate in both columns
        ev.logacc = ev.loghaz +
            ((mode == MODE_METROPOLIS && ev.du_acc > 0.0) ? -ev.du_acc / (kB * acc_temp(ev.temp)) : 0.0);
        // a per-site exch event is undefined in the entropy column, and so is
        // any exchange a per-site rule admits (exch_total_logk)
        if (channels[xc.chan].site == SITE_NONE) {
          // the graph transition is A-B + C -> A-C + B whichever exch rule
          // drew the clock, so both rates are totals over the rules that
          // admit the triple: forward with C attacking A-B, reverse with
          // the departing B attacking the new bond A-C.  The reverse also
          // needs B free once A-B is gone, as C had to be: a departing atom
          // that keeps another managed bond is not an admissible attacker
          // With newtype the transition also takes the three types from
          // before to after: the forward total counts only the rules whose
          // map does that, and the reverse is read at the types after (the
          // departing atom attacks with its new type) and must map them back
          double lkf = 0.0, lkr = 0.0;
          const int tkeep = type[xc.ia];
          const int f_from[3] = {x_old[0], x_old[1], x_old[2]};
          const int f_to[3] = {x_new[0], x_new[1], x_new[2]};
          const int r_from[3] = {x_new[0], x_new[2], x_new[1]};
          const int r_to[3] = {x_old[0], x_old[2], x_old[1]};
          // catalyst and coop: every admitting rule with its own
          // multiplier, over the keeper's ball less B and C, the same set
          // for both directions
          const tagint xt[3] = {xc.taga, xc.tagb, xc.tagc};
          const tagint *xtp = mod_any ? xt : nullptr;
          // each rule counts only below its attacker cap: C with its bonds
          // before the event, B with its bonds after it
          // the unit contexts: forward removes A-B and makes A-C, the reverse
          // the other way round
          const int cab = unit_on ? unit_ctx(unit_of(xc.ia), unit_of(xc.ibslot)) : (int) CTX_ANY;
          const int cac = unit_on ? unit_ctx(unit_of(xc.ia), unit_of(xc.icslot)) : (int) CTX_ANY;
          if (exch_total_logk(xc.btype, tkeep, type[xc.icslot], xc.rsq_ab, xc.rsq_ac,
                              ev.temp, lkf, tc_on ? f_from : nullptr, tc_on ? f_to : nullptr,
                              xtp, false, live_np[xc.icslot], cab, cac) &&
              exch_total_logk(xc.btype, tc_on ? x_new[0] : tkeep,
                              tc_on ? x_new[1] : type[xc.ibslot], xc.rsq_ac, xc.rsq_ab,
                              ev.temp, lkr, tc_on ? r_from : nullptr, tc_on ? r_to : nullptr,
                              xtp, true, live_np[xc.ibslot] - 1, cac, cab)) {
            ev.sigma = lkf - lkr +
                ((mode == MODE_METROPOLIS) ? -ev.du_acc / (kB * acc_temp(ev.temp)) : 0.0);
            ev.sigma_ok = 1;
          }
        }

        const tagint tmin3 = MIN(xc.taga, MIN(xc.tagb, xc.tagc));
        const int owner3 = atom->map(tmin3);
        const bool counted = (owner3 >= 0 && owner3 < atom->nlocal);

        if (mode == MODE_METROPOLIS && ev.du_acc > 0.0) {
          const double Tx = cand_temp(xc.ia, xc.ibslot, xc.icslot);
          if (t.uacc >= exp(-ev.du_acc / (kB * acc_temp(Tx)))) {
            if (counted) nreject_total++;
            continue;
          }
        }

        execute_exch(xc, ev);
        if (tc_on) tc_apply(ev, 3, x_slot, x_tag, x_old, x_new, xc.chan, CHAN_EXCH);

        live_remove(xc.ia, xc.tagb);
        live_remove(xc.ibslot, xc.taga);
        live_add(xc.ia, xc.tagc, xc.btype);
        live_add(xc.icslot, xc.taga, xc.btype);
        term_key(xc.ia, t.tau, t.id[0]);
        term_key(xc.ibslot, t.tau, t.id[0]);
        term_key(xc.icslot, t.tau, t.id[0]);
        changedflag[xc.ia] = changedflag[xc.ibslot] = changedflag[xc.icslot] = 1.0;
        n_executed_window++;

        if (counted) {
          nexch_total++;
          du_local += ev.du;
          if (ev.rule >= 0) path_count[pathslot(ev.rule, ev.path)]++;
          accumulate_sigma(ev);
        events.push_back(ev);
        }
        continue;
      }

      if (t.channel == CHAN_SWAP2) {
        const Swap2Cand &sc = scands[t.idx - npair - nxc];
        if (!is_winner(sc.s1, t.id) || !is_winner(sc.s2, t.id) ||
            !is_winner(sc.s3, t.id) || !is_winner(sc.s4, t.id))
          continue;
        // the whole event is re-validated against the live state before any
        // copy is touched: both source bonds live with the type, both
        // product pairs free of managed bonds
        {
          const int m12 = live_find(sc.s1, sc.t2), m34 = live_find(sc.s3, sc.t4);
          if (m12 < 0 || m34 < 0 || live_bt[sc.s1][m12] != sc.bt12 ||
              live_bt[sc.s3][m34] != sc.bt34)
            continue;
          if (live_find(sc.s1, sc.t3) >= 0 || live_find(sc.s2, sc.t4) >= 0) continue;
        }

        Event ev;
        ev.tau = t.tau;
        ev.isub = isub;
        ev.channel = CHAN_SWAP2;
        ev.tag1 = sc.t1;
        ev.tag2 = sc.t2;
        ev.tag3 = sc.t3;
        ev.tag4 = sc.t4;
        ev.rule = t.rule;
        ev.path = -1;
        // the types of t1-t2 and t1-t3; the other two follow from the rule
        ev.bt_from = sc.bt12;
        ev.bt_to = sc.bt13;
        ev.temp = cand_temp(sc.s1, sc.s2, sc.s3, sc.s4);
        ev.loghaz = (channels[sc.chan].site != SITE_NONE)
            ? t.lsite
            : ssa_logk(channels[sc.chan], sc.chan, -1, ev.temp, 0.0);
        // catalyst and coop: the input rate is k F, F recorded.  The metropolis
        // acceptance below acts on k F
        ev.has_mod = channels[sc.chan].has_mod() ? 1 : 0;
        ev.fmod = t.fmod;
        if (t.fmod != 1.0) ev.loghaz += log(t.fmod);
        ev.du = swap2_energy(sc);
        ev.key0 = t.id[0];
        const int w_slot[4] = {sc.s1, sc.s2, sc.s3, sc.s4};
        const tagint w_tag[4] = {sc.t1, sc.t2, sc.t3, sc.t4};
        // the type term and the declared terms are formed where dU is used:
        // by the rank that counts the event, and under metropolis by every
        // rank that owns one of the four atoms and so takes the acceptance
        // decision, as for exch with three.  swap2_energy() reads
        // only the four pair_rsq() separations and the types, and the two
        // terms are anchored at an owned atom, so every such rank forms the
        // same dU
        const int w_ownr = atom->map(sc.t1);    // t1 is the smallest of the four
        const bool w_cnt = (w_ownr >= 0 && w_ownr < atom->nlocal);
        bool w_own = false;
        for (int b = 0; b < 4; b++) w_own = w_own || w_slot[b] < atom->nlocal;
        const bool w_need = w_cnt || (mode == MODE_METROPOLIS && w_own);
        int w_old[4] = {0, 0, 0, 0}, w_new[4] = {0, 0, 0, 0};
        bool w_rev = true;    // does the same rule map the new types back?
        if (tc_on) {
          for (int b = 0; b < 4; b++) w_old[b] = type[w_slot[b]];
          tc_map_event(sc.chan, CHAN_SWAP2, 4, w_old, w_new);
          const Channel &ch = channels[sc.chan];
          int back[4];
          tc_map_event(sc.chan, CHAN_SWAP2, 4, w_new, back);
          for (int b = 0; b < 4; b++) w_rev = w_rev && back[b] == w_old[b];
          // the reverse removes 1-3 and 2-4 and creates 1-2 and 3-4, which
          // must be pairs the rule admits at the new types
          auto tok = [&](int a, int b) {
            return ch.itype < 0 || (w_new[a] == ch.itype && w_new[b] == ch.jtype) ||
                (w_new[a] == ch.jtype && w_new[b] == ch.itype);
          };
          w_rev = w_rev && tok(0, 1) && tok(2, 3) && tok(0, 2) && tok(1, 3);
          if (w_need) {
            const tagint ea[4] = {sc.t1, sc.t3, sc.t1, sc.t2};
            const tagint eb[4] = {sc.t2, sc.t4, sc.t3, sc.t4};
            const int es[4] = {-1, -1, +1, +1};
            ev.du += tc_event_energy(4, w_slot, w_tag, w_old, w_new, tc_type0.data(), 4, ea,
                                     eb, es);
          }
        }
        // terms of both removed and both created bonds
        if (term_on && w_need) {
          TermEdit ted[4];
          const int nte = term_event_edits(ev, ted);
          ev.du += term_delta(TV_LIVE0, nte, ted, term_anchor(4, w_tag));
        }
        ev.du_acc = (accept_mode == ACCEPT_BOND) ? swap2_bond_energy(sc) : ev.du;
        // the accepted rate of the event that fired, as for exch: in direct
        // mode it is the supplied rate, under metropolis k * a
        ev.logacc = ev.loghaz +
            ((mode == MODE_METROPOLIS && ev.du_acc > 0.0) ? -ev.du_acc / (kB * acc_temp(ev.temp)) : 0.0);
        {
          double lkr = 0.0;
          // a per-site swap2 event is undefined in the entropy column
          if (w_rev && channels[sc.chan].site == SITE_NONE &&
              channels[sc.chan].molfilt == MOL_ANY &&
              reverse_logk(CHAN_SWAP2, sc.bt12, sc.bt13, sc.chan, 0, 0, 0, 0, 0, 0, 0, 0.0,
                           0.0, ev.temp, lkr, 0, 0)) {
            // the reverse is the same rule over the same S
            if (t.fmod != 1.0) lkr += log(t.fmod);
            ev.sigma = ev.loghaz - lkr +
                ((mode == MODE_METROPOLIS) ? -ev.du_acc / (kB * acc_temp(ev.temp)) : 0.0);
            ev.sigma_ok = 1;
          }
        }

        const bool counted = w_cnt;

        // metropolis: accept with min(1, exp(-dU/kT)) at the four-atom
        // temperature, against the keyed uniform u[1] of the clock draw, so
        // every rank that decides draws the same number.  A rejected swap is
        // counted once, by the counting rank, in the rejected-proposal
        // counter f_ID[4], and leaves the topology as it was
        if (mode == MODE_METROPOLIS && ev.du_acc > 0.0) {
          if (t.uacc >= exp(-ev.du_acc / (kB * acc_temp(ev.temp)))) {
            if (counted) nreject_total++;
            continue;
          }
        }

        execute_swap2(sc, ev);
        if (tc_on) tc_apply(ev, 4, w_slot, w_tag, w_old, w_new, sc.chan, CHAN_SWAP2);

        live_remove(sc.s1, sc.t2);
        live_remove(sc.s2, sc.t1);
        live_remove(sc.s3, sc.t4);
        live_remove(sc.s4, sc.t3);
        live_add(sc.s1, sc.t3, sc.bt13);
        live_add(sc.s3, sc.t1, sc.bt13);
        live_add(sc.s2, sc.t4, sc.bt24);
        live_add(sc.s4, sc.t2, sc.bt24);
        term_key(sc.s1, t.tau, t.id[0]);
        term_key(sc.s2, t.tau, t.id[0]);
        term_key(sc.s3, t.tau, t.id[0]);
        term_key(sc.s4, t.tau, t.id[0]);
        changedflag[sc.s1] = changedflag[sc.s2] = changedflag[sc.s3] = changedflag[sc.s4] = 1.0;
        n_executed_window++;

        if (counted) {
          nswap2_total++;
          du_local += ev.du;
          if (ev.rule >= 0) path_count[pathslot(ev.rule, ev.path)]++;
          accumulate_sigma(ev);
        events.push_back(ev);
        }
        continue;
      }

      if (t.channel == CHAN_CONV) {
        const Cand &cd = cands[t.idx];
        if (!is_winner(cd.i, t.id) || !is_winner(cd.jslot, t.id)) continue;
        {
          const int m = live_find(cd.i, cd.tagmax);
          if (m < 0 || live_bt[cd.i][m] != t.bt) continue;
        }

        Event ev;
        ev.tau = t.tau;
        ev.isub = isub;
        ev.channel = CHAN_CONV;
        ev.tag1 = cd.tagmin;
        ev.tag2 = cd.tagmax;
        ev.tag3 = 0;
        ev.rule = t.rule;
        ev.path = -1;
        ev.bt_from = t.bt;
        ev.bt_to = t.bt2;
        ev.temp = cand_temp(cd.i, cd.jslot);
        ev.loghaz = ssa_logk(channels[t.rule], t.rule, -1, ev.temp, 0.0, cd.rsq, t.ci, t.cj);
        // catalyst and coop: the input rate is k F, F recorded
        ev.has_mod = channels[t.rule].has_mod() ? 1 : 0;
        ev.fmod = t.fmod;
        if (t.fmod != 1.0) ev.loghaz += log(t.fmod);
        ev.logacc = ev.loghaz;
        double tn;
        const double e_from = bond_energy(t.bt, cd.i, cd.j, cd.rsq, tn);
        const double e_to = bond_energy(t.bt2, cd.i, cd.j, cd.rsq, tn);
        ev.du = e_to - e_from;    // same pair, same exclusion: bond terms only
        ev.key0 = t.id[0];
        // newtype: the two ends, by their old types; the connectivity is
        // unchanged, so are the 1-2 weights
        const int v_slot[2] = {cd.i, cd.jslot};
        const tagint v_tag[2] = {cd.tagmin, cd.tagmax};
        int v_old[2] = {type[cd.i], type[cd.jslot]}, v_new[2] = {v_old[0], v_old[1]};
        // every rank that decides a Metropolis test needs the whole dU, as
        // for on and off: the counting rank, and under metropolis every rank
        // that owns a bead
        const int ownv = atom->map(cd.tagmin);
        const bool cntv = (ownv >= 0 && ownv < atom->nlocal);
        const bool ownsv = cd.i < atom->nlocal || cd.jslot < atom->nlocal;
        if (tc_on) {
          tc_map_event(t.rule, CHAN_CONV, 2, v_old, v_new);
          if (cntv || (mode == MODE_METROPOLIS && ownsv))
            ev.du += tc_event_energy(2, v_slot, v_tag, v_old, v_new, tc_type0.data(), 0,
                                     nullptr, nullptr, nullptr);
        }
        // the terms through the bond take the new type's declaration, from
        // the subwindow-start graph as for the other families
        if (term_on && (cntv || (mode == MODE_METROPOLIS && ownsv))) {
          TermEdit ted[4];
          const int nte = term_event_edits(ev, ted);
          ev.du += term_delta(TV_LIVE0, nte, ted, term_anchor(2, v_tag));
        }
        // conv dU is bond terms, term retyping and newtype energy, so accept
        // bond (refused with newtype and with declared terms) reads the same
        // number
        ev.du_acc = ev.du;
        ev.logacc = ev.loghaz +
            ((mode == MODE_METROPOLIS && ev.du_acc > 0.0) ? -ev.du_acc / (kB * acc_temp(ev.temp)) : 0.0);
        {
          double lkr = 0.0;
          int rrow = -1;
          if (reverse_logk(CHAN_CONV, t.bt, t.bt2, t.rule, type[cd.i], type[cd.j], 0,
                           live_np[cd.i], live_np[cd.jslot], atom_state(cd.i),
                           atom_state(cd.jslot), cd.rsq, 0.0, ev.temp, lkr, v_new[0],
                           v_new[1], &rrow, cd.cos_lo, cd.cos_hi, cd.tagmin, cd.tagmax)) {
            // the reverse rule's own multiplier over the same S.  An inhibitor
            // can make it 0, and a reverse at rate 0 is undefined
            if (rrow >= 0 && channels[rrow].has_mod()) {
              const double fr = mod_pair_F(channels[rrow], cd.tagmin, cd.tagmax, false);
              if (fr != 1.0) lkr += log(fr);
            }
            if (std::isfinite(lkr)) {
              ev.sigma = ev.loghaz - lkr +
                  ((mode == MODE_METROPOLIS) ? -ev.du_acc / (kB * acc_temp(ev.temp)) : 0.0);
              ev.sigma_ok = 1;
            }
          }
        }

        // metropolis: accept with min(1, exp(-dU/kT)) against the
        // keyed uniform of the clock draw, a rejection counted once
        if (mode == MODE_METROPOLIS && ev.du_acc > 0.0) {
          if (t.uacc >= exp(-ev.du_acc / (kB * acc_temp(ev.temp)))) {
            if (cntv) nreject_total++;
            continue;
          }
        }

        execute_conv(cd, t.bt, t.bt2, ev);
        if (tc_on) tc_apply(ev, 2, v_slot, v_tag, v_old, v_new, t.rule, CHAN_CONV);
        // the subwindow-start lists keep the type the pair started with, which
        // a later event's terms read (a conversion can retype terms)
        if (term_on) {
          term_save(cd.i);
          term_save(cd.jslot);
        }
        {
          int m = live_find(cd.i, cd.tagmax);
          if (m >= 0) live_bt[cd.i][m] = t.bt2;
          m = live_find(cd.jslot, cd.tagmin);
          if (m >= 0) live_bt[cd.jslot][m] = t.bt2;
        }
        // no special-list change: connectivity is untouched
        n_executed_window++;

        const int owner = atom->map(cd.tagmin);
        if (owner >= 0 && owner < atom->nlocal) {
          nconv_total++;
          du_local += ev.du;
          if (ev.rule >= 0) path_count[pathslot(ev.rule, ev.path)]++;
          accumulate_sigma(ev);
        events.push_back(ev);
        }
        continue;
      }

      const Cand &cd = cands[t.idx];
      if (!is_winner(cd.i, t.id) || !is_winner(cd.jslot, t.id)) continue;

      Event ev;
      ev.tau = t.tau;
      ev.isub = isub;
      ev.channel = t.channel;
      ev.tag1 = cd.tagmin;
      ev.tag2 = cd.tagmax;
      ev.tag3 = 0;
      ev.rule = t.rule;
      ev.path = -1;
      ev.temp = cand_temp(cd.i, cd.jslot);
      ev.tension = t.tension;
      if (t.channel == CHAN_ON) ev.bt_to = t.bt;
      else ev.bt_from = t.bt;

      // competing off pathways: the clock ran on the rule total, so one
      // pathway is now drawn with probability k_p / K.  The shared
      // acceptance below is applied once, to the rule, not per pathway.
      if (t.path >= 0 && t.rule >= 0) {
        rule_total(channels[t.rule], ev.temp, t.tension, t.ksel, &ev.path, cd.rsq, t.ci,
                   t.cj);
      }

      // event rates for the rxlog: the subcycle solver draws on the proposal
      // rate, so the accepted rate it reports is the same number unless
      // the Metropolis test below rejects the event outright
      if (t.rule >= 0) {
        ev.loghaz = (channels[t.rule].site != SITE_NONE)
            ? t.lsite
            : ssa_logk(channels[t.rule], t.rule, ev.path, ev.temp, t.tension, cd.rsq, t.ci,
                       t.cj);
        // catalyst and coop: the input rate is k F, F recorded
        ev.has_mod = channels[t.rule].has_mod() ? 1 : 0;
        ev.fmod = t.fmod;
        if (t.fmod != 1.0) ev.loghaz += log(t.fmod);
        ev.logacc = ev.loghaz;    // corrected below, once dU is known
      }

      // energy change of the event at frozen geometry

      const int bt = t.bt;
      double tension;
      const double ebond = bond_energy(bt, cd.i, cd.j, cd.rsq, tension);
      const double epair = pair_du(cd.i, cd.j, type[cd.i], type[cd.j], cd.rsq, 1);
      ev.du = (t.channel == CHAN_ON) ? ebond + epair : -(ebond + epair);
      ev.key0 = t.id[0];
      // newtype: the two beads by their old types, and the pair energy of
      // the change once the bond is made or removed (see the exch branch
      // for who computes it)
      const int p_slot[2] = {cd.i, cd.jslot};
      const tagint p_tag[2] = {cd.tagmin, cd.tagmax};
      int p_old[2] = {type[cd.i], type[cd.jslot]}, p_new[2] = {p_old[0], p_old[1]};
      if (tc_on && t.rule >= 0) {
        tc_map_event(t.rule, t.channel, 2, p_old, p_new);
        const int ownr = atom->map(cd.tagmin);
        const bool cnt = (ownr >= 0 && ownr < atom->nlocal);
        const bool own = cd.i < atom->nlocal || cd.jslot < atom->nlocal;
        if (cnt || (mode == MODE_METROPOLIS && own)) {
          const tagint ea[1] = {cd.tagmin}, eb[1] = {cd.tagmax};
          const int es[1] = {(t.channel == CHAN_ON) ? +1 : -1};
          ev.du += tc_event_energy(2, p_slot, p_tag, p_old, p_new, tc_type0.data(), 1, ea, eb,
                                   es);
        }
      }
      // angle, dihedral and improper terms through the bond (see the exch
      // branch for who computes them)
      if (term_on && t.rule >= 0) {
        const int ownr = atom->map(cd.tagmin);
        const bool cnt = (ownr >= 0 && ownr < atom->nlocal);
        const bool own = cd.i < atom->nlocal || cd.jslot < atom->nlocal;
        if (cnt || (mode == MODE_METROPOLIS && own)) {
          TermEdit ted[4];
          const int nte = term_event_edits(ev, ted);
          ev.du += term_delta(TV_LIVE0, nte, ted, term_anchor(2, p_tag));
        }
      }
      ev.du_acc = (accept_mode == ACCEPT_BOND) ? ((t.channel == CHAN_ON) ? ebond : -ebond)
                                               : ev.du;
      // accepted rate of the event that fired (see the exch branch above)
      ev.logacc = ev.loghaz +
          ((mode == MODE_METROPOLIS && ev.du_acc > 0.0) ? -ev.du_acc / (kB * acc_temp(ev.temp)) : 0.0);
      {
        // the coordination numbers BEFORE the event, which is what the
        // helper expects; the tension is that of the bond that exists after
        // a formation, which is the one a Bell factor on the reverse reads
        double lkr = 0.0;
        const int bfrom = (t.channel == CHAN_ON) ? 0 : bt;
        const int bto = (t.channel == CHAN_ON) ? bt : 0;
        int rrow = -1;
        if (t.rule >= 0 &&
            reverse_logk(t.channel, bfrom, bto, t.rule, type[cd.i], type[cd.j], 0,
                         live_np[cd.i], live_np[cd.jslot], atom_state(cd.i),
                         atom_state(cd.jslot), cd.rsq, t.tension, ev.temp, lkr, p_new[0],
                         p_new[1], &rrow, cd.cos_lo, cd.cos_hi, cd.tagmin, cd.tagmax)) {
          // a per-site reverse rule: its sites' rates times the weights
          // they give this pair in the state after the event, the lists of
          // the subwindow start with this one pair edited.  0 where nearest
          // or lowest picks another partner, and the event is then undefined
          if (rrow >= 0 && channels[rrow].site != SITE_NONE) {
            SiteView va;
            va.snap = true;
            va.edit = (t.channel == CHAN_ON) ? +1 : -1;
            va.bt_edit = bt;
            va.sa = cd.i;
            va.sb = cd.jslot;
            va.ea = cd.tagmin;
            va.eb = cd.tagmax;
            va.ta = p_new[0];
            va.tb = p_new[1];
            if (any_count) rev_counts_set(t.channel, bfrom, bto);
            lkr = site_pair_logh(rrow, cd, va);
            rev_nb = nullptr;
          }
          // the reverse rule's own multiplier over the same S
          if (rrow >= 0 && channels[rrow].has_mod()) {
            const double fr = mod_pair_F(channels[rrow], cd.tagmin, cd.tagmax, false);
            if (fr != 1.0) lkr += log(fr);
          }
          // the forward rate of the graph transition is the whole rule:
          // an off rule with named pathways ran its clock on their sum, and
          // the reverse of the matching on event reads that same sum, so
          // the pathway the draw selected must not enter here (it stays in
          // the rxlog columns).  A rule without pathways is unaffected
          double lkf = (channels[t.rule].site != SITE_NONE)
              ? t.lsite
              : rule_total_logk(channels[t.rule], t.rule, ev.temp, t.tension, cd.rsq, t.ci,
                                t.cj);
          if (t.fmod != 1.0) lkf += log(t.fmod);
          // a reverse multiplier of 0 (an inhibitor) leaves it undefined
          if (std::isfinite(lkf) && std::isfinite(lkr)) {
            ev.sigma = lkf - lkr +
                ((mode == MODE_METROPOLIS) ? -ev.du_acc / (kB * acc_temp(ev.temp)) : 0.0);
            ev.sigma_ok = 1;
          }
        }
      }

      if (mode == MODE_METROPOLIS && ev.du_acc > 0.0) {
        const double Tp = cand_temp(cd.i, cd.jslot);
        if (t.uacc >= exp(-ev.du_acc / (kB * acc_temp(Tp)))) {
          if (atom->map(cd.tagmin) < atom->nlocal) nreject_total++;
          continue;
        }
      }

      if (t.channel == CHAN_ON)
        execute_on(cd, bt, ev);
      else
        execute_off(cd, ev);
      if (tc_on && t.rule >= 0) tc_apply(ev, 2, p_slot, p_tag, p_old, p_new, t.rule, t.channel);

      // bookkeeping: live state, topology influence, counted-once stats

      if (t.channel == CHAN_ON) {
        live_add(cd.i, cd.tagmax, bt);
        live_add(cd.jslot, cd.tagmin, bt);
      } else {
        live_remove(cd.i, cd.tagmax);
        live_remove(cd.jslot, cd.tagmin);
      }
      term_key(cd.i, t.tau, t.id[0]);
      term_key(cd.jslot, t.tau, t.id[0]);
      changedflag[cd.i] = changedflag[cd.jslot] = 1.0;
      n_executed_window++;

      const int owner = atom->map(cd.tagmin);
      if (owner >= 0 && owner < atom->nlocal) {
        if (t.channel == CHAN_ON) non_total++;
        else noff_total++;
        du_local += ev.du;
        if (ev.rule >= 0) path_count[pathslot(ev.rule, ev.path)]++;
        accumulate_sigma(ev);
        events.push_back(ev);
      }
    }

    // newtype: the owners' new types, with the old type and the order key
    // of every atom this pass retyped, onto the ghosts, so that the next
    // subwindow reads the new types everywhere, and then the cross terms of
    // this pass
    if (tc_on) {
      commflag = 7;
      comm->forward_comm(this);
      tc_cross_terms(ev_begin);
    }
    // declared terms: the owners' live lists with the order key of every
    // atom this pass edited, onto the ghosts (a ghost slot first keeps its
    // subwindow-start lists), and then the dihedral cross terms of this pass
    if (term_on) {
      commflag = 8;
      comm->forward_comm(this);
      term_cross(ev_begin);
    }
  }
  if (any_count) {
    nsub_total += nrun;
    nsub_last = nrun;
  }
  // the counts of any later caller read the live lists again
  mod_snap = false;
}

/* ----------------------------------------------------------------------
   dense statistic slot of one (rule, pathway).  A rule without pathways
   owns exactly one slot, so per-rule and per-pathway statistics use the
   same indexing.
------------------------------------------------------------------------- */

int FixBondKinetic::pathslot(int rule, int path) const
{
  int s = 0;
  for (int c = 0; c < rule; c++)
    s += channels[c].paths.empty() ? 1 : (int) channels[c].paths.size();
  return s + ((path < 0) ? 0 : path);
}

/* ----------------------------------------------------------------------
   log of the proposal rate, so that a Bell factor which overflows in
   linear form can still be combined with an acceptance factor that
   underflows.  exp(log k + log a) never forms infinity times zero.
------------------------------------------------------------------------- */

static inline double log_rate_arrhenius(double prefac, double nexp, double ea, double T,
                                        double kB)
{
  double lk = log(prefac) - ea / (kB * T);
  if (nexp != 0.0) lk += nexp * log(T);
  return lk;
}

/* ----------------------------------------------------------------------
   log of the proposal rate of one (rule, path) for the SSA solver.

   An Arrhenius slot is formed in log space, so a Bell factor that
   overflows in linear form still combines correctly with an acceptance
   factor that underflows.  A supplied source was already evaluated in log
   space for this window.
------------------------------------------------------------------------- */

double FixBondKinetic::ssa_logk(const Channel &ch, int rule, int path, double T,
                                double tension, double rsq, double ci, double cj) const
{
  const bool child = (path >= 0 && path < (int) ch.paths.size());
  const int kind = child ? ch.paths[path].src.kind : ch.src.kind;
  if (kind == RateSourceNS::SRC_ARRHENIUS) {
    const double A = child ? ch.paths[path].prefac : ch.prefac;
    const double ne = child ? ch.paths[path].nexp : ch.nexp;
    const double ea = child ? ch.paths[path].ea : ch.ea;
    const double bx = child ? ch.paths[path].bellx : ch.bellx;
    double logk = log_rate_arrhenius(A, ne, ea, T, kB);
    if (bx != 0.0) logk += tension * bx / (kB * T);
    return logk;
  }
  const int slot = pathslot(rule, child ? path : -1);
  if (slot >= (int) src_logk.size() || src_logk[slot] == NOT_CACHED)
    error->one(FLERR, Error::NOLASTLINE,
               "Fix bond/kinetic internal error: rate source of rule {} path {} was "
               "used before this window evaluated it",
               rule, path);
  // r: at this pair's separation
  if (any_r && slot_reads_r[slot]) return r_slot_logk(slot, rsq, ci, cj);
  // live counts: the reverse of an event reads the bond counts after it.
  // The candidates after it are not known without a new enumeration, so a
  // reverse that reads them is undefined (NaN)
  if (rev_nb && slot_counts[slot]) {
    if (slot_reads_nc[slot]) return NAN;
    std::string err;
    return count_slot_logk(slot, rev_nb, cnt_nc.data(), err);
  }
  return src_logk[slot];
}

/* ----------------------------------------------------------------------
   frozen geometric support of one SSA window.

   The union of the pair candidates (bonded at the window start, or
   admitted by some on row) and every pair of the exchange proximity
   graph.  The second part is what closes the candidate set: a bond made
   by an exchange can lie outside every on rule's support, and its off
   event must still be discovered immediately.  That pair is always in
   prox, because the exchange required it to be.
------------------------------------------------------------------------- */

void FixBondKinetic::ssa_build_support()
{
  ssa_pairs = cands;

  if (prox.empty()) return;

  std::unordered_set<PairKey, PairKeyHash> have;
  have.reserve(ssa_pairs.size() * 2 + 8);
  for (const Cand &cd : ssa_pairs) have.insert(pairkey(cd.tagmin, cd.tagmax));

  tagint *tag = atom->tag;
  const int nall = atom->nlocal + atom->nghost;

  for (int a = 0; a < nall && a < (int) prox.size(); a++) {
    for (const ProxNb &p : prox[a]) {
      const PairKey key = pairkey(tag[a], p.ptag);
      if (have.count(key)) continue;
      have.insert(key);

      // A pair already joined by a bond this fix does not manage must not
      // enter the support at all.  The live lists track managed bonds only,
      // so such a pair would look unbonded, an on row would propose a second
      // bond between the same two atoms, and the special-list surgery would
      // abort on a duplicate 1-2 entry.  The neighbor-list path of
      // enumerate_candidates already skips these through bonded_now; the
      // proximity graph does not, because it is built for exchange.
      {
        auto it = bonded_now.find(key);
        if (it != bonded_now.end() && !managed_btype[it->second]) continue;
      }

      Cand cd;
      cd.tagmin = MIN(tag[a], p.ptag);
      cd.tagmax = MAX(tag[a], p.ptag);
      cd.i = atom->map(cd.tagmin);
      cd.jslot = atom->map(cd.tagmax);
      if (cd.i < 0 || cd.jslot < 0) continue;
      cd.j = domain->closest_image(cd.i, cd.jslot);
      cd.rsq = p.rsq;
      cd.bond_bt = 0;      // resolved live, from the bond that is there
      cd.tension = 0.0;    // recomputed per event with the live bond type
      if (cos_need()) pair_cos(cd.tagmin, cd.tagmax, cd.cos_lo, cd.cos_hi);
      ssa_pairs.push_back(cd);
    }
  }
}

/* ----------------------------------------------------------------------
   every eligible event of the live topology, with its accepted rate
   h = k * a.  Only events this rank canonically owns are listed: the
   owner is the rank holding the smallest participating atom ID.
------------------------------------------------------------------------- */

/* ----------------------------------------------------------------------
   One block header per SSA enumeration: the reaction state about to be
   enumerated, keyed by its managed bond set.  The H lines that follow it
   are that state's eligible events with their accepted rates, which is
   what the offline detailed-balance diagnostic consumes.

   Serial only, and refused otherwise at setup: the H lines are written by
   the rank that owns each event, so on several ranks one file would
   interleave partial states.
------------------------------------------------------------------------- */

void FixBondKinetic::write_eqdump()
{
  if (!eqdumpfp) return;

  std::vector<std::string> edges;
  const int nlocal = atom->nlocal;
  tagint *tag = atom->tag;
  for (int i = 0; i < nlocal; i++)
    for (int m = 0; m < live_np[i]; m++) {
      if (!managed_btype[live_bt[i][m]]) continue;
      const tagint a = tag[i], b = live_tag[i][m];
      if (a >= b) continue;    // record each edge once
      edges.push_back(std::to_string((long long) a) + "-" +
                      std::to_string((long long) b) + ":" +
                      std::to_string(live_bt[i][m]));
    }
  std::sort(edges.begin(), edges.end());

  std::string key;
  for (size_t e = 0; e < edges.size(); e++) key += (e ? "," : "") + edges[e];
  if (key.empty()) key = "-";

  eq_lines.clear();
  eqdump_block++;
  fprintf(eqdumpfp, "S " BIGINT_FORMAT " " BIGINT_FORMAT " %.17g %s\n",
          eqdump_block, update->ntimestep, kB * t_target, key.c_str());
}

/* ---------------------------------------------------------------------- */

void FixBondKinetic::ssa_enumerate()
{
  ssa_events.clear();
  write_eqdump();

  const int nlocal = atom->nlocal;
  int *type = atom->type;

  auto owns = [&](tagint tmin) {
    const int m = atom->map(tmin);
    return (m >= 0 && m < nlocal);
  };

  auto live_find = [&](int slot, tagint ptag) {
    for (int m = 0; m < live_np[slot]; m++)
      if (live_tag[slot][m] == ptag) return m;
    return -1;
  };

  static const char *kindname[] = {"on", "off", "exch", "conv", "swap2"};

  // newtype: the pair energy of the type change of one candidate, at the
  // current types, after its topology change.  Its rate needs it under
  // metropolis and in mode equilibrium, whose dPhi it enters, and the
  // eqdump reports the full dU; otherwise only the executed event's dU is
  // formed, by run_ssa()
  const bool tc_need =
      tc_on && tc_energy && (mode == MODE_METROPOLIS || mode == MODE_EQUIL || eqdumpfp);
  auto tcterm = [&](int rule, int channel, int n, const int *slots, const tagint *tags,
                    int nedit, const tagint *ea, const tagint *eb, const int *es) -> double {
    if (!tc_need) return 0.0;
    int told[4], tnew[4];
    for (int b = 0; b < n; b++) told[b] = type[slots[b]];
    tc_map_event(rule, channel, n, told, tnew);
    return tc_event_energy(n, slots, tags, told, tnew, type, nedit, ea, eb, es);
  };
  // declared angle, dihedral and improper terms of one candidate, from the
  // live graph, under the same condition, chained from a participant this
  // rank owns (the owner of the smallest tag enumerates the candidate)
  const bool term_need = term_on && (mode == MODE_METROPOLIS || mode == MODE_EQUIL || eqdumpfp);
  auto termterm = [&](int nte, const TermEdit *ted) -> double {
    if (!term_need) return 0.0;
    tagint tg[8];
    for (int e = 0; e < nte; e++) {
      tg[2 * e] = ted[e].a;
      tg[2 * e + 1] = ted[e].b;
    }
    return term_delta(TV_LIVE, nte, ted, term_anchor(2 * nte, tg));
  };

  // one eligible event, with its rate formed in log space.  dg is the
  // offset part of dPhi in mode equilibrium: +g_b for a formation, -g_b for
  // a dissociation, g_to - g_from for a conversion, 0 for either exchange
  // (one edge of the type in, one out), each plus the count offsets of
  // gcount where a move changes a count.  bt2 is the destination type of a
  // conversion and 0 otherwise.
  // catalyst and coop: the multiplier of the event being pushed, set by the
  // caller with log F already inside logk, and its log
  double push_fmod = 1.0;
  // the dU the Metropolis test reads under accept bond: the bond terms of
  // the event being pushed, set by every caller
  double push_dua = 0.0;
  auto withF = [&](const Channel &ch, double f, double logk) {
    push_fmod = f;
    (void) ch;
    return (f != 1.0) ? logk + log(f) : logk;
  };
  auto push = [&](int channel, int rule, int path, int cidx, int bt, int bt2, tagint t1,
                  tagint t2, tagint t3, tagint t4, double logk, double du, double dg,
                  double T, double tension) {
    // mode equilibrium: an inhibitor's F = 0 is the same on the reverse, so
    // the move and its reverse leave the support together, before the
    // numerical-domain check would read the zero as an underflow
    if (mode == MODE_EQUIL && push_fmod == 0.0) return;
    // direct mode: the supplied rate IS the final rate, so there is no
    // acceptance factor at all.  gate mode has a = 1 by construction.
    double loga = 0.0;
    double dphi = du;          // free-energy increment; equals dU outside equilibrium mode
    double logh_rev = 0.0;     // equilibrium mode: the reverse of this move
    const double dacc = (accept_mode == ACCEPT_BOND) ? push_dua : du;
    if (mode == MODE_METROPOLIS && dacc > 0.0) loga = -dacc / (kB * acc_temp(T));
    if (mode == MODE_EQUIL) {
      // Metropolis on Phi = U + sum_b g_b N_b rather than on U, with the
      // common attempt scale nu already sitting in logk.  du is
      // antisymmetric between a move and its reverse and so is dg, so dphi
      // is too, which is exactly what makes log h_xy - log h_yx = -beta dPhi.
      dphi = du + dg;
      const double dlt = -dphi / (kB * T);
      if (!std::isfinite(dlt)) eq_flush();
      if (!std::isfinite(dlt))
        error->one(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic mode equilibrium: beta*dPhi is not finite for the {} "
                   "event of atoms {} {} (dU = {:.6g}, offset part = {:.6g}, T = {:.6g})",
                   kindname[channel], t1, t2, du, dg, T);
      loga = MIN(0.0, dlt);
      logh_rev = logk + MIN(0.0, -dlt);
    }
    const double logh = logk + loga;
    const double h = exp(logh);
    if (!std::isfinite(h)) eq_flush();
    if (!std::isfinite(h))
      error->one(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic ssa: accepted hazard is not representable (log h = {:.6g}) "
                 "for event kind {} rule {}",
                 logh, kindname[channel], rule);
    if (eqdumpfp) {
      int bf = 0, bto = 0;
      switch (channel) {
        case CHAN_ON: bto = bt; break;
        case CHAN_OFF: bf = bt; break;
        case CHAN_CONV: bf = bt; bto = bt2; break;
        // the types of t1-t2 and t1-t3, one value on a one-type rule
        case CHAN_SWAP2: bf = bt; bto = bt2; break;
        default: bf = bto = bt; break;
      }
      // the lines of a block are written sorted at its end, so that their
      // order does not depend on the order of enumeration
      char buf[512];
      snprintf(buf, sizeof(buf),
               "H " BIGINT_FORMAT " %s " TAGINT_FORMAT " " TAGINT_FORMAT " " TAGINT_FORMAT
               " " TAGINT_FORMAT " %d %d %.17g %.17g %.17g %.17g\n",
               eqdump_block, kindname[channel], t1, t2, t3, t4, bf, bto, logk, du, dphi, logh);
      eq_lines.push_back({channel, {t1, t2, t3, t4}, bf, bto, buf});
    }
    if (mode == MODE_EQUIL) {
      // Numerical domain of the construction.  The identity
      // log h_xy - log h_yx = -beta dPhi is proved in log space, but the
      // solver draws in linear arithmetic, so BOTH rates of the reciprocal
      // pair must be representable there; otherwise the generator actually
      // sampled is a different one, with one direction silently missing.
      // Required: a normal positive double (>= DBL_MIN).  A subnormal value
      // is representable but carries fewer mantissa bits, so it is excluded
      // as a precision restriction; that is not a claim that such a rate is
      // zero.  The pair is checked here, before scheduling, so the outcome
      // does not depend on whether the reverse state is ever visited.  The
      // H line above is written first so an export shows the offending edge.
      const double h_rev = exp(logh_rev);
      if (!(h >= DBL_MIN) || !(h_rev >= DBL_MIN) || !std::isfinite(h_rev)) {
        std::string who = fmt::format("{} {}", t1, t2);
        if (t3 != 0) who += fmt::format(" {}", t3);
        if (t4 != 0) who += fmt::format(" {}", t4);
        eq_flush();
        error->one(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic mode equilibrium: the reciprocal pair for the {} event "
                   "of atoms {} (rule {}) has log h_forward = {:.6g} and log h_reverse = "
                   "{:.6g} at dPhi/kT = {:.6g}; a required hazard below DBL_MIN = {:.3g} "
                   "lies outside the numerical domain of this mode.  This is a precision "
                   "restriction of the linear-arithmetic solver, not a statement that the "
                   "rate is zero; reduce the offsets or the energy scale, raise the inner "
                   "edge of the gate shell, where a bonded pair can sit at an unbonded energy "
                   "of hundreds of kT, or raise T",
                   kindname[channel], who, rule, logh, logh_rev, dphi / (kB * T), DBL_MIN);
      }
    }
    if (h <= 0.0) return;
    SsaEvent se;
    if (mode == MODE_EQUIL) {
      // log h_xy - log h_yx = -dPhi/kT by construction, which IS the
      // environment entropy production of the jump, in units of k_B
      se.sigma = logh - logh_rev;
      se.sigma_ok = 1;
    }
    se.channel = channel;
    se.rule = rule;
    se.path = path;
    se.cidx = cidx;
    se.bt = bt;
    se.t1 = t1;
    se.t2 = t2;
    se.t3 = t3;
    se.t4 = t4;
    se.bt2 = bt2;
    se.h = h;
    se.logh = logh;
    se.logk = logk;
    se.du = du;
    se.tension = tension;
    se.fmod = push_fmod;
    push_fmod = 1.0;
    ssa_events.push_back(se);
  };

  // per-site rules: every weight of this state, from every candidate
  // this rank holds, not only the ones it owns
  std::vector<double> site_fx, site_fs;
  if (site_pairs) {
    SiteView v;
    site_pair_prepass(ssa_pairs, v);
  }
  if (site_exch) site_exch_prepass(site_fx);
  if (site_swap2) site_swap2_prepass(site_fs);

  // ---- pair events: on, off and conversion ----

  for (int c = 0; c < (int) ssa_pairs.size(); c++) {
    const Cand &cd = ssa_pairs[c];
    if (!owns(cd.tagmin)) continue;

    const int mfound = live_find(cd.i, cd.tagmax);
    const bool bonded = (mfound >= 0);
    const double T = cand_temp(cd.i, cd.jslot);
    const int ci = live_np[cd.i];
    const int cj = live_np[cd.jslot];
    const int si = atom_state(cd.i);
    const int sj = atom_state(cd.jslot);

    if (bonded) {
      const int bt = live_bt[cd.i][mfound];

      // dissociation, if an off rule applies to the LIVE type
      const int row = find_off_row(bt, type[cd.i], type[cd.j], ci, cj, si, sj);
      if (row >= 0) {
        const Channel &ch = channels[row];
        // shared support: in equilibrium mode dissociation is gated by the
        // same shell as formation, so outside it detailed balance is 0 = 0
        if (!((mode == MODE_GATE || mode == MODE_EQUIL) &&
              !in_shell(ch, cd.rsq, type[cd.i], type[cd.j], cd.cos_lo, cd.cos_hi))) {
          // energies and tension at frozen coordinates, with the LIVE bond type
          double tension = 0.0;
          const double ebond = bond_energy(bt, cd.i, cd.j, cd.rsq, tension);
          const double epair = pair_du(cd.i, cd.j, type[cd.i], type[cd.j], cd.rsq, 1);
          double du = -(ebond + epair);
          if (tc_need) {
            const int sl[2] = {cd.i, cd.jslot};
            const tagint tg[2] = {cd.tagmin, cd.tagmax};
            const int es[1] = {-1};
            du += tcterm(row, CHAN_OFF, 2, sl, tg, 1, &cd.tagmin, &cd.tagmax, es);
          }
          {
            const TermEdit ted[1] = {{cd.tagmin, cd.tagmax, bt, 0}};
            du += termterm(1, ted);
          }
          // with gcount each end gives back the offset of its last bond
          const double dg = (mode == MODE_EQUIL) ? -(eq_g[bt] + eq_dstep(type[cd.i], ci - 1) +
                                                     eq_dstep(type[cd.j], cj - 1))
                                                 : 0.0;
          const double fo = mod_pair_F(ch, cd.tagmin, cd.tagmax, true);
          push_dua = -ebond;
          if (ch.site != SITE_NONE) {
            const int sl[2] = {cd.i, cd.jslot};
            push(CHAN_OFF, row, -1, c, bt, 0, cd.tagmin, cd.tagmax, 0, 0,
                 withF(ch, fo, site_logk(ch, row, 2, sl, &site_wp[2 * (size_t) c])), du, dg, T,
                 tension);
          } else if (ch.paths.empty()) {
            double oci, ocj;
            cand_cos(ch, -1, cd, oci, ocj);
            push(CHAN_OFF, row, -1, c, bt, 0, cd.tagmin, cd.tagmax, 0, 0,
                 withF(ch, fo, ssa_logk(ch, row, -1, T, tension, cd.rsq, oci, ocj)), du, dg, T,
                 tension);
          } else {
            double oci, ocj;
            cand_cos(ch, -1, cd, oci, ocj);
            // competing pathways carried as individually marked rates: the
            // total and the branch probabilities are the same as drawing one
            // clock at their sum and then selecting
            for (int q = 0; q < (int) ch.paths.size(); q++)
              push(CHAN_OFF, row, q, c, bt, 0, cd.tagmin, cd.tagmax, 0, 0,
                   withF(ch, fo, ssa_logk(ch, row, q, T, tension, cd.rsq, oci, ocj)), du, dg,
                   T, tension);
          }
        }
      }

      // conversion: every conv rule from the live type is an exit of its
      // own; no geometric support, and the reverse is the rule going back
      for (int q = 0; q < (int) channels.size(); q++) {
        const Channel &cv = channels[q];
        if (cv.ctype != CHAN_CONV || cv.btype != bt) continue;
        double tn;
        const double e_from = bond_energy(bt, cd.i, cd.j, cd.rsq, tn);
        const double e_to = bond_energy(cv.bt_to, cd.i, cd.j, cd.rsq, tn);
        double du = e_to - e_from;
        if (tc_need) {
          const int sl[2] = {cd.i, cd.jslot};
          const tagint tg[2] = {cd.tagmin, cd.tagmax};
          du += tcterm(q, CHAN_CONV, 2, sl, tg, 0, nullptr, nullptr, nullptr);
        }
        {
          // the terms through the bond take the new type's declaration
          const TermEdit ted[1] = {{cd.tagmin, cd.tagmax, bt, cv.bt_to}};
          du += termterm(1, ted);
        }
        const double dg = (mode == MODE_EQUIL) ? eq_g[cv.bt_to] - eq_g[bt] : 0.0;
        push_dua = du;
        double oci, ocj;
        cand_cos(cv, -1, cd, oci, ocj);
        push(CHAN_CONV, q, -1, c, bt, cv.bt_to, cd.tagmin, cd.tagmax, 0, 0,
             withF(cv, mod_pair_F(cv, cd.tagmin, cd.tagmax, true),
                   ssa_logk(cv, q, -1, T, 0.0, cd.rsq, oci, ocj)),
             du, dg, T, 0.0);
      }
    } else {
      // an unmanaged bond on this pair is permanent as far as this fix is
      // concerned, and the live lists cannot see it, so never propose a
      // second bond on top of it (see ssa_build_support)
      {
        auto it = bonded_now.find(pairkey(cd.tagmin, cd.tagmax));
        if (it != bonded_now.end() && !managed_btype[it->second]) continue;
      }
      int orient = 0;
      const int row = find_on_row(type[cd.i], type[cd.j], ci, cj, si, sj, orient);
      if (row < 0) continue;
      const Channel &ch = channels[row];
      if (!in_shell(ch, cd.rsq, type[cd.i], type[cd.j], cd.cos_lo, cd.cos_hi)) continue;
      const int capi = orient ? ch.jmaxbond : ch.imaxbond;
      const int capj = orient ? ch.imaxbond : ch.jmaxbond;
      if (!((capi == 0 || ci < capi) && (capj == 0 || cj < capj))) continue;

      double tension = 0.0;
      const double ebond = bond_energy(ch.btype, cd.i, cd.j, cd.rsq, tension);
      const double epair = pair_du(cd.i, cd.j, type[cd.i], type[cd.j], cd.rsq, 1);
      double du = ebond + epair;
      if (tc_need) {
        const int sl[2] = {cd.i, cd.jslot};
        const tagint tg[2] = {cd.tagmin, cd.tagmax};
        const int es[1] = {+1};
        du += tcterm(row, CHAN_ON, 2, sl, tg, 1, &cd.tagmin, &cd.tagmax, es);
      }
      {
        const TermEdit ted[1] = {{cd.tagmin, cd.tagmax, 0, ch.btype}};
        du += termterm(1, ted);
      }
      // with gcount each end adds the offset of its next bond
      const double dg = (mode == MODE_EQUIL) ? eq_g[ch.btype] + eq_dstep(type[cd.i], ci) +
                                                   eq_dstep(type[cd.j], cj)
                                             : 0.0;

      push_dua = ebond;
      const int sl[2] = {cd.i, cd.jslot};
      double oci, ocj;
      cand_cos(ch, orient, cd, oci, ocj);
      push(CHAN_ON, row, -1, c, ch.btype, 0, cd.tagmin, cd.tagmax, 0, 0,
           withF(ch, mod_pair_F(ch, cd.tagmin, cd.tagmax, true),
                 (ch.site != SITE_NONE) ? site_logk(ch, row, 2, sl, &site_wp[2 * (size_t) c])
                                        : ssa_logk(ch, row, -1, T, 0.0, cd.rsq, oci, ocj)),
           du, dg, T, tension);
    }
  }

  // ---- exchange events (xcands is rebuilt from live state by the caller) ----

  for (int e = 0; e < (int) xcands.size(); e++) {
    const ExchCand &xc = xcands[e];
    const tagint tmin3 = MIN(xc.taga, MIN(xc.tagb, xc.tagc));
    if (!owns(tmin3)) continue;

    const Channel &ch = channels[xc.chan];
    const double T = cand_temp(xc.ia, xc.ibslot, xc.icslot);

    double tension = 0.0;
    const double b_ac = bond_energy(xc.btype, xc.ia, xc.cgeom, xc.rsq_ac, tension);
    const double b_ab = bond_energy(xc.btype, xc.ia, xc.ibslot, xc.rsq_ab, tension);
    const double e_ac = b_ac + pair_du(xc.ia, xc.cgeom, type[xc.ia], type[xc.cgeom], xc.rsq_ac, 1);
    const double e_ab =
        b_ab + pair_du(xc.ia, xc.ibslot, type[xc.ia], type[xc.ibslot], xc.rsq_ab, 1);
    double du = e_ac - e_ab;
    push_dua = b_ac - b_ab;
    if (tc_need) {
      const int sl[3] = {xc.ia, xc.ibslot, xc.icslot};
      const tagint tg[3] = {xc.taga, xc.tagb, xc.tagc};
      const tagint ea[2] = {xc.taga, xc.taga}, eb[2] = {xc.tagb, xc.tagc};
      const int es[2] = {-1, +1};
      du += tcterm(xc.chan, CHAN_EXCH, 3, sl, tg, 2, ea, eb, es);
    }
    {
      const TermEdit ted[2] = {{xc.taga, xc.tagb, xc.btype, 0}, {xc.taga, xc.tagc, 0, xc.btype}};
      du += termterm(2, ted);
    }

    // one edge of the type in and one out, so the offset part is 0 unless
    // gcount weighs the attacker's next bond and the departing atom's
    // last one differently
    const double dgx = (mode == MODE_EQUIL && eq_dk_any)
        ? eq_dstep(type[xc.icslot], live_np[xc.icslot]) -
            eq_dstep(type[xc.ibslot], live_np[xc.ibslot] - 1)
        : 0.0;
    if (ch.site != SITE_NONE) {
      const int sl = (ch.site == SITE_KEEPER) ? xc.ia : xc.icslot;
      push(CHAN_EXCH, xc.chan, -1, e, xc.btype, 0, xc.taga, xc.tagb, xc.tagc, 0,
           withF(ch, site_fx[e], site_logk(ch, xc.chan, 1, &sl, &site_wx[e])), du, dgx, T, 0.0);
    } else
      push(CHAN_EXCH, xc.chan, -1, e, xc.btype, 0, xc.taga, xc.tagb, xc.tagc, 0,
           withF(ch, mod_exch_F(ch, xc.taga, xc.tagb, xc.tagc, true),
                 ssa_logk(ch, xc.chan, -1, T, 0.0)),
           du, dgx, T, 0.0);
  }

  // ---- two-bond exchange events (scands rebuilt by the caller too) ----

  for (int s = 0; s < (int) scands.size(); s++) {
    const Swap2Cand &sc = scands[s];
    if (!owns(sc.t1)) continue;    // t1 is the smallest of the four
    const Channel &ch = channels[sc.chan];
    const double T = cand_temp(sc.s1, sc.s2, sc.s3, sc.s4);
    double du = swap2_energy(sc);
    if (tc_need) {
      const int sl[4] = {sc.s1, sc.s2, sc.s3, sc.s4};
      const tagint tg[4] = {sc.t1, sc.t2, sc.t3, sc.t4};
      const tagint ea[4] = {sc.t1, sc.t3, sc.t1, sc.t2};
      const tagint eb[4] = {sc.t2, sc.t4, sc.t3, sc.t4};
      const int es[4] = {-1, -1, +1, +1};
      du += tcterm(sc.chan, CHAN_SWAP2, 4, sl, tg, 4, ea, eb, es);
    }
    {
      const TermEdit ted[4] = {{sc.t1, sc.t2, sc.bt12, 0},
                               {sc.t3, sc.t4, sc.bt34, 0},
                               {sc.t1, sc.t3, 0, sc.bt13},
                               {sc.t2, sc.t4, 0, sc.bt24}};
      du += termterm(4, ted);
    }
    const tagint t4[4] = {sc.t1, sc.t2, sc.t3, sc.t4};
    push_dua = (accept_mode == ACCEPT_BOND) ? swap2_bond_energy(sc) : du;
    if (ch.site != SITE_NONE) {
      const int sl[4] = {sc.s1, sc.s2, sc.s3, sc.s4};
      push(CHAN_SWAP2, sc.chan, -1, s, sc.bt12, sc.bt13, sc.t1, sc.t2, sc.t3, sc.t4,
           withF(ch, site_fs[s], site_logk(ch, sc.chan, 4, sl, &site_ws[4 * (size_t) s])), du,
           0.0, T, 0.0);
    } else
      push(CHAN_SWAP2, sc.chan, -1, s, sc.bt12, sc.bt13, sc.t1, sc.t2, sc.t3, sc.t4,
           withF(ch, mod_swap2_F(ch, t4, true), ssa_logk(ch, sc.chan, -1, T, 0.0)), du, 0.0, T,
           0.0);
  }

  eq_flush();
}

/* ----------------------------------------------------------------------
   the eqdump block's H lines, by kind, then by the ids and bond types.
   Called at the end of an ssa enumeration, and before an error stops one,
   so that the lines enumerated before the stop are written.  The
   reciprocal-pair error of mode equilibrium comes after its line is queued,
   so an export shows that edge; the other two (beta*dPhi not finite, an
   accepted rate not representable) check the edge before it is queued, and
   it is not written
------------------------------------------------------------------------- */

void FixBondKinetic::eq_flush()
{
  if (!eqdumpfp) return;
  std::sort(eq_lines.begin(), eq_lines.end(), [](const EqLine &a, const EqLine &b) {
    if (a.ch != b.ch) return a.ch < b.ch;
    for (int k = 0; k < 4; k++)
      if (a.t[k] != b.t[k]) return a.t[k] < b.t[k];
    if (a.bf != b.bf) return a.bf < b.bf;
    return a.bto < b.bto;
  });
  for (const EqLine &e : eq_lines) fputs(e.s.c_str(), eqdumpfp);
  eq_lines.clear();
  fflush(eqdumpfp);
}

/* ----------------------------------------------------------------------
   the SSA reaction loop.

   At frozen positions, rate temperatures and external state, this samples
   the specified reaction Markov process exactly: every eligible event
   carries its accepted rate h = k * a, the waiting time is exponential
   with the total H, and the event is selected with probability h / H.
   Topology is live, so candidates and rates are rebuilt after every
   event and an atom may react any number of times.

   Deliberately absent: a second acceptance draw, a one-event-per-atom
   lock, a conflict filter, and ratecap truncation.  Rank 0 draws and
   selects from the identity-sorted global event list, so the trajectory
   does not depend on the number of ranks.
------------------------------------------------------------------------- */

namespace {
  // POD gathered across ranks: full-width participant IDs, never a hash.
  // logh and logk travel with the event so the rxlog can report the rates
  // the selection actually used, on the rank that ends up writing the line.
  struct SsaPack {
    double h, logh, logk;
    double sigma;
    double fmod;    // the catalyst and coop multiplier inside logk
    tagint t1, t2, t3, t4;
    int channel, rule, path, bt, bt2, sigma_ok;
  };
  struct SsaBcast {
    double dseg;
    SsaPack win;
    int status;    // 0 = execute win, 1 = window finished
  };
}    // namespace

void FixBondKinetic::run_ssa(double window)
{
  const int nall = atom->nlocal + atom->nghost;
  const bigint step = update->ntimestep;
  const int nprocs = comm->nprocs;
  const int me = comm->me;

  // live in-window bond state, as in the subcycle solver.  Every rank
  // applies every executed event to the copies it holds, so all ranks
  // enumerate later events against the same topology.

  const int bpa = MAX(1, atom->bond_per_atom);
  for (int i = 0; i < nall; i++) {
    live_np[i] = 0;
    for (int m = 0; m < npartner[i]; m++) {
      if (!managed_btype[partner_btype[i][m]]) continue;
      live_tag[i][live_np[i]] = partner_tag[i][m];
      live_bt[i][live_np[i]] = partner_btype[i][m];
      live_np[i]++;
    }
  }

  auto live_find = [&](int slot, tagint ptag) {
    for (int m = 0; m < live_np[slot]; m++)
      if (live_tag[slot][m] == ptag) return m;
    return -1;
  };
  auto live_add = [&](int slot, tagint ptag, int bt) {
    if (live_find(slot, ptag) >= 0) return;
    if (live_np[slot] == bpa_alloc)
      error->one(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic partner list overflow: an event at step {} would give "
                 "atom {} more than {} managed bonds, the bonds per atom this run "
                 "allocates.  Raise extra/bond/per/atom in read_data or create_box",
                 update->ntimestep, atom->tag[slot], bpa);
    live_tag[slot][live_np[slot]] = ptag;
    live_bt[slot][live_np[slot]] = bt;
    live_np[slot]++;
  };
  auto live_remove = [&](int slot, tagint ptag) {
    const int m = live_find(slot, ptag);
    if (m < 0) return;
    for (int q = m; q < live_np[slot] - 1; q++) {
      live_tag[slot][q] = live_tag[slot][q + 1];
      live_bt[slot][q] = live_bt[slot][q + 1];
    }
    live_np[slot]--;
  };

  ssa_build_support();

  ssa_expo.assign(npathslot, 0.0);
  ssa_kexpo.assign(npathslot, 0.0);
  ssa_cexpo.assign(npathslot, 0.0);
  ssa_klogmax.assign(npathslot, -BIG);

  double s = 0.0;
  bigint nev_window = 0;
  uint64_t draw = 0;

  std::vector<SsaPack> mine, allev;
  std::vector<int> bcnt(nprocs), bdsp(nprocs), cnt(nprocs);

  bool need_refresh = false;

  while (true) {
    // Refresh ghost copies of the live bond state from their owners, exactly
    // as the subcycle solver does between subcycles.  Replaying the
    // broadcast event locally is not enough: a rank that holds one
    // participant as a ghost but cannot see the other skips the local
    // update and then carries a stale coordination into the rates of
    // events it owns itself.  Both owners of an event can always apply it
    // (setup enforces r2 <= commcut and 2*rc <= commcut), so the owned
    // copies are authoritative and this makes every ghost agree with them.
    if (need_refresh) {
      commflag = 4;
      comm->forward_comm(this);
      need_refresh = false;
    }
    // the molecule filter: exact, labelled again after every event
    mol_label();

    build_exch_candidates();
    build_swap2_candidates();
    residence_capture();
    // live counts: every enumeration reads the counts of its state
    if (any_count) {
      count_live(ssa_pairs);
      count_slots_eval();
    }
    ssa_enumerate();

    // local accepted-rate total and the per-pathway integrands

    const int nmine = (int) ssa_events.size();
    mine.resize(nmine);
    for (int e = 0; e < nmine; e++) {
      const SsaEvent &se = ssa_events[e];
      mine[e] = {se.h,    se.logh, se.logk, se.sigma, se.fmod, se.t1,  se.t2,
                 se.t3,   se.t4,   se.channel, se.rule, se.path, se.bt,
                 se.bt2, se.sigma_ok};
    }

    // gather every owned event to rank 0 (this reference implementation
    // synchronizes on every event; an efficient distributed queue is out
    // of scope)

    MPI_Allgather(&nmine, 1, MPI_INT, cnt.data(), 1, MPI_INT, world);
    int total = 0;
    for (int p = 0; p < nprocs; p++) {
      bdsp[p] = total * (int) sizeof(SsaPack);
      bcnt[p] = cnt[p] * (int) sizeof(SsaPack);
      total += cnt[p];
    }
    if (me == 0) allev.resize(total);
    MPI_Gatherv(mine.data(), nmine * (int) sizeof(SsaPack), MPI_BYTE,
                (me == 0) ? allev.data() : nullptr, bcnt.data(), bdsp.data(), MPI_BYTE, 0,
                world);

    SsaBcast bc;
    bc.status = 1;
    bc.dseg = window - s;
    memset(&bc.win, 0, sizeof(SsaPack));

    if (me == 0) {
      // canonical order: kind, rule, pathway, then participants
      std::sort(allev.begin(), allev.end(), [](const SsaPack &a, const SsaPack &b) {
        if (a.channel != b.channel) return a.channel < b.channel;
        if (a.rule != b.rule) return a.rule < b.rule;
        if (a.path != b.path) return a.path < b.path;
        if (a.t1 != b.t1) return a.t1 < b.t1;
        if (a.t2 != b.t2) return a.t2 < b.t2;
        if (a.t3 != b.t3) return a.t3 < b.t3;
        if (a.t4 != b.t4) return a.t4 < b.t4;
        // the two assignments of one matching of a swap2 rule of two bond
        // types tie on everything above.  No other two events do
        if (a.bt != b.bt) return a.bt < b.bt;
        return a.bt2 < b.bt2;
      });

      double H = 0.0;
      for (const SsaPack &p : allev) H += p.h;
      const double remaining = window - s;

      if (total == 0 || H <= 0.0) {
        bc.status = 1;
        bc.dseg = remaining;
      } else if (!std::isfinite(H)) {
        error->one(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic ssa: total accepted hazard is not representable "
                   "({} events)",
                   total);
      } else {
        double u[4];
        CounterRNG::ssa_uniforms((uint64_t) step, draw, rngseed, u);
        const double ds = -log(u[0]) / H;
        if (!(ds > 0.0))
          error->one(FLERR, Error::NOLASTLINE,
                     "Fix bond/kinetic ssa: reaction time stopped advancing (H = {:.6g})", H);
        if (ds >= remaining) {
          bc.status = 1;
          bc.dseg = remaining;
        } else {
          bc.status = 0;
          bc.dseg = ds;
          const double target = u[1] * H;
          double acc = 0.0;
          int pick = total - 1;
          for (int q = 0; q < total; q++) {
            acc += allev[q].h;
            if (target < acc) {
              pick = q;
              break;
            }
          }
          bc.win = allev[pick];
        }
      }
    }
    draw++;
    MPI_Bcast(&bc, sizeof(SsaBcast), MPI_BYTE, 0, world);

    // exposure over the segment just traversed, including segments with no
    // event and the final tail after the last one

    for (const SsaEvent &se : ssa_events) {
      const int sl = pathslot(se.rule, se.path);
      ssa_expo[sl] += se.h * bc.dseg;
      const double kin = exp(se.logk);
      ssa_kexpo[sl] += kin * bc.dseg;
      ssa_klogmax[sl] = MAX(ssa_klogmax[sl], se.logk);
      ssa_cexpo[sl] += bc.dseg;
    }

    s += bc.dseg;
    if (bc.status == 1) break;

    // ---- execute the selected event on every rank that holds its atoms ----

    nev_window++;
    if (nev_window > maxevents)
      error->one(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic ssa exceeded maxevents ({}) in one window at step {}; "
                 "reduce rates, Nevery or dt, or raise maxevents after checking the model",
                 maxevents, step);

    const SsaPack &w = bc.win;
    Event ev;
    ev.tau = s;
    ev.soffset = s;
    ev.isub = (int) nev_window;
    ev.channel = w.channel;
    ev.tag1 = w.t1;
    ev.tag2 = w.t2;
    ev.tag3 = w.t3;
    ev.tag4 = w.t4;
    ev.rule = w.rule;
    ev.path = w.path;
    ev.loghaz = w.logk;     // log of the input (proposal) rate
    ev.logacc = w.logh;     // log of the accepted rate h = k * a
    ev.sigma = w.sigma;
    ev.sigma_ok = w.sigma_ok;
    ev.fmod = w.fmod;
    ev.has_mod = (w.rule >= 0 && channels[w.rule].has_mod()) ? 1 : 0;

    // read around an owned member of the pair: the counting rank of an exch
    // owns the smallest tag, which need not be the keeper
    auto rsq_of = [&](int si, int sj) { return pair_rsq(atom->tag[si], atom->tag[sj]); };

    if (w.channel == CHAN_EXCH) {
      const int ia = atom->map(w.t1);
      const int ib = atom->map(w.t2);
      const int ic = atom->map(w.t3);
      const tagint tmin3 = MIN(w.t1, MIN(w.t2, w.t3));
      const int owner3 = atom->map(tmin3);
      const bool counted = (owner3 >= 0 && owner3 < atom->nlocal);
      ev.bt_from = ev.bt_to = w.bt;

      if (ia >= 0 && ib >= 0 && ic >= 0) {
        ExchCand xc;
        xc.taga = w.t1;
        xc.tagb = w.t2;
        xc.tagc = w.t3;
        xc.ia = ia;
        xc.ibslot = ib;
        xc.icslot = ic;
        xc.cgeom = domain->closest_image(ia, ic);
        xc.chan = w.rule;
        xc.btype = w.bt;
        xc.rsq_ac = rsq_of(ia, ic);
        xc.rsq_ab = rsq_of(ia, ib);
        xc.k = 0.0;

        double tension = 0.0;
        int *type = atom->type;
        const int cg = xc.cgeom;
        const int bg = domain->closest_image(ia, ib);
        const double e_ac = bond_energy(w.bt, ia, cg, xc.rsq_ac, tension) +
            pair_du(ia, cg, type[ia], type[cg], xc.rsq_ac, 1);
        const double e_ab = bond_energy(w.bt, ia, bg, xc.rsq_ab, tension) +
            pair_du(ia, bg, type[ia], type[bg], xc.rsq_ab, 1);
        ev.du = e_ac - e_ab;
        ev.temp = cand_temp(ia, ib, ic);

        // newtype: computed by the rank that counts the event, at the types
        // every rank holds after the last refresh; applied on the owners
        const int x_slot[3] = {ia, ib, ic};
        const tagint x_tag[3] = {w.t1, w.t2, w.t3};
        int x_old[3] = {type[ia], type[ib], type[ic]}, x_new[3];
        if (tc_on) {
          tc_map_event(w.rule, CHAN_EXCH, 3, x_old, x_new);
          if (counted) {
            const tagint ea[2] = {w.t1, w.t1}, eb[2] = {w.t2, w.t3};
            const int es[2] = {-1, +1};
            ev.du += tc_event_energy(3, x_slot, x_tag, x_old, x_new, type, 2, ea, eb, es);
          }
        }
        // declared terms, from the live graph every rank holds after the refresh
        if (term_on && counted) {
          TermEdit ted[4];
          const int nte = term_event_edits(ev, ted);
          ev.du += term_delta(TV_LIVE, nte, ted, term_anchor(3, x_tag));
        }

        execute_exch(xc, ev);
        if (tc_on) tc_apply(ev, 3, x_slot, x_tag, x_old, x_new, w.rule, CHAN_EXCH);
        live_remove(ia, w.t2);
        live_remove(ib, w.t1);
        live_add(ia, w.t3, w.bt);
        live_add(ic, w.t1, w.bt);
        changedflag[ia] = changedflag[ib] = changedflag[ic] = 1.0;
      }
      n_executed_window++;
      if (counted) {
        nexch_total++;
        du_local += ev.du;
        path_count[pathslot(w.rule, w.path)]++;
        accumulate_sigma(ev);
        events.push_back(ev);
      }
    } else if (w.channel == CHAN_SWAP2) {
      const int s1 = atom->map(w.t1), s2 = atom->map(w.t2);
      const int s3 = atom->map(w.t3), s4 = atom->map(w.t4);
      const int owner4 = atom->map(w.t1);    // t1 is the smallest of the four
      const bool counted = (owner4 >= 0 && owner4 < atom->nlocal);
      ev.bt_from = w.bt;
      ev.bt_to = w.bt2;
      const bool have_all = (s1 >= 0 && s2 >= 0 && s3 >= 0 && s4 >= 0);
      // a rank that OWNS a participant must see all four (setup enforces
      // 2 rc <= commcut); a rank that only hosts ghosts skips the event and
      // receives the owners' live state at the next refresh
      const bool owns_any = (s1 >= 0 && s1 < atom->nlocal) || (s2 >= 0 && s2 < atom->nlocal) ||
          (s3 >= 0 && s3 < atom->nlocal) || (s4 >= 0 && s4 < atom->nlocal);
      if (owns_any && !have_all)
        error->one(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic needs ghost atoms from further away (swap2 event {} {} "
                   "{} {} at step {})",
                   w.t1, w.t2, w.t3, w.t4, update->ntimestep);
      if (have_all) {
        Swap2Cand sc;
        sc.t1 = w.t1;
        sc.t2 = w.t2;
        sc.t3 = w.t3;
        sc.t4 = w.t4;
        sc.s1 = s1;
        sc.s2 = s2;
        sc.s3 = s3;
        sc.s4 = s4;
        sc.chan = w.rule;
        sc.bt12 = w.bt;
        sc.bt34 = swap2_other(w.rule, w.bt);
        sc.bt13 = w.bt2;
        sc.bt24 = swap2_other(w.rule, w.bt2);
        sc.rsq_12 = rsq_of(s1, s2);
        sc.rsq_34 = rsq_of(s3, s4);
        sc.rsq_13 = rsq_of(s1, s3);
        sc.rsq_24 = rsq_of(s2, s4);
        sc.k = 0.0;
        ev.du = swap2_energy(sc);
        ev.temp = cand_temp(s1, s2, s3, s4);

        const int w_slot[4] = {s1, s2, s3, s4};
        const tagint w_tag[4] = {w.t1, w.t2, w.t3, w.t4};
        int *type = atom->type;
        int w_old[4] = {type[s1], type[s2], type[s3], type[s4]}, w_new[4];
        if (tc_on) {
          tc_map_event(w.rule, CHAN_SWAP2, 4, w_old, w_new);
          if (counted) {
            const tagint ea[4] = {w.t1, w.t3, w.t1, w.t2};
            const tagint eb[4] = {w.t2, w.t4, w.t3, w.t4};
            const int es[4] = {-1, -1, +1, +1};
            ev.du += tc_event_energy(4, w_slot, w_tag, w_old, w_new, type, 4, ea, eb, es);
          }
        }
        if (term_on && counted) {
          TermEdit ted[4];
          const int nte = term_event_edits(ev, ted);
          ev.du += term_delta(TV_LIVE, nte, ted, term_anchor(4, w_tag));
        }

        execute_swap2(sc, ev);
        if (tc_on) tc_apply(ev, 4, w_slot, w_tag, w_old, w_new, w.rule, CHAN_SWAP2);
        live_remove(s1, w.t2);
        live_remove(s2, w.t1);
        live_remove(s3, w.t4);
        live_remove(s4, w.t3);
        live_add(s1, w.t3, sc.bt13);
        live_add(s3, w.t1, sc.bt13);
        live_add(s2, w.t4, sc.bt24);
        live_add(s4, w.t2, sc.bt24);
        changedflag[s1] = changedflag[s2] = changedflag[s3] = changedflag[s4] = 1.0;
      }
      n_executed_window++;
      if (counted) {
        nswap2_total++;
        du_local += ev.du;
        path_count[pathslot(w.rule, w.path)]++;
        accumulate_sigma(ev);
        events.push_back(ev);
      }
    } else if (w.channel == CHAN_CONV) {
      const int i = atom->map(w.t1);
      const int jslot = atom->map(w.t2);
      const int owner = atom->map(w.t1);
      const bool counted = (owner >= 0 && owner < atom->nlocal);
      ev.bt_from = w.bt;
      ev.bt_to = w.bt2;

      if (i >= 0 && jslot >= 0) {
        Cand cd;
        cd.tagmin = w.t1;
        cd.tagmax = w.t2;
        cd.i = i;
        cd.jslot = jslot;
        cd.j = domain->closest_image(i, jslot);
        cd.bond_bt = w.bt;
        cd.rsq = rsq_of(i, jslot);
        cd.tension = 0.0;

        double tn;
        const double e_from = bond_energy(w.bt, i, cd.j, cd.rsq, tn);
        const double e_to = bond_energy(w.bt2, i, cd.j, cd.rsq, tn);
        ev.du = e_to - e_from;
        ev.temp = cand_temp(i, jslot);

        const int v_slot[2] = {i, jslot};
        const tagint v_tag[2] = {w.t1, w.t2};
        int v_old[2] = {atom->type[i], atom->type[jslot]}, v_new[2];
        if (tc_on) {
          tc_map_event(w.rule, CHAN_CONV, 2, v_old, v_new);
          if (counted)
            ev.du += tc_event_energy(2, v_slot, v_tag, v_old, v_new, atom->type, 0, nullptr,
                                     nullptr, nullptr);
        }
        // the terms through the bond take the new type's declaration
        if (term_on && counted) {
          TermEdit ted[4];
          const int nte = term_event_edits(ev, ted);
          ev.du += term_delta(TV_LIVE, nte, ted, term_anchor(2, v_tag));
        }

        execute_conv(cd, w.bt, w.bt2, ev);
        if (tc_on) tc_apply(ev, 2, v_slot, v_tag, v_old, v_new, w.rule, CHAN_CONV);
        int m = live_find(i, w.t2);
        if (m >= 0) live_bt[i][m] = w.bt2;
        m = live_find(jslot, w.t1);
        if (m >= 0) live_bt[jslot][m] = w.bt2;
        // connectivity is unchanged: no special-list rebuild is needed
      }
      n_executed_window++;
      if (counted) {
        nconv_total++;
        du_local += ev.du;
        path_count[pathslot(w.rule, w.path)]++;
        accumulate_sigma(ev);
        events.push_back(ev);
      }
    } else {
      const int i = atom->map(w.t1);
      const int jslot = atom->map(w.t2);
      const int owner = atom->map(w.t1);
      const bool counted = (owner >= 0 && owner < atom->nlocal);
      if (w.channel == CHAN_ON) ev.bt_to = w.bt;
      else ev.bt_from = w.bt;

      if (i >= 0 && jslot >= 0) {
        Cand cd;
        cd.tagmin = w.t1;
        cd.tagmax = w.t2;
        cd.i = i;
        cd.jslot = jslot;
        cd.j = domain->closest_image(i, jslot);
        cd.bond_bt = w.bt;
        cd.rsq = rsq_of(i, jslot);
        cd.tension = 0.0;

        int *type = atom->type;
        double tension = 0.0;
        const double ebond = bond_energy(w.bt, i, cd.j, cd.rsq, tension);
        const double epair = pair_du(i, cd.j, type[i], type[cd.j], cd.rsq, 1);
        ev.du = (w.channel == CHAN_ON) ? (ebond + epair) : -(ebond + epair);
        ev.tension = tension;
        ev.temp = cand_temp(i, jslot);

        const int p_slot[2] = {i, jslot};
        const tagint p_tag[2] = {w.t1, w.t2};
        int p_old[2] = {type[i], type[jslot]}, p_new[2];
        if (tc_on) {
          tc_map_event(w.rule, w.channel, 2, p_old, p_new);
          if (counted) {
            const int es[1] = {(w.channel == CHAN_ON) ? +1 : -1};
            ev.du += tc_event_energy(2, p_slot, p_tag, p_old, p_new, type, 1, &w.t1, &w.t2,
                                     es);
          }
        }
        if (term_on && counted) {
          TermEdit ted[4];
          const int nte = term_event_edits(ev, ted);
          ev.du += term_delta(TV_LIVE, nte, ted, term_anchor(2, p_tag));
        }

        if (w.channel == CHAN_ON) {
          execute_on(cd, w.bt, ev);
          live_add(i, w.t2, w.bt);
          live_add(jslot, w.t1, w.bt);
        } else {
          execute_off(cd, ev);
          live_remove(i, w.t2);
          live_remove(jslot, w.t1);
        }
        if (tc_on) tc_apply(ev, 2, p_slot, p_tag, p_old, p_new, w.rule, w.channel);
        changedflag[i] = changedflag[jslot] = 1.0;
      }
      n_executed_window++;
      if (counted) {
        if (w.channel == CHAN_ON) non_total++;
        else noff_total++;
        du_local += ev.du;
        path_count[pathslot(w.rule, w.path)]++;
        accumulate_sigma(ev);
        events.push_back(ev);
      }
    }

    // the topology just changed, so ghost live state must be re-synchronized
    // from its owners before the next enumeration
    need_refresh = true;
  }

  ssa_nevents_total += nev_window;
  ssa_time_local = s;
}

/* ----------------------------------------------------------------------
   topology mutation: create the bond (owned copies only)
------------------------------------------------------------------------- */

void FixBondKinetic::execute_on(const Cand &cd, int btype, Event & /*ev*/)
{
  const int nlocal = atom->nlocal;
  const int newton_bond = force->newton_bond;

  // sides in (tagmin, tagmax) order with their map-resolved (owned) indices

  const int aidx[2] = {cd.i, cd.jslot};
  const tagint atag[2] = {cd.tagmin, cd.tagmax};

  for (int side = 0; side < 2; side++) {
    const int a = aidx[side];
    const tagint btag = atag[1 - side];
    if (a >= nlocal) continue;
    // with newton_bond on, the bond is stored once, on the tagmin atom
    const bool store = (!newton_bond) || (side == 0);
    if (store) {
      if (atom->num_bond[a] == atom->bond_per_atom)
        error->one(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic: the new bond of atoms {} and {} at step {} would make "
                   "atom {} store more than {} bonds, the bonds per atom this run "
                   "allocates.  Raise extra/bond/per/atom in read_data or create_box",
                   cd.tagmin, cd.tagmax, update->ntimestep, atom->tag[a],
                   atom->bond_per_atom);
      atom->bond_type[a][atom->num_bond[a]] = btype;
      atom->bond_atom[a][atom->num_bond[a]] = btag;
      atom->num_bond[a]++;
    }
    special_insert(a, btag);
  }
}

/* ----------------------------------------------------------------------
   topology mutation: delete the bond (owned copies only)
------------------------------------------------------------------------- */

void FixBondKinetic::execute_off(const Cand &cd, Event & /*ev*/)
{
  const int nlocal = atom->nlocal;

  auto histories = modify->get_fix_by_style("BOND_HISTORY");
  const int n_histories = (int) histories.size();

  const int aidx[2] = {cd.i, cd.jslot};
  const tagint atag[2] = {cd.tagmin, cd.tagmax};

  for (int side = 0; side < 2; side++) {
    const int a = aidx[side];
    const tagint btag = atag[1 - side];
    if (a >= nlocal) continue;

    int *num_bond = atom->num_bond;
    for (int m = 0; m < num_bond[a]; m++) {
      if (atom->bond_atom[a][m] != btag) continue;
      for (int k = m; k < num_bond[a] - 1; k++) {
        atom->bond_atom[a][k] = atom->bond_atom[a][k + 1];
        atom->bond_type[a][k] = atom->bond_type[a][k + 1];
        if (n_histories > 0)
          for (auto &ihistory : histories)
            dynamic_cast<FixBondHistory *>(ihistory)->shift_history(a, k, k + 1);
      }
      if (n_histories > 0)
        for (auto &ihistory : histories)
          dynamic_cast<FixBondHistory *>(ihistory)->delete_history(a, num_bond[a] - 1);
      num_bond[a]--;
      break;
    }
    special_remove(a, btag);
  }
}

/* ----------------------------------------------------------------------
   topology mutation: A-B + C -> A-C + B, conserving the bond count
------------------------------------------------------------------------- */

void FixBondKinetic::execute_exch(const ExchCand &xc, Event & /*ev*/)
{
  const int nlocal = atom->nlocal;
  const int newton_bond = force->newton_bond;

  auto histories = modify->get_fix_by_style("BOND_HISTORY");
  const int n_histories = (int) histories.size();

  // remove the A-B bond record wherever an owned copy stores it

  {
    const int aidx[2] = {xc.ia, xc.ibslot};
    const tagint atag[2] = {xc.taga, xc.tagb};
    for (int side = 0; side < 2; side++) {
      const int a = aidx[side];
      const tagint btag = atag[1 - side];
      if (a >= nlocal) continue;
      int *num_bond = atom->num_bond;
      for (int m = 0; m < num_bond[a]; m++) {
        if (atom->bond_atom[a][m] != btag) continue;
        for (int q = m; q < num_bond[a] - 1; q++) {
          atom->bond_atom[a][q] = atom->bond_atom[a][q + 1];
          atom->bond_type[a][q] = atom->bond_type[a][q + 1];
          if (n_histories > 0)
            for (auto &ihistory : histories)
              dynamic_cast<FixBondHistory *>(ihistory)->shift_history(a, q, q + 1);
        }
        if (n_histories > 0)
          for (auto &ihistory : histories)
            dynamic_cast<FixBondHistory *>(ihistory)->delete_history(a, num_bond[a] - 1);
        num_bond[a]--;
        break;
      }
      special_remove(a, btag);
    }
  }

  // create the A-C bond (stored once on the smaller-tag atom with newton on)

  {
    const tagint tmin = MIN(xc.taga, xc.tagc);
    const int aidx[2] = {xc.ia, xc.icslot};
    const tagint atag[2] = {xc.taga, xc.tagc};
    for (int side = 0; side < 2; side++) {
      const int a = aidx[side];
      const tagint btag = atag[1 - side];
      if (a >= nlocal) continue;
      const bool store = (!newton_bond) || (atag[side] == tmin);
      if (store) {
        if (atom->num_bond[a] == atom->bond_per_atom)
          error->one(FLERR, Error::NOLASTLINE,
                     "Fix bond/kinetic: the bond exchange of atoms {} {} {} at step {} would "
                     "make atom {} store more than {} bonds, the bonds per atom this run "
                     "allocates.  Raise extra/bond/per/atom in read_data or create_box",
                     xc.taga, xc.tagb, xc.tagc, update->ntimestep, atom->tag[a],
                     atom->bond_per_atom);
        atom->bond_type[a][atom->num_bond[a]] = xc.btype;
        atom->bond_atom[a][atom->num_bond[a]] = btag;
        atom->num_bond[a]++;
      }
      special_insert(a, btag);
    }
  }
}

/* ----------------------------------------------------------------------
   one stored bond record on an owned copy: remove it wherever this copy
   holds it (a data-file bond may be stored on either atom), or append it
------------------------------------------------------------------------- */

void FixBondKinetic::remove_bond_record(int a, tagint btag)
{
  auto histories = modify->get_fix_by_style("BOND_HISTORY");
  const int n_histories = (int) histories.size();
  int *num_bond = atom->num_bond;
  for (int m = 0; m < num_bond[a]; m++) {
    if (atom->bond_atom[a][m] != btag) continue;
    for (int k = m; k < num_bond[a] - 1; k++) {
      atom->bond_atom[a][k] = atom->bond_atom[a][k + 1];
      atom->bond_type[a][k] = atom->bond_type[a][k + 1];
      if (n_histories > 0)
        for (auto &ihistory : histories)
          dynamic_cast<FixBondHistory *>(ihistory)->shift_history(a, k, k + 1);
    }
    if (n_histories > 0)
      for (auto &ihistory : histories)
        dynamic_cast<FixBondHistory *>(ihistory)->delete_history(a, num_bond[a] - 1);
    num_bond[a]--;
    break;
  }
}

void FixBondKinetic::add_bond_record(int a, tagint btag, int bt)
{
  // swap2 only, after execute_swap2() has checked every participant
  if (atom->num_bond[a] == atom->bond_per_atom)
    error->one(FLERR, Error::NOLASTLINE,
               "Fix bond/kinetic: a new bond at step {} would make atom {} store more than {} "
               "bonds, the bonds per atom this run allocates.  Raise extra/bond/per/atom in "
               "read_data or create_box",
               update->ntimestep, atom->tag[a], atom->bond_per_atom);
  atom->bond_type[a][atom->num_bond[a]] = bt;
  atom->bond_atom[a][atom->num_bond[a]] = btag;
  atom->num_bond[a]++;
}

/* ----------------------------------------------------------------------
   topology mutation: retype the stored bond record of an owned copy.  The
   connectivity and the special lists are untouched; the bond list the
   force evaluation reads is rebuilt at the reneighbouring that follows
   every window with an event.
------------------------------------------------------------------------- */

void FixBondKinetic::execute_conv(const Cand &cd, int bt_from, int bt_to, Event & /*ev*/)
{
  const int nlocal = atom->nlocal;
  const int aidx[2] = {cd.i, cd.jslot};
  const tagint atag[2] = {cd.tagmin, cd.tagmax};
  for (int side = 0; side < 2; side++) {
    const int a = aidx[side];
    if (a >= nlocal) continue;
    for (int m = 0; m < atom->num_bond[a]; m++)
      if (atom->bond_atom[a][m] == atag[1 - side] && atom->bond_type[a][m] == bt_from)
        atom->bond_type[a][m] = bt_to;
  }
}

/* ----------------------------------------------------------------------
   topology mutation: A-B + C-D -> A-C + B-D as one transaction.  Storage
   capacity is checked on every owned participant before anything is
   changed; then both edges are removed and both created, on the owned
   copies, with the 1-2 special lists following.  Bond and degree counts
   are conserved by construction.
------------------------------------------------------------------------- */

void FixBondKinetic::execute_swap2(const Swap2Cand &sc, Event & /*ev*/)
{
  const int nlocal = atom->nlocal;
  const int newton_bond = force->newton_bond;
  const int slots[4] = {sc.s1, sc.s2, sc.s3, sc.s4};
  const tagint tags[4] = {sc.t1, sc.t2, sc.t3, sc.t4};
  const int rem[2][2] = {{0, 1}, {2, 3}};    // removed edges
  const int add[2][2] = {{0, 2}, {1, 3}};    // created edges

  // will the owned copy of participant p store the created edge (p, q)?
  auto stores_new = [&](int p, int q) { return !newton_bond || tags[p] < tags[q]; };
  // does the owned copy of participant p hold the record of edge (p, q) now?
  auto holds = [&](int p, int q) {
    const int a = slots[p];
    for (int m = 0; m < atom->num_bond[a]; m++)
      if (atom->bond_atom[a][m] == tags[q]) return true;
    return false;
  };

  // validate before touching anything
  for (int p = 0; p < 4; p++) {
    const int a = slots[p];
    if (a >= nlocal) continue;
    int net = 0;
    for (int e = 0; e < 2; e++)
      for (int side = 0; side < 2; side++) {
        if (rem[e][side] == p && holds(p, rem[e][1 - side])) net--;
        if (add[e][side] == p && stores_new(p, add[e][1 - side])) net++;
      }
    if (atom->num_bond[a] + net > atom->bond_per_atom)
      error->one(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic: the swap2 event at step {} would make atom {} store more "
                 "than {} bonds, the bonds per atom this run allocates.  Raise "
                 "extra/bond/per/atom in read_data or create_box",
                 update->ntimestep, tags[p], atom->bond_per_atom);
    if (holds(p, add[0][0] == p ? add[0][1] : (add[0][1] == p ? add[0][0] : (add[1][0] == p ? add[1][1] : add[1][0]))))
      error->one(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic internal error: swap2 product pair already bonded on "
                 "atom {} at step {}",
                 tags[p], update->ntimestep);
  }

  // remove both edges, then create both; each owned participant loses one
  // 1-2 partner and gains one, so the special lists never overflow
  for (int e = 0; e < 2; e++)
    for (int side = 0; side < 2; side++) {
      const int p = rem[e][side], q = rem[e][1 - side];
      const int a = slots[p];
      if (a >= nlocal) continue;
      remove_bond_record(a, tags[q]);
      special_remove(a, tags[q]);
    }
  for (int e = 0; e < 2; e++)
    for (int side = 0; side < 2; side++) {
      const int p = add[e][side], q = add[e][1 - side];
      const int a = slots[p];
      if (a >= nlocal) continue;
      if (stores_new(p, q)) add_bond_record(a, tags[q], e == 0 ? sc.bt13 : sc.bt24);
      special_insert(a, tags[q]);
    }
}

/* ----------------------------------------------------------------------
   mode equilibrium, extended domain: the guarantee is stated for admissible
   graphs, so a run may not start from a managed bond between the wrong
   atom types or from a site carrying two managed bonds
------------------------------------------------------------------------- */

void FixBondKinetic::check_initial_graph()
{
  build_partner_lists();
  const int nlocal = atom->nlocal;
  tagint *tag = atom->tag;
  int *type = atom->type;
  int bad = 0;
  tagint bad_atom = 0, bad_partner = 0;
  for (int i = 0; i < nlocal && !bad; i++) {
    int nm = 0;
    for (int m = 0; m < npartner[i]; m++) {
      const int bt = partner_btype[i][m];
      if (!managed_btype[bt]) continue;
      nm++;
      const int j = atom->map(partner_tag[i][m]);
      const int tj = (j >= 0) ? type[j] : -1;
      const int ti = type[i];
      // with newtype a bonded site carries the bound type of its bond type
      const int pi = eq_tc ? eq_bnd_i[bt] : eq_itype;
      const int pj = eq_tc ? eq_bnd_j[bt] : eq_jtype;
      if (!((ti == pi && tj == pj) || (ti == pj && tj == pi))) {
        bad = 1;
        bad_atom = tag[i];
        bad_partner = partner_tag[i][m];
      }
    }
    if (nm > 1) {
      bad = 2;
      bad_atom = tag[i];
      bad_partner = nm;
    }
    // ...and an unbonded atom of a type that only bonded sites carry would
    // be a site whose type says it is bonded
    if (!bad && nm == 0 && eq_tc && eq_freeof[type[i]] > 0 && eq_freeof[type[i]] != type[i]) {
      bad = 3;
      bad_atom = tag[i];
      bad_partner = type[i];
    }
  }
  int badall = 0;
  MPI_Allreduce(&bad, &badall, 1, MPI_INT, MPI_MAX, world);
  if (badall) {
    tagint b[2] = {bad_atom, bad_partner}, ball[2];
    MPI_Allreduce(b, ball, 2, MPI_LMP_TAGINT, MPI_MAX, world);
    if (badall == 2)
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic mode equilibrium: atom {} carries {} managed bonds, but "
                 "the extended domain admits one managed bond per reactive site; the "
                 "initial bond graph is not admissible",
                 ball[0], ball[1]);
    if (badall == 3)
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic mode equilibrium with newtype: atom {} has type {}, which "
                 "only a site bonded by a managed bond carries, but it has no managed bond; "
                 "the initial types are not the function of the bond graph the rules keep",
                 ball[0], ball[1]);
    if (eq_tc)
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic mode equilibrium with newtype: the managed bond {} {} "
                 "joins atom types other than the bound types of its bond type, so the "
                 "initial types are not the function of the bond graph the rules keep",
                 ball[0], ball[1]);
    error->all(FLERR, Error::NOLASTLINE,
               "Fix bond/kinetic mode equilibrium: the managed bond {} {} joins atom types "
               "outside the reactive pair {} {}, so the initial bond graph is not "
               "admissible and the on rule could never have formed it",
               ball[0], ball[1], eq_itype, eq_jtype);
  }
}

/* ----------------------------------------------------------------------
   pair-energy part of the event dU: (special-weighted) - (full) pair
   energy, i.e. the change caused by the new 1-2 exclusion when a bond
   forms.  Sign flips for breaking is handled by the caller.
------------------------------------------------------------------------- */

double FixBondKinetic::pair_du(int i, int j, int itype, int jtype, double rsq,
                               int /*forming*/)
{
  if (force->pair == nullptr) return 0.0;
  if (rsq >= force->pair->cutsq[itype][jtype]) return 0.0;
  double ff;
  const double flj = force->special_lj[1];
  const double fcoul = force->special_coul[1];
  if (flj == 1.0 && fcoul == 1.0) return 0.0;
  (void) ff;
  // the pair LAMMPS computes when bonded minus when not: zero for an
  // excluded pair, and zero bonded when the 1-2 weights leave it out of the
  // lists
  return pair_energy_class(i, j, itype, jtype, rsq, 1) -
      pair_energy_class(i, j, itype, jtype, rsq, 0);
}

/* ----------------------------------------------------------------------
   newtype: the type a bead takes at an event.  By its old type on on,
   off, conv and swap2; by its role on exch.  Unnamed: unchanged
------------------------------------------------------------------------- */

int FixBondKinetic::nt_by_type(const Channel &ch, int t) const
{
  for (const auto &p : ch.newtype)
    if (p.first == t) return p.second;
  return t;
}

int FixBondKinetic::nt_by_role(const Channel &ch, int role, int t) const
{
  for (const auto &p : ch.newtype)
    if (p.first == role) return p.second;
  return t;
}

// the new types of the n beads of one event of rule `rule`.  exch beads
// come in the order keeper, departing, attacker
void FixBondKinetic::tc_map_event(int rule, int channel, int n, const int *oldt,
                                  int *newt) const
{
  const Channel &ch = channels[rule];
  static const int roles[3] = {NT_KEEPER, NT_DEPARTING, NT_ATTACKER};
  for (int b = 0; b < n; b++)
    newt[b] = (channel == CHAN_EXCH) ? nt_by_role(ch, roles[b], oldt[b])
                                     : nt_by_type(ch, oldt[b]);
}

/* ----------------------------------------------------------------------
   newtype: a binning of every owned and ghost atom at the frozen geometry
   of this window, with bins no smaller than the largest pair cutoff, so
   that the pair neighbourhood of any bead is in its own and the 26
   adjacent bins.  Ghost images are separate atoms here, as they are in
   the force evaluation.  Built once per window, only by a fix that
   computes the pair energy of a type change
------------------------------------------------------------------------- */

void FixBondKinetic::tc_build_bins()
{
  tc_bsize = 0.0;
  if (!tc_on || !tc_energy) return;
  const double cut = force->pair->cutforce;
  if (!(cut > 0.0)) return;
  const int nall = atom->nlocal + atom->nghost;
  double **x = atom->x;
  double hi[3];
  for (int d = 0; d < 3; d++) {
    tc_lo[d] = BIG;
    hi[d] = -BIG;
  }
  for (int i = 0; i < nall; i++)
    for (int d = 0; d < 3; d++) {
      tc_lo[d] = MIN(tc_lo[d], x[i][d]);
      hi[d] = MAX(hi[d], x[i][d]);
    }
  if (nall == 0)
    for (int d = 0; d < 3; d++) tc_lo[d] = hi[d] = 0.0;
  for (int d = 0; d < 3; d++) {
    const double ext = hi[d] - tc_lo[d];
    tc_nb[d] = MAX(1, (int) floor(ext / cut));
  }
  // a sparse view would make many empty bins: coarsen, never finer than cut
  const double limit = 8.0 * nall + 64.0;
  while ((double) tc_nb[0] * tc_nb[1] * tc_nb[2] > limit) {
    int d = 0;
    if (tc_nb[1] > tc_nb[d]) d = 1;
    if (tc_nb[2] > tc_nb[d]) d = 2;
    tc_nb[d] = MAX(1, (tc_nb[d] + 1) / 2);
  }
  for (int d = 0; d < 3; d++) {
    const double ext = hi[d] - tc_lo[d];
    tc_binv[d] = (ext > 0.0) ? tc_nb[d] / ext : 0.0;
  }
  tc_head.assign((size_t) tc_nb[0] * tc_nb[1] * tc_nb[2], -1);
  tc_next.assign(nall, -1);
  for (int i = 0; i < nall; i++) {
    int c[3];
    for (int d = 0; d < 3; d++)
      c[d] = MIN(tc_nb[d] - 1, MAX(0, (int) floor((x[i][d] - tc_lo[d]) * tc_binv[d])));
    const size_t b = ((size_t) c[2] * tc_nb[1] + c[1]) * tc_nb[0] + c[0];
    tc_next[i] = tc_head[b];
    tc_head[b] = i;
  }
  tc_bsize = cut;
}

/* ----------------------------------------------------------------------
   is the whole pair neighbourhood of atom i present on this rank?  Always
   for an owned atom.  A ghost's neighbours within the pair cutoff were
   ghosted at the last reneighbouring if it lies no further outside this
   rank's subdomain than the ghost cutoff less the pair cutoff and half the
   skin (the drift allowed since).  need: the ghost cutoff that would do
------------------------------------------------------------------------- */

bool FixBondKinetic::tc_complete(int i, double &need) const
{
  need = 0.0;
  if (i < atom->nlocal) return true;
  const double margin = force->pair->cutforce + 0.5 * neighbor->skin;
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
    // in lamda units, as Comm sets cutghost for a triclinic box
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
   an image of atom t on this rank whose whole pair neighbourhood is here.
   atom->map() gives the owned copy when there is one, which always is, and
   otherwise the lowest-index ghost image, which need not be the image near
   the event: where the ghost cutoff is large against the box or the
   subdomain a rank holds several images of one atom.  So every image is
   tried, through atom->sametag.  -1 when none is complete; need is then
   the smallest ghost cutoff one of them would need
------------------------------------------------------------------------- */

int FixBondKinetic::tc_image(tagint t, double &need) const
{
  need = BIG;
  for (int i = atom->map(t); i >= 0; i = atom->sametag[i]) {
    double n = 0.0;
    if (tc_complete(i, n)) return i;
    need = MIN(need, n);
  }
  return -1;
}

/* ----------------------------------------------------------------------
   the image of an atom a geometry is read around.  Where a rank holds
   several ghost images of an atom, atom->map() returns the lowest-index
   one, which need not be the image near the atom's partners on this rank.
   A geometry read around it would find the partners' images nearest a far
   copy: a wrong distance, a missing candidate, a wrong dU.

   geom_image() generalizes tc_image(): the owned copy when there is one,
   otherwise the ghost image whose distance outside the subdomain is
   smallest, measured as tc_complete() measures it, so the image whose
   neighbourhood is the most complete on this rank.  With one image per
   atom it is atom->map().
   pair_rsq() reads a pair around an owned member when there is one (the
   first, then the second), else around geom_image() of the first, with
   the sign convention x[a] - x[b].
------------------------------------------------------------------------- */

int FixBondKinetic::geom_image(tagint t) const
{
  const int m0 = atom->map(t);
  if (m0 < 0 || m0 < atom->nlocal || atom->sametag[m0] < 0) return m0;
  int best = m0;
  double bestneed = BIG;
  for (int i = m0; i >= 0; i = atom->sametag[i]) {
    double n = 0.0;
    tc_complete(i, n);
    if (i < atom->nlocal) return i;
    if (n < bestneed) {
      bestneed = n;
      best = i;
    }
  }
  return best;
}

double FixBondKinetic::pair_rsq(tagint ta, tagint tb, int *ga, int *gb) const
{
  const int ma = atom->map(ta), mb = atom->map(tb);
  if (ma < 0 || mb < 0) return -1.0;
  int ia, ib;
  if (ma < atom->nlocal) {
    ia = ma;
    ib = domain->closest_image(ia, mb);
  } else if (mb < atom->nlocal) {
    ib = mb;
    ia = domain->closest_image(ib, ma);
  } else {
    ia = geom_image(ta);
    ib = domain->closest_image(ia, mb);
  }
  if (ga) *ga = ia;
  if (gb) *gb = ib;
  double **x = atom->x;
  const double dx = x[ia][0] - x[ib][0];
  const double dy = x[ia][1] - x[ib][1];
  const double dz = x[ia][2] - x[ib][2];
  return dx * dx + dy * dy + dz * dz;
}

// the cutoff the error message advises: the one needed, rounded up to the
// next hundredth with at least half a hundredth to spare, so that the
// advised value passes the check above and not only matches it
static double tc_advice(double need)
{
  return ceil(need * 100.0 + 0.5) / 100.0;
}

// the pair energy of atoms i and k read as types ti and tk, inside the
// cutoff of that type pair, with the given special weights
double FixBondKinetic::tc_pair_e(int i, int k, int ti, int tk, double rsq, double flj,
                                 double fcoul) const
{
  if (rsq >= force->pair->cutsq[ti][tk]) return 0.0;
  double ff;
  return force->pair->single(i, k, ti, tk, rsq, fcoul, flj, ff);
}

// is the pair (slot, tk) joined by a bond after the event?  The event's own
// edits first, then the live managed bonds, then the bonds this fix does
// not manage, which never change inside a window
bool FixBondKinetic::tc_bonded12(int slot, tagint tk, int nedit, const tagint *ea,
                                 const tagint *eb, const int *esign) const
{
  const tagint ts = atom->tag[slot];
  for (int e = 0; e < nedit; e++)
    if ((ea[e] == ts && eb[e] == tk) || (eb[e] == ts && ea[e] == tk)) return esign[e] > 0;
  // the live lists the solvers update are those of the map slot; another
  // image of the same atom is refreshed only at the next forward pass
  const int ls = atom->map(ts);
  for (int m = 0; m < live_np[ls]; m++)
    if (live_tag[ls][m] == tk) return true;
  auto it = bonded_now.find(pairkey(ts, tk));
  return it != bonded_now.end() && !managed_btype[it->second];
}

/* ----------------------------------------------------------------------
   pair-energy change of the type changes of one event at the frozen
   geometry, after its topology change: for each retyped bead, in tag
   order, every pair term within the largest pair cutoff, at the new type
   less at the old one.  The other atoms are read at the types in `base`,
   except the beads of this event already retyped, which are read at
   their new types, so the event is the sequence of its single retypes.
   The 1-2 weight comes from the bond graph after the event and applies
   only to the minimum image, as in the neighbour build; 1-3 and 1-4
   weights are one in the domain where this is called.  The terms are
   summed in tag order, so the order of addition does not depend on the
   rank.  The separations do: a rank that holds a bead only as a ghost
   reads shifted coordinates, so two ranks agree to round-off, not bit for
   bit.
------------------------------------------------------------------------- */

double FixBondKinetic::tc_event_energy(int n, const int *slot, const tagint *tg,
                                       const int *told, const int *tnew, const int *base,
                                       int nedit, const tagint *ea, const tagint *eb,
                                       const int *esign)
{
  if (!tc_energy || tc_bsize <= 0.0) return 0.0;
  int ord[4];
  for (int b = 0; b < n; b++) ord[b] = b;
  std::sort(ord, ord + n, [&](int a, int b) { return tg[a] < tg[b]; });

  double **x = atom->x;
  tagint *tag = atom->tag;
  const double cutsq = tc_bsize * tc_bsize;
  const int dim = domain->dimension;
  struct Term {
    tagint t;
    double rsq, e;
  };
  std::vector<Term> terms;
  double total = 0.0;

  for (int oi = 0; oi < n; oi++) {
    const int b = ord[oi];
    if (told[b] == tnew[b]) continue;
    // any image of the bead whose neighbourhood is complete; the slot the
    // caller resolved is only where the search starts
    (void) slot;
    double need = 0.0;
    const int s = tc_image(tg[b], need);
    if (s < 0)
      error->one(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic newtype: the pair energy of retyping atom {} at step {} "
                 "needs its whole pair neighbourhood on this rank, which holds it only as a "
                 "ghost too far out.  Use comm_modify cutoff {:.6g} or larger",
                 tg[b], update->ntimestep, tc_advice(need));
    terms.clear();
    int c[3];
    for (int d = 0; d < 3; d++)
      c[d] = MIN(tc_nb[d] - 1, MAX(0, (int) floor((x[s][d] - tc_lo[d]) * tc_binv[d])));
    for (int bz = MAX(0, c[2] - 1); bz <= MIN(tc_nb[2] - 1, c[2] + 1); bz++)
      for (int by = MAX(0, c[1] - 1); by <= MIN(tc_nb[1] - 1, c[1] + 1); by++)
        for (int bx = MAX(0, c[0] - 1); bx <= MIN(tc_nb[0] - 1, c[0] + 1); bx++)
          for (int k = tc_head[((size_t) bz * tc_nb[1] + by) * tc_nb[0] + bx]; k >= 0;
               k = tc_next[k]) {
            if (k == s) continue;
            const double dx = x[s][0] - x[k][0], dy = x[s][1] - x[k][1];
            const double dz = (dim == 3) ? x[s][2] - x[k][2] : 0.0;
            const double rsq = dx * dx + dy * dy + dz * dz;
            if (rsq >= cutsq) continue;
            if (tag[k] == tg[b])
              error->one(FLERR, Error::NOLASTLINE,
                         "Fix bond/kinetic newtype: atom {} lies within the pair cutoff of "
                         "its own periodic image, so the pair energy of its type change is "
                         "not a sum over distinct pairs.  Use a larger box",
                         tg[b]);
            // the type the other atom has at this point of the sequence
            int tk = base[k];
            for (int pj = 0; pj < n; pj++)
              if (tg[pj] == tag[k]) {
                int pos = 0;
                while (ord[pos] != pj) pos++;
                tk = (pos < oi) ? tnew[pj] : told[pj];
              }
            const bool special = tc_bonded12(s, tag[k], nedit, ea, eb, esign) &&
                !domain->minimum_image_check(dx, dy, dz);
            const double flj = special ? force->special_lj[1] : 1.0;
            const double fcoul = special ? force->special_coul[1] : 1.0;
            // a pair whose weights are both zero is not in any neighbour list
            if (flj == 0.0 && fcoul == 0.0) continue;
            const double e = tc_pair_e(s, k, tnew[b], tk, rsq, flj, fcoul) -
                tc_pair_e(s, k, told[b], tk, rsq, flj, fcoul);
            terms.push_back({tag[k], rsq, e});
          }
    std::sort(terms.begin(), terms.end(), [](const Term &a, const Term &b) {
      if (a.t != b.t) return a.t < b.t;
      return a.rsq < b.rsq;
    });
    for (const Term &t : terms) total += t.e;
  }
  return total;
}

/* ----------------------------------------------------------------------
   apply the type changes of one executed event: on the owned copies, which
   are authoritative (ghosts receive the types with the live state before
   the next subwindow or ssa enumeration, and from borders() at the
   reneighbouring of this step).  The event records them; under the
   subcycle solver the atom carries its old type and the event's order key
   until the end of the pass, for the cross terms
------------------------------------------------------------------------- */

void FixBondKinetic::tc_apply(Event &ev, int n, const int *slot, const tagint *tg,
                              const int *told, const int *tnew, int rule, int channel)
{
  ev.nret = 0;
  const int nlocal = atom->nlocal;
  for (int b = 0; b < n; b++) {
    if (told[b] == tnew[b]) continue;
    ev.rtag[ev.nret] = tg[b];
    ev.rold[ev.nret] = told[b];
    ev.rnew[ev.nret] = tnew[b];
    ev.nret++;
    const int s = slot[b];
    if (s < 0 || s >= nlocal) continue;
    // the roles whose type the rule does not fix are checked here, the
    // others were checked at setup
    if (!atom->rmass_flag && atom->mass && atom->mass[told[b]] != atom->mass[tnew[b]]) {
      static const char *kind[] = {"on", "off", "exch", "conv", "swap2"};
      error->one(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic {} rule {} newtype changes atom {} from type {} (mass {}) "
                 "into type {} (mass {}) at step {}: with per-type masses that would change "
                 "the kinetic energy and the momentum.  Give both types one mass",
                 kind[channel], rule, tg[b], told[b], atom->mass[told[b]], tnew[b],
                 atom->mass[tnew[b]], update->ntimestep);
    }
    atom->type[s] = tnew[b];
    if (solver == SOLVER_SUBCYCLE) {
      tc_old[s] = told[b];
      tc_key[s] = ev.tau;
      tc_kid[s] = ev.key0;
    }
  }
}

/* ----------------------------------------------------------------------
   subcycle solver, after a pass: the events of one subwindow were applied
   as simultaneous, each reading the subwindow-start types of every bead
   outside it.  The sequential energy change differs by one cross term per
   pair of beads retyped by DIFFERENT events within pair range:
       E(X', K') - E(X, K') - E(X', K) + E(X, K)
   which belongs to the later event in the pass order (tau, then the first
   identity tag, which is the order in which the pass executes them).  The
   rank that counts that event adds it, from the types and keys the owners
   have just forwarded, so the audit is the sequential change exactly
------------------------------------------------------------------------- */

void FixBondKinetic::tc_cross_terms(size_t ev_begin)
{
  if (!tc_energy || tc_bsize <= 0.0) return;
  double **x = atom->x;
  tagint *tag = atom->tag;
  int *type = atom->type;
  const double cutsq = tc_bsize * tc_bsize;
  const int dim = domain->dimension;
  struct Term {
    tagint t;
    double rsq, e;
  };
  std::vector<Term> terms;
  for (size_t e = ev_begin; e < events.size(); e++) {
    Event &ev = events[e];
    double corr = 0.0;
    for (int r = 0; r < ev.nret; r++) {
      double need = 0.0;
      const int s = tc_image(ev.rtag[r], need);
      if (s < 0)
        error->one(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic newtype: the pair energy of retyping atom {} at step {} "
                   "needs its whole pair neighbourhood on this rank, which holds it only as a "
                   "ghost too far out.  Use comm_modify cutoff {:.6g} or larger",
                   ev.rtag[r], update->ntimestep, tc_advice(need));
      terms.clear();
      int c[3];
      for (int d = 0; d < 3; d++)
        c[d] = MIN(tc_nb[d] - 1, MAX(0, (int) floor((x[s][d] - tc_lo[d]) * tc_binv[d])));
      for (int bz = MAX(0, c[2] - 1); bz <= MIN(tc_nb[2] - 1, c[2] + 1); bz++)
        for (int by = MAX(0, c[1] - 1); by <= MIN(tc_nb[1] - 1, c[1] + 1); by++)
          for (int bx = MAX(0, c[0] - 1); bx <= MIN(tc_nb[0] - 1, c[0] + 1); bx++)
            for (int k = tc_head[((size_t) bz * tc_nb[1] + by) * tc_nb[0] + bx]; k >= 0;
                 k = tc_next[k]) {
              if (k == s || tc_old[k] < 0) continue;
              // retyped by an EARLIER event of this pass (the same event
              // carries the same key and is skipped)
              if (!(tc_key[k] < ev.tau || (tc_key[k] == ev.tau && tc_kid[k] < ev.key0)))
                continue;
              const double dx = x[s][0] - x[k][0], dy = x[s][1] - x[k][1];
              const double dz = (dim == 3) ? x[s][2] - x[k][2] : 0.0;
              const double rsq = dx * dx + dy * dy + dz * dz;
              if (rsq >= cutsq) continue;
              const bool special =
                  tc_bonded12(s, tag[k], 0, nullptr, nullptr, nullptr) &&
                  !domain->minimum_image_check(dx, dy, dz);
              const double flj = special ? force->special_lj[1] : 1.0;
              const double fcoul = special ? force->special_coul[1] : 1.0;
              if (flj == 0.0 && fcoul == 0.0) continue;
              const int xn = ev.rnew[r], xo = ev.rold[r];
              const int kn = type[k], ko = tc_old[k];
              const double v = tc_pair_e(s, k, xn, kn, rsq, flj, fcoul) -
                  tc_pair_e(s, k, xo, kn, rsq, flj, fcoul) -
                  tc_pair_e(s, k, xn, ko, rsq, flj, fcoul) +
                  tc_pair_e(s, k, xo, ko, rsq, flj, fcoul);
              terms.push_back({tag[k], rsq, v});
            }
      std::sort(terms.begin(), terms.end(), [](const Term &a, const Term &b) {
        if (a.t != b.t) return a.t < b.t;
        return a.rsq < b.rsq;
      });
      for (const Term &t : terms) corr += t.e;
    }
    ev.du += corr;
    du_local += corr;
  }
}

/* ----------------------------------------------------------------------
   the frozen tension a Bell factor of bond type bt reads for candidate cd:
   the window-start value the candidate carries when bt is the bond type it
   was enumerated with, the tension of bt at the same frozen separation
   otherwise, and 0 when no off rule of bt has a Bell factor, so a pair
   that re-formed in the window as another, Bell-active type breaks with
   its Bell factor
------------------------------------------------------------------------- */

double FixBondKinetic::frozen_tension(const Cand &cd, int bt)
{
  if (bt == cd.bond_bt) return cd.tension;
  if (bt < 1 || bt >= (int) bell_bt.size() || !bell_bt[bt]) return 0.0;
  double t = 0.0;
  bond_energy(bt, cd.i, cd.j, cd.rsq, t);
  return t;
}

/* ----------------------------------------------------------------------
   bonded energy and tension (dU/dr, positive when stretched)
------------------------------------------------------------------------- */

double FixBondKinetic::bond_energy(int btype, int i, int j, double rsq, double &tension)
{
  double fforce = 0.0;
  const double e = force->bond->single(btype, rsq, i, j, fforce);
  tension = -fforce * sqrt(rsq);
  return e;
}

/* ----------------------------------------------------------------------
   1-2 special-list surgery on one owned atom (bond/create pattern)
------------------------------------------------------------------------- */

void FixBondKinetic::special_insert(int m, tagint tagother)
{
  tagint *slist = atom->special[m];
  int n1 = atom->nspecial[m][0];
  int n2 = atom->nspecial[m][1];
  int n3 = atom->nspecial[m][2];
  for (int q = 0; q < n1; q++)
    if (slist[q] == tagother)
      error->one(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic internal error: duplicate 1-2 special insert at step {} "
                 "(atom {} partner {})",
                 update->ntimestep, atom->tag[m], tagother);
  // remove tagother from 1-3/1-4 sections if present (will be rebuilt)
  int p;
  for (p = n1; p < n3; p++)
    if (slist[p] == tagother) break;
  if (p < n3) {
    for (int q = p; q < n3 - 1; q++) slist[q] = slist[q + 1];
    n3--;
    if (p < n2) n2--;
  }
  if (n3 == atom->maxspecial)
    error->one(FLERR, Error::NOLASTLINE,
               "New bond from fix bond/kinetic exceeds special list size limit; raise "
               "extra/special/per/atom in read_data or create_box");
  for (p = n3; p > n1; p--) slist[p] = slist[p - 1];
  slist[n1] = tagother;
  atom->nspecial[m][0] = n1 + 1;
  atom->nspecial[m][1] = n2 + 1;
  atom->nspecial[m][2] = n3 + 1;
}

void FixBondKinetic::special_remove(int m, tagint tagother)
{
  tagint *slist = atom->special[m];
  const int n1 = atom->nspecial[m][0];
  int p;
  for (p = 0; p < n1; p++)
    if (slist[p] == tagother) break;
  if (p == n1)
    error->one(FLERR, Error::NOLASTLINE,
               "Fix bond/kinetic internal error: missing 1-2 special entry on removal at "
               "step {} (atom {} partner {})",
               update->ntimestep, atom->tag[m], tagother);
  const int n3 = atom->nspecial[m][2];
  for (; p < n3 - 1; p++) slist[p] = slist[p + 1];
  atom->nspecial[m][0]--;
  atom->nspecial[m][1]--;
  atom->nspecial[m][2]--;
}

/* ----------------------------------------------------------------------
   after all subcycles: broadcast updated 1-2 lists to ghosts, then
   rebuild the 1-3/1-4 sections of every influenced owned atom
------------------------------------------------------------------------- */

void FixBondKinetic::update_topology_special()
{
  // broadcast updated 1-2 lists and changed-atom flags to ghosts

  commflag = 2;
  comm->forward_comm(this);

  const int nlocal = atom->nlocal;
  int **nspecial = atom->nspecial;
  tagint **special = atom->special;

  // an owned atom needs its 1-3/1-4 sections rebuilt if it, or any atom in
  // its current 1-2/1-3 lists, took part in an event this window

  for (int i = 0; i < nlocal; i++) {
    bool influenced = changedflag[i] != 0.0;
    if (!influenced) {
      const int n = nspecial[i][1];
      for (int k = 0; k < n; k++) {
        const int m = atom->map(special[i][k]);
        if (m < 0)
          error->one(FLERR, Error::NOLASTLINE,
                     "Fix bond/kinetic needs ghost atoms from further away");
        if (changedflag[m] != 0.0) {
          influenced = true;
          break;
        }
      }
    }
    if (influenced) rebuild_special_one(i);
  }
}

/* ----------------------------------------------------------------------
   rebuild 1-3, 1-4 special neighbors of atom M from 1-2 lists
   (identical logic to fix bond/create / bond/break)
------------------------------------------------------------------------- */

void FixBondKinetic::rebuild_special_one(int m)
{
  tagint *tag = atom->tag;
  int **nspecial = atom->nspecial;
  tagint **special = atom->special;

  // the 1-2 lists of m and of its partners are at most maxspecial long, so
  // the candidates before deduplication number at most maxspecial^2 +
  // maxspecial, at the maxspecial of now
  const size_t ms = (size_t) atom->maxspecial;
  if (copybuf.size() < ms * ms + ms) copybuf.resize(ms * ms + ms);
  // every write is checked before it is made, so a wrong size stops the
  // run instead of writing past the scratch
  const int cap = (int) copybuf.size();
  auto put = [&](int &c, tagint t) {
    if (c >= cap)
      error->one(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic internal error: the special-list scratch of atom {} "
                 "holds {} entries and needs more",
                 tag[m], cap);
    copybuf[c++] = t;
  };

  tagint *slist = special[m];
  int n1 = nspecial[m][0];
  int cn1 = 0;
  for (int i = 0; i < n1; i++) put(cn1, slist[i]);

  int cn2 = cn1;
  for (int i = 0; i < cn1; i++) {
    const int n = atom->map(copybuf[i]);
    if (n < 0)
      error->one(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic needs ghost atoms from further away");
    slist = special[n];
    n1 = nspecial[n][0];
    for (int j = 0; j < n1; j++)
      if (slist[j] != tag[m]) put(cn2, slist[j]);
  }
  cn2 = dedup(cn1, cn2, copybuf.data());
  if (cn2 > atom->maxspecial)
    error->one(FLERR, Error::NOLASTLINE,
               "Special list size exceeded in fix bond/kinetic; raise extra/special/per/atom "
               "in read_data or create_box");

  int cn3 = cn2;
  for (int i = cn1; i < cn2; i++) {
    const int n = atom->map(copybuf[i]);
    if (n < 0)
      error->one(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic needs ghost atoms from further away");
    slist = special[n];
    n1 = nspecial[n][0];
    for (int j = 0; j < n1; j++)
      if (slist[j] != tag[m]) put(cn3, slist[j]);
  }
  cn3 = dedup(cn2, cn3, copybuf.data());
  if (cn3 > atom->maxspecial)
    error->one(FLERR, Error::NOLASTLINE,
               "Special list size exceeded in fix bond/kinetic; raise extra/special/per/atom "
               "in read_data or create_box");

  nspecial[m][0] = cn1;
  nspecial[m][1] = cn2;
  nspecial[m][2] = cn3;
  memcpy(special[m], copybuf.data(), cn3 * sizeof(tagint));
}

int FixBondKinetic::dedup(int nstart, int nstop, tagint *copy)
{
  int m = nstart;
  while (m < nstop) {
    int i;
    for (i = 0; i < m; i++)
      if (copy[i] == copy[m]) {
        copy[m] = copy[nstop - 1];
        nstop--;
        break;
      }
    if (i == m) m++;
  }
  return nstop;
}

/* ----------------------------------------------------------------------
   versioned reaction log: one line per counted event with its rule and
   pathway identity and its rates, then one summary line per pathway
   with the exposure integrals of this window.

   Kept separate from write_elog so the elog format is untouched.
   Rates are printed in log space as well as linear, because a Bell
   factor can overflow the linear proposal rate while the accepted rate
   of the same event stays perfectly representable.
------------------------------------------------------------------------- */

void FixBondKinetic::write_rxlog_sources()
{
  if (!rxlogfp) return;

  static const char *modename[] = {"gate", "metropolis", "direct", "equilibrium"};
  static const char *tempname[] = {"target", "ema", "chunk", "protocol"};
  // accept bond is named at the end of the M line, only when set
  fprintf(rxlogfp, "M %s %s %s %d %.10g %s%s%s%s\n",
          (solver == SOLVER_SSA) ? "ssa" : "subcycle", modename[mode],
          tempname[tempmode], nevery, update->dt, update->unit_style,
          (accept_mode == ACCEPT_BOND) ? " accept bond" : "",
          mtemp_id.empty() ? "" : " mtemp ", mtemp_id.c_str());

  // A prescribed control is part of the source identity: a rate expression
  // in T reads the same frozen T that a table of T is queried at, so the
  // reader has to be able to see where that T came from.
  auto ctrl = [&](const char *what, int kind, double konst,
                  const RateSourceNS::Expr &ex, const RateSourceNS::Table &tb) {
    if (kind == CTRL_EXPR)
      fprintf(rxlogfp, "S -1 - control %s expr \"%s\"\n", what, ex.source().c_str());
    else if (kind == CTRL_TABLE)
      fprintf(rxlogfp, "S -1 - control %s table %s hash %016llx units %s\n", what,
              tb.path.c_str(), (unsigned long long) tb.hash, tb.units.c_str());
    else
      fprintf(rxlogfp, "S -1 - control %s const %.10g\n", what, konst);
  };
  if (tempmode == TEMP_PROTOCOL)
    ctrl("temperature", temp_ctrl, t_target, temp_expr, temp_table);
  else if (tempmode == TEMP_TARGET)
    ctrl("temperature", CTRL_CONST, t_target, temp_expr, temp_table);
  else
    fprintf(rxlogfp, "S -1 - control temperature per-atom %s\n", tempname[tempmode]);
  ctrl("pressure", press_ctrl, press_const, press_expr, press_table);
  // the directors, only when declared, in the form of the control
  // lines, which readers that pick a rule's S line by its index pass over
  if (dir_any)
    for (int t = 1; t <= atom->ntypes; t++) {
      if (dir_kind[t] == DIR_BISECTOR)
        fprintf(rxlogfp, "S -1 - director %d bisector %d\n", t, dir_bt[t]);
      else if (dir_kind[t] == DIR_DIPOLE)
        fprintf(rxlogfp, "S -1 - director %d dipole\n", t);
    }

  // The semantics column says what the number MEANS, which is the whole
  // point of the direct mode: under gate/metropolis a source is a proposal
  // rate that acceptance still acts on, under direct it is the final rate.
  const char *sem =
      (mode == MODE_DIRECT || mode == MODE_EQUIL) ? "final-hazard" : "proposal-rate";
  static const char *chan3[] = {"on", "off", "exch", "conv", "swap2"};

  // tail: what a rule's S lines carry after the source (the modifiers)
  auto one = [&](int c, int q, const char *label, const RateSourceNS::Source &sc,
                 double A, double ne, double ea, double bx, const char *tail) {
    const char *chan = chan3[channels[c].ctype];
    if (mode == MODE_EQUIL) {
      // Neither rule carries a rate of its own.  What a reader needs in
      // order to reconstruct every accepted rate from the dU of an E line
      // is the attempt scale nu, the offset g0, kT, and the construction; an
      // Arrhenius law with A = nu would describe a different process.
      int nmt = 0, single = 0;
      for (int b = 1; b <= atom->nbondtypes; b++)
        if (eq_gset[b]) {
          nmt++;
          single = b;
        }
      fprintf(rxlogfp, "S %d %s %s equilibrium %s nu %.17g", c, label, chan, sem, eq_nu);
      if (nmt == 1)
        fprintf(rxlogfp, " g0 %.17g", eq_g[single]);
      else
        for (int b = 1; b <= atom->nbondtypes; b++)
          if (eq_gset[b]) fprintf(rxlogfp, " gb %d %.17g", b, eq_g[b]);
      // the count offsets, per type that has them
      for (int t = 1; t < (int) eq_dk.size(); t++) {
        if (eq_dk[t].empty()) continue;
        fprintf(rxlogfp, " gcount %d", t);
        for (double d : eq_dk[t]) fprintf(rxlogfp, " %.17g", d);
      }
      fprintf(rxlogfp,
              " kT %.17g units %s construction "
              "log_h=log(nu)+min(0,-dPhi/kT);dPhi=dU+sum_b(g_b*dN_b)%s%s\n",
              kB * t_target, update->unit_style,
              eq_dk_any ? "+sum_i(dgcount_t_i(n_i))" : "", tail);
      return;
    }
    if (sc.kind == RateSourceNS::SRC_ARRHENIUS) {
      fprintf(rxlogfp, "S %d %s %s arrhenius %s A %.10g n %.10g Ea %.10g bell %.10g%s\n",
              c, label, chan, sem, A, ne, ea, bx, tail);
      return;
    }
    static const char *kindname[] = {"arrhenius", "barrier", "rate", "lograte"};
    // only a barrier source uses the declared prefactor and exponent; a
    // rate or lograte source forbids them, so reporting them would be noise
    char pre[64] = "";
    if (sc.kind == RateSourceNS::SRC_BARRIER)
      snprintf(pre, sizeof(pre), " A %.10g n %.10g", A, ne);
    if (sc.use_table)
      fprintf(rxlogfp,
              "S %d %s %s %s %s table axis %s file %s hash %016llx units %s%s%s\n",
              c, label, chan, kindname[sc.kind], sem, sc.table.axis.c_str(),
              sc.table.path.c_str(), (unsigned long long) sc.table.hash,
              sc.table.units.c_str(), pre, tail);
    else
      fprintf(rxlogfp, "S %d %s %s %s %s expr \"%s\" uses_t %d%s%s\n",
              c, label, chan, kindname[sc.kind], sem, sc.expr.source().c_str(),
              sc.expr.uses_time() ? 1 : 0, pre, tail);
    (void) ea;
    (void) bx;
  };

  // catalyst and coop: a rule's S lines end with its modifiers (mode
  // equilibrium, whose S lines read differently, refuses them)
  for (int c = 0; c < (int) channels.size(); c++) {
    const Channel &ch = channels[c];
    std::string tail;
    if (ch.mcat_type > 0)
      tail += fmt::format(" catalyst {} {:.10g} {:.10g}", ch.mcat_type, ch.mcat_r, ch.mcat_a);
    if (ch.mcoop_r > 0.0) tail += fmt::format(" coop {:.10g} {:.10g}", ch.mcoop_r, ch.mcoop_b);
    // orient: the two angles of an on rule, after the modifiers
    if (ch.has_orient) {
      auto ang = [](double a) {
        return a > 0.0 ? fmt::format("{:.10g}", a) : std::string("none");
      };
      tail += " orient " + ang(ch.othi) + " " + ang(ch.othj);
    }
    // the attacker cap of an exch rule, when given
    if (ch.xmaxbond_set) tail += fmt::format(" maxbond {}", ch.xmaxbond);
    // the inner radius of an exch zone and the null entries of a keeper's
    // draw, when given
    if (ch.rmin > 0.0) tail += fmt::format(" rmin {:.10g}", ch.rmin);
    if (ch.chself) tail += " self";
    // a cross-type swap2: bt_to on its E lines is the type t1-t3 took
    if (ch.cross()) {
      tail += fmt::format(" btype2 {}", ch.btype2);
      for (const auto &e : ch.allow) tail += fmt::format(" allow {} {} {}", e[0], e[1], e[2]);
    }
    if (ch.paths.empty())
      one(c, -1, "-", ch.src, ch.prefac, ch.nexp, ch.ea, ch.bellx, tail.c_str());
    else
      for (int q = 0; q < (int) ch.paths.size(); q++)
        one(c, q, ch.paths[q].label.c_str(), ch.paths[q].src, ch.paths[q].prefac,
            ch.paths[q].nexp, ch.paths[q].ea, ch.paths[q].bellx, tail.c_str());
  }
  fflush(rxlogfp);
}

/* ----------------------------------------------------------------------
   per-window reaction log
------------------------------------------------------------------------- */

void FixBondKinetic::write_rxlog()
{
  if (!rxlogname) return;

  constexpr int NF = 20;
  const int nlocalev = (int) events.size();
  std::vector<double> sendbuf(NF * nlocalev + 1);
  for (int e = 0; e < nlocalev; e++) {
    const Event &ev = events[e];
    sendbuf[NF * e + 0] = (double) ev.isub;
    sendbuf[NF * e + 1] = (solver == SOLVER_SSA) ? ev.soffset : ev.tau;
    sendbuf[NF * e + 2] = (double) ev.channel;
    sendbuf[NF * e + 3] = ubuf(ev.tag1).d;
    sendbuf[NF * e + 4] = ubuf(ev.tag2).d;
    sendbuf[NF * e + 5] = ubuf(ev.tag3).d;
    sendbuf[NF * e + 6] = ev.du;
    sendbuf[NF * e + 7] = (double) ev.rule;
    sendbuf[NF * e + 8] = (double) ev.path;
    sendbuf[NF * e + 9] = ev.temp;
    sendbuf[NF * e + 10] = ev.tension;
    sendbuf[NF * e + 11] = ev.loghaz;
    sendbuf[NF * e + 12] = ev.logacc;
    sendbuf[NF * e + 13] = ubuf(ev.tag4).d;
    sendbuf[NF * e + 14] = (double) ev.bt_from;
    sendbuf[NF * e + 15] = (double) ev.bt_to;
    sendbuf[NF * e + 16] = ev.sigma;
    sendbuf[NF * e + 17] = (double) ev.sigma_ok;
    sendbuf[NF * e + 18] = ev.fmod;
    sendbuf[NF * e + 19] = (double) ev.has_mod;
  }

  const int nprocs = comm->nprocs;
  const int mycount = NF * nlocalev;
  std::vector<int> counts(nprocs, 0), displs(nprocs, 0);
  MPI_Gather(const_cast<int *>(&mycount), 1, MPI_INT, counts.data(), 1, MPI_INT, 0, world);
  std::vector<double> recvbuf(1);
  if (comm->me == 0) {
    int total = 0;
    for (int p = 0; p < nprocs; p++) {
      displs[p] = total;
      total += counts[p];
    }
    recvbuf.resize(total + 1);
  }
  MPI_Gatherv(sendbuf.data(), mycount, MPI_DOUBLE, recvbuf.data(), counts.data(),
              displs.data(), MPI_DOUBLE, 0, world);

  // exposure integrals are accumulated from owned events only, so one
  // reduction counts every candidate and every rate exactly once.  The
  // event count on the same line is per window as well, taken from this
  // window's counted events, so every field of a P line describes the same
  // interval.
  std::vector<double> ex(npathslot, 0.0), kx(npathslot, 0.0), cx(npathslot, 0.0);
  std::vector<double> klm(npathslot, 0.0);
  std::vector<double> nwin_local(npathslot, 0.0), nwin(npathslot, 0.0);
  for (const Event &ev : events)
    if (ev.rule >= 0) nwin_local[pathslot(ev.rule, ev.path)] += 1.0;
  if (npathslot > 0) {
    MPI_Reduce(ssa_expo.data(), ex.data(), npathslot, MPI_DOUBLE, MPI_SUM, 0, world);
    MPI_Reduce(ssa_kexpo.data(), kx.data(), npathslot, MPI_DOUBLE, MPI_SUM, 0, world);
    MPI_Reduce(ssa_cexpo.data(), cx.data(), npathslot, MPI_DOUBLE, MPI_SUM, 0, world);
    MPI_Reduce(ssa_klogmax.data(), klm.data(), npathslot, MPI_DOUBLE, MPI_MAX, 0, world);
    MPI_Reduce(nwin_local.data(), nwin.data(), npathslot, MPI_DOUBLE, MPI_SUM, 0, world);
  }

  if (comm->me != 0 || !rxlogfp) return;

  int ntot = 0;
  for (int p = 0; p < nprocs; p++) ntot += counts[p];
  ntot /= NF;
  std::vector<Event> all(ntot);
  for (int e = 0; e < ntot; e++) {
    all[e].isub = (int) recvbuf[NF * e + 0];
    all[e].tau = recvbuf[NF * e + 1];
    all[e].channel = (int) recvbuf[NF * e + 2];
    all[e].tag1 = (tagint) ubuf(recvbuf[NF * e + 3]).i;
    all[e].tag2 = (tagint) ubuf(recvbuf[NF * e + 4]).i;
    all[e].tag3 = (tagint) ubuf(recvbuf[NF * e + 5]).i;
    all[e].du = recvbuf[NF * e + 6];
    all[e].rule = (int) recvbuf[NF * e + 7];
    all[e].path = (int) recvbuf[NF * e + 8];
    all[e].temp = recvbuf[NF * e + 9];
    all[e].tension = recvbuf[NF * e + 10];
    all[e].loghaz = recvbuf[NF * e + 11];
    all[e].logacc = recvbuf[NF * e + 12];
    all[e].sigma = recvbuf[NF * e + 16];
    all[e].sigma_ok = (int) recvbuf[NF * e + 17];
    all[e].tag4 = (tagint) ubuf(recvbuf[NF * e + 13]).i;
    all[e].bt_from = (int) recvbuf[NF * e + 14];
    all[e].bt_to = (int) recvbuf[NF * e + 15];
    all[e].fmod = recvbuf[NF * e + 18];
    all[e].has_mod = (int) recvbuf[NF * e + 19];
  }
  std::sort(all.begin(), all.end(), [](const Event &a, const Event &b) {
    if (a.isub != b.isub) return a.isub < b.isub;
    if (a.tau != b.tau) return a.tau < b.tau;
    if (a.tag1 != b.tag1) return a.tag1 < b.tag1;
    if (a.tag2 != b.tag2) return a.tag2 < b.tag2;
    return a.tag3 < b.tag3;
  });

  // Written at the first window rather than at construction, so that the
  // declared Nevery and dt are the ones a run actually used.
  if (!rxlog_declared) {
    write_rxlog_sources();
    rxlog_declared = true;
  }

  static const char *channame[] = {"on", "off", "exch", "conv", "swap2"};
  const char *solvname = (solver == SOLVER_SSA) ? "ssa" : "subcycle";
  const double window = nevery * update->dt;

  // The frozen inputs of this window, whether or not anything happened in
  // it.  win_time is the START of the interval the window represents, not
  // the timestep the geometry snapshot was taken at.  A per-atom rate
  // temperature has no single value and prints as "-".
  if (tempmode == TEMP_TARGET || tempmode == TEMP_PROTOCOL)
    fprintf(rxlogfp, "W " BIGINT_FORMAT " %.10g %.10g %.10g\n", update->ntimestep,
            win_time, win_temp, win_press);
  else
    fprintf(rxlogfp, "W " BIGINT_FORMAT " %.10g - %.10g\n", update->ntimestep,
            win_time, win_press);

  for (auto &ev : all) {
    const char *label = "-";
    if (ev.rule >= 0 && ev.path >= 0 && ev.path < (int) channels[ev.rule].paths.size())
      label = channels[ev.rule].paths[ev.path].label.c_str();
    // the reverse of an event need not be declared by any rule, and then
    // its entropy production is not a number: say nan rather than invent one
    const std::string sig =
        ev.sigma_ok ? fmt::format("{:.17g}", ev.sigma) : std::string("nan");
    fprintf(rxlogfp,
            "E " BIGINT_FORMAT " %s %.10g %d %.10g %s %d %s " TAGINT_FORMAT " " TAGINT_FORMAT
            " " TAGINT_FORMAT " %.10g %.10g %.10g %.10g %.10g %.10g " TAGINT_FORMAT
            " %d %d %s",
            update->ntimestep, solvname, window, ev.isub, ev.tau, channame[ev.channel],
            ev.rule, label, ev.tag1, ev.tag2, ev.tag3, ev.du, ev.temp, ev.tension,
            ev.loghaz, exp(ev.logacc), ev.logacc, ev.tag4, ev.bt_from, ev.bt_to,
            sig.c_str());
    // catalyst and coop: log_input_hazard above is log(k F), and the
    // line of a rule with one ends with F, so its typed rate is
    // exp(log_input_hazard) / F
    if (ev.has_mod) fprintf(rxlogfp, " %.10g", ev.fmod);
    fputc('\n', rxlogfp);
  }

  // per-pathway summary.  Exposures are exact integrals over
  // piecewise-constant reaction states under ssa; under subcycles they are
  // a quadrature over the subwindows and are labelled approximate.
  const char *exkind = (solver == SOLVER_SSA) ? "exact-accepted" : "approx-proposal";
  for (int c = 0; c < (int) channels.size(); c++) {
    const int np = channels[c].paths.empty() ? 1 : (int) channels[c].paths.size();
    for (int q = 0; q < np; q++) {
      const int sl = pathslot(c, channels[c].paths.empty() ? -1 : q);
      const char *label = channels[c].paths.empty() ? "-" : channels[c].paths[q].label.c_str();
      const bool kfin = std::isfinite(kx[sl]);
      fprintf(rxlogfp,
              "P " BIGINT_FORMAT " %s %d %s %s %.0f %.10g %.10g %s %.10g\n",
              update->ntimestep, channame[channels[c].ctype], c, label, exkind,
              nwin[sl], cx[sl], ex[sl], kfin ? "kexpo" : "logkmax",
              kfin ? kx[sl] : klm[sl]);
    }
  }
  fflush(rxlogfp);
}

/* ----------------------------------------------------------------------
   identity of the kinetic inputs, for the restart check.

   Two separate hashes, because the two failures need different words: the
   DEFINITION hash covers what the input script says (solver, mode, rate
   temperature, Nevery, and every rule's source declaration including
   expression text and table path), while the CONTENT hash covers what the
   table FILES held when they were read.  Restating the same command with an
   edited table changes the second and not the first.
------------------------------------------------------------------------- */

static inline void fnv_add(uint64_t &h, const char *str)
{
  for (const char *c = str; *c; c++) {
    h ^= (uint64_t) (unsigned char) *c;
    h *= 1099511628211ull;
  }
  h ^= 0xffull;
  h *= 1099511628211ull;
}

static inline void fnv_num(uint64_t &h, double v)
{
  fnv_add(h, fmt::format("{:.17g}", v).c_str());
}

void FixBondKinetic::source_identity(uint64_t &defh, uint64_t &conh, bool ends) const
{
  defh = conh = 1469598103934665603ull;
  fnv_add(defh, (solver == SOLVER_SSA) ? "ssa" : "subcycle");
  fnv_num(defh, mode);
  fnv_num(defh, eq_g0);
  fnv_num(defh, eq_nu);
  fnv_num(defh, tempmode);
  // the rate temperature ITSELF, not merely which kind of source it is.
  // Under TEMP_PROTOCOL t_target holds the current window's value and is
  // not a definition, so only the modes whose value is fixed contribute.
  if (tempmode == TEMP_TARGET) fnv_num(defh, t_target);
  if (tempmode == TEMP_EMA) fnv_num(defh, ema_tau);
  fnv_num(defh, nevery);
  fnv_num(defh, temp_ctrl);
  fnv_num(defh, press_ctrl);
  fnv_add(defh, temp_expr.source().c_str());
  fnv_add(defh, press_expr.source().c_str());
  fnv_add(defh, temp_table.path.c_str());
  fnv_add(defh, press_table.path.c_str());
  fnv_num(defh, press_const);
  if (temp_table.hash) fnv_num(conh, (double) temp_table.hash);
  if (press_table.hash) fnv_num(conh, (double) press_table.hash);

  auto one = [&](const RateSourceNS::Source &sc, double A, double ne, double ea,
                 double bx) {
    fnv_num(defh, sc.kind);
    fnv_num(defh, sc.axisvar);
    fnv_num(defh, sc.use_table ? 1 : 0);
    fnv_add(defh, sc.expr.source().c_str());
    fnv_add(defh, sc.table.path.c_str());
    fnv_add(defh, sc.table.axis.c_str());
    fnv_add(defh, sc.table.ordinate.c_str());
    fnv_add(defh, sc.table.units.c_str());
    fnv_num(defh, A);
    fnv_num(defh, ne);
    fnv_num(defh, ea);
    fnv_num(defh, bx);
    if (sc.use_table) fnv_num(conh, (double) sc.table.hash);
  };

  // per-type equilibrium offsets (all zero and unset outside the mode)
  for (size_t b = 0; b < eq_g.size(); b++) {
    fnv_num(defh, eq_gset[b] ? eq_g[b] : 0.0);
    fnv_num(defh, eq_gset[b]);
  }

  for (const Channel &ch : channels) {
    fnv_num(defh, ch.ctype);
    fnv_num(defh, ch.btype);
    // every field that decides which events exist, not only the rates
    fnv_num(defh, ch.itype);
    fnv_num(defh, ch.jtype);
    fnv_num(defh, ch.ktype);
    // Only when set: a rule written without the keyword must digest as if
    // the keyword did not exist, so a restart file written without it
    // continues.  A variable-length field is safe here because of what
    // follows it: bt_to is written next and is always -1 on an exch row
    // (only a conv row's "to" keyword sets it), while keeper is always >= 1,
    // so the one-field shift an inserted keeper makes always mismatches at
    // that position.  Anything inserted after this line that could carry an
    // atom-type value would break that argument.
    if (ch.keeper > 0) fnv_num(defh, ch.keeper);
    fnv_num(defh, ch.bt_to);
    // parsed values only: an off rule's shell is COPIED from its on rule at
    // init(), while this digest is also computed at fix creation on restart
    if (ch.ctype == CHAN_ON) {
      fnv_num(defh, ch.r1);
      fnv_num(defh, ch.r2);
    }
    fnv_num(defh, ch.rc);
    fnv_num(defh, ch.imaxbond);
    fnv_num(defh, ch.jmaxbond);
    fnv_num(defh, ch.coordi);
    fnv_num(defh, ch.coordj);
    fnv_num(defh, ch.statei);
    fnv_num(defh, ch.statej);
    if (ch.paths.empty()) {
      one(ch.src, ch.prefac, ch.nexp, ch.ea, ch.bellx);
    } else {
      for (const Pathway &pw : ch.paths) {
        fnv_add(defh, pw.label.c_str());
        one(pw.src, pw.prefac, pw.nexp, pw.ea, pw.bellx);
      }
    }
    // newtype, only when set, for the reason the keeper is: a rule written
    // without it digests as if the keyword did not exist, so a restart file
    // written without it continues.  It is the last thing a rule digests,
    // and it opens with the token "newtype".  What follows a rule without
    // the keyword is the next rule's kind or nothing, and the kind and every
    // other field go through fnv_num, whose token is a formatted number and
    // can never read "newtype", so a rule with a map never digests like one
    // without.  The entries are digested sorted by WHO (the role codes as
    // numbers), so the order in which a command writes them does not matter:
    // it is one map
    if (!ch.newtype.empty()) {
      fnv_add(defh, "newtype");
      auto nt = ch.newtype;
      std::sort(nt.begin(), nt.end());
      for (const auto &p : nt) {
        fnv_num(defh, p.first);
        fnv_num(defh, p.second);
      }
    }
    // angle, dihedral and improper types, only when a rule declares a type,
    // after its rate source and any newtype map, opened by the token
    // "terms".  A rule without one, or with none for every kind, digests
    // without the token: none changes no event of a run that passes the
    // setup check, so a restart file written without the keywords, of a
    // model with angles on a permanent sub-topology, continues once its
    // rules say none
    if (ch.tdecl[0] > 0 || ch.tdecl[1] > 0 || ch.tdecl[2] > 0) {
      fnv_add(defh, "terms");
      for (int k = 0; k < 3; k++) fnv_num(defh, ch.tdecl[k]);
    }
    // catalyst and coop, only when the rule carries one, after the terms,
    // opened by the token "modifiers" for the reason newtype's map is: a rule
    // without them digests unchanged, so a restart file written without them
    // continues.  A keyword with a zero factor is present and digests so
    if (ch.has_mod()) {
      fnv_add(defh, "modifiers");
      fnv_num(defh, ch.mcat_type);
      fnv_num(defh, ch.mcat_r);
      fnv_num(defh, ch.mcat_a);
      fnv_num(defh, ch.mcoop_r);
      fnv_num(defh, ch.mcoop_b);
    }
    // site and choose, only when set, after the modifiers, opened by the
    // token "site" for the reason newtype's map is: a rule without them
    // digests unchanged.  The separation only where nearest reads it
    if (ch.site != SITE_NONE) {
      fnv_add(defh, "site");
      fnv_num(defh, ch.site);
      fnv_num(defh, ch.choose);
      if (ch.choose == CHOOSE_NEAREST) fnv_num(defh, ch.r0);
    }
    // orient, only when set, after site, opened by its own token
    if (ch.has_orient) {
      fnv_add(defh, "orient");
      fnv_num(defh, ch.othi);
      fnv_num(defh, ch.othj);
    }
    // the attacker cap of exch, only when given, opened by its token
    if (ch.xmaxbond_set) {
      fnv_add(defh, "xmaxbond");
      fnv_num(defh, ch.xmaxbond);
    }
    // the inner radius of exch and the null entries of choose uniform self,
    // each only when set and opened by its own token, so a rule without them
    // digests unchanged
    if (ch.rmin > 0.0) {
      fnv_add(defh, "rmin");
      fnv_num(defh, ch.rmin);
    }
    if (ch.chself) fnv_add(defh, "self");
    // class and molecule, each only when set, opened by its token
    if (ch.cls_from || ch.cls_to) {
      fnv_add(defh, "class");
      fnv_num(defh, ch.cls_from);
      fnv_num(defh, ch.cls_to);
    }
    if (ch.molfilt) {
      fnv_add(defh, "molecule");
      fnv_num(defh, ch.molfilt);
    }
    // cross-type swap2, only when set, after the site, opened by the token
    // "btype2" for the reason newtype's map is: a one-type rule digests
    // unchanged.  The table was sorted at parse.  The declarations of btype2
    // go here too, since the "terms" token reads those of btype alone
    if (ch.cross()) {
      fnv_add(defh, "btype2");
      fnv_num(defh, ch.btype2);
      for (int k = 0; k < 3; k++) fnv_num(defh, ch.tdecl2[k]);
      for (const auto &e : ch.allow) {
        fnv_num(defh, e[0]);
        fnv_num(defh, e[1]);
        fnv_num(defh, e[2]);
      }
    }
  }
  // live counts, only when an expression reads one, after every rule,
  // opened by the token "counts" and followed by which slots count.  The
  // record then carries g_hat of those slots after its eight fixed fields.
  // The expressions are already in the digest as text, so a definition
  // without counts digests, and writes its record, unchanged, and a reader
  // whose definition matches the digest knows from its own expressions
  // that the field is there
  if (any_count) {
    fnv_add(defh, "counts");
    for (int s = 0; s < npathslot; s++) fnv_num(defh, slot_counts[s]);
  }
  // accept bond, only when set, opened by its own token, so a definition
  // without it digests unchanged.  r is in the expression text
  if (accept_mode == ACCEPT_BOND) fnv_add(defh, "accept-bond");
  // unit and termtype, only when given, as text
  if (unit_src) {
    fnv_add(defh, "unit");
    fnv_add(defh, unit_src == 1 ? "mol" : unit_name);
  }
  for (const auto &a : ttab_args) {
    fnv_add(defh, "termtype");
    for (const auto &w : a) fnv_add(defh, w.c_str());
  }
  // mtemp, only when set, with the compute's ID
  if (!mtemp_id.empty()) {
    fnv_add(defh, "mtemp");
    fnv_add(defh, mtemp_id.c_str());
  }
  // the directors, only when one is declared, by atom type
  if (dir_any) {
    fnv_add(defh, "directors");
    for (int t = 1; t <= atom->ntypes; t++) {
      fnv_num(defh, dir_kind[t]);
      fnv_num(defh, dir_bt[t]);
    }
  }
  // the count offsets of mode equilibrium, only when given, by atom type,
  // from the parsed values (the table is built later at setup)
  if (!gcount_args.empty()) {
    fnv_add(defh, "gcount");
    auto gc = gcount_args;
    std::sort(gc.begin(), gc.end());
    for (const auto &p : gc) {
      fnv_num(defh, p.first);
      fnv_num(defh, (double) p.second.size());
      for (double d : p.second) fnv_num(defh, d);
    }
  }
  // the end types, only for a definition with a departing map or a keeper
  // map on an exch rule without keeper, whose record then carries them
  // after every other field.  The token tells such a record from one
  // written without it, which has no field
  if (ends && tc_wide_src) fnv_add(defh, "ends");
}

/* ----------------------------------------------------------------------
   restart: store that identity, and the protocol's tiling, so a continued
   run can be checked against the run that wrote the file.

   The protocol clock rides along too.  Window start times come from
   update->atime, which LAMMPS carries across a restart, but the continuity
   check needs to know where the last interval ended so that a continued run
   is told apart from a replayed or skipped one.

   The record also carries the reaction entropy production accumulated so
   far and the count of events whose reverse was undefined, as global
   totals, so that a continued run resumes both rather than starting them
   at zero.
------------------------------------------------------------------------- */

void FixBondKinetic::write_restart(FILE *fp)
{
  uint64_t defh, conh;
  source_identity(defh, conh);

  // the entropy accumulators are per-rank partial sums: the record holds
  // their totals, which the reading run assigns to rank 0 alone
  double sig_all = 0.0;
  bigint und_all = 0;
  MPI_Allreduce(&sigma_local, &sig_all, 1, MPI_DOUBLE, MPI_SUM, world);
  MPI_Allreduce(&nsigma_undef, &und_all, 1, MPI_LMP_BIGINT, MPI_SUM, world);

  // eight fields, then g_hat of every count-reading slot when an
  // expression reads a count.  g_hat is global, the same on every rank,
  // and stored once
  // ...and then, for a definition with a departing map or a keeper map on
  // an exch rule without keeper, the end types: the state (0 not formed,
  // 1 narrowed, 2 wide), the numbers of bond and atom types, and the
  // table.  Global, the same on every rank
  const int nends = tc_wide_src ? (atom->nbondtypes + 1) * atom_ntypes1 : 0;
  std::vector<double> list(8 + (any_count ? npathslot : 0) + (tc_wide_src ? 3 + nends : 0));
  int n = 0;
  list[n++] = (double) FIXRESTART_VERSION;
  list[n++] = ubuf((int64_t) defh).d;
  list[n++] = ubuf((int64_t) conh).d;
  list[n++] = proto_dt;
  list[n++] = (double) proto_nevery;
  list[n++] = proto_last_t;
  list[n++] = sig_all;
  list[n++] = ubuf((int64_t) und_all).d;
  if (any_count)
    for (int s = 0; s < npathslot; s++)
      if (slot_counts[s]) list[n++] = slot_glast[s];
  if (tc_wide_src) {
    list[n++] = (double) tc_state;
    list[n++] = (double) atom->nbondtypes;
    list[n++] = (double) atom->ntypes;
    for (int k = 0; k < nends; k++)
      list[n++] = (tc_state == 1 && k < (int) tc_ends.size()) ? (double) tc_ends[k] : 0.0;
  }

  if (comm->me == 0) {
    int size = n * sizeof(double);
    fwrite(&size, sizeof(int), 1, fp);
    fwrite(list.data(), sizeof(double), n, fp);
  }
}

/* ---------------------------------------------------------------------- */

void FixBondKinetic::restart(char *buf)
{
  auto *list = (double *) buf;
  const int ver = (int) list[0];
  if (ver != FIXRESTART_VERSION)
    error->all(FLERR, Error::NOLASTLINE,
               "Fix bond/kinetic restart record is version {}, this build writes "
               "version {}",
               ver, FIXRESTART_VERSION);

  const auto olddef = (uint64_t) ubuf(list[1]).i;
  const auto oldcon = (uint64_t) ubuf(list[2]).i;
  uint64_t defh, conh;
  source_identity(defh, conh);
  // a definition with a departing or untyped keeper map: a record written
  // without the token digests without it and carries no end types, and
  // the run then forms them from its bonds
  bool ends_field = tc_wide_src;
  if (tc_wide_src && defh != olddef) {
    uint64_t dplain, cplain;
    source_identity(dplain, cplain, false);
    if (dplain == olddef) {
      defh = dplain;
      ends_field = false;
    }
  }

  if (defh != olddef)
    error->all(FLERR, Error::NOLASTLINE,
               "Fix bond/kinetic restart: the kinetic definition differs from the "
               "run that wrote this restart file (solver, mode, rate temperature, "
               "Nevery, g0/gb, nu, a director, or a rule's kind, types, cutoffs, caps, "
               "selectors, rate source, orient angles or angle, dihedral or improper "
               "type changed).  Restate the "
               "original command, or start a new run rather than continuing this "
               "one");
  if (conh != oldcon)
    error->all(FLERR, Error::NOLASTLINE,
               "Fix bond/kinetic restart: a rate or control TABLE FILE has changed "
               "since the run that wrote this restart file.  The command is the "
               "same but the process is not; restore the original table, or start "
               "a new run rather than continuing this one");

  proto_dt = list[3];
  proto_nevery = (int) list[4];
  proto_last_t = list[5];

  // the accumulated entropy production and the undefined count continue
  // from the record.  Both are reduced over ranks on output, so the totals
  // go to rank 0 and every other rank starts its partial sum at zero
  sigma_local = (comm->me == 0) ? list[6] : 0.0;
  nsigma_undef = (comm->me == 0) ? (bigint) ubuf(list[7]).i : 0;

  // live counts: the digest matched, so this definition reads counts
  // exactly when the writer's did, and then g_hat follows in slot order.
  // The next window builds its bound at the rates the last one ended with,
  // as the uninterrupted run does
  int k = 8;
  if (any_count)
    for (int s = 0; s < npathslot; s++)
      if (slot_counts[s]) slot_glast[s] = list[k++];
  // the end types the continued run had: E only grows over the fix's
  // life, so the next setup() takes the union with them
  if (ends_field) {
    const int st = (int) list[k++];
    const int nbt = (int) list[k++], nt = (int) list[k++];
    if (nbt != atom->nbondtypes || nt != atom->ntypes)
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic restart: the record holds the end types of {} bond types "
                 "and {} atom types, and this system has {} and {}",
                 nbt, nt, atom->nbondtypes, atom->ntypes);
    const int nends = (nbt + 1) * (nt + 1);
    tc_state = st;
    tc_ends.assign(nends, 0);
    for (int q = 0; q < nends; q++) tc_ends[q] = (list[k++] != 0.0) ? 1 : 0;
  }
}

/* ----------------------------------------------------------------------
   event log: one line per counted event, deterministic order
------------------------------------------------------------------------- */

void FixBondKinetic::write_elog()
{
  if (!elogname) return;

  // gather this window's counted events (each event is recorded by exactly
  // one rank) and write them in a decomposition-independent order:
  // (subcycle, tentative time, ids)

  constexpr int NE = 13;
  const int nlocalev = (int) events.size();
  std::vector<double> sendbuf(NE * nlocalev + 1);
  for (int e = 0; e < nlocalev; e++) {
    const Event &ev = events[e];
    sendbuf[NE * e + 0] = (double) ev.isub;
    sendbuf[NE * e + 1] = ev.tau;
    sendbuf[NE * e + 2] = (double) ev.channel;
    sendbuf[NE * e + 3] = ubuf(ev.tag1).d;
    sendbuf[NE * e + 4] = ubuf(ev.tag2).d;
    sendbuf[NE * e + 5] = ubuf(ev.tag3).d;
    sendbuf[NE * e + 6] = ev.du;
    sendbuf[NE * e + 7] = ubuf(ev.tag4).d;
    sendbuf[NE * e + 8] = (double) ev.bt_from;
    sendbuf[NE * e + 9] = (double) ev.bt_to;
    sendbuf[NE * e + 10] = ev.fmod;
    sendbuf[NE * e + 11] = (double) ev.has_mod;
    sendbuf[NE * e + 12] = (double) ev.rule;
  }

  const int nprocs = comm->nprocs;
  const int mycount = NE * nlocalev;
  std::vector<int> counts(nprocs, 0), displs(nprocs, 0);
  MPI_Gather(const_cast<int *>(&mycount), 1, MPI_INT, counts.data(), 1, MPI_INT, 0,
             world);
  std::vector<double> recvbuf(1);
  if (comm->me == 0) {
    int total = 0;
    for (int p = 0; p < nprocs; p++) {
      displs[p] = total;
      total += counts[p];
    }
    recvbuf.resize(total + 1);
  }
  MPI_Gatherv(sendbuf.data(), mycount, MPI_DOUBLE, recvbuf.data(), counts.data(),
              displs.data(), MPI_DOUBLE, 0, world);

  if (comm->me != 0 || !elogfp) return;

  int ntot = 0;
  for (int p = 0; p < nprocs; p++) ntot += counts[p];
  ntot /= NE;
  std::vector<Event> all(ntot);
  for (int e = 0; e < ntot; e++) {
    all[e].isub = (int) recvbuf[NE * e + 0];
    all[e].tau = recvbuf[NE * e + 1];
    all[e].channel = (int) recvbuf[NE * e + 2];
    all[e].tag1 = (tagint) ubuf(recvbuf[NE * e + 3]).i;
    all[e].tag2 = (tagint) ubuf(recvbuf[NE * e + 4]).i;
    all[e].tag3 = (tagint) ubuf(recvbuf[NE * e + 5]).i;
    all[e].du = recvbuf[NE * e + 6];
    all[e].tag4 = (tagint) ubuf(recvbuf[NE * e + 7]).i;
    all[e].bt_from = (int) recvbuf[NE * e + 8];
    all[e].bt_to = (int) recvbuf[NE * e + 9];
    all[e].fmod = recvbuf[NE * e + 10];
    all[e].has_mod = (int) recvbuf[NE * e + 11];
    all[e].rule = (int) recvbuf[NE * e + 12];
  }
  std::sort(all.begin(), all.end(), [](const Event &a, const Event &b) {
    if (a.isub != b.isub) return a.isub < b.isub;
    if (a.tau != b.tau) return a.tau < b.tau;
    if (a.tag1 != b.tag1) return a.tag1 < b.tag1;
    if (a.tag2 != b.tag2) return a.tag2 < b.tag2;
    return a.tag3 < b.tag3;
  });

  static const char *channame[] = {"on", "off", "exch", "conv", "swap2"};
  for (auto &ev : all) {
    fprintf(elogfp, BIGINT_FORMAT " %s " TAGINT_FORMAT " " TAGINT_FORMAT " " TAGINT_FORMAT
                    " %.10g",
            update->ntimestep, channame[ev.channel], ev.tag1, ev.tag2, ev.tag3, ev.du);
    // the first six columns are common to every kind; conv and swap2 append
    if (ev.channel == CHAN_CONV) fprintf(elogfp, " %d %d", ev.bt_from, ev.bt_to);
    else if (ev.channel == CHAN_SWAP2) {
      fprintf(elogfp, " " TAGINT_FORMAT, ev.tag4);
      // a cross-type rule: the type t1-t3 took; t2-t4 took the other
      if (ev.rule >= 0 && channels[ev.rule].cross()) fprintf(elogfp, " %d", ev.bt_to);
    }
    // catalyst and coop: the multiplier F the rate carried, last, on the
    // lines of a rule that has one
    if (ev.has_mod) fprintf(elogfp, " %.10g", ev.fmod);
    fputc('\n', elogfp);
  }
  fflush(elogfp);
}

/* ----------------------------------------------------------------------
   communication:
   commflag 1 = all-bond partner lists (forward or reverse)
   commflag 2 = changed-atom flags + updated 1-2 special lists (forward)
   commflag 3 = per-subcycle authoritative winners (forward)
   commflag 4 = per-subcycle live bond state (forward)
   commflag 5 = per-atom rate temperatures (forward)
   commflag 8 = live bond state with the order key of the pass (declared terms)
------------------------------------------------------------------------- */

int FixBondKinetic::pack_forward_comm(int n, int *fwlist, double *buf, int /*pbc_flag*/,
                                      int * /*pbc*/)
{
  int m = 0;
  if (commflag == 1) {
    for (int i = 0; i < n; i++) {
      const int j = fwlist[i];
      buf[m++] = ubuf(npartner[j]).d;
      for (int p = 0; p < npartner[j]; p++) {
        buf[m++] = ubuf(partner_tag[j][p]).d;
        buf[m++] = ubuf(partner_btype[j][p]).d;
      }
    }
  } else if (commflag == 2) {
    int **nspecial = atom->nspecial;
    tagint **special = atom->special;
    for (int i = 0; i < n; i++) {
      const int j = fwlist[i];
      buf[m++] = changedflag[j];
      const int ns = nspecial[j][0];
      buf[m++] = ubuf(ns).d;
      for (int k = 0; k < ns; k++) buf[m++] = ubuf(special[j][k]).d;
    }
  } else if (commflag == 3) {
    for (int i = 0; i < n; i++) {
      const int j = fwlist[i];
      buf[m++] = wtau[j];
      for (int q = 0; q < 5; q++) buf[m++] = ubuf(wid[j][q]).d;
    }
  } else if (commflag == 4) {
    for (int i = 0; i < n; i++) {
      const int j = fwlist[i];
      buf[m++] = ubuf(live_np[j]).d;
      for (int p = 0; p < live_np[j]; p++) {
        buf[m++] = ubuf(live_tag[j][p]).d;
        buf[m++] = ubuf(live_bt[j][p]).d;
      }
      // with newtype the atom type is live state too
      if (tc_on) buf[m++] = ubuf(atom->type[j]).d;
    }
  } else if (commflag == 7) {
    for (int i = 0; i < n; i++) {
      const int j = fwlist[i];
      buf[m++] = ubuf(atom->type[j]).d;
      buf[m++] = ubuf(tc_old[j]).d;
      buf[m++] = tc_key[j];
      buf[m++] = ubuf(tc_kid[j]).d;
    }
  } else if (commflag == 8) {
    for (int i = 0; i < n; i++) {
      const int j = fwlist[i];
      buf[m++] = ubuf(live_np[j]).d;
      for (int p = 0; p < live_np[j]; p++) {
        buf[m++] = ubuf(live_tag[j][p]).d;
        buf[m++] = ubuf(live_bt[j][p]).d;
      }
      buf[m++] = tm_tau[j];
      buf[m++] = ubuf(tm_kid[j]).d;
    }
  } else if (commflag == 6) {
    // the owner's residence position, unshifted: distances between these
    // are taken with the minimum image, so a periodic shift is not needed
    // ...and its director and type of that window
    for (int i = 0; i < n; i++) {
      for (int k = 0; k < 4; k++) buf[m++] = resx[fwlist[i]][k];
      if (resd)
        for (int k = 0; k < 5; k++) buf[m++] = resd[fwlist[i]][k];
    }
  } else if (commflag == 9) {
    // the owner's director of this window and its state
    for (int i = 0; i < n; i++)
      for (int k = 0; k < 4; k++) buf[m++] = odir[4 * (size_t) fwlist[i] + k];
  } else if (commflag == 20) {
    // molecule labels
    for (int i = 0; i < n; i++) buf[m++] = ubuf(mol_lab[fwlist[i]]).d;
  } else {
    for (int i = 0; i < n; i++) buf[m++] = pertemp[fwlist[i]];
  }
  return m;
}

void FixBondKinetic::unpack_forward_comm(int n, int first, double *buf)
{
  int m = 0;
  const int last = first + n;
  if (commflag == 1) {
    for (int i = first; i < last; i++) {
      npartner[i] = (int) ubuf(buf[m++]).i;
      for (int p = 0; p < npartner[i]; p++) {
        partner_tag[i][p] = (tagint) ubuf(buf[m++]).i;
        partner_btype[i][p] = (int) ubuf(buf[m++]).i;
      }
    }
  } else if (commflag == 2) {
    int **nspecial = atom->nspecial;
    tagint **special = atom->special;
    for (int i = first; i < last; i++) {
      changedflag[i] = buf[m++];
      const int ns = (int) ubuf(buf[m++]).i;
      nspecial[i][0] = ns;
      for (int k = 0; k < ns; k++) special[i][k] = (tagint) ubuf(buf[m++]).i;
    }
  } else if (commflag == 3) {
    for (int i = first; i < last; i++) {
      wtau[i] = buf[m++];
      for (int q = 0; q < 5; q++) wid[i][q] = (tagint) ubuf(buf[m++]).i;
    }
  } else if (commflag == 4) {
    for (int i = first; i < last; i++) {
      live_np[i] = (int) ubuf(buf[m++]).i;
      for (int p = 0; p < live_np[i]; p++) {
        live_tag[i][p] = (tagint) ubuf(buf[m++]).i;
        live_bt[i][p] = (int) ubuf(buf[m++]).i;
      }
      if (tc_on) atom->type[i] = (int) ubuf(buf[m++]).i;
    }
  } else if (commflag == 7) {
    for (int i = first; i < last; i++) {
      atom->type[i] = (int) ubuf(buf[m++]).i;
      tc_old[i] = (int) ubuf(buf[m++]).i;
      tc_key[i] = buf[m++];
      tc_kid[i] = (tagint) ubuf(buf[m++]).i;
    }
  } else if (commflag == 8) {
    for (int i = first; i < last; i++) {
      // an atom some rank edited in this pass: this slot still holds its
      // subwindow-start lists, unless this rank edited it and kept them
      const int np = (int) ubuf(buf[m]).i;
      const double tau = buf[m + 1 + 2 * np];
      if (tau < BIG) term_save(i);
      m++;
      live_np[i] = np;
      for (int p = 0; p < np; p++) {
        live_tag[i][p] = (tagint) ubuf(buf[m++]).i;
        live_bt[i][p] = (int) ubuf(buf[m++]).i;
      }
      tm_tau[i] = buf[m++];
      tm_kid[i] = (tagint) ubuf(buf[m++]).i;
    }
  } else if (commflag == 6) {
    for (int i = first; i < last; i++) {
      for (int k = 0; k < 4; k++) resx[i][k] = buf[m++];
      if (resd)
        for (int k = 0; k < 5; k++) resd[i][k] = buf[m++];
    }
  } else if (commflag == 9) {
    for (int i = first; i < last; i++)
      for (int k = 0; k < 4; k++) odir[4 * (size_t) i + k] = buf[m++];
  } else if (commflag == 20) {
    for (int i = first; i < last; i++) mol_lab[i] = (tagint) ubuf(buf[m++]).i;
  } else {
    for (int i = first; i < last; i++) pertemp[i] = buf[m++];
  }
}

int FixBondKinetic::pack_reverse_comm(int n, int first, double *buf)
{
  int m = 0;
  const int last = first + n;
  if (commflag == 20) {
    // molecule labels: the ghosts' labels back to their owners
    for (int i = first; i < last; i++) buf[m++] = ubuf(mol_lab[i]).d;
    return m;
  }
  for (int i = first; i < last; i++) {
    buf[m++] = ubuf(npartner[i]).d;
    for (int p = 0; p < npartner[i]; p++) {
      buf[m++] = ubuf(partner_tag[i][p]).d;
      buf[m++] = ubuf(partner_btype[i][p]).d;
    }
  }
  return m;
}

void FixBondKinetic::unpack_reverse_comm(int n, int *rvlist, double *buf)
{
  const int bpa = MAX(1, atom->bond_per_atom);
  int m = 0;
  if (commflag == 20) {
    for (int i = 0; i < n; i++) {
      const tagint l = (tagint) ubuf(buf[m++]).i;
      if (l < mol_lab[rvlist[i]]) mol_lab[rvlist[i]] = l;
    }
    return;
  }
  for (int i = 0; i < n; i++) {
    const int j = rvlist[i];
    const int np = (int) ubuf(buf[m++]).i;
    for (int p = 0; p < np; p++) {
      const tagint ptag = (tagint) ubuf(buf[m++]).i;
      const int bt = (int) ubuf(buf[m++]).i;
      bool have = false;
      for (int q = 0; q < npartner[j]; q++)
        if (partner_tag[j][q] == ptag) {
          have = true;
          break;
        }
      if (!have) {
        if (npartner[j] == bpa_alloc)
          error->one(FLERR, Error::NOLASTLINE,
                     "Fix bond/kinetic partner list overflow: atom {} takes part in more than "
                     "{} bonds (every bond counts, managed or not, whichever atom stores it), "
                     "the bonds per atom this run allocates.  Raise extra/bond/per/atom in "
                     "read_data or create_box",
                     atom->tag[j], bpa);
        partner_tag[j][npartner[j]] = ptag;
        partner_btype[j][npartner[j]] = bt;
        npartner[j]++;
      }
    }
  }
}

/* ---------------------------------------------------------------------- */

double FixBondKinetic::compute_scalar()
{
  double all = 0.0;
  MPI_Allreduce(&du_local, &all, 1, MPI_DOUBLE, MPI_SUM, world);
  return all;
}

/* ----------------------------------------------------------------------
   sum one event into the entropy-production accumulators.  Called only on
   the rank that counts the event, so the sum is over the event stream once.
------------------------------------------------------------------------- */

void FixBondKinetic::accumulate_sigma(const Event &ev)
{
  if (ev.sigma_ok && std::isfinite(ev.sigma))
    sigma_local += ev.sigma;
  else
    nsigma_undef++;
}

double FixBondKinetic::compute_vector(int n)
{
  // elements 0-5 are the event totals and subcycle counters set below;
  // per-pathway accepted event counts follow them, in command order, one
  // slot per pathway and one slot for each rule without pathways
  // ...and after the pathway slots, the conv and swap2 totals: conv at
  // 6 + Nslot, swap2 at 7 + Nslot, then the reaction entropy production at
  // 8 + Nslot and the number of events whose reverse was unavailable at
  // 9 + Nslot.  Those two resume from a restart; the counts and the audit
  // do not, so a ratio of them read from a continued run mixes a resumed
  // sum with fresh counts
  const int nv = 10 + npathslot;
  // ...and last, the bonds of each bond type now, managed or not
  const int nres = nv + 4 * (int) channels.size();
  // ...and after the bond counts, the neighbor builds this fix requested
  // one step early since it was defined.  Every rank decides them together,
  // so the count is the same on all
  if (n == nres + atom->nbondtypes) return (double) n_early;
  if (n >= nres) {
    count_bond_types();
    return vec_nb[n - nres + 1];
  }
  // ...and after those, four residence elements per rule in command order:
  // the candidates now, the geometric entries and exits of the last window,
  // and the running mean residence.  They are already global, and every
  // rank holds the same values, so they need no reduction here
  if (n >= nv) {
    const int q = (n - nv) / 4;
    switch ((n - nv) % 4) {
      case 0:
        return (double) res_now[q];
      case 1:
        return (double) res_new[q];
      case 2:
        return (double) res_lost[q];
      default:
        return res_mean[q];
    }
  }
  std::vector<double> local(nv, 0.0), all(nv, 0.0);
  local[0] = (double) non_total;
  local[1] = (double) noff_total;
  local[2] = (double) nexch_total;
  local[3] = (double) nreject_total;
  for (int q = 0; q < npathslot; q++) local[6 + q] = (double) path_count[q];
  local[6 + npathslot] = (double) nconv_total;
  local[7 + npathslot] = (double) nswap2_total;
  local[8 + npathslot] = sigma_local;
  local[9 + npathslot] = (double) nsigma_undef;
  MPI_Allreduce(local.data(), all.data(), nv, MPI_DOUBLE, MPI_SUM, world);
  // subcycle counters are identical on every rank: no reduction
  all[4] = (double) nsub_total;
  all[5] = (double) nsub_last;
  return all[n];
}

/* ---------------------------------------------------------------------- */

double FixBondKinetic::memory_usage()
{
  const int bpa = MAX(1, atom->bond_per_atom);
  double bytes = (double) nmax_atoms * (2.0 * sizeof(double) + 2.0 * sizeof(int));
  bytes += (double) nmax_atoms * bpa * (sizeof(tagint) + sizeof(int));
  bytes += (double) cands.capacity() * sizeof(Cand);
  bytes += (double) atom->nmax * 4.0 * sizeof(double);
  for (const auto &l : resl) bytes += (double) l.capacity() * sizeof(ResRec);
  return bytes;
}
