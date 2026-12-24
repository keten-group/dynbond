/* -*- c++ -*- ----------------------------------------------------------
   LAMMPS - Large-scale Atomic/Molecular Massively Parallel Simulator
   https://www.lammps.org/, Sandia National Laboratories
   LAMMPS development team: developers@lammps.org

   Copyright (2003) Sandia Corporation.  Under the terms of Contract
   DE-AC04-94AL85000 with Sandia Corporation, the U.S. Government retains
   certain rights in this software.  This software is distributed under
   the GNU General Public License.

   See the README file in the top-level LAMMPS directory.
------------------------------------------------------------------------- */

#ifdef FIX_CLASS
// clang-format off
FixStyle(bond/kinetic,FixBondKinetic);
// clang-format on
#else

#ifndef LMP_FIX_BOND_KINETIC_H
#define LMP_FIX_BOND_KINETIC_H

#include "fix.h"

#include "rate_source.h"

#include <array>
#include <cstdio>
#include <string>
#include <map>
#include <set>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace LAMMPS_NS {

class FixBondKinetic : public Fix {
 public:
  FixBondKinetic(class LAMMPS *, int, char **);
  ~FixBondKinetic() override;
  int setmask() override;
  void init() override;
  void init_list(int, class NeighList *) override;
  void setup(int) override;
  void post_integrate() override;
  void post_neighbor() override;
  void setup_post_neighbor() override;
  void post_run() override;

  int pack_forward_comm(int, int *, double *, int, int *) override;
  void unpack_forward_comm(int, int, double *) override;
  int pack_reverse_comm(int, int, double *) override;
  void unpack_reverse_comm(int, int *, double *) override;

  double compute_scalar() override;
  double compute_vector(int) override;
  double memory_usage() override;

 protected:
  // CHAN_CONV: A-B[b1] -> A-B[b2], one edge retyped in place
  // CHAN_SWAP2: A-B + C-D -> A-C + B-D, two disjoint edges replaced at once
  enum { CHAN_ON, CHAN_OFF, CHAN_EXCH, CHAN_CONV, CHAN_SWAP2 };
  // MODE_DIRECT: a supplied rate IS the final event rate, with no acceptance
  // MODE_EQUIL: both event rates are DERIVED from a free-energy target, so
  //   the rules carry no rate of their own.
  enum { MODE_GATE, MODE_METROPOLIS, MODE_DIRECT, MODE_EQUIL };
  // TEMP_PROTOCOL: a prescribed, uniform T(t)
  enum { TEMP_TARGET, TEMP_EMA, TEMP_CHUNK, TEMP_PROTOCOL };
  enum { SOLVER_SUBCYCLE, SOLVER_SSA };
  // a prescribed control is a constant, an expression of t, or a table of t
  enum { CTRL_CONST, CTRL_EXPR, CTRL_TABLE };
  // the cosine of an end without a usable director, both outside [-1, 1]:
  // a weak bisector, and no director at all
  static constexpr double COS_WEAK = 7.0;
  static constexpr double COS_NODIR = 9.0;
  // a caller that passed no cosines to a rate lookup
  static constexpr double COS_UNSET = 11.0;

  // Canonical identity of an unordered pair.  This is the KEY itself, not a
  // hash of it: the mixing function below only picks a bucket, and equality
  // compares the full pair.  Using a mixed 64-bit value AS the key collides
  // once tagint is 64 bits wide -- (1, 4294967396) and (4294967297,
  // 4294967397) both mixed to 0x9e3779dd7f4a7c14 -- which would silently
  // drop one of the two pairs from the candidate registry.
  struct PairKey {
    tagint lo, hi;
    bool operator==(const PairKey &o) const { return lo == o.lo && hi == o.hi; }
  };

  struct PairKeyHash {
    std::size_t operator()(const PairKey &k) const
    {
      const uint64_t a = static_cast<uint64_t>(k.lo);
      const uint64_t b = static_cast<uint64_t>(k.hi);
      uint64_t h = a * 0x9E3779B97F4A7C15ull;
      h ^= (b + 0x9E3779B97F4A7C15ull + (h << 6) + (h >> 2));
      return static_cast<std::size_t>(h);
    }
  };

  // one named child pathway of an off rule.  The parent rule owns
  // everything that decides whether it applies (bond type, coordination,
  // state, gate shell); a child owns only what sets a rate.  Several
  // children of the same parent are parallel competing pathways: their
  // rates add, and one clock is drawn for their total.
  struct Pathway {
    std::string label;
    double prefac, nexp, ea;
    double bellx;          // Bell activation length, signed (0 = disabled)
    RateSourceNS::Source src;    // SRC_ARRHENIUS: rate from prefac/nexp/ea above
  };

  // one rate-table row (a channel block from the fix command).
  // coord/state requirements refer to the itype/jtype side for on rows and
  // to either orientation for off rows; -1 (coord) and INT_MIN (state)
  // mean "any".
  struct Channel {
    int ctype;             // CHAN_ON / CHAN_OFF / CHAN_EXCH
    int btype;             // managed bond type
    int itype, jtype;      // on: eligible atom types
    int ktype;             // exch: candidate atom type
    int keeper;            // exch: atom type of the end that keeps the bond
    // exch: the attacker must carry fewer than xmaxbond managed bonds.  1,
    // a free attacker, unless maxbond is given
    int xmaxbond = 1;
    bool xmaxbond_set = false;
                           // (-1 = either end)
    int bt_to;             // conv: destination bond type
    double r1, r2;         // on: gate shell
    double rc;             // exch (and metropolis on) cutoff
    double prefac, nexp, ea;
    double bellx;          // off: Bell activation length (0 = disabled)
    int imaxbond, jmaxbond;    // on: valence caps (0 = unlimited)
    int coordi, coordj;    // required live coordination numbers
    int statei, statej;    // required statevar values
    // off: named competing child pathways.  Empty means the singleton row,
    // whose rate lives in prefac/nexp/ea/bellx above.
    std::vector<Pathway> paths;
    RateSourceNS::Source src;    // SRC_ARRHENIUS: rate from prefac/nexp/ea above
    // newtype: (who, new atom type) pairs.  who is an atom type on on, off,
    // conv and swap2 (a reacting bead of that type becomes the new type) and
    // a role code NT_KEEPER, NT_DEPARTING or NT_ATTACKER on exch.  Empty
    // means the rule changes no atom type.
    std::vector<std::pair<int, int>> newtype;
    // angle, dihedral and improper declarations: per kind (TK_ANGLE,
    // TK_DIHEDRAL, TK_IMPROPER) the term type a bond of this rule's bond
    // type carries, 0 for none, -1 when the rule says nothing
    int tdecl[3] = {-1, -1, -1};
    // a cross-type swap2: the declaration of its second bond type
    int tdecl2[3] = {-1, -1, -1};
    // local rate modifiers: catalyst T R a multiplies the rate by (1 + a n),
    // coop R b by (1 + b m).  mcat_type -1 and mcoop_r -1 mean absent
    int mcat_type = -1;
    double mcat_r = -1.0, mcat_a = 0.0;
    double mcoop_r = -1.0, mcoop_b = 0.0;
    bool has_mod() const { return mcat_type > 0 || mcoop_r > 0.0; }
    // a part with a zero factor multiplies by exactly 1 and is never counted;
    // a factor may be negative, an inhibitor
    bool cat_active() const { return mcat_type > 0 && mcat_a != 0.0; }
    bool coop_active() const { return mcoop_r > 0.0 && mcoop_b != 0.0; }
    bool mod_active() const { return cat_active() || coop_active(); }
    // per-site proposals: which atoms are the sites, how a site picks among
    // its candidates, and the separation nearest picks by.  SITE_NONE is the
    // per-candidate rule
    int site = 0;
    int choose = -1;    // -1: not given (uniform once site is)
    double r0 = 0.0;
    // choose uniform self: an exch keeper's departing partners join its
    // draw as null outcomes, so each triple weighs 1/(|C_s| + n_0)
    bool chself = false;
    // exch: the inner radius of the zone, on both separations as rc is.
    // 0 without rmin, the whole ball
    double rmin = 0.0;
    // orientation gate: orient THI THJ on an on rule, in degrees, -1 for
    // none at that end.  Without the keyword the rule tests the distance
    // shell alone
    bool has_orient = false;
    double othi = -1.0, othj = -1.0;
    // cross-type swap2: the second bond type, 0 on a one-type rule.  allow:
    // an edge of type b may join atom types I <= J only if (I, J, b) is
    // listed, on top of itype/jtype; empty admits every pair.  r1b, r2b:
    // the gate shell of btype2
    int btype2 = 0;
    std::vector<std::array<int, 3>> allow;
    double r1b = -1.0, r2b = -1.0;
    bool cross() const { return btype2 > 0; }
    // exch class: the unit context of the bond the event removes and of the
    // bond it makes, CTX_ANY, CTX_INTRA or CTX_INTER
    int cls_from = 0, cls_to = 0;
    // exch and swap2 molecule: MOL_ANY, MOL_SAME or MOL_DIFF
    int molfilt = 0;
  };
  enum { SITE_NONE = 0, SITE_I, SITE_J, SITE_BOTH, SITE_ATOM, SITE_KEEPER, SITE_ATTACKER };
  enum { CHOOSE_UNIFORM = 0, CHOOSE_NEAREST, CHOOSE_LOWEST };
  enum { NT_KEEPER = -1, NT_DEPARTING = -2, NT_ATTACKER = -3 };
  enum { TK_ANGLE = 0, TK_DIHEDRAL = 1, TK_IMPROPER = 2 };
  // the context of a term or a bond, and the molecule filter
  enum { CTX_ANY = 0, CTX_INTRA, CTX_INTER, CTX_OPEN, CTX_CLOSED, CTX_MIXED };
  // a declaration angle bytype: the bond carries the kind, and the termtype
  // table alone gives the type
  static constexpr int TT_BYTYPE = 1 << 29;
  enum { MOL_ANY = 0, MOL_SAME, MOL_DIFF };

  // one candidate event, geometry frozen at the window start.
  // i     = map-resolved index of the tagmin atom (owned copy when owned):
  //         used as its conflict slot and for topology mutations
  // jslot = map-resolved index of the tagmax atom (same role)
  // j     = image of the tagmax atom closest to i: used for geometry only
  // The applicable table row (hence the rate) is resolved per subcycle
  // from the live coordination numbers and state values.
  struct Cand {
    tagint tagmin, tagmax;    // pair identity (RNG key)
    int i, j, jslot;
    int bond_bt;              // btype carried (bonded) or to be created
    double rsq;
    double tension;           // dU/dr of the (would-be) bond at frozen r
    // orientation: the cosine at the tagmin end and at the tagmax end
    // between the end's director and the direction to the other end, at the
    // frozen geometry.  COS_WEAK or COS_NODIR when that end has no usable
    // director, and COS_NODIR whenever no rule reads orientation
    double cos_lo = COS_NODIR, cos_hi = COS_NODIR;
  };

  // one latent exchange triple A-B + C -> A-C + B, geometry frozen at the
  // window start; whether A-B is bonded (with btype) and C is free is
  // re-evaluated per subcycle from the live bond state.  Slot indices
  // are map-resolved; cgeom is the image of C closest to A for geometry.
  struct ExchCand {
    tagint taga, tagb, tagc;
    int ia, ibslot, icslot, cgeom;
    int chan;                 // channel table row
    int btype;                // bond type of the A-B bond
    double rsq_ac, rsq_ab;
    double k;
  };

  // one two-bond exchange candidate A-B + C-D -> A-C + B-D, in the canonical
  // order: t1 < t2, t3 < t4, t1 < t3, and (t3, t4) ordered so that the
  // created edges are t1-t3 and t2-t4.  Slots are map-resolved; the four
  // squared distances are of the removed and created pairs.
  struct Swap2Cand {
    tagint t1, t2, t3, t4;
    int s1, s2, s3, s4;
    int chan;                 // channel table row
    // the bond type of each edge: removed t1-t2 and t3-t4, made t1-t3 and
    // t2-t4.  One type on a one-type rule, one of each on a cross-type one
    int bt12, bt34, bt13, bt24;
    double rsq_12, rsq_34, rsq_13, rsq_24;
    double k;
  };

  // frozen proximity graph of the exchange channel (window start): for
  // every canonical slot, the neighbors inside the largest exch cutoff
  struct ProxNb {
    tagint ptag;              // neighbor tag
    int slot, geom;           // map-resolved slot; image closest to the owner
    double rsq;
  };

  // executed event (for topology bookkeeping, audit, and the log)
  struct Event {
    double tau;
    int isub;                 // subcycle index (log ordering); SSA: ordinal
    int channel;              // CHAN_*
    tagint tag1, tag2, tag3;  // participants (tag3 = 0 unless exch/swap2)
    tagint tag4 = 0;          // fourth participant (swap2 only)
    int bt_from = 0, bt_to = 0;    // bond type before / after the event
    double du;
    double du_acc = 0.0;      // the dU the Metropolis test reads
    // identity and diagnostics (rxlog); rule is the channel table index,
    // path the child index inside an off rule (-1 = singleton)
    int rule = -1, path = -1;
    double soffset = 0.0;     // SSA: cumulative reaction-block time
    double temp = 0.0;        // rate temperature used
    double tension = 0.0;     // signed bond tension where a Bell factor applies
    double loghaz = 0.0;      // log of the input (proposal) rate
    double logacc = 0.0;      // log of the accepted rate h = k * a
    // reaction contribution to entropy production, in units of k_B:
    // sigma = log[h(x->y) / h(y->x)] at the frozen coordinates of this
    // window and the controls of this instant.  sigma_ok is 0 when no rule
    // declares the reverse move, or the geometry does not enable it, in
    // which case sigma is meaningless and is not summed.
    double sigma = 0.0;
    int sigma_ok = 0;
    // atom types the event changed (newtype): the beads' tags, old and new
    // types, and under the subcycle solver the order key (tau, key0) of the
    // event inside its subwindow, which places the cross term of two beads
    // retyped by different events of one subwindow on the later event
    int nret = 0;
    tagint rtag[4] = {0, 0, 0, 0};
    int rold[4] = {0, 0, 0, 0}, rnew[4] = {0, 0, 0, 0};
    tagint key0 = 0;
    // local rate modifiers: the multiplier F the event rate carried, and
    // whether the rule has one (then the logs append F)
    double fmod = 1.0;
    int has_mod = 0;
  };

  std::vector<Channel> channels;

  // ---- newtype: atom types changed by events ---------------------------
  bool tc_on;                  // does any rule carry newtype?
  bool tc_energy;              // can the pair energy of a type change be computed?
  bool tc_cutwarned;           // the parallel ghost-cutoff warning has been considered
  // the fix's own pair binning in place of the full ghost list
  bool prox_own;
  double prox_reach;
  double list_cut;    // the cutoff of a list requested at the reach, else 0
  double need_cut;    // the reach every owned atom's partners must lie in, incl. 2 rc in parallel
  std::vector<double> hold_x;    // owned positions at the last neighbor build
  double hold_lo[3], hold_hi[3], hold_sublo[3], hold_subhi[3];
  void check_reach();
  bool reach_covered(const double *pos, const double *pad, double boxpad, double *why);
  std::vector<double> ghost_reg;    // every rank's ghost region at the last build
  void reach_ahead();
  double list_eff() const;
  void window_start();
  bigint n_early, n_early_said;    // neighbor builds requested early
  struct EqLine {
    int ch;
    tagint t[4];
    int bf, bto;
    std::string s;
  };
  std::vector<EqLine> eq_lines;    // an eqdump block's H lines
  void eq_flush();
  std::vector<int> own_mem, own_head, own_next;
  bool gate_term_warned;       // gate with declared terms has been warned about
  std::vector<char> tc_reach;  // (ntypes+1)^2: can a bead of type a become type b?
  // per-window binning of owned and ghost atoms, for the pair neighbourhood
  // of a retyped bead at the frozen geometry
  std::vector<int> tc_head, tc_next;
  double tc_lo[3], tc_binv[3], tc_bsize;
  int tc_nb[3];
  std::vector<int> tc_type0;   // types at the start of the subwindow (subcycle)
  std::vector<int> tc_old;     // old type of an atom retyped in this subwindow, else -1
  std::vector<double> tc_key;  // its event's tau
  std::vector<tagint> tc_kid;  // its event's key0
  bool canreach(int a, int b) const
  {
    return tc_on ? tc_reach[(size_t) a * (atom_ntypes1) + b] != 0 : a == b;
  }
  int atom_ntypes1;            // ntypes + 1, the stride of tc_reach
  // a departing map, or a keeper map on an exch rule without keeper, starts
  // from the end types a bond of the rule's type can carry (tc_ends, per
  // bond type and atom type) rather than from every type.  Narrowed at
  // setup() only when no other fix can make bonds or change atom types
  // during the run, else the reach is kept wide (every type)
  bool tc_wide_src = false;    // does a rule carry such a map?
  bool tc_narrow = false;      // is the reach narrowed for this run?
  bool tc_widelog = false;     // has the kept-wide note been written?
  // E only grows over the fix's life: 0 not yet formed, 1 narrowed (E in
  // tc_ends), 2 wide (every type).  Carried in the restart record whenever
  // tc_wide_src
  int tc_state = 0;
  std::vector<char> tc_ends;   // (nbondtypes + 1) x (ntypes + 1)
  void tc_build_reach(const std::vector<char> *ends);
  void tc_narrow_setup();
  void tc_ends_check();
  int nt_by_type(const Channel &ch, int t) const;
  int nt_by_role(const Channel &ch, int role, int t) const;
  void tc_map_event(int rule, int channel, int n, const int *oldt, int *newt) const;
  void tc_build_bins();
  bool tc_complete(int i, double &need) const;
  int tc_image(tagint t, double &need) const;    // a complete image of atom t, or -1
  // the image of atom t to read geometry from (the owned copy, else the
  // ghost image nearest the subdomain), and the squared distance of a pair
  // read around an owned member when there is one.  pair_rsq returns -1
  // when an atom is not on this rank
  int geom_image(tagint t) const;
  double pair_rsq(tagint ta, tagint tb, int *ga = nullptr, int *gb = nullptr) const;
  // pair-energy change of retyping the beads of one event, at the frozen
  // geometry.  base: the types of every other atom; edits: pairs whose 1-2
  // status the event changes (+1 made, -1 removed)
  double tc_event_energy(int n, const int *slot, const tagint *tg, const int *told,
                         const int *tnew, const int *base, int nedit, const tagint *ea,
                         const tagint *eb, const int *esign);
  double tc_pair_e(int i, int k, int ti, int tk, double rsq, double flj, double fcoul) const;
  bool tc_bonded12(int slot, tagint tk, int nedit, const tagint *ea, const tagint *eb,
                   const int *esign) const;
  void tc_apply(Event &ev, int n, const int *slot, const tagint *tg, const int *told,
                const int *tnew, int rule, int channel);
  void tc_cross_terms(size_t ev_begin);

  // ---- angle-aware events ----------------------------------------------
  // A term containing a managed bond is a function of the bond graph: a
  // path carries a term of a kind iff it contains a managed bond and every
  // managed bond in it is declared for that kind, and the term then has
  // the one declared type of the kind.  Unmanaged bonds carry every kind.
  struct TermKey {
    int kind;
    // its type, a function of the managed bond types of its path; not part
    // of the key: a term is identified by its atoms
    int type = 0;
    tagint a[4];    // canonical: angle a<c (a, centre, c, 0); dihedral a<d;
                    // improper centre first, then the others by tag
    bool operator==(const TermKey &o) const
    {
      return kind == o.kind && a[0] == o.a[0] && a[1] == o.a[1] && a[2] == o.a[2] &&
          a[3] == o.a[3];
    }
    bool operator<(const TermKey &o) const
    {
      if (kind != o.kind) return kind < o.kind;
      for (int q = 0; q < 4; q++)
        if (a[q] != o.a[q]) return a[q] < o.a[q];
      return false;
    }
  };
  // one edge an event (or a window) changes: bond type before and after,
  // 0 for absent
  struct TermEdit {
    tagint a, b;
    int bt0, bt1;
  };
  enum { TV_START, TV_LIVE, TV_LIVE0, TV_KEY };
  bool term_style[3];          // is the style of this kind defined?
  bool term_kind_on[3];        // does some rule declare a type for it?
  bool term_on;                // any kind on: events add and remove terms
  bool term_check_on;          // any style defined: setup checks the topology
  int term_type[3];            // a declared type per kind, nonzero if any
  // per kind and managed bond type, the declared term type (0 none), and the
  // termmix table: the type of a term whose managed bond types declare
  // different types, keyed by the set of those bond types
  std::vector<int> term_dec[3];
  std::map<std::vector<int>, int> term_mix[3];
  std::vector<std::array<int, 5>> termmix_args;    // kind, T, b1, b2, b3 (0) as parsed
  void termmix_parse(int &iarg, int narg, char **arg);
  int term_type_of(int k, int b1, int b2, int b3) const;
  void termmix_requirement();
  std::vector<char> term_carry[3];    // per bond type: may a term of the kind rest on it?
  // subcycle: the live lists of a slot as they were at the subwindow start,
  // saved before its first edit, and the order key of the event that edited
  // the atom in this subwindow (BIG = not edited)
  std::vector<int> tm_sv;
  std::vector<std::vector<std::pair<tagint, int>>> tm_pool;
  std::vector<int> tm_used;
  std::vector<double> tm_tau;
  std::vector<tagint> tm_kid;
  double tm_cut_tau;           // TV_KEY: atoms edited before this key read their new lists
  tagint tm_cut_kid;
  bool tm_missing;             // a lookup met an atom this rank does not hold
  tagint tm_missing_tag;
  void term_parse(Channel &ch, int &iarg, int narg, char **arg, const char *chname);
  void term_init();
  void term_setup_check();
  void term_save(int slot);
  void term_reset_saved();
  bool term_nbrs(tagint t, int view, int nedit, const TermEdit *ed,
                 std::vector<std::pair<tagint, int>> &out);
  void term_collect(int view, int nedit, const TermEdit *ed, bool after, int nthrough,
                    const TermEdit *through, std::vector<TermKey> &out, bool strict);
  double term_energy(const TermKey &k, int anchor);
  int term_anchor(int n, const tagint *tags);
  double term_delta(int view, int nedit, const TermEdit *ed, int anchor);
  int term_event_edits(const Event &ev, TermEdit *ed) const;
  void term_cross(size_t ev_begin);
  void term_store();
  void term_missing_error(const char *where);

  // ---- units, term types by position, 1-3 and 1-4 weights, class and
  // molecule filters.  fix_bond_kinetic_graph.cpp.
  //
  // the unit: a per-atom integer that never changes (a repeat unit), from
  // the molecule ID (unit mol) or a custom integer vector (unit i_name)
  int unit_src;                // 0 none, 1 molecule ID, 2 custom vector
  char *unit_name;             // the i_name, without the i_
  int unit_index;              // its index in atom->ivector
  bool unit_on;
  tagint unit_of(int slot) const;
  tagint unit_of_tag(tagint t) const;    // -1 when this rank does not hold the atom
  int bond_ctx(tagint a, tagint b) const;    // CTX_INTRA, CTX_INTER, or CTX_ANY unknown
  void unit_parse(int &iarg, int narg, char **arg);
  // termtype KIND T a1 a2 a3 [a4] [ctx]: the type of a term by the atom
  // types of its path and its context.  0 in at[] is the wildcard *
  struct TermTypeEntry {
    int kind, type, ctx;
    int at[4];
  };
  std::vector<TermTypeEntry> ttab;
  std::vector<std::array<std::string, 7>> ttab_args;    // as parsed, resolved at init
  bool ttab_kind[3];           // some entry of this kind
  bool uterm_kind[3];          // some open or closed entry of this kind: unit terms
  bool uterm_on;
  int uterm_maxatoms;          // the largest unit the walk accepts (unit ... maxatoms N)
  void termtype_parse(int &iarg, int narg, char **arg);
  void termtype_init();
  int ttab_lookup(int k, const int *types, int ctx) const;
  int term_resolve(int k, const tagint *path, int b1, int b2, int b3, bool strict, bool &skip);
  // the unit terms of the unit holding seed (and seed2, 0 for none): the
  // walk starts from both, so a unit held together only by an edited bond
  // is found whole in either view.  visited, if given, gets the atoms walked
  void unit_collect(int view, int nedit, const TermEdit *ed, tagint seed, tagint seed2,
                    std::vector<TermKey> &out, std::set<tagint> *visited = nullptr,
                    bool setup = false, bool strict = false);
  // the units the setup check skips on every rank: past maxatoms, or with
  // no atom that can take part in an event.  Indexed by unit number
  std::unordered_set<tagint> uterm_skip;
  bool unit_skipped(tagint u) const { return uterm_skip.count(u) > 0; }
  void unit_activity_init();
  bool in_setup_check = false;   // the unit walks of term_setup_check
  void unit_missing_error(tagint unit, tagint missing);
  bool unit_owned(tagint unit) const;    // this rank owns an atom of the unit
  // the context of a bond between atoms of units ua and ub: intra inside one
  // unit other than 0 (0 is no unit), inter otherwise
  static int unit_ctx(tagint ua, tagint ub) { return (ua == ub && ua != 0) ? (int) CTX_INTRA : (int) CTX_INTER; }
  // a pair LAMMPS leaves out of its neighbor lists: neigh_modify exclude
  bool pair_excluded(int i, int j) const;
  // the pair energy LAMMPS computes for a pair of special class c (0 none,
  // 1, 2, 3): zero when the class's weights drop it from the lists
  double pair_energy_class(int i, int j, int itype, int jtype, double rsq, int c);
  bool unit_term_types(int k, const tagint *path, int &topen, int &tclosed);
  // 1-3 and 1-4 weights other than 1: the energy of the pairs whose special
  // class an event changes, booked in dU with term_delta
  bool sp_on;
  bool sp_walk;                // a zero 1-3 or 1-4 weight: candidates from the graph walk
  double sp_wl[4], sp_wc[4];   // effective weights by class: none, 1-2, 1-3, 1-4
  double special_delta(int view, int nedit, const TermEdit *ed, int anchor);
  void special_init();
  // the molecule filter: connected pieces of the bond graph
  bool mol_on;
  std::vector<tagint> mol_lab;
  void mol_label();
  bool mol_ok(const Channel &ch, int sa, int sc) const;
  // the class filter
  bool class_ok(const Channel &ch, int ctx_rm, int ctx_mk) const;
  void graph_init();

  // ---- local rate modifiers --------------------------------------------
  // fix_bond_kinetic_modifiers.cpp
  struct BallNb {
    int slot;      // atom->map() of the atom: where per-atom arrays are read
    double rsq;    // squared distance to the ball's centre
  };
  bool mod_any;                // does any rule carry catalyst or coop?
  bool mod_on;                 // ...with a nonzero factor, so that it is counted?
  bool mod_cutwarned;
  double mod_rmax;             // largest radius of any modifier
  // per-window binning of owned and ghost atoms, bins no smaller than mod_rmax
  std::vector<int> mod_head, mod_next;
  double mod_lo[3], mod_binv[3], mod_bsize;
  int mod_nb[3];
  // per atom type: largest valence cap of an on row it can reach (-1 none),
  // an uncapped on row, an exch attacker type; per slot: window-start count
  std::vector<int> mod_capmax, mod_npm;
  std::vector<char> mod_unlim;
  std::vector<int> mod_mcx;    // the largest attacker cap a type can use
  // the ball of every atom asked for this window, in one flat pool, found
  // through the atom's map slot
  std::vector<BallNb> mod_pool;
  std::vector<int> mod_bstart, mod_blen;
  std::vector<char> mod_ball_ok;
  std::vector<double> mod_ball_need;
  std::vector<int> mod_ball_of;
  // a count: the balls of S's reference beads, and per-slot stamps that take
  // each atom once and mark the members of S
  std::vector<int> mod_ref, mod_stamp, mod_memb, mod_mlist;
  int mod_cur;
  // the last bound count of mod_F, reused while the next call asks for the
  // same set and the same type and radii (valid within one window)
  struct ModMemo {
    bool valid = false;
    int nref = 0, nex = 0, ctype = -1, n = 0, m = 0;
    tagint refs[4] = {0, 0, 0, 0}, ex[4] = {0, 0, 0, 0};
    double cr = -1.0, br = -1.0;
    bool same(const ModMemo &o) const
    {
      if (nref != o.nref || nex != o.nex || ctype != o.ctype || cr != o.cr || br != o.br)
        return false;
      for (int i = 0; i < nref; i++)
        if (refs[i] != o.refs[i]) return false;
      for (int i = 0; i < nex; i++)
        if (ex[i] != o.ex[i]) return false;
      return true;
    }
  };
  ModMemo mod_memo;
  // subcycle: the live bond lists at the start of the subwindow, which the
  // live counts read while mod_snap is set (mod_snapshot)
  bool mod_snap = false;
  int mod_snbpa = 1;
  std::vector<int> mod_snp;
  std::vector<tagint> mod_snt;
  void mod_snapshot();
  void mod_parse(Channel &ch, int &iarg, int narg, char **arg, const char *chname);
  void mod_init_rules();
  void mod_init();
  void mod_setup();
  void mod_begin_window();
  bool mod_ball_complete(int i, double R, double &need) const;
  int mod_ball(tagint t, bool decisive);
  double mod_F(const Channel &ch, int nref, const tagint *refs, int nex, const tagint *ex,
               bool decisive, bool bound, int *nout = nullptr, int *mout = nullptr);
  // F at counts n and m, each factor clamped at zero, a negative one taken
  // as 1 for the bound
  double mod_factor(const Channel &ch, int n, int m, bool bound) const;
  double mod_pair_F(const Channel &ch, tagint ta, tagint tb, bool decisive);
  double mod_exch_F(const Channel &ch, tagint ta, tagint tb, tagint tc, bool decisive);
  double mod_swap2_F(const Channel &ch, const tagint *t4, bool decisive);

  // does an off rule of this bond type carry a Bell factor, and the frozen
  // tension of a candidate read as a given bond type
  std::vector<char> bell_bt;
  double frozen_tension(const Cand &cd, int bt);

  // entropy-production accumulators (reaction contribution only).  Each
  // rank sums the events it counts; the restart record carries the global
  // totals, which the reading run places on rank 0
  double sigma_local;          // sum over events owned by this rank
  bigint nsigma_undef;         // events whose reverse was not available

  // prescribed scalar controls, evaluated once per window at its start time
  int temp_ctrl, press_ctrl;         // CTRL_*
  double press_const;
  RateSourceNS::Expr temp_expr, press_expr;
  RateSourceNS::Table temp_table, press_table;
  double win_temp, win_press, win_time;    // frozen inputs of this window
  double proto_dt;                   // dt seen at the first protocol window
  int proto_nevery;                  // Nevery seen there
  double proto_last_t;               // start of the last interval (-1 = none)
  bool any_new_source;               // is any rule/path not SRC_ARRHENIUS?
  bool any_protocol;                 // is any input a function of time?
  bool rxlog_declared;               // have the M/S lines been written?
  // log of the proposal rate of every (rule, path) slot at this window's
  // frozen inputs.  An SRC_ARRHENIUS slot is left as NOT_CACHED and takes
  // the Arrhenius arithmetic path.
  std::vector<double> src_logk;

  // ---- live counts in rate expressions ----------------------------------
  // fix_bond_kinetic_counts.cpp
  bool any_count = false;            // does any rate expression read a count?
  std::vector<char> slot_counts;     // per slot: its expression reads counts
  std::vector<char> slot_reads_nc;   // ...a candidate count, nc or ncQ
  std::vector<int> slot_rule;        // per slot: the rule it belongs to
  // per slot: the log rate the window bound is built with (g_hat) and the
  // last positive one, which the next window's bound takes
  std::vector<double> slot_ghat, slot_glast;
  std::vector<double> cnt_nb;        // live managed bonds per bond type, global
  std::vector<double> cnt_nc;        // candidates per rule, global
  // the counts the reverse of an event reads in the entropy column, those
  // of the state after the event; set only around that lookup
  mutable const double *rev_nb = nullptr;
  mutable std::vector<double> rev_buf;

  // ---- r in rate expressions and the bond-only acceptance ----------------
  bool any_r = false;                 // does any rate expression read r?
  std::vector<char> slot_reads_r;     // per slot
  // the log rate of a slot that reads r, at the pair's squared separation
  double r_slot_logk(int slot, double rsq, double ci = COS_UNSET, double cj = COS_UNSET) const;
  // cos_i and cos_j in rate expressions: per slot, 1 reads cos_i and 2
  // cos_j; per rule the union over its slots, and whether the rule's
  // expressions are symmetric in the two
  std::vector<char> slot_cos, rule_cos, rule_cos_sym;
  bool any_cos = false;
  mutable bigint cos_weak_n = 0;    // evaluations that read a weak end as 0
  // cos_i and cos_j of rule ch for a pair whose tagmin end has type tlo
  // and cosine clo.  orient: as find_on_row() gives it for an on rule, -1
  // to read it from the types
  void cos_ij(const Channel &ch, int orient, int tlo, int thi, double clo, double chi,
              tagint lo, tagint hi, double &ci, double &cj) const;
  // the same for a pair candidate at the live types
  void cand_cos(const Channel &ch, int orient, const Cand &cd, double &ci, double &cj) const
  {
    cos_ij(ch, orient, atom_type(cd.i), atom_type(cd.j), cd.cos_lo, cd.cos_hi, cd.tagmin,
           cd.tagmax, ci, cj);
  }
  int atom_type(int i) const;
  void r_setup();
  // the bond terms alone of a two-bond exchange, for accept bond
  double swap2_bond_energy(const Swap2Cand &sc);
  // accept full takes the Metropolis dU from every part of the event,
  // accept bond from the bond term of the bonds made and broken alone
  enum { ACCEPT_FULL, ACCEPT_BOND };
  int accept_mode = ACCEPT_FULL;

  // ---- orientation gate ------------------------------------------------
  // fix_bond_kinetic_orient.cpp.
  // A director per atom type, computed once per window at the frozen
  // geometry, and theta(b, T): one angle per bond type and atom type, from
  // the orient keywords of the on rules of b.  Every test of the shell
  // reads it through in_shell()
  enum { DIR_NONE = 0, DIR_BISECTOR, DIR_DIPOLE };
  std::vector<int> dir_kind, dir_bt;    // per atom type
  bool dir_any = false;                 // is any director declared?
  bool orient_any = false;              // does any on rule carry orient?
  std::vector<char> orient_bt;          // per bond type: does an end have an angle?
  std::vector<double> th_deg, th_cos;   // (nbondtypes + 1) x (ntypes + 1)
  // per local atom, owned and ghost: the director (3) and its state, 1
  // usable, 0 weak, -1 none.  Frozen for the window
  std::vector<double> odir;
  // the director and type of each owned atom at the last window, which
  // the residence test of the previous window reads, travelling with it
  double **resd = nullptr;
  void orient_parse_director(int &iarg, int narg, char **arg);
  void orient_parse(Channel &ch, int &iarg, int narg, char **arg, const char *chname);
  void orient_setup();
  void orient_check_newtype();
  void orient_cos_setup();
  void orient_post_run();
  void orient_window();
  // is the per-atom record of the last window's directors kept?
  bool resd_on() const { return res_on && dir_any; }
  // does a candidate need its cosines: for the gate, or for cos_i and cos_j?
  bool cos_need() const { return orient_any || any_cos; }
  // the cosines at the two ends of a pair, at the frozen geometry, ca at ta
  void pair_cos(tagint ta, tagint tb, double &ca, double &cb) const;
  // the cosines at the two ends from a displacement d (a to b) and two
  // directors with their states
  static void ends_cos(const double *na, double sa, const double *nb, double sb,
                       const double *d, double &ca, double &cb);
  bool gate_pass(int b, int ta, int tb, double ca, double cb) const;
  // the one test of the shell: the separation, then, where a rule of bond
  // type b gives an end an angle, that end's cone.  gate false tests the
  // separation alone, as admission and the bound do under newtype
  bool in_shell(const Channel &ch, double rsq, int ta, int tb, double ca, double cb,
                bool gate = true) const
  {
    if (rsq < ch.r1 * ch.r1 || rsq > ch.r2 * ch.r2) return false;
    return !gate || !orient_any || gate_pass(ch.btype, ta, tb, ca, cb);
  }
  // an edge of bond type bt of a swap2 rule of two types: the shell and the
  // cones of that type.  For bt = btype it is in_shell()
  bool in_shell_bt(const Channel &ch, int bt, double rsq, int ta, int tb, double ca,
                   double cb) const
  {
    const double lo = (bt == ch.btype) ? ch.r1 : ch.r1b;
    const double hi = (bt == ch.btype) ? ch.r2 : ch.r2b;
    if (rsq < lo * lo || rsq > hi * hi) return false;
    return !orient_any || gate_pass(bt, ta, tb, ca, cb);
  }

  // mtemp ID: the temperature of the Metropolis acceptance from a compute
  // temp, read once per window at its start.  The rate temperature stays
  // that of temp.  acc_temp() is the temperature every acceptance and its
  // entropy term read
  std::string mtemp_id;
  class Compute *mtemp_c = nullptr;
  double mtemp_value = 0.0;
  void mtemp_setup();
  void mtemp_init();
  void mtemp_window();
  double acc_temp(double t) const { return mtemp_id.empty() ? t : mtemp_value; }
  // ---- per-site proposals ----------------------------------------------
  // fix_bond_kinetic_persite.cpp.
  // A site attempts at its rule's rate k_s and picks one of its live
  // candidates C_s with weight w(c | C_s), so candidate c fires at
  // h_c = sum over the sites s holding it of k_s w(c | C_s) F_c
  bool site_any = false;               // does any rule carry site?
  bool site_pairs = false;             // ...an on or off rule
  bool site_exch = false, site_swap2 = false;
  void site_parse(Channel &ch, int &iarg, int narg, char **arg, const char *chname);
  void site_setup();                   // refusals that need the whole command
  // the farthest a member of a per-site rule's set can lie from its site,
  // over the per-site rules (0 without one)
  double site_reach() const;
  // the live state a membership is read in: the lists at the start of the
  // subwindow (subcycle) or the live ones (ssa), with one pair edited
  struct SiteView {
    bool snap = false;
    int edit = 0;                      // +1 the pair is bonded as bt_edit, -1 unbonded
    int bt_edit = 0;
    int sa = -1, sb = -1;              // slots of the edited pair
    tagint ea = 0, eb = 0;             // its tags
    int ta = 0, tb = 0;                // types of sa and sb after the edit (newtype)
  };
  std::vector<int> site_snp, site_snb;
  std::vector<tagint> site_snt;
  int site_bpa = 1;
  void site_snapshot();
  int sv_np(const SiteView &v, int s) const;
  int sv_bond(const SiteView &v, int s, tagint ptag) const;
  int sv_type(const SiteView &v, int s) const;
  struct PairRes {
    int row = -1, channel = -1, bt = 0, orient = 0;
  };
  void site_resolve(const Cand &cd, const SiteView &v, PairRes &r) const;
  bool site_end(const Channel &ch, int orient, int end) const;
  // one member of a site's candidate set
  struct SiteMem {
    int slot, rule, cand, pos;
    double sep;
    tagint key[6];
    // choose uniform self: the tag of the member's departing atom when it
    // could be drawn back as a null outcome, 0 otherwise
    tagint nulltag = 0;
  };
  void site_weights(std::vector<SiteMem> &mem, std::vector<double> &w) const;
  // per pair candidate (two positions, the ends i and j), exch candidate
  // (one) and swap2 candidate (four, s1 to s4): the weight its site at that
  // position gives it, 0 where that atom is not a site of its rule
  std::vector<double> site_wp, site_wx, site_ws;
  std::vector<PairRes> site_pres;
  std::vector<double> site_pf;         // F of every pair candidate (1 without a modifier)
  void site_pair_prepass(const std::vector<Cand> &pc, const SiteView &v);
  void site_exch_prepass(std::vector<double> &fx);
  void site_swap2_prepass(std::vector<double> &fs);
  // log of sum over sites of k_s(T_s) w_s for a weight vector, -inf when 0
  double site_logk(const Channel &ch, int rule, int n, const int *slots, const double *w) const;
  double site_klin(const Channel &ch, int rule, int n, const int *slots, const double *w) const;
  // subcycle: the pair candidates of each atom, per window, for the entropy
  std::vector<int> site_cstart, site_clist;
  void site_index();
  double site_pair_logh(int rule, const Cand &tgt, const SiteView &v);
  // bound: per (slot, rule), the largest k_R(T_s) F a site's own attempts reach
  std::vector<double> site_bnd;

  // which candidate counts some expression needs: those it reads and those
  // of every counting rule, which is evaluated only while it has one
  bool cnt_need_pair = false, cnt_need_exch = false, cnt_need_swap2 = false;
  // pair candidates a row applies to whose rates are all zero.  The ssa
  // solver keeps them in its support and the residence diagnostic lists
  // them, while the subcycle solver drops them (kmax <= 0).  With a count
  // they are kept here, read by the count alone, never by pass 1 or the bound
  std::vector<Cand> cands_zero;
  std::unordered_set<PairKey, PairKeyHash> zero_keys;
  // the window bound with every rate that reads no count set to zero, so
  // that a subwindow is cut to maxkall + (rho - 1) maxk_cnt.  bound_mask
  // makes slot_rate() return 0 for those rates while it is computed
  bool bound_mask = false;
  // both bounds in one pass: the count part accumulates here
  bool bound_two = false;
  std::vector<double> ratesum_c;
  double maxk_cnt = 0.0;
  void rev_counts_set(int channel, int bt_from, int bt_to) const;
  // the vector's bond counts per type, managed or not, from the bond arrays
  std::vector<double> vec_nb;
  void count_bond_types();
  void counts_setup();
  void count_live(const std::vector<Cand> &support);
  double count_slots_eval();
  double count_slot_logk(int slot, const double *nb, const double *nc, std::string &err) const;

  int mode, tempmode;
  int solver;               // SOLVER_SUBCYCLE (default) or SOLVER_SSA

  // mode equilibrium: the free-energy offset per managed bond and the
  // symmetric attempt scale.  Both are required by that mode and refused
  // by every other one.
  double eq_g0, eq_nu;
  bool eq_g0_set, eq_nu_set;
  std::vector<double> eq_g;       // offset per managed bond type
  std::vector<int> eq_gset;
  std::vector<std::pair<int, double>> gb_args;    // gb keywords as parsed
  // gcount T d_1 ... d_m: the k-th managed bond of an atom of type T adds
  // d_k to Phi.  eq_dk[T] is empty for a type without it
  std::vector<std::pair<int, std::vector<double>>> gcount_args;
  std::vector<std::vector<double>> eq_dk;
  bool eq_dk_any = false;
  // the count part of Phi a move changes: atom type t going from n to n + 1
  // managed bonds adds eq_dstep(t, n), and back removes it
  double eq_dstep(int t, int n) const
  {
    if (!eq_dk_any || t >= (int) eq_dk.size() || n < 0 || n >= (int) eq_dk[t].size())
      return 0.0;
    return eq_dk[t][n];
  }
  bool eq_extended;              // conv/exch/swap2 present, or two managed types
  int eq_itype, eq_jtype;         // the one reactive atom-type pair
  // mode equilibrium with newtype: types a function of the graph.
  // A reactive site has its free type (eq_itype or eq_jtype) and, bonded by
  // a managed bond of type b, the bound type eq_bnd_i[b] or eq_bnd_j[b];
  // eq_freeof maps every free or bound type to its site's free type, 0
  // elsewhere
  bool eq_tc = false;
  std::vector<int> eq_bnd_i, eq_bnd_j, eq_freeof;
  int eq_free(int t) const { return (eq_tc && eq_freeof[t] > 0) ? eq_freeof[t] : t; }
  void eq_type_table(int onrow, int offrow, int ftype);
  void eq_cutoff_warning();
  bool eq_rc_warned = false;    // the cutoff-step warning has been written
  bool any_conv_chan, any_swap2_chan;
  char *eqdumpname;         // optional per-state event rate export
  FILE *eqdumpfp;
  bigint eqdump_block;
  double t_target, ema_tau;
  double ratecap;           // ceiling on max_i K_i * D_sub (subcycle trigger)
  bigint maxevents;         // SSA guard: abort above this many events/window
  int rngseed;
  char *elogname;
  FILE *elogfp;
  char *rxlogname;          // opt-in versioned per-event diagnostic log
  FILE *rxlogfp;
  char *statevar_name;      // custom integer per-atom vector (i_name)
  int state_index;          // its index in atom->ivector (-1 = none)
  char *chunk_id;           // compute chunk/atom ID for temp chunk
  class ComputeChunkAtom *cchunk;
  double *pertemp;          // per-atom rate temperature (ema/chunk modes)
  std::vector<double> chunktemp;    // scratch: per-chunk temperatures

  double kB;
  int nmanaged_btypes;
  std::vector<int> managed_btype;    // flags per bond type

  // per-window scratch (nall-sized)
  int nmax_atoms;
  // the width the partner and live lists were allocated with; every
  // overflow guard compares against it, never against the live
  // bond_per_atom
  int bpa_alloc = 0;
  // the per-atom sizes of forward and reverse comm, from the current
  // bond_per_atom and maxspecial: in the constructor and again in init()
  void comm_sizes();
  int *npartner;          // managed-bond partners per atom (window start)
  tagint **partner_tag;
  int **partner_btype;
  int *live_np;           // live in-window copies, owner-authoritative,
  tagint **live_tag;      //   forward-communicated between subcycles
  int **live_bt;
  double *ratesum;        // K_i accumulation
  double *wtau;           // per-atom winning tentative time
  tagint **wid;           // per-atom winning event identity: 4 tags + rule
  double *changedflag;    // atom participated in an event this window

  std::vector<Cand> cands;
  std::vector<ExchCand> xcands;
  std::vector<Swap2Cand> scands;
  std::vector<std::vector<ProxNb>> prox;
  std::vector<Event> events;
  std::unordered_map<PairKey, int, PairKeyHash> bonded_now;    // window-start registry
  std::unordered_map<PairKey, int, PairKeyHash> cand_of_pair;  // pair -> candidate index

  int n_executed_window;    // events executed on this rank's view this window
  int occasional_list;      // 1 = occasional half list (build_one per window)

  // scratch for rebuild_special_one, sized there from the current
  // atom->maxspecial: create_bonds and other commands raise maxspecial
  // after the fix exists, and a size fixed in the constructor would be
  // overrun
  std::vector<tagint> copybuf;
  int commflag;

  // one eligible SSA event, rebuilt from the live topology after every
  // executed event.  h = k * a is the accepted rate; logh is its log,
  // carried so that a Bell factor and an acceptance factor cannot form
  // infinity times zero on the way.
  struct SsaEvent {
    int channel;              // CHAN_*
    int rule, path;           // channel table index; child index (-1 = none)
    int cidx;                 // cands / xcands / scands index by channel
    int bt;                   // resolved bond type (source type for conv)
    tagint t1, t2, t3, t4;    // participants, canonical order (unused = 0)
    int bt2;                  // destination bond type (conv), else 0
    double h, logh;           // accepted rate and its log
    double logk;              // log of the input (proposal) rate
    double du, tension;
    // mode equilibrium only: the construction supplies the reverse rate
    // of this very move, so the entropy production of the jump is exact.
    // Under the other modes the exact solver leaves it undefined and the
    // subcycle solver is where the general lookup lives.
    double sigma = 0.0;
    int sigma_ok = 0;
    double fmod = 1.0;    // the modifier multiplier F inside logk (1 without one)
  };

  std::vector<SsaEvent> ssa_events;
  std::vector<Cand> ssa_pairs;      // frozen geometric support: cands + prox
  std::vector<double> ssa_expo;     // per-pathway accepted-rate exposure
  std::vector<double> ssa_kexpo;    // per-pathway input-rate exposure
  std::vector<double> ssa_klogmax;  // largest log input rate (when kexpo overflows)
  std::vector<double> ssa_cexpo;    // per-pathway eligible candidate-time
  std::vector<bigint> path_count;   // per-pathway accepted event count
  std::vector<double> gathbuf, gathall;    // MPI gather scratch
  std::vector<int> gathcnt, gathdsp;
  int npathslot;            // number of (rule, path) statistic slots
  bigint ssa_nevents_total;
  double ssa_time_local;    // reaction-block time reached (diagnostic)

  // counters / outputs
  bigint non_total, noff_total, nexch_total, nreject_total, nsub_total;
  bigint nconv_total, nswap2_total;
  int nsub_last;
  double du_local;        // audit contribution of events counted by this rank
  tagint lastcheck;

  // residence diagnostic: per rule, the list of its candidates at the
  // window-start geometry and topology, each identified by its tuple of
  // tags, and how long a tuple stays inside the rule's geometric reach.
  // It reads the window and never writes anything the solvers read, so the
  // dynamics and the random numbers are untouched.  Lives as long as the
  // fix, like the event counters, and is not carried through a restart.
  bool res_on;                 // keyword residence: yes (default) or no
  // a tuple of the previous window's list, kept on its smallest-tag atom so
  // that it migrates with that atom and is judged by the rank that owns it
  struct ResRec {
    int rule;
    std::array<tagint, 4> t;
  };
  std::vector<std::vector<ResRec>> resl;    // per atom: the tuples it counted last window
  double **resx;               // per atom: position at the last window, and that window's step
  bool res_base;               // has a previous window been recorded?
  bigint res_last_step;        // the step of that window
  int res_run_windows;         // windows in the current run command
  bigint res_total_windows;    // windows since the fix was defined
  bool res_warned;             // the convergence warning has been given
  double res_window;           // D of the most recent window
  std::vector<char> res_geo;   // does the rule have a geometric condition?
  std::vector<bigint> res_now, res_new, res_lost;    // global, most recent window
  std::vector<bigint> res_exits;                     // global geometric exits so far
  std::vector<double> res_expo;                      // global sum of N_now * D
  std::vector<double> res_mean;                      // the running mean residence
  std::vector<std::vector<std::array<tagint, 4>>> res_cur;    // this window's lists
  // read off enumerate_candidates() as it goes, so the diagnostic does not
  // walk the neighbor list or the bonds a second time: the unbonded pairs
  // an on row admits and the managed bonds, each with the smaller tag owned
  // here (i is its canonical slot, j that of the larger tag)
  struct ResPair {
    int i, j, bt;
    double rsq;
    double cos_lo = COS_NODIR, cos_hi = COS_NODIR;    // as in Cand
  };
  std::vector<ResPair> res_pairs, res_bonds;
  bool res_capture;            // the exch and swap2 lists are still to be read
  void residence_begin();
  void residence_capture();
  void residence_end(double window);
  bool res_inside(int rule, const std::array<tagint, 4> &t, bool previous) const;
  void res_minimage(double *d) const;

  class NeighList *list;

  void grow_arrays(int) override;
  void copy_arrays(int, int, int) override;
  void set_arrays(int) override;
  int pack_exchange(int, double *) override;
  int unpack_exchange(int, double *) override;

  void build_partner_lists();
  void enumerate_candidates();
  void check_ghosts();
  void update_pertemp(double window);
  double cand_temp(int i, int j, int k = -1, int l = -1) const;
  // temp chunk: an atom outside every chunk has no rate temperature
  bool has_temp(int i) const { return tempmode != TEMP_CHUNK || pertemp[i] >= 0.0; }
  void need_temp(int i, int j, int k = -1, int l = -1) const;
  int atom_state(int idx) const;
  int find_on_row(int ti, int tj, int ci, int cj, int si, int sj, int &orient) const;
  int find_off_row(int btype, int ti, int tj, int ci, int cj, int si, int sj) const;

  // log of the rate of the reverse of an executed event, evaluated with
  // the same controls at the same frozen geometry.  ci and cj are the
  // managed coordination numbers BEFORE the event; the lookup adjusts
  // them.  false when the reverse is not declared or not enabled.
  // ti, tj are the atom types before the event and ti2, tj2 after it (the
  // same unless a rule carries newtype): the reverse must match the types
  // after and map them back to the types before
  bool reverse_logk(int channel, int bt_from, int bt_to, int fwd_rule, int ti,
                    int tj, int tk, int ci, int cj, int si, int sj, double rsq,
                    double tension, double T, double &logk_rev, int ti2, int tj2,
                    int *rev_rule = nullptr, double cos_lo = COS_NODIR,
                    double cos_hi = COS_NODIR, tagint tag_lo = 0, tagint tag_hi = 0) const;
  void accumulate_sigma(const Event &ev);
  // log of the total rate of one rule at the frozen inputs: its own rate,
  // or the sum over its named pathways.  That is the rate of the graph
  // transition the rule performs, which is what the entropy production
  // compares, whichever pathway the draw selected
  double rule_total_logk(const Channel &ch, int rule, double T, double tension,
                         double rsq = -1.0, double ci = COS_UNSET,
                         double cj = COS_UNSET) const;
  // log of the total exchange rate of one triple (keeper, departing,
  // attacker): the sum over every exch rule whose bond type, attacker type,
  // keeper type and cutoff admit it.  tkeep is the atom type of the end
  // that keeps the bond, which a rule carrying the keeper keyword restricts.
  // rsq_bond is the keeper-departing separation (the bond that breaks),
  // rsq_att the keeper-attacker one (the bond made).
  // false when no rule admits the triple
  // from and to (newtype): the types of (keeper, departing, attacker) before
  // and after this move; a rule counts only if its map takes the one to the
  // other.  nullptr when no rule carries newtype
  // xt: the tags of (keeper, departing, attacker), so that each rule's
  // catalyst and coop multiplier enters its term; the forward and the
  // reverse share the keeper and the participants, so they share S
  // deg_att: the managed bonds of the attacker of this direction, before
  // the event for the forward and after it for the reverse; a rule counts
  // only below its attacker cap.  -1: not tested
  // ctx_rm, ctx_mk: the unit context of the bond this direction removes and
  // of the bond it makes, for the class of a rule
  bool exch_total_logk(int btype, int tkeep, int tatt, double rsq_bond, double rsq_att,
                       double T, double &logk, const int *from = nullptr,
                       const int *to = nullptr, const tagint *xt = nullptr,
                       bool reverse = false, int deg_att = -1, int ctx_rm = 0,
                       int ctx_mk = 0);
  // ---- the bonded attacker ----------------------------------------------
  // fix_bond_kinetic_attacker.cpp
  bool exch_att_ok(const Channel &ch, int c, tagint ta) const;
  int exch_mcmax(int t) const;
  void exch_cap_setup();
  std::string eq_cap_relax(int onrow, int nmt) const;
  void eq_cap_check(int onrow) const;
  void run_subcycles(int nsub, double dsub, double maxkall);
  void run_ssa(double window);
  void ssa_build_support();
  void write_eqdump();
  void ssa_enumerate();
  int pathslot(int rule, int path) const;
  void parse_source(RateSourceNS::Source &src, int &iarg, int narg, char **arg,
                    const char *what);
  void evaluate_window_sources(double tstart);
  double control_value(int ctrl, double konst, const RateSourceNS::Expr &e,
                       const RateSourceNS::Table &tb, double t, const char *what);
  // proposal rate of one (rule, path) at the frozen window inputs; returns
  // the LINEAR rate, and sets `logk` to its logarithm
  // rsq: the squared separation of the candidate pair, which a source
  // reading r needs; -1 where no pair is at hand
  // ci, cj: cos_i and cos_j of the pair, which a source reading them needs;
  // COS_UNSET where no pair is at hand
  double slot_rate(const Channel &ch, int rule, int path, double T, double tension,
                   double *logk, double rsq = -1.0, double ci = COS_UNSET,
                   double cj = COS_UNSET) const;
  // does this rule take its rate from a supplied source?
  bool rule_is_supplied(int rule) const;
  static const char *overflow_advice(bool supplied);
  // log of that same proposal rate, for the SSA solver's log-space path
  double ssa_logk(const Channel &ch, int rule, int path, double T,
                  double tension, double rsq = -1.0, double ci = COS_UNSET,
                  double cj = COS_UNSET) const;
  double rule_total(const Channel &ch, double T, double tension, double sel,
                    int *which, double rsq = -1.0, double ci = COS_UNSET,
                    double cj = COS_UNSET) const;
  void build_exch_candidates();
  void build_swap2_candidates();
  void execute_conv(const Cand &, int bt_from, int bt_to, Event &);
  void execute_swap2(const Swap2Cand &, Event &);
  // cross-type swap2, fix_bond_kinetic_crosstype.cpp
  int swap2_other(int rule, int b) const;
  bool swap2_edge_ok(const Channel &ch, int ta, int tb, int b) const;
  bool swap2_reach_ok(const Channel &ch, int ta, int tb, int b) const;
  int swap2_factor(const Channel &ch) const;
  void swap2_cross_check();
  bool any_cross = false;
  double swap2_energy(const Swap2Cand &);
  void check_initial_graph();
  void eq_count_check();      // gcount: no atom above its on cap
  void remove_bond_record(int a, tagint btag);
  void add_bond_record(int a, tagint btag, int bt);
  void execute_on(const Cand &, int btype, Event &);
  void execute_off(const Cand &, Event &);
  void execute_exch(const ExchCand &, Event &);
  double pair_du(int i, int j, int itype, int jtype, double rsq, int forming);
  double bond_energy(int btype, int i, int j, double rsq, double &tension);
  void add_bond(int i, int j, int btype);
  void remove_bond(int i, int j, int btype);
  void special_insert(int m, tagint tagother);
  void special_remove(int m, tagint tagother);
  void update_topology_special();
  void rebuild_special_one(int m);
  int dedup(int, int, tagint *);
  void write_elog();
  void write_rxlog();
  void write_restart(FILE *) override;
  void restart(char *) override;
  // definition and table-content hashes, for the restart check
  // ends: digest the token of the end-types restart field where the
  // definition has one; false gives the digest of a record written without
  // the field
  void source_identity(uint64_t &defh, uint64_t &conh, bool ends = true) const;
  // one-time declaration of semantics and rate-source identity
  void write_rxlog_sources();

  static PairKey pairkey(tagint a, tagint b)
  {
    return PairKey{a < b ? a : b, a < b ? b : a};
  }
};

}    // namespace LAMMPS_NS

#endif
#endif
