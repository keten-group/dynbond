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
   fix bond/kinetic: angle, dihedral and improper terms that rest on
   managed bonds.

   A term that contains a managed bond is a function of the bond graph.  A
   path of bonds carries a term of a kind if and only if it contains at
   least one managed bond and every managed bond in it is declared for that
   kind.  Unmanaged bonds carry every kind, and a term with no managed bond
   is never touched.  Each managed bond type declares its own type, and the
   type of a term is a function of the set of managed bond types in its
   path, never of which bond is older: the type they all declare, or, when
   they differ, the type termmix gives that set.

     angle     X-A-B, two bonds
     dihedral  W-X-A-B, three bonds, four distinct atoms
     improper  a centre with any three of its bonded neighbours (atom 1 is
               the centre, as in fix bond/create and bond/break)

   Setup checks this on the initial topology.  Every event keeps it: the
   terms an event adds and removes are derived from the live graph, which
   every rank holds, so no term list is communicated, and the energy of
   those terms enters the event dU.  The stored term arrays follow at the
   end of the window, from the difference between the window-start and the
   final graph, in the way fix bond/create and bond/break update theirs.
------------------------------------------------------------------------- */

#include "fix_bond_kinetic.h"

#include "angle.h"
#include "angle_hybrid.h"
#include "atom.h"
#include "atom_vec.h"
#include "comm.h"
#include "dihedral.h"
#include "domain.h"
#include "error.h"
#include "force.h"
#include "improper.h"
#include "label_map.h"
#include "memory.h"
#include "neighbor.h"
#include "update.h"

#include "term_energy.h"

#include <algorithm>
#include <cstdint>
#include <cstring>

using namespace LAMMPS_NS;

static constexpr double TBIG = 1.0e300;
static const char *kindname[3] = {"angle", "dihedral", "improper"};
static const char *rulename[5] = {"on", "off", "exch", "conv", "swap2"};

// bond types as "1 2 3", for messages
static std::string join_ints(const std::vector<int> &v)
{
  std::string out;
  for (size_t q = 0; q < v.size(); q++) out += (q ? " " : "") + std::to_string(v[q]);
  return out;
}

static inline int karity(int k)
{
  return (k == 0) ? 3 : 4;
}

/* ----------------------------------------------------------------------
   canonical forms
------------------------------------------------------------------------- */

namespace {
using TK = tagint;

void canon_angle(TK x, TK c, TK y, TK *o)
{
  if (x < y) {
    o[0] = x;
    o[2] = y;
  } else {
    o[0] = y;
    o[2] = x;
  }
  o[1] = c;
  o[3] = 0;
}

void canon_dihedral(TK a, TK b, TK c, TK d, TK *o)
{
  if (a < d) {
    o[0] = a;
    o[1] = b;
    o[2] = c;
    o[3] = d;
  } else {
    o[0] = d;
    o[1] = c;
    o[2] = b;
    o[3] = a;
  }
}

void canon_improper(TK c, TK p, TK q, TK r, TK *o)
{
  TK s[3] = {p, q, r};
  std::sort(s, s + 3);
  o[0] = c;
  o[1] = s[0];
  o[2] = s[1];
  o[3] = s[2];
}

uint64_t mix64(uint64_t h, uint64_t v)
{
  v *= 0x9E3779B97F4A7C15ull;
  v ^= v >> 31;
  h ^= v + 0x632BE59BD9B4E019ull + (h << 7) + (h >> 3);
  h *= 0xBF58476D1CE4E5B9ull;
  return h ^ (h >> 29);
}
}    // namespace

/* ----------------------------------------------------------------------
   parse angle|dihedral|improper T|none on one rule
------------------------------------------------------------------------- */

void FixBondKinetic::term_parse(Channel &ch, int &iarg, int narg, char **arg,
                                const char *chname)
{
  int k = -1;
  if (strcmp(arg[iarg], "angle") == 0) k = TK_ANGLE;
  else if (strcmp(arg[iarg], "dihedral") == 0) k = TK_DIHEDRAL;
  else k = TK_IMPROPER;
  if (iarg + 2 > narg)
    utils::missing_cmd_args(FLERR, fmt::format("fix bond/kinetic {}", kindname[k]), error);
  if (ch.ctype == CHAN_CONV)
    error->all(FLERR, iarg,
               "Fix bond/kinetic conv takes no {} keyword: a conversion keeps its atoms, and "
               "the terms through the bond take the declarations of its two bond types, "
               "which the rules acting on those types give",
               kindname[k]);
  if (ch.tdecl[k] != -1)
    error->all(FLERR, iarg, "Fix bond/kinetic {} block gives {} twice", chname, kindname[k]);
  const int kt = (k == TK_ANGLE) ? Atom::ANGLE : (k == TK_DIHEDRAL) ? Atom::DIHEDRAL
                                                                   : Atom::IMPROPER;
  auto value = [&](int at) {
    if (strcmp(arg[at], "none") == 0) return 0;
    // bytype: the type comes from the termtype table
    if (strcmp(arg[at], "bytype") == 0) return (int) TT_BYTYPE;
    const int t = utils::expand_type_int(FLERR, arg[at], kt, lmp);
    if (t < 1)
      error->all(FLERR, at, "Fix bond/kinetic {} takes a {} type or none, not {}", kindname[k],
                 kindname[k], arg[at]);
    return t;
  };
  ch.tdecl[k] = value(iarg + 1);
  iarg += 2;
  // a swap2 rule between two bond types declares each type: a second
  // value, for btype2.  Whether the rule is one is checked once it is
  // parsed
  if (ch.ctype == CHAN_SWAP2 && iarg < narg &&
      (strcmp(arg[iarg], "none") == 0 || strcmp(arg[iarg], "bytype") == 0 ||
       utils::is_integer(arg[iarg]) ||
       (atom->labelmapflag && atom->lmap->find_type(arg[iarg], kt) > 0))) {
    ch.tdecl2[k] = value(iarg);
    iarg++;
  }
}

/* ----------------------------------------------------------------------
   init(): the declaration, its consistency, and what each kind needs
------------------------------------------------------------------------- */

void FixBondKinetic::term_init()
{
  term_style[TK_ANGLE] = (force->angle != nullptr);
  term_style[TK_DIHEDRAL] = (force->dihedral != nullptr);
  term_style[TK_IMPROPER] = (force->improper != nullptr);
  const int nbt = atom->nbondtypes;
  const int ntypes_k[3] = {atom->nangletypes, atom->ndihedraltypes, atom->nimpropertypes};
  const int allow_k[3] = {atom->avec->angles_allow, atom->avec->dihedrals_allow,
                          atom->avec->impropers_allow};
  const char *style_k[3] = {force->angle_style, force->dihedral_style, force->improper_style};

  for (int k = 0; k < 3; k++) {
    term_type[k] = 0;
    term_carry[k].assign(nbt + 1, 1);
    std::vector<int> dec(nbt + 1, -1), who(nbt + 1, -1);

    for (int q = 0; q < (int) channels.size(); q++) {
      const Channel &ch = channels[q];
      if (ch.ctype == CHAN_CONV) continue;
      // a cross-type swap2 declares both its types
      const int nside = (ch.ctype == CHAN_SWAP2 && ch.cross()) ? 2 : 1;
      for (int side = 0; side < nside; side++) {
        const int d = side ? ch.tdecl2[k] : ch.tdecl[k];
        const int cbt = side ? ch.btype2 : ch.btype;
        // every rule that makes, breaks or moves a bond says what happens to
        // the terms on it
        if (term_style[k] && d < 0)
          error->all(FLERR, Error::NOLASTLINE,
                     "Fix bond/kinetic: this model defines {0} terms, and {1} rule {2} (btype "
                     "{3}) does not say what happens to them at an event.  Add {0} T, the {0} "
                     "type that every {0} through a bond of type {3} carries, or {0} none if no "
                     "{0} rests on a bond of type {3}",
                     kindname[k], rulename[ch.ctype], q, cbt);
        if (d > 0) {
          if (!term_style[k])
            error->all(FLERR, Error::NOLASTLINE,
                       "Fix bond/kinetic {} rule {} declares {} {}, but the model defines no "
                       "{}_style",
                       rulename[ch.ctype], q, kindname[k], d, kindname[k]);
          if (!allow_k[k])
            error->all(FLERR, Error::NOLASTLINE,
                       "Fix bond/kinetic {} rule {} declares {} {}, but the atom style holds no "
                       "{}s",
                       rulename[ch.ctype], q, kindname[k], d, kindname[k]);
          if (d > ntypes_k[k] && d != TT_BYTYPE)
            error->all(FLERR, Error::NOLASTLINE,
                       "Fix bond/kinetic {} rule {} declares {} type {}, but there are only {} "
                       "{} types",
                       rulename[ch.ctype], q, kindname[k], d, ntypes_k[k], kindname[k]);
          // each bond type has its own type, and a term through differently
          // declared types takes termmix
          if (term_type[k] == 0) term_type[k] = d;
        }
        if (d < 0) continue;
        // every rule naming one bond type says the same thing about it
        if (dec[cbt] >= 0 && dec[cbt] != d)
          error->all(FLERR, Error::NOLASTLINE,
                     "Fix bond/kinetic {} rule {} and {} rule {} both act on bond type {} but "
                     "declare {} {} and {} {}.  A declaration states what a bond of that type "
                     "carries, so every rule of the type must give the same one",
                     rulename[channels[who[cbt]].ctype], who[cbt], rulename[ch.ctype],
                     q, cbt, kindname[k],
                     dec[cbt] == TT_BYTYPE ? std::string("bytype")
                         : dec[cbt]             ? std::to_string(dec[cbt])
                                                : std::string("none"),
                     kindname[k],
                     d == TT_BYTYPE ? std::string("bytype")
                         : d        ? std::to_string(d)
                                    : std::string("none"));
        dec[cbt] = d;
        who[cbt] = q;
      }
    }

    // a type only conv reaches inherits the declaration of the type it
    // converts from.  Two types declared differently may be converted into
    // each other: the terms through the bond then take the new type's
    // declaration, which the event books
    bool changed = true;
    while (changed) {
      changed = false;
      for (int q = 0; q < (int) channels.size(); q++) {
        const Channel &ch = channels[q];
        if (ch.ctype != CHAN_CONV) continue;
        const int a = ch.btype, b = ch.bt_to;
        if (dec[a] >= 0 && dec[b] < 0) {
          dec[b] = dec[a];
          changed = true;
        } else if (dec[b] >= 0 && dec[a] < 0) {
          dec[a] = dec[b];
          changed = true;
        }
      }
    }
    term_dec[k].assign(nbt + 1, 0);
    for (int b = 1; b <= nbt; b++)
      if (managed_btype[b]) {
        term_carry[k][b] = (dec[b] > 0) ? 1 : 0;
        term_dec[k][b] = (dec[b] > 0) ? dec[b] : 0;
      }
    term_kind_on[k] = term_style[k] && term_type[k] > 0;
  }

  // termmix: each entry names a set of managed bond types that declare
  // different types of its kind, and the type a term through them takes
  for (int k = 0; k < 3; k++) term_mix[k].clear();
  for (const auto &e : termmix_args) {
    const int k = e[0], T = e[1];
    std::vector<int> set;
    for (int q = 2; q < 5; q++)
      if (e[q] > 0) set.push_back(e[q]);
    std::sort(set.begin(), set.end());
    const std::string names = join_ints(set);
    if (std::adjacent_find(set.begin(), set.end()) != set.end())
      error->all(FLERR, Error::NOLASTLINE, "Fix bond/kinetic termmix {} {} names a bond type twice",
                 kindname[k], names);
    if (!term_style[k])
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic termmix {} is given, but the model defines no {}_style",
                 kindname[k], kindname[k]);
    if (T < 1 || T > ntypes_k[k])
      error->all(FLERR, Error::NOLASTLINE, "Fix bond/kinetic termmix {} type {} is out of range",
                 kindname[k], T);
    if (k == TK_ANGLE && set.size() != 2)
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic termmix angle takes two bond types, an angle has two bonds");
    bool same = true;
    for (int b : set) {
      if (b >= 1 && b <= nbt && term_dec[k][b] == TT_BYTYPE)
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic termmix {} {}: bond type {} declares {} bytype, so the "
                   "termtype table gives the type of every term through it",
                   kindname[k], names, b, kindname[k]);
      if (b < 1 || b > nbt || !managed_btype[b] || term_dec[k][b] <= 0)
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic termmix {} {}: bond type {} is not a managed bond type "
                   "that declares a {} type",
                   kindname[k], names, b, kindname[k]);
      if (term_dec[k][b] != term_dec[k][set[0]]) same = false;
    }
    if (same)
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic termmix {} {}: these bond types all declare {} {}, so a "
                 "term through them already has that type",
                 kindname[k], names, kindname[k], term_dec[k][set[0]]);
    if (term_mix[k].count(set))
      error->all(FLERR, Error::NOLASTLINE, "Fix bond/kinetic termmix {} {} is given twice",
                 kindname[k], names);
    term_mix[k][set] = T;
  }
  // a conv touching a bond type that a termmix entry names retypes the
  // terms through it, which the event books

  term_on = term_kind_on[0] || term_kind_on[1] || term_kind_on[2];
  term_check_on = term_style[0] || term_style[1] || term_style[2];
  // the same machinery carries the energy of the pairs whose special class
  // an event changes and the unit terms
  const bool kinds_on = term_on;
  term_on = term_on || sp_on || uterm_on;
  if (!term_on) return;

  // mode equilibrium accepts declared terms: their energy enters dPhi of
  // every candidate, since the terms are a function of the graph, and an
  // event and its reverse book them with opposite signs key by key

  if (kinds_on && (force->special_angle || force->special_dihedral))
    error->all(FLERR, Error::NOLASTLINE,
               "Fix bond/kinetic with a declared angle, dihedral or improper type cannot use "
               "special_bonds angle yes or dihedral yes: the fix rebuilds the 1-3 and 1-4 "
               "lists from the bonds alone, as fix bond/create does");

  // the energy of one term.  Angles through single(); dihedrals and
  // impropers through the style's own compute() on a one-entry list, which
  // excludes styles that keep their own lists or book part of their energy
  // elsewhere, and styles that are not symmetric under reversing a term
  for (int k = 0; k < 3; k++) {
    if (!term_kind_on[k] && !uterm_kind[k]) continue;
    const char *s = style_k[k];
    auto suffix = [&](const char *sfx) {
      const size_t n = strlen(s), m = strlen(sfx);
      return n > m && strcmp(s + n - m, sfx) == 0;
    };
    const bool accel = suffix("/omp") || suffix("/opt") || suffix("/intel") || suffix("/kk") ||
        suffix("/kk/host") || suffix("/kk/device") || suffix("/gpu") || strstr(s, "/kk");
    std::string why;
    if (accel) why = "accelerated styles keep their own term lists";
    else if (utils::strmatch(s, "^hybrid") && k == TK_ANGLE) {
      // an angle has single(), which hybrid passes to the sub-style of the
      // type, so hybrid is accepted when every sub-style would be
      auto *h = dynamic_cast<AngleHybrid *>(force->angle);
      if (!h) why = "this hybrid style is not AngleHybrid";
      else
        for (int q = 0; q < h->nstyles && why.empty(); q++) {
          const char *ss = h->keywords[q];
          const std::string sub(ss);
          auto ends = [&](const char *sfx) {
            return sub.size() > strlen(sfx) && sub.compare(sub.size() - strlen(sfx),
                                                          strlen(sfx), sfx) == 0;
          };
          if (ends("/omp") || ends("/opt") || ends("/intel") || ends("/gpu") ||
              sub.find("/kk") != std::string::npos)
            why = "its sub-style " + sub + " is accelerated and keeps its own term list";
          else if (utils::strmatch(ss, "^class2"))
            why = "its sub-style class2 is not symmetric under reversing a term";
        }
    } else if (utils::strmatch(s, "^hybrid"))
      why = "the sub-styles of hybrid cannot be inspected from here ("
            "angle_style hybrid is accepted, dihedral and improper hybrid are not)";
    else if (utils::strmatch(s, "^class2"))
      why = "class2 is not symmetric under reversing a term, and fix bond/create and "
            "bond/break refuse it too";
    else if (k == TK_DIHEDRAL && utils::strmatch(s, "^charmm"))
      why = "charmm and charmmfsw book their 1-4 pairs into the pair energy, which the "
            "energy of one term would miss";
    else if (k == TK_IMPROPER && utils::strmatch(s, "^ring"))
      why = "ring has no central atom, and fix bond/create and bond/break refuse it too";
    if (!why.empty())
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic cannot add and remove {} terms of style {}: {}.  Declare "
                 "{} none, or use another style",
                 kindname[k], s, why, kindname[k]);
  }

  // gate mode: the matched-potential argument covers the bond and the pair
  // term only.  A declared term changes the energy at an event that gate
  // accepts with probability 1, so its energy is booked in dU and the
  // audit but not weighed.  Warned once
  if (mode == MODE_GATE && !gate_term_warned) {
    for (int q = 0; q < (int) channels.size() && !gate_term_warned; q++)
      for (int k = 0; k < 3; k++) {
        if (!term_style[k] || (channels[q].tdecl[k] <= 0 && channels[q].tdecl2[k] <= 0))
          continue;
        if (comm->me == 0)
          error->warning(FLERR,
                         "Fix bond/kinetic mode gate with declared {} terms (rule {}, bond "
                         "type {}): the gate argument covers the bond and the pair term only, "
                         "so these terms are booked in dU and the audit but not weighed, and "
                         "gate does not sample their Boltzmann weight",
                         kindname[k], q, channels[q].btype);
        gate_term_warned = true;
        break;
      }
  }
}

/* ----------------------------------------------------------------------
   the neighbours of atom t in a view of the bond graph, as (tag, bond
   type), with the edits applied.  false (and tm_missing) when this rank
   does not hold the atom
------------------------------------------------------------------------- */

bool FixBondKinetic::term_nbrs(tagint t, int view, int nedit, const TermEdit *ed,
                               std::vector<std::pair<tagint, int>> &out)
{
  out.clear();
  const int m = atom->map(t);
  if (m < 0) {
    tm_missing = true;
    tm_missing_tag = t;
    return false;
  }
  // unmanaged bonds never change: the window-start lists hold them
  for (int p = 0; p < npartner[m]; p++)
    if (!managed_btype[partner_btype[m][p]])
      out.emplace_back(partner_tag[m][p], partner_btype[m][p]);
  auto from_live = [&]() {
    for (int p = 0; p < live_np[m]; p++) out.emplace_back(live_tag[m][p], live_bt[m][p]);
  };
  auto from_saved = [&]() {
    for (const auto &e : tm_pool[tm_sv[m]]) out.push_back(e);
  };
  switch (view) {
    case TV_START:
      for (int p = 0; p < npartner[m]; p++)
        if (managed_btype[partner_btype[m][p]])
          out.emplace_back(partner_tag[m][p], partner_btype[m][p]);
      break;
    case TV_LIVE:
      from_live();
      break;
    case TV_LIVE0:
      if (tm_sv[m] >= 0) from_saved();
      else from_live();
      break;
    case TV_KEY: {
      const bool earlier =
          tm_tau[m] < tm_cut_tau || (tm_tau[m] == tm_cut_tau && tm_kid[m] < tm_cut_kid);
      if (earlier || tm_sv[m] < 0) from_live();
      else from_saved();
      break;
    }
  }
  for (int e = 0; e < nedit; e++) {
    tagint other;
    if (ed[e].a == t) other = ed[e].b;
    else if (ed[e].b == t) other = ed[e].a;
    else continue;
    for (size_t q = 0; q < out.size(); q++)
      if (out[q].first == other) {
        out.erase(out.begin() + q);
        break;
      }
    if (ed[e].bt1 > 0) out.emplace_back(other, ed[e].bt1);
  }
  return true;
}

/* ----------------------------------------------------------------------
   every term a graph carries through the given edges.  The graph is the
   view with the overlay edits applied.  strict: an atom this rank does not
   hold stops the run (event energies); otherwise the path is skipped
   (storage and the setup check, where the rank that needs the path holds it)
------------------------------------------------------------------------- */

void FixBondKinetic::term_collect(int view, int nedit, const TermEdit *ed, bool /*after*/,
                                  int nthrough, const TermEdit *through,
                                  std::vector<TermKey> &out, bool strict)
{
  std::vector<std::pair<tagint, int>> nu, nv, ny;
  auto carried = [&](int k, int b1, int b2, int b3) {
    const int bts[3] = {b1, b2, b3};
    bool any = false;
    for (int q = 0; q < 3; q++) {
      const int b = bts[q];
      if (b <= 0) continue;
      if (managed_btype[b]) {
        any = true;
        if (!term_carry[k][b]) return false;
      }
    }
    return any;
  };
  // the path in path order (an improper's centre first) and the bond
  // types of its bonds in that order: the type from the termtype table
  // when an entry matches, else from the declarations
  auto push = [&](int k, const tagint *p, int b1, int b2, int b3) {
    TermKey key;
    key.kind = k;
    bool skip = false;
    key.type = term_resolve(k, p, b1, b2, b3, strict, skip);
    if (skip) return;
    if (k == TK_ANGLE) canon_angle(p[0], p[1], p[2], key.a);
    else if (k == TK_DIHEDRAL) canon_dihedral(p[0], p[1], p[2], p[3], key.a);
    else canon_improper(p[0], p[1], p[2], p[3], key.a);
    out.push_back(key);
  };
  std::set<tagint> units_done;
  auto get = [&](tagint t, std::vector<std::pair<tagint, int>> &v) {
    if (term_nbrs(t, view, nedit, ed, v)) return true;
    if (strict) term_missing_error("the terms of an event");
    return false;
  };

  for (int e = 0; e < nthrough; e++) {
    const tagint u = through[e].a, v = through[e].b;
    // the unit terms of a unit whose own bond this edge is, in the state of
    // the unit in this view, whether or not the edge is in it
    if (uterm_on) {
      const tagint uu = unit_of_tag(u), uv = unit_of_tag(v);
      if (uu > 0 && uu == uv && !units_done.count(uu)) {
        units_done.insert(uu);
        unit_collect(view, nedit, ed, u, v, out, nullptr, false, strict);
      }
    }
    if (!get(u, nu)) continue;
    int buv = 0;
    for (auto &p : nu)
      if (p.first == v) buv = p.second;
    if (buv <= 0) continue;    // the edge is not in this graph
    if (!get(v, nv)) continue;

    // angles centred on u and on v
    if (term_kind_on[TK_ANGLE]) {
      for (auto &x : nu)
        if (x.first != v && carried(TK_ANGLE, x.second, buv, 0)) {
          const tagint pth[4] = {x.first, u, v, 0};
          push(TK_ANGLE, pth, x.second, buv, 0);
        }
      for (auto &y : nv)
        if (y.first != u && carried(TK_ANGLE, buv, y.second, 0)) {
          const tagint pth[4] = {u, v, y.first, 0};
          push(TK_ANGLE, pth, buv, y.second, 0);
        }
    }

    // impropers centred on u (with v among the three) and on v
    if (term_kind_on[TK_IMPROPER]) {
      for (int side = 0; side < 2; side++) {
        const auto &nc = side ? nv : nu;
        const tagint c = side ? v : u, w = side ? u : v;
        for (size_t p = 0; p < nc.size(); p++) {
          if (nc[p].first == w) continue;
          for (size_t q = p + 1; q < nc.size(); q++) {
            if (nc[q].first == w) continue;
            if (!carried(TK_IMPROPER, buv, nc[p].second, nc[q].second)) continue;
            const tagint pth[4] = {c, w, nc[p].first, nc[q].first};
            push(TK_IMPROPER, pth, buv, nc[p].second, nc[q].second);
          }
        }
      }
    }

    // dihedrals: u-v as the middle bond, and as an end bond either way
    if (term_kind_on[TK_DIHEDRAL]) {
      for (auto &x : nu) {
        if (x.first == v) continue;
        for (auto &y : nv) {
          if (y.first == u || y.first == x.first) continue;
          if (!carried(TK_DIHEDRAL, x.second, buv, y.second)) continue;
          const tagint pth[4] = {x.first, u, v, y.first};
          push(TK_DIHEDRAL, pth, x.second, buv, y.second);
        }
      }
      for (int side = 0; side < 2; side++) {
        // path s - m - y - z with s-m the edge: m's neighbours y, then theirs
        const tagint s = side ? v : u, mid = side ? u : v;
        const auto &nm = side ? nu : nv;
        for (auto &y : nm) {
          if (y.first == s) continue;
          if (!get(y.first, ny)) continue;
          for (auto &z : ny) {
            if (z.first == mid || z.first == s) continue;
            if (!carried(TK_DIHEDRAL, buv, y.second, z.second)) continue;
            const tagint pth[4] = {s, mid, y.first, z.first};
            push(TK_DIHEDRAL, pth, buv, y.second, z.second);
          }
        }
      }
    }
  }
  std::sort(out.begin(), out.end());
  out.erase(std::unique(out.begin(), out.end()), out.end());
}

/* ----------------------------------------------------------------------
   energy of one term at the frozen geometry, with every atom taken at the
   image closest to the one it is bonded to, starting from the anchor
------------------------------------------------------------------------- */

double FixBondKinetic::term_energy(const TermKey &k, int anchor)
{
  auto slot = [&](int ref, tagint t) {
    const int m = atom->map(t);
    if (m < 0) {
      tm_missing = true;
      tm_missing_tag = t;
      term_missing_error("the energy of a term");
    }
    return domain->closest_image(ref, m);
  };
  const int T = k.type;
  if (k.kind == TK_ANGLE) {
    const int c = slot(anchor, k.a[1]);
    const int a = slot(c, k.a[0]);
    const int b = slot(c, k.a[2]);
    return TermEnergy::angle(force, T, a, c, b);
  }
  if (k.kind == TK_DIHEDRAL) {
    const int b = slot(anchor, k.a[1]);
    const int a = slot(b, k.a[0]);
    const int c = slot(b, k.a[2]);
    const int d = slot(c, k.a[3]);
    return TermEnergy::dihedral(atom, force, neighbor, T, a, b, c, d);
  }
  const int c = slot(anchor, k.a[0]);
  const int p = slot(c, k.a[1]);
  const int q = slot(c, k.a[2]);
  const int r = slot(c, k.a[3]);
  return TermEnergy::improper(atom, force, neighbor, T, c, p, q, r);
}

/* ----------------------------------------------------------------------
   the slot every term energy of an event is chained from: a participant
   this rank owns.  An owned atom is the image inside the subdomain, so the
   atoms near it are on the rank; atom->map() of a ghost can return an image
   far from the event where a rank holds two images of one atom.  Every
   rank that computes a term energy owns one: the counting rank owns the
   smallest tag, and under metropolis the ranks that decide own a
   participant
------------------------------------------------------------------------- */

int FixBondKinetic::term_anchor(int n, const tagint *tags)
{
  for (int q = 0; q < n; q++) {
    const int m = atom->map(tags[q]);
    if (m >= 0 && m < atom->nlocal) return m;
  }
  error->one(FLERR, Error::NOLASTLINE,
             "Fix bond/kinetic internal error: the energy of the terms of an event with atom "
             "{} is computed on a rank that owns no participant (step {})",
             tags[0], update->ntimestep);
  return -1;
}

/* ----------------------------------------------------------------------
   the energy of the terms an event adds minus those it removes: the terms
   through its edges before (view alone) and after (view plus the edits)
------------------------------------------------------------------------- */

double FixBondKinetic::term_delta(int view, int nedit, const TermEdit *ed, int anchor)
{
  if (!term_on || nedit == 0) return 0.0;
  std::vector<TermKey> before, after;
  term_collect(view, 0, nullptr, false, nedit, ed, before, true);
  term_collect(view, nedit, ed, true, nedit, ed, after, true);
  double du = 0.0;
  size_t i = 0, j = 0;
  while (i < before.size() || j < after.size()) {
    if (j == after.size() || (i < before.size() && before[i] < after[j])) {
      du -= term_energy(before[i++], anchor);
    } else if (i == before.size() || after[j] < before[i]) {
      du += term_energy(after[j++], anchor);
    } else {
      // the same atoms of another type: a conversion between differently
      // declared bond types retypes the term.  One difference, so that the
      // reverse adds its exact negative
      if (before[i].type != after[j].type)
        du += term_energy(after[j], anchor) - term_energy(before[i], anchor);
      i++;
      j++;
    }
  }
  // the pairs whose special class the event changes
  if (sp_on) du += special_delta(view, nedit, ed, anchor);
  return du;
}

/* ----------------------------------------------------------------------
   the edges an executed event changes, from its record
------------------------------------------------------------------------- */

int FixBondKinetic::term_event_edits(const Event &ev, TermEdit *ed) const
{
  switch (ev.channel) {
    case CHAN_ON:
      ed[0] = {ev.tag1, ev.tag2, 0, ev.bt_to};
      return 1;
    case CHAN_OFF:
      ed[0] = {ev.tag1, ev.tag2, ev.bt_from, 0};
      return 1;
    case CHAN_EXCH:
      ed[0] = {ev.tag1, ev.tag2, ev.bt_from, 0};
      ed[1] = {ev.tag1, ev.tag3, 0, ev.bt_to};
      return 2;
    case CHAN_SWAP2:
      // bt_from and bt_to are the types of t1-t2 and t1-t3; on a cross-type
      // rule t3-t4 and t2-t4 take the other type of each
      ed[0] = {ev.tag1, ev.tag2, ev.bt_from, 0};
      ed[1] = {ev.tag3, ev.tag4, swap2_other(ev.rule, ev.bt_from), 0};
      ed[2] = {ev.tag1, ev.tag3, 0, ev.bt_to};
      ed[3] = {ev.tag2, ev.tag4, 0, swap2_other(ev.rule, ev.bt_to)};
      return 4;
    case CHAN_CONV:
      // the same edge of another type: the terms through it take the
      // declarations of the new type
      ed[0] = {ev.tag1, ev.tag2, ev.bt_from, ev.bt_to};
      return 1;
    default:
      return 0;
  }
}

/* ----------------------------------------------------------------------
   subcycle: keep the live lists of a slot as they were at the subwindow
   start, before its first edit
------------------------------------------------------------------------- */

void FixBondKinetic::term_save(int slot)
{
  if (tm_sv[slot] >= 0) return;
  std::vector<std::pair<tagint, int>> v;
  for (int p = 0; p < live_np[slot]; p++) v.emplace_back(live_tag[slot][p], live_bt[slot][p]);
  tm_sv[slot] = (int) tm_pool.size();
  tm_pool.push_back(std::move(v));
  tm_used.push_back(slot);
}

void FixBondKinetic::term_reset_saved()
{
  for (int s : tm_used) tm_sv[s] = -1;
  tm_used.clear();
  tm_pool.clear();
  std::fill(tm_tau.begin(), tm_tau.end(), TBIG);
  std::fill(tm_kid.begin(), tm_kid.end(), 0);
}

/* ----------------------------------------------------------------------
   subcycle: two events of one subwindow share no atom, so each was given
   the terms of the subwindow-start graph.  Executed in their order, a
   later one can find or lose a dihedral whose other end an earlier one
   edited.  After the pass, with every rank's live lists and order keys
   synchronized, the rank that counts an event adds the difference, so the
   audit is the sequential change.  The acceptance was decided without it.
------------------------------------------------------------------------- */

void FixBondKinetic::term_cross(size_t ev_begin)
{
  TermEdit ed[4];
  for (size_t e = ev_begin; e < events.size(); e++) {
    Event &ev = events[e];
    const int n = term_event_edits(ev, ed);
    if (n == 0) continue;
    const tagint et[4] = {ev.tag1, ev.tag2, ev.tag3, ev.tag4};
    const int anchor = term_anchor(ev.channel == CHAN_SWAP2 ? 4 : (ev.channel == CHAN_EXCH ? 3 : 2),
                                   et);
    tm_cut_tau = -TBIG;
    tm_cut_kid = 0;
    const double booked = term_delta(TV_KEY, n, ed, anchor);
    tm_cut_tau = ev.tau;
    tm_cut_kid = ev.key0;
    const double seq = term_delta(TV_KEY, n, ed, anchor);
    const double d = seq - booked;
    if (d != 0.0) {
      ev.du += d;
      du_local += d;
    }
  }
}

/* ----------------------------------------------------------------------
   end of a window with events: the stored term arrays follow the graph.
   The edges whose type changed between the window start and now are
   compared in both graphs; terms through them in the start graph and not
   in the final one are removed wherever an owned atom stores them, those
   in the final graph and not in the start one are added on the owner of
   their storage atom (atom 2 with newton_bond on, every atom with it off)
------------------------------------------------------------------------- */

void FixBondKinetic::term_store()
{
  // ghost live lists from their owners
  commflag = 4;
  comm->forward_comm(this);

  const int nlocal = atom->nlocal;
  const int nall = nlocal + atom->nghost;
  tagint *tag = atom->tag;

  std::vector<TermEdit> chg;
  for (int i = 0; i < nall; i++) {
    for (int p = 0; p < npartner[i]; p++) {
      const int bt0 = partner_btype[i][p];
      if (!managed_btype[bt0]) continue;
      int bt1 = 0;
      for (int q = 0; q < live_np[i]; q++)
        if (live_tag[i][q] == partner_tag[i][p]) bt1 = live_bt[i][q];
      if (bt1 != bt0) {
        const tagint a = MIN(tag[i], partner_tag[i][p]), b = MAX(tag[i], partner_tag[i][p]);
        chg.push_back({a, b, bt0, bt1});
      }
    }
    for (int q = 0; q < live_np[i]; q++) {
      bool had = false;
      for (int p = 0; p < npartner[i]; p++)
        if (partner_tag[i][p] == live_tag[i][q] && managed_btype[partner_btype[i][p]])
          had = true;
      if (!had) {
        const tagint a = MIN(tag[i], live_tag[i][q]), b = MAX(tag[i], live_tag[i][q]);
        chg.push_back({a, b, 0, live_bt[i][q]});
      }
    }
  }
  std::sort(chg.begin(), chg.end(), [](const TermEdit &x, const TermEdit &y) {
    return x.a != y.a ? x.a < y.a : x.b < y.b;
  });
  chg.erase(std::unique(chg.begin(), chg.end(),
                        [](const TermEdit &x, const TermEdit &y) {
                          return x.a == y.a && x.b == y.b;
                        }),
            chg.end());

  std::vector<TermKey> rem, add;
  if (!chg.empty()) {
    term_collect(TV_START, 0, nullptr, false, (int) chg.size(), chg.data(), rem, false);
    term_collect(TV_LIVE, 0, nullptr, true, (int) chg.size(), chg.data(), add, false);
  }
  tm_missing = false;
  std::vector<TermKey> r2, a2;
  std::set_difference(rem.begin(), rem.end(), add.begin(), add.end(), std::back_inserter(r2));
  std::set_difference(add.begin(), add.end(), rem.begin(), rem.end(), std::back_inserter(a2));
  // a term whose atoms stay and whose type changed in the window is removed
  // and stored again with its new type, whatever changed it: a conversion,
  // or a pair broken as one bond type and made as another
  for (size_t i = 0, j = 0; i < rem.size() && j < add.size();) {
    if (rem[i] < add[j]) {
      i++;
    } else if (add[j] < rem[i]) {
      j++;
    } else {
      if (rem[i].type != add[j].type) {
        r2.push_back(rem[i]);
        a2.push_back(add[j]);
      }
      i++;
      j++;
    }
  }

  bigint nrem[3] = {0, 0, 0}, nadd[3] = {0, 0, 0};
  int overflow = 0;
  tagint overflow_atom = 0;
  int overflow_kind = 0;
  const int newton_bond = force->newton_bond;

  auto stored_key = [&](int k, int m, int s, tagint *o) {
    if (k == TK_ANGLE)
      canon_angle(atom->angle_atom1[m][s], atom->angle_atom2[m][s], atom->angle_atom3[m][s], o);
    else if (k == TK_DIHEDRAL)
      canon_dihedral(atom->dihedral_atom1[m][s], atom->dihedral_atom2[m][s],
                     atom->dihedral_atom3[m][s], atom->dihedral_atom4[m][s], o);
    else
      canon_improper(atom->improper_atom1[m][s], atom->improper_atom2[m][s],
                     atom->improper_atom3[m][s], atom->improper_atom4[m][s], o);
  };

  for (const TermKey &key : r2) {
    const int k = key.kind;
    for (int q = 0; q < karity(k); q++) {
      const int m = atom->map(key.a[q]);
      if (m < 0 || m >= nlocal) continue;
      int &num = (k == TK_ANGLE) ? atom->num_angle[m]
          : (k == TK_DIHEDRAL)   ? atom->num_dihedral[m]
                                 : atom->num_improper[m];
      int s = 0;
      while (s < num) {
        tagint o[4];
        stored_key(k, m, s, o);
        if (!(o[0] == key.a[0] && o[1] == key.a[1] && o[2] == key.a[2] && o[3] == key.a[3])) {
          s++;
          continue;
        }
        for (int j = s; j < num - 1; j++) {
          if (k == TK_ANGLE) {
            atom->angle_type[m][j] = atom->angle_type[m][j + 1];
            atom->angle_atom1[m][j] = atom->angle_atom1[m][j + 1];
            atom->angle_atom2[m][j] = atom->angle_atom2[m][j + 1];
            atom->angle_atom3[m][j] = atom->angle_atom3[m][j + 1];
          } else if (k == TK_DIHEDRAL) {
            atom->dihedral_type[m][j] = atom->dihedral_type[m][j + 1];
            atom->dihedral_atom1[m][j] = atom->dihedral_atom1[m][j + 1];
            atom->dihedral_atom2[m][j] = atom->dihedral_atom2[m][j + 1];
            atom->dihedral_atom3[m][j] = atom->dihedral_atom3[m][j + 1];
            atom->dihedral_atom4[m][j] = atom->dihedral_atom4[m][j + 1];
          } else {
            atom->improper_type[m][j] = atom->improper_type[m][j + 1];
            atom->improper_atom1[m][j] = atom->improper_atom1[m][j + 1];
            atom->improper_atom2[m][j] = atom->improper_atom2[m][j + 1];
            atom->improper_atom3[m][j] = atom->improper_atom3[m][j + 1];
            atom->improper_atom4[m][j] = atom->improper_atom4[m][j + 1];
          }
        }
        num--;
        nrem[k]++;
      }
    }
  }

  for (const TermKey &key : a2) {
    const int k = key.kind;
    const int T = key.type;
    for (int q = 0; q < karity(k); q++) {
      // the storage atom: atom 2 with newton_bond on, every atom with it off
      if (newton_bond && q != 1) continue;
      const int m = atom->map(key.a[q]);
      if (m < 0 || m >= nlocal) continue;
      if (k == TK_ANGLE) {
        int &num = atom->num_angle[m];
        if (num >= atom->angle_per_atom) {
          overflow = 1;
          overflow_atom = tag[m];
          overflow_kind = k;
          continue;
        }
        atom->angle_type[m][num] = T;
        atom->angle_atom1[m][num] = key.a[0];
        atom->angle_atom2[m][num] = key.a[1];
        atom->angle_atom3[m][num] = key.a[2];
        num++;
      } else if (k == TK_DIHEDRAL) {
        int &num = atom->num_dihedral[m];
        if (num >= atom->dihedral_per_atom) {
          overflow = 1;
          overflow_atom = tag[m];
          overflow_kind = k;
          continue;
        }
        atom->dihedral_type[m][num] = T;
        atom->dihedral_atom1[m][num] = key.a[0];
        atom->dihedral_atom2[m][num] = key.a[1];
        atom->dihedral_atom3[m][num] = key.a[2];
        atom->dihedral_atom4[m][num] = key.a[3];
        num++;
      } else {
        int &num = atom->num_improper[m];
        if (num >= atom->improper_per_atom) {
          overflow = 1;
          overflow_atom = tag[m];
          overflow_kind = k;
          continue;
        }
        atom->improper_type[m][num] = T;
        atom->improper_atom1[m][num] = key.a[0];
        atom->improper_atom2[m][num] = key.a[1];
        atom->improper_atom3[m][num] = key.a[2];
        atom->improper_atom4[m][num] = key.a[3];
        num++;
      }
      nadd[k]++;
    }
  }

  int oall = 0;
  MPI_Allreduce(&overflow, &oall, 1, MPI_INT, MPI_MAX, world);
  if (oall) {
    tagint ob[2] = {overflow ? overflow_atom : 0, overflow ? (tagint) overflow_kind : 0}, oo[2];
    MPI_Allreduce(ob, oo, 2, MPI_LMP_TAGINT, MPI_MAX, world);
    error->all(FLERR, Error::NOLASTLINE,
               "Fix bond/kinetic: atom {} would store more {}s than its reserve allows at "
               "step {}.  Raise extra/{}/per/atom in read_data or create_box",
               oo[0], kindname[(int) oo[1]], update->ntimestep, kindname[(int) oo[1]]);
  }

  bigint loc[6] = {nadd[0], nadd[1], nadd[2], nrem[0], nrem[1], nrem[2]}, all[6];
  MPI_Allreduce(loc, all, 6, MPI_LMP_BIGINT, MPI_SUM, world);
  bigint dnet[3];
  for (int k = 0; k < 3; k++) {
    dnet[k] = all[k] - all[3 + k];
    if (!newton_bond) dnet[k] /= karity(k);
  }
  atom->nangles += dnet[TK_ANGLE];
  atom->ndihedrals += dnet[TK_DIHEDRAL];
  atom->nimpropers += dnet[TK_IMPROPER];
}

/* ----------------------------------------------------------------------
   setup: the terms that rest on managed bonds must be exactly the terms
   the declaration derives from the initial graph.  Counts and a 64-bit
   hash sum over all ranks decide; on a mismatch every rank sends its lists
   to rank 0, which names what is missing, extra, of the wrong type or
   (impropers) in another atom order, with counts and one example
------------------------------------------------------------------------- */

void FixBondKinetic::term_setup_check()
{
  if (!term_check_on) return;
  struct Off {
    bool &f;
    ~Off() { f = false; }
  } off_on_return{in_setup_check};
  build_partner_lists();
  termmix_requirement();
  const int nlocal = atom->nlocal;
  const int nall = nlocal + atom->nghost;
  tagint *tag = atom->tag;

  // bond type between two atoms in the initial graph, 0 if none, -1 unknown
  auto btype_of = [&](tagint x, tagint y) {
    int m = atom->map(x);
    tagint other = y;
    if (m < 0) {
      m = atom->map(y);
      other = x;
    }
    if (m < 0) return -1;
    for (int p = 0; p < npartner[m]; p++)
      if (partner_tag[m][p] == other) return partner_btype[m][p];
    return 0;
  };

  struct Rec {
    int kind, type, order_ok;
    tagint a[4];
  };
  std::vector<Rec> stored, derived;
  bigint unknown = 0;
  // the units the check skips, decided once for every rank
  in_setup_check = true;
  unit_activity_init();

  for (int k = 0; k < 3; k++) {
    if (!term_style[k]) continue;
    for (int i = 0; i < nlocal; i++) {
      const int num = (k == TK_ANGLE) ? atom->num_angle[i]
          : (k == TK_DIHEDRAL)         ? atom->num_dihedral[i]
                                       : atom->num_improper[i];
      for (int s = 0; s < num; s++) {
        tagint t[4] = {0, 0, 0, 0};
        int type;
        if (k == TK_ANGLE) {
          t[0] = atom->angle_atom1[i][s];
          t[1] = atom->angle_atom2[i][s];
          t[2] = atom->angle_atom3[i][s];
          type = atom->angle_type[i][s];
        } else if (k == TK_DIHEDRAL) {
          t[0] = atom->dihedral_atom1[i][s];
          t[1] = atom->dihedral_atom2[i][s];
          t[2] = atom->dihedral_atom3[i][s];
          t[3] = atom->dihedral_atom4[i][s];
          type = atom->dihedral_type[i][s];
        } else {
          t[0] = atom->improper_atom1[i][s];
          t[1] = atom->improper_atom2[i][s];
          t[2] = atom->improper_atom3[i][s];
          t[3] = atom->improper_atom4[i][s];
          type = atom->improper_type[i][s];
        }
        // count a term once: where it is stored with newton_bond on, on the
        // copy of its smallest atom with it off
        if (!force->newton_bond) {
          tagint mn = t[0];
          for (int q = 1; q < karity(k); q++) mn = MIN(mn, t[q]);
          if (tag[i] != mn) continue;
        }
        tagint pr[3][2];
        if (k == TK_IMPROPER) {
          for (int q = 0; q < 3; q++) {
            pr[q][0] = t[0];
            pr[q][1] = t[q + 1];
          }
        } else {
          for (int q = 0; q < karity(k) - 1; q++) {
            pr[q][0] = t[q];
            pr[q][1] = t[q + 1];
          }
        }
        bool managed = false, bonded = true;
        for (int q = 0; q < karity(k) - 1; q++) {
          const int b = btype_of(pr[q][0], pr[q][1]);
          if (b < 0) {
            unknown++;
            bonded = false;
            break;
          }
          if (b == 0) bonded = false;
          else if (managed_btype[b]) managed = true;
        }
        if (!bonded) continue;
        if (!managed) {
          // a unit term: every atom in one unit, and an open and a closed
          // entry that give it two types
          if (!uterm_on || !uterm_kind[k]) continue;
          const tagint u0 = unit_of_tag(t[0]);
          bool one = u0 > 0 && !unit_skipped(u0);
          for (int q = 1; q < karity(k) && one; q++) one = unit_of_tag(t[q]) == u0;
          if (!one) continue;
          int to, tcl;
          if (!unit_term_types(k, t, to, tcl)) continue;
        }
        Rec r;
        r.kind = k;
        r.type = type;
        tagint o[4];
        if (k == TK_ANGLE) canon_angle(t[0], t[1], t[2], o);
        else if (k == TK_DIHEDRAL) canon_dihedral(t[0], t[1], t[2], t[3], o);
        else canon_improper(t[0], t[1], t[2], t[3], o);
        r.order_ok = (k != TK_IMPROPER) ||
            (o[0] == t[0] && o[1] == t[1] && o[2] == t[2] && o[3] == t[3]);
        for (int q = 0; q < 4; q++) r.a[q] = o[q];
        stored.push_back(r);
      }
    }
  }

  // the derived set: through every managed edge this rank sees, kept on the
  // rank that owns the smallest atom of the term
  {
    std::vector<TermEdit> edges;
    for (int i = 0; i < nall; i++)
      for (int p = 0; p < npartner[i]; p++)
        if (managed_btype[partner_btype[i][p]]) {
          const tagint a = MIN(tag[i], partner_tag[i][p]), b = MAX(tag[i], partner_tag[i][p]);
          edges.push_back({a, b, partner_btype[i][p], partner_btype[i][p]});
        }
    std::sort(edges.begin(), edges.end(), [](const TermEdit &x, const TermEdit &y) {
      return x.a != y.a ? x.a < y.a : x.b < y.b;
    });
    edges.erase(std::unique(edges.begin(), edges.end(),
                            [](const TermEdit &x, const TermEdit &y) {
                              return x.a == y.a && x.b == y.b;
                            }),
                edges.end());
    std::vector<TermKey> keys;
    if (!edges.empty())
      term_collect(TV_START, 0, nullptr, false, (int) edges.size(), edges.data(), keys, false);
    // the unit terms of every unit, open or closed
    if (uterm_on) {
      // every piece of every unit: a unit may be in two pieces while its
      // ring is open
      std::set<tagint> seen;
      for (int i = 0; i < nlocal; i++)
        if (unit_of(i) > 0 && !seen.count(tag[i]) && !unit_skipped(unit_of(i)))
          unit_collect(TV_START, 0, nullptr, tag[i], 0, keys, &seen, true);
      std::sort(keys.begin(), keys.end());
      keys.erase(std::unique(keys.begin(), keys.end()), keys.end());
    }
    tm_missing = false;
    for (const TermKey &key : keys) {
      tagint mn = key.a[0];
      for (int q = 1; q < karity(key.kind); q++) mn = MIN(mn, key.a[q]);
      const int m = atom->map(mn);
      if (m < 0 || m >= nlocal) continue;
      Rec r;
      r.kind = key.kind;
      r.type = key.type;
      r.order_ok = 1;
      for (int q = 0; q < 4; q++) r.a[q] = key.a[q];
      derived.push_back(r);
    }
  }

  // the hash of each term in two 32-bit halves, each summed as a bigint, so
  // that no sum can overflow below 2^31 terms and no unsigned MPI type is needed
  auto hsum = [&](const std::vector<Rec> &v, bigint *h, bigint *n, bigint *bad) {
    for (const Rec &r : v) {
      uint64_t x = mix64(0x1234567ull, (uint64_t) r.kind);
      for (int q = 0; q < 4; q++) x = mix64(x, (uint64_t) r.a[q]);
      x = mix64(x, (uint64_t) r.type);
      h[2 * r.kind] += (bigint) (x & 0xffffffffull);
      h[2 * r.kind + 1] += (bigint) (x >> 32);
      n[r.kind]++;
      if (!r.order_ok) bad[r.kind]++;
    }
  };
  bigint hs[6] = {0, 0, 0, 0, 0, 0}, hd[6] = {0, 0, 0, 0, 0, 0}, hsa[6], hda[6];
  bigint ns[3] = {0, 0, 0}, nd[3] = {0, 0, 0}, nb[3] = {0, 0, 0}, nsa[3], nda[3], nba[3];
  bigint nb_derived[3] = {0, 0, 0};
  hsum(stored, hs, ns, nb);
  hsum(derived, hd, nd, nb_derived);
  MPI_Allreduce(hs, hsa, 6, MPI_LMP_BIGINT, MPI_SUM, world);
  MPI_Allreduce(hd, hda, 6, MPI_LMP_BIGINT, MPI_SUM, world);
  MPI_Allreduce(ns, nsa, 3, MPI_LMP_BIGINT, MPI_SUM, world);
  MPI_Allreduce(nd, nda, 3, MPI_LMP_BIGINT, MPI_SUM, world);
  MPI_Allreduce(nb, nba, 3, MPI_LMP_BIGINT, MPI_SUM, world);
  bigint unknown_all = 0;
  MPI_Allreduce(&unknown, &unknown_all, 1, MPI_LMP_BIGINT, MPI_SUM, world);
  if (unknown_all)
    error->all(FLERR, Error::NOLASTLINE,
               "Fix bond/kinetic needs ghost atoms from further away to check the angle, "
               "dihedral and improper terms of {} stored terms at setup: the communication "
               "cutoff must reach two bonds beyond every atom",
               unknown_all);

  bool ok = true;
  for (int k = 0; k < 3; k++)
    if (hsa[2 * k] != hda[2 * k] || hsa[2 * k + 1] != hda[2 * k + 1] || nsa[k] != nda[k] ||
        nba[k] != 0)
      ok = false;
  if (ok) return;

  // collect everything on rank 0 and say what is wrong
  auto gather = [&](const std::vector<Rec> &v, std::vector<Rec> &all) {
    const int me = comm->me, np = comm->nprocs;
    int n = (int) v.size() * (int) sizeof(Rec);
    std::vector<int> cnt(np), dsp(np);
    MPI_Gather(&n, 1, MPI_INT, cnt.data(), 1, MPI_INT, 0, world);
    int tot = 0;
    if (me == 0)
      for (int p = 0; p < np; p++) {
        dsp[p] = tot;
        tot += cnt[p];
      }
    if (me == 0) all.resize(tot / sizeof(Rec));
    MPI_Gatherv(v.data(), n, MPI_BYTE, me == 0 ? all.data() : nullptr, cnt.data(), dsp.data(),
                MPI_BYTE, 0, world);
  };
  std::vector<Rec> sall, dall;
  gather(stored, sall);
  gather(derived, dall);
  std::string msg;
  if (comm->me == 0) {
    auto less = [](const Rec &x, const Rec &y) {
      if (x.kind != y.kind) return x.kind < y.kind;
      for (int q = 0; q < 4; q++)
        if (x.a[q] != y.a[q]) return x.a[q] < y.a[q];
      return false;
    };
    std::sort(sall.begin(), sall.end(), less);
    std::sort(dall.begin(), dall.end(), less);
    auto show = [&](const Rec &r) {
      std::string s = fmt::format("{} {} {} {}", kindname[r.kind], r.a[0], r.a[1], r.a[2]);
      if (r.kind != TK_ANGLE) s += fmt::format(" {}", r.a[3]);
      return s;
    };
    bigint nmiss = 0, nextra = 0, nwrong = 0, ndup = 0, norder = 0;
    std::string emiss, eextra, ewrong, edup, eorder;
    size_t i = 0, j = 0;
    while (i < sall.size() || j < dall.size()) {
      if (j == dall.size() || (i < sall.size() && less(sall[i], dall[j]))) {
        if (i > 0 && !less(sall[i - 1], sall[i])) {
          if (!ndup++) edup = show(sall[i]);
        } else if (!nextra++) {
          eextra = show(sall[i]) + fmt::format(" (type {})", sall[i].type);
        }
        i++;
      } else if (i == sall.size() || less(dall[j], sall[i])) {
        if (!nmiss++) emiss = show(dall[j]);
        j++;
      } else {
        if (sall[i].type != dall[j].type && !nwrong++)
          ewrong = show(sall[i]) + fmt::format(" has type {}, the declaration gives {}",
                                               sall[i].type, dall[j].type);
        if (!sall[i].order_ok && !norder++) eorder = show(sall[i]);
        i++;
        j++;
        while (i < sall.size() && !less(sall[i - 1], sall[i])) {
          if (!ndup++) edup = show(sall[i]);
          i++;
        }
      }
    }
    msg = "Fix bond/kinetic: the angle, dihedral and improper terms on managed bonds in the "
          "initial topology are not the ones the declarations derive.";
    if (nmiss) msg += fmt::format(" Missing: {} (e.g. {}).", nmiss, emiss);
    if (nextra) msg += fmt::format(" Extra: {} (e.g. {}).", nextra, eextra);
    if (nwrong) msg += fmt::format(" Wrong type: {} (e.g. {}).", nwrong, ewrong);
    if (ndup) msg += fmt::format(" Stored twice: {} (e.g. {}).", ndup, edup);
    if (norder)
      msg += fmt::format(" Impropers not in the order centre, then the other three by "
                         "increasing ID: {} (e.g. {}).",
                         norder, eorder);
    msg += " A declared type T means every angle (dihedral, improper) through a bond of that "
           "type exists with type T, and none means no such term rests on it";
  }
  error->all(FLERR, Error::NOLASTLINE, msg.empty() ? std::string("see rank 0") : msg);
}

/* ---------------------------------------------------------------------- */

void FixBondKinetic::term_missing_error(const char *where)
{
  error->one(FLERR, Error::NOLASTLINE,
             "Fix bond/kinetic needs ghost atoms from further away for {} at step {}: atom "
             "{} is not held by this rank.  The communication cutoff must reach two bonds "
             "beyond every atom of an event (about rc plus twice the longest bond); use "
             "comm_modify cutoff",
             where, update->ntimestep, tm_missing_tag);
}

/* ----------------------------------------------------------------------
   termmix KIND T b1 b2 [b3], one entry: the type T of a term of KIND whose
   managed bond types are the set {b1, b2[, b3]}
------------------------------------------------------------------------- */

void FixBondKinetic::termmix_parse(int &iarg, int narg, char **arg)
{
  if (iarg + 5 > narg) utils::missing_cmd_args(FLERR, "fix bond/kinetic termmix", error);
  int k = -1;
  if (strcmp(arg[iarg + 1], "angle") == 0) k = TK_ANGLE;
  else if (strcmp(arg[iarg + 1], "dihedral") == 0) k = TK_DIHEDRAL;
  else if (strcmp(arg[iarg + 1], "improper") == 0) k = TK_IMPROPER;
  else
    error->all(FLERR, iarg + 1, "Fix bond/kinetic termmix takes angle, dihedral or improper, "
                                "not {}", arg[iarg + 1]);
  const int kt = (k == TK_ANGLE) ? Atom::ANGLE : (k == TK_DIHEDRAL) ? Atom::DIHEDRAL
                                                                   : Atom::IMPROPER;
  std::array<int, 5> e = {k, utils::expand_type_int(FLERR, arg[iarg + 2], kt, lmp), 0, 0, 0};
  int n = 0;
  int j = iarg + 3;
  while (j < narg && n < 3 && utils::is_integer(arg[j])) {
    e[2 + n] = utils::inumeric(FLERR, arg[j], false, lmp);
    n++;
    j++;
  }
  if (n < 2)
    error->all(FLERR, iarg, "Fix bond/kinetic termmix {} needs two or three bond types",
               kindname[k]);
  termmix_args.push_back(e);
  iarg = j;
}

/* ----------------------------------------------------------------------
   the type of a term of kind k whose path has bond types b1, b2, b3 (0 for
   none): the type its managed bond types all declare, or termmix's for
   their set.  A set termmix does not name stops the run: setup requires
   every entry it can foresee, so this is the backstop
------------------------------------------------------------------------- */

int FixBondKinetic::term_type_of(int k, int b1, int b2, int b3) const
{
  int set[3], n = 0;
  for (int b : {b1, b2, b3})
    if (b > 0 && managed_btype[b]) set[n++] = b;
  if (n == 0) return term_type[k];
  for (int q = 0; q < n; q++)
    if (term_dec[k][set[q]] == TT_BYTYPE) return TT_BYTYPE;
  const int T0 = term_dec[k][set[0]];
  bool same = true;
  for (int q = 1; q < n; q++)
    if (term_dec[k][set[q]] != T0) same = false;
  if (same) return T0;
  std::vector<int> key(set, set + n);
  std::sort(key.begin(), key.end());
  key.erase(std::unique(key.begin(), key.end()), key.end());
  auto it = term_mix[k].find(key);
  if (it == term_mix[k].end())
    error->one(FLERR, Error::NOLASTLINE,
               "Fix bond/kinetic: an event would make a {0} through bond types {1}, which "
               "declare different {0} types and have no termmix entry.  Add termmix {0} T {1}",
               kindname[k], join_ints(key));
  return it->second;
}

/* ----------------------------------------------------------------------
   setup: wherever it can be decided, a set of differently declared managed
   bond types that can carry one term needs its termmix entry before the
   run.  Two bond types meet at an atom type when some bond of each can end
   on an atom of that type: an on rule's itype and jtype, an exch rule's
   keeper (any if unset) and ktype, a swap2 rule's itype and jtype (any if
   unset), the bonds in the data, a conv passing its types on, and every
   type newtype can turn them into.  An angle needs two bond types meeting,
   an improper all three meeting at one type, a dihedral its first and last
   bond each meeting the middle one, of any bond type.  A path this misses
   still stops the run at its event
------------------------------------------------------------------------- */

void FixBondKinetic::termmix_requirement()
{
  if (!term_on) return;
  const int nbt = atom->nbondtypes, nt = atom->ntypes;
  // ends[b][t]: can a bond of type b end on an atom of type t
  std::vector<int> loc((size_t) (nbt + 1) * (nt + 1), 0), ends(loc.size(), 0);
  auto mark = [&](int b, int t) {
    if (b < 1 || b > nbt) return;
    if (t < 1) {
      for (int u = 1; u <= nt; u++) loc[(size_t) b * (nt + 1) + u] = 1;
    } else if (t <= nt) {
      loc[(size_t) b * (nt + 1) + t] = 1;
    }
  };
  for (const auto &ch : channels) {
    if (ch.ctype == CHAN_ON) {
      mark(ch.btype, ch.itype);
      mark(ch.btype, ch.jtype);
    } else if (ch.ctype == CHAN_EXCH) {
      mark(ch.btype, ch.keeper > 0 ? ch.keeper : -1);
      mark(ch.btype, ch.ktype);
    } else if (ch.ctype == CHAN_SWAP2) {
      mark(ch.btype, ch.itype > 0 ? ch.itype : -1);
      mark(ch.btype, ch.jtype > 0 ? ch.jtype : -1);
      // a cross-type rule: its second type the same way, or each
      // type with its table's types; without a table the two unite below
      if (ch.cross() && ch.allow.empty()) {
        mark(ch.btype2, ch.itype > 0 ? ch.itype : -1);
        mark(ch.btype2, ch.jtype > 0 ? ch.jtype : -1);
      }
      for (const auto &e : ch.allow) {
        mark(e[2], e[0]);
        mark(e[2], e[1]);
      }
    }
  }
  int *type = atom->type;
  for (int i = 0; i < atom->nlocal; i++)
    for (int m = 0; m < npartner[i]; m++) {
      const int j = atom->map(partner_tag[i][m]);
      mark(partner_btype[i][m], type[i]);
      if (j >= 0) mark(partner_btype[i][m], type[j]);
    }
  MPI_Allreduce(loc.data(), ends.data(), (int) loc.size(), MPI_INT, MPI_MAX, world);
  auto E = [&](int b, int t) -> int & { return ends[(size_t) b * (nt + 1) + t]; };
  // a conversion keeps the atoms of a bond, and newtype can retype them
  bool changed = true;
  while (changed) {
    changed = false;
    for (const auto &ch : channels) {
      int bo = 0;
      if (ch.ctype == CHAN_CONV) bo = ch.bt_to;
      else if (ch.ctype == CHAN_SWAP2 && ch.cross() && ch.allow.empty()) bo = ch.btype2;
      if (bo)
        for (int t = 1; t <= nt; t++)
          if (E(ch.btype, t) != E(bo, t)) {
            E(ch.btype, t) = E(bo, t) = 1;
            changed = true;
          }
    }
    if (tc_on)
      for (int b = 1; b <= nbt; b++)
        for (int t = 1; t <= nt; t++)
          if (E(b, t))
            for (int u = 1; u <= nt; u++)
              if (u != t && !E(b, u) && canreach(t, u)) {
                E(b, u) = 1;
                changed = true;
              }
  }
  auto meet = [&](int a, int b) {
    for (int t = 1; t <= nt; t++)
      if (E(a, t) && E(b, t)) return true;
    return false;
  };
  auto meet3 = [&](int a, int b, int c) {
    for (int t = 1; t <= nt; t++)
      if (E(a, t) && E(b, t) && E(c, t)) return true;
    return false;
  };
  auto need = [&](int k, std::initializer_list<int> bts, const char *how) {
    std::vector<int> set;
    for (int b : bts)
      if (managed_btype[b]) {
        if (term_dec[k][b] <= 0) return;    // the path carries no term of the kind
        if (term_dec[k][b] == TT_BYTYPE) return;    // the table types it
        set.push_back(b);
      }
    if (set.size() < 2) return;
    bool same = true;
    for (int b : set)
      if (term_dec[k][b] != term_dec[k][set[0]]) same = false;
    if (same) return;
    std::sort(set.begin(), set.end());
    set.erase(std::unique(set.begin(), set.end()), set.end());
    if (term_mix[k].count(set)) return;
    std::string decl;
    for (size_t q = 0; q < set.size(); q++)
      decl += fmt::format("{}type {} declares {} {}", q ? ", " : "", set[q], kindname[k],
                          term_dec[k][set[q]]);
    error->all(FLERR, Error::NOLASTLINE,
               "Fix bond/kinetic: bond types {1} can carry one {0} ({2}), but {3}, so that "
               "{0} needs a type of its own.  Add termmix {0} T {1}",
               kindname[k], join_ints(set), how, decl);
  };
  for (int a = 1; a <= nbt; a++)
    for (int b = 1; b <= nbt; b++) {
      if (!meet(a, b)) continue;
      if (term_kind_on[TK_ANGLE]) need(TK_ANGLE, {a, b}, "two bonds meeting at an atom");
      for (int c = 1; c <= nbt; c++) {
        if (term_kind_on[TK_IMPROPER] && meet3(a, b, c))
          need(TK_IMPROPER, {a, b, c}, "three bonds on one centre");
        if (term_kind_on[TK_DIHEDRAL] && meet(b, c))
          need(TK_DIHEDRAL, {a, b, c}, "a path of three bonds");
      }
    }
}
