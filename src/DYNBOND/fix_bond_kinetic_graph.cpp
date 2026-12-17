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
   fix bond/kinetic: what a ring closure needs.

   The unit.  A per-atom integer that never changes, read from the molecule
   ID (unit mol) or a custom integer vector (unit i_name): a repeat unit.  A
   managed bond is intra when its two ends share a unit (a ring bond) and
   inter otherwise (a junction).  Molecule IDs go stale after an exchange;
   unit IDs do not, because an atom never changes unit.

   class FROM TO on exch: the contexts of the bond an event removes and
       of the bond it makes.  Ring closure is class inter intra, ring
       opening intra inter, exchange between units inter inter.
   termtype KIND T a1 .. [ctx]: the type of a term from the atom types
       of its path, in order, and its context, ahead of the declaration of
       its bond types.  A rule may declare angle bytype: the bond carries
       the kind and the table alone gives the type.
   ctx open and closed: a term with no managed bond, all of whose atoms
       lie in one unit, takes the type of the unit's state.  The unit is
       closed while it holds an intra managed bond.  An event that closes
       or opens a unit retypes these unit terms, books the energy and the
       stored arrays follow at the end of the window.
   molecule same or diff on exch and swap2: the connected pieces of the
       bond graph, labelled at every window start and, under solver ssa,
       after every event.
   1-3 and 1-4 special_bonds weights other than 1: the pairs whose
       special class an event changes are booked in dU, and with a zero
       weight the candidates come from a walk of the bond graph, since the
       neighbor list leaves those pairs out.
------------------------------------------------------------------------- */

#include "fix_bond_kinetic.h"

#include "atom.h"
#include "comm.h"
#include "domain.h"
#include "error.h"
#include "force.h"
#include "label_map.h"
#include "memory.h"
#include "neighbor.h"
#include "pair.h"
#include "update.h"

#include <algorithm>
#include <cstring>
#include <map>
#include <set>
#include <unordered_map>

using namespace LAMMPS_NS;

static const char *kname[3] = {"angle", "dihedral", "improper"};
static const char *ctxname[6] = {"any", "intra", "inter", "open", "closed", "mixed"};

namespace {
void canon_angle3(tagint x, tagint c, tagint y, tagint *o)
{
  o[0] = MIN(x, y);
  o[1] = c;
  o[2] = MAX(x, y);
  o[3] = 0;
}
void canon_dihedral3(tagint a, tagint b, tagint c, tagint d, tagint *o)
{
  if (a < d) {
    o[0] = a; o[1] = b; o[2] = c; o[3] = d;
  } else {
    o[0] = d; o[1] = c; o[2] = b; o[3] = a;
  }
}
void canon_improper3(tagint c, tagint p, tagint q, tagint r, tagint *o)
{
  tagint s[3] = {p, q, r};
  std::sort(s, s + 3);
  o[0] = c;
  o[1] = s[0];
  o[2] = s[1];
  o[3] = s[2];
}
}    // namespace

/* ----------------------------------------------------------------------
   unit mol | unit i_name
------------------------------------------------------------------------- */

void FixBondKinetic::unit_parse(int &iarg, int narg, char **arg)
{
  if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix bond/kinetic unit", error);
  if (unit_src) error->all(FLERR, iarg, "Fix bond/kinetic unit is given twice");
  if (strcmp(arg[iarg + 1], "mol") == 0) {
    unit_src = 1;
  } else if (utils::strmatch(arg[iarg + 1], "^i_")) {
    unit_src = 2;
    unit_name = utils::strdup(arg[iarg + 1] + 2);
  } else
    error->all(FLERR, iarg + 1,
               "Fix bond/kinetic unit takes mol or a custom integer vector i_name, not {}",
               arg[iarg + 1]);
  iarg += 2;
  if (iarg + 1 < narg && strcmp(arg[iarg], "maxatoms") == 0) {
    uterm_maxatoms = utils::inumeric(FLERR, arg[iarg + 1], false, lmp);
    if (uterm_maxatoms < 2)
      error->all(FLERR, iarg + 1, "Fix bond/kinetic unit maxatoms must be at least 2");
    iarg += 2;
  }
}

tagint FixBondKinetic::unit_of(int slot) const
{
  if (unit_src == 1) return atom->molecule[slot];
  return (tagint) atom->ivector[unit_index][slot];
}

tagint FixBondKinetic::unit_of_tag(tagint t) const
{
  const int m = atom->map(t);
  if (m < 0) return -1;
  return unit_of(m);
}

int FixBondKinetic::bond_ctx(tagint a, tagint b) const
{
  if (!unit_on) return CTX_ANY;
  const tagint ua = unit_of_tag(a), ub = unit_of_tag(b);
  if (ua < 0 || ub < 0) return CTX_ANY;
  // unit 0 is no unit: a bond with such an end is never inside a unit
  return unit_ctx(ua, ub);
}

/* ----------------------------------------------------------------------
   termtype KIND T a1 a2 a3 [a4] [ctx], kept as text until init, when the
   type labels are known
------------------------------------------------------------------------- */

void FixBondKinetic::termtype_parse(int &iarg, int narg, char **arg)
{
  if (iarg + 6 > narg) utils::missing_cmd_args(FLERR, "fix bond/kinetic termtype", error);
  int k;
  if (strcmp(arg[iarg + 1], "angle") == 0) k = TK_ANGLE;
  else if (strcmp(arg[iarg + 1], "dihedral") == 0) k = TK_DIHEDRAL;
  else if (strcmp(arg[iarg + 1], "improper") == 0) k = TK_IMPROPER;
  else
    error->all(FLERR, iarg + 1,
               "Fix bond/kinetic termtype takes angle, dihedral or improper, not {}",
               arg[iarg + 1]);
  const int na = (k == TK_ANGLE) ? 3 : 4;
  if (iarg + 3 + na > narg) utils::missing_cmd_args(FLERR, "fix bond/kinetic termtype", error);
  std::array<std::string, 7> a;
  a[0] = arg[iarg + 1];
  a[1] = arg[iarg + 2];
  for (int q = 0; q < na; q++) a[2 + q] = arg[iarg + 3 + q];
  int next = iarg + 3 + na;
  a[6] = "any";
  if (next < narg) {
    const char *c = arg[next];
    if (strcmp(c, "any") == 0 || strcmp(c, "intra") == 0 || strcmp(c, "inter") == 0 ||
        strcmp(c, "open") == 0 || strcmp(c, "closed") == 0) {
      a[6] = c;
      next++;
    }
  }
  ttab_args.push_back(a);
  iarg = next;
}

void FixBondKinetic::termtype_init()
{
  ttab.clear();
  uterm_on = false;
  for (int k = 0; k < 3; k++) ttab_kind[k] = uterm_kind[k] = false;
  const int ntypes_k[3] = {atom->nangletypes, atom->ndihedraltypes, atom->nimpropertypes};
  for (const auto &a : ttab_args) {
    TermTypeEntry e;
    e.kind = (a[0] == "angle") ? TK_ANGLE : (a[0] == "dihedral") ? TK_DIHEDRAL : TK_IMPROPER;
    const int kt = (e.kind == TK_ANGLE) ? Atom::ANGLE
        : (e.kind == TK_DIHEDRAL)        ? Atom::DIHEDRAL
                                         : Atom::IMPROPER;
    e.type = utils::expand_type_int(FLERR, a[1], kt, lmp);
    if (e.type < 1 || e.type > ntypes_k[e.kind])
      error->all(FLERR, Error::NOLASTLINE, "Fix bond/kinetic termtype {} type {} is out of range",
                 a[0], a[1]);
    const int na = (e.kind == TK_ANGLE) ? 3 : 4;
    for (int q = 0; q < 4; q++) e.at[q] = 0;
    for (int q = 0; q < na; q++) {
      if (a[2 + q] == "*") continue;
      e.at[q] = utils::expand_type_int(FLERR, a[2 + q], Atom::ATOM, lmp);
      if (e.at[q] < 1 || e.at[q] > atom->ntypes)
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic termtype {} {}: atom type {} is out of range", a[0], a[1],
                   a[2 + q]);
    }
    e.ctx = CTX_ANY;
    for (int c = 0; c < 5; c++)
      if (a[6] == ctxname[c]) e.ctx = c;
    if (e.ctx != CTX_ANY && !unit_on)
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic termtype {} {} names the context {}, which needs a unit: "
                 "add unit mol or unit i_name",
                 a[0], a[1], a[6]);
    const bool styled = (e.kind == TK_ANGLE)   ? force->angle != nullptr
        : (e.kind == TK_DIHEDRAL)              ? force->dihedral != nullptr
                                               : force->improper != nullptr;
    if (!styled)
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic termtype {} is given, but the model defines no {}_style",
                 a[0], a[0]);
    ttab_kind[e.kind] = true;
    if (e.ctx == CTX_OPEN || e.ctx == CTX_CLOSED) {
      uterm_kind[e.kind] = true;
      uterm_on = true;
    }
    ttab.push_back(e);
  }
  if (!ttab.empty() && tc_on)
    error->all(FLERR, Error::NOLASTLINE,
               "Fix bond/kinetic termtype cannot be combined with newtype: a "
               "term type that depends on atom types would change when a bead is retyped, "
               "which the term store does not follow");
}

/* ----------------------------------------------------------------------
   the first entry of kind k matching the atom types of a path, in order
   (either direction for angles and dihedrals, the centre first and the
   other three in any order for impropers) and the context.  0: none
------------------------------------------------------------------------- */

int FixBondKinetic::ttab_lookup(int k, const int *t, int ctx) const
{
  auto eq = [](int want, int have) { return want == 0 || want == have; };
  for (const TermTypeEntry &e : ttab) {
    if (e.kind != k) continue;
    // an open or closed lookup (a unit term) reads only entries of that
    // state, so an entry of ctx any never hides them
    if (ctx == CTX_OPEN || ctx == CTX_CLOSED) {
      if (e.ctx != ctx) continue;
    } else if (e.ctx != CTX_ANY && e.ctx != ctx)
      continue;
    bool m = false;
    if (k == TK_ANGLE) {
      m = (eq(e.at[0], t[0]) && eq(e.at[1], t[1]) && eq(e.at[2], t[2])) ||
          (eq(e.at[0], t[2]) && eq(e.at[1], t[1]) && eq(e.at[2], t[0]));
    } else if (k == TK_DIHEDRAL) {
      m = (eq(e.at[0], t[0]) && eq(e.at[1], t[1]) && eq(e.at[2], t[2]) && eq(e.at[3], t[3])) ||
          (eq(e.at[0], t[3]) && eq(e.at[1], t[2]) && eq(e.at[2], t[1]) && eq(e.at[3], t[0]));
    } else {
      if (!eq(e.at[0], t[0])) continue;
      int p[3] = {1, 2, 3};
      do {
        if (eq(e.at[1], t[p[0]]) && eq(e.at[2], t[p[1]]) && eq(e.at[3], t[p[2]])) m = true;
      } while (!m && std::next_permutation(p, p + 3));
    }
    if (m) return e.type;
  }
  return 0;
}

/* ----------------------------------------------------------------------
   the type of a carried term through managed bonds, from its path in path
   order (the centre first for an improper) and the bond types of its
   bonds in path order.  The table first, then the declarations.  skip:
   an atom of the path is not on this rank (not strict)
------------------------------------------------------------------------- */

int FixBondKinetic::term_resolve(int k, const tagint *path, int b1, int b2, int b3,
                                 bool strict, bool &skip)
{
  skip = false;
  const int na = (k == TK_ANGLE) ? 3 : 4;
  if (ttab_kind[k]) {
    int t[4] = {0, 0, 0, 0};
    for (int q = 0; q < na; q++) {
      const int m = atom->map(path[q]);
      if (m < 0) {
        if (strict) {
          tm_missing = true;
          tm_missing_tag = path[q];
          term_missing_error("the type of a term");
        }
        skip = true;
        return 0;
      }
      t[q] = atom->type[m];
    }
    // the context of the term: its managed bonds all intra, all inter, or
    // mixed.  The bonds in path order: an angle x-c-y has (x,c) (c,y), a
    // dihedral a-b-c-d (a,b) (b,c) (c,d), an improper the centre with each
    int ctx = CTX_ANY;
    if (unit_on) {
      const int bts[3] = {b1, b2, b3};
      bool intra = false, inter = false;
      for (int q = 0; q < na - 1; q++) {
        if (bts[q] <= 0 || !managed_btype[bts[q]]) continue;
        const tagint u = (k == TK_IMPROPER) ? path[0] : path[q];
        const tagint v = (k == TK_IMPROPER) ? path[q + 1] : path[q + 1];
        const int c = bond_ctx(u, v);
        if (c == CTX_INTRA) intra = true;
        else if (c == CTX_INTER) inter = true;
      }
      ctx = (intra && inter) ? CTX_MIXED : intra ? CTX_INTRA : inter ? CTX_INTER : CTX_ANY;
    }
    const int T = ttab_lookup(k, t, ctx);
    if (T > 0) return T;
  }
  const int T = term_type_of(k, b1, b2, b3);
  if (T == TT_BYTYPE) {
    // the message names the path; every rank that meets it stops
    std::string types;
    for (int q = 0; q < na; q++) {
      const int m = atom->map(path[q]);
      types += (q ? " " : "") + (m >= 0 ? std::to_string(atom->type[m]) : std::string("?"));
    }
    error->one(FLERR, Error::NOLASTLINE,
               "Fix bond/kinetic: a {} through atoms {} {} {}{} (atom types {}) rests on a bond "
               "type declared {} bytype, and no termtype entry matches it.  Add termtype {} T "
               "{} with the context of its managed bonds",
               kname[k], path[0], path[1], path[2],
               na == 4 ? " " + std::to_string(path[3]) : std::string(), types, kname[k],
               kname[k], types);
  }
  return T;
}

/* ----------------------------------------------------------------------
   unit terms: the open and the closed type of a path with no managed bond
   whose atoms lie in one unit.  false when the path is not a unit term: no
   open or closed entry matches it, or both give one type
------------------------------------------------------------------------- */

bool FixBondKinetic::unit_term_types(int k, const tagint *path, int &topen, int &tclosed)
{
  const int na = (k == TK_ANGLE) ? 3 : 4;
  int t[4] = {0, 0, 0, 0};
  for (int q = 0; q < na; q++) {
    const int m = atom->map(path[q]);
    if (m < 0) return false;
    t[q] = atom->type[m];
  }
  topen = ttab_lookup(k, t, CTX_OPEN);
  tclosed = ttab_lookup(k, t, CTX_CLOSED);
  if (topen == tclosed) return false;
  if (topen == 0 || tclosed == 0)
    error->one(FLERR, Error::NOLASTLINE,
               "Fix bond/kinetic termtype: the unit {} through atoms {} {} {}{} has a type when "
               "its unit is {} and none when it is {}.  Give it both an open and a closed entry",
               kname[k], path[0], path[1], path[2],
               na == 4 ? " " + std::to_string(path[3]) : std::string(),
               topen ? "open" : "closed", topen ? "closed" : "open");
  return true;
}

/* ----------------------------------------------------------------------
   the unit terms of the unit of atom seed, in a view of the graph, each
   with the type of the unit's state in that view.  The unit's atoms are
   found by walking bonds that stay inside the unit
------------------------------------------------------------------------- */

void FixBondKinetic::unit_collect(int view, int nedit, const TermEdit *ed, tagint seed,
                                  tagint seed2, std::vector<TermKey> &out,
                                  std::set<tagint> *visited, bool setup, bool strict)
{
  if (!uterm_on) return;
  // every atom of the unit must be held, owned or ghost: a unit term typed
  // from part of its unit would take the wrong state.  A rank that owns an
  // atom of the unit and cannot walk it whole stops the run.  A rank that
  // owns none of it stores none of its terms and skips it: the edge of its
  // ghost shell can cut any unit.  At setup a unit that cannot be walked
  // whole is left out of the check, as a unit past maxatoms is; an event on
  // it stops on its owner
  // strict (the event's own energy, term_delta): the rank that counts or
  // decides an event must walk its unit whole whether or not it owns an
  // atom of it, or dU would leave out the unit terms
  const tagint U = unit_of_tag(seed);
  if (U == 0) return;    // no unit
  if (U < 0) {           // the seed is not held: this rank owns none of it
    if (strict) unit_missing_error(-1, seed);
    return;
  }
  // the setup check skips, on every rank, the units unit_activity_init()
  // marks: too large to walk, or unable ever to close or open
  if (in_setup_check) {
    if (unit_skipped(U)) return;
    setup = true;
  }
  std::map<tagint, std::vector<std::pair<tagint, int>>> nb;
  std::vector<tagint> todo{seed};
  if (seed2 > 0 && seed2 != seed && unit_of_tag(seed2) == U) todo.push_back(seed2);
  std::vector<std::pair<tagint, int>> v;
  tagint missing = 0;
  while (!todo.empty() && !missing) {
    const tagint t = todo.back();
    todo.pop_back();
    if (nb.count(t)) continue;
    if (!term_nbrs(t, view, nedit, ed, v)) {
      missing = tm_missing_tag ? tm_missing_tag : t;
      break;
    }
    std::vector<std::pair<tagint, int>> in;
    for (const auto &p : v) {
      const tagint u = unit_of_tag(p.first);
      if (u < 0) {
        missing = p.first;
        break;
      }
      if (u != U) continue;
      in.push_back(p);
      if (!nb.count(p.first)) todo.push_back(p.first);
    }
    if (missing) break;
    nb[t] = in;
    if ((int) nb.size() > uterm_maxatoms)
      error->one(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic: unit {} holds more than {} atoms.  With open and closed "
                 "termtype entries the fix walks a unit whole at every event on one of its "
                 "own bonds.  Give each repeat unit its own unit number (unit i_name), mark "
                 "atoms in no unit with 0, or raise the limit with unit ... maxatoms N",
                 U, uterm_maxatoms);
  }
  if (visited)
    for (const auto &a : nb) visited->insert(a.first);
  // a rank that owns an atom of the unit must hold all of it, at setup and
  // at every event: it stores terms of the unit and must see every bond that
  // closes or opens it
  if (missing) {
    if (strict || unit_owned(U)) unit_missing_error(U, missing);
    return;
  }
  bool closed = false;
  for (const auto &a : nb)
    for (const auto &p : a.second)
      if (managed_btype[p.second]) closed = true;

  auto push = [&](int k, const tagint *path) {
    int to, tcl;
    if (!unit_term_types(k, path, to, tcl)) return;
    TermKey key;
    key.kind = k;
    if (k == TK_ANGLE) canon_angle3(path[0], path[1], path[2], key.a);
    else if (k == TK_DIHEDRAL) canon_dihedral3(path[0], path[1], path[2], path[3], key.a);
    else canon_improper3(path[0], path[1], path[2], path[3], key.a);
    key.type = closed ? tcl : to;
    out.push_back(key);
  };
  for (const auto &a : nb) {
    const tagint c = a.first;
    const auto &nc = a.second;
    if (uterm_kind[TK_ANGLE] || uterm_kind[TK_IMPROPER]) {
      std::vector<tagint> un;
      for (const auto &p : nc)
        if (!managed_btype[p.second]) un.push_back(p.first);
      if (uterm_kind[TK_ANGLE])
        for (size_t i = 0; i < un.size(); i++)
          for (size_t j = i + 1; j < un.size(); j++) {
            const tagint path[3] = {un[i], c, un[j]};
            push(TK_ANGLE, path);
          }
      if (uterm_kind[TK_IMPROPER])
        for (size_t i = 0; i < un.size(); i++)
          for (size_t j = i + 1; j < un.size(); j++)
            for (size_t l = j + 1; l < un.size(); l++) {
              const tagint path[4] = {c, un[i], un[j], un[l]};
              push(TK_IMPROPER, path);
            }
    }
    if (uterm_kind[TK_DIHEDRAL]) {
      // each middle bond c-d once, c < d
      for (const auto &pd : nc) {
        const tagint d = pd.first;
        if (d < c || managed_btype[pd.second]) continue;
        const auto &nd = nb[d];
        for (const auto &px : nc) {
          if (px.first == d || managed_btype[px.second]) continue;
          for (const auto &py : nd) {
            if (py.first == c || py.first == px.first || managed_btype[py.second]) continue;
            const tagint path[4] = {px.first, c, d, py.first};
            push(TK_DIHEDRAL, path);
          }
        }
      }
    }
  }
}

/* ----------------------------------------------------------------------
   the energy of the pairs whose special class an event changes.

   The class of a pair is its graph distance when that is 1, 2 or 3, and
   none beyond, as LAMMPS builds its special lists.  pair_du() books the
   switch of a made or broken bond's own pair as (w12 - 1) E: it takes the
   pair at full weight before.  So the effective weights here count 1-2 as
   1, and the sum below adds only what that leaves out: every pair whose
   class changes, (w'(after) - w'(before)) E at the frozen geometry, lj and
   coul apart, since single() is linear in its two factors.

   A pair whose class changes has a path of at most 3 bonds through an
   edited edge in one of the two graphs: p within a bonds of one end, q
   within b of the other, a + b <= 2.  The end nearer the edge (at most 1
   bond away) is the one whose neighbours are walked, so every list read
   is of an atom within 2 bonds of the event, the reach the term code
   already needs
------------------------------------------------------------------------- */

double FixBondKinetic::special_delta(int view, int nedit, const TermEdit *ed, int anchor)
{
  if (!sp_on || nedit == 0 || force->pair == nullptr) return 0.0;
  std::unordered_map<tagint, std::vector<tagint>> cache[2];
  std::vector<std::pair<tagint, int>> v;
  auto nbrs = [&](int g, tagint t) -> const std::vector<tagint> & {
    auto it = cache[g].find(t);
    if (it != cache[g].end()) return it->second;
    if (!term_nbrs(t, view, g ? nedit : 0, ed, v))
      term_missing_error("the 1-3 and 1-4 pairs of an event");
    std::vector<tagint> o;
    o.reserve(v.size());
    for (const auto &p : v) o.push_back(p.first);
    return cache[g].emplace(t, std::move(o)).first->second;
  };
  auto has = [](const std::vector<tagint> &l, tagint t) {
    return std::find(l.begin(), l.end(), t) != l.end();
  };
  // graph distance of far and near in graph g, 0 beyond 3
  auto dist3 = [&](int g, tagint far, tagint near) {
    const std::vector<tagint> nf = nbrs(g, far);
    if (has(nf, near)) return 1;
    const std::vector<tagint> nn = nbrs(g, near);
    for (tagint x : nf)
      if (x != near && has(nn, x)) return 2;
    for (tagint y : nn) {
      if (y == far) continue;
      const std::vector<tagint> &ny = nbrs(g, y);
      for (tagint x : nf)
        if (x != near && x != y && has(ny, x)) return 3;
    }
    return 0;
  };

  // the pairs, keyed by (low, high) tag, with the nearer end
  std::map<std::pair<tagint, tagint>, tagint> pairs;
  for (int e = 0; e < nedit; e++) {
    const tagint u = ed[e].a, w = ed[e].b;
    for (int g = 0; g < 2; g++) {
      if (!has(nbrs(g, u), w)) continue;
      // balls of radius 0, 1, 2 around each end, walking away from the edge
      std::vector<tagint> bu[3], bw[3];
      auto ball = [&](tagint s, tagint o, std::vector<tagint> *b) {
        b[0] = {s};
        for (tagint x : nbrs(g, s))
          if (x != o) b[1].push_back(x);
        for (tagint x : b[1])
          for (tagint y : nbrs(g, x))
            if (y != s && y != o) b[2].push_back(y);
      };
      ball(u, w, bu);
      ball(w, u, bw);
      for (int a = 0; a <= 2; a++)
        for (int b = 0; a + b <= 2; b++)
          for (tagint p : bu[a])
            for (tagint q : bw[b]) {
              if (p == q) continue;
              const tagint near = (a <= b) ? p : q;
              pairs.emplace(std::make_pair(MIN(p, q), MAX(p, q)), near);
            }
    }
  }

  double du = 0.0;
  int *type = atom->type;
  double **x = atom->x;
  for (const auto &pq : pairs) {
    const tagint near = pq.second;
    const tagint far = (pq.first.first == near) ? pq.first.second : pq.first.first;
    const int c0 = dist3(0, far, near), c1 = dist3(1, far, near);
    if (c0 == c1) continue;
    const double dwl = sp_wl[c1] - sp_wl[c0], dwc = sp_wc[c1] - sp_wc[c0];
    if (dwl == 0.0 && dwc == 0.0) continue;
    const int mn = atom->map(near), mf = atom->map(far);
    if (mn < 0 || mf < 0) {
      tm_missing = true;
      tm_missing_tag = (mn < 0) ? near : far;
      term_missing_error("the 1-3 and 1-4 pairs of an event");
    }
    const int sn = domain->closest_image(anchor, mn);
    const int sf = domain->closest_image(sn, mf);
    const double dx = x[sn][0] - x[sf][0], dy = x[sn][1] - x[sf][1], dz = x[sn][2] - x[sf][2];
    const double rsq = dx * dx + dy * dy + dz * dz;
    if (rsq >= force->pair->cutsq[type[sn]][type[sf]]) continue;
    // pair_du books the 1-2 class against no class, so class 1 counts as
    // class 0 here.  The energy of each class is computed apart:
    // single() is affine, not linear, in its factors for the coul/long
    // and coul/dsf styles
    du += pair_energy_class(sn, sf, type[sn], type[sf], rsq, c1 == 1 ? 0 : c1) -
        pair_energy_class(sn, sf, type[sn], type[sf], rsq, c0 == 1 ? 0 : c0);
  }
  return du;
}

/* ----------------------------------------------------------------------
   neigh_modify exclude, as NPair::exclusion() reads it
------------------------------------------------------------------------- */

bool FixBondKinetic::pair_excluded(int i, int j) const
{
  if (!neighbor->exclude) return false;
  const int *type = atom->type, *mask = atom->mask;
  if (neighbor->nex_type && neighbor->ex_type[type[i]][type[j]]) return true;
  for (int m = 0; m < neighbor->nex_group; m++) {
    if ((mask[i] & neighbor->ex1_bit[m]) && (mask[j] & neighbor->ex2_bit[m])) return true;
    if ((mask[i] & neighbor->ex2_bit[m]) && (mask[j] & neighbor->ex1_bit[m])) return true;
  }
  if (neighbor->nex_mol) {
    const tagint *mol = atom->molecule;
    for (int m = 0; m < neighbor->nex_mol; m++) {
      if (!(mask[i] & neighbor->ex_mol_bit[m]) || !(mask[j] & neighbor->ex_mol_bit[m]))
        continue;
      if (neighbor->ex_mol_intra[m] ? mol[i] == mol[j] : mol[i] != mol[j]) return true;
    }
  }
  return false;
}

/* ----------------------------------------------------------------------
   the pair energy LAMMPS computes for a pair of special class c, 0 for
   none: zero for an excluded pair and for a class whose weights leave the
   pair out of the lists (special_flag 0), else single() at its weights
------------------------------------------------------------------------- */

double FixBondKinetic::pair_energy_class(int i, int j, int itype, int jtype, double rsq, int c)
{
  if (force->pair == nullptr || pair_excluded(i, j)) return 0.0;
  if (rsq >= force->pair->cutsq[itype][jtype]) return 0.0;
  double fl = 1.0, fc = 1.0;
  if (c >= 1 && c <= 3) {
    if (neighbor->special_flag[c] == 0) return 0.0;
    fl = force->special_lj[c];
    fc = force->special_coul[c];
  }
  double ff;
  return force->pair->single(i, j, itype, jtype, rsq, fc, fl, ff);
}

/* ----------------------------------------------------------------------
   the units the setup check skips, the same on every rank: those past
   maxatoms (an event that closes or opens one stops the run), and those
   with no atom that has a managed bond or is of a type a rule names, which
   no event can close or open
------------------------------------------------------------------------- */

void FixBondKinetic::unit_activity_init()
{
  uterm_skip.clear();
  if (!uterm_on) return;
  const int nt = atom->ntypes, nlocal = atom->nlocal;
  std::vector<char> named(nt + 1, 0);
  auto name = [&](int t) {
    if (t >= 1 && t <= nt) named[t] = 1;
  };
  for (const Channel &ch : channels) {
    name(ch.itype);
    name(ch.jtype);
    name(ch.ktype);
    name(ch.keeper);
    for (const auto &e : ch.allow) {
      name(e[0]);
      name(e[1]);
    }
  }
  // per unit present on this rank: its owned atoms, and whether one of them
  // holds a managed bond or is of a named type.  Gathered over the units
  // present, so memory follows their number, not their largest number
  std::map<tagint, std::pair<int, int>> loc;
  for (int i = 0; i < nlocal; i++) {
    const tagint u = unit_of(i);
    if (u <= 0) continue;
    auto &e = loc[u];
    e.first++;
    bool a = named[atom->type[i]];
    for (int q = 0; q < npartner[i] && !a; q++)
      if (managed_btype[partner_btype[i][q]]) a = true;
    if (a) e.second = 1;
  }
  std::vector<tagint> lu;
  std::vector<int> lc, la;
  for (const auto &kv : loc) {
    lu.push_back(kv.first);
    lc.push_back(kv.second.first);
    la.push_back(kv.second.second);
  }
  const int n = (int) lu.size(), np = comm->nprocs;
  std::vector<int> cnt(np), dsp(np);
  MPI_Allgather(&n, 1, MPI_INT, cnt.data(), 1, MPI_INT, world);
  int tot = 0;
  for (int r = 0; r < np; r++) {
    dsp[r] = tot;
    tot += cnt[r];
  }
  std::vector<tagint> gu(MAX(tot, 1));
  std::vector<int> gc(MAX(tot, 1)), ga(MAX(tot, 1));
  MPI_Allgatherv(lu.data(), n, MPI_LMP_TAGINT, gu.data(), cnt.data(), dsp.data(),
                 MPI_LMP_TAGINT, world);
  MPI_Allgatherv(lc.data(), n, MPI_INT, gc.data(), cnt.data(), dsp.data(), MPI_INT, world);
  MPI_Allgatherv(la.data(), n, MPI_INT, ga.data(), cnt.data(), dsp.data(), MPI_INT, world);
  std::unordered_map<tagint, std::pair<int, int>> g;
  for (int q = 0; q < tot; q++) {
    auto &e = g[gu[q]];
    e.first += gc[q];
    e.second = e.second || ga[q];
  }
  for (const auto &kv : g)
    if (kv.second.first > uterm_maxatoms || !kv.second.second) uterm_skip.insert(kv.first);
}

bool FixBondKinetic::unit_owned(tagint unit) const
{
  for (int i = 0; i < atom->nlocal; i++)
    if (unit_of(i) == unit) return true;
  return false;
}

void FixBondKinetic::unit_missing_error(tagint unit, tagint missing)
{
  error->one(FLERR, Error::NOLASTLINE,
             "Fix bond/kinetic needs every atom of unit {} on this rank, owned or ghost, to "
             "type its open and closed terms at step {}: atom {} is not held.  The "
             "communication cutoff must reach across a whole unit from every atom of an "
             "event; use comm_modify cutoff",
             unit, update->ntimestep, missing);
}

/* ----------------------------------------------------------------------
   special_bonds setup: the effective weights, and whether the walk is
   needed
------------------------------------------------------------------------- */

void FixBondKinetic::special_init()
{
  const double *wl = force->special_lj, *wc = force->special_coul;
  const bool q = atom->q_flag;
  sp_on = force->pair != nullptr &&
      (wl[2] != 1.0 || wl[3] != 1.0 || (q && (wc[2] != 1.0 || wc[3] != 1.0)));
  // a pair with both weights exactly zero is left out of neighbor lists
  sp_walk = (wl[2] == 0.0 && wc[2] == 0.0) || (wl[3] == 0.0 && wc[3] == 0.0);
  sp_wl[0] = sp_wl[1] = 1.0;
  sp_wl[2] = wl[2];
  sp_wl[3] = wl[3];
  sp_wc[0] = sp_wc[1] = 1.0;
  sp_wc[2] = q ? wc[2] : 1.0;
  sp_wc[3] = q ? wc[3] : 1.0;
  if ((sp_on || sp_walk) && neighbor->includegroup)
    error->all(FLERR, Error::NOLASTLINE,
               "Fix bond/kinetic with 1-3 or 1-4 special_bonds weights other than 1 cannot "
               "use neigh_modify include");
  if (sp_on && (force->special_angle || force->special_dihedral))
    error->all(FLERR, Error::NOLASTLINE,
               "Fix bond/kinetic with 1-3 or 1-4 special_bonds weights other than 1 cannot use "
               "special_bonds angle yes or dihedral yes: the fix reads the special class of a "
               "pair from the bonds alone, as it rebuilds the special lists");
}

/* ----------------------------------------------------------------------
   molecule labels, the smallest tag of each connected piece of the bond
   graph (all bond types, the live managed lists), spread with forward and
   reverse communication until no label changes
------------------------------------------------------------------------- */

void FixBondKinetic::mol_label()
{
  if (!mol_on) return;
  const int nlocal = atom->nlocal;
  const int nall = nlocal + atom->nghost;
  tagint *tag = atom->tag;
  mol_lab.resize(nall);
  for (int i = 0; i < nall; i++) mol_lab[i] = tag[i];
  // the neighbours of an atom: unmanaged bonds from the window-start
  // lists, managed ones from the live lists
  auto relax = [&]() {
    bool any = false;
    bool changed = true;
    while (changed) {
      changed = false;
      for (int i = 0; i < nall; i++) {
        auto touch = [&](tagint pt) {
          const int m = atom->map(pt);
          if (m < 0) return;
          if (mol_lab[m] < mol_lab[i]) {
            mol_lab[i] = mol_lab[m];
            changed = true;
          } else if (mol_lab[i] < mol_lab[m]) {
            mol_lab[m] = mol_lab[i];
            changed = true;
          }
        };
        for (int p = 0; p < npartner[i]; p++)
          if (!managed_btype[partner_btype[i][p]]) touch(partner_tag[i][p]);
        for (int p = 0; p < live_np[i]; p++) touch(live_tag[i][p]);
      }
      // every image of an atom takes the smallest label of any of them
      for (int i = 0; i < nall; i++) {
        const int m = atom->map(tag[i]);
        if (m >= 0 && m != i) {
          const tagint l = MIN(mol_lab[i], mol_lab[m]);
          if (mol_lab[i] != l || mol_lab[m] != l) changed = true;
          mol_lab[i] = mol_lab[m] = l;
        }
      }
      any = any || changed;
    }
    return any;
  };
  while (true) {
    int mine = relax() ? 1 : 0;
    commflag = 20;
    comm->reverse_comm(this);
    comm->forward_comm(this);
    commflag = 0;
    mine = (relax() || mine) ? 1 : 0;
    int all = 0;
    MPI_Allreduce(&mine, &all, 1, MPI_INT, MPI_MAX, world);
    if (!all || comm->nprocs == 1) break;
  }
}

bool FixBondKinetic::mol_ok(const Channel &ch, int sa, int sc) const
{
  if (ch.molfilt == MOL_ANY) return true;
  const bool same = mol_lab[sa] == mol_lab[sc];
  return (ch.molfilt == MOL_SAME) ? same : !same;
}

bool FixBondKinetic::class_ok(const Channel &ch, int ctx_rm, int ctx_mk) const
{
  if (ch.cls_from != CTX_ANY && ch.cls_from != ctx_rm) return false;
  if (ch.cls_to != CTX_ANY && ch.cls_to != ctx_mk) return false;
  return true;
}

/* ----------------------------------------------------------------------
   init() of everything above
------------------------------------------------------------------------- */

void FixBondKinetic::graph_init()
{
  unit_on = false;
  if (unit_src == 1) {
    if (!atom->molecule_flag)
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic unit mol needs an atom style with molecule IDs");
    unit_on = true;
  } else if (unit_src == 2) {
    int flag, cols, ghost;
    unit_index = atom->find_custom_ghost(unit_name, flag, cols, ghost);
    if (unit_index < 0 || flag != 0 || cols != 0)
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic unit i_{} is not a custom integer vector of fix "
                 "property/atom",
                 unit_name);
    // the context of a bond reads the unit of both ends, one of them often
    // a ghost
    if (!ghost)
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic unit i_{} needs fix property/atom with ghost yes: the "
                 "unit of a ghost atom decides whether a bond is inside one unit",
                 unit_name);
    unit_on = true;
  }
  // a negative unit number is refused: -1 marks an atom this rank does not
  // hold.  0 is no unit
  if (unit_on) {
    int bad = 0;
    tagint badtag = 0, badunit = 0;
    for (int i = 0; i < atom->nlocal; i++)
      if (unit_of(i) < 0) {
        bad = 1;
        badtag = atom->tag[i];
        badunit = unit_of(i);
        break;
      }
    int anybad = 0;
    MPI_Allreduce(&bad, &anybad, 1, MPI_INT, MPI_MAX, world);
    if (anybad) {
      if (bad)
        error->one(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic unit: atom {} has unit {}.  Unit numbers are 0 (no "
                   "unit) or positive",
                   badtag, badunit);
      MPI_Barrier(world);
      error->all(FLERR, Error::NOLASTLINE, "Fix bond/kinetic unit: a negative unit number");
    }
  }
  mol_on = false;
  for (const Channel &ch : channels) {
    if (ch.cls_from != CTX_ANY || ch.cls_to != CTX_ANY) {
      if (!unit_on)
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic exch class needs a unit: add unit mol or unit i_name");
      // an event of class (F, T) has its reverse in class (T, F).  In mode
      // equilibrium the reverse must be admitted by the same rule, so a
      // rule's class must be its own reverse there
      if (mode == MODE_EQUIL && ch.cls_from != ch.cls_to)
        error->all(FLERR, Error::NOLASTLINE,
                   "Fix bond/kinetic mode equilibrium: exch class {} {} is not its own "
                   "reverse (the reverse of an event of this class is of class {} {}), and in "
                   "this mode the reverse of every move must be admitted by its rule.  Use "
                   "class inter inter or intra intra here, or mode metropolis with a rule for "
                   "each direction",
                   ctxname[ch.cls_from], ctxname[ch.cls_to], ctxname[ch.cls_to],
                   ctxname[ch.cls_from]);
    }
    if (ch.molfilt != MOL_ANY) mol_on = true;
  }
  if (mode == MODE_METROPOLIS && comm->me == 0) {
    for (int q = 0; q < (int) channels.size(); q++) {
      const Channel &ch = channels[q];
      if (ch.ctype != CHAN_EXCH || ch.cls_from == ch.cls_to) continue;
      bool rev = false;
      for (const Channel &o : channels)
        // the reverse of an exchange has the departing atom as its attacker,
        // whose type the rule does not fix, so the attacker type is not
        // compared
        if (o.ctype == CHAN_EXCH && o.btype == ch.btype &&
            o.keeper == ch.keeper && (o.cls_from == ch.cls_to || o.cls_from == CTX_ANY) &&
            (o.cls_to == ch.cls_from || o.cls_to == CTX_ANY))
          rev = true;
      if (!rev)
        error->warning(FLERR,
                       "Fix bond/kinetic exch rule {} of class {} {} has no rule for the "
                       "reverse class {} {}, so its events cannot be undone and mode "
                       "metropolis does not keep detailed balance for them",
                       q, ctxname[ch.cls_from], ctxname[ch.cls_to], ctxname[ch.cls_to],
                       ctxname[ch.cls_from]);
    }
  }
  if (mol_on) {
    if (mode == MODE_EQUIL)
      error->all(FLERR, Error::NOLASTLINE,
                 "Fix bond/kinetic mode equilibrium cannot take molecule same or diff: an "
                 "exchange inside one molecule can cut it in two (a backbite that closes a "
                 "ring), and its reverse is then between two molecules, so the filter does "
                 "not admit the reverse of every move");
    if (mode == MODE_METROPOLIS && comm->me == 0)
      error->warning(FLERR,
                     "Fix bond/kinetic molecule same or diff with mode metropolis: an exchange "
                     "can change which molecules its atoms belong to, so the filter may not "
                     "admit the reverse of an event and detailed balance does not hold for it");
    if (solver == SOLVER_SUBCYCLE && comm->me == 0)
      error->warning(FLERR,
                     "Fix bond/kinetic molecule same or diff under solver subcycle: the "
                     "molecules are labelled at the window start, and an event later in the "
                     "window reads those labels.  Solver ssa labels again after every event");
  }
  termtype_init();
  special_init();
}
