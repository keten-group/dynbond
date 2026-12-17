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

#ifndef LMP_DYNBOND_RATE_SOURCE_H
#define LMP_DYNBOND_RATE_SOURCE_H

// Deterministic scalar expressions and one-dimensional tables for
// fix bond/kinetic rate sources.
//
// Everything here is a pure function of the three declared inputs T, p and
// t.  Nothing reads the configuration, no random function exists, and an
// expression is compiled once and then evaluated read-only, so every rank
// that evaluates the same compiled expression at the same inputs gets the
// same number with no communication.
//
// An expression may also read live counts, which the fix supplies as global
// integers, the same on every rank: nbK, the managed bonds of bond type K,
// ncQ, the candidates of rule Q (from 0), and nc, the candidates of the
// rule the expression belongs to.  And r, the separation of the candidate
// pair at the frozen geometry of the window, which every rank holds
// identically for a pair it evaluates.
//
// The evaluator is deliberately small and self-contained rather than a
// dependency on the LEPTON package: fix bond/kinetic needs three variables
// and a dozen operations, and adding a package requirement would change the
// build configuration that the existing validation rests on.

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cctype>
#include <string>
#include <vector>

namespace LAMMPS_NS {
namespace RateSourceNS {

  // ------------------------------------------------------------------ expr

  // Compiled to reverse Polish, evaluated on a small stack.  Errors are
  // reported by returning false and filling `err`; the caller raises them
  // through the LAMMPS error object so they carry the usual context.
  class Expr {
   public:
    Expr() = default;

    bool compile(const std::string &src, std::string &err)
    {
      text = src;
      ops.clear();
      std::vector<Tok> out, stack;
      if (!tokenize(src, out, err)) return false;
      // shunting yard
      std::vector<Tok> rpn;
      for (auto &tk : out) {
        switch (tk.kind) {
          case NUM:
          case VAR: rpn.push_back(tk); break;
          case FUN: stack.push_back(tk); break;
          case COMMA:
            while (!stack.empty() && stack.back().kind != LPAR) {
              rpn.push_back(stack.back());
              stack.pop_back();
            }
            if (stack.empty()) {
              err = "misplaced comma";
              return false;
            }
            break;
          case OP:
            // pop operators that bind at least as tightly.  A prefix minus
            // on the stack has precedence PREC_NEG and is popped by * or +
            // but not by ^, which is why -2^2 is -(2^2) and 2^-1 is 2^(-1).
            while (!stack.empty() &&
                   (stack.back().kind == OP || stack.back().kind == NEG)) {
              const int pb = (stack.back().kind == NEG) ? PREC_NEG
                                                        : prec(stack.back().op);
              const int pt = prec(tk.op);
              if (pb > pt || (pb == pt && tk.op != '^')) {
                rpn.push_back(stack.back());
                stack.pop_back();
              } else
                break;
            }
            stack.push_back(tk);
            break;
          case NEG:
            // a prefix operator competes for nothing on its left
            stack.push_back(tk);
            break;
          case LPAR: stack.push_back(tk); break;
          case RPAR:
            while (!stack.empty() && stack.back().kind != LPAR) {
              rpn.push_back(stack.back());
              stack.pop_back();
            }
            if (stack.empty()) {
              err = "unbalanced parentheses";
              return false;
            }
            stack.pop_back();
            if (!stack.empty() && stack.back().kind == FUN) {
              rpn.push_back(stack.back());
              stack.pop_back();
            }
            break;
        }
      }
      while (!stack.empty()) {
        if (stack.back().kind == LPAR) {
          err = "unbalanced parentheses";
          return false;
        }
        rpn.push_back(stack.back());
        stack.pop_back();
      }
      if (rpn.empty()) {
        err = "empty expression";
        return false;
      }
      ops = rpn;
      // dry run to catch arity problems before any simulation starts
      double probe;
      if (!eval(1.0, 1.0, 1.0, probe, err)) return false;
      return true;
    }

    bool eval(double T, double p, double t, double &out, std::string &err) const
    {
      return eval(T, p, t, 1.0, nullptr, 0, nullptr, 0, -1, out, err);
    }

    // with the pair separation r of one candidate, and the cosines at its
    // ends i and j
    bool eval_r(double T, double p, double t, double r, double &out, std::string &err,
                double ci = 1.0, double cj = 1.0) const
    {
      return eval(T, p, t, r, nullptr, 0, nullptr, 0, -1, out, err, ci, cj);
    }

    // with live counts: nb[K] for K < nnb, nc[Q] for Q < nnc, self the rule
    // of the expression.  Without counts (nb, nc null) every count reads 1,
    // which is only the dry run of compile()
    bool eval(double T, double p, double t, const double *nb, int nnb, const double *nc,
              int nnc, int self, double &out, std::string &err) const
    {
      return eval(T, p, t, 1.0, nb, nnb, nc, nnc, self, out, err);
    }

    // r: the pair separation, read only by an expression that uses_r(), and
    // 1 in the dry run of compile() and wherever no candidate is at hand.
    // ci, cj: cos_i and cos_j, the same
    bool eval(double T, double p, double t, double r, const double *nb, int nnb,
              const double *nc, int nnc, int self, double &out, std::string &err,
              double ci = 1.0, double cj = 1.0) const
    {
      double st[64];
      int n = 0;
      auto push = [&](double v) -> bool {
        if (n >= 64) {
          err = "expression too deep";
          return false;
        }
        st[n++] = v;
        return true;
      };
      for (const auto &tk : ops) {
        switch (tk.kind) {
          case NUM:
            if (!push(tk.num)) return false;
            break;
          case VAR: {
            double v;
            if (tk.var <= 2) {
              v = tk.var == 0 ? T : (tk.var == 1 ? p : t);
            } else if (tk.var == V_R) {
              v = r;
            } else if (tk.var == V_CI || tk.var == V_CJ) {
              v = (tk.var == V_CI) ? ci : cj;
            } else {
              const int k = (tk.var == V_NCSELF) ? self : tk.idx;
              const double *arr = (tk.var == V_NB) ? nb : nc;
              const int lim = (tk.var == V_NB) ? nnb : nnc;
              if (!arr) {
                v = 1.0;
              } else if (k < 0 || k >= lim) {
                err = "count " + tk.name + " is not defined here";
                return false;
              } else {
                v = arr[k];
              }
            }
            if (!push(v)) return false;
            break;
          }
          case OP: {
            if (n < 2) {
              err = "operator is missing an operand";
              return false;
            }
            const double b = st[--n], a = st[--n];
            double r = 0.0;
            switch (tk.op) {
              case '+': r = a + b; break;
              case '-': r = a - b; break;
              case '*': r = a * b; break;
              case '/': r = a / b; break;
              case '^': r = std::pow(a, b); break;
              default: err = "unknown operator"; return false;
            }
            if (!push(r)) return false;
            break;
          }
          case NEG: {
            if (n < 1) {
              err = "unary minus is missing its operand";
              return false;
            }
            st[n - 1] = -st[n - 1];
            break;
          }
          case FUN: {
            const int need = (tk.fun == F_MIN || tk.fun == F_MAX) ? 2 : 1;
            if (n < need) {
              err = "function " + tk.name + " is missing an argument";
              return false;
            }
            double r = 0.0;
            if (need == 2) {
              const double b = st[--n], a = st[--n];
              r = (tk.fun == F_MIN) ? (a < b ? a : b) : (a > b ? a : b);
            } else {
              const double a = st[--n];
              switch (tk.fun) {
                case F_EXP: r = std::exp(a); break;
                case F_LOG: r = std::log(a); break;
                case F_LOG10: r = std::log10(a); break;
                case F_SQRT: r = std::sqrt(a); break;
                case F_ABS: r = std::fabs(a); break;
                case F_STEP: r = (a < 0.0) ? 0.0 : 1.0; break;
                default: err = "unknown function"; return false;
              }
            }
            if (!push(r)) return false;
            break;
          }
          default:
            err = "internal: stray token";
            return false;
        }
      }
      if (n != 1) {
        err = "expression does not reduce to a single value";
        return false;
      }
      out = st[0];
      return true;
    }

    const std::string &source() const { return text; }
    bool defined() const { return !ops.empty(); }
    // does this expression read the protocol time?  An expression that
    // does is a time protocol just as much as a t-axis table is.
    bool uses_time() const
    {
      for (const auto &tk : ops)
        if (tk.kind == VAR && tk.var == 2) return true;
      return false;
    }

    // does this expression read a live count?  And which: the bond types of
    // its nbK, the rules of its ncQ, and whether it reads the bare nc of its
    // own rule
    bool uses_counts() const
    {
      for (const auto &tk : ops)
        if (tk.kind == VAR && (tk.var == V_NB || tk.var == V_NC || tk.var == V_NCSELF))
          return true;
      return false;
    }
    // does this expression read the pair separation r?
    bool uses_r() const
    {
      for (const auto &tk : ops)
        if (tk.kind == VAR && tk.var == V_R) return true;
      return false;
    }
    // does this expression read cos_i or cos_j?
    bool uses_cos_i() const
    {
      for (const auto &tk : ops)
        if (tk.kind == VAR && tk.var == V_CI) return true;
      return false;
    }
    bool uses_cos_j() const
    {
      for (const auto &tk : ops)
        if (tk.kind == VAR && tk.var == V_CJ) return true;
      return false;
    }
    bool uses_cos() const { return uses_cos_i() || uses_cos_j(); }
    bool uses_candidates() const
    {
      for (const auto &tk : ops)
        if (tk.kind == VAR && (tk.var == V_NC || tk.var == V_NCSELF)) return true;
      return false;
    }
    void count_refs(std::vector<int> &nbk, std::vector<int> &ncq, bool &self) const
    {
      self = false;
      for (const auto &tk : ops) {
        if (tk.kind != VAR) continue;
        if (tk.var == V_NB) nbk.push_back(tk.idx);
        if (tk.var == V_NC) ncq.push_back(tk.idx);
        if (tk.var == V_NCSELF) self = true;
      }
    }

   private:
    enum Kind { NUM, VAR, OP, NEG, FUN, LPAR, RPAR, COMMA };
    // the variables: 0 = T, 1 = p, 2 = t, then the live counts
    enum { V_NB = 3, V_NC = 4, V_NCSELF = 5, V_R = 6, V_CI = 7, V_CJ = 8 };
    // prefix minus: tighter than * and /, looser than ^
    static constexpr int PREC_NEG = 3;
    enum Fun { F_EXP, F_LOG, F_LOG10, F_SQRT, F_ABS, F_STEP, F_MIN, F_MAX };
    struct Tok {
      Kind kind = NUM;
      double num = 0.0;
      int var = 0;    // 0 = T, 1 = p, 2 = t, V_NB, V_NC, V_NCSELF, V_R, V_CI, V_CJ
      int idx = 0;    // the bond type of nbK, the rule of ncQ
      char op = 0;
      Fun fun = F_EXP;
      std::string name;
    };

    static int prec(char o)
    {
      if (o == '^') return 4;
      if (o == '*' || o == '/') return 2;
      return 1;
    }

    static bool ident_char(char c)
    {
      return (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') || c == '_' ||
          (c >= '0' && c <= '9');
    }

    bool tokenize(const std::string &s, std::vector<Tok> &out, std::string &err) const
    {
      size_t i = 0;
      bool prev_value = false;    // to tell unary minus from binary
      while (i < s.size()) {
        const char c = s[i];
        if (isspace((unsigned char) c)) {
          i++;
          continue;
        }
        if ((c >= '0' && c <= '9') || c == '.') {
          char *end = nullptr;
          const double v = strtod(s.c_str() + i, &end);
          if (end == s.c_str() + i) {
            err = "malformed number";
            return false;
          }
          Tok tk;
          tk.kind = NUM;
          tk.num = v;
          out.push_back(tk);
          i = (size_t) (end - s.c_str());
          prev_value = true;
          continue;
        }
        if (ident_char(c) && !(c >= '0' && c <= '9')) {
          size_t j = i;
          while (j < s.size() && ident_char(s[j])) j++;
          const std::string w = s.substr(i, j - i);
          Tok tk;
          tk.name = w;
          // nbK and ncQ: two letters, then digits only
          auto counted = [&](const char *pre) {
            if (w.size() <= 2 || w.compare(0, 2, pre) != 0) return false;
            for (size_t q = 2; q < w.size(); q++)
              if (w[q] < '0' || w[q] > '9') return false;
            return true;
          };
          if (w == "T" || w == "p" || w == "t") {
            tk.kind = VAR;
            tk.var = (w == "T") ? 0 : (w == "p" ? 1 : 2);
            prev_value = true;
          } else if (w == "r") {
            tk.kind = VAR;
            tk.var = V_R;
            prev_value = true;
          } else if (w == "cos_i" || w == "cos_j") {
            tk.kind = VAR;
            tk.var = (w == "cos_i") ? V_CI : V_CJ;
            prev_value = true;
          } else if (w == "nc") {
            tk.kind = VAR;
            tk.var = V_NCSELF;
            prev_value = true;
          } else if (counted("nb") || counted("nc")) {
            tk.kind = VAR;
            tk.var = (w[1] == 'b') ? V_NB : V_NC;
            tk.idx = atoi(w.c_str() + 2);
            prev_value = true;
          } else if (w == "exp" || w == "log" || w == "log10" || w == "sqrt" ||
                     w == "abs" || w == "step" || w == "min" || w == "max") {
            tk.kind = FUN;
            tk.fun = (w == "exp")     ? F_EXP
                : (w == "log")        ? F_LOG
                : (w == "log10")      ? F_LOG10
                : (w == "sqrt")       ? F_SQRT
                : (w == "abs")        ? F_ABS
                : (w == "step")       ? F_STEP
                : (w == "min")        ? F_MIN
                                      : F_MAX;
            prev_value = false;
          } else {
            err = "unknown name '" + w +
                "' (only T, p, t, r, the counts nbK, ncQ and nc, and "
                "exp/log/log10/sqrt/abs/step/min/max are defined)";
            return false;
          }
          out.push_back(tk);
          i = j;
          continue;
        }
        Tok tk;
        if (c == '(') {
          tk.kind = LPAR;
          prev_value = false;
        } else if (c == ')') {
          tk.kind = RPAR;
          prev_value = true;
        } else if (c == ',') {
          tk.kind = COMMA;
          prev_value = false;
        } else if (c == '+' || c == '-' || c == '*' || c == '/' || c == '^') {
          // A sign with no value to its left is a PREFIX operator, not a
          // binary one.  Compiling it as (0 - x) would misbind it to whatever
          // preceded: 3*-2 would become 3*0 - 2.
          if (!prev_value && (c == '-' || c == '+')) {
            if (c == '+') {
              i++;    // unary plus is a no-op
              continue;
            }
            tk.kind = NEG;
          } else {
            tk.kind = OP;
            tk.op = c;
          }
          prev_value = false;
        } else {
          err = std::string("unexpected character '") + c + "'";
          return false;
        }
        out.push_back(tk);
        i++;
      }
      return true;
    }

    std::string text;
    std::vector<Tok> ops;
  };

  // ----------------------------------------------------------------- table

  // One-dimensional table with a declared axis, ordinate and unit style.
  // Interpolation is piecewise linear IN THE DECLARED ORDINATE, so a
  // lograte table interpolates log k and a rate table interpolates k.
  class Table {
   public:
    std::string axis;        // T, p or t
    std::string ordinate;    // barrier, rate, lograte, temperature, pressure
    std::string units;
    std::string path;
    uint64_t hash = 0;
    std::vector<double> x, y;

    bool load(const std::string &file, const std::string &unit_style, std::string &err)
    {
      path = file;
      FILE *fp = fopen(file.c_str(), "r");
      if (!fp) {
        err = "cannot open table file " + file;
        return false;
      }
      char line[1024];
      uint64_t h = 1469598103934665603ull;    // FNV-1a over the whole file
      std::vector<std::pair<double, double>> rows;
      int lineno = 0;
      while (fgets(line, sizeof(line), fp)) {
        lineno++;
        const size_t len = strlen(line);
        for (const char *q = line; *q; q++) {
          h ^= (unsigned char) *q;
          h *= 1099511628211ull;
        }
        // an over-long line would continue into the next fgets, and its
        // tail could then parse as a row of its own
        if (len == sizeof(line) - 1 && line[len - 1] != '\n') {
          fclose(fp);
          err = "table " + file + " line " + std::to_string(lineno) +
              " is longer than 1022 characters";
          return false;
        }
        char *cmt = strchr(line, '#');
        if (cmt) *cmt = 0;
        char k1[64], k2[64], junk[8];
        double a, b;
        if (sscanf(line, "%63s", k1) == 1 &&
            (strcmp(k1, "axis") == 0 || strcmp(k1, "ordinate") == 0 ||
             strcmp(k1, "units") == 0)) {
          // exactly one value, and only once: "axis T p" would silently keep
          // one of the two, and a repeated "axis" line the last
          if (sscanf(line, "%63s %63s %7s", k1, k2, junk) != 2) {
            fclose(fp);
            err = "table " + file + " line " + std::to_string(lineno) + ": " + k1 +
                " takes exactly one value";
            return false;
          }
          std::string *slot = (strcmp(k1, "axis") == 0)
              ? &axis
              : ((strcmp(k1, "ordinate") == 0) ? &ordinate : &units);
          if (!slot->empty()) {
            fclose(fp);
            err = "table " + file + " line " + std::to_string(lineno) + ": " + k1 +
                " is given twice (" + *slot + " then " + k2 + ")";
            return false;
          }
          *slot = k2;
          continue;
        }
        // blank (or comment-only) lines are the only thing skipped:
        // anything else that is not exactly two numbers is an error, not a
        // row to drop quietly.  A dropped row changes the interpolated
        // curve and says nothing.
        if (sscanf(line, "%7s", junk) != 1) continue;
        if (sscanf(line, "%lg %lg %7s", &a, &b, junk) != 2) {
          fclose(fp);
          err = "table " + file + " line " + std::to_string(lineno) +
              " is neither a header (axis/ordinate/units) nor exactly two numbers";
          return false;
        }
        rows.emplace_back(a, b);
      }
      fclose(fp);
      hash = h;

      if (axis.empty() || ordinate.empty() || units.empty()) {
        err = "table " + file + " needs axis, ordinate and units lines";
        return false;
      }
      if (axis != "T" && axis != "p" && axis != "t") {
        err = "table " + file + " axis must be T, p or t, got " + axis;
        return false;
      }
      if (ordinate != "barrier" && ordinate != "rate" && ordinate != "lograte" &&
          ordinate != "temperature" && ordinate != "pressure") {
        err = "table " + file +
            " ordinate must be barrier, rate, lograte, temperature or pressure, got " +
            ordinate;
        return false;
      }
      if (units != unit_style) {
        err = "table " + file + " declares units " + units + " but the run uses " +
            unit_style;
        return false;
      }
      if (rows.size() < 2) {
        err = "table " + file + " needs at least two data rows";
        return false;
      }
      for (size_t i = 0; i < rows.size(); i++) {
        if (!std::isfinite(rows[i].first) || !std::isfinite(rows[i].second)) {
          err = "table " + file + " has a nonfinite entry";
          return false;
        }
        if (i && !(rows[i].first > rows[i - 1].first)) {
          err = "table " + file + " axis values must strictly increase (row " +
              std::to_string(i + 1) + ")";
          return false;
        }
        if ((ordinate == "rate" || ordinate == "temperature") && rows[i].second < 0.0) {
          err = "table " + file + " has a negative " + ordinate + " entry";
          return false;
        }
        x.push_back(rows[i].first);
        y.push_back(rows[i].second);
      }
      return true;
    }

    // exact at knots, linear between, an error outside
    bool at(double q, double &out, std::string &err) const
    {
      if (!(q >= x.front()) || !(q <= x.back())) {
        char buf[256];
        snprintf(buf, sizeof(buf),
                 "table %s queried at %.10g, outside its range [%.10g, %.10g]; "
                 "no extrapolation is performed",
                 path.c_str(), q, x.front(), x.back());
        err = buf;
        return false;
      }
      size_t lo = 0, hi = x.size() - 1;
      while (hi - lo > 1) {
        const size_t mid = (lo + hi) / 2;
        if (q < x[mid]) hi = mid;
        else lo = mid;
      }
      if (q == x[lo]) out = y[lo];
      else if (q == x[hi]) out = y[hi];
      else {
        const double f = (q - x[lo]) / (x[hi] - x[lo]);
        out = y[lo] + f * (y[hi] - y[lo]);
      }
      return true;
    }
  };

  // ------------------------------------------------------------- container

  enum SourceKind { SRC_ARRHENIUS, SRC_BARRIER, SRC_RATE, SRC_LOGRATE };

  // One rule's or pathway's rate definition.  SRC_ARRHENIUS takes the rate
  // from the Arrhenius fields of the rule or pathway and their arithmetic
  // path.
  struct Source {
    int kind = SRC_ARRHENIUS;
    int axisvar = 0;    // for a table: 0 = T, 1 = p, 2 = t
    Expr expr;
    Table table;
    bool use_table = false;
  };

}    // namespace RateSourceNS
}    // namespace LAMMPS_NS

#endif
