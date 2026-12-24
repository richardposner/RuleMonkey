// Species observables whose quantity relation a count of zero satisfies
// (issue #218): `R()<1`, `R()<=1`, `R()<2`, `R()==0`, `R()>=0`.
//
// BNG2 applies a Species pattern's relation to every species
// (Observable::match), so such an observable counts the species the
// pattern does not match at all, including those holding no molecule of
// the pattern's type.  RuleMonkey counted only the complexes the pattern
// matched.  The BNG2-oracle models species_zero_count and species_zero_bind
// pin the values against BNG2's network; this pins what can be pinned
// exactly:
//
//   * the issue's static model, whose counts are read off BNG2's .net
//     groups, at session build, at sample time, and after each way the
//     session API changes the pool (add_molecules, add_species,
//     remove_species, save_state / load_state);
//   * along trajectories of the two oracle models, equalities between
//     observables that hold in every state of the pool, between
//     observables counted by the sample-time walk, by the incremental
//     tracker once per sample, and by the tracker after every event (those
//     a rate law reads) -- and, at the end of each run, the pool's own
//     complex count and a from-scratch walk.
//
//   * a rule whose rate law reads such an observable and is the only rule
//     that can fire at t=0, so its first event comes at the rate the
//     tracker seeds at session build;
//   * a relation BNGL cannot write is refused at load.
//
// Most assertions are exact: each compares integer counts in one state of
// the pool.  The seeded rate is a mean over 4000 fixed seeds held to 5
// standard errors of a closed form, and the checks that each channel of
// species_zero_count fired by t=100 could fail only with odds below e^-20
// per run (the slowest, Z2, is made 33 times on average).

#include "rulemonkey/simulator.hpp"

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace {

int g_failures = 0;

void check(bool ok, const std::string& msg) {
  if (!ok) {
    std::fprintf(stderr, "FAIL: %s\n", msg.c_str());
    ++g_failures;
  }
}

std::string num(double v) {
  char buf[64];
  std::snprintf(buf, sizeof buf, "%g", v);
  return buf;
}

using Values = std::map<std::string, double>;

Values current_values(rulemonkey::RuleMonkeySimulator& sim) {
  Values out;
  auto names = sim.observable_names();
  auto vals = sim.get_observable_values();
  for (size_t i = 0; i < names.size() && i < vals.size(); ++i)
    out[names[i]] = vals[i];
  return out;
}

Values row_values(const rulemonkey::Result& r, size_t row) {
  Values out;
  for (size_t i = 0; i < r.observable_names.size(); ++i)
    out[r.observable_names[i]] = r.observable_data[i][row];
  return out;
}

double get(const Values& v, const std::string& name) {
  auto it = v.find(name);
  if (it == v.end()) {
    std::fprintf(stderr, "FAIL: observable not found: %s\n", name.c_str());
    ++g_failures;
    return -1e300;
  }
  return it->second;
}

// lt2 R()<2, le1 R()<=1, eq0 R()==0 and lt2b R(l!+)<2 against the counts
// the pool should hold.  `n_two` complexes hold two R, `n_has_r` hold at
// least one, `n_cx` complexes in all; the static model binds every R it
// holds in an L(r!1,r!2).R.R, so two bound R is the same thing as two R.
void expect_static(const Values& v, double n_cx, double n_two, double n_has_r,
                   const std::string& where) {
  check(get(v, "lt2") == n_cx - n_two,
        where + ": lt2 should be " + num(n_cx - n_two) + " (got " + num(get(v, "lt2")) + ")");
  check(get(v, "le1") == n_cx - n_two,
        where + ": le1 should be " + num(n_cx - n_two) + " (got " + num(get(v, "le1")) + ")");
  check(get(v, "eq0") == n_cx - n_has_r,
        where + ": eq0 should be " + num(n_cx - n_has_r) + " (got " + num(get(v, "eq0")) + ")");
  check(get(v, "lt2b") == n_cx - n_two,
        where + ": lt2b should be " + num(n_cx - n_two) + " (got " + num(get(v, "lt2b")) + ")");
}

// The sampled rows of a segment, every one of them, and a full walk after
// it.  No rule changes this model's pool, so all of them read the same.
void expect_static_segment(rulemonkey::RuleMonkeySimulator& sim, double t_end, double n_cx,
                           double n_two, double n_has_r, const std::string& where) {
  auto r = sim.simulate(sim.current_time(), t_end, 2);
  for (size_t row = 0; row < r.n_times(); ++row)
    expect_static(row_values(r, row), n_cx, n_two, n_has_r,
                  where + ", sampled row " + std::to_string(row));
  expect_static(current_values(sim), n_cx, n_two, n_has_r, where + ", full walk");
  check(sim.total_complex_count() == static_cast<long>(n_cx),
        where + ": the pool should hold " + num(n_cx) + " complexes (holds " +
            std::to_string(sim.total_complex_count()) + ")");
}

// The issue's model: L(r!1,r!2).R.R 10, L(r!1,r).R 20, R 30, L(r,r) 5.
// BNG2's groups: lt2 and le1 are species 2-4, 55; eq0 is species 4, 5.
void test_static_model(const std::string& xml, const std::string& scratch) {
  rulemonkey::RuleMonkeySimulator sim(xml);
  sim.initialize(1);
  expect_static_segment(sim, 1.0, 65, 10, 60, "seeded");

  // Three free L(r,r): complexes with no R.
  sim.add_molecules("L", 3);
  expect_static_segment(sim, 2.0, 68, 10, 60, "after add_molecules(L, 3)");

  // Four free R: one R each.  Two more L.R.R: two R each.
  sim.add_species("R(l,s~p)", 4);
  sim.add_species("L(r!1,r!2).R(l!1,s~u).R(l!2,s~u)", 2);
  expect_static_segment(sim, 3.0, 74, 12, 66, "after add_species");

  // Six of the eight free L(r,r) gone.
  sim.remove_species("L(r,r)", 6);
  expect_static_segment(sim, 4.0, 68, 12, 66, "after remove_species");

  sim.save_state(scratch);
  rulemonkey::RuleMonkeySimulator restored(xml);
  restored.load_state(scratch);
  std::remove(scratch.c_str());
  expect_static_segment(restored, 5.0, 68, 12, 66, "after load_state");
}

// The last sampled row against a from-scratch walk of the same pool.  The
// tracked observables in the row come out of the tracker's tables, so this
// is the tracker checked against the walk after a whole run of events.
void expect_walk_agrees(rulemonkey::RuleMonkeySimulator& sim, const Values& last,
                        const std::string& where) {
  auto walked = current_values(sim);
  for (const auto& [name, val] : last) {
    std::string msg = where;
    msg += ": ";
    msg += name;
    msg += " sampled at the end (" + num(val) + ") should equal a full walk (" + num(walked[name]) +
           ")";
    check(walked[name] == val, msg);
  }
}

// species_zero_bind: 100 L and 100 R bind; Z is made at kz*NoLR.
//   NoR       R()<1            free L, and Z:        100 - LR + Z
//   AtMost1R  R()<=1           every complex:        200 - LR + Z
//   NoLR      L(r!1).R(l!1)<1  free L, free R, Z:    200 - 2*LR + Z
// NoR and AtMost1R are walked at sample time; NoLR is tracked and, since a
// rate law reads it, settled after every event.
void test_bind_identities(const std::string& xml) {
  for (std::uint64_t seed = 1; seed <= 3; ++seed) {
    rulemonkey::RuleMonkeySimulator sim(xml);
    sim.initialize(seed);
    auto r = sim.simulate(0.0, 4.0, 40);
    std::string const s = "bind seed " + std::to_string(seed);
    double moved = 0;
    for (size_t row = 0; row < r.n_times(); ++row) {
      auto v = row_values(r, row);
      double const lr = get(v, "LR");
      double const z = get(v, "Z_n");
      std::string const at = s + " t=" + num(r.time[row]);
      check(get(v, "NoR") == 100 - lr + z,
            at + ": NoR should be 100 - LR + Z = " + num(100 - lr + z) + " (got " +
                num(get(v, "NoR")) + ")");
      check(get(v, "AtMost1R") == 200 - lr + z,
            at + ": AtMost1R should be 200 - LR + Z = " + num(200 - lr + z) + " (got " +
                num(get(v, "AtMost1R")) + ")");
      check(get(v, "NoLR") == 200 - (2 * lr) + z,
            at + ": NoLR should be 200 - 2*LR + Z = " + num(200 - (2 * lr) + z) + " (got " +
                num(get(v, "NoLR")) + ")");
      moved += lr + z;
    }
    check(moved > 0, s + ": nothing bound and no Z was made, so nothing was tested");
    auto last = row_values(r, r.n_times() - 1);
    check(get(last, "AtMost1R") == static_cast<double>(sim.total_complex_count()),
          s + ": AtMost1R at the end should be the pool's " +
              std::to_string(sim.total_complex_count()) + " complexes (got " +
              num(get(last, "AtMost1R")) + ")");
    expect_walk_agrees(sim, last, s);
  }
}

// species_zero_count: complexes split, lose molecules, are deleted and are
// made, and rate laws read NoB and NoBb.  In every state of the pool:
//   ge0  R()>=0 is every complex, and so are NoPm (no Pm is ever bound)
//        and NoX, NoXc (there is no X);
//   lt2, le1 R()<2, R()<=1 miss only the 10 L.R.R; eq0 R()==0 misses the
//        60 complexes with an R; gt0 R()>0 and MoR are those 60;
//   NoBb B(a!+)<1 and NoAB A(b!1).B(a!1)<1 miss only the AB dimers;
//   two  B()<1 R()<2 is NoB + lt2.
// lt2, le1, eq0, ge0, gt0, NoX and NoXc are walked at sample time; NoAB and
// NoPm are tracked and settled at sample time; NoB and NoBb are tracked and
// settled after every event, since rate laws read them.
void test_count_identities(const std::string& xml) {
  for (std::uint64_t seed = 1; seed <= 3; ++seed) {
    rulemonkey::RuleMonkeySimulator sim(xml);
    sim.initialize(seed);
    auto r = sim.simulate(0.0, 100.0, 50);
    std::string const s = "count seed " + std::to_string(seed);
    for (size_t row = 0; row < r.n_times(); ++row) {
      auto v = row_values(r, row);
      std::string const at = s + " t=" + num(r.time[row]);
      double const all = get(v, "ge0");
      double const ab = get(v, "AB");
      const struct {
        const char* name;
        double want;
      } expected[] = {
          {"lt2", all - 10},
          {"le1", all - 10},
          {"eq0", all - 60},
          {"gt0", 60},
          {"MoR", 60},
          {"NoPm", all},
          {"NoX", all},
          {"NoXc", all},
          {"NoBb", all - ab},
          {"NoAB", all - ab},
          {"two", get(v, "NoB") + all - 10},
      };
      for (const auto& e : expected)
        check(get(v, e.name) == e.want, at + ": " + e.name + " should be " + num(e.want) +
                                            " (got " + num(get(v, e.name)) + ")");
    }
    auto last = row_values(r, r.n_times() - 1);
    check(get(last, "ge0") == static_cast<double>(sim.total_complex_count()),
          s + ": ge0 at the end should be the pool's " + std::to_string(sim.total_complex_count()) +
              " complexes (got " + num(get(last, "ge0")) + ")");
    check(get(last, "Z_n") > 0 && get(last, "Z2_n") > 0 && get(last, "S_n") > 0 &&
              get(last, "D_n") < 100 && get(last, "AB") < 200,
          s + ": every channel should have fired by t=100");
    // The three local-function arms fire at k times a local observable of
    // the tagged Pm, Po or Qc that is 1 for every one of them (no Pm is
    // bound; none is or holds an X), so each loses about 63 of its 100 by
    // t=100.  Po is not of X's type, and its count of 0 still passes X()<1.
    for (const char* name : {"Pm0", "Po0", "Qc0"})
      check(get(last, name) < 100, s + ": " + name + " should have fallen from 100 by t=100 (got " +
                                       num(get(last, name)) + ")");
    expect_walk_agrees(sim, last, s);
  }
}

// species_zero_seed_model: there is no R, so NoR R()<1 is every complex --
// the 10 L and each Z made so far -- and Z is made at kz*NoR.  No event has
// settled NoR before the first Z, so the first comes at the rate the tracker
// seeded at session build, 1.  10 + Z is a pure-birth process at kz = 0.1
// per complex: at t = 0.5, Z has mean 10(e^0.05 - 1) = 0.5127 and variance
// 10 e^0.05 (e^0.05 - 1) = 0.5390.  A seed that left out the zero term
// would start the rule at rate 0, and no Z would ever be made.
void test_seeded_rate(const std::string& xml) {
  rulemonkey::RuleMonkeySimulator sim(xml);
  int const n_runs = 4000;
  double const t_end = 0.5;
  double sum = 0;
  for (int seed = 1; seed <= n_runs; ++seed) {
    auto r = sim.run(rulemonkey::TimeSpec{0.0, t_end, 2}, static_cast<std::uint64_t>(seed));
    for (size_t row = 0; row < r.n_times(); ++row) {
      auto v = row_values(r, row);
      double const z = get(v, "Z_n");
      check(get(v, "NoR") == 10 + z, "seed run " + std::to_string(seed) + " t=" + num(r.time[row]) +
                                         ": NoR should be 10 + Z = " + num(10 + z) + " (got " +
                                         num(get(v, "NoR")) + ")");
    }
    sum += get(row_values(r, r.n_times() - 1), "Z_n");
  }
  double const mean = sum / n_runs;
  double const want = 10 * std::expm1(0.1 * t_end);
  double const se = std::sqrt(10 * std::exp(0.1 * t_end) * std::expm1(0.1 * t_end) / n_runs);
  check(std::fabs(mean - want) < 5 * se,
        "seeded rate: mean Z at t=" + num(t_end) + " over " + std::to_string(n_runs) +
            " runs should be " + num(want) + " +/- " + num(5 * se) + " (got " + num(mean) + ")");
}

// A relation BNGL cannot write would count nothing: `!=` is known to BNG2's
// Observable::match, but its BNGL parser rejects it.  It is refused at load.
void test_unknown_relation(const std::string& static_xml, const std::string& scratch) {
  std::ifstream const in(static_xml);
  std::stringstream buf;
  buf << in.rdbuf();
  std::string text = buf.str();
  std::string const from = R"(relation="==" quantity="0")";
  auto const at = text.find(from);
  check(at != std::string::npos, "the static model should hold an R()==0 pattern");
  if (at == std::string::npos)
    return;
  text.replace(at, from.size(), R"(relation="!=" quantity="0")");
  std::string const path = scratch + ".unknown_relation.xml";
  {
    std::ofstream out(path);
    out << text;
  }
  std::string what;
  try {
    rulemonkey::RuleMonkeySimulator sim(path);
    sim.initialize(1);
  } catch (const std::exception& e) {
    what = e.what();
  }
  std::remove(path.c_str());
  check(what.find("unknown quantity relation '!='") != std::string::npos &&
            what.find("eq0") != std::string::npos,
        "a `!=` relation on eq0 should be refused at load, naming it (got: \"" + what + "\")");
}

} // namespace

int main(int argc, char* argv[]) {
  if (argc < 6) {
    std::fprintf(stderr,
                 "usage: %s <species_zero_static_model.xml> <species_zero_seed_model.xml> "
                 "<species_zero_bind.xml> <species_zero_count.xml> <scratch state path>\n",
                 argv[0]);
    return 2;
  }
  try {
    test_static_model(argv[1], argv[5]);
    test_unknown_relation(argv[1], argv[5]);
    test_seeded_rate(argv[2]);
    test_bind_identities(argv[3]);
    test_count_identities(argv[4]);
  } catch (const std::exception& e) {
    std::fprintf(stderr, "ERROR: %s\n", e.what());
    return 2;
  }
  if (g_failures > 0) {
    std::fprintf(stderr, "\n%d assertion(s) failed\n", g_failures);
    return 1;
  }
  std::fprintf(stderr, "OK: Species observables count the complexes a zero count passes on\n");
  return 0;
}
