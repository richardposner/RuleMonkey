// A derived parameter follows set_param whatever operators it is written
// with, or the override is refused.
//
// BNG2.pl writes a derived parameter's text into <Parameter expr=> with its
// own operators in it, and ExprTk refuses `k**2`, `!(k>1)` and `k~=1`.  The
// set_param cascade dropped the failure, so such a parameter, and every rate
// and seed amount behind it, kept the value it was loaded with, without a
// word: on this fixture `set_param("k", 3)` left `chain` at 10 for BNG2's 90,
// and a run made 19 A by t = 1 for an expected 100.
//
// The cascade now reads those operators as BNG2 does.  What still has no
// value refuses the override, naming the parameter and its expression: a text
// that does not compile, and a function that refuses its arguments (mratio),
// which was dropped the same way.  A model nobody overrides loads as before.
//
// The expected values are BNG2.pl 2.9.6's for the fixture with `k 3`.

#include "rulemonkey/simulator.hpp"

#include <cmath>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

using Sim = rulemonkey::RuleMonkeySimulator;

int g_failures = 0;

void check(bool ok, const std::string& msg) {
  if (!ok) {
    std::fprintf(stderr, "FAIL: %s\n", msg.c_str());
    ++g_failures;
  }
}

struct Expected {
  const char* name;
  double at_1; // as loaded
  double at_3; // BNG2.pl 2.9.6 with `k 3`
};

const std::vector<Expected> kExpected = {
    {"u", 4, 4},
    {"sq", 1, 9},
    {"nt", 3, 0},
    {"ne", 7, 5},
    {"n", 0, 1},
    {"ok", 1, 9},
    {"chain", 10, 90},
    {"neg", 1, 9},
    {"tower", 4, 64},
    {"bind", 2, 1},
    {"both", 9, 8},
    {"mr", 0.13232664, 0.12429472},
    {"_InitialConc1", 5, 45},
    {"_rateLaw1", 3, 27},
};

// BNG2 writes 8 significant digits.
bool same(double got, double want) { return std::fabs(got - want) <= 1e-7 * std::fabs(want); }

void check_parameters(const Sim& sim, double k, const std::string& when) {
  check(sim.get_parameter("k") == k, when + ": k is " + std::to_string(sim.get_parameter("k")));
  for (const auto& e : kExpected) {
    double const want = k == 3 ? e.at_3 : e.at_1;
    double const got = sim.get_parameter(e.name);
    check(same(got, want),
          when + ": " + e.name + " is " + std::to_string(got) + ", want " + std::to_string(want));
  }
}

double seeded_b(const Sim& sim) { return sim.get_initial_amount("B()"); }

// The message `f` throws, or "" if it returns.
template <typename F> std::string refusal(F f) {
  try {
    f();
  } catch (const std::runtime_error& e) {
    return e.what();
  }
  return "";
}

// The fixture with `from` replaced by `to`, written to `path`.  Throws if
// `from` is absent, so that no variant is silently the original.
std::string variant(const std::string& xml, const std::string& path, const std::string& from,
                    const std::string& to) {
  std::ifstream const in(xml);
  std::stringstream ss;
  ss << in.rdbuf();
  std::string text = ss.str();
  auto const pos = text.find(from);
  if (pos == std::string::npos)
    throw std::runtime_error("fixture text not found: " + from);
  text.replace(pos, from.size(), to);
  std::ofstream(path) << text;
  return path;
}

void test_overrides_reach_every_operator(const std::string& xml) {
  Sim sim(xml);
  check_parameters(sim, 1, "as loaded");
  check(seeded_b(sim) == 5, "as loaded: 5 B are seeded");

  sim.set_param("k", 3);
  check_parameters(sim, 3, "set_param");
  check(seeded_b(sim) == 45, "set_param: 45 B are seeded");

  sim.clear_param_overrides();
  check_parameters(sim, 1, "clear_param_overrides");
  check(seeded_b(sim) == 5, "clear_param_overrides: 5 B are seeded");

  sim.set_params({{"u", 4}, {"k", 3}});
  check_parameters(sim, 3, "set_params");
  check(seeded_b(sim) == 45, "set_params: 45 B are seeded");

  // An override on a derived parameter wins, and what derives from it follows.
  sim.set_param("sq", 2);
  check(sim.get_parameter("sq") == 2 && sim.get_parameter("chain") == 20,
        "an override on sq wins over k**2, and chain follows it");
}

// The counts at t = 1 are 10 + Poisson(chain) A, 5*k**2 B and Poisson(3*k**2)
// C.  Bounds at 6 standard errors.
void check_counts(double a, double b, double c, double k, double reps, const std::string& when) {
  double const born_a = k == 3 ? 90 : 10;
  double const born_c = 3 * k * k;
  check(std::fabs(a - 10 - born_a) < 6 * std::sqrt(born_a / reps),
        when + ": mean A is " + std::to_string(a) + ", want " + std::to_string(10 + born_a));
  check(b == 5 * k * k, when + ": B is " + std::to_string(b));
  check(std::fabs(c - born_c) < 6 * std::sqrt(born_c / reps),
        when + ": mean C is " + std::to_string(c) + ", want " + std::to_string(born_c));
}

void test_runs(const std::string& xml) {
  constexpr int kReps = 200;
  Sim sim(xml);
  auto const mean_counts = [&](double k, const std::string& when) {
    double sum[3] = {0, 0, 0};
    for (int seed = 1; seed <= kReps; ++seed) {
      auto const r = sim.run({0.0, 1.0, 1}, seed);
      for (int i = 0; i < 3; ++i)
        sum[i] += r.observable_data[i].back();
    }
    check_counts(sum[0] / kReps, sum[1] / kReps, sum[2] / kReps, k, kReps, when);
  };
  sim.set_param("k", 3);
  mean_counts(3, "run at k = 3");
  sim.clear_param_overrides();
  mean_counts(1, "run after clear_param_overrides");

  rulemonkey::ScanSpec spec;
  spec.parameter = "k";
  for (int i = 0; i < kReps; ++i)
    spec.values.push_back(i % 2 == 0 ? 1 : 3);
  spec.per_point = {0.0, 1.0, 1};
  for (bool const reset : {true, false}) {
    spec.reset_conc = reset;
    auto const scan = sim.parameter_scan(spec, /*seed=*/7);
    // Fresh points share a seed, so the first of each value is all there is.
    if (reset) {
      check_counts(scan.observable_endpoints[0][0], scan.observable_endpoints[0][1],
                   scan.observable_endpoints[0][2], 1, 1, "parameter_scan at k = 1");
      check_counts(scan.observable_endpoints[1][0], scan.observable_endpoints[1][1],
                   scan.observable_endpoints[1][2], 3, 1, "parameter_scan at k = 3");
    } else {
      // One population carried through: 100 points at each value of k.
      double const born = scan.observable_endpoints.back()[0] - 10;
      double const want = 100 * (10.0 + 90.0);
      check(std::fabs(born - want) < 6 * std::sqrt(want),
            "carried-over scan: " + std::to_string(born) + " A made, want " + std::to_string(want));
    }
  }
  check_parameters(sim, 1, "after the scans");
}

// `ok` is given a text with no value.  An override that reaches it is refused
// and leaves everything as it was; any other goes through.
void test_refusal(const std::string& xml, const std::string& scratch, const std::string& text,
                  const std::string& reason) {
  Sim sim(variant(xml, scratch, R"(expr="k^2")", "expr=\"" + text + "\""));
  check_parameters(sim, 1, text + ", as loaded");

  sim.set_param("u", 6);
  check(sim.get_parameter("ok") == 1, text + ": an override elsewhere leaves ok as loaded");
  sim.set_param("k", 1);
  check(sim.get_parameter("ok") == 1, text + ": an override that moves nothing is taken");
  sim.clear_param_overrides();

  auto const check_refused = [&](const std::string& what, const std::string& caller) {
    check(what.find("'ok' (" + text + ")") != std::string::npos &&
              what.find(reason) != std::string::npos,
          text + ": " + caller + " should name ok and say \"" + reason + "\", says \"" + what +
              "\"");
    check_parameters(sim, 1, text + ", after a refused " + caller);
    check(seeded_b(sim) == 5, text + ", after a refused " + caller + ": 5 B are seeded");
  };
  check_refused(refusal([&] { sim.set_param("k", 3); }), "set_param");
  check_refused(refusal([&] { sim.set_params({{"u", 4}, {"k", 3}}); }), "set_params");
  rulemonkey::ScanSpec spec;
  spec.parameter = "k";
  spec.values = {1, 3};
  spec.per_point = {0.0, 0.1, 1};
  check_refused(refusal([&] { sim.parameter_scan(spec); }), "parameter_scan");

  // Set outright, it does not have to be worked out.
  sim.set_params({{"k", 3}, {"ok", 9}});
  check_parameters(sim, 3, text + ", with ok set too");
}

// A parameter that derives from the one with no value is not reached first.
void test_refusal_through_a_chain(const std::string& xml, const std::string& scratch) {
  Sim sim(variant(xml, scratch, R"(expr="10*sq")", R"(expr="10*sq*foo")"));
  auto const what = refusal([&] { sim.set_param("k", 3); });
  check(what.find("'chain' (10*sq*foo)") != std::string::npos,
        "k reaches chain through sq: \"" + what + "\"");
  check_parameters(sim, 1, "after a refusal through a chain");
}

// An expression that compiles, at arguments its function has no value for.
void test_refused_arguments(const std::string& xml, const std::string& scratch) {
  Sim sim(variant(xml, scratch, "mratio(2.5,0.3,(20*k))", "mratio(30.5,2,(20*k))"));
  auto const what = refusal([&] { sim.set_param("k", 3); });
  check(what.find("'mr' (mratio(30.5,2,(20*k)))") != std::string::npos,
        "mratio refuses its arguments: \"" + what + "\"");
  check(sim.get_parameter("k") == 1 && sim.get_parameter("sq") == 1,
        "mratio: the refused override is dropped");
}

} // namespace

int main(int argc, char* argv[]) {
  if (argc < 3) {
    std::fprintf(stderr, "usage: %s <param_operators_model.xml> <scratch.xml>\n", argv[0]);
    return 2;
  }
  std::string const xml = argv[1];
  std::string const scratch = argv[2];
  try {
    test_overrides_reach_every_operator(xml);
    test_runs(xml);
    test_refusal(xml, scratch, "foo*k", "foo");
    test_refusal(xml, scratch, "k**", "ends too soon");
    test_refusal(xml, scratch, "~k%2", "unexpected '%'");
    // BNG2 takes D, F and G as exponent markers.  The model has a parameter
    // D3, so ExprTk would read 1*D3*k.
    test_refusal(xml, scratch, "1D3*k", "'1D3'");
    test_refusal_through_a_chain(xml, scratch);
    test_refused_arguments(xml, scratch);
  } catch (const std::exception& e) {
    std::fprintf(stderr, "EXCEPTION: %s\n", e.what());
    return 2;
  }
  std::remove(scratch.c_str());

  if (g_failures > 0) {
    std::fprintf(stderr, "\n%d assertion(s) failed\n", g_failures);
    return 1;
  }
  std::fprintf(stderr, "OK: overrides reach parameters written with BNG2's operators, or are "
                       "refused\n");
  return 0;
}
