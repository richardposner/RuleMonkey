// A local-rate rule over molecules another rule deletes.
//
// A molecule an event deletes keeps its row in every rule's per-molecule
// tables until incremental_update's per-molecule pass takes it to zero, so
// the deleted molecule has to reach that pass.  For a rule with a local
// rate, the pass walks a set of its own: the event's molecules widened to
// their whole complexes, since a local observable is read over the complex.
// That set was built from live molecules only, and a deleted molecule has
// no complex, so it dropped out.  Its count and its local propensity stayed
// in the rule's totals for the rest of the run, and the rule went on
// pricing molecules that no longer existed.
//
// The fixture deletes every A at kdel = 5 while a local rate flips it at
// k1 = 1, so most of the A's go before they flip.  Over this test's 100
// seeds A(s~1) read 100.8 at t = 0.25 and 58.9 at t = 0.5, for the closed
// form's 63.4 and 32.3; A(), which only the deletion moves, was right.
//
// Both observables are binomial over the seed's 1000 molecules, so each mean
// is checked against its closed form within four of its exact standard
// errors, at both samples.

#include "rulemonkey/simulator.hpp"

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <stdexcept>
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

constexpr int kReps = 100;
constexpr double kN = 1000.0;
constexpr double kDel = 5.0;
constexpr double kFlip = 1.0;
constexpr double kTEnd = 0.5;
constexpr int kPoints = 2; // samples at 0, 0.25, 0.5

std::size_t index_of(const std::vector<std::string>& names, const std::string& name) {
  for (std::size_t i = 0; i < names.size(); ++i)
    if (names[i] == name)
      return i;
  throw std::runtime_error("name not found: " + name);
}

// The mean of a Binomial(kN, p) ensemble against kN*p, within four standard
// errors.
void check_binomial(const std::string& what, const std::vector<double>& values, double p) {
  double sum = 0.0;
  for (double const v : values)
    sum += v;
  double const mean = sum / static_cast<double>(values.size());
  double const expect = kN * p;
  double const tol = 4.0 * std::sqrt(kN * p * (1.0 - p) / static_cast<double>(values.size()));
  std::fprintf(stderr, "  %-14s mean=%8.3f  expect=%8.3f  tol=%.3f\n", what.c_str(), mean, expect,
               tol);
  check(std::fabs(mean - expect) <= tol,
        what + ": mean " + std::to_string(mean) + ", closed form " + std::to_string(expect));
}

} // namespace

int main(int argc, char** argv) {
  if (argc != 2) {
    std::fprintf(stderr, "usage: %s <deleted_local_rate_model.xml>\n", argv[0]);
    return 2;
  }
  try {
    std::vector<std::vector<double>> flipped(kPoints + 1);
    std::vector<std::vector<double>> alive(kPoints + 1);
    for (int rep = 0; rep < kReps; ++rep) {
      rulemonkey::RuleMonkeySimulator sim(argv[1]);
      auto const r =
          sim.run({0.0, kTEnd, kPoints}, std::uint64_t{1} + static_cast<std::uint64_t>(rep));
      auto const& a1 = r.observable_data[index_of(r.observable_names, "A1")];
      auto const& at = r.observable_data[index_of(r.observable_names, "Atot")];
      for (int k = 0; k <= kPoints; ++k) {
        flipped[k].push_back(a1[k]);
        alive[k].push_back(at[k]);
      }
    }
    for (int k = 1; k <= kPoints; ++k) {
      double const t = kTEnd * k / kPoints;
      double const survive = std::exp(-kDel * t);
      std::string const at = "(" + std::to_string(t).substr(0, 4) + ")";
      check_binomial("A(s~1)" + at, flipped[k], survive * (1.0 - std::exp(-kFlip * t)));
      check_binomial("A()" + at, alive[k], survive);
    }
  } catch (const std::exception& e) {
    std::fprintf(stderr, "FAIL: exception: %s\n", e.what());
    return 1;
  }
  if (g_failures != 0) {
    std::fprintf(stderr, "deleted_local_rate_test: %d failure(s)\n", g_failures);
    return 1;
  }
  std::fprintf(stderr, "deleted_local_rate_test: OK\n");
  return 0;
}
