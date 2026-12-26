// A local-rate rule keeps its small terms once a large one has gone
// (issue #226).
//
// Such a rule's propensity is a running sum of one term per molecule.  A term
// of 1e9 beside terms of 1e-8 rounds them away, and taking it out again left
// 0 or a spacing of doubles at 1e9, not the small terms.  The rule then never
// fired again, or fired at a wrong rate.  #150's re-sum adds up the rules'
// propensities, so it re-added the wrong one.
//
// The fixture has four pools, one for each way the sum is kept or moves; see
// its header.  The large terms act within 1e-9 of the start or of their
// making, so each pool follows a closed form, with ks = 1e-8:
//
//   A1 = 1 + 100 (1 - exp(-ks t))     the first event takes the A(s~p)
//   B1 = 100 (1 - exp(-2 ks t))       leaves by its own ks, or by turning s~p
//   C1 = 101 (1 - exp(-ks t))         the C(s~p) turns s~u before it can fire
//   F1 = 100 (1 - exp(-2 ks t))       two E complexes, at ks each

#include "rulemonkey/simulator.hpp"

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <string>
#include <vector>

namespace {

constexpr int kReps = 400;
constexpr double kKs = 1e-8;
constexpr double kTEnd = 1e8;
constexpr int kPoints = 2;

struct Pool {
  const char* name;
  double at_once; // count that fires at the start
  double n;       // count that follows
  double rate;
};

int run(const std::string& xml) {
  std::vector<Pool> const pools = {
      {"A1", 1, 100, kKs}, {"B1", 0, 100, 2 * kKs}, {"C1", 0, 101, kKs}, {"F1", 0, 100, 2 * kKs}};
  std::vector<std::vector<double>> sums(pools.size(), std::vector<double>(kPoints + 1, 0.0));
  for (int rep = 0; rep < kReps; ++rep) {
    rulemonkey::RuleMonkeySimulator sim(xml);
    rulemonkey::TimeSpec ts;
    ts.t_end = kTEnd;
    ts.n_points = kPoints;
    rulemonkey::Result const r = sim.run(ts, std::uint64_t{1} + static_cast<std::uint64_t>(rep));
    for (std::size_t p = 0; p < pools.size(); ++p)
      for (std::size_t i = 0; i < r.observable_names.size(); ++i)
        if (r.observable_names[i] == pools[p].name)
          for (int k = 0; k <= kPoints; ++k)
            sums[p][k] += r.observable_data[i][k];
  }
  int failures = 0;
  for (std::size_t p = 0; p < pools.size(); ++p)
    for (int k = 1; k <= kPoints; ++k) {
      double const t = kTEnd * k / kPoints;
      double const gone = 1.0 - std::exp(-pools[p].rate * t);
      double const want = pools[p].at_once + (pools[p].n * gone);
      double const mean = sums[p][k] / kReps;
      // Binomial, within five standard errors.
      double const tol = 5.0 * std::sqrt(pools[p].n * gone * (1.0 - gone) / kReps);
      std::fprintf(stderr, "  %s(%g) mean=%.3f expected=%.3f tol=%.3f\n", pools[p].name, t, mean,
                   want, tol);
      if (std::fabs(mean - want) > tol) {
        std::fprintf(stderr, "FAIL: %s\n", pools[p].name);
        ++failures;
      }
    }
  return failures;
}

} // namespace

int main(int argc, char* argv[]) {
  if (argc != 2) {
    std::fprintf(stderr, "Usage: local_rate_drift_test <local_rate_drift_model.xml>\n");
    return 2;
  }
  try {
    if (run(argv[1]) != 0)
      return 1;
  } catch (const std::exception& e) {
    std::fprintf(stderr, "FAIL: run threw: %s\n", e.what());
    return 1;
  }
  std::printf("local_rate_drift_test: all checks passed\n");
  return 0;
}
