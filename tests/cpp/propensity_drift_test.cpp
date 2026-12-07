// A slow channel survives a fast one emptying (issue #150).
//
// The SSA draws every waiting time and every selection against
// total_propensity, a running sum that each propensity write updates by its
// change.  Each update rounds at the magnitude of the totals it passes
// through.  The main loop used to re-sum from scratch only every 4,096
// events, or when the total read 0 or less, so a fast channel that emptied
// inside one interval left the rounding it accumulated at its own magnitude
// as the whole of what the survivors were drawn against.  The slow channel
// then fired at that leftover's rate, and with too few events left in the
// run, the next re-sum never came.
//
// The fixture is #150's model: A + B -> C at kf with 1000 of each, beside
// 0 -> D at ks = 1e-6, run to T = 2e7.  D(t) is Poisson with mean ks*t at
// every kf, since nothing else touches D.  Each kf below left a different
// leftover:
//
//   kf = 1e4       1e-6 is over half a spacing of doubles at 1e10, so the
//                  first sum rounds up by one full spacing.  The leftover was
//                  1.907e-6 = 1.91*ks, and D(2e7) read 38 for 20.
//   kf = 123456.7  the leftover was 7.3e-11, positive and so not re-summed.
//                  D never fired.
//   kf = 1e5       the leftover was exactly 0.  The <= 0 test re-summed, and
//                  the run was right.
//   kf = 1         the drift is about 1e-11 against 1e-6: right before too.
//
// Each run is checked against the closed form at both samples.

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

constexpr int kReps = 200;
constexpr double kKs = 1e-6;
constexpr double kTEnd = 2e7;
constexpr int kPoints = 2; // samples at 0, 1e7, 2e7

std::uint64_t seed_of(int rep) { return std::uint64_t{1} + static_cast<std::uint64_t>(rep); }

std::size_t index_of(const std::vector<std::string>& names, const std::string& name) {
  for (std::size_t i = 0; i < names.size(); ++i)
    if (names[i] == name)
      return i;
  throw std::runtime_error("name not found: " + name);
}

// A Poisson ensemble mean against its closed form, within four standard
// errors.
void check_mean(const std::string& what, const std::vector<double>& values, double expect) {
  double sum = 0.0;
  for (double const v : values)
    sum += v;
  double const mean = sum / static_cast<double>(values.size());
  double const tol = 4.0 * std::sqrt(expect / static_cast<double>(values.size()));
  std::fprintf(stderr, "  %-28s mean=%7.3f  ks*t=%7.3f  tol=%.3f\n", what.c_str(), mean, expect,
               tol);
  check(std::fabs(mean - expect) <= tol,
        what + ": mean " + std::to_string(mean) + ", expected ks*t = " + std::to_string(expect));
}

void check_kf(const std::string& xml, double kf, const char* label) {
  std::vector<std::vector<double>> cols(kPoints + 1);
  for (int rep = 0; rep < kReps; ++rep) {
    rulemonkey::RuleMonkeySimulator sim(xml);
    sim.set_param("kf", kf);
    auto const r = sim.run({0.0, kTEnd, kPoints}, seed_of(rep));
    auto const& d = r.observable_data[index_of(r.observable_names, "D")];
    for (int k = 0; k <= kPoints; ++k)
      cols[k].push_back(d[k]);
  }
  for (int k = 1; k <= kPoints; ++k) {
    double const t = kTEnd * k / kPoints;
    check_mean(std::string("kf=") + label + " D(" + (k == 1 ? "1e7" : "2e7") + ")", cols[k],
               kKs * t);
  }
}

} // namespace

int main(int argc, char** argv) {
  if (argc != 2) {
    std::fprintf(stderr, "usage: %s <propensity_drift_model.xml>\n", argv[0]);
    return 2;
  }
  std::string const xml = argv[1];
  try {
    check_kf(xml, 1e4, "1e4");
    check_kf(xml, 123456.7, "123456.7");
    check_kf(xml, 1e5, "1e5");
    check_kf(xml, 1.0, "1");
  } catch (const std::exception& e) {
    std::fprintf(stderr, "FAIL: exception: %s\n", e.what());
    return 1;
  }
  if (g_failures != 0) {
    std::fprintf(stderr, "propensity_drift_test: %d failure(s)\n", g_failures);
    return 1;
  }
  std::fprintf(stderr, "propensity_drift_test: OK\n");
  return 0;
}
