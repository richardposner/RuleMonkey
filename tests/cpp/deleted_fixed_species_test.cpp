// A Fixed-species clamp that deletes.
//
// A molecule an event deletes keeps its row in every rule's per-molecule
// tables and its contribution to every tracked observable until the
// event's per-molecule update takes them to zero, and that update walks the
// event's set of touched molecules.  The clamp that holds a `$` species at
// its count deleted its surplus copies and erased them from that set, so
// nothing ever took them out: each deletion left the observables counting
// one molecule that was gone, until a later molecule happened to reuse its
// slot.
//
// The fixture holds $A(s~0) at 100 while 1000 A(s~1) convert into it, so
// the clamp deletes one A(s~0) per conversion.  Over this test's 50 seeds
// A(s~0) was off the clamped 100 at all 250 samples after t = 0 (651 at
// t = 1 on the first), and A()(5) read 601, for the closed form's 107.
//
//   A(s~0)   exactly 100 at every sample of every run
//   A()      100 + Binomial(1000, exp(-kconv*t)), within four standard errors
//   P()      Poisson(kp*100*t), within four standard errors: the catalytic
//            rule is priced on the clamped population, not on the surplus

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

constexpr int kReps = 50;
constexpr double kHeld = 100.0;
constexpr double kConverting = 1000.0;
constexpr double kConv = 1.0;
constexpr double kCat = 1.0;
constexpr double kTEnd = 5.0;
constexpr int kPoints = 5; // samples at 0, 1, ..., 5

std::size_t index_of(const std::vector<std::string>& names, const std::string& name) {
  for (std::size_t i = 0; i < names.size(); ++i)
    if (names[i] == name)
      return i;
  throw std::runtime_error("name not found: " + name);
}

double mean_of(const std::vector<double>& values) {
  double sum = 0.0;
  for (double const v : values)
    sum += v;
  return sum / static_cast<double>(values.size());
}

void check_mean(const std::string& what, const std::vector<double>& values, double expect,
                double variance) {
  double const mean = mean_of(values);
  double const tol = 4.0 * std::sqrt(variance / static_cast<double>(values.size()));
  std::fprintf(stderr, "  %-10s mean=%9.3f  expect=%9.3f  tol=%.3f\n", what.c_str(), mean, expect,
               tol);
  check(std::fabs(mean - expect) <= tol,
        what + ": mean " + std::to_string(mean) + ", closed form " + std::to_string(expect));
}

} // namespace

int main(int argc, char** argv) {
  if (argc != 2) {
    std::fprintf(stderr, "usage: %s <deleted_fixed_species_model.xml>\n", argv[0]);
    return 2;
  }
  try {
    std::vector<std::vector<double>> total(kPoints + 1);
    std::vector<std::vector<double>> made(kPoints + 1);
    int off_clamp = 0;
    for (int rep = 0; rep < kReps; ++rep) {
      rulemonkey::RuleMonkeySimulator sim(argv[1]);
      auto const r =
          sim.run({0.0, kTEnd, kPoints}, std::uint64_t{1} + static_cast<std::uint64_t>(rep));
      auto const& a0 = r.observable_data[index_of(r.observable_names, "A0")];
      auto const& at = r.observable_data[index_of(r.observable_names, "Atot")];
      auto const& p = r.observable_data[index_of(r.observable_names, "Ptot")];
      for (int k = 0; k <= kPoints; ++k) {
        if (a0[k] != kHeld) {
          if (off_clamp == 0)
            std::fprintf(stderr, "  first off-clamp sample: seed %d, t=%g, A(s~0)=%g\n", rep + 1,
                         kTEnd * k / kPoints, a0[k]);
          ++off_clamp;
        }
        total[k].push_back(at[k]);
        made[k].push_back(p[k]);
      }
    }
    check(off_clamp == 0, "A(s~0) is the clamped 100 at every sample (" +
                              std::to_string(off_clamp) + " samples off it)");
    for (int k = 1; k <= kPoints; ++k) {
      double const t = kTEnd * k / kPoints;
      double const q = std::exp(-kConv * t);
      std::string const at = "(" + std::to_string(k) + ")";
      check_mean("A()" + at, total[k], kHeld + (kConverting * q), kConverting * q * (1.0 - q));
      check_mean("P()" + at, made[k], kCat * kHeld * t, kCat * kHeld * t);
    }
  } catch (const std::exception& e) {
    std::fprintf(stderr, "FAIL: exception: %s\n", e.what());
    return 1;
  }
  if (g_failures != 0) {
    std::fprintf(stderr, "deleted_fixed_species_test: %d failure(s)\n", g_failures);
    return 1;
  }
  std::fprintf(stderr, "deleted_fixed_species_test: OK\n");
  return 0;
}
