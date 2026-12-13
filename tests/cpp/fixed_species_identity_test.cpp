// The Fixed-species clamp counts the copies BioNetGen counts (issue #191).
//
// The clamp that holds a `$` species at its count decides which molecules
// are copies of it, and two of its tests disagreed with how BioNetGen
// identifies a species:
//
//   - it compared each component's state in the order the seed writes
//     them, so with equivalent components it missed copies holding the
//     same states in another order.  $C(s~0,s~1), held at 100, rose to
//     116.8 by t = 10 (mean of seeds 1 to 100) as the clamp topped up past
//     the C(s~1,s~0) copies it did not count;
//   - it took a molecule alone in its complex to carry no bond, so it
//     counted A(a!1,b!1), whose bond joins two of its own components, as a
//     copy of $A(a,b), and let A(a,b) fall to 68.5 by t = 10 (seeds 1 to
//     100; 68.3 in closed form).
//
// And a molecule type BNG2.pl infers, from a model with no molecule types
// block, can list the states of equivalent components apart.  RuleMonkey
// read a state index against two different lists, so on issue #191's model
// written that way C(s~0,s~1) read 0 from t = 0, $ or no $.
//
// The first fixture (fixed_species_identity_model.bngl) holds C(s~0,s~1),
// E(s~0,s~0,s~1) (three equivalent components, a repeated state), A(a,b)
// and D(s~0,s~1,t~0,t~2,u~1) (two sets of equivalent components, declared
// interleaved) at 100.  The second (fixed_species_inferred_types_model.bngl)
// is issue #191's model with no molecule types block.  Every rule is first
// order and every unheld species starts at zero, so each unheld species is
// Poisson with the mean of the linear ODE the clamps feed at a constant
// rate:
//
//   every held species                   exactly 100 at every sample
//   C(s~1,s~1), A(a!1,b!1)               closed forms, within four standard errors
//   E(s~0,s~0,s~0), E(s~0,s~1,s~1), E(s~1,s~1,s~1)
//                                        the ODE solved by RK4, within four
//                                        standard errors
//
// BioNetGen 2.9.5's ODE on the network it generates from the first fixture
// gives the same means to the digits the test prints.  On main before
// issue #191's fix (ac24735), C(s~0,s~1), E(s~0,s~0,s~1), A(a,b) and
// D(s~0,s~1,t~0,t~2,u~1) were off their count at 240, 250, 250 and 246 of
// the 250 samples after t = 0, and 14 of the first fixture's 25 mean checks
// failed; in the second fixture C(s~0,s~1) was off at all 300 samples, from
// t = 0, and all 5 of its mean checks failed.

#include "rulemonkey/simulator.hpp"

#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <functional>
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
constexpr double kC01 = 0.05;
constexpr double kC11 = 0.2;
constexpr double kE01 = 0.1;
constexpr double kE10 = 0.2;
constexpr double kRing = 0.1;
constexpr double kOpen = 0.2;
constexpr double kTEnd = 10.0;
constexpr int kPoints = 5; // samples at 0, 2, ..., 10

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

// A Poisson count: its variance is its mean.
void check_poisson_mean(const std::string& what, const std::vector<double>& values, double expect) {
  double const mean = mean_of(values);
  double const tol = 4.0 * std::sqrt(expect / static_cast<double>(values.size()));
  std::fprintf(stderr, "  %-10s mean=%9.3f  expect=%9.3f  tol=%.3f\n", what.c_str(), mean, expect,
               tol);
  check(std::fabs(mean - expect) <= tol,
        what + ": mean " + std::to_string(mean) + ", expected " + std::to_string(expect));
}

double c11_mean(double t) {
  return kC01 * kHeld / (2.0 * kC11) * (1.0 - std::exp(-2.0 * kC11 * t));
}

double aring_mean(double t) { return kRing * kHeld / kOpen * (1.0 - std::exp(-kOpen * t)); }

// Mean E(s~0,s~0,s~0), E(s~0,s~1,s~1), E(s~1,s~1,s~1) at time t, with
// E(s~0,s~0,s~1) held at kHeld: the linear ODE in the fixture's header,
// from zero, by classical RK4.
std::array<double, 3> e_means(double t) {
  auto const rhs = [](const std::array<double, 3>& x) {
    return std::array<double, 3>{
        (kE10 * kHeld) - (3.0 * kE01 * x[0]),
        (2.0 * kE01 * kHeld) - (((2.0 * kE10) + kE01) * x[1]) + (3.0 * kE10 * x[2]),
        (kE01 * x[1]) - (3.0 * kE10 * x[2]),
    };
  };
  auto const axpy = [](const std::array<double, 3>& x, double h, const std::array<double, 3>& d) {
    return std::array<double, 3>{x[0] + (h * d[0]), x[1] + (h * d[1]), x[2] + (h * d[2])};
  };
  constexpr int kSteps = 10000;
  double const h = t / kSteps;
  std::array<double, 3> x{0.0, 0.0, 0.0};
  for (int s = 0; s < kSteps; ++s) {
    auto const k1 = rhs(x);
    auto const k2 = rhs(axpy(x, h / 2.0, k1));
    auto const k3 = rhs(axpy(x, h / 2.0, k2));
    auto const k4 = rhs(axpy(x, h, k3));
    for (int i = 0; i < 3; ++i)
      x[i] += h / 6.0 * (k1[i] + (2.0 * k2[i]) + (2.0 * k3[i]) + k4[i]);
  }
  return x;
}

// Runs `xml` kReps times.  Each observable in `held` must be kHeld at every
// sample; each in `unheld` must average, at each sample after t = 0, the
// Poisson mean `expect(t)` gives for it, in the same order.
void check_model(const std::string& xml, const std::vector<std::string>& held,
                 const std::vector<std::string>& unheld,
                 const std::function<std::vector<double>(double)>& expect) {
  std::fprintf(stderr, "%s\n", xml.c_str());
  // samples[f][k] = the value of unheld[f] at sample k, one per run
  std::vector<std::vector<std::vector<double>>> samples(
      unheld.size(), std::vector<std::vector<double>>(kPoints + 1));
  std::vector<int> off_clamp(held.size(), 0);
  for (int rep = 0; rep < kReps; ++rep) {
    rulemonkey::RuleMonkeySimulator sim(xml);
    auto const r =
        sim.run({0.0, kTEnd, kPoints}, std::uint64_t{1} + static_cast<std::uint64_t>(rep));
    for (std::size_t h = 0; h < held.size(); ++h) {
      auto const& v = r.observable_data[index_of(r.observable_names, held[h])];
      for (int k = 0; k <= kPoints; ++k) {
        if (v[k] != kHeld) {
          if (off_clamp[h] == 0)
            std::fprintf(stderr, "  first off-clamp sample of %s: seed %d, t=%g, value %g\n",
                         held[h].c_str(), rep + 1, kTEnd * k / kPoints, v[k]);
          ++off_clamp[h];
        }
      }
    }
    for (std::size_t f = 0; f < unheld.size(); ++f) {
      auto const& v = r.observable_data[index_of(r.observable_names, unheld[f])];
      for (int k = 0; k <= kPoints; ++k)
        samples[f][k].push_back(v[k]);
    }
  }
  for (std::size_t h = 0; h < held.size(); ++h)
    check(off_clamp[h] == 0, held[h] + " is the clamped 100 at every sample (" +
                                 std::to_string(off_clamp[h]) + " samples off it)");

  for (int k = 1; k <= kPoints; ++k) {
    double const t = kTEnd * k / kPoints;
    std::string const at = "(" + std::to_string(k) + ")";
    auto const means = expect(t);
    for (std::size_t f = 0; f < unheld.size(); ++f)
      check_poisson_mean(unheld[f] + at, samples[f][k], means[f]);
  }
}

} // namespace

int main(int argc, char** argv) {
  if (argc != 3) {
    std::fprintf(stderr,
                 "usage: %s <fixed_species_identity_model.xml> "
                 "<fixed_species_inferred_types_model.xml>\n",
                 argv[0]);
    return 2;
  }
  try {
    check_model(argv[1], {"C01", "E001", "Afree", "Dheld"},
                {"C11", "Aring", "E000", "E011", "E111"}, [](double t) {
                  auto const e = e_means(t);
                  return std::vector<double>{c11_mean(t), aring_mean(t), e[0], e[1], e[2]};
                });
    check_model(argv[2], {"C01"}, {"C11"},
                [](double t) { return std::vector<double>{c11_mean(t)}; });
  } catch (const std::exception& e) {
    std::fprintf(stderr, "FAIL: exception: %s\n", e.what());
    return 1;
  }
  if (g_failures != 0) {
    std::fprintf(stderr, "fixed_species_identity_test: %d failure(s)\n", g_failures);
    return 1;
  }
  std::fprintf(stderr, "fixed_species_identity_test: OK\n");
  return 0;
}
