// A pattern component `s1` names the molecule type's `s1`, never its `s`
// (issue #193).
//
// The loader resolves a pattern component's name to a component of its
// molecule type, and strips trailing digits from the name only when the
// type has no component of the exact name: older XML numbered repeated
// components `r1`, `r2` for `r`.  count_embeddings_single, the two-molecule
// fast match and the per-rule masks then ran a name test of their own that
// stripped the digits unconditionally, so with the type
// C(s~0~1,s1~0~1) a pattern naming `s1` also matched `s`.  On issue #193's
// model, Molecules C(s1~1) read 150 at t = 0 where BioNetGen reads 50, and
// the rules on `s1` turned `s` over too, so C(s~1,s1~0) read 35.4 at t = 10
// (mean of seeds 1 to 200) against 68.3 in BioNetGen 2.9.5's ODE.
//
// The fixture (component_name_digits_model.bngl) is issue #193's model, with
// one observable added, beside a binding subsystem L(r,r,r1) + R(l) whose
// rules name `r1` only.  It reaches the two matchers whose test decided a
// count: the embedding count of one pattern molecule (C's rules and
// observables, and the binding rule's L(r1)), and the two-molecule fast
// match, with L as a symmetric side (the unbinding rule and OnR1).  The
// third place the test was, the per-rule masks of the components a rule
// reads, only came out wider than it needed to, which costs time and
// changes no count, so no check here can see it.  Checks:
//
//   Sone = 100, Held + C11 = 100, C01 + C00 = 50, S1one = C01 + C11,
//   OnR = 100, Rfree + OnR1 = 100           exactly, at every sample
//   Held, C01                               binomial closed forms, within
//                                           four standard errors
//   OnR1                                    the birth-death chain's mean,
//                                           by RK4 on its master equation,
//                                           within four standard errors
//
// BioNetGen 2.9.5's ODE on the network it generates from the fixture gives
// Held and C01 to the digits the test prints, and OnR1 within 0.1 of the
// chain's mean.  On main before issue #193's fix (dacf033), all six exact
// checks fail, as do 14 of the 15 mean checks: OnR1 reads 165.6 at t = 2,
// where the chain's mean is 57.0.

#include "rulemonkey/simulator.hpp"

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <functional>
#include <stdexcept>
#include <string>
#include <utility>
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
constexpr double kK1 = 0.1;
constexpr double kK2 = 0.2;
constexpr double kOn = 0.002;
constexpr double kOff = 0.1;
constexpr int kLSites = 150;  // L molecules, one r1 each
constexpr int kRMobile = 100; // R not seeded on an r: 50 on r1, 50 free
constexpr int kOnR1Start = 50;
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

void check_mean(const std::string& what, const std::vector<double>& values, double expect,
                double variance) {
  double const mean = mean_of(values);
  double const tol = 4.0 * std::sqrt(variance / static_cast<double>(values.size()));
  std::fprintf(stderr, "  %-10s mean=%9.3f  expect=%9.3f  tol=%.3f\n", what.c_str(), mean, expect,
               tol);
  check(std::fabs(mean - expect) <= tol,
        what + ": mean " + std::to_string(mean) + ", expected " + std::to_string(expect));
}

// The probability that a C's s1 is in state `from` at time t, given that it
// was there at t = 0.
double stay(int from, double t) {
  double const decay = std::exp(-(kK1 + kK2) * t);
  return from == 0 ? (kK2 + (kK1 * decay)) / (kK1 + kK2) : (kK1 + (kK2 * decay)) / (kK1 + kK2);
}

// Mean and variance of OnR1, the number of R on an r1, at each sample time:
// the master equation of the chain n -> n+1 at kOn*(kLSites-n)*(kRMobile-n),
// n -> n-1 at kOff*n, from n = kOnR1Start, by classical RK4.
std::vector<std::pair<double, double>> onr1_moments() {
  constexpr int kN = kRMobile + 1; // n = 0..kRMobile
  auto const birth = [](int n) { return kOn * (kLSites - n) * (kRMobile - n); };
  auto const death = [](int n) { return kOff * n; };
  auto const rhs = [&](const std::vector<double>& p) {
    std::vector<double> d(kN, 0.0);
    for (int n = 0; n < kN; ++n) {
      d[n] -= (birth(n) + death(n)) * p[n];
      if (n > 0)
        d[n] += birth(n - 1) * p[n - 1];
      if (n + 1 < kN)
        d[n] += death(n + 1) * p[n + 1];
    }
    return d;
  };
  auto const axpy = [](const std::vector<double>& x, double h, const std::vector<double>& d) {
    std::vector<double> y(x.size());
    for (std::size_t i = 0; i < x.size(); ++i)
      y[i] = x[i] + (h * d[i]);
    return y;
  };
  auto const moments = [](const std::vector<double>& p) {
    double m1 = 0.0;
    double m2 = 0.0;
    for (int n = 0; n < kN; ++n) {
      m1 += n * p[n];
      m2 += static_cast<double>(n) * n * p[n];
    }
    return std::make_pair(m1, m2 - (m1 * m1));
  };

  constexpr int kStepsPerSample = 4000;
  double const h = kTEnd / kPoints / kStepsPerSample;
  std::vector<double> p(kN, 0.0);
  p[kOnR1Start] = 1.0;
  std::vector<std::pair<double, double>> out{moments(p)};
  for (int k = 1; k <= kPoints; ++k) {
    for (int s = 0; s < kStepsPerSample; ++s) {
      auto const k1 = rhs(p);
      auto const k2 = rhs(axpy(p, h / 2.0, k1));
      auto const k3 = rhs(axpy(p, h / 2.0, k2));
      auto const k4 = rhs(axpy(p, h, k3));
      for (int n = 0; n < kN; ++n)
        p[n] += h / 6.0 * (k1[n] + (2.0 * k2[n]) + (2.0 * k3[n]) + k4[n]);
    }
    out.push_back(moments(p));
  }
  return out;
}

} // namespace

int main(int argc, char** argv) {
  if (argc != 2) {
    std::fprintf(stderr, "usage: %s <component_name_digits_model.xml>\n", argv[0]);
    return 2;
  }
  try {
    std::fprintf(stderr, "%s\n", argv[1]);
    const std::vector<std::string> names = {"Held", "C01", "C11",  "C00",  "S1one",
                                            "Sone", "OnR", "OnR1", "Rfree"};
    // samples[f][k] = the value of names[f] at sample k, one per run
    std::vector<std::vector<std::vector<double>>> samples(
        names.size(), std::vector<std::vector<double>>(kPoints + 1));
    for (int rep = 0; rep < kReps; ++rep) {
      rulemonkey::RuleMonkeySimulator sim(argv[1]);
      auto const r =
          sim.run({0.0, kTEnd, kPoints}, std::uint64_t{1} + static_cast<std::uint64_t>(rep));
      for (std::size_t f = 0; f < names.size(); ++f) {
        auto const& v = r.observable_data[index_of(r.observable_names, names[f])];
        for (int k = 0; k <= kPoints; ++k)
          samples[f][k].push_back(v[k]);
      }
    }
    auto const at = [&](const std::string& name, int k, int rep) {
      return samples[index_of(names, name)][k][rep];
    };

    // Each exact relation, counted over every sample of every run.
    const std::vector<std::pair<std::string, std::function<bool(int, int)>>> exact = {
        {"Sone = 100", [&](int k, int r) { return at("Sone", k, r) == 100.0; }},
        {"Held + C11 = 100",
         [&](int k, int r) { return at("Held", k, r) + at("C11", k, r) == 100.0; }},
        {"C01 + C00 = 50", [&](int k, int r) { return at("C01", k, r) + at("C00", k, r) == 50.0; }},
        {"S1one = C01 + C11",
         [&](int k, int r) { return at("S1one", k, r) == at("C01", k, r) + at("C11", k, r); }},
        {"OnR = 100", [&](int k, int r) { return at("OnR", k, r) == 100.0; }},
        {"Rfree + OnR1 = 100",
         [&](int k, int r) { return at("Rfree", k, r) + at("OnR1", k, r) == 100.0; }},
    };
    for (const auto& [what, holds] : exact) {
      int off = 0;
      for (int rep = 0; rep < kReps; ++rep)
        for (int k = 0; k <= kPoints; ++k)
          if (!holds(k, rep))
            ++off;
      check(off == 0, what + " at every sample (" + std::to_string(off) + " of " +
                          std::to_string(kReps * (kPoints + 1)) + " samples off it)");
    }

    auto const onr1 = onr1_moments();
    for (int k = 1; k <= kPoints; ++k) {
      double const t = kTEnd * k / kPoints;
      std::string const tag = "(" + std::to_string(k) + ")";
      double const p00 = stay(0, t);
      double const p11 = stay(1, t);
      check_mean("Held" + tag, samples[index_of(names, "Held")][k], 100.0 * p00,
                 100.0 * p00 * (1.0 - p00));
      check_mean("C01" + tag, samples[index_of(names, "C01")][k], 50.0 * p11,
                 50.0 * p11 * (1.0 - p11));
      check_mean("OnR1" + tag, samples[index_of(names, "OnR1")][k], onr1[k].first, onr1[k].second);
    }
  } catch (const std::exception& e) {
    std::fprintf(stderr, "FAIL: exception: %s\n", e.what());
    return 1;
  }
  if (g_failures != 0) {
    std::fprintf(stderr, "component_name_digits_test: %d failure(s)\n", g_failures);
    return 1;
  }
  std::fprintf(stderr, "component_name_digits_test: OK\n");
  return 0;
}
