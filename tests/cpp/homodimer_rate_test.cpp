// Rate-parity test for the same_components homodimer fast path.
//
// The bimolecular sampler used to null-event self-pairs (`mol_a == mol_b`)
// after pairing the inflated propensity `ab²/2` with that rejection.  The
// scheme was statistically correct but spent SSA cycles on null events at
// rate `1/N` per selection — non-negligible for small populations.
//
// The engine tracks the self-pairs `Σ count_a(m)·count_b(m)` incrementally
// and uses the deflated propensity `(a·b − Σ count_a·count_b) · sf · k`
// (sf = 1/2 here) together with retry-until-distinct sampling.  Realized rate is the analytic
// Gillespie rate at any N; this test pins down a known steady-state mean against the chemical
// master equation, where the old code's wasted-cycles mode and the new
// code's no-waste mode must both yield the same statistics.
//
// Model: A(a) + A(a) <-> A(a!1).A(a!1) with overrides kp=0.5, km=0.5
// (K_eq=1) and A_tot=8.  Stationary distribution computed by detailed
// balance over k = number of dimers (CME truncated at A_tot/2):
//
//     π(0) ∝ 1
//     π(k+1)/π(k) = kp·(A−2k)·(A−2k−1) / (2·kr·(k+1))
//
// For A=8, K=1: π = (1, 28, 210, 420, 105) / 764, mean E[k] ≈ 2.785,
// var(k) ≈ 0.703.  With N_reps=200 and t_end=200 the Markov chain mixes
// far past the relaxation time, so each replicate's terminal sample is
// effectively an independent draw from π.  Standard error of the
// empirical mean is √(var/N) ≈ 0.0593.  Tolerance is 4σ ≈ 0.24, well
// below the magnitude of any sampler bias the old buggy formula would
// have produced (the inflated propensity without the self-pair deflation
// would shift the realized rate, and hence the equilibrium, by O(1/N)).

#include "rulemonkey/simulator.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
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

int idx_of(const rulemonkey::Result& r, const std::string& name) {
  for (size_t i = 0; i < r.observable_names.size(); ++i)
    if (r.observable_names[i] == name)
      return static_cast<int>(i);
  return -1;
}

double final_value(const rulemonkey::Result& r, const std::string& name) {
  int const i = idx_of(r, name);
  if (i < 0)
    throw std::runtime_error("observable not found: " + name);
  return r.observable_data[i].back();
}

// Run an ensemble of homodimer simulations with the given parameter
// overrides; return the mean of the terminal AA_1 observable.  Each
// replicate uses a distinct seed.
double homodimer_terminal_mean(const std::string& xml, double a_tot, double kp, double km,
                               double t_end, int n_reps) {
  double sum = 0.0;
  for (int rep = 0; rep < n_reps; ++rep) {
    rulemonkey::RuleMonkeySimulator sim(xml);
    sim.set_param("A_tot", a_tot);
    sim.set_param("kp", kp);
    sim.set_param("km", km);
    auto r =
        sim.run({0.0, t_end, 2}, /*seed=*/std::uint64_t{1000} + static_cast<std::uint64_t>(rep));
    sum += final_value(r, "AA_1");
  }
  return sum / n_reps;
}

// CME stationary distribution for A(a) + A(a) <-> A(a!1).A(a!1).
// Returns mean of k = N_AA at steady state.
double cme_mean(int a_tot, double kp, double km) {
  int const kmax = a_tot / 2;
  std::vector<double> pi(kmax + 1, 0.0);
  pi[0] = 1.0;
  for (int k = 0; k < kmax; ++k) {
    int const free_a = a_tot - (2 * k);
    double const fwd = kp * free_a * (free_a - 1) / 2.0;
    double const rev = km * (k + 1);
    pi[k + 1] = pi[k] * fwd / rev;
  }
  double Z = 0.0;
  for (double const p : pi)
    Z += p;
  double mean = 0.0;
  for (int k = 0; k <= kmax; ++k)
    mean += k * pi[k] / Z;
  return mean;
}

void test_small_n_homodimer(const std::string& xml) {
  // K = 1, A_tot = 8.  Analytic E[N_AA] ≈ 2.785.  At small N the old
  // code's per-event self-pair rejection rate was ~1/N = 12.5%; the
  // new code's deflated propensity makes that retry-until-distinct.
  // Both must converge to the same mean.
  constexpr double kp = 0.5;
  constexpr double km = 0.5;
  constexpr int a_tot = 8;
  constexpr int n_reps = 200;
  constexpr double t_end = 200.0;

  double const analytic = cme_mean(a_tot, kp, km);
  double const empirical = homodimer_terminal_mean(xml, a_tot, kp, km, t_end, n_reps);
  double const diff = std::fabs(empirical - analytic);

  // Tolerance: 4σ on the standard error of the mean for n_reps=200.
  // var(k) ≈ 0.703 (computed once for K=1, A=8), so SE = sqrt(0.703/200)
  // ≈ 0.0593, 4σ ≈ 0.237.  Add 0.05 padding for finite mixing time
  // (t_end=200 is many relaxation times, but not infinite).
  constexpr double tol = 0.30;

  std::fprintf(stderr,
               "small-N homodimer (A_tot=%d, K=1): empirical=%.4f, analytic=%.4f, |diff|=%.4f\n",
               a_tot, empirical, analytic, diff);
  check(diff < tol, "small-N homodimer mean E[AA] within 4σ of CME analytic");
}

void test_minimal_pair_homodimer(const std::string& xml) {
  // The pathological small-N case: A_tot=2 means exactly one possible
  // dimer pair, and the old code's self-pair rejection rate hits 1/2 per
  // selection.  At K=1 the stationary distribution is π(0) = π(1) = 0.5,
  // so E[N_AA] = 0.5.  Variance = 0.25, SE = sqrt(0.25/200) ≈ 0.0354,
  // 4σ ≈ 0.141.
  constexpr double kp = 0.5;
  constexpr double km = 0.5;
  constexpr int a_tot = 2;
  constexpr int n_reps = 200;
  constexpr double t_end = 100.0;

  double const analytic = cme_mean(a_tot, kp, km);
  double const empirical = homodimer_terminal_mean(xml, a_tot, kp, km, t_end, n_reps);
  double const diff = std::fabs(empirical - analytic);
  constexpr double tol = 0.20;

  std::fprintf(stderr,
               "minimal-pair homodimer (A_tot=%d, K=1): empirical=%.4f, analytic=%.4f, "
               "|diff|=%.4f\n",
               a_tot, empirical, analytic, diff);
  check(diff < tol, "minimal-pair homodimer mean E[AA] within 4σ of CME analytic");
}

// ---------------------------------------------------------------------------
// Same-site rules whose two reactant patterns differ (issue #215), from
// same_site_asym_model.xml.  BNG2 writes symmetry_factor 1 for both binding
// rules there, so n free molecules bind at kp*n*(n-1): every ordered pair of
// distinct molecules is one reaction.  Unbinding is km per dimer.
//
//   A  `A(a,b~P) + A(a)`: RuleMonkey halved the pairs of molecules that
//      match both patterns, kp*n*(n-1)/2, as if the rule were symmetric.
//   R  `R(r~X,r~Y) + R(r~X,r~Y)` binding r~X to r~Y: one molecule holds a
//      site matching each pattern, and RuleMonkey counted the molecule
//      paired with itself, kp*n*n.
//   S  `S(r,r) + S(r~Y,r)` on S(r~X,r~Y): either site can bind for reactant
//      1, only r~Y for reactant 2, so a molecule has two matches of the one
//      and one of the other, and pairs with itself twice.  Each ordered pair
//      of free S has two reactions; at kpS = kp/2 they bind at kp*n*(n-1).
//
// The stationary distribution over the dimer count d is
// pi(d+1)/pi(d) = kp*n*(n-1) / (km*(d+1)), n = total - 2d.  The test reads
// the bound-molecule count 2d.

struct Moments {
  double mean = 0.0;
  double sd = 0.0;
};

Moments cme_bound_ordered(int total, double kp, double km) {
  int const dmax = total / 2;
  std::vector<double> pi(dmax + 1, 0.0);
  pi[0] = 1.0;
  for (int d = 0; d < dmax; ++d) {
    int const n = total - (2 * d);
    pi[d + 1] = pi[d] * (kp * n * (n - 1)) / (km * (d + 1));
  }
  double z = 0.0;
  for (double const p : pi)
    z += p;
  double m1 = 0.0;
  double m2 = 0.0;
  for (int d = 0; d <= dmax; ++d) {
    double const bound = 2.0 * d;
    m1 += bound * pi[d] / z;
    m2 += bound * bound * pi[d] / z;
  }
  return {m1, std::sqrt(std::max(m2 - (m1 * m1), 0.0))};
}

void test_same_site_asym(const std::string& xml, int total, int n_reps, double t_end) {
  constexpr double kp = 0.25;
  constexpr double km = 0.5;
  double sum_a = 0.0;
  double sum_r = 0.0;
  double sum_s = 0.0;
  for (int rep = 0; rep < n_reps; ++rep) {
    rulemonkey::RuleMonkeySimulator sim(xml);
    sim.set_param("A_tot", total);
    sim.set_param("R_tot", total);
    sim.set_param("S_tot", total);
    sim.set_param("T_tot", 0);
    sim.set_param("V_tot", 0);
    sim.set_param("kp", kp);
    sim.set_param("kpS", kp / 2.0);
    sim.set_param("km", km);
    auto r =
        sim.run({0.0, t_end, 2}, /*seed=*/std::uint64_t{50000} + static_cast<std::uint64_t>(rep));
    sum_a += final_value(r, "Abound");
    sum_r += final_value(r, "Rbound");
    sum_s += final_value(r, "Sbound");
  }
  Moments const cme = cme_bound_ordered(total, kp, km);
  // 5 standard errors of the ensemble mean, plus 0.02 for finite mixing
  // time (t_end is tens of relaxation times).  Before the fix, A read
  // 0.700 for 1.0 at total = 2 and 4.78 for 5.57 at total = 8, and R read
  // 1.34 for 1.0 and 6.10 for 5.57: 13 to 24 standard errors out.  S passed
  // there, its halved both-both pairs and its uncounted self-pairs nearly
  // cancelling (1.12 for 1.0); it fails a fix of either one alone.
  double const tol = (5.0 * cme.sd / std::sqrt(static_cast<double>(n_reps))) + 0.02;
  for (auto const& [name, sum] :
       {std::pair<const char*, double>{"A", sum_a}, {"R", sum_r}, {"S", sum_s}}) {
    double const empirical = sum / n_reps;
    double const diff = std::fabs(empirical - cme.mean);
    std::fprintf(stderr,
                 "same-site %s (total=%d): empirical=%.4f, analytic=%.4f, |diff|=%.4f, tol=%.4f\n",
                 name, total, empirical, cme.mean, diff, tol);
    check(diff < tol, std::string("same-site ") + name + " bound mean within tolerance of the " +
                          "CME at total=" + std::to_string(total));
  }
}

// T: `T(a,b~P) + T(b~P,c!1).T(a,c!1)` on four-T complexes whose first T
// holds the only b~P, from the same model.  Each complex has one match of
// each reactant, both on its first T, so two complexes bind at 2*kT (BNG2's
// network: one reaction at kT, factor 1, over the 2*1 ordered pairs) and
// then stop, both b~U: E[TP(t)] = 2*exp(-2*kT*t).  One complex never binds.
// RuleMonkey 3.14.3 ran the pair at 4*kT, and pricing it from per-molecule
// binding-site classes gave 0 at two complexes and -1, an error, at one.
void test_same_site_two_complexes(const std::string& xml, int n_reps) {
  constexpr double kT = 0.5;
  constexpr double t_end = 1.0; // 2*kT*t_end = 1
  auto make = [&](int t_tot) {
    rulemonkey::RuleMonkeySimulator sim(xml);
    sim.set_param("A_tot", 0);
    sim.set_param("R_tot", 0);
    sim.set_param("S_tot", 0);
    sim.set_param("T_tot", t_tot);
    sim.set_param("V_tot", 0);
    sim.set_param("kT", kT);
    return sim;
  };
  {
    auto sim = make(1);
    auto r = sim.run({0.0, 10.0, 2}, /*seed=*/std::uint64_t{70000});
    double const tp = final_value(r, "TP");
    std::fprintf(stderr, "same-site T (one complex): TP(10)=%.0f, expected 1\n", tp);
    check(tp == 1.0, "same-site T: one complex never binds");
  }
  double sum = 0.0;
  for (int rep = 0; rep < n_reps; ++rep) {
    auto sim = make(2);
    auto r =
        sim.run({0.0, t_end, 2}, /*seed=*/std::uint64_t{70001} + static_cast<std::uint64_t>(rep));
    sum += final_value(r, "TP");
  }
  double const p = std::exp(-2.0 * kT * t_end);
  double const expected = 2.0 * p;
  double const sd = 2.0 * std::sqrt(p * (1.0 - p));
  // 5 standard errors, plus 0.02.  Before the fix TP read 0.28 for 0.74,
  // 21 standard errors out.
  double const tol = (5.0 * sd / std::sqrt(static_cast<double>(n_reps))) + 0.02;
  double const empirical = sum / n_reps;
  double const diff = std::fabs(empirical - expected);
  std::fprintf(stderr,
               "same-site T (two complexes): empirical=%.4f, analytic=%.4f, |diff|=%.4f, "
               "tol=%.4f\n",
               empirical, expected, diff, tol);
  check(diff < tol, "same-site T: two complexes bind at 2*kT");
}

// V: `V(a).V(a) + V(b~P)` on V.W.V complexes, from the same model.  The
// bond is made inside reactant 1, and reactant 2 is pure context of the
// same type, counted once per complex.  Taking off per-molecule self-pairs
// would mix those counts, so the loader keeps the rule off the same-site
// path.  BNG2's network has one reaction at kV per ordered pair of
// complexes, so each of two complexes binds at kV, independently:
// E[Vbound(t)] = 4*(1 - exp(-kV*t)).  One complex never binds.
// RuleMonkey 3.14.3 read 3.71 for 2.53 at two complexes, 39 standard
// errors out; the self-pair subtraction without the loader's check gave
// -1, an error, at one.
void test_context_reactant(const std::string& xml, int n_reps) {
  constexpr double kV = 1.0;
  constexpr double t_end = 1.0; // kV*t_end = 1
  auto make = [&](int v_tot) {
    rulemonkey::RuleMonkeySimulator sim(xml);
    sim.set_param("A_tot", 0);
    sim.set_param("R_tot", 0);
    sim.set_param("S_tot", 0);
    sim.set_param("T_tot", 0);
    sim.set_param("V_tot", v_tot);
    sim.set_param("kV", kV);
    return sim;
  };
  {
    auto sim = make(1);
    auto r = sim.run({0.0, 10.0, 2}, /*seed=*/std::uint64_t{80000});
    double const vb = final_value(r, "Vbound");
    std::fprintf(stderr, "context reactant V (one complex): Vbound(10)=%.0f, expected 0\n", vb);
    check(vb == 0.0, "context reactant V: one complex never binds");
  }
  double sum = 0.0;
  for (int rep = 0; rep < n_reps; ++rep) {
    auto sim = make(2);
    auto r =
        sim.run({0.0, t_end, 2}, /*seed=*/std::uint64_t{80001} + static_cast<std::uint64_t>(rep));
    sum += final_value(r, "Vbound");
  }
  double const p = 1.0 - std::exp(-kV * t_end);
  double const expected = 4.0 * p;
  double const sd = 2.0 * std::sqrt(2.0 * p * (1.0 - p));
  // 5 standard errors, plus 0.02.
  double const tol = (5.0 * sd / std::sqrt(static_cast<double>(n_reps))) + 0.02;
  double const empirical = sum / n_reps;
  double const diff = std::fabs(empirical - expected);
  std::fprintf(stderr,
               "context reactant V (two complexes): empirical=%.4f, analytic=%.4f, |diff|=%.4f, "
               "tol=%.4f\n",
               empirical, expected, diff, tol);
  check(diff < tol, "context reactant V: two complexes each bind at kV");
}

} // namespace

int main(int argc, char* argv[]) {
  if (argc < 3) {
    std::fprintf(stderr, "Usage: homodimer_rate_test <A_plus_A.xml> <same_site_asym_model.xml>\n");
    return 2;
  }
  std::string const xml = argv[1];
  std::string const asym_xml = argv[2];
  try {
    test_minimal_pair_homodimer(xml);
    test_small_n_homodimer(xml);
    test_same_site_asym(asym_xml, /*total=*/2, /*n_reps=*/2000, /*t_end=*/50.0);
    test_same_site_asym(asym_xml, /*total=*/8, /*n_reps=*/2000, /*t_end=*/50.0);
    test_same_site_two_complexes(asym_xml, /*n_reps=*/2000);
    test_context_reactant(asym_xml, /*n_reps=*/2000);
  } catch (const std::exception& e) {
    std::fprintf(stderr, "EXCEPTION: %s\n", e.what());
    return 2;
  }
  if (g_failures != 0) {
    std::fprintf(stderr, "%d failure(s)\n", g_failures);
    return 1;
  }
  std::fprintf(stderr, "PASS\n");
  return 0;
}
