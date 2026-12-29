// The steps in which a rate that reads time() is integrated between events
// (issue #222).
//
// No step is longer than a thousandth of the call, so that a short call finds
// a narrow pulse, and every call then costs a thousand steps.  A session cut
// into 10,000 calls paid that 10,000 times over.
//
//   1. a rate that moves along a line hides nothing between two points, and has
//      no such limit: a call costs what a call with set_max_clock_step does.
//   2. it is integrated right all the same, in one call and in many, and one
//      that turns negative is refused as before.
//      One that would be negative only once its last reactant is gone is not,
//      though a step may look that far ahead.
//   3. set_max_clock_step takes the place of the thousandth, in every call that
//      runs the engine, and by default a short call still finds the pulse.
//   4. a jump to a very large rate is crossed.  The shortest step, rounded,
//      came out an ulp longer than itself at half of all times, and was tried
//      again for ever: a failure here is a hang.

#include "rulemonkey/simulator.hpp"

#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <functional>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

using rulemonkey::RuleMonkeySimulator;

int g_failures = 0;

void check(bool ok, const std::string& msg) {
  if (!ok) {
    std::fprintf(stderr, "FAIL: %s\n", msg.c_str());
    ++g_failures;
  }
}

double last(const rulemonkey::Result& r, const std::string& name) {
  for (std::size_t i = 0; i < r.observable_names.size(); ++i)
    if (r.observable_names[i] == name)
      return r.observable_data[i].back();
  throw std::runtime_error("no observable " + name);
}

std::string refusal(const std::function<void()>& call) {
  try {
    call();
  } catch (const std::runtime_error& e) {
    return e.what();
  }
  return "";
}

// Wall time of `n` calls of 0.005 each.
double timed_calls(RuleMonkeySimulator& sim, int n) {
  sim.initialize(3);
  auto const t0 = std::chrono::steady_clock::now();
  for (int i = 1; i <= n; ++i)
    sim.step_to(0.005 * i);
  auto const t1 = std::chrono::steady_clock::now();
  sim.destroy_session();
  return std::chrono::duration<double>(t1 - t0).count();
}

void test_cost(const std::string& affine_xml, const std::string& pulse_xml) {
  constexpr int kCalls = 1000;
  constexpr int kTimingReps = 3;
  constexpr double kMaxRatio = 12.0;
  RuleMonkeySimulator affine(affine_xml);
  affine.set_initial_amount("A(s~u)", 0); // the two then differ in their steps only
  affine.set_initial_amount("E()", 0);
  RuleMonkeySimulator stepped(pulse_xml);
  stepped.set_param("a", 2);
  stepped.set_param("p", 0);
  stepped.set_max_clock_step(0.005);
  double by_default = 1e300;
  double one_step = 1e300;
  for (int rep = 0; rep < kTimingReps; ++rep) {
    by_default = std::fmin(by_default, timed_calls(affine, kCalls));
    one_step = std::fmin(one_step, timed_calls(stepped, kCalls));
  }
  std::fprintf(stderr, "cost: %d calls take %.4fs, %.4fs at one step each -> %.2fx (min of %d)\n",
               kCalls, by_default, one_step, by_default / one_step, kTimingReps);
  check(by_default <= kMaxRatio * one_step, "a rate along a line costs a call few steps");
}

// Means at t = 3 over runs cut into `n_calls`, against closed forms.
void check_means(const std::string& xml, int n_calls) {
  constexpr int kReps = 400;
  struct Expected {
    const char* name;
    double mean;
    double variance;
  };
  double const p = -std::expm1(-0.9);                                        // 0.2 t^2/2 for each A
  Expected const expected[] = {{"Btot", 9.0, 9.0},                           // 2 t^2/2
                               {"Dtot", 4 * (15.0 - 4.5), 4 * (15.0 - 4.5)}, // 4 (5 t - t^2/2)
                               {"Ap", 50 * p, 50 * p * (1 - p)}};
  RuleMonkeySimulator sim(xml);
  sim.set_param("b", 4);
  sim.set_param("kl", 0.4);
  double sum[3] = {};
  for (int rep = 0; rep < kReps; ++rep) {
    sim.initialize(std::uint64_t{100} + static_cast<std::uint64_t>(rep));
    double t = 0.0;
    for (int i = 1; i <= n_calls; ++i) {
      double const next = 3.0 * i / n_calls;
      auto const r = sim.simulate(t, next, 1);
      t = next;
      if (i == n_calls)
        for (int k = 0; k < 3; ++k)
          sum[k] += last(r, expected[k].name);
    }
    sim.destroy_session();
  }
  for (int k = 0; k < 3; ++k) {
    double const mean = sum[k] / kReps;
    double const tol = 4.0 * std::sqrt(expected[k].variance / kReps);
    std::fprintf(stderr, "  %-5s %3d calls  mean=%8.3f  expect=%8.3f  tol=%.3f\n", expected[k].name,
                 n_calls, mean, expected[k].mean, tol);
    check(std::fabs(mean - expected[k].mean) <= tol,
          std::string(expected[k].name) + " in " + std::to_string(n_calls) + " calls");
  }
}

void test_affine_rates(const std::string& xml) {
  check_means(xml, 1);
  check_means(xml, 20);

  RuleMonkeySimulator sim(xml);
  sim.set_param("b", 4);
  auto const what = refusal([&] { (void)sim.run({0.0, 8.0, 1}, 1); });
  check(what.find("rate function 'falling' evaluated to -") != std::string::npos,
        "a rate that turns negative is refused; it says \"" + what + "\"");

  // `spent` is negative from t1 = 5 on, for as long as there is an E.  At
  // ke = 20 the last goes long before, and the run has nothing to refuse,
  // however far past t1 it is to go.  At ke = 1e-6 they are still there.
  sim.clear_param_overrides();
  sim.set_param("a", 0);
  sim.set_param("ke", 20);
  for (double const t_end : {8.0, 1e6}) {
    auto const spent = refusal([&] {
      for (std::uint64_t seed = 1; seed <= 20; ++seed)
        check(last(sim.run({0.0, t_end, 1}, seed), "Etot") == 0, "every E is used up");
    });
    check(spent.empty(), "a rate that only later would be negative; it says \"" + spent + "\"");
  }
  sim.set_param("ke", 1e-6);
  check(!refusal([&] {
           (void)sim.run({0.0, 8.0, 1}, 1);
         }).empty(),
        "a rate that is negative with molecules left is refused");
}

void test_pulse(const std::string& xml) {
  // 100 C expected, and some at every seed where the pulse is seen.
  auto const seen = [](const rulemonkey::Result& r) { return last(r, "Ctot") > 40; };
  rulemonkey::TimeSpec const whole{0.0, 10.0, 1};
  RuleMonkeySimulator sim(xml);

  sim.set_max_clock_step(0.002);
  check(seen(sim.run(whole, 1)), "run: a step as short as the pulse finds it");
  rulemonkey::EnsembleSpec reps;
  reps.n_reps = 2;
  reps.n_threads = 1;
  reps.keep_trajectories = true;
  for (const auto& r : sim.run_ensemble(whole, reps, 1).trajectories)
    check(seen(r), "run_ensemble: a step as short as the pulse finds it");
  rulemonkey::ScanSpec scan;
  scan.parameter = "a";
  scan.values = {0.0, 0.1};
  scan.per_point = whole;
  auto const count = [&](const rulemonkey::ScanResult& r) {
    std::vector<double> out;
    out.reserve(r.observable_endpoints.size());
    for (const auto& point : r.observable_endpoints)
      out.push_back(point.at(1)); // Ctot
    return out;
  };
  for (double const c : count(sim.parameter_scan(scan)))
    check(c > 40, "parameter_scan: a step as short as the pulse finds it");

  // One step over the whole call, whose nodes miss the pulse.
  sim.set_max_clock_step(10);
  check(last(sim.run(whole, 1), "Ctot") == 0, "run: the step set is the step taken");
  for (double const c : count(sim.parameter_scan(scan)))
    check(c == 0, "parameter_scan: the step set is the step taken");
  sim.initialize(1);
  check(last(sim.simulate(0.0, 10.0, 1), "Ctot") == 0, "simulate: the step set is the step taken");
  check(!refusal([&] { sim.set_max_clock_step(1); }).empty(), "refused during a session");
  sim.destroy_session();

  // By default a short call around the pulse finds it, as documented.
  sim.set_max_clock_step(0);
  sim.initialize(1);
  (void)sim.simulate(0.0, 5.5, 1);
  check(seen(sim.simulate(5.5, 6.5, 1)), "simulate: by default a short call finds the pulse");
  sim.destroy_session();

  for (double const dt :
       {-1.0, std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity()})
    check(!refusal([&] { sim.set_max_clock_step(dt); }).empty(),
          "a step of " + std::to_string(dt) + " is refused");
}

void test_jump_and_fall(const std::string& xml) {
  RuleMonkeySimulator sim(xml);
  sim.set_param("p", 0);
  sim.set_param("kj", 1e12);
  for (double const tj : {1.7, 2.9, 3.31, 5.3, 6.123, 7.77}) {
    sim.set_param("tj", tj);
    auto const r = sim.run({0.0, 8.0, 1, {tj, tj + 1e-6}}, 1);
    auto const& j = r.observable_data.at(2); // Jtot
    check(j.size() == 2 && j[0] == 20 && j[1] == 0,
          "every J goes at the jump at t = " + std::to_string(tj));
  }

  // The steps of this model are 0.02 long, and the rate is negative from 0.015
  // on while there is a J.  At this kf none is left by then.
  sim.set_param("kj", 0);
  sim.set_param("kf", 1e7);
  sim.set_param("tf", 0.015);
  auto const what = refusal([&] {
    check(last(sim.run({0.0, 20.0, 1}, 1), "Jtot") == 0, "every J is used up");
  });
  check(what.empty(), "a rate negative only later in the step; it says \"" + what + "\"");
}

} // namespace

int main(int argc, char** argv) {
  if (argc != 3) {
    std::fprintf(stderr, "usage: %s <clock_step_affine_model.xml> <clock_step_pulse_model.xml>\n",
                 argv[0]);
    return 2;
  }
  try {
    test_cost(argv[1], argv[2]);
    test_affine_rates(argv[1]);
    test_pulse(argv[2]);
    test_jump_and_fall(argv[2]);
  } catch (const std::exception& e) {
    std::fprintf(stderr, "FAIL: %s\n", e.what());
    return 1;
  }
  if (g_failures > 0) {
    std::fprintf(stderr, "\n%d assertion(s) failed\n", g_failures);
    return 1;
  }
  std::fprintf(stderr, "OK: the steps of a rate that reads time()\n");
  return 0;
}
