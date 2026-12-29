// What a Fixed (`$`) species costs an event, and what holds it at its count
// (issue #217).
//
// The clamp scanned every molecule of the Fixed species' type after every
// event, to count its copies.  With $L(r) at 100,000, a run cost some 50 times
// the same run without the `$`, whether or not a rule touched L.  The engine
// keeps a list of the copies now, brought up to date with the molecules an
// event touched.
//
//   1. cost: the fixture's events do not depend on how many copies the bath
//      holds, so their wall time at 100,000 stays within a small factor of
//      that at 1,000.  Not run in builds with the list's self-check, which
//      scans the pool after each event.
//   2. the list has to follow every change of the pool from outside the event
//      loop too.  After each, the next event puts L(r) back at its count, and
//      it stays there.

#include "rulemonkey/simulator.hpp"

#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <functional>
#include <stdexcept>
#include <string>
#include <utility>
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

double observable(RuleMonkeySimulator& sim, const std::string& name) {
  auto const names = sim.observable_names();
  auto const values = sim.get_observable_values();
  for (std::size_t i = 0; i < names.size(); ++i)
    if (names[i] == name)
      return values[i];
  throw std::runtime_error("no observable " + name);
}

// Wall time of the events alone, not of seeding a larger pool.
double timed_run(const std::string& xml, double l0, double& bound) {
  RuleMonkeySimulator sim(xml);
  sim.set_param("L0", l0);
  sim.initialize(7);
  auto const t0 = std::chrono::steady_clock::now();
  sim.step_to(10.0);
  auto const t1 = std::chrono::steady_clock::now();
  check(observable(sim, "Lfree") == l0, "L(r) is held at " + std::to_string(l0));
  bound = observable(sim, "LE");
  return std::chrono::duration<double>(t1 - t0).count();
}

void test_cost(const std::string& xml) {
  constexpr int kTimingReps = 3;
  constexpr double kMaxRatio = 8.0;
  double small = 1e300;
  double large = 1e300;
  double bound_small = 0;
  double bound_large = 0;
  for (int rep = 0; rep < kTimingReps; ++rep) {
    small = std::fmin(small, timed_run(xml, 1000, bound_small));
    large = std::fmin(large, timed_run(xml, 100000, bound_large));
  }
  std::fprintf(stderr, "cost: %.4fs at 1,000 copies, %.4fs at 100,000 -> %.2fx (min of %d)\n",
               small, large, large / small, kTimingReps);
  // Bound, E is Binomial(500, 1/2): the runs do the same work.
  double const tol = 5.0 * std::sqrt(500 * 0.25);
  check(std::fabs(bound_small - 250) < tol && std::fabs(bound_large - 250) < tol,
        "half of E is bound at either count");
  check(large <= kMaxRatio * small, "an event costs the same whatever the count of $L");
}

// `saved` is a file to write: a session with 30 L(r) more than the clamp holds.
void test_held_after_edits(const std::string& xml, const std::string& saved) {
  {
    RuleMonkeySimulator sim(xml);
    sim.initialize(3);
    sim.step_to(1.0);
    sim.add_molecules("L", 30);
    sim.save_state(saved);
  }

  std::vector<std::pair<std::string, std::function<void(RuleMonkeySimulator&)>>> const edits = {
      {"no edit", [](RuleMonkeySimulator&) {}},
      {"add_molecules", [](RuleMonkeySimulator& s) { s.add_molecules("L", 50); }},
      {"add_species", [](RuleMonkeySimulator& s) { s.add_species("L(r)", 50); }},
      {"add_species, bound", [](RuleMonkeySimulator& s) { s.add_species("L(r!1).E(s!1,x~0)", 9); }},
      {"remove_species", [](RuleMonkeySimulator& s) { s.remove_species("L(r)", 50); }},
      {"set_species_count", [](RuleMonkeySimulator& s) { s.set_species_count("L(r)", 7); }},
      {"load_state", [&](RuleMonkeySimulator& s) { s.load_state(saved); }},
      {"a new session",
       [](RuleMonkeySimulator& s) {
         s.destroy_session();
         s.set_param("L0", 40);
         s.initialize(5);
       }},
  };
  for (auto const& [name, edit] : edits) {
    RuleMonkeySimulator sim(xml);
    sim.initialize(11);
    sim.step_to(1.0);
    edit(sim);
    double const held = sim.get_parameter("L0");
    for (int i = 0; i < 7; ++i) {
      double const t = 1.5 + (0.5 * i);
      sim.step_to(t);
      double const free = observable(sim, "Lfree");
      if (free != held) {
        check(false, name + ": L(r) is " + std::to_string(free) + " at t=" + std::to_string(t) +
                         ", want " + std::to_string(held));
        break;
      }
      check(sim.get_molecule_count("L") == static_cast<int>(held + observable(sim, "LE")),
            name + ": every L is free or bound");
    }
  }
}

} // namespace

int main(int argc, char** argv) {
  bool const timing = argc == 3;
  if (!timing && (argc != 4 || std::string(argv[3]) != "--no-timing")) {
    std::fprintf(stderr, "usage: %s <fixed_species_cost_model.xml> <scratch file> [--no-timing]\n",
                 argv[0]);
    return 2;
  }
  try {
    if (timing)
      test_cost(argv[1]);
    test_held_after_edits(argv[1], argv[2]);
  } catch (const std::exception& e) {
    std::fprintf(stderr, "FAIL: %s\n", e.what());
    return 1;
  }
  if (g_failures > 0) {
    std::fprintf(stderr, "\n%d assertion(s) failed\n", g_failures);
    return 1;
  }
  std::fprintf(stderr, "OK: a Fixed species is held at its count, at no cost to an event\n");
  return 0;
}
