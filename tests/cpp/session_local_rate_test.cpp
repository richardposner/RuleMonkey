// Local rates after a paused session's add_molecules, add_species and
// remove_species (issues #238, #239).
//
// These calls change the pool outside the event loop, so each has to bring
// every stored rate up to date itself.  Three ways one was left stale, each
// with no warning:
//
//   1. A new molecule that took the slot of a deleted one was priced from
//      the deleted molecule's entry in the per-molecule observable table,
//      which was refreshed only after the rates were (issue #238).
//      deleted_local_rate_model, with 500 A(s~0) added at t = 0.5: A(s~1)
//      at 0.55 read 26.7 for 46.0.
//   2. add_molecules did not reprice a rule whose local rate also reads a
//      global observable (issue #239).  session_global_rate_model, with V
//      raised from 0 to 400: no U ever flipped, for 220.3 of 400.
//   3. The event loop reprices such a rule only when the observable differs
//      from the value it last priced the rule at, and the calls did not
//      update that value.  An event that brought the observable back to it
//      left the rates of the value in between: with one V added and then
//      deleted, every U went on to flip with no V in the system.
//
// The means are checked against their closed forms.  A sum of independent
// binomials has a variance below its mean, so four times sqrt(mean / reps)
// bounds four standard errors.  The checks for 3 hold at every seed.

#include "rulemonkey/simulator.hpp"

#include <cmath>
#include <cstdint>
#include <cstdio>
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

double observable(RuleMonkeySimulator& sim, const std::string& name) {
  auto const names = sim.observable_names();
  auto const values = sim.get_observable_values();
  for (std::size_t i = 0; i < names.size(); ++i)
    if (names[i] == name)
      return values[i];
  throw std::runtime_error("observable not found: " + name);
}

void check_mean(const std::string& what, double sum, int reps, double expect) {
  double const mean = sum / reps;
  double const tol = 4.0 * std::sqrt(expect / reps);
  std::fprintf(stderr, "  %-44s mean=%8.3f  expect=%8.3f  tol=%.3f\n", what.c_str(), mean, expect,
               tol);
  check(std::fabs(mean - expect) <= tol,
        what + ": mean " + std::to_string(mean) + ", closed form " + std::to_string(expect));
}

// How an arm adds its molecules.  Both calls make the same ones here.
enum class Via { kAddMolecules, kAddSpecies };

const char* name_of(Via via) { return via == Via::kAddMolecules ? "add_molecules" : "add_species"; }

void add(RuleMonkeySimulator& sim, Via via, const std::string& type, const std::string& species,
         int count) {
  if (via == Via::kAddMolecules)
    sim.add_molecules(type, count);
  else
    sim.add_species(species, count);
}

// 1. Reused slots.  Each A is deleted at 5 and flips at 1 while it lasts, so
// `removed` and `added` A(s~0) at t1 each move the mean of A(s~1) at t2 by
// the chance that one of them has flipped and is still there.
void test_reused_slots(const std::string& xml, const std::string& what, Via via, double t1,
                       double t2, int removed, int added) {
  constexpr int kReps = 200;
  constexpr double kN = 1000.0;
  double sum = 0.0;
  for (int rep = 0; rep < kReps; ++rep) {
    RuleMonkeySimulator sim(xml);
    sim.initialize(std::uint64_t{1} + static_cast<std::uint64_t>(rep));
    sim.step_to(t1);
    if (removed > 0)
      sim.remove_species("A(s~0)", removed);
    if (added > 0)
      add(sim, via, "A", "A(s~0)", added);
    sim.step_to(t2);
    sum += observable(sim, "A1");
  }
  auto flipped_after = [](double t) { return std::exp(-5.0 * t) * (1.0 - std::exp(-t)); };
  check_mean(what, sum, kReps,
             (kN * flipped_after(t2)) + ((added - removed) * flipped_after(t2 - t1)));
}

// 2. The global moves from outside the event loop.  With V at `v0` until
// t = 1 and at `v1` from then on, U(m~1) at t = 3 is
// Binomial(400, 1 - exp(-0.001*(v0 + 2*v1))).
void test_global_moved(const std::string& xml, const std::string& what, Via via, int v0, int v1) {
  constexpr int kReps = 50;
  double sum = 0.0;
  for (int rep = 0; rep < kReps; ++rep) {
    RuleMonkeySimulator sim(xml);
    sim.set_param("NV", v0);
    sim.initialize(std::uint64_t{1} + static_cast<std::uint64_t>(rep));
    sim.step_to(1.0);
    if (v1 > v0)
      add(sim, via, "V", "V()", v1 - v0);
    else
      sim.remove_species("V()", v0 - v1);
    check(observable(sim, "Vol") == v1, what + ": Vol after the call");
    sim.step_to(3.0);
    sum += observable(sim, "U1");
  }
  check_mean(what, sum, kReps, 400.0 * (1.0 - std::exp(-0.001 * (v0 + (2.0 * v1)))));
}

// 3a. Vol falls to 0 in an event, goes to 1 in the call, and falls to 0
// again in an event.  Once it is 0 no U can flip.  V's deletion, at 4, is
// the first event after the call in about 9 runs of 10, against 0.4 for all
// the flips together.
void test_global_added_then_deleted(const std::string& xml, Via via) {
  std::string const what = std::string("one V, ") + name_of(via) + ", then deleted";
  for (std::uint64_t seed = 1; seed <= 10; ++seed) {
    RuleMonkeySimulator sim(xml);
    sim.set_param("NV", 1);
    sim.set_param("kdel", 4);
    sim.initialize(seed);
    sim.step_to(20.0);
    add(sim, via, "V", "V()", 1);
    sim.step_to(40.0);
    check(observable(sim, "Vol") == 0.0, what + ": V is gone");
    double const flipped = observable(sim, "U1");
    sim.step_to(5000.0);
    double const later = observable(sim, "U1");
    check(later == flipped, what + ", seed " + std::to_string(seed) + ": U1 went from " +
                                std::to_string(flipped) + " to " + std::to_string(later) +
                                " with no V in the system");
  }
}

// 3b. Vol is 1 at the last event, goes to 0 in remove_species, and back to 1
// in an event.  Every U then flips, at 1 each.
void test_global_removed_then_made(const std::string& xml) {
  std::string const what = "one V, remove_species, then made again";
  for (std::uint64_t seed = 1; seed <= 10; ++seed) {
    RuleMonkeySimulator sim(xml);
    sim.set_param("NV", 1);
    sim.set_param("kf", 1);
    sim.set_param("kconv", 1);
    sim.initialize(seed);
    sim.step_to(0.5);
    sim.add_species("S()", 1);
    sim.remove_species("V()", 1);
    sim.step_to(100.0);
    check(observable(sim, "Vol") == 1.0, what + ": S became V");
    double const flipped = observable(sim, "U1");
    check(flipped == 400.0, what + ", seed " + std::to_string(seed) + ": U1 stopped at " +
                                std::to_string(flipped) + " of 400");
  }
}

} // namespace

int main(int argc, char** argv) {
  if (argc != 3) {
    std::fprintf(stderr,
                 "usage: %s <deleted_local_rate_model.xml> <session_global_rate_model.xml>\n",
                 argv[0]);
    return 2;
  }
  std::string const local_xml = argv[1];
  std::string const global_xml = argv[2];
  try {
    test_reused_slots(local_xml, "A, add_species", Via::kAddSpecies, 0.5, 0.55, 0, 500);
    test_reused_slots(local_xml, "A, add_molecules", Via::kAddMolecules, 0.5, 0.55, 0, 500);
    test_reused_slots(local_xml, "A, remove_species", Via::kAddSpecies, 0.1, 0.3, 300, 0);
    test_reused_slots(local_xml, "A, remove_species then add_species", Via::kAddSpecies, 0.1, 0.3,
                      300, 500);
    test_global_moved(global_xml, "V from 0 to 400, add_molecules", Via::kAddMolecules, 0, 400);
    test_global_moved(global_xml, "V from 0 to 400, add_species", Via::kAddSpecies, 0, 400);
    test_global_moved(global_xml, "V from 400 to 100, remove_species", Via::kAddSpecies, 400, 100);
    test_global_added_then_deleted(global_xml, Via::kAddMolecules);
    test_global_added_then_deleted(global_xml, Via::kAddSpecies);
    test_global_removed_then_made(global_xml);
  } catch (const std::exception& e) {
    std::fprintf(stderr, "FAIL: exception: %s\n", e.what());
    return 1;
  }
  if (g_failures != 0) {
    std::fprintf(stderr, "session_local_rate_test: %d failure(s)\n", g_failures);
    return 1;
  }
  std::fprintf(stderr, "session_local_rate_test: OK\n");
  return 0;
}
