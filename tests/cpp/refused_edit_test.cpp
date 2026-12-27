// An edit of a paused session that makes a rate negative ends the session
// (issue #256).
//
// add_molecules, add_species, remove_species and set_species_count change
// the pool and then work out the rates.  A rate refused there (issue #147)
// threw out of the call with the molecules changed, the rules after the
// refused one at their old rates, and the session still open.  A caller who
// caught the error and mended the rate ran on with no warning: A(s~0) at
// t = 1 read 1362 for 736 after a refused addition, and 187 for 368 after a
// refused removal.  simulate() and step_to() already ended the session.
//
//   1. Each of the four calls, refused for its rate, names the rule and
//      leaves no session.  A new session, given the same changes in an order
//      that no rate refuses, decays as its closed form says.
//   2. A call refused for its arguments changes nothing: the session goes on
//      to the same state, event for event, as one that never made the call.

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

using rulemonkey::RuleMonkeySimulator;

int g_failures = 0;

void check(bool ok, const std::string& msg) {
  if (!ok) {
    std::fprintf(stderr, "FAIL: %s\n", msg.c_str());
    ++g_failures;
  }
}

// The message `f` throws, or "" if it returns.
template <typename F> std::string refusal(const F& f) {
  try {
    f();
  } catch (const std::runtime_error& e) {
    return e.what();
  }
  return "";
}

double observable(RuleMonkeySimulator& sim, const std::string& name) {
  auto const names = sim.observable_names();
  auto const values = sim.get_observable_values();
  for (std::size_t i = 0; i < names.size(); ++i)
    if (names[i] == name)
      return values[i];
  throw std::runtime_error("observable not found: " + name);
}

struct Edit {
  std::string name;
  bool adds; // 1000 A(s~0) from 1000, or takes 1000 from 2000
  std::function<void(RuleMonkeySimulator&)> make;
};

// f() is 5 at the seed, -5 after the edit, and 15 with 2000 V besides.
void set_up(RuleMonkeySimulator& sim, bool adds) {
  if (adds)
    return;
  sim.set_param("NA", 2000);
  sim.set_param("c", 1);
  sim.set_param("d", 3000);
}

void test_refused_for_its_rate(const std::string& xml, const std::string& scratch,
                               const Edit& edit) {
  RuleMonkeySimulator sim(xml);
  set_up(sim, edit.adds);
  sim.initialize(1);

  auto const what = refusal([&] { edit.make(sim); });
  check(what.find("rule 'RR1' (R1): rate function 'f' evaluated to -5 at t=0") != std::string::npos,
        edit.name + ": names the rule, the function and the value; got \"" + what + "\"");
  check(!sim.has_session(), edit.name + ": the session ends");

  // What a caller who carries on would do next.
  std::vector<std::pair<std::string, std::function<void()>>> const later = {
      {"add_molecules", [&] { sim.add_molecules("V", 2000); }},
      {"step_to", [&] { sim.step_to(1.0); }},
      {"get_observable_values", [&] { (void)sim.get_observable_values(); }},
      {"save_state", [&] { sim.save_state(scratch); }},
  };
  for (auto const& [name, call] : later)
    check(refusal(call).find("No active session") != std::string::npos,
          edit.name + ": " + name + " afterwards says there is no session");

  // The simulator goes on: the same changes, V first, are not refused.
  constexpr int kReps = 20;
  double const n0 = edit.adds ? 2000.0 : 1000.0;
  double sum = 0.0;
  for (int rep = 0; rep < kReps; ++rep) {
    sim.initialize(std::uint64_t{1} + static_cast<std::uint64_t>(rep));
    sim.add_molecules("V", 2000);
    edit.make(sim);
    check(observable(sim, "A0") == n0, edit.name + ": A(s~0) after the call");
    sim.step_to(1.0);
    sum += observable(sim, "A0");
  }
  // A0 is Binomial(n0, exp(-1)).
  double const p = std::exp(-1.0);
  double const mean = sum / kReps;
  double const tol = 4.0 * std::sqrt(n0 * p * (1.0 - p) / kReps);
  std::fprintf(stderr, "  %-34s mean=%8.3f  expect=%8.3f  tol=%.3f\n", edit.name.c_str(), mean,
               n0 * p, tol);
  check(std::fabs(mean - (n0 * p)) <= tol,
        edit.name + ": mean " + std::to_string(mean) + ", closed form " + std::to_string(n0 * p));
}

void test_refused_for_its_arguments(const std::string& xml) {
  RuleMonkeySimulator untouched(xml);
  untouched.initialize(7);
  untouched.step_to(0.5);
  untouched.step_to(1.0);

  std::vector<std::pair<std::string, std::function<void(RuleMonkeySimulator&)>>> const calls = {
      {"add_molecules of an unknown type", [](RuleMonkeySimulator& s) { s.add_molecules("Q", 1); }},
      {"add_species of no copies", [](RuleMonkeySimulator& s) { s.add_species("A(s~0)", 0); }},
      {"add_species without a state", [](RuleMonkeySimulator& s) { s.add_species("A(s)", 1); }},
      {"remove_species of too many",
       [](RuleMonkeySimulator& s) { s.remove_species("A(s~0)", 100000); }},
      {"set_species_count below 0",
       [](RuleMonkeySimulator& s) { s.set_species_count("A(s~0)", -1); }},
  };
  for (auto const& [name, call] : calls) {
    RuleMonkeySimulator sim(xml);
    sim.initialize(7);
    sim.step_to(0.5);
    check(!refusal([&, &call = call] { call(sim); }).empty(), name + ": is refused");
    check(sim.has_session(), name + ": the session goes on");
    if (!sim.has_session())
      continue;
    sim.step_to(1.0);
    check(sim.get_observable_values() == untouched.get_observable_values() &&
              sim.get_molecule_count("X") == untouched.get_molecule_count("X"),
          name + ": the run is the one without the call");
  }
}

} // namespace

int main(int argc, char** argv) {
  if (argc != 3) {
    std::fprintf(stderr, "usage: refused_edit_test <refused_edit_model.xml> <scratch>\n");
    return 2;
  }
  std::string const xml = argv[1];
  std::string const scratch = argv[2];
  try {
    std::vector<Edit> const edits = {
        {"add_molecules", true, [](RuleMonkeySimulator& s) { s.add_molecules("A", 1000); }},
        {"add_species", true, [](RuleMonkeySimulator& s) { s.add_species("A(s~0)", 1000); }},
        {"set_species_count, up", true,
         [](RuleMonkeySimulator& s) { s.set_species_count("A(s~0)", 2000); }},
        {"remove_species", false, [](RuleMonkeySimulator& s) { s.remove_species("A(s~0)", 1000); }},
        {"set_species_count, down", false,
         [](RuleMonkeySimulator& s) { s.set_species_count("A(s~0)", 1000); }},
    };
    for (auto const& edit : edits)
      test_refused_for_its_rate(xml, scratch, edit);
    test_refused_for_its_arguments(xml);
  } catch (const std::exception& e) {
    std::fprintf(stderr, "FAIL: unexpected exception: %s\n", e.what());
    return 1;
  }
  if (g_failures > 0) {
    std::fprintf(stderr, "%d check(s) failed\n", g_failures);
    return 1;
  }
  std::fprintf(stderr, "refused_edit_test: all checks passed\n");
  return 0;
}
