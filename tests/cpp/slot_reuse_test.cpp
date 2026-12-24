// A molecule's slot taken by a molecule of another type in the same event.
//
// A molecule an event deletes keeps its count in every rule until the
// event's update takes it out.  That update chose which rules to visit by the
// type of the molecule in each touched slot.  When a later step of the same
// event had given the slot to a molecule of another type, the rules over the
// deleted type were not visited, and went on counting a molecule that was
// gone.  They fired too often, on molecules that were still there.
//
// Three ways to get there, each against a closed form, within four standard
// errors:
//
//   clamp after rule   A rule deletes an X, and the Fixed-species clamp adds a
//                      Y (slot_reuse_model.bngl).  X()(1) read 25.0 for 44.6
//                      and Z()(2) 99.5 for 63.3 (400 seeds).
//   clamp alone        The clamp deletes surplus copies of one held species
//                      and adds missing copies of another.  Moving 60 copies
//                      each way by remove_species and add_species on
//                      fixed_species_identity_model.xml sets that up.
//                      E(s~0,s~0,s~0)(3) read 48.0 for 39.6 (400 seeds).
//   rule alone         X() -> Y() with its Delete listed before its Add.
//                      BNG2 lists every Add first, so its XML never does this;
//                      slot_reuse_delete_first_model.xml has the two swapped
//                      by hand.  X()(1) read 0 for 44.6.

#include "rulemonkey/simulator.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <exception>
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

constexpr int kReps = 100;

std::size_t index_of(const std::vector<std::string>& names, const std::string& name) {
  for (std::size_t i = 0; i < names.size(); ++i)
    if (names[i] == name)
      return i;
  throw std::runtime_error("name not found: " + name);
}

void check_mean(const std::string& what, const std::vector<double>& values, double expect,
                double variance) {
  double sum = 0.0;
  for (double const v : values)
    sum += v;
  auto const n = static_cast<double>(values.size());
  double const mean = sum / n;
  double const tol = 4.0 * std::sqrt(variance / n);
  std::fprintf(stderr, "  %-10s mean=%9.3f  expect=%9.3f  tol=%.3f\n", what.c_str(), mean, expect,
               tol);
  check(std::fabs(mean - expect) <= tol,
        what + ": mean " + std::to_string(mean) + ", closed form " + std::to_string(expect));
}

// Both fixtures start 200 X, each of which leaves on its own: into `made` at
// 0.5, and some other way at 1.  `held`, if given, is a clamped observable and
// its count.
void check_two_exits(const std::string& xml, const std::string& made, const std::string& held,
                     double held_count) {
  std::fprintf(stderr, "%s\n", xml.c_str());
  constexpr double kX = 200.0;
  constexpr double kMade = 0.5;
  constexpr double kOut = 1.5;
  constexpr int kPoints = 3; // samples at 0, 1, 2, 3
  std::vector<std::vector<double>> x(kPoints + 1);
  std::vector<std::vector<double>> z(kPoints + 1);
  int off_clamp = 0;
  for (int rep = 0; rep < kReps; ++rep) {
    rulemonkey::RuleMonkeySimulator sim(xml);
    auto const r = sim.run({0.0, kPoints, kPoints}, static_cast<std::uint64_t>(rep) + 1);
    auto const& names = r.observable_names;
    for (int k = 0; k <= kPoints; ++k) {
      x[k].push_back(r.observable_data[index_of(names, "Xt")][k]);
      z[k].push_back(r.observable_data[index_of(names, made)][k]);
      if (!held.empty() && r.observable_data[index_of(names, held)][k] != held_count)
        ++off_clamp;
    }
  }
  check(off_clamp == 0,
        held + " is at its held count (" + std::to_string(off_clamp) + " samples off it)");
  for (int k = 1; k <= kPoints; ++k) {
    double const left = std::exp(-kOut * k);
    double const p = kMade / kOut * (1.0 - left);
    std::string const at = "(" + std::to_string(k) + ")";
    check_mean("Xt" + at, x[k], kX * left, kX * left * (1.0 - left));
    check_mean(made + at, z[k], kX * p, kX * p * (1.0 - p));
  }
}

// fixed_species_identity_model.xml holds E(s~0,s~0,s~1) and A(a,b) at 100.
// The first event after the two calls below deletes 60 of the one and makes
// 60 of the other.  E(s~0,s~0,s~0) is Poisson, fed at ke10*100 = 20 and lost at
// 3*ke01 = 0.3.  The 60 extra copies feed it too, until that first event:
// under 0.1 of a molecule by t = 3.
void check_clamp_alone(const std::string& xml) {
  std::fprintf(stderr, "%s\n", xml.c_str());
  std::vector<double> e000;
  int off_clamp = 0;
  for (int rep = 0; rep < kReps; ++rep) {
    rulemonkey::RuleMonkeySimulator sim(xml);
    sim.initialize(static_cast<std::uint64_t>(rep) + 1);
    auto const names = sim.observable_names();
    sim.step_to(0.5);
    sim.remove_species("A(a,b)", 60);
    sim.add_species("E(s~0,s~0,s~1)", 60);
    sim.step_to(3.0);
    auto const obs = sim.get_observable_values();
    e000.push_back(obs[index_of(names, "E000")]);
    if (obs[index_of(names, "E001")] != 100.0 || obs[index_of(names, "Afree")] != 100.0)
      ++off_clamp;
  }
  check(off_clamp == 0,
        "E001 and Afree are back at 100 (" + std::to_string(off_clamp) + " runs where one is not)");
  double const expect = 20.0 / 0.3 * (1.0 - std::exp(-0.3 * 3.0));
  check_mean("E000(3)", e000, expect, expect);
}

} // namespace

int main(int argc, char** argv) {
  if (argc != 4) {
    std::fprintf(stderr,
                 "usage: %s <slot_reuse_model.xml> <fixed_species_identity_model.xml> "
                 "<slot_reuse_delete_first_model.xml>\n",
                 argv[0]);
    return 2;
  }
  try {
    check_two_exits(argv[1], "Zt", "Y0", 10.0);
    check_clamp_alone(argv[2]);
    check_two_exits(argv[3], "Zt", "", 0.0);
  } catch (const std::exception& e) {
    std::fprintf(stderr, "FAIL: exception: %s\n", e.what());
    return 1;
  }
  if (g_failures != 0) {
    std::fprintf(stderr, "slot_reuse_test: %d failure(s)\n", g_failures);
    return 1;
  }
  std::fprintf(stderr, "slot_reuse_test: OK\n");
  return 0;
}
