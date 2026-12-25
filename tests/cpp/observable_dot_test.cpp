// The kept count of an observable whose pattern joins molecules by `.`
// agrees with a full recount after every stretch of a run (issue #237).
//
// `Species E(s~1).E(s~0)` is counted at the E(s~1), and an event was followed
// by a recount only of molecules within the deepest pattern's bond count of
// it.  An E(s~0) that bound, left, changed state or was deleted three bonds
// from the E(s~1) left the count, and any rate that read it, at the old
// value.
//
// The fixture is tests/bng_oracle/models/observable_dot_joined.bngl, whose
// means the bng_oracle suite scores against BNG2.  Here the comparison is
// exact: simulate() reports the counts the event loop keeps, and
// get_observable_values() counts the same pool from scratch.

#include "rulemonkey/simulator.hpp"

#include <cstdint>
#include <cstdio>
#include <exception>
#include <string>
#include <vector>

int main(int argc, char* argv[]) {
  if (argc < 2) {
    std::fprintf(stderr, "Usage: observable_dot_test <observable_dot_joined.xml>\n");
    return 2;
  }
  int failures = 0;
  try {
    constexpr int kSegments = 40;
    constexpr double kLength = 0.5;
    for (std::uint64_t seed = 1; seed <= 3; ++seed) {
      rulemonkey::RuleMonkeySimulator sim(argv[1]);
      sim.initialize(seed);
      std::vector<bool> moved(sim.observable_names().size(), false);
      std::vector<double> first;
      for (int k = 0; k < kSegments; ++k) {
        // Counts read between samples must not disturb the ones kept.
        double const start = (k + 0.5) * kLength;
        sim.step_to(start);
        (void)sim.get_observable_values();
        rulemonkey::Result const r = sim.simulate(start, (k + 1) * kLength, 2);
        std::vector<double> const fresh = sim.get_observable_values();
        if (fresh.size() != r.observable_data.size() || fresh.size() != moved.size()) {
          std::fprintf(stderr, "FAIL: observable counts differ in number\n");
          return 1;
        }
        if (first.empty())
          first = fresh;
        for (std::size_t i = 0; i < fresh.size(); ++i) {
          double const kept = r.observable_data[i].back();
          moved[i] = moved[i] || fresh[i] != first[i];
          if (kept != fresh[i]) {
            std::fprintf(stderr, "FAIL: seed %d, t = %g: %s kept at %g, recounted %g\n",
                         static_cast<int>(seed), (k + 1) * kLength, r.observable_names[i].c_str(),
                         kept, fresh[i]);
            ++failures;
          }
        }
      }
      // A count that never changes would agree whatever the update did.
      for (std::size_t i = 0; i < moved.size(); ++i)
        if (!moved[i]) {
          std::fprintf(stderr, "FAIL: seed %d: %s never changed\n", static_cast<int>(seed),
                       sim.observable_names()[i].c_str());
          ++failures;
        }
    }
  } catch (const std::exception& e) {
    std::fprintf(stderr, "FAIL: run threw: %s\n", e.what());
    return 1;
  }
  if (failures == 0)
    std::printf("observable_dot_test: all checks passed\n");
  return failures == 0 ? 0 : 1;
}
