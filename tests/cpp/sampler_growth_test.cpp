// The tree a rule draws its molecules from keeps every count when it grows in
// an event that also deletes a molecule (issue #244).
//
// The tree was rebuilt from the molecules still live, which left the deleted
// one out, and that one's count was then taken off all the same.  Its slot
// was left one too low, so the next molecule in it was never drawn.  The
// rule's total stayed right, so nothing here shows in the counts: the test is
// that the recount audit passes after every event, which debug and ASan builds
// make (RM_RECOUNT_AUDIT_EVERY, set by CTest) and release builds do not.

#include "rulemonkey/simulator.hpp"

#include <cstdint>
#include <cstdio>
#include <exception>

int main(int argc, char* argv[]) {
  if (argc != 2) {
    std::fprintf(stderr, "Usage: sampler_growth_test <sampler_growth_model.xml>\n");
    return 2;
  }
  try {
    for (std::uint64_t seed = 1; seed <= 3; ++seed) {
      rulemonkey::RuleMonkeySimulator sim(argv[1]);
      rulemonkey::TimeSpec ts;
      ts.t_end = 1.0;
      ts.n_points = 1;
      rulemonkey::Result const r = sim.run(ts, seed);
      // 400 e^0.5 = 659, with the tree doubling at 400 on the way.
      if (r.observable_data.at(0).back() < 500) {
        std::fprintf(stderr, "FAIL: seed %d: the pool never grew\n", static_cast<int>(seed));
        return 1;
      }
    }
  } catch (const std::exception& e) {
    std::fprintf(stderr, "FAIL: run threw: %s\n", e.what());
    return 1;
  }
  std::printf("sampler_growth_test: all checks passed\n");
  return 0;
}
