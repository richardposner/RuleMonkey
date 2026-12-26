// A run's samples do not depend on the unit time is written in (issue #225).
//
// A sample is taken once the clock is within a tolerance of it.  The
// tolerance was 1e-12 of the call's span, but never less than 1e-15, so a run
// of 1e-15 or less had every sample within it at the start.  Each one read
// the seed state, with no warning.
//
// The fixture is A(s~0) -> A(s~1) at k.  Run to 1/k from one seed, every k
// draws the same events at the same fractions of the run, so the counts must
// be those of k = 1 exactly, on the grid and at explicit sample times.

#include "rulemonkey/simulator.hpp"

#include <cstdint>
#include <cstdio>
#include <exception>
#include <string>
#include <vector>

namespace {

std::vector<double> counts(const std::string& xml, double k, std::uint64_t seed, bool explicit_at) {
  rulemonkey::RuleMonkeySimulator sim(xml);
  sim.set_param("k", k);
  rulemonkey::TimeSpec ts;
  ts.t_end = 1.0 / k;
  if (explicit_at)
    ts.sample_times = {0.0, 0.25 / k, 0.5 / k, 1.0 / k};
  else
    ts.n_points = 4;
  return sim.run(ts, seed).observable_data.at(0);
}

} // namespace

int main(int argc, char* argv[]) {
  if (argc != 2) {
    std::fprintf(stderr, "Usage: short_span_test <short_span_model.xml>\n");
    return 2;
  }
  int failures = 0;
  try {
    for (bool const explicit_at : {false, true})
      for (std::uint64_t seed = 1; seed <= 5; ++seed) {
        std::vector<double> const want = counts(argv[1], 1.0, seed, explicit_at);
        if (want.back() < 500 || want.back() > 750) { // 632 +- 15
          std::fprintf(stderr, "FAIL: k = 1 reads %g at the end, for 632\n", want.back());
          ++failures;
        }
        // Powers of two scale every time in the run without rounding.
        for (double const k : {0x1p40, 0x1p50, 0x1p60, 0x1p200})
          if (counts(argv[1], k, seed, explicit_at) != want) {
            std::fprintf(stderr, "FAIL: seed %d, %s: k = %g differs from k = 1\n",
                         static_cast<int>(seed), explicit_at ? "sample_times" : "grid", k);
            ++failures;
          }
      }
  } catch (const std::exception& e) {
    std::fprintf(stderr, "FAIL: run threw: %s\n", e.what());
    return 1;
  }
  if (failures == 0)
    std::printf("short_span_test: all checks passed\n");
  return failures == 0 ? 0 : 1;
}
