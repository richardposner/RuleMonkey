// A local rate reads the clock only where the evaluator does.
//
// The loader decides, for every rate law, whether its propensity can move
// with the clock alone (RateLaw::rate_tracks_time) and, for a local rate,
// whether it reads anything global at all (local_rate_tracks_global).
// Either verdict is expensive for a local-rate rule: the engine reprices
// every instance of the rule at every event, and when the clock is read it
// places each event by integrating the hazard, repricing every instance at
// every integration node as well.  So a wrong "yes" is exact but costs
// O(instances) per event: before this test, the tagged rule below made
// 565,082 evaluations by t = 1 at seed 1, and its twin 200.
//
// The walk matched tokens by name, and took three names for the clock that
// are not:
//
//   fa(t) = k1*As(t)          a tag named `t`.  It names the molecule As is
//                             read at, and the evaluator drops it with the
//                             argument list (expr::strip_slot_call_args).
//   fc(x) = k1*time*Cs(x)     an observable named `time`.  The clock is the
//                             call `time()`; the bare word is the symbol.
//   fa(x) = t*As(x)           a parameter named `t`.  The bare `t` is RM's
//                             alias for the clock only while no model
//                             symbol takes the name (issue #87).
//
// Each fixture has a twin that renames the symbol and is otherwise the same
// model -- local_fcn_clock_names_twin_model, which reads `x`, `Vol` and
// `k1` -- so the assertions are exact, with no tolerance and nothing timed:
//
//   1. Same seed, same trajectory.  A rate that reads none of the clock
//      cannot be held wrongly by the path that assumes so.
//   2. Same seed, same count of per-instance local-rate evaluations, rule
//      by rule, from the RM_PRINT_TIMING report.  This is the defect: on
//      main the as-written arms reprice every instance per event, and the
//      twin prices each instance once at session build.  The count is also
//      held to a bound that does not refer to the twin, so that a change
//      that slowed both alike would still fail here.
//
// The converse is pinned too, since it is what a narrower walk would break:
// local_time_rate_bare_t_model reads the clock through the bare alias `t`
// in a function whose tag is also `t` (`lf(t) = (kl*t)*Aobs(t)`), and
// local_time_rate_bare_time_model through a bare `time` that no model
// symbol takes, which ExprTk calls as its zero-argument built-in.  Each
// must run exactly as local_time_rate_model, which reads the clock through
// `time()`.  Held at its last value instead, that rate is 0 from t = 0 and
// the rule never fires.  And the count is checked at session build on a
// FunctionProduct rule, so that it covers both factors' instances.

#include "rulemonkey/simulator.hpp"

#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

namespace {

int g_failures = 0;

void check(bool ok, const std::string& msg) {
  if (!ok) {
    std::fprintf(stdout, "FAIL: %s\n", msg.c_str());
    ++g_failures;
  }
}

// Each fixture seeds 100 dimers per rule, both molecules unmodified, so a
// rule starts with 200 instances.
constexpr unsigned long long kInstances = 200;

struct RuleLine {
  std::string id;
  unsigned long long fires = 0;
  long long evals = -1; // -1: the line carries no local_rate_evals field
};

struct Run {
  rulemonkey::Result result;
  std::vector<RuleLine> rules;
};

// The per-rule lines of the last `[RM per-rule]` block in `blob`.
std::vector<RuleLine> parse_last_block(const std::string& blob) {
  std::vector<RuleLine> rules;
  std::istringstream lines(blob);
  std::string line;
  bool in_block = false;
  while (std::getline(lines, line)) {
    if (line.rfind("[RM per-rule]", 0) == 0) {
      rules.clear();
      in_block = true;
      continue;
    }
    if (!in_block)
      continue;
    RuleLine r;
    char id[256] = {0};
    // NOLINTNEXTLINE(cert-err34-c) — fixture parsing of our own output.
    if (std::sscanf(line.c_str(), "  %255[^ ] (%*[^)]): fires=%llu", static_cast<char*>(id),
                    &r.fires) != 2) {
      in_block = false;
      continue;
    }
    r.id = id;
    auto const at = line.find("local_rate_evals=");
    if (at != std::string::npos)
      r.evals = std::stoll(line.substr(at + 17));
    rules.push_back(r);
  }
  return rules;
}

// Run `xml` and read back the per-rule report it wrote to the captured
// stderr.
Run run(const std::string& xml, std::uint64_t seed, const std::string& err_path,
        double t_end = 1.0) {
  Run out;
  rulemonkey::RuleMonkeySimulator sim(xml);
  rulemonkey::TimeSpec ts;
  ts.t_start = 0.0;
  ts.t_end = t_end;
  ts.n_points = 10;
  out.result = sim.run(ts, seed);
  std::fflush(stderr);
  std::ifstream const ef(err_path);
  std::stringstream ss;
  ss << ef.rdbuf();
  out.rules = parse_last_block(ss.str());
  return out;
}

// `as_written` and `twin` are the same model under different names: the
// same trajectory, and the same work rule by rule.
void check_twins(const Run& as_written, const Run& twin, const std::string& what) {
  check(as_written.result.time == twin.result.time, what + ": sample times differ");
  check(as_written.result.observable_data == twin.result.observable_data,
        what + ": trajectory differs from the twin's at the same seed");
  check(as_written.result.event_count == twin.result.event_count,
        what + ": " + std::to_string(as_written.result.event_count) + " events, the twin " +
            std::to_string(twin.result.event_count));
  check(as_written.rules.size() == twin.rules.size() && !twin.rules.empty(),
        what + ": expected one report line per rule in both runs, got " +
            std::to_string(as_written.rules.size()) + " and " + std::to_string(twin.rules.size()));
  for (size_t i = 0; i < as_written.rules.size() && i < twin.rules.size(); ++i) {
    const auto& a = as_written.rules[i];
    const auto& b = twin.rules[i];
    check(a.evals >= 0 && b.evals >= 0, what + "/" + a.id + ": no local_rate_evals reported");
    check(a.evals == b.evals, what + "/" + a.id + ": " + std::to_string(a.evals) +
                                  " local-rate evaluations, the twin " + std::to_string(b.evals) +
                                  " -- the rule is repricing instances no event touched");
  }
}

// What a rule's instances should cost, independent of any twin: one pricing
// each at session build, one more if a rate over a global is primed by a
// rescan at the first event (issue #40), and then only what the events
// touch -- here a dimer each, which the event deletes.  The floor is the
// session build's own pricing, so a count that stopped counting fails too.
void check_bounded(const Run& r, const std::string& what) {
  for (const auto& rule : r.rules) {
    unsigned long long const bound = (2 * kInstances) + (2 * rule.fires);
    check(rule.evals >= static_cast<long long>(kInstances) &&
              static_cast<unsigned long long>(rule.evals) <= bound,
          what + "/" + rule.id + ": " + std::to_string(rule.evals) +
              " local-rate evaluations over " + std::to_string(rule.fires) + " firings and " +
              std::to_string(kInstances) + " instances; between " + std::to_string(kInstances) +
              " and " + std::to_string(bound) + " expected");
  }
}

} // namespace

int main(int argc, char* argv[]) {
  if (argc < 9) {
    std::fprintf(stdout,
                 "Usage: local_fcn_clock_names_test <clock_names.xml> <clock_names_twin.xml>"
                 " <param_t.xml> <local_time_rate.xml> <local_time_rate_bare_t.xml>"
                 " <local_time_rate_bare_time.xml> <nf_function_product.xml>"
                 " <stderr_capture_path>\n");
    return 2;
  }
  const std::string names_xml = argv[1];
  const std::string twin_xml = argv[2];
  const std::string param_t_xml = argv[3];
  const std::string clock_xml = argv[4];
  const std::string bare_t_xml = argv[5];
  const std::string bare_time_xml = argv[6];
  const std::string product_xml = argv[7];
  const std::string err_path = argv[8];

  // Before the first run: the engine latches the gate into a function-local
  // static the first time a run finishes.  MSVC has no `setenv`, and the
  // Windows CI leg builds and runs this suite.
#ifdef _MSC_VER
  _putenv_s("RM_PRINT_TIMING", "1");
#else
  // NOLINTNEXTLINE(concurrency-mt-unsafe) — single-threaded fixture setup.
  setenv("RM_PRINT_TIMING", "1", 1);
#endif

  if (std::freopen(err_path.c_str(), "w", stderr) == nullptr) {
    std::fprintf(stdout, "FAIL: could not redirect stderr to %s\n", err_path.c_str());
    return 1;
  }

  try {
    for (std::uint64_t const seed : {1ULL, 2ULL}) {
      std::string const at = " (seed " + std::to_string(seed) + ")";
      Run const twin = run(twin_xml, seed, err_path);
      check_bounded(twin, "clock_names_twin" + at);

      // Tag `t` (rule 1) and observable `time` (rule 2).
      Run const names = run(names_xml, seed, err_path);
      check_twins(names, twin, "clock_names" + at);
      check_bounded(names, "clock_names" + at);

      // Parameter `t` (rule 1).
      Run const param_t = run(param_t_xml, seed, err_path);
      check_twins(param_t, twin, "param_t" + at);
      check_bounded(param_t, "param_t" + at);

      // The clock itself, through `time()`, the bare `t` and the bare
      // `time`.  All are integrated, which reprices at every node, so only
      // the twin check applies.  A rule that never fired would pass it vacuously against a
      // twin that never fired either; the clock fixture fires about 50
      // times by t = 1 (Lambda = 50 t^2).
      Run const clock = run(clock_xml, seed, err_path);
      Run const bare_t = run(bare_t_xml, seed, err_path);
      check_twins(bare_t, clock, "local_time_rate_bare_t" + at);
      Run const bare_time = run(bare_time_xml, seed, err_path);
      check_twins(bare_time, clock, "local_time_rate_bare_time" + at);
      check(!clock.rules.empty() && clock.rules[0].fires > 0,
            "local_time_rate" + at + ": the clock-driven rule never fired");
    }

    // The count covers both factors of a FunctionProduct rate law.  Run to
    // before the first event, it is the session build's pricing alone: each
    // of nf_function_product's 100 free A and 100 free B once.
    {
      Run const product = run(product_xml, 1, err_path, 1e-9);
      check(!product.rules.empty() && product.result.event_count == 0 &&
                product.rules[0].evals == 200,
            "nf_function_product: expected 200 local-rate evaluations at session build, got " +
                (product.rules.empty() ? std::string("no report")
                                       : std::to_string(product.rules[0].evals)));
    }
  } catch (const std::exception& e) {
    std::fflush(stderr);
    std::fprintf(stdout, "FAIL: run threw: %s\n", e.what());
    return 1;
  }

  if (g_failures == 0)
    std::fprintf(stdout, "local_fcn_clock_names_test: all checks passed\n");
  return g_failures == 0 ? 0 : 1;
}
