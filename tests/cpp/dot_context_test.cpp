// A context reactant pattern joined by `.` is drawn without null events
// (issue #216).
//
// `E(s~1).E(s~0) + S(x~p) -> E(s~1).E(s~0) + S(x~u)` has a reactant pattern
// the rule does not transform, whose two molecules no pattern bond joins.
// RuleMonkey priced it right, one reaction per matching complex, but drew it
// by walking the pattern's bonds out of the seed molecule, which never
// reaches the second E.  Every draw was a null event: on the issue's model,
// 154 null events and no firing by t = 10, S(x~p) held at 500 against BNG2's
// 370.4.  The unimolecular sampler placed the `.`-joined piece only after
// committing to one bond, so `Ag(b!1).Bg(a!1).Bg(x~p)` on an A bonded to a
// B(x~u) and a B(x~p) dead-ended on half its draws.  And under -no-bscb,
// with both reactants in one complex, it drew one embedding of the context
// pattern at random and rejected it if it ran through the other reactant,
// firing the pair at a fraction of its rate.
//
// The fixtures are tests/bng_oracle/models/context_dot_joined.bngl and
// context_dot_joined_b.bngl, where the bng_oracle suite scores every
// channel's rate against BNG2's network.  This test pins what the rate alone
// does not show: no draw of any of their rules is wasted.  The catalyst and
// substrate types of each channel are its own, the two reactants of every
// bimolecular rule always sit in different complexes, and each context
// pattern's representative molecule always has a complete embedding, so the
// models have no null event to make.  Main made 2168 at seed 1 of the
// first.  A count left stale by an event elsewhere in the complex shows up
// here too: the complex stays in the matching set after its last match is
// gone, and every draw of it is a null event.  Then the issue's rule on its
// own, and the same-complex pair under -no-bscb, against their closed forms.
//
// context_site_choice.bngl (issue #236) holds the same requirement on context
// patterns their bonds do join, through a molecule with two sites the next
// bond could use.  Count and draw both took the first site, so where only the
// second led to a match the rule never fired, and made no null event either:
// for that model it is the fire counts below that catch the defect.

#include "rulemonkey/simulator.hpp"

#include <cmath>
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

struct Report {
  long long null_events = -1;
  std::vector<std::pair<std::string, unsigned long long>> fires; // by rule name
};

// The last `[RM timing]` line and the `[RM per-rule]` block after it.
Report parse_report(const std::string& blob) {
  Report rep;
  std::istringstream lines(blob);
  std::string line;
  bool in_block = false;
  while (std::getline(lines, line)) {
    auto const at = line.find("[RM timing] events=");
    if (at != std::string::npos) {
      auto const n = line.find("null=");
      rep.null_events = (n == std::string::npos) ? -1 : std::stoll(line.substr(n + 5));
      rep.fires.clear();
      in_block = false;
      continue;
    }
    if (line.rfind("[RM per-rule]", 0) == 0) {
      in_block = true;
      continue;
    }
    if (!in_block)
      continue;
    char name[256] = {0};
    unsigned long long fires = 0;
    // NOLINTNEXTLINE(cert-err34-c) — fixture parsing of our own output.
    if (std::sscanf(line.c_str(), "  %*[^ ] (%255[^)]): fires=%llu", static_cast<char*>(name),
                    &fires) != 2) {
      in_block = false;
      continue;
    }
    rep.fires.emplace_back(name, fires);
  }
  return rep;
}

struct Run {
  rulemonkey::Result result;
  Report report;
};

Run run(const std::string& xml, std::uint64_t seed, const std::string& err_path, double t_end) {
  Run out;
  rulemonkey::RuleMonkeySimulator sim(xml);
  out.result = sim.run({0.0, t_end, 2}, seed);
  std::fflush(stderr);
  std::ifstream const ef(err_path);
  std::stringstream ss;
  ss << ef.rdbuf();
  out.report = parse_report(ss.str());
  return out;
}

double final_value(const rulemonkey::Result& r, const std::string& name) {
  for (size_t i = 0; i < r.observable_names.size(); ++i)
    if (r.observable_names[i] == name)
      return r.observable_data[i].back();
  check(false, "observable not found: " + name);
  return 0.0;
}

// Every rule of an oracle model, the context rules and the rules moving the
// dynamic catalysts alike: none has a reason to make a null event.
void test_oracle_model(const std::string& model, const std::string& xml,
                       const std::vector<std::string>& context_rules, const std::string& err_path) {
  for (std::uint64_t seed = 1; seed <= 4; ++seed) {
    std::string const at = " (seed " + std::to_string(seed) + ")";
    Run const r = run(xml, seed, err_path, 20.0);
    check(r.report.null_events == 0,
          model + at + ": " + std::to_string(r.report.null_events) +
              " null events, expected none -- a draw of a context pattern failed to "
              "place a molecule the count had placed");
    for (const auto& name : context_rules) {
      unsigned long long fires = 0;
      bool found = false;
      for (const auto& [n, f] : r.report.fires)
        if (n == name) {
          fires = f;
          found = true;
        }
      std::string what = model;
      what += at;
      what += ": ";
      what += name;
      check(found, what + ": no report line");
      // Each fires 33 times or more on average by t = 20; zero is the defect.
      check(!found || fires >= 20,
            what + " fired " + std::to_string(fires) + " times, expected 33 or more");
    }
  }
}

// The issue's model as filed: 30 E dimers, 500 S(x~p), k = 1e-3, t = 10.
// S(x~p) is binomial with p = exp(-0.3), mean 370.41 and SD 9.80; the mean
// of 40 runs has SE 1.55, so 5 SE is 7.7.  Main held it at 500.
void test_issue_model(const std::string& xml, const std::string& err_path) {
  constexpr int kReps = 40;
  double const expected = 500.0 * std::exp(-1.0e-3 * 30.0 * 10.0);
  double const tol = 5.0 * std::sqrt(500.0 * std::exp(-0.3) * (1.0 - std::exp(-0.3)) / kReps);
  double sum = 0.0;
  long long nulls = 0;
  for (int rep = 0; rep < kReps; ++rep) {
    Run const r = run(xml, 300 + static_cast<std::uint64_t>(rep), err_path, 10.0);
    sum += final_value(r.result, "Sp");
    nulls += r.report.null_events;
  }
  double const mean = sum / kReps;
  check(std::abs(mean - expected) < tol, "dot_context_issue: Sp(10) mean " + std::to_string(mean) +
                                             ", expected " + std::to_string(expected) + " +- " +
                                             std::to_string(tol));
  check(nulls == 0, "dot_context_issue: " + std::to_string(nulls) +
                        " null events over the runs, expected none");
}

// Under -no-bscb, the two reactants of `E(s~1).E(s~0) + E(t~p)` in one
// linear trimer E(s~1,t~u)-E(s~0,t~u)-E(s~0,t~p): one reaction at k = 0.1,
// since one of slot A's two embeddings avoids the E(t~p).  E(t~p) survives
// to t = 10 with probability exp(-1) = 0.368; over 600 runs the SE is 0.020,
// so 5 SE is 0.098.  Rejecting a random embedding that overlaps gave
// exp(-0.5) = 0.607.
void test_same_complex(const std::string& xml, const std::string& err_path) {
  constexpr int kReps = 600;
  double const p = std::exp(-1.0);
  double const tol = 5.0 * std::sqrt(p * (1.0 - p) / kReps);
  double sum = 0.0;
  long long nulls = 0;
  for (int rep = 0; rep < kReps; ++rep) {
    rulemonkey::RuleMonkeySimulator sim(xml);
    sim.set_block_same_complex_binding(false);
    rulemonkey::Result const res = sim.run({0.0, 10.0, 2}, 700 + static_cast<std::uint64_t>(rep));
    std::fflush(stderr);
    std::ifstream const ef(err_path);
    std::stringstream ss;
    ss << ef.rdbuf();
    nulls += parse_report(ss.str()).null_events;
    sum += final_value(res, "Tp");
  }
  double const mean = sum / kReps;
  check(std::abs(mean - p) < tol, "dot_context_samecx: Tp(10) mean " + std::to_string(mean) +
                                      ", expected " + std::to_string(p) + " +- " +
                                      std::to_string(tol));
  check(nulls == 0, "dot_context_samecx: " + std::to_string(nulls) +
                        " null events over the runs, expected none");
}

} // namespace

int main(int argc, char* argv[]) {
  if (argc < 7) {
    std::fprintf(stdout, "Usage: dot_context_test <context_dot_joined.xml>"
                         " <context_dot_joined_b.xml> <dot_context_issue.xml>"
                         " <dot_context_samecx.xml> <context_site_choice.xml>"
                         " <stderr_capture_path>\n");
    return 2;
  }
  const std::string oracle_xml = argv[1];
  const std::string oracle_b_xml = argv[2];
  const std::string issue_xml = argv[3];
  const std::string samecx_xml = argv[4];
  const std::string choice_xml = argv[5];
  const std::string err_path = argv[6];

  // Before the first run: the engine latches the gate into a function-local
  // static the first time a run finishes.  MSVC has no `setenv`.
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
    test_oracle_model("context_dot_joined", oracle_xml,
                      {"R_dot_A",    "R_dot_B",     "R_any_A",   "R_mixed_A", "R_mixed_seed",
                       "R_hub_B",    "R_syn_dot",   "R_syn_hub", "R_flip_A",  "R_flip_B",
                       "R_flip_uni", "R_bond_A",    "R_bond_B",  "R_scaf_A",  "R_scaf_uni",
                       "R_piece_A",  "R_piece_uni", "R_sym_A",   "R_sym_uni", "R_cen_uni",
                       "R_wide_uni"},
                      err_path);
    test_oracle_model("context_dot_joined_b", oracle_b_xml, {"R_part_B", "R_flip_B", "R_cen_B"},
                      err_path);
    test_oracle_model("context_site_choice", choice_xml,
                      {"R_miss", "R_hit", "R_both", "R_bi_a", "R_bi_b", "R_tri_m", "R_tri_h",
                       "R_deep", "R_ring", "R_flip", "R_brk"},
                      err_path);
    test_issue_model(issue_xml, err_path);
    test_same_complex(samecx_xml, err_path);
  } catch (const std::exception& e) {
    std::fflush(stderr);
    std::fprintf(stdout, "FAIL: run threw: %s\n", e.what());
    return 1;
  }

  if (g_failures == 0)
    std::fprintf(stdout, "dot_context_test: all checks passed\n");
  return g_failures == 0 ? 0 : 1;
}
