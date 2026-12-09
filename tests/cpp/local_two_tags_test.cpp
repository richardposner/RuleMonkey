// Local rate laws that read two tags (issue #183).
//
// BNG2 reads each tag of a rate law at the molecule or complex it sits on.
// RM prices a local rate law as one factor per reactant pattern, each read
// at one molecule or over one complex, so at load it takes a rate law that
// reads two places apart into a factor for each, and refuses, as a
// Severity::Error, one it cannot take apart: a sum or a built-in of both
// tags, or two places in one reactant pattern.  The refused rule keeps the
// reading RM gave it before, so --ignore-unsupported still runs it.  The
// rate laws RM takes apart are pinned against BNG2 by the local_two_tags
// model of the BNG2-oracle suite.  This test pins:
//
//   * the exact set of rules local_two_tags_model.xml refuses (its header
//     comment gives the shape of each), the element each refusal names, and
//     that each message names both tags where they sit, by the rule's names
//     for them, and the span of the rate law that reads both, as written,
//     where there is one;
//   * which of the fixture's rules that read an observable both at a tag and
//     bare are warned (#38): those whose mixed reading RM still evaluates,
//     and not those whose rate law RM took apart so that the bare reading
//     is a part of its own;
//   * that the refused model still runs, for --ignore-unsupported;
//   * that the oracle model, every rate law of which RM takes apart, loads
//     with no error or warning, and that the functions RM adds for the
//     factors are not among the model's global functions;
//   * that a factor that goes negative stops the run with a message that
//     says what the function it names is, and that a rate law whose signs
//     do not cancel, `(-fA17(x))*fB17(y)` in place of the oracle model's
//     `(-fA17(x))*(-fB17(y))`, stops it too, as any negative rate does,
//     rather than running at the rate's magnitude.

#include "rulemonkey/simulator.hpp"

#include <algorithm>
#include <cstdio>
#include <fstream>
#include <map>
#include <set>
#include <sstream>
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

// The two-tag refusals, by rule name ("Rule 'RR1' (sum_ab) has a rate law
// that reads ..."), with the element each names; every other Error besides.
struct Refusals {
  std::map<std::string, std::string> element_of;
  std::map<std::string, std::string> message_of;
  std::vector<std::string> other_errors;
};

Refusals refusals(const rulemonkey::RuleMonkeySimulator& sim) {
  Refusals out;
  for (const auto& f : sim.unsupported_features()) {
    if (f.severity != rulemonkey::Severity::Error)
      continue;
    auto const open = f.feature.find(" (");
    auto const close = f.feature.find(") has a rate law that reads ");
    if (open == std::string::npos || close == std::string::npos || close < open) {
      out.other_errors.push_back(f.element + ": " + f.feature);
      continue;
    }
    std::string const rule = f.feature.substr(open + 2, close - open - 2);
    check(out.element_of.count(rule) == 0U, "one refusal per rule: " + rule);
    out.element_of[rule] = f.element;
    out.message_of[rule] = f.feature;
  }
  return out;
}

const std::map<std::string, std::string> kRefused = {
    {"sum_ab", "RateLaw@type=Function"},
    {"sum_inline", "RateLaw@type=Function"},
    {"exp_ab", "RateLaw@type=Function"},
    {"bi_one_rp", "RateLaw@type=FunctionProduct"},
    {"uni_two_mol", "RateLaw@type=FunctionProduct"},
    {"pat_and_mol", "RateLaw@type=Function"},
};

// What each message says the rate law reads, after "reads ".
const std::map<std::string, std::string> kReads = {
    {"sum_ab", "the tag x on A in reactant pattern 1 and the tag y on B in reactant pattern 2, "
               "both in SA(p)+SB(q)."},
    {"sum_inline", "the tag x on A in reactant pattern 1 and the tag y on B in reactant "
                   "pattern 2, both in fA(x)+fB(y)."},
    {"exp_ab", "the tag x on A in reactant pattern 1 and the tag y on B in reactant pattern 2, "
               "both in exp("},
    {"bi_one_rp", "the tag x on D in reactant pattern 1 and the tag z on C in reactant "
                  "pattern 1."},
    {"uni_two_mol", "the tag x on D in reactant pattern 1 and the tag z on C in reactant "
                    "pattern 1."},
    {"pat_and_mol", "the tag p on reactant pattern 1 and the tag z on C in reactant pattern 1."},
};

void test_refused(const std::string& xml) {
  rulemonkey::RuleMonkeySimulator sim(xml);
  Refusals const r = refusals(sim);

  for (const auto& [rule, element] : kRefused) {
    auto const it = r.element_of.find(rule);
    check(it != r.element_of.end(), "refused: " + rule);
    if (it == r.element_of.end())
      continue;
    std::string msg = rule;
    msg += ": element ";
    msg += it->second;
    msg += ", expected ";
    msg += element;
    check(it->second == element, msg);
  }
  for (const auto& [rule, element] : r.element_of)
    check(kRefused.count(rule) != 0U, "not refused, but was: " + rule);
  for (const auto& e : r.other_errors)
    check(false, "unexpected error " + e);

  for (const auto& [rule, reads] : kReads) {
    auto const it = r.message_of.find(rule);
    if (it == r.message_of.end())
      continue;
    check(it->second.find("has a rate law that reads " + reads) != std::string::npos,
          rule + ": message names where it reads: " + it->second);
    check(it->second.find("Pass --ignore-unsupported to run anyway") != std::string::npos,
          rule + ": message says how to run anyway");
  }

  // The observables read both at a tag and bare, by where each warning
  // says the mixed reading is: function 'mA', which RM still evaluates as
  // the factor of mixed_shared's x, and the part of mixed_part's rate law
  // that reads x.  split_bare and split_user read SA bare in a part of its
  // own, so the functions that mix the two, which RM no longer evaluates,
  // are not warned.
  std::set<std::string> mixed;
  for (const auto& f : sim.unsupported_features()) {
    if (f.severity != rulemonkey::Severity::Warn ||
        f.feature.find("is referenced both applied to the function's tag and bare") ==
            std::string::npos)
      continue;
    check(f.element == "Function/Expression", "mixed-scope element: " + f.element);
    if (f.feature.find("Observable 'SA' in function 'mA' is") != std::string::npos)
      mixed.insert("mA");
    else if (f.feature.find("Observable 'SA' in the rate law of rule '") != std::string::npos &&
             f.feature.find("' (mixed_part), as RM takes it apart, is") != std::string::npos)
      mixed.insert("mixed_part");
    else
      check(false, "unexpected mixed-scope warning: " + f.feature);
  }
  check(mixed == std::set<std::string>{"mA", "mixed_part"},
        "mixed-scope warnings for mA and mixed_part");

  // Under --ignore-unsupported the refused rules run with the reading RM
  // gave them before; the run has to complete.
  auto const result = sim.run({0.0, 10.0, 2}, /*seed=*/1);
  check(result.n_times() == 3, "refused model runs for --ignore-unsupported");
}

void test_oracle_model_loads(const std::string& xml) {
  rulemonkey::RuleMonkeySimulator sim(xml);
  // No warning either: P18 reads SA18 at its tag and bare, which the
  // function BNG2 writes for its rate law mixes, but RM reads the bare one
  // in a part of its own.
  for (const auto& f : sim.unsupported_features())
    check(false, "local_two_tags oracle model loads with no error or warning: " + f.feature);
  for (const auto& name : sim.function_names())
    check(name.rfind("__rm_", 0) != 0,
          "a function RM adds for a factor is not a global function: " + name);

  // k < 0 makes R1's factor at x, k*(1+SA1(x)), negative.  The run stops
  // at t=0 on R1, the first rule, naming the function RM made for that
  // factor, which the message has to explain.
  sim.set_param("k", -1e-4);
  std::string err;
  try {
    sim.run({0.0, 1.0, 1}, /*seed=*/1);
  } catch (const std::runtime_error& e) {
    err = e.what();
  }
  check(err.find("rule 'RR1' (R1): rate function '__rm_RR1_") != std::string::npos,
        "a negative factor names the function RM made for it: " + err);
  check(err.find(", the factor of its rate law that RM reads at one of its tags, since RM "
                 "prices a rate law reading two tags as the product of one factor per tag,") !=
            std::string::npos,
        "a negative factor's message says what the function is: " + err);
}

// The text of the file at `path`; empty if it cannot be read.
std::string read_file(const std::string& path) {
  std::ifstream const f(path);
  std::stringstream ss;
  ss << f.rdbuf();
  return ss.str();
}

void test_negative_rate_law(const std::string& oracle_xml, const std::string& scratch) {
  std::string xml = read_file(oracle_xml);
  std::string const law = "(-fA17(x))*(-fB17(y))";
  auto const at = xml.find(law);
  check(at != std::string::npos && xml.find(law, at + 1) == std::string::npos,
        "the oracle model writes R17's rate law once, as " + law);
  if (at == std::string::npos)
    return;
  xml.replace(at, law.size(), "(-fA17(x))*fB17(y)");
  {
    std::ofstream out(scratch);
    out << xml;
  }
  rulemonkey::RuleMonkeySimulator sim(scratch);
  std::string err;
  try {
    sim.run({0.0, 1.0, 1}, /*seed=*/1);
  } catch (const std::runtime_error& e) {
    err = e.what();
  }
  check(err.find("(R17): rate function '__rm_") != std::string::npos &&
            err.find("a rate must be a finite, non-negative number") != std::string::npos,
        "a rate law negative overall stops the run: " + (err.empty() ? "it ran" : err));
}

} // namespace

int main(int argc, char** argv) {
  if (argc != 4) {
    std::fprintf(stderr,
                 "usage: %s local_two_tags_model.xml bng_oracle/xml/local_two_tags.xml "
                 "scratch.xml\n",
                 argv[0]);
    return 2;
  }
  test_refused(argv[1]);
  test_oracle_model_loads(argv[2]);
  test_negative_rate_law(argv[2], argv[3]);
  if (g_failures > 0) {
    std::fprintf(stderr, "%d failure(s)\n", g_failures);
    return 1;
  }
  std::printf("local_two_tags_test: all checks passed\n");
  return 0;
}
