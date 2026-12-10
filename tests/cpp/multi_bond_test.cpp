// A component with more than one bond (issue #171).
//
// BNGL lets a component hold more than one bond, as A(b!1!2), and BNG2.pl
// 2.9.5 writes it to XML as two <Bond> elements naming one site.  RuleMonkey
// gives a component one bond, and the loader used to take the second <Bond>
// without a word, so it overwrote the first: a seed species
// A(b!1!2).B(a!1).B(a!2) at 3 made no such complex, and an observable for it
// read 0.  NFsim 2.0.1 exits on such XML.  Pins:
//
//   - multi_bond_model.xml, as BNG2 wrote it, is refused at its seed
//     species, and with the second bond of each in turn taken out, at its
//     observable, the reactant pattern of rule split and the product
//     pattern of rule join; each message names the element and the
//     component.
//   - second_bond_model.xml: rule bind, A(b!?) + C(a) -> A(b!1).C(a!1),
//     would give a bound A a second bond, as BNG2 does.  No pattern holds
//     such a component, so the run, the ensemble and a session refuse at
//     the first such firing.  Rule swap,
//     A(b!1).B(a!1) + C(a) -> A(b!2).C(a!2) + B(a), breaks A's bond before
//     it makes one, so with bind off (kbind = 0) it runs and turns all 5
//     A.B into A.C.

#include "rulemonkey/simulator.hpp"

#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iterator>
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

bool contains(const std::string& s, const std::string& part) {
  return s.find(part) != std::string::npos;
}

std::string read_file(const std::string& path) {
  std::ifstream in(path);
  if (!in)
    throw std::runtime_error("cannot read " + path);
  return {std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
}

// `text` with `anchor` (which must occur exactly once) taken out.
std::string remove_once(std::string text, const std::string& anchor) {
  auto const at = text.find(anchor);
  if (at == std::string::npos || text.find(anchor, at + 1) != std::string::npos)
    throw std::runtime_error("anchor not found exactly once: " + anchor);
  return text.erase(at, anchor.size());
}

// The message `f` throws, or "" if it returns.
template <typename F> std::string refusal(F f) {
  try {
    f();
  } catch (const std::runtime_error& e) {
    return e.what();
  }
  return "";
}

rulemonkey::TimeSpec span(double t_end) {
  rulemonkey::TimeSpec ts;
  ts.t_start = 0.0;
  ts.t_end = t_end;
  ts.n_points = 10;
  return ts;
}

const char* const kUnsupported =
    "a component with more than one bond (A(b!1!2) in BNGL) is not supported";

void test_patterns(const std::string& xml) {
  struct Step {
    std::string where;            // what is refused
    std::string message;          // what the refusal must say
    std::vector<std::string> cut; // taken out before the next step
  };
  std::string const earlier = ", which an earlier <Bond> of the ";
  Step const steps[] = {
      {"the seed species",
       R"(XML: species 'S1' (A(b!1!2).B(a!1).B(a!2)): <Bond id="S1_B2" site1="S1_M1_C1"> )"
       "bonds A(b)" +
           earlier + "species already bonds",
       {R"(<Bond id="S1_B2" site1="S1_M1_C1" site2="S1_M3_C1"/>)"}},
      {"the observable",
       R"(XML: observable 'O1' (ABB): <Bond id="O1_P1_B2" site1="O1_P1_M1_C1"> bonds A(b))" +
           earlier + "pattern already bonds",
       {R"(<Bond id="O1_P1_B2" site1="O1_P1_M1_C1" site2="O1_P1_M3_C1"/>)"}},
      {"rule split's reactant pattern",
       R"(XML: rule 'RR1' (split): <Bond id="RR1_RP1_B2" site1="RR1_RP1_M1_C1"> bonds A(b))" +
           earlier + "pattern already bonds",
       // and the DeleteBond of the bond taken out, which would be refused
       {R"(<Bond id="RR1_RP1_B2" site1="RR1_RP1_M1_C1" site2="RR1_RP1_M3_C1"/>)",
        R"(<DeleteBond site1="RR1_RP1_M1_C1" site2="RR1_RP1_M3_C1"/>)"}},
      {"rule join's product pattern",
       R"(XML: rule 'RR2' (join): <Bond id="RR2_PP1_B2" site1="RR2_PP1_M1_C1"> bonds A(b))" +
           earlier + "pattern already bonds",
       {}},
  };

  std::string text = read_file(xml);
  auto const path = std::filesystem::temp_directory_path() / "rm_multi_bond.xml";
  for (const auto& s : steps) {
    std::ofstream(path) << text;
    auto const what = refusal([&] { rulemonkey::RuleMonkeySimulator const sim(path.string()); });
    check(contains(what, s.message) && contains(what, kUnsupported),
          s.where + " is refused, naming it; got \"" + what + "\"");
    for (const auto& c : s.cut)
      text = remove_once(text, c);
  }
  std::filesystem::remove(path);
}

void test_second_bond(const std::string& xml) {
  std::string const message = "rule 'RR1' (bind): makes a bond on A(b), which is bound already";
  {
    rulemonkey::RuleMonkeySimulator sim(xml);
    auto const what = refusal([&] { (void)sim.run(span(20.0), 1); });
    check(contains(what, message) && contains(what, kUnsupported),
          "run: a second bond on A(b) is refused; got \"" + what + "\"");
  }
  {
    rulemonkey::RuleMonkeySimulator sim(xml);
    rulemonkey::EnsembleSpec es;
    es.n_reps = 4;
    es.n_threads = 2;
    auto const what = refusal([&] { (void)sim.run_ensemble(span(20.0), es, 1); });
    check(contains(what, message),
          "run_ensemble: a second bond on A(b) is refused; got \"" + what + "\"");
  }
  {
    rulemonkey::RuleMonkeySimulator sim(xml);
    sim.initialize(1);
    auto const what = refusal([&] { (void)sim.simulate(0.0, 20.0, 10); });
    check(contains(what, message), "session: a second bond on A(b) is refused");
    check(!sim.has_session(), "session: a refused session ends");
  }
  {
    // Bind off: swap breaks each A.B bond before it makes A.C.
    rulemonkey::RuleMonkeySimulator sim(xml);
    sim.set_param("kbind", 0);
    try {
      auto const result = sim.run(span(50.0), 1);
      auto const n = result.n_times();
      check(n == 11 && result.observable_data.size() == 1 && result.observable_data[0][n - 1] == 5,
            "kbind = 0: swap turns all 5 A.B into A.C");
    } catch (const std::exception& e) {
      check(false, std::string("kbind = 0: threw ") + e.what());
    }
  }
}

} // namespace

int main(int argc, char** argv) {
  if (argc != 3) {
    std::fprintf(stderr, "usage: %s multi_bond_model.xml second_bond_model.xml\n", argv[0]);
    return 2;
  }
  try {
    test_patterns(argv[1]);
    test_second_bond(argv[2]);
  } catch (const std::exception& e) {
    check(false, std::string("threw ") + e.what());
  }
  if (g_failures > 0) {
    std::fprintf(stderr, "%d check(s) failed\n", g_failures);
    return 1;
  }
  std::printf("multi_bond_test: all checks passed\n");
  return 0;
}
