// A seed species with a component or a state its molecule type does not
// declare (issue #209).
//
// Seeding mapped each component of a seed molecule to its type by name, and
// dropped a component it could not map and a state the component does not
// declare, without a word.  The molecule was then made with that component
// in its first declared state, so the run started from initial conditions
// other than the ones the XML gives.  BNG2 never writes such a species, so
// only hand-edited XML reaches this.  The loader now refuses it as malformed
// XML, as it refuses a seed molecule of an undeclared type (issue #205).
//
// This test loads copies of malformed_bonds_model.xml, written by BNG2, each
// with one seed component edited, and checks that each is refused with a
// message naming the species, the molecule and the component or state.  It
// also checks that a seed edited to a different declared state still loads
// and starts in that state, so the check refuses only what it should.

#include "rulemonkey/simulator.hpp"

#include <algorithm>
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

std::string read_file(const std::string& path) {
  std::ifstream in(path);
  if (!in)
    throw std::runtime_error("cannot read " + path);
  return {std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
}

// `text` with `anchor` (which must occur exactly once) replaced by `with`.
std::string replace_once(std::string text, const std::string& anchor, const std::string& with) {
  auto const at = text.find(anchor);
  if (at == std::string::npos || text.find(anchor, at + 1) != std::string::npos)
    throw std::runtime_error("anchor not found exactly once: " + anchor);
  return text.replace(at, anchor.size(), with);
}

struct Case {
  std::string label;
  std::string anchor;  // the seed component as BNG2 wrote it
  std::string edited;  // what replaces it
  std::string message; // what the refusal must say
};

// Species S2 of malformed_bonds_model.xml: 3 copies of A(b!1,s~0).B(a!1),
// where A declares b and s~0~1, and B declares a.
const char* const kS2 = "XML: species 'S2' (A(b!1,s~0).B(a!1)): ";
const char* const kStateS = R"(<Component id="S2_M1_C2" name="s" state="0" numberOfBonds="0"/>)";
const char* const kSiteA = R"(<Component id="S2_M2_C1" name="a" numberOfBonds="1"/>)";

} // namespace

int main(int argc, char** argv) {
  if (argc != 2) {
    std::fprintf(stderr, "usage: %s malformed_bonds_model.xml\n", argv[0]);
    return 2;
  }
  std::string const base = read_file(argv[1]);
  auto const path = std::filesystem::temp_directory_path() / "rm_undeclared_seed_component.xml";

  std::vector<Case> const cases = {
      {"state the component does not declare", kStateS,
       R"(<Component id="S2_M1_C2" name="s" state="9" numberOfBonds="0"/>)",
       "molecule 'S2_M1' gives component 's' the state '9', but molecule type 'A' declares "
       "only s~0~1"},
      {"component the type does not declare", kStateS,
       R"(<Component id="S2_M1_C2" name="q" state="1" numberOfBonds="0"/>)",
       "molecule 'S2_M1' has a component 'q', which molecule type 'A' does not declare"},
      {"state on a component with no states", kSiteA,
       R"(<Component id="S2_M2_C1" name="a" state="1" numberOfBonds="1"/>)",
       "molecule 'S2_M2' gives component 'a' the state '1', but molecule type 'B' declares "
       "no states for it"},
      {"component repeated more often than declared", kSiteA,
       std::string(kSiteA) + R"(<Component id="S2_M2_C2" name="a" numberOfBonds="0"/>)",
       "molecule 'S2_M2' has 2 components named 'a', but molecule type 'B' declares 1"},
  };

  for (const auto& c : cases) {
    std::ofstream(path) << replace_once(base, c.anchor, c.edited);
    std::string const message = kS2 + c.message;
    try {
      rulemonkey::RuleMonkeySimulator sim(path.string());
      // Before the fix the run started with the component in state 0.
      sim.run({0.0, 1.0, 1}, 1);
      check(false, c.label + ": loaded and ran");
    } catch (const std::runtime_error& e) {
      std::string const what = e.what();
      std::string why = c.label + ": message \"" + what;
      why += "\" lacks \"";
      why += message;
      why += '"';
      check(what.find(message) != std::string::npos, why);
    }
  }

  // The control: S2's three A start in s~1, a state A declares, so the
  // observable As1, which counts A(s~1), reads 3 at t = 0.
  {
    std::ofstream(path) << replace_once(
        base, kStateS, R"(<Component id="S2_M1_C2" name="s" state="1" numberOfBonds="0"/>)");
    try {
      rulemonkey::RuleMonkeySimulator sim(path.string());
      auto const r = sim.run({0.0, 1e-12, 1}, 1);
      auto const it = std::find(r.observable_names.begin(), r.observable_names.end(), "As1");
      check(it != r.observable_names.end(), "control: no observable As1");
      if (it != r.observable_names.end()) {
        double const as1 = r.observable_data[it - r.observable_names.begin()].front();
        check(as1 == 3.0, "control: As1 at t = 0 is " + std::to_string(as1) + ", not 3");
      }
    } catch (const std::exception& e) {
      check(false, std::string("control: ") + e.what());
    }
  }
  std::filesystem::remove(path);

  if (g_failures > 0) {
    std::fprintf(stderr, "%d check(s) failed\n", g_failures);
    return 1;
  }
  std::printf("undeclared_seed_component_test: all checks passed\n");
  return 0;
}
