// A <Bond> of a pattern or seed species that names a site its pattern or
// species does not hold (issue #169).
//
// BNG2 names each bond's two sites by the ids of two distinct components of
// the bond's own pattern or species.  The loader used to drop a pattern
// bond whose site it could not find, with a warning, so the pattern matched
// without it: an observable A(b!1).B(a!1) counted every A and B that were
// bound to anything in one complex, and a rule on A(b!1,s~0).B(a!1) fired on
// every A.  It dropped such a seed bond with no warning, so the species was
// made without it.  A site that names a molecule, not a component, indexed
// component -1 of a pattern, and a component bonded to itself was taken as
// written.  BNG2 never writes any of these, and the loader now refuses each
// as malformed XML, as it refuses a missing attribute.  This test pins that
// malformed_bonds_model.xml loads and runs as BNG2 wrote it, and that each
// copy of it with one bond edited is refused, with a message naming the
// pattern's or species' element and the bond.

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
  std::string anchor;  // the bond as BNG2 wrote it
  std::string edited;  // the same bond, naming something else
  std::string message; // what the refusal must say
};

} // namespace

int main(int argc, char** argv) {
  if (argc != 2) {
    std::fprintf(stderr, "usage: %s malformed_bonds_model.xml\n", argv[0]);
    return 2;
  }
  std::string const base = read_file(argv[1]);

  // As BNG2 wrote it: the model loads, and rule flip, whose reactant
  // A(b!1,s~0).B(a!1) matches only A.B, flips its 3 A and leaves the 10 A
  // of A.C.B.  Its exclude_reactants pattern is there for its bond, which
  // only a refusal below depends on: it excludes nothing the reactant matches.
  try {
    rulemonkey::RuleMonkeySimulator sim(argv[1]);
    auto const result = sim.run({0.0, 20.0, 2}, 1);
    check(result.n_times() == 3, "the model as BNG2 wrote it runs");
    check(result.observable_names == std::vector<std::string>{"AB", "As1"},
          "the observables are AB and As1");
    if (result.n_times() == 3 && result.observable_data.size() == 2) {
      check(result.observable_data[0][2] == 3, "AB at t = 20 is 3");
      check(result.observable_data[1][2] == 3, "As1 at t = 20 is 3");
    }
  } catch (const std::exception& e) {
    check(false, std::string("the model as BNG2 wrote it: threw ") + e.what());
  }

  const std::string seed = R"(<Bond id="S2_B1" site1="S2_M1_C1" site2="S2_M2_C1"/>)";
  const std::string obs = R"(<Bond id="O1_P1_B1" site1="O1_P1_M1_C1" site2="O1_P1_M2_C1"/>)";
  const std::string rp = R"(<Bond id="RR1_RP1_B1" site1="RR1_RP1_M1_C1" site2="RR1_RP1_M2_C1"/>)";
  const std::string pp = R"(<Bond id="RR1_PP1_B1" site1="RR1_PP1_M1_C1" site2="RR1_PP1_M2_C1"/>)";
  const std::string ex = R"(<Bond id="RR1_RP1_Exclude1_B1" site1="RR1_RP1_Exclude1_M1_C1" )"
                         R"(site2="RR1_RP1_Exclude1_M2_C1"/>)";
  const std::string ep = R"(<Bond id="EP1_P1_B1" site1="EP1_P1_M1_C1" site2="EP1_P1_M2_C1"/>)";
  const std::string species = "XML: species 'S2' (A(b!1,s~0).B(a!1)): ";
  const std::string observable = "XML: observable 'O1' (AB): ";
  const std::string rule = "XML: rule 'RR1' (flip): ";
  const std::string energy = "XML: energy pattern 'EP1' (A(b!1).B(a!1)): ";
  const std::string none = " names no component of its pattern";
  const std::string self = " bonds a component to itself";

  std::vector<Case> const cases = {
      {"seed bond to a site the species does not hold", seed,
       R"(<Bond id="S2_B1" site1="S2_M1_C1" site2="S2_M2_C9"/>)",
       species + R"(<Bond id="S2_B1" site2="S2_M2_C9"> names no component of its species)"},
      {"seed bond to a component of another species", seed,
       R"(<Bond id="S2_B1" site1="S2_M1_C1" site2="S1_M3_C1"/>)",
       species + R"(<Bond id="S2_B1" site2="S1_M3_C1"> names no component of its species)"},
      {"seed bond to a molecule", seed, R"(<Bond id="S2_B1" site1="S2_M1" site2="S2_M2_C1"/>)",
       species + R"(<Bond id="S2_B1" site1="S2_M1"> names no component of its species)"},
      {"seed bond of a component to itself", seed,
       R"(<Bond id="S2_B1" site1="S2_M1_C1" site2="S2_M1_C1"/>)",
       species + R"(<Bond id="S2_B1" site1="S2_M1_C1" site2="S2_M1_C1">)" + self},
      {"observable bond to a site the pattern does not hold", obs,
       R"(<Bond id="O1_P1_B1" site1="O1_P1_M1_C1" site2="O1_P1_M2_C9"/>)",
       observable + R"(<Bond id="O1_P1_B1" site2="O1_P1_M2_C9">)" + none},
      {"observable bond to a molecule", obs,
       R"(<Bond id="O1_P1_B1" site1="O1_P1_M1_C1" site2="O1_P1_M2"/>)",
       observable + R"(<Bond id="O1_P1_B1" site2="O1_P1_M2">)" + none},
      {"observable bond of a component to itself", obs,
       R"(<Bond id="O1_P1_B1" site1="O1_P1_M1_C1" site2="O1_P1_M1_C1"/>)",
       observable + R"(<Bond id="O1_P1_B1" site1="O1_P1_M1_C1" site2="O1_P1_M1_C1">)" + self},
      {"reactant bond to a site the pattern does not hold", rp,
       R"(<Bond id="RR1_RP1_B1" site1="RR1_RP1_M1_C1" site2="RR1_RP1_M2_C9"/>)",
       rule + R"(<Bond id="RR1_RP1_B1" site2="RR1_RP1_M2_C9">)" + none},
      {"reactant bond to a component of the rule's product pattern", rp,
       R"(<Bond id="RR1_RP1_B1" site1="RR1_RP1_M1_C1" site2="RR1_PP1_M2_C1"/>)",
       rule + R"(<Bond id="RR1_RP1_B1" site2="RR1_PP1_M2_C1">)" + none},
      {"product bond to a site the pattern does not hold", pp,
       R"(<Bond id="RR1_PP1_B1" site1="RR1_PP1_M1_C9" site2="RR1_PP1_M2_C1"/>)",
       rule + R"(<Bond id="RR1_PP1_B1" site1="RR1_PP1_M1_C9">)" + none},
      {"exclude_reactants bond to a site the pattern does not hold", ex,
       R"(<Bond id="RR1_RP1_Exclude1_B1" site1="RR1_RP1_Exclude1_M1_C1" )"
       R"(site2="RR1_RP1_Exclude1_M2_C9"/>)",
       rule + R"(<Bond id="RR1_RP1_Exclude1_B1" site2="RR1_RP1_Exclude1_M2_C9">)" + none},
      {"energy pattern bond to a molecule", ep,
       R"(<Bond id="EP1_P1_B1" site1="EP1_P1_M1_C1" site2="EP1_P1_M2"/>)",
       energy + R"(<Bond id="EP1_P1_B1" site2="EP1_P1_M2">)" + none},
  };

  auto const path = std::filesystem::temp_directory_path() / "rm_malformed_bonds.xml";
  for (const auto& c : cases) {
    std::ofstream(path) << replace_once(base, c.anchor, c.edited);
    try {
      rulemonkey::RuleMonkeySimulator const sim(path.string());
      check(false, c.label + ": loaded");
    } catch (const std::runtime_error& e) {
      std::string const what = e.what();
      check(what.find(c.message) != std::string::npos,
            c.label + ": message \"" + what + "\" lacks \"" + c.message + "\"");
    }
  }
  std::filesystem::remove(path);

  if (g_failures > 0) {
    std::fprintf(stderr, "%d check(s) failed\n", g_failures);
    return 1;
  }
  std::printf("malformed_bonds_test: all checks passed\n");
  return 0;
}
