// A molecule of a type the model does not declare, in a seed species or in
// a pattern.
//
// Seed species (issue #205): the loader looked up each seed molecule's type
// and kept the result unchecked, so a type the model does not declare left
// the index at -1.  Seeding then read molecule type -1, and the run failed
// at initialization with a segmentation fault, std::bad_alloc or a vector
// error, differently from seed to seed.  The loader now refuses it as
// malformed XML.
//
// Patterns: the loader already refused an undeclared type in a pattern, but
// its message, "Unknown molecule type 'Zed'", did not say which observable,
// rule or energy pattern held it.  It now names them as the seed-species
// message names its species.
//
// BNG2 never writes either (BNG2.pl refuses them), so only hand-edited XML
// reaches this.  This test loads copies of malformed_bonds_model.xml,
// written by BNG2, with one molecule renamed to a type the model does not
// declare, and checks that each is refused with a message naming the
// species or pattern's element, the molecule and the type.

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

// The <Molecule> element with id `id` as BNG2 wrote it, of type `type`.
std::string molecule(const std::string& id, const std::string& type) {
  return "<Molecule id=\"" + id + "\" name=\"" + type + "\">";
}

struct Case {
  std::string label;
  std::string id;      // the molecule to rename
  std::string type;    // its type as BNG2 wrote it
  std::string message; // what the refusal must say, before the molecule
};

} // namespace

int main(int argc, char** argv) {
  if (argc != 2) {
    std::fprintf(stderr, "usage: %s malformed_bonds_model.xml\n", argv[0]);
    return 2;
  }
  std::string const base = read_file(argv[1]);

  std::vector<Case> const cases = {
      {"first molecule of a three-molecule seed species", "S1_M1", "A",
       "XML: species 'S1' (A(b!1,s~0).B(a!2).C(x!1,y!2)): "},
      {"last molecule of a two-molecule seed species", "S2_M2", "B",
       "XML: species 'S2' (A(b!1,s~0).B(a!1)): "},
      {"observable pattern", "O1_P1_M1", "A", "XML: observable 'O1' (AB): "},
      {"rule reactant pattern", "RR1_RP1_M1", "A", "XML: rule 'RR1' (flip): "},
      {"rule product pattern", "RR1_PP1_M1", "A", "XML: rule 'RR1' (flip): "},
      {"rule exclude_reactants pattern", "RR1_RP1_Exclude1_M1", "A", "XML: rule 'RR1' (flip): "},
      {"energy pattern", "EP1_P1_M1", "A", "XML: energy pattern 'EP1' (A(b!1).B(a!1)): "},
  };

  auto const path = std::filesystem::temp_directory_path() / "rm_undeclared_molecule_type.xml";
  for (const auto& c : cases) {
    std::string const message =
        c.message + "molecule '" + c.id + "' is of type 'Zed', which the model does not declare";
    std::ofstream(path) << replace_once(base, molecule(c.id, c.type), molecule(c.id, "Zed"));
    try {
      rulemonkey::RuleMonkeySimulator sim(path.string());
      // Before #205 was fixed, a seed species loaded and the run crashed here.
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
  std::filesystem::remove(path);

  if (g_failures > 0) {
    std::fprintf(stderr, "%d check(s) failed\n", g_failures);
    return 1;
  }
  std::printf("undeclared_molecule_type_test: all checks passed\n");
  return 0;
}
