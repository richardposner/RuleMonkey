// A rule that makes a molecule whose type declares a component more than
// once gives each component the product lists its own state and bond
// (issue #223).
//
// The loader resolved every component of a product pattern to the first
// type component of its name, and an <Add> made its molecule from that: the
// states the product lists, and the AddBonds to the new molecule, all went
// to the first of the repeated components.  `0 -> A(x~1,x~1)` made
// A(x~0,x~1); `B(a) -> B(a!1).C(y~1!1,y~0)` made B(a!1).C(y~0,y~0!1), where
// BNG2 makes B(a!1).C(y~0,y~1!1); a product bonding both sites of P(x,x)
// put both bonds on the first and ended the run with an error about a
// component with two bonds.  The k-th component of a name the product lists
// is now the k-th of that name the type declares, as BNG2's species are.
//
// The fixture (add_repeated_components_model.bngl) holds one rule per shape,
// each on types of its own, and two rules whose include_products and
// exclude_products judge the molecule the rule makes.  BNG2 2.9.6's
// generate_network on it gives the species kSpecies lists, and no reaction
// for the include_products rule (it would make M(x~1,x~1), which holds no
// M(x~0)).  The test runs the model to t = 1 under three seeds and checks
// that every complex is one of BNG2's species and that each rule's product
// is there.  On main before the fix (ce451f6) the run ends with the two-bond
// error, from rule RR3 (P) and, with RR3 taken out, from RR11 (the Q ring).
// With both taken out it runs, none of the complexes the other rules make is
// one of BNG2's species, the include_products rule fires and the
// exclude_products rule does not.
//
// Edited copies of the fixture: a product naming the repeated components by
// the numbered names of older XML (x1, x2 for x) makes the same species,
// and a product listing a component more times than its type declares it is
// refused.

#include "rulemonkey/simulator.hpp"

#include <cstdint>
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

struct Species {
  const char* text;
  bool made; // a rule's product, so present at t = 1
};

// BNG2 2.9.6's network species for the fixture.
const std::vector<Species> kSpecies = {
    {"B(a)", false},
    {"D(a)", false},
    {"K(x,x)", false},
    {"A(x~1,x~1)", true},
    {"B(a!1).C(y~0,y~1!1)", true},
    {"D(a!1).D(a!2).P(x!1,x!2)", true},
    {"E(x!1,x!1)", true},
    {"F(y~0,y~1,z~1)", true},
    {"G(w,x~0,x~1)", true},
    {"H(x~0!1,x~1).H(x~0,x~1!1)", true},
    {"K(x!1,x).L(y~0,y~1!1)", true},
    {"K(x!1,x!2).L(y~0,y~1!1).L(y~0,y~1!2)", true},
    {"N(x~1,x~1)", true},
    {"Q(x!1,x!2).Q(x!1,x!2)", true},
    {"R(a~0!1,a~1,b).S(r!1)", true},
};

// Run `xml` to t = 1 under `seed` and check that its complexes are BNG2's
// species, each product present.
void check_species(const std::string& label, const std::string& xml, std::uint64_t seed) {
  std::string const what = label + ", seed " + std::to_string(seed);
  try {
    rulemonkey::RuleMonkeySimulator sim(xml);
    sim.initialize(seed);
    sim.simulate(0.0, 1.0, 1);
    long listed = 0;
    for (const auto& s : kSpecies) {
      int const n = sim.get_species_count(s.text);
      listed += n;
      if (s.made)
        check(n > 0, what + ": no " + s.text);
    }
    long const total = sim.total_complex_count();
    if (listed != total) {
      check(false, what + ": " + std::to_string(total - listed) + " of " + std::to_string(total) +
                       " complexes are no species of BNG2's network");
      for (const auto& row : sim.enumerate_species())
        std::fprintf(stderr, "    %s  %ld\n", row.species.c_str(), static_cast<long>(row.count));
    }
    sim.destroy_session();
  } catch (const std::exception& e) {
    check(false, what + ": threw " + e.what());
  }
}

} // namespace

int main(int argc, char** argv) {
  if (argc != 2) {
    std::fprintf(stderr, "usage: %s add_repeated_components_model.xml\n", argv[0]);
    return 2;
  }
  std::string const base = read_file(argv[1]);

  for (std::uint64_t seed = 1; seed <= 3; ++seed)
    check_species("the model as BNG2 wrote it", argv[1], seed);

  // Rule RR1's product, A(x~1,x~1), as BNG2 wrote it.
  std::string const a_comps =
      R"(<Component id="RR1_PP1_M1_C1" name="x" state="1" numberOfBonds="0"/>)"
      "\n                  "
      R"(<Component id="RR1_PP1_M1_C2" name="x" state="1" numberOfBonds="0"/>)";
  auto const path = std::filesystem::temp_directory_path() / "rm_add_repeated_components.xml";

  // Older XML numbered repeated components: x1 and x2 for the type's x.
  std::ofstream(path) << replace_once(
      base, a_comps,
      R"(<Component id="RR1_PP1_M1_C1" name="x1" state="1" numberOfBonds="0"/>)"
      R"(<Component id="RR1_PP1_M1_C2" name="x2" state="1" numberOfBonds="0"/>)");
  check_species("the product's components named x1 and x2", path.string(), 1);

  // A third x, which A does not declare.
  std::ofstream(path) << replace_once(
      base, a_comps,
      a_comps + R"(<Component id="RR1_PP1_M1_C3" name="x" state="1" numberOfBonds="0"/>)");
  try {
    rulemonkey::RuleMonkeySimulator const sim(path.string());
    check(false, "a product listing x three times: loaded");
  } catch (const std::runtime_error& e) {
    std::string const what = e.what();
    std::string const want = R"(rule 'RR1' (_R1): <Add id="RR1_PP1_M1"> makes A with )"
                             R"(3 components A(x), and its type declares 2)";
    check(what.find(want) != std::string::npos,
          "a product listing x three times: message \"" + what + "\" lacks \"" + want + "\"");
  }
  std::filesystem::remove(path);

  if (g_failures == 0)
    std::fprintf(stderr, "add_repeated_components_test: all checks passed\n");
  return g_failures == 0 ? 0 : 1;
}
