// An operation of a rule that names nothing the rule holds.
//
// BNG2 writes each operation of a rule against the ids of its own reactant
// and product patterns: a StateChange or DeleteBond names reactant
// components, an AddBond a reactant component or one of a molecule the rule
// makes, an Add a product molecule, a Delete a reactant molecule or a whole
// reactant pattern.  The loader used to drop an operation, in whole or in
// part, whose id it could not find, so the rule ran doing other than the XML
// said: a StateChange to an unknown site flipped nothing, and one to a state
// the component does not declare left it in no state at all; an AddBond to
// an unknown site, to a component of a product molecule the rule maps
// rather than adds, or ahead of the Add that makes its molecule, bonded
// nothing; a Delete of an unknown id deleted nothing.  A StateChange or
// AddBond naming a molecule, not a component, indexed component -1.  An Add
// of an unknown id ended the run with "vector" or "std::bad_alloc".  An Add
// of a molecule the rule maps from a reactant, or a second Add of one, made
// an extra copy; an Add of a molecule in a state its type does not declare
// made it in the type's first state, and one with a component its type does
// not declare made it without that component; an AddBond of a component to
// itself was taken as written; a DeleteBond broke whatever bond its
// first site held, whatever its second; a PLUS or MINUS on a component with
// no states did nothing; an element that is no operation was skipped.  BNG2
// never writes any of these, and the loader now refuses each as malformed
// XML, as it refuses a missing attribute.  Two forms BNG2.pl 2.9.5 does
// write are refused with messages that say so: a StateChange to the state
// "?", for a product component written `~?` (RuleWorld/bionetgen#368), and
// an AddBond naming, by its product id, a component a product lists and its
// labeled reactant leaves out (malformed_operations_label_model.xml,
// RuleWorld/bionetgen#369).  This test pins that
// malformed_operations_model.xml loads and runs as BNG2 wrote it, that each
// copy of it with one operation edited is refused, with a message naming
// the rule, the operation and the id, that the edits the loader must still
// take load, and that the label model is refused.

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
  std::string anchor;  // text of the operation as BNG2 wrote it
  std::string edited;  // the same operation, naming something else
  std::string message; // what the refusal must say
};

} // namespace

int main(int argc, char** argv) {
  if (argc != 3) {
    std::fprintf(stderr,
                 "usage: %s malformed_operations_model.xml malformed_operations_label_model.xml\n",
                 argv[0]);
    return 2;
  }
  std::string const base = read_file(argv[1]);

  // As BNG2 wrote it: every kind of operation loads, and the model runs.
  try {
    rulemonkey::RuleMonkeySimulator sim(argv[1]);
    auto const result = sim.run({0.0, 1.0, 2}, 1);
    check(result.n_times() == 3, "the model as BNG2 wrote it runs");
  } catch (const std::exception& e) {
    check(false, std::string("the model as BNG2 wrote it: threw ") + e.what());
  }

  const std::string sc = R"(<StateChange site="RR1_RP1_M1_C1" finalState="1"/>)";
  const std::string ab = R"(<AddBond site1="RR2_RP1_M1_C1" site2="RR2_RP2_M1_C1"/>)";
  const std::string sb = R"(<AddBond site1="RR3_RP1_M1_C1" site2="RR3_PP1_M2_C1"/>)";
  const std::string synth_add = R"(<Add id="RR3_PP1_M2"/>)";
  const std::string c_comp = R"(<Component id="RR5_PP2_M1_C1" name="a" numberOfBonds="0"/>)";
  const std::string db = R"(<DeleteBond site1="RR4_RP1_M1_C1" site2="RR4_RP1_M2_C1"/>)";
  const std::string add = R"(<Add id="RR5_PP2_M1"/>)";
  const std::string del = R"(<Delete id="RR6_RP1_M1" DeleteMolecules="1"/>)";
  const std::string none = " names no component of the rule's reactant patterns";

  std::vector<Case> const cases = {
      {"StateChange of a site the rule does not hold", sc,
       R"(<StateChange site="RR1_RP1_M1_C9" finalState="1"/>)",
       R"(rule 'RR1' (flip): <StateChange site="RR1_RP1_M1_C9">)" + none},
      {"StateChange of a molecule", sc, R"(<StateChange site="RR1_RP1_M1" finalState="1"/>)",
       R"(rule 'RR1' (flip): <StateChange site="RR1_RP1_M1">)" + none},
      {"StateChange of a reactant pattern", sc, R"(<StateChange site="RR1_RP1" finalState="1"/>)",
       R"(rule 'RR1' (flip): <StateChange site="RR1_RP1">)" + none},
      {"StateChange to a state the component does not declare", sc,
       R"(<StateChange site="RR1_RP1_M1_C1" finalState="7"/>)",
       R"(rule 'RR1' (flip): <StateChange site="RR1_RP1_M1_C1" finalState="7"> names a state )"
       R"(the component A(s) does not declare)"},
      {"AddBond to a site the rule does not hold", ab,
       R"(<AddBond site1="RR2_RP1_M1_C9" site2="RR2_RP2_M1_C1"/>)",
       R"(rule 'RR2' (bind): <AddBond site1="RR2_RP1_M1_C9"> names no component of the )"
       R"(rule's patterns)"},
      {"AddBond to a molecule the rule makes, not its component", sb,
       R"(<AddBond site1="RR3_RP1_M1_C1" site2="RR3_PP1_M2"/>)",
       R"(rule 'RR3' (synth): <AddBond site2="RR3_PP1_M2"> names no component of the )"
       R"(rule's patterns)"},
      {"DeleteBond of a site the rule does not hold", db,
       R"(<DeleteBond site1="RR4_RP1_M1_C1" site2="RR4_RP1_M2_C9"/>)",
       R"(rule 'RR4' (unbind): <DeleteBond site2="RR4_RP1_M2_C9">)" + none},
      {"DeleteBond of a product component", db,
       R"(<DeleteBond site1="RR4_PP1_M1_C1" site2="RR4_RP1_M2_C1"/>)",
       R"(rule 'RR4' (unbind): <DeleteBond site1="RR4_PP1_M1_C1">)" + none},
      {"Add of a molecule the rule does not hold", add, R"(<Add id="RR5_PP2_M9"/>)",
       R"(rule 'RR5' (make): <Add id="RR5_PP2_M9"> names no molecule of the rule's product )"
       R"(patterns)"},
      {"Add of a component", add, R"(<Add id="RR5_PP2_M1_C1"/>)",
       R"(rule 'RR5' (make): <Add id="RR5_PP2_M1_C1"> names no molecule of the rule's )"
       R"(product patterns)"},
      {"Delete of a molecule the rule does not hold", del,
       R"(<Delete id="RR6_RP1_M9" DeleteMolecules="1"/>)",
       R"(rule 'RR6' (kill): <Delete id="RR6_RP1_M9"> names no molecule or pattern of the )"
       R"(rule's reactant patterns)"},
      {"Delete of a component", del, R"(<Delete id="RR6_RP1_M1_C1" DeleteMolecules="1"/>)",
       R"(rule 'RR6' (kill): <Delete id="RR6_RP1_M1_C1"> names no molecule or pattern of the )"
       R"(rule's reactant patterns)"},
      {"StateChange to the state ?", sc, R"(<StateChange site="RR1_RP1_M1_C1" finalState="?"/>)",
       R"(rule 'RR1' (flip): <StateChange site="RR1_RP1_M1_C1" finalState="?"> sets A(s) to no )"
       R"(declared state: BNG2 writes this for a product component written ~?)"},
      {"PLUS on a component with no states", ab,
       ab + R"(<StateChange site="RR2_RP1_M1_C1" finalState="PLUS"/>)",
       R"(rule 'RR2' (bind): <StateChange site="RR2_RP1_M1_C1" finalState="PLUS"> steps the )"
       R"(state of A(b), which declares no states to step through)"},
      {"MINUS on a component with no states", ab,
       ab + R"(<StateChange site="RR2_RP1_M1_C1" finalState="MINUS"/>)",
       R"(rule 'RR2' (bind): <StateChange site="RR2_RP1_M1_C1" finalState="MINUS"> steps the )"
       R"(state of A(b), which declares no states to step through)"},
      {"AddBond to a product component of a molecule the rule maps", ab,
       R"(<AddBond site1="RR2_PP1_M1_C1" site2="RR2_RP2_M1_C1"/>)",
       R"(rule 'RR2' (bind): <AddBond site1="RR2_PP1_M1_C1"> names a product component the )"
       R"(rule maps from a reactant, which BNG2 names by its reactant id)"},
      {"AddBond to a product component of a molecule the rule maps, second site", ab,
       R"(<AddBond site1="RR2_RP1_M1_C1" site2="RR2_PP1_M2_C1"/>)",
       R"(rule 'RR2' (bind): <AddBond site2="RR2_PP1_M2_C1"> names a product component the )"
       R"(rule maps from a reactant, which BNG2 names by its reactant id)"},
      {"Add of a molecule the rule maps from a reactant", sc, sc + R"(<Add id="RR1_PP1_M1"/>)",
       R"(rule 'RR1' (flip): <Add id="RR1_PP1_M1"> names a product molecule the rule maps from )"
       R"(a reactant, not one it makes)"},
      {"AddBond ahead of the Add that makes its molecule", synth_add + "\n          " + sb,
       sb + "\n          " + synth_add,
       R"(rule 'RR3' (synth): <AddBond site2="RR3_PP1_M2_C1"> names a component of a product )"
       R"(molecule no earlier <Add> of the rule makes)"},
      {"the same Add twice", add, add + add,
       R"(rule 'RR5' (make): <Add id="RR5_PP2_M1"> adds a product molecule an earlier <Add> of )"
       R"(the rule adds)"},
      {"Add of a molecule in a state its type does not declare", c_comp,
       R"(<Component id="RR5_PP2_M1_C1" name="a" state="z" numberOfBonds="0"/>)",
       R"(rule 'RR5' (make): <Add id="RR5_PP2_M1"> makes C with C(a) in the state "z", which )"
       R"(its type does not declare)"},
      {"Add of a molecule with a component its type does not declare", c_comp,
       R"(<Component id="RR5_PP2_M1_C1" name="zz" numberOfBonds="0"/>)",
       R"(rule 'RR5' (make): <Add id="RR5_PP2_M1"> makes C with a component C(zz) its type )"
       R"(does not declare)"},
      {"AddBond of a component to itself", ab,
       R"(<AddBond site1="RR2_RP1_M1_C1" site2="RR2_RP1_M1_C1"/>)",
       R"(rule 'RR2' (bind): <AddBond site1="RR2_RP1_M1_C1" site2="RR2_RP1_M1_C1"> bonds a )"
       R"(component to itself)"},
      {"DeleteBond of two components the pattern does not bond", db,
       R"(<DeleteBond site1="RR4_RP1_M1_C1" site2="RR4_RP1_M1_C1"/>)",
       R"(rule 'RR4' (unbind): <DeleteBond site1="RR4_RP1_M1_C1" site2="RR4_RP1_M1_C1"> names )"
       R"(two components the rule's reactant pattern does not bond to each other)"},
      {"an element that is no operation", sc,
       R"(<StateChang site="RR1_RP1_M1_C1" finalState="1"/>)",
       R"(rule 'RR1' (flip): <StateChang> is not an operation RM knows)"},
  };

  auto const path = std::filesystem::temp_directory_path() / "rm_malformed_operations.xml";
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

  // Edits the loader must still take: NFsim's increment and decrement on a
  // component that declares states, a DeleteBond naming its two sites in
  // the other order, and a ChangeCompartment, which needs compartments that
  // RM reports as unsupported on their own.  Only rule
  // flip makes A(s~1): stepped up from 0 it does, stepped down it stays 0.
  struct Loads {
    std::string label;
    std::string anchor;
    std::string edited;
    bool makes_a1;
  };
  std::vector<Loads> const loads = {
      {"PLUS on a component with states", sc,
       R"(<StateChange site="RR1_RP1_M1_C1" finalState="PLUS"/>)", true},
      {"MINUS on a component with states", sc,
       R"(<StateChange site="RR1_RP1_M1_C1" finalState="MINUS"/>)", false},
      {"DeleteBond naming its sites in the other order", db,
       R"(<DeleteBond site1="RR4_RP1_M2_C1" site2="RR4_RP1_M1_C1"/>)", true},
      {"ChangeCompartment", sc,
       sc + R"(<ChangeCompartment id="RR1_RP1" source="C1" destination="C2" )"
            R"(flipOrientation="0" moveConnected="0"/>)",
       true},
  };
  for (const auto& l : loads) {
    std::ofstream(path) << replace_once(base, l.anchor, l.edited);
    try {
      rulemonkey::RuleMonkeySimulator sim(path.string());
      auto const result = sim.run({0.0, 1.0, 2}, 1);
      check(result.n_times() == 3, l.label + ": runs");
      check(!result.observable_names.empty() && result.observable_names[0] == "A1",
            l.label + ": the first observable is A1");
      if (result.n_times() == 3 && !result.observable_data.empty()) {
        double const a1 = result.observable_data[0][2];
        check(l.makes_a1 ? a1 > 0 : a1 == 0, l.label + ": A1 at t = 1 is " + std::to_string(a1));
      }
    } catch (const std::exception& e) {
      check(false, l.label + ": threw " + e.what());
    }
  }
  std::filesystem::remove(path);

  // As BNG2 wrote it: the AddBond to A(y), named by its product id.
  try {
    rulemonkey::RuleMonkeySimulator const sim(argv[2]);
    check(false, "the label model: loaded");
  } catch (const std::runtime_error& e) {
    std::string const what = e.what();
    std::string const want =
        R"(rule 'RR1' (label): <AddBond site1="RR1_PP1_M1_C2"> names A(y), which the product )"
        R"(lists and its labeled reactant does not (or lists fewer of): BNG2 writes this for a )"
        R"(rule such as )";
    check(what.find(want) != std::string::npos,
          "the label model: message \"" + what + "\" lacks \"" + want + "\"");
  }

  if (g_failures > 0) {
    std::fprintf(stderr, "%d check(s) failed\n", g_failures);
    return 1;
  }
  std::printf("malformed_operations_test: all checks passed\n");
  return 0;
}
