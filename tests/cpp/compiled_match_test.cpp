// The single-molecule matcher at the size where it changes method (issue
// #130).
//
// The loader compiles each pattern component to a 64-bit mask of the type's
// components it can map to, and count_embeddings_single works on those masks.
// A molecule type or a pattern of more than 64 components does not fit and
// takes the older matcher, count_embeddings_single_reference.  This test
// writes a model with types of 1, 2, 63, 64 and 65 components and checks
// counts whose value is known, on both sides of that line and on its last
// bit:
//
//   D<n>(c0,...,c<n-1>)  components all named differently, the last with a
//                        state: a pattern naming the last one, a pattern
//                        naming every one, and none
//   S<n>(s,...,s)        n components of one name: s~1 on the first, the
//                        middle and the last, and the last bonded to a B
//
// A rule then turns every s~0 of the S<n> to s~1.  Run until nothing can
// fire, it has to have reached every component, so the sampler's list of
// matches held each of them.

#include "rulemonkey/simulator.hpp"

#include <cstdio>
#include <exception>
#include <fstream>
#include <map>
#include <set>
#include <string>
#include <vector>

namespace {

int g_failures = 0;

void check(double got, double expect, const std::string& what) {
  if (got != expect) {
    std::fprintf(stderr, "FAIL: %s: %g, expected %g\n", what.c_str(), got, expect);
    ++g_failures;
  }
}

constexpr int kOnCopies = 3;  // D<n> seeded with its last component ~1
constexpr int kOffCopies = 5; // and with it ~0

struct Comp {
  std::string name;
  std::string state; // "" = not written
  std::string bonds; // the numberOfBonds attribute
};

std::string num(int i) { return std::to_string(i); }

std::string molecule_xml(const std::string& id, const std::string& type,
                         const std::vector<Comp>& comps) {
  std::string x = "<Molecule id=\"" + id + "\" name=\"" + type + "\">";
  if (!comps.empty()) {
    x += "<ListOfComponents>";
    for (std::size_t i = 0; i < comps.size(); ++i) {
      x += "<Component id=\"" + id + "_C" + num(static_cast<int>(i) + 1) + "\" name=\"" +
           comps[i].name + "\"";
      if (!comps[i].state.empty())
        x += " state=\"" + comps[i].state + "\"";
      x += " numberOfBonds=\"" + comps[i].bonds + "\"/>";
    }
    x += "</ListOfComponents>";
  }
  return x + "</Molecule>";
}

std::string bond_xml(const std::string& site1, const std::string& site2) {
  return "<ListOfBonds><Bond id=\"b_" + site1 + "\" site1=\"" + site1 + "\" site2=\"" + site2 +
         "\"/></ListOfBonds>";
}

// Collects the model's species, observables and rules, and each observable's
// value at t = 0.
struct Builder {
  std::string types, species, observables, rules;
  std::map<std::string, double> expect;
  int n_species = 0, n_observables = 0, n_rules = 0;

  void add_type(const std::string& name, const std::vector<std::string>& comps,
                const std::set<int>& stateful) {
    types += "<MoleculeType id=\"" + name + "\"><ListOfComponentTypes>";
    for (int i = 0; i < static_cast<int>(comps.size()); ++i) {
      types += "<ComponentType id=\"" + comps[i] + "\"";
      types += stateful.count(i) != 0
                   ? "><ListOfAllowedStates><AllowedState id=\"0\"/><AllowedState id=\"1\"/>"
                     "</ListOfAllowedStates></ComponentType>"
                   : "/>";
    }
    types += "</ListOfComponentTypes></MoleculeType>";
  }

  // `bond_to_b`: the component bonded to a B(a), or -1.
  void add_species(const std::string& type, const std::vector<Comp>& comps, int count,
                   int bond_to_b = -1) {
    std::string const id = "S" + num(++n_species);
    species += "<Species id=\"" + id + "\" concentration=\"" + num(count) + "\" name=\"" + id +
               "\"><ListOfMolecules>" + molecule_xml(id + "_M1", type, comps);
    if (bond_to_b >= 0)
      species += molecule_xml(id + "_M2", "B", {{"a", "", "1"}});
    species += "</ListOfMolecules>";
    if (bond_to_b >= 0)
      species += bond_xml(id + "_M1_C" + num(bond_to_b + 1), id + "_M2_C1");
    species += "</Species>";
  }

  // A Molecules observable of one pattern.  `bond_to_b` as above.
  void observe(const std::string& name, const std::string& type, const std::vector<Comp>& comps,
               double value, int bond_to_b = -1) {
    std::string const id = "O" + num(++n_observables);
    observables += "<Observable id=\"" + id + "\" name=\"" + name +
                   R"(" type="Molecules"><ListOfPatterns><Pattern id=")" + id +
                   "_P1\"><ListOfMolecules>" + molecule_xml(id + "_P1_M1", type, comps);
    if (bond_to_b >= 0)
      observables += molecule_xml(id + "_P1_M2", "B", {{"a", "", "1"}});
    observables += "</ListOfMolecules>";
    if (bond_to_b >= 0)
      observables += bond_xml(id + "_P1_M1_C" + num(bond_to_b + 1), id + "_P1_M2_C1");
    observables += "</Pattern></ListOfPatterns></Observable>";
    expect[name] = value;
  }

  // type(s~0) -> type(s~1), whatever the site is bonded to.
  void add_flip_rule(const std::string& type) {
    std::string const id = "RR" + num(++n_rules);
    std::string const re = id + "_RP1", pr = id + "_PP1";
    rules +=
        R"(<ReactionRule id=")" + id + R"(" name=")" + id +
        R"(" symmetry_factor="1"><ListOfReactantPatterns><ReactantPattern id=")" + re +
        "\"><ListOfMolecules>" + molecule_xml(re + "_M1", type, {{"s", "0", "?"}}) +
        "</ListOfMolecules></ReactantPattern></ListOfReactantPatterns>"
        "<ListOfProductPatterns><ProductPattern id=\"" +
        pr + "\"><ListOfMolecules>" + molecule_xml(pr + "_M1", type, {{"s", "1", "?"}}) +
        "</ListOfMolecules></ProductPattern></ListOfProductPatterns><RateLaw id=\"" + id +
        R"(_RateLaw" type="Ele" totalrate="0"><ListOfRateConstants>)"
        R"(<RateConstant value="k"/></ListOfRateConstants></RateLaw><Map><MapItem sourceID=")" +
        re + "_M1\" targetID=\"" + pr + "_M1\"/><MapItem sourceID=\"" + re +
        "_M1_C1\" targetID=\"" + pr + "_M1_C1\"/></Map><ListOfOperations><StateChange site=\"" +
        re + R"(_M1_C1" finalState="1"/></ListOfOperations></ReactionRule>)";
  }

  std::string xml() const {
    return R"(<?xml version="1.0" encoding="UTF-8"?>)"
           R"(<sbml xmlns="http://www.sbml.org/sbml/level3" level="3" version="1">)"
           R"(<model id="compiled_match"><ListOfParameters>)"
           R"(<Parameter id="k" type="Constant" value="1" expr="1"/></ListOfParameters>)"
           "<ListOfMoleculeTypes>" +
           types +
           "</ListOfMoleculeTypes><ListOfCompartments></ListOfCompartments><ListOfSpecies>" +
           species + "</ListOfSpecies><ListOfReactionRules>" + rules +
           "</ListOfReactionRules><ListOfObservables>" + observables +
           "</ListOfObservables><ListOfFunctions></ListOfFunctions></model></sbml>\n";
  }
};

void add_distinct(Builder& b, int n) {
  std::string const type = "D" + num(n);
  std::vector<std::string> names;
  std::vector<Comp> on, off, all;
  for (int i = 0; i < n; ++i) {
    bool const last = i == n - 1;
    names.push_back("c" + num(i));
    on.push_back({names.back(), last ? "1" : "", "0"});
    off.push_back({names.back(), last ? "0" : "", "0"});
    all.push_back({names.back(), last ? "1" : "", "0"});
  }
  b.add_type(type, names, {n - 1});
  b.add_species(type, on, kOnCopies);
  b.add_species(type, off, kOffCopies);
  b.observe(type + "_on", type, {{names.back(), "1", "?"}}, kOnCopies);
  b.observe(type + "_off", type, {{names.back(), "0", "0"}}, kOffCopies);
  b.observe(type + "_all", type, all, kOnCopies);
  b.observe(type + "_any", type, {}, kOnCopies + kOffCopies);
  b.observe(type + "_bound", type, {{names.back(), "", "+"}}, 0);
}

void add_repeated(Builder& b, int n) {
  std::string const type = "S" + num(n);
  std::set<int> const ones = {0, n / 2, n - 1};
  std::set<int> stateful;
  std::vector<Comp> comps;
  for (int i = 0; i < n; ++i) {
    stateful.insert(i);
    comps.push_back({"s", ones.count(i) != 0 ? "1" : "0", i == n - 1 ? "1" : "0"});
  }
  b.add_type(type, std::vector<std::string>(n, "s"), stateful);
  b.add_species(type, comps, 1, n - 1);
  int const n1 = static_cast<int>(ones.size());
  b.observe(type + "_one", type, {{"s", "1", "?"}}, n1);
  b.observe(type + "_zero", type, {{"s", "0", "?"}}, n - n1);
  b.observe(type + "_free", type, {{"s", "", "0"}}, n - 1);
  b.observe(type + "_bound", type, {{"s", "", "+"}}, 1);
  b.observe(type + "_bound_one", type, {{"s", "1", "+"}}, 1);
  b.observe(type + "_bound_zero", type, {{"s", "0", "+"}}, 0);
  b.observe(type + "_partner", type, {{"s", "1", "1"}}, 1, 0);
  if (n >= 2) {
    // Two components of a pattern take two different components of the
    // molecule, in either order.
    b.observe(type + "_one_one", type, {{"s", "1", "?"}, {"s", "1", "?"}}, n1 * (n1 - 1));
    b.observe(type + "_one_zero", type, {{"s", "1", "?"}, {"s", "0", "?"}}, n1 * (n - n1));
    b.observe(type + "_one_any", type, {{"s", "1", "?"}, {"s", "", "?"}}, n1 * (n - 1));
    b.observe(type + "_partner_one", type, {{"s", "", "1"}, {"s", "1", "0"}}, n1 - 1, 0);
    // And not the same one: only one component is bonded.
    b.observe(type + "_bound_bound", type, {{"s", "", "+"}, {"s", "", "+"}}, 0);
  }
  b.add_flip_rule(type);
}

} // namespace

int main(int argc, char** argv) {
  if (argc != 2) {
    std::fprintf(stderr, "usage: compiled_match_test MODEL_OUT.xml\n");
    return 2;
  }
  try {
    Builder b;
    b.add_type("B", {"a"}, {});
    std::vector<int> const sizes = {1, 2, 63, 64, 65};
    for (int const n : sizes) {
      add_distinct(b, n);
      add_repeated(b, n);
    }
    {
      std::ofstream out(argv[1]);
      out << b.xml();
      if (!out)
        throw std::runtime_error(std::string("cannot write ") + argv[1]);
    }

    rulemonkey::RuleMonkeySimulator sim(argv[1]);
    std::vector<std::string> const names = sim.observable_names();
    for (std::uint64_t seed = 1; seed <= 5; ++seed) {
      sim.initialize(seed);
      std::vector<double> const start = sim.get_observable_values();
      if (names.size() != b.expect.size())
        throw std::runtime_error("the model has the wrong number of observables");
      for (std::size_t i = 0; i < names.size(); ++i)
        check(start[i], b.expect.at(names[i]), names[i] + " at t = 0");

      // At rate 1 a site is left at s~0 at t = 100 with probability 4e-44.
      sim.step_to(100.0);
      std::vector<double> const end = sim.get_observable_values();
      std::map<std::string, double> last;
      for (std::size_t i = 0; i < names.size(); ++i)
        last[names[i]] = end[i];
      for (int const n : sizes) {
        std::string const type = "S" + num(n);
        check(last.at(type + "_one"), n, type + "_one at the end");
        check(last.at(type + "_zero"), 0, type + "_zero at the end");
        check(last.at(type + "_bound_one"), 1, type + "_bound_one at the end");
        if (n >= 2)
          check(last.at(type + "_one_one"), n * (n - 1), type + "_one_one at the end");
      }
    }
  } catch (const std::exception& e) {
    std::fprintf(stderr, "ERROR: %s\n", e.what());
    return 1;
  }
  if (g_failures == 0)
    std::printf("compiled_match_test: all checks passed\n");
  return g_failures == 0 ? 0 : 1;
}
