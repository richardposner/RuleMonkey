// MatchOnce on a reactant the rule transforms (issue #153).
//
// BNG2 makes one reaction per species from a MatchOnce reactant, at the
// first match it finds (SpeciesGraph::isomorphicToSubgraph stops there).
// RM counts a transformed reactant once per placement of the rule's reaction
// center (and per molecule a per-molecule rate tag reaches), so wherever one
// complex can hold two it would fire the rule faster than BNG2, by up to the
// number it holds.  RM refuses such a reactant at load, as a
// Severity::Error, and runs the rest.  This test pins:
//
//   * the exact set of rules match_once_model.xml refuses (its header
//     comment gives the shape of each), and that each message names the
//     pattern and the reason, with the chain of bonds where there is one;
//   * where RM reads the attribute: on a ReactantPattern or, as a default
//     the pattern's own attribute overrides, on the ReactionRule, as "1" or
//     "true" in any case (NFsim reads the same places, and of those values
//     "1", "true" and "True");
//   * that two spellings BNG2 does not write, repeated components numbered
//     b1 and b2 in a pattern and a seed listing its components out of the
//     type's order, refuse the same rules;
//   * that add_species, set_species_count and load_state refuse a species
//     whose bonds would let a complex hold two placements of a MatchOnce
//     reactant RM ran at load because none could, counting every kind of
//     bond the session already holds (match_once_guard_model.xml), and
//     leave every other species alone.

#include "rulemonkey/simulator.hpp"

#include <algorithm>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iterator>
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

std::filesystem::path write_temp(const std::string& name, const std::string& text) {
  auto const path = std::filesystem::temp_directory_path() / name;
  std::ofstream(path) << text;
  return path;
}

// The rule names the load refuses for MatchOnce, read off the messages
// ("Rule 'RR1' (dimer_flip) marks ..."), and every Error message besides.
struct Refusals {
  std::set<std::string> rules;
  std::vector<std::string> messages;
  std::vector<std::string> other_errors;
};

Refusals refusals(const rulemonkey::RuleMonkeySimulator& sim) {
  Refusals out;
  for (const auto& f : sim.unsupported_features()) {
    if (f.severity != rulemonkey::Severity::Error)
      continue;
    if (f.element != "ReactantPattern@matchOnce") {
      out.other_errors.push_back(f.element + ": " + f.feature);
      continue;
    }
    auto const open = f.feature.find(" (");
    auto const close = f.feature.find(") marks");
    if (open == std::string::npos || close == std::string::npos || close < open) {
      out.other_errors.push_back("unparsed MatchOnce message: " + f.feature);
      continue;
    }
    out.rules.insert(f.feature.substr(open + 2, close - open - 2));
    out.messages.push_back(f.feature);
  }
  return out;
}

std::string joined(const std::set<std::string>& names) {
  std::string out;
  for (const auto& n : names)
    out += (out.empty() ? "" : ", ") + n;
  return "{" + out + "}";
}

const std::set<std::string> kRefused = {
    "dimer_flip",  "bimol_dimer",       "wild_flip",    "bound_flip", "delmols",     "repeat_flip",
    "homodimer",   "multi_repeat",      "addbond_site", "synth_site", "repeat_site", "chain_site",
    "arrh_center", "_reverse_rev_flip", "hub_both",     "tag_ctx",    "tag_bi",
};

void check_refused(const std::string& xml, const std::set<std::string>& expected,
                   const std::string& label) {
  rulemonkey::RuleMonkeySimulator const sim(xml);
  Refusals const r = refusals(sim);
  check(r.rules == expected,
        label + ": refused " + joined(r.rules) + ", expected " + joined(expected));
  std::string count_msg = label;
  count_msg += ": " + std::to_string(r.messages.size());
  count_msg += " MatchOnce errors for " + std::to_string(expected.size()) + " rules";
  check(r.messages.size() == expected.size(), count_msg);
  for (const auto& e : r.other_errors) {
    std::string msg = label;
    msg += ": unexpected error ";
    msg += e;
    check(false, msg);
  }
}

bool message_has(const Refusals& r, const std::string& rule, const std::string& text) {
  return std::any_of(r.messages.begin(), r.messages.end(), [&](const std::string& m) {
    return m.find("(" + rule + ") marks") != std::string::npos && m.find(text) != std::string::npos;
  });
}

void test_refused_set(const std::string& xml) {
  check_refused(xml, kRefused, "match_once_model");

  rulemonkey::RuleMonkeySimulator const sim(xml);
  Refusals const r = refusals(sim);
  check(message_has(r, "dimer_flip",
                    "reactant A(s~0) MatchOnce, where RM may count two reactions on one "
                    "complex: the "
                    "pattern does not list A(b) free, and a complex may hold a second A "
                    "through the bond A(b)-A(b)"),
        "dimer_flip: message names the pattern and the bond");
  check(message_has(r, "wild_flip", "reactant A(b!?,s~0) MatchOnce"),
        "wild_flip: message renders the !? bond");
  check(message_has(r, "bound_flip", "reactant A(b!+,s~0) MatchOnce"),
        "bound_flip: message renders the !+ bond");
  check(message_has(r, "delmols", "a second A through the bond A(b)-A(b)"),
        "delmols: the molecule a rule deletes is in the reaction center");
  check(message_has(r, "homodimer", "reactant J(d!1,s~0).J(d!1,s~0) MatchOnce") &&
            message_has(r, "homodimer", "a second J through the bond J(d)-J(d)"),
        "homodimer: message renders both molecules and the bond");
  check(message_has(r, "multi_repeat", "the rule changes Y(x), which Y declares 2 times"),
        "multi_repeat: a repeated component on a pattern's second molecule");
  check(message_has(r, "repeat_flip", "the rule changes S(b), which S declares 2 times"),
        "repeat_flip: message names the repeated component");
  check(message_has(r, "repeat_site", "does not list every N(b) free"),
        "repeat_site: message asks for every b free");
  check(message_has(r, "synth_site", "a second C through the bonds C(k)-K(c), K(c)-C(k)"),
        "synth_site: an AddBond to a synthesized molecule bonds C(k) to K(c)");
  check(message_has(r, "addbond_site", "a second G through the bonds G(h)-H(g), H(g)-G(h)"),
        "addbond_site: rule bind's AddBond bonds G(h) to H(g)");
  check(message_has(r, "chain_site", "a second U through the bonds U(a)-V(b), V(c)-U(a)"),
        "chain_site: message shows the chain through V");
  check(message_has(r, "arrh_center", "the rule changes B(a), which B declares 2 times"),
        "arrh_center: an Arrhenius rule's MatchOnce reactant is read");
  check(message_has(r, "_reverse_rev_flip", "reactant Z(s~1) MatchOnce"),
        "_reverse_rev_flip: the reverse half reads the product pattern's MatchOnce");
  check(message_has(r, "hub_both", "a second Pb through the bonds Pb(h)-Hb(p), Hb(p)-Pb(h)"),
        "hub_both: the walk from the pattern's second molecule finds the second Pb");
  check(message_has(r, "tag_ctx",
                    "the rate law tags Xt per molecule, the pattern does not list Xt(y) free, and "
                    "a complex may hold a second Xt through the bonds Xt(y)-Yt(x), Yt(x)-Xt(y)"),
        "tag_ctx: the walk starts from the molecule the rate law tags");
  check(message_has(r, "tag_bi", "the rate law tags Xt per molecule"),
        "tag_bi: a tag that is the rate law's second factor is walked too");
  for (const auto& m : r.messages)
    check(m.find("Pass --ignore-unsupported") != std::string::npos,
          "every MatchOnce refusal says how to run anyway: " + m);
}

// Hand-edited copies of match_once_model.xml.  RM reads matchOnce on the
// ReactantPattern, and on the ReactionRule as a default the pattern
// overrides, as "1" or "true" in any case; BNG2 writes only the first, as
// "1".  And two spellings of the same model that BNG2 does not write, which
// must refuse the same rules: a pattern naming repeated components b1 and
// b2, and a seed listing its components out of the type's order.
// The opening of the ReactionRule element named `name`, up to its name:
// `<ReactionRule id="RR7" name="plain_flip"`.
std::string rule_anchor(const std::string& xml_text, const std::string& name) {
  std::string const tail = R"(" name=")" + name + R"(")";
  auto const at = xml_text.find(tail);
  auto const open = xml_text.rfind(R"(<ReactionRule id=")", at);
  if (at == std::string::npos || open == std::string::npos)
    throw std::runtime_error("no ReactionRule named " + name);
  return xml_text.substr(open, at + tail.size() - open);
}

// The id of the ReactionRule named `name`.
std::string rule_id(const std::string& xml_text, const std::string& name) {
  std::string const anchor = rule_anchor(xml_text, name);
  std::string const lead = R"(<ReactionRule id=")";
  return anchor.substr(lead.size(), anchor.find('"', lead.size()) - lead.size());
}

void test_xml_variants(const std::string& xml) {
  std::string const base = read_file(xml);
  std::string const rule = rule_anchor(base, "plain_flip");
  std::string const pattern = R"(<ReactantPattern id=")" + rule_id(base, "plain_flip") + R"(_RP1")";
  std::string const dimer_pattern =
      R"(<ReactantPattern id=")" + rule_id(base, "dimer_flip") + R"(_RP1" matchOnce=)";
  auto with_plain = kRefused;
  with_plain.insert("plain_flip");

  struct Case {
    std::string label;
    std::function<std::string(const std::string&)> edit;
    std::set<std::string> expected;
  };
  std::vector<Case> const cases = {
      {R"(rule-level matchOnce="1")",
       [&](const std::string& t) { return replace_once(t, rule, rule + R"( matchOnce="1")"); },
       with_plain},
      {R"(rule-level matchOnce="TRUE")",
       [&](const std::string& t) { return replace_once(t, rule, rule + R"( matchOnce="TRUE")"); },
       with_plain},
      {R"(rule-level matchOnce="0")",
       [&](const std::string& t) { return replace_once(t, rule, rule + R"( matchOnce="0")"); },
       kRefused},
      {R"(rule-level "true", pattern-level "0")",
       [&](const std::string& t) {
         return replace_once(replace_once(t, rule, rule + R"( matchOnce="true")"), pattern,
                             pattern + R"( matchOnce="0")");
       },
       kRefused},
      {R"(pattern-level matchOnce="True")",
       [&](const std::string& t) {
         return replace_once(t, pattern, pattern + R"( matchOnce="True")");
       },
       with_plain},
      {"repeat_free's pattern naming its two b as b1 and b2, as older XML does",
       [&](const std::string& t) {
         std::string const c1 =
             R"(<Component id=")" + rule_id(base, "repeat_free") + R"(_RP1_M1_C1" name="b")";
         std::string const c2 =
             R"(<Component id=")" + rule_id(base, "repeat_free") + R"(_RP1_M1_C2" name="b")";
         return replace_once(replace_once(t, c1, c1.substr(0, c1.size() - 1) + R"(1")"), c2,
                             c2.substr(0, c2.size() - 1) + R"(2")");
       },
       kRefused},
      {"the A dimer seed listing s before b, so its bond names component 2 of 2",
       [&](const std::string& t) {
         std::string out = t;
         for (const std::string m : {"S1_M1", "S1_M2"}) {
           std::string const b = R"(              <Component id=")" + m +
                                 R"(_C1" name="b" numberOfBonds="1"/>)" + "\n";
           std::string const st = R"(              <Component id=")" + m +
                                  R"(_C2" name="s" state="0" numberOfBonds="0"/>)" + "\n";
           std::string const b_first = b + st;
           std::string const s_first = st + b;
           out = replace_once(out, b_first, s_first);
         }
         return out;
       },
       kRefused},
      {R"(dimer_flip's pattern set to matchOnce="0")",
       [&](const std::string& t) {
         return replace_once(t, dimer_pattern + R"("1">)", dimer_pattern + R"("0">)");
       },
       [] {
         auto s = kRefused;
         s.erase("dimer_flip");
         return s;
       }()},
  };
  for (const auto& c : cases) {
    auto const path = write_temp("rm_match_once_attr.xml", c.edit(base));
    try {
      check_refused(path.string(), c.expected, c.label);
    } catch (const std::exception& e) {
      check(false, c.label + ": threw " + e.what());
    }
    std::filesystem::remove(path);
  }

  // An AddBond RM cannot place on two components leaves it blind to which
  // molecules that bond joins, so every MatchOnce reactant the walk would
  // decide is refused; context and a whole-species delete still run. Here
  // bind's reactant names its bonding component "q", which its type does
  // not declare, so the AddBond still names a component of the rule but RM
  // cannot tell which component of the type it is.
  std::string const bind_id = rule_id(base, "bind");
  std::string const comp = R"(<Component id=")" + bind_id + R"(_RP1_M1_C1" name="h")";
  auto const path = write_temp(
      "rm_match_once_attr.xml",
      replace_once(base, comp, R"(<Component id=")" + bind_id + R"(_RP1_M1_C1" name="q")"));
  std::set<std::string> blind = kRefused;
  for (const std::string n :
       {"free_flip", "mono_flip", "repeat_center", "addbond_free", "repeat_free", "synth_end",
        "receptor", "ring_flip", "seed_ring", "multi_mol", "lr_flip", "lr_unbind", "arrh_run",
        "tag_lr", "tag_other"})
    blind.insert(n);
  std::string const label = "bind bonding a component its type does not declare";
  try {
    check_refused(path.string(), blind, label);
    rulemonkey::RuleMonkeySimulator const sim(path.string());
    check(message_has(refusals(sim), "free_flip",
                      "rule '" + bind_id +
                          "' makes a bond RM could not place on two components, so RM cannot "
                          "tell which molecules it joins"),
          label + ": message names the rule whose bond did not resolve");
  } catch (const std::exception& e) {
    check(false, label + ": threw " + e.what());
  }
  std::filesystem::remove(path);
}

// `fn` throws a std::runtime_error whose message holds every string in `has`.
void check_throws(const std::function<void()>& fn, const std::vector<std::string>& has,
                  const std::string& label) {
  try {
    fn();
    check(false, label + ": did not throw");
  } catch (const std::runtime_error& e) {
    std::string const what = e.what();
    for (const auto& h : has)
      if (what.find(h) == std::string::npos) {
        std::string msg = label;
        msg += R"(: message lacks ")";
        msg += h;
        msg += R"(": )";
        msg += what;
        check(false, msg);
      }
  }
}

void check_no_throw(const std::function<void()>& fn, const std::string& label) {
  try {
    fn();
  } catch (const std::exception& e) {
    check(false, label + ": threw " + e.what());
  }
}

void test_runtime_guards(const std::string& guard_xml, const std::string& bonded_xml) {
  std::string const dimer = "M(b!1,s~0).M(b!1,s~0)";
  {
    rulemonkey::RuleMonkeySimulator sim(guard_xml);
    check(refusals(sim).rules.empty() && refusals(sim).other_errors.empty(),
          "match_once_guard_model loads without an error");
    sim.initialize(11);

    check_throws([&] { sim.add_species(dimer, 1); },
                 {"add_species('" + dimer + "')", "rule 'RR1' (flip)", "M(s~0)",
                  "a second M through the bond M(b)-M(b)"},
                 "add_species of an M dimer");
    check(sim.get_species_count(dimer) == 0, "a refused add_species adds nothing");
    check_throws([&] { sim.set_species_count(dimer, 2); },
                 {"set_species_count('" + dimer + "')", "rule 'RR1' (flip)"},
                 "set_species_count of an M dimer to 2");
    check(sim.get_species_count(dimer) == 0, "a refused set_species_count adds nothing");

    check_no_throw([&] { sim.set_species_count(dimer, 0); },
                   "set_species_count of an M dimer to 0");
    check_no_throw([&] { sim.add_species("M(b,s~0)", 5); }, "add_species of a lone M");
    check(sim.get_species_count("M(b,s~0)") == 105, "add_species of a lone M adds 5");
    check_no_throw([&] { sim.add_species("P(q!1).P(q!1)", 3); },
                   "add_species of a P dimer, which no MatchOnce reactant reads");
    check(sim.get_species_count("P(q!1).P(q!1)") == 3, "add_species of a P dimer adds 3");

    // A bond within one W makes a ring, which holds one W; a bond between
    // two W holds two.
    check_no_throw([&] { sim.add_species("W(x!1,y!1,s~0)", 2); }, "add_species of a W ring");
    check(sim.get_species_count("W(x!1,y!1,s~0)") == 2, "add_species of a W ring adds 2");
    check_throws([&] { sim.add_species("W(x!1,y,s~0).W(x!1,y,s~0)", 1); },
                 {"rule 'RR2' (wflip)", "a second W through the bond W(x)-W(x)"},
                 "add_species of a W dimer");

    // U.V and J.U each hold one U, but join can bond the V of one to the J
    // of the other: once the session holds U.V, J.U is refused.
    std::string const uv = "U(a!1,s~0).V(b!1,c)";
    std::string const ju = "J(d,e!1).U(a!1,s~0)";
    check_no_throw([&] { sim.add_species(uv, 4); }, "add_species of U.V");
    check_throws(
        [&] { sim.add_species(ju, 4); },
        {"add_species('" + ju + "')", "rule 'RR3' (uflip)", "a second U through the bonds U(a)-"},
        "add_species of J.U once the session holds U.V");
    check(sim.get_species_count(ju) == 0, "a refused add_species of J.U adds nothing");
    check_no_throw([&] { sim.simulate(0.0, 0.1, 1); }, "the session runs on");

    // The other way round, on a fresh session: J.U alone is fine, and then
    // U.V is refused.
    rulemonkey::RuleMonkeySimulator other(guard_xml);
    other.initialize(12);
    check_no_throw([&] { other.add_species(ju, 4); }, "add_species of J.U");
    check_throws([&] { other.set_species_count(uv, 4); },
                 {"set_species_count('" + uv + "')", "rule 'RR3' (uflip)"},
                 "set_species_count of U.V once the session holds J.U");
    // initialize starts the session over from the seeds, and with it what
    // the session can make; set_species_count adds to that as add_species
    // does.
    other.initialize(13);
    check_no_throw([&] { other.set_species_count(uv, 4); },
                   "set_species_count of U.V after initialize");
    check_throws([&] { other.add_species(ju, 1); }, {"rule 'RR3' (uflip)"},
                 "add_species of J.U once set_species_count brought in U.V");

    // A state this model saved itself loads back: its W rings are bonds
    // within one molecule, and U.V alone holds one U.  The loaded session
    // holds U.V, so J.U is then refused.
    auto const own = std::filesystem::temp_directory_path() / "rm_match_once_own.state";
    sim.save_state(own.string());
    rulemonkey::RuleMonkeySimulator again(guard_xml);
    check_no_throw([&] { again.load_state(own.string()); }, "load_state of its own state");
    check(again.has_session(), "load_state of its own state leaves a session");
    check_throws([&] { again.add_species(ju, 1); }, {"rule 'RR3' (uflip)"},
                 "add_species of J.U into a loaded session that holds U.V");
    std::filesystem::remove(own);
  }

  // A state that bonds M(b), saved from the bonded variant, is refused.
  auto const path = std::filesystem::temp_directory_path() / "rm_match_once_bonded.state";
  {
    rulemonkey::RuleMonkeySimulator bonded(bonded_xml);
    check(refusals(bonded).rules == std::set<std::string>{"flip"},
          "match_once_guard_bonded_model refuses flip at load");
    bonded.initialize(5);
    // The load reported flip, and a caller running the model anyway has
    // accepted that; a species bonding a new component is not refused
    // again for flip.
    check_no_throw([&] { bonded.add_species("P(q!1).P(q!1)", 1); },
                   "add_species of a P dimer where the load already reported flip");
    bonded.simulate(0.0, 0.1, 1);
    bonded.save_state(path.string());

    // The bonded model itself already reported flip; its own state loads.
    rulemonkey::RuleMonkeySimulator same(bonded_xml);
    check_no_throw([&] { same.load_state(path.string()); }, "the bonded model loads its own state");
  }
  {
    rulemonkey::RuleMonkeySimulator sim(guard_xml);
    sim.initialize(7);
    check_throws([&] { sim.load_state(path.string()); },
                 {"load_state('" + path.string() + "'): the saved state", "rule 'RR1' (flip)",
                  "a second M through the bond M(b)-M(b)"},
                 "load_state of a state that bonds M(b)");
    // As on any load_state that fails, the session it replaced is gone.
    check(!sim.has_session(), "a refused load_state leaves no session");
  }
  std::filesystem::remove(path);
}

} // namespace

int main(int argc, char* argv[]) {
  if (argc < 4) {
    std::fprintf(stderr, "Usage: match_once_test <match_once_model.xml> "
                         "<match_once_guard_model.xml> <match_once_guard_bonded_model.xml>\n");
    return 2;
  }
  try {
    test_refused_set(argv[1]);
    test_xml_variants(argv[1]);
    test_runtime_guards(argv[2], argv[3]);
  } catch (const std::exception& e) {
    std::fprintf(stderr, "FAIL: unexpected exception: %s\n", e.what());
    return 1;
  }
  if (g_failures > 0) {
    std::fprintf(stderr, "%d check(s) failed\n", g_failures);
    return 1;
  }
  std::printf("match_once_test: all checks passed\n");
  return 0;
}
