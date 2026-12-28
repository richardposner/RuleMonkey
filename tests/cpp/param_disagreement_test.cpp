// What an override makes of a derived parameter is what BNG2.pl makes of it, or
// the override is refused.
//
// BNG2.pl writes a derived parameter twice, as its text (`expr=`) and as the
// number it worked out (`value=`), and RuleMonkey's evaluator can give the
// text another number: BNG2 2.9.6 counts a zero written `0.0` as true, and
// 2.9.5 gives `(a>1)&&c` the value of c.  The set_param cascade took an
// expression whose number had not moved as one the override does not reach.
// For `x 0.0`, `p if(x,c,7)`, that number is 7 whatever c is, so
// set_param("c", 4) left p at the loaded 5, without a word, for BNG2's 4
// (issue #258).  Such an override is refused.
//
// The rounding of the numbers in the XML is no such difference (issue #267).
// BNG2 works from 1/3 and writes 0.33333333, and the cascade worked from what
// is written.  `third*3 == 1` and `1-3*third` did not come out as BNG2 has them
// and were refused, and `1+(third-2*sixth)*big` did at big = 1, and then was -9
// at 1e9, for 1, without a word.
//
// The expected values are BNG2.pl 2.9.7's, from setParameter on the fixture.

#include "rulemonkey/simulator.hpp"

#include <cmath>
#include <cstdio>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

using Sim = rulemonkey::RuleMonkeySimulator;
using Values = std::map<std::string, double>;

int g_failures = 0;

void check(bool ok, const std::string& msg) {
  if (!ok) {
    std::fprintf(stderr, "FAIL: %s\n", msg.c_str());
    ++g_failures;
  }
}

Values values_of(const Sim& sim) {
  Values out;
  for (const auto& name : sim.parameter_names())
    out[name] = sim.get_parameter(name);
  return out;
}

// Every parameter is `before` bit for bit, except those in `moved`, which are
// held to the eight digits BNG2 writes.
void check_values(const Sim& sim, Values before, const Values& moved, const std::string& when) {
  for (const auto& [name, got] : values_of(sim)) {
    auto const it = moved.find(name);
    double const want = it != moved.end() ? it->second : before.at(name);
    double const slack = it != moved.end() ? 1e-7 * std::fabs(want) : 0;
    if (std::fabs(got - want) <= slack)
      continue;
    std::ostringstream msg;
    msg.precision(17);
    msg << when << ": " << name << " is " << got << ", want " << want;
    check(false, msg.str());
  }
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

// `param` = `value` is refused by all four calls, naming `text` (the parameter
// and its expression), `evaluated` and `written`, and changes nothing.
void check_refused(const std::string& xml, const std::string& param, double value,
                   const std::string& text, const std::string& evaluated,
                   const std::string& written) {
  Sim sim(xml);
  // An override already in force stays as it was.
  sim.set_param("u", 4);
  auto const before = values_of(sim);

  rulemonkey::ScanSpec spec;
  spec.parameter = param;
  spec.par_min = value;
  spec.par_max = before.at(param);
  spec.n_points = 2;
  spec.per_point = {0.0, 0.1, 1};

  auto const check_call = [&](const std::string& call, const std::string& what) {
    std::string const when = call + " " + param;
    check(what.find("parameter " + text) != std::string::npos &&
              what.find("gives " + evaluated + " ") != std::string::npos &&
              what.find("value=\"" + written + "\"") != std::string::npos,
          when + " should be refused for " + text + ", which gives " + evaluated + " for " +
              written + "; it says \"" + what + "\"");
    check_values(sim, before, {}, "after " + when);
  };
  check_call("set_param", refusal([&] { sim.set_param(param, value); }));
  sim.clear_param_overrides();
  sim.set_param("u", 4);
  check_call("set_params", refusal([&] { sim.set_params({{"u", 5}, {param, value}}); }));
  sim.clear_param_overrides();
  sim.set_param("u", 4);
  check_call("parameter_scan", refusal([&] { sim.parameter_scan(spec); }));
  check_call("bifurcate", refusal([&] { sim.bifurcate(spec); }));
}

// `param` = `value` is taken, and moves `moved` and nothing else.
void check_taken(const std::string& xml, const std::string& param, double value, Values moved) {
  Sim sim(xml);
  auto const loaded = values_of(sim);
  auto const what = refusal([&] { sim.set_param(param, value); });
  check(what.empty(), "set_param " + param + " is refused: \"" + what + "\"");
  moved[param] = value;
  check_values(sim, loaded, moved, "after set_param " + param);
  sim.clear_param_overrides();
  check_values(sim, loaded, {}, "after clearing " + param);
}

// The fixture as BNG2 2.9.5 writes it, which differs in r alone.
std::string as_written_by_2_9_5(const std::string& xml, const std::string& path) {
  std::ifstream const in(xml);
  std::stringstream ss;
  ss << in.rdbuf();
  std::string text = ss.str();
  std::string const from = R"(<Parameter id="r" type="Constant" value="1")";
  auto const pos = text.find(from);
  if (pos == std::string::npos)
    throw std::runtime_error("fixture text not found: " + from);
  text.replace(pos, from.size(), R"(<Parameter id="r" type="Constant" value="5")");
  std::ofstream(path) << text;
  return path;
}

// Overriding the parameter too says what it is, and what derives from it
// follows.
void test_way_round(const std::string& xml) {
  Sim sim(xml);
  auto const loaded = values_of(sim);
  sim.set_params({{"c", 4}, {"p", 4}});
  check_values(sim, loaded, {{"c", 4}, {"p", 4}, {"chain", 8}}, "c and p set together");
  sim.clear_param_overrides();
  sim.set_param("p", 4);
  sim.set_param("c", 4);
  check_values(sim, loaded, {{"c", 4}, {"p", 4}, {"chain", 8}}, "p set, then c");
}

// A run after a refusal is the run without it.
void test_run(const std::string& xml) {
  Sim plain(xml);
  Sim refused(xml);
  check(!refusal([&] { refused.set_param("c", 4); }).empty(), "set_param c is taken");
  auto const a = plain.run({0.0, 5.0, 5}, 1);
  auto const b = refused.run({0.0, 5.0, 5}, 1);
  check(a.observable_data == b.observable_data, "a refused override changes the run after it");
}

} // namespace

int main(int argc, char* argv[]) {
  if (argc < 3) {
    std::fprintf(stderr, "usage: %s <param_disagreement_model.xml> <scratch.xml>\n", argv[0]);
    return 2;
  }
  std::string const xml = argv[1];
  try {
    std::string const xml_2_9_5 = as_written_by_2_9_5(xml, argv[2]);

    // BNG2 and ExprTk read the text differently: the issue's two cases, and
    // one reached through another derived parameter.
    check_refused(xml, "c", 4, "'p' (if(x,c,7))", "7", "5");
    check_refused(xml_2_9_5, "d", 4, "'r' (((a>1)!=0) and (d!=0))", "1", "5");
    check_refused(xml, "b", 1, "'t' (if(x,s,7))", "7", "6");
    check_refused(xml, "j", 4, "'v' (if(x,(j/3),7))", "7", "1.6666667");

    // The 1e30 is no reason to put 7 for 5 down to rounding.
    check_refused(xml, "g2", 4, "'guard' (if((b==2),if(x,g2,7),1e30))", "7", "5");

    // They read it alike, and the eight digits of what it reads would change it
    // (issue #267): a condition, a difference, one the override magnifies, and
    // what derives from them.
    check_taken(xml, "e", 4, {{"edge", 4}});
    check_taken(xml, "h", 4, {{"small", 4.936e-8}});
    check_taken(xml, "big", 1e9, {});
    check_taken(xml, "third", 0.3,
                {{"edge", 7}, {"amp", 0.96666667}, {"rest", 0.1}, {"tenth", 2}, {"off", -0.03333}});
    check_taken(xml, "third", 0.5,
                {{"edge", 7}, {"amp", 1.1666667}, {"rest", -0.5}, {"tenth", -4}, {"off", 0.16667}});
    // 0.33333333 is how the XML writes 1/3, so setting it moves nothing.
    check_taken(xml, "third", 0.33333333, {});
    // The last digit of a double, and what derives from it.
    check_taken(xml, "f2", 0.01, {{"cube", 0.00018}, {"three", 0.00054}});
    // `v` is known to eight digits only, whose rounding the ninth power
    // magnifies.  Once it is set, what derives from it is exact.
    check_taken(xml, "v", 2, {{"ninth", 512}, {"vu", 6}});

    // 2.9.6 and later write the 1 that ExprTk gives.
    check_taken(xml, "d", 4, {});
    // The control: a zero written `0` is false in both.
    check_taken(xml, "g", 4, {});
    check_taken(xml, "u", 4,
                {{"w", 8}, {"vu", 6.6666667}, {"_InitialConc1", 40}, {"_rateLaw1", 0.8}});
    check_taken(xml, "n", 90, {{"lo", 30}, {"gap", 3.34}});
    // An override that moves nothing reaches nothing.
    check_taken(xml, "c", 5, {});

    test_way_round(xml);
    test_run(xml);
  } catch (const std::exception& e) {
    std::fprintf(stderr, "EXCEPTION: %s\n", e.what());
    return 2;
  }
  std::remove(argv[2]);

  if (g_failures > 0) {
    std::fprintf(stderr, "\n%d assertion(s) failed\n", g_failures);
    return 1;
  }
  std::fprintf(stderr, "OK: an override gives the derived parameters BNG2.pl's values, or is "
                       "refused\n");
  return 0;
}
