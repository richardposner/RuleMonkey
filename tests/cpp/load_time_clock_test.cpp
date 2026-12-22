// A value the loader fixes at load that reads time() (issue #204).
//
// The loader resolves a parameter's value, a seed amount, an energy
// pattern's energy and an Ele, MM or Arrhenius rate constant once, in an
// evaluator with no clock, where time() reads 0, and the run kept that
// number.  A parameter `k = 1e-4*time()` loaded as 0, so its rule never
// fired, and a rate constant `1e-4*(1+time())` stayed 1e-4: no error, no
// warning.  The set_param cascade read a parameter's `expr` the same way.
// BNG2.pl refuses time() in a parameter and written into a rate law, so
// only hand-edited XML reaches this; a rate that changes with time is a
// function, which the run evaluates on the clock.  The loader now refuses
// such a value, naming the parameter, species, energy pattern or rule.
//
// This test loads copies of models BNG2 wrote, each with one value edited
// to read time(), and checks each refusal.  As a control, it runs a model
// whose Function rate law reads time(), which must still load.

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
  std::string model;   // file name under the test directory
  std::string anchor;  // the text as BNG2 wrote it
  std::string edited;  // the same text, reading time()
  std::string message; // what the refusal must say
};

const char* const kReadsTime = " reads time(), but RuleMonkey fixes this value when it loads";

} // namespace

int main(int argc, char** argv) {
  if (argc != 2) {
    std::fprintf(stderr, "usage: %s <tests/cpp directory>\n", argv[0]);
    return 2;
  }
  std::filesystem::path const dir = argv[1];
  auto const path = std::filesystem::temp_directory_path() / "rm_load_time_clock.xml";

  // malformed_bonds_model.xml: parameter k (expr "1") is rule RR1's Ele
  // rate constant, seed S2 has 3 copies, and EP1's energy is G.
  std::string const bonds = "malformed_bonds_model.xml";
  std::string const k_param = R"x(<Parameter id="k" type="Constant" value="1" expr="1"/>)x";
  std::vector<Case> const cases = {
      {"parameter value", bonds, k_param,
       R"x(<Parameter id="k" type="Constant" value="1*time()" expr="1"/>)x",
       "parameter 'k' (1*time())"},
      {"parameter expr", bonds, k_param,
       R"x(<Parameter id="k" type="Constant" value="1" expr="1+time()"/>)x",
       "parameter 'k' expr (1+time())"},
      {"seed amount", bonds, R"x(<Species id="S2"  concentration="3")x",
       R"x(<Species id="S2"  concentration="3*(1+time())")x",
       "XML: species 'S2' (A(b!1,s~0).B(a!1)): amount (3*(1+time()))"},
      {"Ele rate constant, spaced call", bonds, R"x(<RateConstant value="k"/>)x",
       R"x(<RateConstant value="k*(1+time ( ))"/>)x",
       "XML: rule 'RR1' (flip): rate constant (k*(1+time ( )))"},
      {"Ele rate constant, bare time", bonds, R"x(<RateConstant value="k"/>)x",
       R"x(<RateConstant value="k*time"/>)x", "XML: rule 'RR1' (flip): rate constant (k*time)"},
      {"energy pattern", bonds, R"x(expression="G")x", R"x(expression="G+time()")x",
       "XML: energy pattern 'EP1' (A(b!1).B(a!1)): energy (G+time())"},
      {"MM rate constant", "mm_symmetry_model.xml", R"x(<RateConstant value="Km_l"/>)x",
       R"x(<RateConstant value="Km_l*(1+time())"/>)x",
       "XML: rule 'RR2' (RB): rate constant (Km_l*(1+time()))"},
      {"Arrhenius rate constant", "arrhenius_context/bivalent.xml",
       "<RateLaw id=\"RR1_RateLaw\" type=\"Arrhenius\" totalrate=\"0\">\n"
       "          <ListOfRateConstants>\n"
       "            <RateConstant value=\"phi\"/>",
       "<RateLaw id=\"RR1_RateLaw\" type=\"Arrhenius\" totalrate=\"0\">\n"
       "          <ListOfRateConstants>\n"
       "            <RateConstant value=\"phi+0*time()\"/>",
       "XML: rule 'RR1' (LR): rate constant (phi+0*time())"},
  };

  for (const auto& c : cases) {
    std::ofstream(path) << replace_once(read_file((dir / c.model).string()), c.anchor, c.edited);
    std::string const message = c.message + kReadsTime;
    try {
      rulemonkey::RuleMonkeySimulator sim(path.string());
      // Before the fix the run went ahead with time() read as 0.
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

  // The control: a Function rate law that reads time() is how BNG2 writes
  // a rate that changes with time, and still loads and runs.
  try {
    rulemonkey::RuleMonkeySimulator sim((dir / "late_start_clock_model.xml").string());
    auto const r = sim.run({0.0, 1.0, 2}, 1);
    check(r.n_times() == 3, "control: expected 3 rows, got " + std::to_string(r.n_times()));
  } catch (const std::exception& e) {
    check(false, std::string("control: ") + e.what());
  }

  if (g_failures > 0) {
    std::fprintf(stderr, "%d check(s) failed\n", g_failures);
    return 1;
  }
  std::printf("load_time_clock_test: all checks passed\n");
  return 0;
}
