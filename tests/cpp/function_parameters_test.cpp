// Functions, energy patterns and Arrhenius rates read the full values of the
// parameters, as BNG2.pl's simulators do (issue #269).
//
// BNG2.pl writes `third 1/3` into the XML as `value="0.33333333" expr="1/3"`.
// Functions used to be evaluated from the eight digits, with no override and
// without a word: `100+(third-2*sixth)*big` was 97 in this model, for 100, and
// `if(third*3==1,100,10)` was 10, for 100.  The expected values are what
// BNG2.pl 2.9.7 prints for the model with print_functions.
//
// The energies are checked by a run, which has to be the same, digit for digit,
// as one of the model with their values written for them.

#include "rulemonkey/simulator.hpp"

#include <cstdio>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

using Sim = rulemonkey::RuleMonkeySimulator;

int g_failures = 0;

void check(bool ok, const std::string& msg) {
  if (!ok) {
    std::fprintf(stderr, "FAIL: %s\n", msg.c_str());
    ++g_failures;
  }
}

std::string read_file(const std::string& path) {
  std::ifstream const in(path);
  std::stringstream ss;
  ss << in.rdbuf();
  return ss.str();
}

// `text` with every `from` replaced.
std::string replaced(std::string text, const std::string& from, const std::string& to) {
  auto pos = text.find(from);
  if (pos == std::string::npos)
    throw std::runtime_error("fixture text not found: " + from);
  for (; pos != std::string::npos; pos = text.find(from, pos + to.size()))
    text.replace(pos, from.size(), to);
  return text;
}

// The functions of the model, in the order it declares them.
void check_functions(Sim& sim, const std::vector<double>& expected, const std::string& when) {
  sim.initialize(1);
  auto const names = sim.function_names();
  auto const values = sim.get_function_values();
  sim.destroy_session();
  check(values.size() == expected.size(), when + ": the model should have five functions");
  for (std::size_t i = 0; i < values.size() && i < expected.size(); ++i)
    check(values[i] == expected[i], when + ": " + names[i] + " is " + std::to_string(values[i]) +
                                        ", for " + std::to_string(expected[i]));
}

// Everything a run gives, in full.
std::string run(Sim& sim) {
  auto const r = sim.run({0, 20, 20, {}}, 1);
  std::ostringstream out;
  out.precision(17);
  for (const auto& column : r.observable_data)
    for (double const v : column)
      out << v << ' ';
  return out.str();
}

} // namespace

int main(int argc, char* argv[]) {
  if (argc < 3) {
    std::fprintf(stderr, "usage: %s <function_parameters_model.xml> <scratch.xml>\n", argv[0]);
    return 2;
  }
  try {
    std::string const leftover = "((third-(2*sixth))*big)";
    std::string const plain = read_file(argv[1]);
    // A run of the model with `term` for the term the rounding shows in.
    auto const run_with = [&](const std::string& term) {
      std::ofstream(argv[2]) << replaced(plain, leftover, term);
      Sim written_out(argv[2]);
      return run(written_out);
    };
    std::string const expected = run_with("0");
    std::vector<double> const bng2 = {100, 100, 200, 100, 5};

    Sim sim(argv[1]);

    check_functions(sim, bng2, "as loaded");
    check(run(sim) == expected, "as loaded, the energies should be 5, 5 and 1");

    // The parameter itself is still shown as the XML has it.
    check(sim.get_parameter("third") == 0.33333333, "get_parameter should give the loaded value");
    sim.initialize(1);
    check(sim.evaluate_expression("third*3 == 1") == 1, "evaluate_expression should read 1/3");
    sim.destroy_session();

    // An override of something else, and one that says what the XML says.
    sim.set_param("big", 1e9);
    check_functions(sim, bng2, "with big = 1e9");
    check(run(sim) == expected, "with big = 1e9, the energies should be 5, 5 and 1");
    sim.set_param("third", 0.33333333);
    check_functions(sim, bng2, "with third set to its loaded value");

    // One that moves a parameter they read, and then its removal.
    sim.set_params({{"third", 0.25}, {"big", -12}});
    double const con = 100 + ((0.25 - (2 * (1.0 / 6))) * -12);
    check_functions(sim, {con, con, 2 * con, 10, 1}, "with third = 0.25");
    check(run(sim) == run_with("((0.25-(2*(1/6)))*(-12))"),
          "with third = 0.25, the energies should follow it");
    sim.clear_param_overrides();
    check_functions(sim, bng2, "with the overrides cleared");
    check(run(sim) == expected, "with the overrides cleared, the energies should be 5, 5 and 1");
  } catch (const std::exception& e) {
    std::fprintf(stderr, "EXCEPTION: %s\n", e.what());
    return 2;
  }
  std::remove(argv[2]);

  if (g_failures > 0) {
    std::fprintf(stderr, "\n%d assertion(s) failed\n", g_failures);
    return 1;
  }
  std::fprintf(stderr, "OK: functions and energies read the full values of the parameters\n");
  return 0;
}
