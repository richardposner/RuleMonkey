// A table function at a NaN index, and a NaN parameter, end to end
// (issue #146).
//
// The fixture is #146's table on a function counter: A -> 0 at F(), where
// F() is the step table x = 0,1,2 -> y = 5,6,7 indexed by c() = sqrt(k).  At
// k = -1, c is NaN, and the table has no value there:
//
//   - The step method used to run at the table's last value, 7, the same
//     as at c = 2.5.
//   - The linear method read one past the end of the table (ASan
//     container-overflow in TableFunction::evaluate).
//
// F() now reads NaN for both methods, and the rate law carries it as a NaN
// rate.  What the run does with a NaN rate is issue #147's question; this
// test pins only that the table no longer supplies a value.
//
// #146 indexed the table by a parameter, d = sqrt(k).  The two parameter
// loops in simulator.cpp tested convergence with `!=`, and NaN never equals
// itself, so a NaN parameter ran both to their cap and was reported as "a
// dependency cycle is likely".  It is now reported as what it is, once per
// parameter: "parameter 'd' (sqrt(k)) evaluates to NaN".  It is not refused;
// BNG2.pl refuses `sqrt(k)` at k = -1 but accepts `k^0.5` there.
//
// Where BNG2.pl accepts one, it writes the parameter as value="NaN" (and an
// overflow as value="Inf"), which RuleMonkey loaded as 0.  Those literals
// now load as the numbers they spell.  A NaN seed amount seeds no copies:
// the cast to int was undefined behaviour (a UBSan report under the asan
// preset), and an amount past INT_MAX is refused.
//
// Sanitizer reports land in the stderr capture file, whose path is printed
// first.

#include "rulemonkey/simulator.hpp"

#include <cmath>
#include <cstdio>
#include <fstream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

int g_failures = 0;

void check(bool ok, const std::string& msg) {
  if (!ok) {
    std::fprintf(stdout, "FAIL: %s\n", msg.c_str());
    ++g_failures;
  }
}

std::string read_file(const std::string& path) {
  std::ifstream const f(path);
  if (!f)
    throw std::runtime_error("cannot read " + path);
  std::stringstream ss;
  ss << f.rdbuf();
  return ss.str();
}

void write_file(const std::string& path, const std::string& text) {
  std::ofstream f(path);
  if (!f)
    throw std::runtime_error("cannot write " + path);
  f << text;
}

// `text` with `from` replaced once; throws if `from` is absent, so a
// fixture edit cannot leave a variant silently identical to the original.
std::string replace_once(const std::string& text, const std::string& from, const std::string& to) {
  auto const pos = text.find(from);
  if (pos == std::string::npos)
    throw std::runtime_error("fixture text not found: " + from);
  return text.substr(0, pos) + to + text.substr(pos + from.size());
}

const std::string kParamK = R"(<Parameter id="k" type="Constant" value="1" expr="1"/>)";

// The fixture with `edit` applied, written to `path`.
template <typename Edit>
std::string variant(const std::string& xml, const std::string& path, Edit edit) {
  write_file(path, edit(read_file(xml)));
  return path;
}

// F() at t = 0 of a short run, as the result reports it.
double f_at_start(rulemonkey::RuleMonkeySimulator& sim) {
  auto const r = sim.run({0.0, 0.2, 1}, /*seed=*/1);
  for (std::size_t i = 0; i < r.function_names.size(); ++i)
    if (r.function_names[i] == "F")
      return r.function_data[i][0];
  throw std::runtime_error("function F not in the result");
}

bool contains(const std::string& s, const std::string& part) {
  return s.find(part) != std::string::npos;
}

// The step table, with k moved by set_param.
void test_step_table(const std::string& xml) {
  rulemonkey::RuleMonkeySimulator sim(xml);

  sim.set_param("k", 0.25); // c = 0.5
  check(f_at_start(sim) == 5.0, "step, c = 0.5: F = 5");
  sim.set_param("k", 6.25); // c = 2.5
  check(f_at_start(sim) == 7.0, "step, c = 2.5: F = 7");

  sim.set_param("k", -1.0); // c = NaN
  double const f = f_at_start(sim);
  check(std::isnan(f),
        "step, c = NaN: F is NaN, got " + std::to_string(f) + " (7 is the table's last value)");
}

// The linear table, with c NaN from load.
void test_linear_table(const std::string& xml, const std::string& scratch) {
  auto const path = variant(xml, scratch, [](std::string text) {
    text = replace_once(text, R"(method="step")", R"(method="linear")");
    return replace_once(text, kParamK,
                        R"(<Parameter id="k" type="Constant" value="-1" expr="-1"/>)");
  });
  rulemonkey::RuleMonkeySimulator sim(path);
  double const f = f_at_start(sim);
  check(std::isnan(f), "linear, c = NaN: F is NaN, got " + std::to_string(f));
}

// How many times `part` appears in `s`.
std::size_t count_of(const std::string& s, const std::string& part) {
  std::size_t n = 0;
  for (auto pos = s.find(part); pos != std::string::npos; pos = s.find(part, pos + part.size()))
    ++n;
  return n;
}

// #146's own shape: a parameter d = sqrt(k), made NaN by set_param.  The
// cascade runs on every set_param and run(), and reports d once.
void test_nan_parameter_from_set_param(const std::string& xml, const std::string& scratch) {
  auto const path = variant(xml, scratch, [](const std::string& text) {
    return replace_once(
        text, kParamK,
        kParamK + R"xml(<Parameter id="d" type="Constant" value="1" expr="sqrt(k)"/>)xml");
  });
  rulemonkey::RuleMonkeySimulator sim(path);
  sim.set_param("k", -1.0);
  check(std::isnan(sim.get_parameter("d")), "set_param k = -1: d = sqrt(k) is NaN");
  (void)f_at_start(sim);
  (void)f_at_start(sim);
}

// The same at load: e's `value` is sqrt(k), at k = -1.  Load reports e, and
// the cascade the runs go through does not report it again.
void test_nan_parameter_at_load(const std::string& xml, const std::string& scratch) {
  auto const path = variant(xml, scratch, [](const std::string& text) {
    return replace_once(
        text, kParamK,
        R"xml(<Parameter id="k" type="Constant" value="-1" expr="-1"/><Parameter id="e" type="Constant" value="sqrt(k)" expr="sqrt(k)"/>)xml");
  });
  rulemonkey::RuleMonkeySimulator sim(path);
  check(std::isnan(sim.get_parameter("e")), "loaded with k = -1: e = sqrt(k) is NaN");
  (void)f_at_start(sim);
  (void)f_at_start(sim);
}

// BNG2.pl's own spelling of a NaN or infinite parameter, from
// `h k^0.5` and `big 10^400` at k = -1.  A parameter named Inf is still
// that parameter.
void test_nonfinite_literals(const std::string& xml, const std::string& scratch) {
  auto const path = variant(xml, scratch, [](const std::string& text) {
    return replace_once(text, kParamK,
                        R"xml(<Parameter id="k" type="Constant" value="-1" expr="-1"/>
      <Parameter id="h" type="Constant" value="NaN" expr="k^0.5"/>
      <Parameter id="big" type="Constant" value="Inf" expr="10^400"/>
      <Parameter id="nbig" type="Constant" value="-Inf" expr="-10^400"/>
      <Parameter id="lower" type="Constant" value="nan"/>)xml");
  });
  rulemonkey::RuleMonkeySimulator sim(path);
  check(std::isnan(sim.get_parameter("h")), "value=\"NaN\" loads as NaN");
  check(sim.get_parameter("big") == std::numeric_limits<double>::infinity(),
        "value=\"Inf\" loads as +inf, got " + std::to_string(sim.get_parameter("big")));
  check(sim.get_parameter("nbig") == -std::numeric_limits<double>::infinity(),
        "value=\"-Inf\" loads as -inf, got " + std::to_string(sim.get_parameter("nbig")));
  check(std::isnan(sim.get_parameter("lower")), "value=\"nan\" loads as NaN");
  // A set_param cascade keeps them.
  sim.set_param("k", -4.0);
  check(std::isnan(sim.get_parameter("h")), "after set_param, h = k^0.5 is still NaN");
  check(std::isnan(sim.get_parameter("lower")), "after set_param, lower is still NaN");

  auto const named = variant(xml, scratch, [](const std::string& text) {
    return replace_once(text, kParamK,
                        kParamK + R"xml(<Parameter id="Inf" type="Constant" value="3"/>
      <Parameter id="r" type="Constant" value="Inf"/>)xml");
  });
  rulemonkey::RuleMonkeySimulator const sim_named(named);
  check(sim_named.get_parameter("r") == 3.0, "value=\"Inf\" names a parameter called Inf, got " +
                                                 std::to_string(sim_named.get_parameter("r")));
}

// A at t = 0 of a short run.
double a_at_start(rulemonkey::RuleMonkeySimulator& sim) {
  auto const r = sim.run({0.0, 0.2, 1}, /*seed=*/1);
  for (std::size_t i = 0; i < r.observable_names.size(); ++i)
    if (r.observable_names[i] == "A")
      return r.observable_data[i][0];
  throw std::runtime_error("observable A not in the result");
}

// A seed amount from a NaN parameter seeds no copies, for a plain seed (cast
// at each run) and a Fixed one (cast at load, and again after set_param).
void test_nan_seed_amount(const std::string& xml, const std::string& scratch) {
  auto const seeded = [&](const std::string& fixed) {
    return variant(xml, scratch, [&](std::string text) {
      text = replace_once(
          text, kParamK,
          R"xml(<Parameter id="k" type="Constant" value="-1" expr="-1"/><Parameter id="n" type="Constant" value="NaN" expr="k^0.5"/>)xml");
      return replace_once(text, R"xml(concentration="100" name="A()")xml",
                          R"xml(concentration="n" name="A()")xml" + fixed);
    });
  };
  {
    rulemonkey::RuleMonkeySimulator sim(seeded(""));
    check(a_at_start(sim) == 0.0, "a NaN seed amount seeds no A");
  }
  {
    rulemonkey::RuleMonkeySimulator sim(seeded(R"( Fixed="1")"));
    check(a_at_start(sim) == 0.0, "a NaN Fixed seed amount holds A at 0");
    sim.set_param("k", -4.0);
    check(a_at_start(sim) == 0.0, "after set_param, a NaN Fixed seed amount holds A at 0");
  }
}

// An amount past INT_MAX is refused, not wrapped or saturated.
void test_oversized_seed_amount(const std::string& xml, const std::string& scratch) {
  auto const path = variant(xml, scratch, [](const std::string& text) {
    return replace_once(text, R"(concentration="100")", R"(concentration="3e9")");
  });
  rulemonkey::RuleMonkeySimulator sim(path);
  bool refused = false;
  try {
    (void)sim.run({0.0, 0.2, 1}, /*seed=*/1);
  } catch (const std::runtime_error& e) {
    refused = contains(e.what(), "more copies than can be seeded");
  }
  check(refused, "a seed amount of 3e9 is refused");
}

// A parameter set to NaN directly is reported as overridden.
void test_nan_override(const std::string& xml) {
  rulemonkey::RuleMonkeySimulator sim(xml);
  sim.set_param("k", std::numeric_limits<double>::quiet_NaN());
  check(std::isnan(sim.get_parameter("k")), "set_param k = NaN: k is NaN");
  (void)f_at_start(sim);
}

} // namespace

int main(int argc, char** argv) {
  if (argc != 4) {
    std::fprintf(stdout,
                 "usage: %s <tfun_nan_index_model.xml> <scratch.xml> <stderr_capture_path>\n",
                 argv[0]);
    return 2;
  }
  std::string const xml = argv[1];
  std::string const scratch = argv[2];
  std::string const err_path = argv[3];

  // stderr goes to a file for the checks on what the engine prints.  It is
  // not restored: this test's own output goes to stdout.
  std::fprintf(stdout, "stderr is captured in %s\n", err_path.c_str());
  std::fflush(stdout);
  if (std::freopen(err_path.c_str(), "w", stderr) == nullptr) {
    std::fprintf(stdout, "FAIL: could not redirect stderr to %s\n", err_path.c_str());
    return 1;
  }

  try {
    test_step_table(xml);
    test_linear_table(xml, scratch);
    test_nan_parameter_from_set_param(xml, scratch);
    test_nan_parameter_at_load(xml, scratch);
    test_nan_override(xml);
    test_nonfinite_literals(xml, scratch);
    test_nan_seed_amount(xml, scratch);
    test_oversized_seed_amount(xml, scratch);
  } catch (const std::exception& e) {
    std::fflush(stderr);
    std::fprintf(stdout, "FAIL: exception: %s\n", e.what());
    return 1;
  }
  std::fflush(stderr);

  std::string const err = read_file(err_path);
  std::fprintf(stdout, "--- captured stderr ---\n%s--- end ---\n", err.c_str());
  // The NaN rate's clamp warning shows the capture is live.
  check(contains(err, "rate function 'F' evaluated to nan"),
        "the captured stderr holds the NaN-rate clamp warning for F");
  check(!contains(err, "parameter override cascade did not converge"),
        "a NaN parameter is not reported as a set_param cascade that did not converge");
  check(!contains(err, "parameter resolution did not converge"),
        "a NaN parameter is not reported as load-time resolution that did not converge");
  auto const once = [&](const std::string& line) {
    std::size_t const n = count_of(err, line);
    check(n == 1, "\"" + line + "\" is printed once, got " + std::to_string(n));
  };
  once("Warning: parameter 'd' (sqrt(k)) evaluates to NaN.");
  once("Warning: parameter 'e' (sqrt(k)) evaluates to NaN.");
  once("Warning: parameter 'k' (overridden) evaluates to NaN.");
  // `lower` has no expr, so its warning quotes its value.
  once("Warning: parameter 'h' (k^0.5) evaluates to NaN.");
  once("Warning: parameter 'lower' (nan) evaluates to NaN.");
  // Once for each of test_nan_seed_amount's two simulators.
  std::size_t const n_seed = count_of(err, "Warning: parameter 'n' (k^0.5) evaluates to NaN.");
  check(n_seed == 2,
        "the NaN seed parameter is reported once per simulator, got " + std::to_string(n_seed));
  check(!contains(err, "could not be resolved"),
        "BNG2's NaN and Inf literals are not reported as unresolved");
  // UBSan's report prefix; the asan preset builds with
  // -fsanitize=undefined, which reports a NaN cast to int.
  check(!contains(err, "runtime error:"), "no UBSan report");

  if (g_failures != 0) {
    std::fprintf(stdout, "tfun_nan_index_test: %d failure(s)\n", g_failures);
    return 1;
  }
  std::fprintf(stdout, "tfun_nan_index_test: OK\n");
  return 0;
}
