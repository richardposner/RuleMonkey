// NaN inputs are refused (issues #146, #147).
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
// F() now reads NaN for both methods, and the run is refused on it as a NaN
// rate.  The rest of the family:
//
//   - A parameter that evaluates to NaN is refused at load, and from
//     set_param, which then leaves the overrides as they were.  The two
//     parameter loops used to report one as "a dependency cycle is likely".
//     set_params takes several overrides as one change, so a valid point is
//     not refused on the way there (issue #159).
//   - BNG2.pl writes a NaN parameter it accepts as value="NaN" (and an
//     overflow as value="Inf"), which RuleMonkey loaded as 0.  NaN is now
//     refused as such, and Inf loads as infinity.
//   - A seed amount that is NaN or negative is refused; NaN went through a
//     cast to int that was undefined behaviour (a UBSan report under the
//     asan preset).  One past INT_MAX is refused.
//
// Sanitizer reports land in the stderr capture file, whose path is printed
// first.

#include "model.hpp"
#include "rulemonkey/simulator.hpp"

#include <cmath>
#include <cstdio>
#include <fstream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>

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

bool contains(const std::string& s, const std::string& part) {
  return s.find(part) != std::string::npos;
}

const std::string kParamK = R"(<Parameter id="k" type="Constant" value="1" expr="1"/>)";
const std::string kSeedA = R"xml(concentration="100" name="A()")xml";

// The fixture with `edit` applied, written to `path`.
template <typename Edit>
std::string variant(const std::string& xml, const std::string& path, Edit edit) {
  write_file(path, edit(read_file(xml)));
  return path;
}

// The fixture with k's declaration replaced by `params`.
std::string with_params(const std::string& xml, const std::string& path,
                        const std::string& params) {
  return variant(xml, path,
                 [&](const std::string& text) { return replace_once(text, kParamK, params); });
}

rulemonkey::Result short_run(rulemonkey::RuleMonkeySimulator& sim) {
  return sim.run({0.0, 0.2, 1}, /*seed=*/1);
}

// F() at t = 0 of a short run.
double f_at_start(rulemonkey::RuleMonkeySimulator& sim) {
  auto const r = short_run(sim);
  for (std::size_t i = 0; i < r.function_names.size(); ++i)
    if (r.function_names[i] == "F")
      return r.function_data[i][0];
  throw std::runtime_error("function F not in the result");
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

void expect(const std::string& what, const std::string& part, const std::string& label) {
  check(contains(what, part), label + ": want \"" + part + "\", got \"" + what + "\"");
}

const char* const kNanRate =
    "rate function 'F' evaluated to NaN at t=0; a rate must be a finite, non-negative number";

// The step table, with k moved by set_param.  c = sqrt(k) is a function, so
// k = -1 is a valid parameter; the NaN reaches the table at run time.
void test_step_table(const std::string& xml) {
  rulemonkey::RuleMonkeySimulator sim(xml);
  sim.set_param("k", 0.25); // c = 0.5
  check(f_at_start(sim) == 5.0, "step, c = 0.5: F = 5");
  sim.set_param("k", 6.25); // c = 2.5
  check(f_at_start(sim) == 7.0, "step, c = 2.5: F = 7");
  sim.set_param("k", -1.0); // c = NaN
  expect(refusal([&] { (void)short_run(sim); }), kNanRate, "step, c = NaN");
}

// The linear table, with c NaN from load: refused, and under ASan no read
// past the end of the table on the way.
void test_linear_table(const std::string& xml, const std::string& scratch) {
  auto const path = variant(xml, scratch, [](std::string text) {
    text = replace_once(text, R"(method="step")", R"(method="linear")");
    return replace_once(text, kParamK,
                        R"(<Parameter id="k" type="Constant" value="-1" expr="-1"/>)");
  });
  rulemonkey::RuleMonkeySimulator sim(path);
  expect(refusal([&] { (void)short_run(sim); }), kNanRate, "linear, c = NaN");
}

// #146's own shape: a parameter d = sqrt(k), made NaN by set_param.  The
// refusal leaves the overrides as they were.
void test_nan_parameter_from_set_param(const std::string& xml, const std::string& scratch) {
  auto const path = with_params(
      xml, scratch,
      kParamK + R"xml(<Parameter id="d" type="Constant" value="1" expr="sqrt(k)"/>)xml");
  rulemonkey::RuleMonkeySimulator sim(path);
  sim.set_param("k", 4.0);
  expect(refusal([&] { sim.set_param("k", -1.0); }), "parameter 'd' (sqrt(k)) evaluates to NaN",
         "set_param k = -1");
  check(sim.get_parameter("k") == 4.0, "a refused set_param leaves k at its override, 4");
  check(sim.get_parameter("d") == 2.0, "a refused set_param leaves d at sqrt(4) = 2");
  check(f_at_start(sim) == 7.0, "after a refused set_param the model runs at c = 2");

  expect(refusal([&] { sim.set_param("k", std::numeric_limits<double>::quiet_NaN()); }),
         "set_param: value for 'k' is NaN", "set_param k = NaN");
  check(sim.get_parameter("k") == 4.0, "a NaN set_param leaves k at 4");
}

// Two overrides that feed one derived parameter, d = sqrt(b - a) (issue
// #159).  a = 5, b = 10 is a valid point, d = sqrt(5), but set_param("a", 5)
// is refused while b is still 2.  set_params takes both as one change, and a
// refusal from it sets nothing.
void test_params_set_together(const std::string& xml, const std::string& scratch) {
  auto const path = with_params(
      xml, scratch,
      kParamK +
          R"xml(<Parameter id="a" type="Constant" value="1" expr="1"/><Parameter id="b" type="Constant" value="2" expr="2"/><Parameter id="d" type="Constant" value="1" expr="sqrt(b-a)"/>)xml");
  rulemonkey::RuleMonkeySimulator sim(path);
  expect(refusal([&] { sim.set_param("a", 5.0); }), "parameter 'd' (sqrt(b-a)) evaluates to NaN",
         "set_param a = 5 with b = 2");

  expect(refusal([&] {
           sim.set_params({{"a", 5.0}, {"b", 10.0}});
         }),
         "", "set_params a = 5, b = 10");
  check(sim.get_parameter("a") == 5.0 && sim.get_parameter("b") == 10.0,
        "set_params sets a = 5 and b = 10");
  check(sim.get_parameter("d") == std::sqrt(5.0), "set_params re-derives d = sqrt(5)");
  check(f_at_start(sim) == 6.0, "the model runs after set_params");

  // Refusals: a NaN result, an unknown name and a NaN value.  None sets
  // anything, including the parameters listed before the bad one.
  expect(refusal([&] {
           sim.set_params({{"b", 3.0}, {"a", 4.0}});
         }),
         "parameter 'd' (sqrt(b-a)) evaluates to NaN", "set_params a = 4, b = 3");
  expect(refusal([&] {
           sim.set_params({{"a", 6.0}, {"nope", 1.0}});
         }),
         "Unknown parameter 'nope' (set_params only accepts names declared in the loaded XML)",
         "set_params with an unknown name");
  expect(refusal([&] {
           sim.set_params({{"a", 6.0}, {"b", std::numeric_limits<double>::quiet_NaN()}});
         }),
         "set_params: value for 'b' is NaN", "set_params b = NaN");
  check(sim.get_parameter("a") == 5.0 && sim.get_parameter("b") == 10.0 &&
            sim.get_parameter("d") == std::sqrt(5.0),
        "a refused set_params leaves a = 5, b = 10 and d = sqrt(5)");

  // A name given twice takes its last value; an empty list changes nothing.
  sim.set_params({{"a", 7.0}, {"a", 1.0}});
  check(sim.get_parameter("a") == 1.0 && sim.get_parameter("d") == 3.0,
        "a name given twice takes its last value: a = 1, d = sqrt(9) = 3");
  sim.set_params({});
  check(sim.get_parameter("a") == 1.0 && sim.get_parameter("b") == 10.0,
        "an empty set_params changes nothing");

  sim.initialize(/*seed=*/1);
  expect(refusal([&] {
           sim.set_params({{"a", 2.0}});
         }),
         "Cannot set_params during active session", "set_params during a session");
  sim.destroy_session();
  check(sim.get_parameter("a") == 1.0, "a refused set_params during a session sets nothing");
}

// The same at load, from the model's own expression and from BNG2.pl's
// value="NaN" (what it writes for `h k^0.5` at k = -1).
void test_nan_parameter_at_load(const std::string& xml, const std::string& scratch) {
  auto const sqrt_path = with_params(
      xml, scratch,
      R"xml(<Parameter id="k" type="Constant" value="-1" expr="-1"/><Parameter id="e" type="Constant" value="sqrt(k)" expr="sqrt(k)"/>)xml");
  expect(refusal([&] { rulemonkey::RuleMonkeySimulator const sim(sqrt_path); }),
         "parameter 'e' (sqrt(k)) evaluates to NaN", "loaded with e = sqrt(-1)");

  auto const literal_path = with_params(
      xml, scratch,
      R"xml(<Parameter id="k" type="Constant" value="-1" expr="-1"/><Parameter id="h" type="Constant" value="NaN" expr="k^0.5"/>)xml");
  expect(refusal([&] { rulemonkey::RuleMonkeySimulator const sim(literal_path); }),
         "parameter 'h' (k^0.5) evaluates to NaN", "loaded with BNG2's value=\"NaN\"");

  auto const lower_path = with_params(
      xml, scratch, kParamK + R"xml(<Parameter id="lower" type="Constant" value="nan"/>)xml");
  expect(refusal([&] { rulemonkey::RuleMonkeySimulator const sim(lower_path); }),
         "parameter 'lower' (nan) evaluates to NaN", "loaded with value=\"nan\"");
}

// BNG2.pl's spelling of an infinite parameter (`big 10^400`), and a
// parameter named Inf, which is still that parameter.
void test_infinite_literals(const std::string& xml, const std::string& scratch) {
  auto const path = with_params(
      xml, scratch, kParamK + R"xml(<Parameter id="big" type="Constant" value="Inf" expr="10^400"/>
      <Parameter id="nbig" type="Constant" value="-Inf" expr="-10^400"/>
      <Parameter id="lower" type="Constant" value="inf"/>)xml");
  rulemonkey::RuleMonkeySimulator const sim(path);
  double const inf = std::numeric_limits<double>::infinity();
  check(sim.get_parameter("big") == inf, "value=\"Inf\" loads as +inf");
  check(sim.get_parameter("nbig") == -inf, "value=\"-Inf\" loads as -inf");
  check(sim.get_parameter("lower") == inf, "value=\"inf\" loads as +inf");

  auto const named =
      with_params(xml, scratch, kParamK + R"xml(<Parameter id="Inf" type="Constant" value="3"/>
      <Parameter id="r" type="Constant" value="Inf"/>)xml");
  rulemonkey::RuleMonkeySimulator const sim_named(named);
  check(sim_named.get_parameter("r") == 3.0, "value=\"Inf\" names a parameter called Inf, got " +
                                                 std::to_string(sim_named.get_parameter("r")));
}

// A seed amount that is no molecule count, plain (refused when the run
// seeds it) and Fixed (refused at load).
void test_seed_amounts(const std::string& xml, const std::string& scratch) {
  auto const seeded = [&](const std::string& amount, const std::string& fixed) {
    return variant(xml, scratch, [&](std::string text) {
      text = replace_once(text, kParamK,
                          R"(<Parameter id="k" type="Constant" value="-1" expr="-1"/>)");
      return replace_once(text, kSeedA,
                          R"xml(concentration=")xml" + amount + R"xml(" name="A()")xml" + fixed);
    });
  };
  auto const not_a_count = [](const std::string& shown) {
    return "seed species 'A()': amount " + shown +
           " is not a molecule count (it must be a finite, non-negative number)";
  };
  for (const auto& [amount, shown] : {std::pair<std::string, std::string>{"sqrt(k)", "NaN"},
                                      std::pair<std::string, std::string>{"10*k", "-10"}}) {
    auto const plain = seeded(amount, "");
    rulemonkey::RuleMonkeySimulator sim(plain);
    expect(refusal([&] { (void)short_run(sim); }), not_a_count(shown), "seed amount " + amount);

    auto const fixed = seeded(amount, R"( Fixed="1")");
    expect(refusal([&] { rulemonkey::RuleMonkeySimulator const s(fixed); }), not_a_count(shown),
           "Fixed seed amount " + amount);
  }

  // A Fixed species' amount that set_param makes negative: the next run is
  // refused, and runs again once the override is put right.
  auto const fixed_ok = variant(xml, scratch, [](const std::string& text) {
    return replace_once(text, kSeedA, R"xml(concentration="10*k" name="A()" Fixed="1")xml");
  });
  rulemonkey::RuleMonkeySimulator fixed_sim(fixed_ok);
  fixed_sim.set_param("k", -1.0);
  expect(refusal([&] { (void)short_run(fixed_sim); }), not_a_count("-10"),
         "a run with a Fixed seed amount of -10 from set_param");
  fixed_sim.set_param("k", 1.0);
  auto const after = refusal([&] { (void)short_run(fixed_sim); });
  check(after.empty(), "the run after k is put back to 1 is not refused; got \"" + after + "\"");
  check(fixed_sim.get_initial_amount("A()") == 10.0, "A() is back at 10");

  auto const big = variant(xml, scratch, [](const std::string& text) {
    return replace_once(text, R"(concentration="100")", R"(concentration="3e9")");
  });
  rulemonkey::RuleMonkeySimulator sim(big);
  expect(refusal([&] { (void)short_run(sim); }),
         "seed species 'A()': amount 3e+09 is more copies than can be seeded (2147483647 at most)",
         "a seed amount of 3e9");

  // The edge, on seed_copies itself: a run seeded at INT_MAX would make
  // 2^31 - 1 molecules, and one at 2^31 used to cast past int.
  check(rulemonkey::seed_copies(2147483647.0, "A()") == 2147483647, "INT_MAX copies are seeded");
  check(rulemonkey::seed_copies(2.9, "A()") == 2, "2.9 truncates to 2");
  expect(refusal([] { (void)rulemonkey::seed_copies(2147483648.0, "A()"); }),
         "amount 2.14748e+09 is more copies than can be seeded", "a seed amount of 2^31");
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
    test_params_set_together(xml, scratch);
    test_nan_parameter_at_load(xml, scratch);
    test_infinite_literals(xml, scratch);
    test_seed_amounts(xml, scratch);
  } catch (const std::exception& e) {
    std::fflush(stderr);
    std::fprintf(stdout, "FAIL: exception: %s\n", e.what());
    return 1;
  }
  std::fflush(stderr);

  std::string const err = read_file(err_path);
  std::fprintf(stdout, "--- captured stderr ---\n%s--- end ---\n", err.c_str());
  check(!contains(err, "did not converge"),
        "a NaN parameter is not reported as a parameter loop that did not converge");
  check(!contains(err, "could not be resolved"),
        "BNG2's NaN and Inf literals are not reported as unresolved");
  // UBSan's report prefix; the asan preset builds with -fsanitize=undefined.
  check(!contains(err, "runtime error:"), "no UBSan report");

  if (g_failures != 0) {
    std::fprintf(stdout, "nan_refusal_test: %d failure(s)\n", g_failures);
    return 1;
  }
  std::fprintf(stdout, "nan_refusal_test: OK\n");
  return 0;
}
