// A `<Parameter value=>` that cannot be resolved is refused at load.
//
// The fixture's kt is `1e-6*distrib_uniform(0.5,1.5)`, a random draw the
// evaluator does not define.  The loader used to print "could not be
// resolved ... Using fallback value 0" and run with kt = 0.  An undefined
// symbol and a syntax error went the same way.  Each is now refused with a
// message naming the parameter, its value and the evaluator's reason.
//
// A dependency cycle among the values is refused too.  It used to be warned
// about ("a dependency cycle is likely") only when the resolution passes did
// not settle (`a = b+1; b = a+1`); one that settled (`a = b; b = a`, and
// `a = 2*a`) loaded every parameter on it as 0 with no word.  BNG2.pl 2.9.5
// refuses all of these in BNGL.
//
// Forward references and chains declared in reverse dependency order still
// load, and so do BNG2's NaN and Inf literals (nan_refusal_test covers their
// values).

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

bool contains(const std::string& s, const std::string& part) {
  return s.find(part) != std::string::npos;
}

const std::string kParams =
    R"xml(      <Parameter id="k0" type="Constant" value="1e-6" expr="1e-6"/>
      <Parameter id="kt" type="Constant" value="1e-6*distrib_uniform(0.5,1.5)"/>
)xml";

// The fixture with its parameter list replaced by `params`, written to
// `scratch`.
std::string with_params(const std::string& xml, const std::string& scratch,
                        const std::string& params) {
  std::string text = read_file(xml);
  auto const pos = text.find(kParams);
  if (pos == std::string::npos)
    throw std::runtime_error("fixture parameter list not found");
  text.replace(pos, kParams.size(), params);
  write_file(scratch, text);
  return scratch;
}

std::string param(const std::string& id, const std::string& value) {
  return R"(      <Parameter id=")" + id + R"(" type="Constant" value=")" + value + "\"/>\n";
}

// The message loading `path` throws, or "" if it loads.
std::string load_refusal(const std::string& path) {
  try {
    rulemonkey::RuleMonkeySimulator const sim(path);
  } catch (const std::runtime_error& e) {
    return e.what();
  }
  return "";
}

void expect(const std::string& what, const std::string& part, const std::string& label) {
  check(contains(what, part), label + ": want \"" + part + "\", got \"" + what + "\"");
}

// The fixture itself: kt is a distrib_* draw.  The reason is the
// evaluator's: "Undefined symbol" from a layer that does not know the draws,
// and from one that does (lanl/bngsim#2351), that only an event assignment
// may call one.  Both name the function.
void test_distrib_draw(const std::string& xml) {
  auto const what = load_refusal(xml);
  std::string const prefix = "parameter 'kt' (1e-6*distrib_uniform(0.5,1.5)) cannot be evaluated: ";
  expect(what, prefix, "a distrib_uniform value");
  auto const reason = what.size() > prefix.size() ? what.substr(prefix.size()) : std::string{};
  expect(reason, "'distrib_uniform'", "a distrib_uniform value, the reason");
}

// An undefined symbol and a syntax error, refused the same way.
void test_unresolvable(const std::string& xml, const std::string& scratch) {
  auto const undefined =
      load_refusal(with_params(xml, scratch, param("k0", "1e-6") + param("kt", "k0*kfoo")));
  expect(undefined, "parameter 'kt' (k0*kfoo) cannot be evaluated: ", "an undefined symbol");
  expect(undefined, "Undefined symbol: 'kfoo'", "an undefined symbol, the reason");

  auto const syntax =
      load_refusal(with_params(xml, scratch, param("k0", "1e-6") + param("kt", "k0*(2")));
  expect(syntax, "parameter 'kt' (k0*(2) cannot be evaluated: ", "a syntax error");
}

// Dependency cycles, refused with the cycle named from where it closes.
void test_cycles(const std::string& xml, const std::string& scratch) {
  // Settles at 0 under repeated passes, so this one used to load silently.
  expect(load_refusal(with_params(xml, scratch, param("k0", "kt") + param("kt", "k0"))),
         "parameter 'k0' (kt) depends on itself: k0 -> kt -> k0", "a two-parameter cycle");
  // Never settles: this one used to warn that a cycle was likely.
  expect(load_refusal(with_params(xml, scratch, param("k0", "kt+1") + param("kt", "k0+1"))),
         "parameter 'k0' (kt+1) depends on itself: k0 -> kt -> k0", "a cycle that does not settle");
  expect(load_refusal(with_params(xml, scratch, param("k0", "2*k0") + param("kt", "k0"))),
         "parameter 'k0' (2*k0) depends on itself: k0 -> k0", "a parameter that reads itself");
  // Reached through a parameter that is not on it.
  expect(load_refusal(with_params(xml, scratch,
                                  param("kt", "a") + param("a", "b") + param("b", "c") +
                                      param("c", "a") + param("k0", "1"))),
         "parameter 'a' (b) depends on itself: a -> b -> c -> a",
         "a cycle reached from outside it");
}

// What must still load: a chain declared in reverse dependency order, a
// diamond, and BNG2's non-finite literals.
void test_loads(const std::string& xml, const std::string& scratch) {
  auto const chain = with_params(xml, scratch,
                                 param("kt", "2*c") + param("c", "b+a") + param("b", "2*a") +
                                     param("a", "k0") + param("k0", "1e-6"));
  rulemonkey::RuleMonkeySimulator const sim(chain);
  check(sim.get_parameter("a") == 1e-6, "a = k0 = 1e-6");
  check(sim.get_parameter("b") == 2e-6, "b = 2*a = 2e-6");
  check(sim.get_parameter("c") == 2e-6 + 1e-6, "c = b+a = 3e-6");
  check(sim.get_parameter("kt") == 2 * (2e-6 + 1e-6), "kt = 2*c = 6e-6");

  // n is refused as NaN (nan_refusal_test), not as unresolved.
  auto const literals =
      with_params(xml, scratch, param("k0", "Inf") + param("kt", "1e-6") + param("n", "NaN"));
  expect(load_refusal(literals), "parameter 'n' (NaN) evaluates to NaN", "a NaN literal");
  auto const inf = with_params(xml, scratch, param("k0", "-Inf") + param("kt", "1e-6"));
  rulemonkey::RuleMonkeySimulator const sim_inf(inf);
  check(sim_inf.get_parameter("k0") == -std::numeric_limits<double>::infinity(),
        "value=\"-Inf\" loads as -inf");
}

} // namespace

int main(int argc, char** argv) {
  if (argc != 4) {
    std::fprintf(stdout,
                 "usage: %s <unresolved_param_model.xml> <scratch.xml> <stderr_capture_path>\n",
                 argv[0]);
    return 2;
  }
  std::string const xml = argv[1];
  std::string const scratch = argv[2];
  std::string const err_path = argv[3];

  // stderr goes to a file for the check that nothing is still only warned
  // about.  It is not restored: this test's own output goes to stdout.
  std::fprintf(stdout, "stderr is captured in %s\n", err_path.c_str());
  std::fflush(stdout);
  if (std::freopen(err_path.c_str(), "w", stderr) == nullptr) {
    std::fprintf(stdout, "FAIL: could not redirect stderr to %s\n", err_path.c_str());
    return 1;
  }

  try {
    test_distrib_draw(xml);
    test_unresolvable(xml, scratch);
    test_cycles(xml, scratch);
    test_loads(xml, scratch);
  } catch (const std::exception& e) {
    std::fflush(stderr);
    std::fprintf(stdout, "FAIL: exception: %s\n", e.what());
    return 1;
  }
  std::fflush(stderr);

  std::string const err = read_file(err_path);
  std::fprintf(stdout, "--- captured stderr ---\n%s--- end ---\n", err.c_str());
  check(!contains(err, "could not be resolved"), "no parameter is only warned about as unresolved");
  check(!contains(err, "did not converge"), "no cycle is only warned about");

  if (g_failures != 0) {
    std::fprintf(stdout, "param_resolution_test: %d failure(s)\n", g_failures);
    return 1;
  }
  std::fprintf(stdout, "param_resolution_test: OK\n");
  return 0;
}
