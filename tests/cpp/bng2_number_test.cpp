// A number such as `1D3` is refused by name wherever RuleMonkey reads an
// expression.
//
// BNG2.pl takes D, F and G for exponent markers and copies the number into the
// XML as it is written.  ExprTk multiplies there: with a parameter D3 = 2 in
// the model, a function `1D3*k` ran as 1*D3*k, without a word.  With no such
// parameter it did not compile.  A derived parameter's `expr=` was refused
// already (param_operators_test).

#include "rulemonkey/simulator.hpp"

#include <cstdio>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>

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

std::string replaced(std::string text, const std::string& from, const std::string& to) {
  auto const pos = text.find(from);
  if (pos == std::string::npos)
    throw std::runtime_error("fixture text not found: " + from);
  return text.replace(pos, from.size(), to);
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

// `xml` is refused at load, naming `where` and `number`.
void check_refused(const std::string& xml, const std::string& path, const std::string& where,
                   const std::string& number) {
  std::ofstream(path) << xml;
  std::string const what = refusal([&] { Sim const sim(path); });
  check(what.find(where) != std::string::npos &&
            what.find("the exponent of the number '" + number + "'") != std::string::npos,
        "the load should be refused for " + number + " in " + where + "; it says \"" + what + "\"");
}

} // namespace

int main(int argc, char* argv[]) {
  if (argc < 3) {
    std::fprintf(stderr, "usage: %s <bng2_number_model.xml> <scratch.xml>\n", argv[0]);
    return 2;
  }
  std::string const path = argv[2];
  try {
    std::string const plain = read_file(argv[1]);
    check_refused(replaced(plain, "1E3*a1D3", "1D3*a1D3"), path, "function 'f' (1D3*a1D3)", "1D3");
    check_refused(replaced(plain, "2E-1*a1D3", "2F-1*a1D3"), path, "energy pattern", "2F-1");
    check_refused(replaced(plain, R"(id="F" type="Constant" value="1")",
                           R"(id="F" type="Constant" value="1D3")"),
                  path, "parameter 'F' (1D3)", "1D3");

    // Written with an E it is that number, and a name that ends as such a
    // number does is that name.
    Sim sim(argv[1]);
    sim.initialize(1);
    check(sim.evaluate_expression("f") == 3000, "1E3*a1D3 should be 3000");
    check(sim.evaluate_expression("a1D3+1e3") == 1003, "a1D3+1e3 should be 1003");
    std::string const what = refusal([&] { sim.evaluate_expression("1D3+a1D3"); });
    check(what.find("'1D3'") != std::string::npos,
          "evaluate_expression should refuse 1D3; it says \"" + what + "\"");
  } catch (const std::exception& e) {
    std::fprintf(stderr, "EXCEPTION: %s\n", e.what());
    return 2;
  }
  std::remove(argv[2]);

  if (g_failures > 0) {
    std::fprintf(stderr, "\n%d assertion(s) failed\n", g_failures);
    return 1;
  }
  std::fprintf(stderr, "OK: a number whose exponent only BNG2 reads is refused by name\n");
  return 0;
}
