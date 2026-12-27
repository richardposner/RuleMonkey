// A negative number raised to a power, in XML from BNG2.pl 2.9.3 (issue #261).
//
// 2.9.3 writes (-2)^k without the brackets, as `-2^k`, and RuleMonkey's
// evaluator reads that as -(2^k).  A function's body and an energy pattern's
// energy are read from such a text, so both were wrong from the start of the
// run, without a word: `20+(-2)^k` was 16 at k = 2, for 24.
//
// The values of the functions are BNG2.pl 2.9.6's.  The local function and the
// energy show in the run alone, which has to be the run of the same model with
// the brackets put back.

#include "rulemonkey/simulator.hpp"

#include <cmath>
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

// `text` with every `from` in it replaced; throws where there is none.
std::string replaced(std::string text, const std::string& from, const std::string& to) {
  size_t pos = text.find(from);
  if (pos == std::string::npos)
    throw std::runtime_error("fixture text not found: " + from);
  for (; pos != std::string::npos; pos = text.find(from, pos + to.size()))
    text.replace(pos, from.size(), to);
  return text;
}

struct Run {
  std::vector<std::vector<double>> observables;
  std::vector<std::vector<double>> functions;
  int64_t events;

  bool operator==(const Run& other) const {
    return observables == other.observables && functions == other.functions &&
           events == other.events;
  }
};

// The run of the model `text` at `k`, by way of a file at `path`.
Run run_of(const std::string& text, const std::string& path, double k) {
  std::ofstream(path) << text;
  Sim sim(path);
  if (k != sim.get_parameter("k"))
    sim.set_param("k", k);
  auto const r = sim.run({0.0, 4.0, 8}, 11);
  return {r.observable_data, r.function_data, r.event_count};
}

void test_function_values(const std::string& xml) {
  struct Case {
    double k, f, g;
  };
  for (const Case& c : std::vector<Case>{{2, 24, -3.25}, {3, 12, 7.625}, {4, 36, -15.8125}}) {
    Sim sim(xml);
    if (c.k != sim.get_parameter("k"))
      sim.set_param("k", c.k);
    sim.initialize(1);
    auto const names = sim.function_names();
    auto const values = sim.get_function_values();
    int seen = 0;
    for (size_t i = 0; i < names.size(); ++i) {
      if (names[i] != "f" && names[i] != "g")
        continue;
      ++seen;
      double const want = names[i] == "f" ? c.f : c.g;
      check(values[i] == want, names[i] + " at k = " + std::to_string(c.k) + " is " +
                                   std::to_string(values[i]) + ", want " + std::to_string(want));
    }
    check(seen == 2, "the functions f and g are not both reported");
  }
}

void test_runs(const std::string& written, const std::string& path) {
  struct Site {
    const char* what;
    const char* text;    // as 2.9.3 writes it
    const char* bracket; // as 2.9.6 does
    const char* misread;
  };
  std::vector<Site> const sites{
      {"the global function", "<Expression> 20+(-2^k) ", "<Expression> 20+((-2)^k) ",
       "<Expression> 20+(-(2^k)) "},
      {"the local function", "(17+((-2^k)*C1(x)))", "(17+(((-2)^k)*C1(x)))",
       "(17+((-(2^k))*C1(x)))"},
      {"the energy", "expression=\"4+(-1.5^k)\"", "expression=\"4+((-1.5)^k)\"",
       "expression=\"4+(-(1.5^k))\""},
  };
  for (double const k : {2.0, 4.0}) {
    std::string const at = " at k = " + std::to_string(static_cast<int>(k));
    Run const got = run_of(written, path, k);
    std::string bracketed = written;
    for (const auto& site : sites) {
      bracketed = replaced(bracketed, site.text, site.bracket);
      // The run does show how this one text is read.
      check(!(run_of(replaced(written, site.text, site.misread), path, k) == got),
            std::string("the run is the same with ") + site.what + " misread" + at);
    }
    check(run_of(bracketed, path, k) == got, "the run differs from the one with brackets" + at);
  }
}

// A number that BNG2 and the evaluator read differently is refused beside a
// negative base, naming the function.
void test_refused(const std::string& written, const std::string& path) {
  std::ofstream(path) << replaced(written, "<Expression> 20+(-2^k) ", "<Expression> 1D3+(-2^k) ");
  std::string what;
  try {
    Sim const sim(path);
  } catch (const std::runtime_error& e) {
    what = e.what();
  }
  check(what.find("function 'f' (1D3+(-2^k)) cannot be evaluated") != std::string::npos,
        "1D3 beside a negative base should be refused; it says \"" + what + "\"");
}

} // namespace

int main(int argc, char* argv[]) {
  if (argc < 3) {
    std::fprintf(stderr, "usage: %s <negative_base_model.xml> <scratch.xml>\n", argv[0]);
    return 2;
  }
  try {
    std::string const written = read_file(argv[1]);
    test_function_values(argv[1]);
    test_runs(written, argv[2]);
    test_refused(written, argv[2]);
  } catch (const std::exception& e) {
    std::fprintf(stderr, "EXCEPTION: %s\n", e.what());
    return 2;
  }
  std::remove(argv[2]);

  if (g_failures > 0) {
    std::fprintf(stderr, "\n%d assertion(s) failed\n", g_failures);
    return 1;
  }
  std::fprintf(stderr,
               "OK: a negative number raised to a power is read as BNG2.pl 2.9.3 means it\n");
  return 0;
}
