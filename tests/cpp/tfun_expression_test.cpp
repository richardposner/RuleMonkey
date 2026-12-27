// A table function whose expression does not compile is refused (issue #263).
//
// Up to 3.15.0 such a function ran as the bare table value, without the rest
// of its expression and without an error.  Two tfun() calls in one expression
// did that, since the loader replaced the first __TFUN_VAL__ alone, and so did
// an operator only BNG2 has.  Two calls are refused outright: BNG2 writes the
// first one's table alone, so the XML does not say what the second reads.
//
// The values are those of BNG2.pl 2.9.7's ODE run.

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

// `text` with its one `from` replaced; throws where there is none.
std::string replaced(std::string text, const std::string& from, const std::string& to) {
  size_t const pos = text.find(from);
  if (pos == std::string::npos)
    throw std::runtime_error("fixture text not found: " + from);
  return text.replace(pos, from.size(), to);
}

std::map<std::string, double> function_values(const std::string& path) {
  Sim sim(path);
  sim.initialize(1);
  auto const names = sim.function_names();
  auto const values = sim.get_function_values();
  std::map<std::string, double> out;
  for (size_t i = 0; i < names.size(); ++i)
    out[names[i]] = values[i];
  return out;
}

void check_values(const std::string& path, const std::map<std::string, double>& want) {
  auto const got = function_values(path);
  for (const auto& [name, value] : want) {
    auto const it = got.find(name);
    check(it != got.end(), "function " + name + " is not reported");
    if (it != got.end())
      check(std::fabs(it->second - value) <= 1e-9 * value,
            name + " is " + std::to_string(it->second) + ", want " + std::to_string(value));
  }
}

const char* const kScaled = "<Expression> (k*__TFUN_VAL__)+1 </Expression>";

struct Case {
  const char* expression; // of `scaled`, in place of its own
  const char* error;      // a part of the message
};

void test_refused(const std::string& written, const std::string& path) {
  const char* const two = "function 'scaled' has 2 tfun() calls in one expression";
  std::vector<Case> const cases{
      // As BNG2 2.9.7 writes two tables, and one table twice.
      {"100*(__TFUN_VAL__+__TFUN_VAL__)", two},
      // As 2.9.3 spells it, and the two spellings together.
      {"100*(__TFUN__VAL__+__TFUN__VAL__)", two},
      {"100*(__TFUN__VAL__+__TFUN_VAL__)", two},
      {"__TFUN_VAL__*__TFUN_VAL__*__TFUN_VAL__", "has 3 tfun() calls"},
      // What only BNG2 reads.
      {"100*(__TFUN_VAL__**1)", "compilation failed"},
      {"(100*__TFUN_VAL__)*(!(k-2))", "compilation failed"},
      {"100*if((k~=3),__TFUN_VAL__,0)", "compilation failed"},
      // A name the model does not have.
      {"nosuch*__TFUN_VAL__", "nosuch"},
  };
  for (const auto& c : cases) {
    std::ofstream(path) << replaced(written, kScaled,
                                    std::string("<Expression> ") + c.expression + " </Expression>");
    std::string what = "no error";
    try {
      function_values(path);
    } catch (const std::exception& e) {
      what = e.what();
    }
    check(what.find(c.error) != std::string::npos, std::string(c.expression) +
                                                       " should be refused with \"" + c.error +
                                                       "\"; got \"" + what + "\"");
  }
}

// What has to go on working: 2.9.3's spelling, and no expression at all, which
// is the table alone.
void test_accepted(const std::string& written, const std::string& path) {
  std::ofstream(path) << replaced(written, kScaled,
                                  "<Expression> (k*__TFUN__VAL__)+1 </Expression>");
  check_values(path, {{"one", 5}, {"scaled", 11}, {"pair", 510}});
  std::ofstream(path) << replaced(written, kScaled, "");
  check_values(path, {{"one", 5}, {"scaled", 5}, {"pair", 510}});
}

} // namespace

int main(int argc, char* argv[]) {
  if (argc < 3) {
    std::fprintf(stderr, "usage: %s <tfun_expression_model.xml> <scratch.xml>\n", argv[0]);
    return 2;
  }
  try {
    std::string const written = read_file(argv[1]);
    check_values(argv[1], {{"one", 5}, {"scaled", 11}, {"g", 5}, {"h", 0.1}, {"pair", 510}});
    test_refused(written, argv[2]);
    test_accepted(written, argv[2]);
  } catch (const std::exception& e) {
    std::fprintf(stderr, "EXCEPTION: %s\n", e.what());
    return 2;
  }
  std::remove(argv[2]);

  if (g_failures > 0) {
    std::fprintf(stderr, "\n%d assertion(s) failed\n", g_failures);
    return 1;
  }
  std::fprintf(stderr, "OK: a table function's expression is computed whole or refused\n");
  return 0;
}
