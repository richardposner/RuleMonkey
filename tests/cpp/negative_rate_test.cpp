// A rate law that evaluates negative, NaN or infinite is refused (issue
// #147).  RuleMonkey used to clamp such a rate to 0, print one warning, and
// run on, so a malformed model ran to completion and looked valid.
// BioNetGen 2.9.5's stochastic simulators refuse a negative rate: run_network's
// SSA ("Negative rate detected in rxn_rate()") and NFsim 2.0.1 ("You cannot
// have a negative propensity").  At a NaN rate run_network's SSA never
// returns.
//
// The fixture (`negative_rate_model.bngl/.xml`) decays A from 10 at k_decay,
// beside a production rule at `prod_rate() = Obs_A - setpoint` (setpoint 5).
// Once A falls below 5, prod_rate is negative.  Pins:
//
//   - run() and run_ensemble() throw, naming the rule and prod_rate.
//   - A session that refuses mid-run ends: has_session() is false.
//   - A negative, NaN or infinite rate constant is refused at the start.
//   - A local rate law (isingspin_localfcn's rateFlipUp, made negative)
//     is refused, naming the rule's rate-law function, and so is a
//     FunctionProduct rule's second factor (nf_function_product's rateB).
//   - A local rate law's propensity, a running sum of per-molecule terms
//     that rounds a little below zero when every term is 0, is not refused:
//     isingspin_localfcn reaches -2e-16 by t = 20 at seeds 1 and 2.
//   - Nothing prints a clamp warning any more.

#include "rulemonkey/simulator.hpp"

#include <cstdio>
#include <fstream>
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

bool contains(const std::string& s, const std::string& part) {
  return s.find(part) != std::string::npos;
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

rulemonkey::TimeSpec span(double t_end) {
  rulemonkey::TimeSpec ts;
  ts.t_start = 0.0;
  ts.t_end = t_end;
  ts.n_points = 10;
  return ts;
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

const char* const kValid = "a rate must be a finite, non-negative number";

void test_function_rate(const std::string& xml) {
  {
    rulemonkey::RuleMonkeySimulator sim(xml);
    auto const what = refusal([&] { (void)sim.run(span(20.0), 1); });
    check(contains(what, "rule 'RR2' (_R2): rate function 'prod_rate' evaluated to -") &&
              contains(what, kValid),
          "run: a negative prod_rate is refused, naming it; got \"" + what + "\"");
  }
  {
    rulemonkey::RuleMonkeySimulator sim(xml);
    rulemonkey::EnsembleSpec es;
    es.n_reps = 6;
    es.n_threads = 3;
    auto const what = refusal([&] { (void)sim.run_ensemble(span(20.0), es, 1); });
    check(contains(what, "prod_rate") && contains(what, kValid),
          "run_ensemble: a negative prod_rate is refused; got \"" + what + "\"");
  }
  {
    rulemonkey::RuleMonkeySimulator sim(xml);
    sim.initialize(1);
    auto const what = refusal([&] { (void)sim.simulate(0.0, 20.0, 10); });
    check(contains(what, "prod_rate"), "session: a negative prod_rate is refused");
    check(!sim.has_session(), "session: a refused session ends");
    // The simulator itself goes on: a fresh session runs up to the refusal.
    sim.initialize(1);
    check(sim.has_session(), "session: a new one starts after a refusal");
  }
}

// `value` as the decay rule's constant, by way of k_decay: refused with
// `expected`, at load or at the start of the run.
void test_rate_constant(const std::string& xml, const std::string& scratch,
                        const std::string& value, const std::string& expected) {
  write_file(scratch,
             replace_once(read_file(xml),
                          R"(<Parameter id="k_decay" type="Constant" value="1" expr="1.0"/>)",
                          R"(<Parameter id="k_decay" type="Constant" value=")" + value + R"("/>)"));
  auto const what = refusal([&] {
    rulemonkey::RuleMonkeySimulator sim(scratch);
    (void)sim.run(span(1.0), 1);
  });
  check(contains(what, expected),
        "a rate constant of " + value + " is refused; got \"" + what + "\"");
}

void test_local_rate(const std::string& ising, const std::string& scratch) {
  // Every term of the running sum is checked where it is evaluated.
  write_file(scratch, replace_once(read_file(ising), "<Expression> exp((-((Eact0_flip+(phi*(Gf_up+",
                                   "<Expression> -exp((-((Eact0_flip+(phi*(Gf_up+"));
  {
    rulemonkey::RuleMonkeySimulator sim(scratch);
    auto const what = refusal([&] { (void)sim.run(span(1.0), 1); });
    // BNG2 writes the rule's rate law as `_rateLaw1(x) = rateFlipUp(x)`.
    check(contains(what, "rule 'RR1' (_R1): rate function '_rateLaw1' evaluated to -") &&
              contains(what, kValid),
          "a negative local rate is refused, naming it; got \"" + what + "\"");
  }
  // A running sum of non-negative terms that rounds below zero is 0.
  for (int seed = 1; seed <= 2; ++seed) {
    rulemonkey::RuleMonkeySimulator sim(ising);
    auto const what = refusal([&] { (void)sim.run(span(20.0), seed); });
    check(what.empty(), "isingspin_localfcn seed " + std::to_string(seed) +
                            ": rounding in a local-rate sum is not refused; got \"" + what + "\"");
  }
}

// A FunctionProduct rule's propensity is a running sum over both
// reactants' factors; the second factor is checked where it is evaluated
// too.
void test_function_product(const std::string& fp, const std::string& scratch) {
  write_file(scratch,
             replace_once(read_file(fp),
                          "<Expression> ((1+B_m1(y))+(2*B_m2(y)))+(3*B_m3(y)) </Expression>",
                          "<Expression> -(((1+B_m1(y))+(2*B_m2(y)))+(3*B_m3(y))) </Expression>"));
  rulemonkey::RuleMonkeySimulator sim(scratch);
  auto const what = refusal([&] { (void)sim.run(span(1.0), 1); });
  // BNG2 writes the second factor as `_localFuncR1(y) = rateB(y)`.
  check(contains(what, "rule 'RR1' (_R1): rate function '_localFuncR1' evaluated to -") &&
            contains(what, kValid),
        "a negative FunctionProduct second factor is refused, naming it; got \"" + what + "\"");
}

} // namespace

int main(int argc, char* argv[]) {
  if (argc != 6) {
    std::fprintf(stdout, "usage: negative_rate_test <negative_rate_model.xml> "
                         "<isingspin_localfcn.xml> <nf_function_product.xml> <scratch.xml> "
                         "<stderr_capture_path>\n");
    return 2;
  }
  std::string const xml = argv[1];
  std::string const ising = argv[2];
  std::string const fp = argv[3];
  std::string const scratch = argv[4];
  std::string const err_path = argv[5];

  // stderr goes to a file, to check that nothing warns.  It is not
  // restored: this test's own output goes to stdout.
  std::fprintf(stdout, "stderr is captured in %s\n", err_path.c_str());
  std::fflush(stdout);
  if (std::freopen(err_path.c_str(), "w", stderr) == nullptr) {
    std::fprintf(stdout, "FAIL: could not redirect stderr to %s\n", err_path.c_str());
    return 1;
  }

  try {
    test_function_rate(xml);
    test_rate_constant(xml, scratch, "-1",
                       "rule 'RR1' (_R1): rate evaluated to -1 at t=0; " + std::string(kValid));
    test_rate_constant(xml, scratch, "Inf",
                       "rule 'RR1' (_R1): rate evaluated to inf at t=0; " + std::string(kValid));
    // A NaN parameter does not get as far as the run.
    test_rate_constant(xml, scratch, "NaN", "parameter 'k_decay' (NaN) evaluates to NaN");
    test_local_rate(ising, scratch);
    test_function_product(fp, scratch);
  } catch (const std::exception& e) {
    std::fflush(stderr);
    std::fprintf(stdout, "FAIL: exception: %s\n", e.what());
    return 1;
  }
  std::fflush(stderr);

  std::string const err = read_file(err_path);
  std::fprintf(stdout, "--- captured stderr ---\n%s--- end ---\n", err.c_str());
  check(!contains(err, "clamped to 0"), "nothing is clamped to 0 any more");

  if (g_failures != 0) {
    std::fprintf(stdout, "negative_rate_test: %d failure(s)\n", g_failures);
    return 1;
  }
  std::fprintf(stdout, "negative_rate_test: OK\n");
  return 0;
}
