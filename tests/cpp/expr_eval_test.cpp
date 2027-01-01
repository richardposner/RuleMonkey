// Direct unit tests for RuleMonkey's expression layer.
//
// As of issue #6, RM evaluates BNGL rate-law / function / parameter
// expressions with bngsim::ExprTkEvaluator (vendored ExprTk wrapper),
// and keeps only a lightweight dependency scanner — expr::collect_variables
// — in its own code.  This file pins down both:
//
//   1. expr::collect_variables — RM's own code: every genuine identifier
//      is returned, numeric literals (incl. scientific notation) never
//      leak a spurious variable.  Likewise expr::strip_slot_call_args and
//      expr::reads_clock, which tell the loader what the evaluator reads.
//
//   2. ExprTk semantics that the BNGL parity ladder only exercises
//      indirectly.  These were the migration's feared landmines
//      (dev/exprtk_swap_plan_2026_05_16.md §2); pinning them here means a
//      future re-vendor of exprtk.hpp that shifts any of them fails as a
//      one-line miscompare instead of a 3-sigma trajectory drift:
//
//        - unary `-` binds looser than `^`: `-2^2 = -(2^2) = -4`
//        - `^` is right-associative: `2^3^2 = 2^9 = 512`
//        - `==` / `!=` are bit-exact (NFsim/muParser parity), NOT
//          epsilon-based
//        - arithmetic is computed in the order it is written: `a/3/7` is
//          not regrouped into `a/21` (issue #279)
//        - 3-arg `if(c,a,b)` lazily evaluates only the taken branch
//        - the `ln` alias is natural log
//        - ExprTk's own statements (`k := 5`, `a; b`, a `~` block, ...),
//          which BNGL does not have, are refused and never run
//
//   3. The rate-law scanners of issue #183 -- expr::split_product,
//      expr::negated, expr::whole_call, expr::calls_in,
//      expr::rename_call_args -- which take a local rate law apart into one
//      factor per tag at load.

#include "expr_eval.hpp"

#include "bngsim/expression.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace {

int g_failures = 0;

void check(bool ok, const std::string& msg) {
  if (!ok) {
    std::fprintf(stderr, "FAIL: %s\n", msg.c_str());
    ++g_failures;
  }
}

// Compile + evaluate a standalone expression (no variables).
double eval(const std::string& src) {
  bngsim::ExprTkEvaluator ev;
  int const id = ev.compile(src);
  return ev.evaluate(id);
}

bool collected(const std::string& expr, const std::string& name) {
  auto vars = rulemonkey::expr::collect_variables(expr);
  return std::find(vars.begin(), vars.end(), name) != vars.end();
}

// ---------------------------------------------------------------------------
// expr::collect_variables — RM's dependency scanner.
// ---------------------------------------------------------------------------
void test_collect_variables() {
  // Genuine identifiers are all returned.
  check(collected("k_break*(1+(0.30*A_bound))", "k_break"), "collect: k_break");
  check(collected("k_break*(1+(0.30*A_bound))", "A_bound"), "collect: A_bound");

  // A local-function argument inside a call survives the scan (harmless —
  // it simply matches no parameter/observable/function downstream).
  check(collected("k_base*exp((-J)*NbrUp(z))", "NbrUp"), "collect: function ref NbrUp");
  check(collected("k_base*exp((-J)*NbrUp(z))", "z"), "collect: local arg z");
  check(collected("k_base*exp((-J)*NbrUp(z))", "J"), "collect: J");

  // Numeric literals must NOT leak identifiers — in particular the
  // exponent marker of a scientific-notation literal.
  check(!collected("1e-5 + foo", "e"), "collect: `1e-5` must not yield variable `e`");
  check(collected("1e-5 + foo", "foo"), "collect: foo alongside `1e-5`");
  check(!collected("3.0 * 2", "3"), "collect: digits are not identifiers");

  // De-duplication: a name referenced twice appears once.
  auto vars = rulemonkey::expr::collect_variables("a + a*b + a");
  check(std::count(vars.begin(), vars.end(), std::string("a")) == 1, "collect: dedup `a`");

  // Comparison / conditional expression — every operand identifier shows up.
  check(collected("if((A<threshold),k_on,k_off)", "A"), "collect: A in if-cond");
  check(collected("if((A<threshold),k_on,k_off)", "threshold"), "collect: threshold");
  check(collected("if((A<threshold),k_on,k_off)", "k_on"), "collect: k_on");
  check(collected("if((A<threshold),k_on,k_off)", "k_off"), "collect: k_off");
}

// ---------------------------------------------------------------------------
// expr::strip_slot_call_args and expr::reads_clock — what the evaluator
// compiles, and whether that text reads the clock.  The loader's dependency
// walk asks both questions, so its verdict is the evaluator's.
// ---------------------------------------------------------------------------
std::string strip(const std::string& expr, const std::vector<std::string>& slots) {
  return rulemonkey::expr::strip_slot_call_args(expr, [&slots](const std::string& ident) {
    return std::find(slots.begin(), slots.end(), ident) != slots.end();
  });
}

void test_strip_and_reads_clock() {
  using rulemonkey::expr::reads_clock;

  // A call of a slot name is the slot's value; the argument list goes.
  check(strip("k1*As(t)", {"k1", "As"}) == "k1*As", "strip: observable read at a tag");
  check(strip("f(t)", {"f"}) == "f", "strip: call of a function");
  check(strip("g(h(x),y)+1", {"g", "h"}) == "g+1", "strip: nested argument lists go whole");
  check(strip("frac_P()", {"frac_P"}) == "frac_P", "strip: empty argument list");
  // A name that is not a slot is left as written, argument list and all.
  check(strip("exp(-J*N(z))", {"J", "N"}) == "exp(-J*N)", "strip: builtin call kept");
  // `time()` stays the clock call even beside a model symbol named `time`.
  check(strip("k*(time()+time)", {"k", "time"}) == "k*(time()+time)", "strip: time() is kept");
  check(strip("k*(time( )+time)", {"k", "time"}) == "k*(time( )+time)",
        "strip: time( ) is kept however it is spaced");
  check(strip("k*time(x)", {"k", "time"}) == "k*time", "strip: a call of a symbol `time` is not");
  // An identifier only counts from its start, so `xAs(` is not `As(`.
  check(strip("xAs(t)", {"As"}) == "xAs(t)", "strip: no match inside an identifier");

  // The tag of a local function names a molecule, not the time.
  check(!reads_clock(strip("k1*As(t)", {"k1", "As"}), true, true),
        "clock: a tag `t` is not the time");
  check(!reads_clock(strip("f(t)", {"f"}), true, true), "clock: nor is it passed on to a callee");
  // The bare alias is the clock, unless a model symbol takes the name.
  check(reads_clock("kl*t", true, true), "clock: bare `t`");
  check(!reads_clock("kl*t", false, true), "clock: bare `t` that a symbol owns");
  check(reads_clock(strip("(kl*t)*Aobs(t)", {"kl", "Aobs"}), true, true),
        "clock: bare `t` beside a tag `t`");
  // `time()` is the clock, and so is a bare `time` that no model symbol
  // takes: ExprTk calls its zero-argument built-in without parentheses.
  check(reads_clock("k*time()", true, false), "clock: time()");
  check(reads_clock("k*time()", false, false), "clock: time() beside symbols named `t` and `time`");
  check(reads_clock("k*time ( )", true, false), "clock: time with spaces before the parens");
  check(!reads_clock("k*(time+1)", true, false), "clock: a bare `time` that a symbol owns");
  check(reads_clock("k*(time+1)", false, true), "clock: a bare `time` that none owns");
  // Only whole identifiers count, and a literal never yields one.
  check(!reads_clock("tt*t1*time_x*timer()", true, true),
        "clock: `t` / `time` inside a longer name");
  check(!reads_clock("2.5e3*k", true, true), "clock: an exponent is not an identifier");
  check(reads_clock("2t", true, true), "clock: `2t` is the implicit product 2*t");
  // A literal is read whole, so a name glued to its exponent is that name.
  check(reads_clock("k1*1e0t", true, true), "clock: `1e0t` is 1e0*t");
  check(reads_clock("k1*1E+2t", true, true), "clock: `1E+2t` is 1E+2*t");
  check(reads_clock("k1*1e-5time", true, false), "clock: `1e-5time` beside a symbol `time`");
  check(reads_clock("k1*.5e-1time()", true, false), "clock: `.5e-1time()`");
  check(reads_clock("k1*1e0time", false, true), "clock: `1e0time`, no symbol `time`");
  check(!reads_clock("k1*1e0t", false, true), "clock: `1e0t` with a symbol `t`");
  // The evaluator does not rename a name glued to a digit, so there a
  // `time` is the built-in even beside a symbol of that name; spaced or
  // starred, it is the symbol.
  check(reads_clock("k1*2time", true, false), "clock: `2time` beside a symbol `time`");
  check(!reads_clock("k1*2*time", true, false), "clock: `2*time` beside a symbol `time`");
  check(!reads_clock("k1*2 time", true, false), "clock: `2 time` beside a symbol `time`");
  check(!reads_clock("x2time", true, false), "clock: `x2time` is one name");
}

// ---------------------------------------------------------------------------
// Unary minus vs. `^`, and `^` associativity.
// ---------------------------------------------------------------------------
void test_unary_minus_and_power() {
  check(eval("-2^2") == -4.0, "-2^2 must parse as -(2^2) = -4 (unary - looser than ^)");
  check(eval("-(2^2)") == -4.0, "explicit -(2^2) = -4");
  check(eval("(-2)^2") == 4.0, "explicit (-2)^2 = 4");
  check(eval("-2^3") == -8.0, "-2^3 = -(2^3) = -8");
  check(eval("2^3^2") == 512.0, "^ is right-associative: 2^(3^2) = 2^9 = 512");
}

// ---------------------------------------------------------------------------
// `==` / `!=` are bit-exact, not epsilon-based.
// ---------------------------------------------------------------------------
void test_double_equality_exact() {
  check(eval("1.0 == 1.0") == 1.0, "1.0 == 1.0 is true");
  check(eval("1.0 != 1.0") == 0.0, "1.0 != 1.0 is false");

  // The classic FP gotcha: 0.1 + 0.2 = 0.30000000000000004 != 0.3.
  check(eval("0.1 + 0.2 == 0.3") == 0.0, "0.1 + 0.2 == 0.3 must be FALSE (bit-exact)");
  check(eval("0.1 + 0.2 != 0.3") == 1.0, "and the != complement must be TRUE");

  // A sub-epsilon-but-nonzero difference still compares unequal.
  check(eval("1e-11 == 0") == 0.0, "1e-11 == 0 must be FALSE (no epsilon window)");

  check(eval("1.0 < 2.0") == 1.0, "1 < 2");
  check(eval("2.0 <= 2.0") == 1.0, "2 <= 2");
  check(eval("3.0 >= 3.0") == 1.0, "3 >= 3");
}

// ExprTk regroups arithmetic when it parses, `a/3/7` into `a/21`, which moves
// the last bit of some results and can keep finite what overflows as written.
// The vendored layer turns that off (lanl/bngsim#2554, issue #279).  Each value
// here is one at which the two orders differ.
void test_arithmetic_as_written() {
  auto const at = [](const std::string& src, double a) {
    bngsim::ExprTkEvaluator ev;
    ev.define_variable("a", &a);
    return ev.evaluate(ev.compile(src));
  };
  struct Case {
    const char* src;
    double a;
    double written;
    double regrouped;
  };
  for (const Case& c : {
           Case{"a/3/7", 5.0, (5.0 / 3.0) / 7.0, 5.0 / 21.0},
           Case{"(a/3)/7", 5.0, (5.0 / 3.0) / 7.0, 5.0 / 21.0},
           Case{"(0.1*a)*0.7", 0.1, (0.1 * 0.1) * 0.7, (0.1 * 0.7) * 0.1},
           Case{"(a-0.1)-0.2", 0.4, (0.4 - 0.1) - 0.2, 0.4 - (0.1 + 0.2)},
       }) {
    check(c.written != c.regrouped, std::string(c.src) + " tells the two orders apart");
    check(at(c.src, c.a) == c.written, std::string(c.src) + " is computed as written");
  }
  check(std::isinf(at("(a/1e-10)/1e10", 1e300)), "(a/1e-10)/1e10 overflows as written");
}

// ---------------------------------------------------------------------------
// 3-arg `if` lazily evaluates only the taken branch — the untaken branch
// must not run (e.g. a division by zero in it must not surface).
// ---------------------------------------------------------------------------
void test_if_lazy_ternary() {
  double const r1 = eval("if(0, 1/0, 5)");
  check(r1 == 5.0, "if(false, …) selects the else-branch");
  check(!std::isnan(r1), "untaken then-branch (1/0) must not poison the result");

  double const r2 = eval("if(1, 5, 1/0)");
  check(r2 == 5.0, "if(true, …) selects the then-branch");
  check(!std::isnan(r2), "untaken else-branch (1/0) must not poison the result");
}

// ---------------------------------------------------------------------------
// Builtins + the `ln` alias (natural log), and variable binding.
// ---------------------------------------------------------------------------
void test_builtins_and_variables() {
  check(std::abs(eval("sqrt(16)") - 4.0) < 1e-12, "sqrt(16) = 4");
  check(eval("max(3, 7)") == 7.0, "max(3, 7) = 7");
  check(eval("pow(2, 10)") == 1024.0, "pow(2, 10) = 1024");
  check(std::abs(eval("ln(exp(2))") - 2.0) < 1e-12, "ln is natural log: ln(exp(2)) = 2");

  // Variables bound by address — the contract RM's engine relies on:
  // mutate the bound storage, re-evaluate, see the new value.
  bngsim::ExprTkEvaluator ev;
  double a = 3.0;
  double b = 4.0;
  ev.define_variable("a", &a);
  ev.define_variable("b", &b);
  int const id = ev.compile("a*a + b*b");
  check(ev.evaluate(id) == 25.0, "a*a + b*b with a=3,b=4 = 25");
  a = 6.0;
  b = 8.0;
  check(ev.evaluate(id) == 100.0, "re-evaluate after mutating bound storage = 100");
}

// ---------------------------------------------------------------------------
// The rate-law scanners of issue #183.
// ---------------------------------------------------------------------------
std::string joined_factors(const std::vector<rulemonkey::expr::ProductFactor>& fs) {
  std::string out;
  for (const auto& f : fs)
    out += (out.empty() ? "" : " | ") + std::string(f.divides ? "/" : "*") + f.text;
  return out;
}

void expect_split(const std::string& expr, const std::string& want) {
  std::string const got = joined_factors(rulemonkey::expr::split_product(expr));
  check(got == want, "split_product(" + expr + ") = " + got + ", expected " + want);
}

// The product of what split_product gives back, each operand dividing where
// marked, evaluates to what `expr` does, with a, b and c bound.
void expect_split_keeps_value(const std::string& expr) {
  bngsim::ExprTkEvaluator ev;
  double a = 1.7;
  double b = -0.6;
  double c = 2.3;
  ev.define_variable("a", &a);
  ev.define_variable("b", &b);
  ev.define_variable("c", &c);
  std::string num = "1";
  std::string den = "1";
  for (const auto& f : rulemonkey::expr::split_product(expr))
    (f.divides ? den : num) += "*(" + f.text + ")";
  double const whole = ev.evaluate(ev.compile(expr));
  double const parts = ev.evaluate(ev.compile("(" + num + ")/(" + den + ")"));
  check(std::abs(whole - parts) <= 1e-12 * std::max(1.0, std::abs(whole)),
        "split_product keeps the value of " + expr + ": " + std::to_string(whole) + " vs " +
            std::to_string(parts));
}

// negated(expr) gives `want`, and -(want) evaluates to what `expr` does,
// with a and b bound.
void expect_negated(const std::string& expr, const std::string& want) {
  auto const got = rulemonkey::expr::negated(expr);
  check(got && *got == want,
        "negated(" + expr + ") = " + (got ? *got : std::string("nothing")) + ", expected " + want);
  if (!got)
    return;
  bngsim::ExprTkEvaluator ev;
  double a = 1.7;
  double b = -0.6;
  ev.define_variable("a", &a);
  ev.define_variable("b", &b);
  double const whole = ev.evaluate(ev.compile(expr));
  double const minus = ev.evaluate(ev.compile("-(" + *got + ")"));
  check(std::abs(whole - minus) <= 1e-12 * std::max(1.0, std::abs(whole)),
        "negated keeps the value of " + expr + ": " + std::to_string(whole) + " vs " +
            std::to_string(minus));
}

// ExprTk has statements of its own that BNGL does not: assignments,
// declarations, blocks.  Compiled, `k := 5` writes 5 into the model's `k` at
// every evaluation, and `1 if(k > 0, 2, 3)` reads the if() alone.  Each must
// be refused at compile, with the bound variables unwritten.
void test_exprtk_statements_refused() {
  double k = 1.0;
  double j = 2.0;
  bngsim::ExprTkEvaluator ev;
  ev.define_variable("k", &k);
  ev.define_variable("j", &j);

  // Each form, and what its message must say.
  const std::vector<std::pair<std::string, std::string>> refused = {
      {"k := 5", "assignment ':='"},
      {"k += 1", "assignment '+='"},
      {"k <=> j", "swap"},
      {"swap(k, j)", "swap"},
      {"j; k", "separator ';'"},
      {"~{j; k}", "block '~'"},
      {"[*]{case k > 0 : j; case j > 0 : k;}", "multi-switch"},
      {"var x := 3", "variable declaration"},
      {"null", "null"},
      {"if (k > 0) j", "if statement"},
      {"if (k > 0) j; else k;", "if statement"},
      {"shl(k, 2)", "shift operator"},
      {"$f00(k, j, 3)", "special function"},
      {"1 if(k > 0, 2, 3)", "more than one statement"},
      {"(k)(j) true", "more than one statement"},
      // BNGL's `~(x)`, logical NOT, which BNG2.pl writes as it stands.  ExprTk
      // reads it as a block with the value of x, the opposite.
      {"if((~(k==1)),2,3)", "block '~'"},
  };
  for (const auto& [src, says] : refused) {
    std::string message;
    try {
      ev.evaluate(ev.compile(src));
    } catch (const std::runtime_error& e) {
      message = e.what();
    }
    std::string failed = "`" + src + "` must be refused naming \"";
    failed.append(says).append("\", got \"").append(message).append("\"");
    check(message.find(says) != std::string::npos, failed);
    check(k == 1.0 && j == 2.0, "`" + src + "` must not write to a variable");
    k = 1.0;
    j = 2.0;
  }

  // Their neighbours that are BNGL, or that ExprTk reads as BNGL would.
  const std::vector<std::pair<std::string, double>> kept = {
      {"if(k > 0, j, 3)", 2.0},
      {"if((k==1),if((j<=2),4,5),6)", 4.0},
      {"if((k!=1),2,3)", 3.0},
      {"(k)*(j)", 2.0},
      {"2 k", 2.0},
      {"if((((k==1)!=0) and ((j==2)!=0)),7,8)", 7.0},
      {"max(k, j) - min(k, j)", 1.0},
  };
  for (const auto& [src, value] : kept)
    check(ev.evaluate(ev.compile(src)) == value, "`" + src + "` must still evaluate");
}

void test_rate_law_scanners() {
  using rulemonkey::expr::calls_in;
  using rulemonkey::expr::negated;
  using rulemonkey::expr::rename_call_args;
  using rulemonkey::expr::whole_call;

  // split_product: top-level * and /, enclosing parentheses removed.
  expect_split("k*(1+SA(x))*(1+SB(y))/2", "*k | *(1+SA(x)) | *(1+SB(y)) | /2");
  expect_split("((a*b/c))", "*a | *b | /c");
  expect_split("(a*b)/c", "*(a*b) | /c"); // one level: the caller splits (a*b) again
  expect_split("a/b*c", "*a | /b | *c");
  expect_split("a/(b*c)", "*a | /(b*c)");
  expect_split("a*-b", "*a | *-b");
  expect_split("-a*b", "*-a | *b");
  expect_split("2e-3*f(x, y)", "*2e-3 | *f(x, y)");
  expect_split(" a * b ", "*a | *b");
  // Anything else at the top level, and nothing to split, is one operand.
  expect_split("a*b+c", "*a*b+c");
  expect_split("a*b-c", "*a*b-c");
  expect_split("a*b^c", "*a*b^c");
  expect_split("a**b", "*a**b");
  expect_split("a*b>c", "*a*b>c");
  expect_split("a*b and c", "*a*b and c");
  expect_split("a*b?c:a", "*a*b?c:a");
  expect_split("f(x)", "*f(x)");
  expect_split("a*(b", "*a*(b");
  expect_split("a*b)", "*a*b)");
  expect_split("a*", "*a*");
  for (const char* e : {"a*b/c", "a/b*c", "a/(b*c)", "-a*b/-c", "(a*b)/(c*a)", "a*b+c", "a*b^2",
                        "a*-b^2", "2e-1*a/b", "a*b>c", "a/b/c"})
    expect_split_keeps_value(e);

  // negated: a unary minus on one primary, the expression's enclosing
  // parentheses removed.
  expect_negated("-a", "a");
  expect_negated(" (-(a+b)) ", "(a+b)");
  expect_negated("- a ", "a");
  expect_negated("-2e-3", "2e-3");
  expect_negated("-(-a)", "(-a)");
  expect_negated("-max(a, b)", "max(a, b)");
  // Nothing where the minus covers less than the whole expression, or is no
  // unary minus.  ExprTk reads -a^2 as -(a^2), so a^2's base is no operand.
  for (const char* e : {"-a*b", "-a+b", "-a^2", "-(a)^2", "-2^2", "-max(a, b)*b", "(-a)*b", "a",
                        "--a", "-", "-(a", "a-b"})
    check(!negated(e), std::string("negated(") + e + ") is nothing");

  // whole_call: one call covering all of the expression.
  auto const f = whole_call(" (f(x, y)) ");
  check(f && f->name == "f" && f->args == std::vector<std::string>{"x", "y"},
        "whole_call((f(x, y))) is f of x and y");
  auto const g = whole_call("g()");
  check(g && g->name == "g" && g->args.empty(), "whole_call(g()) has no arguments");
  auto const nested = whole_call("h(exp(SA(x)), 2)");
  check(nested && nested->name == "h" &&
            nested->args == std::vector<std::string>{"exp(SA(x))", "2"},
        "whole_call keeps a nested call as one argument");
  check(!whole_call("f(x)*g(y)"), "whole_call(f(x)*g(y)) is no single call");
  check(!whole_call("f(x)+1"), "whole_call(f(x)+1) is no single call");
  check(!whole_call("2*f(x)"), "whole_call(2*f(x)) is no single call");
  check(!whole_call("x"), "whole_call(x) is no call");

  // calls_in: every call, nested ones included, in the order they open.
  auto const calls = calls_in("exp(SA(x))*f(y, z) + 2e3*k");
  std::string names;
  for (const auto& c : calls)
    names += c.name + "(" + std::to_string(c.args.size()) + ")";
  check(names == "exp(1)SA(1)f(2)", "calls_in finds exp, SA and f: " + names);
  check(calls_in("2e3(x)").empty(), "calls_in reads 2e3 whole, no call of e3");

  // rename_call_args: the arguments of accepted calls only, simultaneously.
  auto const obs = [](const std::string& n) { return n == "SA" || n == "SB" || n == "f"; };
  std::unordered_map<std::string, std::string> const z_to_x{{"z", "x"}};
  check(rename_call_args("exp(SA(z))*z", obs, z_to_x) == "exp(SA(x))*z",
        "rename_call_args renames inside an observable call, not a bare name");
  check(rename_call_args("max(z, 1)*SB(z)", obs, z_to_x) == "max(z, 1)*SB(x)",
        "rename_call_args leaves a built-in's arguments alone");
  std::unordered_map<std::string, std::string> const swap{{"x", "y"}, {"y", "x"}};
  check(rename_call_args("f(x, y)*SA(xx)", obs, swap) == "f(y,x)*SA(xx)",
        "rename_call_args swaps simultaneously and matches whole names");
}

// respell_bng2_operators: BNG2's operators in a <Parameter expr=>, with BNG2's
// binding (Perl2/Expression.pm).  Beside each text, the value BNG2.pl 2.9.6
// gives it at a = 2, b = 3, z = 0, where it takes the text.
void test_respell_bng2_operators() {
  using rulemonkey::expr::respell_bng2_operators;
  struct Case {
    const char* text;
    const char* want;
  };
  for (const Case& c : std::vector<Case>{
           {"a**b", "a^b"},                      // 8
           {"(a**b)**a", "(a^b)^a"},             // 64
           {"a**b**a", "(a^b)^a"},               // 64
           {"a^b**a", "(a^b)^a"},                // 64
           {"a**b^a", "(a^b)^a"},                // 64
           {"-a**2", "(-a)^2"},                  // 4
           {"a**-1", "a^-1"},                    // 0.5
           {"!z", "if(z,0,1)"},                  // 1
           {"~ z", "if(z,0,1)"},                 // 1
           {"!z**2+1", "if(z,0,1)^2+1"},         // 2
           {"3*(!(a>1))", "3*(if((a>1),0,1))"},  // 0
           {"!abs(z)", "if(abs(z),0,1)"},        // 1
           {"if((a~=1),5,7)", "if((a!=1),5,7)"}, // 5
           {"((~z)!=0) and (!(a>b)!=0)",         // 1
            "((if(z,0,1))!=0) and (if((a>b),0,1)!=0)"},
           {"_pi()*a**2", "_pi()*a^2"},        // 12.566371
           {"-2^b", "(-2)^b"},                 // -8, as BNG2 2.9.3 writes (-2)^b
           {"1e3*(-2.5^a)", "1e3*((-2.5)^a)"}, // 6250, likewise
           // Nothing of BNG2's to respell: as they are, white space too.
           {" a != b ", " a != b "},
           {"(a^b)^a", "(a^b)^a"},
           {"a^b^a", "a^b^a"},
           {"-a^2", "-a^2"},
           {"3-2^a", "3-2^a"},
           {"2^-1", "2^-1"},
           {"(a>=b) or (a<=b)", "(a>=b) or (a<=b)"},
           {"1.5E-3*a", "1.5E-3*a"},
           // Not BNG2's grammar, and nothing of BNG2's in it.
           {"2a", "2a"},
           {"a%b", "a%b"},
           {"a*(b", "a*(b"},
           {"", ""},
       })
    check(respell_bng2_operators(c.text) == c.want,
          std::string("respell_bng2_operators(\"") + c.text + "\") is \"" +
              respell_bng2_operators(c.text) + "\", want \"" + c.want + "\"");

  for (const char* text : {"a**", "**a", "2a**2", "~", "!(a", "a!b", "~a%2", "f(a,)**2", "a b**2",
                           "1D3", "a+1.5d-3*b", "2f5", "1G+2"}) {
    bool refused = false;
    try {
      respell_bng2_operators(text);
    } catch (const std::runtime_error&) {
      refused = true;
    }
    check(refused, std::string("respell_bng2_operators refuses \"") + text + "\"");
  }
}

// respell_negative_bases: the brackets that BNG2 2.9.3 leaves out of a
// function or an energy (issue #261), and no other change.
void test_respell_negative_bases() {
  using rulemonkey::expr::respell_negative_bases;
  struct Case {
    const char* text;
    const char* want;
  };
  for (const Case& c : std::vector<Case>{
           {"-2^k", "(-2)^k"},
           {"10+(-2^k)", "10+((-2)^k)"},
           {"-.5 ^ k", "(-.5)^k"},
           {"-1e-1^k", "(-1e-1)^k"},
           {"-(-2^k)", "-((-2)^k)"},
           {"2^(-2^k)", "2^((-2)^k)"},
           {"if((A>0),(-2.5e0^k),f(x))*A(x)", "if((A>0),((-2.5e0)^k),f(x))*A(x)"},
           {"(a>1) and (-2^k>1)", "(a>1) and ((-2)^k>1)"},
           // A negated power, a difference and a negative exponent.
           {"-(2^k)", "-(2^k)"},
           {"a-2^k", "a-2^k"},
           {"f(x)-2^k", "f(x)-2^k"},
           {"(a) -2^k", "(a) -2^k"},
           {"1e-2^k", "1e-2^k"},
           {"k^-2", "k^-2"},
           {"-2*k^2", "-2*k^2"},
           {"-a^2", "-a^2"},
           // Left for ExprTk to refuse, or to take, as before.
           {"-2**k", "-2**k"},
           {"!(-2^k)", "!(-2^k)"},
           {"-2^k+(A~=1)", "-2^k+(A~=1)"},
           {"1D3", "1D3"},
           {"-2^k%3", "-2^k%3"},
           {"-", "-"},
           {"", ""},
       })
    check(respell_negative_bases(c.text) == c.want,
          std::string("respell_negative_bases(\"") + c.text + "\") is \"" +
              respell_negative_bases(c.text) + "\", want \"" + c.want + "\"");

  bool refused = false;
  try {
    respell_negative_bases("1D3*(-2^k)");
  } catch (const std::runtime_error&) {
    refused = true;
  }
  check(refused, "respell_negative_bases refuses \"1D3*(-2^k)\"");
}

// bng2_readings and may_be_true_zero: what BNG2.pl makes of a condition, as
// 2.9.7 and 2.9.5 have it where x and x2 may hold a zero such as `0.0`.
void test_bng2_readings() {
  using rulemonkey::expr::bng2_readings;
  using rulemonkey::expr::may_be_true_zero;
  std::unordered_map<std::string, std::string> const carriers{{"x", "X"}, {"x2", "X2"}};
  struct Case {
    const char* text;
    // Each value, and after a `|` its truth, if it has one of its own.
    std::vector<std::string> want;
  };
  std::vector<Case> const cases = {
      // Nothing in it that BNG2 reads otherwise.
      {"if(n,c,7)", {"if(n,c,7)"}},
      {"if(0,c,7)", {"if(0,c,7)"}},
      {"x+c*x2", {"x+c*x2"}},
      {"if(x*1,c,7)", {"if(x*1,c,7)"}},
      {"if(-x,c,7)", {"if(-x,c,7)"}},
      {"if((x==0),c,7)", {"if((x==0),c,7)"}},
      // A condition on such a zero.
      {"if(x,c,7)", {"if(X,c,7)", "if(x,c,7)"}},
      {"if((x2),c,7)", {"if((X2),c,7)", "if((x2),c,7)"}},
      {"if(+x,c,7)", {"if(+X,c,7)", "if(+x,c,7)"}},
      {"if(0.0,c,7)", {"if(1,c,7)", "if(0.0,c,7)"}},
      {"if(0e0,c,7)", {"if(1,c,7)", "if(0e0,c,7)"}},
      {"if(0.05,c,7)", {"if(0.05,c,7)"}},
      {"if(if(c,x,1),2,3)", {"if(if(c,X,1),2,3)", "if(if(c,x,1),2,3)"}},
      {"!x", {"if(X,0,1)", "if(x,0,1)"}},
      // One that is the value, or may be.
      {"x", {"x|X"}},
      {"(0.0)", {"(0.0)|(1)"}},
      {"if(n,x,c)", {"if(n,x,c)|if(n,X,c)"}},
      {"if(x,c,0.0)", {"if(X,c,0.0)|if(X,c,1)", "if(x,c,0.0)"}},
      // Of two that tie, `min` gives the first and `max` the last.
      {"min(x,c)", {"min(x,c)|if((c)<min(x),c,X)"}},
      {"max(c,x,0)", {"max(c,x,0)|if((0)>=max(c,x),0,if((x)>=max(c),X,c))"}},
      {"max(n,c)", {"max(n,c)"}},
      {"if(min(x,c),c,7)", {"if(if((c)<min(x),c,X),c,7)", "if(min(x,c),c,7)"}},
      // `&&` and `||`, which BNG2 writes `(a!=0) and (b!=0)`.
      {"(x!=0) or (n!=0)", {"(X!=0) or (n!=0)", "(x!=0) or (n!=0)"}},
      {"(n!=0) and (c!=0)", {"(n!=0) and (c!=0)", "if((n!=0) and (c!=0),c,0)"}},
      {"(c!=0) and (x!=0)",
       {"(c!=0) and (X!=0)", "if((c!=0) and (X!=0),x,0)|(c!=0) and (X!=0)", "(c!=0) and (x!=0)"}},
      // Written by the modeller, `x!=0` compares.
      {"((x!=0)!=0) and (c!=0)", {"((x!=0)!=0) and (c!=0)", "if(((x!=0)!=0) and (c!=0),c,0)"}},
      {"if((x!=0),c,7)", {"if((x!=0),c,7)"}},
      // The value of an inner `&&` is what the outer one tests, and gives.
      {"2*((c!=0) and (((n!=0) and (d!=0))!=0))",
       {"2*((c!=0) and (((n!=0) and (d!=0))!=0))",
        "2*(if((c!=0) and (((n!=0) and (d!=0))!=0),(if((n!=0) and (d!=0),d,0)),0))"}},
      // Not BNG2's grammar: left to ExprTk.
      {"if(x,2k,7)", {"if(x,2k,7)"}},
  };
  auto const texts = [&](const char* text, bool and_gives_last) {
    std::vector<std::string> out;
    for (const auto& reading : bng2_readings(text, carriers, and_gives_last))
      out.push_back(reading.value + (reading.truth.empty() ? "" : "|" + reading.truth));
    return out;
  };
  for (const auto& c : cases) {
    auto const got = texts(c.text, false);
    std::string all;
    for (const auto& reading : got)
      all += " \"" + reading + "\"";
    check(got == c.want, std::string("bng2_readings(\"") + c.text + "\") gives" + all);
  }

  // For XML that names 2.9.4 or 2.9.5, their `&&` comes first.
  check(texts("(n!=0) and (c!=0)", true) ==
            std::vector<std::string>{"if((n!=0) and (c!=0),c,0)", "(n!=0) and (c!=0)"},
        "bng2_readings with and_gives_last");

  for (const char* text : {"0.0", "0.", ".0", "00", "0e0", "0E5", "(0.0)", "+0.0", "x", "(x2)",
                           "if(c,x,1)", "min(c,x)", "(c!=0) and (x!=0)"})
    check(may_be_true_zero(text, carriers), std::string(text) + " may be a zero that is true");
  for (const char* text : {"0", "(0)", "n", "-0.0", "0.0*1", "x+x2", "0.05", "1e0", "if(x,c,1)",
                           "abs(x)", "(c!=0) or (x!=0)", "2k"})
    check(!may_be_true_zero(text, carriers), std::string(text) + " is no zero that is true");
}

// clock_shape: how a function's text moves with the clock.
void test_clock_shape() {
  using rulemonkey::expr::clock_shape;
  using rulemonkey::expr::ClockShape;
  auto const shape_of = [](const std::string& name) {
    if (name == "now" || name == "t")
      return ClockShape::Affine;
    return name == "wave" ? ClockShape::Other : ClockShape::Constant;
  };
  for (const char* text : {"2", "k*Obs", "if(Obs>5,k,0)", "exp(-k)/Obs()", "min(a,b)^2", "wave2",
                           "time2", "(a>1) and (b<2)", "-k", " ( 1.5e-3 ) "})
    check(clock_shape(text, shape_of) == ClockShape::Constant,
          std::string("clock_shape: ") + text + " is constant");
  for (const char* text :
       {"time()", "time( )", "t", "now", "now()", "k*time()", "time()*k*Obs", "2 + 3*time()/k",
        "-(time()-t0)", "((kl*time())*Au)/2", "if(b>0,b*(t1-time()),0)", "if((Obs==2),t,k)",
        "time()-time()", "+time()", "k*(time()+exp(k))"})
    check(clock_shape(text, shape_of) == ClockShape::Affine,
          std::string("clock_shape: ") + text + " is a line");
  for (const char* text :
       {"time()*time()", "time()^2", "2^time()", "k/time()", "exp(-time())", "wave", "k*wave()",
        "if(time()>1,k,0)", "(time()>1)*k", "(time()>1) and (time()<2)", "min(time(),k)",
        "abs(time())", "time()*now", "sin(k*t)", "k*(1+time())*now",
        // Not read, so not vouched for.
        "2time()", "2(time())", "k*", "(time()", "time()%2", "", "!k", "a b", "f(time(),"})
    check(clock_shape(text, shape_of) == ClockShape::Other,
          std::string("clock_shape: ") + text + " is neither");
}

// refuse_bng2_numbers: a number whose exponent only BNG2 reads, and nothing
// that merely looks like one.
void test_refuse_bng2_numbers() {
  using rulemonkey::expr::refuse_bng2_numbers;
  struct Case {
    const char* text;
    const char* number; // named in the refusal, or "" if the text is taken
  };
  for (const Case& c : std::vector<Case>{
           {"1D3", "1D3"},
           {"a+1.5d-3*b", "1.5d-3"},
           {"2F+5", "2F+5"},
           {".5g2", ".5g2"},
           {"if((a>1),2.f1,0)", "2.f1"},
           {"1e3+1G2", "1G2"},
           // A name, an exponent of ExprTk's, a product and a name's end.
           {"a1D3+x_2F5", ""},
           {"1e3+2.5E-3*a", ""},
           {"2a+3*D3", ""},
           {"1D", ""},
           {"2F-a", ""},
           {"D3-1", ""},
           {"", ""},
       }) {
    std::string what;
    try {
      refuse_bng2_numbers(c.text);
    } catch (const std::runtime_error& e) {
      what = e.what();
    }
    std::string const want =
        *c.number == '\0' ? "" : "the exponent of the number '" + std::string(c.number) + "' ";
    check(want.empty() ? what.empty() : what.compare(0, want.size(), want) == 0,
          std::string("refuse_bng2_numbers(\"") + c.text + "\") says \"" + what + "\"");
  }
}

void test_scale_each_operand() {
  using rulemonkey::expr::scale_each_operand;
  using Texts = std::vector<std::string>;
  check(scale_each_operand("a-2*a", "9") == Texts{"(a*9)-2*a", "a-(2*9)*a", "a-2*(a*9)"},
        "scale_each_operand takes each number and name by itself");
  check(scale_each_operand("exp (b)", "9") == Texts{"exp ((b*9))"},
        "scale_each_operand leaves the name of a call");
  check(scale_each_operand("(a>0) and (1e-3>b)", "9") ==
            Texts{"((a*9)>0) and (1e-3>b)", "(a>(0*9)) and (1e-3>b)", "(a>0) and ((1e-3*9)>b)",
                  "(a>0) and (1e-3>(b*9))"},
        "scale_each_operand leaves `and`");
  check(scale_each_operand("", "9").empty(), "scale_each_operand of nothing is nothing");
}

} // namespace

int main() {
  try {
    test_collect_variables();
    test_strip_and_reads_clock();
    test_unary_minus_and_power();
    test_double_equality_exact();
    test_arithmetic_as_written();
    test_if_lazy_ternary();
    test_builtins_and_variables();
    test_exprtk_statements_refused();
    test_rate_law_scanners();
    test_respell_bng2_operators();
    test_respell_negative_bases();
    test_bng2_readings();
    test_clock_shape();
    test_refuse_bng2_numbers();
    test_scale_each_operand();
  } catch (const std::exception& e) {
    std::fprintf(stderr, "EXCEPTION: %s\n", e.what());
    return 2;
  }

  if (g_failures > 0) {
    std::fprintf(stderr, "\n%d assertion(s) failed\n", g_failures);
    return 1;
  }
  std::fprintf(stderr, "OK: expr layer (collect_variables, strip_slot_call_args, reads_clock, "
                       "unary -, ^ assoc, bit-exact ==, arithmetic as written, lazy if, builtins, "
                       "var binding, rate-law scanners, BNG2 operators) all pass\n");
  return 0;
}
