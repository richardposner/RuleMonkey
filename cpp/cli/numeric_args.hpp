// Strict numeric command-line arguments for rm_driver and rm_scan
// (issue #220).
//
// Every parser here takes the whole argument or throws.  The drivers used
// std::stoi / std::stod / std::stoull, which read the longest numeric prefix
// and drop the rest, so `--reps 1e3` ran one replicate, `4x` was 4 and
// `rm_scan --seed -1` wrapped to 2^64 - 1, all with exit 0.
//
// An integer argument may be written in plain digits or in decimal
// floating-point notation when the value it names is a whole number, as
// BNGL accepts counts like `1e3`: `1e3`, `1000.0` and `2.5e2` are all
// accepted, `1.5` and `1e-1` are not.  The check is done on the decimal
// digits, not on a rounded double, so `1.0000000000000001` is refused.
//
// A real-valued argument must be a finite decimal number: `inf`, `nan`,
// hexadecimal and values that overflow or underflow a double are refused.
// So is surrounding whitespace, for either kind.
//
// Each error reads `<prog>: <name> requires <what>, got '<arg>' (<why>)`.

#ifndef RULEMONKEY_CLI_NUMERIC_ARGS_HPP
#define RULEMONKEY_CLI_NUMERIC_ARGS_HPP

#include <algorithm>
#include <cerrno>
#include <climits>
#include <cstdint>
#include <cstdlib>
#include <stdexcept>
#include <string>

namespace rulemonkey::cli {

[[noreturn]] inline void bad_numeric_arg(const char* prog, const char* name, const char* what,
                                         const char* arg, const std::string& why) {
  throw std::runtime_error(std::string(prog) + ": " + name + " requires " + what + ", got '" + arg +
                           "' (" + why + ")");
}

// The value of an integer-valued argument, read exactly from its decimal
// digits.  `negative` is false for zero.
struct ExactInteger {
  bool negative = false;
  std::uint64_t magnitude = 0;
};

// Reads `[+-]digits[.digits][(e|E)[+-]digits]` (at least one mantissa digit)
// and requires the value to be a whole number that fits in 64 bits.
// `what` names the kind of integer in an error ("an integer").
inline ExactInteger parse_exact_integer(const char* prog, const char* name, const char* arg,
                                        const char* what) {
  const std::string s = arg;
  std::size_t i = 0;
  bool negative = false;
  if (i < s.size() && (s[i] == '+' || s[i] == '-'))
    negative = (s[i++] == '-');

  std::string mantissa; // every mantissa digit, the decimal point dropped
  long long int_digits = 0;
  bool seen_point = false;
  for (; i < s.size(); ++i) {
    const char c = s[i];
    if (c >= '0' && c <= '9') {
      mantissa.push_back(c);
      if (!seen_point)
        ++int_digits;
    } else if (c == '.' && !seen_point) {
      seen_point = true;
    } else {
      break;
    }
  }
  if (mantissa.empty())
    bad_numeric_arg(prog, name, what, arg, "not a number");

  long long exponent = 0;
  if (i < s.size() && (s[i] == 'e' || s[i] == 'E')) {
    ++i;
    bool exp_negative = false;
    if (i < s.size() && (s[i] == '+' || s[i] == '-'))
      exp_negative = (s[i++] == '-');
    const std::size_t exp_begin = i;
    for (; i < s.size() && s[i] >= '0' && s[i] <= '9'; ++i) {
      // Saturate far beyond any argument's length: the value is then out
      // of range, not a whole number, or (for a zero mantissa) zero, and
      // the exact exponent no longer matters.
      if (exponent < 100000000000000LL)
        exponent = (exponent * 10) + (s[i] - '0');
    }
    if (i == exp_begin)
      bad_numeric_arg(prog, name, what, arg, "not a number");
    if (exp_negative)
      exponent = -exponent;
  }
  if (i != s.size())
    bad_numeric_arg(prog, name, what, arg, "trailing text '" + s.substr(i) + "'");

  // The decimal point sits after `point` mantissa digits once the exponent
  // is applied; every digit from there on must be zero.
  const auto len = static_cast<long long>(mantissa.size());
  const long long point = int_digits + exponent;
  for (long long k = std::max(point, 0LL); k < len; ++k)
    if (mantissa[static_cast<std::size_t>(k)] != '0')
      bad_numeric_arg(prog, name, what, arg, "not a whole number");

  std::uint64_t value = 0;
  const auto push_digit = [&](int d) {
    if (value > (UINT64_MAX - static_cast<std::uint64_t>(d)) / 10)
      bad_numeric_arg(prog, name, what, arg, "out of range");
    value = (value * 10) + static_cast<std::uint64_t>(d);
  };
  for (long long k = 0; k < std::min(point, len); ++k)
    push_digit(mantissa[static_cast<std::size_t>(k)] - '0');
  if (value != 0)
    for (long long k = len; k < point; ++k)
      push_digit(0);

  return ExactInteger{negative && value != 0, value};
}

// An integer argument that must fit in `int`.
inline int parse_int(const char* prog, const char* name, const char* arg) {
  const ExactInteger v = parse_exact_integer(prog, name, arg, "an integer");
  const std::uint64_t limit =
      v.negative ? static_cast<std::uint64_t>(INT_MAX) + 1 : static_cast<std::uint64_t>(INT_MAX);
  if (v.magnitude > limit)
    bad_numeric_arg(prog, name, "an integer", arg, "out of range");
  return v.negative ? static_cast<int>(-static_cast<long long>(v.magnitude))
                    : static_cast<int>(v.magnitude);
}

// A non-negative integer argument that must fit in 64 bits (the seed).
inline std::uint64_t parse_uint64(const char* prog, const char* name, const char* arg) {
  const char* what = "a non-negative integer";
  const ExactInteger v = parse_exact_integer(prog, name, arg, what);
  if (v.negative)
    bad_numeric_arg(prog, name, what, arg, "negative");
  return v.magnitude;
}

// A finite real-valued argument.
inline double parse_double(const char* prog, const char* name, const char* arg) {
  const char* what = "a finite number";
  errno = 0;
  char* end = nullptr; // NOLINT(misc-const-correctness): strtod takes char**
  const double v = std::strtod(arg, &end);
  const bool out_of_range = (errno == ERANGE);
  if (end == arg)
    bad_numeric_arg(prog, name, what, arg, "not a number");
  if (*end != '\0')
    bad_numeric_arg(prog, name, what, arg, std::string("trailing text '") + end + "'");
  // Decimal notation only, as for integers: strtod also takes leading
  // whitespace, hexadecimal, `inf` and `nan`.
  if (std::string(arg).find_first_not_of("+-.0123456789eE") != std::string::npos)
    bad_numeric_arg(prog, name, what, arg, "not a decimal number");
  if (out_of_range)
    bad_numeric_arg(prog, name, what, arg, "out of range");
  return v;
}

} // namespace rulemonkey::cli

#endif // RULEMONKEY_CLI_NUMERIC_ARGS_HPP
