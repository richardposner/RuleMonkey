# Strict numeric command-line arguments (issue #220).
#
# rm_driver and rm_scan used to read numbers with std::stoi / std::stod /
# std::stoull, which take the longest numeric prefix and drop the rest:
# `--reps 1e3` ran ONE replicate and wrote an SD of 0, `n_steps 4x` ran 4
# steps, `rm_scan --seed -1` wrapped to 2^64 - 1, all with exit 0.  Every
# numeric argument must now be the whole number or stop the run with a
# message naming the argument and the value.
#
# Run by ctest as
#   cmake -DRM_DRIVER=<path> -DRM_SCAN=<path> -DMODEL=<xml> -DWORK_DIR=<dir>
#         -P strict_numeric_args.cmake
#
# Three kinds of case:
#   expect_refused  exit code non-zero, stderr contains the expected
#                   message, stdout empty (nothing ran)
#   expect_same     both commands exit 0 and print the same table: an
#                   integer written as an exact float (1e1, 3.0) is the
#                   integer, not a truncation of it
#   expect_differ   both commands exit 0 and print different tables: shows
#                   that an option an expect_same case relies on is
#                   visible in the output at all

cmake_minimum_required(VERSION 3.20)

foreach(_var RM_DRIVER RM_SCAN MODEL WORK_DIR)
  if(NOT DEFINED ${_var})
    message(FATAL_ERROR "strict_numeric_args.cmake: -D${_var}=... is required")
  endif()
endforeach()
file(MAKE_DIRECTORY "${WORK_DIR}")
# A file left by an earlier run must not stand in for one this run fails
# to write.
file(REMOVE "${WORK_DIR}/sd_exp.gdat" "${WORK_DIR}/sd_int.gdat")

set_property(GLOBAL PROPERTY _rm_failures 0)
set_property(GLOBAL PROPERTY _rm_cases 0)
set_property(GLOBAL PROPERTY _rm_last_failed_case 0)

# Prints a failure; counts each case once however many checks it fails.
function(_rm_fail what)
  get_property(_case GLOBAL PROPERTY _rm_cases)
  get_property(_last GLOBAL PROPERTY _rm_last_failed_case)
  if(NOT _case EQUAL _last)
    get_property(_n GLOBAL PROPERTY _rm_failures)
    math(EXPR _n "${_n} + 1")
    set_property(GLOBAL PROPERTY _rm_failures ${_n})
    set_property(GLOBAL PROPERTY _rm_last_failed_case ${_case})
  endif()
  message("FAIL: ${what}")
endfunction()

function(_rm_count)
  get_property(_n GLOBAL PROPERTY _rm_cases)
  math(EXPR _n "${_n} + 1")
  set_property(GLOBAL PROPERTY _rm_cases ${_n})
endfunction()

# expect_refused(EXPECT <stderr substring> COMMAND <cmd> <args>...)
function(expect_refused)
  cmake_parse_arguments(PARSE_ARGV 0 A "" "EXPECT" "COMMAND")
  _rm_count()
  list(JOIN A_COMMAND " " _shown)
  execute_process(COMMAND ${A_COMMAND}
    RESULT_VARIABLE _rc OUTPUT_VARIABLE _out ERROR_VARIABLE _err TIMEOUT 60)
  if(_rc EQUAL 0)
    _rm_fail("[${_shown}] exited 0; expected a refusal naming the argument")
    return()
  endif()
  string(FIND "${_err}" "${A_EXPECT}" _pos)
  if(_pos EQUAL -1)
    string(STRIP "${_err}" _err)
    _rm_fail("[${_shown}] rc=${_rc}, stderr lacks \"${A_EXPECT}\"; got \"${_err}\"")
    return()
  endif()
  if(NOT _out STREQUAL "")
    _rm_fail("[${_shown}] refused but printed output first")
  endif()
endfunction()

# expect_same(A <cmd> <args>... B <cmd> <args>... [FILES <fileA> <fileB>])
# Both exit 0 with the same non-empty stdout (and, given FILES, the same
# contents in the two files they wrote).
function(expect_same)
  cmake_parse_arguments(PARSE_ARGV 0 X "" "" "A;B;FILES")
  _rm_count()
  list(JOIN X_A " " _shown_a)
  list(JOIN X_B " " _shown_b)
  execute_process(COMMAND ${X_A}
    RESULT_VARIABLE _rc_a OUTPUT_VARIABLE _out_a ERROR_VARIABLE _err_a TIMEOUT 120)
  execute_process(COMMAND ${X_B}
    RESULT_VARIABLE _rc_b OUTPUT_VARIABLE _out_b ERROR_VARIABLE _err_b TIMEOUT 120)
  if(NOT _rc_a EQUAL 0)
    string(STRIP "${_err_a}" _err_a)
    _rm_fail("[${_shown_a}] rc=${_rc_a}, expected 0: ${_err_a}")
    return()
  endif()
  if(NOT _rc_b EQUAL 0)
    string(STRIP "${_err_b}" _err_b)
    _rm_fail("[${_shown_b}] rc=${_rc_b}, expected 0: ${_err_b}")
    return()
  endif()
  if(_out_a STREQUAL "")
    _rm_fail("[${_shown_a}] printed nothing")
    return()
  endif()
  if(NOT _out_a STREQUAL _out_b)
    _rm_fail("[${_shown_a}] and [${_shown_b}] print different tables")
  endif()
  if(X_FILES)
    list(GET X_FILES 0 _fa)
    list(GET X_FILES 1 _fb)
    file(READ "${_fa}" _ca)
    file(READ "${_fb}" _cb)
    if(_ca STREQUAL "" OR NOT _ca STREQUAL _cb)
      _rm_fail("[${_shown_a}] and [${_shown_b}] write different ${_fa} / ${_fb}")
    endif()
  endif()
endfunction()

# expect_differ(A <cmd> <args>... B <cmd> <args>...)
function(expect_differ)
  cmake_parse_arguments(PARSE_ARGV 0 X "" "" "A;B")
  _rm_count()
  list(JOIN X_A " " _shown_a)
  list(JOIN X_B " " _shown_b)
  execute_process(COMMAND ${X_A}
    RESULT_VARIABLE _rc_a OUTPUT_VARIABLE _out_a ERROR_VARIABLE _err_a TIMEOUT 120)
  execute_process(COMMAND ${X_B}
    RESULT_VARIABLE _rc_b OUTPUT_VARIABLE _out_b ERROR_VARIABLE _err_b TIMEOUT 120)
  if(NOT _rc_a EQUAL 0 OR NOT _rc_b EQUAL 0)
    _rm_fail("[${_shown_a}] rc=${_rc_a} / [${_shown_b}] rc=${_rc_b}, expected 0 and 0")
    return()
  endif()
  if(_out_a STREQUAL _out_b)
    _rm_fail("[${_shown_a}] and [${_shown_b}] print the same table")
  endif()
endfunction()

set(D "${RM_DRIVER}")
set(S "${RM_SCAN}")
set(M "${MODEL}")
set(SCAN ${S} ${M} --param kp)

# ---------------------------------------------------------------- rm_driver
# Integers with trailing text, a fraction, or out of range.  On main every
# one of the trailing-text and fraction cases ran with exit 0.
expect_refused(EXPECT "rm_driver: n_steps requires an integer, got '4x' (trailing text 'x')"
  COMMAND ${D} ${M} 10 4x 7)
expect_refused(EXPECT "rm_driver: n_steps requires an integer, got '1e3x' (trailing text 'x')"
  COMMAND ${D} ${M} 10 1e3x 7)
expect_refused(EXPECT "rm_driver: n_steps requires an integer, got '2.5' (not a whole number)"
  COMMAND ${D} ${M} 10 2.5 7)
expect_refused(EXPECT "rm_driver: n_steps requires an integer, got '1e-1' (not a whole number)"
  COMMAND ${D} ${M} 10 1e-1 7)
# Rounds to 1.0 as a double; the decimal digits say it is not whole.
expect_refused(EXPECT "rm_driver: n_steps requires an integer, got '1.0000000000000001' (not a whole number)"
  COMMAND ${D} ${M} 10 1.0000000000000001 7)
expect_refused(EXPECT "rm_driver: n_steps requires an integer, got '3e9' (out of range)"
  COMMAND ${D} ${M} 10 3e9 7)
expect_refused(EXPECT "rm_driver: n_steps requires an integer, got '1e99999999999999999999' (out of range)"
  COMMAND ${D} ${M} 10 1e99999999999999999999 7)
# 2^64 + 1 as an exponent: an exponent read without saturating wraps to 1.
expect_refused(EXPECT "rm_driver: n_steps requires an integer, got '1e18446744073709551617' (out of range)"
  COMMAND ${D} ${M} 10 1e18446744073709551617 7)
expect_refused(EXPECT "rm_driver: n_steps requires an integer, got '1e' (not a number)"
  COMMAND ${D} ${M} 10 1e 7)
expect_refused(EXPECT "rm_driver: seed requires a non-negative integer, got '1.5' (not a whole number)"
  COMMAND ${D} ${M} 10 5 1.5)
expect_refused(EXPECT "rm_driver: seed requires a non-negative integer, got '7x' (trailing text 'x')"
  COMMAND ${D} ${M} 10 5 7x)
expect_refused(EXPECT "rm_driver: seed requires a non-negative integer, got '18446744073709551616' (out of range)"
  COMMAND ${D} ${M} 10 5 18446744073709551616)
expect_refused(EXPECT "rm_driver: seed requires a non-negative integer, got '0x10' (trailing text 'x10')"
  COMMAND ${D} ${M} 10 5 0x10)
# A negative seed reaches the seed parser rather than "unknown flag".
expect_refused(EXPECT "rm_driver: seed requires a non-negative integer, got '-1' (negative)"
  COMMAND ${D} ${M} 10 5 -1)
expect_refused(EXPECT "rm_driver: --reps requires an integer, got '1e3x' (trailing text 'x')"
  COMMAND ${D} ${M} 10 5 7 --reps 1e3x)
expect_refused(EXPECT "rm_driver: --reps requires an integer, got '2.5' (not a whole number)"
  COMMAND ${D} ${M} 10 5 7 --reps 2.5)
expect_refused(EXPECT "rm_driver: --reps requires an integer, got 'abc' (not a number)"
  COMMAND ${D} ${M} 10 5 7 --reps abc)
expect_refused(EXPECT "rm_driver: --threads requires an integer, got '2x' (trailing text 'x')"
  COMMAND ${D} ${M} 10 5 7 --reps 2 --threads 2x)

# Reals: trailing text, non-finite, hexadecimal, overflow, whitespace.
expect_refused(EXPECT "rm_driver: t_end requires a finite number, got '10x' (trailing text 'x')"
  COMMAND ${D} ${M} 10x 5 7)
expect_refused(EXPECT "rm_driver: t_end requires a finite number, got 'inf' (not a decimal number)"
  COMMAND ${D} ${M} inf 5 7)
expect_refused(EXPECT "rm_driver: t_end requires a finite number, got 'nan' (not a decimal number)"
  COMMAND ${D} ${M} nan 5 7)
expect_refused(EXPECT "rm_driver: t_end requires a finite number, got '0x10' (not a decimal number)"
  COMMAND ${D} ${M} 0x10 5 7)
expect_refused(EXPECT "rm_driver: t_end requires a finite number, got '1e999' (out of range)"
  COMMAND ${D} ${M} 1e999 5 7)
expect_refused(EXPECT "rm_driver: t_end requires a finite number, got ' 10' (not a decimal number)"
  COMMAND ${D} ${M} " 10" 5 7)
expect_refused(EXPECT "rm_driver: --t-start requires a finite number, got '0s' (trailing text 's')"
  COMMAND ${D} ${M} 10 5 7 --t-start 0s)
expect_refused(EXPECT "rm_driver: --t-start requires a finite number, got 'nan' (not a decimal number)"
  COMMAND ${D} ${M} 10 5 7 --t-start nan)

# ------------------------------------------------------------------ rm_scan
expect_refused(EXPECT "rm_scan: --values requires a finite number, got '2x' (trailing text 'x')"
  COMMAND ${SCAN} --values 0.001,2x --t-end 5)
expect_refused(EXPECT "rm_scan: --values requires a finite number, got 'inf' (not a decimal number)"
  COMMAND ${SCAN} --values 0.001,inf --t-end 5)
expect_refused(EXPECT "rm_scan: --values has an empty entry in '0.001, '"
  COMMAND ${SCAN} --values "0.001, " --t-end 5)
expect_refused(EXPECT "rm_scan: --min requires a finite number, got '1e-400' (out of range)"
  COMMAND ${SCAN} --min 1e-400 --max 2 --n-points 3 --t-end 5)
expect_refused(EXPECT "rm_scan: --min requires a finite number, got '1x' (trailing text 'x')"
  COMMAND ${SCAN} --min 1x --max 2 --n-points 3 --t-end 5)
expect_refused(EXPECT "rm_scan: --max requires a finite number, got '2y' (trailing text 'y')"
  COMMAND ${SCAN} --min 1 --max 2y --n-points 3 --t-end 5)
expect_refused(EXPECT "rm_scan: --n-points requires an integer, got '3x' (trailing text 'x')"
  COMMAND ${SCAN} --min 0.001 --max 0.006 --n-points 3x --t-end 10 --n-steps 100)
expect_refused(EXPECT "rm_scan: --n-points requires an integer, got '2.5' (not a whole number)"
  COMMAND ${SCAN} --min 0.001 --max 0.006 --n-points 2.5 --t-end 10)
expect_refused(EXPECT "rm_scan: --t-start requires a finite number, got '0z' (trailing text 'z')"
  COMMAND ${SCAN} --values 0.001 --t-start 0z --t-end 5)
expect_refused(EXPECT "rm_scan: --t-end requires a finite number, got '10s' (trailing text 's')"
  COMMAND ${SCAN} --values 0.001 --t-end 10s)
expect_refused(EXPECT "rm_scan: --t-end requires a finite number, got 'nan' (not a decimal number)"
  COMMAND ${SCAN} --values 0.001 --t-end nan)
expect_refused(EXPECT "rm_scan: --n-steps requires an integer, got '1e2x' (trailing text 'x')"
  COMMAND ${SCAN} --values 0.001 --t-end 5 --n-steps 1e2x)
expect_refused(EXPECT "rm_scan: --n-steps requires an integer, got '0.5' (not a whole number)"
  COMMAND ${SCAN} --values 0.001 --t-end 5 --n-steps 0.5)
# On main `--seed -1` wrapped to 18446744073709551615 and ran.
expect_refused(EXPECT "rm_scan: --seed requires a non-negative integer, got '-1' (negative)"
  COMMAND ${SCAN} --values 0.001 --t-end 5 --seed -1)
expect_refused(EXPECT "rm_scan: --seed requires a non-negative integer, got '5.5' (not a whole number)"
  COMMAND ${SCAN} --values 0.001 --t-end 5 --seed 5.5)
expect_refused(EXPECT "rm_scan: --reset-conc requires an integer, got '1x' (trailing text 'x')"
  COMMAND ${SCAN} --values 0.001 --t-end 5 --reset-conc 1x)
# The usage says 0|1; any other integer used to count as 1.
expect_refused(EXPECT "rm_scan: --reset-conc must be 0 or 1 (got 2)"
  COMMAND ${SCAN} --values 0.001 --t-end 5 --reset-conc 2)

# ------------------------------------------------- accepted spellings agree
# The issue's case: `--reps 1e3` must be 1000 replicates, not 1 with SD 0.
# 2e1 against 20 keeps it quick; the SD file must match too.
expect_same(
  A ${D} ${M} 10 5 7 --reps 2e1 --threads 2 --sd-out ${WORK_DIR}/sd_exp.gdat
  B ${D} ${M} 10 5 7 --reps 20 --threads 2 --sd-out ${WORK_DIR}/sd_int.gdat
  FILES ${WORK_DIR}/sd_exp.gdat ${WORK_DIR}/sd_int.gdat)
expect_same(
  A ${D} ${M} 1e1 1e1 7e0 --t-start 0.0e0
  B ${D} ${M} 10 10 7)
expect_same(
  A ${D} ${M} 10 5.0 +7 --reps 3.0 --threads 1E0
  B ${D} ${M} 10 5 7 --reps 3 --threads 1)
# Seeds above 2^53 are exact in digits.
expect_same(
  A ${D} ${M} 10 5 18446744073709551615
  B ${D} ${M} 10 5 18446744073709551615.0)
# rm_scan prints only the endpoint of each point, so --n-steps (and
# --threads) do not show in its table; the refusals above cover them.
expect_same(
  A ${SCAN} --min 1e-3 --max 6e-3 --n-points 3e0 --t-end 1e1 --n-steps 1e2 --seed 7e0
            --reset-conc 0e0
  B ${SCAN} --min 0.001 --max 0.006 --n-points 3 --t-end 10 --n-steps 100 --seed 7
            --reset-conc 0)
# --reset-conc shows in the table of a two-point scan ...
expect_differ(
  A ${SCAN} --values 0.001,0.0025 --t-end 5 --reset-conc 0
  B ${SCAN} --values 0.001,0.0025 --t-end 5 --reset-conc 1)
# ... so these two cases do test how it is read.
expect_same(
  A ${SCAN} --values 1e-3,2.5e-3 --t-end 5 --reset-conc 1.0
  B ${SCAN} --values 0.001,0.0025 --t-end 5 --reset-conc 1)
# A zero mantissa stays zero under any exponent, and -0 is 0.
expect_same(
  A ${SCAN} --values 0.001,0.0025 --t-end 5 --seed -0 --reset-conc 0e99999999999999999999
  B ${SCAN} --values 0.001,0.0025 --t-end 5 --seed 0 --reset-conc 0)
# Spaces around a --values entry are dropped.
expect_same(
  A ${SCAN} --values " 1e-3, 2.5e-3 " --t-end 5
  B ${SCAN} --values 0.001,0.0025 --t-end 5)

get_property(_n_fail GLOBAL PROPERTY _rm_failures)
get_property(_cases GLOBAL PROPERTY _rm_cases)
if(_n_fail GREATER 0)
  message(FATAL_ERROR "strict_numeric_args: ${_n_fail} of ${_cases} cases failed")
endif()
message("strict_numeric_args: all ${_cases} cases passed")
