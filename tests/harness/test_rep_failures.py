#!/usr/bin/env python3
"""A crashing rm_driver fails the parity harnesses (issue #221).

The feature_coverage benchmark is the CI correctness gate.  It used to drop
any RM rep that exited nonzero, died on a signal or timed out, score the
model on the reps that were left, and count a model with no reps left as
"other", which neither the exit status nor the CI step looked at.  A
segfault on every seed came out `TOTAL: 0 PASS / 0 FAIL / 1 other`, exit 0;
a segfault on the odd seeds came out PASS on the even ones.  benchmark_full
(and basicmodels through it) and benchmark_validate filed the same crash as a
TIMEOUT and exited 0.

The runners and tests/bng_oracle/check.py also scored only what a run
printed: the rows it had, at the times it printed them, the columns whose
names matched the reference's, and values that compare against a threshold
(a NaN compares false against every one).  A trajectory cut short or off
the time grid, output whose observables matched no reference column, and a
NaN all passed.

These tests put stand-in drivers in RM_DRIVER's place: POSIX sh scripts that
die on a signal, exit 1 or 134, sleep, print a header and no rows or a
cut-short trajectory, or replay a vendored reference mean as a trajectory,
as it is or with its observables renamed, its rows off the time grid, or a
NaN in it.  The replay passes
the comparison exactly, so a run that wraps it and dies on odd seeds is a
pass on the surviving reps and a failure only if the harness counts the
crashes.  Each harness then runs end to end as CI or a user runs it, into a
scratch report: nothing is written to the repo.  The crashing stand-ins
die on SIGKILL, which leaves no crash report behind (macOS files one for
every SIGSEGV).

Pure stdlib, no rm_driver; POSIX only (the stand-ins are sh scripts and a
signal is a negative return code), so tests/CMakeLists.txt registers it off
Windows.  Runs under pytest too.

Usage:
    python3 tests/harness/test_rep_failures.py
"""

from __future__ import annotations

import atexit
import os
import shlex
import shutil
import subprocess
import sys
import tempfile
import traceback

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
HARNESS = os.path.join(REPO_ROOT, "harness")
sys.path.insert(0, HARNESS)

FC_SUITE = os.path.join(REPO_ROOT, "tests", "models", "feature_coverage")
FC_MODEL = "combo_addbond_connected"  # NFsim is its verdict reference
FC_XML = os.path.join(FC_SUITE, "xml", f"{FC_MODEL}.xml")
# NFsim is its verdict reference too, and it declares no invariant, which
# would catch a missing column on its own.
FC_NO_INVARIANTS = "combo_multimol_unimol"
CORPUS_MODEL = "A_plus_A"  # in tests/reference/nfsim, smoke tier
BASIC_MODEL = "r01"  # in tests/reference/basicmodels
ORACLE_MODEL = "arrhenius_formula"  # in tests/bng_oracle


def fc_ref(model: str) -> str:
    return os.path.join(FC_SUITE, "reference", "nfsim", f"{model}.mean.tsv")


CORPUS_REF = os.path.join(REPO_ROOT, "tests", "reference", "nfsim", "ensemble", "A_plus_A.mean.tsv")
ORACLE_REF = os.path.join(REPO_ROOT, "tests", "bng_oracle", "reference", f"{ORACLE_MODEL}.mean.tsv")

_SCRATCH = tempfile.mkdtemp(prefix="rm-rep-failures-")
atexit.register(shutil.rmtree, _SCRATCH, ignore_errors=True)


def stand_in(name: str, body: str) -> str:
    """An executable sh script in the scratch dir; $4 is the seed."""
    path = os.path.join(_SCRATCH, f"{name}.sh")
    with open(path, "w") as f:
        f.write("#!/bin/sh\n" + body + "\n")
    os.chmod(path, 0o755)
    return path


def replay(
    name: str,
    mean_tsv: str,
    rename: bool = False,
    nan_row: int | None = None,
    garbage_row: int | None = None,
    short_last_row: bool = False,
    off_grid: float = 0.0,
    all_at_end: bool = False,
) -> str:
    """A driver that prints a reference mean as an rm_driver trajectory.

    rename: prefix every observable with X_, so none matches the reference.
    nan_row, garbage_row: print nan, or a word, for the first observable on
    that row.  short_last_row: leave the last value off the last row.
    off_grid: move every row but the first and last this much later in time
    and double its values, which only a comparison of those rows would see.
    all_at_end: print every row at the last time."""
    with open(mean_tsv) as f:
        lines = [line.rstrip("\n") for line in f if line.strip()]
    header = lines[0].split("\t")
    if rename:
        header = header[:1] + ["X_" + h for h in header[1:]]
    rows = [line.split("\t") for line in lines[1:]]
    if nan_row is not None:
        rows[nan_row][1] = "nan"
    if garbage_row is not None:
        rows[garbage_row][1] = "garbage"
    if short_last_row:
        rows[-1] = rows[-1][:-1]
    if off_grid:
        for row in rows[1:-1]:
            row[:] = [repr(float(row[0]) + off_grid)] + [repr(2 * float(v)) for v in row[1:]]
    if all_at_end:
        for row in rows:
            row[0] = rows[-1][0]
    gdat = os.path.join(_SCRATCH, f"{name}.gdat")
    with open(gdat, "w") as g:
        g.write("# " + "\t".join(header) + "\n")
        g.writelines("\t".join(row) + "\n" for row in rows)
    return stand_in(name, f"cat {shlex.quote(gdat)}")


REPLAY = replay("replay", fc_ref(FC_MODEL))
RENAMED = replay("renamed", fc_ref(FC_NO_INVARIANTS), rename=True)
NAN = replay("nan", fc_ref(FC_MODEL), nan_row=1)  # A_total at t = 2
GARBAGE = replay("garbage", fc_ref(FC_MODEL), garbage_row=1)
SHORT_ROW = replay("short_row", fc_ref(FC_MODEL), short_last_row=True)
CORPUS_RENAMED = replay("corpus_renamed", CORPUS_REF, rename=True)
# Off the grid by more than check_trajectory allows (1e-12 * max(1, t_end)).
# The 5e-6 and 5e-5 shifts are also more than the comparisons match times to
# (round(t, 6); 1e-9 * t_end), so on main those rows met no reference time;
# the 1e-9 shift is not, and checks only check_trajectory.
OFF_GRID = replay("off_grid", fc_ref(FC_MODEL), off_grid=1e-9)  # t_end 200
CORPUS_REPLAY = replay("corpus_replay", CORPUS_REF)
OFF_GRID_CORPUS = replay("off_grid_corpus", CORPUS_REF, off_grid=5e-6)  # t_end 10
OFF_GRID_NO_INVARIANTS = replay("off_grid_ni", fc_ref(FC_NO_INVARIANTS), off_grid=5e-5)
ALL_AT_END = replay("all_at_end", fc_ref(FC_MODEL), all_at_end=True)
ORACLE_RENAMED = replay("oracle_renamed", ORACLE_REF, rename=True)
ORACLE_NAN = replay("oracle_nan", ORACLE_REF, nan_row=2)
KILL = stand_in("kill", "kill -KILL $$")
KILL_ODD = stand_in(
    "kill_odd",
    f'if [ $(($4 % 2)) -eq 1 ]; then kill -KILL $$; fi\nexec {shlex.quote(REPLAY)} "$@"',
)
EXIT1 = stand_in("exit1", 'echo "ERROR: stand-in refusal" >&2\nexit 1')
# An abort message with bytes that are not UTF-8, and bash's status for SIGABRT.
BAD_BYTES = stand_in("bad_bytes", "printf 'assert failed: \\377\\376\\n' >&2\nexit 134")
# exec, so the timeout's kill reaches the process holding the pipes.
SLEEP = stand_in("sleep", "exec sleep 30")
SLEEP_ODD = stand_in(
    "sleep_odd",
    f'if [ $(($4 % 2)) -eq 1 ]; then exec sleep 30; fi\nexec {shlex.quote(REPLAY)} "$@"',
)
HEADER_ONLY = stand_in("header_only", "printf '# time\\tA_total\\n'")
# The first 3 of the 101 rows: a run cut short that still exits 0.
TRUNCATED = stand_in("truncated", f'{shlex.quote(REPLAY)} "$@" | head -n 4')


class Skip(Exception):
    """A test this interpreter cannot run."""


def needs_python_310(what: str) -> None:
    """benchmark_full.py calls zip(strict=...), which is Python 3.10+, like
    the rest of the harness (pyproject.toml targets py310).  ctest can pick
    an older interpreter, such as the Python 3.9 Xcode ships on macOS."""
    if sys.version_info >= (3, 10):  # noqa: UP036 -- ctest may run an older python3
        return
    reason = f"{what} needs Python 3.10+, this is {sys.version.split()[0]}"
    if "pytest" in sys.modules:
        import pytest

        pytest.skip(reason)
    raise Skip(reason)


def run(script: str, driver: str, *args: str, path: str | None = None) -> tuple[int, str]:
    """Run a harness script with `driver` as RM_DRIVER; (exit status, stdout+stderr)."""
    env = {**os.environ, "RM_DRIVER": driver}
    if path is not None:
        env["PATH"] = path + os.pathsep + env.get("PATH", "")
    proc = subprocess.run(
        [sys.executable, os.path.join(HARNESS, script), *args],
        capture_output=True,
        text=True,
        env=env,
        cwd=_SCRATCH,
        timeout=600,
    )
    return proc.returncode, proc.stdout + proc.stderr


def run_fc(driver: str, reps: int = 6, model: str = FC_MODEL) -> tuple[int, str, str]:
    """feature_coverage on one model.  --no-verify-manifest: a developer's
    edit to an unrelated reference must not fail these tests."""
    report = os.path.join(_SCRATCH, "fc_report.md")
    if os.path.exists(report):
        os.remove(report)
    rc, out = run(
        "benchmark_feature_coverage.py",
        driver,
        model,
        "--reps",
        str(reps),
        "--no-verify-manifest",
        "--output",
        report,
    )
    text = open(report).read() if os.path.exists(report) else ""
    return rc, out, text


# ---------------------------------------------------------------------------
# benchmark_feature_coverage.py, end to end
# ---------------------------------------------------------------------------


def test_fc_replay_driver_passes() -> None:
    """The control: the replayed reference mean is a PASS, so the failures
    below come from the crashes and not from the stand-in's numbers."""
    rc, out, _ = run_fc(REPLAY)
    assert "TOTAL: 1 PASS / 0 FAIL / 0 other" in out, out[-2000:]
    assert rc == 0, (rc, out[-2000:])


def test_fc_crash_on_odd_seeds_fails_the_model() -> None:
    """Seeds 43, 45, 47 die on a signal; 42, 44, 46 replay a passing
    trajectory.  Before the fix: `RM: 3/6 OK, tz=0.00->PASS`, TOTAL 1 PASS,
    exit 0."""
    rc, out, report = run_fc(KILL_ODD)
    assert "TOTAL: 0 PASS / 1 FAIL / 0 other" in out, out[-2000:]
    assert rc == 1, (rc, out[-2000:])
    for seed in (43, 45, 47):
        assert f"seed {seed}: killed by SIGKILL" in out, out[-2000:]
        assert f"seed {seed}: killed by SIGKILL" in report, report
    # The even seeds ran the replay: never a crash or an exit status.  (On
    # a machine loaded hard enough, one can still run out the harness's
    # 30 s and be listed as a timeout, which is a failure too.)
    for seed in (42, 44, 46):
        for wrong in (f"seed {seed}: killed", f"seed {seed}: exit"):
            assert wrong not in out, out[-2000:]
    assert "RM reps failed" in report, report


def test_fc_crash_on_every_seed_fails_the_model() -> None:
    """Before the fix: verdict ERROR, `TOTAL: 0 PASS / 0 FAIL / 1 other`, exit 0."""
    rc, out, report = run_fc(KILL)
    assert "TOTAL: 0 PASS / 1 FAIL / 0 other" in out, out[-2000:]
    assert rc == 1, (rc, out[-2000:])
    assert f"FAIL: {FC_MODEL} (6 of 6 RM reps failed" in out, out[-2000:]
    assert f"### {FC_MODEL} — FAIL" in report, report


def test_fc_nonzero_exit_fails_with_stderr_tail() -> None:
    rc, out, report = run_fc(EXIT1)
    assert "TOTAL: 0 PASS / 1 FAIL / 0 other" in out, out[-2000:]
    assert rc == 1, (rc, out[-2000:])
    assert "seed 42: exit 1; stderr: ERROR: stand-in refusal" in report, report


def test_fc_truncated_trajectory_fails() -> None:
    """Exit 0 with the first 3 of 101 rows.  Before the fix it scored those
    3 rows, `tz=0.00->PASS`, exit 0; so did a driver asked for t_end 0."""
    rc, out, report = run_fc(TRUNCATED)
    assert "TOTAL: 0 PASS / 1 FAIL / 0 other" in out, out[-2000:]
    assert rc == 1, (rc, out[-2000:])
    assert "seed 42: exit 0 with 3 trajectory rows of 101" in report, report


def test_fc_undecodable_stderr_fails_the_model_not_the_run() -> None:
    """Bytes that are not UTF-8 on stderr: the rep is a FAIL with its exit
    status, and the run still reaches its TOTAL line and report."""
    rc, out, report = run_fc(BAD_BYTES)
    assert "TOTAL: 0 PASS / 1 FAIL / 0 other" in out, out[-2000:]
    assert rc == 1, (rc, out[-2000:])
    assert "seed 42: exit 134; stderr: assert failed: \ufffd\ufffd" in report, report


def test_fc_nan_fails() -> None:
    """A NaN compares false against every threshold.  Before the fix the
    run died in statistics.stdev with no report (Python 3.10+), or passed."""
    rc, out, report = run_fc(NAN)
    assert "TOTAL: 0 PASS / 1 FAIL / 0 other" in out, out[-2000:]
    assert rc == 1, (rc, out[-2000:])
    assert "seed 42: exit 0 with nan in A_total at t=2" in report, report


def test_fc_rows_off_the_time_grid_fail() -> None:
    """The comparison matches RM's rows to the reference's by round(t, 6),
    so rows 5e-5 off the grid, at double the values, matched only t = 0 and
    t_end.  Before the fix: `RM: 4/4 OK, tz=0.00->PASS`, exit 0."""
    rc, out, report = run_fc(OFF_GRID_NO_INVARIANTS, reps=4, model=FC_NO_INVARIANTS)
    assert "TOTAL: 0 PASS / 1 FAIL / 0 other" in out, out[-2000:]
    assert rc == 1, (rc, out[-2000:])
    assert "seed 42: exit 0 with a row at t=1.00005 where the grid has t=1" in report, report


def test_fc_timed_out_rep_fails_the_model() -> None:
    """Odd seeds hang past the timeout, even seeds replay a passing
    trajectory.  Before the fix the timed-out reps were dropped and the
    model PASSed on the others."""
    import contextlib
    import io

    import benchmark_feature_coverage as fc

    saved = (fc.tier_timeout, fc.RM_DRIVER, sys.argv)
    fc.tier_timeout = lambda model: 2
    fc.RM_DRIVER = SLEEP_ODD
    sys.argv = ["benchmark_feature_coverage.py", FC_MODEL, "--reps", "4", "--no-verify-manifest"]
    sys.argv += ["--output", os.path.join(_SCRATCH, "timeout.md")]
    out = io.StringIO()
    try:
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):
            fc.main()
    except SystemExit as exc:
        code = exc.code
    else:
        code = None
    finally:
        fc.tier_timeout, fc.RM_DRIVER, sys.argv = saved
    text = out.getvalue()
    assert "TOTAL: 0 PASS / 1 FAIL / 0 other" in text, text[-2000:]
    assert code == 1, (code, text[-2000:])
    for seed in (43, 45):
        assert f"seed {seed}: timed out after 2 s" in text, text[-2000:]


def test_fc_unmatched_columns_fail() -> None:
    """The comparison scores the columns whose names match the reference's.
    Before the fix, output with every observable renamed scored nothing:
    `tz=0.00->PASS`, exit 0."""
    rc, out, report = run_fc(RENAMED, reps=2, model=FC_NO_INVARIANTS)
    assert "TOTAL: 0 PASS / 1 FAIL / 0 other" in out, out[-2000:]
    assert rc == 1, (rc, out[-2000:])
    why = "NFsim: RM output has no column for 5 of 5 reference observables: A_inactive"
    assert f"FAIL: {FC_NO_INVARIANTS} ({why}" in out, out[-2000:]
    assert "- vs NFsim: RM output has no column for 5 of 5" in report, report


def test_fc_reps_below_1_exits_2() -> None:
    """--reps 0 used to score nothing and report the model as "other", exit 0."""
    rc, out, _ = run_fc(REPLAY, reps=0)
    assert rc == 2, (rc, out[-2000:])
    assert "--reps must be at least 1" in out, out[-2000:]


def test_fc_unknown_model_name_exits_2() -> None:
    """A misspelled name used to be dropped without a word: with a valid
    name beside it the run passed on that one, exit 0."""
    rc, out = run(
        "benchmark_feature_coverage.py",
        REPLAY,
        FC_MODEL,
        "combo_addbond_conected",
        "--reps",
        "2",
        "--no-verify-manifest",
        "--output",
        os.path.join(_SCRATCH, "fc_unknown.md"),
    )
    assert rc == 2, (rc, out[-2000:])
    assert "no model named combo_addbond_conected" in out, out[-2000:]


def test_fc_driver_named_on_path_runs() -> None:
    """RM_DRIVER may be a bare command name found on PATH, as subprocess
    runs it; the missing-driver check must not refuse it.  The stand-in is
    in its own directory, not the one the harness runs in."""
    bindir = os.path.join(_SCRATCH, "bin")
    os.makedirs(bindir, exist_ok=True)
    name = "rm_driver_on_path"
    shutil.copy(REPLAY, os.path.join(bindir, name))
    report = os.path.join(_SCRATCH, "fc_path.md")
    rc, out = run(
        "benchmark_feature_coverage.py",
        name,
        FC_MODEL,
        "--reps",
        "2",
        "--no-verify-manifest",
        "--output",
        report,
        path=bindir,
    )
    assert "TOTAL: 1 PASS / 0 FAIL / 0 other" in out, out[-2000:]
    assert rc == 0, (rc, out[-2000:])


def test_fc_missing_driver_exits_2() -> None:
    rc, out, _ = run_fc(os.path.join(_SCRATCH, "no_such_driver"))
    assert rc == 2, (rc, out[-2000:])
    assert "no executable rm_driver" in out, out[-2000:]


def test_fc_missing_reference_fails_the_run() -> None:
    """A model with no verdict reference tested nothing: NO_REF, exit 1.
    Before the fix it was "other" and the run exited 0."""
    import contextlib
    import io

    import benchmark_feature_coverage as fc

    saved = (fc.NFSIM_DIR, fc.NFSIM, fc.RM_DRIVER, sys.argv)
    fc.NFSIM_DIR = os.path.join(_SCRATCH, "empty_nfsim_refs")
    fc.NFSIM = ""  # nothing to regenerate the reference with
    fc.RM_DRIVER = REPLAY
    sys.argv = ["benchmark_feature_coverage.py", FC_MODEL, "--reps", "2", "--no-verify-manifest"]
    sys.argv += ["--output", os.path.join(_SCRATCH, "noref.md")]
    out = io.StringIO()
    try:
        with contextlib.redirect_stdout(out):
            fc.main()
    except SystemExit as exc:
        code = exc.code
    else:
        code = None
    finally:
        fc.NFSIM_DIR, fc.NFSIM, fc.RM_DRIVER, sys.argv = saved
    text = out.getvalue()
    assert "TOTAL: 0 PASS / 0 FAIL / 1 other" in text, text[-2000:]
    assert f"NO_REF: {FC_MODEL} (no verdict reference)" in text, text[-2000:]
    assert code == 1, (code, text[-2000:])


def test_fc_no_models_exits_2() -> None:
    """A run that selects no model used to print `TOTAL: 0 PASS / 0 FAIL /
    0 other` and exit 0, which the CI step passed."""
    import contextlib
    import io

    import benchmark_feature_coverage as fc

    empty = os.path.join(_SCRATCH, "empty_suite")
    os.makedirs(empty, exist_ok=True)
    saved = (fc.SUITE_DIR, fc.RM_DRIVER, sys.argv)
    fc.SUITE_DIR = empty
    fc.RM_DRIVER = REPLAY
    sys.argv = ["benchmark_feature_coverage.py", "--no-verify-manifest"]
    sys.argv += ["--output", os.path.join(_SCRATCH, "none.md")]
    err = io.StringIO()
    try:
        with contextlib.redirect_stderr(err), contextlib.redirect_stdout(io.StringIO()):
            fc.main()
    except SystemExit as exc:
        code = exc.code
    else:
        code = None
    finally:
        fc.SUITE_DIR, fc.RM_DRIVER, sys.argv = saved
    assert code == 2, (code, err.getvalue())
    assert "no models selected" in err.getvalue(), err.getvalue()


def ci_feature_coverage_step() -> str:
    """The script of ci.yml's "Run feature_coverage benchmark" step."""
    with open(os.path.join(REPO_ROOT, ".github", "workflows", "ci.yml")) as f:
        lines = f.read().splitlines()
    start = lines.index("      - name: Run feature_coverage benchmark")
    assert lines[start + 1] == "        run: |", lines[start + 1]
    body = []
    for line in lines[start + 2 :]:
        if line.strip() and not line.startswith(" " * 10):
            break
        body.append(line[10:])
    return "\n".join(body)


def test_ci_step_fails_on_the_runner_exit_status() -> None:
    """The CI step piped the runner into tee under GitHub's default
    `bash -e`, which drops the runner's exit status, and read only the
    FAIL count.  It must fail on the exit status alone."""
    step = ci_feature_coverage_step()
    runner = "python3 harness/benchmark_feature_coverage.py --reps 10"
    assert runner in step, step
    os.makedirs(os.path.join(_SCRATCH, "build"), exist_ok=True)
    for total, rc, want in [
        ("TOTAL: 90 PASS / 0 FAIL / 0 other", 0, 0),
        ("TOTAL: 89 PASS / 0 FAIL / 1 other", 1, 1),  # an untested model
        ("TOTAL: 89 PASS / 1 FAIL / 0 other", 1, 1),
        ("TOTAL: 89 PASS / 1 FAIL / 0 other", 0, 1),
        ("Traceback (most recent call last):", 0, 1),  # no TOTAL line
    ]:
        script = step.replace(runner, f"(echo {shlex.quote(total)}; exit {rc})")
        proc = subprocess.run(
            ["bash", "-e", "-c", script], capture_output=True, text=True, cwd=_SCRATCH
        )
        assert (proc.returncode != 0) == bool(want), (total, rc, proc.stdout, proc.stderr)


# ---------------------------------------------------------------------------
# benchmark_feature_coverage.py, one rep and the tally
# ---------------------------------------------------------------------------


def fc_rep(driver: str, timeout: float = 30):
    import benchmark_feature_coverage as fc

    saved = fc.RM_DRIVER
    fc.RM_DRIVER = driver
    try:
        return fc.run_rm_rep(FC_XML, 200, 100, 7, [], timeout)
    finally:
        fc.RM_DRIVER = saved


def test_fc_rep_reports_why() -> None:
    from _rep_failure import RepFailure

    cases = [
        (KILL, "killed by SIGKILL", False),
        (EXIT1, "exit 1", False),
        (HEADER_ONLY, "exit 0 with 0 trajectory rows of 101", False),
        (TRUNCATED, "exit 0 with 3 trajectory rows of 101", False),
        (NAN, "exit 0 with nan in A_total at t=2", False),
        (SHORT_ROW, "exit 0 with 6 values on the row at t=200, under 7 columns", False),
        # This parser skips a row it cannot read; the row count catches it.
        (GARBAGE, "exit 0 with 100 trajectory rows of 101", False),
        (OFF_GRID, "exit 0 with a row at t=2.000000001 where the grid has t=2", False),
        (ALL_AT_END, "exit 0 with a row at t=200 where the grid has t=0", False),
        (BAD_BYTES, "exit 134", False),
        (stand_in("silent", "exit 0"), "exit 0 with no output", False),
        (os.path.join(_SCRATCH, "no_such_driver"), "could not run", False),
    ]
    for driver, reason, timed_out in cases:
        rep = fc_rep(driver)
        assert isinstance(rep, RepFailure), (driver, rep)
        assert rep.seed == 7 and rep.reason.startswith(reason), (driver, rep)
        assert rep.timed_out is timed_out, (driver, rep)
    rep = fc_rep(EXIT1)
    assert rep.stderr == "ERROR: stand-in refusal", rep

    rep = fc_rep(SLEEP, timeout=0.5)
    assert isinstance(rep, RepFailure), rep
    assert rep.timed_out and rep.reason == "timed out after 0.5 s", rep

    # Asked for t_end 100, the replay prints 101 rows up to 200.
    import benchmark_feature_coverage as fc

    saved = fc.RM_DRIVER
    fc.RM_DRIVER = REPLAY
    try:
        rep = fc.run_rm_rep(FC_XML, 100, 100, 7, [], 30)
    finally:
        fc.RM_DRIVER = saved
    assert isinstance(rep, RepFailure), rep
    assert rep.reason == "exit 0 with a trajectory that ends at t=200, not 100", rep

    rep = fc_rep(REPLAY)
    assert not isinstance(rep, RepFailure), rep
    headers, rows, _stderr, _wall = rep
    assert headers[0] == "time" and len(rows) == 101, (headers, len(rows))


def test_exit_reason() -> None:
    """A signal is a negative return code; no stand-in has to raise SIGSEGV,
    which would leave a macOS crash report behind on every run."""
    import signal

    from _rep_failure import exit_reason

    assert exit_reason(-signal.SIGSEGV) == "killed by SIGSEGV"
    assert exit_reason(-signal.SIGABRT) == "killed by SIGABRT"
    assert exit_reason(-200) == "killed by signal 200"
    assert exit_reason(1) == "exit 1"
    assert exit_reason(134) == "exit 134"


def test_check_trajectory_takes_real_grids() -> None:
    """rm_driver labels row i as t_start + i * dt with dt = t_end / n_steps and
    prints 17 digits, so a label can differ from i * t_end / n_steps in the last
    bits (3 * (10 / 100) is 0.30000000000000004).  The grid check must take
    every such trajectory, on the grids the corpora use and on a sweep of
    others, and still name an offset that 12 digits would not show."""
    from _rep_failure import check_trajectory

    grids = [(10, 100), (0.94, 12), (126, 20), (5000, 10), (4000, 40), (10, 10000)]
    grids += [(t, n) for t in (0.94, 1, 3, 7, 10, 126, 200, 5000) for n in range(1, 121)]
    for t_end, n_steps in grids:
        dt = t_end / n_steps
        rows = [[float(f"{0.0 + i * dt:.17g}"), 1.0] for i in range(n_steps + 1)]
        rep = check_trajectory(1, rows, str(t_end), str(n_steps), ["time", "A"])
        assert rep is None, (t_end, n_steps, rep)

    rows = [[i * 2.0, 1.0] for i in range(101)]
    rows[50][0] += 3e-10
    rep = check_trajectory(1, rows, "200", "100", ["time", "A"])
    assert rep.reason == "exit 0 with a row at t=100.0000000003 where the grid has t=100.0", rep
    rows[50][0] = 100.0
    rows[-1][0] += 3e-10
    rep = check_trajectory(1, rows, "200", "100", ["time", "A"])
    assert rep.reason == "exit 0 with a trajectory that ends at t=200.0000000003, not 200.0", rep
    rep = check_trajectory(1, [[0, 1], [617283.5, 1], [1234567.001, 1]], "1234567", "2", ["t", "A"])
    assert rep.reason == "exit 0 with a trajectory that ends at t=1234567.001, not 1234567", rep


def test_check_columns() -> None:
    from _rep_failure import check_columns

    assert check_columns(["time", "A", "B", "f"], ["time", "B", "A"]) is None
    assert check_columns(["time", "A"], ["time", "A", "B", "C"]) == (
        "RM output has no column for 2 of 3 reference observables: B, C"
    )
    many = ["time"] + [f"O{i}" for i in range(8)]
    assert check_columns(["time"], many).endswith(": O0, O1, O2, O3, O4, 3 more"), many
    assert check_columns(["time", "A"], ["time"]) == "the reference has no observable columns"


def test_fc_untested_models_fail_the_run() -> None:
    """ERROR (no XML) and NO_REF (no verdict reference) tested nothing, so
    the run fails on them; SKIP and REF_ONLY are what the run asked for."""
    import benchmark_feature_coverage as fc

    def results(*verdicts):
        return [{"model": f"m{i}", "verdict": v} for i, v in enumerate(verdicts)]

    assert fc.tally(results("PASS", "SKIP", "REF_ONLY"))[3] == []
    for verdict in ("FAIL", "ERROR", "NO_REF"):
        n_pass, n_fail, n_other, bad = fc.tally(results("PASS", verdict))
        assert [r["verdict"] for r in bad] == [verdict], (verdict, bad)
        assert (n_pass, n_fail, n_other) == (1, verdict == "FAIL", verdict != "FAIL"), verdict


# ---------------------------------------------------------------------------
# benchmark_full.py, basicmodels.py, benchmark_validate.py
# ---------------------------------------------------------------------------


def test_full_crash_is_a_fail_not_a_timeout() -> None:
    """Before the fix: the model was a TIMEOUT and the run exited 0."""
    rc, out, report = run_full(KILL)
    assert "PASS: 0  FAIL: 1  TIMEOUT: 0  SKIP: 0" in out, out[-2000:]
    assert rc == 1, (rc, out[-2000:])
    assert "seed 42: killed by SIGKILL" in out, out[-2000:]
    assert "2/2 reps failed, seed 42: killed by SIGKILL | FAIL |" in report, report


def test_full_unmatched_columns_fail() -> None:
    """Before the fix: NO_MATCH, counted as SKIP, exit 0."""
    rc, out, report = run_full(CORPUS_RENAMED)
    assert "PASS: 0  FAIL: 1  TIMEOUT: 0  SKIP: 0" in out, out[-2000:]
    assert rc == 1, (rc, out[-2000:])
    why = "RM output has no column for 2 of 2 reference observables: A_1, AA_1"
    assert f"{CORPUS_MODEL}: {why}" in out, out[-2000:]
    assert f"| {why} | FAIL |" in report, report


def test_full_rows_off_the_time_grid_fail() -> None:
    """Rows off the time grid are a failed rep.  Before the fix only t = 0
    and t_end were matched to the reference; this model's time integral
    still came out FAIL, but the run exited 0."""
    rc, out, report = run_full(OFF_GRID_CORPUS)
    assert "PASS: 0  FAIL: 1  TIMEOUT: 0  SKIP: 0" in out, out[-2000:]
    assert rc == 1, (rc, out[-2000:])
    assert "seed 42: exit 0 with a row at t=0.100005 where the grid has t=0.1" in out, out[-2000:]


def test_full_refuses_to_start_on_nothing_to_test() -> None:
    """--reps 0 used to file the model as a TIMEOUT, a misspelled model name
    as a SKIP, and a tier with no model in the corpus as nothing at all, each
    with exit 0; a driver missing or named on PATH exited 1."""
    needs_python_310("benchmark_full.py")
    report = ["--no-verify-manifest", "--output", os.path.join(_SCRATCH, "start.md")]
    rc, out = run("benchmark_full.py", REPLAY, CORPUS_MODEL, "--reps", "0", *report)
    assert rc == 2 and "--reps must be at least 1" in out, (rc, out[-2000:])
    rc, out = run("benchmark_full.py", REPLAY, "A_plus_AA", *report)
    assert rc == 2 and "A_plus_AA" in out and "not in" in out, (rc, out[-2000:])
    missing = os.path.join(_SCRATCH, "no_such_driver")
    rc, out = run("benchmark_full.py", missing, CORPUS_MODEL, *report)
    assert rc == 2 and "no executable rm_driver" in out, (rc, out[-2000:])
    # The smoke tier lists nfsim-corpus models only.
    basic = os.path.join(REPO_ROOT, "tests", "reference", "basicmodels")
    rc, out = run("benchmark_full.py", REPLAY, "--ref-dir", basic, "--tier", "smoke", *report)
    assert rc == 2 and "no models selected" in out, (rc, out[-2000:])


def test_basicmodels_batch_takes_the_ids_it_has() -> None:
    """The corpus has no r27 or r28.  A range runs the ids it has; a range
    with none exits 2 rather than passing on nothing."""
    needs_python_310("basicmodels.py")
    report = ["--no-verify-manifest", "--output", os.path.join(_SCRATCH, "batch.md")]
    rc, out = run("basicmodels.py", KILL, "--batch", "26..28", "--reps", "1", *report)
    assert "PASS: 0  FAIL: 1  TIMEOUT: 0  SKIP: 0" in out, out[-2000:]
    assert rc == 1 and "r26" in out, (rc, out[-2000:])
    rc, out = run("basicmodels.py", KILL, "--batch", "27..28", *report)
    assert rc == 2 and "--batch 27..28 names no model" in out, (rc, out[-2000:])


def test_full_driver_named_on_path_runs() -> None:
    needs_python_310("benchmark_full.py")
    bindir = os.path.join(_SCRATCH, "bin_full")
    os.makedirs(bindir, exist_ok=True)
    name = "rm_driver_on_path"
    shutil.copy(CORPUS_REPLAY, os.path.join(bindir, name))
    rc, out = run(
        "benchmark_full.py",
        name,
        CORPUS_MODEL,
        "--reps",
        "2",
        "--no-verify-manifest",
        "--output",
        os.path.join(_SCRATCH, "full_path.md"),
        path=bindir,
    )
    assert "FAIL: 0  TIMEOUT: 0  SKIP: 0" in out, out[-2000:]
    assert rc == 0, (rc, out[-2000:])


def run_full(driver: str) -> tuple[int, str, str]:
    needs_python_310("benchmark_full.py")
    report = os.path.join(_SCRATCH, "full.md")
    if os.path.exists(report):
        os.remove(report)
    rc, out = run(
        "benchmark_full.py",
        driver,
        CORPUS_MODEL,
        "--reps",
        "2",
        "--no-verify-manifest",
        "--output",
        report,
    )
    text = open(report).read() if os.path.exists(report) else ""
    return rc, out, text


def test_full_rep_timeout_stays_a_timeout() -> None:
    import benchmark_full as bf
    from _rep_failure import RepFailure

    saved = bf.RM_DRIVER
    bf.RM_DRIVER = SLEEP
    try:
        rep = bf.run_one_rep(FC_XML, "200", "100", 3, timeout=0.5)
    finally:
        bf.RM_DRIVER = saved
    assert isinstance(rep, RepFailure) and rep.timed_out, rep


SHORT_OR_GARBLED = [
    (HEADER_ONLY, "exit 0 with 0 trajectory rows of 101"),
    (TRUNCATED, "exit 0 with 3 trajectory rows of 101"),
    (NAN, "exit 0 with nan in A_total at t=2"),
    (SHORT_ROW, "exit 0 with 6 values on the row at t=200, under 7 columns"),
    (OFF_GRID, "exit 0 with a row at t=2.000000001 where the grid has t=2"),
    (ALL_AT_END, "exit 0 with a row at t=200 where the grid has t=0"),
    (GARBAGE, "unparseable output"),
    (BAD_BYTES, "exit 134"),
    (os.path.join(_SCRATCH, "no_such_driver"), "could not run"),
]


def test_full_rep_reports_why() -> None:
    """Before the fix a header-only rep was a TIMEOUT, a 1-row rep scored
    `PASS (WEAK)` on its single row, and stderr that is not UTF-8 made the
    rep a TIMEOUT with no reason."""
    import benchmark_full as bf
    from _rep_failure import RepFailure

    saved = bf.RM_DRIVER
    try:
        for driver, reason in SHORT_OR_GARBLED:
            bf.RM_DRIVER = driver
            rep = bf.run_one_rep(FC_XML, "200", "100", 3, timeout=30)
            assert isinstance(rep, RepFailure) and not rep.timed_out, (driver, rep)
            assert rep.reason.startswith(reason), (driver, rep)
    finally:
        bf.RM_DRIVER = saved


def test_basicmodels_crash_fails_the_run() -> None:
    needs_python_310("basicmodels.py")
    rc, out = run(
        "basicmodels.py",
        KILL,
        BASIC_MODEL,
        "--reps",
        "2",
        "--no-verify-manifest",
        "--output",
        os.path.join(_SCRATCH, "basic.md"),
    )
    assert "PASS: 0  FAIL: 1  TIMEOUT: 0  SKIP: 0" in out, out[-2000:]
    assert rc == 1, (rc, out[-2000:])


def test_validate_crash_is_a_fail_not_a_timeout() -> None:
    """Before the fix: TIMEOUT, counted as SKIP, exit 0."""
    rc, out = run("benchmark_validate.py", KILL, CORPUS_MODEL)
    assert "PASS: 0  FAIL: 1  SKIP: 0" in out, out[-2000:]
    assert rc == 1, (rc, out[-2000:])
    assert f"{CORPUS_MODEL}: seed 42: killed by SIGKILL" in out, out[-2000:]


def test_validate_rep_reports_why() -> None:
    import benchmark_validate as bv
    from _rep_failure import RepFailure

    saved = bv.RM_DRIVER
    try:
        for driver, reason in SHORT_OR_GARBLED:
            bv.RM_DRIVER = driver
            rep = bv.run_one_rep(FC_XML, "200", "100", 3, timeout=30)
            assert isinstance(rep, RepFailure) and not rep.timed_out, (driver, rep)
            assert rep.reason.startswith(reason), (driver, rep)
    finally:
        bv.RM_DRIVER = saved


def test_validate_header_only_is_a_fail() -> None:
    """Before the fix: `no output (0 rows)`, counted as SKIP, exit 0."""
    rc, out = run("benchmark_validate.py", HEADER_ONLY, CORPUS_MODEL)
    assert "PASS: 0  FAIL: 1  SKIP: 0" in out, out[-2000:]
    assert rc == 1, (rc, out[-2000:])
    assert f"{CORPUS_MODEL}: seed 42: exit 0 with 0 trajectory rows of" in out, out[-2000:]


def test_validate_unmatched_columns_fail() -> None:
    """Before the fix: PASS with n_obs 0, exit 0."""
    rc, out = run("benchmark_validate.py", CORPUS_RENAMED, CORPUS_MODEL)
    assert "PASS: 0  FAIL: 1  SKIP: 0" in out, out[-2000:]
    assert rc == 1, (rc, out[-2000:])
    why = "RM output has no column for 2 of 2 reference observables: A_1, AA_1"
    assert f"{CORPUS_MODEL}: {why}" in out, out[-2000:]


def test_validate_rows_off_the_time_grid_fail() -> None:
    """Before the fix: rows matched by time, so only t = 0 and t_end were
    scored: PASS, exit 0."""
    rc, out = run("benchmark_validate.py", OFF_GRID_CORPUS, CORPUS_MODEL)
    assert "PASS: 0  FAIL: 1  SKIP: 0" in out, out[-2000:]
    assert rc == 1, (rc, out[-2000:])
    assert f"{CORPUS_MODEL}: seed 42: exit 0 with a row at t=0.100005" in out, out[-2000:]


def test_validate_refuses_to_start_on_nothing_to_test() -> None:
    """A misspelled model name used to be a SKIP, exit 0."""
    rc, out = run("benchmark_validate.py", REPLAY, "A_plus_AA")
    assert rc == 2 and "not in" in out and "A_plus_AA" in out, (rc, out[-2000:])
    rc, out = run("benchmark_validate.py", REPLAY, CORPUS_MODEL, "--reps", "0")
    assert rc == 2 and "--reps must be at least 1" in out, (rc, out[-2000:])


def test_refactor_equivalence_stat_nan_fails() -> None:
    """Stat mode compares two drivers' ensembles by z.  A NaN made z NaN,
    and NaN >= the threshold is false: PASS."""
    import refactor_equivalence as re_

    def gdat(*rows: str) -> str:
        return "# time\tA\tB\n" + "".join(r + "\n" for r in rows)

    ref = [gdat("0\t1\t5", f"1\t{2 + i}\t5", f"2\t{3 + i}\t5") for i in range(3)]
    new = [gdat("0\t1\t5", f"1\t{2 + i}\t5", f"2\t{3 + i}\t5") for i in range(3)]
    assert re_.compare_ensembles(ref, new)["verdict"] == "PASS"
    new[1] = gdat("0\t1\t5", "1\tnan\t5", "2\t4\t5")
    res = re_.compare_ensembles(ref, new)
    assert res["verdict"] == "FAIL", res
    assert res["detail"] == "new output has nan in A at t=1", res


def run_oracle(driver: str) -> tuple[int, str]:
    proc = subprocess.run(
        [
            sys.executable,
            os.path.join(REPO_ROOT, "tests", "bng_oracle", "check.py"),
            "--driver",
            driver,
            "--model",
            ORACLE_MODEL,
        ],
        capture_output=True,
        text=True,
        cwd=_SCRATCH,
        timeout=600,
    )
    return proc.returncode, proc.stdout + proc.stderr


def test_bng_oracle_replay_passes() -> None:
    """The control for the three below."""
    rc, out = run_oracle(replay("oracle_replay", ORACLE_REF))
    assert rc == 0, (rc, out[-2000:])
    assert f"PASS  {ORACLE_MODEL}" in out, out[-2000:]


def test_bng_oracle_header_only_fails() -> None:
    """tests/bng_oracle/check.py compares the rows a run printed, so a
    header and no rows used to be a PASS."""
    rc, out = run_oracle(HEADER_ONLY)
    assert rc != 0, out[-2000:]
    assert "rm_driver printed 0 rows on" in out, out[-2000:]
    assert "PASS" not in out, out[-2000:]


def test_bng_oracle_nan_fails() -> None:
    """Before the fix: `PASS  max z 0.00`."""
    rc, out = run_oracle(ORACLE_NAN)
    assert rc != 0, out[-2000:]
    assert "rm_driver printed a value that is not finite" in out, out[-2000:]
    assert "PASS" not in out, out[-2000:]


def test_bng_oracle_undecodable_stderr_fails_with_its_message() -> None:
    """Strict decoding used to end check.py in UnicodeDecodeError, before it
    could say which model and seed failed."""
    rc, out = run_oracle(BAD_BYTES)
    assert rc != 0, out[-2000:]
    assert "rm_driver failed on" in out and "assert failed: \ufffd\ufffd" in out, out[-2000:]


def test_bng_oracle_unmatched_columns_fail() -> None:
    """Before the fix: `PASS  max z 0.00  []`."""
    rc, out = run_oracle(ORACLE_RENAMED)
    assert rc == 1, out[-2000:]
    assert f"FAIL  {ORACLE_MODEL}" in out and "RM output has no column for Rev_bound" in out, out


TESTS = [
    test_fc_replay_driver_passes,
    test_fc_crash_on_odd_seeds_fails_the_model,
    test_fc_crash_on_every_seed_fails_the_model,
    test_fc_nonzero_exit_fails_with_stderr_tail,
    test_fc_truncated_trajectory_fails,
    test_fc_undecodable_stderr_fails_the_model_not_the_run,
    test_fc_nan_fails,
    test_fc_rows_off_the_time_grid_fail,
    test_fc_timed_out_rep_fails_the_model,
    test_fc_unmatched_columns_fail,
    test_fc_reps_below_1_exits_2,
    test_fc_unknown_model_name_exits_2,
    test_fc_driver_named_on_path_runs,
    test_fc_missing_driver_exits_2,
    test_fc_missing_reference_fails_the_run,
    test_fc_no_models_exits_2,
    test_ci_step_fails_on_the_runner_exit_status,
    test_fc_rep_reports_why,
    test_exit_reason,
    test_check_trajectory_takes_real_grids,
    test_check_columns,
    test_fc_untested_models_fail_the_run,
    test_full_crash_is_a_fail_not_a_timeout,
    test_full_unmatched_columns_fail,
    test_full_rows_off_the_time_grid_fail,
    test_full_refuses_to_start_on_nothing_to_test,
    test_full_driver_named_on_path_runs,
    test_basicmodels_batch_takes_the_ids_it_has,
    test_full_rep_timeout_stays_a_timeout,
    test_full_rep_reports_why,
    test_basicmodels_crash_fails_the_run,
    test_validate_crash_is_a_fail_not_a_timeout,
    test_validate_rep_reports_why,
    test_validate_header_only_is_a_fail,
    test_validate_unmatched_columns_fail,
    test_validate_rows_off_the_time_grid_fail,
    test_validate_refuses_to_start_on_nothing_to_test,
    test_refactor_equivalence_stat_nan_fails,
    test_bng_oracle_replay_passes,
    test_bng_oracle_header_only_fails,
    test_bng_oracle_nan_fails,
    test_bng_oracle_undecodable_stderr_fails_with_its_message,
    test_bng_oracle_unmatched_columns_fail,
]


def main() -> int:
    if os.name == "nt":
        print("SKIP  POSIX-only: the stand-in drivers are sh scripts")
        return 0
    failures = skips = 0
    for test in TESTS:
        try:
            test()
        except Skip as exc:
            skips += 1
            print(f"SKIP  {test.__name__}: {exc}", flush=True)
        except Exception as exc:  # a test that raises is a failure, not a crash
            failures += 1
            detail = str(exc) if isinstance(exc, AssertionError) else traceback.format_exc()
            print(f"FAIL  {test.__name__}\n      {detail}", flush=True)
        else:
            print(f"PASS  {test.__name__}", flush=True)
    n_pass = len(TESTS) - failures - skips
    print(f"TOTAL: {n_pass} PASS / {failures} FAIL / {skips} SKIP", flush=True)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
