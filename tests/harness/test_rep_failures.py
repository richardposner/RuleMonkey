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

These tests put stand-in drivers in RM_DRIVER's place: POSIX sh scripts that
segfault, exit 1 or 134, sleep, print a header and no rows or a cut-short
trajectory, or replay the vendored NFsim mean of combo_addbond_connected as
a trajectory.  The replay passes
the feature_coverage comparison exactly, so a run that wraps it and
segfaults on odd seeds is a pass on the surviving reps and a failure only
if the harness counts the crashes.  Each harness then runs end to end as CI
or a user runs it, into a scratch report: nothing is written to the repo.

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
CORPUS_MODEL = "A_plus_A"  # in tests/reference/nfsim, smoke tier
BASIC_MODEL = "r01"  # in tests/reference/basicmodels
ORACLE_MODEL = "arrhenius_formula"  # in tests/bng_oracle

_SCRATCH = tempfile.mkdtemp(prefix="rm-rep-failures-")
atexit.register(shutil.rmtree, _SCRATCH, ignore_errors=True)


def stand_in(name: str, body: str) -> str:
    """An executable sh script in the scratch dir; $4 is the seed."""
    path = os.path.join(_SCRATCH, f"{name}.sh")
    with open(path, "w") as f:
        f.write("#!/bin/sh\n" + body + "\n")
    os.chmod(path, 0o755)
    return path


def replay_driver() -> str:
    """Prints the NFsim mean of FC_MODEL as an rm_driver trajectory."""
    gdat = os.path.join(_SCRATCH, f"{FC_MODEL}.gdat")
    ref = os.path.join(FC_SUITE, "reference", "nfsim", f"{FC_MODEL}.mean.tsv")
    with open(ref) as f, open(gdat, "w") as g:
        g.write("# " + f.read())
    return stand_in("replay", f"cat {shlex.quote(gdat)}")


REPLAY = replay_driver()
# ulimit -c 0: no core file in whatever directory the test runs from.
SEGV = stand_in("segv", "ulimit -c 0\nkill -SEGV $$")
SEGV_ODD = stand_in(
    "segv_odd",
    "if [ $(($4 % 2)) -eq 1 ]; then ulimit -c 0; kill -SEGV $$; fi\n"
    f'exec {shlex.quote(REPLAY)} "$@"',
)
EXIT1 = stand_in("exit1", 'echo "ERROR: stand-in refusal" >&2\nexit 1')
# An abort message with bytes that are not UTF-8, and bash's status for SIGABRT.
BAD_BYTES = stand_in("bad_bytes", "printf 'assert failed: \\377\\376\\n' >&2\nexit 134")
# exec, so the timeout's kill reaches the process holding the pipes.
SLEEP = stand_in("sleep", "exec sleep 30")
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


def run_fc(driver: str, reps: int = 6) -> tuple[int, str, str]:
    report = os.path.join(_SCRATCH, "fc_report.md")
    if os.path.exists(report):
        os.remove(report)
    rc, out = run(
        "benchmark_feature_coverage.py", driver, FC_MODEL, "--reps", str(reps), "--output", report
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
    """Seeds 43, 45, 47 segfault; 42, 44, 46 replay a passing trajectory.
    Before the fix: `RM: 3/6 OK, tz=0.00->PASS`, TOTAL 1 PASS, exit 0."""
    rc, out, report = run_fc(SEGV_ODD)
    assert "TOTAL: 0 PASS / 1 FAIL / 0 other" in out, out[-2000:]
    assert rc == 1, (rc, out[-2000:])
    for seed in (43, 45, 47):
        assert f"seed {seed}: killed by SIGSEGV" in out, out[-2000:]
        assert f"seed {seed}: killed by SIGSEGV" in report, report
    # The even seeds ran the replay: never a crash or an exit status.  (On
    # a machine loaded hard enough, one can still run out the harness's
    # 30 s and be listed as a timeout, which is a failure too.)
    for seed in (42, 44, 46):
        for wrong in (f"seed {seed}: killed", f"seed {seed}: exit"):
            assert wrong not in out, out[-2000:]
    assert "RM reps failed" in report, report


def test_fc_crash_on_every_seed_fails_the_model() -> None:
    """Before the fix: verdict ERROR, `TOTAL: 0 PASS / 0 FAIL / 1 other`, exit 0."""
    rc, out, report = run_fc(SEGV)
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
        (SEGV, "killed by SIGSEGV", False),
        (EXIT1, "exit 1", False),
        (HEADER_ONLY, "exit 0 with 0 trajectory rows of 101", False),
        (TRUNCATED, "exit 0 with 3 trajectory rows of 101", False),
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
    needs_python_310("benchmark_full.py")
    rc, out = run(
        "benchmark_full.py",
        SEGV,
        CORPUS_MODEL,
        "--reps",
        "2",
        "--output",
        os.path.join(_SCRATCH, "full.md"),
    )
    assert "PASS: 0  FAIL: 1  TIMEOUT: 0  SKIP: 0" in out, out[-2000:]
    assert rc == 1, (rc, out[-2000:])
    assert "seed 42: killed by SIGSEGV" in out, out[-2000:]
    with open(os.path.join(_SCRATCH, "full.md")) as f:
        assert "2/2 reps failed, seed 42: killed by SIGSEGV | FAIL |" in f.read()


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
    (BAD_BYTES, "exit 134"),
]


def test_full_rep_reports_why() -> None:
    """Before the fix a header-only rep was a TIMEOUT, a 1-row rep scored
    `PASS (WEAK)` on its single row, and stderr that is not UTF-8 raised
    UnicodeDecodeError out of the run."""
    import benchmark_full as bf
    from _rep_failure import RepFailure

    saved = bf.RM_DRIVER
    try:
        for driver, reason in SHORT_OR_GARBLED:
            bf.RM_DRIVER = driver
            rep = bf.run_one_rep(FC_XML, "200", "100", 3, timeout=30)
            assert isinstance(rep, RepFailure) and not rep.timed_out, (driver, rep)
            assert rep.reason == reason, (driver, rep)
    finally:
        bf.RM_DRIVER = saved


def test_basicmodels_crash_fails_the_run() -> None:
    needs_python_310("basicmodels.py")
    rc, out = run(
        "basicmodels.py",
        SEGV,
        BASIC_MODEL,
        "--reps",
        "2",
        "--output",
        os.path.join(_SCRATCH, "basic.md"),
    )
    assert "PASS: 0  FAIL: 1  TIMEOUT: 0  SKIP: 0" in out, out[-2000:]
    assert rc == 1, (rc, out[-2000:])


def test_validate_crash_is_a_fail_not_a_timeout() -> None:
    """Before the fix: TIMEOUT, counted as SKIP, exit 0."""
    rc, out = run("benchmark_validate.py", SEGV, CORPUS_MODEL)
    assert "PASS: 0  FAIL: 1  SKIP: 0" in out, out[-2000:]
    assert rc == 1, (rc, out[-2000:])
    assert f"{CORPUS_MODEL}: seed 42: killed by SIGSEGV" in out, out[-2000:]


def test_validate_rep_reports_why() -> None:
    import benchmark_validate as bv
    from _rep_failure import RepFailure

    saved = bv.RM_DRIVER
    try:
        for driver, reason in SHORT_OR_GARBLED:
            bv.RM_DRIVER = driver
            rep = bv.run_one_rep(FC_XML, "200", "100", 3, timeout=30)
            assert isinstance(rep, RepFailure) and not rep.timed_out, (driver, rep)
            assert rep.reason == reason, (driver, rep)
    finally:
        bv.RM_DRIVER = saved


def test_validate_header_only_is_a_fail() -> None:
    """Before the fix: `no output (0 rows)`, counted as SKIP, exit 0."""
    rc, out = run("benchmark_validate.py", HEADER_ONLY, CORPUS_MODEL)
    assert "PASS: 0  FAIL: 1  SKIP: 0" in out, out[-2000:]
    assert rc == 1, (rc, out[-2000:])
    assert f"{CORPUS_MODEL}: seed 42: exit 0 with 0 trajectory rows of" in out, out[-2000:]


def test_bng_oracle_header_only_fails() -> None:
    """tests/bng_oracle/check.py compares the rows a run printed, so a
    header and no rows used to be a PASS."""
    proc = subprocess.run(
        [
            sys.executable,
            os.path.join(REPO_ROOT, "tests", "bng_oracle", "check.py"),
            "--driver",
            HEADER_ONLY,
            "--model",
            ORACLE_MODEL,
        ],
        capture_output=True,
        text=True,
        cwd=_SCRATCH,
        timeout=600,
    )
    out = proc.stdout + proc.stderr
    assert proc.returncode != 0, out[-2000:]
    assert "rm_driver printed 0 rows on" in out, out[-2000:]
    assert "PASS" not in out, out[-2000:]


TESTS = [
    test_fc_replay_driver_passes,
    test_fc_crash_on_odd_seeds_fails_the_model,
    test_fc_crash_on_every_seed_fails_the_model,
    test_fc_nonzero_exit_fails_with_stderr_tail,
    test_fc_truncated_trajectory_fails,
    test_fc_undecodable_stderr_fails_the_model_not_the_run,
    test_fc_driver_named_on_path_runs,
    test_fc_missing_driver_exits_2,
    test_fc_missing_reference_fails_the_run,
    test_fc_no_models_exits_2,
    test_ci_step_fails_on_the_runner_exit_status,
    test_fc_rep_reports_why,
    test_fc_untested_models_fail_the_run,
    test_full_crash_is_a_fail_not_a_timeout,
    test_full_rep_timeout_stays_a_timeout,
    test_full_rep_reports_why,
    test_basicmodels_crash_fails_the_run,
    test_validate_crash_is_a_fail_not_a_timeout,
    test_validate_rep_reports_why,
    test_validate_header_only_is_a_fail,
    test_bng_oracle_header_only_fails,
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
