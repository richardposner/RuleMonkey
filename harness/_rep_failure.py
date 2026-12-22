"""How one rm_driver replicate failed, in words a harness report can carry.

The parity runners (benchmark_feature_coverage.py, benchmark_full.py and
basicmodels.py through it, benchmark_validate.py) run rm_driver once per
replicate.  A replicate that dies on a signal, exits nonzero, runs out its
time or prints no trajectory is a failure of the model.  Leaving it out of
the ensemble is not an option: that turned a segfault on half the seeds into
a five-replicate ensemble that still passed, and a segfault on every seed
into an "other" the CI gate did not count (issue #221).
"""

from __future__ import annotations

import signal
from dataclasses import dataclass

STDERR_TAIL_CHARS = 300


@dataclass(frozen=True)
class RepFailure:
    """One replicate that produced no usable trajectory."""

    seed: int
    reason: str  # "killed by SIGSEGV", "exit 1", "timed out after 30 s", ...
    stderr: str = ""  # the last STDERR_TAIL_CHARS of the driver's stderr
    timed_out: bool = False

    def __str__(self) -> str:
        text = f"seed {self.seed}: {self.reason}"
        if self.stderr:
            text += f"; stderr: {self.stderr}"
        return text


def exit_reason(returncode: int) -> str:
    """'exit 1', or 'killed by SIGSEGV' for a process a signal ended."""
    if returncode < 0:
        try:
            name = signal.Signals(-returncode).name
        except ValueError:
            name = f"signal {-returncode}"
        return f"killed by {name}"
    return f"exit {returncode}"


def tail(text: str | bytes | None) -> str:
    """The end of a stream, on one line."""
    if isinstance(text, bytes):
        text = text.decode("utf-8", "replace")
    text = (text or "").strip()
    if len(text) > STDERR_TAIL_CHARS:
        text = "..." + text[-STDERR_TAIL_CHARS:]
    return text.replace("\n", " | ")


def from_exit(seed: int, returncode: int, stdout: str, stderr: str) -> RepFailure | None:
    """The failure a finished run amounts to, or None if it exited 0 with output."""
    if returncode != 0:
        return RepFailure(seed, exit_reason(returncode), tail(stderr))
    if not stdout.strip():
        return RepFailure(seed, "exit 0 with no output", tail(stderr))
    return None


def check_trajectory(
    seed: int, rows: list[list[float]], t_end, n_steps, stderr: str = ""
) -> RepFailure | None:
    """None if `rows` is the whole trajectory rm_driver was asked for.

    rm_driver prints n_steps + 1 rows from t = 0 to t_end (the harnesses pass
    no --t-start).  The comparisons match RM's rows to the reference by time
    and score only the times both have, so a run cut short, or one asked for
    a shorter t_end, used to be scored on its first rows and pass.
    """
    want = int(n_steps) + 1
    t_end = float(t_end)
    if len(rows) != want:
        return RepFailure(seed, f"exit 0 with {len(rows)} trajectory rows of {want}", tail(stderr))
    last = rows[-1][0]
    if abs(last - t_end) > 1e-6 * max(1.0, abs(t_end)):
        return RepFailure(
            seed, f"exit 0 with a trajectory that ends at t={last:g}, not {t_end:g}", tail(stderr)
        )
    return None


def from_timeout(seed: int, timeout: float, stderr: str | bytes | None) -> RepFailure:
    return RepFailure(seed, f"timed out after {timeout:g} s", tail(stderr), timed_out=True)


def summarize(failures: list[RepFailure], n_reps: int) -> str:
    """'2 of 10 RM reps failed: seed 43 killed by SIGSEGV, seed 45 exit 1'."""
    failures = sorted(failures, key=lambda f: f.seed)
    shown = ", ".join(f"seed {f.seed} {f.reason}" for f in failures[:5])
    more = f", {len(failures) - 5} more" if len(failures) > 5 else ""
    return f"{len(failures)} of {n_reps} RM reps failed: {shown}{more}"
