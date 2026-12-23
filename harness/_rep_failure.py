"""How one rm_driver replicate failed, in words a harness report can carry.

The parity runners (benchmark_feature_coverage.py, benchmark_full.py and
basicmodels.py through it, benchmark_validate.py) run rm_driver once per
replicate.  A replicate that dies on a signal, exits nonzero, or prints
anything but the whole trajectory it was asked for (a row at every time of
the grid, every value finite) is a failure of the model.  Leaving it out of
the ensemble is not an option: that turned a segfault on half the seeds into
a five-replicate ensemble that still passed, and a segfault on every seed
into an "other" the CI gate did not count (issue #221).  A replicate that
runs out its time is a failure in benchmark_feature_coverage.py and its own
TIMEOUT category in the others.

check_columns() is the same rule for the comparison: the runners match RM's
columns to the reference's by name and score the ones both have, so output
whose names match nothing scored nothing and passed.
"""

from __future__ import annotations

import math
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
    seed: int,
    rows: list[list[float]],
    t_end,
    n_steps,
    headers: list[str],
    stderr: str = "",
) -> RepFailure | None:
    """None if `rows` is the whole trajectory rm_driver was asked for.

    rm_driver prints n_steps + 1 rows at t = i * t_end / n_steps (the
    harnesses pass no --t-start or sample times), a value under every column,
    every value finite.  The comparisons match RM's rows to the reference by
    time and score only the times both have, so a run cut short, one asked
    for a shorter t_end, or one whose rows sit off the grid used to be scored
    on the rows that matched, or on none, and pass; a NaN compares false
    against every threshold, so it passed too; and a short row ended the run
    with an IndexError.  `headers` (time first) are the columns RM's header
    named.
    """
    want = int(n_steps) + 1
    t_end = float(t_end)
    if len(rows) != want:
        return RepFailure(seed, f"exit 0 with {len(rows)} trajectory rows of {want}", tail(stderr))
    for row in rows:
        if len(row) != len(headers):
            return RepFailure(
                seed,
                f"exit 0 with {len(row)} values on the row at t={row[0]:g},"
                f" under {len(headers)} columns",
                tail(stderr),
            )
    for row in rows:
        if not all(map(math.isfinite, row)):
            ci = next(i for i, v in enumerate(row) if not math.isfinite(v))
            return RepFailure(
                seed, f"exit 0 with {row[ci]} in {headers[ci]} at t={row[0]:g}", tail(stderr)
            )
    # rm_driver labels row i as i * (t_end / n_steps) and prints 17 digits,
    # so a row sits within about 3e-16 * t_end of the grid.  The comparisons match
    # times by round(t, 6) (feature_coverage, benchmark_validate) or to
    # 1e-9 * t_end (benchmark_full); a row that passed a looser check than
    # theirs could still match no reference time and go unscored.  (From
    # t_end 5e5 up this tolerance reaches round(t, 6)'s half step; the
    # longest model in the corpora runs to 5000.)
    tol = 1e-12 * max(1.0, abs(t_end))
    last = rows[-1][0]
    if abs(last - t_end) > tol:
        got, grid = _two_times(last, t_end)
        return RepFailure(
            seed, f"exit 0 with a trajectory that ends at t={got}, not {grid}", tail(stderr)
        )
    for i, row in enumerate(rows):
        grid = i * t_end / (want - 1)
        if abs(row[0] - grid) > tol:
            got, grid = _two_times(row[0], grid)
            return RepFailure(
                seed, f"exit 0 with a row at t={got} where the grid has t={grid}", tail(stderr)
            )
    return None


def _two_times(got: float, grid: float) -> tuple[str, str]:
    """Two times to 12 digits, or in full where 12 digits would print them alike."""
    a, b = f"{got:.12g}", f"{grid:.12g}"
    if a == b:
        return repr(got), repr(grid)
    return a, b


def check_columns(rm_headers: list[str], ref_headers: list[str]) -> str | None:
    """None if RM's output has a column for every observable of the reference.

    Otherwise the reason the comparison cannot score the model, naming the
    missing observables.  Both header lists start with time.
    """
    have = {h.strip() for h in rm_headers}
    want = [h.strip() for h in ref_headers[1:]]
    if not want:
        return "the reference has no observable columns"
    missing = [h for h in want if h not in have]
    if not missing:
        return None
    shown = ", ".join(missing[:5]) + (f", {len(missing) - 5} more" if len(missing) > 5 else "")
    return (
        f"RM output has no column for {len(missing)} of {len(want)} reference observables: {shown}"
    )


def from_timeout(seed: int, timeout: float, stderr: str | bytes | None) -> RepFailure:
    return RepFailure(seed, f"timed out after {timeout:g} s", tail(stderr), timed_out=True)


def summarize(failures: list[RepFailure], n_reps: int) -> str:
    """'2 of 10 RM reps failed: seed 43 killed by SIGSEGV, seed 45 exit 1'."""
    failures = sorted(failures, key=lambda f: f.seed)
    shown = ", ".join(f"seed {f.seed} {f.reason}" for f in failures[:5])
    more = f", {len(failures) - 5} more" if len(failures) > 5 else ""
    return f"{len(failures)} of {n_reps} RM reps failed: {shown}{more}"
