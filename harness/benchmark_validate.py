#!/usr/bin/env python3
"""Validate RM output against NFsim ensemble (mean/std).

For each model that completes within 35s, compare RM observables at each
output time point against the NFsim 100-rep ensemble mean/std.  Report
max |z-score| per observable per model.

With --reps N, runs N replicate simulations with different seeds, averages
the trajectories, and compares the RM ensemble mean against NFsim.  This
reduces stochastic noise by 1/sqrt(N), resolving false positives on rare
species.

Usage:
  python3 harness/benchmark_validate.py                  # all models, 1 rep
  python3 harness/benchmark_validate.py --reps 10        # 10 reps
  python3 harness/benchmark_validate.py --reps 10 tcr    # 10 reps, subset

A model FAILs when its max z reaches the threshold; when an RM rep crashed,
exited nonzero, or printed anything but the n_steps + 1 evenly spaced rows
from 0 to t_end it was asked for, in finite numbers; or when RM's output
gave the comparison nothing to score (no column for a reference
observable).  A rep that runs out of time is reported as TIMEOUT and
counted under SKIP, like a model with no XML or no NFsim ensemble.  The run
exits 1 when any model FAILed, 0 otherwise (at the default of 1 rep a large
z is more often noise), and 2 before it starts on --reps below 1 or a model
name not in sim_params.tsv.
"""

import concurrent.futures
import os
import subprocess
import sys
from dataclasses import dataclass

import _rep_failure
from _rep_failure import RepFailure

DEFAULT_TIMEOUT = 45
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.abspath(os.path.join(SCRIPT_DIR, ".."))
RM_DRIVER = os.environ.get(
    "RM_DRIVER",
    os.path.join(REPO_ROOT, "build", "release", "rm_driver"),
)
REF_DIR = os.path.join(REPO_ROOT, "tests", "reference", "nfsim")
XML_DIR = os.path.join(REF_DIR, "xml")
PARAMS = os.path.join(REF_DIR, "sim_params.tsv")
ENS_DIR = os.path.join(REF_DIR, "ensemble")
TIMEOUT_FILE = os.path.join(REPO_ROOT, "harness", "model_timeouts.tsv")

Z_THRESHOLD = 5.0  # z-scores above this are flagged FAIL


def load_timeouts():
    """Load model-specific timeouts from harness/model_timeouts.tsv."""
    timeouts = {}
    if not os.path.exists(TIMEOUT_FILE):
        return timeouts
    with open(TIMEOUT_FILE) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#") or line.startswith("model"):
                continue
            parts = line.split("\t")
            if len(parts) >= 2:
                timeouts[parts[0]] = int(parts[1])
    return timeouts


def read_tsv(path):
    """Read a TSV file, return (headers, rows) where rows are list of floats."""
    with open(path) as f:
        lines = [l.strip() for l in f if l.strip()]
    headers = lines[0].split("\t")
    rows = []
    for line in lines[1:]:
        rows.append([float(v) for v in line.split("\t")])
    return headers, rows


def parse_gdat(text):
    """Parse RM .gdat output (# header line, tab-separated)."""
    lines = [l.strip() for l in text.strip().split("\n") if l.strip()]
    headers = lines[0].lstrip("#").strip().split("\t")
    rows = []
    for line in lines[1:]:
        rows.append([float(v) for v in line.split("\t")])
    return headers, rows


@dataclass(frozen=True)
class Unscored:
    """RM ran, but its output gave the comparison nothing to score."""

    reason: str

    def __str__(self) -> str:
        return self.reason


def load_sim_params():
    params = {}
    with open(PARAMS) as f:
        for line in f:
            parts = line.strip().split("\t")
            if parts[0].lstrip("#") == "model":  # the header row
                continue
            params[parts[0]] = (parts[2], parts[3])  # t_end, n_steps
    return params


def run_one_rep(xml, t_end, n_steps, seed, timeout=DEFAULT_TIMEOUT):
    """Run a single RM simulation.

    Returns (headers, rows), or a RepFailure saying why there is no
    trajectory.  main() reports a timed-out rep as TIMEOUT and any other
    failed rep as a FAIL of its model (issue #221).
    """
    try:
        result = subprocess.run(
            [RM_DRIVER, xml, t_end, n_steps, str(seed)],
            capture_output=True,
            encoding="utf-8",
            errors="replace",  # a crash can leave bytes that are not UTF-8
            timeout=timeout,
        )
    except subprocess.TimeoutExpired as e:
        return _rep_failure.from_timeout(seed, timeout, e.stderr)
    except OSError as e:
        return RepFailure(seed, f"could not run {RM_DRIVER}: {e}")
    failure = _rep_failure.from_exit(seed, result.returncode, result.stdout, result.stderr)
    if failure:
        return failure
    try:
        headers, rows = parse_gdat(result.stdout)
    except ValueError as e:
        return RepFailure(seed, f"unparseable output: {e}", _rep_failure.tail(result.stderr))
    failure = _rep_failure.check_trajectory(seed, rows, t_end, n_steps, headers, result.stderr)
    if failure:
        return failure
    return headers, rows


def validate_model(model, t_end, n_steps, n_reps=1, timeout=DEFAULT_TIMEOUT):
    xml = os.path.join(XML_DIR, f"{model}.xml")
    mean_path = os.path.join(ENS_DIR, f"{model}.mean.tsv")
    std_path = os.path.join(ENS_DIR, f"{model}.std.tsv")

    if not os.path.exists(xml):
        return None, "no xml"
    if not os.path.exists(mean_path) or not os.path.exists(std_path):
        return None, "no ensemble data"

    if n_reps <= 1:
        # Single rep (original behavior)
        parsed = run_one_rep(xml, t_end, n_steps, 42, timeout)
        if isinstance(parsed, RepFailure):
            return None, parsed
        rm_headers, rm_rows = parsed
    else:
        # First, time a single rep to decide parallel vs sequential
        seeds = list(range(42, 42 + n_reps))
        first = run_one_rep(xml, t_end, n_steps, seeds[0], timeout)
        if isinstance(first, RepFailure):
            return None, first
        rm_headers = first[0]
        all_rows = [first[1]]

        remaining = seeds[1:]
        # Parallelize only if the model is fast enough that contention
        # won't push reps past the timeout (heuristic: < 5s solo)
        import time

        t0 = time.monotonic()
        probe = run_one_rep(xml, t_end, n_steps, seeds[1], timeout)
        solo_time = time.monotonic() - t0
        if isinstance(probe, RepFailure):
            return None, probe
        all_rows.append(probe[1])
        remaining = seeds[2:]

        if remaining:
            use_parallel = solo_time < timeout / 4
            if use_parallel:
                with concurrent.futures.ThreadPoolExecutor(
                    max_workers=min(len(remaining), 8)
                ) as ex:
                    futures = {
                        ex.submit(run_one_rep, xml, t_end, n_steps, s, timeout): s
                        for s in remaining
                    }
                    for fut in concurrent.futures.as_completed(futures):
                        parsed = fut.result()
                        if isinstance(parsed, RepFailure):
                            return None, parsed
                        all_rows.append(parsed[1])
            else:
                for s in remaining:
                    parsed = run_one_rep(xml, t_end, n_steps, s, timeout)
                    if isinstance(parsed, RepFailure):
                        return None, parsed
                    all_rows.append(parsed[1])

        # Average across reps (element-wise, including time column)
        n = len(all_rows)
        rm_rows = []
        for row_idx in range(len(all_rows[0])):
            ncols = len(all_rows[0][row_idx])
            avg = [0.0] * ncols
            for rep in range(n):
                for ci in range(ncols):
                    avg[ci] += all_rows[rep][row_idx][ci]
            rm_rows.append([v / n for v in avg])

    nf_headers, nf_mean = read_tsv(mean_path)
    _, nf_std = read_tsv(std_path)

    # Nothing scored is not a pass (issue #221): output whose observables
    # match none of the reference's used to PASS with n_obs 0.
    missing = _rep_failure.check_columns(rm_headers, nf_headers)
    if missing:
        return None, Unscored(missing)

    # RM header -> NF column index
    col_map = {}
    for ri, rh in enumerate(rm_headers):
        for ni, nh in enumerate(nf_headers):
            if rh.strip() == nh.strip():
                col_map[ri] = ni
                break

    # NF time -> row index
    nf_time_idx = {round(row[0], 6): i for i, row in enumerate(nf_mean)}

    obs_results = {}  # obs_name -> max_z
    n_compared = 0

    for rm_row in rm_rows:
        rm_t = round(rm_row[0], 6)
        nf_idx = nf_time_idx.get(rm_t)
        if nf_idx is None:
            continue
        n_compared += 1

        for rm_ci, nf_ci in col_map.items():
            if rm_ci == 0 or nf_ci == 0:
                continue
            obs_name = rm_headers[rm_ci]
            rm_val = rm_row[rm_ci]
            nf_val = nf_mean[nf_idx][nf_ci]
            nf_sd = nf_std[nf_idx][nf_ci]

            if nf_sd > 0:
                z = abs(rm_val - nf_val) / nf_sd
            elif abs(rm_val - nf_val) < 1e-9:
                z = 0.0
            else:
                # std=0 with nonzero difference: rare species where the
                # ensemble had zero variance (all 100 runs agreed).  Score
                # as |delta| directly — a single molecule (delta=1) scores
                # 1.0, well under any failure threshold.
                #
                # Hard-fail when the delta is large enough that "RM sees
                # the species at all" is itself a parity violation: a
                # 1000-molecule model with NFsim's 100-rep ensemble at
                # zero variance is a deterministic-in-the-limit count;
                # an RM delta of 6 (let alone 50) is a real disagreement
                # and used to silently pass with z = 6.0 < threshold.
                # Inflate the z-score by a large multiplier so the
                # tz_max verdict trips well above any plausible per-
                # model T threshold.
                if abs(rm_val - nf_val) > 0.5:
                    z = 1e6 + abs(rm_val - nf_val)
                else:
                    z = abs(rm_val - nf_val)

            if obs_name not in obs_results or z > obs_results[obs_name]:
                obs_results[obs_name] = z

    if n_compared == 0:
        return None, "no matching time points"

    return obs_results, "OK"


def main():
    sim_params = load_sim_params()

    # Parse --reps N
    args = sys.argv[1:]
    n_reps = 1
    if "--reps" in args:
        idx = args.index("--reps")
        n_reps = int(args[idx + 1])
        args = args[:idx] + args[idx + 2 :]
    if n_reps < 1:
        print(f"ERROR: --reps must be at least 1 (got {n_reps})", file=sys.stderr)
        sys.exit(2)

    # A misspelled name used to be a SKIP, and the run passed on nothing.
    unknown = [m for m in args if m not in sim_params]
    if unknown:
        print(f"ERROR: not in {PARAMS}: {', '.join(unknown)}", file=sys.stderr)
        sys.exit(2)
    models = args if args else sorted(sim_params.keys())
    model_timeouts = load_timeouts()

    reps_label = f" ({n_reps} reps)" if n_reps > 1 else ""
    print(
        f"{'model':<50s} {'max_z':>8s} {'worst_obs':<25s} {'verdict':<8s} {'n_obs':>5s}{reps_label}"
    )
    print("-" * 100)

    n_pass = n_fail = n_skip = 0
    fails = []
    crashes = []

    for model in models:
        if model not in sim_params:
            print(f"{model:<50s} {'':>8s} {'':.<25s} {'SKIP':.<8s}")
            n_skip += 1
            continue

        t_end, n_steps = sim_params[model]
        model_timeout = model_timeouts.get(model, DEFAULT_TIMEOUT)
        obs_results, status = validate_model(model, t_end, n_steps, n_reps, model_timeout)

        if isinstance(status, Unscored) or (
            isinstance(status, RepFailure) and not status.timed_out
        ):
            # A rep that crashed, exited nonzero or printed less than its
            # trajectory, or output with nothing to score, fails the model
            # (issue #221).
            print(f"{model:<50s} {'':>8s} {'':.<25s} {'FAIL':<8s} {status}")
            n_fail += 1
            crashes.append((model, status))
            continue
        if obs_results is None:
            label = "TIMEOUT" if isinstance(status, RepFailure) else status
            print(f"{model:<50s} {'':>8s} {'':.<25s} {label:<8s}")
            n_skip += 1
            continue

        max_z = 0
        worst_obs = ""
        for obs, z in obs_results.items():
            if z > max_z:
                max_z = z
                worst_obs = obs

        verdict = "PASS" if max_z < Z_THRESHOLD else "FAIL"
        if verdict == "PASS":
            n_pass += 1
        else:
            n_fail += 1
            fails.append((model, max_z, worst_obs))

        print(f"{model:<50s} {max_z:8.2f} {worst_obs:<25s} {verdict:<8s} {len(obs_results):5d}")

    print("-" * 100)
    print(f"PASS: {n_pass}  FAIL: {n_fail}  SKIP: {n_skip}")
    if fails or crashes:
        print("\nFailed models:")
        for m, z, obs in fails:
            print(f"  {m}: max_z={z:.2f} on {obs}")
        for m, failure in crashes:
            print(f"  {m}: {failure}")
    sys.exit(1 if n_fail else 0)


if __name__ == "__main__":
    main()
