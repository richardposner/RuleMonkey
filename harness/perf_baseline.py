#!/usr/bin/env python3
"""Per-event performance baseline for the efficiency work in issue #124.

Every speed PR in #124 reports the table this script prints, measured the
same way: engine time per event, split by phase, over a fixed list of 17
models (issue #126).

For each model the driver runs three times at seed 1 with its default flags
and RM_PRINT_TIMING=1.  The `[RM timing]` block on stderr is parsed with
benchmark_full.parse_timing(); the run with the median engine time (`total`)
gives the microseconds per event (total / events) and the phase shares.

Options add columns:

  --ref-driver PATH      a second rm_driver, timed the same way; its
                         microseconds per event and the ratio RM / Ref.
  --nfsim                NFsim from $NFSIM_BIN, run three times at seed 1
                         with -bscb (plus the model's own nfsim_flags, less
                         any -utl), median
                         of its `CPU seconds/event` line.  A yardstick only.
  --profile-driver PATH  an rm_driver built with
                         -DRULEMONKEY_ENABLE_DEV_PROFILES=ON, run once.  From
                         its `[incr_update profile]` block, per event:
                         (rule, molecule) visits (`per_mid: entries`),
                         recounts (`cache_misses`), multi-molecule matches
                         (`count_a_multi + count_b_multi`) and counts that
                         changed (`fenwick_a + fenwick_b`, a lower bound:
                         only slots with a Fenwick sampler report).

Run parameters come from the suites' sim_params.tsv files and are checked
against the table pinned in MODELS below; a mismatch is an error, since the
baseline would no longer measure the same runs.

The script reports; it never gates.  Time on an otherwise idle machine:
runs are serial on purpose.

Usage:
  python3 harness/perf_baseline.py
  python3 harness/perf_baseline.py --nfsim \\
      --profile-driver build/profile/rm_driver
  python3 harness/perf_baseline.py --ref-driver build/reference-<sha>/rm_driver
  python3 harness/perf_baseline.py --models e1 tcr --reps 5

Output: a Markdown report on stdout and in build/perf_baseline.md
(--output overrides).
"""

from __future__ import annotations

import argparse
import csv
import datetime
import os
import platform
import re
import statistics
import subprocess
import sys
import tempfile
from dataclasses import dataclass, field

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.abspath(os.path.join(SCRIPT_DIR, ".."))
BUILD_DIR = os.path.join(REPO_ROOT, "build")
DEFAULT_DRIVER = os.path.join(BUILD_DIR, "release", "rm_driver")
DEFAULT_OUTPUT = os.path.join(BUILD_DIR, "perf_baseline.md")

sys.path.insert(0, SCRIPT_DIR)
from benchmark_full import parse_timing  # noqa: E402

SUITE_REF_DIRS = {
    "corpus": os.path.join(REPO_ROOT, "tests", "reference", "nfsim"),
    "basicmodels": os.path.join(REPO_ROOT, "tests", "reference", "basicmodels"),
}

# The fixed model list of issue #126: (suite, model, t_end, n_steps).
# t_end and n_steps are read from sim_params.tsv and must equal these.
MODELS = [
    ("corpus", "e1", "200", "100"),
    ("corpus", "e9", "200", "100"),
    ("corpus", "egfr_net", "120", "120"),
    ("corpus", "fceri_ji", "500", "500"),
    ("corpus", "tcr", "60", "12"),
    ("corpus", "machine", "14", "100"),
    ("corpus", "ensemble", "15", "100"),
    ("corpus", "AN", "100", "100"),
    ("corpus", "lat", "10", "100"),
    ("corpus", "PushPull", "4000", "40"),
    ("corpus", "oscSystem", "200", "200"),
    ("corpus", "t3", "100", "100"),
    ("corpus", "tlbr", "200", "200"),
    ("corpus", "bench_blbr_rings_posner1995", "3000", "300"),
    ("corpus", "rm_tlbr_rings", "1000", "100"),
    ("basicmodels", "r09", "100", "100"),
    ("basicmodels", "r10", "100", "100"),
]

DEFAULT_REPS = 3
SEED = 1

# Phase keys of parse_timing(), and the names the #124 table uses for them.
PHASES = [
    ("select_pct", "selection"),
    ("fire_pct", "firing"),
    ("obs_pct", "observables"),
    ("update_pct", "update"),
]
# Below this share no phase dominates, and the table says "evenly split".
DOMINANT_PHASE_PCT = 35.0

# nfsim_flags entries the NFsim command line already sets, and -utl.
# sim_params.tsv lists -utl 5 for the ring models.  On rm_tlbr_rings
# NFsim 2.0.1 then gives bound-ligand counts 5 to 9 times the exact SSA
# reference, while without -utl it agrees with it (PROVENANCE.md).  A
# yardstick must compute the right answer, so NFsim keeps its own limit.
NF_SKIP_WITH_ARG = {"-sim", "-oSteps", "-seed", "-o", "-xml", "-utl"}
NF_SKIP_SOLO = {"-bscb"}


@dataclass
class Case:
    suite: str
    model: str
    xml: str
    t_end: str
    n_steps: str
    nfsim_flags: list[str] = field(default_factory=list)


@dataclass
class RmResult:
    events: int
    total_s: float
    us_per_event: float
    phases: dict  # parse_timing() keys -> percent
    n_rules: int
    totals: list[float]  # every rep's total, for the spread


@dataclass
class ProfileResult:
    events: int
    visits: float
    recounts: float
    multi: float
    changed: float


# ---------------------------------------------------------------------------
# Models and parameters
# ---------------------------------------------------------------------------


def read_sim_params(ref_dir: str) -> dict[str, dict[str, str]]:
    """Rows of <ref_dir>/sim_params.tsv by model name.

    The corpus file prefixes its header with '#'; the two suites order
    their columns differently, so columns are read by name.
    """
    rows = {}
    with open(os.path.join(ref_dir, "sim_params.tsv")) as f:
        reader = csv.DictReader(f, delimiter="\t")
        if reader.fieldnames and reader.fieldnames[0].startswith("#"):
            reader.fieldnames[0] = reader.fieldnames[0].lstrip("#")
        for row in reader:
            model = (row.get("model") or "").strip()
            if model and not model.startswith("#"):
                rows[model] = row
    return rows


def build_cases(selected: list[str] | None) -> list[Case]:
    known = {m for _, m, _, _ in MODELS}
    if selected:
        unknown = [m for m in selected if m not in known]
        if unknown:
            sys.exit(f"ERROR: not in the baseline list: {', '.join(unknown)}")
    params = {s: read_sim_params(d) for s, d in SUITE_REF_DIRS.items()}
    cases, problems = [], []
    for suite, model, t_end, n_steps in MODELS:
        if selected and model not in selected:
            continue
        row = params[suite].get(model)
        if row is None:
            problems.append(f"{suite}/{model}: no row in sim_params.tsv")
            continue
        got = (row["t_end"].strip(), row["n_steps"].strip())
        if got != (t_end, n_steps):
            problems.append(
                f"{suite}/{model}: sim_params.tsv has t_end={got[0]} n_steps={got[1]},"
                f" the baseline pins t_end={t_end} n_steps={n_steps}"
            )
            continue
        xml = os.path.join(SUITE_REF_DIRS[suite], "xml", f"{model}.xml")
        if not os.path.exists(xml):
            problems.append(f"{suite}/{model}: missing {xml}")
            continue
        flags = (row.get("nfsim_flags") or "").split()
        cases.append(Case(suite, model, xml, t_end, n_steps, flags))
    if problems:
        sys.exit("ERROR: run parameters disagree with the baseline:\n  " + "\n  ".join(problems))
    return cases


# ---------------------------------------------------------------------------
# RuleMonkey
# ---------------------------------------------------------------------------


def run_rm(driver: str, case: Case, timeout: float | None) -> str:
    """One run at SEED with default flags; returns stderr."""
    cmd = [driver, case.xml, case.t_end, case.n_steps, str(SEED)]
    env = {**os.environ, "RM_PRINT_TIMING": "1"}
    r = subprocess.run(
        cmd,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.PIPE,
        text=True,
        env=env,
        timeout=timeout,
    )
    if r.returncode != 0:
        raise RuntimeError(f"{case.model}: rc={r.returncode}: {r.stderr.strip()[-300:]}")
    if "[RM timing]" not in r.stderr:
        raise RuntimeError(f"{case.model}: no [RM timing] block on stderr")
    return r.stderr


def count_rules(stderr: str) -> int:
    """Rules listed in the `[RM per-rule]` block."""
    _, _, block = stderr.partition("[RM per-rule]")
    return sum(1 for line in block.splitlines() if " fires=" in line)


def time_rm(driver: str, case: Case, reps: int, timeout: float | None) -> RmResult:
    runs = []
    for _ in range(reps):
        err = run_rm(driver, case, timeout)
        runs.append((parse_timing(err), err))
    events = {info["events"] for info, _ in runs}
    if len(events) != 1:
        raise RuntimeError(f"{case.model}: event count differs between reps at one seed: {events}")
    n_events = events.pop()
    if n_events == 0:
        raise RuntimeError(f"{case.model}: zero events")
    ordered = sorted(runs, key=lambda r: r[0]["total_s"])
    info, err = ordered[(len(ordered) - 1) // 2]
    return RmResult(
        events=n_events,
        total_s=info["total_s"],
        us_per_event=info["total_s"] / n_events * 1e6,
        phases={k: info[k] for k, _ in PHASES},
        n_rules=count_rules(err),
        totals=[r[0]["total_s"] for r in runs],
    )


def largest_phase(phases: dict) -> str:
    key, name = max(PHASES, key=lambda p: phases[p[0]])
    pct = phases[key]
    if pct < DOMINANT_PHASE_PCT:
        return "evenly split"
    return f"{name} {pct:.0f}%"


# ---------------------------------------------------------------------------
# Dev-profile counters
# ---------------------------------------------------------------------------

_PROFILE_FIELDS = {
    "entries": r"per_mid:.*?\bentries=(\d+)",
    "cache_misses": r"per_mid:.*?\bcache_misses=(\d+)",
    "count_a_multi": r"recompute_calls:.*?\bcount_a_multi=(\d+)",
    "count_b_multi": r"recompute_calls:.*?\bcount_b_multi=(\d+)",
    "fenwick_a": r"recompute_calls:.*?\bfenwick_a=(\d+)",
    "fenwick_b": r"recompute_calls:.*?\bfenwick_b=(\d+)",
}


def parse_incr_profile(stderr: str) -> dict[str, int]:
    _, marker, block = stderr.partition("[incr_update profile]")
    if not marker:
        raise RuntimeError(
            "no [incr_update profile] block: build the profile driver with"
            " -DRULEMONKEY_ENABLE_DEV_PROFILES=ON"
        )
    out = {}
    for key, pattern in _PROFILE_FIELDS.items():
        m = re.search(pattern, block)
        if not m:
            raise RuntimeError(f"[incr_update profile] has no {key} counter")
        out[key] = int(m.group(1))
    return out


def profile_rm(driver: str, case: Case, timeout: float | None) -> ProfileResult:
    err = run_rm(driver, case, timeout)
    events = parse_timing(err)["events"]
    if events == 0:
        raise RuntimeError(f"{case.model}: zero events")
    c = parse_incr_profile(err)
    return ProfileResult(
        events=events,
        visits=c["entries"] / events,
        recounts=c["cache_misses"] / events,
        multi=(c["count_a_multi"] + c["count_b_multi"]) / events,
        changed=(c["fenwick_a"] + c["fenwick_b"]) / events,
    )


# ---------------------------------------------------------------------------
# NFsim
# ---------------------------------------------------------------------------

_NF_CPU_PER_EVENT = re.compile(r"([\d.eE+-]+)\s+CPU seconds/event")
_NF_VERSION = re.compile(r"NFsim v(\d+(?:\.\d+)*)")


def nfsim_cmd(nfsim: str, case: Case, out: str) -> list[str]:
    cmd = [nfsim, "-xml", case.xml, "-sim", case.t_end, "-oSteps", case.n_steps]
    cmd += ["-seed", str(SEED), "-bscb", "-o", out]
    i = 0
    flags = case.nfsim_flags
    while i < len(flags):
        if flags[i] in NF_SKIP_WITH_ARG:
            i += 2
        elif flags[i] in NF_SKIP_SOLO:
            i += 1
        else:
            cmd.append(flags[i])
            i += 1
    return cmd


def time_nfsim(
    nfsim: str, case: Case, reps: int, timeout: float | None
) -> tuple[float | None, str, str]:
    """(median µs per event or None, note, NFsim version)."""
    values, version = [], ""
    for _ in range(reps):
        with tempfile.TemporaryDirectory() as tmp:
            out = os.path.join(tmp, "out.gdat")
            try:
                r = subprocess.run(
                    nfsim_cmd(nfsim, case, out),
                    capture_output=True,
                    text=True,
                    cwd=tmp,
                    timeout=timeout,
                )
            except subprocess.TimeoutExpired:
                return None, f"timeout > {timeout:g} s", version
        text = r.stdout + r.stderr
        vm = _NF_VERSION.search(text)
        if vm:
            version = vm.group(1)
        m = _NF_CPU_PER_EVENT.search(text)
        if r.returncode != 0 or not m:
            return None, f"no timing (rc={r.returncode})", version
        values.append(float(m.group(1)) * 1e6)
    return statistics.median(values), "", version


# ---------------------------------------------------------------------------
# Report
# ---------------------------------------------------------------------------


def fmt_us(v: float | None) -> str:
    if v is None:
        return "n/a"
    if v >= 100:
        return f"{v:.0f}"
    if v >= 10:
        return f"{v:.1f}"
    return f"{v:.2f}"


def fmt_ratio(a: float | None, b: float | None) -> str:
    if a is None or b is None or b == 0:
        return "n/a"
    return f"{a / b:.2f}"


def fmt_per_event(v: float) -> str:
    return f"{v:.0f}" if v >= 10 else f"{v:.1f}"


def git_describe(path: str) -> str:
    try:
        r = subprocess.run(
            ["git", "-C", path, "rev-parse", "--short", "HEAD"],
            capture_output=True,
            text=True,
        )
        dirty = subprocess.run(
            ["git", "-C", path, "status", "--porcelain", "--untracked-files=no"],
            capture_output=True,
            text=True,
        )
    except FileNotFoundError:
        return "unknown"
    if r.returncode != 0:
        return "unknown"
    return r.stdout.strip() + ("-dirty" if dirty.stdout.strip() else "")


def show_path(path: str) -> str:
    """A path relative to the repository when it is inside it."""
    full = os.path.abspath(path)
    if full.startswith(REPO_ROOT + os.sep):
        return os.path.relpath(full, REPO_ROOT)
    return full


def machine_name() -> str:
    if sys.platform == "darwin":
        r = subprocess.run(
            ["sysctl", "-n", "machdep.cpu.brand_string"], capture_output=True, text=True
        )
        if r.returncode == 0 and r.stdout.strip():
            return r.stdout.strip()
    return platform.processor() or platform.machine()


def render(args, cases, rm, ref, nf, nf_version, nf_notes, prof) -> str:
    lines = []
    lines.append("# RuleMonkey per-event performance baseline")
    lines.append("")
    lines.append(f"- Date: {datetime.date.today().isoformat()}")
    lines.append(f"- Machine: {machine_name()}, {platform.system()} {platform.release()}")
    lines.append(f"- Script at `{git_describe(REPO_ROOT)}`")
    lines.append(f"- Driver: `{show_path(args.driver)}`")
    if args.ref_driver:
        lines.append(f"- Reference driver: `{show_path(args.ref_driver)}`")
    if args.profile_driver:
        lines.append(f"- Profile driver: `{show_path(args.profile_driver)}`")
    if args.nfsim:
        lines.append(
            f"- NFsim: {nf_version or 'unknown version'} with `-bscb` and no `-utl`,"
            " a yardstick only"
        )
    lines.append(
        f"- Seed {SEED}, default flags, median of {args.reps} runs of the engine time"
        " (`[RM timing] total`), divided by the number of events"
    )
    lines.append("")

    head = ["Model", "Rules", "RM"]
    if args.ref_driver:
        head += ["Ref", "RM / Ref"]
    if args.nfsim:
        head += ["NFsim", "RM / NFsim"]
    head += ["Largest RM phase"]
    lines.append("Engine time per event in microseconds.")
    lines.append("")
    lines.append("| " + " | ".join(head) + " |")
    lines.append("|---|" + "---:|" * (len(head) - 2) + "---|")
    for c in cases:
        r = rm[c.model]
        row = [f"`{c.model}`", str(r.n_rules), fmt_us(r.us_per_event)]
        if args.ref_driver:
            rr = ref[c.model]
            row += [fmt_us(rr.us_per_event), fmt_ratio(r.us_per_event, rr.us_per_event)]
        if args.nfsim:
            row += [fmt_us(nf[c.model]), fmt_ratio(r.us_per_event, nf[c.model])]
        row += [largest_phase(r.phases)]
        lines.append("| " + " | ".join(row) + " |")
    if args.nfsim and any(nf_notes.values()):
        lines.append("")
        for c in cases:
            if nf_notes.get(c.model):
                lines.append(f"NFsim on `{c.model}`: {nf_notes[c.model]}.")
    lines.append("")

    lines.append("Phase shares of the engine time, in percent, and the spread of the runs.")
    lines.append("")
    lines.append(
        "| Model | Events | Engine s | Min–max s | Selection | Firing | Observables | Update |"
    )
    lines.append("|---|---:|---:|---:|---:|---:|---:|---:|")
    for c in cases:
        r = rm[c.model]
        shares = [f"{r.phases[k]:.1f}" for k, _ in PHASES]
        spread = f"{min(r.totals):.3f}–{max(r.totals):.3f}"
        lines.append(
            f"| `{c.model}` | {r.events:,} | {r.total_s:.3f} | {spread} | "
            + " | ".join(shares)
            + " |"
        )
    lines.append("")

    if args.profile_driver:
        lines.append("Incremental-update work per event, from the dev-profile driver.")
        lines.append("")
        lines.append(
            "| Model | (rule, molecule) visits | Recounts | Multi-molecule matches"
            " | Counts changed (lower bound) |"
        )
        lines.append("|---|---:|---:|---:|---:|")
        for c in cases:
            p = prof[c.model]
            lines.append(
                f"| `{c.model}` | {fmt_per_event(p.visits)} | {fmt_per_event(p.recounts)}"
                f" | {fmt_per_event(p.multi)} | {p.changed:.1f} |"
            )
        lines.append("")
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__.split("\n\n")[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    ap.add_argument("--driver", default=DEFAULT_DRIVER, help="rm_driver to time")
    ap.add_argument("--ref-driver", help="second rm_driver; adds Ref and RM / Ref")
    ap.add_argument("--nfsim", action="store_true", help="add NFsim from $NFSIM_BIN")
    ap.add_argument(
        "--profile-driver",
        help="rm_driver built with -DRULEMONKEY_ENABLE_DEV_PROFILES=ON",
    )
    ap.add_argument("--models", nargs="+", help="restrict to these models")
    ap.add_argument("--reps", type=int, default=DEFAULT_REPS, help="runs per model (median)")
    ap.add_argument("--timeout", type=float, default=None, help="seconds per run")
    ap.add_argument("--output", default=DEFAULT_OUTPUT, help="Markdown report path")
    args = ap.parse_args()

    if args.reps < 1:
        ap.error("--reps must be at least 1")
    for opt in ("driver", "ref_driver", "profile_driver"):
        path = getattr(args, opt)
        if path and not os.access(path, os.X_OK):
            ap.error(f"--{opt.replace('_', '-')}: not an executable: {path}")
    nfsim = os.environ.get("NFSIM_BIN", "")
    if args.nfsim and not (nfsim and os.access(nfsim, os.X_OK)):
        ap.error("--nfsim needs NFSIM_BIN set to an NFsim executable")

    cases = build_cases(args.models)
    rm, ref, nf, nf_notes, prof = {}, {}, {}, {}, {}
    nf_version = ""
    for i, c in enumerate(cases, 1):
        print(f"[{i}/{len(cases)}] {c.model}", file=sys.stderr, flush=True)
        rm[c.model] = time_rm(args.driver, c, args.reps, args.timeout)
        msg = f"  RM {rm[c.model].us_per_event:.3g} µs/event"
        if args.ref_driver:
            ref[c.model] = time_rm(args.ref_driver, c, args.reps, args.timeout)
            msg += f"  Ref {ref[c.model].us_per_event:.3g}"
        if args.nfsim:
            nf[c.model], nf_notes[c.model], v = time_nfsim(nfsim, c, args.reps, args.timeout)
            nf_version = nf_version or v
            msg += f"  NFsim {fmt_us(nf[c.model])}"
        if args.profile_driver:
            prof[c.model] = profile_rm(args.profile_driver, c, args.timeout)
            p = prof[c.model]
            msg += f"  visits {p.visits:.0f} recounts {p.recounts:.0f}"
        print(msg, file=sys.stderr, flush=True)

    report = render(args, cases, rm, ref, nf, nf_version, nf_notes, prof)
    print(report)
    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
    with open(args.output, "w") as f:
        f.write(report + "\n")
    print(f"wrote {args.output}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
