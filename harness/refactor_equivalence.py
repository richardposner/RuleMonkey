#!/usr/bin/env python3
"""Check a refactor against RuleMonkey built at the branch's merge-base.

The efficiency work in issue #124 must not change what RuleMonkey
computes.  The oracle for a PR is RuleMonkey itself, built at the PR's
merge-base with `main`.  This script builds that reference `rm_driver`
and compares the PR's own driver against it over five suites.  NFsim
plays no part.

  --build-ref    git worktree the merge-base (or --ref-commit) into a
                 temporary directory, build its rm_driver in Release with
                 tests off, and copy it to build/reference-<sha>/rm_driver.
  --mode exact   class A (byte-identical) PRs.  Both drivers run every
                 model at seeds 1 and 2, once as is and once with
                 --species.  stdout must match byte for byte, and the
                 species files after sorting their lines.
  --mode stat    class B (stream-changing) PRs.  N single-seed replicates
                 per driver; each observable is reduced to its trapezoidal
                 time integral, and the two ensembles are compared with
                 z = (mean_new - mean_ref) / sqrt(var_new/N + var_ref/N).
                 A model fails at max |z| >= 5, or when an observable is
                 constant in both ensembles at different values.  The
                 reference replicates are cached under the reference
                 directory.
  --mode audit   every PR.  The PR's own code, built with the recount audit
                 (kRecountAudit, issue #129), runs every model once at seed
                 1 with RM_RECOUNT_AUDIT_EVERY set for about 200 audits a
                 run; the event count comes from the reference driver.  A
                 model passes if the driver exits 0.  An audit that finds a
                 stored value wrong aborts and names it.  Debug and ASan
                 builds have the audit but are slow over whole suites.  An
                 optimized driver with it:
                   cmake -S . -B build/audit -G Ninja \\
                       -DCMAKE_BUILD_TYPE=Release -DRULEMONKEY_BUILD_TESTS=OFF \\
                       -DCMAKE_CXX_FLAGS=-DRULEMONKEY_RECOUNT_AUDIT
                   cmake --build build/audit --target rm_driver

Suites, and where each takes its models and run parameters from:

  corpus            tests/reference/nfsim         benchmark_full.load_sim_params()
  basicmodels       tests/reference/basicmodels   the same, at basicmodels.REF_DIR
  feature_coverage  tests/models/feature_coverage extract_sim_params() and
                                                  rm_flags_for()
  bng_oracle        tests/bng_oracle              MODELS in tests/bng_oracle/check.py
  no_bscb           corpus and feature_coverage again, with -no-bscb in place
                    of -bscb: the only suite that draws both reactants of a
                    bimolecular rule from one complex

Usage:
  python3 harness/refactor_equivalence.py --build-ref
  python3 harness/refactor_equivalence.py --mode exact --jobs 12
  python3 harness/refactor_equivalence.py --mode exact --allow-diff --jobs 12
  python3 harness/refactor_equivalence.py --mode stat --from-exact-report \\
      --reps 200 --jobs 12
  python3 harness/refactor_equivalence.py --mode stat --quick --jobs 12
  python3 harness/refactor_equivalence.py --mode audit \\
      --audit-driver build/audit/rm_driver --jobs 12

Reports: build/refactor_equivalence_report.md (exact),
build/refactor_equivalence_stat_report.md (stat) and
build/refactor_equivalence_audit_report.md (audit); --report overrides.
Exit status 0 when every model checked passes.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import math
import os
import re
import shutil
import statistics
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import dataclass

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.abspath(os.path.join(SCRIPT_DIR, ".."))
BUILD_DIR = os.path.join(REPO_ROOT, "build")
DEFAULT_NEW_DRIVER = os.path.join(BUILD_DIR, "release", "rm_driver")
DEFAULT_EXACT_REPORT = os.path.join(BUILD_DIR, "refactor_equivalence_report.md")
DEFAULT_STAT_REPORT = os.path.join(BUILD_DIR, "refactor_equivalence_stat_report.md")
DEFAULT_AUDIT_REPORT = os.path.join(BUILD_DIR, "refactor_equivalence_audit_report.md")

sys.path.insert(0, SCRIPT_DIR)
import basicmodels  # noqa: E402
import benchmark_feature_coverage as fc  # noqa: E402
import benchmark_full as bf  # noqa: E402
from generate_basicmodels_refs import trapezoidal_integral  # noqa: E402

# benchmark_full keeps its reference root in module globals, and
# set_ref_dir() moves them.  Remember the corpus root before anything does.
CORPUS_REF_DIR = bf.REF_DIR


def _load_bng_oracle():
    """tests/bng_oracle/check.py, imported under a name that cannot clash."""
    path = os.path.join(REPO_ROOT, "tests", "bng_oracle", "check.py")
    spec = importlib.util.spec_from_file_location("bng_oracle_check", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


bng_oracle = _load_bng_oracle()

SUITES = ("corpus", "basicmodels", "feature_coverage", "bng_oracle", "no_bscb")
DEFAULT_SEEDS = (1, 2)
DEFAULT_STAT_REPS = 20
STAT_Z_FAIL = 5.0
AUDITS_PER_RUN = 200
QUICK_LIMIT_S = 5.0
DEFAULT_TIMEOUT_S = 3600
DIFF_BLOCK_START = "```differing-models"
DIFF_BLOCK_END = "```"

# What the new driver is built from.  A driver older than any of these
# would make exact mode compare the reference with itself.
SOURCE_PATHS = ("cpp", "include", "third_party", "cmake", "CMakeLists.txt")


# ---------------------------------------------------------------------------
# Models
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class Case:
    suite: str
    model: str
    xml: str
    t_end: str
    n_steps: str
    flags: tuple[str, ...]

    @property
    def key(self) -> str:
        return f"{self.suite}/{self.model}"

    def argv(self, driver: str, seed: int, extra: tuple[str, ...] = ()) -> list[str]:
        """The rm_driver command line.  Seed then flags, as every harness passes them."""
        return [
            driver,
            self.xml,
            str(self.t_end),
            str(self.n_steps),
            str(seed),
            *self.flags,
            *extra,
        ]


def _benchmark_full_cases(suite: str, ref_dir: str) -> list[Case]:
    saved = bf.REF_DIR
    bf.set_ref_dir(ref_dir)
    try:
        params = bf.load_sim_params()
        xml_dir = bf.XML_DIR
    finally:
        bf.set_ref_dir(saved)
    return [
        Case(suite, m, os.path.join(xml_dir, f"{m}.xml"), t_end, n_steps, tuple(flags))
        for m, (t_end, n_steps, flags) in sorted(params.items())
    ]


def corpus_cases() -> list[Case]:
    return _benchmark_full_cases("corpus", CORPUS_REF_DIR)


def basicmodels_cases() -> list[Case]:
    return _benchmark_full_cases("basicmodels", basicmodels.REF_DIR)


def feature_coverage_cases() -> list[Case]:
    cases = []
    for m in fc.discover_models():
        t_end, n_steps, nfsim_flags = fc.extract_sim_params(os.path.join(fc.SUITE_DIR, f"{m}.bngl"))
        cases.append(
            Case(
                "feature_coverage",
                m,
                os.path.join(fc.XML_DIR, f"{m}.xml"),
                t_end,
                n_steps,
                tuple(fc.rm_flags_for(m, nfsim_flags)),
            )
        )
    return cases


def bng_oracle_cases() -> list[Case]:
    return [
        Case(
            "bng_oracle",
            m,
            os.path.join(bng_oracle.XML_DIR, f"{m}.xml"),
            str(spec["t_end"]),
            str(spec["n_steps"]),
            tuple(spec.get("flags", ())),
        )
        for m, spec in sorted(bng_oracle.MODELS.items())
    ]


def no_bscb_cases() -> list[Case]:
    """corpus and feature_coverage, run with -no-bscb.

    rm_driver takes the last of -bscb / -no-bscb, so dropping -bscb is not
    needed for the effect; it keeps the command line unambiguous.
    """
    cases = []
    seen = {}
    for c in corpus_cases() + feature_coverage_cases():
        if c.model in seen:
            raise SystemExit(
                f"no_bscb: model name {c.model!r} is in both {seen[c.model]} and {c.suite}"
            )
        seen[c.model] = c.suite
        flags = tuple(f for f in c.flags if f != "-bscb") + ("-no-bscb",)
        cases.append(Case("no_bscb", c.model, c.xml, c.t_end, c.n_steps, flags))
    return cases


SUITE_LOADERS = {
    "corpus": corpus_cases,
    "basicmodels": basicmodels_cases,
    "feature_coverage": feature_coverage_cases,
    "bng_oracle": bng_oracle_cases,
    "no_bscb": no_bscb_cases,
}


def select_cases(suites: list[str], models: list[str] | None) -> list[Case]:
    """Every case in `suites`, narrowed to `models` (a name or suite/name)."""
    cases = [c for s in suites for c in SUITE_LOADERS[s]()]
    if not models:
        return cases
    wanted = set(models)
    picked = [c for c in cases if c.model in wanted or c.key in wanted]
    found = {c.model for c in picked} | {c.key for c in picked}
    missing = sorted(wanted - found)
    if missing:
        raise SystemExit(f"no such model in suites {','.join(suites)}: {', '.join(missing)}")
    return picked


# ---------------------------------------------------------------------------
# git and the reference build
# ---------------------------------------------------------------------------


def git(*args: str) -> str:
    return subprocess.run(
        ["git", *args], cwd=REPO_ROOT, check=True, capture_output=True, text=True
    ).stdout.strip()


def resolve_ref_commit(ref_commit: str | None) -> tuple[str, str]:
    """(full sha, short sha) of --ref-commit, or of merge-base HEAD origin/main."""
    if ref_commit:
        target = ref_commit
    else:
        try:
            target = git("merge-base", "HEAD", "origin/main")
        except subprocess.CalledProcessError as e:
            raise SystemExit(f"git merge-base HEAD origin/main failed:\n{e.stderr}") from e
    try:
        full = git("rev-parse", "--verify", f"{target}^{{commit}}")
    except subprocess.CalledProcessError as e:
        raise SystemExit(f"not a commit: {target}\n{e.stderr}") from e
    return full, git("rev-parse", "--short=7", full)


def ref_dir_for(short: str) -> str:
    return os.path.join(BUILD_DIR, f"reference-{short}")


def build_ref(full: str, short: str) -> str:
    """Build rm_driver at `full` into build/reference-<short>/.  Returns its path."""
    out_dir = ref_dir_for(short)
    dest = os.path.join(out_dir, "rm_driver")
    if os.path.exists(dest):
        print(f"reference already built: {os.path.relpath(dest, REPO_ROOT)}")
        return dest
    os.makedirs(out_dir, exist_ok=True)
    tmp = tempfile.mkdtemp(prefix=f"rm-ref-{short}-")
    src = os.path.join(tmp, "src")
    bld = os.path.join(tmp, "build")
    print(f"building reference rm_driver at {full}")
    subprocess.run(["git", "worktree", "add", "--detach", src, full], cwd=REPO_ROOT, check=True)
    try:
        subprocess.run(
            [
                "cmake",
                "-S",
                src,
                "-B",
                bld,
                "-G",
                "Ninja",
                "-DCMAKE_BUILD_TYPE=Release",
                "-DRULEMONKEY_BUILD_TESTS=OFF",
            ],
            check=True,
        )
        subprocess.run(["cmake", "--build", bld, "--target", "rm_driver"], check=True)
        shutil.copy2(os.path.join(bld, "rm_driver"), dest + ".partial")
        os.replace(dest + ".partial", dest)
        subject = git("log", "-1", "--format=%s", full)
        with open(os.path.join(out_dir, "COMMIT"), "w") as f:
            f.write(f"{full}\t{subject}\n")
    finally:
        subprocess.run(["git", "worktree", "remove", "--force", src], cwd=REPO_ROOT, check=False)
        shutil.rmtree(tmp, ignore_errors=True)
        subprocess.run(["git", "worktree", "prune"], cwd=REPO_ROOT, check=False)
    print(f"reference built: {os.path.relpath(dest, REPO_ROOT)}")
    return dest


def build_ref_command(ref_commit: str | None) -> str:
    cmd = "python3 harness/refactor_equivalence.py --build-ref"
    return cmd + (f" --ref-commit {ref_commit}" if ref_commit else "")


def check_new_driver_fresh(driver: str, rebuild: str) -> None:
    """Refuse a driver older than the sources it builds from; `rebuild` says how to renew it."""
    built = os.path.getmtime(driver)
    files = git("ls-files", "--cached", "--others", "--exclude-standard", *SOURCE_PATHS)
    stale = []
    for rel in files.splitlines():
        path = os.path.join(REPO_ROOT, rel)
        if os.path.isfile(path) and os.path.getmtime(path) > built:
            stale.append(rel)
    if stale:
        raise SystemExit(
            f"{os.path.relpath(driver, REPO_ROOT)} is older than {len(stale)} source file(s), "
            f"e.g. {stale[0]}.  Rebuild it:\n  {rebuild}"
        )


def describe_ref(ref_driver: str, ref_full: str | None) -> str:
    commit_file = os.path.join(os.path.dirname(ref_driver), "COMMIT")
    if os.path.exists(commit_file):
        with open(commit_file) as f:
            sha, _, subject = f.read().strip().partition("\t")
        return f"`{sha}` {subject}"
    if ref_full:
        return f"`{ref_full}` {git('log', '-1', '--format=%s', ref_full)}"
    return "unknown commit (from --ref-driver)"


def describe_new(new_driver: str) -> str:
    head = git("rev-parse", "HEAD")
    dirty = git("status", "--porcelain", "--", *SOURCE_PATHS)
    return f"`{head}`" + (" with uncommitted source changes" if dirty else "")


# ---------------------------------------------------------------------------
# Running rm_driver
# ---------------------------------------------------------------------------


@dataclass
class Run:
    rc: int | None  # None: timed out
    stdout: bytes
    stderr: bytes
    wall_s: float


def run_driver(argv: list[str], timeout: float, env: dict[str, str] | None = None) -> Run:
    t0 = time.monotonic()
    full_env = {**os.environ, **env} if env else None
    try:
        p = subprocess.run(argv, cwd=REPO_ROOT, capture_output=True, timeout=timeout, env=full_env)
    except subprocess.TimeoutExpired:
        return Run(None, b"", b"", time.monotonic() - t0)
    return Run(p.returncode, p.stdout, p.stderr, time.monotonic() - t0)


def _show(line: bytes | None) -> str:
    if line is None:
        return "<end of output>"
    text = line.decode("utf-8", "replace").rstrip("\n")
    return text if len(text) <= 160 else text[:157] + "..."


def first_diff(a: list[bytes], b: list[bytes]) -> tuple[int, str, str] | None:
    """(1-based line number, ref line, new line) of the first difference."""
    for i, (x, y) in enumerate(zip(a, b, strict=False)):
        if x != y:
            return i + 1, _show(x), _show(y)
    if len(a) != len(b):
        i = min(len(a), len(b))
        return (
            i + 1,
            _show(a[i] if i < len(a) else None),
            _show(b[i] if i < len(b) else None),
        )
    return None


def _tail(data: bytes, n: int = 300) -> str:
    text = data.decode("utf-8", "replace").strip()
    return text[-n:].replace("\n", " | ")


def exact_unit(
    case: Case, seed: int, variant: str, ref_driver: str, new_driver: str, timeout: float
) -> dict:
    """Run both drivers once on identical arguments and compare their output.

    variant "plain" is the one-shot run() path; "species" adds --species,
    which forces session mode, and compares the species files too.  Both
    drivers write the species file to the same path, one after the other,
    so that their command lines are identical.
    """
    out = {"key": case.key, "seed": seed, "variant": variant, "ref_wall": None}
    with tempfile.TemporaryDirectory(prefix="rm-eq-") as tmp:
        sp = os.path.join(tmp, "final.species")
        extra = ("--species", sp) if variant == "species" else ()

        def run(driver):
            if os.path.exists(sp):
                os.remove(sp)
            r = run_driver(case.argv(driver, seed, extra), timeout)
            species = None
            if variant == "species" and os.path.exists(sp):
                with open(sp, "rb") as f:
                    species = f.read()
            return r, species

        ref, ref_sp = run(ref_driver)
        new, new_sp = run(new_driver)

    if ref.rc == 0:
        out["ref_wall"] = ref.wall_s
    where = f"seed {seed}, {variant}"
    for name, r in (("ref", ref), ("new", new)):
        if r.rc is None:
            out.update(status="ERROR", detail=f"{where}: {name} timed out after {timeout:g} s")
            return out
    if ref.rc != new.rc:
        failing = ref if ref.rc != 0 else new
        out.update(
            status="DIFFERENT",
            detail=f"{where}: exit status ref {ref.rc}, new {new.rc}: {_tail(failing.stderr)}",
        )
        return out
    if ref.rc != 0:
        # Both refused the model.  The same refusal is the same behaviour,
        # but say so: such a model exercises nothing.
        if ref.stdout != new.stdout or ref.stderr != new.stderr:
            d = first_diff(ref.stderr.splitlines(True), new.stderr.splitlines(True))
            detail = f"stderr line {d[0]}: ref `{d[1]}`, new `{d[2]}`" if d else "stdout differs"
            out.update(status="DIFFERENT", detail=f"{where}: both exit {ref.rc}; {detail}")
        else:
            out.update(
                status="IDENTICAL", detail=f"{where}: both exit {ref.rc}: {_tail(ref.stderr)}"
            )
        return out
    if ref.stdout != new.stdout:
        d = first_diff(ref.stdout.splitlines(True), new.stdout.splitlines(True))
        out.update(
            status="DIFFERENT",
            detail=f"{where}: stdout line {d[0]}: ref `{d[1]}`, new `{d[2]}`",
        )
        return out
    if variant == "species":
        if ref_sp is None or new_sp is None:
            missing = "ref" if ref_sp is None else "new"
            out.update(status="ERROR", detail=f"{where}: {missing} wrote no species file")
            return out
        a = sorted(ref_sp.splitlines(True))
        b = sorted(new_sp.splitlines(True))
        if a != b:
            d = first_diff(a, b)
            out.update(
                status="DIFFERENT",
                detail=f"{where}: sorted species line {d[0]}: ref `{d[1]}`, new `{d[2]}`",
            )
            return out
    out.update(status="IDENTICAL", detail="")
    return out


# ---------------------------------------------------------------------------
# --quick: reference run times, measured once per reference
# ---------------------------------------------------------------------------


def timings_path(ref_driver: str) -> str:
    return os.path.join(os.path.dirname(ref_driver), "timings.tsv")


def load_timings(ref_driver: str) -> dict[str, tuple[float, bool]]:
    """{suite/model: (seconds, complete)}.  complete False: a lower bound."""
    out = {}
    path = timings_path(ref_driver)
    if not os.path.exists(path):
        return out
    with open(path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            key, value = line.rstrip("\n").split("\t")
            out[key] = (float(value.rstrip("+")), not value.endswith("+"))
    return out


def save_timings(ref_driver: str, timings: dict[str, tuple[float, bool]]) -> None:
    path = timings_path(ref_driver)
    with open(path + ".partial", "w") as f:
        f.write("# suite/model\treference seconds at seed 1 ('+': a lower bound)\n")
        for key in sorted(timings):
            s, complete = timings[key]
            f.write(f"{key}\t{s:.3f}{'' if complete else '+'}\n")
    os.replace(path + ".partial", path)


def probe_unit(case: Case, ref_driver: str) -> tuple[str, float, bool]:
    r = run_driver(case.argv(ref_driver, 1), QUICK_LIMIT_S)
    if r.rc is None:
        return case.key, QUICK_LIMIT_S, False
    return case.key, r.wall_s, True


def quick_filter(cases: list[Case], ref_driver: str, jobs: int) -> tuple[list[Case], list[Case]]:
    """(kept, skipped): skip models whose reference run takes over QUICK_LIMIT_S."""
    timings = load_timings(ref_driver)
    todo = [c for c in cases if c.key not in timings]
    if todo:
        print(f"--quick: timing {len(todo)} reference run(s), {QUICK_LIMIT_S:g} s cap each")
        with ProcessPoolExecutor(max_workers=jobs) as pool:
            for fut in as_completed([pool.submit(probe_unit, c, ref_driver) for c in todo]):
                key, s, complete = fut.result()
                timings[key] = (s, complete)
        save_timings(ref_driver, timings)
    kept, skipped = [], []
    for c in cases:
        s, complete = timings[c.key]
        (kept if complete and s <= QUICK_LIMIT_S else skipped).append(c)
    return kept, skipped


def record_timings(ref_driver: str, measured: dict[str, float]) -> None:
    """Store seed-1 reference times from an exact run, where none is complete yet."""
    timings = load_timings(ref_driver)
    changed = False
    for key, s in measured.items():
        if key not in timings or not timings[key][1]:
            timings[key] = (s, True)
            changed = True
    if changed:
        save_timings(ref_driver, timings)


# ---------------------------------------------------------------------------
# Exact mode
# ---------------------------------------------------------------------------


def run_exact(args, cases, skipped, ref_driver, new_driver, header) -> int:
    seeds = args.seeds
    units = [(c, s, v) for c in cases for s in seeds for v in ("plain", "species")]
    order = load_timings(ref_driver)
    # Longest first, so the slow models do not all start at the end.
    units.sort(key=lambda u: -order.get(u[0].key, (math.inf, False))[0])
    print(
        f"exact: {len(cases)} models x {len(seeds)} seeds x 2 variants = {len(units)} runs per "
        f"driver, {args.jobs} job(s)"
    )
    results: dict[str, list[dict]] = {c.key: [] for c in cases}
    measured: dict[str, float] = {}
    done = 0
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        futs = [
            pool.submit(exact_unit, c, s, v, ref_driver, new_driver, args.timeout)
            for c, s, v in units
        ]
        for fut in as_completed(futs):
            r = fut.result()
            results[r["key"]].append(r)
            done += 1
            if r["seed"] == 1 and r["variant"] == "plain" and r["ref_wall"] is not None:
                measured[r["key"]] = r["ref_wall"]
            if r["status"] != "IDENTICAL" or len(results[r["key"]]) == 2 * len(seeds):
                status = model_status(results[r["key"]])
                print(f"[{done}/{len(units)}] {status:9s} {r['key']}", flush=True)
    record_timings(ref_driver, measured)

    rows = []
    for c in cases:
        rs = sorted(results[c.key], key=lambda r: (r["seed"], r["variant"]))
        status = model_status(rs)
        bad = [r for r in rs if r["status"] != "IDENTICAL"]
        notes = [r["detail"] for r in rs if r["status"] == "IDENTICAL" and r["detail"]]
        detail = bad[0]["detail"] if bad else (notes[0] if notes else "")
        rows.append((c, status, detail))
    write_exact_report(args.report, header, args, rows, skipped)
    n_bad = sum(1 for _, s, _ in rows if s != "IDENTICAL")
    print(f"\n{len(rows) - n_bad} of {len(rows)} models IDENTICAL; report: {args.report}")
    if n_bad and not args.allow_diff:
        return 1
    if any(s == "ERROR" for _, s, _ in rows):
        return 1
    return 0


def model_status(rs: list[dict]) -> str:
    statuses = {r["status"] for r in rs}
    if "ERROR" in statuses:
        return "ERROR"
    if "DIFFERENT" in statuses:
        return "DIFFERENT"
    return "IDENTICAL"


def write_exact_report(path, header, args, rows, skipped) -> None:
    os.makedirs(os.path.dirname(path), exist_ok=True)
    by_suite: dict[str, dict[str, int]] = {}
    for c, s, _ in rows:
        d = by_suite.setdefault(c.suite, {"IDENTICAL": 0, "DIFFERENT": 0, "ERROR": 0, "skip": 0})
        d[s] += 1
    for c in skipped:
        by_suite.setdefault(c.suite, {"IDENTICAL": 0, "DIFFERENT": 0, "ERROR": 0, "skip": 0})
        by_suite[c.suite]["skip"] += 1
    with open(path, "w") as f:
        f.write("# Refactor equivalence: exact mode\n\n")
        f.write(header)
        f.write(f"- Seeds: {', '.join(map(str, args.seeds))}; each run as is and with --species\n")
        if args.quick:
            f.write(
                f"- --quick: {len(skipped)} model(s) skipped "
                f"(reference run over {QUICK_LIMIT_S:g} s)\n"
            )
        n_same = sum(1 for _, s, _ in rows if s == "IDENTICAL")
        f.write(f"- Result: {n_same} of {len(rows)} models IDENTICAL\n\n")
        f.write("| Suite | Identical | Different | Error | Skipped |\n|---|---:|---:|---:|---:|\n")
        for suite in SUITES:
            if suite in by_suite:
                d = by_suite[suite]
                f.write(
                    f"| {suite} | {d['IDENTICAL']} | {d['DIFFERENT']} | {d['ERROR']} | "
                    f"{d['skip']} |\n"
                )
        f.write("\n## Differing models\n\n")
        f.write("Read by `--mode stat --from-exact-report`.\n\n")
        f.write(DIFF_BLOCK_START + "\n")
        for c, s, _ in rows:
            if s != "IDENTICAL":
                f.write(f"{c.suite}\t{c.model}\n")
        f.write(DIFF_BLOCK_END + "\n\n")
        f.write("## Models\n\n| Suite | Model | Status | First difference |\n|---|---|---|---|\n")
        for c, s, detail in rows:
            f.write(f"| {c.suite} | {c.model} | {s} | {detail.replace('|', '¦')} |\n")
        if skipped:
            f.write("\n## Skipped by --quick\n\n")
            f.write(", ".join(c.key for c in skipped) + "\n")


def read_exact_report(path: str) -> list[str]:
    """The suite/model keys in an exact report's differing-models block."""
    if not os.path.exists(path):
        raise SystemExit(f"no exact report at {path}; run --mode exact --allow-diff first")
    keys, inside, found = [], False, False
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if line == DIFF_BLOCK_START:
                inside, found = True, True
            elif inside and line == DIFF_BLOCK_END:
                break
            elif inside and line:
                suite, model = line.split("\t")
                keys.append(f"{suite}/{model}")
    if not found:
        raise SystemExit(f"{path} has no differing-models block; is it an exact-mode report?")
    return keys


# ---------------------------------------------------------------------------
# Stat mode
# ---------------------------------------------------------------------------


def ensemble_dir(ref_driver: str, case: Case) -> str:
    return os.path.join(os.path.dirname(ref_driver), "ensembles", case.suite, case.model)


def ensemble_key(case: Case) -> str:
    """What a cached reference replicate depends on besides the commit and seed."""
    with open(case.xml, "rb") as f:
        xml_sha = hashlib.sha256(f.read()).hexdigest()
    args = " ".join(case.argv("rm_driver", 0)[2:4] + list(case.flags))
    return f"xml_sha256\t{xml_sha}\nargs\t{args}\n"


def prepare_ensemble_cache(ref_driver: str, case: Case) -> str:
    """The cache directory for `case`, emptied if it was made for other inputs."""
    d = ensemble_dir(ref_driver, case)
    key = ensemble_key(case)
    key_path = os.path.join(d, "KEY")
    if os.path.exists(key_path):
        with open(key_path) as f:
            if f.read() == key:
                return d
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(d)
    with open(key_path, "w") as f:
        f.write(key)
    return d


def stat_unit(case: Case, driver: str, seed: int, timeout: float, cache: str | None) -> dict:
    r = run_driver(case.argv(driver, seed), timeout)
    out = {"key": case.key, "seed": seed, "ref": cache is not None}
    if r.rc is None:
        out["error"] = f"seed {seed}: timed out after {timeout:g} s"
    elif r.rc != 0:
        out["error"] = f"seed {seed}: exit {r.rc}: {_tail(r.stderr)}"
    else:
        out["text"] = r.stdout.decode()
        if cache is not None:
            path = os.path.join(cache, f"seed_{seed}.gdat")
            with open(path + ".partial", "w") as f:
                f.write(out["text"])
            os.replace(path + ".partial", path)
    return out


def two_sample_z(a: list[float], b: list[float]) -> float:
    """(mean_b - mean_a) / sqrt(var_a/n_a + var_b/n_b); 0 for two equal constants."""
    ma, mb = statistics.fmean(a), statistics.fmean(b)
    va = statistics.variance(a) if len(a) > 1 else 0.0
    vb = statistics.variance(b) if len(b) > 1 else 0.0
    se = math.sqrt(va / len(a) + vb / len(b))
    if se == 0.0:
        return 0.0 if ma == mb else math.inf
    return (mb - ma) / se


def compare_ensembles(ref_texts: list[str], new_texts: list[str]) -> dict:
    ref = [bf.parse_gdat(t) for t in ref_texts]
    new = [bf.parse_gdat(t) for t in new_texts]
    headers = ref[0][0]
    times = [row[0] for row in ref[0][1]]
    for which, reps in (("ref", ref), ("new", new)):
        for h, rows in reps:
            if h != headers:
                return {"verdict": "FAIL", "detail": f"{which} header differs: {h} vs {headers}"}
            if [row[0] for row in rows] != times:
                return {"verdict": "FAIL", "detail": f"{which} output times differ"}
            # A NaN makes z NaN, and NaN >= STAT_Z_FAIL is false, so it
            # passed (issue #221).  The harnesses ask for no functions, so a
            # value that is not finite is a bug on whichever side printed it.
            for row in rows:
                for j, v in enumerate(row):
                    if not math.isfinite(v):
                        where = f"{headers[j]} at t={row[0]:g}"
                        return {"verdict": "FAIL", "detail": f"{which} output has {v} in {where}"}

    worst = (0.0, "", "")  # (|z|, observable, note)
    screen = (0.0, "", 0.0)  # (|z|, observable, time)
    for j in range(1, len(headers)):
        obs = headers[j]
        i_ref = [trapezoidal_integral(times, [row[j] for row in rows]) for _, rows in ref]
        i_new = [trapezoidal_integral(times, [row[j] for row in rows]) for _, rows in new]
        z = two_sample_z(i_ref, i_new)
        note = ""
        if math.isinf(z):
            note = f"constant in both: ref {i_ref[0]:.6g}, new {i_new[0]:.6g}"
        if abs(z) > worst[0] or (not worst[1]):
            worst = (abs(z), obs, note)
        for ti, t in enumerate(times):
            zt = abs(
                two_sample_z([rows[ti][j] for _, rows in ref], [rows[ti][j] for _, rows in new])
            )
            if zt > screen[0]:
                screen = (zt, obs, t)
    verdict = "FAIL" if worst[0] >= STAT_Z_FAIL else "PASS"
    return {
        "verdict": verdict,
        "z": worst[0],
        "obs": worst[1],
        "note": worst[2],
        "screen_z": screen[0],
        "screen_at": f"{screen[1]} @ t={screen[2]:g}" if screen[1] else "",
    }


def run_stat(args, cases, skipped, ref_driver, new_driver, header) -> int:
    seeds = list(range(1, args.reps + 1))
    ref_texts: dict[str, dict[int, str]] = {c.key: {} for c in cases}
    new_texts: dict[str, dict[int, str]] = {c.key: {} for c in cases}
    errors: dict[str, str] = {}
    jobs = []
    n_cached = 0
    for c in cases:
        cache = prepare_ensemble_cache(ref_driver, c)
        for s in seeds:
            path = os.path.join(cache, f"seed_{s}.gdat")
            if os.path.exists(path):
                with open(path) as f:
                    ref_texts[c.key][s] = f.read()
                n_cached += 1
            else:
                jobs.append((c, ref_driver, s, cache))
            jobs.append((c, new_driver, s, None))
    print(
        f"stat: {len(cases)} models x {args.reps} reps; {n_cached} reference replicate(s) "
        f"cached, {len(jobs)} run(s) to make, {args.jobs} job(s)"
    )
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        futs = [pool.submit(stat_unit, c, d, s, args.timeout, cache) for c, d, s, cache in jobs]
        for i, fut in enumerate(as_completed(futs), 1):
            r = fut.result()
            if "error" in r:
                which = "ref" if r["ref"] else "new"
                errors.setdefault(r["key"], f"{which} {r['error']}")
            else:
                (ref_texts if r["ref"] else new_texts)[r["key"]][r["seed"]] = r["text"]
            if i % 200 == 0 or i == len(futs):
                print(f"  {i}/{len(futs)} runs done", flush=True)

    rows = []
    for c in cases:
        if c.key in errors:
            res = {"verdict": "ERROR", "detail": errors[c.key]}
        else:
            res = compare_ensembles(
                [ref_texts[c.key][s] for s in seeds], [new_texts[c.key][s] for s in seeds]
            )
        rows.append((c, res))
        z = f" max |z| {res['z']:.2f} ({res['obs']})" if "z" in res else ""
        print(f"{res['verdict']:5s} {c.key}{z}", flush=True)
    write_stat_report(args.report, header, args, rows, skipped)
    n_bad = sum(1 for _, r in rows if r["verdict"] != "PASS")
    print(f"\n{len(rows) - n_bad} of {len(rows)} models PASS; report: {args.report}")
    return 1 if n_bad else 0


def write_stat_report(path, header, args, rows, skipped) -> None:
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.write("# Refactor equivalence: stat mode\n\n")
        f.write(header)
        f.write(
            f"- Replicates: {args.reps} per driver, seeds 1..{args.reps}.  "
            f"FAIL at max |z| >= {STAT_Z_FAIL:g} on an observable's time integral.  "
            "The per-time-point screen does not gate.\n"
        )
        if args.quick:
            f.write(
                f"- --quick: {len(skipped)} model(s) skipped "
                f"(reference run over {QUICK_LIMIT_S:g} s)\n"
            )
        n_pass = sum(1 for _, r in rows if r["verdict"] == "PASS")
        f.write(f"- Result: {n_pass} of {len(rows)} models PASS\n\n")
        f.write(
            "| Suite | Model | Verdict | max abs z, integral | Observable | "
            "Screen max abs z | At |\n|---|---|---|---:|---|---:|---|\n"
        )
        for c, r in rows:
            if "z" in r:
                obs = r["obs"] + (f" ({r['note']})" if r["note"] else "")
                f.write(
                    f"| {c.suite} | {c.model} | {r['verdict']} | {r['z']:.2f} | {obs} | "
                    f"{r['screen_z']:.2f} | {r['screen_at']} |\n"
                )
            else:
                f.write(f"| {c.suite} | {c.model} | {r['verdict']} | | {r['detail']} | | |\n")
        if skipped:
            f.write("\n## Skipped by --quick\n\n")
            f.write(", ".join(c.key for c in skipped) + "\n")


# ---------------------------------------------------------------------------
# Audit mode
# ---------------------------------------------------------------------------


def audit_unit(case: Case, ref_driver: str, audit_driver: str, timeout: float) -> dict:
    """Count the case's events on the reference, then run it once under the audit."""
    out = {"key": case.key, "events": None, "every": None, "audits": None, "wall": None}
    ref = run_driver(case.argv(ref_driver, 1), timeout, {"RM_PRINT_TIMING": "1"})
    m = re.search(rb"\[RM timing\] events=(\d+)", ref.stderr)
    if ref.rc != 0 or m is None:
        why = f"timed out after {timeout:g} s" if ref.rc is None else f"exit {ref.rc}"
        out.update(status="ERROR", detail=f"no event count from ref ({why}): {_tail(ref.stderr)}")
        return out
    events = int(m.group(1))
    every = max(1, events // AUDITS_PER_RUN)
    env = {"RM_PRINT_TIMING": "1", "RM_RECOUNT_AUDIT_EVERY": str(every)}
    r = run_driver(case.argv(audit_driver, 1), timeout, env)
    m = re.search(rb"\[recount_audit\] audits=(\d+)", r.stderr)
    out.update(events=events, every=every, wall=r.wall_s, audits=int(m.group(1)) if m else None)
    if r.rc is None:
        out.update(status="ERROR", detail=f"timed out after {timeout:g} s")
    elif r.rc != 0:
        out.update(status="FAIL", detail=f"exit {r.rc}: {_tail(r.stderr)}")
    elif not out["audits"]:
        # Without this, a driver that has no audit passes every model.
        out.update(status="ERROR", detail="the run made no audit; is the driver built with it?")
    else:
        out.update(status="PASS", detail="")
    return out


def run_audit(args, cases, skipped, ref_driver, audit_driver, header) -> int:
    order = load_timings(ref_driver)
    # Longest first, so the slow models do not all start at the end.
    todo = sorted(cases, key=lambda c: -order.get(c.key, (math.inf, False))[0])
    print(f"audit: {len(cases)} models at seed 1, {args.jobs} job(s)")
    results = {}
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        futs = [pool.submit(audit_unit, c, ref_driver, audit_driver, args.timeout) for c in todo]
        for i, fut in enumerate(as_completed(futs), 1):
            r = fut.result()
            results[r["key"]] = r
            detail = f"  {r['detail']}" if r["detail"] else ""
            print(f"[{i}/{len(futs)}] {r['status']:5s} {r['key']}{detail}", flush=True)
    rows = [(c, results[c.key]) for c in cases]
    write_audit_report(args.report, header, args, rows, skipped)
    n_pass = sum(1 for _, r in rows if r["status"] == "PASS")
    print(f"\n{n_pass} of {len(rows)} models PASS; report: {args.report}")
    return 0 if n_pass == len(rows) else 1


def write_audit_report(path, header, args, rows, skipped) -> None:
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.write("# Refactor equivalence: audit mode\n\n")
        f.write(header)
        f.write(f"- Seed 1, about {AUDITS_PER_RUN} audits a run\n")
        if args.quick:
            f.write(
                f"- --quick: {len(skipped)} model(s) skipped "
                f"(reference run over {QUICK_LIMIT_S:g} s)\n"
            )
        n_pass = sum(1 for _, r in rows if r["status"] == "PASS")
        n_audits = sum(r["audits"] or 0 for _, r in rows)
        f.write(f"- Result: {n_pass} of {len(rows)} models PASS, {n_audits:,} audits\n\n")
        f.write("| Suite | Pass | Fail | Error |\n|---|---:|---:|---:|\n")
        for suite in SUITES:
            got = [r["status"] for c, r in rows if c.suite == suite]
            if got:
                counts = " | ".join(str(got.count(s)) for s in ("PASS", "FAIL", "ERROR"))
                f.write(f"| {suite} | {counts} |\n")
        f.write(
            "\n| Suite | Model | Status | Events | Audit every | Audits | Seconds | Detail |\n"
            "|---|---|---|---:|---:|---:|---:|---|\n"
        )
        for c, r in rows:
            nums = " | ".join("" if r[k] is None else str(r[k]) for k in ("events", "every"))
            audits = "" if r["audits"] is None else r["audits"]
            wall = "" if r["wall"] is None else f"{r['wall']:.1f}"
            f.write(
                f"| {c.suite} | {c.model} | {r['status']} | {nums} | {audits} | {wall} | "
                f"{r['detail'].replace('|', '¦')} |\n"
            )
        if skipped:
            f.write("\n## Skipped by --quick\n\n")
            f.write(", ".join(c.key for c in skipped) + "\n")


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------


def parse_args(argv=None):
    p = argparse.ArgumentParser(
        description=__doc__.split("\n\n")[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="\n\n".join(__doc__.split("\n\n")[1:]),
    )
    p.add_argument("--build-ref", action="store_true", help="build the reference rm_driver")
    p.add_argument("--ref-commit", help="reference commit (default: merge-base HEAD origin/main)")
    p.add_argument("--ref-driver", help="reference rm_driver (default: build/reference-<sha>/)")
    p.add_argument("--new-driver", default=DEFAULT_NEW_DRIVER, help="driver under test")
    p.add_argument(
        "--audit-driver", help="audit mode: the PR's rm_driver, built with the recount audit"
    )
    p.add_argument("--mode", choices=("exact", "stat", "audit"))
    p.add_argument(
        "--suite",
        action="append",
        help=f"suite(s) to run, comma-separated or repeated (default: all of {','.join(SUITES)})",
    )
    p.add_argument("--models", help="comma-separated model names, or suite/model")
    p.add_argument(
        "--seeds",
        default=",".join(map(str, DEFAULT_SEEDS)),
        help="exact mode: comma-separated seeds (default 1,2)",
    )
    p.add_argument(
        "--allow-diff",
        action="store_true",
        help="exact mode: exit 0 even if models differ (errors still fail)",
    )
    p.add_argument(
        "--reps", type=int, default=DEFAULT_STAT_REPS, help="stat mode: replicates per driver"
    )
    p.add_argument(
        "--from-exact-report",
        nargs="?",
        const=DEFAULT_EXACT_REPORT,
        metavar="PATH",
        help=f"stat mode: take the DIFFERENT models of an exact report (default {os.path.relpath(DEFAULT_EXACT_REPORT, REPO_ROOT)})",
    )
    p.add_argument("--jobs", type=int, default=1, help="parallel runs (default 1)")
    p.add_argument(
        "--quick",
        action="store_true",
        help=f"skip models whose reference run takes over {QUICK_LIMIT_S:g} s (timed once, cached)",
    )
    p.add_argument(
        "--timeout",
        type=float,
        default=DEFAULT_TIMEOUT_S,
        help=f"seconds per rm_driver run (default {DEFAULT_TIMEOUT_S})",
    )
    p.add_argument("--report", help="report path")
    args = p.parse_args(argv)

    suites = []
    for s in args.suite or [",".join(SUITES)]:
        suites.extend(x for x in s.split(",") if x)
    for s in suites:
        if s not in SUITES:
            p.error(f"unknown suite {s!r}; choose from {', '.join(SUITES)}")
    args.suites = list(dict.fromkeys(suites))
    args.seeds = [int(s) for s in args.seeds.split(",") if s]
    args.model_list = [m for m in (args.models or "").split(",") if m] or None
    if args.mode is None and not args.build_ref:
        p.error("give --mode exact, --mode stat, --mode audit, or --build-ref")
    if (args.mode == "audit") != (args.audit_driver is not None):
        p.error("--mode audit and --audit-driver go together")
    if args.from_exact_report and args.mode != "stat":
        p.error("--from-exact-report goes with --mode stat")
    if args.from_exact_report and args.model_list:
        p.error("give --models or --from-exact-report, not both")
    if args.reps < 2:
        p.error("--reps must be at least 2")
    if args.report is None:
        args.report = {"stat": DEFAULT_STAT_REPORT, "audit": DEFAULT_AUDIT_REPORT}.get(
            args.mode, DEFAULT_EXACT_REPORT
        )
    return args


def main(argv=None) -> int:
    args = parse_args(argv)

    ref_full = None
    if args.ref_driver:
        ref_driver = os.path.abspath(args.ref_driver)
        if args.build_ref:
            raise SystemExit("--build-ref builds into build/reference-<sha>/; drop --ref-driver")
    else:
        ref_full, ref_short = resolve_ref_commit(args.ref_commit)
        ref_driver = os.path.join(ref_dir_for(ref_short), "rm_driver")
        if args.build_ref:
            build_ref(ref_full, ref_short)
    if args.mode is None:
        return 0
    if not os.path.exists(ref_driver):
        raise SystemExit(
            f"no reference driver at {os.path.relpath(ref_driver, REPO_ROOT)}.  Build it with:\n"
            f"  {build_ref_command(args.ref_commit)}"
        )
    new_driver = os.path.abspath(args.audit_driver or args.new_driver)
    if not os.path.exists(new_driver):
        if args.mode == "audit":
            raise SystemExit(f"no driver at {new_driver}; --help says how to build one")
        raise SystemExit(
            f"no driver at {new_driver}.  Build it with:\n"
            "  cmake --preset release && cmake --build --preset release --target rm_driver"
        )
    if args.mode == "audit":
        # Wherever it is: an old one would pass the code it was built from.
        check_new_driver_fresh(
            new_driver,
            f"cmake --build {os.path.relpath(os.path.dirname(new_driver), REPO_ROOT)} "
            "--target rm_driver",
        )
    elif new_driver == os.path.abspath(DEFAULT_NEW_DRIVER):
        check_new_driver_fresh(new_driver, "cmake --build --preset release --target rm_driver")

    if args.from_exact_report:
        keys = read_exact_report(args.from_exact_report)
        if not keys:
            print(f"{args.from_exact_report} lists no differing models; nothing to do")
            return 0
        suites = list(dict.fromkeys(k.split("/", 1)[0] for k in keys))
        cases = select_cases(suites, keys)
    else:
        cases = select_cases(args.suites, args.model_list)
    missing = [c for c in cases if not os.path.exists(c.xml)]
    if missing:
        raise SystemExit("missing XML: " + ", ".join(c.xml for c in missing))

    skipped = []
    if args.quick:
        cases, skipped = quick_filter(cases, ref_driver, args.jobs)
        print(f"--quick: {len(cases)} model(s) kept, {len(skipped)} skipped")

    ref_desc = describe_ref(ref_driver, ref_full)
    header = (
        f"- Reference: {ref_desc}\n"
        f"  - driver: `{os.path.relpath(ref_driver, REPO_ROOT)}`\n"
        f"- New: {describe_new(new_driver)}\n"
        f"  - driver: `{os.path.relpath(new_driver, REPO_ROOT)}`\n"
        f"- Suites: {', '.join(dict.fromkeys(c.suite for c in cases + skipped))}\n"
    )
    print(f"reference: {ref_desc}")
    if args.mode == "exact":
        return run_exact(args, cases, skipped, ref_driver, new_driver, header)
    if args.mode == "audit":
        return run_audit(args, cases, skipped, ref_driver, new_driver, header)
    return run_stat(args, cases, skipped, ref_driver, new_driver, header)


if __name__ == "__main__":
    sys.exit(main())
