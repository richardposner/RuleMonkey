#!/usr/bin/env python3
"""Feature-coverage benchmark suite for RuleMonkey.

Tests BNGL features via small, fast models (≤600 molecules, <5s each)
plus a stress tier at larger scale to catch size-dependent bugs.
Designed for fast iteration during development.

Model families (filter via --tier; default `all` runs every family):
  - ft_*    (42 models)  base coverage:  one small model per BNGL feature
                         (--tier base)
  - combo_*  (8 models)  feature interactions that have caused past bugs
                         (--tier combinations)
  - edg_*   (20 models)  edge-case stress probes designed to break RM
                         (no dedicated --tier flag; included by default)
  - nf_*     (3 models)  network-free-only constructs (NFsim ref only)
                         (--tier network-free)
  - ss_*     (4 models)  steady-state / longer-sim-time models exercising
                         incremental bookkeeping (--tier stress)

Default (no --tier) runs all 77 models.

Reference data:
  - Default (fast): NFsim refs from tests/models/feature_coverage/reference/nfsim/;
                    for the NFSIM_UNRELIABLE models, a BNG2 SSA ensemble
                    (reference/ssa/, SSA_VERDICT_REPS reps) and the BNG2 ODE
                    (reference/ode/) instead.  Every verdict is a tz.
  - --full mode:    Also reads ODE/SSA refs for cross-checking
  - References are vendored in-tree at tests/models/feature_coverage/reference/.
    If a ref is missing, the script tries to regenerate it via NFSIM_BIN and
    BNG2 (env-overridable). The cleanroom does not vendor those binaries —
    set NFSIM_BIN and BNG2 explicitly when adding a new model. Otherwise
    the missing-ref model is reported NO_REF and the run exits 1, since it
    tested nothing.  SSA refs are made by
    BNG2_SSA (default ~/Simulations/BioNetGen-2.9.3/BNG2.pl), never by a
    release in BIASED_SSA_VERSIONS.

Usage:
  python3 harness/benchmark_feature_coverage.py                  # all 77 models
  python3 harness/benchmark_feature_coverage.py --reps 5         # more RM reps
  python3 harness/benchmark_feature_coverage.py --full           # + ODE/SSA refs
  python3 harness/benchmark_feature_coverage.py --tier base      # ft_* only (42 models)
  python3 harness/benchmark_feature_coverage.py ft_bond_wildcards combo_strict_product_plus

  # Reference regeneration (requires NFSIM_BIN and BNG2 binaries):
  python3 harness/benchmark_feature_coverage.py --force-refs <model>     # regen + run
  python3 harness/benchmark_feature_coverage.py --generate-refs <model>  # regen only, skip RM

Exit status:
  0  every model PASSed (or was skipped on request)
  1  a model FAILed -- the comparison or an invariant failed, RM's output
     has no column for a reference observable, or an RM rep crashed, exited
     nonzero, timed out, or printed anything but the n_steps + 1 evenly
     spaced rows from 0 to t_end it was asked for, in finite numbers -- or
     went untested: ERROR (no XML) or NO_REF (no verdict reference)
  2  no rm_driver, --reps below 1, a model named on the command line that
     is not in the suite, a tier or suite with no models, or the reference
     tree does not match its MANIFEST.tsv
"""

import argparse
import glob
import math
import os
import re
import shutil
import statistics
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor, as_completed

import _rep_failure
from _rep_failure import RepFailure

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.abspath(os.path.join(SCRIPT_DIR, ".."))

# rm_driver: built from this repo. Override via RM_DRIVER env var.
RM_DRIVER = os.environ.get(
    "RM_DRIVER",
    os.path.join(REPO_ROOT, "build", "release", "rm_driver"),
)

# NFsim and BNG2 are external.  The cleanroom does not vendor them.
# They are only needed when regenerating references for a model whose
# ref files don't already exist in
# tests/models/feature_coverage/reference/.  Set NFSIM_BIN and BNG2
# in the environment to point at local installations.
NFSIM = os.environ.get("NFSIM_BIN", "")
BNG2 = os.environ.get(
    "BNG2",
    os.path.expanduser("~/Simulations/BioNetGen-2.9.6/BNG2.pl"),
)
# The BNG2 that makes the SSA references: 2.9.3, never a release in
# BIASED_SSA_VERSIONS.
BNG2_SSA = os.environ.get(
    "BNG2_SSA",
    os.path.expanduser("~/Simulations/BioNetGen-2.9.3/BNG2.pl"),
)

# BioNetGen releases whose network SSA (run_network -p ssa) gives the wrong
# distribution over seeds, so an SSA reference made with one would be wrong.
# 2.9.4 and 2.9.5 seed with rand(), and on macOS its first value after
# srand(seed) is 16807*seed for small seeds, so with the seeds 1..N used here
# the first waiting time is set by the seed and runs with nearby seeds are
# correlated (https://github.com/RuleWorld/bionetgen/issues/367; Linux
# untested).  Here it shifted every trajectory late by up to one output step:
# on edg_deep_param_chain, where A is Poisson with mean 5t, 2.9.5 read A(0.5) =
# 0 in 10000 of 10000 reps and the time integral of A 2.6% low (z = -29).
# 2.9.5's run_network also refuses an MM reaction with other than two
# products (ft_mm_ratelaw_sym).  The same set is in
# tests/bng_oracle/generate_references.py.
# 2.9.6 draws from a portable generator (RuleWorld/bionetgen#371) and is
# not biased: seeds 1-100 at rate 0.5, sampled at t = 2.5, give 25 zeros
# and a mean of 1.23 against an exact 28.7% and 1.25.
BIASED_SSA_VERSIONS = {"2.9.4", "2.9.5"}


def _bng_version(bng2):
    """The release a BNG2.pl belongs to, from the VERSION file beside it."""
    try:
        with open(os.path.join(os.path.dirname(os.path.abspath(bng2)), "VERSION")) as f:
            return f.read().strip()
    except OSError:
        return "unknown"


def _bng2_env(bng2=None):
    """Environment for a BNG2 subprocess: BNGPATH pinned to BNG2's own tree.

    BNG2.pl loads its Perl modules from $BNGPATH ahead of its own directory,
    and run_network from $BNGPATH/bin.  A BNGPATH left over from another
    install therefore runs that install's BioNetGen under this one's BNG2.pl
    path: with BNGPATH set to a 2.9.3 tree, the 2.9.5 BNG2.pl prints
    "BioNetGen version 2.9.3" and cannot parse tfun().
    """
    bng2 = bng2 or BNG2
    return {**os.environ, "BNGPATH": os.path.dirname(os.path.abspath(bng2))}


SUITE_DIR = os.path.join(REPO_ROOT, "tests", "models", "feature_coverage")
XML_DIR = os.path.join(SUITE_DIR, "xml")
REF_DIR = os.path.join(SUITE_DIR, "reference")
ODE_DIR = os.path.join(REF_DIR, "ode")
SSA_DIR = os.path.join(REF_DIR, "ssa")
NFSIM_DIR = os.path.join(REF_DIR, "nfsim")

REPORT_PATH = os.path.join(REPO_ROOT, "build", "feature_coverage_report.md")

DEFAULT_REPS = 5
DEFAULT_NFSIM_REPS = 20  # enough for stable z-scores with small models
DEFAULT_SSA_REPS = 10  # --full's informational SSA refs; not a verdict
# The BNG2 SSA ensemble that is the verdict reference for a model in
# NFSIM_UNRELIABLE.  The tz divides by RuleMonkey's own standard error and
# takes the reference mean as exact, so the reference's own error enters the
# tz as noise of standard deviation sqrt(rm_reps / SSA_VERDICT_REPS): 0.03 at
# the 10 reps CI runs, 0.1 at 100 and 0.45 at 2000, against a threshold of 5.
# At BNG2 2.9.3's ~30 ms a rep, 10000 reps take about five minutes a model on
# one worker, and proportionately less on MAX_PARALLEL.
SSA_VERDICT_REPS = 10000
SSA_REPS_PER_BNG2 = 250  # simulate() actions per BNG2 invocation
MAX_PARALLEL = 4  # parallel workers for NFsim ref and RM reps

Z_THRESHOLD = 5.0
ZERO_EPS = 1e-9


# ---------------------------------------------------------------------------
# Model discovery and metadata
# ---------------------------------------------------------------------------


def discover_models():
    """Find all .bngl files in the feature_coverage directory."""
    models = []
    for f in sorted(glob.glob(os.path.join(SUITE_DIR, "*.bngl"))):
        models.append(os.path.basename(f)[:-5])
    return models


def model_tier(name):
    if name.startswith("ft_"):
        return "base"
    elif name.startswith("combo_"):
        return "combinations"
    elif name.startswith("nf_"):
        return "network-free"
    elif name.startswith("ss_"):
        return "stress"
    return "unknown"


# Base-tier models that only a network-free simulator runs as written.  BNG2's
# network simulates a different model for these, so --full makes no ODE or SSA
# reference from it, as for the nf_ and ss_ tiers.
NETWORK_FREE_ONLY = {
    # BioNetGen never implemented TotalRate for network simulations: its ODE
    # and SSA run every TotalRate rule as mass action.  Its ODE has Aoff(48) =
    # 2e-9 and Hoff(198) = 0.50, where TotalRate gives 60 - 0.5*48 = 36 and
    # 200*exp(-kh*198) = 27.6.
    "ft_total_rate",
}


def is_network_free_only(name):
    return name.startswith("nf_") or name.startswith("ss_") or name in NETWORK_FREE_ONLY


# Per-tier wall-clock timeouts (seconds).  Stress models run longer
# sims at larger scale, so they need a larger budget than the fast tiers.
def tier_timeout(name):
    if name.startswith("ss_"):
        return 180
    return 30


# Models where NFsim doesn't implement the tested feature correctly, so
# BioNetGen's own network (generate_network) is the verdict reference instead.
# BNG2's network generation handles exclude/include_reactants/products via
# rule expansion.  The verdict is the same time-integrated z (tz_max < 5) the
# NFsim models get, against an ensemble of SSA_VERDICT_REPS BNG2 SSA runs
# (reference/ssa/), so an error a few standard errors wide fails here as it
# would anywhere else.  The ODE (reference/ode/) stays a second gate at 25%
# relative error: too coarse to be a verdict (issue #156: it passed a z = -4.7
# bias on ft_local_fcn_mixed_scope, as it would any error under 10-20%), but
# independent of the SSA reference, and so a check on it.  BNG2's SSA can be
# wrong where its ODE is right (BNG2_SSA_UNUSABLE), and an engine that failed
# the same way would match such a reference exactly.
NFSIM_UNRELIABLE = {
    "ft_include_reactants",
    "ft_exclude_reactants",
    "ft_exclude_products",
    "combo_exclude_with_complex",
    # NFsim can't resolve function-calling-function.
    "ft_nested_functions",
    # Same root cause: BNG2 promotes the deep parameter chain into
    # ListOfFunctions entries that reference each other, and NFsim can't
    # evaluate them (token resolution fails on the function names).
    "edg_deep_param_chain",
    # NFsim's FuncFactory doesn't expose time() to rate-law expressions
    # ("Undefined token 'time'" at runtime).  BNG2 ODE evaluates time()
    # natively, and is the verdict (BNG2_SSA_UNUSABLE).
    "edg_time_dependent_rate",
    # The NFsim bundled with BioNetGen 2.9.3 accepted the TFUN type, but
    # its rate evaluated to zero throughout the run on observable-counter
    # inputs.  NFsim 2.0.1 (bundled with 2.9.5) reads the table; its
    # reference is vendored too, but the ODE is the verdict
    # (BNG2_SSA_UNUSABLE).
    "ft_tfun",
    # NFsim (pinned release) silently ignores Fixed species; fix landed
    # upstream in NFsim PR #60 (not in our pinned release).  BNG2's network
    # holds a Fixed species constant, in its ODE and its SSA.
    "ft_clamped_species_strict",
    # eBNGL Arrhenius energy rules.  NFsim's energy support (upstream commit
    # c4f1bb2, not in our pinned release) is also *seed-invariant*: every
    # -seed value yields a byte-identical trajectory, so a multi-rep NFsim
    # "ensemble" collapses to a single realization with zero variance — a
    # useless z-score reference.  BNG2 network-generates the same energy
    # expansion (identical rate constants; verified against NFsim's printed
    # k_fwd/k_rev in energy_expand_test), so its network is the verdict
    # reference.  RM's load-time expansion is unit-tested against NFsim's own
    # numbers separately.
    "ft_energy_arrhenius",
    "ft_energy_arrhenius_coop",
    # Stock NFsim drops BNG2's symmetry_factor on every rate law that does
    # not route through setBaseRate() — global function, local function
    # (DOR), FunctionProduct, MM — so a symmetric rule runs at
    # 1/symmetry_factor times its intended rate (2x for a homodimer).
    # Fixed upstream in bngsim's vendored NFsim (lanl/bngsim#195 -> #278),
    # not in our pinned release, which reads 2x fast on this model.  BNG2's
    # network expansion has always applied the factor, so it is the verdict
    # reference and RM matches it.
    "ft_local_fcn_bimol_sym",
    # Same defect on the MM branch (issue #37): NFsim builds MMRxnClass with
    # baseRate=1 too, so a symmetric-reaction-center MM rule drops the factor.
    # bngsim's patched NFsim puts it on the transformed reactant's count
    # inside the law rather than on the finished propensity, which is what
    # BNG2's network expansion does and what RM matches; it is the verdict.
    "ft_mm_ratelaw_sym",
    # A local function reading a bare (global) observable whose count moves
    # during the run.  NFsim gets the scope right — its initial slope is
    # exactly kb*Aoff(0) — but never refreshes the per-instance rates when
    # that observable changes, so the whole run proceeds at the t=0 value:
    # Boff(100) = 200*exp(-kb*200*100) = 27.1 against the true 56.5.  BNG2's
    # network expansion carries the observable as a live global, so it is the
    # verdict reference here.
    "ft_local_fcn_mixed_scope",
}

# NFSIM_UNRELIABLE models that BNG2's SSA (run_network -p ssa, in BNG2_SSA)
# cannot run correctly.  For these the ODE is the verdict, scored on the tz as
# the exact ensemble mean: valid only because every channel the observables
# depend on is linear in the counts, or close enough that the ODE-vs-SSA gap
# is far below what the tz can resolve at the harness's reps.
BNG2_SSA_UNUSABLE = {
    # BNG2 2.9.3's SSA, like its ODE, holds a rate that is a function of
    # time() at its value at the last output step: over 1000 reps A(19) =
    # 19.70 against the exact 80*(exp(-0.95) - exp(-1.9)) = 18.97, +3.8%
    # (z = +5.1).  Every channel is first order, so the ODE (integrated on a
    # 100x grid, ODE_OVERSAMPLE) is the exact mean: within 0.008 of the
    # closed form at every output time.
    "edg_time_dependent_rate",
    # BNG2 2.9.3 cannot parse tfun(), and 2.9.5's SSA reads tfun('rates.tfun',
    # A_n) as a zero rate: A_n stays 0 for the whole run, where the ODE climbs
    # to 46.5.  The production rate is a convex table function of A_n, so the
    # ODE of the means runs below the SSA mean.  The master equation of this
    # birth-death process, solved exactly, puts the time integral of E[A_n] at
    # 1585.86 against the ODE's 1581.99, 0.24% lower: 0.15 standard errors of
    # RM's integral at 10 reps.  The gap alone would take about 12000 reps to
    # push the expected tz to 5.
    "ft_tfun",
}
assert BNG2_SSA_UNUSABLE <= NFSIM_UNRELIABLE
# A model whose verdict is BNG2's network cannot be one BNG2's network gets wrong.
assert not NETWORK_FREE_ONLY & NFSIM_UNRELIABLE

# Models for which no third-party simulator produces a usable
# reference, so the harness runs RM only and verifies the result
# via the model's `# invariant:` declarations (and crash-free run)
# rather than a z-score comparison.  Currently empty.
RM_ONLY: set[str] = set()

# Models that declare BNGL features RM refuses by default (Tier-0
# refusal) but whose .bngl additionally provides a workaround path
# that produces a correct trajectory.  For these, the benchmark
# invokes RM with --ignore-unsupported so the comparison against
# NFsim still exercises the non-refused code path.  Verifying that RM
# actually refuses by default is covered by the per-feature test
# fixtures under dev/test_*.xml, not this script.
#
# Currently empty.  ft_total_rate declares TotalRate, which RM warns about
# (BioNetGen never implemented the keyword for network simulations, so
# nothing can check such a model against BioNetGen's own result), but a
# warning is not a Tier-0 refusal and the model runs without the flag.  RM
# only refuses a TotalRate rule whose reactant pattern can match one
# molecule more than once, which is where it and NFsim disagree; no model
# in either suite has that shape.
TIER0_IGNORE_UNSUPPORTED = set()


def rm_flags_for(model, nfsim_flags):
    """The rm_driver flags a model runs with, after the seed.

    `nfsim_flags` is the third value extract_sim_params() returns.
    harness/refactor_equivalence.py calls this too, so that both run a
    model the same way.
    """
    rm_flags = []
    if "-bscb" in nfsim_flags:
        rm_flags.append("-bscb")
    if model in TIER0_IGNORE_UNSUPPORTED:  # currently empty
        rm_flags.append("--ignore-unsupported")
    return rm_flags


def parse_invariants(bngl_path):
    """Extract invariant declarations from BNGL comment block.

    Recognized forms:
      # invariant: nonneg                          (default: always on)
      # invariant: conserved X_total               (matches initial RM value)
      # invariant: conserved X_total = 100         (matches explicit value)
      # invariant: balance R_bound = L_bound       (two observables stay equal)
    """
    inv = {"nonneg": True, "conserved": [], "balance": []}
    with open(bngl_path) as f:
        for line in f:
            m = re.match(r"#\s*invariant\s*:\s*(.+?)\s*$", line.strip())
            if not m:
                continue
            spec = m.group(1).strip()
            if spec == "nonneg":
                inv["nonneg"] = True
            elif spec.startswith("conserved "):
                rest = spec[len("conserved ") :].strip()
                if "=" in rest:
                    name, val = rest.split("=", 1)
                    inv["conserved"].append((name.strip(), float(val.strip())))
                else:
                    inv["conserved"].append((rest, None))
            elif spec.startswith("balance "):
                rest = spec[len("balance ") :].strip()
                if "=" in rest:
                    a, b = rest.split("=", 1)
                    inv["balance"].append((a.strip(), b.strip()))
    return inv


def check_invariants(rm_reps, inv):
    """Validate invariants against RM output. Returns list of violation strings."""
    if not rm_reps:
        return []
    violations = []
    headers = rm_reps[0][0]
    col_idx = {h.strip(): i for i, h in enumerate(headers)}

    for rep_idx, (_h, rows, _e, _w) in enumerate(rm_reps):
        if not rows:
            continue

        if inv.get("nonneg"):
            done = False
            for row in rows:
                for ci in range(1, len(row)):
                    if row[ci] < -ZERO_EPS:
                        violations.append(
                            f"rep{rep_idx}: {headers[ci]}={row[ci]:.3g} < 0 at t={row[0]:.3g}"
                        )
                        done = True
                        break
                if done:
                    break

        for name, expected in inv.get("conserved", []):
            if name not in col_idx:
                violations.append(f"conserved obs '{name}' not found in RM output")
                continue
            ci = col_idx[name]
            init = expected if expected is not None else rows[0][ci]
            tol = max(0.5, 0.01 * abs(init))
            for row in rows:
                if abs(row[ci] - init) > tol:
                    violations.append(
                        f"rep{rep_idx}: {name}={row[ci]:.3g} != expected {init:.3g} "
                        f"(tol {tol:.3g}) at t={row[0]:.3g}"
                    )
                    break

        for a, b in inv.get("balance", []):
            if a not in col_idx or b not in col_idx:
                violations.append(f"balance obs '{a}' or '{b}' not found in RM output")
                continue
            ca, cb = col_idx[a], col_idx[b]
            for row in rows:
                va, vb = row[ca], row[cb]
                tol = max(0.5, 0.01 * max(abs(va), abs(vb)))
                if abs(va - vb) > tol:
                    violations.append(
                        f"rep{rep_idx}: {a}={va:.3g} != {b}={vb:.3g} "
                        f"(tol {tol:.3g}) at t={row[0]:.3g}"
                    )
                    break

    return violations


def parse_model_features(bngl_path):
    """Extract feature declarations from BNGL comment block."""
    features = []
    with open(bngl_path) as f:
        for line in f:
            line = line.strip()
            if not line.startswith("#"):
                break
            if line.startswith("# Feature"):
                features.append(line[2:].strip())
            elif line.startswith("# Tests:"):
                features.append(line[2:].strip())
            elif line.startswith("# Bug pattern:"):
                features.append(line[2:].strip())
    return features


def extract_sim_params(bngl_path):
    """Extract t_end and n_steps from BNGL simulate action."""
    with open(bngl_path) as f:
        text = f.read()
    t_end = None
    n_steps = None
    nfsim_flags = []

    # Find simulate_nf or simulate with method=>"nf"
    for m in re.finditer(r"simulate\w*\s*\(\s*\{([^}]+)\}", text, re.DOTALL):
        args = m.group(1)
        t_match = re.search(r"t_end\s*=>\s*([0-9.eE+\-]+)", args)
        n_match = re.search(r"n_steps\s*=>\s*([0-9]+)", args)
        if t_match:
            t_end = t_match.group(1)
        if n_match:
            n_steps = n_match.group(1)
        # Check for NFsim flags in param=>
        p_match = re.search(r'param\s*=>\s*"([^"]*)"', args)
        if p_match:
            flags_str = p_match.group(1)
            if "-bscb" in flags_str:
                nfsim_flags.append("-bscb")
            utl_match = re.search(r"-utl\s+(\d+)", flags_str)
            if utl_match:
                nfsim_flags.extend(["-utl", utl_match.group(1)])

    return t_end or "100", n_steps or "100", nfsim_flags


# ---------------------------------------------------------------------------
# XML generation
# ---------------------------------------------------------------------------


def _copy_aux_files(suite_dir, dest_dir):
    """Copy auxiliary files referenced by BNGL (currently: *.tfun tables).

    BNG2 reads `tfun('file.tfun')` paths relative to its working directory,
    and so do NFsim and RM.  When BNG2 is invoked from a tempdir or when
    NFsim runs against a copied XML, the .tfun file has to ride along.
    """
    for ext in ("*.tfun",):
        for f in glob.glob(os.path.join(suite_dir, ext)):
            shutil.copy(f, dest_dir)


def generate_xml(model):
    """Generate XML from BNGL via BNG2.pl."""
    os.makedirs(XML_DIR, exist_ok=True)
    xml_path = os.path.join(XML_DIR, f"{model}.xml")
    if os.path.exists(xml_path):
        return xml_path

    bngl_path = os.path.join(SUITE_DIR, f"{model}.bngl")
    with tempfile.TemporaryDirectory() as tmpdir:
        shutil.copy(bngl_path, tmpdir)
        _copy_aux_files(SUITE_DIR, tmpdir)
        result = subprocess.run(
            ["perl", BNG2, f"{model}.bngl"],
            cwd=tmpdir,
            capture_output=True,
            text=True,
            timeout=30,
            env=_bng2_env(),
        )
        # Find generated XML
        xml_files = glob.glob(os.path.join(tmpdir, "*.xml"))
        if not xml_files:
            print(f"  FAIL: no XML for {model}")
            if result.stderr:
                print(f"  stderr: {result.stderr[:200]}")
            return None
        shutil.copy(xml_files[0], xml_path)
    # Also stage aux files next to the cached XML so NFsim (run from XML_DIR)
    # finds them.  RM additionally falls back to xml_dir/.. so the BNGL-side
    # copy under SUITE_DIR remains discoverable.
    _copy_aux_files(SUITE_DIR, XML_DIR)
    return xml_path


# ---------------------------------------------------------------------------
# Reference generation
# ---------------------------------------------------------------------------


# Models whose ODE reference BNG2 has to integrate on a finer output grid
# than the model samples, keeping every k-th row.  BNG2's run_network, in
# 2.9.3 and 2.9.5 alike, refreshes a function of time() only at output steps,
# so between two of them the rate is held at its value at the earlier one.  On
# edg_time_dependent_rate (k0*exp(-k_decay*time()), A degraded at k_death)
# that put A(50) at 6.2135 on the model's own 100-step grid, against the
# analytic 80*(exp(-2.5) - exp(-5)) = 6.0278: 3% high, and 17.70 on a
# 10-step grid.  At 100x the grid it reads 6.0319, within 0.07% (issue #86,
# where RM stopped carrying an error of the same sign and similar size).
ODE_OVERSAMPLE = {
    "edg_time_dependent_rate": 100,
}


def generate_ode_reference(model, t_end, n_steps):
    """Generate ODE reference via BNG2.pl generate_network + simulate_ode."""
    os.makedirs(ODE_DIR, exist_ok=True)
    out_path = os.path.join(ODE_DIR, f"{model}.gdat")
    if os.path.exists(out_path):
        return out_path

    bngl_path = os.path.join(SUITE_DIR, f"{model}.bngl")
    with open(bngl_path) as f:
        text = f.read()

    oversample = ODE_OVERSAMPLE.get(model, 1)

    # Replace actions block
    text = re.sub(
        r"begin\s+actions.*?end\s+actions",
        f"begin actions\n"
        f"generate_network({{overwrite=>1}})\n"
        f'simulate({{method=>"ode",t_end=>{t_end},n_steps=>{int(n_steps) * oversample}}})\n'
        f"end actions",
        text,
        flags=re.DOTALL,
    )

    try:
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp_bngl = os.path.join(tmpdir, f"{model}.bngl")
            with open(tmp_bngl, "w") as f:
                f.write(text)
            _copy_aux_files(SUITE_DIR, tmpdir)
            result = subprocess.run(
                ["perl", BNG2, f"{model}.bngl"],
                cwd=tmpdir,
                capture_output=True,
                text=True,
                timeout=60,
                env=_bng2_env(),
            )
            # Find .gdat file
            gdat_files = glob.glob(os.path.join(tmpdir, "*.gdat"))
            if not gdat_files:
                return None
            # Convert to our TSV format (BNG2 gdat uses spaces)
            h, rows = parse_gdat_file(gdat_files[0])
            write_tsv(out_path, h, rows[::oversample])
        return out_path
    except subprocess.TimeoutExpired:
        return None


def _run_bng2_ssa_batch(model, text, t_end, n_steps, seeds):
    """Run the SSA reps `seeds` of `model` in one BNG2 invocation.

    The network is generated once.  Each simulate() then starts from the seed
    species (resetConcentrations) at t = 0 with its own seed and writes its own
    <model>_s<seed>.gdat, so a rep costs one run_network call rather than a
    Perl start and a network generation.  Returns {seed: (headers, rows)} for
    the reps that wrote output; an invocation that times out returns nothing,
    since its last rep may be cut short.
    """
    body = "generate_network({overwrite=>1})\n"
    for seed in seeds:
        body += (
            f'simulate({{method=>"ssa",t_end=>{t_end},n_steps=>{n_steps},'
            f'seed=>{seed},suffix=>"s{seed}"}})\n'
            "resetConcentrations()\n"
        )
    batch_text = re.sub(
        r"begin\s+actions.*?end\s+actions",
        lambda _m: f"begin actions\n{body}end actions",
        text,
        flags=re.DOTALL,
    )
    with tempfile.TemporaryDirectory() as tmpdir:
        with open(os.path.join(tmpdir, f"{model}.bngl"), "w") as f:
            f.write(batch_text)
        _copy_aux_files(SUITE_DIR, tmpdir)
        try:
            subprocess.run(
                ["perl", BNG2_SSA, f"{model}.bngl"],
                cwd=tmpdir,
                capture_output=True,
                text=True,
                timeout=60 + 10 * len(seeds),
                env=_bng2_env(BNG2_SSA),
            )
        except subprocess.TimeoutExpired:
            return {}
        out = {}
        for seed in seeds:
            path = os.path.join(tmpdir, f"{model}_s{seed}.gdat")
            if os.path.exists(path):
                out[seed] = parse_gdat_file(path)
        return out


def generate_ssa_reference(model, t_end, n_steps, n_reps=DEFAULT_SSA_REPS):
    """Generate a BNG2 SSA ensemble reference over seeds 1..n_reps, with BNG2_SSA.

    Writes the per-time ensemble mean and the per-rep standard deviation (the
    spread of one trajectory, not the error on the mean), the same layout as
    the NFsim references.  Writes nothing unless every rep ran to t_end: a
    reference built from the reps that happened to finish need not have the
    ensemble's mean.
    """
    os.makedirs(SSA_DIR, exist_ok=True)
    mean_path = os.path.join(SSA_DIR, f"{model}.mean.tsv")
    std_path = os.path.join(SSA_DIR, f"{model}.std.tsv")
    if os.path.exists(mean_path) and os.path.exists(std_path):
        return mean_path, std_path

    version = _bng_version(BNG2_SSA)
    if version in BIASED_SSA_VERSIONS:
        print(
            f"  [ssa] {model}: BNG2_SSA ({BNG2_SSA}) is BioNetGen {version}, whose network "
            "SSA is biased; no reference written.  Set BNG2_SSA to a BioNetGen 2.9.3 BNG2.pl.",
            flush=True,
        )
        return None, None

    bngl_path = os.path.join(SUITE_DIR, f"{model}.bngl")
    with open(bngl_path) as f:
        text = f.read()

    seeds = list(range(1, n_reps + 1))
    batches = [seeds[i : i + SSA_REPS_PER_BNG2] for i in range(0, n_reps, SSA_REPS_PER_BNG2)]
    runs = {}
    with ThreadPoolExecutor(max_workers=MAX_PARALLEL) as pool:
        futures = [
            pool.submit(_run_bng2_ssa_batch, model, text, t_end, n_steps, batch)
            for batch in batches
        ]
        for future in as_completed(futures):
            runs.update(future.result())

    n_rows = int(n_steps) + 1
    complete = [runs[s] for s in seeds if s in runs and len(runs[s][1]) == n_rows]
    if len(complete) < n_reps:
        print(
            f"  [ssa] {model}: {len(complete)} of {n_reps} BNG2 SSA reps ran to t_end; "
            "no reference written",
            flush=True,
        )
        return None, None

    headers = complete[0][0]
    n_cols = len(headers)
    mean_rows = []
    std_rows = []
    for ti in range(n_rows):
        mean_row = []
        std_row = []
        for ci in range(n_cols):
            vals = [rows[ti][ci] for _h, rows in complete]
            m = math.fsum(vals) / len(vals)
            var = math.fsum((v - m) ** 2 for v in vals) / (len(vals) - 1) if len(vals) > 1 else 0.0
            mean_row.append(m)
            std_row.append(math.sqrt(var))
        mean_rows.append(mean_row)
        std_rows.append(std_row)

    write_tsv(mean_path, headers, mean_rows)
    write_tsv(std_path, headers, std_rows)
    return mean_path, std_path


def _run_one_nfsim_rep(model, xml_path, t_end, n_steps, nfsim_flags, seed, timeout=30):
    """Run a single NFsim rep. Returns (headers, rows) or None."""
    with tempfile.TemporaryDirectory() as tmpdir:
        # Stage any auxiliary files (e.g., .tfun tables) into the tempdir
        # so NFsim's relative-path lookups resolve.
        _copy_aux_files(SUITE_DIR, tmpdir)
        out_gdat = os.path.join(tmpdir, f"{model}_rep{seed}.gdat")
        cmd = [
            NFSIM,
            "-xml",
            xml_path,
            "-sim",
            str(t_end),
            "-oSteps",
            str(n_steps),
            "-seed",
            str(seed),
            "-bscb",
        ]
        for flag in nfsim_flags:
            if flag == "-bscb":
                continue
            cmd.append(flag)
        cmd.extend(["-o", out_gdat])
        try:
            subprocess.run(cmd, capture_output=True, text=True, timeout=timeout, cwd=tmpdir)
            if not os.path.exists(out_gdat):
                return None
            return parse_gdat_file(out_gdat)
        except subprocess.TimeoutExpired:
            return None


def generate_nfsim_reference(model, t_end, n_steps, nfsim_flags, n_reps=DEFAULT_NFSIM_REPS):
    """Generate NFsim ensemble reference (parallel)."""
    os.makedirs(NFSIM_DIR, exist_ok=True)
    mean_path = os.path.join(NFSIM_DIR, f"{model}.mean.tsv")
    std_path = os.path.join(NFSIM_DIR, f"{model}.std.tsv")
    if os.path.exists(mean_path) and os.path.exists(std_path):
        return mean_path, std_path

    xml_path = os.path.join(XML_DIR, f"{model}.xml")
    if not os.path.exists(xml_path):
        return None, None

    # No NFsim to regenerate with.  Reached on a checkout without NFSIM_BIN
    # for the models that carry BNG2 references only (NFsim refuses them):
    # ft_nested_functions, edg_time_dependent_rate and edg_deep_param_chain.
    # Without this guard subprocess.run runs an empty
    # argv[0] and the whole suite dies on PermissionError mid-model.
    if not NFSIM:
        return None, None

    all_data = []
    headers = None

    nf_timeout = tier_timeout(model)
    with ThreadPoolExecutor(max_workers=MAX_PARALLEL) as pool:
        futures = {
            pool.submit(
                _run_one_nfsim_rep, model, xml_path, t_end, n_steps, nfsim_flags, seed, nf_timeout
            ): seed
            for seed in range(1, n_reps + 1)
        }
        for future in as_completed(futures):
            result = future.result()
            if result is not None:
                h, rows = result
                if headers is None:
                    headers = h
                all_data.append(rows)

    if not all_data or headers is None:
        return None, None

    # Compute mean and std (guard against empty rep data)
    if not all_data[0] or not all_data[0][0]:
        return None, None
    n_times = len(all_data[0])
    n_cols = len(all_data[0][0])
    mean_rows = []
    std_rows = []
    for ti in range(n_times):
        mean_row = []
        std_row = []
        for ci in range(n_cols):
            vals = [all_data[ri][ti][ci] for ri in range(len(all_data)) if ti < len(all_data[ri])]
            m = statistics.mean(vals) if vals else 0
            s = statistics.stdev(vals) if len(vals) > 1 else 0
            mean_row.append(m)
            std_row.append(s)
        mean_rows.append(mean_row)
        std_rows.append(std_row)

    write_tsv(mean_path, headers, mean_rows)
    write_tsv(std_path, headers, std_rows)
    return mean_path, std_path


# ---------------------------------------------------------------------------
# Parsing & I/O
# ---------------------------------------------------------------------------


def parse_gdat(text):
    """Parse gdat text output (from stdout)."""
    lines = [l.strip() for l in text.strip().split("\n") if l.strip()]
    # Find header line (first line starting with # or containing 'time')
    header_line = lines[0]
    headers = header_line.lstrip("#").strip().split()
    # Clean up headers: some NFsim outputs use tabs, some spaces
    if len(headers) <= 1:
        headers = header_line.lstrip("#").strip().split("\t")
    rows = []
    for line in lines[1:]:
        if line.startswith("#"):
            continue
        parts = line.split()
        if len(parts) <= 1:
            parts = line.split("\t")
        try:
            rows.append([float(v) for v in parts])
        except ValueError:
            continue
    return headers, rows


def parse_gdat_file(path):
    """Parse gdat file."""
    with open(path) as f:
        # BNG2.pl gdat uses whitespace-separated columns with # header
        lines = [l.strip() for l in f if l.strip()]
    header_line = lines[0]
    headers = header_line.lstrip("#").strip().split()
    if len(headers) <= 1:
        headers = header_line.lstrip("#").strip().split("\t")
    rows = []
    for line in lines[1:]:
        if line.startswith("#"):
            continue
        parts = line.split()
        if len(parts) <= 1:
            parts = line.split("\t")
        try:
            rows.append([float(v) for v in parts])
        except ValueError:
            continue
    return headers, rows


def read_tsv(path):
    with open(path) as f:
        lines = [l.strip() for l in f if l.strip()]
    headers = lines[0].split("\t")
    rows = [[float(v) for v in line.split("\t")] for line in lines[1:]]
    return headers, rows


def write_tsv(path, headers, rows):
    with open(path, "w") as f:
        f.write("\t".join(headers) + "\n")
        for row in rows:
            f.write("\t".join(f"{v:.6g}" for v in row) + "\n")


def parse_timing(stderr_text):
    """Extract timing info from RM stderr output."""
    info = {"events": 0, "total_s": 0}
    m = re.search(r"events=(\d+)", stderr_text)
    if m:
        info["events"] = int(m.group(1))
    m = re.search(r"total=([\d.]+)s", stderr_text)
    if m:
        info["total_s"] = float(m.group(1))
    return info


# ---------------------------------------------------------------------------
# RM execution
# ---------------------------------------------------------------------------


def run_rm_rep(xml_path, t_end, n_steps, seed, rm_flags=None, timeout=30):
    """Run a single RM rep.

    Returns (headers, rows, stderr, wall_s), or a RepFailure saying why the
    rep produced no trajectory: a signal, a nonzero exit, the timeout, or
    output that is not the n_steps + 1 evenly spaced rows from 0 to t_end it
    was asked for, in finite numbers.  The caller fails the model on any of
    these (issue #221).
    """
    cmd = [RM_DRIVER, xml_path, str(t_end), str(n_steps), str(seed)]
    if rm_flags:
        cmd.extend(rm_flags)
    # Opt into the per-run [RM timing] / [RM per-rule] stderr blocks so
    # parse_timing() can extract events / total_s.  Off by default in the
    # engine for embedder-friendly silence; re-enabled here.
    env = {**os.environ, "RM_PRINT_TIMING": "1"}
    t0 = time.monotonic()
    try:
        # A crash can leave bytes that are not UTF-8 on stderr; decoding
        # them strictly would end the whole run on this one rep.
        result = subprocess.run(
            cmd,
            capture_output=True,
            encoding="utf-8",
            errors="replace",
            timeout=timeout,
            env=env,
        )
    except subprocess.TimeoutExpired as e:
        return _rep_failure.from_timeout(seed, timeout, e.stderr)
    except OSError as e:
        return RepFailure(seed, f"could not run {RM_DRIVER}: {e}")
    wall_s = time.monotonic() - t0
    failure = _rep_failure.from_exit(seed, result.returncode, result.stdout, result.stderr)
    if failure:
        return failure
    headers, rows = parse_gdat(result.stdout)
    failure = _rep_failure.check_trajectory(seed, rows, t_end, n_steps, headers, result.stderr)
    if failure:
        return failure
    return (headers, rows, result.stderr, wall_s)


# ---------------------------------------------------------------------------
# Correctness comparison
# ---------------------------------------------------------------------------


def compare_rm_vs_reference(
    model, rm_reps, ref_mean_path, ref_std_path, ref_label="ref", exact=False
):
    """Compare RM ensemble against a reference (ODE, SSA, or NFsim).

    A reference with a std file (NFsim or BNG2 SSA ensemble) is scored on the
    time-integrated z, tz_max.  So is a deterministic reference passed with
    exact=True, which is taken to BE the ensemble mean: a BNG2 ODE where every
    channel the observables depend on is linear.  A deterministic reference
    without exact=True is not the mean of a stochastic run in general, so it
    gets only the coarse relative-error check: the largest |RM mean - ref| over
    the largest reference value must be under 25%.

    Returns dict with max_z, worst_obs, tz_max, rel_err, verdict; and, when
    the comparison could not score RM at all, a FAIL with `mismatch` saying
    why (issue #221).
    """
    if not os.path.exists(ref_mean_path):
        return {"verdict": "NO_REF", "label": ref_label}
    if ref_std_path is None or not os.path.exists(ref_std_path):
        # ODE has no std — use mean-only comparison
        ref_has_std = False
    else:
        ref_has_std = True
    # Score on the tz: an ensemble reference, or a deterministic one that is
    # the exact mean.  For the latter the per-time max_z below divides by RM's
    # own spread, since the reference has none.
    scored_on_z = ref_has_std or exact

    ref_headers, ref_mean = read_tsv(ref_mean_path)
    if ref_has_std:
        _, ref_std = read_tsv(ref_std_path)
    else:
        ref_std = None

    rm_headers = rm_reps[0][0]
    n_reps = len(rm_reps)

    def mismatch(reason):
        # Nothing scored is not a pass: output whose observables match none
        # of the reference's used to come out tz 0, PASS.
        inf = float("inf")
        return {
            "label": ref_label,
            "scored_on_z": scored_on_z,
            "max_z": inf,
            "worst_obs": "",
            "tz_max": inf,
            "worst_tz_obs": "",
            "max_abs_diff": inf,
            "rel_err": inf,
            "n_compared": 0,
            "verdict": "FAIL",
            "mismatch": reason,
        }

    missing = _rep_failure.check_columns(rm_headers, ref_headers)
    if missing:
        return mismatch(missing)

    # Column mapping: RM header -> ref column index
    col_map = {}
    for ri, rh in enumerate(rm_headers):
        for ni, nh in enumerate(ref_headers):
            if rh.strip() == nh.strip():
                col_map[ri] = ni
                break

    # Ref time -> row index
    ref_time_idx = {round(row[0], 6): i for i, row in enumerate(ref_mean)}

    # Collect per-timepoint values
    max_z = 0
    worst_obs = ""
    n_compared = 0
    max_abs_diff = 0
    worst_abs_obs = ""

    # Get shared time points
    time_points = []
    for rm_row in rm_reps[0][1]:
        rm_t = round(rm_row[0], 6)
        if rm_t in ref_time_idx:
            time_points.append(rm_t)

    # Collect RM values per (time, obs)
    obs_data = {}
    for rm_ci, ref_ci in col_map.items():
        if rm_ci == 0 or ref_ci == 0:
            continue
        obs_name = rm_headers[rm_ci]
        obs_data[obs_name] = {tp: [] for tp in time_points}

    for rep_h, rep_rows, _, _ in rm_reps:
        for rm_row in rep_rows:
            rm_t = round(rm_row[0], 6)
            if rm_t not in ref_time_idx:
                continue
            for rm_ci, ref_ci in col_map.items():
                if rm_ci == 0 or ref_ci == 0:
                    continue
                obs_name = rm_headers[rm_ci]
                obs_data[obs_name][rm_t].append(rm_row[rm_ci])

    for obs_name, tdata in obs_data.items():
        for tp, rm_vals in tdata.items():
            if not rm_vals:
                continue
            n_compared += 1
            ref_idx = ref_time_idx[tp]

            ref_ci = None
            for rm_ci, rc in col_map.items():
                if rm_headers[rm_ci] == obs_name:
                    ref_ci = rc
                    break
            if ref_ci is None:
                continue

            ref_m = ref_mean[ref_idx][ref_ci]
            rm_m = statistics.mean(rm_vals)

            # Absolute difference (for ODE comparison where std may not exist)
            abs_diff = abs(rm_m - ref_m)
            if abs_diff > max_abs_diff:
                max_abs_diff = abs_diff
                worst_abs_obs = obs_name

            # Z-score (only when we have std, or an exact reference)
            if scored_on_z:
                if ref_has_std:
                    ref_s = ref_std[ref_idx][ref_ci]
                else:
                    ref_s = statistics.stdev(rm_vals) if len(rm_vals) > 1 else 0.0
                if ref_s > ZERO_EPS:
                    z = abs(rm_m - ref_m) / (ref_s / math.sqrt(n_reps))
                elif abs(rm_m - ref_m) < max(1.0, 0.05 * (abs(ref_m) + 1.0)):
                    z = 0.0  # both near-constant and close enough
                else:
                    z = 100.0  # std=0 but values differ significantly
                if z > max_z:
                    max_z = z
                    worst_obs = obs_name

    # Compute time-integrated z-score (tz_max)
    tz_max = 0
    worst_tz_obs = ""
    tp_sorted = sorted(time_points)

    if len(tp_sorted) >= 2 and scored_on_z:
        for rm_ci, ref_ci in col_map.items():
            if rm_ci == 0 or ref_ci == 0:
                continue
            obs_name = rm_headers[rm_ci]

            # Per-rep trapezoidal integrals
            per_rep_I = []
            for rep_h, rep_rows, _, _ in rm_reps:
                t2v = {round(r[0], 6): r for r in rep_rows}
                vals = []
                ok = True
                for tp in tp_sorted:
                    if tp not in t2v:
                        ok = False
                        break
                    vals.append(t2v[tp][rm_ci])
                if not ok:
                    continue
                I = sum(
                    0.5 * (vals[i] + vals[i + 1]) * (tp_sorted[i + 1] - tp_sorted[i])
                    for i in range(len(tp_sorted) - 1)
                )
                per_rep_I.append(I)

            if not per_rep_I:
                continue

            # Ref integral (trapezoidal on ref mean)
            ref_vals = []
            for tp in tp_sorted:
                ref_vals.append(ref_mean[ref_time_idx[tp]][ref_ci])
            I_ref = sum(
                0.5 * (ref_vals[i] + ref_vals[i + 1]) * (tp_sorted[i + 1] - tp_sorted[i])
                for i in range(len(tp_sorted) - 1)
            )

            rm_I_mean = statistics.mean(per_rep_I)
            rm_I_se = (
                statistics.stdev(per_rep_I) / math.sqrt(len(per_rep_I)) if len(per_rep_I) > 1 else 0
            )

            denom = rm_I_se if rm_I_se > ZERO_EPS else 1.0
            tz = abs(rm_I_mean - I_ref) / denom if denom > ZERO_EPS else 0
            if tz > tz_max:
                tz_max = tz
                worst_tz_obs = obs_name

    # Verdict: tz_max is the primary metric (robust); max_z is diagnostic only
    # (max_z is noisy with few reps due to multiple-comparison inflation)
    verdict = "PASS" if tz_max < Z_THRESHOLD else "FAIL"
    max_ref_val = (
        max(abs(ref_mean[i][j]) for i in range(len(ref_mean)) for j in range(1, len(ref_mean[0])))
        if ref_mean
        else 1.0
    )
    rel_err = max_abs_diff / (max_ref_val + 1.0)
    # A deterministic reference that is not the exact mean (no std): relative
    # error with a generous threshold, since stochastic RM differs from the
    # ODE of the means wherever a channel is nonlinear.  This check cannot see
    # an error of 10-20% (issue #156), so it never decides the verdict of a
    # model in NFSIM_UNRELIABLE on its own.
    if not scored_on_z:
        verdict = "PASS" if rel_err < 0.25 else "FAIL"

    return {
        "label": ref_label,
        "scored_on_z": scored_on_z,
        "max_z": max_z,
        "worst_obs": worst_obs,
        "tz_max": tz_max,
        "worst_tz_obs": worst_tz_obs,
        "max_abs_diff": max_abs_diff,
        "rel_err": rel_err,
        "n_compared": n_compared,
        "verdict": verdict,
    }


# ---------------------------------------------------------------------------
# Report generation
# ---------------------------------------------------------------------------


# Verdicts that are neither a pass nor a failure of RM and that the run asked
# for: SKIP (the named model has no BNGL) and REF_ONLY (--generate-refs).
# Everything else that is not PASS -- FAIL, ERROR (no XML), NO_REF (no
# verdict reference) -- leaves a model untested or failed, and the run exits
# nonzero on it (issue #221).
INTENDED_OTHER = {"SKIP", "REF_ONLY"}


def tally(results):
    """(n_pass, n_fail, n_other, the results that make the run fail)."""
    n_pass = sum(1 for r in results if r["verdict"] == "PASS")
    n_fail = sum(1 for r in results if r["verdict"] == "FAIL")
    bad = [r for r in results if r["verdict"] != "PASS" and r["verdict"] not in INTENDED_OTHER]
    return n_pass, n_fail, len(results) - n_pass - n_fail, bad


def write_report(results, report_path):
    """Write markdown benchmark report."""
    with open(report_path, "w") as f:
        f.write("# Feature Coverage Benchmark Report\n\n")
        f.write(f"Generated: {time.strftime('%Y-%m-%d %H:%M:%S')}\n\n")

        # Summary
        n_pass, n_fail, n_other, _ = tally(results)
        f.write(f"**Summary: {n_pass} PASS / {n_fail} FAIL / {n_other} other**\n\n")

        # Coverage matrix
        f.write("## Feature Coverage\n\n")
        f.write("| Model | Tier | Features | RM vs NFsim | RM vs ODE | RM vs SSA | Verdict |\n")
        f.write("|-------|------|----------|-------------|-----------|-----------|--------|\n")

        for r in results:
            tier = model_tier(r["model"])
            features = r.get("features", [""])
            feat_str = features[0][:50] if features else ""
            nfsim_str = r.get("nfsim_verdict", "-")
            ode_str = r.get("ode_verdict", "-")
            ssa_str = r.get("ssa_verdict", "-")
            verdict = r["verdict"]
            mark = "PASS" if verdict == "PASS" else f"**{verdict}**"
            f.write(
                f"| {r['model']} | {tier} | {feat_str} | {nfsim_str} | {ode_str} | {ssa_str} "
                f"| {mark} |\n"
            )

        # Detailed results
        f.write("\n## Detailed Results\n\n")
        for r in results:
            if "error" in r:
                # Not compared: skipped, no XML, or RM reps that failed.
                f.write(f"### {r['model']} — {r['verdict']}\n")
                f.write(f"  Error: {r['error']}\n")
                for failure in r.get("rep_failures", []):
                    f.write(f"  - {failure}\n")
                f.write("\n")
                continue

            f.write(f"### {r['model']}\n")
            f.write(f"- Tier: {model_tier(r['model'])}\n")
            f.write(f"- RM reps: {r.get('n_reps', '?')}, wall time: {r.get('rm_wall_s', 0):.3f}s\n")
            f.write(f"- Verdict from: {r.get('verdict_from', '?')}\n")

            for comp in r.get("comparisons", []):
                label = comp["label"]
                if comp["verdict"] == "NO_REF":
                    f.write(f"- vs {label}: no reference data\n")
                elif comp.get("mismatch"):
                    f.write(f"- vs {label}: {comp['mismatch']} — **{comp['verdict']}**\n")
                elif not comp.get("scored_on_z", True):
                    f.write(
                        f"- vs {label}: rel_err={comp['rel_err']:.3f} (limit 0.25)"
                        f" — **{comp['verdict']}**\n"
                    )
                else:
                    f.write(f"- vs {label}: max_z={comp['max_z']:.2f}")
                    if comp.get("worst_obs"):
                        f.write(f" ({comp['worst_obs']})")
                    f.write(f", tz_max={comp.get('tz_max', 0):.2f}")
                    f.write(f" — **{comp['verdict']}**\n")

            inv_v = r.get("invariant_violations", [])
            if inv_v:
                f.write(f"- invariant violations: {len(inv_v)}\n")
                for v in inv_v[:5]:
                    f.write(f"  - {v}\n")
                if len(inv_v) > 5:
                    f.write(f"  - ... {len(inv_v) - 5} more\n")

            f.write(f"- **Overall: {r['verdict']}**\n\n")


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------


def run_benchmark(
    models,
    n_reps,
    generate_refs_only=False,
    nfsim_reps=DEFAULT_NFSIM_REPS,
    ssa_reps=DEFAULT_SSA_REPS,
    full_mode=False,
):
    """Run the feature-coverage benchmark."""
    results = []

    for model in models:
        print(f"\n{'=' * 60}")
        print(f"  {model} ({model_tier(model)})")
        print(f"{'=' * 60}")

        bngl_path = os.path.join(SUITE_DIR, f"{model}.bngl")
        if not os.path.exists(bngl_path):
            print(f"  SKIP: {bngl_path} not found")
            results.append({"model": model, "verdict": "SKIP", "error": "BNGL not found"})
            continue

        features = parse_model_features(bngl_path)
        t_end, n_steps, nfsim_flags = extract_sim_params(bngl_path)

        # 1. Generate XML
        print("  XML...", end=" ", flush=True)
        xml_path = generate_xml(model)
        if not xml_path:
            results.append(
                {
                    "model": model,
                    "verdict": "ERROR",
                    "error": "XML gen failed",
                    "features": features,
                }
            )
            continue
        print("OK", end="", flush=True)

        # 2. Generate references
        nf_only = is_network_free_only(model)
        # NFsim cannot be the verdict, so BNG2's network is: its SSA ensemble,
        # or its ODE where BNG2's SSA cannot run the model and the ODE is the
        # exact mean (BNG2_SSA_UNUSABLE).
        bng_verdict = model in NFSIM_UNRELIABLE
        ode_is_exact = model in BNG2_SSA_UNUSABLE
        ssa_verdict = bng_verdict and not ode_is_exact
        rm_only = model in RM_ONLY
        rm_flags = rm_flags_for(model, nfsim_flags)

        ode_path = None
        ssa_mean = ssa_std = None
        nf_mean = nf_std = None

        if rm_only:
            print(", RM_ONLY (no external ref)", end="", flush=True)
        else:
            if (full_mode and not nf_only) or bng_verdict:
                print(", ODE...", end="", flush=True)
                ode_path = generate_ode_reference(model, t_end, n_steps)
                print("OK" if ode_path else "skip", end="", flush=True)

                if ssa_verdict or (full_mode and not nf_only and model not in BNG2_SSA_UNUSABLE):
                    reps = SSA_VERDICT_REPS if ssa_verdict else ssa_reps
                    print(f", SSA({reps})...", end="", flush=True)
                    ssa_mean, ssa_std = generate_ssa_reference(model, t_end, n_steps, reps)
                    print("OK" if ssa_mean else "skip", end="", flush=True)

            print(f", NFsim({nfsim_reps})...", end="", flush=True)
            nf_mean, nf_std = generate_nfsim_reference(
                model, t_end, n_steps, nfsim_flags, nfsim_reps
            )
            print("OK" if nf_mean else "skip", flush=True)

        if generate_refs_only:
            results.append({"model": model, "verdict": "REF_ONLY", "features": features})
            continue

        # 3. Run RM (parallel)
        rm_reps = []
        rep_failures = []
        rm_timeout = tier_timeout(model)
        t0 = time.monotonic()
        with ThreadPoolExecutor(max_workers=MAX_PARALLEL) as pool:
            futures = {
                pool.submit(run_rm_rep, xml_path, t_end, n_steps, 42 + i, rm_flags, rm_timeout): i
                for i in range(n_reps)
            }
            for future in as_completed(futures):
                rep = future.result()
                if isinstance(rep, RepFailure):
                    rep_failures.append(rep)
                else:
                    rm_reps.append(rep)
        rm_wall = time.monotonic() - t0
        print(f"  RM: {len(rm_reps)}/{n_reps} OK, {rm_wall:.2f}s", end="", flush=True)

        # A rep that crashed, exited nonzero, timed out or printed no
        # trajectory fails the model.  The reps that did finish are not an
        # ensemble to score: they are the seeds that happened not to hit the
        # bug, and a crash that depends on the trajectory biases them
        # (issue #221).
        if rep_failures:
            rep_failures.sort(key=lambda f: f.seed)
            print(f", {len(rep_failures)} failed->FAIL", flush=True)
            for f in rep_failures:
                print(f"    {f}", flush=True)
            results.append(
                {
                    "model": model,
                    "verdict": "FAIL",
                    "error": _rep_failure.summarize(rep_failures, n_reps),
                    "rep_failures": [str(f) for f in rep_failures],
                    "features": features,
                }
            )
            continue

        # 4. Compare
        comparisons = []

        # vs NFsim (the verdict, except for NFSIM_UNRELIABLE models)
        if nf_mean and nf_std:
            comp = compare_rm_vs_reference(model, rm_reps, nf_mean, nf_std, "NFsim")
            comparisons.append(comp)
            tag = "NFsim(info) " if bng_verdict else ""
            print(f", {tag}tz={comp.get('tz_max', 0):.2f}->{comp['verdict']}", end="", flush=True)

        # vs ODE and BNG2 SSA: the verdict for NFSIM_UNRELIABLE models,
        # informational in --full mode otherwise.
        if ode_path:
            comparisons.append(
                compare_rm_vs_reference(model, rm_reps, ode_path, None, "ODE", exact=ode_is_exact)
            )
        if ssa_mean and ssa_std:
            comparisons.append(compare_rm_vs_reference(model, rm_reps, ssa_mean, ssa_std, "SSA"))

        # Overall verdict: NFsim is normally the sole verdict reference.  For
        # a model in NFSIM_UNRELIABLE it is the tz against the BNG2 SSA
        # ensemble, with the ODE relative-error check as a second gate on the
        # SSA reference itself; or, in BNG2_SSA_UNUSABLE, the tz against the
        # ODE alone.
        nfsim_comp = next((c for c in comparisons if c["label"] == "NFsim"), None)
        ode_comp = next((c for c in comparisons if c["label"] == "ODE"), None)
        ssa_comp = next((c for c in comparisons if c["label"] == "SSA"), None)
        verdict_from = "NFsim tz"

        if rm_only:
            # No external ref; PASS if RM ran cleanly (zero invariant
            # violations, checked just below).
            overall = "PASS"
            verdict_from = "RM only"
            print(", RM_ONLY->PASS", end="", flush=True)
        elif bng_verdict:
            if ode_is_exact:
                primary, gates = ode_comp, []
                verdict_from = "ODE tz (BNG2's SSA cannot run this model)"
            else:
                primary, gates = ssa_comp, [ode_comp]
                verdict_from = "BNG2 SSA tz, ODE rel-err as a second gate"
            if primary is None or primary["verdict"] == "NO_REF":
                overall = "NO_REF"
                print(f", no {'ODE' if ode_is_exact else 'BNG2 SSA'} verdict reference", end="")
            else:
                checks = [primary] + [g for g in gates if g and g["verdict"] != "NO_REF"]
                overall = "FAIL" if any(c["verdict"] == "FAIL" for c in checks) else "PASS"
                for c in checks:
                    if c["scored_on_z"]:
                        print(f", {c['label']} tz={c['tz_max']:.2f}->{c['verdict']}", end="")
                    else:
                        print(f", {c['label']} rel={c['rel_err']:.3f}->{c['verdict']}", end="")
        elif nfsim_comp and nfsim_comp["verdict"] != "NO_REF":
            overall = nfsim_comp["verdict"]
        else:
            # No NFsim ref: fall back to any available
            verdict_from = "every reference available (no NFsim reference)"
            verdicts = [c["verdict"] for c in comparisons if c["verdict"] != "NO_REF"]
            overall = (
                "FAIL" if any(v == "FAIL" for v in verdicts) else ("PASS" if verdicts else "NO_REF")
            )

        mismatches = [f"{c['label']}: {c['mismatch']}" for c in comparisons if c.get("mismatch")]
        for m in mismatches:
            print(f", {m}", end="", flush=True)

        # 5. Invariant checks (non-negativity always; conservation/balance per model)
        invariants = parse_invariants(bngl_path)
        inv_violations = check_invariants(rm_reps, invariants)
        if inv_violations:
            print(f", INV:{len(inv_violations)}", end="", flush=True)
            overall = "FAIL"

        nfsim_v = next((c["verdict"] for c in comparisons if c["label"] == "NFsim"), "-")
        ode_v = next((c["verdict"] for c in comparisons if c["label"] == "ODE"), "-")
        ssa_v = next((c["verdict"] for c in comparisons if c["label"] == "SSA"), "-")

        results.append(
            {
                "model": model,
                "verdict": overall,
                "features": features,
                "comparisons": comparisons,
                "n_reps": len(rm_reps),
                "rm_wall_s": rm_wall,
                "nfsim_verdict": nfsim_v,
                "ode_verdict": ode_v,
                "ssa_verdict": ssa_v,
                "verdict_from": verdict_from,
                "invariant_violations": inv_violations,
                "mismatches": mismatches,
            }
        )

        # Parse RM timing from last rep
        timing = parse_timing(rm_reps[-1][2])
        if timing["events"] > 0:
            print(f", {timing['events']}ev", end="", flush=True)
        print(flush=True)

    return results


def main():
    parser = argparse.ArgumentParser(description="Feature coverage benchmark")
    parser.add_argument("models", nargs="*", help="Specific model names (omit for all)")
    parser.add_argument("--reps", type=int, default=DEFAULT_REPS, help="RM replicate count")
    parser.add_argument(
        "--tier",
        choices=["base", "combinations", "network-free", "stress", "all"],
        default="all",
        help="Run only models from this tier",
    )
    parser.add_argument(
        "--full", action="store_true", help="Full mode: also generate ODE/SSA references (slower)"
    )
    parser.add_argument(
        "--generate-refs",
        action="store_true",
        help="Generate reference data only (no RM comparison)",
    )
    parser.add_argument(
        "--nfsim-reps", type=int, default=DEFAULT_NFSIM_REPS, help="NFsim reference replicate count"
    )
    parser.add_argument(
        "--ssa-reps",
        type=int,
        default=DEFAULT_SSA_REPS,
        help="replicate count for --full's informational SSA references; the SSA verdict "
        f"references of NFSIM_UNRELIABLE models always use {SSA_VERDICT_REPS}",
    )
    parser.add_argument("--output", default=REPORT_PATH, help="Output report path")
    parser.add_argument(
        "--force-refs", action="store_true", help="Regenerate reference data even if it exists"
    )
    parser.add_argument(
        "--no-verify-manifest",
        action="store_true",
        help="Skip MANIFEST.tsv hash verification of the reference tree (default: verify and "
        "abort on mismatch).  Use when bootstrapping refs for a new model or when manifest "
        "drift is intentional and the new state will be regenerated this run.",
    )
    args = parser.parse_args()
    if args.reps < 1:
        parser.error("--reps must be at least 1")

    # Verify reference tree integrity before any RM/NFsim work.  In
    # generate-refs mode the tree is about to be (re)written, so the
    # check is downgraded to a soft warn (the new state replaces the
    # old, and the manifest is rewritten at end of run).  Same for
    # --force-refs.  In all other modes the manifest acts as a
    # commit-time integrity gate against silent reference drift.
    sys.path.insert(0, SCRIPT_DIR)
    import _ref_manifest as ref_manifest

    will_regen = args.generate_refs or args.force_refs
    if not args.no_verify_manifest:
        ref_manifest.enforce_or_warn(
            REF_DIR,
            strict=not will_regen,
            label="benchmark_feature_coverage",
            regen_hint="re-run with --generate-refs (or --force-refs)",
        )

    # Discover models
    all_models = discover_models()
    if args.models:
        # A misspelled name used to be dropped without a word, so the run
        # passed on the names that did match, or exited 1 if none did.
        unknown = [m for m in args.models if m not in all_models]
        if unknown:
            print(f"ERROR: no model named {', '.join(unknown)} under {SUITE_DIR}", file=sys.stderr)
            sys.exit(2)
        models = list(args.models)
    elif args.tier != "all":
        tier_prefix = {
            "base": "ft_",
            "combinations": "combo_",
            "network-free": "nf_",
            "stress": "ss_",
        }
        prefix = tier_prefix.get(args.tier, "")
        models = [m for m in all_models if m.startswith(prefix)]
    else:
        models = all_models

    # Without a driver every rep would fail; say so once instead.
    if not args.generate_refs and shutil.which(RM_DRIVER) is None:
        print(
            f"ERROR: no executable rm_driver at {RM_DRIVER}.  Build it with "
            "`cmake --build --preset release`, or set RM_DRIVER.",
            file=sys.stderr,
        )
        sys.exit(2)

    # A run over no models would print TOTAL: 0 PASS / 0 FAIL and pass.
    if not models:
        print(f"ERROR: no models selected under {SUITE_DIR}", file=sys.stderr)
        sys.exit(2)

    mode = "full (NFsim+ODE+SSA)" if args.full else "fast (NFsim only)"
    print(f"Feature Coverage Benchmark — {mode}")
    print(f"  {len(models)} models, {args.reps} RM reps, {args.nfsim_reps} NFsim ref reps")

    if args.force_refs:
        dirs_to_clear = [NFSIM_DIR]
        if args.full:
            dirs_to_clear.extend([ODE_DIR, SSA_DIR])
        # Only clear refs for the selected models. Full-suite regeneration
        # happens naturally when `models` covers everything.
        for d in dirs_to_clear:
            if not os.path.isdir(d):
                continue
            for m in models:
                for path in glob.glob(os.path.join(d, f"{m}.*")):
                    os.remove(path)

    # Ensure directories
    for d in [XML_DIR, ODE_DIR, SSA_DIR, NFSIM_DIR]:
        os.makedirs(d, exist_ok=True)

    results = run_benchmark(
        models,
        args.reps,
        generate_refs_only=args.generate_refs,
        nfsim_reps=args.nfsim_reps,
        ssa_reps=args.ssa_reps,
        full_mode=args.full,
    )

    # If we just regenerated references (full or per-model), refresh
    # the MANIFEST.tsv so subsequent validate-only runs have a fresh
    # integrity baseline to compare against.  Tied to the same flag
    # that gates regeneration so a default validate run never
    # rewrites the manifest.
    if will_regen:
        manifest_path = ref_manifest.write_manifest(REF_DIR)
        print(f"Reference manifest written to {manifest_path}")

    # Write report
    write_report(results, args.output)
    print(f"\nReport written to {args.output}")

    # Summary.  Every model that failed or went untested is listed again
    # here, so the end of a long log says which ones and why.
    n_pass, n_fail, n_other, bad = tally(results)
    print(f"\n{'=' * 60}")
    for r in bad:
        why = (
            r.get("error")
            or "; ".join(r.get("mismatches", []))
            or ("no verdict reference" if r["verdict"] == "NO_REF" else "")
        )
        print(f"  {r['verdict']}: {r['model']}" + (f" ({why})" if why else ""))
    print(f"  TOTAL: {n_pass} PASS / {n_fail} FAIL / {n_other} other")
    print(f"{'=' * 60}")

    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
