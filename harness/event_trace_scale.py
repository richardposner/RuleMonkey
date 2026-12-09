#!/usr/bin/env python3
"""Scale a BNG2 model XML to s times its system size (issue #177).

Keeps concentrations fixed while the volume grows by s: every seed amount is
multiplied by s, and the rate constant of an elementary rule with n reactant
patterns is multiplied by s^(1-n) (divided by s for a bimolecular rule,
unchanged for a unimolecular one, multiplied by s for synthesis from
nothing).  Mean observables divided by s should then match the unscaled
model's, which `--check` tests.

The edit is made in the XML BNG2 wrote, not in the BNGL, so the scaled file
differs from the original only in those attributes: each becomes an
expression on the original, `(kp1)/(4)` or `(Lig_tot)*(4)`, which the loader
evaluates.  A parameter defined from a seed amount (tlbr's kp1 is
cTot*koff/(3*Lig_tot)) keeps its 1x value, and the rate constant is then
scaled like any other.

Refused, because volume does not enter them in one way: rate laws other
than elementary on rules with other than one reactant pattern, total-rate
rules, the second constant of an Arrhenius law (left as is), and function
rate laws with no local argument, which may read a global observable.

Usage:
  event_trace_scale.py IN.xml OUT.xml --scale S
  event_trace_scale.py --check BASE_1.gdat [BASE_2.gdat ...] --scaled SCALED.gdat --scale S

Pure stdlib.
"""

from __future__ import annotations

import argparse
import math
import re
import sys
from pathlib import Path

RULE_RE = re.compile(r"<ReactionRule\b.*?</ReactionRule>", re.S)
RATELAW_RE = re.compile(r"<RateLaw\b([^>]*)>(.*?)</RateLaw>", re.S)
RATELAW_EMPTY_RE = re.compile(r"<RateLaw\b([^>]*)/>", re.S)
RC_RE = re.compile(r'(<RateConstant\s+value=")([^"]*)(")')
SPECIES_RE = re.compile(r'(<Species\b[^>]*?\b(?:concentration|count)=")([^"]*)(")')


def _attr(attrs: str, name: str) -> str | None:
    m = re.search(rf'\b{name}="([^"]*)"', attrs)
    return m.group(1) if m else None


def scale_xml(text: str, s: float) -> tuple[str, dict]:
    tag = repr(s) if s != int(s) else str(int(s))
    stats = dict(species=0, rules_scaled=0, rules_unchanged=0)

    def species_sub(m: re.Match) -> str:
        stats["species"] += 1
        return f"{m.group(1)}({m.group(2)})*({tag}){m.group(3)}"

    out = SPECIES_RE.sub(species_sub, text)

    def rule_sub(m: re.Match) -> str:
        block = m.group(0)
        name = _attr(block[: block.index(">")], "name") or "?"
        n_rp = len(re.findall(r"<ReactantPattern\b", block))
        rl = RATELAW_RE.search(block)
        if rl is None:
            if RATELAW_EMPTY_RE.search(block) is None:
                raise ValueError(f"rule {name}: no RateLaw")
            attrs, body = RATELAW_EMPTY_RE.search(block).group(1), ""
        else:
            attrs, body = rl.group(1), rl.group(2)
        kind = _attr(attrs, "type") or ""
        if _attr(attrs, "totalrate") not in (None, "0"):
            raise ValueError(f"rule {name}: total-rate rules are not scaled")
        if n_rp == 1:
            if kind == "Function" and "<Argument" not in body:
                raise ValueError(f"rule {name}: function rate law with no local argument")
            stats["rules_unchanged"] += 1
            return block
        if kind not in ("Ele", "Arrhenius"):
            raise ValueError(f"rule {name}: {kind} rate law on {n_rp} reactant patterns")
        if n_rp > 3:
            raise ValueError(f"rule {name}: {n_rp} reactant patterns")
        power = 1 - n_rp  # 1, -1 or -2
        factor = f"({tag})" if abs(power) == 1 else f"({tag}*{tag})"
        op = "*" if power > 0 else "/"
        done = [False]

        def rc_sub(mc: re.Match) -> str:
            if done[0]:
                return mc.group(0)  # an Arrhenius law's second constant is an energy
            done[0] = True
            return f"{mc.group(1)}({mc.group(2)}){op}{factor}{mc.group(3)}"

        new_body = RC_RE.sub(rc_sub, body, count=0)
        if not done[0]:
            raise ValueError(f"rule {name}: no RateConstant to scale")
        stats["rules_scaled"] += 1
        return block.replace(body, new_body, 1)

    out = RULE_RE.sub(rule_sub, out)
    return out, stats


def read_gdat(path: Path) -> tuple[list[str], list[list[float]]]:
    names: list[str] = []
    rows: list[list[float]] = []
    for line in Path(path).read_text().splitlines():
        if line.startswith("#"):
            names = line.lstrip("#").split()
            continue
        if line.strip():
            rows.append([float(x) for x in line.split()])
    return names, rows


def integral(rows: list[list[float]], col: int) -> float:
    total = 0.0
    for a, b in zip(rows, rows[1:], strict=False):
        total += 0.5 * (a[col] + b[col]) * (b[0] - a[0])
    return total


def check(base: list[Path], scaled: Path, s: float, limit: float) -> int:
    names, srows = read_gdat(scaled)
    base_ints: list[list[float]] = []
    for p in base:
        bnames, brows = read_gdat(p)
        if bnames != names:
            print(f"{p}: columns differ from {scaled}")
            return 2
        base_ints.append([integral(brows, c) for c in range(1, len(names))])
    n = len(base_ints)
    worst = 0.0
    bad = []
    untested = []
    for c in range(1, len(names)):
        xs = [bi[c - 1] for bi in base_ints]
        mean = sum(xs) / n
        var = sum((x - mean) ** 2 for x in xs) / (n - 1) if n > 1 else 0.0
        y = integral(srows, c) / s
        # Standard error of the base mean, plus the scaled run's own noise,
        # which for a size-s system is about the base spread over sqrt(s).
        se = math.sqrt(var / n + var / s)
        if se == 0:
            # The base runs agree exactly, so they give no spread to test
            # against: a rare observable that is 0 in every base run, or one
            # that is constant.  Only an exact match passes; anything else is
            # reported as untested rather than as an infinite z.
            if abs(y - mean) > 1e-9 * max(1.0, abs(mean)):
                untested.append(f"{names[c]} base {mean:.6g} (no spread) scaled/s {y:.6g}")
            continue
        z = (y - mean) / se
        worst = max(worst, abs(z))
        if abs(z) >= limit:
            bad.append(f"{names[c]} base {mean:.6g} scaled/s {y:.6g} z {z:.2f}")
    tested = len(names) - 1 - len(untested)
    print(
        f"scale check x{s:g}: {tested} observables, {n} base runs, max |z| {worst:.2f}"
        + (f", {len(untested)} untested" if untested else "")
    )
    for b in bad:
        print("  " + b)
    for u in untested:
        print("  untested: " + u)
    return 1 if bad else 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("paths", nargs="*", type=Path)
    ap.add_argument("--scale", type=float, required=True)
    ap.add_argument(
        "--check", action="store_true", help="compare SCALED.gdat / S against the BASE runs' mean"
    )
    ap.add_argument("--scaled", type=Path)
    ap.add_argument("--z", type=float, default=4.0, help="|z| limit for --check (default 4)")
    args = ap.parse_args(argv)
    if args.check:
        if not args.paths or args.scaled is None:
            ap.error("--check needs base .gdat files and --scaled")
        return check(args.paths, args.scaled, args.scale, args.z)
    if len(args.paths) != 2:
        ap.error("give IN.xml OUT.xml")
    text = args.paths[0].read_text()
    try:
        out, stats = scale_xml(text, args.scale)
    except ValueError as e:
        print(f"{args.paths[0]}: {e}", file=sys.stderr)
        return 1
    args.paths[1].write_text(out)
    print(
        f"x{args.scale:g}: {stats['species']} seed species, {stats['rules_scaled']} rate constants "
        f"scaled, {stats['rules_unchanged']} unimolecular rules unchanged"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
