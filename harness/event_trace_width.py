#!/usr/bin/env python3
"""How many events of a RuleMonkey trajectory could run concurrently (issue #177).

Reads an event trace written by a dev-profiles `rm_driver` with
`RM_EVENT_TRACE=<path>` (cpp/rulemonkey/event_trace.hpp), and measures the
dependency structure of the accepted events: how wide the trajectory is if
events that touch different complexes are run at the same time, and how
many rejected candidates a null-event sampler would draw per accepted event.

This is critical-path analysis of one recorded trajectory.  It says how much
parallelism exists, not how fast any parallel code would be.

Dependency model
----------------
Complex ids never recycle, so they serve as tokens.  An event READS the
complexes its reactant molecules sat in before it fired, and WRITES those and
the complexes of the molecules it changed (a merge reads two ids and writes
one; a split reads one and writes two).  An event depends on the last earlier
event in its window that wrote any token it reads.

Metrics, each computed in consecutive windows of W events and reported as the
median over windows:

  rounds R(W)      Interaction depth.  Weight 1 for an event that reads two or
                   more complexes (it joins two processes), 0 for any other
                   event; R is the heaviest chain plus one.  The number of
                   synchronization rounds if each complex is advanced by its
                   own thread.  width_rounds = W / R.
  steps T(W)       Within a round, the events of one complex still run one
                   after another.  T is the sum over rounds of the longest
                   such chain inside the round: serial steps with unlimited
                   threads.  width_steps = W / T.
  depth D(W)       Event-level depth: every event weight 1, complex tokens.
                   width_events = W / D.  D <= T.
  hot H(W)         The largest number of events in the window on one complex
                   lineage, as a share of W.  A bound from the busiest thread.
  nbr depth N(W)   Event-level depth with the molecules of each event's
                   affected set as tokens instead of complexes.  Optimistic
                   inside a gel: it ignores the same-complex test a
                   bimolecular rule makes.  Molecule ids are reused after a
                   deletion, which can only add false dependencies.
                   width_nbr = W / N.
  double touch     Share of the molecules touched in a window (in any event's
                   affected set) that two or more events touched.

An event on a rule whose rate reads a global observable is a barrier: it
depends on every earlier event of its window and has weight 1.  Every metric
is reported with barriers and with those events treated as ordinary.

Rejection cost, from the rule-total samples, as a time-weighted ratio
integral(Lambda) / integral(a0), where a0 is the total propensity and Lambda a
bound on it:

  S0  every reactant slot bounded by (live molecules of its seed type) x
      (most embeddings one molecule was seen to hold in the slice);
  S1  unimolecular rules exact; for a bimolecular rule the slot with the
      smaller live fraction exact and the other bounded as in S0.

The per-molecule maxima are what the slice showed, so a real sampler would
need bounds at least this large: Lambda is a lower bound on the bound.  For
elementary rules Lambda uses the rate constant; for local-rate, MM and
dynamic-rate rules it scales the rule's own propensity by bound / live, which
takes the mean rate for the maximum (optimistic).

File layout (native byte order, no padding; str = u32 length + bytes)
----------------------------------------------------------------------
  header  "RMTRACE1" u32 version
          i64 start_event f64 start_time i64 max_events
          i32 sample_every i32 heavy_every i32 n_fixed_species
          i32 n_types {str}
          i32 n_rules {str name, i32 molecularity, i32 seed_type_a,
                       i32 seed_type_b, u32 flags, f64 rate_value,
                       f64 symmetry_factor, f64 corr_a, f64 corr_b}
          rule flags: 1 local rate, 2 reads a global observable, 4 three or
          more reactant patterns, 8 dynamic rate, 16/32 slot A/B counted per
          complex, 64 not elementary, 128 whole-complex expansion, 256 total
          rate
  'B' i64 event f64 time i32 live_mols i32 live_complexes
  'S' i64 event f64 time i32 live_mols i32 live_complexes
      n_rules x {f64 propensity, f64 a_total, f64 b_total}
      n_types x {i32 live}
  'H' i64 event i32 largest_complex n_rules x {i32 max_a, i32 max_b}
  'E' i64 event f64 time i32 rule u8 flags
      u16 n {i32 cx, i32 size} u16 n {i32 cx} u32 n {i32 mol}
  'Z' i64 next_event f64 time i32 live_mols i32 live_complexes i64 nulls

Usage
-----
  event_trace_width.py TRACE [--label NAME] [--json OUT.json] [--tsv OUT.tsv]
  event_trace_width.py --aggregate A.json B.json ... [--md OUT.md]
  event_trace_width.py --self-test

Pure stdlib.  Reports; never gates.
"""

from __future__ import annotations

import argparse
import json
import math
import struct
import sys
from pathlib import Path

RULE_LOCAL = 1
RULE_GLOBAL = 2
RULE_NARY = 4
RULE_DYNAMIC = 8
RULE_PERCX_A = 16
RULE_PERCX_B = 32
RULE_NONELE = 64
RULE_TOTAL = 256

EV_BOND = 1
EV_CREATE = 2
EV_DELETE = 4
EV_BARRIER = 8

DEFAULT_WINDOWS = (
    100,
    200,
    500,
    1000,
    2000,
    5000,
    10000,
    20000,
    50000,
    100000,
    200000,
    500000,
    1000000,
)
NBR_WINDOWS = (100, 1000, 10000, 100000, 1000000)
ROUND_LIMIT = 10  # the decision rule's "interaction depth at most 10"


# --------------------------------------------------------------------------
# Reading
# --------------------------------------------------------------------------


class Trace:
    """A parsed trace: header, events and samples."""

    def __init__(self) -> None:
        self.header: dict = {}
        self.types: list[str] = []
        self.rules: list[dict] = []
        self.begin: tuple | None = None
        self.end: tuple | None = None
        self.truncated = False
        self.samples: list[tuple] = []  # (event, time, live_mols, live_cx, rule_rows, type_counts)
        self.heavy: list[tuple] = []  # (event, largest, max_a list, max_b list)
        # Events, as parallel lists to keep memory down.
        self.ev_rule: list[int] = []
        self.ev_flags: list[int] = []
        self.ev_time: list[float] = []
        self.ev_reads: list[tuple] = []
        self.ev_sizes: list[tuple] = []
        self.ev_post: list[tuple] = []
        self.ev_aff: list[tuple] = []


def read_trace(path: Path) -> Trace:
    data = Path(path).read_bytes()
    tr = Trace()
    pos = 0

    def take(fmt: str):
        nonlocal pos
        vals = struct.unpack_from(fmt, data, pos)
        pos += struct.calcsize(fmt)
        return vals

    def take_str() -> str:
        nonlocal pos
        (n,) = struct.unpack_from("<I", data, pos)
        pos += 4
        s = data[pos : pos + n].decode("utf-8", "replace")
        pos += n
        return s

    if data[:8] != b"RMTRACE1":
        raise ValueError(f"{path}: not an RM event trace")
    pos = 8
    (version,) = take("<I")
    if version != 1:
        raise ValueError(f"{path}: trace version {version}, expected 1")
    start_event, start_time, max_events = take("<qdq")
    sample_every, heavy_every, n_fixed = take("<iii")
    tr.header = dict(
        start_event=start_event,
        start_time=start_time,
        max_events=max_events,
        sample_every=sample_every,
        heavy_every=heavy_every,
        n_fixed_species=n_fixed,
    )
    (n_types,) = take("<i")
    tr.types = [take_str() for _ in range(n_types)]
    (n_rules,) = take("<i")
    for _ in range(n_rules):
        name = take_str()
        mol, ta, tb, flags = take("<iiiI")
        rate, sym, ca, cb = take("<dddd")
        tr.rules.append(
            dict(
                name=name,
                molecularity=mol,
                seed_a=ta,
                seed_b=tb,
                flags=flags,
                rate=rate,
                sym=sym,
                corr_a=ca,
                corr_b=cb,
            )
        )

    rule_fmt = "<" + "ddd" * n_rules
    rule_size = struct.calcsize(rule_fmt)
    type_fmt = f"<{n_types}i"
    type_size = struct.calcsize(type_fmt)
    heavy_fmt = f"<{2 * n_rules}i"
    heavy_size = struct.calcsize(heavy_fmt)
    try:
        _read_records(
            tr, data, pos, path, rule_fmt, rule_size, type_fmt, type_size, heavy_fmt, heavy_size
        )
    except struct.error:
        tr.truncated = True  # the last record is incomplete; it is dropped
    if tr.end is None:
        # The run stopped before closing its trace (it was killed, or it
        # crashed).  Analyse what was written, and say so: the end record's
        # live-complex count and null-event count are unknown, so the replay
        # check cannot be made.
        tr.truncated = True
        last_ev = tr.begin[0] + len(tr.ev_rule) if tr.begin else len(tr.ev_rule)
        last_t = tr.ev_time[-1] if tr.ev_time else float("nan")
        tr.end = (last_ev, last_t, -1, -1, 0)
    return tr


def _read_records(
    tr, data, pos, path, rule_fmt, rule_size, type_fmt, type_size, heavy_fmt, heavy_size
) -> None:
    n = len(data)
    unpack = struct.unpack_from
    ev_rule, ev_flags, ev_time = tr.ev_rule, tr.ev_flags, tr.ev_time
    ev_reads, ev_sizes, ev_post, ev_aff = tr.ev_reads, tr.ev_sizes, tr.ev_post, tr.ev_aff
    while pos < n:
        tag = data[pos]
        pos += 1
        if tag == 0x45:  # 'E'
            _ev, t, rule, flags, nr = unpack("<qdiBH", data, pos)
            pos += 23
            rs = unpack(f"<{2 * nr}i", data, pos)
            pos += 8 * nr
            (npost,) = unpack("<H", data, pos)
            pos += 2
            post = unpack(f"<{npost}i", data, pos)
            pos += 4 * npost
            (naff,) = unpack("<I", data, pos)
            pos += 4
            aff = unpack(f"<{naff}i", data, pos)
            pos += 4 * naff
            ev_rule.append(rule)
            ev_flags.append(flags)
            ev_time.append(t)
            ev_reads.append(rs[0::2])
            ev_sizes.append(rs[1::2])
            ev_post.append(post)
            ev_aff.append(aff)
        elif tag == 0x53:  # 'S'
            ev, t, lm, lc = unpack("<qdii", data, pos)
            pos += 24
            rows = unpack(rule_fmt, data, pos)
            pos += rule_size
            counts = unpack(type_fmt, data, pos)
            pos += type_size
            tr.samples.append((ev, t, lm, lc, rows, counts))
        elif tag == 0x48:  # 'H'
            ev, largest = unpack("<qi", data, pos)
            pos += 12
            mx = unpack(heavy_fmt, data, pos)
            pos += heavy_size
            tr.heavy.append((ev, largest, mx[0::2], mx[1::2]))
        elif tag == 0x42:  # 'B'
            tr.begin = unpack("<qdii", data, pos)
            pos += 24
        elif tag == 0x5A:  # 'Z'
            tr.end = unpack("<qdiiq", data, pos)
            pos += 32
        else:
            raise ValueError(f"{path}: unknown record tag {tag!r} at byte {pos - 1}")


# --------------------------------------------------------------------------
# Dependency widths
# --------------------------------------------------------------------------


def _median(xs: list[float]) -> float:
    if not xs:
        return float("nan")
    s = sorted(xs)
    m = len(s) // 2
    return s[m] if len(s) % 2 else 0.5 * (s[m - 1] + s[m])


def complex_widths(reads, posts, flags, windows, barriers: bool) -> dict:
    """Rounds, steps, depth and hot share per window size, complex tokens."""
    n = len(reads)
    out = {}
    for W in windows:
        n_win = n // W
        if n_win == 0:
            continue
        rounds_l, steps_l, depth_l, hot_l = [], [], [], []
        for w in range(n_win):
            lo, hi = w * W, (w + 1) * W
            rnd: dict[int, int] = {}  # token -> round of its last writer
            chn: dict[int, int] = {}  # token -> chain length within that round
            dep: dict[int, int] = {}  # token -> event-level depth
            cnt: dict[int, int] = {}  # token -> events on its lineage
            round_cost: dict[int, int] = {}
            max_round = 0
            max_dep = 0
            for i in range(lo, hi):
                rd = reads[i]
                barrier = barriers and (flags[i] & EV_BARRIER)
                if barrier:
                    r = max_round + 1
                    c = 1
                    d = max_dep + 1
                else:
                    r = 0
                    d = 0
                    for t in rd:
                        x = rnd.get(t)
                        if x is not None and x > r:
                            r = x
                        y = dep.get(t, 0)
                        if y > d:
                            d = y
                    if len(rd) >= 2:
                        r += 1
                        c = 1
                    else:
                        c = 0
                        for t in rd:
                            if rnd.get(t) == r:
                                y = chn[t]
                                if y > c:
                                    c = y
                        c += 1
                    d += 1
                for t in rd:
                    rnd[t] = r
                    chn[t] = c
                    dep[t] = d
                    cnt[t] = cnt.get(t, 0) + 1
                for t in posts[i]:
                    rnd[t] = r
                    chn[t] = c
                    dep[t] = d
                if r > max_round:
                    max_round = r
                if d > max_dep:
                    max_dep = d
                if c > round_cost.get(r, 0):
                    round_cost[r] = c
            rounds_l.append(max_round + 1)
            steps_l.append(sum(round_cost.values()))
            depth_l.append(max_dep)
            hot_l.append((max(cnt.values()) if cnt else 0) / W)
        R = _median(rounds_l)
        T = _median(steps_l)
        D = _median(depth_l)
        out[W] = dict(
            windows=n_win,
            rounds=R,
            rounds_max=max(rounds_l),
            steps=T,
            depth=D,
            hot=_median(hot_l),
            width_rounds=W / R,
            width_steps=W / T,
            width_events=W / D,
        )
    return out


def neighbourhood_widths(affs, flags, windows, barriers: bool) -> dict:
    """Event-level depth with affected molecules as tokens, and double touch."""
    n = len(affs)
    out = {}
    for W in windows:
        n_win = n // W
        if n_win == 0:
            continue
        depth_l, touch_l = [], []
        for w in range(n_win):
            lo, hi = w * W, (w + 1) * W
            dep: dict[int, int] = {}
            touched: dict[int, int] = {}
            max_dep = 0
            for i in range(lo, hi):
                aff = affs[i]
                if barriers and (flags[i] & EV_BARRIER):
                    d = max_dep + 1
                else:
                    d = 0
                    for m in aff:
                        y = dep.get(m, 0)
                        if y > d:
                            d = y
                    d += 1
                for m in aff:
                    dep[m] = d
                    touched[m] = touched.get(m, 0) + 1
                if d > max_dep:
                    max_dep = d
            depth_l.append(max_dep)
            if touched:
                multi = sum(1 for v in touched.values() if v >= 2)
                touch_l.append(multi / len(touched))
        D = _median(depth_l)
        out[W] = dict(windows=n_win, depth=D, width_nbr=W / D, double_touch=_median(touch_l))
    return out


# --------------------------------------------------------------------------
# Rejection cost
# --------------------------------------------------------------------------


def rejection_cost(tr: Trace) -> dict:
    rules = tr.rules
    nr = len(rules)
    max_a = [1] * nr
    max_b = [1] * nr
    for _ev, _largest, ma, mb in tr.heavy:
        for r in range(nr):
            if ma[r] > max_a[r]:
                max_a[r] = ma[r]
            if mb[r] > max_b[r]:
                max_b[r] = mb[r]

    def analytic_k(r: int):
        ru = rules[r]
        if ru["flags"] & (RULE_LOCAL | RULE_DYNAMIC | RULE_NONELE | RULE_NARY | RULE_TOTAL):
            return None
        k = ru["rate"] * ru["sym"]
        if not ru["flags"] & RULE_PERCX_A:
            k /= ru["corr_a"] if ru["corr_a"] > 0 else 1.0
        if ru["molecularity"] >= 2 and not ru["flags"] & RULE_PERCX_B:
            k /= ru["corr_b"] if ru["corr_b"] > 0 else 1.0
        return k

    ks = [analytic_k(r) for r in range(nr)]
    # For the others, the largest propensity per unit of live count seen.
    emp = [0.0] * nr
    for _ev, _t, _lm, _lc, rows, _counts in tr.samples:
        for r in range(nr):
            a, A, B = rows[3 * r], rows[3 * r + 1], rows[3 * r + 2]
            live = A * B if rules[r]["molecularity"] >= 2 else A
            if live > 0 and a > 0:
                emp[r] = max(emp[r], a / live)

    # Each sample is written at an accepted event, so averaging Lambda/a0
    # over samples estimates candidates per accepted event without the bias a
    # left-point time integral has when a0 moves between sparse samples.
    lam0 = [0.0] * nr
    lam1 = [0.0] * nr
    unbounded = set()
    ratios0, ratios1, calib = [], [], []
    begin_ev = tr.begin[0] if tr.begin else 0
    ev_time = tr.ev_time
    for ev, t, _lm, _lc, rows, counts in tr.samples:
        a0 = 0.0
        L0 = 0.0
        L1 = 0.0
        per0 = [0.0] * nr
        per1 = [0.0] * nr
        for r in range(nr):
            ru = rules[r]
            a, A, B = rows[3 * r], rows[3 * r + 1], rows[3 * r + 2]
            a0 += a
            mol = ru["molecularity"]
            if mol == 0 or ru["seed_a"] < 0 or ru["flags"] & (RULE_NARY | RULE_TOTAL):
                # Nothing to bound: synthesis, a total rate, or a rule of
                # three or more patterns (counted exact, and flagged).
                per0[r] = per1[r] = a
                continue
            bound_a = counts[ru["seed_a"]] * max_a[r]
            if mol >= 2 and ru["seed_b"] >= 0:
                bound_b = counts[ru["seed_b"]] * max_b[r]
                b0 = bound_a * bound_b
                b1 = min(A * bound_b, bound_a * B)
                live = A * B
            else:
                b0 = bound_a
                b1 = None  # exact
                live = A
            k = ks[r]
            if k is not None:
                l0 = k * b0
                l1 = a if b1 is None else k * b1
            elif live > 0:
                l0 = a * b0 / live
                l1 = a if b1 is None else a * b1 / live
            elif emp[r] > 0:
                l0 = emp[r] * b0
                l1 = 0.0 if b1 is None else emp[r] * b1
            else:
                l0 = l1 = 0.0
                if b0 > 0:
                    unbounded.add(r)
            per0[r] = max(l0, a)
            per1[r] = max(l1, a)
        if a0 <= 0:
            continue
        L0 = sum(per0)
        L1 = sum(per1)
        ratios0.append(L0 / a0)
        ratios1.append(L1 / a0)
        for r in range(nr):
            lam0[r] += per0[r] / a0
            lam1[r] += per1[r] / a0
        # The state sampled is the one that held between the previous
        # accepted event and this one, so a0 times that gap is Exp(1) per
        # draw, inflated by RM's own null events.
        k_ev = ev - begin_ev
        if 1 <= k_ev < len(ev_time):
            calib.append(a0 * (ev_time[k_ev] - ev_time[k_ev - 1]))
    n_events = len(tr.ev_rule)
    nulls = tr.end[4]
    expect = (n_events + nulls) / n_events if n_events else float("nan")

    def top(lam):
        order = sorted(range(nr), key=lambda r: -lam[r])[:5]
        return [
            dict(rule=rules[r]["name"] or f"rule{r}", share=lam[r] / sum(lam) if sum(lam) else 0)
            for r in order
            if lam[r] > 0
        ]

    approx = sum(1 for r in range(nr) if ks[r] is None and rules[r]["molecularity"] > 0)
    mean = lambda xs: sum(xs) / len(xs) if xs else float("nan")  # noqa: E731
    return dict(
        ratio_s0=mean(ratios0),
        ratio_s1=mean(ratios1),
        samples=len(ratios0),
        events=n_events,
        nulls=nulls,
        # Should be 1 within about 1/sqrt(samples): checks that the sampled
        # a0 is the propensity the engine drew its waiting times from.
        calibration=mean(calib) / expect if calib else float("nan"),
        top_s0=top(lam0),
        top_s1=top(lam1),
        rules_ratio_method=approx,
        rules_never_live=[rules[r]["name"] or f"rule{r}" for r in sorted(unbounded)],
    )


# --------------------------------------------------------------------------
# Structure
# --------------------------------------------------------------------------


def structure(tr: Trace) -> dict:
    kinds = dict(internal=0, merge=0, split=0, create=0, delete=0)
    giant = 0
    barrier = 0
    live = tr.begin[2] if tr.begin else 0
    sample_live = {s[0]: s[2] for s in tr.samples}
    start = tr.begin[0] if tr.begin else 0
    every = tr.header["sample_every"]
    for i, rd in enumerate(tr.ev_reads):
        f = tr.ev_flags[i]
        if f & EV_BARRIER:
            barrier += 1
        post = tr.ev_post[i]
        if f & EV_DELETE:
            kinds["delete"] += 1
        elif f & EV_CREATE:
            kinds["create"] += 1
        elif len(rd) >= 2:
            kinds["merge"] += 1
        elif any(c not in rd for c in post):
            kinds["split"] += 1
        else:
            kinds["internal"] += 1
        live = sample_live.get(start + (i // every) * every, live)
        sizes = tr.ev_sizes[i]
        if sizes and live > 0 and max(sizes) >= 0.01 * live:
            giant += 1
    n = len(tr.ev_reads) or 1
    largest = [h[1] for h in tr.heavy]
    lives = [s[2] for s in tr.samples]
    cxs = [s[3] for s in tr.samples]
    return dict(
        events=len(tr.ev_reads),
        t_start=tr.begin[1] if tr.begin else float("nan"),
        t_end=tr.end[1],
        kinds={k: v / n for k, v in kinds.items()},
        giant_share=giant / n,
        barrier_share=barrier / n,
        live_mols_begin=tr.begin[2] if tr.begin else 0,
        live_cx_begin=tr.begin[3] if tr.begin else 0,
        live_cx_end=tr.end[3],
        live_cx_mean=sum(cxs) / len(cxs) if cxs else 0,
        largest_complex_max=max(largest) if largest else 0,
        largest_complex_share=(max(largest) / max(lives)) if largest and lives else 0,
        mean_affected=sum(len(a) for a in tr.ev_aff) / n,
        n_fixed_species=tr.header["n_fixed_species"],
    )


def replay_check(tr: Trace) -> dict:
    """Replay complex births and deaths and compare with the end record.

    A reactant complex whose id is not among the event's written complexes
    died (merged away, or deleted with its last molecule); a written id that
    was not a reactant complex was born (a split, or a created molecule).
    Starting from the begin record's live-complex count this must reach the
    end record's, unless Fixed species are replenished outside the trace.
    """
    births = deaths = 0
    for rd, post in zip(tr.ev_reads, tr.ev_post, strict=True):
        deaths += sum(1 for c in rd if c not in post)
        births += sum(1 for c in post if c not in rd)
    begin = tr.begin[3] if tr.begin else 0
    end = tr.end[3]
    replayed = begin + births - deaths
    return dict(
        begin=begin,
        births=births,
        deaths=deaths,
        replayed=replayed,
        end=end,
        ok=None if tr.truncated else replayed == end,
    )


# --------------------------------------------------------------------------
# Driver
# --------------------------------------------------------------------------


def analyse(path: Path, label: str, windows=DEFAULT_WINDOWS, nbr_windows=NBR_WINDOWS) -> dict:
    tr = read_trace(path)
    has_barrier = any(f & EV_BARRIER for f in tr.ev_flags)
    res = dict(label=label, trace=str(path), header=tr.header, has_barriers=has_barrier)
    res["structure"] = structure(tr)
    res["replay"] = replay_check(tr)
    res["truncated"] = tr.truncated
    res["complex"] = {
        "barriers": complex_widths(tr.ev_reads, tr.ev_post, tr.ev_flags, windows, True)
    }
    res["nbr"] = {"barriers": neighbourhood_widths(tr.ev_aff, tr.ev_flags, nbr_windows, True)}
    if has_barrier:
        res["complex"]["ordinary"] = complex_widths(
            tr.ev_reads, tr.ev_post, tr.ev_flags, windows, False
        )
        res["nbr"]["ordinary"] = neighbourhood_widths(tr.ev_aff, tr.ev_flags, nbr_windows, False)
    else:
        res["complex"]["ordinary"] = res["complex"]["barriers"]
        res["nbr"]["ordinary"] = res["nbr"]["barriers"]
    res["rejection"] = rejection_cost(tr)
    res["decision"] = decide(res)
    return res


def w_star(cw: dict):
    """Largest window whose median rounds stay at most ROUND_LIMIT."""
    best = None
    for W in sorted(int(k) for k in cw):
        if cw[W if W in cw else str(W)]["rounds"] <= ROUND_LIMIT:
            best = W
    return best


def decide(res: dict) -> dict:
    cw = res["complex"]["barriers"]
    ws = w_star(cw)
    if ws is None:
        return dict(w_star=None, width=None)
    row = cw[ws] if ws in cw else cw[str(ws)]
    return dict(w_star=ws, width=row["width_rounds"], steps_width=row["width_steps"])


def write_tsv(res: dict, path: Path) -> None:
    lines = [
        "variant\tlevel\tW\twindows\trounds\tsteps\tdepth\thot\twidth_rounds\twidth_steps\t"
        "width_events\tnbr_depth\twidth_nbr\tdouble_touch"
    ]
    for variant in ("barriers", "ordinary"):
        cw = res["complex"][variant]
        nw = res["nbr"][variant]
        for W in sorted(set(map(int, cw)) | set(map(int, nw))):
            c = cw.get(W) or cw.get(str(W)) or {}
            nb = nw.get(W) or nw.get(str(W)) or {}

            def g(d, k):
                v = d.get(k)
                return "" if v is None else f"{v:.6g}"

            lines.append(
                "\t".join(
                    [
                        variant,
                        "complex",
                        str(W),
                        g(c, "windows") or g(nb, "windows"),
                        g(c, "rounds"),
                        g(c, "steps"),
                        g(c, "depth"),
                        g(c, "hot"),
                        g(c, "width_rounds"),
                        g(c, "width_steps"),
                        g(c, "width_events"),
                        g(nb, "depth"),
                        g(nb, "width_nbr"),
                        g(nb, "double_touch"),
                    ]
                )
            )
    Path(path).write_text("\n".join(lines) + "\n")


def _fmt(v, digits=3):
    if v is None:
        return "–"
    if isinstance(v, float) and math.isnan(v):
        return "–"
    if isinstance(v, (int,)) or (isinstance(v, float) and v >= 100):
        return f"{v:,.0f}"
    return f"{v:.{digits}g}"


def _largest(table: dict) -> dict:
    """The row of the largest window in a {W: row} table (JSON keys are strings)."""
    if not table:
        return {}
    return table[max(table, key=lambda k: int(k))]


# Assumed GPU constants for the sensitivity table: the fixed cost of one
# synchronization round (issue #177: 50 to 500 us), the cost of one event on
# one GPU thread as a multiple of RuleMonkey's own cost per event on one CPU
# core (an event is latency-bound pointer chasing, which one GPU thread runs
# far slower than one CPU core), and candidate checks per second (issue #177:
# 1e7 to 1e9).  They are assumptions, not measurements.
SENSITIVITY = (
    ("optimistic", 50.0, 10.0, 1e9),
    ("middle", 200.0, 30.0, 1e8),
    ("pessimistic", 500.0, 100.0, 1e7),
)


def projected_speedup(row: dict, ratio: float, cpu_us: float, t_round: float, thr: float, x: float):
    """Speedup over one CPU core, per event, at the window W* of the decision rule.

    GPU time per event = t_round / width_rounds + thr * cpu_us / width_steps
    + ratio / x, where ratio is candidates per accepted event.
    """
    if not row or not cpu_us or math.isnan(ratio):
        return None
    gpu = t_round / row["width_rounds"] + thr * cpu_us / row["width_steps"] + 1e6 * ratio / x
    return cpu_us / gpu


def aggregate(paths: list[Path], cpu_us: dict[str, float] | None = None) -> str:
    rows = [json.loads(Path(p).read_text()) for p in paths]
    cpu_us = cpu_us or {}
    out = []
    out.append(
        "| run | events | molecules | merge | giant | W* | width at W* | rounds width | "
        "steps width | event width | nbr width | double touch 10³ | Λ/a₀ S0 | Λ/a₀ S1 | "
        "calib | replay |"
    )
    out.append("|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|")
    for r in rows:
        st = r["structure"]
        big = _largest(r["complex"]["barriers"])
        nbig = _largest(r["nbr"]["barriers"])
        n3 = r["nbr"]["barriers"].get("1000", {})
        dec = r["decision"]
        rj = r["rejection"]
        rp = r.get("replay", {})
        out.append(
            "| "
            + " | ".join(
                [
                    r["label"],
                    _fmt(st["events"]),
                    _fmt(st["live_mols_begin"]),
                    f"{st['kinds']['merge']:.0%}",
                    f"{st['giant_share']:.0%}",
                    _fmt(dec.get("w_star")),
                    _fmt(dec.get("width")),
                    _fmt(big.get("width_rounds")),
                    _fmt(big.get("width_steps")),
                    _fmt(big.get("width_events")),
                    _fmt(nbig.get("width_nbr")),
                    _fmt(n3.get("double_touch")),
                    _fmt(rj["ratio_s0"]),
                    _fmt(rj["ratio_s1"]),
                    _fmt(rj["calibration"]),
                    "cut short" if rp.get("ok") is None else "ok" if rp["ok"] else "MISMATCH",
                ]
            )
            + " |"
        )
    out.append("")
    out.append(
        "Widths in the rounds, steps, event and nbr columns are at the largest window "
        "of the slice; the projections below use the window W*."
    )
    if cpu_us:
        out.append("")
        head = (
            "| run | RM µs/event | "
            + " | ".join(
                f"{name} ({t:g} µs/round, thread {thr:g}x, {x:.0e}/s)"
                for name, t, thr, x in SENSITIVITY
            )
            + " |"
        )
        out.append(head)
        out.append("|---|---:|" + "---:|" * len(SENSITIVITY))
        for r in rows:
            us = cpu_us.get(r["label"])
            ws = r["decision"].get("w_star")
            row = r["complex"]["barriers"].get(str(ws), {}) if ws else {}
            ratio = min(r["rejection"]["ratio_s0"], r["rejection"]["ratio_s1"])
            cells = [r["label"], _fmt(us)]
            for _name, t, thr, x in SENSITIVITY:
                sp = projected_speedup(row, ratio, us, t, thr, x) if us else None
                cells.append(_fmt(sp))
            out.append("| " + " | ".join(cells) + " |")
    return "\n".join(out) + "\n"


# --------------------------------------------------------------------------
# Self-test on a hand-made trace
# --------------------------------------------------------------------------


def _self_test() -> int:
    """Ten events with depths worked out by hand.

    Complexes 1 and 2 each run an internal chain; 1 and 2 merge into 1;
    1 splits into 1 and 3; 3 runs one more event; then an event on 4 that
    nothing else touches.

      i  reads  post   kind      round chain depth
      0  1      1      internal  0     1     1
      1  1      1      internal  0     2     2
      2  2      2      internal  0     1     1
      3  2      2      internal  0     2     2
      4  2      2      internal  0     3     3
      5  1,2    1      merge     1     1     4
      6  1      1      internal  1     2     5
      7  1      1,3    split     1     3     6
      8  3      3      internal  1     4     7
      9  4      4      internal  0     1     1

    Rounds = 2.  Steps = cost(round 0) + cost(round 1) = 3 + 4 = 7.
    Event depth = 7.  Hot share: complex 1 lineage has events 0,1,5,6,7 = 5.
    """
    reads = [(1,), (1,), (2,), (2,), (2,), (1, 2), (1,), (1,), (3,), (4,)]
    posts = [(1,), (1,), (2,), (2,), (2,), (1,), (1,), (1, 3), (3,), (4,)]
    flags = [0] * 10
    got = complex_widths(reads, posts, flags, (10,), True)[10]
    want = dict(rounds=2, steps=7, depth=7, hot=0.5)
    ok = True
    for k, v in want.items():
        if abs(got[k] - v) > 1e-12:
            print(f"self-test FAIL: {k} = {got[k]}, want {v}")
            ok = False

    # Barrier at event 9: it depends on everything before it.
    flags_b = [0] * 9 + [EV_BARRIER]
    gb = complex_widths(reads, posts, flags_b, (10,), True)[10]
    if gb["rounds"] != 3 or gb["depth"] != 8:
        print(f"self-test FAIL: barrier rounds={gb['rounds']} depth={gb['depth']}, want 3 and 8")
        ok = False
    go = complex_widths(reads, posts, flags_b, (10,), False)[10]
    if go["rounds"] != 2:
        print(f"self-test FAIL: barrier treated as ordinary gave rounds={go['rounds']}, want 2")
        ok = False

    # Neighbourhood level: molecules as tokens.  Events 0 and 1 share
    # molecule 10; event 2 touches 20 only; event 3 touches 10 and 20.
    affs = [(10, 11), (10,), (20,), (10, 20)]
    nb = neighbourhood_widths(affs, [0] * 4, (4,), True)[4]
    # depths 1, 2, 1, 3 -> 3; touched {10:3, 11:1, 20:2} -> 2 of 3 twice.
    if nb["depth"] != 3 or abs(nb["double_touch"] - 2 / 3) > 1e-12:
        print(f"self-test FAIL: nbr depth={nb['depth']} double_touch={nb['double_touch']}")
        ok = False
    print("self-test", "passed" if ok else "FAILED")
    return 0 if ok else 1


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("trace", nargs="?", type=Path)
    ap.add_argument("--label", default=None)
    ap.add_argument("--json", type=Path, default=None, help="write the full result here")
    ap.add_argument("--tsv", type=Path, default=None, help="write width against W here")
    ap.add_argument(
        "--aggregate",
        nargs="+",
        type=Path,
        default=None,
        help="print one Markdown table from several --json results",
    )
    ap.add_argument("--md", type=Path, default=None, help="with --aggregate, also write here")
    ap.add_argument(
        "--cpu-us",
        type=Path,
        default=None,
        help="with --aggregate: TSV of label and RM microseconds per event, "
        "for the projected-speedup table",
    )
    ap.add_argument("--self-test", action="store_true")
    args = ap.parse_args(argv)

    if args.self_test:
        return _self_test()
    if args.aggregate:
        cpu = {}
        if args.cpu_us:
            for line in args.cpu_us.read_text().splitlines():
                if line.strip() and not line.startswith("#"):
                    label, us = line.rsplit("\t", 1)
                    cpu[label] = float(us)
        table = aggregate(args.aggregate, cpu)
        sys.stdout.write(table)
        if args.md:
            args.md.write_text(table)
        return 0
    if args.trace is None:
        ap.error("give a trace, --aggregate or --self-test")
    res = analyse(args.trace, args.label or args.trace.stem)
    text = json.dumps(res, indent=1, default=str)
    if args.json:
        args.json.write_text(text)
    if args.tsv:
        write_tsv(res, args.tsv)
    st, dec, rj = res["structure"], res["decision"], res["rejection"]
    print(
        f"{res['label']}: {st['events']} events, t {st['t_start']:.6g} to {st['t_end']:.6g}, "
        f"{st['live_mols_begin']} molecules, {st['live_cx_begin']} complexes at start"
    )
    print(
        f"  kinds {', '.join(f'{k} {v:.1%}' for k, v in st['kinds'].items())}; "
        f"giant {st['giant_share']:.1%}; barrier {st['barrier_share']:.1%}"
    )
    for W, c in sorted(((int(k), v) for k, v in res["complex"]["barriers"].items())):
        nb = res["nbr"]["barriers"].get(W) or res["nbr"]["barriers"].get(str(W)) or {}
        print(
            f"  W={W:>8}: rounds {c['rounds']:>7g}  width {c['width_rounds']:>9.1f}  "
            f"steps-width {c['width_steps']:>8.1f}  event-width {c['width_events']:>8.1f}  "
            f"hot {c['hot']:.3f}  nbr-width {nb.get('width_nbr', float('nan')):>8.1f}  "
            f"double {nb.get('double_touch', float('nan')):.3f}"
        )
    rp = res["replay"]
    print(
        f"  replay: {rp['begin']} complexes + {rp['births']} born - {rp['deaths']} died = "
        f"{rp['replayed']}; engine says {rp['end']} "
        f"({'trace cut short, not checked' if rp['ok'] is None else 'ok' if rp['ok'] else 'MISMATCH'})"
    )
    print(f"  W* = {dec.get('w_star')}, width {dec.get('width')}")
    print(
        f"  Lambda/a0: S0 {rj['ratio_s0']:.4g}, S1 {rj['ratio_s1']:.4g} "
        f"(calibration {rj['calibration']:.3f}; {rj['rules_ratio_method']} rules by ratio)"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
