#!/usr/bin/env python3
"""Vibration trend classification + onset estimation (make.fun program/v1).

Reads one JSON line per .in file in MAKEFUN_INPUT_DIR (default /input) with
keys "timestamps" (strictly increasing elapsed days) and "values" (positive
amplitudes), writes {"label", "onset_time"} per matching .out file in
MAKEFUN_OUTPUT_DIR (default /output). Python 3.13 stdlib only, deterministic.
"""
import json
import math
import os
from pathlib import Path

LOG2 = math.log(2.0)


def median(xs):
    s = sorted(xs)
    n = len(s)
    return s[n // 2] if n % 2 else 0.5 * (s[n // 2 - 1] + s[n // 2])


def pctile(xs, q):
    s = sorted(xs)
    return s[min(len(s) - 1, int(q * (len(s) - 1)))]


def drop_floor(t, v):
    """Drop low inactive-floor readings via the largest log-gap split.

    Floor readings form a low cluster separated from the active level by a
    large multiplicative gap. Guarded so a genuine large step is not split:
    the low side must be tiny in absolute terms or far below the high side.
    """
    n = len(v)
    if n < 8:
        return t, v
    lv = sorted(math.log(x) for x in v)
    best_gap, best_k = 0.0, -1
    for k in range(1, min(n - 1, int(n * 0.7)) + 1):
        g = lv[k] - lv[k - 1]
        if g > best_gap:
            best_gap, best_k = g, k
    if best_k < 0 or best_gap < 0.4:
        return t, v
    low = [x for x in v if math.log(x) < lv[best_k]]
    high = [x for x in v if math.log(x) >= lv[best_k]]
    low_med = median(low)
    high_med = median(high)
    if low_med >= 0.12 and max(low) > 0.1 * high_med:
        return t, v
    keep = [i for i, x in enumerate(v) if math.log(x) >= lv[best_k]]
    return [t[i] for i in keep], [v[i] for i in keep]


def drop_glitches(t, v):
    """Drop isolated single readings far from both time-neighbours.

    A reading is a glitch when both neighbours agree with each other (log
    spread < 0.35) but it differs from both by more than log(2.5). Genuine
    multi-reading effects (spikes, steps, transients) survive: each of their
    readings has an elevated neighbour.
    """
    n = len(v)
    if n < 3:
        return t, v
    lv = [math.log(x) for x in v]
    keep = [True] * n
    for i in range(n):
        if i == 0 or i == n - 1:
            continue
        lo, hi = lv[i - 1], lv[i + 1]
        if abs(hi - lo) < 0.35:
            mid = 0.5 * (lo + hi)
            if abs(lv[i] - mid) > math.log(2.5):
                keep[i] = False
    return [t[i] for i in range(n) if keep[i]], [v[i] for i in range(n) if keep[i]]


def roll_med(xs, w=5):
    """Centred rolling median (window w, shrunk at the edges)."""
    n = len(xs)
    half = w // 2
    out = []
    for i in range(n):
        lo = max(0, i - half)
        hi = min(n, i + half + 1)
        out.append(median(xs[lo:hi]))
    return out


def cross_time(t, s, level):
    """First time the smoothed series crosses `level` (linear interp)."""
    for i in range(1, len(s)):
        if (s[i - 1] - level) * (s[i] - level) <= 0 and s[i] != s[i - 1]:
            f = (level - s[i - 1]) / (s[i] - s[i - 1])
            return t[i - 1] + f * (t[i] - t[i - 1])
    return t[-1]


def classify(t, v):
    if len(t) < 4:
        return {"label": "insufficient_data", "onset_time": None}
    # 1. Floor removal, then glitch removal (counts/spans keep glitches).
    tf, vf = drop_floor(t, v)
    n_act = len(tf)
    span_act = tf[-1] - tf[0] if n_act else 0.0
    if n_act < 15 or span_act < 14.0:
        return {"label": "insufficient_data", "onset_time": None}
    tc, vc = drop_glitches(tf, vf)
    if len(tc) < 15:
        return {"label": "insufficient_data", "onset_time": None}
    lg = [math.log(x) for x in vc]
    s = roll_med(lg, 5)
    n = len(tc)
    k20 = max(5, n // 5)
    l0 = pctile(s[:k20], 0.4)     # baseline level (log); low percentile so
    l1 = median(s[-k20:])         # a brief early transient cannot lift it
    t0, t1 = tc[0], tc[-1]
    span = t1 - t0

    def confirmed(onset):
        """Confirmed-change gate: >=6 pre-onset spanning >=10d, >=7 post
        spanning >=14d (checked on the active series, glitches kept)."""
        pre = [x for x in tf if x < onset]
        post = [x for x in tf if x >= onset]
        if len(pre) < 6 or len(post) < 7:
            return False
        if not pre or not post:
            return False
        return (pre[-1] - pre[0]) >= 10.0 and (post[-1] - post[0]) >= 14.0

    def insufficient_or_none(onset):
        # Unconfirmed departure at the very end -> insufficient_data.
        return "insufficient_data" if onset >= t0 + 0.75 * span else "no_change"

    def persistent_cross(frac):
        """First time s crosses l0 + frac*(l1-l0) and stays above it.

        A brief transient crosses and falls back; a genuine change stays.
        Returns (time, index) or (None, None).
        """
        lvl = l0 + frac * (l1 - l0)
        for i in range(1, n):
            if s[i - 1] < lvl <= s[i]:
                rest = s[i:]
                above = sum(1 for x in rest if x >= lvl - 0.05)
                if above >= 0.7 * len(rest):
                    f = (lvl - s[i - 1]) / (s[i] - s[i - 1])
                    return tc[i - 1] + f * (tc[i] - tc[i - 1]), i
        return None, None

    # 2. Spike: elevation then recovery toward the baseline. The peak must
    # stand clearly above BOTH the baseline and the end level.
    smax = max(s)
    imax = s.index(smax)
    if (smax - l0 >= math.log(1.4) and smax - l1 >= math.log(1.3)
            and l1 - l0 <= math.log(1.5)):
        peak = smax
        onset = cross_time(tc, s, l0 + 0.5 * (peak - l0))
        # Elevation must span >= 2 readings and >= 2 days.
        hi = [i for i, x in enumerate(s) if x >= l0 + 0.5 * (peak - l0)]
        if hi and tc[max(hi)] - tc[min(hi)] >= 2.0 and len(hi) >= 2:
            # Recovery: level after the peak returns near baseline.
            post_peak = s[imax:]
            if post_peak and median(post_peak[-k20:]) - l0 <= math.log(1.5):
                if confirmed(onset):
                    return {"label": "spike_recovery",
                            "onset_time": round(onset, 4)}
                return {"label": insufficient_or_none(onset),
                        "onset_time": None}

    # 3. Step vs sustained rise, from end level vs baseline.
    # Threshold 1.15x: the smallest observed real step is 1.24x while the
    # observed no-change drifts stay below ~1.06x.
    d = l1 - l0
    if d >= math.log(1.15):
        # Step or rise? Look at the segment after the midpoint crossing:
        # a step plateaus (last third ~ first third), a rise keeps
        # climbing (last third clearly above the first third).
        onset50, i50 = persistent_cross(0.5)
        if onset50 is not None:
            post = s[i50:]
            third = max(1, len(post) // 3)
            first3 = median(post[:third])
            last3 = median(post[-third:])
            if last3 - first3 >= math.log(1.2):
                onset, _ = persistent_cross(0.15)
                if onset is None:
                    onset = onset50
                if confirmed(onset):
                    return {"label": "sustained_rise",
                            "onset_time": round(onset, 4)}
                return {"label": insufficient_or_none(onset),
                        "onset_time": None}
            if confirmed(onset50):
                return {"label": "step_stable",
                        "onset_time": round(onset50, 4)}
            return {"label": insufficient_or_none(onset50),
                    "onset_time": None}

    # 5. Rule C: clear upward departure only at the very end, 2-5
    # elevated readings (raw values, not the median-smoothed series,
    # which dilutes a 2-5 reading tail), tail shorter than 7 days.
    j = n - 1
    while j >= 0 and lg[j] - l0 >= math.log(1.3):
        j -= 1
    tail_n = n - 1 - j
    if 2 <= tail_n <= 5 and j >= 0:
        if t1 - 0.5 * (tc[j] + tc[j + 1]) < 7.0:
            return {"label": "insufficient_data", "onset_time": None}

    return {"label": "no_change", "onset_time": None}


def main():
    in_dir = Path(os.environ.get("MAKEFUN_INPUT_DIR", "/input"))
    out_dir = Path(os.environ.get("MAKEFUN_OUTPUT_DIR", "/output"))
    out_dir.mkdir(parents=True, exist_ok=True)
    for p in sorted(in_dir.glob("*.in")):
        data = json.loads(p.read_text(encoding="utf-8"))
        t = [float(x) for x in data["timestamps"]]
        v = [float(x) for x in data["values"]]
        res = classify(t, v)
        (out_dir / (p.stem + ".out")).write_text(
            json.dumps(res), encoding="utf-8")


if __name__ == "__main__":
    main()
