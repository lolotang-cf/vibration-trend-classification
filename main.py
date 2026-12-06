#!/usr/bin/env python3
"""Vibration Trend Classification and Onset Estimation.

Reads an irregularly sampled vibration series (JSON line with
"timestamps" and "values") from a .in file in MAKEFUN_INPUT_DIR
(default /input) and writes {"label", "onset_time"} to the matching
.out file in MAKEFUN_OUTPUT_DIR (default /output).

Method (stdlib only, deterministic):
  1. Floor detection: inactive periods log very low "floor" readings.
     Find the largest log-gap in the bottom 60% of sorted values; if
     it exceeds 1.5x and the values below it sit well under the ones
     above it, the below-gap readings are inactive floor.
  2. Rules A/B: fewer than 15 active readings, or an active span
     under 14 days -> insufficient_data.
  3. Robust level series: medians of active readings in ~24 equal
     time bins (immune to isolated glitches). Early/late levels are
     reading medians over the first/last 20% of the active span.
  4. Rule C: an end-only departure with 2-5 elevated readings and a
     short tail (< 7 days from the midpoint to the end) ->
     insufficient_data.
  5. Shape: recovery to baseline with a clear peak -> spike_recovery.
     Otherwise, if the end level is > 12% above the start level, find
     the transition from near-start to near-end level: a wide
     transition (spanning > 35% of the bins) is a sustained_rise, a
     narrow one a step_stable. Otherwise no_change.
  6. Onset: for abrupt changes, the midpoint between the last
     near-baseline reading and the first near-post-change reading
     (searched near the transition); for gradual rises, the boundary
     of the first bin that clears the pre-change envelope and stays
     clear.
"""
import json
import math
import os


def median(a):
    a = sorted(a)
    n = len(a)
    if n == 0:
        return 0.0
    m = n // 2
    if n % 2:
        return float(a[m])
    return 0.5 * (float(a[m - 1]) + float(a[m]))


def percentile(a, q):
    a = sorted(a)
    if not a:
        return 0.0
    if len(a) == 1:
        return float(a[0])
    pos = q * (len(a) - 1)
    lo = int(math.floor(pos))
    hi = min(lo + 1, len(a) - 1)
    frac = pos - lo
    return float(a[lo]) * (1.0 - frac) + float(a[hi]) * frac


def classify(t, v):
    n = len(t)
    if n < 4:
        return ("insufficient_data", None)
    # ---- 1. floor detection ----
    sv = sorted(v)
    m = max(2, int(n * 0.6))
    best_gap, best_i = 0.0, -1
    for i in range(min(m, n - 1)):
        if sv[i] > 0 and sv[i + 1] > 0:
            g = math.log(sv[i + 1] / sv[i])
            if g > best_gap:
                best_gap, best_i = g, i
    floor_cut = None
    if best_gap > math.log(1.5) and best_i >= 1:
        low = sv[: best_i + 1]
        high = sv[best_i + 1:]
        if median(low) < 0.6 * median(high):
            floor_cut = sv[best_i]
    active = [(ti, vi) for ti, vi in zip(t, v)
              if floor_cut is None or vi > floor_cut]
    # ---- 2. rules A / B ----
    if len(active) < 15:
        return ("insufficient_data", None)
    at = [a[0] for a in active]
    av = [a[1] for a in active]
    if at[-1] - at[0] < 14.0:
        return ("insufficient_data", None)
    span = at[-1] - at[0]
    # early / late levels: reading medians over first / last 20%
    t20 = at[0] + 0.20 * span
    t80 = at[-1] - 0.20 * span
    early = [vi for ti, vi in active if ti <= t20]
    late = [vi for ti, vi in active if ti >= t80]
    B0 = median(early) if early else median(av[:5])
    B1 = median(late) if late else median(av[-5:])
    if B0 <= 0:
        return ("no_change", None)
    # ---- 3. binned medians ----
    nb = min(24, max(8, len(active) // 3))
    width = span / nb
    bins = [[] for _ in range(nb)]
    for ti, vi in active:
        j = int((ti - at[0]) / width)
        if j >= nb:
            j = nb - 1
        bins[j].append(vi)
    bt, bl = [], []
    for j in range(nb):
        if bins[j]:
            bt.append(at[0] + (j + 0.5) * width)
            bl.append(median(bins[j]))
    if len(bl) < 4:
        return ("no_change", None)
    devs = []
    for j in range(nb):
        if len(bins[j]) >= 3:
            bm = median(bins[j])
            if bm > 0:
                for x in bins[j]:
                    devs.append(abs(math.log(x / bm)))
    rel_noise = 1.4826 * median(devs) if devs else 0.07
    rel_noise = min(max(rel_noise, 0.03), 0.30)
    thr = B0 * (1.0 + max(0.15, 2.5 * rel_noise))
    # first departure bin (for rule C)
    dep = -1
    for i in range(len(bl)):
        if bl[i] > thr:
            dep = i
            break
    # elevated active readings; count those in runs (not lone glitches)
    # elev_t is already in time order, so a neighbour check is O(m)
    elev_t = [ti for ti, vi in active if vi > thr]
    cnt_elev = 0
    for i, te in enumerate(elev_t):
        if (i > 0 and te - elev_t[i - 1] <= 7.0) or \
           (i + 1 < len(elev_t) and elev_t[i + 1] - te <= 7.0):
            cnt_elev += 1
    # ---- 4. rule C ----
    if dep >= 0 and elev_t:
        t_first = elev_t[0]
        pre = [x for x in at if x < t_first]
        t_pre = pre[-1] if pre else at[0]
        tail_days = at[-1] - 0.5 * (t_pre + t_first)
        end_only = dep >= len(bl) - max(2, len(bl) // 4)
        if end_only and 2 <= cnt_elev <= 5 and tail_days < 7.0:
            return ("insufficient_data", None)
    # ---- 5. shape ----
    Bmax = max(bl)
    imax = bl.index(Bmax)
    # spike: recovered to near baseline, clear peak above the end level
    peak_near = [ti for ti, vi in active
                 if vi > thr and abs(ti - bt[imax]) <= 10.0]
    if (B1 < B0 * 1.30 and Bmax > B1 * 1.35 and Bmax > B0 * 1.30
            and len(peak_near) >= 4):
        onset = abrupt_onset(active, B0, Bmax, at[0])
        return ("spike_recovery", onset)
    if B1 <= B0 * 1.12:
        return ("no_change", None)
    # transition width: time for the binned level to go from 10% to
    # 90% of the way from B0 to B1. Use the LAST crossing of each
    # level (interpolated between bins), so an early transient that
    # briefly touches the target cannot inflate the width.
    def level_time(frac):
        target = B0 + frac * (B1 - B0)
        last_below = -1
        for i in range(len(bl)):
            if bl[i] < target:
                last_below = i
        if last_below < 0:
            return bt[0]
        if last_below >= len(bl) - 1:
            return bt[-1]
        lo, hi = bl[last_below], bl[last_below + 1]
        if hi <= lo:
            return bt[last_below]
        f = (target - lo) / (hi - lo)
        return bt[last_below] + f * (bt[last_below + 1] - bt[last_below])
    t10, t90 = level_time(0.10), level_time(0.90)
    wide = (t90 - t10) > 0.20 * span
    # still rising at the end? last 10% of bins vs 60-85% of span
    late10 = [bl[i] for i in range(len(bl))
              if bt[i] >= at[-1] - 0.10 * span]
    mid = [bl[i] for i in range(len(bl))
           if at[0] + 0.60 * span <= bt[i] <= at[0] + 0.85 * span]
    rising = False
    if late10 and mid:
        rising = median(late10) > 1.08 * median(mid)
    if wide and rising:
        onset = rise_onset(bt, bl, B0, at, span)
        return ("sustained_rise", onset)
    # step: the biggest abrupt 3-bin jump whose post level persists
    # to the end and whose pre level matches the start level
    jump_thr = max(1.10, 1.0 + 2.0 * rel_noise)
    best_jump, best_s = 0.0, -1
    for s in range(2, len(bl) - 2):
        pre = median(bl[max(0, s - 3):s])
        post = median(bl[s:s + 3])
        if pre <= 0:
            continue
        if (abs(math.log(pre / B0)) > math.log(1.15)
                or abs(math.log(median(bl[s:]) / B1))
                > math.log(1.15)):
            continue
        j = post / pre
        if j > best_jump:
            best_jump, best_s = j, s
    if best_jump > jump_thr:
        t_start = bt[max(0, best_s - 1)] - width / 2.0
        onset = abrupt_onset(active, B0, B1, t_start)
        return ("step_stable", onset)
    return ("no_change", None)


def abrupt_onset(active, B0, post_level, t_start):
    """Midpoint between the last near-baseline reading and the first
    near-post-change reading, searched from t_start onward (so an
    early transient cannot be mistaken for the change). The first
    high reading must be sustained (at least 3 of the next 5
    readings, within 14 days, also high), so an isolated glitch
    cannot fake an onset, while a cycle low right after the change
    does not delay it."""
    lo_thr = B0 * 1.15
    hi_thr = B0 + 0.35 * (post_level - B0)
    idx = [i for i, (ti, vi) in enumerate(active) if ti >= t_start]
    first_hi = None
    for k in idx:
        ti, vi = active[k]
        if vi >= hi_thr:
            nxt = [active[j][1] for j in range(k + 1, min(k + 6,
                                                         len(active)))
                   if active[j][0] - ti <= 14.0]
            if sum(1 for x in nxt if x >= hi_thr) >= 3 or not nxt:
                first_hi = ti
                break
    if first_hi is None:
        return active[0][0]
    last_lo = None
    for ti, vi in active:
        if ti < t_start:
            continue
        if ti >= first_hi:
            break
        if vi <= lo_thr:
            last_lo = ti
    if last_lo is not None:
        return 0.5 * (last_lo + first_hi)
    return first_hi


def rise_onset(bt, bl, B0, at, span):
    """Time the level crosses the pre-change envelope (90th
    percentile of |log(bin / B0)| over the first 40% of the span,
    plus a 5% margin, floored at 10% and capped at 45%), linearly
    interpolated in log space between the two bracketing bins. The
    envelope absorbs the pre-change cycle, so the onset is not
    pulled early by a cycle high."""
    pre = [abs(math.log(x / B0)) for i, x in enumerate(bl)
           if bt[i] <= at[0] + 0.40 * span]
    env = percentile(pre, 0.90) if pre else 0.10
    env = min(max(env + 0.05, 0.10), 0.45)
    upper = B0 * math.exp(env)
    for i in range(len(bl)):
        if bl[i] > upper:
            nxt = bl[i:i + 3]
            if len(nxt) >= 2 and sum(1 for x in nxt if x > upper) >= 2:
                if i > 0 and bl[i - 1] < upper < bl[i]:
                    f = (math.log(upper) - math.log(bl[i - 1])) / \
                        (math.log(bl[i]) - math.log(bl[i - 1]))
                    return bt[i - 1] + f * (bt[i] - bt[i - 1])
                return bt[i]
    return bt[len(bt) // 2]


def solve_one(t, v):
    try:
        label, onset = classify(t, v)
    except Exception:
        label, onset = "insufficient_data", None
    if label in ("sustained_rise", "step_stable", "spike_recovery"):
        if onset is None or not math.isfinite(onset):
            onset = t[0]
        onset = min(max(float(onset), float(t[0])), float(t[-1]))
    else:
        onset = None
    return {"label": label, "onset_time": onset}


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    names = sorted(f for f in os.listdir(in_dir) if f.endswith(".in"))
    for name in names:
        stem = name[:-3]
        try:
            with open(os.path.join(in_dir, name), "r",
                      encoding="utf-8") as f:
                d = json.load(f)
            t = [float(x) for x in d["timestamps"]]
            v = [float(x) for x in d["values"]]
            ans = solve_one(t, v)
        except Exception:
            ans = {"label": "insufficient_data", "onset_time": None}
        with open(os.path.join(out_dir, stem + ".out"), "w",
                  encoding="utf-8") as f:
            f.write(json.dumps(ans) + "\n")


if __name__ == "__main__":
    main()
