"""Vibration trend classification and onset estimation.

Reads one JSON line per case from MAKEFUN_INPUT_DIR (<id>.in) with keys
timestamps and values, writes one JSON line per case to MAKEFUN_OUTPUT_DIR
(<id>.out) with keys label and onset_time. Standard library only.

Method, in log space:
- Floor (inactive) readings are split off at the largest value gap
  that looks like a floor: the low cluster must be a minority of the
  readings and either interleave in time with the rest (a genuine
  step never interleaves) or sit far below the active level. This
  keeps a big abrupt step or a two-stage rise from being mistaken
  for a floor.
- Rules A/B (too few active readings, or too short an active span)
  mean insufficient_data, whatever the shape.
- A change is a sustained level shift found by comparing segment
  medians, or a spike (a high peak that mostly recovers).
- Onset is the midpoint between the last in-band reading and the
  first persistently departed reading; for a gradual rise it is
  refined by a least-squares two-line kink search.
"""

import json
import math
import os
import statistics


def med(xs):
    return statistics.median(xs)


def mad_of(xs, centre):
    return statistics.median([abs(x - centre) for x in xs])


def floor_split(values, times):
    """Indices of low inactive (floor) readings.

    Repeatedly takes the largest adjacent ratio gap in the sorted
    values (at least 2 readings below, 4 above, ratio at least 1.4)
    and accepts it as a floor split when the low cluster sits far
    below the active level (under 35 percent of it) and either
    interleaves in time with the rest (a genuine step never
    interleaves) or is tiny in absolute terms. Rejected gaps (a step)
    are skipped and the next gap is tried.
    """
    remaining = set(range(len(values)))
    floor = set()
    while True:
        order = sorted(remaining, key=lambda i: values[i])
        sv = [values[i] for i in order]
        m = len(sv)
        gaps = []
        for j in range(m - 1):
            if sv[j] <= 0:
                continue
            ratio = sv[j + 1] / sv[j]
            if j + 1 >= 2 and m - (j + 1) >= 4 and ratio >= 1.4:
                gaps.append((ratio, j))
        gaps.sort(reverse=True)
        accepted = False
        for _ratio, j in gaps:
            thr = sv[j]
            low = set(i for i in remaining if values[i] <= thr)
            high = remaining - low
            low_med = med([values[i] for i in low])
            high_med = med([values[i] for i in high])
            tl = [times[i] for i in low]
            th = [times[i] for i in high]
            interleaved = min(th) < max(tl) and min(tl) < max(th)
            if low_med < 0.35 * high_med and (interleaved
                                              or low_med < 0.15):
                floor |= low
                remaining = high
                accepted = True
                break
        if not accepted:
            break
    return floor


def trailing_median(y, width=5):
    out = []
    for i in range(len(y)):
        lo = i - width + 1
        if lo < 0:
            lo = 0
        out.append(statistics.median(y[lo:i + 1]))
    return out


def centred_median(y, width=5):
    half = width // 2
    out = []
    for i in range(len(y)):
        lo = i - half
        hi = i + half + 1
        if lo < 0:
            lo = 0
        if hi > len(y):
            hi = len(y)
        out.append(statistics.median(y[lo:hi]))
    return out


def best_split(at, y):
    """Split maximising the post-minus-pre median difference.

    Returns (index, diff, pre_med, post_med) or None. Only splits
    with at least 6 pre readings spanning 10 days and at least 7
    post readings spanning 14 days are considered, matching the
    brief's confirmation minima.
    """
    n = len(y)
    if n < 13:
        return None
    step = max(1, n // 48)
    best = None
    s = 6
    while s <= n - 7:
        pre_span = at[s - 1] - at[0]
        post_span = at[-1] - at[s]
        if pre_span >= 10.0 and post_span >= 14.0:
            pre_med = med(y[:s])
            post_med = med(y[s:])
            diff = post_med - pre_med
            if best is None or diff > best[1]:
                best = (s, diff, pre_med, post_med)
        s += step
    return best


def walk_back_onset(at, y, start, thr):
    """Onset as the midpoint around the departure.

    Finds the first reading at or after start that is above the
    baseline band with the next two readings also above it, then
    walks back to the last reading that is in the band together
    with its predecessor, and returns the midpoint between that
    reading and the next one.
    """
    n = len(y)
    first = None
    i = start
    while i < n:
        if y[i] > thr:
            nxt = y[i + 1:i + 3]
            if all(v > thr for v in nxt):
                first = i
                break
        i += 1
    if first is None:
        return at[start]
    j = first - 1
    while j > 0 and not (y[j] <= thr and y[j - 1] <= thr):
        j -= 1
    if j < 0 or y[j] > thr:
        return at[first]
    if j == 0:
        return (at[0] + at[1]) / 2.0 if n > 1 else at[0]
    return (at[j] + at[j + 1]) / 2.0


def kink_onset(at, z, lo_time, hi_time):
    """Least-squares two-line kink time inside [lo_time, hi_time].

    Fits one line before and one after each candidate kink on the
    smoothed series (prefix sums make each fit O(1)) and returns
    the midpoint around the kink with the smallest total squared
    error, or None when no candidate lies in the window.
    """
    n = len(at)
    st = [0.0]
    sz = [0.0]
    stt = [0.0]
    stz = [0.0]
    szz = [0.0]
    for i in range(n):
        st.append(st[-1] + at[i])
        sz.append(sz[-1] + z[i])
        stt.append(stt[-1] + at[i] * at[i])
        stz.append(stz[-1] + at[i] * z[i])
        szz.append(szz[-1] + z[i] * z[i])

    def sse(a, b):
        m = b - a
        if m < 2:
            return float("inf")
        tsum = st[b] - st[a]
        zsum = sz[b] - sz[a]
        ttsum = stt[b] - stt[a]
        tzsum = stz[b] - stz[a]
        zzsum = szz[b] - szz[a]
        den = m * ttsum - tsum * tsum
        if den <= 0:
            return float("inf")
        slope = (m * tzsum - tsum * zsum) / den
        inter = (zsum - slope * tsum) / m
        val = zzsum - inter * zsum - slope * tzsum
        return val if val > 0.0 else 0.0

    best = None
    for k in range(6, n - 5):
        if not (lo_time <= at[k] <= hi_time):
            continue
        total = sse(0, k) + sse(k, n)
        if best is None or total < best[1]:
            best = (k, total)
    if best is None:
        return None
    k = best[0]
    return (at[k - 1] + at[k]) / 2.0


def confirmed(at, onset):
    """Brief's confirmation minima around an onset."""
    pre = [a for a in at if a < onset]
    post = [a for a in at if a >= onset]
    if len(pre) < 6 or len(post) < 7:
        return False
    return pre[-1] - pre[0] >= 10.0 and post[-1] - post[0] >= 14.0


def shape_of(at, y, onset, base):
    """sustained_rise or step_stable from the post-onset segment."""
    post_y = [y[i] for i in range(len(y)) if at[i] >= onset]
    post_t = [a for a in at if a >= onset]
    m = len(post_y)
    q = max(1, m // 4)
    first_q = med(post_y[:q])
    last_q = med(post_y[-q:])
    t_first = med(post_t[:q])
    t_last = med(post_t[-q:])
    slope = (last_q - first_q) / (t_last - t_first) if t_last > t_first else 0.0
    if slope > 0.005 and (last_q - first_q) > 0.2:
        return "sustained_rise"
    return "step_stable"


def solve(t, v):
    n = len(t)
    floor = floor_split(v, t)
    act = [i for i in range(n) if i not in floor]
    n_act = len(act)
    if n_act == 0:
        return "insufficient_data", None
    at = [t[i] for i in act]
    y = [math.log(v[i]) for i in act]
    span_act = at[-1] - at[0]
    # Rules A and B take precedence regardless of shape.
    if n_act < 15 or span_act < 14.0:
        return "insufficient_data", None
    k0 = max(6, n_act // 6)
    base = med(y[:k0])
    noise = max(0.05, mad_of(y[:k0], base))
    roll = trailing_median(y)
    # End level and peak level for the spike test.
    kend = max(5, n_act // 5)
    end_level = med(y[-kend:])
    peak = max(roll)
    peak_idx = roll.index(peak)
    # Spike: a sustained elevation that then recovers most of the way.
    if peak - base >= 0.4 and (peak - end_level) >= 0.5 * (peak - base):
        diff = peak - base
        thr = base + min(max(0.18, 2.5 * noise), diff / 2.0)
        onset = walk_back_onset(at, y, peak_idx, thr)
        if confirmed(at, onset):
            return "spike_recovery", onset
        return "insufficient_data", None
    # Level change: segment medians before/after a split.
    split = best_split(at, y)
    if split is None:
        return "no_change", None
    s, diff, pre_med, post_med = split
    if diff <= 0.15:
        return "no_change", None
    sig_pre = max(0.02, 1.4826 * mad_of(y[:s], pre_med))
    sig_post = max(0.02, 1.4826 * mad_of(y[s:], post_med))
    se = math.sqrt((1.2533 * sig_pre) ** 2 / s
                   + (1.2533 * sig_post) ** 2 / (n_act - s))
    if diff <= 4.0 * se:
        return "no_change", None
    thr = base + min(max(0.18, 2.5 * noise), diff / 2.0)
    onset = walk_back_onset(at, y, s, thr)
    if not confirmed(at, onset):
        return "insufficient_data", None
    shape = shape_of(at, y, onset, base)
    if shape == "sustained_rise":
        # A slow rise crosses any fixed threshold late; the kink
        # between the flat pre-line and the rising post-line is the
        # departure. Search just before the crossing onset and take
        # the earlier of the two: the departure cannot start after
        # the threshold is already crossed.
        z = centred_median(y)
        kink = kink_onset(at, z, onset - 35.0, onset + 5.0)
        if kink is not None:
            cand = min(kink, onset)
            if confirmed(at, cand):
                if shape_of(at, y, cand, base) == "sustained_rise":
                    onset = cand
    return shape, onset


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if not name.endswith(".in"):
            continue
        with open(os.path.join(in_dir, name), "r", encoding="utf-8") as fh:
            case = json.load(fh)
        label, onset = solve(case["timestamps"], case["values"])
        out = {"label": label, "onset_time": onset}
        stem = name[:-3]
        with open(os.path.join(out_dir, stem + ".out"), "w",
                  encoding="utf-8") as fh:
            fh.write(json.dumps(out) + "\n")


if __name__ == "__main__":
    main()
