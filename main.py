"""Vibration trend classification and onset estimation.

Reads an irregularly sampled vibration series (JSON line with
"timestamps" and "values") and writes {"label", "onset_time"}.

Method (all in log10 amplitude, where ratios are what matter):
  1. Split off low inactive (floor) readings: the largest gap in the
     sorted log values that sits well below the series median.  A
     time-separated low cluster is only treated as floor when it is
     far below the active level (a genuine step is kept whole).
  2. Rules A/B of the brief on the active readings (glitches count).
  3. Remove isolated glitches (a reading far from both neighbours).
  4. Median-filter the level, then decide between a spike (level
     rises and falls back), a step (level jumps to a flat plateau) and
     a sustained rise (level keeps climbing), using a global
     constant/constant change-point scan and a slope-change scan.
  5. Onset per shape: midpoint crossing (step), slope change (rise),
     first clear crossing (spike).  Unconfirmed departures at the very
     end with 2-5 elevated readings are rule C (insufficient data).
Only the Python standard library is used; the run is deterministic.
"""

import json
import math
import os
import sys

LABELS = ("sustained_rise", "step_stable", "spike_recovery",
          "no_change", "insufficient_data")

# --- tunables (dex = decades in log10 amplitude) ---------------------------
GAP_MIN = 0.15        # smallest log gap that can separate floor from active
BELOW_MED = 0.30      # a floor gap must sit this far below the median
STEP_RATIO_MAX = 8.0  # time-separated low cluster above this ratio is floor
GLITCH_DEX = 0.45     # isolated reading this far from both neighbours
STEP_MIN = 0.06       # smallest level jump that counts as a step
RISE_MIN = 0.15       # smallest total rise that counts as a rise
SPIKE_PEAK_MIN = 0.20  # smallest bump that counts as a spike
SPIKE_PEAK_REQ = 0.25  # peak needed once a spike is otherwise confirmed
ELEV_DEX = 0.12       # a reading this far above baseline counts as elevated
FLAT_DEX = 0.08       # first/third vs last/third of a plateau may differ by this
SLOPE_MIN = 0.003     # dex/day still rising at the end of a rise
SMOOTH_W = 9          # median-filter window (readings)


def median(a):
    s = sorted(a)
    n = len(s)
    if n == 0:
        return 0.0
    m = n // 2
    if n % 2:
        return s[m]
    return 0.5 * (s[m - 1] + s[m])


def linfit(xs, ys):
    """Least-squares line; returns (intercept, slope)."""
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = 0.0
    sxy = 0.0
    for x, y in zip(xs, ys):
        dx = x - mx
        sxx += dx * dx
        sxy += dx * (y - my)
    if sxx <= 0.0:
        return my, 0.0
    b = sxy / sxx
    return my - b * mx, b


def theil_sen(xs, ys):
    """Robust slope: median of pairwise slopes (small windows only)."""
    n = len(xs)
    slopes = []
    for i in range(n):
        for j in range(i + 1, n):
            dx = xs[j] - xs[i]
            if dx > 0.0:
                slopes.append((ys[j] - ys[i]) / dx)
    if not slopes:
        return 0.0
    return median(slopes)


def medfilt(y, w):
    """Centred running median with window w (odd)."""
    n = len(y)
    h = w // 2
    out = []
    for i in range(n):
        lo = i - h
        if lo < 0:
            lo = 0
        hi = i + h + 1
        if hi > n:
            hi = n
        out.append(median(y[lo:hi]))
    return out


# --- stage 1: floor split --------------------------------------------------
def _rising(y, t):
    """Does this cluster rise over its own span (a baseline, not a floor)?"""
    if len(y) < 6 or t[-1] - t[0] < 5.0:
        return False
    m = len(y) // 3
    if m < 2:
        return False
    return median(y[-m:]) - median(y[:m]) > 0.06


def floor_split(t, y):
    """Return the log threshold separating floor readings, or None.

    The split is a large gap in the sorted log values.  Gaps are tried
    largest first; a gap is a floor gap unless the high cluster is a
    temporary elevation (a spike: bracketed by the low cluster, modest
    ratio), a rising baseline, or a genuine step (time-separated, modest
    ratio, long spans on both sides).
    """
    ys = sorted(y)
    gaps = []
    for i in range(len(ys) - 1):
        g = ys[i + 1] - ys[i]
        if g >= GAP_MIN:
            gaps.append((g, i))
    gaps.sort(reverse=True)
    total_span = max(t) - min(t) if t else 0.0
    for _g, i in gaps:
        thr = 0.5 * (ys[i] + ys[i + 1])
        low = [j for j in range(len(y)) if y[j] < thr]
        high = [j for j in range(len(y)) if y[j] >= thr]
        if len(low) < 2 or len(high) < 2:
            continue
        tlo = [t[j] for j in low]
        thi = [t[j] for j in high]
        ylo = [y[j] for j in low]
        yhi = [y[j] for j in high]
        ratio = 10.0 ** (median(yhi) - median(ylo))
        # Time ranges, computed once per gap (the min/max calls inside
        # the overlap sums below were O(n^2) on 30k-reading inputs).
        lo_min, lo_max = min(tlo), max(tlo)
        hi_min, hi_max = min(thi), max(thi)
        bracketed = lo_min < hi_min and lo_max > hi_max
        if bracketed:
            # Both a floor (bracketing the active level) and a spike
            # (bracketed by the baseline) look like this.  Tell them
            # apart by span: the active level spans most of the series,
            # a spike is a brief elevation.
            hi_span = hi_max - hi_min
            if hi_span < 0.25 * total_span:
                continue  # a brief elevation: a spike, not a floor
            if ratio > STEP_RATIO_MAX:
                return thr
            continue
        # "Interleaved" only if each cluster is spread substantially
        # through the other's time range: a recurring low level.
        lo_in_hi = sum(1 for x in tlo if hi_min <= x <= hi_max) / len(tlo)
        hi_in_lo = sum(1 for x in thi if lo_min <= x <= lo_max) / len(thi)
        if lo_in_hi > 0.25 and hi_in_lo > 0.25:
            return thr  # a recurring low level
        if hi_max < lo_min:
            # high cluster first, then low: a drop to the floor
            if ratio > STEP_RATIO_MAX:
                return thr
            continue
        # low cluster first, then high: a rising low cluster is a
        # baseline, not a floor (a floor can warm up a lot in relative
        # terms, e.g. dev-3's low cluster rises 5x, so only apply
        # this when the ratio is modest)
        if ratio <= STEP_RATIO_MAX and _rising(ylo, tlo):
            continue
        high_span = hi_max - hi_min
        if (ratio > STEP_RATIO_MAX or high_span < 14.0
                or len(high) < 7):
            return thr  # floor, then active (too short to be a step)
        continue  # a genuine step, not a floor
    return None


# --- stage 2: glitch removal ----------------------------------------------
def deglitch(t, y):
    """Drop isolated readings far from both neighbouring medians."""
    n = len(y)
    keep = []
    for i in range(n):
        before = y[max(0, i - 3):i]
        after = y[i + 1:min(n, i + 4)]
        devs = []
        if before:
            devs.append(y[i] - median(before))
        if after:
            devs.append(y[i] - median(after))
        if (devs and all(abs(d) > GLITCH_DEX for d in devs)
                and all((d > 0) == (devs[0] > 0) for d in devs)):
            continue
        keep.append(i)
    if len(keep) < 6:  # never strip the series bare
        return list(range(n))
    return keep


# --- stage 3: change-point scans (mean SSE via prefix sums) ---------------
def step_scan(t, y):
    """Best constant/constant split; returns (sse, k, pre, post) or None."""
    n = len(y)
    if n < 13:
        return None
    sy = [0.0] * (n + 1)
    sy2 = [0.0] * (n + 1)
    for i, v in enumerate(y):
        sy[i + 1] = sy[i] + v
        sy2[i + 1] = sy2[i] + v * v
    best = None
    for k in range(6, n - 6):
        if t[k] - t[0] < 10.0 or t[-1] - t[k] < 14.0:
            continue
        m1 = n - k
        sse1 = sy2[k] - sy[k] * sy[k] / k
        sse2 = (sy2[n] - sy2[k]) - (sy[n] - sy[k]) ** 2 / m1
        sse = sse1 + sse2
        if best is None or sse < best[0]:
            best = (sse, k, sy[k] / k, (sy[n] - sy[k]) / m1)
    return best


def hinge_scan(t, y):
    """Best continuous piecewise-linear split (one slope change, no
    jump); returns (sse, k, slope_pre, slope_post) or None.

    Model: y = a + b1*(t-tk) before tk, y = a + b2*(t-tk) after tk.
    All sums come from prefix sums, so each split is O(1)."""
    n = len(y)
    if n < 13:
        return None
    st = [0.0] * (n + 1)
    sy = [0.0] * (n + 1)
    stt = [0.0] * (n + 1)
    sty = [0.0] * (n + 1)
    syy = [0.0] * (n + 1)
    for i in range(n):
        st[i + 1] = st[i] + t[i]
        sy[i + 1] = sy[i] + y[i]
        stt[i + 1] = stt[i] + t[i] * t[i]
        sty[i + 1] = sty[i] + t[i] * y[i]
        syy[i + 1] = syy[i] + y[i] * y[i]
    total_y2 = syy[n]
    best = None
    for k in range(6, n - 6):
        if t[k] - t[0] < 10.0 or t[-1] - t[k] < 14.0:
            continue
        tk = t[k]
        # pre segment [0, k): u = t - tk
        m1 = k
        su1 = st[k] - m1 * tk
        suu1 = stt[k] - 2.0 * tk * st[k] + m1 * tk * tk
        suy1 = sty[k] - tk * sy[k]
        # post segment [k, n)
        m2 = n - k
        su2 = (st[n] - st[k]) - m2 * tk
        suu2 = (stt[n] - stt[k]) - 2.0 * tk * (st[n] - st[k]) + m2 * tk * tk
        suy2 = (sty[n] - sty[k]) - tk * (sy[n] - sy[k])
        if suu1 <= 0.0 or suu2 <= 0.0:
            continue
        t0 = sy[n]
        den = n - su1 * su1 / suu1 - su2 * su2 / suu2
        if den <= 0.0:
            continue
        a = (t0 - su1 * suy1 / suu1 - su2 * suy2 / suu2) / den
        b1 = (suy1 - su1 * a) / suu1
        b2 = (suy2 - su2 * a) / suu2
        sse = total_y2 - (a * t0 + b1 * suy1 + b2 * suy2)
        if best is None or sse < best[0]:
            best = (sse, k, b1, b2)
    return best


def two_line_scan(t, y):
    """Best line/line split; returns (sse, k, slope_pre, slope_post)."""
    n = len(y)
    if n < 13:
        return None
    st = [0.0] * (n + 1)
    sy = [0.0] * (n + 1)
    stt = [0.0] * (n + 1)
    sty = [0.0] * (n + 1)
    syy = [0.0] * (n + 1)
    for i in range(n):
        st[i + 1] = st[i] + t[i]
        sy[i + 1] = sy[i] + y[i]
        stt[i + 1] = stt[i] + t[i] * t[i]
        sty[i + 1] = sty[i] + t[i] * y[i]
        syy[i + 1] = syy[i] + y[i] * y[i]

    def seg_sse(a, b):
        """SSE of the least-squares line over indices [a, b)."""
        m = b - a
        if m < 2:
            return 0.0
        sx = st[b] - st[a]
        syyv = syy[b] - syy[a]
        sxy = sty[b] - sty[a]
        sxx = stt[b] - stt[a]
        syy_sum = sy[b] - sy[a]
        den = m * sxx - sx * sx
        if den <= 0.0:
            return syyv - syy_sum * syy_sum / m
        num = m * sxy - sx * syy_sum
        return syyv - syy_sum * syy_sum / m - num * num / (m * den)

    def seg_slope(a, b):
        m = b - a
        if m < 2:
            return 0.0
        sx = st[b] - st[a]
        sxy = sty[b] - sty[a]
        sxx = stt[b] - stt[a]
        syy_sum = sy[b] - sy[a]
        den = m * sxx - sx * sx
        if den <= 0.0:
            return 0.0
        return (m * sxy - sx * syy_sum) / den

    best = None
    for k in range(6, n - 6):
        if t[k] - t[0] < 10.0 or t[-1] - t[k] < 14.0:
            continue
        sse = seg_sse(0, k) + seg_sse(k, n)
        if best is None or sse < best[0]:
            best = (sse, k, seg_slope(0, k), seg_slope(k, n))
    return best


# --- onset estimators -------------------------------------------------------
def first_crossing(t, s, level, start=0):
    """First time the smoothed series rises above level (from start)."""
    for i in range(start, len(t)):
        if s[i] > level:
            if i == 0:
                return t[0]
            return t[i]
    return None


def preline_crossing_onset(t, y, s):
    """Onset of a gradual rise: where the smoothed level leaves the
    pre-trend (a line fit to the first 30% of readings) by 0.08 dex
    and stays there for 5 readings."""
    n = len(t)
    m = max(8, int(0.30 * n))
    if m >= n - 6:
        return None
    a, b = linfit(t[:m], y[:m])
    for i in range(n - 4):
        if all(s[j] > a + b * t[j] + 0.08 for j in range(i, i + 5)):
            return t[i]
    return None


def slope_change_onset(t, y, drift):
    """First index whose forward 8-reading slope clearly beats the drift."""
    n = len(y)
    if n < 10:
        return None
    thresh = max(0.006, 3.0 * drift)
    w = 8
    slopes = []
    for i in range(0, n - w + 1):
        slopes.append(theil_sen(t[i:i + w], y[i:i + w]))
    for i in range(len(slopes) - 2):
        if (slopes[i] > thresh and slopes[i + 1] > thresh
                and slopes[i + 2] > thresh):
            return t[i]
    return None


def confirmed(t, onset):
    """Brief's confirmation: enough readings on both sides of onset."""
    pre = [x for x in t if x < onset]
    post = [x for x in t if x >= onset]
    if len(pre) < 6 or len(post) < 7:
        return False
    if pre[-1] - pre[0] < 10.0 or post[-1] - post[0] < 14.0:
        return False
    return True


def rule_c(t_act, t_deg, y_deg, base):
    """Rule C: a clear departure only at the very end, 2-5 readings.

    t_act: full active timestamps (glitches kept); t_deg/y_deg the
    deglitched active series; base the baseline level (log).
    """
    n = len(t_deg)
    if n < 2:
        return False
    # last index still at baseline
    j = n - 1
    while j >= 0 and y_deg[j] > base + ELEV_DEX:
        j -= 1
    tail = n - 1 - j
    if tail < 2 or tail > 5:
        return False
    # a decaying tail is a restart transient, not a change
    if tail >= 3 and y_deg[n - 1] < y_deg[j + 1] - 0.10:
        return False
    # a tail back at an earlier level is a return, not a change
    early = median(y_deg[:max(6, n // 3)])
    if abs(median(y_deg[j + 1:]) - early) < 0.10:
        return False
    t_last_pre = t_deg[j]
    t_first_tail = t_deg[j + 1]
    mid = 0.5 * (t_last_pre + t_first_tail)
    return (t_act[-1] - mid) < 7.0


# --- main classifier --------------------------------------------------------
def classify(t_in, v_in):
    n = len(t_in)
    if n < 4:
        return "insufficient_data", None
    y = []
    for v in v_in:
        if v > 0.0 and math.isfinite(v):
            y.append(math.log10(v))
        else:
            y.append(-6.0)
    t = list(t_in)

    # floor split
    thr = floor_split(t, y)
    act = [i for i in range(n) if thr is None or y[i] >= thr]
    t_act = [t[i] for i in act]
    y_act = [y[i] for i in act]

    # rules A / B on the active readings (glitches count)
    if len(act) < 15:
        return "insufficient_data", None
    if t_act[-1] - t_act[0] < 14.0:
        return "insufficient_data", None

    keep = deglitch(t_act, y_act)
    td = [t_act[i] for i in keep]
    yd = [y_act[i] for i in keep]
    nd = len(td)
    if nd < 15 or td[-1] - td[0] < 14.0:
        # deglitching stripped too much: fall back to the active set
        td, yd, nd = t_act, y_act, len(t_act)

    s = medfilt(yd, SMOOTH_W)
    k_early = min(8, nd)
    base = median(s[:k_early])
    late = median(s[-k_early:])
    # --- spike: a contiguous elevated stretch around the smoothed peak,
    # rises then falls back most of the way -------------------------------
    # peak: highest 3-reading window median of the smoothed series.  A
    # spike can be narrow in readings (a gap can hide most of it), so a
    # 6-reading window would dilute it.
    peak = base
    peak_i = 0
    for i in range(0, nd - 2):
        w = median(s[i:i + 3])
        if w > peak:
            peak = w
            peak_i = i
    peak_lv = peak
    departure = False
    if peak_lv - base >= SPIKE_PEAK_REQ:
        # expand a contiguous stretch around the peak while the smoothed
        # series stays clearly above baseline; a recovery tail below
        # base + ELEV_DEX is not part of the spike
        lo = peak_i
        while lo > 0 and s[lo - 1] > base + ELEV_DEX:
            lo -= 1
        hi = peak_i + 2
        while hi < nd - 1 and s[hi + 1] > base + ELEV_DEX:
            hi += 1
        stretch = list(range(lo, hi + 1))
        if len(stretch) >= 6 and td[hi] - td[lo] >= 2.0:
            span = td[hi] - td[lo]
            rec = peak_lv - late
            if rec >= 0.4 * (peak_lv - base):
                # not a decaying restart transient: the second half of
                # the stretch must stay well above baseline (a genuine
                # spike has a plateau; a transient decays from the start)
                half = len(stretch) // 2
                second = median([yd[i] - base for i in stretch[half:]])
                if second >= 0.5 * (peak_lv - base):
                    onset = first_crossing(
                        td, s, base + 0.3 * (peak_lv - base),
                        start=max(0, stretch[0] - 2))
                    if onset is None:
                        onset = td[stretch[0]]
                    if confirmed(td, onset):
                        return "spike_recovery", onset
                    departure = True

    # --- step: global constant/constant split, flat plateau after ---------
    st = step_scan(td, yd)
    if st is not None:
        _sse, k, pre, post = st
        d = post - pre
        if d >= STEP_MIN:
            # significance: the step must stand out against the
            # within-segment scatter, not just be a slow drift that
            # the global scan happens to split
            resid = [abs(yd[i] - (pre if i < k else post))
                     for i in range(nd)]
            sigma = 1.4826 * median(resid)
            if d < 2.0 * sigma:
                st = None
        if st is not None and d >= STEP_MIN:
            m = max(1, (nd - k) // 3)
            first3 = median(yd[k:k + m])
            mid3 = median(yd[k + m:k + 2 * m])
            last3 = median(yd[nd - m:])
            # abruptness: the local jump at the break must be real, not
            # a slow drift that the global scan happens to split
            local = median(yd[k:k + 7]) - median(yd[max(0, k - 5):k])
            # a step is flat on both sides of the break: a rise that
            # happens to span a gap looks like a step to the global
            # scan, but its pre-segment drifts upward.  Judge the drift
            # by levels (first vs last third of the pre-segment), not
            # by a short-window slope, which is noise-dominated.
            pm = max(1, k // 3)
            pre_drift = abs(median(yd[k - pm:k]) - median(yd[:pm]))
            # a plateau: middle and last thirds agree; the first third
            # may hold a short ramp, so it only needs to be close-ish
            if (local >= max(0.04, 0.4 * d)
                    and pre_drift < 0.12
                    and abs(last3 - mid3) < FLAT_DEX
                    and abs(last3 - first3) < 0.30):
                onset = first_crossing(td, s, 0.5 * (pre + post),
                                       start=max(0, k - 12))
                if onset is None:
                    onset = td[k]
                if confirmed(td, onset):
                    return "step_stable", onset
                departure = True

    # --- rise: line/line split with a sustained positive slope ------------
    tl = two_line_scan(td, yd)
    if tl is not None:
        _sse, k, b1, b2 = tl
        if b2 > SLOPE_MIN:
            # total rise from the break to the end of the fitted line
            _a, b = linfit(td[k:], yd[k:])
            rise = b * (td[-1] - td[k])
            # shape: the level must keep climbing through the
            # post-segment, not just jump at the very end (a tail
            # departure masquerading as a rise).  The climb is judged
            # relative to the total rise, so a short late rise still
            # counts.
            post = yd[k:]
            h = len(post) // 2
            climb = median(post[h:]) - median(post[:h]) if h >= 3 else rise
            if rise >= RISE_MIN and climb >= 0.4 * rise:
                # onset: the average of the two break estimators.  The
                # discontinuous two-line break runs late and the
                # continuous hinge break runs early for a gradual rise,
                # so their mean centres the estimate.
                est = [td[k]]
                hg = hinge_scan(td, yd)
                if hg is not None:
                    est.append(td[hg[1]])
                onset = sum(est) / len(est)
                if confirmed(td, onset):
                    return "sustained_rise", onset
                departure = True

    # A change was found but not confirmable (too close to the start or
    # end to meet the brief's confirmation counts/spans): it is not
    # no_change, and rule C decides whether it is a tail departure.
    if departure:
        return "insufficient_data", None

    # --- rule C: a clear departure only at the very end --------------------
    if rule_c(t_act, td, yd, base):
        return "insufficient_data", None

    return "no_change", None


def run_case(data):
    t = data["timestamps"]
    v = data["values"]
    label, onset = classify(t, v)
    if label in ("sustained_rise", "step_stable", "spike_recovery"):
        if onset is None:
            onset = t[0]
        onset = min(max(float(onset), float(t[0])), float(t[-1]))
        return {"label": label, "onset_time": onset}
    return {"label": label, "onset_time": None}


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    try:
        names = sorted(f for f in os.listdir(in_dir) if f.endswith(".in"))
    except OSError:
        names = []
    if not names:
        return 0
    os.makedirs(out_dir, exist_ok=True)
    for name in names:
        stem = name[:-3]
        try:
            with open(os.path.join(in_dir, name), "r", encoding="utf-8") as fh:
                data = json.load(fh)
            out = run_case(data)
        except Exception:
            out = {"label": "insufficient_data", "onset_time": None}
        with open(os.path.join(out_dir, stem + ".out"), "w",
                  encoding="utf-8") as fh:
            fh.write(json.dumps(out) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
