"""Vibration trend classification and onset estimation.

Reads one JSON line {"timestamps": [...], "values": [...]} from
MAKEFUN_INPUT_DIR and writes {"label": ..., "onset_time": ...} to
MAKEFUN_OUTPUT_DIR. Standard library only, deterministic.
"""
import json
import math
import os


def med(a):
    s = sorted(a)
    n = len(s)
    return s[n // 2] if n % 2 else 0.5 * (s[n // 2 - 1] + s[n // 2])


def floor_thr(s, m):
    """Log-space gap separating low inactive (floor) readings from active ones.

    The floor cluster sits far below the active baseline, so the largest
    gap in the sorted log values marks it. An absolute cap keeps a real
    low baseline (or a low step plateau) from being mistaken for floor.
    """
    for hi, gmin in ((m, 0.15), (None, 0.5)):
        bg = 0.0
        ba = bb = None
        for a, b in zip(s, s[1:]):
            if hi is not None and b > hi:
                continue
            if b - a > bg:
                bg, ba, bb = b - a, a, b
        if bg >= gmin and ba is not None and 10 ** ba <= 0.25:
            return 0.5 * (ba + bb)
    return None


def spike_onset(dt, dy, w5, base0):
    """Return the onset time of a spike (elevation + recovery), else None."""
    n = len(dy)
    e = None
    for k in range(n - 2):
        if w5[k] > base0 + 0.12 and w5[k + 1] > base0 + 0.12 and w5[k + 2] > base0 + 0.12:
            e = k
            break
    if e is None or e < 6 or dt[e] - dt[0] < 10:
        return None
    base = med(dy[:e])
    peak = max(dy[e:])
    if peak - base < 0.12:
        return None
    pk = dy.index(peak, e)
    # A restart transient peaks immediately; a real spike climbs to its peak.
    if pk - e < 2 and dt[pk] - dt[e] < 1.0:
        return None
    rt = base + 0.35 * (peak - base)
    r = None
    for k in range(pk + 1, n - 2):
        if dy[k] <= rt and dy[k + 1] <= rt and dy[k + 2] <= rt:
            r = k
            break
    if r is None:
        return None
    hi = base + 0.5 * (peak - base)
    el = [k for k in range(e, r) if dy[k] > hi]
    if len(el) < 5 or dt[el[-1]] - dt[el[0]] < 2.0:
        return None
    if n - e < 7 or dt[-1] - dt[e] < 14:
        return None
    if med(dy[r:]) > base + 0.5 * (peak - base):
        return None
    return round(0.5 * (dt[e - 1] + dt[e]), 4)


def scan(dt, dy):
    """Best flat/flat (step) and flat/linear (rise) changepoint splits, O(n)."""
    n = len(dy)
    py = [0.0]
    pyy = [0.0]
    pt = [0.0]
    ptt = [0.0]
    pty = [0.0]
    for k in range(n):
        py.append(py[-1] + dy[k])
        pyy.append(pyy[-1] + dy[k] * dy[k])
        pt.append(pt[-1] + dt[k])
        ptt.append(ptt[-1] + dt[k] * dt[k])
        pty.append(pty[-1] + dt[k] * dy[k])
    bs = None
    br = None
    for i in range(6, n - 6):
        if dt[i - 1] - dt[0] < 10 or dt[-1] - dt[i] < 14:
            continue
        m1 = i
        m2 = n - i
        s1 = py[i]
        s2 = pyy[i]
        pre = s2 - s1 * s1 / m1
        u1 = py[n] - s1
        u2 = pyy[n] - s2
        post = u2 - u1 * u1 / m2
        s = pre + post
        if bs is None or s < bs[0]:
            bs = (s, i)
        st = pt[n] - pt[i]
        stt = ptt[n] - ptt[i]
        sty = pty[n] - pty[i]
        den = m2 * stt - st * st
        if den > 0:
            b = (m2 * sty - st * u1) / den
            a = (u1 - b * st) / m2
            r = pre + u2 - a * u1 - b * sty
            if br is None or r < br[0]:
                br = (r, i, a, b)
    return bs, br


def refine_onset(dt, dy, w5, i, frac, target, back, fwd):
    """First sustained crossing of the level between pre-change and target.

    Searched only near the changepoint split, so an early restart transient
    or a cycle peak cannot be mistaken for the departure.
    """
    pre = med(dy[:i])
    thr = pre + frac * (target - pre)
    lo = max(0, i - back)
    hi = min(len(dy) - 2, i + fwd)
    for k in range(lo, hi):
        if w5[k] > thr and w5[k + 1] > thr and w5[k + 2] > thr:
            if k == 0:
                return round(dt[0], 4)
            return round(0.5 * (dt[k - 1] + dt[k]), 4)
    return round(0.5 * (dt[i - 1] + dt[i]), 4)


def tail_check(dt, dy, at):
    """Rule C: a departure only at the very end, with too few readings."""
    n = len(dy)
    base = med(dy[:max(6, n // 2)])
    j = None
    for k in range(n - 1, -1, -1):
        if dy[k] <= base + 0.07:
            j = k
            break
    if j is None:
        return "no_change", None
    tail = dy[j + 1:]
    if not 2 <= len(tail) <= 5 or min(tail) <= base + 0.07:
        return "no_change", None
    if abs(med(tail) - med(dy[:10])) < 0.04:
        return "no_change", None
    t_pre = dt[j]
    for x in at:
        if x <= dt[j]:
            t_pre = x
    t_first = dt[j + 1] if j + 1 < n else dt[j]
    for x in at:
        if x > dt[j]:
            t_first = x
            break
    if at[-1] - 0.5 * (t_pre + t_first) < 7:
        return "insufficient_data", None
    return "no_change", None


def classify(t, v):
    y = [math.log10(x) for x in v]
    n = len(y)
    thr = floor_thr(sorted(y), med(y))
    fl = [False] * n
    if thr is not None:
        fl = [yi < thr for yi in y]
        for k in range(1, n - 1):
            if fl[k] and not fl[k - 1] and not fl[k + 1]:
                fl[k] = False
    act = [k for k in range(n) if not fl[k]]
    if len(act) < 15 or t[act[-1]] - t[act[0]] < 14:
        return "insufficient_data", None
    at = [t[k] for k in act]
    ay = [y[k] for k in act]
    dt = []
    dy = []
    for j in range(len(ay)):
        nb = [ay[k] for k in (j - 2, j - 1, j + 1, j + 2) if 0 <= k < len(ay)]
        if abs(ay[j] - med(nb)) <= 0.45:
            dt.append(at[j])
            dy.append(ay[j])
    w5 = [med(dy[max(0, k - 2):k + 3]) for k in range(len(dy))]
    base0 = sorted(w5)[len(w5) // 4]
    sp = spike_onset(dt, dy, w5, base0)
    if sp is not None:
        return "spike_recovery", sp
    bs, br = scan(dt, dy)
    if bs is None:
        return tail_check(dt, dy, at)
    i_s = bs[1]
    mag_s = med(dy[i_s:]) - med(dy[:i_s])
    mag_r = -9.0
    slope = 0.0
    fspan = 0.0
    if br is not None:
        i_r, a, b = br[1], br[2], br[3]
        mag_r = (a + b * dt[-1]) - med(dy[:i_r])
        slope = b
        fspan = (a + b * dt[-1]) - (a + b * dt[i_r])
    n_d = len(dy)
    post = dy[i_s:]
    m = len(post)
    late_mid = -9.0
    if m >= 4:
        late_mid = med(post[3 * m // 4:]) - med(post[m // 4:m // 2])
    is_rise = (br is not None and br[0] < 0.85 * bs[0] and slope > 0
               and fspan >= 0.05 and late_mid >= 0.03)
    if mag_s < 0.07:
        # No step-like change: a tail-only departure is rule C, and a
        # small slow rise is only visible through the rise model.
        tc = tail_check(dt, dy, at)
        if tc[0] == "insufficient_data":
            return tc
        if mag_r >= 0.07 and is_rise:
            onset = refine_onset(dt, dy, w5, br[1], 0.10, med(dy[-5:]), 0, n_d // 2)
            return "sustained_rise", onset
        return "no_change", None
    if abs(med(dy[i_s:]) - med(dy[:10])) < 0.04:
        return "no_change", None
    if is_rise:
        onset = refine_onset(dt, dy, w5, br[1], 0.10, med(dy[-5:]), 0, n_d // 2)
        return "sustained_rise", onset
    onset = refine_onset(dt, dy, w5, i_s, 0.50, med(dy[i_s:]), n_d // 10, n_d // 4)
    return "step_stable", onset


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    names = sorted(f for f in os.listdir(in_dir) if f.endswith(".in"))
    name = names[0]
    with open(os.path.join(in_dir, name), encoding="utf-8") as f:
        case = json.load(f)
    label, onset = classify(case["timestamps"], case["values"])
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w", encoding="utf-8") as f:
        f.write(json.dumps({"label": label, "onset_time": onset}) + "\n")


if __name__ == "__main__":
    main()
