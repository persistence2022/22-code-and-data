import argparse
import csv
import os
from pathlib import Path

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
            "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
from scipy.signal import fftconvolve, lfilter

ROOT = Path(__file__).resolve().parents[1]
FIRST, LAST, SIZE = 2400, 7800, 8001
WINDOW = slice(FIRST, LAST + 1)
LEVEL, BAND = 230.0, 11.5
METHODS = ("spectral", "finite")
ERRORS = (0, 0.5, 1, 2, 5, 10, 20, 50, 100, 200, 500, 1000)
CHANNELS = ("both", "section", "reaction")
PAD = 1e-8


def require(condition, message):
    if not condition:
        raise ValueError(message)


def records(group):
    with np.load(ROOT / "inputs/paired_records" / (group + ".npz")) as f:
        section = f["section_Nm"][:, WINDOW] * 1e-6
        reaction = f["reaction_Nm"] * 1e-6
        return (f["tag"], section, reaction, f["length_m"],
                f["forecast_MNm"], f["reference_MNm"])


def calibrate():
    _, section, _, lengths, preds, ref = records("C")
    scale = abs(section).max(axis=1)[:, None, None] * (lengths / 15)[None, :, None]
    score = (preds - LEVEL) / scale
    low = ref.min(axis=2, keepdims=True)
    high = ref.max(axis=2, keepdims=True)
    lower = np.maximum(np.where(high >= LEVEL, -score, 0),
                       np.where(low <= LEVEL, score, 0)).max(axis=(0, 1))
    upper = np.minimum(np.where(high >= LEVEL + BAND, score, np.inf),
                       np.where(low <= LEVEL - BAND, -score, np.inf)).min(axis=(0, 1))
    require(np.all(lower < upper), "C has no common width")
    with (ROOT / "results/calculations/bench/calibration.csv").open(
            encoding="utf-8-sig", newline="") as stream:
        rows = {r["name"]: r for r in csv.DictReader(stream)}
    q = np.array([float(rows[m]["joint"]) for m in ("spectrum", "finite")])
    np.testing.assert_allclose(lower, q, rtol=0, atol=2e-14)
    return q


def action(peak, width):
    return int(peak > LEVEL + width) - int(peak < LEVEL - width)


def allowed(d, ref):
    if d == 0:
        return np.all(abs(ref - LEVEL) < BAND)
    return np.all(d * (ref - LEVEL) > 0)


class Transfer:

    def __init__(self, fit, method, a):
        self.method = method
        self.a = a
        if method == "spectral":
            q = fit["Q"][:, ::2]
            g = fit["g"][::2]
            den = 1 + (1 - a) * q[:, 1]
            self.h = np.fft.fftshift(np.fft.irfft(a * q[:, 0] / den))
            self.lags = np.arange(-800, 800)
            self.offset = g[0] - (1 - a) * g[1] * q[0, 0].real / den[0].real
        else:
            self.m = fit["G"][:, 0]
            self.den = (1 - a) * fit["G"][:, 2]
            self.den[0] += 1
            self.bm, self.br = fit["b"][::2]
            self.lags = np.arange(0, LAST + 1, 4)
            unit = np.zeros(len(self.lags))
            unit[0] = a
            self.h = lfilter(self.m, self.den, unit)
        self.gain = np.abs(self.h).sum()
        self.times = np.arange(FIRST, LAST + 1)
        prefix = np.r_[0.0, np.cumsum(abs(self.h))]
        end = np.searchsorted(self.lags, self.times, side="right")
        start = np.searchsorted(self.lags, self.times - SIZE + 1)
        self.row_gain = prefix[end] - prefix[start]
        require(abs(self.gain - max(self.row_gain)) < 1e-11, "Incomplete impulse row")

    def row(self, i):
        indices = FIRST + i - self.lags
        mask = (indices >= 0) & (indices < SIZE)
        out = np.zeros(SIZE)
        out[indices[mask]] = self.h[mask]
        return out

    def predict(self, reaction):
        if self.method == "spectral":
            z = fftconvolve(reaction, self.h, mode="full")
            return z[FIRST + 800:LAST + 801] + self.offset
        response = np.empty_like(reaction)
        for start in range(4):
            v = self.a * reaction[start::4] - (1 - self.a) * self.br
            response[start::4] = lfilter(self.m, self.den, v) + self.bm
        return response[WINDOW]

    def check(self, r):
        u = np.sin(np.arange(SIZE) * 0.01623) + np.cos(np.arange(SIZE) * 1.273)
        delta = self.predict(r + u) - self.predict(r)
        for i in (0, 1, 2, 3, 1019, 4600, 4801, 5400):
            h = self.row(i)
            require(abs(abs(h).sum() - self.row_gain[i]) < 1e-11, "Row gain")
            require(abs(h @ u - delta[i]) < 2e-10, "Impulse response or offset")


def check_rules():
    require(action(228, 2) == action(232, 2) == 0, "Ties must defer")
    require(action(227, 2) == -1 and action(233, 2) == 1, "Direction")
    require(not allowed(0, np.array([218.5, 230])), "Compulsory boundary")
    require(not allowed(1, np.array([230, 231])), "Threshold boundary")


def probe(T, m, r, y, k, dm, dr):
    noisy = m + dm
    wave = noisy + T.predict(r + dr)
    j = int(np.argmax(abs(wave)))
    p = abs(wave[j])
    w = k * abs(noisy).max()
    eps_m, eps_r = abs(dm).max(), abs(dr).max()
    require(abs(p - abs(y).max()) <= eps_m + T.gain * eps_r + PAD, "Peak bound")
    require(abs(w - k * abs(m).max()) <= k * eps_m + PAD, "Width bound")
    return p, w, action(float(p), float(w)), j


def examine(T, m, r, y, k, d, xi, eta):
    t = int(np.argmax(abs(y)))
    signed = np.sign(y[t]) * T.row(t)
    gain_bound = abs(y[t]) + xi + eta * T.gain
    w_min = k * max(0.0, abs(m).max() - xi)
    w_max = k * (abs(m).max() + xi)

    def trial(up, direction, name, i=t):
        dm = np.full_like(m, (-1 if not up or d == 0 else 1) * xi)
        dm[i] = np.sign(y[i]) * (1 if up else -1) * xi
        dr = (1 if up else -1) * eta * np.sign(direction)
        p, w, new, j = probe(T, m, r, y, k, dm, dr)
        if new != d and abs(abs(p - LEVEL) - w) > PAD:
            return dict(reason=name, peak_after_MNm=p, width_after_MNm=w,
                        action_after=new, time_after_s=(FIRST + j) / 20), j
        return None, j

    if d <= 0:
        j = int(np.argmax(abs(y) + eta * T.row_gain))
        result, _ = trial(True, np.sign(y[j]) * T.row(j), "increase", j)
        if result is not None:
            return result
    if d == -1:
        return {}
    result, _ = trial(False, signed, "decrease")
    if result is not None:
        return result
    if eta > 0:
        viable = abs(y) + xi + eta * T.gain >= LEVEL - w_max
        ix = np.flatnonzero(viable)
        if len(ix):
            directions = np.stack([np.sign(y[h]) * T.row(h) for h in ix])
            weights = np.exp((abs(y[ix]) - abs(y[t])) / eta)
            result, _ = trial(False, weights @ directions, "several")
            if result is not None:
                return result

    if d == 0 and gain_bound >= LEVEL + w_min - PAD:
        return {}
    ix = np.argsort(-abs(y), kind="stable")[:3]
    rows = np.stack([np.sign(y[h]) * T.row(h) for h in ix])
    best = -np.inf
    for a in range(33):
        for b in range(33 - a):
            w = np.array([a, b, 32 - a - b]) / 32
            lower = w @ abs(y[ix]) - xi - eta * abs(w @ rows).sum()
            if lower > best:
                best = lower
                selected = w
    target = LEVEL + w_max if d == 1 else LEVEL - w_min
    if best > target + PAD:
        return dict(reason="convex", lower_MNm=best, required_MNm=target,
                    times_s=" ".join(str((FIRST + j) / 20) for j in ix),
                    weights=" ".join(str(z) for z in selected))
    return {}


def example(T, m, r, y, k):
    i = int(np.argmax(abs(y)))
    require((FIRST + i) == 2736 and y[i] > 0, "Z081 peak")
    sign = np.sign(T.row(i))
    data = []
    for e in np.arange(21) * 0.25:
        dm = np.full_like(m, -e / 1000)
        p, w, d, j = probe(T, m, r, y, k, dm, -sign * e / 1000)
        data.append(dict(epsilon_kNm=e, peak_MNm=p, width_MNm=w,
                         low_boundary_MNm=LEVEL - w, clearance_kNm=1000 * (p - LEVEL + w),
                         action=d, time_s=(FIRST + j) / 20, q=k / T.a))
    require(data[0]["action"] == 0 and data[-1]["action"] == -1, "Z081 change")
    return data


def classify(T, m, r, y, k, d, ref, info):
    trials = []
    margin = info["margin_kNm"] / 1000
    for channel in CHANNELS:
        last_change = None
        for e in ERRORS:
            xi = 0.0 if channel == "reaction" else e / 1000
            eta = 0.0 if channel == "section" else e / 1000
            bound = (1 + k) * xi + T.gain * eta
            if margin > bound + PAD:
                require(last_change is None, "Conflicting certificate")
                continue
            result = examine(T, m, r, y, k, d, xi, eta)
            if "action_after" in result:
                status = "changed"
                result["applied_kNm"] = e
                last_change = result
            elif result.get("reason") == "convex":
                status = "mix_certified"
                require(last_change is None, "Conflicting mixture certificate")
            elif last_change is not None:
                status = "changed"
                result = last_change
            else:
                status = "unresolved"
            new_wrong = int(status == "changed" and allowed(d, ref)
                            and not allowed(result["action_after"], ref))
            trials.append(dict(method=T.method, tag=info["tag"], length_m=info["length_m"],
                               channel=channel, epsilon_kNm=e, action=d, bound_kNm=1000 * bound,
                               status=status, newly_wrong=new_wrong, q=info["q"], **result))
    return trials


def summarize(trials, requests, widths):
    rows = []
    for method, q in zip(METHODS, widths):
        group = [r for r in requests if r["method"] == method]
        for channel in CHANNELS:
            for e in ERRORS:
                v = [r for r in trials if r["method"] == method and r["channel"] == channel
                     and r["epsilon_kNm"] == e]
                changed = [r for r in v if r["status"] == "changed"]
                mixtures = [r for r in v if r["status"] == "mix_certified"]
                undecided = [r for r in v if r["status"] == "unresolved"]
                def tags(block):
                    return {r["tag"] for r in block}
                n = len(group)
                untested = tags(undecided) - tags(changed)
                basic = n - len(v)
                require(basic + len(changed) + len(mixtures) + len(undecided) == n, "Partition")
                rows.append(dict(method=method, channel=channel, epsilon_kNm=e, requests=n,
                                 certified=basic, changed=len(changed), unresolved=len(undecided),
                                 certified_paths=len(tags(group)) - len(tags(v)),
                                 changed_paths=len(tags(changed)), unresolved_paths=len(untested),
                                 newly_wrong=sum(r["newly_wrong"] for r in changed),
                                 mix_certified=len(mixtures),
                                 mix_certified_paths=len(tags(v) - tags(undecided) - tags(changed)),
                                 certified_answers=sum(r["action"] != 0 for r in group) -
                                 sum(r["action"] != 0 for r in v),
                                 certified_deferrals=sum(r["action"] == 0 for r in group) -
                                 sum(r["action"] == 0 for r in v), q=q))
    return rows


def compute():
    check_rules()
    widths = calibrate()
    with np.load(ROOT / "inputs/coupled/fit/fitted.npz") as f:
        fit = {k: f[k] for k in ("G", "Q", "b", "g")}
    tags, section, reaction, lengths, forecasts, targets = records("Z")
    require(len(set(tags)) == 128 and list(lengths) == [7.5, 10, 22.5, 30], "Z inputs")
    gains, requests, trials, details = [], [], [], []
    for f, method in enumerate(METHODS):
        q = widths[f]
        failures = set()
        for j, length in enumerate(lengths):
            T = Transfer(fit, method, length / 15)
            T.check(reaction[0])
            k = T.a * q
            gains.append(dict(method=method, length_m=length, gain=T.gain,
                              width_factor=k, total_gain=1 + k + T.gain, q=q))
            for i, tag in enumerate(tags):
                m, r, ref = section[i], reaction[i], targets[i, j]
                y = m + T.predict(r)
                t = int(np.argmax(abs(y)))
                p = abs(y[t])
                require(abs(p - forecasts[i, j, f]) < 2e-9, "Archived forecast")
                w = k * abs(m).max()
                d = action(float(p), float(w))
                margin = 1000 * abs(abs(p - LEVEL) - w)
                require(margin > PAD * 1000, "Numerically ambiguous baseline")
                if not allowed(d, ref):
                    failures.add(tag)
                info = dict(method=method, tag=tag, length_m=length,
                            peak_MNm=p, width_MNm=w, action=d, margin_kNm=margin,
                            radius_both_kNm=margin / (1 + k + T.gain),
                            radius_section_kNm=margin / (1 + k),
                            radius_reaction_kNm=margin / T.gain,
                            time_s=(FIRST + t) / 20, q=q, allowed=int(allowed(d, ref)),
                            reference_min_MNm=min(ref), reference_max_MNm=max(ref))
                requests.append(info)
                trials.extend(classify(T, m, r, y, k, d, ref, info))
                if tag == "zt081" and length == 30 and method == "spectral":
                    details = example(T, m, r, y, k)
        require(len(failures) == (18, 2)[f], "Original Z failure count")
    require(len(requests) == 1024 and len(details) == 21, "Incomplete calculations")
    return {"Gains": gains, "Requests": requests, "Summary": summarize(trials, requests, widths),
            "Trials": trials, "Example": details}


def main():
    parser = argparse.ArgumentParser(description="Bounded input errors in two calibrated moment predictors")
    parser.add_argument("--out", type=Path, default=ROOT / "results/broadband",
                        help="CSV destination directory")
    args = parser.parse_args()
    data = compute()
    args.out.mkdir(exist_ok=True, parents=True)
    for name, rows in data.items():
        with (args.out / (name + ".csv")).open("w", encoding="utf-8", newline="") as f:
            fields = list(dict.fromkeys(k for row in rows for k in row))
            writer = csv.DictWriter(f, fieldnames=fields, lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    print("Broadband stability", {name: len(rows) for name, rows in data.items()})


if __name__ == "__main__":
    main()
