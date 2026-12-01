"""SPC monitor for fab metrology: X-bar/R, EWMA, Western Electric rules, Cp/Cpk."""
import argparse

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

# Control chart constants by subgroup size n (wafers per lot)
D2 = {2: 1.128, 3: 1.693, 4: 2.059, 5: 2.326, 6: 2.534, 7: 2.704, 8: 2.847, 9: 2.970, 10: 3.078}
A2 = {2: 1.880, 3: 1.023, 4: 0.729, 5: 0.577, 6: 0.483, 7: 0.419, 8: 0.373, 9: 0.337, 10: 0.308}
D3 = {2: 0, 3: 0, 4: 0, 5: 0, 6: 0, 7: 0.076, 8: 0.136, 9: 0.184, 10: 0.223}
D4 = {2: 3.267, 3: 2.574, 4: 2.282, 5: 2.114, 6: 2.004, 7: 1.924, 8: 1.864, 9: 1.816, 10: 1.777}


def simulate(lots, n=5, sites=9, target=100.0, wafer_sigma=0.9, site_sigma=1.5,
             shift_at=None, shift=0.0, seed=0):
    """Film thickness (nm), shape (lots, n): mean of `sites` readings per wafer.

    After lot `shift_at` the process mean moves by `shift` * (wafer-level sigma).
    """
    rng = np.random.default_rng(seed)
    wafer = rng.normal(0, wafer_sigma, (lots, n, 1))
    raw = target + wafer + rng.normal(0, site_sigma, (lots, n, sites))
    data = raw.mean(axis=2)
    if shift_at is not None:
        sigma = np.hypot(wafer_sigma, site_sigma / np.sqrt(sites))
        data[shift_at:] += shift * sigma
    return data


def xbar_r_limits(data):
    """Return dict of X-bar and R chart centre lines and limits (from the given lots)."""
    n = data.shape[1]
    xbar, r = data.mean(axis=1), np.ptp(data, axis=1)
    xx, rbar = xbar.mean(), r.mean()
    return dict(n=n, xx=xx, rbar=rbar, sigma_xbar=A2[n] * rbar / 3, sigma_within=rbar / D2[n],
                x_ucl=xx + A2[n] * rbar, x_lcl=xx - A2[n] * rbar,
                r_ucl=D4[n] * rbar, r_lcl=D3[n] * rbar)


def ewma(xbar, center, sigma, lam=0.2, L=3.0):
    """EWMA statistic and its time-varying control limits."""
    z = np.empty(len(xbar))
    prev = center
    for i, x in enumerate(xbar):
        prev = lam * x + (1 - lam) * prev
        z[i] = prev
    i = np.arange(1, len(xbar) + 1)
    w = L * sigma * np.sqrt(lam / (2 - lam) * (1 - (1 - lam) ** (2 * i)))
    return z, center + w, center - w


def we_rules(x, center, sigma):
    """Western Electric rules 1-4. Returns {rule: sorted indices where the rule fires}."""
    s = (np.asarray(x) - center) / sigma
    out = {1: [], 2: [], 3: [], 4: []}
    for i in range(len(s)):
        if abs(s[i]) > 3:
            out[1].append(i)
        for rule, k, cut, win in ((2, 2, 2, 3), (3, 4, 1, 5)):
            w = s[max(0, i - win + 1): i + 1]
            if len(w) == win and (np.sum(w > cut) >= k or np.sum(w < -cut) >= k):
                out[rule].append(i)
        if i >= 7 and (np.all(s[i - 7: i + 1] > 0) or np.all(s[i - 7: i + 1] < 0)):
            out[4].append(i)
    return out


def cp_cpk(mean, sigma, lsl, usl):
    cp = (usl - lsl) / (6 * sigma)
    return cp, min(usl - mean, mean - lsl) / (3 * sigma)


def plot(xbar, r, z, lim, zlim, flags, ewma_flags, path):
    fig, ax = plt.subplots(3, 1, figsize=(9, 8), sharex=True)
    lots = np.arange(1, len(xbar) + 1)
    bad = sorted({i for v in flags.values() for i in v})
    panels = [
        (ax[0], xbar, "Subgroup mean (nm)", "X-bar chart", [(lim["xx"], "k-"), (lim["x_ucl"], "r--"), (lim["x_lcl"], "r--")], bad),
        (ax[1], r, "Range (nm)", "R chart", [(lim["rbar"], "k-"), (lim["r_ucl"], "r--"), (lim["r_lcl"], "r--")],
         [i for i in range(len(r)) if r[i] > lim["r_ucl"] or r[i] < lim["r_lcl"]]),
        (ax[2], z, "EWMA (nm)", "EWMA chart (lambda=0.2, L=3)", [(lim["xx"], "k-")], ewma_flags),
    ]
    for a, y, lab, title, lines, pts in panels:
        a.plot(lots, y, "o-", color="#1f6feb", ms=3, lw=1)
        for v, st in lines:
            a.axhline(v, color=st[0], ls=st[1:] or "-", lw=1)
        a.plot(lots[pts], y[pts], "o", color="red", ms=7, mfc="none", mew=1.5)
        a.set(ylabel=lab, title=title)
    ax[2].plot(lots, zlim[0], "r--", lw=1)
    ax[2].plot(lots, zlim[1], "r--", lw=1)
    ax[2].set_xlabel("Lot")
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--lots", type=int, default=50)
    p.add_argument("--wafers", type=int, default=5, help="wafers per lot (2-10)")
    p.add_argument("--sites", type=int, default=9, help="measurement sites per wafer")
    p.add_argument("--shift-at", type=int, default=None, help="lot index (0-based) where the shift starts")
    p.add_argument("--shift", type=float, default=0.0, help="mean shift in sigma units")
    p.add_argument("--target", type=float, default=100.0, help="target thickness, nm")
    p.add_argument("--lsl", type=float, default=96.0)
    p.add_argument("--usl", type=float, default=104.0)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--out", default="chart.png")
    a = p.parse_args()

    data = simulate(a.lots, a.wafers, a.sites, a.target, shift_at=a.shift_at, shift=a.shift, seed=a.seed)
    base = data[:a.shift_at] if a.shift_at and a.shift_at >= 5 else data  # limits from in-control lots
    lim = xbar_r_limits(base)
    xbar, r = data.mean(axis=1), np.ptp(data, axis=1)
    flags = we_rules(xbar, lim["xx"], lim["sigma_xbar"])
    z, zu, zl = ewma(xbar, lim["xx"], lim["sigma_xbar"])
    ewma_flags = [i for i in range(len(z)) if z[i] > zu[i] or z[i] < zl[i]]
    r_flags = [i for i in range(len(r)) if r[i] > lim["r_ucl"] or r[i] < lim["r_lcl"]]
    cp, cpk = cp_cpk(data.mean(), lim["sigma_within"], a.lsl, a.usl)

    print(f"Lots {a.lots}, {a.wafers} wafers/lot, {a.sites} sites/wafer, spec {a.lsl}-{a.usl} nm")
    print(f"X-bar: CL {lim['xx']:.2f}  LCL {lim['x_lcl']:.2f}  UCL {lim['x_ucl']:.2f} nm")
    print(f"R:     CL {lim['rbar']:.2f}  LCL {lim['r_lcl']:.2f}  UCL {lim['r_ucl']:.2f} nm")
    for k, v in flags.items():
        print(f"WE rule {k}: " + (", ".join(str(i + 1) for i in v) if v else "none"))
    print("R chart out of limits: " + (", ".join(str(i + 1) for i in r_flags) or "none"))
    print("EWMA out of limits: " + (", ".join(str(i + 1) for i in ewma_flags) or "none"))
    print(f"Cp {cp:.2f}  Cpk {cpk:.2f}  (sigma within = {lim['sigma_within']:.2f} nm)")
    plot(xbar, r, z, lim, (zu, zl), flags, ewma_flags, a.out)
    print(f"Saved {a.out}")


if __name__ == "__main__":
    main()
