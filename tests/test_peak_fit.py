"""The fits inside the peak finder against an independent minimiser (scipy) on spectra with no, weak, strong and very strong peaks.
Prints the largest difference in lnL (scipy better than ours = our fit missed the maximum) for the present code and, if given, an older copy of scan_peak.py."""
import sys, json, importlib.util, numpy as np; sys.path.insert(0, ".")
from scipy import optimize, stats
from mis import scan_peak as P
def spectra():
    rng = np.random.default_rng(5); r = 0.01; e = np.exp(np.arange(np.log(2.4), np.log(4.2), 0.01)); c = np.sqrt(e[1:] * e[:-1])
    for tot in (1e3, 1e5):
        for sig in (0, 30, 300, 3e3, 3e4, 1e6):
            for m0 in (3.0, 3.1, 3.2):
                b = c ** -1.5 * np.diff(e); b *= tot / b.sum(); s = sig * np.diff(stats.norm.cdf(e, m0, 1.3 * r * m0)); yield sig, rng.poisson(b + s).astype(float), e, c, r
def best(N, Q, g, k, starts):
    f = lambda q: (lambda mu: (mu - N * np.log(mu)).sum())(np.exp(np.clip(Q[:, :k] @ q[:k], -40, 40)) + (q[k] ** 2 * g if len(q) > k else 0) + 1e-300)
    return -min(min(optimize.minimize(f, s, method=m, options=dict(maxiter=20000, **({"xatol": 1e-9, "fatol": 1e-9} if m == "Nelder-Mead" else {}))).fun for m in ("BFGS", "Nelder-Mead")) for s in starts)
def check(M, new):
    out = []
    for sig, N, e, c, r in spectra():
        m = 3.1; lo, hi, Q = M._window(e, c, m, 8.0, r, 4); D = N[lo:hi]; w = m * r; g = np.diff(stats.norm.cdf(e[lo:hi + 1], m, w)); k = 3
        if new: lb, tb, ok = M.fitb(D, Q, k); ls, ts, s, oks = M.fits(D, Q, g, k, tb, lb)
        else: lb, tb, _, ok = M.fit(D, Q, g, k, False, np.r_[np.log(D.mean()), np.zeros(4)]); ls, ts, s, oks = M.fit(D, Q, g, k, True, np.r_[tb, np.zeros(2)])
        side = np.polynomial.polynomial.polyfit(Q[:, 1][g < .02 * g.max()], np.log(D[g < .02 * g.max()] + .5), k - 1); z = lambda n: np.asarray(n, float)
        rb = best(D, Q, g, k, [z(tb[:k]), z(side)]); rs = best(D, Q, g, k, [np.r_[tb[:k], 1.], np.r_[side, np.sqrt(max(sig, 1))]])
        out.append(dict(signal=sig, missed_b=rb - lb, missed_s=rs - ls, converged=bool(ok and oks), Z=float(np.sqrt(max(2 * (ls - lb), 0)) if s > 0 else 0), Z_scipy=float(np.sqrt(max(2 * (rs - rb), 0)))))
    return out
def show(n, o): print(f"{n}: {len(o)} spectra, not converged {sum(not a['converged'] for a in o)}; largest lnL missed: background-only {max(a['missed_b'] for a in o):.3g}, with signal {max(a['missed_s'] for a in o):.3g}; largest |Z - Z(scipy)| {max(abs(a['Z'] - a['Z_scipy']) for a in o):.3g}")
O = check(P, True); show("present code", O); R = dict(present=O)
if len(sys.argv) > 1:
    sp = importlib.util.spec_from_file_location("old", sys.argv[1]); M = importlib.util.module_from_spec(sp); sp.loader.exec_module(M); R["before"] = check(M, False); show("before", R["before"])
    for a, b in list(zip(R["before"], O))[::3]: print(f"   signal {a['signal']:>9.0f}: Z before {a['Z']:8.2f} (converged {a['converged']}), now {b['Z']:8.2f}, scipy {b['Z_scipy']:8.2f}")
json.dump(R, open(".cache/tests_peak_fit.json", "w"), indent=1)
