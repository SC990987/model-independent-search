"""The search-wide p-value (mis/scan.py, search_wide) on invented searches.   python tests/test_search_p.py
 1. No signal: 300 searches of 40 independent histograms each. The fraction with search-wide p < 0.05 must not exceed 5% (the bound is
    allowed to be conservative), and the extension of the global p-value below the reach of the pseudo-experiments (trials factor) is
    compared with a direct count from 100,000 pseudo-experiments.
 2. Signal in one histogram of 40: the search-wide p must be small and name that histogram.
Passing this test shows the arithmetic is right for independent histograms. It cannot show that the per-histogram p-values are right on
the real simulation: that is what the null test on the store is for."""
import sys, json, numpy as np; sys.path.insert(0, ".")
from mis import scan_region as R, scan as X
rng = np.random.default_rng(7); nb = 40; B = 2000 * np.exp(-np.arange(nb) / 6.0); V = B * 0.05; S = np.zeros((1, nb)); out = {}
def one(N, i, ntoy=300): r = R.scan(N, B, V, S, ntoy=ntoy, seed=int(rng.integers(1 << 30))); r.update(i=i, var="M", scanned=True); return r
ps = []
for s in range(300): ps.append(X.search_wide([one(rng.poisson(np.maximum(rng.normal(B, np.sqrt(V)), 0)), i) for i in range(40)])["p_search"])
ps = np.array(ps); f = float((ps < 0.05).mean()); lim = 0.05 + 2 * np.sqrt(0.05 * 0.95 / len(ps)); out["null"] = dict(searches=len(ps), frac_p_below_0p05=f, limit=lim, frac_below_0p32=float((ps < 0.32).mean()))
print(f"1. no signal: search-wide p < 0.05 in {f:.3f} of {len(ps)} searches (limit {lim:.3f}), < 0.32 in {(ps < 0.32).mean():.3f}")
# extension check: the same histogram, global p from 100,000 pseudo-experiments against 1-(1-p_local)^T from 500
ri, rj, rb, rs = R.regions(B, V, S, 1, 0.1, R.MAXMC); T, off = R.tables(rb, rs); q = R.toys(B, V, S, ri, rj, rb, rs, T, off, 100000, 11); tr = [R.trials(R.toys(B, V, S, ri, rj, rb, rs, T, off, 500, 100 + k)) for k in range(20)]
print(f"   trials factor from 500 pseudo-experiments (20 repetitions): {np.mean(tr):.1f} +- {np.std(tr):.1f}; regions: {len(ri)}"); ext = []
for pg in (1e-2, 1e-3, 1e-4):
    lp = np.sort(q)[int((1 - pg) * len(q))]; e = -np.expm1(np.mean(tr) * np.log1p(-np.exp(-lp))); ext.append(dict(direct=pg, extended=float(e))); print(f"   global p {pg:g} (direct count) -> extended formula gives {e:.2g}  (ratio {e / pg:.2f})")
out["extension"] = dict(trials=float(np.mean(tr)), trials_rms=float(np.std(tr)), points=ext)
# 2. signal
hit = []
for s in range(40):
    R_ = []; k = int(rng.integers(40))
    for i in range(40):
        N = rng.poisson(np.maximum(rng.normal(B, np.sqrt(V)), 0))
        if i == k: N[20:23] += rng.poisson(8 * np.sqrt(B[20:23].sum() + V[20:23].sum()) / 3, 3)
        R_.append(one(N, i))
    w = X.search_wide(R_); hit.append((w["p_search"], w["i"] == k))
hp = np.array([h[0] for h in hit]); ok2 = float(np.mean([h[1] for h in hit])); out["signal"] = dict(median_p=float(np.median(hp)), right_histogram=ok2)
print(f"2. 8 sigma signal in one of 40 histograms: median search-wide p {np.median(hp):.2g}, right histogram named in {ok2:.2f} of searches")
good = f <= lim and ok2 > 0.95 and all(0.3 < e["extended"] / e["direct"] < 3 for e in ext); out["pass"] = bool(good); json.dump(out, open(".cache/tests_search_p.json", "w"), indent=1); print("PASS" if good else "FAIL")
