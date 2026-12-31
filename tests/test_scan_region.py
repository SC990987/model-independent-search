"""Region scan: Poisson tail against SciPy, prior against Monte Carlo, closed form against integral, flatness of the global p."""
import sys, time, json, numpy as np; sys.path.insert(0, ".")
from scipy import stats
from mis import scan_region as R
rng = np.random.default_rng(1); out = {}
out["max rel diff Poisson tail vs scipy"] = max(abs(R._pois_sf(n, l) / stats.poisson.sf(n - 1, l) - 1) for n, l in [(5, 1.2), (30, 12.), (3, 5.), (100, 80.), (1, .01)])
out["p(n=22|10+-3) integral, MC"] = [float(np.exp(-R.lnp_exact(22, 10., 3.))), float((rng.poisson(rng.normal(10, 3, 4000000).clip(0)) >= 22).mean())]
T = np.empty(400); d = []
for b0 in (40., 80., 150.):
    for f in (0., .1, .3, .6): R._fill(T, int(b0), b0, f * b0); d += [abs(R.zbig(b0 + q, b0, f * b0) - stats.norm.isf(np.exp(-T[q]))) for q in range(400) if 1 < T[q] < 30]
out["closed form vs integral, 40-150 events: max |dZ|"] = float(max(d))
out["closed form vs (n-b)/sqrt(b+s^2) at 1e6..1e13 events: max |dZ|"] = max(abs(R.zbig(b0 + z * np.sqrt(b0 + (f * b0) ** 2), b0, f * b0) - z) for b0 in (1e6, 1e9, 1e13) for f in (0., 1e-4, .025, .5) for z in (0., .01, 1.) if f < .1 or z < .1)
b = 400 * np.exp(-np.arange(300) / 40.); v = b * 0.3; s = np.stack([0.5 * b * (np.arange(300) < 100), 0.025 * b]); R.scan(rng.poisson(b), b, v, s, ntoy=2); t = time.time(); L = []
for i in range(400):
    l = b * (1 + 0.025 * rng.normal()); l[:100] += rng.normal() * s[0][:100]; l = l.clip(0) * rng.gamma(b / .3) * .3 / b; L.append(R.scan(rng.poisson(l), b, v, s, ntoy=200, seed=i)["p_global"])
L = np.array(L); out["ms per scan (200 toys)"] = (time.time() - t) / 400 * 1e3; out["background-only global p: fraction < 0.05, < 0.32, mean, KS p"] = [float((L < .05).mean()), float((L < .32).mean()), float(L.mean()), float(stats.kstest(L, "uniform").pvalue)]
json.dump(out, open(".cache/tests_scan_region.json", "w"), indent=1); print(json.dumps(out, indent=1))
