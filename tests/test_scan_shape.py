"""Unit test of the detector and theory shape uncertainties in both variants of the region scan.   python tests/test_scan_shape.py [worlds]

Every world shifts the true spectrum by two shape sources (a tilt and a bump) with Gaussian amplitudes, which is exactly what the uncertainty claims. The scan is
told the size of the two sources. A correct global p-value is then uniform or larger: PASS if at most 0.05 + 2 binomial sigma of the worlds have p < 0.05.
"shapes only in sigma" is the error found on 2026-12-31: sigma contained the shifts, the pseudo-experiments did not. Its numbers are printed, not judged."""
import sys, json, numpy as np; sys.path.insert(0, ".")
from mis import scan_region as R
nw = int(sys.argv[1]) if len(sys.argv) > 1 else 400; rng = np.random.default_rng(11); n = 30; x = np.arange(n)
truth = np.stack([6000 * np.exp(-x / 7.0), 500 * np.exp(-x / 12.0)]); w = np.array([0.1, 0.5]); T = truth.sum(0)
H = np.stack([0.15 * T * (x - n / 2) / (n / 2), 0.25 * T * np.exp(-((x - 12) / 4.0) ** 2)]); out = {"samples variant": [], "baseline": [], "shapes only in sigma": []}; below = {k: 0 for k in out}
for t in range(nw):
    C = rng.poisson(truth / w[:, None]).astype(float); N = rng.poisson(np.maximum(T + rng.normal(size=2) @ H, 0)); B = (C * w[:, None]).sum(0); kw = dict(ntoy=200, seed=t + 1); g = np.arange(2); u = np.zeros(2)
    for name, r in (("samples variant", R.scan_samples(N, C, w, H, g, u, 0.0, shape=H, **kw)), ("baseline", R.scan(N, B, (C * (w ** 2)[:, None]).sum(0), H, **kw)), ("shapes only in sigma", R.scan_samples(N, C, w, H, g, u, 0.0, **kw))):
        out[name].append(r["p_global"]); below[name] += r["p_global"] < 0.8 * r["p_local"]
ok = True; res = {}; lim = 0.05 + 2 * np.sqrt(0.05 * 0.95 / nw)
for name, p in out.items():
    p = np.array(p); f = float((p < 0.05).mean()); res[name] = dict(below_0p05=f, below_0p01=float((p < 0.01).mean()), median=float(np.median(p)), global_below_local=below[name] / nw); judged = name != "shapes only in sigma"; ok &= f <= lim or not judged
    print(f"  {name:22s}: global p<0.05: {f:.3f}, <0.01: {res[name]['below_0p01']:.3f}, median {np.median(p):.2f}; global p clearly below the local p in {below[name] / nw:.3f} of the worlds")
print(f"{'PASS' if ok else 'FAIL'} (limit {lim:.3f}, {nw} worlds)"); json.dump(res, open(".cache/tests_scan_shape.json", "w"), indent=1); sys.exit(0 if ok else 1)
