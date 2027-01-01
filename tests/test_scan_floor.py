"""Unit test of the region scan with samples (mis/scan_region.scan_samples) as a real search uses it: the data come from the true rates, the
background from a finite simulation of them.   python tests/test_scan_floor.py [worlds]

Three samples: a light one (0.1 real events per simulated event), a medium one (3) and a heavy one (200) that lives in the tail and is
simulated with about 1.5 events in total, so in many worlds the simulation has no event of it in the tail or at all.
Each world: draw the simulated counts, draw the data, scan. With a correct uncertainty the global p-value is uniform or larger.
PASS if the fraction of worlds with global p < 0.05 is at most 0.05 + 2 binomial sigma with the complete floor. The same worlds are also
scanned without the floor for samples absent from the histogram, and with the baseline scan; those numbers are printed, not judged."""
import sys, json, numpy as np; sys.path.insert(0, ".")
from mis import scan_region as R
nw = int(sys.argv[1]) if len(sys.argv) > 1 else 400; rng = np.random.default_rng(7); n = 40; x = np.arange(n)
truth = np.stack([4000 * np.exp(-x / 6.0), 300 * np.exp(-x / 10.0), 300 * np.exp(-((x - 30) / 5.0) ** 2) / np.exp(-((x - 30) / 5.0) ** 2).sum()]); w = np.array([0.1, 3.0, 200.0])
out = {"floor": [], "no floor for absent samples": [], "baseline": []}; nscan = {k: 0 for k in out}; absent = 0
for t in range(nw):
    C = rng.poisson(truth / w[:, None]).astype(float); N = rng.poisson(truth.sum(0)); m = C.sum(1) > 0; absent += int(not m[2]); kw = dict(ntoy=200, seed=t + 1)
    f2 = float(((R.ZERO * w[~m]) ** 2).sum()); g = np.arange(3)[m]; u = np.zeros(3)
    for name, r in (("floor", R.scan_samples(N, C[m], w[m], [], g, u, 0.0, floor2=f2, **kw)), ("no floor for absent samples", R.scan_samples(N, C[m], w[m], [], g, u, 0.0, **kw)),
                    ("baseline", R.scan(N, (C * w[:, None]).sum(0), (C * (w ** 2)[:, None]).sum(0), [], **kw))):
        if r is not None: out[name].append(r["p_global"]); nscan[name] += 1
print(f"{nw} worlds; the heavy sample has no simulated event at all in {absent} of them")
res = {}
for name, p in out.items():
    p = np.array(p); f = float((p < 0.05).mean()) if len(p) else 0.0; res[name] = dict(scanned=len(p), below_0p05=f, below_0p01=float((p < 0.01).mean()) if len(p) else 0.0)
    print(f"  {name:28s}: scanned {len(p):4d}; global p<0.05: {f:.3f}, <0.01: {res[name]['below_0p01']:.3f}")
lim = 0.05 + 2 * np.sqrt(0.05 * 0.95 / max(res["floor"]["scanned"], 1)); ok = res["floor"]["scanned"] > 0.5 * nw and res["floor"]["below_0p05"] <= lim
print(f"complete floor: {'PASS' if ok else 'FAIL'} (limit {lim:.3f}; at least half of the worlds must be scannable)"); json.dump(res, open(".cache/tests_scan_floor.json", "w"), indent=1)
sys.exit(0 if ok else 1)
