"""Peak finder on background-only spectra: distribution of the local significance and flatness of the global p."""
import sys, time, json, numpy as np; sys.path.insert(0, ".")
from scipy import stats
from mis import scan_peak as P
seed = int(sys.argv[1]) if len(sys.argv) > 1 else 0; rng = np.random.default_rng(seed); res = lambda m: 0.015
e = np.exp(np.arange(np.log(50), np.log(500), 0.01)); c = np.sqrt(e[1:] * e[:-1]); B = 3e5 * np.exp(-c / 60) * np.diff(e) / 120
P.scan(rng.poisson(B), e, res, ntoy=2); t = time.time(); F = []; G = []
for i in range(60): r = P.scan(rng.poisson(B), e, res, ntoy=100, seed=i); G.append(r["p_global"]); F.append(r["profile"][1])
F = np.concatenate(F); G = np.array(G); o = {"events": float(B.sum()), "s per scan (100 toys)": (time.time() - t) / 60, "P(Z>0),P(Z>1),P(Z>2),P(Z>3)": [float((F > k).mean()) for k in range(4)], "expected": [0.5, 0.1587, 0.0228, 0.00135], "global p list": G.tolist(), "KS p": float(stats.kstest(G, "uniform").pvalue)}
json.dump(o, open(f".cache/tests_scan_peak_{seed}.json", "w")); o.pop("global p list"); print(json.dumps(o), "frac global p<0.1:", (G < .1).mean())
