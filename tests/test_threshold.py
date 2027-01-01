"""Peak finder on a spectrum that starts at a threshold: a Z on its mass shell plus a jet above 30 GeV (toy events, no detector), 7% mass resolution.
No peak is there; then a narrow resonance at 400 GeV is added. Compares the rule "scan only above the maximum if the resolution is worse than LISTRES"
with the rule used until 2026-12-31 (only above 8%).   python tests/test_threshold.py [spectra]"""
import sys, json, numpy as np; sys.path.insert(0, ".")
from multiprocessing import Pool
from mis import scan_peak as P
RES, M0, NEV = 0.07, 400.0, 20000; e = np.exp(np.arange(np.log(60), np.log(3000), 0.05)); c = np.sqrt(e[1:] * e[:-1])
def toy(seed, nsig):
    r = np.random.default_rng(seed); n = NEV; mz = 91.19 + 1.25 * np.tan(np.pi * (r.random(n) - .5)); mz = np.clip(mz, 60, 120); pz = r.exponential(20, n); pt = 30 + r.exponential(35, n); dy = r.normal(0, 1.6, n); dphi = np.pi - np.abs(r.normal(0, .6, n))
    et = np.sqrt(mz ** 2 + pz ** 2); m = np.sqrt(np.maximum(mz ** 2 + 2 * (et * pt * np.cosh(dy) - pz * pt * np.cos(dphi)), 1)); m = m * r.normal(1, RES, n); s = M0 * r.normal(1, RES, r.poisson(nsig)) if nsig else np.zeros(0); return np.histogram(np.concatenate([m, s]), e)[0]
def one(a):
    seed, nsig, old = a; P.LISTRES = 0.08 if old else 0.03; r = P.scan(toy(seed, nsig), e, lambda m: RES, ntoy=100, maxtoy=500, W=min(8.0, 0.5 / RES), seed=seed); p = r["peaks"][0]; return p["mass"], p["Z"], p["kind"], p["p_global"]
if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 24; out = []
    with Pool(4) as pool:
        for nsig in (0, 600):
            for old in (True, False):
                R = pool.map(one, [(i, nsig, old) for i in range(n)]); cl = [x for x in R if x[2] == "narrow" and x[3] < .05]; near = [x for x in cl if abs(x[0] / M0 - 1) < 1.5 * RES]
                out.append(dict(rule="scan everything up to 8% resolution (old)" if old else "above the maximum (new)", signal_events=nsig, spectra=n, narrow_and_significant=len(cl), at_the_signal=len(near), median_mass_of_claims=float(np.median([x[0] for x in cl])) if cl else None, median_Z=float(np.median([x[1] for x in R])))); print(json.dumps(out[-1]), flush=True)
    new = [o for o in out if "new" in o["rule"]]; ok = new[0]["narrow_and_significant"] <= 0.05 * n + 3 * (0.05 * 0.95 * n) ** .5 and new[1]["at_the_signal"] >= 0.5 * n; print("PASS" if ok else "FAIL"); json.dump(out, open(".cache/tests_threshold.json", "w"))
