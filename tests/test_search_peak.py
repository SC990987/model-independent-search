"""The global p-value of the peak finder beyond the reach of its pseudo-experiments (mis/scan_peak.py: tail; used by mis/scan.py: search_wide).   python tests/test_search_peak.py
Background only, two invented spectra that were NOT used to choose the formula (that was the one of tests/test_scan_peak.py, docs/audit2.md, finding 3). For each, 100,000
pseudo-experiments give the true chance of a largest Z by counting; the formula gets 2,000 of them, as in the scan of the store. Limits fixed before the first run:
 1. at p = 1e-2, 1e-3 and 1e-4 the median of the formula over the repetitions is between 0.5 and 3 times the direct count (allowed for the statistical error of the count);
 2. whole searches without signal, 250 histograms each: the search-wide p-value is below 0.05 in at most 5% of them (plus two standard deviations).
Takes about 3 minutes with 5 processes: fewer pseudo-experiments would not reach p = 1e-4."""
import sys, json, multiprocessing as mp, numpy as np; sys.path.insert(0, ".")
from math import erfc, sqrt
from mis import scan_peak as P, scan as X
# (name, lowest and highest mass, resolution, expected events, shape): a steep low-mass spectrum with few events, and a wide one with a broad maximum
def steep(c): return c ** -3.0
def hump(c): return (1 - np.exp(-(c / 90.0) ** 3)) * np.exp(-c / 110.0)
SH = {"steep, 4,000 events, resolution 1%": (8, 40, 0.010, 4e3, steep), "broad maximum, 40,000 events, resolution 2.5%": (40, 400, 0.025, 4e4, hump)}; NT = 100000; NU = 2000; CH = 2000
def setup(k):
    lo, hi, r, n, f = SH[k]; e = np.exp(np.arange(np.log(lo), np.log(hi), 0.6 * r)); c = np.sqrt(e[1:] * e[:-1]); B = f(c) * np.diff(e); B *= n / B.sum(); ms = [c[0]]
    while ms[-1] * (1 + .5 * r) < c[-1]: ms.append(ms[-1] * (1 + .5 * r))
    return B, e, c, np.array(ms), np.full(len(ms), r)
def work(a): k, s = a; B, e, c, ms, r = setup(k); return k, P.toymax(B, e, c, ms, r, 8.0, 4, 30, CH, 7000 + s, np.zeros(len(c), bool))
if __name__ == "__main__":
    Q = {k: [] for k in SH}; out = {}; bad = []
    with mp.get_context("fork").Pool(5) as p:
        for k, q in p.imap_unordered(work, [(k, 1000 * i + s) for s in range(NT // CH) for i, k in enumerate(SH)]): Q[k].append(q)
    for k in SH:
        q = np.concatenate(Q[k]); s = np.sort(q); G = [q[i:i + NU] for i in range(0, NT, NU)]; T = [P.tail(g) for g in G]; old = [P._trials(g) for g in G]; print(f"{k}: {len(setup(k)[3])} masses, {NT} pseudo-experiments, slope a = {np.mean([t[2] for t in T]):.3f} +- {np.std([t[2] for t in T]):.3f}"); R = []
        for pg in (1e-2, 1e-3, 1e-4):
            n = int(pg * NT); z = float(s[-n]); pl = 0.5 * erfc(z / sqrt(2)); e = np.array([P.p_tail(t, z) for t in T]) / pg; o = np.array([-np.expm1(t * np.log1p(-pl)) for t in old]) / pg; d = 1 / sqrt(n); ok = 0.5 / (1 + d) < np.median(e) < 3 * (1 + d); bad += [] if ok else [f"{k}, p = {pg:g}"]
            R.append(dict(direct=pg, err=d, Z=z, ratio=float(np.median(e)), lo=float(np.percentile(e, 16)), hi=float(np.percentile(e, 84)), old=float(np.median(o)))); print(f"   p = {pg:g} (counted, +-{100*d:.0f}%) at Z = {z:.2f}: formula / count = {np.median(e):.2f} (16-84%: {R[-1]['lo']:.2f}-{R[-1]['hi']:.2f}); fixed number of masses, as before: {np.median(o):.2f}{'' if ok else '  <-- FAILS'}")
        # whole searches: every histogram gets its own largest Z (each pseudo-experiment used once) and 2,000 others for its p-value
        rng = np.random.default_rng(3); z = rng.permutation(q); nh = 250; ps = []; po = []
        for j in range(NT // nh):
            A = []
            for v in z[j * nh:(j + 1) * nh]: g = G[rng.integers(len(G))]; m = int((g >= v).sum()); A.append(dict(scanned=True, i=0, Z_local=float(v), p_local=0.5 * erfc(v / sqrt(2)), p_global=max(m, 1) / (NU + (m == 0)), p_global_is_limit=m == 0, trials=P._trials(g), tail=P.tail(g)))
            ps.append(X.search_wide(A)["p_search"]); po.append(X.search_wide([{**a, "tail": None} for a in A])["p_search"])
        f = float(np.mean(np.array(ps) < .05)); fo = float(np.mean(np.array(po) < .05)); lim = .05 + 2 * sqrt(.05 * .95 / len(ps)); print(f"   {len(ps)} searches of {nh} histograms without signal: search-wide p < 0.05 in {100*f:.1f}% (limit {100*lim:.1f}%); as before: {100*fo:.1f}%"); bad += [] if f <= lim else [f"{k}: searches"]; out[k] = dict(points=R, searches=len(ps), low=f, low_old=fo, limit=lim)
    json.dump(dict(shapes=out, bad=bad, ok=not bad), open(".cache/tests_search_peak.json", "w"), indent=1); print("FAIL " + "; ".join(bad) if bad else "PASS"); sys.exit(bool(bad))
