"""Strong excesses called "edge" or "broad": narrow peaks with close neighbours must be recognised, real edges and humps must not become peaks (mis/scan_peak.py: resolve).
  python tests/test_resolve.py [seed] [older copy of scan_peak.py]
Invented spectra (falling background, resolution 1%, bins of 1%), 40 random draws per case. The limits ZWIDE/DSPLIT/SMALL were chosen on 20 draws of the simulated dimuon
spectrum (seeds 101-120). Seed 7 of this test was also looked at while the code was written, seed 0 once before the last change, seed 1 never. Limits of this test, fixed before the first run:
  three close peaks (spacing of the Upsilon states, sizes 1 : 0.2 : 0.25): all three reported as narrow with Z > 5 within 1% of their mass in at least 90% of the draws;
  edges, humps and peaks with a natural width, alone or next to a narrow peak: a narrow peak that is not there (Z > 5, global p < 0.05, more than 2 resolutions from a true one, not marked as the tail
  of another) in at most 5% of the draws of each case, and never more often than with the older code if that is given (beyond one draw).
Result of 2027-01-01: FAIL with every seed, never worse than the older code. (a) Faint triplets (upper two states below about 5 sigma) are not separated. (b) A sharp step of 50% in the spectrum
leaves a false narrow peak of about 5 sigma in half of the draws, a hump next to a peak in 4 of 40: the smooth background of shapes() follows the step. The older code does the same. Not solved."""
import sys, json, types, multiprocessing as mp, numpy as np; sys.path.insert(0, ".")
from scipy import stats
from mis import scan_peak as P
seed = int(sys.argv[1]) if len(sys.argv) > 1 else 0; NT = 40; res = 0.01; e = np.exp(np.arange(np.log(20), np.log(90), 0.01)); c = np.sqrt(e[1:] * e[:-1]); OLD = None
if len(sys.argv) > 2:                                           # compiled without the cache: the cache cannot hold a module that is not importable
    OLD = types.ModuleType("older"); sys.modules["older"] = OLD; exec(compile(open(sys.argv[2]).read().replace("cache=True", "cache=False"), sys.argv[2], "exec"), OLD.__dict__)
def g(m, r=res, tail=0.2): return (1 - tail) * np.diff(stats.norm.cdf(e, m, r * m)) + tail * np.diff(stats.norm.cdf(e, m, 2 * r * m))
def bg(n): b = c ** -2.0 * np.diff(e); return n * b / b.sum()
def step(m, h, up): return h * (stats.norm.cdf((c - m) / (res * m)) if up else stats.norm.cdf((m - c) / (res * m)))       # h: height relative to the background
def wide(m, k): return np.diff(stats.norm.cdf(e, m, k * res * m))
def bw(m, w): x = np.linspace(-12, 12, 481); y = 1 / (x ** 2 + 0.25); return sum(v * g(m + d * w, tail=0.0) for d, v in zip(x, y / y.sum()))
M3 = (40.0, 42.38, 43.78)                                       # the ratios of the Upsilon masses
def case(name, rng):
    w = rng.uniform(0.9, 1.2) * res                               # the true resolution is not exactly the one the finder is told
    if name == "three close peaks": return bg(3e4) + 2000 * g(M3[0], w) + 400 * g(M3[1], w) + 500 * g(M3[2], w), M3
    if name == "three close peaks, 10 x events": return bg(3e5) + 20000 * g(M3[0], w) + 4000 * g(M3[1], w) + 5000 * g(M3[2], w), M3
    m = rng.uniform(35, 55); up = rng.random() < 0.5
    if name == "edge": b = bg(1e5); return b * (1 + step(m, 0.5, up)), ()
    if name == "edge 8 resolutions from a peak": b = bg(1e5); return b * (1 + step(m * np.exp(rng.choice([-1, 1]) * 0.08), 0.5, up)) + 1500 * g(m, w), (m,)
    if name == "edge 5 resolutions from a peak": b = bg(1e5); return b * (1 + step(m * np.exp(rng.choice([-1, 1]) * 0.05), 0.5, up)) + 1500 * g(m, w), (m,)
    if name == "hump, 4 resolutions wide": return bg(1e5) + 3000 * wide(m, 4), ()
    if name == "hump, 3 resolutions wide, next to a peak": return bg(1e5) + 2500 * wide(m * np.exp(rng.choice([-1, 1]) * 0.10), 3) + 1500 * g(m, w), (m,)
    if name == "peak with a natural width of 2.7%": return bg(1e5) + 20000 * bw(m, 0.027 * m), (m,)
    if name == "peak with a radiative tail": x = np.linspace(0.003, 0.25, 60); y = 1 / x; return bg(3e4) + 20000 * (0.9 * g(m, w) + 0.1 * sum(v * g(m * (1 - d), w) for d, v in zip(x, y / y.sum()))), (m,)
NAMES = ["three close peaks", "three close peaks, 10 x events", "edge", "edge 8 resolutions from a peak", "edge 5 resolutions from a peak", "hump, 4 resolutions wide", "hump, 3 resolutions wide, next to a peak", "peak with a natural width of 2.7%", "peak with a radiative tail"]
def one(a):
    k, t = a; rng = np.random.default_rng([seed, k, t]); L, true = case(NAMES[k], rng); N = rng.poisson(L); out = []
    for F in (P, OLD):
        if F is None: continue
        q = [p for p in F.scan(N, e, lambda m: res, ntoy=20, seed=t)["peaks"] if p["kind"] == "narrow" and p["Z"] > 5 and p["near"] is None and p["p_global"] < 0.05 + 1 / 20]
        out.append((all(any(abs(p["mass"] / m - 1) < 0.01 for p in q) for m in true), [round(p["mass"], 2) for p in q if all(abs(np.log(p["mass"] / m)) > 2 * res for m in true)]))
    return k, out
if __name__ == "__main__":
    one((1, 0)); one((3, 0))                                        # compile everything once, before the processes split
    with mp.get_context("fork").Pool(5) as pool: R = pool.map(one, [(k, t) for k in range(len(NAMES)) for t in range(NT)], chunksize=2)
    ok = True; res_ = []
    for k, n in enumerate(NAMES):
        L = [o for q, o in R if q == k]; A = [sum(x[j][0] for x in L) for j in range(len(L[0]))]; B = [sum(bool(x[j][1]) for x in L) for j in range(len(L[0]))]; bad = (A[0] < 0.9 * NT if "three" in n else B[0] > 0.05 * NT or (len(B) > 1 and B[0] > B[1] + 1)) or ("three" in n and B[0] > 0.05 * NT)
        ok &= not bad; res_.append(dict(case=n, draws=NT, all_true_found=A, with_false_narrow=B)); print(f"{n:44s} all true peaks found {A[0]:2d}" + (f" (older code {A[1]:2d})" if OLD else "") + f", draws with a false narrow peak {B[0]:2d}" + (f" (older code {B[1]:2d})" if OLD else "") + f" of {NT}" + ("   <-- FAILS" if bad else ""), flush=True)
    json.dump(res_, open(f".cache/tests_resolve_{seed}.json", "w")); print("PASS" if ok else "FAIL"); sys.exit(not ok)
