"""A very strong peak must not make the finder blind elsewhere (mis/scan_peak.py: scan, pseudo-experiments without the bridged regions).
  python tests/test_strong_peak.py [seed] [older copy of scan_peak.py]
Invented spectrum 20-400 GeV, bins of 1%, resolution 2%: falling background of 1.5 million events and a peak of 4 million events at 91.19 GeV with the natural width of the Z (Breit-Wigner, tails to
both ends) smeared with the resolution. Until 2027-01-02 the curve for the pseudo-experiments followed the tails up to the mask and ran straight under it; its two corners gave 16-29 sigma in every
pseudo-experiment of the simulated e+e- spectrum, so that every weaker excess had a global p-value of 1. Limits fixed before the first run:
 1. corners: median largest Z of the pseudo-experiments at most 0.5 above that for the same background without the peak;
 2. a second peak of 6 sigma (expected) at 35 GeV is reported as narrow with global p < 0.05 within 2% of its mass in at least 90% of 40 draws;
 3. no second peak: an excess with global p < 0.05 further than 40% from the strong peak in at most 5% of 120 draws (plus two standard deviations);
 4. background alone: smallest global p below 0.05 in at most 5% of 400 draws (plus two standard deviations), and below 0.2 in at most 20% (same allowance).
Result of 2027-01-02, seed 0: 1, 3 and 4 met; 2 FAILS with 34 of 40 (the older code: 1 of 40, and 18 sigma instead of 2.8 in condition 1). Without the strong peak 39 of 40 are reported. The 6 sigma
are for a known background; with the fitted one the median is 4.9, and five of the six misses have 2.4-4.0 sigma. The rest of the loss: the curve is joined from fits of neighbouring windows, and
steps of up to 2.5 sigma between them raise the 95% point of the pseudo-experiments from about 3.7 to 4.3 sigma beside the strong peak (p-values too large, never too small). Takes 4 minutes."""
import sys, json, importlib.util, multiprocessing as mp, numpy as np; sys.path.insert(0, ".")
from scipy import stats
from mis import scan_peak as P
seed = int(sys.argv[1]) if len(sys.argv) > 1 else 0
if len(sys.argv) > 2:
    import types
    F = types.ModuleType("mis.scan_peak_old"); F.__package__ = "mis"; F.__file__ = "old.py"; sys.modules["mis.scan_peak_old"] = F; exec(compile(open(sys.argv[2]).read().replace("cache=True", "cache=False"), "old.py", "exec"), F.__dict__)
else: F = P
R = 0.02; e = np.exp(np.arange(np.log(20), np.log(400), 0.01)); c = np.sqrt(e[1:] * e[:-1]); M0 = 91.19
b = c ** -1.5 * np.diff(e); b *= 1.5e6 / b.sum(); xs = np.random.default_rng(1).normal(size=400); g = lambda m: np.diff(stats.norm.cdf(e, m, R * m))
strong = 4e6 * np.mean([np.diff(stats.cauchy.cdf(e / (1 + R * z), M0, 2.4955 / 2)) for z in stats.norm.ppf((np.arange(400) + 0.5) / 400)], axis=0)
def size(bg, m, z):                                      # events for an expected significance z with known background
    t = g(m); lo, hi = 1.0, 1e6
    for _ in range(60):
        s = np.sqrt(lo * hi); k = t > 1e-9; q = 2 * ((s * t + bg)[k] * np.log1p(s * t[k] / bg[k]) - s * t[k]).sum(); lo, hi = (s, hi) if q < z * z else (lo, s)
    return s
def job(a):
    kind, t = a; rng = np.random.default_rng([seed, t, dict(toys0=0, toys1=1, second=2, none=3, null=4)[kind]]); mu = b.copy()
    if kind in ("toys1", "second", "none"): mu = mu + strong
    if kind == "second": mu = mu + size(b + strong, 35.0, 6.0) * g(35.0)
    keep = {}; f = F.toymax
    def spy(*o): q = f(*o); keep.setdefault("q", []).append(q); return q
    F.toymax = spy
    try: r = F.scan(rng.poisson(mu), e, lambda m: R, ntoy=100, seed=int(rng.integers(1 << 30)))
    finally: F.toymax = f
    far = [p for p in r["peaks"] if abs(np.log(p["mass"] / M0)) > 0.4]
    if kind in ("toys0", "toys1"): return kind, float(np.median(np.concatenate(keep["q"])))
    if kind == "second": return kind, float(any(p["kind"] == "narrow" and p["p_global"] < 0.05 and abs(p["mass"] / 35 - 1) < 0.02 for p in far))
    if kind == "none": return kind, float(any(p["p_global"] < 0.05 for p in far))
    return kind, float(min(p["p_global"] for p in r["peaks"]))
if __name__ == "__main__":
    F.scan(np.random.default_rng(0).poisson(b), e, lambda m: R, ntoy=1); n = dict(toys0=10, toys1=10, second=40, none=120, null=400); D = {k: [] for k in n}
    with mp.get_context("fork").Pool(4) as p:
        for k, v in p.imap_unordered(job, [(k, t) for k in n for t in range(n[k])], chunksize=4): D[k].append(v)
    lim = lambda q, m: q + 2 * np.sqrt(q * (1 - q) / m); a0, a1 = np.median(D["toys0"]), np.median(D["toys1"]); s, no, nu = np.mean(D["second"]), np.mean(D["none"]), np.array(D["null"])
    ok = [bool(a1 - a0 <= 0.5), bool(s >= 0.9), bool(no <= lim(0.05, 120)), bool((nu < 0.05).mean() <= lim(0.05, 400) and (nu < 0.2).mean() <= lim(0.2, 400))]
    print(json.dumps({"largest Z of pseudo-experiments (median), without / with the strong peak": [round(float(a0), 2), round(float(a1), 2)], "6 sigma second peak reported": float(s), "no second peak, something reported": float(no),
                      "background alone, p < 0.05 / < 0.2": [float((nu < 0.05).mean()), float((nu < 0.2).mean())], "conditions met": ok}, indent=1)); print("PASS" if all(ok) else "FAIL")
