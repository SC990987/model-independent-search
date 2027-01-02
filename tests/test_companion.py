"""Peaks between two others (Upsilon(2S)): the common fit of scan_peak.companions on invented spectra.
Two outer peaks with the spacing of Upsilon(1S) and (3S) and with tails (a share of the events has twice the width). No middle peak: how
often is one reported? With a middle peak: is it found, where, and with how many events?
"reported": a narrow peak with global p < 0.05 that is more than 1.5% away from both outer peaks, whatever step of the finder made it (until 2027-01-02 only those of companions() were
counted, which misses the ones that resolve() finds first).   python tests/test_companion.py [seed]"""
import sys, json, numpy as np; sys.path.insert(0, ".")
from scipy import stats
from mis import scan_peak as P
seed = int(sys.argv[1]) if len(sys.argv) > 1 else 0; nt = 40; rng = np.random.default_rng(seed); res = 0.01; e = np.exp(np.arange(np.log(5), np.log(20), 0.01)); c = np.sqrt(e[1:] * e[:-1])
g = lambda m, r, f: (1 - f) * np.diff(stats.norm.cdf(e, m, r * m)) + f * np.diff(stats.norm.cdf(e, m, 2 * r * m)); out = []
for name, n1, n2, n3, nb_ in (("no middle peak", 6000, 0, 2000, 2e4), ("no middle peak, strong", 60000, 0, 20000, 2e5), ("middle peak 300", 6000, 300, 2000, 2e4), ("middle peak 1000", 6000, 1000, 2000, 2e4)):
    B = c ** -2.0 * np.diff(e); B *= nb_ / B.sum(); hit = 0; M = []; S = []; Z = []
    for t in range(nt):
        w = rng.uniform(0.9, 1.2); f = rng.uniform(0.1, 0.4); r = P.scan(rng.poisson(B + n1 * g(9.460, w * res, f) + n2 * g(10.023, w * res, f) + n3 * g(10.355, w * res, f)), e, lambda m: res, ntoy=1)
        nar = [p for p in r["peaks"] if p["kind"] == "narrow" and p["p_global"] < 0.05]; q = [p for p in nar if min(abs(p["mass"] / 9.460 - 1), abs(p["mass"] / 10.355 - 1)) > 0.015]
        if q: hit += 1; p = max(q, key=lambda v: v["Z"]); M.append(p["mass"]); S.append(p["signal"]); Z.append(p["Z"])
    o = dict(case=name, spectra=nt, reported=hit, true_events=n2, median_mass=float(np.median(M)) if M else None, median_events=float(np.median(S)) if S else None, median_Z=float(np.median(Z)) if Z else None); out.append(o); print(json.dumps(o), flush=True)
# one wide peak alone must not be split: a Breit-Wigner of the Z width smeared with the resolution, and a strong double-Gaussian peak
for name, single in (("Z line shape, no companion", True), ("one double-Gaussian peak, no companion", False)):
    hit = 0; e2 = np.exp(np.arange(np.log(40), np.log(200), 0.01)); c2 = np.sqrt(e2[1:] * e2[:-1])
    for t in range(nt):
        if single: x = stats.cauchy.rvs(91.19, 2.4955 / 2, size=20000, random_state=rng) * (1 + 0.012 * rng.normal(size=20000)); n = np.histogram(x, e2)[0] + rng.poisson(3e6 * c2 ** -3.0 * np.diff(e2)); r = P.scan(n, e2, lambda m: 0.012, ntoy=1)
        else: r = P.scan(rng.poisson(4e4 * c ** -2.0 * np.diff(e) + 20000 * g(9.46, res * rng.uniform(1.0, 1.4), rng.uniform(0.1, 0.5))), e, lambda m: res, ntoy=1)
        hit += any("companion_of" in p and p["p_global"] < 0.05 for p in r["peaks"])
    o = dict(case=name, spectra=nt, reported=hit); out.append(o); print(json.dumps(o), flush=True)
json.dump(out, open(f".cache/tests_companion_{seed}.json", "w"), indent=1)
