"""H -> 4 leptons: what is under the Higgs in the four-lepton mass, process by process, with the full simulation of a store.
  python scripts/h4l.py STORE LO HI      (window in GeV; triggered events, both halves together)"""
import sys, json, numpy as np; sys.path.insert(0, ".")
from mis.store import Store; from mis.defs import *; from mis import scan_region as R
from scipy import stats
O, lo, hi = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]); S = Store(O); comb = base
T = [("2e2e", S.find(comb(em=2, ep=2), 0, "raw")), ("2e2mu", S.find(comb(em=1, ep=1, mm=1, mp=1), 0, "raw")), ("4mu", S.find(comb(mm=2, mp=2), 0, "raw")), ("H(ZZ) label", S.find(0, comp("H(ZZ)"), "grouped"))]
HIG = ("ggH_ZZ", "VBF_ZZ"); out = {}
def asimov(n, b, s2):
    """Median local significance for n expected with background b +- sqrt(s2) (Gaussian-constrained, profile likelihood: Cowan et al. arXiv:1007.1727 with b uncertain)."""
    if s2 <= 0: return float(np.sqrt(2 * (n * np.log(n / b) - (n - b))))
    return float(np.sqrt(2 * (n * np.log(n * (b + s2) / (b * b + n * s2)) - b * b / s2 * np.log(1 + s2 * (n - b) / (b * (b + s2))))))
tot = {}
for name, i in T:
    if i is None: print(name, "not in store"); continue
    b0, step, W, V = S.hist(i, "M", trig=1, by="sample"); e = S.edges(b0, step, W.shape[1]); m = (e[:-1] >= lo * 0.999) & (e[1:] <= hi * 1.001); w, v = W[:, m].sum(1), V[:, m].sum(1)
    print(f"\n== {name}: {S.label(i)}, M {e[:-1][m].min():.1f}-{e[1:][m].max():.1f} GeV, triggered")
    P = {}
    for k, s in enumerate(S.samples):
        p = S.proc[S.s2p[k]]; d = P.setdefault(p, dict(y=0.0, v=0.0, n=0.0, floor2=0.0, wmax=0.0)); d["y"] += w[k]; d["v"] += v[k]; d["n"] += (w[k] ** 2 / v[k] if v[k] > 0 else 0.0); d["wmax"] = max(d["wmax"], S.wevent[k])
        if v[k] == 0 and S.wevent[k] > 0: d["floor2"] += (R.ZERO * S.wevent[k]) ** 2
    sig = sum(P[p]["y"] for p in HIG if p in P); bk = {p: d for p, d in P.items() if p not in HIG}
    b = sum(d["y"] for d in bk.values()); vs = sum(d["v"] for d in bk.values()); fl = sum(d["floor2"] for d in bk.values()); sy = sum((S.unc[S.proc.index(p)] * d["y"]) ** 2 for p, d in bk.items()) + (0.025 * b) ** 2
    for p, d in sorted(bk.items(), key=lambda x: -x[1]["y"]):
        if d["y"] > 0.005 * b: print(f"   {p:18s} {d['y']:9.2f} +- {np.sqrt(d['v']):7.2f} (stat)  from {d['n']:8.1f} simulated events; heaviest sample {d['wmax']:9.3g} real/simulated; absent samples could add up to {np.sqrt(d['floor2']):9.3g}")
    ab = sorted(((np.sqrt(d["floor2"]), p) for p, d in bk.items() if d["floor2"] > 0.01 * max(b, 1) ** 2 * 0.01), reverse=True); print("   processes with a sample that has no event here, and what it could add (68% limit): " + ", ".join(f"{p} {x:.3g}" for x, p in ab))
    print(f"   background {b:.1f} +- {np.sqrt(vs):.1f} (simulation statistics) +- {np.sqrt(sy):.1f} (cross sections, luminosity) +- {np.sqrt(fl):.3g} (samples with no event here);  Higgs {sig:.1f}")
    fl10 = sum(d["floor2"] for p, d in bk.items() if d["wmax"] <= 10); 
    for t, s2 in (("no uncertainty", 0.0), ("simulation statistics and systematics", vs + sy), ("and samples up to 10 real/simulated without events", vs + sy + fl10), ("and every sample without events (complete floor)", vs + sy + fl)):
        print(f"   expected local significance of the Higgs, {t:52s}: {asimov(b + sig, b, s2):5.2f} sigma")
    out[name] = dict(Z_exact=asimov(b + sig, b, 0.0), Z_now=asimov(b + sig, b, vs + sy), Z_floor10=asimov(b + sig, b, vs + sy + fl10), label=S.label(i), window=[float(e[:-1][m].min()), float(e[1:][m].max())], background=b, stat=float(np.sqrt(vs)), syst=float(np.sqrt(sy)), floor=float(np.sqrt(fl)), floor10=float(np.sqrt(fl10)), higgs=sig, processes={p: d for p, d in bk.items() if d["y"] > 0})
json.dump(out, open(f".cache/tests_h4l_{O.rstrip('/').split('/')[-1]}.json", "w"), indent=1)
