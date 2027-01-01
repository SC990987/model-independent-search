"""After running this, run scripts/min_score.py again: this script writes a new file without the minimum scores.
Derive config/shapes_2018.json from simulation (inputs: .cache/calib/*.npz from collect_calib.py).
 - low-pT electron ID cut: the value that maximises eff^2/misid (S/sqrt(B) for a pair of electrons), measured with real electrons from
   b, c and prompt decays and unmatched candidates in QCD (no published working point exists for NanoAODv9)
 - resolution scale and mass shift per compound: unbinned maximum likelihood fit of the Voigt line shape to truth-matched candidates
 - chance shapes: x = (m^2-m1^2-m2^2)/(pT1 pT2) from objects of different events
 - templates in ln m for decays with neutrinos and for tagged large-radius jets"""
import sys, json, glob, os, numpy as np
sys.path.insert(0, ".")
from scipy.optimize import minimize
from scipy.ndimage import gaussian_filter1d
from mis.defs import *; from mis.grouping import *; from mis.calib import mix; from mis.config import load; from mis.processor import pdg_table
D = {os.path.basename(f)[:-4]: np.load(f) for f in sorted(glob.glob(".cache/calib/*.npz")) if "test" not in f}
rng = np.random.default_rng(12345); PD = pdg_table(load()); rep = {}
sel = lambda *k: [n for n in D if any(n.startswith(x) for x in k)]
# 1. low-pT electron ID
bkg = np.concatenate([D[n]["low"] for n in sel("QCD")]); sig = np.concatenate([D[n]["low"] for n in D]); b = bkg[bkg[:, 2] == 0]; g = sig[np.isin(sig[:, 2], [1, 15, 4, 5])]
grid = np.quantile(b[:, 1], np.linspace(0.3, 0.999, 140)); fb = np.array([(b[:, 1] > c).mean() for c in grid]); es = np.array([(g[:, 1] > c).mean() for c in grid])
fom = np.where((es * len(g) > 200) & (fb * len(b) > 200), es ** 2 / np.maximum(fb, 1e-9), 0); i = int(np.argmax(fom)); cut = float(grid[i])
roc = {f"misid {x:g}": round(float((g[:, 1] > np.quantile(b[:, 1], 1 - x)).mean()), 4) for x in (0.01, 0.03, 0.05, 0.1, 0.2, 0.3, 0.5)}
rep["lowpt_electron"] = dict(cut=cut, criterion="max eff^2/misid", n_bkg=len(b), n_sig=len(g), misid=float(fb[i]), eff_all=float(es[i]), eff_pt1to2=float((g[(g[:, 0] < 2), 1] > cut).mean()), eff_pt2to5=float((g[(g[:, 0] >= 2) & (g[:, 0] < 5), 1] > cut).mean()), roc=roc)
# 2. line shapes
R = np.concatenate([D[n]["rows"] for n in D]); ks = np.ones(NC); ds = np.zeros(NC); fit = {}
states = {H_JEE: [0], H_JMM: [0], H_PEE: [1], H_PMM: [1], H_UEE: [2, 3, 4], H_UMM: [2, 3, 4], H_ZEE: [5], H_ZMM: [5], H_ZQQ: [5], H_ZBB: [5], H_WQQ: [6], H_THAD: [8], H_HGG: [7], H_HZZ: [7], H_HBB: [7], H_HMM: [7]}
win = lambda h: 0.45 if h in (H_ZQQ, H_ZBB, H_WQQ, H_THAD, H_HBB) else 0.12
for h, st in states.items():
    r = R[(R[:, 0] == h) & (R[:, 3] == 0) & (R[:, 2] > 0)]; m0 = PD[st, 0]; r = r[np.min(np.abs(r[:, 1:2] / m0 - 1), axis=1) < win(h)]
    if len(r) > 20000: r = r[rng.choice(len(r), 20000, replace=False)]
    if len(r) < 150: fit[HYP[h]] = dict(n=len(r), note="too few truth-matched decays: scale 1, shift 0 used"); continue
    rngw = 2 * win(h) * m0[0]
    def nll(p):
        k, d = np.exp(p[0]), p[1]
        L = sum(np.exp(lnvoigt_v(r[:, 1], PD[s, 0] * (1 + d), PD[s, 1], np.maximum(k * r[:, 2], 1e-3 * r[:, 1]))) for s in st) / len(st)
        return -np.log(0.95 * L + 0.05 / rngw).sum()
    lnvoigt_v = np.vectorize(lnvoigt) if h == H_JEE else globals().get("lnvoigt_v") or np.vectorize(lnvoigt)
    import numba as nb
    lnvoigt_v = nb.vectorize(nopython=True)(lnvoigt.py_func); q = minimize(nll, [0.0, 0.0], method="Nelder-Mead", options=dict(xatol=1e-4, fatol=0.1)); ks[h], ds[h] = float(np.exp(q.x[0])), float(q.x[1])
    z = (r[:, 1] - (m0[np.argmin(np.abs(r[:, 1:2] - m0), axis=1)]) * (1 + ds[h])); fit[HYP[h]] = dict(n=len(r), scale=ks[h], shift=ds[h], median_sigma_GeV=float(np.median(r[:, 2]) * ks[h]), width68_GeV=float((np.quantile(z, .84) - np.quantile(z, .16)) / 2))
rep["line_shapes"] = fit
# 3. chance shapes
def objs(names, types, nper=40000):
    out = []
    for i, n in enumerate(names):
        o = D[n]["obj"]; o = o[np.isin(o[:, 5], types)]
        if len(o) > nper: o = o[rng.choice(len(o), nper, replace=False)]
        o = o.copy(); o[:, 4] += i * 1e8; out.append(o[:, :5])
    return np.concatenate(out)
alln = list(D); smp = sel("TT", "QCD", "WJets", "DY", "WW", "GJets")
def pairs(names, types, mlo, mhi):
    """same-event object pairs as single objects (pseudo W or Z), for the two-step decays"""
    out = []
    for i, n in enumerate(names):
        o = D[n]["obj"]; o = o[np.isin(o[:, 5], types)]; o = o[np.argsort(o[:, 4], kind="stable")]; ev, st, c = np.unique(o[:, 4], return_index=True, return_counts=True); st = st[c > 1][:60000]
        a, b = o[st], o[st + 1]; P = lambda x: np.stack([x[:, 0] * np.cos(x[:, 2]), x[:, 0] * np.sin(x[:, 2]), x[:, 0] * np.sinh(x[:, 1]), np.sqrt(x[:, 3] ** 2 + (x[:, 0] * np.cosh(x[:, 1])) ** 2)], 1)
        p = P(a) + P(b); m = np.sqrt(np.maximum(p[:, 3] ** 2 - (p[:, :3] ** 2).sum(1), 0)); pt = np.hypot(p[:, 0], p[:, 1]); k = (m > mlo) & (m < mhi) & (pt > 1)
        out.append(np.column_stack([pt, np.arcsinh(p[:, 2] / np.maximum(pt, 1e-3)), np.arctan2(p[:, 1], p[:, 0]), m, a[:, 4] + i * 1e8])[k])
    return np.concatenate(out)
lep, jets, bj, tau = [EM, EP, MM, MP], [JL, JC], [JB], [TM, TP]
spec = [("mumu", objs(smp + sel("BToJ", "Jpsi", "Ups"), [MM, MP]), None, 0.0), ("ee", objs(smp, [EM, EP]), None, 0.0), ("gamgam", objs(sel("GJets", "GluGluHToGG", "QCD"), [GA]), None, 0.0), ("jj", objs(sel("TT", "QCD", "WJets"), jets), None, 0.4),
        ("bb", objs(sel("TT", "QCD"), bj), None, 0.4), ("bW", objs(sel("TT", "QCD"), bj), pairs(sel("TT", "QCD", "WJets"), jets, 50, 110), 0.4), ("ZZ", pairs(sel("DY", "ZZ", "ZH"), lep, 4, 120), None, 0.0),
        ("tautau", objs(sel("TT", "QCD", "WJets", "DY"), tau + lep), None, 0.4), ("b-lep", objs(sel("TT", "QCD"), bj), objs(sel("TT", "QCD", "WJets"), lep), 0.4)]
F = np.zeros((len(CL), NX)); edges = np.linspace(XLO, XHI, NX + 1)
for i, (nm, o1, o2, dr) in enumerate(spec):
    assert nm == CL[i]; x = mix(o1, o1 if o2 is None else o2, 1500000, dr, 0.0, 7 + i); h = np.histogram(np.log(x), edges)[0].astype(float)
    h = gaussian_filter1d(h, 1.0) + 0.02; F[i] = h / h.sum() / (edges[1] - edges[0]); rep.setdefault("chance", {})[nm] = dict(objects=len(o1), pairs=len(x))
# 4. templates in ln m
T = np.zeros((NT, NM)); me = np.linspace(MLO, MHI, NM + 1); fatq = np.concatenate([D[n]["fat"] for n in sel("QCD", "GJets")]); W1 = np.concatenate([D[n]["rows"] for n in sel("WJetsToLNu", "TTToSemi")])
src = [R[(R[:, 0] == H_ZTT) & (R[:, 3] == c), 1] for c in (10, 11, 12)] + [R[(R[:, 0] == H_HTT) & (R[:, 3] == c), 1] for c in (10, 11, 12)]
src += [W1[(W1[:, 0] >= H_WEM) & (W1[:, 0] <= H_WTP), 1], R[np.isin(R[:, 0], [H_TLM, H_TLP]) & (R[:, 3] == 0), 1], R[R[:, 0] == H_HWW, 1]]
src += [R[(R[:, 0] == h) & (R[:, 3] == 2), 1] for h in (H_WQQ, H_ZQQ, H_ZBB, H_HBB, H_THAD)] + [fatq[fatq[:, 0] == t, 1] for t in (FV, FB, FT)]
# chance shapes of the tau-pair labels: mass spectra at real rates of pairs that are no tau pair, from a complete small pass (scripts/tt_chance.py)
TC = np.load(".cache/calib/tt_chance.npy", allow_pickle=True).item(); T_w = [None] * len(src)
for c in range(3): src.append(np.exp(TC["lnm"])); T_w.append(np.maximum(TC["pb"][c, 0], 0.0))
SIG = {len(src) - 3: 5.0, len(src) - 2: 2.0, len(src) - 1: 2.0}      # smoothing in template bins (0.05 in ln m): the two-tau spectrum rests on few heavy QCD events
for i, v in enumerate(src):
    wv = T_w[i] if i < len(T_w) else None
    h = np.histogram(np.log(np.maximum(v, 1.0)), me, weights=wv)[0].astype(float); s = SIG.get(i, 1.5 if len(v) > 3000 else 3.0)
    h = gaussian_filter1d(h, s) + 1e-4 * max(h.sum(), 1); T[i] = h / h.sum() / (me[1] - me[0]); rep.setdefault("templates", {})[TPL[i]] = dict(entries=len(v), median=float(np.median(v)) if len(v) else None) if wv is None else dict(source=TC["source"], simulated_pairs=int(TC["n"][i - len(src) + 3, 0].sum()), rate_pb=float(wv.sum()), median=float(v[np.searchsorted(np.cumsum(wv), wv.sum() / 2)]))
old = json.load(open("config/shapes_2018.json")) if os.path.exists("config/shapes_2018.json") else {}
if "tt_cond" in old: print("kept the key tt_cond (scripts/tt_cond.py); rerun scripts/tt_cond.py build if the objects changed")
json.dump(dict(**({"tt_cond": old["tt_cond"]} if "tt_cond" in old else {}), _source="derived from 2018 simulation by scripts/calibrate.py from the samples in 'inputs'", inputs=list(D), lowptel_id_cut=cut, report=rep, res_scale=ks.tolist(), mass_shift=ds.tolist(), chance_lnx_density=F.tolist(), lnm_templates=T.tolist()), open("config/shapes_2018.json", "w"))
print(json.dumps(rep["lowpt_electron"])); [print(f"{k:12s}", v) for k, v in fit.items()]; print(rep["chance"]); [print(f"{k:14s}", v) for k, v in rep["templates"].items()]
