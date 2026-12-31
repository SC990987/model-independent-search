"""Run the two excess finders over many histograms of a store, in parallel, with pseudo-data built from the simulation.

Pseudo-data (no collision data is used anywhere):
  counts()     Poisson counts around the expected yield of one half of the simulated events, at a chosen luminosity.
  thinned()    keeps each simulated event with probability f*weight, f = 1/largest weight: real event-level fluctuations, at the
               luminosity fraction f that the simulated sample size supports. Used for the peak finder, which must not see
               the spikes that single events with large weights make.
"""
import os, multiprocessing as mp
import numpy as np
from .defs import *
from . import scan_region as R, scan_peak as P
from .store import Store, VARS
from .resolution import width
_S = None
LUMI_UNC = 0.025
WTRUST = 10.0          # owner's decision, 2026-12-30: the region scan is used only where no simulated background event stands for more than about 10 real ones

def heaviest(W, V):
    """Real events per simulated event for the heaviest sample in a histogram; W, V with one row per sample."""
    m = W.sum(1) > 0; return float((V[m].sum(1) / W[m].sum(1)).max()) if m.any() else 0.0

def syst(W, unc, small=0.01):
    """Fully correlated shifts: luminosity, and the cross section of every process (processes below 1% of the total uncertainty are lumped together)."""
    S = W * unc[:, None]; t = np.abs(S).sum(1); keep = t > small * max(t.max(), 1e-300); lump = np.sqrt((S[~keep] ** 2).sum(0)); return np.vstack([LUMI_UNC * W.sum(0)[None], S[keep], lump[None]])

def region_job(a):
    """One histogram: data ~ Poisson(half `dh`), background = the other half without the processes in `drop`.
    o["samples"]: use the variant that accounts for samples with no event in a region."""
    i, var, o = a; S = _S; k = o.get("lumi", 1.0); by = "sample" if o.get("samples") else "process"; ref = S.hist(i, var, trig=o.get("trig"))
    if ref is None: return None
    b0, step, _, _ = ref; n = ref[2].shape[1]; edges = S.edges(b0, step, n); H = []; nr = len(S.samples if by == "sample" else S.proc)
    for h, dr in ((o.get("dh", 0), o.get("data_drop", ())), (1 - o.get("dh", 0), tuple(o.get("drop", ())) + tuple(o.get("data_drop", ())))):
        W, V = np.zeros((nr, n)), np.zeros((nr, n)); q = S.hist(i, var, half=h, trig=o.get("trig"), drop=dr, by=by)
        if q is not None: j = q[0] - b0; W[:, j:j + q[2].shape[1]] = q[2]; V[:, j:j + q[2].shape[1]] = q[3]
        H.append((W * k, V * k * k))
    (WA, VA), (WB, VB) = H; q = (None, None, WB, VB) if by == "sample" else S.hist(i, var, half=1 - o.get("dh", 0), trig=o.get("trig"), drop=tuple(o.get("drop", ())) + tuple(o.get("data_drop", ())), by="sample"); wm = heaviest(q[2], q[3]) * (1.0 if by == "sample" else k) if q is not None else 0.0
    lam = np.maximum(WA.sum(0), 0); rng = np.random.default_rng([o.get("seed", 1), i, VARS[var]]); N = np.round(lam).astype(np.int64) if o.get("asimov") else rng.poisson(lam)
    kw = dict(ntoy=o.get("ntoy", 1000), maxtoy=o.get("maxtoy"), minbins=3 if var in ("ST", "MET") else 1, seed=int(rng.integers(1 << 30))); mult = 1.0 if o.get("asimov") else 2.0
    # Uncertainties come from the background half only, as in a real search. The pseudo-data mean has the same expected MC variance, so it counts twice (mult = 2).
    # (Using the pseudo-data's own variance would hide excesses: an upward fluctuation would raise its own uncertainty.)
    if by == "process":
        B = np.maximum(WB.sum(0), 0); r = R.scan(N, B, VB.sum(0) * mult, syst(WB, S.unc) if o.get("syst", True) else [], **kw)
    else:
        m = WB.sum(1) > 0; WB, VB = np.maximum(WB[m], 0), VB[m]; w = VB.sum(1) / np.maximum(WB.sum(1), 1e-300); g = S.s2p[m]; u = S.unc if o.get("syst", True) else np.zeros(len(S.proc)); lu = LUMI_UNC if o.get("syst", True) else 0.0
        if not m.any(): return dict(i=i, var=var, scanned=False, N=int(N.sum()), B=0.0, wmax=wm)
        P_ = np.zeros((len(S.proc), n)); np.add.at(P_, g, WB); B = WB.sum(0); r = R.scan_samples(N, WB / w[:, None], w, syst(P_, u) if o.get("syst", True) else [], g, u, lu, mult=mult, **kw)
    if r is None: return dict(i=i, var=var, scanned=False, N=int(N.sum()), B=float(B.sum()), wmax=wm)
    r["wmax"] = wm; r["trusted"] = wm <= WTRUST
    if r["lo"] >= 0 and o.get("drop"):               # how much of the flagged region comes from the removed process (in the pseudo-data half)
        j = [k for k, p in enumerate(S.proc) if p in o["drop"]]; j = np.isin(S.s2p, j) if by == "sample" else j; r["removed_in_region"] = float(WA[j][:, r["lo"]:r["hi"]].sum())
    r.update(i=i, var=var, scanned=True, N=int(N.sum()), B=float(B.sum()), x0=float(edges[r["lo"]]) if r["lo"] >= 0 else 0.0, x1=float(edges[r["hi"]]) if r["lo"] >= 0 else 0.0); return r

def needed_lumi(a):
    """Luminosity (1/fb) at which the removed process reaches a local 5 sigma in this histogram, for the median outcome; three assumptions on the background."""
    i, var, o = a; S = _S; f = S.hist(i, var, trig=o.get("trig")); g = S.hist(i, var, trig=o.get("trig"), drop=o["drop"])
    if f is None or g is None: return None
    b0, st, W, V = f; Wb, Vb = np.zeros_like(W), np.zeros_like(V); j = g[0] - b0; Wb[:, j:j + g[2].shape[1]] = g[2]; Vb[:, j:j + g[2].shape[1]] = g[3]; B = np.maximum(Wb.sum(0), 0); T = B + np.maximum((W - Wb).sum(0), 0); out = dict(i=i, var=var, signal=float((W - Wb).sum()), background=float(B.sum()))
    for name, mc, sy in (("as simulated", 1.0, True), ("unlimited simulation", 0.0, True), ("unlimited simulation, no systematics", 0.0, False)):
        best = None; z59 = 0.0
        for k in np.concatenate([[1.0], np.geomspace(1e-4, 1e3, 57)]):
            r = R.regions(B * k, Vb.sum(0) * mc * k * k, syst(Wb, S.unc) * k if sy else np.zeros((1, len(B))), 3 if var in ("ST", "MET") else 1, 0.1, R.MAXMC)
            if not len(r[0]): continue
            lp, q = R.asimov(T * k, *r); z = -1.0
            if k == 1.0: z59 = float(lp); out["Z59 " + name] = float(__import__("scipy.stats", fromlist=["norm"]).norm.isf(np.exp(-lp))) if lp > 0.7 else 0.0
            elif lp >= 15.06: best = 59.7 * k; break
        out[name] = best
    return out

def thinned(W, V, rng, f=None, lose=0.05):
    """Counts per bin after keeping events with probability f*weight, the fraction f of the full luminosity they correspond to, and the yield left out.
    Whole samples with the heaviest events are left out as long as together they hold less than `lose` of the yield; never single bins,
    because that would put steps into the spectrum."""
    w = np.where(W > 0, V / np.where(W > 0, W, 1), 0.0); y = W.sum(1); m = w.max(1); use = np.ones(len(W), bool); out = 0.0
    for p in np.argsort(-m):
        if out + y[p] > lose * y.sum(): break
        out += y[p]; use[p] = False
    w, W = w[use], W[use]; f = min(1.0 / w.max() if f is None else f, 1.0); n = np.round(np.where(w > 0, W / np.where(w > 0, w, 1), 0)).astype(np.int64)
    return rng.binomial(n, np.clip(f * w, 0, 1)).sum(0), f, float(out / y.sum())

def peak_job(a):
    i, var, o = a; S = _S; h = S.hist(i, var, trig=o.get("trig"), drop=o.get("drop", ()), by="sample")
    if h is None: return None
    b0, step, W, V = h; res = width(S.index["a"][i], comp=S.index["b"][i])
    if not np.isfinite(res): return None
    m = W.sum(1) > 0; W, V = np.maximum(W[m], 0), V[m]; rng = np.random.default_rng([o.get("seed", 1), i])
    if not len(W): return None
    N, f, lost = thinned(W, V, rng); W0 = min(8.0, 0.5 / res)
    if N.sum() < 100: return dict(i=i, scanned=False, N=int(N.sum()), f=f)
    r = P.scan(N, S.edges(b0, step, len(N)), lambda m: max(res, 0.01 * step), ntoy=o.get("ntoy", 100), maxtoy=o.get("maxtoy"), W=W0, seed=int(rng.integers(1 << 30)))
    if r is None: return dict(i=i, scanned=False, N=int(N.sum()), f=f)
    if not o.get("full"): r.pop("profile"); r.pop("smooth")
    r.update(i=i, scanned=True, N=int(N.sum()), f=f, lost=lost, res=res); return r

def _init(path):
    global _S; _S = Store(path)
def run(path, jobs, fn, nproc=6):
    """fn(job) for every job in a process pool; None results are dropped."""
    global _S
    if _S is None or _S.path != path: _S = Store(path)
    _S._rows.clear(); jobs = sorted(jobs, key=lambda j: _S.ipart[j[0]])                       # neighbouring jobs use the same partition
    with mp.get_context("fork").Pool(nproc) as p: return [r for r in p.imap_unordered(fn, jobs, chunksize=max(1, min(50, len(jobs) // (nproc * 8) + 1))) if r is not None]
