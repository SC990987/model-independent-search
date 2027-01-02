"""Run the two excess finders over many histograms of a store, in parallel, with pseudo-data built from the simulation.

Pseudo-data (never collision data; with model="data" the QCD part with misidentified leptons is predicted from the collision data sideband, mis/fakes.py):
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

def heaviest(V, w):
    """Real events per simulated event for the heaviest sample that has an event in a histogram. V: sums of squared weights, one row per sample;
    w: what one simulated event of each sample stands for. (Until the audit this was sum w^2 / sum w per sample. With negative generator weights that
    is not the weight of an event: four Drell-Yan events of weight 5.8, two of them negative, gave 1,050; and samples with a net yield <= 0 were skipped.)"""
    m = V.sum(1) > 0; return float(np.max(w[m])) if m.any() else 0.0

def syst(W, unc, small=0.01):
    """Fully correlated shifts: luminosity, and the cross section of every process (processes below 1% of the total uncertainty are lumped together)."""
    S = W * unc[:, None]; t = np.abs(S).sum(1); keep = t > small * max(t.max(), 1e-300); lump = np.sqrt((S[~keep] ** 2).sum(0)); return np.vstack([LUMI_UNC * W.sum(0)[None], S[keep], lump[None]])

def shape_shifts(S, i, var, trig, b0, step, B, small=0.002, miss=0.0):
    """Absolute shifts per bin for the detector and theory effects of the systematics table (mis/weights.py), to be added to syst(). The table has 10% bins; a
    finer histogram takes the relative shift of the 10% bin it lies in. miss: relative uncertainty assumed for every object without an official factor."""
    q = S.shapes(i, var, trig)
    if q is None: return np.zeros((0, len(B)))
    c0, T = q; k = (b0 + np.arange(len(B))) * step // 10 - c0; ok = (k >= 0) & (k < len(next(iter(T.values())))); out = []
    for s, r in T.items():
        f = miss if s == "missing" else 1.0; v = np.where(ok, r[np.clip(k, 0, len(r) - 1)], 0.0) * f * B
        if np.abs(v).sum() > small * B.sum(): out.append(np.clip(v, -B, B))
    return np.array(out) if out else np.zeros((0, len(B)))

def fake_shifts(S, i, var, b0, step, B, k=1.0, small=0.01):
    """Absolute shifts per bin of the sideband prediction, one row per measured factor (one standard deviation each), to be added to syst(). Factors below 1% of the largest are lumped
    together. The table has 10% bins: a finer histogram shares the shift of a 10% bin out in proportion to the background, evenly where there is none. k: luminosity as a fraction of the full one."""
    q = S.factor_shifts(i, var)
    if q is None: return np.zeros((0, len(B)))
    c0, T = q; j = (b0 + np.arange(len(B))) * step // 10; u, inv = np.unique(j, return_inverse=True); b = np.maximum(B, 0); t = np.bincount(inv, b)[inv]; w = np.where(t > 0, b / np.where(t > 0, t, 1.0), 1.0 / np.bincount(inv)[inv])
    at = j - c0; ok = (at >= 0) & (at < len(next(iter(T.values())))); H = np.array([np.where(ok, v[np.clip(at, 0, len(v) - 1)], 0.0) * w * k for v in T.values()]); s = np.abs(H).sum(1); keep = s > small * max(s.max(), 1e-300)
    return np.vstack([H[keep], np.sqrt((H[~keep] ** 2).sum(0))[None]]) if (~keep).any() else H

def region_job(a):
    """One histogram: data ~ Poisson(half `dh`), background = the other half without the processes in `drop`.
    o["samples"]: use the variant that accounts for samples with no event in a region. o["model"] = "data": in the classes that the prediction from the collision data
    sideband describes (Store.covered), it replaces simulated QCD, photon+jets and diphoton events (mis/fakes.py). Its uncertainty is the flat one of the method (Store.unc_of) and, if the store has
    them, one independent shift per measured factor (fake_shifts; o["factors"] = False leaves them out)."""
    i, var, o = a; S = _S; k = o.get("lumi", 1.0); by = "sample" if o.get("samples") else "process"; mo = "data" if o.get("model") == "data" and S.covered(i) else "sim"
    if mo == "data" and not S.has_sideband: raise SystemExit("model=data needs a store that holds the sideband prediction from collision data (process NONPROMPT)")
    fac = mo == "data" and o.get("syst", True) and o.get("factors", True)
    if fac and S.fakeunc is None: raise SystemExit(f"{S.path} has no fakeunc.npy (uncertainty of every QCD factor): run python -m mis.fakeunc first, or give factors=False to scan without it")
    ref = S.hist(i, var, trig=o.get("trig"), model=mo)
    if ref is None: return None
    b0, step, _, _ = ref; n = ref[2].shape[1]; edges = S.edges(b0, step, n); H = []; nr = len(S.samples if by == "sample" else S.proc)
    for h, dr in ((o.get("dh", 0), o.get("data_drop", ())), (1 - o.get("dh", 0), tuple(o.get("drop", ())) + tuple(o.get("data_drop", ())))):
        W, V = np.zeros((nr, n)), np.zeros((nr, n)); q = S.hist(i, var, half=h, trig=o.get("trig"), drop=dr, by=by, model=mo)
        if q is not None: j = q[0] - b0; W[:, j:j + q[2].shape[1]] = q[2]; V[:, j:j + q[2].shape[1]] = q[3]
        H.append((W * k, V * k * k))
    (WA, VA), (WB, VB) = H; q = (None, None, WB, VB) if by == "sample" else S.hist(i, var, half=1 - o.get("dh", 0), trig=o.get("trig"), drop=tuple(o.get("drop", ())) + tuple(o.get("data_drop", ())), by="sample", model=mo); wm = heaviest(q[3], S.wevent * 2.0 * k) if q is not None else 0.0
    lam = np.maximum(WA.sum(0), 0); rng = np.random.default_rng([o.get("seed", 1), i, VARS[var]]); N = np.round(lam).astype(np.int64) if o.get("asimov") else rng.poisson(lam)
    kw = dict(ntoy=o.get("ntoy", 1000), maxtoy=o.get("maxtoy"), minbins=3 if var in ("ST", "MET") else 1, seed=int(rng.integers(1 << 30))); mult = 1.0 if o.get("asimov") else 2.0
    # Uncertainties come from the background half only, as in a real search. The pseudo-data mean has the same expected MC variance, so it counts twice (mult = 2).
    # (Using the pseudo-data's own variance would hide excesses: an upward fluctuation would raise its own uncertainty.)
    if by == "process":
        B = np.maximum(WB.sum(0), 0); sy = syst(WB, S.unc_of(i, mo)) if o.get("syst", True) else []; sy = np.vstack([sy, shape_shifts(S, i, var, o.get("trig"), b0, step, B)]) if o.get("shape") else sy; sy = np.vstack([sy, fake_shifts(S, i, var, b0, step, B, k)]) if fac else sy; r = R.scan(N, B, VB.sum(0) * mult, sy, **kw)
    else:
        # A sample is present if it has simulated events here (sum of squared weights > 0), whatever the sign of their sum.
        # w: effective weight, yield / (yield^2 / variance) units, so that redrawing "counts" reproduces the variance also with negative weights.
        # wz: what one more simulated event would add (for the zero-event limit).
        m = VB.sum(1) > 0; WB, VB = WB[m], VB[m]; wz = S.wevent[m] * 2.0 * k; tot = WB.sum(1); w = np.where(tot > 0, VB.sum(1) / np.where(tot > 0, tot, 1.0), wz)
        g = S.s2p[m]; u = S.unc_of(i, mo) if o.get("syst", True) else np.zeros(len(S.proc)); lu = LUMI_UNC if o.get("syst", True) else 0.0
        if not m.any(): return dict(i=i, var=var, scanned=False, N=int(N.sum()), B=0.0, wmax=wm)
        # complete floor: every sample of the model that has no event in this histogram could still contribute up to the 68% limit of zero events.
        # A half holds half of the simulated events, so there each event stands for twice as many real ones.
        dropped = set(o.get("drop", ())) | set(o.get("data_drop", ())); absent = ~m & np.array([S.proc[q] not in dropped for q in S.s2p]) & S.in_model(mo); fl = float(((R.ZERO * S.wevent[absent] * 2.0 * k) ** 2).sum()) if o.get("floor") else 0.0
        P_ = np.zeros((len(S.proc), n)); np.add.at(P_, g, WB); B = np.maximum(WB.sum(0), 0); sy = syst(P_, u) if o.get("syst", True) else np.zeros((0, n)); sh = shape_shifts(S, i, var, o.get("trig"), b0, step, B) if o.get("shape") else None; sh = np.vstack(([] if sh is None else [sh]) + [fake_shifts(S, i, var, b0, step, B, k)]) if fac else sh; sy = np.vstack([sy, sh]) if sh is not None else sy
        r = R.scan_samples(N, WB / w[:, None], w, sy, g, u, lu, mult=mult, floor2=fl, Vs=VB, wz=wz, shape=sh, **kw)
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
    w = np.where(W > 0, V / np.where(W > 0, W, 1), 0.0); w[W < 0.5 * w] = 0.0      # fewer than half an effective event: positive and negative weights cancel, no event is drawn here, and V/W is not the weight of anything
    y = W.sum(1); m = w.max(1); use = np.ones(len(W), bool); out = 0.0
    for p in np.argsort(-m):
        if out + y[p] > lose * y.sum(): break
        out += y[p]; use[p] = False
    w, W = w[use], W[use]; f = min(1.0 / w.max() if f is None else f, 1.0); n = np.round(np.where(w > 0, W / np.where(w > 0, w, 1), 0)).astype(np.int64)
    return rng.binomial(n, np.clip(f * w, 0, 1)).sum(0), f, float(out / y.sum())

def label_alone(a, b):
    """True for a combination that is one compound label and nothing else. Its mass spectrum is a peak by construction (a label is only
    given near the particle's mass), in any sample, so the peak finder must not be run on it; the peak itself is searched for in the
    ungrouped layer, where the same objects appear without the label."""
    return int(a) == 0 and sum(unpack_comp(int(b))) == 1

def peak_job(a):
    i, var, o = a; S = _S
    if label_alone(S.index["a"][i], S.index["b"][i]) and not o.get("label_alone"): return dict(i=i, scanned=False, N=0, f=0.0, reason="label alone")
    h = S.hist(i, var, trig=o.get("trig"), drop=o.get("drop", ()), by="sample")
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


def search_wide(results):
    """One p-value for a whole scan (many histograms): the chance that ANY of them shows a global p-value as small as the smallest one seen.
    Per histogram the global p-value comes from pseudo-experiments; below their reach (no pseudo-experiment as extreme) it is extended: finder 1 with
    the histogram's effective number of independent regions T, p = 1-(1-p_local)^T; finder 2 with the fitted tail of its pseudo-experiments (scan_peak.tail). Over histograms the bound is n x smallest p
    (Bonferroni): valid whatever the correlations between histograms (classes that share events, the three variables of a class), and
    exact to first order when they are independent. Also returns how many histograms fall below fixed thresholds and how many are expected."""
    s = [a for a in results if a and a.get("scanned")]
    if not s: return dict(n=0, p_search=1.0)
    ext = lambda a: P.p_tail(a["tail"], a["Z_local"]) if a.get("tail") else -np.expm1(a.get("trials", 1.0) * np.log1p(-min(a["p_local"], 0.5)))
    pg = np.array([ext(a) if a["p_global_is_limit"] else a["p_global"] for a in s]); pg = np.where([a["p_global_is_limit"] for a in s], np.minimum(pg, [a["p_global"] for a in s]), pg)
    j = int(np.argmin(pg)); out = dict(n=len(s), p_min=float(pg[j]), i=s[j]["i"], var=s[j].get("var", "M"), extended=bool(s[j]["p_global_is_limit"]), p_search=float(min(1.0, len(s) * pg[j])))
    out["counts"] = {f"{x:g}": dict(seen=int((pg < x).sum()), expected=len(s) * x) for x in (0.05, 0.01, 0.00135)}
    return out
