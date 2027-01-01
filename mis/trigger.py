"""Trigger decision used for the classes: a path must have fired AND the reconstructed objects it selects must be on the flat part (plateau) of
its efficiency. Without the second condition the simulated trigger efficiency would enter where it is badly modelled.
config/year_<year>.json, "triggers": for each path its primary data set and the conditions, each [kind, rank, minimum]:
  mu, el, gam, tau, jet, fat: transverse momentum of the rank-th isolated muon, ... (jet: any small jet, fat: any large-radius jet)
  mumu [mass low, mass high]: transverse momentum of the opposite-charge muon pair (isolated or not) in that mass window
  ht: scalar sum over jets, large-radius jets; met: missing transverse momentum
"lumi": fraction of the year in which the path existed (1 if not given). A simulated event that only such paths trigger gets this factor.
Only paths that were never prescaled in 2018 are listed (scripts/prescales.py). Events of several primary data sets are used once: an event
belongs to the first data set in "order" one of whose paths fired."""
import numpy as np, awkward as ak, numba as nb
from .defs import *
KIND = {"mu": (MM, MP), "el": (EM, EP), "gam": (GA,), "tau": (TM, TP), "jet": (JL, JC, JB, JF), "fat": (JL, JC, JB, FV, FB, FT)}

@nb.njit(cache=True)
def _pair(off, typ, X, lo, hi):
    from_ = np.zeros(len(off) - 1)
    for i in range(len(off) - 1):
        for a in range(off[i], off[i + 1]):
            if typ[a] != MM: continue
            for b in range(off[i], off[i + 1]):
                if typ[b] != MP: continue
                pa, pb = X[a, 0], X[b, 0]; m2 = 2 * pa * pb * (np.cosh(X[a, 1] - X[b, 1]) - np.cos(X[a, 2] - X[b, 2])) + 2 * 0.10566 ** 2
                if lo * lo < m2 < hi * hi: from_[i] = max(from_[i], np.sqrt(pa * pa + pb * pb + 2 * pa * pb * np.cos(X[a, 2] - X[b, 2])))
    return from_

class Objects:
    """Per-event quantities the conditions need, computed once each."""
    def __init__(self, off, typ, X, iso, met): self.a = (off, typ, X, iso); self.met = met; self.c = {}
    def value(self, kind, rank):
        k = (kind, rank if not isinstance(rank, (list, tuple)) else tuple(rank))
        if k in self.c: return self.c[k]
        off, typ, X, iso = self.a; n = len(off) - 1; en = np.repeat(np.arange(n), np.diff(off))
        if kind == "met": v = self.met[:, 0]
        elif kind == "ht": m = np.isin(typ, (JL, JC, JB, FV, FB, FT)); v = np.bincount(en[m], X[m, 0], n)
        elif kind == "mumu": v = _pair(off, typ, X, float(rank[0]), float(rank[1]))
        else:
            m = np.isin(typ, KIND[kind]) & (iso > 0); q = X[m, 0]; e = en[m]; o = np.lexsort((-q, e)); q, e = q[o], e[o]; first = np.searchsorted(e, np.arange(n)); v = np.zeros(n); j = first + rank - 1; ok = j < len(e); ok[ok] = e[j[ok]] == np.nonzero(ok)[0]; v[ok] = q[j[ok]]
        self.c[k] = v; return v

def fired(ev, C):
    """{path: decision}, paths missing in a file count as not fired (paths introduced during the year)."""
    have = set(ev.HLT.fields); return {p: ak.to_numpy(ev.HLT[p]) for p in C["triggers"]["paths"] if p in have}

def decide(hlt, C, O, n):
    """(event is triggered, the single isolated-muon path is the only one that triggers it, part of the year in which one of its paths existed)."""
    t = np.zeros(n, bool); part = np.zeros(n); other = np.zeros(n, bool); one = np.zeros(n, bool)
    for p, d in C["triggers"]["paths"].items():
        if p not in hlt: continue
        ok = hlt[p].copy()
        if not ok.any(): continue
        for kind, rank, lo in d["need"]: ok &= O.value(kind, rank) >= lo
        t |= ok; part = np.maximum(part, np.where(ok, d.get("lumi", 1.0), 0.0))
        if p == C["triggers"]["single_mu"]: one = ok
        else: other |= ok
    return t, one & ~other, np.where(t, part, 1.0)

def primary(hlt, C, pd, n):
    """Collision data: True where this primary data set owns the event."""
    own = np.zeros(n, bool); before = np.zeros(n, bool); seen = False
    for q in C["triggers"]["order"]:
        f = np.zeros(n, bool)
        for p, d in C["triggers"]["paths"].items():
            if d["pd"] == q and p in hlt: f |= hlt[p]
        if q == pd: own = f; break
        before |= f
    return own & ~before
