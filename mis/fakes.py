"""Background from jets misidentified as isolated electrons, muons or hadronic taus, predicted from collision data ("sideband method").

Why: simulated QCD events stand for up to hundreds of thousands of real ones each, so QCD in classes with leptons cannot be taken from simulation.
Idea: an object that just fails the identification is almost always a jet. If F = (number that pass) / (number that just fail) is known for such
objects, then every collision event with failing objects predicts how many events have them passing.
F is measured in control regions of the data that are filled by QCD (mis/control.py, scripts/fake_fit.py) as a function of transverse momentum and
|pseudorapidity|, separately for leptons that themselves had to fire the trigger (its own isolation makes them pass more often).

For an event with the set L of failing objects, every non-empty subset S of L is promoted (its objects are treated as selected) and the event
is classified again with the weight (-1)^(|S|+1) x product of F over S. The sign removes the double counting of events with two or more
misidentified objects: with two of them, a passing + b failing, b passing + a failing and both failing each predict the same number of events
with both passing, so 1 + 1 - 1 = 1. At most MAXF failing objects (highest transverse momentum first) and subsets of up to two are used.
What is predicted: events WITHOUT any real lepton, that is QCD and photon+jets (groups FROM_DATA). All other simulated processes are subtracted from the
sideband (they enter with a minus sign, whether their failing object is a real lepton or a jet), and keep their own misidentified leptons from
simulation. Reason: F depends on the kind of jet. In simulation, F measured in QCD predicts the misidentified objects of W+jets wrongly (electrons too many
by a factor 3, taus too few by a factor 1.9; scripts/fake_fit.py closure), so it is used only for the kind of event it was measured in.
In the simulated classes, events with a selected lepton that is not real are marked (bit 17 of the small key); for the groups FROM_DATA these
rows are left out when the prediction from data is used (mis/store.py: model="data").
BLINDING: only the promoted copies of an event are ever filled. The class an event really belongs to is never written for collision data.
Not covered: photons, boosted taus, leptons in low-mass pairs, and classes without an isolated lepton or tau."""
import numpy as np, numba as nb, awkward as ak
from .weights import C_MU, C_EL, C_TAU
FROM_DATA = ("QCD", "GJets", "DiPhoton"); MAXF = 4; KINDS = ("mu", "el", "tau"); COLL = (C_MU, C_EL, C_TAU); FLAGCOL = (7, 7, 6); MATS = (0, 1, 4)       # column of the matrix that makes the object selected; position of the matrix in the tuple
REAL = {"mu": (1, 15), "el": (1, 15, 22), "tau": (1, 2, 3, 4, 5)}

def real_flags(ev):
    """Per collection: is the object a real prompt lepton (or tau decay product)? (NanoAOD genPartFlav)"""
    return {k: np.isin(ak.to_numpy(ak.flatten(ev[n].genPartFlav)).astype(int), REAL[k]) for k, n in zip(KINDS, ("Muon", "Electron", "Tau"))}

@nb.njit(cache=True)
def _take(off, m, r):
    """Rows of the events r (repeats allowed) of a flattened matrix; also the original position of every row."""
    n = 0
    for e in r: n += off[e + 1] - off[e]
    o = np.zeros(len(r) + 1, np.int64); out = np.empty((n, m.shape[1])); k = 0
    for i in range(len(r)):
        for j in range(off[r[i]], off[r[i] + 1]): out[k] = m[j]; k += 1
        o[i + 1] = k
    return o, out

def subsets(mats, fails, use=None):
    """List of (event, [(kind, position)...]) as arrays: event number, up to two promoted objects (kind, position in the collection; -1: none)."""
    ne = len(mats[0][0]) - 1; E, K, P, T = [], [], [], []
    for k, kind in enumerate(KINDS):
        off, m = mats[MATS[k]]; j = np.nonzero(fails[kind])[0]
        if len(j): E.append(np.searchsorted(off, j, side="right") - 1); K.append(np.full(len(j), k)); P.append(j); T.append(m[j, 0])
    z = np.zeros((0, 2), np.int64)
    if not E: return np.zeros(0, np.int64), z, z
    E, K, P, T = map(np.concatenate, (E, K, P, T)); o = np.lexsort((-T, E)); E, K, P = E[o], K[o], P[o]
    if use is not None: q = use[E]; E, K, P = E[q], K[q], P[q]
    first = np.searchsorted(E, E, side="left"); q = np.arange(len(E)) - first < MAXF; E, K, P = E[q], K[q], P[q]
    a, b = [np.arange(len(E))], [np.full(len(E), -1)]
    for d in range(1, MAXF):                                      # pairs of failing objects of the same event
        i = np.arange(len(E) - d) if len(E) > d else np.zeros(0, np.int64); i = i[E[i] == E[i + d]] if len(i) else i; a.append(i); b.append(i + d)
    a, b = np.concatenate(a), np.concatenate(b); two = b >= 0; return E[a], np.stack([K[a], np.where(two, K[b], -1)], 1), np.stack([P[a], np.where(two, P[b], -1)], 1)

def promote(mats, ev, kind, pos):
    """Matrices of the virtual events: event ev[i] with the objects (kind[i], pos[i]) switched to selected."""
    out = [_take(o, np.ascontiguousarray(m), ev) for o, m in mats[:8]]; new = np.full(kind.shape, -1, np.int64)
    for c in range(2):
        for k in range(3):
            q = np.nonzero(kind[:, c] == k)[0]
            if len(q): o0 = mats[MATS[k]][0]; o, m = out[MATS[k]]; j = o[q] + pos[q, c] - o0[ev[q]]; m[j, FLAGCOL[k]] = 1.0; new[q, c] = j
    return tuple(out) + (mats[8][ev], mats[9]), new

def survived(kind, new, off, coll, src):
    """True where every promoted object is among the selected objects after the overlap removal."""
    ok = np.ones(len(kind), bool); en = np.repeat(np.arange(len(kind)), np.diff(off))
    for c in range(2):
        q = kind[:, c] >= 0; want = np.where(q, np.array(COLL)[np.maximum(kind[:, c], 0)], -1); hit = np.zeros(len(kind), bool); m = (coll == want[en]) & (src == new[en, c]); hit[en[m]] = True; ok &= hit | ~q
    return ok

def factor(C, kind, pt, eta, needed):
    """F for each promoted object; needed: the object itself had to fire the trigger."""
    f = np.ones(len(kind))
    for k, name in enumerate(KINDS):
        for t in (False, True):
            m = (kind == k) & (needed == t)
            if not m.any(): continue
            d = C["fakes"].get(name + "_trig" if t and name + "_trig" in C["fakes"] else name)
            if d is None: f[m] = 0.0; continue
            i = np.clip(np.digitize(pt[m], d["pt"]) - 1, 0, len(d["pt"]) - 2); j = np.clip(np.digitize(np.abs(eta[m]), d["eta"]) - 1, 0, len(d["eta"]) - 2); f[m] = np.array(d["F"])[j, i]
    return f
