"""What the strict region scan (finder 1, complete floor, QCD from data) can look at in a real search: all of the simulation as background, triggered events.
  python scripts/strict_cover.py STORE [processes]     writes .cache/tests_strict_cover.json
A histogram counts if at least one region passes the 30% limit on the statistical uncertainty. Yields are expectations (simulation and the prediction from the sideband);
the search classes of collision data are not in the store. "without X": the same if the zero-event limit of process X were negligible; it names the next obstacle."""
import sys, json, numpy as np; sys.path.insert(0, ".")
import multiprocessing as mp
from mis.store import Store, LAYER
from mis import scan_region as R
S = Store(sys.argv[1]); I = S.index; M = S.in_model("data"); P = np.array(S.proc)[S.s2p]; W2 = (R.ZERO * S.wevent) ** 2; top = sorted({p for p in P[M]}, key=lambda p: -W2[M & (P == p)].sum())[:6]; CASES = [()] + [(p,) for p in top[:3]] + [tuple(top[:k]) for k in (2, 3, 4, 6)]
def one(i):
    out = np.zeros(len(CASES), int); y = 0.0; n = 0
    for v in ("ST", "M", "MET"):
        h = S.hist(int(i), v, trig=1, by="sample", model="data")
        if h is None: continue
        W, V = h[2], h[3]; y = max(y, float(W.sum())); n += 1; on = V.sum(1) > 0
        if not on.any(): continue
        t = W[on].sum(1); wz = S.wevent[on]; w = np.where(t > 0, V[on].sum(1) / np.where(t > 0, t, 1.0), wz)
        for c, gone in enumerate(CASES):
            z = wz * ~np.isin(P[on], gone); ab = M & ~on & ~np.isin(P, gone); out[c] += len(R.regions_s(np.ascontiguousarray(W[on] / w[:, None]), w, np.zeros((1, W.shape[1])), 1.0, 1 if v == "M" else 3, 0.1, R.MAXMC, float(W2[ab].sum()), np.ascontiguousarray(V[on]), z)[0]) > 0
    return y, n, out
res = dict(cases=[" + ".join(c) for c in CASES], heaviest={p: float(S.wevent[M & (P == p)].max()) for p in top})
for l, name in (("raw_excl", "ungrouped"), ("grouped_excl", "grouped")):
    q = np.nonzero((I["layer"] == LAYER[l]) & (I["y"] >= 1))[0]; q = np.array([i for i in q if S.covered(int(i))]); q = q[np.argsort(S.ipart[q], kind="stable")]
    with mp.get_context("fork").Pool(int(sys.argv[2]) if len(sys.argv) > 2 else 4) as p: X = [x for x in p.map(one, q, chunksize=100) if x[0] >= 1]
    y = np.array([x[0] for x in X]); n = np.array([x[1] for x in X]); A = np.array([x[2] for x in X]); res[name] = dict(classes=len(X), histograms=int(n.sum()), scannable=A.sum(0).tolist(), classes_scannable=(A > 0).sum(0).tolist(), events=[float(y[A[:, c] > 0].sum() / y.sum()) for c in range(len(CASES))])
    print(f"{name}: {len(X)} classes described by the prediction with at least one expected event, {n.sum()} histograms")
    for c, g in enumerate(CASES): print(f"   {('without ' + ' + '.join(g)) if g else 'as it is':75s} {A[:, c].sum():7d} histograms, {(A[:, c] > 0).sum():6d} classes, {100 * res[name]['events'][c]:.2f}% of the events")
print("real events per simulated event, heaviest sample:", {p: round(v, 1) for p, v in res["heaviest"].items()}); json.dump(res, open(".cache/tests_strict_cover.json", "w"), indent=1)
