"""Null test split by the largest event weight in the histogram (either half): is the failure caused by simulated events that stand for many real ones?"""
import sys, json, numpy as np; sys.path.insert(0, ".")
import multiprocessing as mp
from mis.store import Store
O = sys.argv[1]; S = Store(O); edges = [0, 1, 3, 10, 100, 1000, 1e9]; out = {}
def wmax(a):
    i, v, tr = a; h = S.hist(i, v, trig=tr, by="sample"); m = h[3].sum(1) > 0; return float(S.wevent[m].max()), float(h[2].sum())      # weight of one event of the heaviest sample present (not sum w2 / sum w: wrong with negative weights)
for m, tr in (("nullt", 1), ("nullst", 1)):
    D = json.load(open(f".cache/tests_scan_{m}_0.json"))
    for k in ("raw_excl stat", "grouped_excl stat", "raw_excl syst", "grouped_excl syst"):
        s = sorted([a for a in D[k] if a["scanned"]], key=lambda a: S.ipart[a["i"]]); S._rows.clear()
        with mp.get_context("fork").Pool(4) as P: w = np.array(P.map(wmax, [(a["i"], a["var"], tr) for a in s], chunksize=50))[:, 0]
        p = np.array([a["p_global"] for a in s]); r = []
        for lo, hi in zip(edges[:-1], edges[1:]):
            q = (w >= lo) & (w < hi)
            if q.sum(): r.append(dict(lo=lo, hi=hi, n=int(q.sum()), f05=float((p[q] < .05).mean()), f01=float((p[q] < .01).mean()), f3s=float((p[q] < .00135).mean())))
        out[f"{m} {k}"] = r; print(m, k, " | ".join(f"w {x['lo']:g}-{x['hi']:g}: n={x['n']} <.05 {x['f05']:.3f} <.01 {x['f01']:.3f}" for x in r), flush=True)
json.dump(out, open(".cache/tests_null_by_weight.json", "w"), indent=1)
