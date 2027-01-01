"""Which finder covers which triggered class (rule of 2026-12-30), and which classes nothing covers.   python scripts/finder_plan.py STORE
Finder 1 (region scan): exclusive-class histograms in which no simulated event stands for more than WTRUST real ones and at least one region has a
statistical uncertainty of the simulation below 30%. Finder 2 (peak on a smooth fit): the mass of the same objects, ungrouped and inclusive, if all are
visible and at least 100 pseudo-data events are available. The list goes to .cache/uncovered.txt.gz."""
import sys, json, gzip, numpy as np; sys.path.insert(0, ".")
import multiprocessing as mp
from mis.store import Store
from mis import scan_region as R
from mis.scan import WTRUST, heaviest, thinned
from mis.resolution import width
O = sys.argv[1]; S = Store(O); I = S.index
def one(i):
    y = 0.0; n = 0; ok = 0; light = 0; scannable = 0; wm = 0.0
    for v in ("ST", "M", "MET"):
        h = S.hist(int(i), v, trig=1, by="sample")
        if h is None: continue
        B = np.maximum(h[2].sum(0), 0); V = h[3].sum(0); w = heaviest(h[3], S.wevent); y = max(y, float(B.sum())); wm = max(wm, w); n += 1
        s = len(R.regions(B, V, np.zeros((1, len(B))), 3 if v != "M" else 1, 0.1, R.MAXMC)[0]) > 0; scannable += s; light += w <= WTRUST; ok += s and w <= WTRUST
    return int(i), y, wm, n, scannable, light, ok
def peak(i):
    if not np.isfinite(width(I["a"][i])): return int(i), False
    h = S.hist(int(i), "M", trig=1, by="sample")
    if h is None: return int(i), False
    m = h[2].sum(1) > 0; return int(i), bool(m.any()) and thinned(np.maximum(h[2][m], 0), h[3][m], np.random.default_rng(1))[0].sum() >= 100
r = {}; f = gzip.open(".cache/uncovered.txt.gz", "wt"); f.write("# layer | expected triggered events at 59.7/fb | real events per heaviest simulated event | class: covered by neither finder\n")
srt = lambda q: q[np.argsort(S.ipart[q], kind="stable")]
with mp.get_context("fork").Pool(5) as P: pk = {int(I["a"][i]) for i, k in P.map(peak, srt(np.nonzero((I["layer"] == 0) & (I["y"] >= 100))[0]), chunksize=200) if k}
r["finder 2 spectra"] = len(pk)
for l, name in ((2, "ungrouped"), (3, "grouped")):
    with mp.get_context("fork").Pool(5) as P: X = [x for x in P.map(one, srt(np.nonzero((I["layer"] == l) & (I["y"] >= 1))[0]), chunksize=200) if x[1] >= 1]
    tot = sum(x[1] for x in X); c1 = [x for x in X if x[6]]; c2 = [x for x in X if not x[6] and l == 2 and int(I["a"][x[0]]) in pk]; no = [x for x in X if not x[6] and not (l == 2 and int(I["a"][x[0]]) in pk)]
    r[name] = dict(classes=len(X), histograms=sum(x[3] for x in X), scannable=sum(x[4] for x in X), light=sum(x[5] for x in X), trusted=sum(x[6] for x in X), classes_finder1=len(c1), classes_only_finder2=len(c2), classes_none=len(no), events_finder1=sum(x[1] for x in c1) / tot, events_only_finder2=sum(x[1] for x in c2) / tot, events_none=sum(x[1] for x in no) / tot)
    print(name, r[name], flush=True)
    for x in sorted(no, key=lambda x: -x[1]): f.write(f"{name} | {x[1]:.4g} | {x[2]:.3g} | {S.label(x[0])}\n")
f.close(); json.dump(r, open(".cache/tests_finder_plan.json", "w"), indent=1); print(r["finder 2 spectra"], "spectra for finder 2")
