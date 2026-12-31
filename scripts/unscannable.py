"""List the triggered exclusive classes whose simulation is too small to scan: no region in any histogram with a statistical uncertainty below 30%."""
import sys, json, gzip, numpy as np; sys.path.insert(0, ".")
import multiprocessing as mp
from mis.store import Store
from mis import scan_region as R
O = sys.argv[1]; S = Store(O); I = S.index
def one(i):
    out = []; y = 0.0
    for v in ("ST", "M", "MET"):
        h = S.hist(int(i), v, trig=1)
        if h is None: continue
        B = np.maximum(h[2].sum(0), 0); V = h[3].sum(0); y = max(y, float(B.sum())); out.append((v, len(R.regions(B, V, np.zeros((1, len(B))), 3 if v != "M" else 1, 0.1, R.MAXMC)[0]) > 0))
    return int(i), y, out
r = {}; f = gzip.open(".cache/unscannable.txt.gz", "wt"); f.write("# layer | expected triggered events at 59.7/fb | histograms that cannot be scanned | class\n")
for l, n in ((2, "ungrouped"), (3, "grouped")):
    q = np.nonzero((I["layer"] == l) & (I["y"] >= 1))[0]; q = q[np.argsort(S.ipart[q], kind="stable")]
    with mp.get_context("fork").Pool(5) as P: X = P.map(one, q, chunksize=200)
    X = [x for x in X if x[1] >= 1]; h = [b for x in X for _, b in x[2]]; none = [x for x in X if not any(b for _, b in x[2])]; tot = sum(x[1] for x in X); r[n] = dict(classes=len(X), histograms=len(h), scannable=int(sum(h)), classes_none=len(none), yield_none=sum(x[1] for x in none) / tot); print(n, r[n], flush=True)
    for x in sorted(X, key=lambda x: -x[1]):
        b = [v for v, k in x[2] if not k]
        if b: f.write(f"{n} | {x[1]:.4g} | {','.join(b)} | {S.label(x[0])}\n")
json.dump(r, open(".cache/tests_unscannable.json", "w"))
