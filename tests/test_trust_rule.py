"""Does the weight rule (finder 1 is trusted where no simulated background event stands for more than WTRUST real ones) select histograms without false alarms?
Null-test histograms that pass the rule, split by the heaviest event in  (a) the pseudo-data half: not knowable in a real search, isolates the cause;
(b) the background half of the same objects + anything: knowable;  (c) the background half of the same class without the trigger: knowable.   python tests/test_trust_rule.py STORE"""
import json, sys, numpy as np; sys.path.insert(0, ".")
import multiprocessing as mp
from mis.store import Store
from mis.scan import WTRUST
S = Store(sys.argv[1]); I = S.index; key = {(int(l), int(a), int(b)): i for i, (l, a, b) in enumerate(zip(I["layer"], I["a"], I["b"])) if l in (0, 1)}
def heavy(h):
    if h is None: return 0.0
    m = h[3].sum(1) > 0; return float(2 * S.wevent[m].max()) if m.any() else 0.0      # what one event of the heaviest sample present stands for when one half stands for all events
    # (until the audit: 2 * sum w2 / sum w of a half that Store.hist had already scaled by two, so every weight was doubled, and inflated further by negative weights)
def one(a):
    i, v = a; j = key.get((int(I["layer"][i]) - 2, int(I["a"][i]), int(I["b"][i])))
    return heavy(S.hist(i, v, half=0, trig=1, by="sample")), heavy(S.hist(j, v, half=1, trig=1, by="sample")) if j is not None else np.nan, heavy(S.hist(i, v, half=1, by="sample"))
out = {}
for m in ("nullt", "nullst"):
    D = json.load(open(f".cache/tests_scan_{m}_0.json"))
    for k in ("raw_excl stat", "grouped_excl stat"):
        s = [a for a in D[k] if a["scanned"] and a["trusted"]]; bad = np.array([a["p_global"] < .05 for a in s])
        with mp.get_context("fork").Pool(4) as P: r = np.array(P.map(one, [(a["i"], a["var"]) for a in s], chunksize=8))
        o = out[f"{m} {k}"] = dict(trusted=[int(bad.sum()), len(bad)])
        for c, n in enumerate(("pseudo-data half", "same objects + anything", "without trigger")):
            for t, q in (("light", r[:, c] <= WTRUST), ("heavy", r[:, c] > WTRUST)): o[f"{n}, {t}"] = [int(bad[q].sum()), int(q.sum())]
        print(m, k, "| histograms with global p<0.05 / all:", "; ".join(f"{a} {b[0]}/{b[1]}" for a, b in o.items()), flush=True)
json.dump(out, open(".cache/tests_trust_rule.json", "w"), indent=1)
