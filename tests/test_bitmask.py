"""Bitmask test: for several thousand real events, compare the bit-operation combination lists with brute-force enumeration
that works directly on the object lists (itertools, no bitmasks), and check the subset test and the class bookkeeping."""
import sys, itertools, collections, json, numpy as np; sys.path.insert(0, ".")
from mis import objects, reader, combos; from mis.config import load; from mis.defs import *
U = np.uint64; C = load(); S = reader.samples(); res = {}
for name in sys.argv[2:]:
    ev = next(reader.chunks(S[name]["files"][0], 0, int(sys.argv[1]), int(sys.argv[1])))[3]
    off, typ, X, iso = objects.build(*objects.prepare(ev, C), np.zeros(objects.ND)); bad = ncomb = nsub = badsub = sat = 0; rng = np.random.default_rng(3); masks = []
    for i in range(len(ev)):
        t = np.array([SEM + a if q == 0 and a <= MP else a for a, q in zip(typ[off[i]:off[i + 1]], iso[off[i]:off[i + 1]])], int); cnt = collections.Counter(t.tolist()); sat += any(v > BMAX[k] for k, v in cnt.items()); cnt = {k: min(v, int(BMAX[k])) for k, v in cnt.items()}
        objs = [(k, n) for k, v in cnt.items() for n in range(v)]                        # brute force: subsets of actual objects
        if len(objs) <= 12: bf = {tuple(sorted(x[0] for x in sub)) for r in range(1, len(objs) + 1) for sub in itertools.combinations(objs, r)}
        else: bf = {tuple(sorted(itertools.chain(*[[k] * c for k, c in zip(cnt, cs)]))) for cs in itertools.product(*[range(v + 1) for v in cnt.values()])} - {()}
        E = combos.base_mask(typ, iso, off[i], off[i + 1], np.zeros(objects.ND)); L = combos.list_combos(E); masks.append(E)
        bw = {tuple(k for k, c in enumerate(unpack(m)) for _ in range(c)) for m in L}
        bad += (bw != bf) or (len(L) != len(bf)); ncomb += len(L)
    for a, b in rng.integers(0, len(masks), (20000, 2)):                                    # "is b contained in a" vs explicit counts
        nsub += 1; badsub += bool(combos.contains(masks[a], masks[b])) != all(x >= y for x, y in zip(unpack(masks[a]), unpack(masks[b])))
    res[name] = dict(events=len(ev), combinations=ncomb, events_with_mismatch=int(bad), subset_tests=nsub, subset_mismatches=int(badsub), saturated_events=int(sat)); print(name[:45], res[name])
json.dump(res, open(".cache/tests_bitmask.json", "w"), indent=1); print("PASS" if all(r["events_with_mismatch"] == 0 and r["subset_mismatches"] == 0 for r in res.values()) else "FAIL")
