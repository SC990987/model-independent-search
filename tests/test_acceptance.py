"""mis/truth.py match(): acceptance flag and matching of the decay products, on invented decays.   python tests/test_acceptance.py
 1. The flag must say whether ALL decay products are inside the acceptance, whatever their order and whether or not they have a reconstructed partner.
 2. The mask of matched objects must equal a plain Python version of the matching rule (nearest free object of the right kind and charge within the cone, product by product)."""
import sys, json, numpy as np; sys.path.insert(0, ".")
from mis import truth as T
from mis.defs import *
rng = np.random.default_rng(5); CUT = {T.K_E: (5, 2.5), T.K_M: (3, 2.4), T.K_T: (20, 2.3), T.K_G: (20, 2.5), T.K_Q: (30, 2.5), T.K_B: (30, 2.5)}; CONE2 = {T.K_E: .01, T.K_M: .01, T.K_G: .01, T.K_T: .09, T.K_Q: .16, T.K_B: .16}
KINDS = {T.K_E: (EM, EP), T.K_M: (MM, MP), T.K_T: (TM, TP), T.K_G: (GA,), T.K_Q: (JL, JC), T.K_B: (JB,)}; CHARGED = (T.K_E, T.K_M, T.K_T); bad_acc = bad_mask = partial = 0; n = 40000; ins = 0
for it in range(n):
    nl = int(rng.integers(1, 5)); L = np.zeros((T.ML, 5)); obj = []
    for z in range(nl):
        k = list(CUT)[rng.integers(6)]; q = rng.choice([-1, 1]) if k in CHARGED else 0; pc, ec = CUT[k]; L[z] = (k, pc * rng.uniform(0.9, 8) if rng.random() < .8 else pc * rng.uniform(.2, 1), rng.uniform(-ec, ec) * (1.0 if rng.random() < .8 else 1.5), rng.uniform(-3.14, 3.14), q)
        if rng.random() < .75: obj.append((KINDS[k][0 if q <= 0 else 1] if k in CHARGED else KINDS[k][rng.integers(len(KINDS[k]))], L[z, 1], L[z, 2] + rng.normal(0, .05), L[z, 3] + rng.normal(0, .05), q))
    obj = [obj[i] for i in rng.permutation(len(obj))]; typ = np.array([o[0] for o in obj], np.int8); X = np.zeros((len(obj), 6)); 
    for i, o in enumerate(obj): X[i, 0:3] = o[1:4]; X[i, 4] = o[4]
    m, acc, _ = T.match(L, nl, typ, X, 0, len(obj)); want = all(L[z, 1] > CUT[int(L[z, 0])][0] and abs(L[z, 2]) < CUT[int(L[z, 0])][1] for z in range(nl)); bad_acc += bool(acc) != want; ins += want
    used = set()
    for z in range(nl):
        k = int(L[z, 0]); c = []
        for i, o in enumerate(obj):
            dp = (L[z, 3] - o[3] + np.pi) % (2 * np.pi) - np.pi; d = (L[z, 2] - o[2]) ** 2 + dp ** 2
            if i not in used and o[0] in KINDS[k] and not (k in CHARGED and o[4] * L[z, 4] < 0) and d < CONE2[k]: c.append((d, i))
        if not c: used = None; break
        used.add(min(c)[1])
    w = 0 if used is None else sum(1 << i for i in used); bad_mask += int(m) != w; partial += used is None
print(f"{n} invented decays ({ins} inside the acceptance, {partial} with a decay product that has no partner): wrong acceptance flag {bad_acc}, wrong mask {bad_mask}")
good = bad_acc == 0 and bad_mask == 0 and 0 < partial < n; json.dump(dict(n=n, bad_acc=bad_acc, bad_mask=bad_mask, unmatched=partial, ok=good), open(".cache/tests_acceptance.json", "w")); print("PASS" if good else "FAIL"); sys.exit(not good)
