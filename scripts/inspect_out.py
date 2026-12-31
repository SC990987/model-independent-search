import sys, json, numpy as np; sys.path.insert(0, ".")
from mis.defs import *
z = np.load(sys.argv[1]); K, V = z["K"], z["V"]; s = K[:, 2]; var = (s >> np.uint64(11)) & np.uint64(3); grp = (s >> np.uint64(15)) & np.uint64(1); exc = (s >> np.uint64(16)) & np.uint64(1)
m = json.loads(str(z["meta"])); print("rows", len(K), "npz MB", round(__import__("os").path.getsize(sys.argv[1]) / 1e6, 1))
for g in (0, 1):
    for e in (0, 1):
        k = (grp == g) & (exc == e); c = np.unique(K[k][:, :2], axis=0); print("grouped" if g else "raw", "exclusive" if e else "inclusive", "rows", k.sum(), "combinations", len(c))
k = (var == 3) & (grp == 1); o = np.argsort(-V[k, 0])[:14]; tot = V[k, 0].sum(); print("top exclusive classes (grouped):"); [print("  %5.2f%%  %s" % (100 * V[k][i, 0] / tot, label(K[k][i, 0], K[k][i, 1]))) for i in o]
print("exclusive yield check: sum of classes / kept weight, raw and grouped:", [round(V[(var == 3) & (grp == g), 0].sum() / m["sumw_kept"], 6) for g in (0, 1)])
print("TAU gen,found,selected,real:", z["TAU"]); print("limits:", m["limits"]); print("drops:", {k: int(v) for k, v in m["drop"].items() if v})
print("%-12s %8s %6s %7s %7s | %8s %7s %7s" % ("truth", "real", "accept", "reco'd", "correct", "labelled", "right", "purity"))
T, L = z["TRn"], z["LAn"]
for i in range(NC):
    if T[i, 0] or L[i, 0]: print("%-12s %8d %6d %7d %7d | %8d %7d %7.3f" % (HYP[i], *T[i, :4], L[i, 0], L[i, 1], L[i, 1] / max(L[i, 0], 1)))
