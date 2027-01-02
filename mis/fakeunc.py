"""Uncertainty of the prediction from the collision data sideband that comes from the measured factors F themselves (mis/fakes.py), for every class and every factor.

  python -m mis.fakeunc STORE DATADIR SIMDIR [PROCESSES]      writes STORE/fakeunc.npy and STORE/fakeunc.json

The jobs write, next to the predicted yields, one row per exclusive class, 10% bin and factor: the shift of the predicted yield when this factor is one standard deviation larger (tables KF, VF; the
number of the factor is in the bits from fakes.FBIT on). The prediction is data minus real leptons taken from simulation, and the same factor multiplies both, so
    shift(class, bin, factor) = shift of the data (DATADIR: all collision data sets)  +  subtraction(class, bin; complete, from the STORE; negative)  x  share(class, factor).
share = shift of the simulated rows / their yield, summed over the bins of the class, from SIMDIR: a few files of the samples that make up most of the subtraction. They are not used for the size of
the subtraction, because one of their events can stand for a thousand real ones. Where they hold fewer than NMIN effective events of the class, the share of the data in the same class is used, and where the data
have none either, the share of all classes together. Different factors are independent measurements: the scan adds their shifts in quadrature (mis/scan.py: fake_shifts), on top of the flat uncertainty of
the method (closure_unc). Only classes that the prediction covers (Store.covered) are written. Factors below SMALL of the largest one of a class and variable are added in quadrature and written as
number REST."""
import sys, json, glob, multiprocessing as mp
import numpy as np
from .merge import norms, NP
from .fakes import FBIT, factor_table
FU = np.dtype([("i", "i4"), ("var", "u1"), ("bin", "u1"), ("f", "u1"), ("v", "f8")]); NMIN = 10.0; SMALL = 0.01; REST = 255; BLOCK = 200_000; U = np.uint64

def reduce(r, cols, vals):
    """Sorted by cols and added up."""
    if not len(r): return r
    r = r[np.lexsort([r[c] for c in cols[::-1]])]; new = np.ones(len(r), bool); new[1:] = np.any([r[c][1:] != r[c][:-1] for c in cols], 0); st = np.nonzero(new)[0]; q = r[st].copy()
    for v in vals: q[v] = np.add.reduceat(r[v], st)
    return q

NOM = np.dtype([("i", "i4"), ("var", "u1"), ("bin", "u1"), ("d", "f8"), ("s", "f8"), ("s2", "f8")])      # prediction: data, subtraction, variance of the subtraction
def store_part(a):
    """Predicted yields of one partition of the store in 10% bins: triggered events, exclusive classes."""
    path, k, first, data = a; I = np.load(f"{path}/index_{k}.npy"); R = np.load(f"{path}/rows_{k}.npy", mmap_mode="r"); out = []
    for lo in range(0, len(I), 20000):
        J = I[lo:lo + 20000]; r = R[J["i0"][0]:J["i1"][-1]]; s = r["s"]; m = (s >> 14 & 1 == 1) & (s >> 16 & 1 == 1) & (s >> 18 & 1 == 1) & (s >> 11 & 3 != 3); at = np.nonzero(m)[0]
        if not len(at): continue
        q = np.zeros(len(at), NOM); s = s[at]; q["i"] = first + lo + np.searchsorted(J["i0"] - J["i0"][0], at, side="right") - 1; q["var"] = s >> 11 & 3; q["bin"] = (s & 2047) // 10; w = r["W"][at]; d = r["p"][at] == data
        q["d"] = np.where(d, w, 0); q["s"] = np.where(d, 0, w); q["s2"] = np.where(d, 0, r["V"][at]); out.append(reduce(q, ("i", "var", "bin"), ("d", "s", "s2")))
    return np.concatenate(out) if out else np.zeros(0, NOM)

def outputs(S, d, L, data, good=None):
    """Shifts and predicted yields of the outputs in a directory, normalised, with the class as its place in the index of the store. good: which combinations of the store to keep."""
    key = np.dtype([("a", "u8"), ("b", "u8"), ("l", "u1")]); I = S.index; A = np.zeros(len(I), key); A["a"], A["b"], A["l"] = I["a"], I["b"], I["layer"]; o = np.argsort(A); A = A[o]; R = []; N = []; info = {}
    def where(K): q = np.zeros(len(K), key); q["a"], q["b"], q["l"] = K[:, 0], K[:, 1], (K[:, 2] >> U(15)) & U(3); at = np.minimum(np.searchsorted(A, q), len(A) - 1); return o[at], A[at] == q
    for f, n in norms(d).items():
        z = np.load(f); m = json.loads(str(z["meta"])); assert [list(x) for x in m["factors"]] == [list(x) for x in L], ("other factors than in config/fakes_2018.json", f); assert (n["process"] == "NONPROMPT") == data, f
        if n["norm"] is None: continue
        K, V = z["KF"], z["VF"][:, 0] * n["norm"]; i, ok = where(K); s = K[ok, 2]; r = np.zeros(len(s), FU); r["i"], r["var"], r["bin"], r["f"], r["v"] = i[ok], (s >> U(11)) & U(3), (s & U(2047)) // U(10), s >> U(FBIT), V[ok]; R.append(r[(r["var"] != 3) & (True if good is None else good[r["i"]])])
        k = n["sample"] + (n["select"] and "_" + n["select"]); x = info.setdefault(k, dict(events=0, shifts=0, shifts_of_classes_not_in_the_store=0, norm=n["norm"])); x["events"] += m["events"]; x["shifts"] += len(K); x["shifts_of_classes_not_in_the_store"] += int((~ok).sum())
        if not data:
            K, V = z["K"], z["V"]; s = K[:, 2]; t = np.nonzero((s >> U(14)) & (s >> U(16)) & (s >> U(18)) & U(1))[0]; K, V = K[t], V[t]; i, ok = where(K); s = K[ok, 2]; q = np.zeros(len(s), NOM); q["i"], q["var"], q["bin"], q["s"], q["s2"] = i[ok], (s >> U(11)) & U(3), (s & U(2047)) // U(10), V[ok, 0] * n["norm"], V[ok, 1] * n["norm"] ** 2; N.append(q[q["var"] != 3])
    return reduce(np.concatenate(R), ("i", "var", "bin", "f"), ("v",)), reduce(np.concatenate(N), ("i", "var", "bin"), ("d", "s", "s2")) if N else None, info

def expand(g, G):
    """Every row with group g[j] against every row of the sorted list of groups G: two index arrays."""
    a = np.searchsorted(G, g); n = np.searchsorted(G, g, side="right") - a; j = np.repeat(np.arange(len(g)), n); return j, np.arange(len(j)) - np.repeat(np.cumsum(n) - n, n) + np.repeat(a, n)

def shares(T, t, yield_, ok):
    """Share of every factor per class and variable: list sorted by group (g, f, v). T: shifts per bin, t: yields per bin (column yield_), ok(group rows) -> which groups are good enough."""
    gt = group(t); u, inv = np.unique(gt, return_inverse=True); y = np.bincount(inv, t[yield_]); good = ok(y, np.bincount(inv, t["s2"])); q = np.zeros(len(T), [("g", "i8"), ("f", "u1"), ("v", "f8")]); q["g"], q["f"], q["v"] = group(T), T["f"], T["v"]; q = reduce(q, ("g", "f"), ("v",))
    at = np.minimum(np.searchsorted(u, q["g"]), len(u) - 1); m = (u[at] == q["g"]) & good[at]; q = q[m]; q["v"] /= y[at[m]]; return q
def group(x): return x["i"].astype(np.int64) * 4 + x["var"]

def sources(D, nom, T, t, nf):
    """Shares from the partial simulated samples, shares from the data, shares of all classes together."""
    return [shares(T, t, "s", lambda y, v: (y < 0) & (y * y >= NMIN * v)), shares(D, nom, "d", lambda y, v: y > 0)], np.bincount(T["f"], T["v"], minlength=nf) / t["s"].sum()

def compose(D, nom, Q, pooled):
    """Shifts of data minus subtraction. D: shifts of the data; nom: yields of the store; Q, pooled: from sources(). Also: size of the subtraction treated with each source, and the groups with pooled shares."""
    sub = nom[nom["s"] != 0]; g = group(sub); left = np.ones(len(sub), bool); out = [D]; used = []; nf = len(pooled)
    for q in Q:
        k = np.nonzero(left)[0]; j, m = expand(g[k], q["g"]); r = np.zeros(len(j), FU); k = k[j]
        for c in ("i", "var", "bin"): r[c] = sub[c][k]
        r["f"] = q["f"][m]; r["v"] = sub["s"][k] * q["v"][m]; out.append(r); done = np.unique(k); used.append(float(np.abs(sub["s"][done]).sum())); left[done] = False
    k = np.repeat(np.nonzero(left)[0], nf); r = np.zeros(len(k), FU)
    for c in ("i", "var", "bin"): r[c] = sub[c][k]
    r["f"] = np.tile(np.arange(nf), int(left.sum())); r["v"] = sub["s"][k] * pooled[r["f"]]; out.append(r); used.append(float(np.abs(sub["s"][left]).sum())); q = reduce(np.concatenate(out), ("i", "var", "bin", "f"), ("v",)); return q[q["v"] != 0], used, np.unique(g[left])

def lump(q):
    """Factors whose summed absolute shift is below SMALL of the largest one of the class and variable: quadratic sum per bin, as number REST."""
    k = group(q) * 256 + q["f"]; u, inv = np.unique(k, return_inverse=True); a = np.bincount(inv, np.abs(q["v"])); g, j = np.unique(u // 256, return_inverse=True); top = np.zeros(len(g)); np.maximum.at(top, j, a); small = (a < SMALL * top[j])[inv]
    r = q[small].copy(); r["v"] = r["v"] ** 2; r["f"] = REST; r = reduce(r, ("i", "var", "bin"), ("v",)); r["v"] = np.sqrt(r["v"]); r = np.concatenate([q[~small], r]); return r[np.lexsort((r["f"], r["bin"], r["var"], r["i"]))]

def build(store, data, sim, np_=3):
    S = store; L = factor_table(json.load(open("config/fakes_2018.json")))[1]; n = np.bincount(S.ipart, minlength=NP); first = np.cumsum(n) - n; job = [(S.path, k, int(first[k]), S.samples.index("NONPROMPT")) for k in range(NP)]; say = lambda *a: print(*a, flush=True)
    with mp.get_context("spawn").Pool(np_) as P: nom = np.concatenate(P.map(store_part, job, chunksize=1))
    good = np.zeros(len(S.index), bool); c = np.unique(nom["i"]); good[c] = [S.covered(int(i)) for i in c]; nom = nom[good[nom["i"]]]; say(len(c), "classes with a prediction,", int(good.sum()), "of them covered,", len(nom), "bins")
    T, t, more = outputs(S, sim, L, False); D, _, info = outputs(S, data, L, True, good); say(len(D), "shifts of the data,", len(T), "of the simulated samples"); Q, pooled = sources(D, nom, T, t, len(L)); del T, t; out = []; used = np.zeros(3); chk = []; lo = 0
    while lo < len(nom):                 # blocks of whole classes: every bin is paired with every factor of its class
        i1 = nom["i"][min(lo + BLOCK, len(nom) - 1)]; hi = np.searchsorted(nom["i"], i1, side="left"); hi = len(nom) if lo + BLOCK >= len(nom) else hi if hi > lo else np.searchsorted(nom["i"], i1, side="right"); b = nom[lo:hi]; d = D[np.searchsorted(D["i"], b["i"][0]):np.searchsorted(D["i"], b["i"][-1], side="right")]
        g0, g1 = group(b[:1])[0], group(b[-1:])[0]; q, u, pool = compose(d, b, [x[np.searchsorted(x["g"], g0):np.searchsorted(x["g"], g1, side="right")] for x in Q], pooled); used += u; chk.append(selfcheck(S, q, b[~np.isin(group(b), pool)], L)); out.append(lump(q)); lo = hi
    q = np.concatenate(out); np.save(f"{S.path}/fakeunc.npy", q); tot = used.sum() or 1.0; big = [c["largest_difference"] for c in chk if c["largest_difference"] is not None]
    d = dict(factors=L, samples={**info, **more}, subtraction_by_source_of_the_shares=dict(partial_samples=used[0] / tot, data_of_the_class=used[1] / tot, all_classes=used[2] / tot), selfcheck=dict(classes=sum(c["classes"] for c in chk), bins=sum(c["bins"] for c in chk), largest_difference=max(big) if big else None))
    json.dump(d, open(f"{S.path}/fakeunc.json", "w"), indent=1); return q, d

def selfcheck(S, q, nom, L):
    """Where a class has one isolated electron, muon or tau and no compound label, every predicted event has one promoted object: the shifts divided by the relative uncertainties must add up to the
    predicted yield in every bin (nom: only classes with shares of their own; the shares of all classes together are an average and do not add up exactly). Returns the number of bins and the largest difference, as a fraction of the sum of the absolute yields of the class."""
    from .defs import unpack, EM, EP, MM, MP, TM, TP
    I = S.index; A = np.array([np.array(unpack(a))[[EM, EP, MM, MP, TM, TP]].sum() if not b else 99 for a, b in zip(I["a"][np.unique(nom["i"])], I["b"][np.unique(nom["i"])])]); one = np.unique(nom["i"])[A == 1]; u = np.array([x[2] for x in L]); a = q[np.isin(q["i"], one) & np.isin(group(q), np.unique(group(nom)))]; b = nom[np.isin(nom["i"], one)]
    key = lambda x: (x["i"].astype(np.int64) * 4 + x["var"]) * 256 + x["bin"]; k, inv = np.unique(np.concatenate([key(a), key(b)]), return_inverse=True); d = np.bincount(inv, np.concatenate([a["v"] / u[a["f"]], -(b["d"] + b["s"])]), minlength=len(k)); g, j = np.unique(k // 256, return_inverse=True); y = np.zeros(len(g)); np.add.at(y, np.searchsorted(g, key(b) // 256), np.abs(b["d"]) + np.abs(b["s"]))
    return dict(classes=len(one), bins=len(k), largest_difference=float((np.abs(d) / np.maximum(y[j], 1e-300)).max()) if len(k) else None)

if __name__ == "__main__":
    from .store import Store
    q, d = build(Store(sys.argv[1]), sys.argv[2], sys.argv[3], int(sys.argv[4]) if len(sys.argv) > 4 else 3); print(f"{len(q)} rows, {len(np.unique(q['i']))} classes, {len(np.unique(q['f']))} factors"); print("subtraction by source of the shares:", {k: round(v, 4) for k, v in d["subtraction_by_source_of_the_shares"].items()})
    [print("  ", k, v) for k, v in d["samples"].items()]; print("self-check (one promoted object per event):", d["selfcheck"])
