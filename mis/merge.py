"""Merge the job outputs into one normalised store.

  python -m mis.merge split  --inp DIR --out DIR [--k i/n]    one job output -> rows sorted by partition (parallel over files; --part a:b: only these partitions)
  python -m mis.merge join   --out DIR --part a:b [--min 0.1] partitions -> normalised, pruned, sorted histogram store
  python -m mis.merge sum    --inp DIR --out DIR2 [--groups 8] [--only REGEX]
                             all outputs of one dataset (and Drell-Yan part) in DIR added into a few files in DIR2, in the same format.
                             For the scale-up: hundreds of outputs per dataset do not fit on local disk at once, so each batch is fetched,
                             summed, and its inputs removed before the next one. Everything downstream reads the summed files unchanged.
Yields are for the full luminosity of the year: weight * cross section * luminosity / (sum of generator weights over all files read of that
dataset and its extensions). Samples without a cross section are left out here (their truth counters are still used elsewhere).
Rows: base mask, compound mask, small key, sample index -> W (yield), V (MC variance), n (raw entries).
Systematics table (sys_<k>.npy; exclusive classes, triggered events, 10% bins): base mask, compound mask, small key, process index -> the columns of
weights.SYS as yields. The six scale columns are divided by the change of the sample's total cross section under the same variation, which is part of
the cross-section uncertainty; what is left is the change of shape and acceptance.
Collision data (only the sideband prediction, mis/fakes.py) enters as sample and process NONPROMPT, scaled by (events of the data set) / (events read);
rows with bit 18 of simulated samples are the subtraction of real leptons and belong to it as well (mis/store.py: model="data").
"""
import argparse, glob, json, os
import numpy as np
from .combos import LMIN, DL
from . import theory
from .weights import SYS, NSYS, WCOLS, SCALE9
NP = 48
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RT = np.dtype([("a", "u8"), ("b", "u8"), ("s", "u4"), ("p", "u2"), ("n", "f4"), ("W", "f8"), ("V", "f8")])

RS = np.dtype([("a", "u8"), ("b", "u8"), ("s", "u4"), ("p", "u2"), ("v", "f4", (NSYS,))]); SC0 = SYS.index("muR05_muF05")

def part(a, b):
    h = (a * np.uint64(0x9E3779B97F4A7C15)) ^ (b * np.uint64(0xBF58476D1CE4E5B9)); h ^= h >> np.uint64(31); return ((h * np.uint64(0x94D049BB133111EB)) >> np.uint64(40)) % np.uint64(NP)

def finite_theory(m):
    """Are the sums of the scale and PDF weights of an output numbers? One event with a broken weight spoils them (1 of 25 outputs of low-mass Drell-Yan). Such an
    output is left out of these sums only; they are used as ratios to the nominal sum of the same outputs, so nothing else changes."""
    return bool(np.isfinite(m.get("sum_scale", [0])).all() and np.isfinite(m.get("sum_pdf", [0])).all())

def norms(inp, year="2018"):
    """Per job output: process, factor to full-luminosity yield. Sum of weights is taken over a dataset together with its extensions."""
    S = json.load(open(f"{ROOT}/config/samples_{year}.json"))["samples"]; X = json.load(open(f"{ROOT}/config/xsec_{year}.json")); lumi = json.load(open(f"{ROOT}/config/year_{year}.json"))["lumi_fb"]
    lumi = lumi["value"] if isinstance(lumi, dict) else lumi; M = {}
    for f in sorted(glob.glob(f"{inp}/*.npz")): M[f] = json.loads(str(np.load(f)["meta"]))
    D = {f: m for f, m in M.items() if m.get("data")}; M = {f: m for f, m in M.items() if not m.get("data")}; tot = {}; tot2 = {}; nev = {}
    for m in M.values(): k = S[m["sample"]]["primary"] + m.get("select", ""); tot[k] = tot.get(k, 0.0) + m["sumgenw"]; tot2[k] = tot2.get(k, 0.0) + m["sumgenw2"]; nev[k] = nev.get(k, 0) + m["events"]
    N = {}; TH = {}
    for m in M.values():                 # scale and PDF sums per dataset with its extensions
        if not finite_theory(m): continue
        k = S[m["sample"]]["primary"] + m.get("select", ""); t = TH.setdefault(k, [np.zeros(9), np.zeros(103), ""]); t[0] += m.get("sum_scale", [0] * 9); t[1] += m.get("sum_pdf", [0] * 103); t[2] = m.get("pdf_doc") or t[2]
    for f, m in M.items():
        s = S[m["sample"]]; x = X[m["sample"]]
        N[f] = dict(sample=m["sample"], process=m["process"], group=s["group"], primary=s["primary"], select=m.get("select", ""), xsec=x["xsec_pb"], rel_unc=x["rel_unc"], events=m["events"], kept=m["kept"], sumw=m["sumw_kept"],
                    norm=None if x["xsec_pb"] is None or tot[s["primary"] + m.get("select", "")] == 0 else x["xsec_pb"] * lumi * 1000 / tot[s["primary"] + m.get("select", "")], ex=x["source"][:7] == "MISSING")
        t = TH.setdefault(s["primary"] + m.get("select", ""), [np.zeros(9), np.zeros(103), ""])[0]; N[f]["scale_shape"] = [float(t[4] / t[j]) if t[4] and t[j] else 1.0 for j in SCALE9]
        # real events one simulated event stands for: normalisation x r.m.s. generator weight (for samples with negative weights this is the size of one weight)
        k = s["primary"] + m.get("select", ""); th = theory.rate(*TH[k])
        if th and "PLACEHOLDER" in x["source"]: N[f].update(rel_unc=th["rel_unc"], unc_source=f"scale {th['scale']:.3f}, PDF {th['pdf'] or 0:.3f} ({th['pdf_set']}): mis/theory.py")
        elif "PLACEHOLDER" in x["source"]: N[f].update(unc_source="PLACEHOLDER 10%, no source: the sample has no scale weights")
        N[f]["wevent"] = None if N[f]["norm"] is None else abs(N[f]["norm"]) * (tot2[k] / max(nev[k], 1)) ** 0.5
    if D:                                # collision data: every event counts (events of the data set) / (events read)
        DS = json.load(open(f"{ROOT}/config/data_{year}.json"))["samples"]; rd = {}
        for m in D.values(): rd[m["sample"]] = rd.get(m["sample"], 0) + m["events"]
        cu = json.load(open(f"{ROOT}/config/fakes_{year}.json"))["closure_unc"]
        for f, m in D.items(): N[f] = dict(sample=m["sample"], process="NONPROMPT", group="DATA", primary="NONPROMPT", select="", xsec=None, rel_unc=max(cu.values()), closure_unc=cu, unc_source="closure of the sideband method in simulation (scripts/fake_fit.py closure, tests/test_sideband.py)", events=m["events"], kept=m["kept"], sumw=0.0, norm=DS[m["sample"]]["nevents"] / rd[m["sample"]], ex=False, scale_shape=[1.0] * 6, wevent=DS[m["sample"]]["nevents"] / rd[m["sample"]] * typical(f))
    # Samples joined by weights (config "stitch", mis/overlap.py: share) act as one sample from here on: one name, one weight per event (the largest of
    # weight x share), and the uncertainty of the inclusive sample (scale variations of a slice do not describe the total rate).
    T = json.load(open(f"{ROOT}/config/year_{year}.json")).get("stitch", {})
    for proc, t in T.items():
        F = [f for f, n in N.items() if n["primary"] in t["samples"]]; inc = next((N[f] for f in F if N[f]["primary"] == t["inclusive"]), None)
        for sel in {N[f]["select"] for f in F}:
            G = [f for f in F if N[f]["select"] == sel and N[f]["wevent"]]
            if not G: continue
            w = max(N[f]["wevent"] * share_max(t["samples"], N[f]["primary"]) for f in G)
            for f in G: N[f].update(slice=N[f]["primary"], primary=t["name"], wevent=w, **({k: inc[k] for k in ("rel_unc", "unc_source") if k in inc} if inc else {}))
    bad = [f for f, n in N.items() if not np.isfinite([n[k] for k in ("norm", "rel_unc", "wevent") if n.get(k) is not None] + list(n["scale_shape"])).all()]; assert not bad, ("normalisation or uncertainty is not a number", bad)
    return N

def typical(f):
    """Typical weight of one promoted copy (sum of w^2 / sum of |w| over the exclusive classes): what one more event of the sideband would add."""
    z = np.load(f); s = z["K"][:, 2]; m = (((s >> np.uint64(11)) & np.uint64(3)) == 3) & (((s >> np.uint64(15)) & np.uint64(3)) == 2); v = z["V"][m]; t = np.abs(v[:, 0]).sum(); return float(v[:, 1].sum() / t) if t > 0 else 0.0

def share_max(S, name):
    """Largest share a sample gets in any cell of (pT of the Z, number of partons)."""
    d = S[name]; best = 0.0
    for lo in ([d["pt"][0]] if "pt" in d else sorted({q["pt"][0] for q in S.values() if "pt" in q} | {0.0})):
        for j in ([d["np"]] if "np" in d else (0, 1, 2)): best = max(best, d["lumi"] / sum(q["lumi"] for q in S.values() if ("pt" not in q or q["pt"][0] <= lo < q["pt"][1]) and ("np" not in q or q["np"] == j)))
    return best

def split(f, out, a=0, b=NP):
    """Rows of partitions a..b-1 of one output, sorted by partition (offsets for all partitions, so that join() needs no change)."""
    lo, hi = a, b; order = lambda p: (lambda w: w[np.argsort(p[w], kind="stable")])(np.nonzero((p >= np.uint64(lo)) & (p < np.uint64(hi)))[0])
    z = np.load(f); K = z["K"]; V = z["V"]; p = part(K[:, 0], K[:, 1]); o = order(p); r = np.zeros(len(o), RT)
    r["a"], r["b"], r["s"], r["W"], r["V"], r["n"] = K[o, 0], K[o, 1], K[o, 2], V[o, 0], V[o, 1], V[o, 2]
    b = os.path.basename(f)[:-4]; np.save(f"{out}/split/{b}.npy", r); np.save(f"{out}/split/{b}.off.npy", np.searchsorted(p[o], np.arange(NP + 1)))
    if "KS" in z.files:
        K = z["KS"]; p = part(K[:, 0], K[:, 1]); o = order(p); r = np.zeros(len(o), RS); r["a"], r["b"], r["s"], r["v"] = K[o, 0], K[o, 1], K[o, 2], z["VS"][o]
        np.save(f"{out}/split/{b}.sys.npy", r); np.save(f"{out}/split/{b}.soff.npy", np.searchsorted(p[o], np.arange(NP + 1)))

def join_sys(k, out, N, procs, I):
    """Systematics rows of partition k for the combinations kept in index I; fills the columns j0, j1 of I."""
    R = []
    for f, n in N.items():
        b = os.path.basename(f)[:-4]
        if n["norm"] is None or not os.path.exists(f"{out}/split/{b}.sys.npy"): continue
        off = np.load(f"{out}/split/{b}.soff.npy"); r = np.array(np.load(f"{out}/split/{b}.sys.npy", mmap_mode="r")[off[k]:off[k + 1]]); r["p"] = procs.index(n["process"]); r["v"] *= n["norm"]; r["v"][:, SC0:SC0 + 6] *= np.array(n["scale_shape"], np.float32); R.append(r)
    r = np.concatenate(R) if R else np.zeros(0, RS)
    if not len(r): np.save(f"{out}/sys_{k}.npy", r); return
    # number of the combination in the index (sorted by a, b, layer)
    key = np.dtype([("a", "u8"), ("b", "u8"), ("l", "u1")]); A = np.zeros(len(I), key); A["a"], A["b"], A["l"] = I["a"], I["b"], I["layer"]; Q = np.zeros(len(r), key); Q["a"], Q["b"], Q["l"] = r["a"], r["b"], (r["s"] >> 15) & 3
    u, inv = np.unique(Q, return_inverse=True); at = np.searchsorted(A, u); ok = (at < len(A)); ok[ok] = A[at[ok]] == u[ok]; at = np.where(ok, at, -1)[inv]; r = r[at >= 0]; at = at[at >= 0]
    o = np.lexsort((r["p"], r["s"], at)); r = r[o]; at = at[o]
    if len(r):
        new = np.ones(len(r), bool); new[1:] = (at[1:] != at[:-1]) | (r["s"][1:] != r["s"][:-1]) | (r["p"][1:] != r["p"][:-1]); st = np.nonzero(new)[0]; q = r[st].copy(); q["v"] = np.add.reduceat(r["v"].astype(np.float64), st, axis=0); r, at = q, at[st]
        I["j0"] = np.searchsorted(at, np.arange(len(I))); I["j1"] = np.searchsorted(at, np.arange(len(I)), side="right")
    np.save(f"{out}/sys_{k}.npy", r)

BLOCK = 8_000_000           # rows of a partition handled at once in join()
def join(k, out, N, plist, miny):
    """Add up partition k. It is done in blocks of neighbouring combinations (ranges of `a`), each about BLOCK rows, to bound the memory; the blocks are in the order
    of the sorted result, so the output does not depend on BLOCK."""
    F = []; smp = []; tot = 0
    for f, n in N.items():
        if n["norm"] is None: continue
        b = os.path.basename(f)[:-4]; off = np.load(f"{out}/split/{b}.off.npy"); F.append((f"{out}/split/{b}.npy", off[k], off[k + 1], n)); tot += off[k + 1] - off[k]
        smp.append(np.array(np.load(F[-1][0], mmap_mode="r")[off[k]:off[k + 1]]["a"][::101]))
    smp = np.sort(np.concatenate(smp)); nb = int(-(-tot // BLOCK)) or 1; cut = np.unique(smp[[len(smp) * i // nb for i in range(1, nb)]]) if len(smp) else []
    edges = [None, *cut, None]; D = []; X = []; S = []; base = 0
    for lo, hi in zip(edges, edges[1:]):
        R = []
        for p, x, y, n in F:
            r = np.load(p, mmap_mode="r")[x:y]; a = r["a"]; m = np.ones(len(r), bool) if lo is None else a >= lo
            if hi is not None: m &= a < hi
            r = np.array(r[m]); r["p"] = plist.index(n["primary"] + n["select"]); r["W"] *= n["norm"]; r["V"] *= n["norm"] ** 2; R.append(r)
        r = np.concatenate(R); del R
        if not len(r): continue
        d, I, st = join_block(r, miny); del r; I["i0"] += base; I["i1"] += base; base += len(d); D.append(d); X.append(I); S.append(st)
    o = np.lib.format.open_memmap(f"{out}/rows_{k}.npy", "w+", RT, (base,)); at = 0
    for d in D: o[at:at + len(d)] = d; at += len(d)
    o.flush(); del o, D; I = np.concatenate(X); join_sys(k, out, N, sorted({n["process"] for n in N.values() if n["norm"]}), I); np.save(f"{out}/index_{k}.npy", I)
    stat = {c: [sum(s[c][l] for s in S) for l in range(4)] for c in ("combos", "kept", "dropped_yield")}; return dict(stat, rows=sum(s["rows"] for s in S), kept_rows=base)

def join_block(r, miny):
    """Sorted and added-up rows of some combinations, their index (offsets from the first row of the block) and the counts for the statistics file."""
    lay = lambda s: (s >> 15) & 3                                 # layer = grouped + 2*exclusive (bits 17 and 18: see combos.py)
    # total expected yield of a combination in a layer, from its S_T histogram (yield histogram for events without objects)
    o = np.lexsort((r["p"], r["s"], lay(r["s"]), r["b"], r["a"])); r = r[o]; new = np.ones(len(r), bool)
    new[1:] = (r["a"][1:] != r["a"][:-1]) | (r["b"][1:] != r["b"][:-1]) | (r["s"][1:] != r["s"][:-1]) | (r["p"][1:] != r["p"][:-1]); st = np.nonzero(new)[0]
    q = r[st].copy()
    for c in ("W", "V", "n"): q[c] = np.add.reduceat(r[c].astype(float), st)
    c = np.ones(len(q), bool); L = lay(q["s"]); real = ((q["s"] >> 18) & 1) == 0; c[1:] = (q["a"][1:] != q["a"][:-1]) | (q["b"][1:] != q["b"][:-1]) | (L[1:] != L[:-1]); cs = np.nonzero(c)[0]; ce = np.append(cs[1:], len(q))
    var = (q["s"] >> 11) & 3; y = np.add.reduceat(q["W"] * ((var == 0) & real), cs); y2 = np.add.reduceat(q["W"] * ((var == 3) & real), cs); nn = np.add.reduceat(q["n"] * ((var == 0) & real), cs); y = np.maximum(y, y2)
    np_ = np.add.reduceat(q["W"] * ((var == 3) & ~real), cs); keep = (y >= miny) | (np_ >= miny); stat = dict(combos=[int(((L[cs] == l)).sum()) for l in range(4)], kept=[int((keep & (L[cs] == l)).sum()) for l in range(4)], dropped_yield=[float(y[~keep & (L[cs] == l)].sum()) for l in range(4)], rows=len(q))
    m = np.repeat(keep, ce - cs); d = q[m]; ln = (ce - cs)[keep]; e = np.cumsum(ln); I = np.zeros(int(keep.sum()), [("a", "u8"), ("b", "u8"), ("layer", "u1"), ("i0", "i8"), ("i1", "i8"), ("y", "f8"), ("n", "f8"), ("j0", "i8"), ("j1", "i8")])
    I["a"], I["b"], I["layer"], I["i0"], I["i1"], I["y"], I["n"] = q["a"][cs][keep], q["b"][cs][keep], L[cs][keep], e - ln, e, y[keep], nn[keep]
    return d, I, stat

TAB = ("", "R", "S", "F")     # tables of an output: histograms, truth, systematics, shifts of the sideband prediction per factor (mis/fakeunc.py)
CHUNK = 24_000_000          # rows kept in memory before a sum is reduced (48 bytes each)
NUM = ("events", "sumgenw", "sumgenw2", "kept", "overlap_removed", "filter_removed", "sumw_kept", "trig", "scale_events", "pdf_events", "seconds", "vetoed_map", "vetoed_hem", "sideband_copies", "sumw_factor", "bad_variation_weights")
def sum_outputs(files, out, name, groups):
    """Add the job outputs `files` (all of one dataset part) into `groups` files out/name.g<i>.npz. Histogram rows are split over the files by
    a hash of the combination, so that no file needs more memory than a job did; the counters and the sums of weights are all in file g0 and
    zero in the others, so that adding the files up (which is what norms() and every test do) gives exactly the sum of the inputs."""
    M = [json.loads(str(np.load(f)["meta"])) for f in files]; m0 = dict(M[0]); z0 = np.load(files[0])
    for k in NUM: m0[k] = sum(m.get(k, 0) for m in M)
    for k, z in (("sum_scale", 9), ("sum_pdf", 103)): m0[k] = np.sum([m.get(k, [0] * z) for m in M if finite_theory(m)] or [[0.0] * z], 0).tolist()
    m0["theory_left_out"] = sum(m.get("theory_left_out", 0) + (not finite_theory(m)) for m in M)
    for k in ("drop", "limits"): m0[k] = {q: sum(m[k].get(q, 0) for m in M) for q in M[0][k]}
    m0["files_done"] = sum((m.get("files_done", []) for m in M), []); m0["files_failed"] = sum((m.get("files_failed", []) for m in M), []); m0["maxrss_mb"] = max(m.get("maxrss_mb", 0) for m in M)
    m0["summed_outputs"] = sum(m.get("summed_outputs", 1) for m in M if not m.get("part")); m0["pdf_doc"] = next((m["pdf_doc"] for m in M if m.get("pdf_doc")), ""); m0["pdf_n"] = max(m.get("pdf_n", 0) for m in M)
    C = {k: sum(np.load(f)[k].astype(np.float64) for f in files) for k in z0.files if k not in ("meta", *(x + t for x in "KV" for t in TAB))}
    def red(K, V):
        if not len(K): return K, V
        o = np.lexsort((K[:, 2], K[:, 1], K[:, 0])); K = K[o]; V = V[o]; new = np.ones(len(K), bool); new[1:] = (K[1:] != K[:-1]).any(1); st = np.nonzero(new)[0]; return K[st], np.add.reduceat(V, st, axis=0)
    # every file is read once; its rows go to their group, and a group is reduced when CHUNK / groups rows have come in since its last reduction.
    # Files that are already sums with the same groups are added group by group: only one group is in memory then.
    own = [m.get("sum_group") == f"{m.get('part', 0)}/{groups}" for m in M]
    for G in ([[g] for g in range(groups)] if all(own) else [list(range(groups))]):
        T = {(t, g): [] for t in TAB for g in G}; new_rows = dict.fromkeys(T, 0)
        def squeeze(q):
            if T[q]: T[q] = [red(np.concatenate([a for a, _ in T[q]]), np.concatenate([b for _, b in T[q]]))]
            new_rows[q] = 0
        for f, m, o in zip(files, M, own):
            if o and m["part"] not in G: continue
            z = np.load(f)
            for t in TAB:
                if "K" + t not in z.files: T[t, G[0]].append((np.zeros((0, 3), np.uint64), np.zeros((0, 1)))); continue      # outputs from before this table existed
                K = z["K" + t]; V = z["V" + t].astype(np.float64); h = None if o else part(K[:, 0], K[:, 1]) % np.uint64(groups)
                for g in ([m["part"]] if o else G):
                    c = slice(None) if o else h == np.uint64(g); T[t, g].append((K[c], V[c])); new_rows[t, g] += len(T[t, g][-1][0])
                    if new_rows[t, g] > CHUNK // groups: squeeze((t, g))
        for g in G:
            r = {}
            for t in TAB:
                squeeze((t, g)); K, V = T.pop((t, g))[0]; r["K" + t] = K; r["V" + t] = V.astype(np.float32) if t == "S" else V
            mg = dict(m0, part=g, sum_group=f"{g}/{groups}")
            if g:
                for k in NUM: mg[k] = 0
                for k in ("sum_scale", "sum_pdf"): mg[k] = [0.0] * len(m0[k])
                for k in ("drop", "limits"): mg[k] = {q: 0 for q in m0[k]}
                mg["files_done"] = []; mg["files_failed"] = []
            np.savez_compressed(f"{out}/{name}.g{g}.npz", meta=json.dumps(mg), **r, **{k: (v if g == 0 else np.zeros_like(v)) for k, v in C.items()})
    return m0["events"], len(files)

if __name__ == "__main__":
    P = argparse.ArgumentParser(); P.add_argument("cmd"); P.add_argument("--inp"); P.add_argument("--out"); P.add_argument("--k", default="0/1"); P.add_argument("--part", default=f"0:{NP}"); P.add_argument("--min", type=float, default=0.1); P.add_argument("--groups", type=int, default=8); P.add_argument("--only", default="."); a = P.parse_args()
    if a.cmd == "sum":
        import re; os.makedirs(a.out, exist_ok=True); G = {}
        for f in sorted(glob.glob(f"{a.inp}/*.npz")): m = json.loads(str(np.load(f)["meta"])); G.setdefault(m["sample"] + (m.get("select") and "_" + m["select"] or ""), []).append(f)
        for name, F in G.items():
            if re.search(a.only, name): print("summed", name, *sum_outputs(F, a.out, name, a.groups), flush=True)
    if a.cmd == "split":
        os.makedirs(f"{a.out}/split", exist_ok=True); i, n = map(int, a.k.split("/")); F = sorted(glob.glob(f"{a.inp}/*.npz"), key=os.path.getsize)[i::n]
        for f in F: split(f, a.out, *map(int, a.part.split(":")))
        print("split", len(F))
    if a.cmd == "norms":
        N = norms(a.inp); json.dump(N, open(f"{a.out}/norms.json", "w"), indent=1); json.dump(sorted({n["primary"] + n["select"] for n in N.values() if n["norm"]}), open(f"{a.out}/samples.json", "w")); print(len(N), "outputs; without cross section:", [n["sample"] for n in N.values() if n["norm"] is None])
    if a.cmd == "join":
        N = json.load(open(f"{a.out}/norms.json")); pl = json.load(open(f"{a.out}/samples.json")); i, j = map(int, a.part.split(":"))
        for k in range(i, j): json.dump(join(k, a.out, N, pl, a.min), open(f"{a.out}/stat_{k}.json", "w"))
        print("join", a.part)
