"""Merge the job outputs into one normalised store.

  python -m mis.merge split  --inp DIR --out DIR [--k i/n]    one job output -> rows sorted by partition (parallel over files)
  python -m mis.merge join   --out DIR --part a:b [--min 0.1] partitions -> normalised, pruned, sorted histogram store
Yields are for the full luminosity of the year: weight * cross section * luminosity / (sum of generator weights over all files read of that
dataset and its extensions). Samples without a cross section are left out here (their truth counters are still used elsewhere).
Rows: base mask, compound mask, small key, sample index -> W (yield), V (MC variance), n (raw entries).
"""
import argparse, glob, json, os
import numpy as np
from .combos import LMIN, DL
NP = 48
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RT = np.dtype([("a", "u8"), ("b", "u8"), ("s", "u4"), ("p", "u2"), ("n", "f4"), ("W", "f8"), ("V", "f8")])

def part(a, b):
    h = (a * np.uint64(0x9E3779B97F4A7C15)) ^ (b * np.uint64(0xBF58476D1CE4E5B9)); h ^= h >> np.uint64(31); return ((h * np.uint64(0x94D049BB133111EB)) >> np.uint64(40)) % np.uint64(NP)

def norms(inp, year="2018"):
    """Per job output: process, factor to full-luminosity yield. Sum of weights is taken over a dataset together with its extensions."""
    S = json.load(open(f"{ROOT}/config/samples_{year}.json"))["samples"]; X = json.load(open(f"{ROOT}/config/xsec_{year}.json")); lumi = json.load(open(f"{ROOT}/config/year_{year}.json"))["lumi_fb"]
    lumi = lumi["value"] if isinstance(lumi, dict) else lumi; M = {}
    for f in sorted(glob.glob(f"{inp}/*.npz")): M[f] = json.loads(str(np.load(f)["meta"]))
    tot = {}
    for m in M.values(): k = S[m["sample"]]["primary"] + m.get("select", ""); tot[k] = tot.get(k, 0.0) + m["sumgenw"]
    N = {}
    for f, m in M.items():
        s = S[m["sample"]]; x = X[m["sample"]]
        N[f] = dict(sample=m["sample"], process=m["process"], group=s["group"], primary=s["primary"], select=m.get("select", ""), xsec=x["xsec_pb"], rel_unc=x["rel_unc"], events=m["events"], kept=m["kept"], sumw=m["sumw_kept"],
                    norm=None if x["xsec_pb"] is None or tot[s["primary"] + m.get("select", "")] == 0 else x["xsec_pb"] * lumi * 1000 / tot[s["primary"] + m.get("select", "")], ex=x["source"][:7] == "MISSING")
    return N

def split(f, out):
    z = np.load(f); K = z["K"]; V = z["V"]; p = part(K[:, 0], K[:, 1]); o = np.argsort(p, kind="stable"); r = np.zeros(len(K), RT)
    r["a"], r["b"], r["s"], r["W"], r["V"], r["n"] = K[o, 0], K[o, 1], K[o, 2], V[o, 0], V[o, 1], V[o, 2]
    b = os.path.basename(f)[:-4]; np.save(f"{out}/split/{b}.npy", r); np.save(f"{out}/split/{b}.off.npy", np.searchsorted(p[o], np.arange(NP + 1)))

def join(k, out, N, plist, miny):
    R = []
    for f, n in N.items():
        if n["norm"] is None: continue
        b = os.path.basename(f)[:-4]; off = np.load(f"{out}/split/{b}.off.npy"); r = np.array(np.load(f"{out}/split/{b}.npy", mmap_mode="r")[off[k]:off[k + 1]])
        r["p"] = plist.index(n["primary"] + n["select"]); r["W"] *= n["norm"]; r["V"] *= n["norm"] ** 2; R.append(r)
    r = np.concatenate(R); lay = (r["s"] >> 15).astype(np.uint64)                       # layer = grouped + 2*exclusive
    # total expected yield of a combination in a layer, from its S_T histogram (yield histogram for events without objects)
    o = np.lexsort((r["p"], r["s"], r["s"] >> 15, r["b"], r["a"])); r = r[o]; new = np.ones(len(r), bool)
    new[1:] = (r["a"][1:] != r["a"][:-1]) | (r["b"][1:] != r["b"][:-1]) | (r["s"][1:] != r["s"][:-1]) | (r["p"][1:] != r["p"][:-1]); st = np.nonzero(new)[0]
    q = r[st].copy()
    for c in ("W", "V", "n"): q[c] = np.add.reduceat(r[c].astype(float), st)
    c = np.ones(len(q), bool); L = q["s"] >> 15; c[1:] = (q["a"][1:] != q["a"][:-1]) | (q["b"][1:] != q["b"][:-1]) | (L[1:] != L[:-1]); cs = np.nonzero(c)[0]; ce = np.append(cs[1:], len(q))
    y = np.add.reduceat(q["W"] * (((q["s"] >> 11) & 3) == 0), cs); y2 = np.add.reduceat(q["W"] * (((q["s"] >> 11) & 3) == 3), cs); nn = np.add.reduceat(q["n"] * (((q["s"] >> 11) & 3) == 0), cs); y = np.maximum(y, y2)
    keep = y >= miny; stat = dict(combos=[int(((L[cs] == l)).sum()) for l in range(4)], kept=[int((keep & (L[cs] == l)).sum()) for l in range(4)], dropped_yield=[float(y[~keep & (L[cs] == l)].sum()) for l in range(4)], rows=len(q))
    m = np.repeat(keep, ce - cs); d = q[m]; ln = (ce - cs)[keep]; e = np.cumsum(ln); I = np.zeros(int(keep.sum()), [("a", "u8"), ("b", "u8"), ("layer", "u1"), ("i0", "i8"), ("i1", "i8"), ("y", "f8"), ("n", "f8")])
    I["a"], I["b"], I["layer"], I["i0"], I["i1"], I["y"], I["n"] = q["a"][cs][keep], q["b"][cs][keep], L[cs][keep], e - ln, e, y[keep], nn[keep]
    np.save(f"{out}/rows_{k}.npy", d); np.save(f"{out}/index_{k}.npy", I); stat["kept_rows"] = len(d); return stat

if __name__ == "__main__":
    P = argparse.ArgumentParser(); P.add_argument("cmd"); P.add_argument("--inp"); P.add_argument("--out"); P.add_argument("--k", default="0/1"); P.add_argument("--part", default=f"0:{NP}"); P.add_argument("--min", type=float, default=0.1); a = P.parse_args()
    if a.cmd == "split":
        os.makedirs(f"{a.out}/split", exist_ok=True); i, n = map(int, a.k.split("/")); F = sorted(glob.glob(f"{a.inp}/*.npz"), key=os.path.getsize)[i::n]
        for f in F: split(f, a.out)
        print("split", len(F))
    if a.cmd == "norms":
        N = norms(a.inp); json.dump(N, open(f"{a.out}/norms.json", "w"), indent=1); json.dump(sorted({n["primary"] + n["select"] for n in N.values() if n["norm"]}), open(f"{a.out}/samples.json", "w")); print(len(N), "outputs; without cross section:", [n["sample"] for n in N.values() if n["norm"] is None])
    if a.cmd == "join":
        N = json.load(open(f"{a.out}/norms.json")); pl = json.load(open(f"{a.out}/samples.json")); i, j = map(int, a.part.split(":"))
        for k in range(i, j): json.dump(join(k, a.out, N, pl, a.min), open(f"{a.out}/stat_{k}.json", "w"))
        print("join", a.part)
