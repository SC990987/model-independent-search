"""Efficiency and fake rate of every compound label and of hadronic taus, against generator information, over all job outputs."""
import sys, json, glob, numpy as np; sys.path.insert(0, ".")
from mis.defs import *
from mis.objects import DROP
O = sys.argv[1]; N = json.load(open(f"{O}/norms.json")); TR = np.zeros((NC, 6)); LAw = np.zeros((NC, 3)); LAr = np.zeros((NC, 3)); LAv = np.zeros(NC); SCO = np.zeros((NC, 2, 100)); CONF = np.zeros((NC, NC)); TAU = np.zeros(8); TAUp = {}; D = {}; L = {}; by = {}; DS = np.zeros(200)
for f, n in N.items():
    z = np.load(f); m = json.loads(str(z["meta"])); TR += z["TRn"]; LAr += z["LAn"]; TAU += z["TAU"]; TAUp[n["process"]] = TAUp.get(n["process"], 0) + z["TAU"]; CONF += np.where(z["TRn"][:, :1] > 0, z["CONF"], 0)
    for k, v in m["drop"].items(): D[k] = D.get(k, 0) + v
    for k, v in m["limits"].items(): L[k] = L.get(k, 0) + v
    if n["norm"]:
        LAw += z["LA"] * n["norm"]; SCO += z["SCO"] * n["norm"]; DS += z["DS"] * n["norm"]; q = by.setdefault(n["group"], np.zeros((NC, 3))); q += z["LA"] * n["norm"]
T = []
for h in range(NC):
    t, l, w = TR[h], LAr[h], LAw[h]; d = lambda a, b: float(a / b) if b > 0 else None
    T.append(dict(label=HYP[h], decays=int(t[0]), in_acceptance=int(t[1]), reconstructed=int(t[2]), found=int(t[3]), eff_of_reconstructed=d(t[3], t[2]), eff_of_acceptance=d(t[3], t[1]), runner_up=d(t[4], t[2]), labels=int(l[0]), purity_unweighted=d(l[1], l[0]), labels_expected=float(w[0]), purity_expected=d(w[1], w[0]), same_particle_other_decay=d(w[2], w[0])))
s = SCO.sum(1); c = np.cumsum(SCO[:, 0, ::-1], 1)[:, ::-1]; g = np.cumsum(SCO[:, 1, ::-1], 1)[:, ::-1]
R = dict(table=T, tau=dict(counts=TAU.tolist(), eff=TAU[1] / TAU[0], purity=TAU[3] / TAU[2], boosted=dict(found=TAU[5], selected=TAU[6], real=TAU[7]), by_process={k: v.tolist() for k, v in TAUp.items()}), drop=D, limits=L, events=sum(n["events"] for n in N.values() if n["process"] != "NONPROMPT"), kept=sum(n["kept"] for n in N.values() if n["process"] != "NONPROMPT"),
         purity_vs_score={HYP[h]: dict(right=g[h, ::5].tolist(), wrong=c[h, ::5].tolist()) for h in range(NC)}, conf=CONF.tolist(), by_group={k: v.tolist() for k, v in by.items()})
json.dump(R, open(".cache/tests_truth.json", "w")); p = lambda x: "   -  " if x is None else f"{x:6.3f}"
print(f"simulated events read {R['events']}, kept {R['kept']}"); print(f"{'label':12s} {'decays':>9s} {'accept.':>9s} {'reco':>9s} {'found':>9s}  eff/reco eff/acc | {'labels':>9s} purity(raw) | labels at 59.7/fb  purity")
for t in T: print(f"{t['label']:12s} {t['decays']:9d} {t['in_acceptance']:9d} {t['reconstructed']:9d} {t['found']:9d}  {p(t['eff_of_reconstructed'])}  {p(t['eff_of_acceptance'])} | {t['labels']:9d} {p(t['purity_unweighted'])} | {t['labels_expected']:12.4g} {p(t['purity_expected'])}")
print("hadronic taus: gen in acceptance %d, found %d (eff %.3f), selected %d, real %d (purity %.3f)" % (TAU[0], TAU[1], TAU[1] / TAU[0], TAU[2], TAU[3], TAU[3] / TAU[2])); print("limits hit:", L); print("drops:", {k: int(v) for k, v in D.items() if v})
