"""Working point (minimum score) of every label with a broad mass shape, from job outputs made with all minimum scores at 0.
   python scripts/min_score.py DIR [--write] [--only tautau]
What a minimum score is for: every event is also kept unlabelled (the raw layer), so a label is only worth giving where the labelled class
is a better place to find the real particle than the unlabelled one. For a signal with the particle, on a background of coincidences, the
expected significance goes as  efficiency / sqrt(chance rate), so the criterion is the largest  efficiency^2 / chance rate, where
  efficiency  = fraction of events whose best candidate IS the real particle (matched to the generator) that pass the minimum,
  chance rate = fraction of events with the right objects and NO such particle whose best candidate passes it, at real rates.
Two safeguards, both decided before looking at any test:
  1. The chance rate used is an upper value: the simulated rate plus one standard deviation, where a sample that has candidates but none
     above the minimum counts with the 68% upper limit for zero events (1.148 x its weight per event). Without this the criterion runs to
     cuts where the heavy QCD samples have no event left and the rate looks like zero (the same mistake as in the region scan).
  2. Among minimum scores within 10% of the best value the lowest is taken: where the criterion is flat a cut buys nothing and only
     loses real decays. At least 100 simulated real candidates must remain.
A score of 0 or less is never labelled (it means "less likely than chance").
The rule of version 2 (chance rate at most 1%) is printed for comparison. docs/audit.md compares the two.
--write stores the values and what they cost in config/shapes_2018.json ("min_score", "min_score_report"); with --only tautau only the
tau-pair labels are changed (their chance model was replaced after the calibration pass)."""
import sys, json, glob, numpy as np; sys.path.insert(0, ".")
from mis.defs import *
ZERO = 1.148                # 68% upper limit for zero observed events, in events (Poisson: -ln 0.317)
X = json.load(open("config/xsec_2018.json")); F = sorted(glob.glob(sys.argv[1] + "/*.npz")); T = {}; W = {}; RAW = np.zeros((NK, 3, 101)); by = {}
GR = ((H_TLM, H_TLP), (H_WEM, H_WEP), (H_WMM, H_WMP), (H_WTM, H_WTP))
def pair(b):          # t and tbar, and the two charges of each W: same threshold, both charges counted together
    b = b.copy()
    for g in GR: b[list(g)] = b[list(g)].sum(0)[None]
    return b
for f in F:
    z = np.load(f); m = json.loads(str(z["meta"])); x = X[m["sample"]]["xsec_pb"]
    if not x or not m["sumgenw"] or not m["kept"]: continue
    f0 = x / m["sumgenw"]; b = pair(z["BSC"] * f0); s = m["sample"] + m.get("select", ""); T[s] = T.get(s, 0) + b; W[s] = abs(f0 * m["sumw_kept"] / m["kept"])
    RAW += pair(np.abs(z["BSC"]) / max(abs(m["sumw_kept"] / m["kept"]), 1e-12)); by[m["process"]] = by.get(m["process"], 0) + b
names = list(T); A = np.array([T[s] for s in names]); w = np.array([W[s] for s in names]); tail = lambda v: np.cumsum(v[..., ::-1], -1)[..., ::-1]
C = json.load(open("config/shapes_2018.json")); only = sys.argv[sys.argv.index("--only") + 1] if "--only" in sys.argv else ""; sm = list(C.get("min_score", [0.0] * NK)) if only else [0.0] * NK; R = dict(C.get("min_score_report", {}).get("labels", {})) if only else {}
for k in WPSLOT:
    if only and only not in SLOT_NAME[k]: continue
    t0 = tail(A[:, k, 0]); t1 = tail(A[:, k, 1].sum(0)); tot = t0[:, 1].sum()        # bin j >= 1 holds scores from (j-1)/10; bin 0 is "not above 0"
    if tot <= 0 or t1[1] <= 0: R[SLOT_NAME[k]] = dict(min_score=0.0, note="no simulated real or chance candidates: left at 0"); sm[k] = 0.0; print(f"{SLOT_NAME[k]:16s} no candidates"); continue
    es = t1 / t1[1]; c = t0.sum(0) / tot; var = (np.abs(t0) * w[:, None]).sum(0); gone = (t0[:, 1:2] > 0) & (t0 <= 0); cup = (t0.sum(0) + np.sqrt(var + ((ZERO * w[:, None]) ** 2 * gone).sum(0))) / tot
    nraw = tail(RAW[k, 1]); ok = (nraw >= 100) & (es > 0); ok[0] = False; fom = np.where(ok, es ** 2 / np.maximum(cup, 1e-300), -1.0)
    j = int(np.argmax(fom >= 0.9 * fom.max())) if ok.any() else 1; s = (j - 1) / 10; j1 = int(np.argmax(c <= 0.01)) if (c <= 0.01).any() else 100
    top = sorted(by, key=lambda p: -by[p][k, 0].sum())[:3]; w0 = A[:, k, 0].sum(0)
    R[SLOT_NAME[k]] = dict(min_score=s, efficiency=float(es[j]), chance_rate=float(c[j]), chance_rate_upper=float(cup[j]), fom=float(fom[j]), fom_best=float(fom.max()), min_score_best=(int(np.argmax(fom)) - 1) / 10, fom_at_0=float(fom[1]), chance_rate_upper_at_0=float(cup[1]),
                           one_percent_rule=dict(min_score=(j1 - 1) / 10, efficiency=float(es[j1]), chance_rate=float(c[j1]), fom=float(fom[j1])), real_candidates_simulated=float(nraw[1]), chance_from=[f"{p} {by[p][k, 0].sum() / w0.sum():.2f}" for p in top])
    sm[k] = s; r = R[SLOT_NAME[k]]
    print(f"{SLOT_NAME[k]:16s} min {s:4.1f}: eff {r['efficiency']:.3f} chance {r['chance_rate']:.4f} (upper {r['chance_rate_upper']:.4f}) eff2/chance {r['fom']:.2f} (at 0: {r['fom_at_0']:.2f}, best {r['fom_best']:.2f} at {r['min_score_best']:.1f}) | 1% rule: min {r['one_percent_rule']['min_score']:.1f} eff {r['one_percent_rule']['efficiency']:.3f} eff2/chance {r['one_percent_rule']['fom']:.2f} | real cand. {r['real_candidates_simulated']:.0f} | chance from {', '.join(r['chance_from'])}")
for g in GR: sm[g[0]] = sm[g[1]] = max(sm[g[0]], sm[g[1]])
print("efficiency here: of real decays whose best candidate has a score above 0")
if "--write" in sys.argv:
    C["min_score"] = sm; C["min_score_report"] = dict(rule="lowest minimum score within 10% of the largest efficiency^2 / upper chance rate, real rates; see scripts/min_score.py", labels=R); json.dump(C, open("config/shapes_2018.json", "w")); print("written")
