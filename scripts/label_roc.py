"""Efficiency and chance rate of every label with a working point, at several minimum scores, from job outputs made with all minimum
scores at 0 (the calibration pass).   python scripts/label_roc.py DIR [out.json]
  efficiency   events whose best candidate is the real particle (generator match): fraction above the minimum
  chance rate  events with a candidate but no such particle anywhere in the event: fraction above the minimum, weighted to real rates;
               "no QCD": the same without the QCD multijet samples (their few very heavy events dominate and make the number noisy)
  purity       real / (real + wrong candidate in an event with a real particle + chance), real rates; "no QCD" likewise
This is a table to judge a working point with, not a rule that sets one."""
import sys, json, glob, numpy as np; sys.path.insert(0, ".")
from mis.defs import *
X = json.load(open("config/xsec_2018.json")); F = sorted(glob.glob(sys.argv[1] + "/*.npz")); A = np.zeros((2, NK, 3, 101)); C = json.load(open("config/shapes_2018.json")); v2 = C.get("min_score_v2_one_percent_rule", [0] * NK)
for f in F:
    z = np.load(f); m = json.loads(str(z["meta"]))
    if m.get("data"): continue  # control regions of collision data: no cross section and not part of this table
    x = X[m["sample"]]["xsec_pb"]
    if not x or not m["sumgenw"]: continue
    b = z["BSC"] * (x / m["sumgenw"]); A[0] += b
    if not m["process"].startswith("QCD"): A[1] += b
tail = lambda v: np.cumsum(v[::-1])[::-1]; out = {}; T = [0.0, 0.5, 1.0, 1.5, 2.0, 3.0]
print(f"{'label':16s} {'min score':>9s} {'efficiency':>10s} {'chance rate':>11s} {'no QCD':>8s} {'purity':>8s} {'no QCD':>8s}")
for k in WPSLOT:
    if SLOT_NAME[k] in ("W+(e)", "W+(mu)", "W+(tau)", "t(l)"): continue
    kk = {H_WEM: [H_WEM, H_WEP], H_WMM: [H_WMM, H_WMP], H_WTM: [H_WTM, H_WTP], H_TLM: [H_TLM, H_TLP]}.get(k, [k]); a = A[:, kk].sum(1); rows = []
    if a[0, 1].sum() <= 0: continue
    for s in sorted(set(T + [float(v2[k]) if k < len(v2) else 0.0])):
        j = int(round(s * 10)) + 1; e = tail(a[0, 1])[j] / a[0, 1].sum(); r = [e]
        for q in (0, 1): r.append(tail(a[q, 0])[j] / max(a[q, 0].sum(), 1e-300))
        for q in (0, 1): r.append(tail(a[q, 1])[j] / max(tail(a[q, 0])[j] + tail(a[q, 1])[j] + tail(a[q, 2])[j], 1e-300))
        rows.append([s] + [float(v) for v in r]); print(f"{SLOT_NAME[k] if s == 0 else '':16s} {s:9.1f}{' *' if k < len(v2) and s == v2[k] and s > 0 else '  '} {r[0]:8.3f} {r[1]:11.4f} {r[2]:8.4f} {r[3]:8.3f} {r[4]:8.3f}")
    out[SLOT_NAME[k]] = rows
print("* minimum score of version 2 (chance rate at most 1%)")
if len(sys.argv) > 2: json.dump(dict(columns=["min score", "efficiency", "chance rate", "chance rate no QCD", "purity", "purity no QCD"], labels=out), open(sys.argv[2], "w"), indent=1)
