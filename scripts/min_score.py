"""Minimum score of every label that contains a resolved jet, from job outputs made with all minimum scores at 0.
   python scripts/min_score.py DIR [--write]
Rule (the same as for the CMS b-, c- and top-tag working points used in this project): at most 1% of the events that have the right objects
but no such particle may pass. Events are weighted to their real rates. The rule was fixed before any result was looked at.
--write stores the values, the measured rates and the efficiencies in config/shapes_2018.json ("min_score", "min_score_report")."""
import sys, json, glob, numpy as np; sys.path.insert(0, ".")
from mis.defs import *
MISTAG = 0.01
X = json.load(open("config/xsec_2018.json")); F = sorted(glob.glob(sys.argv[1] + "/*.npz")); M = {f: json.loads(str(np.load(f)["meta"])) for f in F}; A = np.zeros((NC, 2, 101)); V = np.zeros((NC, 2, 101)); by = {}; ch = lambda b: np.where(np.isin(np.arange(NC), (H_TLM, H_TLP))[:, None, None], (b[H_TLM] + b[H_TLP])[None], b)      # t and tbar: same threshold, twice the events
for f, m in M.items():
    x = X[m["sample"]]["xsec_pb"]
    if not x or not m["sumgenw"]: continue
    f0 = x / m["sumgenw"]; b = ch(np.load(f)["BSC"] * f0); A += b; V += b * f0 * m["sumw_kept"] / m["kept"]; by[m["process"]] = by.get(m["process"], 0) + b
sm = [0.0] * NC; R = {}
for h in JETHYP:
    w, r = A[h, 0], A[h, 1]; tail = np.cumsum(w[::-1])[::-1] / w.sum(); err = np.sqrt(np.cumsum(V[h, 0][::-1])[::-1]) / w.sum(); k = int(np.argmax(tail <= MISTAG)); s = (k - 1) / 10 if k else 0.0        # bin k holds scores from (k-1)/10
    sm[h] = s; e = np.cumsum(r[::-1])[::-1] / r.sum() if r.sum() > 0 else np.full(101, np.nan); top = sorted(by, key=lambda p: -by[p][h, 0].sum())[:3]
    R[HYP[h]] = dict(min_score=s, mistag=float(tail[k]), mistag_err=float(err[k]), mistag_one_step_lower=float(tail[max(k - 1, 0)]), events_with_objects=float(w.sum() ** 2 / V[h, 0].sum()), mistag_at_0=float(tail[1]), passes_with_real_particle=float(e[k]), at_0=float(e[1]), chance_from=[f"{p} {by[p][h, 0].sum() / w.sum():.2f}" for p in top], bound=float(np.exp(-s))); print(f"{HYP[h]:8s}", {a: (round(b, 4) if isinstance(b, float) else b) for a, b in R[HYP[h]].items()})
if "--write" in sys.argv:
    C = json.load(open("config/shapes_2018.json")); C["min_score"] = sm; C["min_score_report"] = dict(rule="at most 1% of events with the right objects and no such particle, real rates", labels=R); json.dump(C, open("config/shapes_2018.json", "w")); print("written")
