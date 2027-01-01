"""End-to-end closure of the sideband prediction in simulation (no collision data): simulated QCD plays the role of the data. The factors come from the control
region of simulated QCD (.cache/fakes_sim.json, scripts/fake_fit.py closure). Every event goes through the real code (subsets, promotion, overlap removal, trigger,
grouping); the predicted yields of the exclusive classes with an isolated lepton or tau are compared with the events that really have one.
  test_sideband.py run SAMPLE FILE NEVENTS OUT.npz | test_sideband.py show"""
import os, sys, json, glob, numpy as np; sys.path.insert(0, ".")
from mis.defs import *
if sys.argv[1] == "run":
    from mis import reader; from mis.processor import Classifier; from mis import objects, overlap, trigger as T, fakes as FK
    n = sys.argv[2]; S = reader.samples()[n]; P = Classifier(S["process"], "2018", "", n, S["group"]); P.C["fakes"] = json.load(open(".cache/fakes_sim.json")); C = P.C; obs, pre = {}, {}; sumg = 0.0
    trg = len(sys.argv) > 6 and sys.argv[6] == "trig"
    for u, a, b, ev in reader.chunks(sys.argv[3], 0, int(sys.argv[4]), 50000):
        g, w = P.weights(ev); sumg += g.sum(); ok = overlap.keep(ev, S["process"], n); flt, hot, hem = P.select_events(ev, True); s = ok & flt & ~hot & ~hem; e = ev[s]; w = w[s]; fails = {}; M = objects.prepare(e, C, fails=fails); A = objects.build(*M, np.zeros(objects.ND)); hlt = T.fired(e, C)
        if not trg: hlt = {"IsoMu24": np.ones(len(e), bool)}; C["triggers"] = dict(paths={"IsoMu24": dict(pd="x", need=[])}, single_mu="IsoMu24")      # every event triggered: tests the method, not the trigger dependence
        t0, _, _ = T.decide(hlt, C, T.Objects(*A, M[8]), len(e))
        def count(out, off, typ, iso, w):
            en = np.repeat(np.arange(len(off) - 1), np.diff(off)); N = {k: np.bincount(en[np.isin(typ, q) & (iso > 0)], minlength=len(off) - 1) for k, q in (("mu", (MM, MP)), ("el", (EM, EP)), ("tau", (TM, TP)), ("jet", (JL, JC, JB, JF)))}; nl = N["mu"] + N["el"] + N["tau"]; s = (nl > 0) & (w != 0)
            for i in np.nonzero(s)[0]: k = tuple(int(min(N[q][i], m)) for q, m in (("mu", 3), ("el", 3), ("tau", 3), ("jet", 4))); v = out.setdefault(k, [0.0, 0.0]); v[0] += w[i]; v[1] += w[i] ** 2
        count(obs, *A[:2], A[3], w * t0); r = P.prediction(e, M, fails, hlt, t0, w, np.zeros(len(e), np.int64), None)
        if r: count(pre, r[0], r[1], r[3], np.where(r[7], r[5], 0.0))
    X = json.load(open("config/xsec_2018.json"))[n]["xsec_pb"]; k = X * 59700 / sumg; json.dump(dict(sample=n, obs=[[list(q), v[0] * k, v[1] * k * k] for q, v in obs.items()], pre=[[list(q), v[0] * k, v[1] * k * k] for q, v in pre.items()]), open(sys.argv[5], "w"))
else:
    O, P = {}, {}
    for f in glob.glob(os.environ.get("SIDEBAND_DIR", ".cache/sideband") + "/*.json"):
        d = json.load(open(f))
        for D, k in ((O, "obs"), (P, "pre")):
            for q, v, e in d[k]: x = D.setdefault(tuple(q), [0.0, 0.0]); x[0] += v; x[1] += e
    def pr(name, sel):
        o = np.sum([v for q, v in O.items() if sel(q)] or [[0, 0]], 0); p = np.sum([v for q, v in P.items() if sel(q)] or [[0, 0]], 0); r = o[0] / p[0] if p[0] else np.nan; print(f"{name:32s} observed {o[0]:10.4g} ± {o[1]**.5:8.2g}   predicted {p[0]:10.4g} ± {p[1]**.5:8.2g}   ratio {r:.2f} ± {abs(r)*np.hypot(o[1]**.5/max(o[0],1e-9), p[1]**.5/max(abs(p[0]),1e-9)):.2f}")
    for i, k in enumerate(("muon", "electron", "tau")):
        pr(f"exactly one {k}", lambda q: q[i] == 1 and sum(q[:3]) == 1)
        for j in range(5): pr(f"  with {j}{'+' if j == 4 else ''} jets", lambda q: q[i] == 1 and sum(q[:3]) == 1 and q[3] == j)
    pr("two leptons or taus", lambda q: sum(q[:3]) == 2); pr("three or more", lambda q: sum(q[:3]) >= 3)
