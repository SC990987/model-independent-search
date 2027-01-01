"""Where does each trigger path reach its plateau, in simulation?   trigger_turnon.py run SAMPLE FILE NEVENTS OUT.json | trigger_turnon.py fit
For every condition of a path the efficiency is measured in bins of the reconstructed quantity, for events that satisfy the other conditions of the
path with a margin of 20%. Rule: plateau x (1 + erf((x - m) / (sqrt(2) s))) / 2 is fitted (binomial likelihood) between 0.3 and 3 times the nominal
threshold; the offline minimum is the value where the fitted curve reaches 95% of its plateau, rounded up to 1 GeV (5 GeV above 100 GeV).
(A first rule, "from here on every bin is within one standard deviation of 95% of the plateau", was dropped for a statistical reason: with about 40 bins a
perfectly flat plateau passes it with a probability of 0.84^40 = 0.1%. It gave, for example, 375 GeV for IsoMu24.)"""
import sys, json, glob, numpy as np; sys.path.insert(0, ".")
JP = [2.9, 3.3]; PS = [3.35, 4.05]; UP = [8.5, 11.5]
# path: primary data set, conditions (kind, rank, nominal online threshold)
PATHS = {"IsoMu24": ("SingleMuon", [("mu", 1, 24)]), "Mu50": ("SingleMuon", [("mu", 1, 50)]), "Ele32_WPTight_Gsf": ("EGamma", [("el", 1, 32)]), "Ele115_CaloIdVT_GsfTrkIdT": ("EGamma", [("el", 1, 115)]),
 "Ele23_Ele12_CaloIdL_TrackIdL_IsoVL": ("EGamma", [("el", 1, 23), ("el", 2, 12)]), "Photon200": ("EGamma", [("gam", 1, 200)]), "Diphoton30_22_R9Id_OR_IsoCaloId_AND_HE_R9Id_Mass90": ("EGamma", [("gam", 1, 30), ("gam", 2, 22)]),
 "Mu17_TrkIsoVVL_Mu8_TrkIsoVVL_DZ_Mass3p8": ("DoubleMuon", [("mu", 1, 17), ("mu", 2, 8)]), "TripleMu_12_10_5": ("DoubleMuon", [("mu", 1, 12), ("mu", 2, 10), ("mu", 3, 5)]),
 "Mu23_TrkIsoVVL_Ele12_CaloIdL_TrackIdL_IsoVL": ("MuonEG", [("mu", 1, 23), ("el", 1, 12)]), "Mu8_TrkIsoVVL_Ele23_CaloIdL_TrackIdL_IsoVL_DZ": ("MuonEG", [("mu", 1, 8), ("el", 1, 23)]),
 "Dimuon25_Jpsi": ("Charmonium", [("mumu", JP, 25)]), "Dimuon20_Jpsi_Barrel_Seagulls": ("Charmonium", [("mumu", JP, 20)]), "Dimuon18_PsiPrime": ("Charmonium", [("mumu", PS, 18)]),
 "Dimuon12_Upsilon_y1p4": ("MuOnia", [("mumu", UP, 12)]), "Dimuon24_Upsilon_noCorrL1": ("MuOnia", [("mumu", UP, 24)]), "DoubleMediumChargedIsoPFTauHPS35_Trk1_eta2p1_Reg": ("Tau", [("tau", 1, 35), ("tau", 2, 35)]),
 "PFHT1050": ("JetHT", [("ht", 1, 1050)]), "PFJet500": ("JetHT", [("jet", 1, 500)]), "AK8PFJet500": ("JetHT", [("fat", 1, 500)]), "AK8PFJet400_TrimMass30": ("JetHT", [("fat", 1, 400)]), "PFMET120_PFMHT120_IDTight": ("MET", [("met", 1, 120)])}
key = lambda p, q: f"{p}|{q[0]}|{q[1] if not isinstance(q[1], list) else '-'.join(map(str, q[1]))}"
B = np.concatenate([np.arange(0, 60, 2), np.arange(60, 200, 10), np.arange(200, 1000, 25), np.arange(1000, 1600, 50), [1e9]])
if sys.argv[1] == "run":
    import awkward as ak
    from mis import reader, objects, trigger as T; from mis.config import load
    C = load(); C["triggers"] = dict(paths={p: 0 for p in PATHS}); f, n = sys.argv[3], int(sys.argv[4]); H = {}; ne = 0
    for u, a, b, ev in reader.chunks(f, 0, n, 25000):
        M = objects.prepare(ev, C); off, typ, X, iso = objects.build(*M, np.zeros(objects.ND)); O = T.Objects(off, typ, X, iso, M[8]); h = T.fired(ev, C); ne += len(ev)
        for p, (pd, need) in PATHS.items():
            if p not in h: continue
            for q in need:
                m = np.ones(len(ev), bool)
                for r in need:
                    if r is not q: m &= O.value(r[0], r[1]) > 1.2 * r[2]
                x = O.value(q[0], q[1]); m &= x > 0; k = key(p, q); t = H.setdefault(k, np.zeros((2, len(B) - 1))); t[0] += np.histogram(x[m], B)[0]; t[1] += np.histogram(x[m & h[p]], B)[0]
    json.dump(dict(sample=sys.argv[2], events=ne, H={k: v.tolist() for k, v in H.items()}), open(sys.argv[5], "w"))
else:
    H = {}
    for f in sorted(glob.glob(".cache/turnon/*.json")):
        for k, v in json.load(open(f))["H"].items(): H[k] = H.get(k, 0) + np.array(v)
    from scipy.optimize import minimize; from scipy.special import erf
    X = np.append((B[:-2] + B[1:-1]) / 2, B[-2] * 1.1); out = {}
    def fit(a, h, th):
        m = (X > 0.3 * th) & (X < 3 * th) & (a > 0); x, n, k = X[m], a[m], h[m]
        if n[x > 1.3 * th].sum() < 30: return None
        f = lambda q: np.clip(q[0] / 2 * (1 + erf((x - q[1]) / (np.sqrt(2) * abs(q[2]) + 1e-6))), 1e-6, 1 - 1e-6); nll = lambda q: -(k * np.log(f(q)) + (n - k) * np.log(1 - f(q))).sum() if 0 < q[0] < 1 else 1e12
        p0 = min(max(k[x > 1.3 * th].sum() / n[x > 1.3 * th].sum(), 0.02), 0.98); r = min((minimize(nll, [p0, m0 * th, w * th], method="Nelder-Mead", options=dict(maxiter=4000, xatol=1e-4, fatol=1e-4)) for m0 in (0.9, 1.0, 1.2) for w in (0.03, 0.15)), key=lambda r: r.fun)
        v = r.x[1] + 1.6449 * abs(r.x[2]); e = f(r.x); step = 1 if v < 100 else 5; chi = ((k - n * e) ** 2 / np.maximum(n * e * (1 - e), 0.25)).sum()
        return float(np.ceil(v / step) * step), float(r.x[0]), float(r.x[1]), float(abs(r.x[2])), chi / max(len(x) - 3, 1), int(n[x > 1.3 * th].sum())
    for p, (pd, need) in PATHS.items():
        res = []
        for q in need:
            a, h = H.get(key(p, q), np.zeros((2, len(B) - 1))); r = fit(a, h, q[2]); res.append([q[0], q[1], r and r[0], dict(online=q[2], fit=r and [round(z, 3) for z in r[1:]])])
        out[p] = dict(pd=pd, need=res); print(f"{p:50s} {pd:10s} " + "; ".join(f"{r[0]}{r[1] if not isinstance(r[1], list) else ''} {r[3]['online']} -> {r[2]} (plateau, middle, width, chi2/n, events: {r[3]['fit']})" for r in res))
    json.dump(out, open(".cache/turnon_result.json", "w"), indent=1)
