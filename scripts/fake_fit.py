"""Misidentification factors F = pass / just-fail from the QCD control regions (docs/control_regions.md; rows made by mis/control.py).
  fake_fit.py closure SIMDIR           F measured in simulated QCD, tested on misidentified objects in simulated W+jets and top pairs (no collision data)
  fake_fit.py fit SIMDIR DATADIR       F measured in collision data; writes config/fakes_<year>.json"""
import sys, glob, json, os, numpy as np; sys.path.insert(0, ".")
from mis.control import COLS, REG, LEP, JETS, TAUTAU
from mis.merge import norms
c = {k: i for i, k in enumerate(COLS)}; PT = {"mu": [3, 5, 7, 10, 15, 20, 26, 35, 50, 1000], "el": [5, 7, 10, 15, 20, 25, 32, 43, 60, 1000], "tau": [20, 25, 30, 40, 50, 70, 100, 2000], "mu_A": [10, 15, 20, 26, 35, 50, 1000], "el_B": [10, 15, 20, 25, 32, 43, 60, 1000], "mu_trig": [10, 15, 20, 26, 35, 50, 1000], "el_trig": [15, 25, 32, 43, 60, 1000], "tau_trig": [50, 60, 75, 100, 2000]}
ETA = {"mu": [0, 1.2, 2.4], "el": [0, 1.479, 2.5], "tau": [0, 1.5, 2.3]}; REGS = {"mu": ["Gm"], "el": ["Ge"], "mu_A": ["A"], "el_B": ["B"], "tau": ["E"], "mu_trig": ["C", "Ci"], "el_trig": ["D", "Di"], "tau_trig": ["F"]}; JET = 30.0; MCUT = 20.0; BINVAR = os.environ.get("BINVAR", "pt")          # "cone": see docs/control_regions.md, tried and dropped

def load(d, sim=True, drop=()):
    """All rows of a directory; simulation is weighted to the full luminosity. Returns rows and the group of each row."""
    S = json.load(open("config/samples_2018.json"))["samples"]; X = json.load(open("config/xsec_2018.json")); L = json.load(open("config/year_2018.json"))["lumi_fb"]; L = L["value"] if isinstance(L, dict) else L; F = {f: json.loads(str(np.load(f)["meta"])) for f in sorted(glob.glob(f"{d}/*.npz"))}; tot = {}
    F = {f: m for f, m in F.items() if bool(m["data"]) != sim}
    for m in F.values(): k = m["sample"] if not sim else S[m["sample"]]["primary"] + m["select"]; tot[k] = tot.get(k, 0) + m["sumgenw"]
    if sim:      # no process may be simulated twice: of the Z+jets samples only the inclusive one belongs here (mis/control.py)
        for st in json.load(open("config/year_2018.json"))["stitch"].values(): assert not {S[m["sample"]]["primary"] for m in F.values()} & (set(st["samples"]) - {st["inclusive"]}), "samples that are parts of the inclusive one"
    R, G = [], []
    for f, m in F.items():
        r = np.load(f)["R"]; r = (r[~reg(r, drop)] if drop else r).astype(np.float64)
        if sim:
            x = X[m["sample"]]["xsec_pb"]
            if x is None: continue
            r[:, c["w"]] *= x * L * 1000 / tot[S[m["sample"]]["primary"] + m["select"]]
        R.append(r); G.append(np.full(len(r), m["group"] if not m["process"].startswith("QCD_") else m["process"], object))
    return (np.concatenate(R), np.concatenate(G)) if R else (np.zeros((0, len(COLS))), np.zeros(0, object))

def path_lumi():
    """Recorded luminosity (1/pb) of every prescaled path: brilcalc answers in .cache/bril/lp (24 parts of the year each)."""
    T, n = {}, {}
    for f in glob.glob(".cache/bril/lp/*.csv"):
        p = os.path.basename(f)[:-4].split("__")[0]; n[p] = n.get(p, 0) + 1
        for l in open(f):
            q = l.strip().split(",")
            if l[0] != "#" and len(q) >= 6: T[p] = T.get(p, 0) + float(q[-1])
    for p, k in n.items(): assert k == 24, (p, k, "parts of the year")
    return T

def reg(R, names): return np.isin(R[:, 0], [REG[n] for n in names])
def tab(R, kind, extra=None):
    """[pass/fail][eta][pt] sums of w and w^2"""
    k = kind.split("_")[0]; w = R[:, c["w"]]; i = np.clip(np.digitize(R[:, c[BINVAR]], PT[kind]) - 1, 0, len(PT[kind]) - 2); j = np.clip(np.digitize(R[:, c["abseta"]], ETA[k]) - 1, 0, 1); p = (R[:, c["passes"]] == 0).astype(int); n = len(PT[kind]) - 1; b = (p * 2 + j) * n + i; return np.stack([np.bincount(b, x, 4 * n).reshape(2, 2, n) for x in (w, w * w)])
def ratio(T):
    a, b = T[0]; va, vb = T[1]; ok = (a > 0) & (b > 0); f = np.where(ok, a / np.where(b > 0, b, 1), np.nan); return f, np.where(ok, f * np.sqrt(va / np.where(ok, a, 1) ** 2 + vb / np.where(ok, b, 1) ** 2), np.nan)
LEAD = {30: (200, 580), 45: (300, 580), 60: (96, 200)}      # leading jet in jet-triggered events: nominal range and two variations (below 580 GeV: apart from the triggered search classes)
def qcdcut(R, kind, jet=JET):
    j = R[:, c["jet_pt"]]; o = (R[:, c["mt"]] < MCUT) & (R[:, c["met"]] < (60 if kind in LEADK or kind == "tau_trig" else 20))
    return o & ((j > LEAD[jet][0]) & (j < LEAD[jet][1]) if kind in LEADK else (j > jet) | (kind == "tau_trig"))
LEADK = ("mu", "el", "tau")
MAXERR = 0.30          # neighbouring pT bins are merged, from the highest down, until the statistical error of F is below 30%
def groups(T):
    """For each eta bin a list of pT-bin groups [i, j) whose merged F has a relative statistical error below MAXERR. A rest at the low end joins the group above it."""
    out = []
    for e_ in range(T.shape[2]):
        g, j = [], T.shape[3]
        for i in range(T.shape[3] - 1, -1, -1):
            f, e = ratio(T[:, :, e_:e_ + 1, i:j].sum(3, keepdims=True))
            if np.isfinite(f[0, 0]) and e[0, 0] < MAXERR * f[0, 0]: g.append((i, j)); j = i
        if j: g = g[:-1] + [(0, g[-1][1])] if g else [(0, j)]
        out.append(g)
    return out
def merged(T, G_):
    """F and its error, constant within each group of bins."""
    f, e = np.full(T.shape[2:], np.nan), np.full(T.shape[2:], np.nan)
    for e_, g in enumerate(G_):
        for i, j in g: x, y = ratio(T[:, :, e_:e_ + 1, i:j].sum(3, keepdims=True)); f[e_, i:j] = x[0, 0]; e[e_, i:j] = y[0, 0]
    return f, e
def show(kind, f, e):
    for j in range(2): print(f"   |eta| {ETA[kind.split('_')[0]][j]}-{ETA[kind.split('_')[0]][j+1]}: " + " ".join(f"{PT[kind][i]}+:{f[j,i]:.3f}±{e[j,i]:.3f}" for i in range(f.shape[1])))
QCD = {k: ["QCD_Mu", "QCD_bcToE", "QCD_HT"] for k in ("mu", "el", "tau")}      # all of them: the overlap removal gives every event to one sample

if sys.argv[1] == "closure":
    R, G = load(sys.argv[2]); print("rows per kind of process", {g: int((G == g).sum()) for g in set(G)}); res = {}; simF = {}
    for kind in ("mu", "el", "tau", "mu_A", "el_B"):
        k0 = kind.split("_")[0]; q = np.isin(G, QCD[k0]) if np.isin(G, QCD[k0]).any() else np.array([str(g).startswith("QCD") for g in G]); r = R[q & reg(R, REGS[kind])]; r0 = r[r[:, c["real"]] == 0]; r = r0[qcdcut(r0, kind)]; f, e = ratio(tab(r, kind)); print(f"\n{kind}: F in the control region of simulated QCD ({len(r)} candidates)"); show(kind, f, e)
        for jc in (45, 60):
            f2, e2 = ratio(tab(r0[qcdcut(r0, kind, jc)], kind)); print(f"   {'leading jet %d-%d' % LEAD[jc] if kind in LEADK else 'away jet > %d' % jc}: ratio to nominal", np.round(f2 / f, 2).tolist())
        # the decisive test: simulated QCD outside the control region, in bins of jet multiplicity and missing energy
        x0 = R[q & reg(R, ["X" + k0])]; x0 = x0[x0[:, c["pt"]] >= PT[kind][0]]; ok = np.isfinite(f)
        for name, col, B_ in (("jets", "path", [0, 1, 2, 3, 4, 6, 99]), ("MET", "met", [0, 20, 40, 60, 100, 1e9])):
            t = []
            for lo, hi in zip(B_[:-1], B_[1:]):
                T = tab(x0[(x0[:, c[col]] >= lo) & (x0[:, c[col]] < hi)], kind); o = np.where(ok, T[0, 0], 0).sum(); eo = np.where(ok, T[1, 0], 0).sum() ** 0.5; p = np.where(ok, T[0, 1] * f, 0).sum(); ep = (np.where(ok, T[1, 1] * f * f, 0).sum() + (np.where(ok, T[0, 1] * e, 0) ** 2).sum()) ** 0.5
                if o > 0 and p > 0: t.append(f"{lo:g}+: {o/p:.2f}±{o/p*np.hypot(eo/o, ep/p):.2f}")
            print(f"   QCD everywhere, observed/predicted by {name}: " + ", ".join(t))
        for g in ("WJets", "TT", "DY"):
            x = R[(G == g) & reg(R, ["X" + k0])]; x = x[(x[:, c["pt"]] >= PT[kind][0])]
            if not len(x): continue
            T = tab(x, kind); ok = np.isfinite(f); pred = (np.where(ok, T[0, 1] * f, 0)).sum(); ep = np.sqrt((np.where(ok, T[1, 1] * f ** 2, 0)).sum() + (np.where(ok, T[0, 1] * e, 0) ** 2).sum()); obs = np.where(ok, T[0, 0], 0).sum(); eo = np.sqrt(np.where(ok, T[1, 0], 0).sum()); print(f"   {g:6s} misidentified {kind}: observed {obs:.4g} ± {eo:.2g}, predicted {pred:.4g} ± {ep:.2g}, observed/predicted {obs/pred:.2f} ± {obs/pred*np.hypot(eo/obs, ep/pred):.2f}"); fx, ex = ratio(T); print("       F there / F in QCD:", np.round(fx / f, 2).tolist()); res[f"{kind} {g}"] = obs / pred
        simF[kind] = dict(pt=PT[kind], eta=ETA[k0], F=np.nan_to_num(f).round(5).tolist(), err=np.nan_to_num(e).round(5).tolist())
    # leptons and taus that had to fire the trigger themselves: their simulated factors are needed only by tests/test_sideband.py
    for kind in ("mu_trig", "el_trig", "tau_trig"):
        k0 = kind.split("_")[0]; q = np.isin(G, QCD[k0]); r = R[q & reg(R, REGS[kind])]; r = r[(r[:, c["real"]] == 0)]; r = r[qcdcut(r, kind)]; f, e = ratio(tab(r, kind)); print(f"\n{kind}: F in simulated QCD ({len(r)} candidates)"); show(kind, f, e); simF[kind] = dict(pt=PT[kind], eta=ETA[k0], F=np.nan_to_num(f).round(5).tolist(), err=np.nan_to_num(e).round(5).tolist())
    json.dump(res, open(".cache/ctl_closure.json", "w")); json.dump(simF, open(".cache/fakes_sim.json", "w"))
else:
    R, G = load(sys.argv[2], drop=("Xmu", "Xel", "Xtau")); D, _ = load(sys.argv[3], sim=False); keep = np.isin(G, ["WJets", "DY", "TT", "ST"]) & (R[:, c["real"]] == 1); Q_ = R[np.array([str(g).startswith("QCD") for g in G])]; R, G = R[keep], G[keep]; out = dict(closure_unc=dict(mu=0.5, el=1.0, tau=0.5), _closure="end-to-end closure in triggered simulated QCD events (tests/test_sideband.py run ... trig): muons 1.20 +- 0.27, electrons 2.4 +- 0.5 (+ 50% from the simulated factor), taus 1.22 +- 0.16; docs/control_regions.md", _source="scripts/fake_fit.py, collision data 2018, regions of docs/control_regions.md; F = pass / just fail; unc: relative uncertainty (statistics, away jet, W and Z subtraction added in quadrature)"); print(len(D), "candidates in data,", len(R), "real ones in simulation")
    # weight of every candidate = 1 / (part of the data set that was read x part of the luminosity in which the prescaled path was active); then all paths
    # and the simulation are on the same scale, the full luminosity
    DS = json.load(open("config/data_2018.json"))["samples"]; rd = {}; al = {}; PL = path_lumi(); full = sum(json.load(open(".cache/bril/lumi_by_run.json")).values())
    for d_ in DS.values(): al[d_["pd"]] = al.get(d_["pd"], 0) + d_["nevents"]
    for f_ in glob.glob(f"{sys.argv[3]}/*.npz"): m_ = json.loads(str(np.load(f_)["meta"])); rd[m_["data"]] = rd.get(m_["data"], 0) + m_["events"]
    PDOF = {"E": "JetHT", "Gm": "JetHT", "Ge": "JetHT", "F": "Tau", **{r_: v_[1] for r_, v_ in LEP.items()}}; NAME = {**{r_: [q_ for q_, _ in JETS] for r_ in ("E", "Gm", "Ge")}, "F": [TAUTAU], **{r_: [q_[0] for q_ in v_[2]] for r_, v_ in LEP.items()}}; print("part of each data set read:", {k_: round(v_ / al[k_], 3) for k_, v_ in rd.items()})
    for r_, names in NAME.items():
        for i_, q_ in enumerate(names):
            m = reg(D, [r_]) & (D[:, c["path"]] == i_)
            if not m.any(): continue
            fr = PL.get(q_, full) / full * rd[PDOF[r_]] / al[PDOF[r_]]; D[m, c["w"]] /= fr; w_ = lambda z: reg(z, [r_]) & (z[:, c["path"]] == i_) & (z[:, c["mt"]] > 70) & (z[:, c["mt"]] < 120) & (z[:, c["met"]] > 30) & (z[:, c["passes"]] == 1); nd, ns = D[w_(D), c["w"]].sum(), R[w_(R), c["w"]].sum(); nq = Q_[w_(Q_), c["w"]].sum() if len(Q_) else 0
            print(f"   {r_:2s} {q_:45s} luminosity {PL.get(q_, full):10.2f} /pb, {int(m.sum()):8d} candidates" + (f"; W region: data {nd:.3g}, simulated real leptons {ns:.3g}, simulated QCD {nq:.2g}, data/(sum) {nd/(ns+nq):.2f} ({int(w_(D).sum())} candidates)" if ns > 0 and nd > 0 else ""))
    GR = {}
    for kind, regs in REGS.items():
        d = D[reg(D, regs)]; r = R[reg(R, regs)]
        if not len(d): print(kind, "no data"); out[kind] = None; continue
        def F(jc, scale=1.0): T = tab(d[qcdcut(d, kind, jc)], kind); S = tab(r[qcdcut(r, kind, jc)], kind); Q = T.copy(); Q[0] -= S[0] * scale; Q[1] += S[1] * scale ** 2; GR.setdefault(kind, groups(Q)); return merged(Q, GR[kind]), S[0] / np.maximum(T[0], 1e-9)
        (f, e), con = F(JET); n_ = int(qcdcut(d, kind).sum()); print(f"\n{kind}: {n_} candidates in the control region"); show(kind, f, e); print("   merged pT bins", [[f"{PT[kind][i]}-{PT[kind][j]}" for i, j in g[::-1]] for g in GR[kind]]); print("   real leptons (simulation) as a part of the passing ones", np.round(con[0], 3).tolist())
        rel = [e / f]
        if kind != "tau_trig": rel.append(np.nanmax(np.abs([F(j)[0][0] / f - 1 for j in (45, 60)]), 0)); print("   largest change with the away jet", np.round(rel[-1], 2).tolist())
        rel.append(np.nanmax(np.abs([F(JET, z)[0][0] / f - 1 for z in (0.7, 1.3)]), 0)); print("   change with W, Z subtraction +-30%", np.round(rel[-1], 2).tolist()); u = np.sqrt(np.nansum(np.square(rel), 0)); bad = ~np.isfinite(f); f = np.where(bad, 0.0, f); u = np.where(bad, 1.0, u)
        out[kind] = dict(pt=PT[kind], eta=ETA[kind.split("_")[0]], F=f.round(5).tolist(), unc=u.round(3).tolist())
    json.dump(out, open(os.environ.get("FAKES_OUT", "config/fakes_2018.json"), "w"), indent=1)
