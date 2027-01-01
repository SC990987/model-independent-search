"""Corrections of the simulation that a comparison with collision data needs: scale factors with uncertainties, and event vetoes.

Every number is read from the official CMS correction files named in config/year_<year>.json ("corrections"). An object for which no official
factor exists gets the factor 1 and is COUNTED (column "missing"): the sum over events of weight x number of such objects is stored, so that
an uncertainty per object can still be assumed afterwards without running the jobs again. These are: isolated electrons below 10 GeV,
muons below 15 GeV (isolation only), not isolated electrons (ID), low-pT electrons, boosted taus, tagged large-radius jets outside the pT
range of the measurement.
Factors apply to objects that are selected AND real (matched to the generated particle the factor was measured for).

Weight columns (each is the ratio of the varied to the nominal event weight; "up" variations, the "down" one is taken as the mirror image,
except where both are listed):
"""
import numpy as np, awkward as ak
from .defs import *
WCOLS = ["mu", "el", "gam", "tau", "btag_hf", "btag_lf", "ctag", "puid", "fattag", "pileup_up", "pileup_dn", "prefire_up", "prefire_dn",
         "muR05_muF05", "muR05_muF1", "muR1_muF05", "muR1_muF2", "muR2_muF1", "muR2_muF2", "pdf", "trigger", "missing"]
NW = len(WCOLS)
SHIFTS = ["jes_up", "jes_dn", "jer_up", "jer_dn", "unc_up", "unc_dn", "tes_up", "tes_dn"]
SCALE9 = [0, 1, 3, 5, 7, 8]              # entries of LHEScaleWeight behind the six scale columns (order: mis/theory.py)
NSUB = 8                                 # energy shifts are run on one event in NSUB (chosen by a hash); the same events also fill "sub_nominal"
SYS = ["nominal"] + WCOLS + ["sub_nominal"] + SHIFTS; NSYS = len(SYS); S_SUB = 1 + NW
C_MU, C_EL, C_LOWEL, C_GAM, C_TAU, C_BTAU, C_FAT, C_JET, C_MET = range(9)      # collection an object came from
BPT = np.array([20., 30., 50., 70., 100., 140., 200., 300., 600., 1000.]); BETA = np.array([0.0, 1.5, 2.5])      # bins of the tagging efficiencies

def flat(coll, *names): return [ak.to_numpy(ak.flatten(coll[n])).astype(float) for n in names]
def _prod(x, ev, n):
    """Product of the per-object values x over the objects of each event (ev: event number of each object)."""
    out = np.zeros(n); np.add.at(out, ev, np.log(np.maximum(x, 1e-6))); return np.exp(out)

def eff_bin(flav, eta, pt):
    f = np.where(flav == 5, 2, np.where(flav == 4, 1, 0)); return f, np.clip(np.digitize(np.abs(eta), BETA) - 1, 0, len(BETA) - 2), np.clip(np.digitize(pt, BPT) - 1, 0, len(BPT) - 2)

def gen_match_fat(ev, eta, phi, cnt):
    """Per large-radius jet: (real hadronic top, real W/Z/H) = generated particle (last copy, decaying to quarks) within 0.6."""
    g = ev.GenPart; a = abs(g.pdgId); last = (g.statusFlags >> 13 & 1) == 1; mom = g.genPartIdxMother; q = a <= 5
    out = []
    # a boson or top decays hadronically if a quark has it as mother (W from the top for the top)
    m1 = ak.where(mom >= 0, mom, 0); qv = q & (mom >= 0) & ((a[m1] == 24) | (a[m1] == 23) | (a[m1] == 25)); isv = ak.zeros_like(a) == 1; idx = ak.local_index(a)
    vb = m1[qv]
    for test in (6, 0):
        if test == 6:                                              # quark <- W <- top
            w = vb[a[vb] == 24]
            for _ in range(6): mm = mom[w]; ok = mm >= 0; mm = ak.where(ok, mm, 0); w = ak.where(ok & (a[mm] == 24), mm, w)
            t = mom[w]; ok = t >= 0; t = ak.where(ok, t, 0)[ok]; t = t[a[t] == 6]; ge, gp = g.eta[t], g.phi[t]
        else: ge, gp = g.eta[vb], g.phi[vb]
        je, jp = ak.unflatten(eta, cnt), ak.unflatten(phi, cnt); p = ak.cartesian([je, ge], nested=True); r = ak.cartesian([jp, gp], nested=True)
        d = np.hypot(p["0"] - p["1"], (r["0"] - r["1"] + np.pi) % (2 * np.pi) - np.pi); out.append(ak.to_numpy(ak.flatten(ak.any(d < 0.6, axis=2))).astype(bool))
    return out

def eff_map(C, group):
    """Tagging efficiencies [tag b/c][flavour l/c/b][eta][pt] from simulation (scripts/btag_eff.py) for the kind of process of this sample."""
    E = C["btag_eff"]; return np.array(E["maps"][E["groups"].get(group, "other")])

def object_factors(ev, C, group, off, typ, X, iso, coll, src):
    """Central factor per event, dict of relative 'up' ratios per event, number of objects without an official factor."""
    n = len(off) - 1; cs = C["cs"]; en = np.repeat(np.arange(n), np.diff(off)); W = np.ones(n); R = {k: np.ones(n) for k in WCOLS[:9]}; miss = np.zeros(n)
    def put(sel, sf, up, key):
        nonlocal W
        if sel.any(): e = en[sel]; W = W * _prod(sf, e, n); R[key] = R[key] * _prod(np.where(sf > 0, up / np.where(sf > 0, sf, 1), 1.0), e, n)
    # muons: tracker-muon reconstruction x medium ID x isolation (Z events, pT > 15); medium or soft ID from J/psi events below; real muons only
    s = coll == C_MU
    if s.any():
        i = src[s]; pt, eta = flat(ev.Muon, "pt", "eta"); fl = flat(ev.Muon, "genPartFlav")[0][i]; med = flat(ev.Muon, "mediumId")[0][i] > 0; pt, eta, isol = pt[i], np.clip(eta[i], -2.399, 2.399), iso[s] > 0; hi = pt >= 15
        sf = np.ones(len(i)); er = np.zeros(len(i)); q = np.clip(pt, 15.01, 199.); lo = np.clip(pt, 2.01, 39.)
        def ev2(c, name, x, m):
            a = np.ones(len(i)); b = np.zeros(len(i))
            if m.any(): a[m] = c[name].evaluate(eta[m], x[m], "nominal"); b[m] = np.abs(c[name].evaluate(eta[m], x[m], "systup") - a[m])
            return a, b
        real = fl > 0
        for c, name, x, m in ((cs["mu_z"], "NUM_TrackerMuons_DEN_genTracks", np.clip(pt, 40.01, 199.), hi & real), (cs["mu_z"], "NUM_MediumID_DEN_TrackerMuons", q, hi & med & real), (cs["mu_z"], "NUM_TightRelIso_DEN_MediumID", q, hi & isol & real),
                              (cs["mu_jpsi"], "NUM_MediumID_DEN_TrackerMuons", lo, ~hi & med & real), (cs["mu_jpsi"], "NUM_SoftID_DEN_TrackerMuons", np.where(hi, np.clip(pt, 15, 39), lo), ~med & real)):
            a, b = ev2(c, name, x, m); er = np.hypot(er, b / a); sf *= a
        put(s, sf, sf * (1 + er), "mu"); np.add.at(miss, en[s], (isol & ~hi & real).astype(float))
    # electrons: reconstruction x ID (90% working point with isolation)
    s = coll == C_EL
    if s.any():
        i = src[s]; pt, eta, d = flat(ev.Electron, "pt", "eta", "deltaEtaSC"); fl = flat(ev.Electron, "genPartFlav")[0][i]; pt, eta, isol = pt[i], (eta + d)[i], iso[s] > 0; real = (fl > 0) & (pt >= 10); c = cs["el"]["UL-Electron-ID-SF"]; sf = np.ones(len(i)); er = np.zeros(len(i))
        for wp, m in (("RecoBelow20", real & (pt < 20)), ("RecoAbove20", real & (pt >= 20)), ("wp90iso", real & isol)):
            if m.any(): a = c.evaluate("2018", "sf", wp, eta[m], pt[m]); er[m] = np.hypot(er[m], (c.evaluate("2018", "sfup", wp, eta[m], pt[m]) - a) / a); sf[m] *= a
        put(s, sf, sf * (1 + er), "el"); np.add.at(miss, en[s], ((fl > 0) & ((pt < 10) | ~isol)).astype(float))
    np.add.at(miss, en[(coll == C_LOWEL) | (coll == C_BTAU)], 1.0)
    # photons: ID x electron veto; real photons
    s = coll == C_GAM
    if s.any():
        i = src[s]; pt, eta, fl = flat(ev.Photon, "pt", "eta", "genPartFlav"); pt, eta, real = pt[i], eta[i], fl[i] == 1; sf = np.ones(len(i)); er = np.zeros(len(i))
        if real.any():
            a = cs["pho"]["UL-Photon-ID-SF"].evaluate("2018", "sf", "wp90", eta[real], pt[real]); b = cs["pho"]["UL-Photon-ID-SF"].evaluate("2018", "sfup", "wp90", eta[real], pt[real]) - a; v = cs["pho"]["UL-Photon-CSEV-SF"]; eb = np.abs(eta[real]) < 1.5
            cv = {q: [v.evaluate("2018", q, "MVA", x) for x in ("EBInc", "EEInc")] for q in ("sf", "sfup")}; cen = np.where(eb, *cv["sf"]); up = np.where(eb, *cv["sfup"]) - cen; sf[real] = a * cen; er[real] = np.hypot(b / a, up / cen)
        put(s, sf, sf * (1 + er), "gam")
    # taus: against jets (real taus), electrons, muons
    s = coll == C_TAU
    if s.any():
        i = src[s]; pt, eta, dm, fl = flat(ev.Tau, "pt", "eta", "decayMode", "genPartFlav"); pt, eta, dm, fl = np.maximum(X[s, 0], 20.01), eta[i], dm[i].astype(int), fl[i].astype(int); sf = np.ones(len(i)); er = np.zeros(len(i)); m = fl == 5
        if m.any(): c = cs["tau"]["DeepTau2017v2p1VSjet"]; a = c.evaluate(pt[m], dm[m], fl[m], "Medium", "VVLoose", "default", "pt"); er[m] = c.evaluate(pt[m], dm[m], fl[m], "Medium", "VVLoose", "up", "pt") / a - 1; sf[m] = a
        for name, wp, ms in (("DeepTau2017v2p1VSe", "VVLoose", (fl == 1) | (fl == 3)), ("DeepTau2017v2p1VSmu", "Tight", (fl == 2) | (fl == 4))):
            if ms.any(): c = cs["tau"][name]; a = c.evaluate(np.abs(eta[ms]), fl[ms], wp, "nom"); er[ms] = np.abs(c.evaluate(np.abs(eta[ms]), fl[ms], wp, "up") / a - 1); sf[ms] = a
        put(s, sf, sf * (1 + er), "tau")
    # jets: pileup ID below 50 GeV; b and c tags
    s = coll == C_JET
    if s.any():
        i = src[s]; pt, eta, fl, gj = flat(ev.Jet, "pt", "eta", "hadronFlavour", "genJetIdx"); pr, eta, fl, gj = np.clip(X[s, 0], 20.01, 999.), eta[i], fl[i].astype(int), gj[i]; t = typ[s]; e = en[s]
        m = (pr < 50) & (gj >= 0); c = cs["jmar"]["PUJetID_eff"]; sf = np.ones(len(i)); up = np.ones(len(i))
        if m.any(): sf[m] = c.evaluate(eta[m], pr[m], "nom", "L"); up[m] = c.evaluate(eta[m], pr[m], "up", "L")
        put(s, sf, np.where(m, up, sf), "puid")
        m = np.abs(eta) < 2.5; eta, pr, fl, t = eta[m], pr[m], fl[m], t[m]; ae = np.abs(eta); e = e[m]; hf = fl > 0; k = len(eta)
        if k:
            def tag(c, name, flv, x, sy):                           # c-tag file: one method per flavour
                r = np.ones(k)
                for f, meth, y in flv:
                    q = fl == f
                    if q.any(): r[q] = c[name].evaluate(sy, *([meth] if meth else []), "M", f, ae[q], y[q])
                return r
            xb = np.clip(pr, 20.01, 999.); xc = np.clip(pr, 25.01, 249.); E = eff_map(C, group); f, a, p = eff_bin(fl, eta, pr); eb, ec = E[0][f, a, p], E[1][f, a, p]; B = {}; K = {}
            for sy in ("central", "up"): B[sy] = np.where(hf, tag(cs["btag"], "deepJet_comb", ((4, "", xb), (5, "", xb)), xb, sy), tag(cs["btag"], "deepJet_incl", ((0, "", xb),), xb, sy)); K[sy] = tag(cs["ctag"], "deepJet_wp", ((0, "incl", xb), (4, "wcharm", xc), (5, "TnP", xb)), xb, sy)
            def w(sb, sc): return np.where(t == JB, sb, np.where(t == JC, sc, np.maximum(1 - sb * eb - sc * ec, 1e-3) / np.maximum(1 - eb - ec, 1e-3)))
            c0 = w(B["central"], K["central"]); W = W * _prod(c0, e, n)
            R["btag_hf"] = _prod(w(np.where(hf, B["up"], B["central"]), K["central"]) / c0, e, n); R["btag_lf"] = _prod(w(np.where(hf, B["central"], B["up"]), K["central"]) / c0, e, n); R["ctag"] = _prod(w(B["central"], K["up"]) / c0, e, n)
    # tagged large-radius jets
    s = (coll == C_FAT) & (typ >= FV) & (typ <= FT)
    if s.any():
        i = src[s]; eta, phi, nb_ = flat(ev.FatJet, "eta", "phi", "nBHadrons"); top, vb = gen_match_fat(ev, eta, phi, ak.num(ev.FatJet.pt)); eta, pt, t = np.clip(eta[i], -2.49, 2.49), X[s, 0], typ[s]; sf = np.ones(len(i)); up = np.ones(len(i)); ms = np.zeros(len(i))
        for ty, real, c, name, wp, lo, hi in ((FT, top[i], cs["jmar"], "ParticleNet_Top_Nominal", C["wp"]["top"], 300., 1200.), (FV, vb[i], cs["jmar"], "ParticleNet_W_MD", C["wp"]["vqq"], 200., 800.), (FB, vb[i] & (nb_[i] >= 2), cs["ak8bb"], "particleNetMD_XbbvsQCD_comb", C["wp"]["xbb"], 450., 1e5)):
            m = (t == ty) & real; ms[m & ((pt < lo) | (pt > hi))] = 1
            if m.any():
                x = np.clip(pt[m], lo + 0.01, hi - 0.01)
                if ty == FB: sf[m] = c[name].evaluate("central", wp, x); up[m] = c[name].evaluate("up", wp, x)
                else: sf[m] = c[name].evaluate(eta[m], x, "nom", wp); up[m] = c[name].evaluate(eta[m], x, "up", wp)
        put(s, sf, up, "fattag"); np.add.at(miss, en[s], ms)
    return W, R, miss

def event_ratios(ev, C, g):
    """Ratios for pileup, L1 prefiring, renormalisation/factorisation scale and PDF. pdf: 1 + the r.m.s. spread of this event's PDF weights. The sum
    of (weight x spread) over events is an upper bound of the PDF uncertainty of any bin (triangle inequality), so one column is enough
    where the exact answer would need a hundred. Samples without these weights get 1."""
    n = len(ev); R = {}; c = C["cs"]["pu"][C["corrections"]["pu_name"]]; mu = np.clip(ak.to_numpy(ev.Pileup.nTrueInt).astype(float), 0, 98); p0 = c.evaluate(mu, "nominal"); pre = ak.to_numpy(ev.L1PreFiringWeight.Nom).astype(float)
    safe = lambda a, b: np.where(b > 0, a / np.where(b > 0, b, 1), 1.0)
    R["pileup_up"], R["pileup_dn"] = safe(c.evaluate(mu, "up"), p0), safe(c.evaluate(mu, "down"), p0); R["prefire_up"], R["prefire_dn"] = safe(ak.to_numpy(ev.L1PreFiringWeight.Up).astype(float), pre), safe(ak.to_numpy(ev.L1PreFiringWeight.Dn).astype(float), pre)
    for k in WCOLS[13:20]: R[k] = np.ones(n)
    if "LHEScaleWeight" in ev.fields:
        q = ak.to_numpy(ak.num(ev.LHEScaleWeight))
        if n and q.min() == q.max() and q[0] in (8, 9):
            x = ak.to_numpy(ev.LHEScaleWeight).astype(float)
            if q[0] == 8: x = np.concatenate([x[:, :4], np.ones((n, 1)), x[:, 4:]], 1)
            for k, j in zip(WCOLS[13:19], SCALE9): R[k] = np.clip(np.where(np.isfinite(x[:, j]), x[:, j], 1.0), 0.0, 10.0)
    if "LHEPdfWeight" in ev.fields:
        q = ak.to_numpy(ak.num(ev.LHEPdfWeight))
        if n and q.min() == q.max() and q[0] >= 100:
            x = ak.to_numpy(ev.LHEPdfWeight).astype(float)[:, :101]; d = x[:, 1:] - x[:, :1]; doc = str(ev.LHEPdfWeight.__doc__ or ""); hess = "LHA IDs 3209" not in doc          # Hessian: root of the sum of squares; replicas (320900): standard deviation
            d = np.where(np.isfinite(d).all(1)[:, None], d, 0.0); R["pdf"] = 1 + np.clip(np.sqrt((d ** 2).sum(1)) if hess else d.std(1), 0.0, 2.0)
    return R
