"""Remove events simulated twice in different samples, using generator information.

Principle: an event is taken from the dedicated sample only where that sample's matrix element can produce it; everywhere else it stays in
the inclusive sample. Both samples of a pair apply the SAME generator-level test, so every event is in exactly one of them.
tests/test_overlap.py checks this in bins of photon pT and of the distance to the nearest lepton: what is removed from one sample must be
what is kept in the other.

Matrix-element cuts of the dedicated samples (measured in the files with scripts/probe_gen.py and .cache/audit/lhe_cuts.py unless a paper is given):
  W gamma (WGToLNuG_01J_5f)            photon pT > 15, charged lepton pT > 15, dR(photon, lepton) > 0.05
  Z gamma (ZGToLLG_01J_5f)             photon pT > 15, both leptons pT > 15, m(ll) > 30, dR > 0.05   (dR and pT: also arXiv:2201.07301 Sec. 3)
  Z gamma (..._lowMLL_lowGPt)          photon pT > ~9, m(ll) > 10, no lepton pT cut, dR > 0.05
  Z(nunu) gamma                        photon pT > ~10
  tt gamma (TTGamma_*, LO 2->7)        photon pT > 10, |eta| < 5, dR > 0.1 to each of the seven final-state particles (arXiv:2107.01508 Sec. 3)
  gamma + jets (GJets_DR-0p4)          photon pT > 25, dR(photon, parton) > 0.4
  diphoton (Sherpa)                    m(gamma gamma) > 40; photons down to about 10 GeV
  WW gamma, WZ gamma                   photon pT > 20 (1% of events below, |eta| up to 3.2: left in both samples, a negligible double count)
QCD: the muon-enriched samples let pions and kaons decay in the generator, the HT-binned samples leave that to the detector simulation, where
it is not in the generator record. Muons from pion/kaon decay are therefore taken from the HT-binned samples (they cannot be removed there),
and the muon-enriched samples are used only for events with a muon of another origin (heavy flavour, mostly).
"""
import numpy as np, awkward as ak
# process: (photon pT, |eta|, dR to hard-process leptons, dR to hard-process quarks (0: not required), lepton rule, keep events with a hard photon?)
PHOTON = {
 "DY_M50": (15, 2.6, 0.05, 0, "ll", False), "DY_M10to50": (15, 2.6, 0.05, 0, "ll", False),
 "ZG": (15, 2.6, 0.05, 0, "ll", True), "ZG_lowMLL": (15, 2.6, 0.05, 0, "ll", True),
 "WJets": (15, 2.6, 0.05, 0, "l", False), "WG": (15, 2.6, 0.05, 0, "l", True),
 "ZNuNu": (15, 2.6, 0.05, 0, "", False), "ZNuNuG": (15, 2.6, 0.05, 0, "", True),
 "TT": (10, 5.0, 0.1, 0.1, "", False), "TTG": (10, 5.0, 0.1, 0.1, "", True),
 "WW": (20, 2.6, 0.05, 0, "", False), "WZ": (20, 2.6, 0.05, 0, "", False)}
LEP_PT, MLL_ZG, MLL_LOW, DIPHOTON_M = 15.0, 30.0, 10.0, 40.0

def _dphi(a, b): return (a - b + np.pi) % (2 * np.pi) - np.pi

def prompt_photons(gen, pt, eta):
    return gen[(gen.pdgId == 22) & (gen.status == 1) & ((gen.statusFlags & 1) == 1) & (gen.pt > pt) & (abs(gen.eta) < eta)]

def isolated(ph, others, dr):
    p = ak.cartesian([ph, others], nested=True); d = np.hypot(p["0"].eta - p["1"].eta, _dphi(p["0"].phi, p["1"].phi))
    return ph[ak.all(d > dr, axis=2)]

def _islep(g): return (abs(g.pdgId) == 11) | (abs(g.pdgId) == 13) | (abs(g.pdgId) == 15)

def final_leptons(g):
    """Charged leptons of the hard process after all photon radiation (taus before their decay)."""
    f = g.statusFlags; return g[_islep(g) & ((f & 1) == 1) & ((f >> 8 & 1) == 1) & ((f >> 13 & 1) == 1)]

def hard_photon(g, pt, eta, drl, drq):
    f = g.statusFlags; lep = g[_islep(g) & ((f & 1) == 1) & ((f >> 8 & 1) == 1)]; ph = isolated(prompt_photons(g, pt, eta), lep, drl)
    if drq: ph = isolated(ph, g[(abs(g.pdgId) <= 5) & (g.status == 23) & ((f >> 8 & 1) == 1)], drq)
    return ak.to_numpy(ak.num(ph.pt)) > 0

def lepton_region(g):
    """(softest final lepton pT, mass of the two leading final leptons; -1 if there are not two)"""
    l = final_leptons(g); l = l[ak.argsort(l.pt, axis=1, ascending=False)]; ptmin = ak.to_numpy(ak.fill_none(ak.min(l.pt, axis=1), -1.0)); l2 = ak.pad_none(l, 2)
    m = np.sqrt(np.maximum(0, 2 * l2.pt[:, 0] * l2.pt[:, 1] * (np.cosh(l2.eta[:, 0] - l2.eta[:, 1]) - np.cos(l2.phi[:, 0] - l2.phi[:, 1]))))
    return ptmin, ak.to_numpy(ak.fill_none(m, -1.0))

def ancestor_is(g, sel, test, depth=12):
    """For the particles picked by `sel`: does any ancestor pass test(|pdgId|)?"""
    idx = ak.local_index(g.pt)[sel]; out = ak.zeros_like(idx, dtype=bool); cur = g.genPartIdxMother[sel]
    for _ in range(depth):
        ok = cur >= 0; safe = ak.where(ok, cur, 0); out = out | (ok & test(abs(g.pdgId[safe]))); cur = ak.where(ok, g.genPartIdxMother[safe], -1)
    return out

def _heavy(pid): return (pid > 100) & (((pid // 100) % 10 == 4) | ((pid // 100) % 10 == 5) | ((pid // 1000) % 10 == 4) | ((pid // 1000) % 10 == 5))

def qcd_leptons(g):
    """(event has a muon pT>5 that does not come from a pion or kaon decay, event has an electron pT>10 from a b or c hadron); |eta|<2.5.
    These are the events the muon-enriched (MuEnrichedPt5) and the b/c-to-electron (bcToE) samples are made of."""
    smu = (abs(g.pdgId) == 13) & (g.status == 1) & (g.pt > 5) & (abs(g.eta) < 2.5); mo = g.genPartIdxMother[smu]; mid = abs(g.pdgId[ak.where(mo >= 0, mo, 0)])
    # a muon copy (13 -> 13) is followed one more step up
    mo2 = g.genPartIdxMother[ak.where(mo >= 0, mo, 0)]; mid = ak.where(mid == 13, abs(g.pdgId[ak.where(mo2 >= 0, mo2, 0)]), mid)
    mu = ak.to_numpy(ak.any(~((mid == 211) | (mid == 321) | (mid == 130)), axis=1))
    sel = (abs(g.pdgId) == 11) & (g.status == 1) & (g.pt > 10) & (abs(g.eta) < 2.5); el = ak.to_numpy(ak.any(ancestor_is(g, sel, _heavy), axis=1))
    return mu, el

def keep(ev, process, sample=""):
    """Mask of the events to keep, for one process key of config/samples_<year>.json."""
    n = len(ev); ok = np.ones(n, bool); g = ev.GenPart
    # The all-hadronic tt gamma sample has no obtainable cross section (config/xsec_<year>.json: MISSING), so it cannot stand in for
    # the photon events of all-hadronic tt: those stay in the tt sample, with the photon from the parton shower.
    if process == "TT" and "Hadronic" in sample: return ok
    if process in PHOTON:
        pt, eta, drl, drq, rule, want = PHOTON[process]; hard = hard_photon(g, pt, eta, drl, drq)
        if rule == "l":        # W gamma exists only with a lepton above 15 GeV: below that the photon comes from the inclusive sample
            ptmin, _ = lepton_region(g); hard &= ptmin > LEP_PT
        if rule == "ll":
            ptmin, m = lepton_region(g); zg = (m >= MLL_ZG) & (ptmin > LEP_PT)
            # mass >= 30 and both leptons > 15: Z gamma sample; otherwise mass >= 10: low-mass Z gamma sample; below 10: inclusive sample
            hard &= {"ZG": zg, "ZG_lowMLL": ~zg & (m >= MLL_LOW)}.get(process, m >= MLL_LOW)
        ok &= hard == want
    if process == "DY_M4to50_HT":      # used below 10 GeV only: 10-50 GeV is covered by the inclusive M-10to50 sample. No photon rule: no Z gamma sample reaches below 10 GeV.
        l = ev.LHEPart; l = l[_islep(l)]; l2 = ak.pad_none(l, 2); m = np.sqrt(np.maximum(0, 2 * l2.pt[:, 0] * l2.pt[:, 1] * (np.cosh(l2.eta[:, 0] - l2.eta[:, 1]) - np.cos(l2.phi[:, 0] - l2.phi[:, 1]))))
        m = ak.to_numpy(ak.fill_none(m, -1.0)); ok &= (m >= 0) & (m < 10)
    if process in ("QCD_HT", "QCD_bcToE", "QCD_Mu"):
        mu, el = qcd_leptons(g)
        if process == "QCD_HT": ok &= ~mu & ~el     # those events come from the enriched samples
        if process == "QCD_bcToE": ok &= ~mu & el
        if process == "QCD_Mu": ok &= mu
        part = g[((abs(g.pdgId) <= 5) | (g.pdgId == 21)) & (g.status == 23)]
        ok &= ~(ak.to_numpy(ak.num(isolated(prompt_photons(g, 25, 2.5), part, 0.4).pt)) > 0)      # from gamma+jets
        # b -> J/psi stays in QCD: the dedicated BToJpsi sample has no obtainable cross section (its MiniAOD is only on tape),
        # so that sample is used for truth tests only and never enters the normalised background.
    if process in ("GJets", "DiPhoton"):
        # Two prompt photons above 20 GeV with a pair mass of at least 40 GeV: diphoton samples (Sherpa, generated above 40 GeV). Everything
        # else, also a second photon below 20 GeV or a close pair, comes from gamma+jets with the second photon from the parton shower.
        # Measured (.cache/audit/probe_vvg.py): 19% of the gamma+jets events with two photons above 20 GeV have a pair mass below 40 GeV,
        # and 29-67% of the diphoton events have a second photon below 20 GeV.
        p = prompt_photons(g, 20, 2.6); p = ak.pad_none(p[ak.argsort(p.pt, axis=1, ascending=False)], 2)
        m = np.sqrt(np.maximum(0, 2 * p.pt[:, 0] * p.pt[:, 1] * (np.cosh(p.eta[:, 0] - p.eta[:, 1]) - np.cos(p.phi[:, 0] - p.phi[:, 1])))); di = ak.to_numpy(ak.fill_none(m, -1.0)) >= DIPHOTON_M
        ok &= di if process == "DiPhoton" else ~di
    return ok

def part(ev, select):
    """Split a Drell-Yan sample by the matrix-element leptons, so that Z -> tau tau is a process of its own."""
    if not select: return np.ones(len(ev), bool)
    tt = ak.to_numpy(ak.sum(abs(ev.LHEPart.pdgId) == 15, axis=1)) >= 2; return tt if select == "tautau" else ~tt

def forced(ev, process, C):
    """Samples in which a hadron is forced into one decay (config "forced_decays": J/psi -> mu mu). The cross section of the sample contains the probability of that decay once
    (config/xsec_<year>.json). An event with k such hadrons, 0.8% of the J/psi sample has two, needs it k times: the factor here is br^(k-1). Without it events with two
    J/psi were 17 times too frequent and filled the four-muon classes."""
    T = C.get("forced_decays", {}).get(process)
    if not T: return np.ones(len(ev))
    g = ev.GenPart.pdgId; mo = ev.GenPart.genPartIdxMother; par = ak.where(mo >= 0, g[ak.where(mo >= 0, mo, 0)], 0); k = ak.to_numpy(ak.sum((g == T["daughter"]) & (par == T["pdg"]), axis=1))
    return T["br"] ** np.maximum(k - 1, 0).astype(float)

def share(ev, process, sample, C):
    """Weight that joins several samples of the SAME process and generator (config "stitch": Drell-Yan above 50 GeV, inclusive and binned in the
    transverse momentum of the Z or in the number of partons). All of them describe the same events, so in each cell of (pT of the Z, number of
    partons) every sample that covers the cell gives an independent estimate of the same yield, and the estimates are averaged with the weights
    a_i = L_i / sum of L over the samples covering the cell, L = effective luminosity (N (1-2f)^2 / cross section, f: fraction of negative weights).
    The a_i are fixed numbers that add up to 1 in every cell, so the average is unbiased whatever they are; this choice makes it most precise."""
    n = len(ev); T = C.get("stitch", {}).get(process)
    if not T: return np.ones(n)
    v = ak.to_numpy(ev.LHE.Vpt).astype(float); j = ak.to_numpy(ev.LHE.NpNLO).astype(int); tot = np.zeros(n); mine = np.zeros(n); base = sample.split("_ext")[0]; assert base in T["samples"], (process, base)
    for k, d in T["samples"].items():
        c = np.ones(n, bool)
        if "pt" in d: c &= (v >= d["pt"][0]) & (v < d["pt"][1])
        if "np" in d: c &= j == d["np"]
        tot += c * d["lumi"]; mine += (c * d["lumi"]) if k == base else 0.0
    return np.where(tot > 0, mine / np.where(tot > 0, tot, 1.0), 1.0)
