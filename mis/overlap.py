"""Remove events simulated twice in different samples, using generator information.

The generator cuts below were measured in the files with scripts/probe_gen.py (1st percentile of the photon pT, dR, mass):
Zgamma, Wgamma, Z(nunu)gamma pT>15; ttgamma pT>10; WWgamma, WZgamma pT>20; gamma+jets pT>25 and dR(gamma,parton)>0.4; diphoton m>40.
A "hard photon" event is kept in the photon sample and removed from the sample without the photon, and vice versa.
"""
import numpy as np, awkward as ak
PHOTON = {  # process: (pT cut, keep events with a hard photon?)
 "DY_M50": (15, False), "DY_M10to50": (15, False), "DY_M4to50_HT": (15, False), "ZG": (15, True), "ZG_lowMLL": (15, True),
 "WJets": (15, False), "WG": (15, True), "ZNuNu": (15, False), "ZNuNuG": (15, True), "TT": (10, False), "TTG": (10, True),
 "WW": (20, False), "WZ": (20, False)}

def _dphi(a, b): return (a - b + np.pi) % (2 * np.pi) - np.pi

def prompt_photons(gen, pt, eta):
    return gen[(gen.pdgId == 22) & (gen.status == 1) & ((gen.statusFlags & 1) == 1) & (gen.pt > pt) & (abs(gen.eta) < eta)]

def isolated(ph, others, dr):
    p = ak.cartesian([ph, others], nested=True); d = np.hypot(p["0"].eta - p["1"].eta, _dphi(p["0"].phi, p["1"].phi))
    return ph[ak.all(d > dr, axis=2)]

def keep(ev, process):
    """(mask of events to keep, reason) for one process key of config/samples_<year>.json."""
    n = len(ev); ok = np.ones(n, bool); g = ev.GenPart; flags = g.statusFlags
    if process in PHOTON:
        pt, want = PHOTON[process]
        lep = g[((abs(g.pdgId) == 11) | (abs(g.pdgId) == 13) | (abs(g.pdgId) == 15)) & ((flags & 1) == 1) & ((flags >> 8 & 1) == 1)]
        hard = ak.to_numpy(ak.num(isolated(prompt_photons(g, pt, 2.6), lep, 0.05).pt)) > 0
        ok &= hard == want
    if process in ("ZG", "ZG_lowMLL", "DY_M4to50_HT") and "LHEPart" in ev.fields:
        l = ev.LHEPart; l = l[((abs(l.pdgId) == 11) | (abs(l.pdgId) == 13) | (abs(l.pdgId) == 15))]; two = ak.num(l.pt) >= 2
        l2 = ak.pad_none(l, 2); m = np.sqrt(np.maximum(0, 2 * l2.pt[:, 0] * l2.pt[:, 1] * (np.cosh(l2.eta[:, 0] - l2.eta[:, 1]) - np.cos(l2.phi[:, 0] - l2.phi[:, 1]))))
        m = ak.to_numpy(ak.fill_none(m, -1.0))
        if process == "ZG": ok &= m >= 30            # above 30 GeV: ZG sample; 10-30 GeV: low-mass sample
        elif process == "ZG_lowMLL": ok &= (m >= 10) & (m < 30)
        else: ok &= (m >= 0) & (m < 10)              # 10-50 GeV is covered by the inclusive M-10to50 sample
    if process in ("QCD_HT", "QCD_bcToE", "QCD_Mu"):
        fin = g[g.status == 1]; mu = ak.to_numpy(ak.any((abs(fin.pdgId) == 13) & (fin.pt > 5) & (abs(fin.eta) < 2.5), axis=1))
        el = fin[(abs(fin.pdgId) == 11) & (fin.pt > 10) & (abs(fin.eta) < 2.5) & ((fin.statusFlags & 1) == 0)]; el = ak.to_numpy(ak.num(el.pt)) > 0
        if process == "QCD_HT": ok &= ~mu & ~el     # those events come from the enriched samples
        if process == "QCD_bcToE": ok &= ~mu
        part = g[((abs(g.pdgId) <= 5) | (g.pdgId == 21)) & (g.status == 23)]
        ok &= ~(ak.to_numpy(ak.num(isolated(prompt_photons(g, 25, 2.5), part, 0.4).pt)) > 0)      # from gamma+jets
        # b -> J/psi stays in QCD: the dedicated BToJpsi sample has no obtainable cross section (its MiniAOD is only on tape),
        # so that sample is used for truth tests only and never enters the normalised background.
    if process == "GJets":
        ok &= ak.to_numpy(ak.num(prompt_photons(g, 20, 2.6).pt)) < 2                                 # from the diphoton samples
    return ok

def part(ev, select):
    """Split a Drell-Yan sample by the matrix-element leptons, so that Z -> tau tau is a process of its own."""
    if not select: return np.ones(len(ev), bool)
    tt = ak.to_numpy(ak.sum(abs(ev.LHEPart.pdgId) == 15, axis=1)) >= 2; return tt if select == "tautau" else ~tt
