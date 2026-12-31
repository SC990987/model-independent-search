"""Measure generator-level phase space (photon pT, dR, dilepton mass, HT, enrichment filters) of overlapping samples.
Usage: probe_gen.py <sample name> [n events]"""
import sys, json, uproot, awkward as ak, numpy as np
name = sys.argv[1]; N = int(sys.argv[2]) if len(sys.argv) > 2 else 40000
s = json.load(open("config/samples_2018.json"))["samples"][name]
for red in ("root://cmsxrootd.fnal.gov/", "root://cms-xrd-global.cern.ch/"):
    try: t = uproot.open(red + s["files"][0], timeout=45)["Events"]; break
    except Exception as e: err = e
else: print("FAIL", name, err); sys.exit(1)
has = set(t.keys()); br = ["GenPart_pdgId","GenPart_pt","GenPart_eta","GenPart_phi","GenPart_status","GenPart_statusFlags","GenPart_genPartIdxMother"]
lhe = [b for b in ("LHEPart_pdgId","LHEPart_pt","LHEPart_eta","LHEPart_phi","LHEPart_mass","LHEPart_status","LHE_HT") if b in has]
a = t.arrays(br + lhe, entry_stop=N); q = lambda x, p: [round(float(v), 2) for v in np.percentile(x, p)] if len(x) else []
out = [f"## {name}: LHEPart={'LHEPart_pdgId' in has}"]
def dphi(x, y): return (x - y + np.pi) % (2*np.pi) - np.pi
if "LHEPart_pdgId" in has:
    st = a.LHEPart_status == 1 if "LHEPart_status" in has else ak.ones_like(a.LHEPart_pdgId) == 1
    P = ak.zip({k: a["LHEPart_"+k][st] for k in ("pdgId","pt","eta","phi","mass")}); aid = abs(P.pdgId)
    g = P[aid == 22]; l = P[(aid >= 11) & (aid <= 16)]; j = P[(aid <= 5) | (aid == 21)]; cl = P[(aid==11)|(aid==13)|(aid==15)]
    out.append(f" LHE nphoton {np.bincount(ak.num(g)).tolist()[:4]} ptg pct[0,1,50] {q(ak.to_numpy(ak.flatten(g.pt)),[0,1,50])} |eta| max {q(abs(ak.to_numpy(ak.flatten(g.eta))),[100])}")
    for lab, o in (("lep", cl), ("parton", j)):
        pr = ak.cartesian([g, o]); dr = ak.to_numpy(ak.flatten(np.hypot(pr["0"].eta-pr["1"].eta, dphi(pr["0"].phi, pr["1"].phi))))
        out.append(f" dR(g,{lab}) pct[0,1,5] {q(dr,[0,1,5])}")
    two = cl[ak.num(cl) == 2]
    if len(two): 
        m = np.sqrt(np.maximum(0, 2*two.pt[:,0]*two.pt[:,1]*(np.cosh(two.eta[:,0]-two.eta[:,1])-np.cos(two.phi[:,0]-two.phi[:,1])))); out.append(f" m(ll) pct[0,1,50,100] {q(ak.to_numpy(m),[0,1,50,100])} ; lep ptmin {q(ak.to_numpy(ak.min(two.pt,axis=1)),[0,1])}")
    if "LHE_HT" in has: out.append(f" LHE_HT pct[0,1,99] {q(ak.to_numpy(a.LHE_HT),[0,1,99])}")
G = ak.zip({k: a["GenPart_"+k] for k in ("pdgId","pt","eta","phi","status","statusFlags","genPartIdxMother")}); prompt = (G.statusFlags & 1) == 1
gg = G[(G.pdgId == 22) & (G.status == 1) & prompt]; out.append(f" prompt gen photons pt>10: frac events {round(float(ak.mean(ak.any(gg.pt>10,axis=1))),4)}, >=2: {round(float(ak.mean(ak.sum(gg.pt>10,axis=1)>=2)),4)}; pt pct[0,50] {q(ak.to_numpy(ak.flatten(gg.pt)),[0,50])}")
mu = G[(abs(G.pdgId) == 13) & (G.status == 1)]; el = G[(abs(G.pdgId) == 11) & (G.status == 1)]
out.append(f" frac events gen mu pt>5,|eta|<2.5: {round(float(ak.mean(ak.any((mu.pt>5)&(abs(mu.eta)<2.5),axis=1))),4)}; gen e pt>10: {round(float(ak.mean(ak.any((el.pt>10)&(abs(el.eta)<2.5),axis=1))),4)}; J/psi->: {round(float(ak.mean(ak.any(G.pdgId==443,axis=1))),4)}; psi2S {round(float(ak.mean(ak.any(G.pdgId==100443,axis=1))),4)}; Ups {round(float(ak.mean(ak.any((G.pdgId==553)|(G.pdgId==100553)|(G.pdgId==200553),axis=1))),4)}")
print("\n".join(out))
