"""Coverage: every collection in the NanoAOD file, whether the classifier uses it, and why not if it does not."""
import sys, re, json, collections; sys.path.insert(0, ".")
import uproot; from mis import reader
USED = {"Muon": "muons", "Electron": "electrons", "LowPtElectron": "electrons below 5 GeV and any missed by the standard reconstruction", "Tau": "hadronic taus", "boostedTau": "hadronic taus that overlap (not already in Tau)",
 "Photon": "photons", "Jet": "light, b, c and forward jets", "FatJet": "boosted W, Z, H, top", "PuppiMET": "missing energy", "genWeight": "event weight", "Pileup": "pileup weight", "L1PreFiringWeight": "prefiring weight", "HLT": "trigger flag (stored, not required)",
 "event": "splits the simulation in halves (hashed with the luminosity block)", "run": "file bookkeeping", "luminosityBlock": "splits the simulation in halves, file bookkeeping", "FsrPhoton": "photon radiated by a muon, added back to it (CMS H->4l selection)", "Flag": "detector-noise filters of the 2018 list (config/year_2018.json)", "LHEScaleWeight": "scale uncertainty of the cross section", "LHEPdfWeight": "PDF uncertainty of the cross section", "fixedGridRhoFastjetAll": "jet resolution", "GenPart": "truth and removal of double counting", "GenVisTau": "truth for hadronic taus", "LHEPart": "removal of double counting",
 "LHE": "joining of the Z+jets samples", "GenJet": "jet resolution in simulation", "GenJetAK8": "resolution of large-radius jets in simulation", "PV": "number of collision points, for the correction of the missing momentum"}
WHY = [("^MET$|^RawMET|^ChsMET|^CaloMET|^TkMET|^RawPuppiMET|^DeepMET", "other estimates of the same missing momentum; PuppiMET is used"), ("^CorrT1METJet", "low-pT jets only needed to re-derive MET corrections"),
 ("^SubJet", "parts of a FatJet; using them would count particles twice"), ("^SubGenJet|^GenJet|^GenMET|^GenDressed|^GenIsolated|^GenVtx|^HTXS|^genTtbarId|^Generator|^LHE|^PSWeight", "generator information not needed for the truth definitions used"),
 ("^IsoTrack", "isolated tracks already covered by leptons and taus; no particle identification"),
 ("^SV", "displaced vertices: not one of the requested objects (possible extension: displaced signatures, J/psi from b)"), ("^PV|^OtherPV", "vertex quality; simulation is already filtered"),
 ("^SoftActivity", "hadronic activity from tracks, not an object"), ("^TrigObj", "trigger-level copies of the same objects"), ("^L1", "level-1 trigger bits"), ("^HLTrigger", "trigger bookkeeping"),
 ("^btagWeight", "ready-made weights for old taggers"), ("^fixedGridRho", "other pileup density estimates")]
lfn = reader.samples()["TTToSemiLeptonic_TuneCP5_13TeV-powheg-pythia8"]["files"][0]; url, n = reader.open_any(lfn); keys = uproot.open(url)["Events"].keys()
cols = collections.Counter("HLT" if k.startswith("HLT_") else "L1 bits" if k.startswith("L1_") else k.split("_")[0] for k in keys if not re.match("n[A-Zb]", k)); out = []
for c, k in sorted(cols.items()):
    if c in USED: out.append((c, k, "used", USED[c]))
    else: out.append((c, k, "not used", next((w for r, w in WHY if re.search(r, c)), "UNEXPLAINED")))
json.dump(out, open(".cache/tests_coverage.json", "w"), indent=1); print(len(out), "collections;", sum(o[2] == "used" for o in out), "used; unexplained:", [o[0] for o in out if o[3] == "UNEXPLAINED"])
