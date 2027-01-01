#!/usr/bin/env python3
"""Build config/samples_<year>.json from DAS: one entry per NanoAODv9 dataset, with process group and file list.
Usage: make_samples.py 2018      (needs dasgoclient; standard library only)"""
import json, re, subprocess, sys, concurrent.futures as cf
YEAR = sys.argv[1] if len(sys.argv) > 1 else "2018"
CAMPAIGN = {"2018": "RunIISummer20UL18NanoAODv9", "2017": "RunIISummer20UL17NanoAODv9",
            "2016": "RunIISummer20UL16NanoAODv9", "2016APV": "RunIISummer20UL16NanoAODAPVv9"}[YEAR]
# (process key, group, regex on the primary dataset name)
P = r"_TuneCP5_13TeV"
DEF = [
 ("QCD_HT", "QCD", r"QCD_HT\d+to(\d+|Inf)_TuneCP5_PSWeights_13TeV-madgraph-pythia8"),
 ("QCD_Mu", "QCD", r"QCD_Pt-\d+(To\d+)?_MuEnrichedPt5_TuneCP5_13TeV-pythia8"),
 ("QCD_bcToE", "QCD", r"QCD_Pt_\d+to(\d+|Inf)_bcToE_TuneCP5_13TeV_pythia8"),
 ("GJets", "GJets", r"GJets_DR-0p4_HT-\d+To(\d+|Inf)_TuneCP5_13TeV-madgraphMLM-pythia8"),
 ("DiPhoton", "DiPhoton", r"DiPhotonJetsBox_(MGG-80toInf_13TeV|M40_80)-sherpa"),
 ("WJets", "WJets", r"WJetsToLNu_[012]J_TuneCP5_13TeV-amcatnloFXFX-pythia8"),
 ("WJetsQQ", "WJets", r"WJetsToQQ_HT-\d+to(\d+|Inf)_TuneCP5_13TeV-madgraphMLM-pythia8"),
 # the inclusive sample, and the samples of the same generator binned in the pT of the Z or in the number of partons (joined by mis/overlap.py: share)
 ("DY_M50", "DY", r"DYJetsToLL_(M-50|LHEFilterPtZ-\d+To(\d+|Inf)_MatchEWPDG20|[012]J)_TuneCP5_13TeV-amcatnloFXFX-pythia8"),
 ("DY_M10to50", "DY", r"DYJetsToLL_M-10to50_TuneCP5_13TeV-amcatnloFXFX-pythia8"),
 ("DY_M4to50_HT", "DY", r"DYJetsToLL_M-4to50_HT-\d+to(\d+|Inf)_TuneCP5_13TeV-madgraphMLM-pythia8"),
 ("ZJetsQQ", "DY", r"ZJetsToQQ_HT-\d+to(\d+|Inf)_TuneCP5_13TeV-madgraphMLM-pythia8"),
 ("ZNuNu", "ZNuNu", r"Z[12]JetsToNuNu_M-50_LHEFilterPtZ-\d+To(\d+|Inf)_MatchEWPDG20_TuneCP5_13TeV-amcatnloFXFX-pythia8"),
 ("WG", "WGamma", r"WGToLNuG_01J_5f_TuneCP5_13TeV-amcatnloFXFX-pythia8"),
 ("ZG", "ZGamma", r"ZGToLLG_01J_5f_TuneCP5_13TeV-amcatnloFXFX-pythia8"),
 ("ZG_lowMLL", "ZGamma", r"ZGToLLG_01J_5f_lowMLL_lowGPt_TuneCP5_13TeV-amcatnloFXFX-pythia8"),
 ("ZNuNuG", "ZGamma", r"ZGTo2NuG_TuneCP5_13TeV-amcatnloFXFX-pythia8"),
 ("TT", "TT", r"TTTo(2L2Nu|SemiLeptonic|Hadronic)_TuneCP5_13TeV-powheg-pythia8"),
 ("ST", "ST", r"ST_(s-channel_4f_(leptonDecays|hadronicDecays)|t-channel_(top|antitop)_4f_InclusiveDecays|tW_(top|antitop)_5f_inclusiveDecays)_TuneCP5_13TeV-(amcatnlo|powheg-madspin|powheg)-pythia8"),
 ("TTW", "TTV", r"TTWJetsTo(LNu|QQ)_TuneCP5_13TeV-amcatnloFXFX-madspin-pythia8"),
 ("TTZ", "TTV", r"TTZTo(LLNuNu_M-10|LL_M-1to10|QQ)_TuneCP5_13TeV-amcatnlo-pythia8"),
 # tt+photon: the LO 2->7 samples, which contain photons from the top decay products too (arXiv:2201.07301 Sec. 3). TTGJets (NLO, photon only
 # from production and the top quarks) is not used: with it, tt events with a photon from a decay product would be in no sample.
 ("TTG", "TTV", r"TTGamma_(Dilept|SingleLept|Hadronic)_TuneCP5_13TeV-madgraph-pythia8"),
 ("tZq", "TTV", r"tZq_ll_4f_ckm_NLO_TuneCP5_13TeV-amcatnlo-pythia8"),
 ("TTTT", "TTV", r"TTTT_TuneCP5_13TeV-amcatnlo-pythia8"),
 ("WW", "VV", r"WWTo(2L2Nu_TuneCP5_13TeV-powheg|1L1Nu2Q_4f_TuneCP5_13TeV-amcatnloFXFX|4Q_4f_TuneCP5_13TeV-amcatnloFXFX)-pythia8"),
 ("WZ", "VV", r"WZTo(3LNu_mllmin4p0_TuneCP5_13TeV-powheg|1L1Nu2Q_4f_TuneCP5_13TeV-amcatnloFXFX|1L3Nu_4f_TuneCP5_13TeV-amcatnloFXFX|2Q2L_mllmin4p0_TuneCP5_13TeV-amcatnloFXFX|2Q2Nu_4f_TuneCP5_13TeV-amcatnloFXFX-madspin|4Q_4f_TuneCP5_13TeV-amcatnloFXFX-madspin)-pythia8"),
 ("ZZ", "VV", r"ZZTo(4L_TuneCP5_13TeV_powheg_pythia8|2L2Nu_TuneCP5_13TeV_powheg_pythia8|2Q2L_mllmin4p0_TuneCP5_13TeV-amcatnloFXFX-pythia8|2Nu2Q_5f_TuneCP5_13TeV-amcatnloFXFX-pythia8|4Q_5f_TuneCP5_13TeV-amcatnloFXFX-pythia8)"),
 ("ggZZ", "VV", r"GluGluToContinToZZTo(2e2mu|2e2nu|2e2tau|2mu2nu|2mu2tau|4e|4mu|4tau)_TuneCP5_13TeV-mcfm701-pythia8"),
 ("VVV", "VVV", r"(WWW_4F|WWZ_4F|WZZ|ZZZ|WWG|WZG)_TuneCP5_13TeV-amcatnlo-pythia8"),
 ("ggH_gg", "Higgs", r"GluGluHToGG_M-125_TuneCP5_13TeV-powheg-pythia8"),
 ("ggH_mm", "Higgs", r"GluGluHToMuMu_M125_TuneCP5_13TeV-powheg-pythia8"),
 ("ggH_tt", "Higgs", r"GluGluHToTauTau_M125_TuneCP5_13TeV-powheg-pythia8"),
 ("ggH_bb", "Higgs", r"GluGluHToBB_M-125_TuneCP5_MINLO_NNLOPS_13TeV-powheg-pythia8"),
 ("ggH_WW", "Higgs", r"GluGluHToWWTo2L2Nu_M-125_TuneCP5_13TeV-powheg-jhugen727-pythia8|GluGluHToWWToLNuQQ_M-125_TuneCP5_13TeV_powheg_jhugen751_pythia8"),
 ("ggH_ZZ", "Higgs", r"GluGluHToZZTo4L_M125_TuneCP5_13TeV_powheg2_JHUGenV7011_pythia8"),
 ("VBF_gg", "Higgs", r"VBFHToGG_M-125_TuneCP5_13TeV-powheg-pythia8"),
 ("VBF_mm", "Higgs", r"VBFHToMuMu_M125_TuneCP5_withDipoleRecoil_13TeV-powheg-pythia8"),
 ("VBF_tt", "Higgs", r"VBFHToTauTau_M125_TuneCP5_13TeV-powheg-pythia8"),
 ("VBF_bb", "Higgs", r"VBFHToBB_M-125_TuneCP5_13TeV-powheg-pythia8"),
 ("VBF_ZZ", "Higgs", r"VBF_HToZZTo4L_M125_TuneCP5_13TeV_powheg2_JHUGenV7011_pythia8"),
 ("VH_nonbb", "Higgs", r"VHToNonbb_M125_TuneCP5_13TeV-amcatnloFXFX_madspin_pythia8"),
 ("WH_bb", "Higgs", r"W(plus|minus)H_HToBB_WToLNu_M-125_TuneCP5_13TeV-powheg-pythia8"),
 ("ZH_bb", "Higgs", r"ZH_HToBB_ZToLL_M-125_TuneCP5_13TeV-powheg-pythia8"),
 ("ttH", "Higgs", r"ttHTo(bb|Nonbb)_M125_TuneCP5_13TeV-powheg-pythia8"),
 ("JpsiPrompt", "Onia", r"JpsiToMuMu_JpsiPt8_TuneCP5_13TeV-pythia8"),
 ("BToJpsi", "Onia", r"BToJpsi_JPsiToMuMu_BMuonFilter_HardQCD_TuneCP5_13TeV-pythia8-evtgen"),
 ("Upsilon", "Onia", r"Upsilon[123]SToMuMu_Pt5_TuneCP5_13TeV_pythia8-EvtGen"),
 ("BToPsi2S", "Onia", r"BuToPsi2SK_BMuonFilter_SoftQCDnonD_TuneCP5_13TeV-pythia8-evtgen|BsToPsi2SPhi_PMM_SoftQCDnonD_TuneCP5_13TeV_pythia8_evtgen"),
]
SPECIAL = re.compile(r"FSUL|ForTRK|Pilot|NoPU|FlatPU|JMENano|BTVNano|BPH_|PUFor")
def das(q):
    for _ in range(3):
        r = subprocess.run(["dasgoclient", "-query=" + q], capture_output=True, text=True, timeout=90)
        if r.returncode == 0 and r.stdout.strip(): return r.stdout.split("\n")[:-1]
    return []
def info(ds):
    s = das(f"summary dataset={ds}"); d = json.loads(s[0])[0] if s else {}
    return ds, d.get("num_event", 0), d.get("file_size", 0), sorted(das(f"file dataset={ds}"))
alld = das(f"dataset dataset=/*/{CAMPAIGN}*/NANOAODSIM"); picked = {}; rejected = []
for ds in alld:
    prim, cond = ds.split("/")[1:3]
    for key, grp, rx in DEF:
        if re.fullmatch(rx, prim):
            if SPECIAL.search(cond): rejected.append((ds, "special-purpose variant")); continue
            v = int(re.search(r"-v(\d+)$", cond).group(1)); base = (prim, re.sub(r"-v\d+$", "", cond))
            if base in picked and picked[base][0] > v: rejected.append((ds, "older version")); continue
            if base in picked: rejected.append((picked[base][1], "older version"))
            picked[base] = (v, ds, key, grp)
missing = [k for k, g, r in DEF if not any(p[2] == k for p in picked.values())]
with cf.ThreadPoolExecutor(8) as ex: inf = {r[0]: r[1:] for r in ex.map(info, [p[1] for p in picked.values()])}
out = {}
for (prim, cond), (v, ds, key, grp) in sorted(picked.items()):
    n, size, files = inf[ds]; name = prim + ("_ext" + re.search(r"_ext(\d)", cond).group(1) if "_ext" in cond else "")
    out[name] = dict(dataset=ds, primary=prim, process=key, group=grp, nevents=n, size=size, files=files)
json.dump(dict(year=YEAR, campaign=CAMPAIGN, samples=out, rejected=rejected, missing_processes=missing), open(f"config/samples_{YEAR}.json", "w"), indent=1)
print(len(out), "datasets", sum(s["nevents"] for s in out.values())/1e9, "B events", sum(len(s["files"]) for s in out.values()), "files", round(sum(s["size"] for s in out.values())/1e12, 2), "TB")
print("missing:", missing); print("rejected:", len(rejected)); print("zero files:", [k for k, s in out.items() if not s["files"]])
