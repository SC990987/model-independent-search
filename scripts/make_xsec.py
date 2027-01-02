"""config/xsec_2018.json: cross section (pb), source and relative uncertainty for every sample.
Order of preference: published higher-order value x branching fraction; otherwise GenXSecAnalyzer on the sample's own MiniAOD; otherwise MISSING (null)."""
import json, glob, re, os, math
S = json.load(open("config/samples_2018.json"))["samples"]; X = {}
WL, WH = 3 * 0.1086, 0.6741; WHn = 1 - WL            # PDG 2024 listings; hadronic fraction taken as 1-leptonic so the three tt channels sum to 100%
TOP = "LHC Top WG TWiki TtbarNNLO (NNLO+NNLL, m_t=172.5 GeV)"; STW = "LHC Top WG TWiki SingleTopNNLORef"; YR = "LHC Higgs WG Yellow Report 4, m_H=125 GeV (TWiki CERNYellowReportPageAt13TeV, CERNYellowReportPageBR)"; PDG = "PDG 2024 branching fractions"
tt, dtt = 833.9, math.hypot(math.hypot(30.0, 21.0), 22.5) / 833.9
P = {"TTTo2L2Nu": (tt * WL * WL, dtt, TOP + " x " + PDG), "TTToSemiLeptonic": (tt * 2 * WL * WHn, dtt, TOP + " x " + PDG), "TTToHadronic": (tt * WHn * WHn, dtt, TOP + " x " + PDG),
     "ST_t-channel_top": (134.2, 2.6 / 134.2, STW), "ST_t-channel_antitop": (80.0, 1.8 / 80.0, STW), "ST_tW_top": (79.3 / 2, 2.9 / 79.3, STW + ", half of t+tbar"), "ST_tW_antitop": (79.3 / 2, 2.9 / 79.3, STW + ", half of t+tbar"),
     "ST_s-channel_4f_leptonDecays": (11.073 * WL, 0.02, STW + " x " + PDG), "ST_s-channel_4f_hadronicDecays": (11.073 * WHn, 0.02, STW + " x " + PDG)}
gg, vbf, wh, zh, tth = 48.58, 3.782, 1.373, 0.8839, 0.5071
BR = dict(bb=0.5824, tt=0.06272, mm=2.176e-4, gg=2.270e-3, WW=0.2137, ZZ=0.02619); ZLL3 = 0.033632 + 0.033662 + 0.033696; dg, dv, dw, dz, dt = 0.078, 0.021, 0.021, 0.041, 0.099     # scale (+) PDF+alphaS, larger side
P.update({"GluGluHToGG": (gg * BR["gg"], dg, YR), "GluGluHToMuMu": (gg * BR["mm"], dg, YR), "GluGluHToTauTau": (gg * BR["tt"], dg, YR), "GluGluHToBB": (gg * BR["bb"], dg, YR), "GluGluHToWWTo2L2Nu": (gg * BR["WW"] * WL * WL, dg, YR + " x " + PDG),
          "GluGluHToWWToLNuQQ": (gg * BR["WW"] * 2 * WL * WHn, dg, YR + " x " + PDG), "GluGluHToZZTo4L": (gg * 2.745e-4, dg, YR + "; BR(H->4l, l=e,mu,tau)=2.745e-4"), "VBFHToGG": (vbf * BR["gg"], dv, YR), "VBFHToMuMu": (vbf * BR["mm"], dv, YR),
          "VBFHToTauTau": (vbf * BR["tt"], dv, YR), "VBFHToBB": (vbf * BR["bb"], dv, YR), "VBF_HToZZTo4L": (vbf * 2.745e-4, dv, YR + "; BR(H->4l)=2.745e-4"), "VHToNonbb": ((wh + zh) * (1 - BR["bb"]), dz, YR),
          "WplusH_HToBB": (0.8400 * BR["bb"] * WL, dw, YR + " x " + PDG), "WminusH_HToBB": (0.5328 * BR["bb"] * WL, dw, YR + " x " + PDG), "ZH_HToBB_ZToLL": ((zh - 0.1227) * BR["bb"] * ZLL3, dz, YR + ", qq->ZH part x " + PDG),
          "ttHTobb": (tth * BR["bb"], dt, YR), "ttHToNonbb": (tth * (1 - BR["bb"]), dt, YR)})
# Z+jets samples that are joined (config "stitch"). All of them describe parts of the inclusive sample, so each gets the inclusive cross section (GenXSecAnalyzer) x the fraction of
# the inclusive sample's generator weights that lies in its own range of partons and pT(Z), from all files (config/dy_cells_2018.json). Zero does not belong to the 0-50 GeV sample:
# none of its events has LHE_Vpt = 0, where the inclusive sample has 69% of its cross section.
# Reasons. (a) 0-50 GeV: its MiniAOD is not readable. Until 2027-01-01 it was "inclusive minus the other five ranges", 3.97 times too large (docs/audit2.md, finding 1); McM gives
# 1437 pb (SMP-RunIISummer20UL18wmLHEGEN-00314). (b) The other samples have a GenXSecAnalyzer value, but these disagree with the inclusive sample by more than the
# statistics allow: the part with two partons is too small by one constant factor per sample, whatever pT(Z) is: 0.980 +- 0.001 (50-100 GeV), 0.957 +- 0.002 (100-250), 0.936 +- 0.006 (250-400),
# 0.904 +- 0.015 (400-650); the part with one parton agrees to 1%. Generator version, run card, parameters and process are the same in the unpacked gridpacks; only the cut on the pair pT
# differs. So each gridpack carries a normalisation error of its two-parton part. Where in the generator it arises is NOT known, nor is there a proof that the inclusive
# sample is the right one; it is the common reference because it alone covers everything and all other ranges are compared with it. The GenXSecAnalyzer values stay in the file (genxsec_pb).
# Statistical error of the fractions: 0.1% or less below 250 GeV, 0.6% (250-400), 1.4% (400-650), 4.6% (above 650).
DYP = "DYJetsToLL_LHEFilterPtZ-%s_MatchEWPDG20_TuneCP5_13TeV-amcatnloFXFX-pythia8"; DYI = "DYJetsToLL_M-50_TuneCP5_13TeV-amcatnloFXFX-pythia8"
STITCH = {**{f"DYJetsToLL_{m}J_TuneCP5_13TeV-amcatnloFXFX-pythia8": ((None, None), m) for m in range(3)}, **{DYP % f"{a}To{'Inf' if b == math.inf else b}": ((a, b), None) for a, b in ((0, 50), (50, 100), (100, 250), (250, 400), (400, 650), (650, math.inf))}}
gen = {}
for f in glob.glob(".cache/xsec/logs/*.log"):
    t = open(f, errors="replace").read(); m = re.findall(r"After filter: final cross section = ([\d.e+-]+) \+- ([\d.e+-]+) (\w+)", t); e = re.findall(r"Filter efficiency \(event-level\)= \(([\d.e+]+)\) / \(([\d.e+]+)\)", t)
    if m: u = {"pb": 1, "fb": 1e-3, "nb": 1e3, "ub": 1e6, "mb": 1e9}[m[-1][2]]; gen[os.path.basename(f)[:-4]] = (float(m[-1][0]) * u, float(m[-1][1]) * u, e[-1] if e else None)
# leading-order samples, recognised by generator name ("-madgraph-" without "amcatnlo" is LO MadGraph: QCD_HT, TTGamma)
LO = ("QCD_", "GJets_DR", "madgraphMLM", "-madgraph-", "sherpa", "Upsilon", "Jpsi", "mcfm701")
for n, s in S.items():
    tag = s["dataset"].split("/")[1] + "__" + s["dataset"].split("/")[2]; g = gen.get(tag); pk = max([k for k in P if n.startswith(k)], key=len, default=None); d = dict(genxsec_pb=g[0] if g else None, genxsec_stat=g[1] if g else None, filter_counts=g[2] if g else None)
    if pk: d.update(xsec_pb=P[pk][0], rel_unc=round(P[pk][1], 4), source=P[pk][2])
    elif g and g[0] > 0: lo = any(k in n for k in LO); d.update(xsec_pb=g[0], rel_unc=0.5 if lo else 0.1, source="GenXSecAnalyzer on MiniAOD parent" + ("; LO, 50% uncertainty as MUSiC arXiv:2010.02984 Sec. 6 and Table 4" if lo else "; NLO matrix element. Uncertainty: the 10% here is a PLACEHOLDER without source; the scan replaces it by the sample's own scale and PDF variations (mis/theory.py) where the job outputs carry them"))
    else: d.update(xsec_pb=None, rel_unc=None, source="MISSING: MiniAOD not readable (tape only) and no published value found")
    X[n] = d
for n, rng in STITCH.items():
    G = json.load(open("config/dy_cells_2018.json")); q = G["samples"][DYI]["signed"]; (lo, hi), parton = rng
    fr = sum(x for e, r in zip(G["edges"], q) for m, x in enumerate(r) if (lo is None or (e > 0 and lo <= e < hi)) and (parton is None or m == parton)) / sum(map(sum, q))
    what = f"{parton} partons (LHE_NpNLO)" if lo is None else f"{max(lo, 0)} < LHE_Vpt < {hi} GeV".replace(" < inf GeV", "")
    X[n].update(xsec_pb=float(f"{X[DYI]['genxsec_pb'] * fr:.6g}"), rel_unc=X[DYI]["rel_unc"], source=f"inclusive sample (GenXSecAnalyzer) x fraction {fr:.6g} of its generator weights with {what}, all files (scripts/dy_cells.py); " + X[DYI]["source"].split("; ", 1)[1])
# MCFM writes femtobarns into its event files (MCFM manual, mcfm.fnal.gov/manual.pdf: "The units of the reported cross-sections are femtobarns"),
# while CMSSW reads the number as pb: divide by 1000. Cross-check: read as pb, gg->ZZ->2e2mu alone would exceed all of qq->ZZ->4l.
# K factors gg->ZZ 1.7 (NLO/LO, MCFM 7.0) and qq->ZZ 1.1 (NNLO/NLO, POWHEG): arXiv:2009.01186 Sec. 3.
for n, d in X.items():
    if "mcfm701" in n and d["xsec_pb"]: d.update(xsec_pb=d["xsec_pb"] * 1e-3 * 1.7, source=d["source"] + "; fb->pb unit correction (MCFM manual); K=1.7 (arXiv:2009.01186)")
    if n.startswith("ZZTo4L_") and d["xsec_pb"]: d.update(xsec_pb=d["xsec_pb"] * 1.1, source=d["source"] + "; K=1.1 (arXiv:2009.01186)")
# J/psi and Upsilon samples: every such meson is forced to decay to two muons ('443:onMode = off', '443:onIfMatch = 13 -13' in the J/psi sample, EvtGen in the Upsilon
# samples), and the cross section of the generator does not contain the probability of that decay: Pythia manual, "Resonance Decays": for hadrons "any change of
# branching ratios ... will not be taken into account in the cross section of a process". The factor is the PDG 2024 value. Check against B x dsigma/dpT measured by CMS
# at 13 TeV for |y| < 1.2 (arXiv:1710.11002, Tables A.1, A.3-A.5), simulation / measurement at 20-22 GeV: without the factor 23, 83, 38, 67; with it 1.4, 2.1, 0.7, 1.5
# (J/psi, Upsilon 1S, 2S, 3S), inside or near the 50% uncertainty of a leading-order cross section.
BMM = {"JpsiToMuMu": 0.05961, "Upsilon1SToMuMu": 0.0248, "Upsilon2SToMuMu": 0.0193, "Upsilon3SToMuMu": 0.0218}
for n, d in X.items():
    k = next((k for k in BMM if n.startswith(k)), None)
    if k and d["xsec_pb"]: d.update(xsec_pb=d["xsec_pb"] * BMM[k], source=d["source"] + f"; x B(mu mu) = {BMM[k]} (PDG 2024), not contained in the generator's cross section")
# extensions share the cross section of the main sample
for n in X:
    b = re.sub(r"_ext\d$", "", n)
    if X[n]["xsec_pb"] is None and b in X and X[b]["xsec_pb"]: X[n].update({k: X[b][k] for k in ("xsec_pb", "rel_unc", "source")}, source=X[b]["source"] + " (from the main sample)")
    if X[b if b in X else n]["xsec_pb"] is None:
        for e in X:
            if e.startswith(b + "_ext") and X[e]["xsec_pb"]: X[b].update({k: X[e][k] for k in ("xsec_pb", "rel_unc")}, source=X[e]["source"] + " (from the extension)")
json.dump(X, open("config/xsec_2018.json", "w"), indent=1); miss = [n for n in X if X[n]["xsec_pb"] is None]
print(len(X), "samples; missing:", miss); print("published vs generator (ratio):", {n[:34]: round(X[n]["xsec_pb"] / X[n]["genxsec_pb"], 3) for n in X if X[n]["genxsec_pb"] and "Analyzer" not in X[n]["source"]})
