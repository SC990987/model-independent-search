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
gen = {}
for f in glob.glob(".cache/xsec/logs/*.log"):
    t = open(f, errors="replace").read(); m = re.findall(r"After filter: final cross section = ([\d.e+-]+) \+- ([\d.e+-]+) (\w+)", t); e = re.findall(r"Filter efficiency \(event-level\)= \(([\d.e+]+)\) / \(([\d.e+]+)\)", t)
    if m: u = {"pb": 1, "fb": 1e-3, "nb": 1e3, "ub": 1e6, "mb": 1e9}[m[-1][2]]; gen[os.path.basename(f)[:-4]] = (float(m[-1][0]) * u, float(m[-1][1]) * u, e[-1] if e else None)
LO = ("QCD", "GJets", "madgraphMLM", "sherpa", "Upsilon", "Jpsi", "mcfm701")
for n, s in S.items():
    tag = s["dataset"].split("/")[1] + "__" + s["dataset"].split("/")[2]; g = gen.get(tag); pk = max([k for k in P if n.startswith(k)], key=len, default=None); d = dict(genxsec_pb=g[0] if g else None, genxsec_stat=g[1] if g else None, filter_counts=g[2] if g else None)
    if pk: d.update(xsec_pb=P[pk][0], rel_unc=round(P[pk][1], 4), source=P[pk][2])
    elif g and g[0] > 0: lo = any(k in n for k in LO); d.update(xsec_pb=g[0], rel_unc=0.5 if lo else 0.1, source="GenXSecAnalyzer on MiniAOD parent" + ("; LO, 50% uncertainty as MUSiC arXiv:2010.02984 Table 8" if lo else "; NLO matrix element. The 10% uncertainty is an ASSUMPTION: no source found"))
    else: d.update(xsec_pb=None, rel_unc=None, source="MISSING: MiniAOD not readable (tape only) and no published value found")
    X[n] = d
# MCFM writes femtobarns into its event files (MCFM manual, mcfm.fnal.gov/manual.pdf: "The units of the reported cross-sections are femtobarns"),
# while CMSSW reads the number as pb: divide by 1000. Cross-check: read as pb, gg->ZZ->2e2mu alone would exceed all of qq->ZZ->4l.
# K factors gg->ZZ 1.7 (NLO/LO, MCFM 7.0) and qq->ZZ 1.1 (NNLO/NLO, POWHEG): arXiv:2009.01186 Sec. 3.
for n, d in X.items():
    if "mcfm701" in n and d["xsec_pb"]: d.update(xsec_pb=d["xsec_pb"] * 1e-3 * 1.7, source=d["source"] + "; fb->pb unit correction (MCFM manual); K=1.7 (arXiv:2009.01186)")
    if n.startswith("ZZTo4L_") and d["xsec_pb"]: d.update(xsec_pb=d["xsec_pb"] * 1.1, source=d["source"] + "; K=1.1 (arXiv:2009.01186)")
# extensions share the cross section of the main sample
for n in X:
    b = re.sub(r"_ext\d$", "", n)
    if X[n]["xsec_pb"] is None and b in X and X[b]["xsec_pb"]: X[n].update({k: X[b][k] for k in ("xsec_pb", "rel_unc", "source")}, source=X[b]["source"] + " (from the main sample)")
    if X[b if b in X else n]["xsec_pb"] is None:
        for e in X:
            if e.startswith(b + "_ext") and X[e]["xsec_pb"]: X[b].update({k: X[e][k] for k in ("xsec_pb", "rel_unc")}, source=X[e]["source"] + " (from the extension)")
json.dump(X, open("config/xsec_2018.json", "w"), indent=1); miss = [n for n in X if X[n]["xsec_pb"] is None]
print(len(X), "samples; missing:", miss); print("published vs generator (ratio):", {n[:34]: round(X[n]["xsec_pb"] / X[n]["genxsec_pb"], 3) for n in X if X[n]["genxsec_pb"] and "Analyzer" not in X[n]["source"]})
