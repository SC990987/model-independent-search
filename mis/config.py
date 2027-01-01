"""Year settings and tagger working points. Working points are read from the CMS correction files, never typed in."""
import json, os, functools
import correctionlib
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

@functools.lru_cache(None)
def load(year="2018"):
    c = json.load(open(f"{ROOT}/config/year_{year}.json")); K = c["corrections"]; W = c["wp"]
    cs = {k: correctionlib.CorrectionSet.from_file(v) for k, v in K.items() if v.startswith("/")}
    c["cs"] = cs
    c["cut_b"] = cs["btag"]["deepJet_wp_values"].evaluate(W["btag"])
    c["cut_cvb"] = cs["ctag"]["deepJet_wp_values"].evaluate(W["ctag"], "CvB")
    c["cut_cvl"] = cs["ctag"]["deepJet_wp_values"].evaluate(W["ctag"], "CvL")
    c["cut_xbb"] = cs["ak8bb"]["particleNetMD_XbbvsQCD_wp_values"].evaluate(W["xbb"])
    c["cut_vqq"] = cs["jmar"]["ParticleNet_W_MD_WP"].evaluate(W["vqq"])
    c["cut_top"] = cs["jmar"]["ParticleNet_Top_Nominal_WP"].evaluate(W["top"])
    q = f"{ROOT}/config/btag_eff_{year}.json"; c["btag_eff"] = json.load(open(q)) if os.path.exists(q) else None      # tagging efficiencies in simulation (scripts/btag_eff.py)
    q = f"{ROOT}/config/fakes_{year}.json"; c["fakes"] = json.load(open(q)) if os.path.exists(q) else None            # misidentification factors measured in data (scripts/fake_fit.py)
    c["golden"] = json.load(open(c["certified_runs"])) if os.path.exists(c.get("certified_runs", "")) else {}
    c["shapes"] = json.load(open(f"{ROOT}/config/shapes_{year}.json")) if os.path.exists(f"{ROOT}/config/shapes_{year}.json") else None
    return c
