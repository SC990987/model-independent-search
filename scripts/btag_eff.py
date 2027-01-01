"""b- and c-tag efficiencies of the selected jets in simulation, per jet flavour, |eta| and pT: config/btag_eff_<year>.json. They are needed to turn the official
per-jet scale factors into event weights (mis/weights.py).   btag_eff.py run SAMPLE FILE NEVENTS OUT.json | btag_eff.py fit"""
import sys, json, glob, numpy as np; sys.path.insert(0, ".")
from mis.weights import eff_bin, BPT, BETA, C_JET, flat
G = {"TT": "top", "ST": "top", "TTV": "top", "QCD": "qcd", "GJets": "qcd", "DiPhoton": "qcd", "Onia": "qcd"}     # sample group -> map; everything else: "other"
if sys.argv[1] == "run":
    from mis import reader, objects; from mis.config import load; from mis.defs import *
    C = load(); g = reader.samples()[sys.argv[2]]["group"]; N = np.zeros((3, 3, len(BETA) - 1, len(BPT) - 1))
    for u, a, b, ev in reader.chunks(sys.argv[3], 0, int(sys.argv[4]), 25000):
        M = objects.prepare(ev, C); off, typ, X, iso, col, src = objects.build_src(*M, np.zeros(objects.ND)); s = (col == C_JET) & (typ != JF); eta, fl = flat(ev.Jet, "eta", "hadronFlavour"); w = np.repeat(np.sign(np.asarray(ev.genWeight)), np.diff(off))[s]; f, i, j = eff_bin(fl[src[s]], eta[src[s]], X[s, 0])
        np.add.at(N[2], (f, i, j), w)
        for k, t in enumerate((JB, JC)): q = typ[s] == t; np.add.at(N[k], (f[q], i[q], j[q]), w[q])
    json.dump(dict(group=G.get(g, "other"), N=N.tolist()), open(sys.argv[5], "w"))
else:
    T = {}
    for f in glob.glob(".cache/btageff/*.json"): d = json.load(open(f)); T[d["group"]] = T.get(d["group"], 0) + np.array(d["N"])
    al = sum(T.values()); maps = {}
    for g, N in T.items():
        e = np.where(N[2] >= 100, N[:2] / np.maximum(N[2], 1), al[:2] / np.maximum(al[2], 1)); maps[g] = np.clip(e, 1e-4, 0.98).round(5).tolist(); print(g, "jets", N[2].sum((1, 2)).astype(int).tolist(), "(light, c, b); b-tag efficiency", (N[0].sum((1, 2)) / N[2].sum((1, 2))).round(3).tolist(), "c-tag", (N[1].sum((1, 2)) / N[2].sum((1, 2))).round(3).tolist())
    json.dump(dict(_source="scripts/btag_eff.py; axes: [b tag, c tag][light, c, b][|eta| bin][pT bin]; bins in mis/weights.py; a bin with fewer than 100 jets takes the value of all samples together", groups=G, maps=maps), open("config/btag_eff_2018.json", "w"))
