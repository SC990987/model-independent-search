"""Events with two J/psi that are both forced to decay to muons carry the decay probability twice (mis/overlap.py: forced): counted here independently from the generator
record, event by event, and followed into the histograms.   ./env.sh python tests/test_forced.py"""
import sys, numpy as np, awkward as ak; sys.path.insert(0, ".")
from mis import reader, overlap; from mis.processor import Classifier
S = reader.samples(); n = "JpsiToMuMu_JpsiPt8_TuneCP5_13TeV-pythia8"; br = 0.05961; u, a, b, ev = next(iter(reader.chunks(S[n]["files"][0], 0, 50000, 50000)))
P = Classifier("JpsiPrompt", "2018", "", n, "Onia"); w = overlap.forced(ev, "JpsiPrompt", P.C)
g, m = ev.GenPart.pdgId.to_list(), ev.GenPart.genPartIdxMother.to_list(); k = np.array([sum(1 for p, q in zip(x, y) if p == 13 and q >= 0 and x[q] == 443) for x, y in zip(g, m)])
ok = {"every event has at least one": bool((k >= 1).all()), "weight is br^(k-1)": bool(np.allclose(w, br ** (k - 1.0))), "other processes unchanged": bool((overlap.forced(ev, "TT", P.C) == 1).all())}
P.process(ev); with_ = P.meta["sumw_kept"]; Q = Classifier("JpsiPrompt", "2018", "", n, "Onia"); Q.C = dict(Q.C, forced_decays={}); Q.process(ev); ok["sum of generator weights unchanged"] = P.meta["sumgenw"] == Q.meta["sumgenw"]; ok["same events kept"] = P.meta["kept"] == Q.meta["kept"]
r = 1 - with_ / Q.meta["sumw_kept"]; f = float((k == 2).mean()) * (1 - br); ok["lost weight as expected"] = abs(r / f - 1) < 0.35       # events with two J/psi have another trigger and identification factor
print(f"{len(k)} events, {int((k == 2).sum())} with two and {int((k > 2).sum())} with more J/psi; weight removed {100 * r:.3f}% (two-J/psi events x (1 - br): {100 * f:.3f}%)")
for x, v in ok.items(): print(f"{x:36s} {'ok' if v else 'WRONG'}")
print("PASS" if all(ok.values()) else "FAIL")
