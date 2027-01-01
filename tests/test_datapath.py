"""The code path for collision data, run on SIMULATED events (the certification check is switched off): it must run, fill only rows with the sideband bit
(bit 18), and never write the class of an event itself.   test_datapath.py [FACTORS.json]"""
import sys, json, numpy as np; sys.path.insert(0, ".")
from mis import reader; from mis.processor import Classifier
S = reader.samples(); n = [k for k in S if k.startswith("QCD_Pt-80To120_MuEnriched")][0]; ok = True
for pd in ("SingleMuon", "JetHT", "EGamma"):
    P = Classifier("NONPROMPT", "2018", "", "x", "DATA", pd); P.C["fakes"] = json.load(open(sys.argv[1] if len(sys.argv) > 1 else "config/fakes_2018.json")); P.certified = lambda ev: np.ones(len(ev), bool); m = n if pd == "SingleMuon" else [k for k in S if k.startswith("QCD_HT1000to1500")][0]
    for u, a, b, ev in reader.chunks(S[m]["files"][0], 0, 20000, 20000): P.process(ev)
    K, V, used, _ = P.T; s = K[used][:, 2]; bad = int(((s >> np.uint64(18)) & np.uint64(1) == 0).sum()); tab = int(P.Y[2].sum()); ok &= bad == 0 and tab == 0
    y = V[used][((s >> np.uint64(16)) & np.uint64(1) == 1) & ((s >> np.uint64(11)) & np.uint64(3) == 3) & ((s >> np.uint64(15)) & np.uint64(1) == 0), 0].sum(); print(f"{pd}: {P.meta['events']} events, {P.meta['kept']} belong to this data set and pass the filters, {P.meta['sideband_copies']} promoted copies, predicted yield {y:.1f}, rows {len(s)}, rows without the sideband bit {bad}, rows in the systematics table {tab}", flush=True)
print("PASS" if ok else "FAIL")
