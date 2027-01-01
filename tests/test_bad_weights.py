"""One event whose scale and PDF weights are not numbers must not spoil anything (found in DYJetsToLL_M-10to50: run 1, lumi 20170, event 33098036): the event keeps its
nominal weight under every variation, the other events are unchanged, and such events are counted; norms() and sum_outputs() leave an old output with spoiled sums out of the ratios."""
import sys, numpy as np, awkward as ak; sys.path.insert(0, ".")
from mis import reader, merge; from mis.processor import Classifier; from mis.weights import event_ratios
S = reader.samples(); n = [k for k in S if k.startswith("TTTo2L2Nu")][0]; u, a, b, ev = next(iter(reader.chunks(S[n]["files"][0], 0, 2000, 2000))); i = 1234
P = Classifier(S[n]["process"], "2018", "", n, S[n]["group"]); g = ak.to_numpy(ev.genWeight).astype(float)
s0, p0, _ = P.theory(ev, g); R0 = event_ratios(ev, P.C, g); none = P.meta.get("bad_variation_weights", 0)
sc = ak.to_numpy(ev.LHEScaleWeight).astype(float).copy(); pd = ak.to_numpy(ev.LHEPdfWeight).astype(float).copy(); q, r = sc[i].copy(), pd[i].copy(); sc[i] = np.nan; pd[i] = np.nan; doc = ev.LHEPdfWeight.__doc__
class Broken:                                  # the same events with one broken event
    fields = ev.fields; LHEScaleWeight = ak.from_regular(ak.Array(sc)); LHEPdfWeight = ak.with_parameter(ak.from_regular(ak.Array(pd)), "__doc__", doc)
    def __getattr__(self, k): return getattr(ev, k)
    def __len__(self): return len(ev)
B = Broken(); s1, p1, _ = P.theory(B, g); R1 = event_ratios(B, P.C, g); ok = {}
ok["sums are numbers"] = bool(np.isfinite(s1).all() and np.isfinite(p1).all())
want = s0 - g[i] * (q if len(q) == 9 else np.insert(q, 4, 1.0)) + g[i]; ok["scale sums as expected"] = bool(np.allclose(s1, want, rtol=1e-9))
w = p0.copy(); w[:len(r)] += g[i] * (1 - r); ok["PDF sums as expected"] = bool(np.allclose(p1, w, rtol=1e-9)); ok["counted"] = none == 0 and P.meta["bad_variation_weights"] == 2
ok["broken event has factor 1"] = all(R1[k][i] == 1 for k in R1 if not np.array_equal(R0[k], R1[k])); m = np.arange(len(ev)) != i; ok["other events unchanged"] = all(np.array_equal(R0[k][m], R1[k][m]) for k in R0); ok["all ratios are numbers"] = all(np.isfinite(R1[k]).all() for k in R1)
ok["spoiled outputs recognised"] = merge.finite_theory(dict(sum_scale=[1.0] * 9, sum_pdf=[1.0] * 103)) and not merge.finite_theory(dict(sum_scale=[np.nan] * 9, sum_pdf=[1.0] * 103)) and merge.finite_theory({})
for k, v in ok.items(): print(f"{k:30s} {'ok' if v else 'WRONG'}")
print("PASS" if all(ok.values()) else "FAIL")
