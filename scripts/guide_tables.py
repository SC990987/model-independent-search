"""LaTeX tables and number macros of the study guide, generated from the result files so that no number is typed by hand."""
import json, sys, re, numpy as np; sys.path.insert(0, ".")
from mis.defs import *
O = sys.argv[1]; N = json.load(open(f"{O}/norms.json")); DATA = [n for n in N.values() if n["process"] == "NONPROMPT"]; N = {f: n for f, n in N.items() if n["process"] != "NONPROMPT"}; X = json.load(open("config/xsec_2018.json")); J = lambda n: json.load(open(f".cache/tests_{n}.json")); M = {}
def tex(s): return re.sub(r"([_%&#])", r"\\\1", str(s))
LAB = {"gamgam": r"\gamma\gamma", "tautau": r"\tau\tau", "mm": r"\mu\mu", "ee": "ee", "qq": "qq", "bb": "bb", "e": r"e\nu", "mu": r"\mu\nu", "tau": r"\tau\nu", "ZZ": "ZZ", "WW": "WW"}
NAME = {"Jpsi": r"J/\psi", "psi2S": r"\psi(2S)", "Ups": r"\Upsilon", "tbar": r"\bar t", "W-": "W^-", "W+": "W^+"}
def lab(h):
    a, b = h[:-1].split("("); a = NAME.get(a, a)
    return "$" + a + (r"\to b\ell\nu" if b == "l" else r"\to bqq" if b == "had" else r"\to " + LAB[b]) + "$"
def cls(l):
    """Class label (as mis.defs.label writes it) in LaTeX."""
    out = []
    for t in l.split(" + "):
        if t == "MET": out.append(r"$p_T^{miss}$"); continue
        n, o = t.split(" ", 1); o = {"e-": "$e^-$", "e+": "$e^+$", "mu-": r"$\mu^-$", "mu+": r"$\mu^+$", "tau-": r"$\tau^-$", "tau+": r"$\tau^+$", "gam": r"$\gamma$", "soft e-": "soft $e^-$", "soft e+": "soft $e^+$", "soft mu-": r"soft $\mu^-$", "soft mu+": r"soft $\mu^+$", "fj": "fwd jet", "j": "jet", "c": "c jet", "b": "b jet"}.get(o) or (lab(o) if "(" in o else o); out.append((n + r"\," if n != "1" else "") + o)
    return " + ".join(out)
def num(x, d=3):
    if x is None: return "--"
    if x == 0: return "0"
    e = int(f"{x:.{max(d - 1, 0) if abs(x) >= 1e-3 and abs(x) < 1e5 else max(d - 2, 0)}e}".split("e")[1])     # exponent after rounding
    if -3 <= e < 5: return f"{x:,.{max(0, d - 1 - e)}f}".replace(",", r"\,")
    return rf"${x / 10**e:.{max(d - 2, 0)}f}\times10^{{{e}}}$"
def thin(s): return re.sub(r"(?<=\d),(?=\d{3})", r"\\,", s)                                  # thousands separators only, not commas in text
def write(n, s): open(f"docs/tab/{n}.tex", "w").write(s.removesuffix(r"\\"))     # the guide adds the last line end
# samples, one line per process. An output is not a data set: large data sets are in up to 8 outputs. Extensions have the cross section of the main sample, and the joined
# Z+jets samples (config "stitch") all describe the process of the inclusive one: each cross section counts once.
INC = {t["name"]: t["inclusive"] for t in json.load(open("config/year_2018.json"))["stitch"].values()}; g = {}
for f, n in N.items(): g.setdefault((n["group"], n["process"]), []).append(n)
r = []
for (gr, p), v in sorted(g.items()):
    ev = sum(n["events"] for n in v); w = [n["wevent"] for n in v if n.get("wevent")]; src = X[v[0]["sample"]]["source"]; s = "missing" if src.startswith("MISSING") else ("generator" if "GenXSec" in src else "published"); sm = {n["sample"] for n in v}; xs = sum(X[s]["xsec_pb"] or 0 for s in {INC.get(n["primary"]) or re.sub(r"_ext\d$", "", n["sample"]) for n in v}); u = max((n["rel_unc"] or 0) for n in v)
    r.append(f"{tex(gr)} & {tex(p)} & {len(sm)} & {ev/1e6:.2f} & {num(xs) if xs else '--'} & {s} & {f'{100*u:.0f}' if u else '--'} & {num(max(w), 2) if w else '--'} \\\\")
write("samples", "\n".join(r)); rd = {}
for n in N.values(): k = rd.setdefault(n["sample"], {}); k[n.get("select")] = k.get(n.get("select"), 0) + n["events"]
assert all(len(set(v.values())) == 1 for v in rd.values())                                  # both passes of a Z+jets sample (tautau, notautau) read the same events: count them once
M["Events"] = f"{sum(max(v.values()) for v in rd.values())/1e9:.2f}"; M["Outputs"] = len(N); M["Datasets"] = len({n["sample"] for n in N.values()}); M["DataEvents"] = f"{sum(n['events'] for n in DATA)/1e9:.2f}"; M["DataSets"] = len({n["sample"] for n in DATA})      # collision data: sideband prediction only
th = [n["rel_unc"] for n in N.values() if "scale" in str(n.get("unc_source", ""))]; M["ThN"] = len({n["sample"] for n in N.values() if "scale" in str(n.get("unc_source", ""))}); M["ThLo"] = f"{100*min(th):.0f}" if th else "--"; M["ThHi"] = f"{100*max(th):.0f}" if th else "--"
# truth
T = J("truth"); f3 = lambda x: "--" if x is None else (f"{x:.2f}" if x >= .005 else num(x, 1))
write("truth", "\n".join(thin(f"{lab(t['label'])} & {t['decays']:,} & {t['reconstructed']:,} & {f3(t['eff_of_reconstructed'])} & {f3(t['eff_of_acceptance'])} & {f3(t['runner_up'])} & {f3(t['purity_unweighted'])} & {f3(t['purity_expected'])} \\\\") for t in T["table"]))
t = T["tau"]; M["TauEff"] = f"{100*t['eff']:.0f}"; M["TauPur"] = f"{100*t['purity']:.0f}"; M["Kept"] = f"{T['kept']/1e9:.2f}"
write("drops", "\n".join(thin(f"{tex(k)} & {int(v):,} \\\\") for k, v in sorted(T["drop"].items(), key=lambda x: -x[1]) if v)); write("limits", "\n".join(thin(f"{tex(k)} & {int(v):,} \\\\") for k, v in T["limits"].items()))
# minimum scores (scripts/min_score.py): the rule of the audit next to the 1% rule of version 2
pct = lambda x: '--' if x is None or x != x else f'{100*x:.0f}'
R = json.load(open("config/shapes_2018.json"))["min_score_report"]["labels"]; SLOT = {"Z(tautau) l+tau": r"$Z\to\tau\tau$ ($\ell\tau_h$)", "Z(tautau) e+mu": r"$Z\to\tau\tau$ ($e\mu$)", "H(tautau) l+tau": r"$H\to\tau\tau$ ($\ell\tau_h$)", "H(tautau) e+mu": r"$H\to\tau\tau$ ($e\mu$)", "Z(tautau)": r"$Z\to\tau\tau$ ($\tau_h\tau_h$)", "H(tautau)": r"$H\to\tau\tau$ ($\tau_h\tau_h$)"}
def ms(h, v):
    o = v.get("one_percent_rule") or {}; return f"{SLOT.get(h) or lab(h)} & {v['min_score']:.1f} & {pct(v['efficiency'])} & {num(100*v['chance_rate_upper'], 2)} & {num(v['fom'], 2)} & {num(v['fom_at_0'], 2)} & " + (f"{o['min_score']:.1f} & {pct(o['efficiency'])} & {num(o['fom'], 2)}" if o else "-- & -- & --") + " \\\\"
write("minscore", "\n".join(ms(h, v) for h, v in R.items() if h not in ("tbar(l)", "W+(e)", "W+(mu)", "W+(tau)")))
# version 1, version 2 and this version
P1 = {t["label"]: t for t in json.load(open(".cache/results_p1/tests_truth.json"))["table"]}; P2 = {t["label"]: t for t in json.load(open(".cache/results_p2/tests_truth.json"))["table"]}
write("oldnew", "\n".join(f"{lab(t['label'])} & {f3(P1[t['label']]['eff_of_reconstructed'])} & {f3(P2[t['label']]['eff_of_reconstructed'])} & {f3(t['eff_of_reconstructed'])} & {f3(P1[t['label']]['purity_expected'])} & {f3(P2[t['label']]['purity_expected'])} & {f3(t['purity_expected'])} \\\\" for t in T["table"] if t["label"] in P1))
# tau-pair labels per channel (scripts/label_roc.py): efficiency and purity against the minimum score
try:
    LR = json.load(open(".cache/label_roc.json")); r = []
    for h, rows in LR["labels"].items():
        if "tautau" not in h: continue
        q = {round(x[0], 1): x for x in rows}; r.append(f"{SLOT.get(h) or lab(h)} & {pct(q[0.0][1])} & " + " & ".join(f3(q[k][4]) if k in q else "--" for k in (0.0, 0.5, 1.0, 1.5)) + " & " + " & ".join(f3(q[k][5]) if k in q else "--" for k in (0.0, 1.0)) + " \\\\")
    write("tauroc", "\n".join(r))
except Exception as e: print("tauroc not written:", e)
# coverage
write("coverage", "\n".join(f"{tex(c)} & {n} & {'yes' if u == 'used' else 'no'} & {tex(w)} " + r"\\" for c, n, u, w in sorted(J("coverage"), key=lambda x: (x[2] != "used", x[0].lower()))))
# null
NULLS = (("nullt_0", "all samples", "version 2"), ("nullst_0", "all samples", "variant of version 2"), ("nullft_0", "all samples", "complete floor"), ("nullxt_0_X10", "weights up to 10", "version 2"), ("nullxft_0_X10", "weights up to 10", "complete floor"), ("nullxt_0_X2", "weights up to 2", "version 2"),
         ("nulldt_0", "all, QCD from data", "version 2"), ("nulldft_0", "all, QCD from data", "complete floor"), ("nulldyft_0", "all, QCD from data", "floor, all uncertainties"), ("nulldxft_0_X10", "up to 10, QCD from data", "complete floor"))
r = []
for m, world, meth in NULLS:
    try: D = J(f"scan_{m}")
    except Exception as e: print("missing", m); continue
    for k, v in D.items():
        s_ = [a for a in v if a["scanned"]]; p = np.array([a["p_global"] for a in s_] or [np.nan]); f = lambda c: "--" if not len(s_) else f"{100*(p<c).mean():.1f}"
        r.append(thin(f"{world} & {meth} & {k.split()[0].replace('_excl','').replace('raw','ungrouped')} & {'yes' if 'syst' in k else 'no'} & {len(s_):,} & {f(.32)} & {f(.05)} & {f(.01)} & {f(.00135)} \\\\"))
        if "syst" in k and len(s_): M.setdefault("Null" + {"nullt_0": "Base", "nullst_0": "Var", "nullft_0": "Floor", "nullxt_0_X10": "BaseX", "nullxft_0_X10": "FloorX", "nullxt_0_X2": "BaseXX", "nulldt_0": "DBase", "nulldft_0": "DFloor", "nulldyft_0": "DFloorY", "nulldxft_0_X10": "DFloorX"}[m], []).append(100 * (p < .05).mean())
        if m == "nullft_0": M.setdefault("NullFloorN", []).append(len(s_)); M.setdefault("NullFloorAll", []).append(len(v))
        if m == "nullxft_0_X10": M.setdefault("NullFloorXN", []).append(len(s_))
        if m in ("nulldft_0", "nulldxft_0_X10"): M.setdefault("NullDFloorN" if m == "nulldft_0" else "NullDFloorXN", []).append(len(s_))
write("null", "\n".join(r))
def span(v, pct):
    """Range of a list of numbers: percentages with one decimal below 2, counts with thousands separators; one number if both ends are written the same."""
    f = (lambda x: "0" if x == 0 else f"{x:.1f}" if max(v) < 2 else f"{x:.0f}") if pct else (lambda x: thin(f"{int(x):,}")); a, b = f(min(v)), f(max(v)); return a if a == b else f"{a}--{b}"
for k in list(M):
    if isinstance(M[k], list): M[k] = span(M[k], k.startswith("Null") and not k.endswith("N") and not k.endswith("All"))
# numbers of histograms scanned, for the overview of the null tests
for m, k in (("nullt_0", "NullBaseN"), ("nullst_0", "NullVarN"), ("nullxt_0_X10", "NullBaseXN"), ("nullxt_0_X2", "NullBaseXXN"), ("nulldt_0", "NullDBaseN")): M[k] = span([sum(a["scanned"] for a in v) for v in J(f"scan_{m}").values()], False)
for m, k in (("nullt_0", "NullBaseAny"), ("nullst_0", "NullVarAny"), ("nullxt_0_X10", "NullBaseXAny"), ("nullxft_0_X10", "NullFloorXAny"), ("nullxt_0_X2", "NullBaseXXAny"), ("nulldt_0", "NullDBaseAny"), ("nulldft_0", "NullDFloorAny"), ("nulldxft_0_X10", "NullDFloorXAny")):
    M[k] = span([100 * np.mean([a["p_global"] < .05 for a in v if a["scanned"]]) for v in J(f"scan_{m}").values()], True)          # with and without systematic uncertainties
# peak finder: all processes, and ttbar alone
claimed = lambda a: [q for q in a["peaks"] if q["kind"] == "narrow" and q["p_global"] < .05]; known = lambda a: any(l < q["mass"] < h for q in claimed(a) for l, h in ((3.0, 3.2), (3.6, 3.75), (9.2, 9.7), (9.9, 10.5), (86, 96)))
V = [a for a in J("scan_peaks_0")["peaks"] if a["scanned"]]; M["PeakN"] = thin(f"{len(V):,}"); M["PeakLow"] = f"{100*np.mean([a['p_global'] < .05 for a in V]):.1f}"; M["PeakNarrow"] = sum(bool(claimed(a)) for a in V); M["PeakNarrowPct"] = f"{100*np.mean([bool(claimed(a)) for a in V]):.1f}"; M["PeakKnown"] = sum(known(a) for a in V)
GR = J("scan_grouping_0")
for k, c in (("raw", "TtRaw"), ("grouped", "TtGrp")): v = [a for a in GR[k] if a["scanned"]]; M[c + "N"] = thin(f"{len(v):,}"); M[c + "Low"] = f"{100*np.mean([a['p_global'] < .05 for a in v]):.1f}"; V = V + v
M["TtAlone"] = sum(a.get("reason") == "label alone" for a in GR["grouped"]); M["PeakAllN"] = thin(f"{len(V):,}"); out_ = lambda q: not any(l < q["mass"] < h for l, h in ((3.0, 3.2), (3.6, 3.75), (9.2, 9.7), (9.9, 10.5), (86, 96)))
M["PeakFalse"] = sum(q["kind"] == "narrow" and q["p_global"] <= .006 and q["Z"] > 5 and out_(q) for a in V for q in a["peaks"])
# what the strict region scan can look at in a real search (scripts/strict_cover.py)
C = J("strict_cover")
for k, c in (("ungrouped", "CovRaw"), ("grouped", "CovGrp")): v = C[k]; M[c + "C"] = thin(f"{v['classes']:,}"); M[c + "S"] = thin(f"{v['classes_scannable'][0]:,}"); M[c + "P"] = f"{100*v['classes_scannable'][0]/v['classes']:.0f}"; M[c + "H"] = thin(f"{v['scannable'][0]:,}"); M[c + "E"] = f"{100*v['events'][0]:.1f}"; M[c + "J"] = thin(f"{v['classes_scannable'][v_]:,}") if (v_ := C["cases"].index("JpsiPrompt")) else ""
# how heavy the simulated events are, per sample (every sample once: the largest of its outputs)
we = {}
for n in N.values():
    if n.get("wevent"): q_ = n["primary"] + n["select"]; we[q_] = max(we.get(q_, 0), n["wevent"])
v = np.array(list(we.values())); M["WSamples"] = len(v); M["WMax"] = thin(f"{int(round(v.max(), -3)):,}"); M["WThousand"] = int((v > 1000).sum()); M["WTen"] = int((v > 10).sum()); M["WTwo"] = int((v > 2).sum())
SP = J("search_p"); M["SearchNull"] = f"{100*SP['null']['frac_p_below_0p05']:.1f}"; M["SearchTrials"] = f"{SP['extension']['trials']:.0f}"
# the weight rule: false alarms among trusted histograms
D = J("trust_rule"); r = []; q = lambda v: f"{v[0]} of {v[1]} ({100*v[0]/max(v[1], 1):.0f}\\%)"
for k, v in D.items():
    m, l, _ = k.replace("_excl", "").split(); r.append(f"{'baseline' if m == 'nullt' else 'variant'} & {'ungrouped' if l == 'raw' else l} & {q(v['trusted'])} & {q(v['pseudo-data half, light'])} & {q(v['pseudo-data half, heavy'])} \\\\")
write("trust", "\n".join(r))
F = J("finder_plan"); pc = lambda x: f"{100*x:.0f}" if x > .01 or x == 0 else num(100 * x, 1)
write("plan", "\n".join(thin(f"{k} & {v['classes']:,} & {v['classes_finder1']:,} & {pc(v['events_finder1'])} & {v['classes_only_finder2']:,} & {pc(v['events_only_finder2'])} & {v['classes_none']:,} & {pc(v['events_none'])} \\\\") for k, v in F.items() if isinstance(v, dict)))
# prediction of QCD from the data sideband next to simulated QCD (scripts/sideband_vs_sim.py)
if DATA:
    D = {a["label"]: a for a in json.load(open(".cache/sideband_vs_sim.json"))}; r = []
    for l in ("1 mu+", "1 mu+ + 1 j", "1 mu+ + 2 j", "1 mu+ + 1 b", "1 e+", "1 e+ + 1 j", "1 e+ + 2 j", "1 tau+ + 1 j", "1 tau+ + 2 j"):
        if l in D: a = D[l]; r.append(f"{cls(l)} & {num(a['data'])} $\\pm$ {num(a['edata'], 2)} & {num(a['sim'])} $\\pm$ {num(a['esim'], 2)} & {num(a['data'] / a['sim'], 2) if a['sim'] else '--'} & {num(100 * a['data'] / (a['data'] + a['other']), 2)} \\\\")
    write("sideband", "\n".join(r))
# closure
from mis.store import Store
S = Store(O); r = []; NM = {"WZ": "$WZ$", "H4l": r"$H\to4\ell$", "Jpsi": r"$J/\psi$", "Ztautau": r"$Z\to\tau\tau$"}
for name in NM:
    for mode, ml in (("closuret_0", "version 2, all"), ("closureft_0", "floor, all"), ("closurexft_0_X10", "floor, up to 10"), ("closuredft_0", "floor, QCD data")):
        try: D = J(f"scan_{mode}")[name]
        except Exception as e: print("missing", mode, name); continue
        s_ = [a for a in D["exclusive"] if a["scanned"]]; f = [a for a in s_ if a["p_global"] < .00135]; due = lambda a: a.get("removed_in_region", 0) > .5 * (a["n"] - a["b"]); ok = [a for a in f if due(a)]; al = [a for a in D["exclusive"] + D["target"] if a["scanned"] and a["p_global"] < .00135 and due(a)]
        cm = {"closuret_0": "Old", "closurexft_0_X10": "Ten", "closuredft_0": "Dat", "closureft_0": "All"}[mode]; M[f"Cl{''.join(x for x in name if x.isalpha())}{cm}F"] = thin(f"{len(f):,}"); M[f"Cl{''.join(x for x in name if x.isalpha())}{cm}D"] = len(ok)
        T_ = [a for a in D["target"] if a["scanned"]]; c = [a for a in T_ if a["p_global"] < .00135 and due(a)] or al or T_
        if not c: r.append(f"{NM[name]} & {ml} & {len(f)}/{len(s_)} & {len(ok)} & \\multicolumn{{4}}{{l}}{{final states cannot be scanned}} & no \\\\"); continue
        b = max(c, key=lambda a: a["lnp"])
        if b["lnp"] <= 0: r.append(f"{NM[name]} & {ml} & {len(f)}/{len(s_)} & {len(ok)} & \\multicolumn{{4}}{{l}}{{no excess ({len(T_)} histograms of the final states scanned)}} & no \\\\"); continue
        v = {"ST": "$S_T$", "M": "$M$", "MET": r"$\met$"}[b["var"]]
        r.append(f"{NM[name]} & {ml} & {len(f)}/{len(s_)} & {len(ok)} & {cls(b['label'])}, {v} {num(b['x0'])}--{num(b['x1'])} & {num(b['n'])} & {num(b['b'])} $\\pm$ {num(b['sb'], 2)} & {num(b.get('removed_in_region', 0))} & {'yes' if al else 'no'} \\\\")
write("closure", "\n".join(r)); k3 = ("as simulated", "unlimited simulation", "unlimited simulation, no systematics"); r = []
for name in NM:
    L = J("scan_closuret_0")[name]["lumi"]
    for a in sorted(L, key=lambda a: (a[k3[1]] or 1e9, a[k3[2]] or 1e9))[:2 if name != "H4l" else 4]: r.append(f"{NM[name]} & {cls(a['label'])}, {dict(ST='$S_T$', M='$M$', MET=chr(36)+chr(92)+'met'+chr(36))[a['var']]} & {num(a['signal'])} & {num(a['background'])} & " + " & ".join("never" if not a[k] else r"$\le0.006$" if a[k] < 59.7e-4 * 1.001 else num(a[k], 2) for k in k3) + r" \\")
write("lumi", "\n".join(r))
# H -> 4 leptons with the full Drell-Yan sample (scripts/h4l.py on the store named in the second argument)
if len(sys.argv) > 2:
    H = json.load(open(f".cache/tests_h4l_{sys.argv[2].rstrip('/').split('/')[-1]}.json")); r = []
    for k, v in H.items():
        P = v["processes"]; dy = sum(d["y"] for p, d in P.items() if p.startswith("DY")); dyv = sum(d["v"] for p, d in P.items() if p.startswith("DY")); dyn = sum(d["n"] for p, d in P.items() if p.startswith("DY")); zz = sum(d["y"] for p, d in P.items() if p in ("ZZ", "ggZZ")); oth = v["background"] - dy - zz
        r.append(f"{cls(v['label'])} & {num(dy)} $\\pm$ {num(np.sqrt(dyv), 2)} & {dyn:.0f} & {num(zz)} & {num(oth, 2)} & {num(v['background'])} $\\pm$ {num(np.hypot(v['stat'], v['syst']), 2)} & {num(v['higgs'])} & {v['Z_exact']:.1f} & {v['Z_now']:.1f} & {v['Z_floor10']:.1f} \\\\")
        if "H(ZZ)" in v["label"]: M["HzzDY"] = f"{dy:.0f}"; M["HzzDYerr"] = f"{np.sqrt(dyv):.0f}"; M["HzzDYn"] = f"{dyn:.0f}"; M["HzzB"] = f"{v['background']:.0f}"; M["HzzBerr"] = f"{np.hypot(v['stat'], v['syst']):.0f}"; M["HzzS"] = f"{v['higgs']:.0f}"; M["HzzZexact"] = f"{v['Z_exact']:.1f}"; M["HzzZnow"] = f"{v['Z_now']:.1f}"
    write("h4l", "\n".join(r))
# macros
write("macros", "\n".join(rf"\newcommand{{\N{k}}}{{{v}}}" for k, v in M.items())); print(M)
