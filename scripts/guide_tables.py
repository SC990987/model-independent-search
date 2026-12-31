"""LaTeX tables and number macros of the study guide, generated from the result files so that no number is typed by hand."""
import json, sys, re, numpy as np; sys.path.insert(0, ".")
from mis.defs import *
O = sys.argv[1]; N = json.load(open(f"{O}/norms.json")); X = json.load(open("config/xsec_2018.json")); J = lambda n: json.load(open(f".cache/tests_{n}.json")); M = {}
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
# samples, one line per process
g = {}
for f, n in N.items(): g.setdefault((n["group"], n["process"]), []).append(n)
r = []
for (gr, p), v in sorted(g.items()):
    ev = sum(n["events"] for n in v); w = [abs(n["norm"]) * abs(n["sumw"]) / max(n["kept"], 1) for n in v if n["norm"]]; src = X[v[0]["sample"]]["source"]; s = "missing" if src.startswith("MISSING") else ("generator" if "GenXSec" in src else "published"); xs = sum(X[n["sample"]]["xsec_pb"] or 0 for n in v if not n["sample"].endswith("ext1") or not any(m["sample"] == n["sample"][:-5] for m in v)); u = max((X[n["sample"]]["rel_unc"] or 0) for n in v)
    r.append(f"{tex(gr)} & {tex(p)} & {len(v)} & {ev/1e6:.2f} & {num(xs) if xs else '--'} & {s} & {f'{100*u:.0f}' if u else '--'} & {num(max(w), 2) if w else '--'} \\\\")
write("samples", "\n".join(r)); M["Events"] = f"{sum(n['events'] for n in N.values())/1e6:.1f}"; M["Outputs"] = len(N)
# truth
T = J("truth"); f3 = lambda x: "--" if x is None else (f"{x:.2f}" if x >= .005 else num(x, 1))
write("truth", "\n".join(thin(f"{lab(t['label'])} & {t['decays']:,} & {t['reconstructed']:,} & {f3(t['eff_of_reconstructed'])} & {f3(t['eff_of_acceptance'])} & {f3(t['runner_up'])} & {f3(t['purity_unweighted'])} & {f3(t['purity_expected'])} \\\\") for t in T["table"]))
t = T["tau"]; M["TauEff"] = f"{100*t['eff']:.0f}"; M["TauPur"] = f"{100*t['purity']:.0f}"; M["Kept"] = f"{T['kept']/1e6:.1f}"
write("drops", "\n".join(thin(f"{tex(k)} & {int(v):,} \\\\") for k, v in sorted(T["drop"].items(), key=lambda x: -x[1]) if v)); write("limits", "\n".join(thin(f"{tex(k)} & {int(v):,} \\\\") for k, v in T["limits"].items()))
# minimum scores of labels made of jets
pct = lambda x: '--' if x is None or x != x else f'{100*x:.0f}'
R = json.load(open("config/shapes_2018.json"))["min_score_report"]["labels"]
write("minscore", "\n".join(f"{lab(h)} & {v['min_score']:.1f} & {100*v['mistag_at_0']:.0f} & {100*v['mistag']:.2f} $\\pm$ {100*v['mistag_err']:.2f} & {pct(v['at_0'])} & {pct(v['passes_with_real_particle'])} \\\\" for h, v in R.items() if h != "tbar(l)"))
# first pass against this pass
P = {t["label"]: t for t in json.load(open(".cache/results_p1/tests_truth.json"))["table"]}
write("oldnew", "\n".join(f"{lab(t['label'])} & {f3(P[t['label']]['eff_of_reconstructed'])} & {f3(t['eff_of_reconstructed'])} & {f3(P[t['label']]['purity_unweighted'])} & {f3(t['purity_unweighted'])} & {f3(P[t['label']]['purity_expected'])} & {f3(t['purity_expected'])} \\\\" for t in T["table"] if t["label"] in P))
# coverage
write("coverage", "\n".join(f"{tex(c)} & {n} & {'yes' if u == 'used' else 'no'} & {tex(w)} " + r"\\" for c, n, u, w in sorted(J("coverage"), key=lambda x: (x[2] != "used", x[0].lower()))))
# null
r = []; rt = []
for m, d in (("null", "all events, baseline"), ("nullt", "triggered, baseline"), ("nulls", "all events, variant"), ("nullst", "triggered, variant")):
    D = J(f"scan_{m}_0")
    for k, v in D.items():
        for trust in (False, True):
            s = [a for a in v if a["scanned"] and (a["trusted"] or not trust)]; p = np.array([a["p_global"] for a in s]); (rt if trust else r).append(thin(f"{d} & {k.split()[0].replace('_excl','').replace('raw','ungrouped')} & {'yes' if 'syst' in k else 'no'} & {len(v):,} & {len(s):,} & {100*(p<.32).mean():.0f} & {100*(p<.05).mean():.1f} & {100*(p<.01).mean():.1f} & {100*(p<.00135).mean():.2f} \\\\"))
write("null", "\n".join(r)); write("nulltrust", "\n".join(rt))
# the weight rule: false alarms among trusted histograms
D = J("trust_rule"); r = []; q = lambda v: f"{v[0]} of {v[1]} ({100*v[0]/max(v[1], 1):.0f}\\%)"
for k, v in D.items():
    m, l, _ = k.replace("_excl", "").split(); r.append(f"{'baseline' if m == 'nullt' else 'variant'} & {'ungrouped' if l == 'raw' else l} & {q(v['trusted'])} & {q(v['pseudo-data half, light'])} & {q(v['pseudo-data half, heavy'])} \\\\")
write("trust", "\n".join(r))
F = J("finder_plan"); pc = lambda x: f"{100*x:.0f}" if x > .01 or x == 0 else num(100 * x, 1)
write("plan", "\n".join(thin(f"{k} & {v['classes']:,} & {v['classes_finder1']:,} & {pc(v['events_finder1'])} & {v['classes_only_finder2']:,} & {pc(v['events_only_finder2'])} & {v['classes_none']:,} & {pc(v['events_none'])} \\\\") for k, v in F.items() if isinstance(v, dict)))
# closure
from mis.store import Store
S = Store(O); r = []; NM = {"WZ": "$WZ$", "H4l": r"$H\to4\ell$", "Jpsi": r"$J/\psi$", "Ztautau": r"$Z\to\tau\tau$"}
for name in NM:
    for mode, ml in (("closuret", "baseline"), ("closurest", "variant")):
        D = J(f"scan_{mode}_0")[name]; s = [a for a in D["exclusive"] if a["scanned"]]; f = [a for a in s if a["p_global"] < .00135]; due = lambda a: a.get("removed_in_region", 0) > .5 * (a["n"] - a["b"]); ok = [a for a in f if due(a)]; al = [a for a in D["exclusive"] + D["target"] if a["scanned"] and a["p_global"] < .00135 and due(a)]
        T = [a for a in D["target"] if a["scanned"]]; b = max([a for a in T if a["p_global"] < .00135 and due(a)] or al or T, key=lambda a: a["lnp"]); v = {"ST": "$S_T$", "M": "$M$", "MET": r"$\met$"}[b["var"]]
        r.append(f"{NM[name]} & {ml} & {len(f)}/{len(s)} & {len(ok)} & {cls(S.label(b['i']))}, {v} {num(b['x0'])}--{num(b['x1'])} & {num(b['n'])} & {num(b['b'])} $\\pm$ {num(b['sb'], 2)} & {num(b.get('removed_in_region', 0))} & {'yes' if al else 'no'} \\\\".replace("$\\\\pm$", "$\\pm$"))
write("closure", "\n".join(r)); k3 = ("as simulated", "unlimited simulation", "unlimited simulation, no systematics"); r = []
for name in NM:
    L = J("scan_closuret_0")[name]["lumi"]
    for a in sorted(L, key=lambda a: (a[k3[1]] or 1e9, a[k3[2]] or 1e9))[:2 if name != "H4l" else 4]: r.append(f"{NM[name]} & {cls(S.label(a['i']))}, {dict(ST='$S_T$', M='$M$', MET=chr(36)+chr(92)+'met'+chr(36))[a['var']]} & {num(a['signal'])} & {num(a['background'])} & " + " & ".join("never" if not a[k] else r"$\le0.006$" if a[k] < 59.7e-4 * 1.001 else num(a[k], 2) for k in k3) + r" \\")
write("lumi", "\n".join(r))
# macros
write("macros", "\n".join(rf"\newcommand{{\N{k}}}{{{v}}}" for k, v in M.items())); print(M)
