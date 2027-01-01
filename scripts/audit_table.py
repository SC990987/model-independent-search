"""Before/after table of the store-based tests for docs/audit.md (markdown on stdout).
  python scripts/audit_table.py .cache/results_p1 .cache/results_p2 .cache      (first pass, version 2, now)
A cell is 'percentage of scanned histograms with global p < 0.05 (number scanned)'; chance gives 5%."""
import json, os, sys
D = sys.argv[1:4]
def frac(rows, cut=0.05):
    s = [r for r in rows if r.get("scanned", True) and "p_global" in r]; return (100 * sum(r["p_global"] < cut for r in s) / len(s), len(s)) if s else (None, 0)
def cell(d, f, key, cut=0.05):
    p = f"{d}/{f}.json"
    if not os.path.exists(p): return "—"
    j = json.load(open(p)); rows = j.get(key) if isinstance(j, dict) else None
    if rows is None: return "—"
    x, n = frac(rows, cut); return "none scannable" if x is None else f"{x:.1f}% ({n:,})"
R = []
for mode, name in (("nullt_0", "Null, baseline, all samples"), ("nullst_0", "Null, variant of version 2 (floor only for samples present)"), ("nullft_0", "Null, complete floor, all samples"), ("nullxft_0_X10", "Null, complete floor, samples up to 10 real events per simulated one"),
                   ("nullxt_0_X10", "Null, baseline, samples up to 10"), ("nullxt_0_X2", "Null, baseline, samples up to 2")):
    for key, kn in (("raw_excl stat", "ungrouped, stat."), ("raw_excl syst", "ungrouped, syst."), ("grouped_excl stat", "grouped, stat."), ("grouped_excl syst", "grouped, syst.")):
        R.append((f"{name}; {kn}", [cell(d, "tests_scan_" + mode, key) for d in D]))
R.append(("Peak finder, all spectra, pseudo-data at reduced luminosity", [cell(d, "tests_scan_peaks_0", "peaks") for d in D]))
R.append(("Peak finder, tt̄ alone, ungrouped masses", [cell(d, "tests_scan_grouping_0", "raw") for d in D]))
R.append(("Peak finder, tt̄ alone, label + other objects", [cell(d, "tests_scan_grouping_0", "grouped") for d in D]))
def inj(d, f, m, s):
    p = f"{d}/{f}.json"
    if not os.path.exists(p): return "—"
    r = [x for x in json.load(open(p)) if abs(x["mass"] - m) < 1 and x["injected"] == s and x["tot"] == min(y["tot"] for y in json.load(open(p)))]; return f"{r[0]['median']:.1f} ({r[0]['right_place']:.2f})" if r else "—"
for f, n in (("tests_injection_region", "Region scan"), ("tests_injection_peak", "Peak finder")):
    for s in (3.0, 5.0, 8.0): R.append((f"{n}: injected {s:.0f}σ at 250 GeV, median found (fraction at the right place)", [inj(d, f, 250.0, s) for d in D]))
def pk(d):
    o = []
    for k in (0, 1, 2):
        p = f"{d}/tests_scan_peak_{k}.json"
        if os.path.exists(p): o.append(json.load(open(p))["P(Z>0),P(Z>1),P(Z>2),P(Z>3)"])
    return f"{min(x[2] for x in o):.3f}–{max(x[2] for x in o):.3f}, {min(x[3] for x in o):.4f}–{max(x[3] for x in o):.4f}" if o else "—"
R.append(("Peak finder without signal: P(Z > 2), P(Z > 3) (expected 0.023, 0.0013)", [pk(d) for d in D]))
print("| Test | First pass | Version 2 | Now |\n|---|---|---|---|")
for n, c in R:
    if any(x != "—" for x in c): print(f"| {n} | " + " | ".join(c) + " |")
