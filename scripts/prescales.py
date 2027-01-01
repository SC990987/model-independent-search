"""Were the trigger paths prescaled in 2018?   scripts/prescales.py
Reads the brilcalc answers in .cache/bril/q/<run>_<path>.csv (one query per run and path: brilcalc trg --prescale; luminosity metadata only, no
collision events). 16 runs spread over the year. For every path: total prescale (L1 x HLT) in the prescale columns used while data were taken, ignoring
columns with 0 (path off, used during tests and at the start of a fill), and the runs in which the path was not in the menu."""
import glob, re, json, collections
L = json.load(open(".cache/bril/lumi_by_run.json")); D = collections.defaultdict(dict)
for f in glob.glob(".cache/bril/q/*.csv"):
    r, p = re.match(r".*/(\d{6})_(.*)\.csv", f).groups(); v = set()
    for l in open(f):
        q = l.strip().split(",")
        if l[0] != "#" and len(q) > 4: v.add(q[3])
    D[p][r] = v
C = json.load(open("config/year_2018.json"))["triggers"]; used = set(C.get("paths", {})) or {p for k, v in C.items() if isinstance(v, list) for p in v}
out = {}
for p, d in sorted(D.items()):
    vals = sorted({float(x) for v in d.values() for x in v if x.replace(".", "").isdigit()}); on = [x for x in vals if x > 0]; absent = sorted(r for r, v in d.items() if not v)
    out[p] = dict(runs=len(d), prescales=on, absent=absent); st = "never prescaled" if on == [1.0] else "PRESCALED " + str(on[:6])
    print(f"{'*' if p in used else ' '} {p:54s} {len(d):2d} runs  {st}" + (f"  not in the menu in {len(absent)} runs: {absent[0]}..{absent[-1]}" if absent else ""))
json.dump(out, open(".cache/bril/prescales.json", "w"), indent=1)
