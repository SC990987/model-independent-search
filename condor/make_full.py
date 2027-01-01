#!/usr/bin/env python3
"""Job lists for the scale-up. Nothing is submitted here.
  python3 condor/make_full.py PASSDIR [OUTDIR] [--weight W] [--skip REGEX]
PASSDIR: outputs of a complete small pass (.cache/merge/<tag>/in); they give the speed, the bins per event and the weight of each sample.
Writes OUTDIR/full_<group>.txt (default OUTDIR: condor/full), one job per line in the format of condor/submit.py --jobs:
  sample first:last 0 select-or-"-"
--skip REGEX: leave out the samples whose name matches (for a sample that is already complete on EOS, such as Drell-Yan M-50 in dyfull2 + dyfull2b).
Without --weight: every file of every sample. With --weight W: of each sample only as many files as bring it down to W real events per
simulated event at 59.7/fb (all files if that is not reached); samples without a cross section are left at the small pass. A sample that is
already far below one real event per simulated event gains nothing from more events, and the samples with many objects per event (four tops,
ttZ, ttH) are the ones that fill the most histogram bins.
Samples joined by weights (config "stitch": Drell-Yan above 50 GeV) always use every file: they share one weight per event, and the H -> 4l measurement is limited by them.
Submit each list with   python3 condor/submit.py --tag NEWTAG --jobs OUTDIR/full_<group>.txt --memory 6000 --max-bins 12000000
Memory is bounded by --max-bins: a job starts a new output file before it holds more than that many filled histogram bins (about
1.5 GB + 0.3 GB per million bins in the small passes). The number of files per job is set by time and disk: at most EVENTS events,
HOURS hours at the speed measured in the small pass, and PARTS output files. Drell-Yan M-50 is listed twice (tautau, notautau), as the
merge requires. The printed size is an estimate: bins grow as (events)^0.65 within a job (measured 0.59-0.71), 25.4 bytes per bin (measured in pass7, with the systematics tables)."""
import json, glob, os, sys, collections, math
import numpy as np
BINS, EVENTS, HOURS, PARTS = 12e6, 6e6, 3.0, 6
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); os.chdir(ROOT); A = [x for x in sys.argv[1:] if not x.startswith("--")]; WT = float(sys.argv[sys.argv.index("--weight") + 1]) if "--weight" in sys.argv else 0.0
if WT: A = [x for x in A if x != sys.argv[sys.argv.index("--weight") + 1]]
import re; SKIP = sys.argv[sys.argv.index("--skip") + 1] if "--skip" in sys.argv else ""; A = [x for x in A if x != SKIP] if SKIP else A; done = set()
inp = A[0]; out = A[1] if len(A) > 1 else "condor/full"; os.makedirs(out, exist_ok=True); LUMI = json.load(open("config/year_2018.json"))["lumi_fb"] * 1000.0; X = json.load(open("config/xsec_2018.json")); JOINED = {n for t in json.load(open("config/year_2018.json")).get("stitch", {}).values() for n in t["samples"]}
S = json.load(open("config/samples_2018.json"))["samples"]; M = collections.defaultdict(list)
PARTS_ = collections.defaultdict(list)               # a job with several outputs (x.npz, x.p1.npz, ...): bins, events and sums of weights add up, "seconds" is the time of the job so far
for f in glob.glob(f"{inp}/*.npz"):
    z = np.load(f); m = json.loads(str(z["meta"])); PARTS_[re.sub(r"\.p\d+\.npz$", ".npz", f)].append((len(z["K"]), m))
for q in PARTS_.values():
    m = q[0][1]; x = X.get(m["sample"], {}).get("xsec_pb") or 0.0; nb = sum(a for a, _ in q); ev = sum(v["events"] for _, v in q); sg = sum(v["sumgenw"] for _, v in q); s2 = sum(v["sumgenw2"] for _, v in q)
    M[(m["sample"], m.get("select", ""))].append((nb / max(ev, 1), ev / max(max(v["seconds"] for _, v in q), 1), ev, abs(x * LUMI / sg) * (s2 / max(ev, 1)) ** 0.5 if sg else 0.0))      # as in mis/merge.py: normalisation x r.m.s. generator weight
jobs = collections.defaultdict(list); rep = []; tot = 0; nbins = 0.0; nev = 0.0; skipped = []
for (name, sel), v in sorted(M.items()):
    if SKIP and re.search(SKIP, name): done.add(name); continue
    s = S[name]; nf = len(s["files"]); ne = s["nevents"]; epf = ne / nf; bpe = max(x[0] for x in v); rate = min(x[1] for x in v)
    emax = min(EVENTS, PARTS * BINS / max(bpe, 1e-9), HOURS * 3600 * rate); k = min(max(1, int(emax // (epf * 1.3))), 40)          # files are not all the same size: 30% margin
    npass = sum(x[2] for x in v); w = max(x[3] for x in v) * max(x[2] for x in v) / npass; nuse = nf      # w: real events per simulated event in the small pass
    if WT and name not in JOINED:
        if w == 0: skipped.append(name); continue                                      # no cross section: not part of the background
        nuse = min(nf, max(int(np.ceil(npass * w / WT / epf)), min(nf, 8)))               # files needed to reach WT; never fewer than the small pass used
    L = [f"{name} {i}:{min(i + k, nuse)} 0 {sel or '-'}" for i in range(0, nuse, k)]
    jobs[s["group"]] += L; tot += len(L); epj = min(k, nuse) * epf; nbins += len(L) * bpe * max(x[2] for x in v) * (epj / max(x[2] for x in v)) ** 0.65; nev += nuse * epf
    rep.append((len(L), name[:52], sel, nf, ne / 1e6, bpe, rate, k, nuse, w * npass / (nuse * epf)))
for g, L in jobs.items(): open(f"{out}/full_{g}.txt", "w").write("\n".join(L) + "\n")
print(f"{tot} jobs for {nev/1e9:.2f} billion events (both Drell-Yan parts counted); estimated output {nbins/1e9:.1f} billion bins = {nbins*25.4/1e9:.0f} GB on EOS; lists in {out}/")
for g, L in sorted(jobs.items(), key=lambda x: -len(x[1])): print(f"  {g:10s} {len(L):5d} jobs   {out}/full_{g}.txt")
print("samples with the most jobs (jobs, sample, part, files, million events, bins per event, events per second, files per job, files used, real events per simulated event then):")
for r in sorted(rep, reverse=True)[:14]: print(f"  {r[0]:5d} {r[1]:52s} {r[2]:9s} {r[3]:5d} {r[4]:8.1f} {r[5]:7.2f} {r[6]:7.0f} {r[7]:3d} {r[8]:5d} {r[9]:10.3g}")
if done: print("left out with --skip:", ", ".join(sorted(done)))
if skipped: print("left at the small pass (no cross section):", ", ".join(skipped))
missing = [n for n in S if not any(k[0] == n for k in M)]
if missing: print("samples in config/samples_2018.json without an output in the small pass (not listed):", missing)
