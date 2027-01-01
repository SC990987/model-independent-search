#!/usr/bin/env python3
"""Collect the inputs of the full store as links in .cache/merge/full_in/in, and check them.
  ./env.sh python scripts/full_inputs.py
  .cache/merge/full/in       reduced scale-up (tags full1, full2, full3; scripts/fetch_sum.py)
  .cache/merge/dyj1sum/in    Z+jets above 50 GeV, all ten samples, complete (tag dyj1)
  .cache/merge/side1sum/in   prediction of QCD with misidentified leptons from collision data (tags side1, side1b)
  .cache/merge/pass7/in      only the samples without a cross section (used by the truth test, not part of the background)
Every data set must come from exactly one place, and every data set of config/samples_2018.json must be there."""
import glob, json, os, re, sys, collections
import numpy as np
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); os.chdir(ROOT); S = json.load(open("config/samples_2018.json"))["samples"]; X = json.load(open("config/xsec_2018.json")); M = ".cache/merge"; D = f"{M}/full_in/in"; os.makedirs(D, exist_ok=True)
for l in glob.glob(f"{D}/*"): assert os.path.islink(l); os.unlink(l)
src = collections.defaultdict(set); ev = collections.Counter(); grp = collections.defaultdict(list); jobs = collections.defaultdict(set)
for l in (l for f in glob.glob("condor/scaleup_w0.1/stage?.txt") for l in open(f)): a = l.split(); jobs[a[0] + ("" if a[3] == "-" else "_" + a[3])].add(int(a[1].split(":")[1]))
for d in ("full", "dyj1sum", "side1sum", "pass7"):
    for f in sorted(glob.glob(f"{M}/{d}/in/*.npz")):
        m = json.loads(str(np.load(f)["meta"])); k = m["sample"] + ("_" + m["select"] if m.get("select") else "")
        if d == "pass7" and X.get(m["sample"], {}).get("xsec_pb") is not None: continue
        os.symlink(os.path.abspath(f), f"{D}/{os.path.basename(f)}"); src[k].add(d); ev[k] += m["events"]; grp[k].append(m.get("sum_group")); assert not m.get("files_failed"), f
        if d == "full" and m.get("part") == 0: assert len(set(m["files_done"])) == max(jobs[k]), (k, "files", len(set(m["files_done"])), max(jobs[k]))
bad = [k for k, v in src.items() if len(v) > 1]; part = [k for k, v in grp.items() if v[0] and len(v) != int(v[0].split("/")[1])]
have = {k.replace("_notautau", "").replace("_tautau", "") for k in src}; miss = [s for s in S if s not in have]; todo = [k for k in jobs if "full" not in src.get(k, ())]
print(f"{len(os.listdir(D))} files, {len(src)} data sets, simulated events {sum(v for k, v in ev.items() if 'side1sum' not in src[k])/1e9:.2f} billion, collision events read {sum(v for k, v in ev.items() if 'side1sum' in src[k])/1e9:.2f} billion")
print("in two places:", bad or "none"); print("incomplete groups:", part or "none"); print("scale-up data sets not there yet:", len(todo), todo[:5]); print("samples missing altogether:", miss or "none")
sys.exit(bool(bad or part or todo or miss))
