#!/usr/bin/env python3
"""Fetch the outputs of finished batches from EOS and add them up, one data set at a time, so that only little of it is on local disk at once.
  ./env.sh python scripts/fetch_sum.py OUT TAG [TAG...] [--only REGEX] [--dry]
For every data set whose jobs in the given batches (condor_logs/TAG) have all ended well: copy its outputs in lots of at most LOT bytes to .cache/tmp/fetch, add each
lot (mis.merge.sum_outputs), remove the local copies, add the lots, write .cache/merge/OUT/in/<data set>.g<i>.npz. Data sets already there are skipped, so the script can
be run again while a batch is still running. A file range that appears in two batches is taken from the first one that has it. Nothing on EOS is changed.
Checks: no unreadable input file, every file range of the job lists present exactly once, events add up."""
import sys, os, re, json, glob, subprocess, collections, shutil, time
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); os.chdir(ROOT); sys.path.insert(0, ROOT)
import numpy as np
from mis.merge import sum_outputs
LOT = 1.2e9; HOST = "root://cmseos.fnal.gov"; EOS = "/store/user/scampbel/model-independent-search"
A = [a for a in sys.argv[1:] if not a.startswith("--")]; only = sys.argv[sys.argv.index("--only") + 1] if "--only" in sys.argv else "."; A = [a for a in A if a != only]; out, tags = A[0], A[1:]; dry = "--dry" in sys.argv
def ended(tag):
    """Job number -> ended with exit code 0 and nothing unreadable."""
    ok = {}; cl = {}
    for ev in re.split(r"^\.\.\.\n", open(f"condor_logs/{tag}/cluster.log", errors="replace").read(), flags=re.M):
        m = re.match(r"(\d{3}) \((\d+)\.(\d+)\.", ev)
        if m and m[1] == "005": ok[int(m[3])] = "return value 0" in ev; cl[int(m[3])] = int(m[2])
    return {j: v and "INCOMPLETE" not in open(f"condor_logs/{tag}/{cl[j]}_{j}.out", errors="replace").read() for j, v in ok.items()}
J = collections.defaultdict(dict); ls = {}
for tag in tags:
    st = ended(tag); r = subprocess.run(["xrdfs", HOST, "ls", "-l", f"{EOS}/{tag}"], capture_output=True, text=True); assert r.returncode == 0, r.stderr
    ls[tag] = {os.path.basename(l.split()[-1]): int(l.split()[-4]) for l in r.stdout.splitlines() if l.endswith(".npz")}
    for j, l in enumerate(x for x in open(f"condor_logs/{tag}/jobs.txt") if x.strip()):
        s, rg, _, name, sel = [x.strip() for x in l.split(",")][:5]; k = (s, "" if sel == "-" else sel)
        if st.get(j) or rg not in J[k]: J[k].setdefault(rg, None); J[k][rg] = J[k][rg] or ((tag, name[:-4]) if st.get(j) else None)
wait = []; T = ".cache/tmp/fetch"; D = f".cache/merge/{out}/in"; os.makedirs(D, exist_ok=True); os.makedirs(T, exist_ok=True)
for (s, sel), R in sorted(J.items()):
    name = s + ("_" + sel if sel else "")
    if not re.search(only, name) or os.path.exists(f"{D}/{name}.g0.npz"): continue
    if not all(R.values()): wait.append((name, sum(v is None for v in R.values()), len(R))); continue
    rg = sorted(tuple(map(int, r.split(":"))) for r in R); assert all(a[1] == b[0] for a, b in zip(rg, rg[1:])) and rg[0][0] == 0, (name, rg)
    F = [(t, f, z) for t, b in R.values() for f, z in ls[t].items() if re.fullmatch(re.escape(b) + r"(\.p\d+)?\.npz", f)]; size = sum(z for *_, z in F); groups = 1 if size < 3e8 else 2 if size < 1.5e9 else 4 if size < 6e9 else 8
    if dry: print(f"{name}: {len(R)} jobs, {len(F)} outputs, {size/1e9:.2f} GB, {groups} groups"); continue
    t0 = time.time(); lots = [[]]; n = 0
    for x in F:
        if n + x[2] > LOT and lots[-1]: lots.append([]); n = 0
        lots[-1].append(x); n += x[2]
    w = f"{T}/{name}"; shutil.rmtree(w, ignore_errors=True); os.makedirs(w + "/in"); os.makedirs(w + "/sum"); os.makedirs(w + "/out"); ev = 0; nf = 0
    for i, L in enumerate(lots):
        P = []
        for t, f, z in L:
            P.append(subprocess.Popen(["xrdcp", "-s", f"{HOST}/{EOS}/{t}/{f}", f"{w}/in/{f}"]))
            while sum(p.poll() is None for p in P) >= 5: time.sleep(0.2)
        assert all(p.wait() == 0 for p in P), ("copy failed", name); G = [f"{w}/in/{f}" for _, f, _ in L]; assert all(os.path.getsize(g) == z for g, (_, _, z) in zip(G, L)), ("size", name)
        for g in G: m = json.loads(str(np.load(g)["meta"])); ev += m["events"]; nf += len(m.get("files_failed", []))
        sum_outputs(G, w + "/sum" if len(lots) > 1 else w + "/out", f"{name}.lot{i}" if len(lots) > 1 else name, groups)
        for g in G: os.remove(g)
    if len(lots) > 1: sum_outputs(sorted(glob.glob(w + "/sum/*.npz")), w + "/out", name, groups)
    m = json.loads(str(np.load(f"{w}/out/{name}.g0.npz")["meta"])); nfile = len(set(m["files_done"])); want = rg[-1][1]
    assert nf == 0 and m["events"] == ev and nfile == want, (name, "events", m["events"], ev, "files", nfile, want, "failed", nf)
    for g in sorted(glob.glob(w + "/out/*.npz"), reverse=True): os.replace(g, f"{D}/{os.path.basename(g)}")       # g0 last: it marks the data set as complete
    shutil.rmtree(w); print(f"{name}: {len(F)} outputs, {size/1e9:.2f} GB -> {sum(os.path.getsize(g) for g in glob.glob(f'{D}/{name}.g*.npz'))/1e9:.2f} GB, {ev/1e6:.1f} M events, {nfile} files, {time.time()-t0:.0f}s", flush=True)
print(f"{len(glob.glob(D + '/*.g0.npz'))} data sets ready in {D}; waiting for jobs:", ", ".join(f"{a} ({b} of {c})" for a, b, c in wait) or "none")
