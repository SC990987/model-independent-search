#!/usr/bin/env python3
"""Write and submit one plain HTCondor cluster. Standard library only.
  submit.py --tag T --max-events N --files K [--split M] [--only regex] [--limit n] [--dry]
One job covers up to K files of one sample; with --split, further files go to further jobs. Refuses more than 200 jobs without --yes-more-than-200."""
import argparse, json, os, re, shutil, subprocess, sys, time
p = argparse.ArgumentParser(); A = p.add_argument
A("--tag", required=True); A("--max-events", type=int, default=0); A("--files", type=int, default=2); A("--split", type=int, default=1); A("--select", default=""); A("--only", default="."); A("--list", help="file with exact sample names"); A("--jobs", help="file with one job per line: sample first:last max-events [select or -] [events to skip]; replaces the sample loop"); A("--limit", type=int, default=0)
A("--memory", type=int, default=4000); A("--max-bins", type=int, default=0, help="bins per output file; a job writes several files if needed (memory: about 1.5 GB + 0.3 GB per million bins)"); A("--year", default="2018"); A("--dry", action="store_true"); A("--avoid", default="", help="comma-separated worker names the jobs must not run on, e.g. cmswn2165.fnal.gov (a machine where every copy hung on 2026-12-31)"); A("--module", default="run", choices=("run", "control"), help="control: candidates in the QCD control regions (mis/control.py)"); A("--yes-more-than-200", action="store_true"); a = p.parse_args()
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); os.chdir(ROOT)
EOS = "/store/user/scampbel/model-independent-search"; PKG = open("condor/PACKAGE").read().strip(); IMG = subprocess.run(["./env.sh", "--print-image"], capture_output=True, text=True).stdout.strip()
left = int(subprocess.run(["voms-proxy-info", "-timeleft"], capture_output=True, text=True).stdout.strip() or 0); ac = int(subprocess.run(["voms-proxy-info", "-actimeleft"], capture_output=True, text=True).stdout.strip() or 0)
if min(left, ac) < 24 * 3600: sys.exit(f"STOP: proxy has only {min(left, ac)/3600:.1f} h left; ask the owner to renew it.")
DATA = set(json.load(open(f"config/data_{a.year}.json"))["samples"]); S = {**json.load(open(f"config/samples_{a.year}.json"))["samples"], **{k: {} for k in DATA}}; jobs = []      # collision data only for the uses in docs/control_regions.md
for l in (open(a.jobs) if a.jobs else ()):
    q = l.split() + ["", ""]; q[3] = "" if q[3] == "-" else q[3]; sk = int(q[4] or 0); assert q[0] in S, q[0]
    jobs.append((q[0], q[1], int(q[2]), f"{q[0]}{q[3] and chr(95) + q[3]}_{q[1].replace(':', '_')}{f'_s{sk}' if sk else ''}.npz", q[3] or "-", sk))
for n, s in () if a.jobs else S.items():
    if n in DATA: continue                                     # collision data only through an explicit --jobs list
    if not re.search(a.only, n) or (a.list and n not in open(a.list).read().split()): continue
    for k in range(a.split):
        i = k * a.files; j = min(i + a.files, len(s["files"]))
        if i >= len(s["files"]): break
        jobs.append((n, f"{i}:{j}", a.max_events, f"{n}{a.select and chr(95) + a.select}_{i}_{j}.npz", a.select or "-", 0))
if a.limit: jobs = jobs[:a.limit]
if len(jobs) > 200 and not a.yes_more_than_200: sys.exit(f"STOP: {len(jobs)} jobs; more than 200 needs the owner's OK.")
if a.module == "run" and "PLACEHOLDER" in open(f"config/fakes_{a.year}.json").read(): sys.exit("STOP: config/fakes is a placeholder; run scripts/fake_fit.py fit first.")
D = f"condor_logs/{a.tag}"; os.makedirs(D, exist_ok=False)
subprocess.run(["tar", "czf", f"{D}/code.tgz", "--exclude=__pycache__", "mis", "config"], check=True)
shutil.copy2("condor/job.sh", f"{D}/job.sh")          # Condor reads the script when a job starts: keep a frozen copy per batch
open(f"{D}/jobs.txt", "w").write("".join(f"{x[0]}, {x[1]}, {x[2]}, {x[3]}, {x[4]}, {x[5]}, {'data' if x[0] in DATA else 'mc'}\n" for x in jobs))
open(f"{D}/job.sub", "w").write(f"""universe = vanilla
executable = {D}/job.sh
arguments = $(sample) $(files) $(nmax) {EOS}/{a.tag} $(out) {PKG} {IMG} $(sel) $(skip) {a.max_bins} {a.module} $(kind)
transfer_input_files = {D}/code.tgz
should_transfer_files = YES
when_to_transfer_output = ON_EXIT
transfer_output_files = ""
output = {D}/$(Cluster)_$(Process).out
error = {D}/$(Cluster)_$(Process).err
log = {D}/cluster.log
use_x509userproxy = true
x509userproxy = {os.path.realpath(os.environ.get('X509_USER_PROXY', f'/tmp/x509up_u{os.getuid()}'))}
request_memory = {a.memory}
request_disk = 12000000
request_cpus = 1
+JobFlavour = "workday"
{('requirements = ' + ' && '.join(f'(TARGET.Machine != "{h}")' for h in a.avoid.split(','))) if a.avoid else ''}
queue sample, files, nmax, out, sel, skip, kind from {D}/jobs.txt
""")
print(len(jobs), "jobs; proxy hours left", round(min(left, ac) / 3600))
if a.dry: sys.exit()
subprocess.run(["eos", "root://cmseos.fnal.gov", "mkdir", "-p", f"{EOS}/{a.tag}"], check=True)
r = subprocess.run(["bash", "-c", f"condor_submit {D}/job.sub"], capture_output=True, text=True); print(r.stdout[-400:], r.stderr[-400:]); open(f"{D}/submitted.txt", "w").write(time.ctime() + "\n" + r.stdout)
