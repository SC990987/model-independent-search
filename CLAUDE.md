# Model-independent search: rules for every session

CMS PhD project. Sort every event by the objects in it, including compound objects (J/psi, Z, W, top,
Higgs candidates), histogram every combination that occurs, and scan all of it for excesses.
These rules come from the project owner. Follow them unless they change them.

## Hard limits
- **Simulation only.** Do not open collision data until the owner says so. Later: search Run 2, confirm in Run 3.
- **Write only** to this repo and to `/store/user/scampbel/model-independent-search` on `cmseos.fnal.gov`.
  Everything else is read-only. **Never delete anything on EOS.** Large outputs go on EOS, not in the repo.
- Ask before overwriting anything already in the repo.
- Standalone project: use nothing from SIDM (code, environment, samples, settings) and copy no code from the
  owner's other projects. Do not change anything else in the surrounding CMSSW area. No `scram b`.
- Never print the VOMS proxy file or commit it. Never read `~/.globus`.
- Ask before submitting more than 200 Condor jobs.

## Environment
- cmslpc. Repo: `/uscms/home/scampbel/nobackup/CMSSW_17_0_0_pre4/src/model-independent-search`.
- `~/nobackup` is a link into `/uscms_data` and may not resolve in a container: bind-mount `readlink -f ~/nobackup`.
- Python comes from a container or release on `/cvmfs`, the same one interactively and on Condor workers.
  If CMSSW itself is not used, do not run `cmsenv` (it changes the Python paths).
- Install every Python package into `.python_packages` (git-ignored). Install nothing in `~/.local` or elsewhere
  in home outside `~/nobackup`. Set `PYTHONNOUSERSITE=1`.
- pip, Apptainer and all other caches go in `.cache` (git-ignored).
- Condor workers cannot see `/uscms/home` or `/uscms_data`, including this repo. Pack `.python_packages` once, put it
  on EOS, and have each job fetch it with `xrdcp`. Use a new file name whenever the packages change.
- Find samples with `dasgoclient`, check them in McM, read NanoAOD over xrootd.

## Condor
- Plain HTCondor: own submit files and `condor_submit`. No Dask or any other scale-out tool.
- Send the code with each job; each job copies its output to EOS with `xrdcp`.
- The owner creates the CMS VOMS proxy. Pass it with `x509userproxy`. Check with `voms-proxy-info` that it outlasts
  the jobs. If it is missing or about to expire, stop and tell the owner.
- Run one test job before each new batch.

## What to build (write all of it here)
1. **Coffea event classifier** covering everything standard NanoAOD can identify.
   - Basic: electrons and muons down to the lowest pT NanoAOD keeps; hadronic taus including boosted taus; photons;
     jets (light, b, c, forward); large-radius jets for boosted W/Z/H/top; missing energy. Keep the charge of every
     lepton and tau. When collections overlap, count each particle once.
   - Compound: J/psi, psi(2S), Upsilon to mumu and ee; Z to ee, mumu, tautau, qq, bb; W to e nu, mu nu, tau nu, qq;
     top to bW; Higgs to gamma gamma, ZZ, WW, tautau, bb, mumu. Allow compounds of compounds (W+b to top, ZZ to Higgs).
     With neutrinos, use the visible or transverse mass.
   - Score each grouping by how well its mass fits the known particle given detector resolution, and by how often
     unrelated objects would give that mass by chance. Compare with leaving the objects separate. Keep best and runner-up.
   - Every event goes in exactly one exclusive class, including events that match nothing. Report every drop and why.
2. **Bitmask per event** recording how many of each object it has. Use bit operations to list only the combinations the
   event contains. Fill a small set of histograms per combination, including invariant masses.
3. **Scan over every histogram** with at least two independent excess finders, giving local and global p-values: one
   compares with simulated background, the other looks for a peak on a smooth fit without using simulated background.

## Samples
Start with 2018 simulation; the year is a setting. Cover QCD, photon+jets, diphoton, W+jets, Z+jets (low-mass Drell-Yan,
decays to taus), W/Z+photon, ttbar, single top, ttbar + W/Z/photon/H, dibosons, tribosons, Higgs in the decays above,
J/psi (direct and from b), psi(2S), Upsilon. Remove events counted twice between samples. If a sample does not exist, say so.

## Tests
- Coverage: every NanoAOD collection listed, used or not, and why not.
- Truth: hadronic taus and every compound decay against generator information; efficiency and fake rate.
- Bitmask: combination lists against brute-force enumeration on a few thousand events.
- Excess finders: inject peaks of known size, check recovered significance; compare one finder with pyBumpHunter.
- Null: pseudo-data from one half of the simulation, background from the other; flagged excesses must match chance.
- Closure: remove WZ (three leptons), Higgs near 125 GeV (four leptons), J/psi near 3.1 GeV (two muons), Z to tautau, one
  at a time. If one is not found, report the luminosity it would need.
- Grouping: ttbar alone has no real Z; check grouping makes no false peaks.

## How to work
- Start with a few files per sample and get every test running before scaling up.
- Give a source for every cross section, correction and constant. No source: mark it missing. **Never fill in a guess.**
- If a test fails, show the failure. Do not adjust cuts or thresholds to make it pass.
- Read summary tables and plots, not event-by-event output.
- Final deliverable: a **PDF study guide** for the owner: the background knowledge needed, what was done at every step, the
  relevant plots and how to read them. It must also say what works, what fails and what is uncertain (the two-page report).

## Status
- 2026-12-30: plan approved by the owner ("go ahead and build this, starting with a few files per sample and one Condor test job"); cross sections
  from GenXSecAnalyzer where nothing is published.
- 2026-12-30: first pass done: 168 M events from all 142 datasets, up to 8 files / 1.5 M events each (EOS: `pass1*`). Results and what fails: `docs/guide.pdf`.
- 2026-12-30: owner's decisions: isolated and soft leptons are separate types; jet-based labels need a minimum score; the region scan is trusted only where
  no simulated event stands for more than about 10 real ones. All three are built (EOS: `pass2`, 143 jobs, 166 M events; test results in `.cache/results_p2`,
  first pass in `.cache/results_p1`). The third rule does not stop the false alarms, see `docs/guide.pdf`.
- Next: independent audit with Claude Fable 5.2 (`docs/audit_prompt.md`) BEFORE scaling up. Scaling up (about 3,100 jobs) is the owner's decision.
  Committed on branch `first-working-version`. Commit or push only when the owner asks.

## Running it
- `./env.sh CMD` runs CMD in the container. Submit: `condor/submit.py --tag NEWTAG ...` (never reuse a tag; each batch keeps its own copy of the job script).
- `scripts/fetch.sh TAG [DIR]`, `scripts/merge.sh STORE INPUTDIR`, `scripts/run_tests.sh STORE`, then `scripts/plots_*.py`, `scripts/guide_tables.py`, `docs/build.sh`.
- `condor/submit.py --jobs condor/pass_small.txt` repeats the 143-job small pass. `scripts/min_score.py` must be rerun after `scripts/calibrate.py`.
- Tests without the merged store: `tests/test_bitmask.py`, `test_scan_region.py`, `test_scan_peak.py`, `test_peak_fit.py`, `test_injection.py`, `test_coverage.py`.
- Samples with many objects (TTTT, ttW) need fewer events per job: 1.5 M events exceeded 6 GB of memory.
- Drell-Yan M-50 must be run as two parts (`--select tautau`, `--select notautau`); never merge them with an unsplit output.
