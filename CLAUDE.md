# Model-independent search: rules for every session

CMS PhD project. Sort every event by the objects in it, including compound objects (J/psi, Z, W, top,
Higgs candidates), histogram every combination that occurs, and scan all of it for excesses.
These rules come from the project owner. Follow them unless they change them.

## Hard limits
- **Simulation only, with one exception.** Do not open collision data until the owner says so. Exception (owner, 2026-12-31: "measure QCD in data control regions"): the
  regions in `docs/control_regions.md`, and the prediction made from them (`mis/fakes.py`). Never look at, print or store the search classes of collision data. Later: search Run 2, confirm in Run 3.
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
- 2026-12-31: independent audit by Claude Fable 5.2 done: `docs/audit.md` (23 findings; verdict and open decisions at its top and in its Section 5),
  guide updated to version 3. Final outputs on EOS: `pass6` (144 jobs, all samples, up to 8 files each) and `dyfull2` + `dyfull2b` (all 204 files of
  Drell-Yan M-50). Local stores: `.cache/merge/p6` (pass6) and `.cache/merge/p6dy` (pass6 with the full Drell-Yan); test results in `.cache/results_p6`.
  Earlier audit passes on EOS (kept, superseded): `pass3cal`, `pass3`, `pass4`, `dyfull`, `pass5cal`, `pass6cal`.
- Audit outcome in one line each: the jobs are ready; the region scan is sound only with the "complete floor" and then scans almost nothing because of the QCD
  samples; H->4l is not found once Z+jets is measured (2.8 sigma); jet labels and tau-pair scores stay weak; data-phase inputs (scale factors, JES/JER, trigger
  thresholds) are not in the jobs and force a second full pass.
- 2026-12-31: owner's decisions: add the unused Z+jets samples and rerun H->4l; measure QCD in data control regions; add the data-phase inputs to the jobs; leave out the
  four samples without a cross section (effect negligible); report Upsilon(2S) separately; use unprescaled triggers only; then the reduced scale-up. Corrections to the audit:
  `docs/audit.md` Section 6.
- 2026-12-31 (after the decisions above): built and tested: QCD factors from data (`config/fakes_2018.json`, `docs/control_regions.md`), data-phase inputs, unprescaled triggers only, all ten
  Z+jets samples. EOS: `dyj1` (Z+jets, complete), `pass7` + `pass7b` (small pass), `side1` + `side1b` (sideband prediction from all 36 data sets; of `side1b` only EGamma_2018D 336:348 is used),
  `ctl1`-`ctl4` (control regions). Local store `.cache/merge/p7` (inputs `.cache/merge/p7_in/in`), results `.cache/results_p7`.
  H->4l: 3.1 sigma as simulated (`docs/null_closure.tex`). Strict region scan with QCD from data: no false alarms, but it scans almost nothing because W+jets and low-mass Drell-Yan are still too heavy.
- 2026-12-31: reduced scale-up started, 896 jobs in three stages (`condor/scaleup_w0.1/stage1.txt` 350, `stage2.txt` 320, `stage3.txt` 226; tags `full1`, `full2`, `full3`), one test job (`test14`) passed. It replaces
  `pass7`; Z+jets above 50 GeV (`.cache/merge/dyj1sum`) and the data (`.cache/merge/side1sum`) are complete and are not run again. Check the EOS space (`eosquota`; about 125 GB needed) before each stage.
- 2027-01-01: reduced scale-up complete: 896 jobs, 4.93 billion simulated events in 198 data sets (EOS: `full1`-`full3`, `fullr2` for two lines whose input file is damaged at some sites, `jpsi2t` + `jpsi2` for J/psi). Sums in
  `.cache/merge/full/in`, links in `.cache/merge/full_in/in`, store `.cache/merge/p8`, results `.cache/results_p8`. Found with it: the J/psi and Upsilon cross sections lacked the probability of the forced decay to two muons (17 and 40-52 times
  too large in everything before this date, `docs/audit.md` Section 6); use `jpsi2t` + `jpsi2`, never the J/psi outputs of `full1`.
- 2027-01-01, full-size results: strict region scan (all processes, QCD from data) has no false alarm in the null test and can look at 2,752 ungrouped + 3,915 grouped classes in a real search; Z->tautau and top pairs are found with it; classes with e/mu pairs, soft
  leptons or only jets/photons are not covered (`mis/store.py: covered`). H->4l 3.2 sigma. 22 false narrow peaks in 26,360 spectra. Guide is version 5. Results before the last correction: `.cache/results_p8_before_model`, before the J/psi correction: `.cache/results_p8_before_br`.
  Next obstacle for the strict scan: the J/psi sample (68 real events per simulated one). Not remade: tau-pair scores (5% J/psi and Upsilon with the old weights inside).
- 2027-01-01, second audit (`docs/audit2.md`) and corrections of its findings 1-5 (its Section 7): Z+jets joining, Z subtraction in the control regions (new `config/fakes_2018.json`), search-wide p-value of the peak finder, truth
  acceptance, Table 6. Everything that carries the factors was run again: EOS `dyj2` (196 jobs), `full4` (633), `side2` (180), and `test18`, `dyj2r`, `full4r`, `side2r`, `side2s` for the 61 lines of these that failed or hung
  (EOS did not take the copies at 12:46-12:56; empty or partial files of them remain in the first three folders, `scripts/fetch_sum.py` with all eight tags skips them); job lists `condor/refit/`. Still valid from before: QCD, photon+jets and diphoton outputs of `full1`, `full3`.
  Superseded: `dyj1`, `full2`, `side1`, `side1b`, `jpsi2`, `jpsi2t`, `fullr2` and the other samples of `full1`; never mix them with the new ones.
- 2027-01-01, results with these corrections (guide version 6): inputs `.cache/merge/refit_in/in` (links), store `.cache/merge/p9`, test results `.cache/results_p9`; before them: `.cache/results_p8` (the rows of store `p8` are deleted). Strict region scan: no false alarm,
  2,736 ungrouped + 3,861 grouped classes; Z->tautau and top pairs found; H->4l 3.5 sigma; QCD prediction 10-25% lower in common lepton classes; 13 false narrow peaks in 26,430 spectra. Findings 6-9 (texts) corrected too.
  New: the peak finder reports all three Upsilon states in only 19 of 40 random draws (a neighbour makes it call a peak "edge"); one draw is not a test. The points left open here are closed by the next entry.
- 2027-01-02, the three open points of the second audit (owner: "make the change and submit the 200 jobs. also fix problems 2-3"; `docs/audit2.md` Section 8; guide version 7): (1) the region scan uses the uncertainty of every QCD factor (`mis/fakeunc.py`,
  `mis/scan.py: fake_shifts`; 195 jobs: EOS `side3` + `test19` = all data sets, prediction identical to `side2`; `fac1` + `fac2` = partial simulation, only for shares, never for yields); (2) the peak finder fits close peaks together (`mis/scan_peak.py: resolve`;
  `tests/test_resolve.py` still fails for step edges and faint triplets); (3) every joined Z+jets sample has the inclusive cross section of its range (`scripts/make_xsec.py`). Store `.cache/merge/p10` (inputs `.cache/merge/refit_in/in`, shifts `fakeunc.npy`),
  results `.cache/results_p10`; the rows of store `p9` are deleted. Classes with one muon and jets at S_T 150-400 GeV: valid, but nearly blind (F of central muons above 50 GeV: 440%).
  Results: strict scan no false alarm, 2,738 + 3,861 classes; top pairs and Z->tautau found; H->4l 3.5 sigma; 31 false narrow peaks in 28,107 spectra (27 also with the old finder on the same pseudo-data).
- 2027-01-02, later: the peak finder is no longer blind beside a very strong peak (pseudo-experiments leave out the regions under removed peaks; `docs/audit2.md` Section 8, end); peak tests of it: `.cache/results_p10b`, everything else `.cache/results_p10`. `tests/test_strong_peak.py` fails one of four conditions (34 of 40, limit 36).
  Open: the simulated e+e- spectrum jumps by about 30% at 50 GeV, where two Drell-Yan samples meet (false peak at 51.9 GeV). The owner deleted the old local inputs (`.cache/merge/full`, `pass7`, `pass7b`, `dyj1sum`, `side1sum`) except the 47 files that `refit_in` links to; the rest is on EOS. Committed on branch `first-working-version`.
- Before 2026-12-31 (partly superseded): owner's decisions, `docs/audit.md` Section 5: scale up now or after adding the data-phase inputs; all events (`condor/full`, 1,267 jobs) or the
  reduced lists (`condor/full_w0.1`, 883 jobs); confirm the MET-filter list; what finder 1 may assume about QCD; keep the minimum-score rule and jet labels.
  Commit or push only when the owner asks.

## Running it
- `./env.sh CMD` runs CMD in the container. Submit: `python3 condor/submit.py --tag NEWTAG --jobs LIST [--memory MB] [--max-bins N]` (never reuse a tag;
  each batch keeps its own copy of the job script). A line of LIST: `sample first:last max-events [tautau|notautau|-] [events to skip]`.
- `--max-bins 12000000` makes a job write several outputs (`x.npz`, `x.p1.npz`, ...) instead of exceeding 6 GB: needed for whole files of TTTT, ttZ, ttW, ttH.
- A job that could not read one of its files ends with exit code 3 and the word INCOMPLETE in its `.out`; resubmit those lines under a new tag.
- `scripts/fetch.sh TAG [DIR]`, `scripts/merge.sh STORE INPUTDIR`, `scripts/run_tests.sh STORE INPUTDIR`, then `scripts/guide_tables.py STORE DYSTORE`,
  `scripts/plots_spectra.py STORE`, `scripts/plots_tests.py STORE NAME...`, `scripts/plots_h4l.py DYSTORE`, `scripts/h4l.py DYSTORE 117 128`, `docs/build.sh`.
- Large batches: `./env.sh python scripts/fetch_sum.py OUT TAG [TAG...]` fetches finished data sets from EOS, adds them up one at a time and keeps only the sums (`.cache/merge/OUT/in`); run it again until nothing is
  waiting. Then `JOINS=2 ROUNDS=4 scripts/merge.sh STORE INPUTDIR` (a quarter of the disk space for the split files). Never more than two joins at once (memory).
- After merging, before the tests with suffix `d`: `./env.sh python -m mis.fakeunc STORE DATASUMS PARTIALSIM` (now `.cache/merge/side3sum/in` and `.cache/merge/fac1/in`; 5 minutes). Without the table the scan stops with a message. `scripts/factor_impact.py STORE` makes its table and figure.
- `docs/dataphase.tex` explains the control regions; `scripts/sideband_vs_sim.py STORE` compares the prediction with simulated QCD; scan tests with suffix `d` use the prediction, `y` adds shape uncertainties.
- `scripts/run_tests_data.sh STORE`: only the tests with QCD from data (about 15 minutes). `tests/scan_test.py STORE closuredft 0/1 6 - TT,ST,WW`: closure test with other processes. `scripts/strict_cover.py STORE`: what the strict scan can look at.
  Never edit a shell script while it runs.
- Small pass: `condor/pass_small.txt` (144 jobs, `--memory 6000`). All of Drell-Yan M-50: `condor/dy_full.txt` (68 jobs). Scale-up lists: `condor/full/` and `condor/full_w0.1/`
  (made by `condor/make_full.py PASSDIR OUTDIR [--weight W] [--skip REGEX]`; Drell-Yan M-50 is left out because it is complete). At full size, add the outputs of
  each dataset with `./env.sh python -m mis.merge sum --inp DIR --out DIR2` before `scripts/merge.sh` (disk).
- Calibration order, each step needs a complete small pass made with the previous one: `scripts/tt_chance.py`, `scripts/calibrate.py`, `scripts/tt_cond.py build`,
  `scripts/min_score.py DIR --write`. Check with `scripts/label_roc.py DIR OUT.json`.
- Tests without the merged store: `tests/test_bitmask.py`, `test_scan_region.py`, `test_scan_floor.py`, `test_scan_shape.py`, `test_companion.py`, `test_datapath.py`, `test_scan_peak.py`, `test_peak_fit.py`, `test_search_p.py`,
  `test_injection.py`, `test_coverage.py`, `test_overlap.py`, `test_fsr.py`, `test_threshold.py`, `test_sideband.py`, `test_bad_weights.py`, `test_forced.py`, `test_stitch.py`, `test_search_peak.py` (4 minutes), `test_acceptance.py`,
  `test_factor_unc.py` (3 minutes), `test_resolve.py` and `test_strong_peak.py` (4 minutes; both fail, see `docs/audit2.md` Section 8).
- Drell-Yan M-50 must be run as two parts (`tautau`, `notautau`); never merge them with an unsplit output. A merged store must not mix a partial and a full copy of
  the same dataset.
- Each merged store takes about 25 GB in `.cache/merge`; the `/uscms_data` quota is 200 GB. Remove old local stores before merging (never anything on EOS).
