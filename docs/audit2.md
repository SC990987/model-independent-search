# Second audit: code and results at commit db34c1b

Date: 2027-01-01. Auditor: Claude Fable 5.2. A check only: nothing in the code, the configuration, the documents or the stored results was changed.
My scripts and their outputs are in `.cache/audit2` (git-ignored). Commands below are run from the repository root; `A=.cache/audit2`.

## 1. Verdict

**Correct apart from specific points. One of them is serious: the ten Z+jets samples are joined with a wrong cross section for one sample, so the
simulated Z+jets background is 20–35% too high in classes with jets and about 8% too low without jets. It has to be corrected (140 Condor jobs) before the
method is frozen.**

- Everything that I checked in the bookkeeping, the normalisation of all other samples, the blinding, the p-values of finder 1, the J/psi and Upsilon
  cross sections, the coverage rule of the strict scan and the tables of the guide is correct (Section 4 says how each was checked).
- The null, closure and injection tests compare the simulation with itself. Their conclusions do not depend on finding 1. H->4l moves from 3.2 sigma to
  between 3.3 and 3.7 sigma.
- A comparison with collision data does depend on it. With the present store the Z+jets classes, which are among the most populated lepton classes,
  would disagree with data by several times the 4.2% uncertainty assigned to this process.
- The peak finder's fit, local significance and global p-value are correct, but its search-wide p-value is 3 to 7 times too small near the 5 sigma threshold (finding 3).
  No stored number depends on it; a claim from collision data would.

**Freezing the method.** Not yet. Needed first: finding 1 (140 jobs, new store, all tests again) and a decision on findings 2 and 3. After that I see no reason in what I
checked against freezing and preparing to open the search classes. Findings 4 to 9 are corrections of tables and text.

Findings: 1 serious (needs jobs); 2 moderate (the Z subtraction in the control regions, inside the assigned uncertainties; the search-wide p-value of the peak finder); 1 in a column of the truth table; 5 in the documents only.

## 2. Findings, most serious first

### Finding 1. The Z+jets sample with pT(Z) 0–50 GeV has a cross section 3.97 times too large (serious; Condor jobs needed)

**What is wrong.** `config/xsec_2018.json` gives `DYJetsToLL_LHEFilterPtZ-0To50_MatchEWPDG20...` 5,936.4 pb. It is not measured: `scripts/make_xsec.py:33-34`
sets it to "inclusive sample minus the other five pT(Z) ranges". That assumes the sample contains every event below 50 GeV. It does not: it contains no
event with a generator-level pT(Z) of exactly zero, and 69% of the inclusive cross section (4,432 of 6,434 pb) is there (events in which the Z has no recoil at matrix-element level).
The true cross section of the sample is about 1,497 pb. The same assumption is in the joining weight, `mis/overlap.py:128-142` (`share`): the cell "0–50 GeV" of
`config/year_2018.json` (`stitch`, luminosity 8.5967/fb) is treated as covered by this sample also at pT(Z) = 0.

**Evidence (reproducible).**

1. `./env.sh python $A/ptz0.py 3` (three files per sample, other files than every other check here; output `$A/out/ptz0.log`):
   - inclusive sample: 2,964,774 events, 1,676,754 (56.6%) with `LHE_Vpt == 0`;
   - 0–50 GeV sample: 2,658,040 events, **0** with `LHE_Vpt == 0` (smallest value 0.003 GeV). A second set of three files (3,051,378 events, `$A/out/zreco_*PtZ-0To50*.json`) also has none, and a third (3,697,796 events, `stitch_check.py`) has the same split by number of partons.
   - In each of the 23 populated cells of (pT(Z) in 7 ranges above zero) x (0, 1, 2 partons) the sample agrees with the inclusive sample only if its cross section
     is 1,400–1,770 pb; all cells together: **1,496.7 ± 3.1 pb**. Configuration / this = **3.966**.
2. Primary source: the generator request of the sample in McM (`SMP-RunIISummer20UL18wmLHEGEN-00314`, public interface
   `cms-pdmv-prod.web.cern.ch/mcm/public/restapi/requests/from_dataset_name/<name>`): cross section **1,437 pb**, its own grid pack (`DYJetsToLL_012j_Zpt-0To80`),
   `LHEVpTFilter` with `VpTMin = 0`, `VpTMax = 50`. The other five ranges agree with the configuration within 10% (50–100 GeV: McM 361.7, configuration 397.2 pb).
3. `./env.sh python $A/stitch_check.py 3` (`$A/out/stitch_check.log`): with the configured cross section the sample predicts 2,553 pb for (0–50 GeV, 1 parton) where the
   inclusive sample has 643.5 ± 2.8 pb and the 1-parton sample 642.2 ± 1.0 pb (ratio 3.97), and 704 against 176 pb for 2 partons (4.00). All other samples agree with the
   inclusive one within 0–3% in their sums; no event of any sample lies outside its own cell.

**My attempt to disprove it.** The comment in `scripts/make_xsec.py:18-19` gives the reason for the subtraction (the MiniAOD was not readable) and a check: the inclusive
sample has 5,930 ± 8 pb below 50 GeV. That check is right (I find 5,929 pb) but it tests the inclusive sample, not whether the 0–50 sample contains those events.
A different sharing between parton multiplicities in the two generators cannot explain it either: the same factor 3.97 appears in every cell above zero, and the
50–100 and 100–250 GeV samples, made the same way, agree with the inclusive sample cell by cell. `docs/audit.md` and `docs/control_regions.md` do not mention the point.

**Effect.** The total Z yield is almost unchanged (errors cancel: 0.98 below 50 GeV at generator level, 0.995 after a Z->mumu selection), which is why no yield check
saw it. The composition is wrong:

| generator level, pT(Z) < 50 GeV (`$A/out/zjets_combine.log`) | joined as in the code / inclusive sample alone |
|---|---|
| pT(Z) = 0 | 0.742 |
| pT(Z) > 0, 0 partons | 1.774 |
| 1 parton | 1.581 |
| 2 partons | 1.732 |

Own count at reconstructed level, independent of the analysis code (`$A/zjets_reco.py`, `$A/zjets_combine.py`; two tight isolated opposite-sign muons, 70–110 GeV,
jets above 30 GeV; 3 to 6 files of five samples):

| Z->mumu + N jets | joined as in the code / true | with the correction below / true |
|---|---|---|
| 0 | 0.918 ± 0.002 | 1.001 ± 0.002 |
| 1 | 1.290 ± 0.007 | 1.004 ± 0.005 |
| 2 | 1.267 ± 0.015 | 0.993 ± 0.009 |
| 3 | 1.228 ± 0.034 | 0.997 ± 0.020 |
| 4 or more | 1.23 ± 0.08 | 1.03 ± 0.05 |

In the stored results (`./env.sh python $A/dy_classes.py`, from the job outputs in `.cache/merge/full_in/in`; the ten data sets add up exactly to what the store holds):
the 0–50 sample supplies 17% of the Z+jets yield in the classes "mu-mu+" and "e-e+" without jets, 34% with one jet, 31% with two, 24% with three. Z+jets there is too high
by a factor 1.20–1.34 (one jet), 1.19–1.30 (two), 1.14–1.22 (three), and between 0.87 and 1.15 without jets (the stored outputs cannot separate pT(Z) = 0, so these are
bounds; the count above gives 0.92). The same holds for the Z(mm), Z(ee) and Z(tautau) labels and for every class that contains a Z plus misidentified objects
(three and four leptons). Uncertainty assigned to the process: 4.2% (`.cache/merge/p8/norms.json`).

Results of the guide:
- **H->4l** (Section 3.10): Z+jets in the window is 51.3 events, 15.8 of them from the 0–50 sample. Corrected: 39.5–48.2. Background 75.8–84.5 instead of 87.6;
  expected significance **3.3–3.7 sigma instead of 3.2** (4.7–4.9 instead of 4.6 without uncertainties). The conclusion "not found at 5 sigma" stands.
- **Null tests, injection tests, truth tests:** pseudo-data and background come from the same simulation, so the false-alarm rates are not affected in kind. The numbers
  will move when the store is remade; I cannot give the size without the rerun.
- **Closure tests:** WZ, Z->tautau and H->4l sit on a Z+jets background that is 20–30% too high (Z->tautau is itself part of the joined samples). "Found / not found" may
  change only where a result is marginal; the stated luminosities will move.
- **Prediction from data:** the real leptons subtracted from the sideband (`mis/processor.py`, rows with bit 18) come from the same Z+jets jobs and carry the same error.
- **A real search:** Z + jets classes would show a deficit of data of 15–25%, and Z + 0 jets an excess of about 9%, against a 4.2% uncertainty.

**Could a test have seen it?** No test compares the joined Z+jets samples with the inclusive sample. `tests/test_overlap.py` covers the photon rules only. The weights add up
to 1 in every cell, which is all the docstring of `share` asks for.

**Condor jobs:** yes. The weight of every event below 50 GeV in the inclusive, 0-, 1-, 2-parton and 0–50 samples is fixed inside the jobs: 140 of the 196 lines of
`condor/dy_joined.txt` (46 + 20 + 20 + 10 + 44). The 56 lines of the five samples above 50 GeV are not affected. Then the sums, the merge and all tests again.
Correcting only the cross section at merge time is not enough: events with pT(Z) = 0 would stay 26% too low and the total would drop by 18%.

**Proposed fix.** In `config/year_2018.json` let the 0–50 sample cover pT(Z) > 0 only (an event with `LHE_Vpt == 0` is shared between the inclusive and the 0-parton
sample). Give the sample its own cross section: GenXSecAnalyzer if the MiniAOD can be read, otherwise the inclusive cross section times the fraction of inclusive generator
weights with 0 < pT(Z) < 50 GeV, measured on all files (needs `genWeight` and `LHE_Vpt` only). Recompute its luminosity (about 34/fb instead of 8.6/fb). Add a test that
compares the joined samples with the inclusive one in bins of pT(Z) (including zero) and parton multiplicity. With these two changes my count returns 1.00 in every bin
(right column above).

### Finding 2. In the control regions the Z subtraction is three times too small (moderate; inside the assigned uncertainties)

**What is wrong.** `mis/control.py:88` multiplies every simulated event by the joining weight `overlap.share`. The control-region jobs ran only the inclusive Z+jets sample
(`condor_logs/ctl3/jobs.txt`, line 25; it is the only Z sample in `.cache/merge/ctl3/in`), and their configuration already contained the ten-sample joining
(`condor_logs/ctl3/code.tgz`). The inclusive sample alone therefore enters with its share, 0.41 down to 0.001, instead of 1.

**Evidence.** The stored candidate weights of that file divided by the generator weight (constant, 25,259.67) are at 0.08–0.47 (quantiles 1% to 99%: 0.079, 0.153, 0.177, 0.328,
0.409, 0.422, 0.472); for W+1 jet, which has no joining weight, the same quantity is within 20% of its median. `./env.sh python $A/ctl_fix.py`: average share 0.31; sum of the
Z weights 2.39e9, without the share 7.19e9 (factor 3.0).

**My attempt to disprove it.** `scripts/fake_fit.py` does not compensate (`load` only applies cross section x luminosity / sum of weights). `docs/control_regions.md` says
"W, Z and top simulation complete", which is true for the events but not for their weights.

**Effect.** I repeated the fit twice with the output path inside the container (`./env.sh env FAKES_OUT=... python scripts/fake_fit.py fit SIM .cache/merge/ctldata/in`):
with the committed inputs (`.cache/merge/ctl3/in`) the result is identical to `config/fakes_2018.json`; with the Z rows at full weight (`$A/ctl_sim_fix`) the factors F change as follows
(`$A/out/fakes_dyfix.json`):

| factor | below 20–26 GeV | above |
|---|---|---|
| muon, jet events (`mu`) | < 1% | 26–50 GeV: −6% central; forward −21% / +22% (the merged bins change); above 50 GeV −8% / −14% |
| electron, jet events (`el`) | < 2% | central 25–32 GeV −62% (now merged with the bins above, which rise 13%); forward −3% to −8% |
| tau (`tau`, `tau_trig`) | < 2% everywhere | |
| muon that fired the trigger (`mu_trig`) | < 1% | 26–35 GeV −6% / −4%; 35–50 GeV −17% / −26%; above 50 GeV −58% / −15% |
| electron that fired the trigger (`el_trig`) | −1% to −4% | 32–43 GeV −14% / −4%; 43–60 GeV −31% / −19%; above 60 GeV −28% / −10% |
| cross-checks `mu_A`, `el_B` | < 2% | up to −17% and −20% |

Every change of a lepton factor is within the uncertainty the bin already has in the file (at most 1.0 times it, mostly below 0.5 times), and within the 50% (muons, taus) and 100% (electrons)
that the scan uses. The tau trigger factor moves by 1–2%, which is up to 1.2 times its small uncertainty in the file (1–3%). The data/simulation ratios of region N go from 0.84–0.85 to 0.82–0.83 (muons). So the prediction from data is not invalid, but its central values for
leptons above 26 GeV that fired the trigger are 5–30% too high.

**Condor jobs:** one control-region job (Z+jets without the joining weight, or all ten samples) gives the exact factors; my numbers above are an estimate made from the stored
weights. Applying new factors means making the prediction again: the 252 data jobs (`side1`, `side1b`) and the subtraction inside every simulated job. Whether that is worth it
before the next full pass is your decision; the effect is inside the stated uncertainties.

**Proposed fix.** In `mis/control.py` use the joining weight only if all joined samples are run, or run all ten. Refit and compare.

### Finding 3. Finder 2: the search-wide p-value is too small by a factor 2 to 7 where it is extended beyond the pseudo-experiments (moderate; no stored number changes)

**What is wrong.** Below the reach of its pseudo-experiments a histogram's global p-value is extended as 1 − (1 − p_local)^T (`mis/scan.py:144`), with T, the effective number of
independent mass points, measured once at the 90% point of the pseudo-experiments (`mis/scan_peak.py:389-393`, `_trials`). T is not a constant: it grows with the significance.
The search-wide p-value (number of histograms x smallest global p-value) needs global p-values near 7e-6 for 7,178 spectra, which are always extended.

**Evidence** (independent review; `$A/agent_peak/c_extension.py`, `c_more.py`, result `c_final.log`): 600,000 background-only pseudo-experiments of the spectrum of
`tests/test_scan_peak.py` (50–200 GeV, 184 masses), T from 2,000 of them as the scan does (T = 225, needed 322 to 1,600). Extended / directly counted global p-value:
0.70 at 1e-2 (± 1%), 0.51 at 1e-3 (± 4%), 0.30 at 1e-4 (± 13%), 0.22 at 3e-5 (± 24%), 0.14 at 1e-5 (6 pseudo-experiments, ± 41%). With the polynomial order fixed the ratio stays
near 0.5, so about half comes from the fixed T and the rest from the choice of the order.

**My check and attempt to disprove it.** I read the two code paths and the log; I did not repeat the 600,000 pseudo-experiments. The direction and the size for a fixed order are
what a trials factor that grows in proportion to the significance gives (3.2 to 5.2 sigma is a factor 1.6; measured 1.9); that rule is from my memory of the look-elsewhere
literature (Gross and Vitells) and was not looked up. `tests/test_search_p.py` tests the extension
for finder 1 only (ratios 0.66–1.11) and nothing tests `_trials`. Measured on one spectrum shape only.

**Effect.** No number of the guide changes (the stored search-wide p-values are 0 because of real resonances). The sentences that the search-wide p-value is "valid ... and
conservative" (`docs/closing.tex:10`, `docs/results.tex:46`) hold for the step over histograms but not for the extended global p-value of finder 2 that goes into it. In a real
search a peak near the 5 sigma threshold would get a search-wide p-value 3 to 7 times too small (roughly 0.3–0.5 sigma too significant), on top of the 0.3 sigma the guide already
states for local significances. The global p-values from pseudo-experiments themselves are on the safe side (1.5–2.75% of null spectra below 0.05).

**Condor jobs:** none. **Proposed fix:** more pseudo-experiments for the few candidates that matter (the direct count is right), or an extension whose T grows with Z, tested
like `tests/test_search_p.py` does for finder 1.

### Finding 4. Truth test: the count "in acceptance" is too high, so that efficiency column is too low (truth table only)

`mis/truth.py:113-129` (`match`) stops at the first decay product that has no reconstructed partner and returns the acceptance flag of the products looked at so far, not of all
(its docstring says all). `mis/core.py:118` counts the decay as "in acceptance". A decay whose first product is inside and unmatched and whose second is outside the detector is
counted. Evidence: `./env.sh python $A/agent_class/h_match_acc.py`: one product inside, one at 1 GeV and eta 4, nothing reconstructed: `True`; the same two in the other order: `False`.
Size, from an independent truth matching on 6,000 Z+jets and 3,000 top-pair events (`$A/agent_class/d_truth.py`): in-acceptance counts are 14% (Z->ee), 9% (Z->mumu), 40% (Z->tautau),
40% (t->bqq) and 6% (W->qq) too high; all other counters agree exactly. The column "efficiency of decays in acceptance" of the truth table would rise, for example Z->ee from 0.46 to
about 0.53 and Z->mumu from 0.62 to about 0.68 (estimate from these events, not from the full sample). "Efficiency of reconstructed decays", purity and everything in the search
are not affected. The counters are filled in the jobs, so the exact numbers come with the next pass; no jobs for this alone.

### Finding 5. Table 6 of the guide: the numbers of data sets and the cross sections are wrong in 24 of 48 rows (document only)

`scripts/guide_tables.py:30-32` counts every summed output file as a data set and adds the cross section of a data set once per file. Evidence:
`python3` block in `$A/out/table6.log`. Examples: top pairs "24 data sets, 6,671 pb" (3 data sets, 833.9 pb); Z+jets above 50 GeV "40, 77,232 pb" (10 data sets; the process
has 6,434 pb); W+jets "5, 77,860 pb" (3, 65,560 pb); single top "12, 866 pb" (6, 304.6 pb); tt+Z "14, 4.10 pb" (3, 0.809 pb); four tops "8, 0.0647 pb" (1, 0.0081 pb).
Effect on results: none. The normalisation does not use this table: I recomputed cross section x luminosity / sum of generator weights for all 377 outputs and it agrees with
`norms.json` in every one. No jobs. Fix: count distinct data sets and add each cross section once.

### Finding 6. "4.93 billion simulated events read" counts the ten Z+jets samples twice (document only)

The Z+jets samples above 50 GeV are read once for Z->tautau and once for the rest; both passes see all 849.5 million events and the guide adds them
(`scripts/guide_tables.py:33`; summary page, Sections 2.1 and 4.3, `CLAUDE.md`). Distinct simulated events read: **4.08 billion**; 3.15 billion kept is right. The sentence
"out of 4.93 billion events read, 3.15 billion were kept" overstates what the double-counting rules and filters remove (0.93, not 1.78 billion). No effect on results, no jobs.

### Finding 7. Classes below 0.1 expected events are not in the store, and the guide does not say so (document only)

`mis/merge.py:150` (`--min 0.1`) drops every class whose total simulated yield is below 0.1 events. `.cache/merge/p8/stat_*.json`: of 771,264 ungrouped exclusive classes that
occur, 274,733 are kept; the 496,531 dropped ones hold 1,093 expected events in total (grouped: 1,305,060 dropped classes, 6,217 events). Four-top events lose 12% (ungrouped) to
21% (grouped) of their yield this way, ttH and ttZ 1–3%, all other samples less than 1% (`$A/out/store_check.log`). Effect on the scan: none, a region needs 0.1 expected
events anyway. But in a real search about 1,100 collision events will fall into classes for which the store has no prediction, and the tests cannot show this case because their
pseudo-data come from the store. The guide (Section 4.1) should state it, and the search should count those events. No jobs.

### Finding 8. Sentences of the guide about the truth, coverage and peak tests that do not say what the numbers are (document only)

Each checked in the code and in the stored files; none changes a search result.
- **W efficiencies** (`docs/results.tex:11`: "receive the right label"). `mis/core.py:124-133` also counts a W inside a correctly labelled top. From the job outputs (own sum of the
  counters): W->qq 0.296, of which only 0.084 get the W(qq) label itself; leptonic W 0.19–0.26, with the W label itself 0.15–0.21.
- **Hadronic taus** (`docs/results.tex:29`: 43% found, 79% real). Boosted taus are left out of both numbers (`tests/test_truth.py:17`). In `.cache/results_p8/tests_truth.json`,
  1,995,824 of 7,484,025 boosted-tau objects are real: 27%. With them, 76% of all tau objects are real.
- **Coverage table** (`docs/tab/coverage.tex:38,39,50`): GenJet, GenJetAK8 and LHE are listed as not used; the code uses them (`mis/objects.py:114-115` for the jet resolution,
  `mis/overlap.py:136` for the joining of finding 1), and PV (`mis/objects.py:50`). `tests/test_coverage.py` compares the table with a typed list, not with the code.
- **Bitmask test.** `tests/test_bitmask.py` prints PASS when it is given no sample (line 20, `all()` of nothing), it is not in `scripts/run_tests.sh`, and its last stored results
  are empty (`.cache/results_p7/tests_bitmask.json` is `{}`, `.cache/results_p8` has none). The number in the guide is from 31 December 02:43, before the later code changes.
  Rerun now on the same four samples: 388,375 combinations, no mismatch; an independent brute force on 660 count vectors: no mismatch. So the statement is true, but it was not tested on the final code.
- **Upsilon(2S)** (`docs/null_closure.tex:61`: "finds Upsilon(2S) at 9.99–10.05 GeV in all four dimuon spectra"). In `.cache/results_p8` it is found in one (1 mu- + 1 mu+, 10.03 GeV,
  10.8 sigma); the spectra with soft muons now have 849, 141 and 69 events and show none. Four of four was true with the Upsilon cross sections that were 40–52 times too large
  (`.cache/results_p8_before_br`; `$A/agent_peak/f_ups.log`).
- **Companion test** (same line: "in 320 invented spectra without a middle peak it never reported one"). The 320 are seeds 1 and 2. Seed 0, the default, reports one false middle peak
  in its 40 spectra (`.cache/tests_companion_0.json`: 11.05 GeV, 4.0 sigma): 1 in 480. Small, but "never" is not what the three stored runs show.
- Reported by the independent review, not re-derived by me: the column "labelled" of the tau-pair table (90/82/81%) is taken before the minimum score and before the competition
  with H(tautau), while 48% of reconstructed Z->tautau decays end with the label (`tests_truth.json`: 10,546,085 of 21,894,148); and "on-shell Z bosons are labelled correctly 89% (88% earlier)"
  is 0.879 in the inclusive sample and 0.886 only if the ten Z+jets samples are added without weights.

### Finding 9. Caption of Table 4: "3.15 million kept events" (document only)

`docs/closing.tex:78` writes `\NKept{} million`; the number is 3.15 billion. No effect.

## 3. Suspected, not shown

- **W+jets normalisation.** In region N the data are at 0.78–0.89 of the simulation (stated in the guide), and the prediction from data is slightly negative in "1 mu+ + MET"
  (−1.0e4 events, −2.8% of the background). Both fit a W+jets simulation that is 10–15% too high, but also an efficiency of the prescaled control triggers that the simulation
  overstates. The assigned uncertainty is 10.5%. It can only be settled with W events of an unprescaled trigger in data, which are search classes.
- **Uncertainty of single factors is not used by the scan.** The scan uses 50% / 100% for the prediction from data, whatever the lepton pT; the file has up to 181% for muons above
  50 GeV that fired the trigger. In the class "1 mu+" only 1.8% of the prediction is above 50 GeV, so there it does not matter. I did not check classes with a hard lepton and jets;
  it needs the prediction split by lepton pT, which the store does not hold.
- **MET filter list.** Still unverified (the page needs a CMS login); the configuration says so itself.

## 4. Every area

| Area | Result | How it was checked |
|---|---|---|
| Sum of generator weights, cross section x luminosity | correct | own recomputation for all 377 outputs against `norms.json` (`$A/norm_check.py`): no difference |
| Events read | correct | every output against DAS file by file (`$A/das_files.py`): 101 sample parts complete, 58 partial ones equal to the sum of the files listed; no file twice; 36 of 36 collision data sets complete |
| Store against job outputs | correct | sum of exclusive-class yields per sample against the expectation from the job metadata (`$A/store_check.py`): equal within 1e-4 except for the pruning of finding 7 |
| Cross sections and sources | **problem (finding 1)**; others correct where checked | McM for the Z+jets samples; J/psi and Upsilon by own generator-level count against CMS arXiv:1710.11002 (HEPData): simulation / measurement 1.31 (J/psi, 20–21 GeV) and 2.13 (Upsilon(1S)), as the guide says (1.4, 2.1); without the branching fraction 22 and 86. Top, Higgs, diboson values: read, sources named, not re-derived |
| Branching fractions J/psi, Upsilon -> mumu | correct | PDG live (2026 edition): 5.961%, 2.48%, 1.93%, 2.18%, the values in `scripts/make_xsec.py` |
| `forced()` in `mis/overlap.py` | correct | read; `tests/test_forced.py` rerun (PASS; its count is independent of the function); own count: 0.8% of events have two J/psi |
| Joining of Z+jets samples | **problem (finding 1)** | see above; five samples above 50 GeV and the parton-binned ones agree with the inclusive sample within 0–3% |
| Photon overlap rules | as the guide states (20–30% difference between two descriptions) | stored comparison (`tests/test_overlap.py --table`); not rerun |
| Luminosity | correct | 59.7/fb in the configuration with source; brilcalc answer stored in `.cache/bril` sums to 59.56/fb (0.2% lower, uncertainty 2.5%) |
| Triggers | correct | all 22 paths unprescaled in the 16 runs stored in `.cache/bril/prescales.json`; code read |
| Objects, overlap removal, corrections, systematic variations | no problem seen | read only (`mis/objects.py`, `weights.py`, `theory.py`, `processor.py`) |
| Bitmask and combination lists | correct | independent brute force on 660 count vectors (418 above the maximum counts): 341,762 combinations and 238,000 containment tests, no mismatch; `tests/test_bitmask.py` rerun on four samples: 388,375 combinations, no mismatch (see finding 8 for the test itself) |
| Compound labels, one class per event | correct | independent re-implementation on 6,300 synthetic events: member types, charges, masses (to 1e-13), best grouping against exhaustive search in 4,328 events, no object used twice, exactly one exclusive class per event and layer; class yields equal the kept events in six simulated data sets |
| Truth matching | **problem (finding 4)** in one counter; others correct | independent truth matching on 9,000 real simulated events: all other counters identical; `tests_truth.json` reproduced exactly by adding the 305 job outputs again |
| QCD factors from data | **problem (finding 2)**; fit itself correct | committed file reproduced exactly from the stored control-region inputs; sign logic of one and two failing objects read |
| Where the prediction is applied: `Store.covered`, `Store.in_model` | correct | read; `tests/test_model_data.py` rerun (62,804 classes, 0 differences from its slow version); own recount below |
| `scripts/strict_cover.py` (2,752 and 3,915 classes) | correct | own simpler rule (whole range of a histogram must pass; `$A/cover_check.py`): 2,740 and 3,898 of the same 25,335 and 49,064 classes; the guide's rule allows any region, so it must be slightly higher |
| Blinding of collision data | correct | all 87.8 million rows of the 72 data outputs carry the prediction bit, truth arrays empty; in the store the prediction has only such rows and no simulated QCD, photon+jets or diphoton sample has any |
| Finder 1, local p-value | correct | own numerical integral: agreement within 0.0002 sigma up to 40 expected events; above, the closed form differs by at most 0.12 sigma, only at 100% uncertainty near 1 sigma (`$A/pvalue_check.py`) |
| Finder 1, scan and global p-value | correct | brute force written here (every region, own p-value, own pseudo-experiments; `$A/scan_brute.py 30`): same region in 30 of 30 toy histograms, ln p within 0.09, global p-value code minus brute force −0.0002 on average, pulls with rms 0.81 (largest 2.1). Unit tests rerun (`test_scan_region`, `test_scan_floor`, `test_scan_shape`, `test_search_p`): pass. The variant with the zero-event floor (`scan_samples`) was read and its unit test rerun, not brute-forced |
| Finder 2 (peaks): fit, local significance, global p-value | correct | independent review: own scipy fit agrees within 2e-4 sigma incl. empty bins; 500,000 null pseudo-experiments with fixed order: tail probabilities 1.01 x nominal (with the order choice 1.45–1.62 x at 3 sigma, the stated 0.3 sigma); injected peak recovered at 4.450 ± 0.03 against 4.449 expected; global p-value on four kinds of null spectra: 1.5–2.75% below 0.05 (safe side); all guide numbers of finder 2 recounted from the stored files; unit tests rerun, identical |
| Finder 2: search-wide p-value | **problem (finding 3)** | see above |
| Null tests | numbers correct | recounted from `.cache/results_p8/tests_scan_null*.json`: 20–24% below 0.05 with the old method, 0–0.3% of 495–601 histograms with the strict scan, as in the guide. The guide says itself that the strict scan is far on the safe side |
| Closure tests | numbers follow from the stored files (tables regenerate identically); will move with finding 1 | not rerun |
| H->4l | arithmetic correct; value moves with finding 1 | own calculation: 87.6 and 46.8 events give 4.6 and 3.2 sigma |
| Tables of the guide | reproduce | `scripts/guide_tables.py` rerun: `docs/tab` identical to the commit; logic errors in findings 5 and 6 |
| Test results in `.cache/results_p8` | reproduce | 55 of 56 files byte-identical to the current `.cache/tests_*`; the last has the same content in another order |
| Merging (`mis/merge.py`) | correct | by its result (store against job outputs); pruning see finding 7 |
| Condor scripts | not read line by line | the outputs are complete and each file is counted once, which is what they have to deliver |
| Calibration scripts (`calibrate.py`, `min_score.py`, `tt_chance.py`, `tt_cond.py`), plots | not checked | time; they do not enter the normalisation |
| MET filter list | not checked | needs a CMS login |

## 5. Independent reviews of two areas

Two areas were reviewed by separate agents that did not know my results, with the same rules as this audit (show it or do not report it). I checked what they reported before
it went into Section 2: the lines in `mis/truth.py` and `mis/core.py`, the small demonstration of finding 4, the W counters in the job outputs, the stored tau counts, the coverage
table against the code, and the empty bitmask result files. Their scripts are in `$A/agent_class` and `$A/agent_peak`.

**Classification (grouping, bitmask, truth).** Verdict: the classification code is correct. Findings 4 and 8 come from this review. Suspected, not shown: in `mis/grouping.py:150`
the number of chance combinations for H->WW also counts pairs with taus, which lowers that score by up to about ln 2 when tau candidates are present (effect not measured); four
leptons of one flavour give two H(ZZ) candidates from the same objects, so best and runner-up can be the same label. Not checked there: truth matching of Higgs decays, Z->qq/bb,
psi(2S) and Upsilon on real events (read only).

**Finder 2 (peaks).** Verdict: the fit, the local significance and the global p-value from pseudo-experiments are correct. Finding 3 and two points of finding 8 come from this review. A wording point, not a finding: the "22 false narrow peaks above 5 sigma" are those with a global p-value of at most 0.006 (`scripts/guide_tables.py:89`); 14 of them are at the limit of the pseudo-experiments, and 47 narrow peaks away from known masses have a global p-value below 0.05 in 26,360 spectra, which is below chance. Suspected, not shown: "5,313 of the 77,729 triggered ungrouped classes" (`docs/null_closure.tex:38`) is not in the stored `tests_finder_plan.json`, which has 79,057 classes; the p-value of a companion peak may be too small when it is anchored on a chance fluctuation (needs several thousand two-peak null spectra). Not checked there: the peak scans on the store were not rerun; the comparison with pyBumpHunter was read, not rerun (the package imports).

## 6. One thing I did by mistake

While repeating the factor fit I set the output path outside the container, where `./env.sh` does not pass it on, and the script wrote `config/fakes_2018.json`. I restored the
committed file at once (`git checkout -- config/fakes_2018.json`); `git status` was clean afterwards and the later reproduction is identical to it. A copy of what was written is in
`$A/out/fakes_written_by_mistake.json`.

## 7. Corrections since this report (2027-01-01, by Claude Opus 5.6, at the owner's request)

Sections 1 to 6 describe commit db34c1b and were not changed.

| Finding | Correction | Check |
|---|---|---|
| 1 | cross section of the 0-50 GeV sample 1,496.98 pb, from the generator weights of all files (`scripts/dy_cells.py`, `config/dy_cells_2018.json`); its range starts just above pT(Z) = 0; luminosity 34.2/fb | new `tests/test_stitch.py`: 29 failures with the old configuration; now every cell below 50 GeV agrees within 1%. Two cells above 250 GeV still fail, see below. Job `test15` against its old twin: same events, weights changed by exactly the expected factors |
| 2 | joining weight removed in `mis/control.py`, guards added, job `ctl5`, new `config/fakes_2018.json` | old inputs reproduce the old file; new factors agree with the estimate in Section 2 within 0.7%. Job `test16` against its old twin: entries without factors identical, all others scale by ratios of the factors. Job `test17` (data): only the prediction is written |
| 3 | `mis/scan_peak.py: tail`: the tail of the pseudo-experiments is fitted instead of a fixed number of masses | new `tests/test_search_peak.py`, two spectra not used for the choice: 1.2-2.2 times the counted value down to 1e-4 (old formula 0.04-0.7); searches without signal below 0.05: 2.0% and 3.2% (old 5.2% and 10.5%). The effect was larger than finding 3 says |
| 4 | `mis/truth.py: match` looks at all decay products | new `tests/test_acceptance.py` (old code: 3,843 wrong flags in 40,000); no difference from the independent matching of Section 5 on 9,000 events |
| 5 | `scripts/guide_tables.py` counts samples, not outputs | all 24 rows agree with the values of this audit |
| 6 | `scripts/guide_tables.py` counts events that are read in two passes once | 4.08 billion; the two passes of each of the ten samples have the same number of events |
| 7 | sentence in Section 2.4 of the guide | numbers of the new store: 496,984 of 771,264 ungrouped classes dropped, 1,364 events (grouped 1,306,119 of 2,038,901, 6,991 events) |
| 8 | sentences of the guide; `tests/test_coverage.py` lists GenJet, GenJetAK8, LHE and PV as used (28 of 71 collections) | bitmask test rerun on the final code: 388,375 combinations, no mismatch. That it is not part of `scripts/run_tests.sh` and passes without input is unchanged. Upsilon(2S): see below |
| 9 | "billion" in `docs/closing.tex` | |

Everything that carries the factors was made again: batches `dyj2` (196 jobs), `full4` (633) and `side2` (180); 61 lines that failed or hung were repeated (`test18`, `dyj2r`, `full4r`, `side2r`, `side2s`).
Store `.cache/merge/p9`, test results `.cache/results_p9`. All 198 data sets have the same number of events and files as before; only the weights of the five Z+jets samples below 50 GeV and the sideband weights changed.

| | before (`results_p8`) | now (`results_p9`) |
|---|---|---|
| Z->ee, mumu without jets / with jets, yield | 1 | 1.07-1.11 / 0.78-0.79 |
| QCD prediction from data, all classes together | 1 | 0.84 |
| strict scan, null test: histograms scanned, flagged (p < 0.00135) | 495 + 601, 0 | 485 + 507, 0 |
| strict scan: classes it can look at | 2,752 + 3,915 | 2,736 + 3,861 |
| strict closure, flagged / due: top pairs, Z->tautau, single top, WW | 525/525, 7/6, 0, 0 | 536/536, 3/3, 0, 0 |
| H->4l: Z+jets in the window, significance | 51 +- 8, 3.2 sigma | 42 +- 7, 3.5 sigma |
| false narrow peaks above 5 sigma | 22 in 26,360 | 13 in 26,430 (another random draw) |
| truth: Z->ee, Z->mumu, Z->tautau, t->bqq per decay in acceptance | 0.46, 0.62, 0.12, 0.14 | 0.51, 0.66, 0.16, 0.20 |

**New: the peak finder does not reliably tell close peaks apart.** In the new random draw it found one Upsilon peak at 9.55 GeV instead of three. 40 draws of the same spectrum (1 mu- + 1 mu+, about 20,000 events): all three states
reported as narrow peaks in 19, an excess above 23 sigma in the region in all 40. In most of the others one state is called "edge" or "broad", because its neighbour makes the excess one-sided, and is then not counted as a peak; in 2 of 40
no state is called narrow. The statement of version 5 (all three found) was one draw. The finder was not changed.

**Settled: "Uncertainty of single factors is not used by the scan" (Section 3).** It matters in classes with one muon and jets at S_T of 150-400 GeV, where about a third of the prediction comes from the factor for central muons above 50 GeV
(uncertainty 440%); the flat 50% is too small there. Numbers: `docs/control_regions.md`, last entry, and Section 2.7 of the guide. Not corrected: the scan needs the uncertainty of each factor per entry of the prediction (new jobs).

**New, found with the full statistics of `tests/test_stitch.py`:** above pT(Z) = 250 GeV the samples binned in pT(Z) are 5% (250-400 GeV), 8% (400-650 GeV) and 8 +- 4% (above 650 GeV) below the inclusive
sample; the uncertainty of the process is 4.2%. This is 0.07% of the Z cross section. The cross sections of these samples come from GenXSecAnalyzer and their logs show nothing wrong; the cause is not known. (Corrected later, Section 8.)

## 8. The three points left open in Section 7 (2027-01-01/02, by Claude Opus 5.6, at the owner's request)

**Uncertainty of every factor F in the region scan.** The jobs write a table KF/VF next to the prediction: shift of the predicted yield per exclusive class, 10% bin and factor if the factor is one standard deviation larger
(`mis/core.py: loop` mode 3, `mis/processor.py: fill_prediction`; 72 factors, bins that were measured together count as one). Batches `side3` (179 jobs) + `test19` (1): all 36 data sets; the prediction is identical to
`side2` in all of them (keys equal, values to 2e-16). `fac1` (10 of 12 jobs; two went over the memory limit) + `fac2` (2): a few files of 10 simulated samples; Z+jets above 50 GeV was run here (1 M events). `mis/fakeunc.py` builds `fakeunc.npy` of a store:
shift = shift of the data + full-size subtraction x share of each factor, the share from the partial samples (93% of the subtraction), from the data of the class (7%) or from all classes (0.05%). `mis/scan.py: fake_shifts` adds
one independent shift per factor to sigma and to the pseudo-experiments, on top of the flat 50%/100%.
Checks: `tests/test_factor_unc.py` (factors raised and lowered by 1% of their uncertainty and the events processed again: differences below 1e-13 of the largest shift; its first version used a one-sided step and failed with 3.6e-3
because of a second-order term, which halves with the step); self-check of the table in 30,872 classes with one promoted object, 1.4e-13; shares from two halves of W+2 jets agree within their statistics (median ratio 0.96, 16-84%: 0.69-1.31, 40-120 effective events).
Effect (`scripts/factor_impact.py`): background uncertainty from QCD in `1 mu+ + 1 b` at S_T 150-250 GeV 31% -> 103%; in 2,336 of 6,675 classes with at least 300 expected events the factors matter more than the flat part.

**Peak finder, close peaks.** `mis/scan_peak.py: resolve`: groups of neighbouring excesses with a strong (5 sigma) edge or broad member, or a very strong narrow one (10 sigma), are fitted together, once with the shapes found so far and once with narrow
peaks only; the second replaces the first if it is better by 2 dlnL >= 25 per excess that it renames. All three Upsilon states: 39 of the 40 draws of Section 7 (before 19), 40 of 40 new draws (before 23). Other spectra: no change, except e+e-, where the false narrow
peaks next to the Z go from 97 to 100 in 40 draws. **`tests/test_resolve.py` FAILS** against limits fixed before the first run: faint triplets (upper states below about 5 sigma) 6 and 11 of 40; a 50% step leaves a false narrow peak of about 5 sigma in 18 and 21 of 40, an edge 8 resolutions from a peak in 7 and 7, a hump
next to a peak in 4 and 4. The older code gives the same numbers in all of these except the triplets (5 and 10). Not solved.

**Z+jets samples binned in pT(Z).** Fine bins of pT(Z), all files: the one-parton part agrees with the inclusive sample within 1%, the two-parton part is low by one constant factor per sample (0.980 +- 0.001, 0.957 +- 0.002, 0.936 +- 0.006, 0.904 +- 0.015 for 50-100, 100-250,
250-400, 400-650 GeV). Run card, parameters and process in the gridpacks are the same except for the cut on the pair pT. So it is a normalisation error of the two-parton part of each sample, made somewhere in the generation; where is not known, and it is not proven that the inclusive sample is
the right one. `scripts/make_xsec.py` now gives every joined sample the inclusive cross section x the inclusive sample's fraction in its range. No job had to be run again. `tests/test_stitch.py` passes; the totals per range agree by construction now.

**Found on the way.** `mis/scan.py: thinned` chose the size of the pseudo-data of the peak test from the largest variance/yield of any bin. Where positive and negative weights of Z+jets cancel, that ratio has no meaning (one bin with a net yield of 0.0003 made the dimuon
pseudo-data four times smaller). Bins with less than half an effective event are now ignored: a fifth of the spectra get more pseudo-data.

`tests/test_companion.py` counted only peaks that one particular step of the finder had made; it now counts by mass. Same seeds, old / new finder: middle peak of 300 events 58 / 70 of 120, of 1000 events 109 / 120 of 120, false ones 1 / 0 of 480.

Store `.cache/merge/p10`, test results `.cache/results_p10`. Simulated events per class are the same as in `p9` in all classes; yields change by 2.7% at most.

| | `results_p9` | `results_p10` |
|---|---|---|
| strict scan, null test: histograms scanned, flagged (p < 0.00135) | 485 + 507, 0 | 479 + 616, 0 (the test takes every eighth class; the numbering moved, so it is another eighth) |
| strict scan: classes it can look at | 2,736 + 3,861 | 2,738 + 3,861 |
| strict closure, flagged / due: top pairs, Z->tautau, single top, WW | 536/536, 3/3, 0, 0 | 488/488, 2/2, 0, 0 |
| H->4l | 3.5 sigma | 3.5 sigma |
| spectra of the peak test with enough pseudo-data, global p < 0.05 | 7,252, 1.6% | 8,784, 1.7% |
| false narrow peaks above 5 sigma | 13 in 26,430 | 28 in 28,107 |

**The false narrow peaks went up.** Old and new finder on the same pseudo-data (883 spectra: all with a false peak, all with a resolution of 3% or better, and a random sample) report the same excesses in 881. The two others are the dimuon spectrum (now all three Upsilon states at the right mass)
and e+e-, where the new finder adds a false peak at 109.5 GeV next to the Z. So 27 of the 28 come from the new random draw and the larger pseudo-data, one from the new finder (the old finder gives these 27 the same global p-values, `.cache/tmp/fac/pglob.py`).
Counted are peaks with a global p-value at the limit of the pseudo-experiments (<= 0.006). Narrow, above 5 sigma locally and not at a known mass are 108 in 28,107 spectra (version 6: 87 in 26,430).

**Found at the end, repaired the same day (below):** in the e+e- spectrum of the peak test (5.6 million events) the smooth curve has a kink beside the removed Z peak; pseudo-experiments drawn from it show 27-29 sigma near 76 GeV. Every weaker excess that the joint fit does not handle gets global p = 1:
14.8 sigma at 51.9 GeV, but also the real Upsilon (6.8 sigma) and J/psi (4.0 sigma). The finder was nearly blind there.

**Repair.** Cause: the curve follows the tails of the Z up to the mask and runs straight under it; its slope jumps from +8.7 to -1.8 at 76.5 GeV and from -1.8 to -9.6 at 107 GeV. `mis/scan_peak.py: scan` now leaves the regions under the (widened) masks out of the pseudo-experiments and replaces p by
1 - (1 - p)^share, share = masses tested in the data / masses tested in the pseudo-experiments, with up to 5 times as many pseudo-experiments. Test `tests/test_strong_peak.py`, limits fixed before the first run: largest Z of the pseudo-experiments beside a strong peak 18.3 -> 2.85 (2.77 without the peak);
background alone p < 0.05 in 2.3%; **one condition FAILS**: second peak of nominally 6 sigma reported in 34 of 40 draws (limit 36; before 1; without the strong peak 39). Reasons in its docstring.

Peak and grouping tests repeated on the same pseudo-data (`.cache/results_p10b`): 154 of 28,107 spectra changed, none with a resolution above 3%. Upsilon -> ee global p 1 -> 0.0005, psi(2S) -> mumu 0.19 -> 0.0005, J/psi -> ee 1 -> 0.26. False narrow peaks 28 -> 31: 51.9 GeV in e+e-, 10.6 and 10.7 GeV in
an electron + soft electron (limit of the selection at 12 GeV); all three were above 5 sigma before, with a global p that was too large. Global p < 0.05: 1.71% (before 1.66%) of the spectra of all processes. `test_companion`, `test_search_p`, `test_search_peak`, `test_peak_fit`, `test_injection peak` as before;
`test_resolve` fails as before, with 22 and 23 instead of 18 and 21 false peaks at a 50% step, because their global p-values are smaller now.

**Open, found with it:** the e+e- spectrum jumps by about 30% between 49.7 and 50.7 GeV, where DYJetsToLL_M-10to50 ends and M-50 begins (`.cache/tmp/fac/m52.py`). Not studied: cross section, generator order or the M-4to50 HT samples. It makes the false peak at 51.9 GeV.
