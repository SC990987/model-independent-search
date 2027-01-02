# QCD control regions in collision data

Written on 2026-12-31, **before any collision event was opened**. The owner allowed collision data for one purpose: "measure QCD in data control regions".
The search classes stay closed. Later changes to this file are listed at the end with the reason.

## What is measured

Simulated QCD cannot predict how often a jet is misidentified as an isolated electron, muon or hadronic tau: one simulated event stands for up to several
hundred thousand real ones. Collision data can. For each kind of object:

    F = (number that pass the selection) / (number that just fail it),   as a function of transverse momentum and |pseudorapidity|

| Object | Passes | Just fails |
|---|---|---|
| muon | isolated muon of the search (medium ID, relative isolation < 0.15) | same muon, relative isolation between 0.15 and 0.4 |
| electron | isolated electron of the search (90% working point with isolation) | fails that; vertex cuts, conversion veto, relative isolation below 0.4 and the shower-shape cuts of the control triggers; above 10 GeV also the loose working point without isolation |
| tau | tau of the search (Medium against jets) | fails Medium, passes VVVLoose against jets; same cuts against electrons and muons |

## Regions that are opened

| Region | Data set | Triggers | Selection |
|---|---|---|---|
| A. muon | DoubleMuon | `Mu8` (10-20 GeV), `Mu17` (above 20 GeV), both prescaled | exactly one electron or muon that passes or just fails; a jet above 30 GeV at a distance > 1 from it; MET < 20 GeV, transverse mass < 20 GeV |
| B. electron | EGamma | `Ele8/Ele17/Ele23_CaloIdM_TrackIdM_PFJet30` (10-20, 20-25, above 25 GeV), all prescaled | same as A |
| C. muon that fired the trigger itself | DoubleMuon, SingleMuon | `Mu8_TrkIsoVVL` (10-20), `Mu17_TrkIsoVVL` (20-26), `IsoMu24` (above 26 GeV) | same as A |
| D. electron that fired the trigger itself | EGamma | `Ele12/Ele23_CaloIdL_TrackIdL_IsoVL_PFJet30` (15-25, 25-43), `Ele32_WPTight_Gsf` (above 43 GeV) | same as A |
| E. tau | JetHT | `PFJet80` to `PFJet500`, the leading jet above 1.2 times the threshold | no electron or muon; MET < 60 GeV; the tau candidate at a distance > 1 from the leading jet |
| G. lepton in jet events (added later, see below) | JetHT | as E | exactly one electron or muon that passes or just fails, at a distance > 1 from the leading jet; MET < 60 GeV, transverse mass < 20 GeV |
| F. tau that fired the trigger itself | Tau | `DoubleMediumChargedIsoPFTauHPS35_Trk1_eta2p1_Reg` | two tau candidates above 50 GeV; **the second one fails**; the first passes or fails |
| N. normalisation of W and Z | as A-D, prescaled triggers | as A-D | one passing lepton, transverse mass 70-120 GeV, MET > 30 GeV, a jet above 30 GeV |

Regions A to F are filled by QCD: a W boson gives a neutrino (large MET and transverse mass), a Z boson a second lepton, and both are vetoed. What is left of
them is subtracted with simulation. For prescaled triggers the normalisation of that simulation is taken from region N; for unprescaled ones from the luminosity.

A new particle with couplings large enough to change these regions would first have to exceed the QCD rate there, which is 10^4 to 10^6 times larger than any
search signal, so measuring F cannot hide a signal.

## What is written out

Only the control-region candidates listed above. Nothing else of an event is stored, printed or plotted. When F is applied (`mis/fakes.py`), collision events that
contain just-failing objects are used to predict other classes; the class such an event really belongs to is never written out.

## Tests decided in advance

1. **Closure in simulation, before data.** F measured in regions A, B and E of simulated QCD must predict, within the assigned uncertainty, the number of
   misidentified objects in other simulated samples (W+jets, top pairs).
2. **Dependence on the away jet.** F is measured with the away jet above 30, 45 and 60 GeV. The largest difference from 30 GeV is a systematic uncertainty.
3. **W and Z subtraction.** Changed by 30% up and down; the change of F is a systematic uncertainty.
4. **Bins without a measurement** (muons 3-10 GeV, electrons 5-10 GeV) take the value of the first measured bin and get 100% uncertainty.

## Not covered

Photons (no clean method with the triggers in use), boosted taus, leptons in low-mass pairs, and classes without an isolated lepton or tau. For pure-jet classes
only the peak finder is used, which needs no simulated background.

## Changes after the first version

- 2026-12-31, before any collision event was opened: the 20 GeV variation of the away jet was removed. Jets in this analysis start at 30 GeV, so it was identical to the nominal selection.
- 2026-12-31, before any collision event was opened: **test 1 failed for W+jets.** F from simulated QCD predicts the misidentified objects of simulated W+jets wrongly:
  observed / predicted = 0.35 ± 0.08 (electrons), 1.85 ± 0.17 (taus), 1.6 ± 0.7 (muons). The jets differ: quark or gluon, heavy or light. The method was changed: only
  events without any real lepton (QCD, photon+jets) are predicted from data. Misidentified leptons in W, Z and top events stay simulated and are subtracted from the
  sideband. Test 1 is now: F must describe simulated QCD itself at other jet multiplicities and missing energies.
- 2026-12-31, before any collision event was opened: **test 1 in QCD itself.** Muons: observed / predicted 1.1 up to two jets, 0.7 with four or more. Taus: 1.2 to 1.6. Electrons
  failed: 1.5 without jets, 0.3 with four or more. Two changes (analysis choices, no published values cited): a failing electron must have a relative isolation below 0.4, like the muon; and F depends
  on pT x (1 + max(0, relative isolation - I0)), I0 = 0.15 for muons and 0.1 for electrons, instead of pT. This is close to the momentum of the jet the lepton came from.
- Prescaled triggers are now weighted with their exact luminosity (brilcalc, `--hltpath`), because leptons from two triggers meet in the same bin. Region N becomes a check.
- 2026-12-31, before any collision event was opened: the electron factor was still too large by 1.5 everywhere. Reason, tested in simulation: the control triggers cut on the shape of
  the shower, which removes failing electrons in the control region but not elsewhere (measured without the trigger, observed / predicted is 1.05, 1.04, 0.89, 0.85, 0.62 for
  0, 1, 2, 3, 4+ jets). A failing electron must now pass the same cuts; their values are measured in simulation (`scripts/electron_trigger_id.py`), because no published ones were found.
- 2026-12-31: with these cuts test 1 passes for electrons: observed / predicted 1.00, 1.08, 0.93, 1.04, 0.56 ± 0.19 for 0, 1, 2, 3, 4+ jets.
- 2026-12-31, after one test file of DoubleMuon was run (only the number of candidates was looked at, 1,878 in 2.0 million events) and before any other data set was opened: **region G
  added.** The lepton triggers start at 10 GeV, the search at 3 GeV (muons) and 5 GeV (electrons), and most misidentified leptons of the search are in events triggered by jets.
  Region G has no lepton trigger and measures F for them directly, so test 4 is no longer needed. Its leading-jet threshold is varied (144, 192 GeV) in place of the away jet.
  F for leptons that did not fire the trigger now comes from G; regions A and B are the cross-check above 15 GeV.
- 2026-12-31, before JetHT was opened: test 1 for region G: muons 1.07, 1.03, 0.93, 0.95, 0.86 (0, 1, 2, 3, 4+ jets), electrons 1.2 ± 0.4, 1.3 ± 0.3, 0.9 ± 0.4, 1.6 ± 0.3, 0.9 ± 0.3, taus
  (region E) 0.9 ± 0.1 to 1.1 ± 0.1 from one jet on; no trend with missing energy. The two lowest electron bins (5-7, 7-10 GeV) were merged: too few failing electrons.
- 2026-12-31, only the candidate counts of finished data jobs seen: an end-to-end test (`tests/test_sideband.py`: simulated QCD goes through the full prediction code) gave muons
  0.97 ± 0.02, but unstable electrons and too few taus. Causes and changes, all found in simulation: (1) binning F in pT plus isolation energy empties the lowest bins and gains
  nothing (muons with plain pT: 1.03, 1.01, 0.98, 0.99, 0.86), so F is binned in plain pT. (2) Below 10 GeV in the endcap no electron just fails, because the loose multivariate working
  point is there as tight as the selection; the failing electron no longer needs it. (3) The factor for taus must be measured in all QCD samples together, because jets with real
  electrons and muons are kept in separate samples; in data this is automatic.
- 2026-12-31, before any JetHT file was opened: **final definitions.** (a) The loose working point is required for failing electrons above 10 GeV only; without it the prediction depends on the
  number of jets (3.4 without jets, 0.8 with four). (b) F depends on how hard the event is. It is used mostly in events that a jet trigger selected (leading jet above 580 GeV), so for
  regions E and G it is measured with a leading jet of 200-580 GeV (variations: 300-580, 96-200 GeV). Below 580 GeV the region is also separate from the search classes triggered by a jet.
  Observed / predicted in simulated QCD with a leading jet above 200 GeV: muons 1.1, 1.1, 1.3 (up to 2, 3, 4+ jets), taus 1.2, 0.7, 1.1, electrons 0.7, 0.4, 1.1, errors 0.15 to 0.4; above
  400 GeV muons 1.5 to 2.0 with errors of 0.4 to 0.65. (c) **An uncertainty of 50% is assigned to the whole prediction**, from these numbers.
  The first control batch (`ctl1`) stays valid (its electrons are above 10 GeV); the second one was stopped before any of its outputs was read and submitted again.
- 2026-12-31, before any JetHT result was looked at: **uncertainty set per kind of object, from the end-to-end test in triggered events.** `ctl3` gives many more simulated candidates than
  before. In all events, with or without a trigger, the prediction is right for muons (observed / predicted 0.9 to 1.0) and 10-30% too high for electrons, but **too low for taus by a factor
  1.3 to 2.4**, most in soft events. The factors are used only in triggered events. There (`tests/test_sideband.py run ... trig`, 19 QCD samples): muons 1.20 +- 0.27, taus 1.22 +- 0.16 (1.35 +- 0.18,
  1.30 +- 0.14, 1.27 +- 0.10 with 2, 3, 4+ jets), electrons 2.42 +- 0.50 (3.8, 3.5, 0.6, 0.3 with 1, 2, 3, 4+ jets). The error of the electron number leaves out the error of the
  simulated factor above 43 GeV (46% barrel, 63% endcap); with it the result agrees with 1, but it does not prove 50%. **Uncertainty: 50% for muons and taus, 100% for every combination that
  has or may have an electron.** With one jet the taus are at 2.9 +- 1.1: classes with one tau and at most one jet are the least well described.
- 2026-12-31, **after a first look at the data** (82 of 117 lepton jobs, 18 of 24 JetHT jobs; W+1 jet, W+2 jets and top simulation still missing, so real leptons were not yet fully subtracted).
  Factors measured in data agree with simulated QCD where both are precise: taus 0.04-0.06 (simulation 0.04-0.05), muons in region A 0.52 and 0.69 at 10-15 GeV (simulation 0.54 and 0.74). Two
  changes because of the statistics of region G, none because of a value of F: (1) neighbouring pT bins are merged, from the highest down, until the statistical error of F is below 30%;
  (2) all of JetHT is read instead of a quarter, because the merged endcap-electron bin 10-25 GeV hides a steep fall that region B shows (5.6 to 0.75).
- Seventeen jobs of the first batch failed because every file copy hung on one worker (`cmswn2165`). They and seven more on that machine were submitted again in 2-file jobs that avoid it (`ctl1c`; one earlier retry `ctl1b`).
- 2026-12-31: **final measurement** (`config/fakes_2018.json`). Read: all of JetHT, DoubleMuon and Tau, 50% of EGamma, 12% of SingleMuon; no file missing or counted twice; W, Z and top simulation complete.
  No definition, range or uncertainty was changed after the preliminary look. Pass / just-fail, central / forward:

  | | data | simulated QCD |
  |---|---|---|
  | muon 3-5 GeV (region G) | 1.15 / 1.32 | 1.05 / 1.19 |
  | muon 10-15 GeV (region A) | 0.52 / 0.69 | 0.54 / 0.74 |
  | muon that fired the trigger, 26-35 GeV | 1.17 / 1.90 | 1.24 / 1.75 |
  | electron 5-7 GeV (region G) | 0.79 / 1.22 | 1.19 / 1.19 |
  | electron 20-25 GeV (region B) | 0.38 / 0.71 | 0.39 / 1.94 (error 25%) |
  | electron that fired the trigger, 43-60 GeV | 0.83 / 1.10 | 0.33 / 0.49 (errors 55%, 77%) |
  | tau 30-40 GeV | 0.053 / 0.052 | 0.051 / 0.048 |
  | tau that fired the trigger, 60-75 GeV | 0.19 / 0.17 | 0.08 / 0.12 (errors 60%, 80%) |

  Region N (W events), data / simulation: 0.84-0.85 (`Mu17`), 0.78-0.89 (electrons); 0.56-0.57 for `Mu8`, where most of the simulated events are QCD. The steep rise of the trigger-lepton factors
  seen in the preliminary fit is gone: it was real leptons from W and top not yet subtracted. Weakest points: endcap electrons at 10-15 GeV (F = 16 +- 3 in G, 5.3 +- 0.2 in B) and leptons
  above 50 GeV that fired the trigger, where up to 86% of the passing ones are real leptons and a 30% error of the W and Z simulation changes F by more than its own size (uncertainty up to 180%).
- 2026-12-31: **prediction made from all of the 2018 data** (batches `side1`, `side1b`): 4,628,189,603 events in 36 data sets, each read exactly once. Only the prediction (events in which at least one lepton or
  tau fails the identification, weighted) is stored: of 205,782,163 stored rows none belongs to a search class. Next to simulated QCD in classes of triggered events (`scripts/sideband_vs_sim.py`):

  | class | prediction from data | simulated QCD | ratio | real leptons taken out / prediction |
  |---|---|---|---|---|
  | 1 mu+ | 2.9e6 ± 0.5e6 | 1.14e7 ± 0.09e7 | 0.25 | 4.8 |
  | 1 mu+ + 1 j | 5.5e6 ± 0.3e6 | 7.3e6 ± 0.5e6 | 0.76 | 0.47 |
  | 1 mu+ + 2 j | 9.9e5 ± 0.5e5 | 9.7e5 ± 1.4e5 | 1.02 | 0.23 |
  | 1 mu+ + 1 b | 1.90e6 ± 0.06e6 | 1.5e6 ± 0.2e6 | 1.23 | 0.09 |
  | 1 e+ | 1.73e6 ± 0.04e6 | 3.8e5 ± 0.5e5 | 4.5 | 0.30 |
  | 1 e+ + 1 j | 5.11e6 ± 0.02e6 | 2.4e6 ± 0.9e6 | 2.1 | 0.07 |

  (statistical errors only; on top of them 50% for muons and taus, 100% for electrons.) **Weak point:** a single muon without a jet. Most of its sideband is real W muons, and what is left after taking them out is a
  small difference of two large numbers: 10% more real muons would change the prediction by half. The prediction is 1.4% of all expected events in that class. The simulated QCD there is not a better number:
  one simulated event stands for up to 100,000 real ones, and in the W region of `Mu8`, which is mostly QCD, simulation is 1.8 times the data. For electrons simulated QCD is 2 to 5 times too low; the samples
  used contain only electrons from heavy quarks and from unfiltered QCD with few events.
- 2027-01-01: **where the prediction is used** was corrected (`mis/store.py: covered`, `docs/audit.md` Section 6): it now replaces all simulated QCD, photon+jets and diphoton events, and only in exclusive classes with an isolated lepton or tau, without soft
  leptons and without a possible pair of electrons or muons. The factors, the stored prediction and the uncertainties are unchanged; no new collision data were read.
- 2027-01-01: **correction of the Z subtraction** (`docs/audit2.md`, finding 2; batch `ctl5`, one job). The simulated Z+jets events of the control regions carried the weight that joins ten Z+jets samples,
  although only the inclusive sample is used here; the Z subtraction was three times too small. `mis/control.py` no longer applies that weight, and it and `scripts/fake_fit.py` refuse any other Z+jets
  sample. No definition, range or assigned uncertainty was changed, and no collision data were read again. The old inputs reproduce the old file exactly (kept in `.cache/fakes_2018_before_audit2.json`).
  New factors: unchanged (below 2%) under 20 GeV and for taus; electrons 20-25 GeV -2% (G) and -4% (B). Above that, central / forward:

  | | before | now |
  |---|---|---|
  | muon that fired the trigger, 26-35 GeV | 1.17 / 1.90 | 1.10 / 1.83 |
  | the same, above 50 GeV | -58% / -14% | 0.65 / 1.76 |
  | electron that fired the trigger, 43-60 GeV | 0.83 / 1.10 | 0.58 / 0.90 |
  | electron that fired the trigger, above 60 GeV | -28% / -10% | 0.74 / 0.95 |

  Region N, data / simulation: 0.82-0.83 (`Mu17`), 0.77-0.87 (electrons), 0.56-0.57 (`Mu8`).
  **Weakest point, worse than before:** for central muons above 50 GeV that fired the trigger nearly all passing ones are real, and a 30% error of the W and Z simulation changes F by several times its own
  size: uncertainty 440% in the file (180% before). The scan does not use the uncertainty per bin but the flat 50% (muons, taus) and 100% (electrons).
- 2027-01-01: **how much depends on that bin** (`.cache/results_p9/hipt`): one file each of SingleMuon 2018A-D (2.8 M events), W+0/1/2 jets, semileptonic top pairs and Z+jets, run with all factors and with this one set to 0; only prediction rows were written.
  Share of the net prediction: 1% (one muon, no jet), 7-9% (one jet or b jet), 15-24% (2-3 jets), 20-50% (classes with a W->mu nu label). In S_T: nothing below 100 GeV, about a third at 150-400 GeV. The assigned 50% is too small there:
  with F = 1.76 (the value for forward muons) the whole background of `1 mu+ + 1 b` at 150-250 GeV would rise by 39% (assigned: 31%), that of `1 W+(mu) + 1 b` at 250-400 GeV by 42% (assigned: 25%); with the full 440% by 2.6 times as much.
  No factor and no uncertainty was changed.
- 2027-01-02: **the uncertainty of every factor is now used by the region scan** (owner's decision; `docs/audit2.md`, Section 8). All collision data were read again for the prediction only (batches `side3`, `test19`); the prediction is identical to
  the earlier one, and only the shift per factor was added. No factor, region or flat uncertainty was changed. The flat 50%/100% stays in addition. Classes with one muon and jets at S_T of 150-400 GeV can now be scanned validly, but with little sensitivity.
