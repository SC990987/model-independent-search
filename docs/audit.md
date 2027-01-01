# Independent audit of the model-independent search

Auditor: Claude Fable 5.2, 30–31 December 2026. Audited: commit `7301844` (version 2, EOS folder `pass2`).
Result: version 3 of the code (working tree, **not committed**). Final outputs on EOS: `pass6` (144 jobs, all samples, up to 8 files
each) and `dyfull2` + `dyfull2b` (69 jobs, all 204 files of Drell-Yan above 50 GeV). Earlier passes of the audit, kept: `pass3cal`,
`pass3`, `pass4`, `dyfull`, `pass5cal`, `pass6cal`, `test1`–`test11`. No batch had more than 200 jobs; each followed a test job.
Simulation only. No collision data was opened. Nothing was deleted on EOS.

## Verdict: can you scale up?

**The jobs are ready, and I know of nothing in them that is still wrong. I recommend that you do not start the scale-up before taking
decision 1 of Section 5, because as things stand the scale-up would have to be run twice.**

- **What would have forced a rerun is fixed.** Twelve findings are mistakes or gaps inside the jobs (1, 3, 4, 5, 6, 10, 11, 12, 13, 18 and
  parts of 14 and 17). Each would have been baked into every job. All are fixed and tested on a complete pass (`pass6`: 144 of 144 jobs
  ended normally, 167.2 million events read, 148.9 million kept).
- **What still forces a rerun, later:** the jobs do not store what a comparison with collision data needs: efficiency corrections,
  energy-scale variations, shape variations, trigger thresholds (finding 19). Adding them changes every job. If you scale up now you get
  the simulation-only results at full size and run everything again before data are opened.
- **What the scale-up cannot cure**, although version 2 hoped it would: the region scan (finding 2: limited by the QCD simulation that
  exists) and H→4ℓ (finding 21: the Z+jets sample of this search is already read completely, and the Higgs is not found at the threshold;
  other Z+jets samples exist and are not in the lists, see the correction in finding 21).
- **What it does buy:** 92 of 132 samples at or below 1 real event per simulated one (tt̄, single top, dibosons, tt̄+X, Higgs), and
  W+jets with 1–2 jets at 6–7, Z(νν)+jets at 3–6. That is where the region scan with the floor becomes usable if you allow it an
  assumption about QCD (decision 4). W+0 jets (23), low-mass Drell-Yan (16), γ+jets at low HT (21–63) and QCD (up to 290,000) stay heavy.
- **Size:** 1,267 jobs for every event not yet run (4.5 billion events, about 150 GB), or 883 jobs for a version that drops only events
  of samples that already have ten times more simulated than real events (3.2 billion events, about 66 GB). Both need your permission
  (more than 200 jobs). The merge needs the new `sum` step to fit on disk (finding 22).
- **Before the first job, whatever you decide:** compare the list of detector-noise filters with the JetMET recommendation (finding 10;
  I wrote it from memory), and say whether you keep the new minimum-score rule and the jet labels (finding 6). Both are inside the jobs.

## How to read this document

- **Forces a rerun** means: the mistake is made inside the Condor jobs (objects, double-counting removal, labels,
  classes, weights, what is stored). It cannot be corrected afterwards and would have been baked into the scale-up.
  "No" means it is in the merging, scanning or testing code, which runs after the jobs.
- **State**: *fixed* (changed and tested), *not fixed* (known, left as is, with the reason), *cannot be fixed*
  (with this simulation or this NanoAOD content).
- Results before the audit are in `.cache/results_p2` (version 2) and `.cache/results_p1` (first pass).
  Results after it are in `.cache/results_p6` (final store `.cache/merge/p6`; with the full Drell-Yan sample: `.cache/merge/p6dy`).
- Section 1 lists the findings, most serious first; the number is only a label that the details and the guide refer to.
  Section 2 goes through the nine known failures of the audit request. Section 3 is the table of every test before and after.
  Section 4 lists what was checked and found correct. Section 5 lists what is still open and what you have to decide.
- "Weight" of a sample: how many real events at 59.7/fb one simulated event stands for.

## 1. Findings, most serious first

| # | Finding | Forces a rerun | State |
|---|---------|----------------|-------|
| 1 | Events missing from every sample, or counted twice, where two samples overlap (photons in tt̄, W, Z; γ+jets against diphoton; QCD muons and electrons) | yes | fixed |
| 2 | Region scan: false alarms come from samples that have **no** simulated event in a region; neither the scan nor the weight rule could see them | no | fixed by a new rule (the "complete floor"); with the QCD samples that exist almost nothing is then scannable: cannot be fixed |
| 21 | H→4ℓ "found" in version 2 was too optimistic: the Z+jets background it could not see is larger than the ZZ background | no | measured with the complete sample; the Higgs is not found at the threshold; the sample used is exhausted, other Z+jets samples exist and are untried (correction of 31 Dec in the details) |
| 19 | Things a search on collision data needs and the jobs do not store (scale factors, energy-scale variations, shape variations, trigger thresholds) | yes, later | not fixed: your decision |
| 3 | The two halves of the simulation (even and odd event numbers) are not equivalent | yes | fixed |
| 4 | A chunk that was read again after a network error added its events to the sum of weights twice | yes | fixed |
| 5 | Z→ττ and H→ττ score: both ingredients of the score were wrong for τ pairs | yes | fixed for two of three channels; the score stays weak |
| 6 | Minimum score of the labels: the 1% rule cuts where it buys nothing and not where it would | yes | replaced by a rule with a stated aim; jet labels kept (your decision) |
| 7 | Peak finder: polynomial order chosen wrongly next to strong peaks; peaks absorbed; false maxima; kinematic edges reported as peaks | no | fixed for narrow resonances and edges; limits remain |
| 8 | Mass spectrum of a single label is a peak by construction and was scanned for peaks | no | fixed (not scanned) |
| 10 | Detector-noise filters (MET filters) were not applied | yes | fixed; the list needs your confirmation |
| 11 | Photons radiated by muons were not added back | yes | fixed for muons; not possible for electrons |
| 12 | Boosted taus: decay modes with two charged hadrons were accepted | yes | fixed |
| 13 | tt̄γ sample: wrong sample and wrong order label; one of three replacement samples has no cross section | yes | fixed, one cross section **missing** |
| 22 | The merge and the disk cannot hold the scale-up as it stands | no | remedy built (`sum`, `--weight`), tested on one sample only |
| 9 | Region-scan variant: variance wrong for samples with negative weights; negative bins clipped | no | fixed |
| 23 | The weight rule measured the wrong quantity for samples with negative weights, and its test doubled the weights | no | fixed; one conclusion of version 2 changes |
| 14 | 10% uncertainty on generator NLO cross sections had no source | no (the sums are now stored by the jobs) | fixed (scale and PDF variations of each sample) |
| 15 | No p-value for the search as a whole | no | fixed |
| 16 | Local software cache could silently run old compiled code after an edit | no | fixed |
| 17 | Tests that can pass while the code is wrong | no | four fixed, the rest listed |
| 18 | Jobs with an unreadable input file ended as if complete; a damaged copy crashed a job; four samples exceed 6 GB | operations | fixed |
| 20 | Phase space no sample covers; samples without cross section | — | cannot be fixed here; listed |

## Details

### 1. Events missing from every sample, or counted twice (forces a rerun; fixed)

Where a process is simulated twice (for example W+jets, and W+photon as its own sample) the generator record decides
which sample keeps an event. Version 2 applied a rule to one sample of a pair that the other sample did not mirror.
I measured, at generator level, the cross section each rule removes from one sample and keeps in the other, in bins
of photon pT and of the distance to the nearest lepton ([tests/test_overlap.py](../tests/test_overlap.py), new).

| Pair | What was wrong in version 2 | Size | Now |
|------|-----------------------------|------|-----|
| tt̄ / tt̄+photon | tt̄ events with a hard photon were removed, but the photon sample used (`TTGJets`) does not contain photons radiated in the top decay chain down to 10 GeV | about 18 pb in no sample | `TTGamma_Dilept`, `_SingleLept`, `_Hadronic` (LO, photon pT > 10 GeV, \|η\| < 5, ΔR > 0.1: arXiv:2107.01508) with the same test on both sides |
| W+jets / W+photon | photon events were removed from W+jets also where the lepton is below 15 GeV, which the W+photon sample cannot produce | about 126 pb in no sample | removed only where the W+photon matrix element can produce the event (lepton pT > 15 GeV) |
| Z+jets / Z+photon | the same for the two leptons and the pair mass | 20–30 pb in no sample | the same |
| Low-mass Drell-Yan, HT-binned | a photon rule was applied although no photon sample covers that region | events lost | rule removed |
| γ+jets / diphoton | every γ+jets event with two prompt photons above 20 GeV was removed (0.89% of the sample), also below a pair mass of 40 GeV where no diphoton sample exists (19% of those); and 29–67% of the diphoton events have a second photon below 20 GeV and were counted in both | hole and double count | one symmetric test: the two leading prompt photons (pT > 20 GeV, \|η\| < 2.6) have a pair mass of at least 40 GeV → diphoton sample, otherwise γ+jets |
| QCD, muon-enriched / HT-binned | 34% of the muons in the muon-enriched samples come from pion and kaon decays, which the HT-binned samples also contain (in the detector simulation, where they cannot be removed) | double count | muon-enriched samples are used only for events with a muon of another origin |
| QCD, electron-enriched (b, c → e) / HT-binned | 23% of the events kept from the HT-binned samples by the old rule had an electron that is not from heavy flavour and were removed without a sample that has them | hole | removed from the HT-binned samples only if the electron is from heavy flavour |

Where: [mis/overlap.py](../mis/overlap.py#L23) (table of rules), [mis/overlap.py:77](../mis/overlap.py#L77) (`keep`),
[mis/overlap.py:104](../mis/overlap.py#L104) (γ+jets against diphoton), [scripts/make_samples.py](../scripts/make_samples.py).

After the fix the cross section removed from the inclusive sample and the one kept in the photon sample are, summed over all bins:
Drell-Yan 73 pb against 88 pb, W+jets 220 pb against 168 pb, tt̄ 17.2 pb against 9.3 pb plus the hadronic tt̄γ sample (no cross section,
see finding 13). They are not expected to be equal: the two samples of a pair come from different generators (for tt̄: NLO POWHEG against LO
MadGraph without K factor). What the test checks is that no bin is filled on one side and empty on the other; that now holds
(`./env.sh python tests/test_overlap.py --table`). **Uncertain:** the 20–30% difference in rate between the two descriptions of the same
events is a modelling uncertainty that is not in the scan.

Left as is: WWγ and WZγ samples start at a photon pT near 20 GeV with \|η\| up to 3.2 while the rule uses 20 GeV and 2.6. 1% of their
events fall outside. A double count of that size in two samples of 0.2–0.4 pb is negligible.

### 2. Region scan: why the null test fails, and a rule that passes (no rerun; fixed, at a price)

**The null test.** Pseudo-data are drawn from one half of the simulation, the background is the other half, nothing is removed. A correct
scan flags 5% of the histograms at a global p-value below 0.05. Version 2: 17–41%. Final store with the method of version 2: 32–43%.

**Cause.** For each of the 543 falsely flagged histograms of the final store (triggered events, ungrouped classes, with systematics) I
looked for the sample that supplies most of the difference between the pseudo-data half and the background half in the flagged region
(`.cache/audit/null_cause2.py`, output in `.cache/audit/null_cause2_p6.log`):

| The sample that makes the excess | Share of the 543 |
|---|---|
| has no simulated event in the flagged region in the background half | 95% |
| … and no event anywhere in the background histogram | 44% |
| is one in which a simulated event stands for more than 10 real ones (in a half) | 82% |
| is one with 2 to 10 | 16% |
| is one with up to 2 | 2% |

A sample with no event in a region contributes zero expected events and zero uncertainty. That is wrong: zero simulated events
only say that the sample's true yield is below about 1.15 times its weight per event (68% confidence).
The weight rule of version 2 looked at the heaviest event *present* in the histogram, so it could not see these samples; and its limit of
10 is too loose for a method that allows nothing for absent samples (see the table below and finding 23).
The same analysis on the version-2 store before any change gave the same picture (452 histograms, 90% heavy samples).

**The rule ("complete floor").** Every sample of the background model that has no simulated event in a region adds
(1.148 × its weight per event)² to the variance of the background there, and the pseudo-experiments do the same.
1.148 is the 68% upper limit for zero observed events. This is your rule ("trust the scan only where no simulated event stands for more
than about 10 real ones") applied to the *model* instead of to the events that happen to be in the histogram.
Any rule that allows less than this for an absent sample needs an assumption about that sample that the simulation does not support.
Where: [mis/scan.py:53](../mis/scan.py#L53), [mis/scan_region.py:177](../mis/scan_region.py#L177) (`regions_s`),
[mis/scan_region.py:220](../mis/scan_region.py#L220) (`toys_s`); weight per event of a sample: [mis/merge.py:42](../mis/merge.py#L42).

**Evidence** (final store `p6`, one eighth of the exclusive classes, triggered events; "world": samples heavier than the limit are removed
from pseudo-data and background alike, which shows whether the method is right when its assumption holds; weights count in the half used
as background):

| World | Method | Histograms scanned | Global p < 0.05: ungrouped stat / syst, grouped stat / syst (chance: 5%) |
|---|---|---|---|
| all samples | version 2 | 1,607 / 1,857 | 42.9 / 33.8 / 38.3 / 31.9% (fails) |
| all samples | variant of version 2 (allowance only for samples present in the histogram) | 934 / 1,151 | 19.8 / 14.1 / 19.0 / 14.2% (fails) |
| all samples | complete floor | 0 / 1 of 22,439 / 43,822 | nothing to flag; search-wide p = 1 |
| weights up to 10 (21 of 46 processes removed) | version 2 | 1,733 / 1,787 | 17.4 / 13.8 / 19.7 / 15.7% (fails) |
| weights up to 10 | complete floor | 435 / 372 | 1.6 / 1.1 / 2.4 / 1.1% (passes, on the safe side); search-wide p 0.07–1 |
| weights up to 2 | version 2 | 2,061 / 2,168 | 5.7 / 3.5 / 5.1 / 3.0% (passes) |

The last row shows that the p-value, the pseudo-experiments and the look-elsewhere correction are right: where simulation is ample the old
method passes. Only the treatment of thin simulation was wrong.
A unit test on invented samples with light, medium and very heavy events ([tests/test_scan_floor.py](../tests/test_scan_floor.py), new)
gives 1.0% with the floor, 24% with an allowance only for samples present in the histogram, and 99.8% for the method of version 2.

**The price: jet-dominated classes, and almost all others.** In the small passes the heaviest sample (QCD, HT 50–100 GeV) has 7.4 million
real events per simulated one. With the floor a region is scannable only if its expected background is far above that: 0–1 histograms.
With every file of every sample (the scale-up) the weights become (`.cache/audit/wevent_full.json`): QCD HT 50–100: 290,000;
QCD muon-enriched 15–20 GeV: 18,000; QCD HT 100–200: 17,000; nine samples above 1,000; five between 100 and 1,000; ten between 10 and 100.
A region then needs an expected background above about 1.1 million events to be scanned.
**The region scan with simulated background is therefore not usable as a general search tool with the QCD simulation that exists, before
or after the scale-up, and I found no rule that uses only what a real search knows and passes the null test in jet-dominated classes.**
This is a property of the samples, not of the code: 4 × 10¹² real QCD events at HT 50–100 GeV are described by
a few tens of millions of simulated ones. A rule that passed there would have to assume what QCD does where no simulated QCD event exists.
See Section 5 for the choice this leaves you.

### 3. The two halves of the simulation were not equivalent (forces a rerun; fixed)

The halves were "event number even" and "event number odd". In W+jets (0 jets, aMC@NLO) the event number is correlated with the physics:
in 600,000 events of the NanoAOD file, even events have 124,110 negative leptons and odd events 131,499 (5.8%, about 15 standard
deviations); τ⁺: 61,233 against 53,395. Over 132 samples the χ² per class between the halves has a median of 1.0, but 2.30 for
W+jets 0J (largest deviation 11.5σ), 1.56 for Z(νν)+1 jet pT 50–150 and 1.27 for WZ→1ℓ3ν. A null test built on these halves fails
even with a perfect scan, and it does so in the W+jets classes. The halves are now taken from a hash of event number and luminosity block
([mis/processor.py:27](../mis/processor.py#L27)); in the same file: 127,735 against 127,874.

### 4. Sum of weights counted twice after a network error (forces a rerun; fixed)

When reading a chunk failed after part of it was processed, the chunk was read again and its generator weights were added to the
sample's sum of weights a second time, while the histograms were filled once. The sample is then normalised too low by the size of
the chunk. It happens only on xrootd errors, so the small passes were barely affected, but a thousand and more jobs would have had many such errors.
A chunk now changes the sums only after it has been processed completely ([mis/processor.py:85](../mis/processor.py#L85)).

### 5. Z→ττ and H→ττ score (forces a rerun; both causes fixed, the score stays a weak one)

Known failure 6: the purity of Z→ττ fell as the score rose. The score is ln S(m) − ln B(m) − ln N, with S the mass density of real
decays and B that of unrelated objects. For τ pairs both were wrong, and I needed three complete passes to see the second cause.

**Cause 1: B.** B came from pairing objects of *different events* of a few samples and peaked near 80 GeV in all three channels.
At real rates unrelated e μ, lepton + τ and τ τ pairs are mostly low-mass QCD pairs (median mass 12, 33 and 90 GeV). Low-mass QCD pairs
therefore received high scores and real Z→ττ decays (visible mass 30–90 GeV) low ones.

**Cause 2: S.** B is a function of the mass *for the pT of these two objects*. S was one mass shape for all pT. For a narrow resonance
that is right. For a τ pair it is not: the neutrinos take part of the mass, and the visible mass follows the pT of the visible objects.
Measured with 1.05 million truth-matched pairs: the median visible mass of Z→ττ→eμ rises from 16 GeV at √(pT1·pT2) = 5–7 GeV to
57 GeV at 40–57 GeV. With an S that ignores pT, a pair with an unusual mass for its pT (rare for real decays and for chance alike) was
called "more likely real than chance".

**Three models, each run through a complete 144-job pass at real rates** (`scripts/label_roc.py`; purity = real / all labelled, QCD included):

| Model | Real Z→ττ labelled: τhτh / ℓτh / eμ | Purity above score 0 → 0.5 → 1.0, ℓτh | the same, eμ | Side effect on other labels |
|---|---|---|---|---|
| Version 2 | 82% / 54% / 29% | 0.063 → … → 0.008 (falls) | 0.003 → … → 0.000 (falls) | — |
| A. B = mass spectrum of all other processes at real rates (`pass3`, `pass4`) | 96% / 77% / 92% | 0.12 → … → 0.20 (rises) | 0.024 → … → 0.046 (rises) | **takes leptons away from Z→ℓℓ**: in the same 1.5 M ZZ→4ℓ events H→ττ labels 17,190 → 54,481, Z→ee found −8%, Z→μμ −6%; 11,042 false H→ττ labels per 100,000 tt̄→2ℓ events |
| B. B = the larger of A and the event-mixing model given pT (`pass5cal`) | 82% / 50% / 29% | 0.087 → 0.063 → 0.031 (falls) | 0.010 → 0.004 → 0.002 (falls) | none: Z→ℓℓ labels restored |
| **C. as B, and S as a function of pT1·pT2 (`pass6cal`, final)** | **90% / 82% / 84%** | **0.074 → 0.147 → 0.156 (rises)** | **0.014 → 0.018 → 0.026 (rises)** | none: Z→ee and Z→μμ found as in B; false H→ττ labels in tt̄→2ℓ 4,222 per 100,000 |

Model A looked like a fix in the τ numbers alone; the damage showed only in the Z→ℓℓ and Higgs→4ℓ numbers of the next pass. That is why
every change here was compared on all labels, not on the one it was made for.

Where: [mis/grouping.py:134](../mis/grouping.py#L134) (score of τ pairs), [scripts/tt_chance.py](../scripts/tt_chance.py) (real-rate
chance shape), [scripts/tt_cond.py](../scripts/tt_cond.py) (S given pT: 10 bins of ln √(pT1·pT2), smoothed, bins with few pairs lean on
the pT-independent shape), [mis/calib.py](../mis/calib.py).

**What remains.** (1) In the τhτh channel the purity is flat and then falls (0.161 → 0.156 → 0.036) above a score of 1, where 13% of the
real decays are and the QCD estimate rests on a few heavy events. (2) Without QCD the purity is flat or falls slightly with the score in
all channels (ℓτh: 0.51 → 0.49 → 0.33). The mass of a τ pair, given the pT, separates Z→ττ from QCD pairs but hardly from pairs in W+jets
and tt̄. The score of a τ pair is therefore weak evidence, and the minimum-score rule (finding 6) sets minima at or near 0 for it.
(3) H→ττ labels are almost never right (purity below 1%): Z→ττ is roughly 600 times more common (about 2,000 pb against 3.5 pb) and has nearly the same visible mass.
The "soft tau" part of the old question does not arise any more: τ pairs are formed only from isolated leptons and taus.

### 6. Minimum score of the labels (forces a rerun; rule replaced)

**Judgement of the 1% rule.** Version 2 required that at most 1% of the events without the particle get the label.
(a) That number says nothing about how often a label is right: a real W→qq is 10⁻³–10⁻⁴ of the multijet events, and the best mass
likelihood ratio two jets can reach is about e³ = 20, so no cut on the score can make an inclusive jet label mostly right. This cannot be
fixed with any threshold. (b) For H→bb, hadronic top and leptonic top the score barely separates real from chance, so the 1% cut removes
93–96% of the real decays and gains nothing. (c) For W→qq, Z→qq and Z→bb a cut does help and 1% is close to the best place.

**New rule, fixed before looking at any test.** Every event is also kept unlabelled in the ungrouped classes. A label therefore only has
a purpose if the labelled class is a better place to find the real particle. For a signal with the particle on a background of
coincidences the expected significance goes as efficiency/√(chance rate), so the minimum score is where efficiency²/chance rate is
largest, with two safeguards: the chance rate is an *upper* value (simulated rate plus one standard deviation, and a sample with candidates
but none above the cut counts with its zero-event limit, the same idea as in finding 2), and among cuts within 10% of the best the lowest
is taken. Without the first safeguard the rule ran to absurd cuts (for example a minimum of 3.2 with an efficiency of 0.0%) because the
chance rate looks like zero once the heavy QCD samples have no event left.
Where: [scripts/min_score.py](../scripts/min_score.py); values in `config/shapes_2018.json` (`min_score`, `min_score_report`).

| Label | 1% rule: minimum, efficiency | New rule: minimum, efficiency | efficiency²/chance: 1% rule → new |
|---|---|---|---|
| Z→qq | 1.5, 12% | 1.6, 9.5% | 3.2 → 8.2 |
| Z→bb | 1.8, 19% | 1.3, 42% | 3.6 → 5.1 |
| W→qq | 1.3, 22% | 1.4, 19% | 7.6 → 10.4 |
| t→bℓν | 2.2, 6% | 0.2, 82% | 0.05 → 1.09 |
| t→bqq | 3.6, 7% | 0, 100% | 0.41 → 0.98 |
| H→bb | 1.7, 4% | 0, 100% | 0.18 → 0.98 |
| Z→ττ lepton+tau | 1.1, 2% | 0.3, 76% | 0.00 → 1.13 |
| H→ττ lepton+tau | 1.1, 4% | 0.2, 85% | 0.01 → 1.05 |
| H→ττ e μ | 1.1, 4% | 0.1, 93% | 0.01 → 0.98 |
| all other labels with a working point | — | 0 | |

Efficiencies are relative to real decays whose best candidate has a score above 0. The values for the jet and top labels were derived on
`pass3cal` and came out identical on `pass3`, `pass4` and `pass6cal` (passes of the same events with different τ-pair
scores): the rule is stable. The τ-pair values are those of `pass6cal`.

**Are the jet labels worth keeping?** As evidence that an event contains a W, Z or Higgs: no, and no threshold changes that (point a).
As a way to sort events: they cost nothing, because the ungrouped classes keep every event. Their own mass is never scanned for peaks
(finding 8). Where QCD is absent (events with leptons) their purity is 22–66%, and hadronic top and W→qq labels are real in tt̄.
CLAUDE.md asks for them, so they stay; removing them is your decision.

### 7. Peak finder (no rerun; fixed for narrow resonances, limits remain)

The rewritten fit in [mis/scan_peak.py](../mis/scan_peak.py) agrees with an independent SciPy fit (36 spectra, largest difference in ln L
10⁻⁶, in Z 10⁻⁵). The mistakes were in what is fitted:

- **Order of the polynomial.** The order was raised one step at a time and stopped at the first step without improvement. A cubic term
  that adds nothing followed by a quartic one that adds 100 units of likelihood was missed. Each order is now compared with all higher
  ones ([mis/scan_peak.py:225](../mis/scan_peak.py#L225), `_order`).
- **Strong narrow peaks.** The order was chosen on the whole window including the peak, so the polynomial bent into the peak (J/ψ: local
  maxima at 3.00 and 3.15 GeV, none at 3.097). For spectra with a resolution of 3% or better the order is now chosen on the sidebands
  ([mis/scan_peak.py:204](../mis/scan_peak.py#L204), `_empty`), and found peaks are masked before the next one is searched.
- **Smooth curve for the pseudo-experiments** contained the peaks; it is now made from the masked spectrum
  ([mis/scan_peak.py:312](../mis/scan_peak.py#L312), `smooth`).
- **Edges.** Each excess is compared with wider Gaussians and with two step shapes and is called *narrow*, *broad* or *edge*
  ([mis/scan_peak.py:293](../mis/scan_peak.py#L293), `shapes`). Only narrow excesses with a global p-value below 0.05 are claimed as peaks.
- For spectra with a resolution worse than 8.3% (jets) the window is narrower than 6 resolutions and cannot hold sidebands; there the
  scan starts above the maximum of the spectrum.

Before (version 2, its own store) → after (final code, final store `p6`):

| | Before | After |
|---|---|---|
| Isolated μ⁺μ⁻: J/ψ | maxima at 3.00 and 3.155 GeV | 3.094 GeV, Z = 47.7 |
| Isolated μ⁺μ⁻: Υ | 9.452 GeV, false maximum at 8.99 GeV | 9.457 GeV (Z = 18.5), 10.35 GeV (Z = 8.4) |
| Isolated μ⁺μ⁻: Z | not listed | 91.03 GeV, Z = 7.3 |
| Soft μ⁺μ⁻ | — | 3.093 GeV (Z = 162), 9.454 GeV (Z = 31), 10.34 GeV (Z = 11.5) |
| All spectra: global p < 0.05 | 3.9% of 1,122 | 1.4% of 1,088 (15 spectra, 4 of them the real dimuon resonances) |
| tt̄ alone, ungrouped: global p < 0.05 | 4.4% of 4,969 | 2.2% of 4,976 |
| tt̄ alone, lepton + b jet | Z = 13.7 at 127.8 GeV, reported as a peak | Z = 6.7–8.1 at 195–215 GeV, classified broad, not claimed |
| tt̄ alone, label + other objects | 6.3% of 1,145 | 2.4% of 1,530 |
| Unit test, no signal: P(Z > 2), P(Z > 3) (expected 0.023, 0.0013) | 0.022–0.029, 0.0009–0.0017 | 0.032–0.041, 0.0029–0.0041 |
| Unit test, no signal: global p < 0.05 in 3 sets of 60 spectra | 3.9% | 5%, 5%, 1.7% |
| Unit test, injected 5σ / 8σ at 250 GeV: median found | 3.5–4.0 / 4.8–6.3 | 4.7–5.1 / 6.7–7.9 |

**Limits that remain.** (1) The local significance is too high by about 0.3σ at 3σ (the order is chosen on the sidebands); the global
p-value is not affected because the pseudo-experiments go through the same procedure. (2) Υ(2S) sits between the masks of Υ(1S) and Υ(3S)
and is not reported separately. (3) In jet spectra the W→qq and top peaks of tt̄ (84 and 173 GeV) are not found, because they sit at
the maximum of the spectrum; before they were found together with many false ones. (4) An edge is still an excess over a smooth curve:
in tt̄ alone 104 of 4,976 ungrouped spectra (2%) carry a "narrow" significant excess, which is within what chance allows (5%) but
includes edge-related ones.

### 8. A label's own mass was scanned for peaks (no rerun; fixed)

The mass spectrum of a class that consists of one label and nothing else is a peak at the label's mass by construction: the label is
given because the mass is there. Version 2 reported these as false peaks (W→qq with Z = 79, Z→ττ, Z→ee in tt̄ alone). The peak finder now
skips them ([mis/scan.py:92](../mis/scan.py#L92)); 26 spectra in the tt̄ test. A label together with other objects is scanned as before.

### 9. Region-scan variant: negative weights (no rerun; fixed)

The variant took the variance of a sample in a region as (net yield) × (effective weight). For samples with negative weights (aMC@NLO)
the net yield is much smaller than the number of events, so the variance was too small, and bins with a negative sum were set to zero
one by one, which biases the background upwards. The variance is now the real sum of squared weights and only the total is kept
non-negative ([mis/scan.py:48](../mis/scan.py#L48), [mis/scan_region.py:177](../mis/scan_region.py#L177)). Effect in the world of
samples up to 10 real events per simulated one: false alarms 8.5 / 6.2 / 7.7 / 5.2% after, somewhat higher before (version-2 store; the variant is kept only for comparison, the complete floor replaces it).

### 10. Detector-noise filters (forces a rerun; fixed, list to be confirmed)

Events were not required to pass the MET filters, which every CMS analysis with missing energy applies to data and simulation.
They are now applied ([mis/processor.py:64](../mis/processor.py#L64), list in [config/year_2018.json](../config/year_2018.json#L166)).
They remove 0.08% of tt̄ and 0.02% of Drell-Yan events. **The list of 2018 flags was written from memory of the JetMET recommendation,
not copied from a document I could open. Please compare it with the JetMET TWiki before the scale-up** (Section 5).

### 11. Photons radiated by muons (forces a rerun; fixed for muons)

A muon that radiates a photon loses that energy, and Z→μμ and H→4μ get a low-mass tail. The photon is now added back to the muon,
with the selection of the CMS H→4ℓ analysis (arXiv:1706.09936 Sec. 4: photon pT > 2 GeV, \|η\| < 2.4, relative isolation < 1.8,
ΔR/pT² < 0.012 GeV⁻², lowest ΔR/pT² per muon) and two deliberate differences: ΔR < 0.4 instead of 0.5 (the isolation cone and the
distance used for removing photons), and muons only, because NanoAODv9 stores these photons only for muons
([mis/objects.py:70](../mis/objects.py#L70), [config/year_2018.json](../config/year_2018.json#L64)).
[tests/test_fsr.py](../tests/test_fsr.py): Z→μμ pairs within 5 GeV of the Z mass 5,789 → 5,898 (+1.9%), pairs in 60–86 GeV 1,041 → 1,028.
For electrons the radiated photon is mostly inside the electron's own cluster; the rest cannot be recovered from NanoAODv9.

### 12. Boosted taus (forces a rerun; fixed)

Hadronic taus are accepted only in the decay modes the identification was trained for (the list `tau_dms` in
[config/year_2018.json](../config/year_2018.json)). For boosted taus this requirement was missing, so candidates in any decay mode,
including the two-prong modes dominated by jets, were accepted. The same list now applies to both ([mis/objects.py:49](../mis/objects.py#L49)).

### 13. tt̄ + photon sample (forces a rerun; fixed, one cross section missing)

`TTGJets` was treated as a leading-order sample (it is aMC@NLO) and does not cover photons from the top decay products (finding 1).
It is replaced by the three `TTGamma` samples. Cross sections: dilepton 1.501 pb and single lepton 5.092 pb from GenXSecAnalyzer,
leading order, 50% uncertainty. **`TTGamma_Hadronic` has no cross section: its MiniAOD parent is on tape only. Marked MISSING and left
out of the background.** The published analyses scale these samples by an NLO/LO factor whose value is not printed in the papers I could
read (arXiv:2107.01508, 2201.07301): also MISSING, none applied.

### 14. The 10% uncertainty without a source (no rerun; fixed)

For the 49 samples normalised to their own generator NLO cross section the uncertainty is now computed from the sample itself: the
largest change of the total cross section among the 7 scale combinations, and the PDF and α_s uncertainty with the formulas of the PDF4LHC
recommendation (arXiv:1510.03865 Sec. 6.2, Eqs. 20, 21, 27–30) for the PDF set each sample was made with
([mis/theory.py](../mis/theory.py), used in [mis/merge.py:39](../mis/merge.py#L39)). The jobs store the needed sums of weights
([mis/processor.py:48](../mis/processor.py#L48)). Result: 2.3% (ZZ→2ℓ2ν) to 30% (tt̄tt̄); Drell-Yan above 50 GeV 4.2%, low-mass Drell-Yan 21%,
W+jets 5–10%, ttW 12%, ttZ 11–13%. These are uncertainties of the rate only. A scale variation is a convention, not a guarantee:
for dibosons the known NNLO corrections are larger than the 3–7% found here. Leading-order samples keep 50% (MUSiC, arXiv:2010.02984).

### 15. One p-value for the whole search (no rerun; fixed)

Each histogram had a global p-value (corrected for the regions tried inside it), but nothing said how surprising the smallest of several
thousand such values is. New: [mis/scan.py:123](../mis/scan.py#L123) (`search_wide`). The search-wide p-value is the number of scanned
histograms times the smallest global p-value (Bonferroni bound: valid whatever the correlations between histograms). Below the reach of
the pseudo-experiments a histogram's global p-value is extended with its effective number of independent regions, estimated from its own
pseudo-experiments ([mis/scan_region.py:151](../mis/scan_region.py#L151)). [tests/test_search_p.py](../tests/test_search_p.py):
without signal 4.7% of 300 invented searches have a search-wide p below 0.05; the extension agrees with a direct count from 100,000
pseudo-experiments within a factor 0.7–1.1; an 8σ signal in one of 40 histograms gives a median search-wide p of 6 × 10⁻¹⁰ and the right
histogram every time. The price of looking everywhere is visible: with 3,000 histograms a search-wide 5σ needs a local excess of
roughly 7σ.

### 16. Stale compiled code (no rerun; fixed)

The event loop is compiled by numba and cached. numba notices a change in the file that defines a function, not in the files that
function calls. After I changed the τ-pair score in `mis/grouping.py`, local runs kept using the old compiled loop from `mis/core.py`
and gave results identical to the digit. Condor jobs were never affected (they compile afresh). The local cache directory now depends
on all source files ([env.sh:12](../env.sh#L12)). Any local result of version 2 obtained right after editing one of these files could
have been produced by older code; the Condor passes and everything in this document were produced with the right code.

### 17. Tests that can pass while the code is wrong (no rerun; four fixed)

| Test | Why it could pass wrongly | State |
|---|---|---|
| Region-scan unit test ([tests/test_scan_region.py](../tests/test_scan_region.py)) | only light events (weight 0.3) and the exact truth as background: the regime in which the scan never failed | new test with heavy and absent samples ([tests/test_scan_floor.py](../tests/test_scan_floor.py)) |
| Null test on the store | the two halves were biased (finding 3): it could also *fail* with correct code | fixed |
| Double-counting removal | there was no test; the summary only counted removed events | new [tests/test_overlap.py](../tests/test_overlap.py) |
| Coverage test | the list of collections "used" is typed by hand, not derived from what the code reads | not fixed; the list was checked against the code by hand |
| Truth test | uses the same generator matching as the calibration: a mistake in the matching would cancel | not fixed; the matching was read and spot-checked |
| Injection tests | peaks are injected on smooth invented spectra; real spectra have turn-ons and edges | covered by the tt̄-alone and full-store peak tests |
| pyBumpHunter comparison | compares the region scan without systematic uncertainties only | not fixed |
| Closure tests | counted a flag as "found" if the removed process is more than half of the excess, among dozens of false alarms | rerun with the complete floor (Section 3) |
| Test of the weight rule | doubled the weights; its clean result was produced by that (finding 23) | fixed |

### 18. Operations (forces a rerun only if ignored; fixed)

- A job in which some input files could not be read wrote its output as if complete. Its normalisation is still right (the sum of
  weights covers only the events read), but the loss was invisible. Such a job now ends with exit code 3 and the word INCOMPLETE
  ([mis/run.py:53](../mis/run.py#L53), [condor/job.sh:19](../condor/job.sh#L19)). One file of `WWZ_4F ext1`
  (`…/2500000/07124251-04E4-CE49-BAD8-E3525BC067FB.root`) failed in three passes and was read in the fourth: such failures come and go.
- A damaged staged copy of a file made a job crash with a deserialization error instead of being counted as an unreadable file
  (one of the 68 Drell-Yan jobs). It is now treated like any other read error ([mis/run.py:12](../mis/run.py#L12)).
- Memory grows with the number of filled histogram bins: whole files of tt̄tt̄, ttZ, ttW and ttH need more than 6 GB. New: `--max-bins`
  makes a job write several outputs (`x.npz`, `x.p1.npz`, …), each with its own sums, and `--skip-events` lets several jobs share one file.
  Test: the sum of the parts equals the single output (events and sums of weights exactly, bins to 10⁻¹¹), locally and in Condor test jobs.
- `condor/submit.py` is not executable: the command is `python3 condor/submit.py …` (CLAUDE.md corrected).

### 19. What a search on collision data needs and the jobs do not store (forces a rerun later; not fixed)

None of these affects the simulation-only tests, and none can be added after the jobs have run:

- no lepton, photon, b-tag or τ efficiency corrections (scale factors), no jet-energy-resolution smearing;
- no histograms with the jet energy scale, resolution or unclustered energy shifted up and down;
- scale and PDF variations are stored for the total rate of a sample only, not per histogram, so shape uncertainties are not available;
- no trigger thresholds on the objects (an event is flagged "triggered" if any path of the list fired), no prescale check;
- no treatment of the 2018 HEM 15/16 failure.

Each of these changes weights or fills more histograms inside the jobs. **A scale-up now would have to be repeated once these are added
for the comparison with data.** See Section 5.

### 20. Not covered, or without a cross section (cannot be fixed here)

- No sample: QCD below HT 50 GeV, γ+jets below HT 40 GeV, diphoton below 40 GeV pair mass, prompt J/ψ below pT 8 GeV, prompt ψ(2S).
- No cross section (MiniAOD on tape, nothing published): B→J/ψ, B⁺→ψ(2S)K⁺, B_s→ψ(2S)φ, `TTGamma_Hadronic`. They are read and classified
  but left out of the background.
- Available but not used: `TGJets`, `ZZGTo4L`, QCD EM-enriched.

### 21. H→4ℓ: the claim of version 2 was too optimistic; the Z+jets background is now measured (no rerun; answered)

Version 2: "110 events where 35 are expected, 52 of them Higgs", with the warning that no simulated Z+jets event had fallen in the
window while each stood for about 260 real ones. I ran **all 204 files of `DYJetsToLL_M-50` (195.5 million events, both parts; EOS
`dyfull2`, `dyfull2b`, 69 jobs)**. One simulated event then stands for 2.9 real ones. Window 118.0–127.8 GeV, triggered events
(`./env.sh python scripts/h4l.py .cache/merge/p6dy 117 128`, log `.cache/tests_h4l_p6dy.log`):

| Class | Z+jets (simulated events) | ZZ | other | Background | Higgs | Significance: background exact / as simulated / + zero-event limits of samples up to 10 |
|---|---|---|---|---|---|---|
| label H→ZZ | 55.1 ± 13.7 (16) | 36.4 | 7.8 | 99.3 ± 14.2 (sim.) ± 4.2 (syst.) | 58.0 | 5.4 / 2.8 / 2.2σ |
| 2e⁻ 2e⁺ | 38.4 ± 13.3 (8) | 10.0 | 0.6 | 49.0 | 15.1 | 2.1 / 0.9 / 0.6σ |
| e⁻e⁺μ⁻μ⁺ | 110.8 ± 20.5 (30) | 30.1 | 30 | 171.2 | 35.5 | 2.6 / 1.2 / 1.1σ |
| 2μ⁻ 2μ⁺ | 44.7 ± 18.0 (6) | 19.8 | 9.7 | 74.2 | 24.4 | 2.7 / 1.1 / 0.9σ |

- **The real background in the label is about 99 events, not 35.** More than half of it is Z+jets (a Z and two more leptons from jets).
- **Is the Higgs still found? No, not at the threshold of the search.** It would be a 5.4σ effect if the background were known exactly.
  With the 16 simulated Z+jets events that exist it is 2.8σ. With the zero-event limits of all samples (QCD) it is 0.
- Closure test on this store: the method of version 2 flags 91 of 179 four-lepton histograms, none because of the Higgs; with the floor and
  weights up to 10 (a world that now contains Z+jets) none of 169 is flagged (best: e⁻e⁺μ⁻μ⁺, mass 96–132 GeV, 753 seen, 476 ± 96
  expected, global p 0.51). Luminosity for a local 5σ in the label: 79.6/fb if the background were known exactly; 252/fb (S_T) or never
  (mass) as simulated.
- **Correction (31 December, after the first version of this report).** I wrote here that this cannot be improved with this
  simulation. That holds only for the sample used: all 204 files of `DYJetsToLL_M-50` (amcatnloFXFX) are read. Other 2018 UL NanoAODv9
  samples of the same process exist (`dasgoclient`, 31 Dec 2026) and are **not used and not tried**:
  `DYJetsToLL_LHEFilterPtZ-*` (amcatnloFXFX, six ranges of the Z pT, 430 million events together; 196 million of them at 0–50 GeV);
  `DYJetsToLL_M-50` madgraphMLM (96 + 101 million) with `DY1JetsToLL`…`DY4JetsToLL` (60, 27, 20 and 8.5 million);
  `DYJetsToLL_0J/1J/2J` amcatnloFXFX (86, 92 and 44 million).
  They describe the same events as the sample used, so they cannot simply be added: each set needs its cross sections (source to be
  given) and a rule that joins it with the inclusive sample (by the Z pT or the number of partons at generator level).
  The uncertainty of the Z+jets estimate falls as 1/√(effective events); whether these samples bring 2.8σ to the threshold is not
  known until it is run. It needs new jobs for these samples only, not a rerun of the others.
- CMS's own analysis (arXiv:2103.04956)
  does not take this background from simulation; it measures it in data.
- The label does its job: it reaches 5.4σ (exact background) where the plain four-lepton classes reach 2.1–2.7σ.

### 22. The merge cannot hold the scale-up as it stands (no rerun; remedy built, tested on one sample only)

Measured on the passes: the number of filled histogram bins grows as (events)^0.59–0.71, 20 bytes per bin in the job outputs.
For every existing event that gives about 7.7 billion bins = 153 GB of job output; the merged store would be 85–240 GB and the temporary
directory of `scripts/merge.sh` 139–323 GB. The quota of `/uscms_data` is 200 GB. The samples that fill the most bins are the ones with
far more simulated than real events and many objects per event (tt̄tt̄: 192 bins per event, 0.00004 real events per simulated one).

- New: `python -m mis.merge sum --inp DIR --out DIR2` adds all outputs of one dataset into a few files in the same format
  ([mis/merge.py:70](../mis/merge.py#L70)), so that a batch can be fetched, summed and removed locally before the next. Test on the 66
  Drell-Yan outputs: store built from the originals and from the summed files: 9,072,510 rows, no key differs, values agree to
  9 × 10⁻¹⁰, norms equal. **It has not been run at full size.**
- New: `condor/make_full.py --weight W` lists, for each sample, only as many files as bring it to W real events per simulated one.
  With W = 0.1: 883 jobs instead of 1,267 and about 66 GB instead of 153 GB. Nothing is lost that the tests can see: no sample is
  shortened unless it then still has ten times more simulated than real events.
- **Uncertain:** the size of the merged store at full scale (the pruning of combinations below 0.1 expected events may shrink it).

### 23. The weight rule measured the wrong quantity, and its test doubled the weights (no rerun; fixed)

Found at the end of the audit, in my own check of a closure result ("heaviest event 1,050" in a world that should contain no event
above 10).

- [mis/scan.py:19](../mis/scan.py#L19) (`heaviest`) took, per sample, (sum of squared weights)/(sum of weights). For samples with
  negative generator weights (aMC@NLO) that is not the weight of an event: four Drell-Yan events of weight 5.8, two of them negative, gave
  1,050. Samples whose weights summed to zero or less were skipped altogether. It is now what the rule says: what one simulated event of
  the heaviest sample present stands for.
- [tests/test_trust_rule.py](../tests/test_trust_rule.py) multiplied by two a half that `Store.hist` had already scaled by two, so its
  "light / heavy" split was at 5, not at 10. [tests/null_by_weight.py](../tests/null_by_weight.py) used the same ratio.

Reason for the change, stated before looking at the tests: the rule is defined on the weight of an event; the old number is not that.
Effect (final store, statistical uncertainties only, histograms with global p < 0.05):

| | Before | After |
|---|---|---|
| Trusted by the rule, version-2 method, ungrouped | 89 of 226 (39%) | 84 of 206 (41%) |
| Trusted by the rule, version-2 method, grouped | 88 of 303 (29%) | 90 of 320 (28%) |
| … of these, pseudo-data half light / heavy, ungrouped | 5 of 54 (9%) / 84 of 172 (49%) | 55 of 139 (40%) / 29 of 67 (43%) |
| … grouped | 4 of 68 (6%) / 84 of 235 (36%) | 47 of 216 (22%) / 43 of 104 (41%) |
| Classes finder 1 would be trusted in (ungrouped / grouped) | 3,483 / 5,268 | 3,535 / 5,352 |

The conclusion about the rule does not change: the histograms it trusts have 19–41% false alarms. One conclusion of version 2 does change:
the clean separation "false alarms sit where the pseudo-data half has a heavy event" (9% against 49%) was produced by the doubled weights.
At the limit of 10 that the rule states there is no separation (40% against 43%), because events that stand for 5–10 real ones are already
too heavy for a method without an allowance for absent samples. This agrees with the world tests of finding 2 (weights up to 10: fails;
up to 2: passes). The null, closure and peak results themselves do not use this number and are unchanged (checked: the "all scanned"
lines of the null tests are identical before and after). The saved closure logs still print the old number in their lines
"trusted by the weight rule" and "heaviest event"; no document uses those lines.

## 2. The nine known failures of the audit request

| # | Known failure | Cause | State | Finding |
|---|---|---|---|---|
| 1 | Region scan fails the null test (17–41%) | samples with no simulated event in a region counted as exactly zero | **Rule found that passes where its assumption can be tested** (complete floor, 1.1–2.4% at weights up to 10). **In jet-dominated classes, and with all samples, not possible with this simulation:** the floor of the QCD samples (weights 17,000–290,000 even after the scale-up) leaves 0–1 of 22,439–43,822 histograms scannable | 2, 23 |
| 2 | H→4ℓ found, but no simulated Z+jets event in the window | each Z+jets event stood for about 260 real ones | **Background established:** 55 ± 14 Z+jets events in the label (99 in total, not 35). **The Higgs is not found:** 2.8σ as simulated, 5.4σ if the background were known exactly | 21 |
| 3 | Peak finder absorbs strong narrow peaks | polynomial order chosen on a window that includes the peak, and raised one step at a time | fixed; the rewritten fit agrees with an independent minimiser to 10⁻⁶; an injected 5σ returns as 4.7–5.1 (before 3.5–4.0) | 7 |
| 4 | Peak finder flags kinematic edges | an edge is an excess over a smooth curve | every excess is classified narrow, broad or edge; only narrow ones are claimed. tt̄ alone: 2.2% below 0.05 (before 4.4%). Edge-related narrow excesses remain within chance | 7 |
| 5 | Grouping makes false peaks in the label's own mass | the label is given where the mass fits: a peak by construction | such spectra are no longer scanned; label + other objects: 2.4% (before 6.3%) | 8 |
| 6 | Z→ττ purity falls with the score | chance shape from the wrong mass region; signal shape ignored the pT | purity now rises for lepton + τ and eμ; for two hadronic taus it falls above a score of 1; H→ττ labels below 1% pure. The score stays weak | 5 |
| 7 | Jet-based labels mostly coincidences; minimum score removes 30–86% of real decays | a real W→qq is 10⁻³–10⁻⁴ of multijet events; mass alone separates by at most a factor of about 20 | 1% rule judged and replaced; no threshold makes the labels right; kept as a way to sort events, their own mass is never scanned. Dropping them is your decision | 6 |
| 8 | No global p-value for the whole search | — | built and tested (4.7% of 300 invented searches below 0.05) | 15 |
| 9a | 10% NLO uncertainty unsourced | — | replaced by the scale, PDF and α_s variations of each sample (2.3–30%) | 14 |
| 9b | Three samples without cross section | MiniAOD on tape only | still **missing**, plus `TTGamma_Hadronic`; left out of the background | 13, 20 |
| 9c | Trigger prescales unchecked | — | **not fixed: cannot be checked with simulation.** Needs the data-side prescale tables | 19 |
| 9d | FSR photons not added back | — | fixed for muons (+1.9% Z→μμ within 5 GeV of the Z mass); not possible for electrons in NanoAODv9 | 11 |
| 9e | JES and lepton-efficiency uncertainties missing | — | **not fixed:** inside the jobs, your decision 1 | 19 |

## 3. Every affected test, before and after

"First pass" and "version 2" are the saved results in `.cache/results_p1` and `.cache/results_p2`; "now" is the final code on the final
store. Every pass is a new run over the same files with different code, so small changes also come from the changed events (finding 1).

### Null tests and injections
Percentage of histograms with a global p-value below 0.05 (chance: 5%), number scanned in brackets; one eighth of the exclusive
classes, triggered events.

| Test | First pass | Version 2 | Now |
|---|---|---|---|
| Null, baseline, all samples; ungrouped, stat. | 40.6% (1,351) | 39.7% (1,484) | 42.9% (1,607) |
| Null, baseline, all samples; ungrouped, syst. | 33.3% (1,351) | 30.5% (1,484) | 33.8% (1,607) |
| Null, baseline, all samples; grouped, stat. | 42.0% (1,912) | 40.7% (1,866) | 38.3% (1,857) |
| Null, baseline, all samples; grouped, syst. | 34.7% (1,912) | 31.2% (1,866) | 31.9% (1,857) |
| Null, variant of version 2 (floor only for samples present); ungrouped, stat. | 20.4% (908) | 17.4% (987) | 19.8% (934) |
| Null, variant of version 2 (floor only for samples present); ungrouped, syst. | 16.7% (908) | 13.8% (987) | 14.1% (934) |
| Null, variant of version 2 (floor only for samples present); grouped, stat. | 24.4% (1,303) | 21.3% (1,307) | 19.0% (1,151) |
| Null, variant of version 2 (floor only for samples present); grouped, syst. | 20.6% (1,303) | 17.6% (1,307) | 14.2% (1,151) |
| Null, complete floor, all samples; ungrouped, stat. | — | — | none scannable |
| Null, complete floor, all samples; ungrouped, syst. | — | — | none scannable |
| Null, complete floor, all samples; grouped, stat. | — | — | 0.0% (1) |
| Null, complete floor, all samples; grouped, syst. | — | — | 0.0% (1) |
| Null, complete floor, samples up to 10 real events per simulated one; ungrouped, stat. | — | — | 1.6% (435) |
| Null, complete floor, samples up to 10 real events per simulated one; ungrouped, syst. | — | — | 1.1% (435) |
| Null, complete floor, samples up to 10 real events per simulated one; grouped, stat. | — | — | 2.4% (372) |
| Null, complete floor, samples up to 10 real events per simulated one; grouped, syst. | — | — | 1.1% (372) |
| Null, baseline, samples up to 10; ungrouped, stat. | — | — | 17.4% (1,733) |
| Null, baseline, samples up to 10; ungrouped, syst. | — | — | 13.8% (1,733) |
| Null, baseline, samples up to 10; grouped, stat. | — | — | 19.7% (1,787) |
| Null, baseline, samples up to 10; grouped, syst. | — | — | 15.7% (1,787) |
| Null, baseline, samples up to 2; ungrouped, stat. | — | — | 5.7% (2,061) |
| Null, baseline, samples up to 2; ungrouped, syst. | — | — | 3.5% (2,061) |
| Null, baseline, samples up to 2; grouped, stat. | — | — | 5.1% (2,168) |
| Null, baseline, samples up to 2; grouped, syst. | — | — | 3.0% (2,168) |
| Peak finder, all spectra, pseudo-data at reduced luminosity | 3.6% (780) | 3.9% (1,122) | 1.4% (1,088) |
| Peak finder, tt̄ alone, ungrouped masses | 3.3% (182) | 4.4% (4,969) | 2.2% (4,976) |
| Peak finder, tt̄ alone, label + other objects | 2.4% (82) | 6.3% (1,145) | 2.4% (1,530) |
| Region scan: injected 3σ at 250 GeV, median found (fraction at the right place) | 3.7 (0.68) | 3.7 (0.68) | 3.7 (0.68) |
| Region scan: injected 5σ at 250 GeV, median found (fraction at the right place) | 5.4 (1.00) | 5.4 (1.00) | 5.4 (1.00) |
| Region scan: injected 8σ at 250 GeV, median found (fraction at the right place) | 7.9 (1.00) | 7.9 (1.00) | 7.9 (1.00) |
| Peak finder: injected 3σ at 250 GeV, median found (fraction at the right place) | 2.9 (0.53) | 2.9 (0.53) | 3.5 (0.57) |
| Peak finder: injected 5σ at 250 GeV, median found (fraction at the right place) | 3.5 (0.92) | 3.5 (0.92) | 4.7 (0.93) |
| Peak finder: injected 8σ at 250 GeV, median found (fraction at the right place) | 4.8 (1.00) | 4.8 (1.00) | 6.7 (1.00) |
| Peak finder without signal: P(Z > 2), P(Z > 3) (expected 0.023, 0.0013) | 0.022–0.029, 0.0009–0.0017 | 0.022–0.029, 0.0009–0.0017 | 0.032–0.041, 0.0029–0.0041 |

### Closure tests (triggered events, with systematics)
Flagged exclusive-class histograms (global p < 0.00135) out of all scanned, and how many of them are due to the removed process.

| Removed | First pass, method of version 1 | Version 2 | Now, method of version 2 | Now, complete floor, all samples | Now, complete floor, weights up to 10 |
|---|---|---|---|---|---|
| WZ | 1,676 of 6,534; 14 due | 1,817 of 6,743; 49 due | 1,942 of 6,719; 53 due | 0 of 18 | 276 of 2,885; **256 due** |
| H→4ℓ | 75 of 161; 0 due | 83 of 168; 0 due | 80 of 171; 0 due | 0 of 8 | 0 of 157 (with full Z+jets: 0 of 169) |
| J/ψ | 163 of 398; 62 due | 234 of 561; 112 due | 256 of 553; 136 due | 2 of 15; **2 due** | 232 of 285; **232 due** |
| Z→ττ | 632 of 1,630; 156 due | 658 of 1,673; 175 due | 683 of 1,704; 172 due | 0 of 18 | 1,184 of 1,462; **1,128 due** |

With the method of versions 1 and 2 a removed process is "found" among hundreds of false alarms. With the floor, where it can scan,
nearly every flag is due to the removed process. With the floor and all samples only the J/ψ can be scanned.
H→4ℓ in the label H→ZZ: see finding 21.

### Truth test (efficiency of decays with all products reconstructed; purity with all processes at real rates)

| Label | Efficiency: first pass | version 2 | now | Purity at real rates: first pass | version 2 | now |
|---|---|---|---|---|---|---|
| J/ψ→ee | 0.66 | 0.78 | 0.78 | 0.28 | 0.28 | 0.28 |
| J/ψ→μμ | 0.95 | 0.96 | 0.96 | 0.96 | 0.96 | 0.96 |
| ψ(2S)→ee | 0.64 | 0.74 | 0.75 | 0.04 | 0.04 | 0.04 |
| ψ(2S)→μμ | 0.95 | 0.95 | 0.95 | 0.04 | 0.04 | 0.05 |
| Υ→ee | 0.84 | 0.85 | 0.87 | 0.01 | 0.01 | 0.01 |
| Υ→μμ | 0.94 | 0.94 | 0.94 | 0.43 | 0.43 | 0.45 |
| Z→ee | 0.65 | 0.65 | 0.64 | 0.97 | 0.97 | 0.97 |
| Z→μμ | 0.65 | 0.65 | 0.65 | 0.95 | 0.95 | 0.95 |
| Z→ττ | 0.34 | 0.34 | 0.34 | 0.02 | 0.03 | 0.06 |
| Z→qq | 0.36 | 0.16 | 0.14 | 9e-6 | 9e-5 | 0.001 |
| Z→bb | 0.64 | 0.38 | 0.41 | 6e-4 | 0.01 | 0.01 |
| W⁻→eν | 0.21 | 0.21 | 0.21 | 0.37 | 0.37 | 0.37 |
| W⁺→eν | 0.20 | 0.20 | 0.20 | 0.40 | 0.41 | 0.41 |
| W⁻→μν | 0.22 | 0.21 | 0.21 | 0.28 | 0.39 | 0.39 |
| W⁺→μν | 0.21 | 0.21 | 0.21 | 0.34 | 0.39 | 0.39 |
| W⁻→τν | 0.29 | 0.28 | 0.28 | 0.01 | 0.01 | 0.01 |
| W⁺→τν | 0.28 | 0.28 | 0.27 | 0.01 | 0.01 | 0.01 |
| W→qq | 0.36 | 0.16 | 0.24 | 6e-5 | 7e-4 | 0.003 |
| t̄→bℓν | 0.16 | 0.11 | 0.13 | 0.003 | 0.08 | 0.04 |
| t→bℓν | 0.15 | 0.11 | 0.13 | 0.003 | 0.04 | 0.03 |
| t→bqq | 0.49 | 0.16 | 0.54 | 0.001 | 0.01 | 0.001 |
| H→γγ | 0.95 | 0.95 | 0.95 | 4e-4 | 4e-4 | 4e-4 |
| H→ZZ | 0.73 | 0.68 | 0.71 | 0.002 | 0.54 | 0.55 |
| H→WW | 0.07 | 0.07 | 0.08 | 9e-5 | 9e-4 | 0.001 |
| H→ττ | 0.37 | 0.37 | 0.36 | 3e-4 | 5e-4 | 5e-4 |
| H→bb | 0.63 | 0.09 | 0.73 | 1e-4 | 5e-4 | 9e-5 |
| H→μμ | 0.93 | 0.93 | 0.94 | 0.002 | 0.002 | 0.002 |

Hadronic taus: efficiency 0.42, purity 0.77 (unchanged). Z→ee and Z→μμ are unchanged, as intended; Z→ττ purity 0.03 → 0.06;
jet labels: see finding 6; in between, one attempt (model A of finding 5) lowered Z→ee and Z→μμ by 8% and 6% and was withdrawn.

### Other tests

| Test | Version 2 | Now |
|---|---|---|
| Bitmask against brute force, 4 × 4,000 events | 0 mismatches | 0 mismatches (379,051 combinations) |
| Class yields add up to kept events (new check) | — | exact in four samples, both layers |
| Coverage | 71 collections, 20 used | 71 collections, 24 used (new: FsrPhoton, Flag, LHEScaleWeight, LHEPdfWeight), none unexplained |
| Region scan, background-only unit test | flat | flat (KS p = 0.45) |
| Region scan with thin and absent samples (new, `test_scan_floor.py`) | — | floor 1.0%; allowance only for samples present 24%; version-2 method 99.8% |
| Region scan against pyBumpHunter | same regions | same regions; −ln p 75.93 against 76.04 and 105.41 against 105.54 |
| Search-wide p-value (new, `test_search_p.py`) | — | 4.7% of 300 below 0.05 |
| Double-counting removal (new, `test_overlap.py`) | — | no bin filled on one side of a pair and empty on the other |
| Photons radiated by muons (new, `test_fsr.py`) | — | Z→μμ within 5 GeV of the Z mass: 5,789 → 5,898 |
| Weight rule: false alarms among trusted histograms | 23–32% | 19–41% (finding 23) |
| H→4ℓ, label H→ZZ, 118–128 GeV | 110 seen, 35 expected, 52 Higgs (no Z+jets event) | background 99.3 ± 14.2 ± 4.2, Higgs 58.0 (finding 21) |
| Finder 2 coverage | — | 1,101 spectra in 909 of 66,637 ungrouped classes, 66% of the events |


## 4. Checked and found correct

Each line was reproduced by me or compared with a primary source; none is taken from the guide.

| What | How it was checked | Result |
|---|---|---|
| Sum of generator weights | read [mis/processor.py:77](../mis/processor.py#L77): summed over all events of a chunk before any selection, double-counting removal included in the same sum on both sides of a pair | correct (after finding 4) |
| Pileup weight and L1 prefiring weight | [mis/processor.py:43](../mis/processor.py#L43): pileup from the LUM POG file on cvmfs (`Collisions18_UltraLegacy_goldenJSON`), prefiring from the NanoAOD branch | applied, with source |
| Published cross sections | recomputed from the LHC Higgs Working Group Yellow Report 4 (ggH 48.58, VBF 3.782, WH 0.5328 + 0.8400, qq→ZH 0.7612, ttH 0.5071 pb) times PDG branching fractions; tt̄ 833.9 pb times branching fractions; single top t-channel 134.2 and 80.0, tW 39.65 each, s-channel 11.07 pb | every value in [config/xsec_2018.json](../config/xsec_2018.json) agrees |
| gg→ZZ unit error of version 1 (fb read as pb) | values compared with qq̄→ZZ and with arXiv:2009.01186 | the correction is right |
| Drell-Yan split into ττ and other decays | the two parts add up to the unsplit sample in events and in sum of weights (204 files, 195.5 M events each part) | correct |
| Luminosity | 59.7 fb⁻¹, 2.5% (CMS-PAS-LUM-18-002) | correct |
| On-shell Z→ee, Z→μμ label | Drell-Yan sample, same events before and after all changes | 0.877 / 0.879 → 0.878 / 0.878: unchanged, as intended |
| Bitmask and combination lists | brute-force enumeration on 4 × 4,000 events | 0 mismatches before and after |
| Region scan p-value | closed form against numerical integral; background-only unit test | largest difference 0.04σ; 4.25% below 0.05, flat |
| Region scan against pyBumpHunter | 12 spectra | same regions, −ln p within 0.2%, same global p |
| Peak-finder fit | independent SciPy minimiser on 36 spectra | ln L within 10⁻⁶ |
| Event skipping and output splitting (new) | one output against the sum of its parts, locally and in a Condor test job | identical to 10⁻¹¹ |
| Classes are exclusive and complete | every kept event fills exactly one ungrouped and one grouped class (sum of class yields = kept events per sample) | correct |
| Tagger working points | read from the BTV correction files on cvmfs at run time | correct, with source |

## 5. Still open, and what you have to decide

### Decisions that should be taken before the scale-up

1. **Add what the comparison with data needs before running about a thousand jobs, or accept a second full pass later?** (finding 19)
   Scale factors change the weight of every event; energy-scale variations and per-histogram scale and PDF variations fill more
   histograms. None of it can be added after the jobs. If you scale up now, the output is good for everything in this document
   (simulation against simulation) and must be produced again before data are opened. The official correction files for the
   standard objects exist on cvmfs (`/cvmfs/cms.cern.ch/rsync/cms-nanoAOD/jsonpog-integration/POG/{MUO,EGM,JME,TAU,BTV,LUM}/2018_UL/`).
   **No official corrections exist for the soft-lepton selections, the low-pT electrons and the boosted taus used here: MISSING**;
   they would have to be measured (tag and probe on J/ψ and Z) or those objects left uncorrected with a stated uncertainty.
   My recommendation: add at least the scale factors and the energy-scale variations first. Scaling up twice is the smaller cost
   only if you need the simulation-only results at full size soon.
2. **How many events?** `condor/full/`: 1,267 jobs, everything not yet run. `condor/full_w0.1/`: 883 jobs; only samples that keep at
   least ten simulated events per real one are shortened (finding 22). My recommendation: the second.
   Drell-Yan above 50 GeV is complete already (`dyfull2`, `dyfull2b`) and is in neither list.
3. **Confirm the list of MET filters** in [config/year_2018.json](../config/year_2018.json#L166) against the JetMET TWiki
   (finding 10). I wrote the list from memory; a wrong flag forces a rerun.
4. **What the region scan (finder 1) may assume about QCD.** With the complete floor it is sound and scans almost nothing,
   because low-HT QCD is simulated with one event per 290,000 real ones even after the scale-up (finding 2). The alternatives:
   (a) keep the floor and use finder 1 only where it applies (classes with a very large background), with finder 2 as the search tool;
   (b) declare an assumption, for example "QCD multijet production is negligible in classes with two or more isolated leptons",
   and leave QCD out of the floor there. Then the scan is usable in the multi-lepton classes after the scale-up (the tests with
   weights up to 10 show that the method passes there), but every result carries that assumption, and the simulation cannot test it;
   (c) estimate QCD from data in control regions later. That is a different analysis and the usual CMS answer.
   This changes what the search can claim, so it is your decision. It does not affect the jobs.
5. **Minimum-score rule and jet labels** (finding 6): keep the new rule (largest efficiency²/chance rate) or return to the 1% rule;
   keep the jet labels or drop them. Both are inside the jobs.
6. **`TTGamma_Hadronic`** has no cross section, and the tt̄γ samples have no K factor (finding 13). Until then hadronic tt̄ with a
   hard photon is missing from the background (order of a few pb).
7. **The three B → charmonium samples** have no cross section (finding 20). They are classified but not in the background.
8. **Committing.** Everything is in the working tree on branch `first-working-version`; nothing was committed or pushed.

### Not fixed, with the reason

| Item | Why |
|---|---|
| Trigger prescales | cannot be checked from simulation; needs the data-side trigger information (brilcalc or the HLT prescale tables). The list in `config/year_2018.json` is marked "NOT verified unprescaled". |
| Trigger thresholds on the objects | a design decision that belongs with the scale factors (finding 19) |
| FSR photons of electrons | not stored in NanoAODv9 |
| JES, JER, lepton-efficiency uncertainties | finding 19: your decision 1 |
| Region scan in jet-dominated classes | not possible with the existing QCD simulation (finding 2); finder 2 covers them |
| Z+jets background under H→4ℓ beyond the present precision | all 204 files of the sample used are read; other Z+jets samples exist and are untried (finding 21, correction) |
| τ-pair score for two hadronic taus; H→ττ labels | the mass of a τ pair, given its pT, does not separate these from QCD pairs or from Z→ττ (finding 5) |
| Local significance of the peak finder about 0.3σ too high near 3σ | global p-values are unaffected; a correction would be a tuned number |
| W→qq and top peaks at the maximum of a jet spectrum | the window cannot hold sidebands there (finding 7) |
| 20–30% rate difference between two samples that describe the same events | a modelling uncertainty, not in the scan (finding 1) |
| Merge at full size | `sum` is tested on one sample only (finding 22) |
| Coverage and truth tests share code with what they test | listed in finding 17 |

### If you decide to scale up now

```
voms-proxy-info -timeleft                      # must outlast the jobs
head -1 condor/full_w0.1/full_TT.txt > .cache/test12.txt
python3 condor/submit.py --tag test12 --jobs .cache/test12.txt --memory 6000 --max-bins 12000000   # one test job; wait for it
python3 condor/submit.py --tag full1_WJets --jobs condor/full_w0.1/full_WJets.txt --memory 6000 --max-bins 12000000
#   ... one new tag per list; full_QCD.txt has 226 lines and needs --yes-more-than-200
grep -l INCOMPLETE condor_logs/TAG/*.out       # resubmit those lines under a new tag
scripts/fetch.sh TAG .cache/merge/TAG/in       # one tag at a time
./env.sh python -m mis.merge sum --inp .cache/merge/TAG/in --out .cache/merge/full/in      # then remove .cache/merge/TAG/in
scripts/merge.sh .cache/merge/full .cache/merge/full/in      # together with the summed dyfull2 + dyfull2b outputs, and without Drell-Yan M-50 of any other pass
scripts/run_tests.sh .cache/merge/full .cache/merge/full/in
```
Order, most useful first: `full_WJets` (137 jobs), `full_TT` (134), `full_ST` (44), `full_VV` (55), `full_ZGamma` (50),
`full_DY` (52, low-mass Drell-Yan), `full_ZNuNu` (31), `full_GJets` (27), then the rest; `full_QCD` (226) last, because no number of
QCD jobs makes the region scan usable. With `condor/full/` the names are the same and the counts are those of the verdict.

## 6. Corrections and follow-up after the audit (2026-12-31)

Two statements above were wrong, and several "not fixed" points are now fixed. The findings are left as written; this section takes precedence.

- **Wrong: "hadronic tt̄ with a hard photon is missing from the background"** (finding 13, Section 5 item 6). `overlap.keep` leaves the photons radiated by the
  parton shower in `TTToHadronic`: 99.93% of its events are kept and none is removed as double counting. Nothing is missing; the photon rate is only less
  accurate. In simulation the shower gives about twice the photon rate of the dedicated samples (single lepton 8.99 against 4.69 pb, dilepton 2.52 against 1.38 pb,
  the latter without a K factor). In events with a photon, at least five jets and a b jet, tt̄ is 16% of the total, so the effect is at most about 8%.
- **Wrong: "no official corrections exist for soft leptons".** Official factors for low-pT muons (medium and soft identification, from J/ψ events, from 2 GeV) exist
  and are now used. For low-pT electrons (`LowPtElectron`), not isolated electrons and boosted taus there are none.
- **The four samples without a cross section can be left out.** B→J/ψ and B→ψ(2S) decays are already in the QCD samples (simulated QCD events with a J/ψ or ψ(2S)
  candidate), and hadronic tt̄+photon is covered by `TTToHadronic` as above.
- **Trigger prescales are checked** (brilcalc, 16 runs over the whole year, `scripts/prescales.py`). `DoubleMu4_3_Jpsi` had a prescale of 10 all year and was removed.
  All other paths used were never prescaled. `Dimuon12_Upsilon_y1p4` exists only from run 315974 on (91.1% of the luminosity); this is taken into account.
- **Trigger thresholds** are applied (95% of the plateau in simulation, `scripts/trigger_turnon.py`).
- **Υ(2S)** is reported separately by the peak finder (`mis/scan_peak.py: companions`, `tests/test_companion.py`).
- **Region scan with shape uncertainties**: the variant with samples put the shape shifts of the new systematics table into sigma but not into its pseudo-experiments (`mis/scan_region.py: toys_s`).
  On invented data with known shifts 36% of the global p-values were below 0.05; corrected: 5.0%, baseline variant 5.8% (limit 7.2%, 400 worlds; new test `tests/test_scan_shape.py`).
  No earlier result is affected: shape uncertainties had not been used before.

### Peak finder: thresholds (found and fixed on 2026-12-31, after the audit)
- **Found** with all Z+jets samples in the store: narrow "peaks" at 127-137 GeV in e+e- + jet (9.8 sigma), + b (7.5) and + tau (9.5). No particle there. A Z on its mass shell plus an object above
  its momentum threshold cannot be lighter than about 120 GeV: the spectrum rises steeply and has a maximum only a few resolutions wide.
- **Rule, decided before its effect was looked at:** a spectrum with a resolution worse than 3% (every combination with a jet, a tau or missing momentum) is scanned only above its maximum. This already
  held above 8%. Spectra of leptons and photons alone are unchanged.
- **Effect:** the three false peaks are gone. Spectra with a narrow peak below the 5% level: 28 of 1,203 before, 23 of 1,182 after (chance alone: up to 5%); five of them contain a real J/psi, Upsilon or Z. In toy
  spectra of a Z plus a jet (`tests/test_threshold.py`, 60 each) the typical significance without a signal drops from 5.6 to 2.4, and an added resonance at 400 GeV is found in 60 instead of 42.
- **Cost:** a resonance that decays to a jet or tau and lies below the maximum of its spectrum is not looked for by this finder.
- Idea tested and **not** adopted: an impact-parameter requirement (SIP3D < 4, as in the CMS H->4l analysis) on isolated leptons. In simulated Z+jets it keeps 98% / 96% of real muons / electrons above 20 GeV and about 92% at
  10-20 GeV, but also 37-60% of those from b and c decays and 65-85% of the other misidentified ones: the expected H->4l sensitivity hardly changes.

### Region scan with QCD from data: two errors in reading the store (found and fixed on 2026-12-31)
The prediction from the data sideband contains a subtraction of real leptons, taken from simulation. Two things were wrong in `mis/store.py`; the jobs are not affected.
1. A process that a test removes (the "world without heavy processes", or a closure test) was removed from the normal events, but not from the subtraction. Single J/psi events that stand for 35,000 real ones got into
   the pseudo-data that way (example: N = 363,267 with B = 176 ± 96). A removed process is now removed everywhere.
2. The typical weight of one sideband event, which sets the uncertainty of a region without any such event, was taken from the last data file (0.32) instead of the largest value (4.28).

| null test, QCD from data, with systematics | histograms scanned | global p < 0.00135 | whole scan |
|---|---|---|---|
| world with events up to 10, ungrouped, before | 1045 | 69 (6.6%) | p = 0 |
| the same, after | 1356 | 0 | p = 1 |
| world with events up to 10, grouped, before | 1627 | 70 (4.3%) | p = 0 |
| the same, after | 1902 | 0 | p = 1 |
| all processes, complete floor, ungrouped / grouped, before and after | 29 / 39 | 0 | p = 1 |

No cut or threshold was changed. The last line is the real limit: with all processes in, the strict method scans almost nothing, now because of W+jets (one simulated event for up to 2,600 real ones) and low-mass Drell-Yan
(1,100), no longer because of QCD in classes with a lepton. The reduced scale-up brings these to about 23 and 16.

### Z -> 4 leptons in Drell-Yan and in ZZ: checked, not counted twice (2026-12-31)
With all Z+jets samples in, Drell-Yan shows a peak at 91 GeV in four isolated leptons. `scripts/fourl_origin.py` (15.2 million Z+jets events, 34,000 ZZ events, generator information): 177 of 186 such events at 80-100 GeV have four
genuine leptons; the second pair comes from a radiated photon. Its mass is below 4 GeV in all of them, and in the ZZ sample the smallest pair mass is above 4 GeV in 99% of the events. The two samples complete each other; no event
type is in both. Between 118 and 128 GeV none of the 9 Z+jets events has four genuine leptons: the background under H->4l is misidentified leptons.

### J/psi and Upsilon cross sections: the decay probability was missing (found on 2027-01-01 with the full-size simulation, fixed)
**Found by** asking what fills the four-muon class near 8.5 GeV and why the strict scan is still blocked after the scale-up. Both led to the J/psi sample. The audit had missed it.
- In the J/psi sample every J/psi is forced to decay to two muons (`443:onMode = off`, `443:onIfMatch = 13 -13`; read from the provenance of its MiniAOD with `edmProvDump`). All Upsilon(1S) in the Upsilon sample decay to
  two muons as well. The cross section that GenXSecAnalyzer prints is Pythia's, and for hadrons "any change of branching ratios ... will not be taken into account in the cross section of a process" (Pythia manual, Resonance Decays).
- Measurement: B x dsigma/dpT for |y| < 1.2 at 13 TeV, CMS arXiv:1710.11002, Tables A.1 and A.3-A.5, against the generated mesons of the samples:

| 20-22 GeV | measured [pb/GeV] | simulation as used before | x B(mu mu) | simulation / measurement before, after |
|---|---|---|---|---|
| J/psi | 97 | 2,230 | 133 | 23, 1.4 |
| Upsilon(1S) | 13.5 | 1,120 | 27.8 | 83, 2.1 |
| Upsilon(2S) | 5.7 | 220 | 4.2 | 38, 0.7 |
| Upsilon(3S) | 3.8 | 258 | 5.6 | 67, 1.5 |

  The J/psi ratio is the same (1.4) at 25-30 and 40-60 GeV.
- **Fix:** `scripts/make_xsec.py` multiplies by the PDG 2024 values (5.961%, 2.48%, 1.93%, 2.18%). The uncertainty stays 50% (leading order). Upsilon(1S) is off by a factor 2.1-2.6, more than that
  uncertainty allows; it was not scaled to the measurement, because the measurement only covers |y| < 1.2 above 20 GeV.
- **Events with two J/psi** (0.8% of the sample) need the factor twice. That is applied per event in the jobs (`mis/overlap.py: forced`, `tests/test_forced.py`); the 11 J/psi jobs were run again (tags `jpsi2t`, `jpsi2`).
- **Effect:** all J/psi and Upsilon yields quoted before this date are too high by 17 and 40-52. One simulated J/psi event stands for 68 real ones, not 1,147. Not affected: the misidentification factors measured in data (no J/psi or Upsilon
  sample is used in the control regions), the line shapes and chance shapes (made from equal numbers of objects per sample). The rate-weighted tau-pair scores contained 5% (lepton + tau) and 2% (e mu) of J/psi and Upsilon,
  now below 0.4%; they are inside all jobs and were not made again.

### One broken event, and damaged files (2026-12-31 and 2027-01-01)
- `DYJetsToLL_M-10to50`, run 1, lumi 20170, event 33098036 has scale weights that are not numbers. One such event among 99 million made the theory uncertainty of the sample, and through it the systematic uncertainties of every histogram with
  this sample, not a number. Jobs now keep the nominal weight for such events and count them; the merge leaves spoiled sums out of the ratio and stops if any uncertainty is not a number (`tests/test_bad_weights.py`).
- Two input files are damaged at the sites that the US redirectors choose (`WZTo2Q2Nu .../3490A124-25EB-3841-925C-C45DEB25E54A.root`: zeros; `WWZ_4F ext1 .../07124251-04E4-CE49-BAD8-E3525BC067FB.root`: empty). Other sites have good copies. The jobs
  noticed, but tried only the first site; `mis/reader.py: stage` now opens every copied file and goes on to the next redirector.

### Region scan with QCD from data: simulated QCD was still in the model, without its uncertainty (found and fixed on 2027-01-01)
**Found** in the first scan in which the J/psi samples have their right weight. Until then they blocked nearly every histogram; now 733 (ungrouped) and 1,152 (grouped) of the null test can be scanned with all processes in, and there are false
alarms, 9 and 16 without systematics, 3 and 9 with them, the largest N = 6,891 with B = 1,180 +- 263 (1 mu+ + 1 j + 1 c + 2 soft mu-). Nearly all come from single simulated QCD events that stand for thousands of real ones and are in one half only.
**Two mistakes in the model "QCD from data":**
1. Simulated QCD and photon+jets events were left out only if their selected lepton is labelled "not real". Electrons from photon conversions, muons from virtual photons and taus from heavy quarks are labelled real and stayed
   in. But the factors measured in data contain them already: only leptons of W, Z and top are subtracted there (`scripts/fake_fit.py`). They were counted twice. In classes with an isolated lepton or tau this is 17% of the yield of these samples.
2. The limit for samples without an event in a region ("complete floor") left out all QCD samples, as if the data had replaced them, although events of them were still in the model. Classes with a label such as Z(qq) or
   Upsilon(mumu) even counted as lepton classes when no isolated lepton was in them; there the data predict nothing.

Comparison that decides where the prediction may replace everything (exclusive classes of triggered events, full luminosity): one electron 3.1e7 predicted, 1.6e7 simulated (7.3e6 of it labelled real); one electron + one photon 1.3e5 and 4.9e4; one tau
1.55e5 and 2.2e5; but two muons 1.0e6 and 1.0e7, of which 3.3e6 are real pairs from virtual photons: pairs of one parent are not described by factors measured with single leptons.
**Rule, decided before its effect on the tests was looked at** (`mis/store.py: covered`): the prediction from data replaces *all* simulated QCD, photon+jets and diphoton events in exclusive classes that have an isolated electron, muon or tau and no possible pair
from one parent, that is no soft lepton, no e+e- or mu+mu- pair and no label that contains one. In every other class simulated QCD stays in the model *and* in the limit. One function now says which samples belong to the model, and both the
yield and the limit use it (`tests/test_model_data.py`).

| null test, QCD from data, with systematics (ungrouped / grouped) | before: scanned | p < 0.05 | p < 0.00135 | after: scanned | p < 0.05 | p < 0.00135 |
|---|---|---|---|---|---|---|
| all processes, complete floor | 733 / 1,152 | 1.2 / 1.3% | 3 / 9 | 495 / 601 | 0 / 0 | 0 / 0 |
| all processes, method of version 2 | 5,115 / 9,358 | 12 / 14% | 124 / 352 | 3,121 / 4,944 | 11 / 12% | 56 / 105 |
| processes up to 10, complete floor | 2,476 / 3,774 | 0.6 / 0.3% | 0 / 3 | 1,569 / 2,143 | 0.5 / 0.3% | 0 / 3 |

Before, 23,651 / 62,753 histograms were counted as "QCD from data", now 10,265 / 19,248; the others belong to classes that the prediction does not describe. Largest excess of the strict scan: global p = 5.8% (whole scan p = 1), before 4e-32.
No cut or threshold was changed. `tests/test_model_data.py` passes now and fails on the old code (365 problems). Closure with the strict scan (all processes, QCD from data): Z->tautau found, 6 of 7 flagged histograms are due to it; top pairs found, 525 of 525;
single top and WW not found (0 flagged of 3,712 and 3,294); WZ, J/psi and H->4l cannot be found, their classes contain pairs. Nothing was flagged that was not due to the removed process, except one histogram in the Z->tautau test.
In a real search, with all simulation as background, the strict scan can look at 2,752 of 25,335 ungrouped and 3,915 of 49,064 grouped classes that the prediction describes (`scripts/strict_cover.py`); they hold 99.9% and 99.8% of the events of these classes.
The largest obstacle left is the J/psi sample (68 real events per simulated one): without its zero-event limit it would be 3,952 and 5,883 classes.

### Two counting mistakes in the tests (2027-01-01, fixed; no physics result affected)
- `scripts/label_roc.py` stopped at the first control-region output of collision data (no cross section). The tau-pair table of the guide therefore still showed the small pass until now.
- `tests/test_truth.py` counted collision events in "events read" and "kept". Efficiencies, purities and the rejection counts never contained them (all their arrays are zero in the data outputs).

### Full-size results (store `.cache/merge/p8`, 4.93 billion simulated events)
| | small pass (`p7`) | full size (`p8`) |
|---|---|---|
| strict scan, QCD from data: histograms scanned in the null test, false alarms | 29 / 39, 0 | 495 / 601, 0 |
| complete floor, processes up to 10: scanned; p < 0.05 | 585-819; 1-2% | 2,328-3,076; 0.2-0.4% |
| method of version 2, processes up to 10: p < 0.05 | 8-9% | 4-6% |
| closure, floor, up to 10: flagged, due to the removed process: WZ | 63, 60 | 28, 27 |
| ... J/psi | 254, 254 | 475, 475 |
| ... Z->tautau | 256, 248 | 306, 305 |
| H->4l, label H(ZZ), expected significance | 3.1 | 3.2 |
| peak finder: spectra, p < 0.05 | 1,179, 2.0% | 7,178, 1.9% |

(WZ is flagged in fewer histograms than before. The most likely reason, not checked: the "up to 10" world now contains ten more processes, each with its own zero-event limit; 9 instead of 19 are left out.)
False narrow peaks above 5 sigma (global p at the reach of the pseudo-experiments, not at a known particle): 22 in 26,360 spectra (all processes: 2; top pairs alone: 9 ungrouped, 11 grouped). Causes: beside the Z -> ee peak (102.9 GeV, 9 sigma) and the
J/psi; at the 12 GeV limit of the soft-pair selection (11.8 GeV, 30 sigma); steep spectra with jets (t(had) + jets at 1.1-1.3 TeV, 5-9 sigma). Not changed; possible repairs are in `docs/guide.pdf`, "What still fails".
