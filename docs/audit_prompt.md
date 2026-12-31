You are taking over a working but unproven analysis: a model-independent search on CMS 2018 simulation, written from scratch by another model. Check it independently, then fix what is wrong. Everything is in this repository. Read CLAUDE.md first (the rules and what I asked for), then docs/guide.pdf (what was done, all test results, known failures), then the code in mis/, tests/, scripts/ and condor/.

WHY NOW
The next step reads all 4.7 billion available simulated events in about 3,100 Condor jobs. Anything decided inside those jobs (objects, overlap removal, compound labels, scores, class masks, histogram binning, weights, what is stored) can only be corrected by running them all again. The two excess finders, the merging and the normalisation run afterwards and can be corrected cheaply. So first find everything that would force a rerun. The question I need answered is: can I scale up, and if not, what must change first?

PART 1: AUDIT
Treat no number or claim in the guide as true until you have reproduced it or checked it against a primary source. Look for mistakes the previous model did not notice, not only the ones it lists. At least:
- event weights and normalisation: sums of generator weights, negative weights, extension samples, the two Drell-Yan parts, cross sections and their sources, pileup and prefiring weights, removal of events counted twice between samples
- objects: identification and isolation flags as NanoAODv9 defines them, tagger thresholds, overlap order, whether any particle is counted twice or lost without being reported
- compound labels: the score formula, the resolution and chance models, the minimum scores for jet-based labels, truth matching, efficiency and purity
- bitmask, exclusive classes and inclusive combinations, including counts at their maximum and events with more objects than the grouping considers
- both finders: p-values, treatment of simulation uncertainty and systematics, pseudo-experiments, the look-elsewhere correction
- the tests themselves: could any of them pass while the code is wrong?

PART 2: FIX THE KNOWN FAILURES
Find the cause of each before changing anything, and choose the method yourself. Numbers are from the present version; the guide has the details.
1. The region scan fails its null test. With nothing to find, 17-41% of the triggered histograms have a global p-value below 0.05. Some simulated events stand for up to millions of real ones, so a sample can contribute to a class and still have no event in it, and nothing shows that it is missing. The present rule (trust this finder only where no simulated background event stands for more than about 10 real ones) does not cure it: among trusted histograms the rate is still 23-32%. It is at chance level only where the pseudo-data half has no heavy event either, which a real search cannot know (tests/test_trust_rule.py). Find a background estimate or a rule that uses only what a real search knows and passes the null test, including jet-dominated classes, or show that this is impossible with the simulation that exists.
2. H to four leptons is now found (110 events where 35 are expected, 52 of them Higgs), but no simulated Z+jets event fell in that mass region and each one stands for about 260 real events. Establish the real Z+jets background there and whether the Higgs is still found.
3. The peak finder's smooth background, exp(polynomial in ln m) up to power 4, can absorb part of a strong narrow peak. The J/psi in isolated muon pairs shows up as two maxima at 3.00 and 3.15 GeV instead of one at 3.10, and a false maximum appears at 8.9 GeV next to the Upsilon. The previous model also rewrote the fit in mis/scan_peak.py after finding that it silently returned 0 when it failed; check that rewrite.
4. The peak finder flags kinematic edges, such as lepton + b jet near 125-130 GeV in ttbar.
5. Grouping makes false peaks in the mass of the label itself (Z to ee and Z to tautau in ttbar events, which contain no Z). These spectra are simply not used by the peak finder.
6. The Z to tautau score is wrong: purity falls as the score rises, because the chance model for soft taus is wrong.
7. Jet-based labels (W, Z, H to jets, top) are still mostly coincidences at real event rates, although they now need a minimum score, and that score removes 30-86% of the real decays that used to be labelled. Judge the 1% rule behind the scores and whether these labels are worth keeping.
8. There is no global p-value for the whole search, only one per histogram.
9. Missing physics inputs: the 10% uncertainty on next-to-leading-order cross sections has no source; three samples (B to J/psi, B+ to psi(2S) K+, Bs to psi(2S) phi) have no cross section; trigger prescales in 2018 are unchecked; photons radiated by muons are not added back; jet energy and lepton efficiency uncertainties are missing.

RULES
- The hard limits in CLAUDE.md apply in full. Most important: simulation only, never open collision data; write only to this repository and to /store/user/scampbel/model-independent-search on EOS; never delete anything on EOS; nothing from SIDM or my other projects; no scram b; never print the proxy or read ~/.globus.
- Never change a cut or threshold to make a test pass. If you believe a threshold is wrong, give the physics or statistics reason before looking at the effect on the test, then show the test before and after.
- Every cross section, correction and constant needs a source. If there is none, mark it missing. Never guess.
- If something cannot be fixed, say so and show the evidence. An honest "not possible with this simulation" is a useful result.

WHAT YOU MAY DO WITHOUT ASKING
Edit, restructure or replace any code, test, configuration or document in this repository; run anything on this machine within its limits (8 cores, 11 GB, shared with others); submit Condor batches of up to 200 jobs, each after one successful test job and under a new tag; write new files to our EOS folder.
ASK ME FIRST
Batches of more than 200 jobs, including the scale-up itself; changing what the search is for or dropping something CLAUDE.md asks for; committing or pushing to git.

HOW TO WORK
Finish the whole task; do not stop at ordinary obstacles or after the audit alone. The present test results are saved in .cache/results_p2 and those of the first pass in .cache/results_p1; compare every change with them. Rerun every test that a change can affect. Use subagents only where work is truly independent, such as a second derivation of a formula.

WHAT I WANT AT THE END
1. docs/audit.md: every finding, most serious first, with the evidence, the file and line, whether it forces a rerun of the Condor jobs, and its state (fixed, not fixed, cannot be fixed).
2. The fixes, with every affected test before and after.
3. docs/guide.pdf updated to match the code. I am a PhD student and use it to learn, so keep its background explanations and the "how to read it" boxes.
4. A final message I can understand without having followed the work: first whether I should scale up, then what you found and fixed, what still fails, and what I must decide. If the scale-up can start, give the exact commands, the number of jobs, and which samples come first.
