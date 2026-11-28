# Second-tone calibration replication — frozen exploratory protocol

28 November 2026. Owner requests independent recalibration to measure dependence on the particular calibration sample. The previous BSD-28 run is development/history, not a fresh test. Initial expectation: maxima-based thresholds can vary; weak-component admission may change more than equal-amplitude recovery. Do not select the best calibration or tune the method after evaluation.

## Scope and fixed elements

Preserve the exact Fitter, generator, availability rule, PSD weights, target law, search band, initialization, optimizer limits and strict score comparison from BSD-28. Copy dependencies from its complete run 20261128T174633Z_b1a16460 and verify hashes against the smoke archive. No true frequency enters fitting. The method still knows the exact one-second Tukey envelope and onset1.25s inside a4s record at1024Hz. Tone root-energy SNR18 is linear, not dB. PSD remains the original independent284-record estimate: this isolates threshold-sample variation CONDITIONAL ON fixed PSD, not uncertainty in PSD estimation or a changed noise regime.

## Fixed matrix and seeds

Three fresh calibrations, each99noise+99single-tone records from the same respective laws as BSD-28:

| Repeat | Noise stream | Single-tone stream | Records |
|---|---:|---:|---:|
| R1 |461101|461102|198|
| R2 |461201|461202|198|
| R3 |461301|461302|198|

Each threshold is T_r=max(max99noise S,max99single S), S=Q1-Q2, same nominal marginal1%rank budget and strict S>T. All three thresholds must be saved before generating ANY fresh evaluation record. Preserve each result, not just the smallest or largest threshold. If any calibration result is unavailable or errors, retain all completed records and stop before freezing/evaluation; no replacement or silent omission.

Common fresh evaluation, fit ONCE then apply all frozen thresholds:

-80noise,stream462001;
-80single-tone,stream462002;
-108two-tone,stream462003:gap1/2/4Hz x amplitude ratio1/0.5/0.25 x relative phase0/pi/2/pi x grid offset0/0.5Hz x2replicates,identical matrix law to BSD-28.

Compare also the historical frozen T0=12.920855216930931 on the SAME fresh evaluation as a reference. Do not refit or alter T0 using those records. The common evaluation makes changes in decisions directly attributable to thresholds,conditional on the fixed estimates. It is NOT three independent evaluation replications; do not pool3x80 or3x108 exposures or make independence-based tests of those paired results. Total new waveforms=594calibration+268evaluation=862. Separate streams/indices,unique input hashes, and no overlap with prior466record study,smoke8 or PSD284 hashes; record exact source/protocol/parameter hashes.

## Outcomes and comparisons

Same availability and matching as BSD-28: selected optimization converged,finite quantities,nested loss check,condition<=1e8,distinct estimates. A correct admitted pair requires strict S>T AND two distinct frequencies whose sorted one-to-one errors both <=0.5Hz inclusive. No frequency/gap/phase/amplitude truth informs fitting,thresholds or additional gates. Noise/single-tone ANY admitted pair is false. Preserve wrong pair claims,no claims and unavailability explicitly.

Report for each R1/R2/R3 and T0:
-Per-class threshold maxima and final cutoff;new-threshold min/median/max/sample SD/descriptive range. Three samples cannot characterize the tail or certify calibration stability.
-Noise and single-tone false counts,total/available/unavailable,exact two-sided95%Clopper-Pearson intervals,and worst-case unavailable handling. These remain n80 per class for each rule,not n240.
-Correct/wrong/no-claim/unavailable two-tone counts,unconditional frequency fit accuracy and detailed gap/ratio/phase/grid strata. Report marginal factor groups and all54full strata(two replicates each). Small strata are descriptive.
-Paired disagreements on the SAME record across the three new thresholds and versus T0;list IDs,scores,frequencies and truths. No best-threshold selection. Larger thresholds must admit a subset of records admitted by smaller thresholds;verify nesting.

Under exchangeable null draws,the maximum99 rank argument is marginal over calibration/evaluation;not a guarantee conditional on a realized cutoff or transfer to another PSD,noise law,envelope or real sensor. Each80record interval has low precision. No scientific inference from numerical checks alone,global optimum claim,production change or waveform/stem reconstruction.

## Execution, numerical checks and preservation

Fresh UTC/UUID directory;archive exact driver/protocol/dependencies,PSD,production source hashes,incremental results and every optimizer start/status. Use two worker PROCESSES,each single-thread numerical libraries;same unmodified Fitter. Cache/precompute separately per worker and report worker count/preparation/per-record/total wall times;not a speed comparison with the serial historical run. Before new inputs,verify two archived smoke inputs(equal88/90 and base09noise) match their saved fits in this execution arrangement;log preflight outcomes separately,not among862scientific records. No agent delegation.

Save all594calibration results;only then freeze all three thresholds in one timestamped file. Do not generate/inspect held-out inputs earlier. Evaluation outcomes cannot change the fitting,threshold or sample selection. Save every error,failed start and interruption in the ledger. Stop after862new inputs;do not expand based on results. Preserve predecessor outputs and unrelated work. No commit/push,main merge,release,Zenodo or O3 access during this stage.

Independent verifier:regenerate all862raw inputs and metadata,check uniqueness/disjointness/seeds/matrix/chronology,threshold order statistics,all selected model objectives/normal equations/coefficients,strict decisions/matching,nested decision sets and per-rule exact intervals. Check independent PSD provenance and predecessor/production hashes. Retain reporting/implementation errors. Report numerical verification scope explicitly. Next decision only after reporting all three repeats,including unfavorable outcomes.
