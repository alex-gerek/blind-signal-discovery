# Three independent second-tone calibrations —28 November2026

## Question and fixed scope

BSD-28 had one calibration. This study measures calibration SAMPLE variation with the EXACT Fitter,availability rule,PSD,search,known onset/envelope and root-energy SNR18 held fixed. Frequencies are unknown to fitting. Three new independent sets each contain99noise+99single-tone records. This is conditional on one fixed284-record PSD and one pink-noise law,not a test of PSD uncertainty,noise drift,real sensors or unknown envelopes.

All three new cutoffs were frozen before generating one COMMON fresh evaluation:80noise+80single+108two. Each waveform was fit ONCE,then four thresholds were applied:three new ones and historical T0. Results are paired,not independent evaluation replications. No best repeat or combined cutoff was selected.

## Thresholds and shared evaluation

| Rule | Noise max | Single max | Final T | Noise false/80 | Single false/80 | Correct/108 | Wrong | No claim |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| T0 | 8.586172 | 12.920855 | 12.920855 | 0 | 0 | 77 | 1 | 30 |
| R1 | 9.927774 | 11.271455 | 11.271455 | 0 | 0 | 86 | 4 | 18 |
| R2 | 9.567512 | 12.830058 | 12.830058 | 0 | 0 | 77 | 1 | 30 |
| R3 | 8.840840 | 12.347512 | 12.347512 | 0 | 0 | 79 | 3 | 26 |

Among THREE NEW cutoffs:min=11.271455,median=12.347512,max=12.830058,range=1.558603,sample SD=0.797913. Only three samples cannot characterize long-run stability or tails. T0 here uses NEW evaluation;do not confuse its row with historical81/108 on different inputs.

A correct claim requires strict gain>T and BOTH DISTINCT estimates within0.5Hz inclusive one-to-one. Wrong pairs,refusals and unavailability remain visible. The frequency estimates themselves do not change across thresholds. Full parameter strata are saved.

| Factor | Value | n per rule | T0 correct | R1 correct | R2 correct | R3 correct |
|---|---:|---:|---:|---:|---:|---:|
| gap | 1.0 | 36 | 21 | 23 | 21 | 21 |
| gap | 2.0 | 36 | 29 | 35 | 29 | 31 |
| gap | 4.0 | 36 | 27 | 28 | 27 | 27 |
| ratio | 0.25 | 36 | 9 | 17 | 9 | 11 |
| ratio | 0.5 | 36 | 33 | 34 | 33 | 33 |
| ratio | 1.0 | 36 | 35 | 35 | 35 | 35 |
| phase | 0.0 | 36 | 25 | 29 | 25 | 26 |
| phase | 1.5707963267948966 | 36 | 27 | 30 | 27 | 28 |
| phase | 3.141592653589793 | 36 | 25 | 27 | 25 | 25 |
| offset | 0.0 | 54 | 40 | 43 | 40 | 40 |
| offset | 0.5 | 54 | 37 | 43 | 37 | 39 |

Marginal rows overlap. Full gap/ratio/phase/grid groups have only two records each;descriptive,not precise sensitivity estimates. A refusal does not establish absence of a second tone.

## False claims and paired disagreements

| Rule | Control | False/available | Exact95%CI | Unavailable |
|---|---|---:|---|---:|
| T0 | noise | 0/80 | 0.000%..4.506% | 0 |
| T0 | one | 0/80 | 0.000%..4.506% | 0 |
| R1 | noise | 0/80 | 0.000%..4.506% | 0 |
| R1 | one | 0/80 | 0.000%..4.506% | 0 |
| R2 | noise | 0/80 | 0.000%..4.506% | 0 |
| R2 | one | 0/80 | 0.000%..4.506% | 0 |
| R3 | noise | 0/80 | 0.000%..4.506% | 0 |
| R3 | one | 0/80 | 0.000%..4.506% | 0 |

The maximum99 rank argument gives a nominal marginal1%budget under the exact exchangeable null law. It is NOT a guarantee conditional on a realized cutoff. These n80controls cannot certify a1%upper bound. Applying four thresholds to the SAME records does NOT create n320exposure or independent pooled intervals. No threshold was chosen by its held-out outcome.

Paired disagreements among the three new cutoffs (full CSV includes T0 comparison):

{
  "noise": {
    "n": 80,
    "disagree_new_three": 0,
    "disagree_including_T0": 0
  },
  "one": {
    "n": 80,
    "disagree_new_three": 0,
    "disagree_including_T0": 0
  },
  "two": {
    "n": 108,
    "disagree_new_three": 12,
    "disagree_including_T0": 12
  }
}

paired_disagreements.csv lists changing decisions,scores,frequencies and truths. summary.json records differences versus T0. Higher-threshold claims were verified to be subsets of lower-threshold claims. Differences on these shared records are caused by the thresholds,not refitting.

## Checks and runtime

Independent verification regenerated862new waveforms and284PSD backgrounds,checked1724selected model objectives/normal equations,1072paired decisions,all cutoffs,split chronology and disjointness from758prior input hashes. Maximum relative normal-equation residual=2.11e-10. Two smoke preflight inputs reproduced archived fits. Predecessor and production hashes unchanged. Numerical checks do not prove global optimization or scientific validity.

All15385optimizer starts retained;23nonconverged,0condition>1e8;selected unavailable records=0. No case replacement or outcome-driven retry. Wall runtime=817.69s,two worker processes with one numerical thread each. Actual records by PID:{36556: 426, 37336: 436}. Per-model times and worker preparation are preserved;not a speed benchmark against serial history. Timing error is not estimated because onset/envelope are given.

The report-writer creation initially failed due to nested Python quote delimiters BEFORE writing/running any report script. Logged in report_writer_error.txt;corrected without touching scientific computation. Final plots require visual inspection,recorded separately.

## Limits and next decision

Three recalibrations and one shared evaluation expose sample dependence,not a calibrated population risk or robustness to other data laws. PSD uncertainty,envelope mismatch,unknown timing,real-data transfer and source recovery remain open. Do not tune a lower threshold on these misses or select a favorable repeat. Preserve all outcomes;any follow-up requires a new protocol and fresh evaluation. No production adoption,stem separation,O3,commit/push,main merge,release or Zenodo action. Results local for review.

Run:`results/second_tone_calibration_replication/20261128T182920Z_8651376b`. Archive contains exact protocol/driver/dependencies,streams/parameters,all costs/coefficients/starts,input hashes and timestamps. Regenerate numerical checks with experiments/verify_second_tone_calibration_replication.py and this run path. Intentional new scientific repeats need fresh run folders and records.

![Thresholds](../results/second_tone_calibration_replication/20261128T182920Z_8651376b/calibration_thresholds_and_recovery.png)

![Controls](../results/second_tone_calibration_replication/20261128T182920Z_8651376b/shared_control_false_claims.png)


## Interpretation after all fixed results (no retuning)

The three new cutoffs span 11.271455..12.830058 (median 12.347512; sample SD 0.797913). They are all below historical T0=12.920855, but three draws cannot establish a systematic bias, tail behavior or a robust preferred cutoff. These are changes in calibration samples containing both noise and randomized single tones; tone carriers/phases were not held fixed across repeats. The result is sample dependence, not an isolated causal estimate of noise realization alone. The PSD was held fixed throughout.

On the SAME fresh108 two-tone inputs, R1 admitted86 correct/4wrong/18no-claim; R2=77correct/1wrong/30no-claim; R3=79correct/3wrong/26no-claim. T0 on this NEW evaluation is77correct/1wrong/30no-claim, not its historical81correct/0wrong result on different inputs. The new thresholds disagree on12/108two-tone decisions,with no differences on the shared noise/single controls. Relative to R2/T0, R1 adds9correct and3wrong claims. A lower threshold trades more accepted pairs for more wrong frequency estimates; it is not a demonstrated improvement.

The largest amplitude imbalance remains sensitive to cutoff: ratio0.25 correct admitted counts R1=17/36,R2=9/36,R3=11/36;wrong admitted2/0/1 respectively. Equal-amplitude cases give35/36correct and0wrong for all rules. At ratio0.5, correct34/33/33 and wrong2/1/2. All full factor strata and changing records are retained.

All rules give0/80false on fresh noise and0/80false on fresh single-tone controls. Exact two-sided95%upper bound is4.506%per control class,not1%. These are the SAME80records per class for all rules; repeated use is not additional independent exposure. A clean small negative-control result does not guarantee that admitted two-tone frequencies are accurate.

A stable counterexample is evaluation_two_013:true98/99Hz,ratio0.5,phase0. Every rule admits fitted98.46264584/98.46272942Hz (gain23.237721),whose errors are0.46265/0.53727Hz;the second exceeds the frozen0.5Hz tolerance. The estimates are almost coincident(separation0.00008358Hz),yet are not EXACT duplicates and therefore pass the predeclared availability rule. Fitted mathematical term amplitudes are about5390.06 and5389.71,with selected design condition14590.43;their large opposing coefficients can cancel in the combined fit. This is evidence of an identifiability/near-coalescence concern,not evidence of two recovered physical source waveforms. The numerical objective can be reconstructed accurately while the frequency interpretation is wrong. No new separation/conditioning veto or changed tolerance was introduced after seeing this example.

The other wrong claims include two near-tolerance errors and,under R1,a distant355.06Hz nuisance partner for true104.5/108.5Hz. wrong_pair_diagnostics.json retains all four cases. Follow-up on identifiability should have its own protocol and independent controls; simply choosing a stricter one of these cutoffs does not remove the stable counterexample. Envelope/onset mismatch and PSD uncertainty remain separate open questions.

Numerical checks passed:862fresh input regenerations,284PSD backgrounds,1724selected model objectives/normal equations,1072paired decisions and all threshold/split checks. Maximum relative normal-equation residual2.12e-10. All15385starts retained,23nonconverged starts but0unavailable selected records. No case replacement. Wall runtime817.69s (~13.63min),two worker processes with one numerical thread each. Original detector code and114predecessor artifact hashes unchanged. Numerical checks do not establish global optimizer optimality or scientific validity.
