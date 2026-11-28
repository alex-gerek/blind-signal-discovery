# Independently calibrated second-tone admission —28 November2026

## Question and fixed scope

Can weighted raw-waveform fit gain admit a genuine second tone without automatically splitting a single tone or fitting noise? This follows the eight known development examples (BSD-27),not a production BSD change. Method:Fitter frozen at f45537e,unknown frequencies20..450Hz and unknown amplitudes/phases,known common one-second Tukey envelope/onset inside4s records at1024Hz. The independent284-record PSD is unchanged. This is a conditional synthetic frequency-estimation experiment,not blind onset detection,real-data validation or source-waveform reconstruction.

## Calibration and frozen rule

Calibration used99noise and99single-tone records. Score S=Q1-Q2. Per-class strict rank cutoffs were noise=8.586172,single=12.920855;final T=12.920855. Claim two iff available AND S>T. The cutoff is each null-class maximum,then the larger of those maxima. Under independent exchangeable draws of each exact synthetic null law this gives a marginal rank budget <=1%,not a guarantee for the realized cutoff or changed data. No AIC/BIC shortcut or significance assumption was applied.

The threshold file was written before any of the268evaluation records were generated/fitted. Streams44101/44102calibration and44201/44202/44203evaluation are separate. All466new waveform hashes are unique. Held-out observations did not change the method,threshold,seeds or sample list.

## Independent negative controls

Any two-tone claim on noise or a single tone is false. Intervals are exact two-sided95%Clopper-Pearson among available decisions.

| Input | False/available | Exact95%interval | Unavailable |
|---|---:|---|---:|
| noise | 0/80 | 0.00%..4.51% | 0 |
| one | 1/80 | 0.03%..6.77% | 0 |

These small controls do not establish a1%upper bound. Reported false claims retain all their fitted frequencies in evaluation_decisions.csv. Unavailable records are not called successful negatives;verification.json also records worst-case counts including them.

## Two-tone evaluation

There are108independent examples:gap1/2/4Hz x ratio1/0.5/0.25 x relative phase0/pi/2/pi x grid offset0/0.5Hz x2replicates. All have combined root-energy SNR18 (linear,not dB or matched-filter SNR) and fresh noise/carriers/global phases. A correct claim requires TWO DISTINCT estimates,one-to-one errors both <=0.5Hz,AND passing the frozen admission threshold.

- Correct admitted pairs:81/108.
- Wrong admitted pairs:0/108.
- Available with no two-tone claim:27/108.
- Unavailable:0/108.
- Both fitted frequencies accurate before admission:97/108(descriptive;includes estimates not admitted).

| Factor | Value | n | Correct claim | Wrong claim | No claim | Unavailable | Accurate fit before admission |
|---|---:|---:|---:|---:|---:|---:|---:|
| gap | 1.0 | 36 | 27 | 0 | 9 | 0 | 30 |
| gap | 2.0 | 36 | 27 | 0 | 9 | 0 | 34 |
| gap | 4.0 | 36 | 27 | 0 | 9 | 0 | 33 |
| ratio | 0.25 | 36 | 10 | 0 | 26 | 0 | 26 |
| ratio | 0.5 | 36 | 35 | 0 | 1 | 0 | 35 |
| ratio | 1.0 | 36 | 36 | 0 | 0 | 0 | 36 |
| phase | 0.0 | 36 | 27 | 0 | 9 | 0 | 31 |
| phase | 1.5707963267948966 | 36 | 29 | 0 | 7 | 0 | 35 |
| phase | 3.141592653589793 | 36 | 25 | 0 | 11 | 0 | 31 |
| offset | 0.0 | 54 | 43 | 0 | 11 | 0 | 51 |
| offset | 0.5 | 54 | 38 | 0 | 16 | 0 | 46 |

Marginal rows overlap by design and must not be pooled as independent observations. Full gap/ratio/phase/grid combinations (two records each) are in full_stratum_results.csv. Small strata describe examples;they do not establish stable sensitivity or a resolution limit. A wrong claimed pair remains an error even when one frequency is accurate. A rejected fit does not prove a second tone absent.

## Checks, implementation history and runtime

Independent verification regenerated466inputs and284PSD backgrounds;checked932selected model objectives/normal equations,split chronology,threshold maxima,strict decisions,frequency matching and original artifact/source hashes. Maximum relative normal-equation residual=5.04e-14. All8329starts are retained;12reported nonconvergence,0had condition>1e8. Selected-record unavailability=0;selected boundary cases=0. Convergence and numerical checks do not prove global optima or scientific validity.

Total driver runtime=730.56s;mean M1+M2 time=1.560s per record;grid precompute=0.459s. One numerical thread;host/library/source hashes in manifest. Timing error is NOT estimated because timing/envelope are supplied.

Two preceding initialization attempts(20261128T174554Z_268b1ea1 and20261128T174615Z_c392a32a) failed to import bsd from the archived generator;zero calibration/evaluation records. The first repair command had a Python syntax error and an unintended repeated unchanged launch. Failed driver snapshots/manifests are retained. Adding the repository src import path fixed packaging only;Fitter/generator bytes and protocol were unchanged. Final run used a fresh directory.

## Interpretation and next decision

This bounded study tests the predeclared rule,not an invitation to lower its threshold after observing misses. Any next experiment needs a new record and fresh evaluation. The exact envelope,known onset,stationary tones,SNR18 and one pink-noise law restrict transfer. Multiple calibration replicates,broader controls and envelope/onset mismatch remain necessary. No production adoption,stem-separation claim,real-sensor claim or O3 access is justified. Current results are saved locally for review;the earlier checkpoint is already on development.

Run:`results/second_tone_admission/20261128T174633Z_b1a16460`. Reproduce with the archived driver/Fitter/generator at recorded revision and fixed sources;run experiments/verify_second_tone_admission.py on this folder. Full parameters/hashes/results preserve unsuccessful and false claims. No discarded case or threshold retuning.

![Controls](../results/second_tone_admission/20261128T174633Z_b1a16460/second_tone_controls.png)

![Pairs](../results/second_tone_admission/20261128T174633Z_b1a16460/second_tone_pair_results.png)


## Post-run interpretation (no method change)

The fixed rule admitted 81/108 correct pairs and no wrong pairs on these two-tone inputs; 27/108 received no two-tone claim. Before admission, 97/108 fits had both frequencies within 0.5 Hz. Thus 16 accurate fits were rejected by the conservative cutoff, while all 11 inaccurate fits were also rejected. This is a sensitivity-versus-false-claim trade-off observed on this particular fixed synthetic matrix, not proof that all wrong pairs will be rejected.

Amplitude imbalance is the clearest descriptive limitation here: equal-amplitude pairs 36/36 correct admitted, ratio 0.5 pairs 35/36, ratio 0.25 pairs 10/36. Twenty-six of the 27 refusals occur in the ratio 0.25 group. The three spacing groups each yielded 27/36 correct admitted; this does not demonstrate spacing invariance, especially with only two replicates per full stratum. Phase and grid-offset tables remain visible rather than being pooled away.

The one false negative-control claim is evaluation_one_021: true single tone 98.5 Hz, fitted pair 98.531894/189.806982 Hz, gain 13.285027, just above the frozen 12.920855 cutoff. The fit is numerically well-conditioned (condition 1.3683), so numerical convergence/conditioning does not certify that the second component exists. No new veto or threshold was added to remove this case.

Negative-control uncertainty remains large: noise 0/80, exact 95% interval 0..4.506%; single tone 1/80, interval 0.0316..6.769%. Neither establishes a conditional realized 1% rate. We have one calibration replicate under one noise law, known onset and exact envelope. No same-new-record comparison against the earlier spectral method was performed; these results do not establish superiority over it.

Next decision: preserve the cutoff and all failures. A bounded follow-up can test mismatch between the supplied envelope and the actual waveform, or replicate calibration on new streams, with fresh evaluation and a separate preregistration. Do not lower this threshold to rescue the weak-tone group. Production BSD remains unchanged; no onset localization or source waveform recovery has been demonstrated.
