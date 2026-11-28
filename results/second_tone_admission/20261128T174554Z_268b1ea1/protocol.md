# Second-tone admission: independently calibrated exploratory control

Preregistered 28 November 2026, after waveform smoke commit f45537e. Owner requests calibration and new records. BSD-27 is development evidence only. Hypothesis: weighted waveform fit improvement Q1-Q2 may distinguish a second tone from noise-fitting, but weak/close/unequal components may remain undetectable or inaccurate. No production adoption, O3 access, main merge, release or Zenodo operation. New results remain local for review; previous stage was explicitly committed/pushed.

## Fixed method and information

Use the EXACT Fitter implementation from experiments/run_waveform_model_smoke.py at f45537e (archive and hash). No frequency supplied to fitting. The raw record, fixed independent PSD weights and common known one-second Tukey(alpha0.15) envelope on samples1280:2304 are its only signal information. Four-second records,1024Hz; search20..450Hz. Shared offset; 0.5Hz initializer grid, continuous 1/2-tone variable projection, at most18 fixed multi-start optimizations, unchanged tolerances/max evaluations. No tuning from smoke success/failure frequencies and no narrower allowed gap. PSD reuses the independently verified284 background records; no foreground/control-based noise weighting.

Score S=Q1-Q2. A numerical result is available only if the selected optimization converged, costs/coefficients are finite, nested loss check passes, design condition <=1e8 and estimates are not exactly duplicated. Failed/unavailable records remain visible; do not replace them. Calibration must complete99 available records per null class, otherwise STOP before threshold freezing/evaluation (save failures). This avoids improvising missing-score treatment. Negative gains within numerical tolerance may remain as recorded; no clipping changes ranking.

## Seed separation and sample sizes

Use the unchanged archived old.make generator with separate SeedSequence streams:

| Partition | Kind | Stream | Count | Parameters |
|---|---|---:|---:|---|
| Calibration | noise |44101|99| No injection |
| Calibration | one tone |44102|99| Resultant root-energy SNR18; onset1.25s; random even carrier80..178 plus random0/0.5Hz offset; random global phase |
| Evaluation | noise |44201|80| Same law as corresponding calibration |
| Evaluation | one tone |44202|80| Same law as corresponding calibration |
| Evaluation | two tones |44203|108| Cartesian:gap1/2/4Hz x amplitude ratio1/0.5/0.25 x relative phase0/pi/2/pi x offset0/0.5Hz x2independent replicates; resultant root-energy SNR18,onset1.25s |

All streams are distinct from prior PSD/smoke studies. Original make(seed,index,kind,params) draws independent pink-colored noise,random base carrier and global phase. All use exact historical Tukey support. Source generator/hash and complete metadata saved. Calibration/evaluation may share the declared data law,never records/noise arrays. Hash uniqueness checked across all466new records. Two-tone labels are used for generation and afterward evaluation only,never as optimizer/initializer inputs. No evaluation record is generated,fit or inspected until the calibration threshold JSON is written with frozen method/protocol hashes. Never regenerate/retune after seeing evaluation.

## Frozen threshold and decisions

Nominal null budget alpha=0.01 for each specified null law. Compute the one-sided split-rank cutoff separately on99noise and99single-tone scores: k=ceil((99+1)*(1-alpha))=99, hence the maximum in each class. Final T=max(T_noise,T_one). Claim two tones iff available and S>T (strict;ties do not claim). No extra amplitude/gap/location gates. Evaluating BOTH null classes with the same conservative threshold avoids assuming a noise-only threshold controls single-tone splitting. Neither AIC/BIC nor an improvised chi-square reference is added.

Under exchangeable independent draws of a null class with fixed fitting/PSD, exceeding its99-sample maximum has marginal probability <=1/100. Taking the larger threshold cannot increase it. This is a marginal rank argument under the exact synthetic law, NOT a guarantee conditional on this realized threshold, real-data control, or validity under nuisance/envelope/noise changes. No population-wide claim from a single calibration replicate. The tiny evaluation exposure cannot establish a1%upper bound; exact95%binomial intervals are reported,not compared selectively after results.

## Evaluation and success definitions

Noise/one-tone: any two-tone claim is false, irrespective of proximity to an actual carrier. Report false/total,available/total,abstentions and exact two-sided95%Clopper-Pearson intervals among available decisions,plus worst-case count including unavailable cases. With0/80, the two-sided95%upper bound is about4.51%,not1%.

Two tones: a correct pair requires a two-tone claim AND a bijection between two DISTINCT finite estimates and the two true frequencies with both errors <=0.5Hz inclusive. Match sorted pairs for this two-element case. Do not count duplicated estimates twice; identical estimates fail availability. Save both full errors and actual estimates even on misses. Classify:correct claimed pair;wrong claimed pair;available no claim;unavailable. Wrong pair claims are not successes even if one carrier is accurate. Also report unconditional frequency-fit accuracy before admission descriptively, so a conservative threshold cannot conceal poor estimation. Report outcomes by gap,amplitude ratio,relative phase and grid offset, with counts;two replicates per full stratum are illustrative,not precise rates. All examples are noise independent,not shifted copies.

No anomaly threshold or baseline BSD decision is applied: this is standalone conditional tone-count/frequency inference. No reconstructed source waveform or music separation claim. Timing error remains NOT ESTIMATED because onset/duration/envelope are known. Edge/onset/envelope mismatch and unknown timing are outside this fixed experiment and require a new protocol.

## Checks, runtime, preservation and stop

Run fixed-design smoke fixtures first. Save calibration before threshold,threshold before evaluation. Record UTC timestamps,code revision,source/protocol/PSD hashes,all optimizer starts/statuses,frequencies,coefficients,costs,input hashes and timing. Log progress per10records,write each record incrementally,stop after466totalrecords. Save fresh unique UTC/UUID folder; original waveform/predictions may be a reproducible ignored cache with hashes and exact generator dependency/command retained. Store source generator/Fitter snapshots,weights and complete parameter ledger,so current dirty files are not required for regeneration. No hidden data exclusions or extra starts. Numerical errors/interruptions retained; no continuation with an altered method in the same run.

Independent verifier regenerates all466waveforms and hashes; recomputes PSD provenance,threshold order statistics,strict decisions,matching,all selected model predictions/costs/normal equations and exact intervals. Check archived production/source and predecessor artifact hashes. Numerical verification is not proof of the noise law,global optimization or scientific validity. Runtime:shared grid preparation plus M1/M2 per record,total wall time and failures;one numerical thread. No scientific tuning after evaluation; decide next action only after reporting all outcomes.
