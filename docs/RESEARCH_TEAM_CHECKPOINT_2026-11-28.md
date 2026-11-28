# Research-team checkpoint - 28 November 2026

Status checked at 18:52 UTC. Repository: D:/blind-signal-discovery. The [existing research table](what_is_known.md) now has one row per BSD-01..29, with findings, limitations and report/result links. This is a documentation checkpoint, not a new experiment.

## Publication update - 19:00 UTC

Owner authorized staging,commit and push. Research commit **[31a95de](https://github.com/alex-gerek/blind-signal-discovery/commit/31a95de6f277f57ac0a9986ec2159b03126f931a)** is verified on remote `development/v0.3`. It archives BSD-28/29 protocols,reports,six scripts,all88result-folder files (including four previously ignored PSD copies),the research table and this checkpoint. The publication-status follow-up is documentation only;scientific results and thresholds remain byte-identical.

The pre-publication inventory below is retained as history and is superseded for those research files. After publication,only unrelated test cleanup/helpers/new test and article drafts remain outside these commits. A later documentation confirmation can advance the branch head beyond the pinned research commit. No main merge,release,Zenodo or O3 action.

## What the evidence supports

- An anomaly, an estimated frequency pair and recovered source waveforms are different claims. BSD nominates unusual structures without exact waveform templates; it does not identify physical causes or separate music stems.
- Selected real-data controls recovered GW150914 in H1/L1. For GW170814, near-reference L1 crossed threshold while H1/V1 did not. These are known-event controls, not discoveries or population sensitivity estimates ([GW150914](GW150914_REAL_DATA_CONTROL_2026-11-26.md), [GW170814](GW170814_MISS_DIAGNOSIS_2026-11-27.md)).
- In the matched 2 Hz study, all 216 variants were anomalies, but W1+peaks produced only 24 correct pairs from 29 claims. Averaging, gates, phase, grid and amplitude affect estimates. Wrong pairs can persist through overlapping frames (BSD-23..26).
- Raw-waveform fitting estimated both frequencies within 0.1 Hz in 4/5 known two-tone smoke examples. Extra terms also fitted noise: this was not tone-count validation (BSD-27).
- Independent admission calibration then gave 81 correct / 0 wrong / 27 refused pairs out of 108 new two-tone records; noise 0/80 false, single tone 1/80 false (BSD-28). The waveform studies assume exact known onset/envelope, stationary tones, linear root-energy SNR 18 and one fixed pink-noise PSD.

## Three independent recalibrations

Each calibration used 99 noise + 99 single-tone records. All thresholds were frozen before one shared new evaluation. Each evaluation waveform was fitted once.

| Rule | Threshold | Correct /108 | Wrong | Refused |
|---|---:|---:|---:|---:|
| Historical T0 on NEW data | 12.920855 | 77 | 1 | 30 |
| R1 | 11.271455 | 86 | 4 | 18 |
| R2 | 12.830058 | 77 | 1 | 30 |
| R3 | 12.347512 | 79 | 3 | 26 |

Twelve decisions depend on calibration. R1 adds nine correct and three wrong claims versus R2/T0; it is not a demonstrated improvement. Every rule gives 0/80 noise and 0/80 single-tone false claims on these same controls. Repeated use is not additional exposure; the exact 95% upper bound is 4.506%, not certified 1% control. Historical 81/0/27 and new T0=77/1/30 use different inputs.

All cutoffs admit a stable error: true 98/99 Hz becomes 98.46265/98.46273 Hz, with large cancelling fitted terms. Numerical convergence does not establish identifiable frequencies or recovered sources. [Replication report](SECOND_TONE_CALIBRATION_REPLICATION_FINDINGS_2026-11-28.md); [counterexamples](../results/second_tone_calibration_replication/20261128T182920Z_8651376b/wrong_pair_diagnostics.json).

## Open questions and possible next steps

1. Preregister near-coalescence identifiability controls, including one-tone/noise controls and fresh evaluation. Do not invent a veto to rescue the inspected 98/99 case.
2. Test envelope/onset mismatch, then unknown timing and boundary placement. Current results assume the exact envelope.
3. Vary PSD estimation and noise regimes separately; broaden negative exposure. Three repeats conditional on one PSD cannot certify rare-error control.
4. Keep L09 adaptive contamination and L10 shifted-Union mismatch open. No universal background lifetime, real-sensor error guarantee or source reconstruction is established.

Inspected evaluation is now development evidence for follow-up design. No best repeat was selected. The saved 466/862 input regenerations and 932/1,724 model checks verify implementation and provenance, not scientific correctness.

## Pre-publication snapshot at 18:52 UTC (superseded above)

- **Verified on GitHub development:** local HEAD and live `development/v0.3` both `f45537efe6ecf8191fb89bf8f250c45ebc147d48`. BSD-23/24 are in `4f6f3a8`; BSD-25/26/27 in `f45537e`. Smoke inputs (eight NPZ files) and PSD weights are tracked. Older large trace maps remain local despite pushed reports; see [preservation instructions](RESEARCH_CHECKPOINT_2026-11-27.md).
- **Main differs:** live head `5e19ae4e6fb9ea177738fa4bae8310c11a2633e6` lacks the checked knowledge-map/waveform/admission paths. Development publication does not imply a main merge, deployment, release or Zenodo update.
- **Local only on D:** BSD-28/29 reports, protocols, six run/verify/report scripts and [admission results](../results/second_tone_admission/) / [replication results](../results/second_tone_calibration_replication/20261128T182920Z_8651376b/). Runs are `20261128T174633Z_b1a16460` and `20261128T182920Z_8651376b`; two zero-input initialization failures are also retained. The two study directories contain 88 files, including four ignored PSD-weight copies. Ordinary `git status` omits those copies; originals are tracked in the smoke study. Manifest `source_commit` means execution base, not that new results were committed.
- **Documentation uncommitted:** this checkpoint, `what_is_known.md` and appended `RESEARCH_HISTORY.md` updates.
- **Unrelated work preserved:** three modified input/browser tests, untracked `tests/helpers/`, `tests/test_workstation_script_source.js` and `docs/articles/`. They are outside this documentation update.

Only documentation changed here. Detector, app, thresholds, protocols and artifacts are unchanged. No O3 access, staging, commit, push or publication.
