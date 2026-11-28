# Three second-tone calibration repeats

Run20261128T182920Z_8651376b is complete. Read report.md and post_run_interpretation.md. frozen_thresholds.json was written after all594calibration records and BEFORE generating268fresh evaluation records. Evaluation is shared by all four rules,not repeated independent exposure.

From repository root,verify without refitting:

    python experiments/verify_second_tone_calibration_replication.py results/second_tone_calibration_replication/20261128T182920Z_8651376b

Intentional fresh scientific repetition:

    python experiments/run_second_tone_calibration_replication.py

The latter creates a NEW folder;do not overwrite or call another result an untouched test after tuning. The archived driver must retain its repository-root placement under experiments for direct re-execution. Exact Fitter/generator/admission-rule sources,PSD weights,background hashes,source hashes and production source snapshot are retained here. records.json.gz and records.jsonl preserve all862identical records;calibration.json.gz is the pre-threshold subset. Regenerate raw samples exactly using archived generator.make(stream,index,kind,generation_parameters) with recorded compatible dependency versions;BSD package imports require the recorded src files on the import path. No waveform cache is required for verification.

Two archived smoke preflight inputs are separate from scientific862records. Worker fixtures/runtime files record preparation and numerical-thread settings. All optimizer starts/errors/statuses are in records,including23nonconverged starts. The verifier checks selected model costs,not every start's cost or global optimality. All selected decisions were available;none replaced.

summary.json/evaluation_decisions.csv/factor_results.csv/full_stratum_results.csv preserve every rule and full matrix. paired_disagreements.csv and wrong_pair_diagnostics.json retain changing and wrong decisions. No threshold or method was chosen by outcome. report_writer_error.txt records a source-writing quote-delimiter error before report execution;first render artifacts are preserved before cosmetic legend correction. Final plots visually inspected.

No production detector,app,O3,main merge,release,Zenodo,commit or push was changed during this stage. These new results are local pending owner review. Prior experiment outputs retain their hashes.
