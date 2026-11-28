# Second-tone admission research evidence

Run 20261128T174633Z_b1a16460 is complete. Read report.md, post_run_interpretation.md, verification.json and frozen_threshold.json. All 466 input waveforms can be regenerated exactly from records.json.gz stream/index/generation_parameters and the archived generator_dependency.py; source hashes and production_source_snapshot.zip preserve dependency provenance. No audio or reserved real data are included.

Numerical verification from the repository root:

    python experiments/verify_second_tone_admission.py results/second_tone_admission/20261128T174633Z_b1a16460

Fresh repetition (creates a NEW folder; do not overwrite or treat another repetition as untouched evaluation):

    python experiments/run_second_tone_admission.py

The preceding commit f45537e preserves the exact Fitter and PSD inputs. The current new driver, protocol, verifier and report are archived in this directory. At this step they are local pending owner review. To use the archived driver in a future checkout, keep its repository-root placement and the recorded source files/hashes; the generator's package imports require src on the Python import path. Source snapshot restoration, if needed, belongs in a separate temporary checkout, not over current production code.

records.jsonl is the incremental ledger; records.json.gz preserves the same complete records. calibration.json.gz was saved before frozen_threshold.json, and evaluation started afterward. evaluation_decisions.csv retains every frequency estimate, including the false single-tone split and all refusals. factor_results.csv and full_stratum_results.csv give the full matrix. The independent verifier regenerates inputs/PSD and checks selected model objectives/normal equations, not global optimizer optimality. All 8,329 optimizer starts are retained, including 12 nonconverged starts. No cases were unavailable or replaced.

Failed initialization attempts are separate sibling directories, with zero generated calibration/evaluation records. An invalid report-script draft is retained here as .py.txt; it is evidence of a corrected reporting error, not runnable scientific code. Both final plots were visually inspected. No production mathematics, O3, main merge, release or Zenodo action.
