"""Describe the frozen second-tone experiment without post-hoc tuning."""
import os
os.environ.update(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1")
import sys,json,gzip,csv,collections,itertools
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]
def save(p,x):p.write_text(json.dumps(x,indent=2,allow_nan=False)+"\n",encoding="utf-8")
def main(out):
    out=out.resolve();rows=json.loads(gzip.decompress((out/"records.json.gz").read_bytes()));threshold=json.loads((out/"frozen_threshold.json").read_text(encoding="utf-8"));manifest=json.loads((out/"manifest.json").read_text(encoding="utf-8"));verified=json.loads((out/"verification.json").read_text(encoding="utf-8"))
    evaluation=[r for r in rows if r["partition"]=="evaluation"];positive=[r for r in evaluation if r["kind"]=="two"]
    outcomes=dict(collections.Counter(r["evaluation"]["outcome"] for r in positive));before=sum(r["evaluation"]["frequency_fit_accurate_before_admission"] for r in positive)
    group_rows=[]
    for factor in ["gap","ratio","phase","offset"]:
        for value in sorted(set(r["generation_parameters"][factor] for r in positive)):
            a=[r for r in positive if r["generation_parameters"][factor]==value];c=collections.Counter(r["evaluation"]["outcome"] for r in a)
            group_rows.append({"factor":factor,"value":value,"n":len(a),"correct_pair":c["correct_pair"],"wrong_pair":c["wrong_pair"],"no_claim":c["no_claim"],"unavailable":c["unavailable"],"accurate_fit_before_admission":sum(r["evaluation"]["frequency_fit_accurate_before_admission"] for r in a)})
    strata=[]
    for gap,ratio,phase,offset in itertools.product([1.,2.,4.],[1.,.5,.25],[0.,float(np.pi/2),float(np.pi)],[0.,.5]):
        a=[r for r in positive if all(r["generation_parameters"][k]==v for k,v in [("gap",gap),("ratio",ratio),("phase",phase),("offset",offset)])];assert len(a)==2
        c=collections.Counter(r["evaluation"]["outcome"] for r in a);strata.append({"gap":gap,"ratio":ratio,"phase":phase,"offset":offset,"n":len(a),**{k:c[k] for k in ["correct_pair","wrong_pair","no_claim","unavailable"]}})
    for filename,rr in [("factor_results.csv",group_rows),("full_stratum_results.csv",strata)]:
        with (out/filename).open("w",encoding="utf-8",newline="") as f:w=csv.DictWriter(f,fieldnames=list(rr[0]));w.writeheader();w.writerows(rr)
    table_rows=[]
    for r in evaluation:
        table_rows.append({"id":r["id"],"kind":r["kind"],"available":r["available"],"score":r["fit"]["gain_Q1_minus_Q2"],"fitted_f1":r["fit"]["M2_frequencies"][0],"fitted_f2":r["fit"]["M2_frequencies"][1],"true_f1":r["truth_metadata"]["f1"],"true_f2":r["truth_metadata"]["f2"],"outcome":r["evaluation"]["outcome"],"errors_hz":json.dumps(r["evaluation"]["errors_hz"])})
    with (out/"evaluation_decisions.csv").open("w",encoding="utf-8",newline="") as f:w=csv.DictWriter(f,fieldnames=list(table_rows[0]));w.writeheader();w.writerows(table_rows)
    allstarts=[s for r in rows for s in r["fit"]["starts"]]
    summary={"threshold":threshold,"controls":verified["controls"],"positive_n":len(positive),"positive_outcomes":outcomes,"frequency_accurate_before_admission":before,"factor_results":group_rows,"full_strata":strata,"all_start_count":len(allstarts),"nonconverged_starts":sum(not s["success"] for s in allstarts),"unreliable_start_conditions":sum(s["condition"]>1e8 for s in allstarts),"records_at_selected_band_boundary":sum(any(abs(f-20)<1e-5 or abs(f-450)<1e-5 for f in r["fit"]["M2_frequencies"]) for r in rows),"unavailable_records":sum(not r["available"] for r in rows),"total_seconds":manifest["total_seconds"],"mean_fit_seconds":float(np.mean([r["fit"]["M1_seconds"]+r["fit"]["M2_seconds"] for r in rows]))}
    save(out/"summary.json",summary)
    fig,axes=plt.subplots(1,2,figsize=(11.5,4.8),layout="constrained")
    values=[];labels=[]
    for part,kind in [("calibration","noise"),("calibration","one"),("evaluation","noise"),("evaluation","one"),("evaluation","two")]:
        values.append([r["fit"]["gain_Q1_minus_Q2"] for r in rows if r["partition"]==part and r["kind"]==kind]);labels.append(("Cal" if part=="calibration" else "Eval")+" "+kind)
    axes[0].boxplot(values,tick_labels=labels,showfliers=True);axes[0].axhline(threshold["T"],color="#d55e00",ls="--",label=f'Frozen cutoff {threshold["T"]:.3f}');axes[0].set_ylabel("Gain Q1-Q2 (weighted energy)");axes[0].tick_params(axis="x",labelrotation=25);axes[0].legend(fontsize=8);axes[0].set_title("Threshold selected before evaluation")
    kinds=["noise","one"];rates=[verified["controls"][k]["false_rate_available"] for k in kinds];cis=[verified["controls"][k]["exact95_CI_available"] for k in kinds]
    axes[1].bar(kinds,[100*r for r in rates],color=["#777777","#0072b2"]);axes[1].errorbar(kinds,[100*r for r in rates],yerr=np.array([[100*(r-c[0]) for r,c in zip(rates,cis)],[100*(c[1]-r) for r,c in zip(rates,cis)]]),fmt="none",ecolor="black",capsize=5)
    axes[1].axhline(1,color="#d55e00",ls="--",label="Nominal rank budget1%");axes[1].set_ylabel("False two-tone claims (%) / exact95%CI");axes[1].set_ylim(0,max(7,100*max(c[1] for c in cis)+1))
    for i,k in enumerate(kinds):v=verified["controls"][k];axes[1].text(i,100*cis[i][1]+.2,f'{v["false"]}/{v["available"]}',ha="center")
    axes[1].set_title("Small independent controls: limited precision");axes[1].legend(fontsize=8)
    fig.suptitle("Known-envelope conditional model comparison; fixed Fitter and independent PSD",fontsize=11);fig.savefig(out/"second_tone_controls.png",dpi=165);plt.close(fig)
    fig,axes=plt.subplots(1,3,figsize=(12,4.3),layout="constrained")
    for ax,phase in zip(axes,[0.,float(np.pi/2),float(np.pi)]):
        image=np.zeros((3,3));texts={}
        for i,ratio in enumerate([1.,.5,.25]):
            for j,gap in enumerate([1.,2.,4.]):
                a=[r for r in positive if r["generation_parameters"]["gap"]==gap and r["generation_parameters"]["ratio"]==ratio and r["generation_parameters"]["phase"]==phase];c=collections.Counter(r["evaluation"]["outcome"] for r in a);image[i,j]=c["correct_pair"]/len(a);texts[i,j]=f'{c["correct_pair"]}/{len(a)} correct\n{c["wrong_pair"]} wrong'
        im=ax.imshow(image,cmap="Blues",vmin=0,vmax=1)
        for (i,j),text in texts.items():ax.text(j,i,text,ha="center",va="center",color="white" if image[i,j]>.6 else "black",fontsize=8)
        ax.set_xticks([0,1,2],[1,2,4]);ax.set_yticks([0,1,2],[1,.5,.25]);ax.set_xlabel("True spacing (Hz),evaluation only");ax.set_ylabel("Amplitude ratio");ax.set_title(f"Relative phase {phase/np.pi:g}pi")
    fig.colorbar(im,ax=axes.tolist(),label="Correct admitted pair fraction");fig.suptitle("Fresh two-tone records:SNR18,known onset/envelope; each cell4 independent records\nTwo grid offsets x2replicates; frequencies must BOTH match within0.5Hz",fontsize=10);fig.savefig(out/"second_tone_pair_results.png",dpi=165);plt.close(fig)
    control_lines=""
    for k,v in verified["controls"].items():
        lo,hi=v["exact95_CI_available"];control_lines+=f'| {k} | {v["false"]}/{v["available"]} | {100*lo:.2f}%..{100*hi:.2f}% | {v["unavailable"]} |\n'
    group_table="| Factor | Value | n | Correct claim | Wrong claim | No claim | Unavailable | Accurate fit before admission |\n|---|---:|---:|---:|---:|---:|---:|---:|\n"
    for r in group_rows:group_table+="| "+" | ".join(str(r[k]) for k in ["factor","value","n","correct_pair","wrong_pair","no_claim","unavailable","accurate_fit_before_admission"])+" |\n"
    report=f"""# Independently calibrated second-tone admission —28 November2026

## Question and fixed scope

Can weighted raw-waveform fit gain admit a genuine second tone without automatically splitting a single tone or fitting noise? This follows the eight known development examples (BSD-27),not a production BSD change. Method:Fitter frozen at f45537e,unknown frequencies20..450Hz and unknown amplitudes/phases,known common one-second Tukey envelope/onset inside4s records at1024Hz. The independent284-record PSD is unchanged. This is a conditional synthetic frequency-estimation experiment,not blind onset detection,real-data validation or source-waveform reconstruction.

## Calibration and frozen rule

Calibration used99noise and99single-tone records. Score S=Q1-Q2. Per-class strict rank cutoffs were noise={threshold['class_thresholds']['noise']:.6f},single={threshold['class_thresholds']['one']:.6f};final T={threshold['T']:.6f}. Claim two iff available AND S>T. The cutoff is each null-class maximum,then the larger of those maxima. Under independent exchangeable draws of each exact synthetic null law this gives a marginal rank budget <=1%,not a guarantee for the realized cutoff or changed data. No AIC/BIC shortcut or significance assumption was applied.

The threshold file was written before any of the268evaluation records were generated/fitted. Streams44101/44102calibration and44201/44202/44203evaluation are separate. All466new waveform hashes are unique. Held-out observations did not change the method,threshold,seeds or sample list.

## Independent negative controls

Any two-tone claim on noise or a single tone is false. Intervals are exact two-sided95%Clopper-Pearson among available decisions.

| Input | False/available | Exact95%interval | Unavailable |
|---|---:|---|---:|
{control_lines}
These small controls do not establish a1%upper bound. Reported false claims retain all their fitted frequencies in evaluation_decisions.csv. Unavailable records are not called successful negatives;verification.json also records worst-case counts including them.

## Two-tone evaluation

There are108independent examples:gap1/2/4Hz x ratio1/0.5/0.25 x relative phase0/pi/2/pi x grid offset0/0.5Hz x2replicates. All have combined root-energy SNR18 (linear,not dB or matched-filter SNR) and fresh noise/carriers/global phases. A correct claim requires TWO DISTINCT estimates,one-to-one errors both <=0.5Hz,AND passing the frozen admission threshold.

- Correct admitted pairs:{outcomes.get('correct_pair',0)}/108.
- Wrong admitted pairs:{outcomes.get('wrong_pair',0)}/108.
- Available with no two-tone claim:{outcomes.get('no_claim',0)}/108.
- Unavailable:{outcomes.get('unavailable',0)}/108.
- Both fitted frequencies accurate before admission:{before}/108(descriptive;includes estimates not admitted).

{group_table}
Marginal rows overlap by design and must not be pooled as independent observations. Full gap/ratio/phase/grid combinations (two records each) are in full_stratum_results.csv. Small strata describe examples;they do not establish stable sensitivity or a resolution limit. A wrong claimed pair remains an error even when one frequency is accurate. A rejected fit does not prove a second tone absent.

## Checks, implementation history and runtime

Independent verification regenerated466inputs and284PSD backgrounds;checked932selected model objectives/normal equations,split chronology,threshold maxima,strict decisions,frequency matching and original artifact/source hashes. Maximum relative normal-equation residual={verified['max_relative_normal_equation_residual']:.3g}. All{summary['all_start_count']}starts are retained;{summary['nonconverged_starts']}reported nonconvergence,{summary['unreliable_start_conditions']}had condition>1e8. Selected-record unavailability={summary['unavailable_records']};selected boundary cases={summary['records_at_selected_band_boundary']}. Convergence and numerical checks do not prove global optima or scientific validity.

Total driver runtime={manifest['total_seconds']:.2f}s;mean M1+M2 time={summary['mean_fit_seconds']:.3f}s per record;grid precompute={manifest['precompute_seconds']:.3f}s. One numerical thread;host/library/source hashes in manifest. Timing error is NOT estimated because timing/envelope are supplied.

Two preceding initialization attempts(20261128T174554Z_268b1ea1 and20261128T174615Z_c392a32a) failed to import bsd from the archived generator;zero calibration/evaluation records. The first repair command had a Python syntax error and an unintended repeated unchanged launch. Failed driver snapshots/manifests are retained. Adding the repository src import path fixed packaging only;Fitter/generator bytes and protocol were unchanged. Final run used a fresh directory.

## Interpretation and next decision

This bounded study tests the predeclared rule,not an invitation to lower its threshold after observing misses. Any next experiment needs a new record and fresh evaluation. The exact envelope,known onset,stationary tones,SNR18 and one pink-noise law restrict transfer. Multiple calibration replicates,broader controls and envelope/onset mismatch remain necessary. No production adoption,stem-separation claim,real-sensor claim or O3 access is justified. Current results are saved locally for review;the earlier checkpoint is already on development.

Run:`{out.relative_to(ROOT).as_posix()}`. Reproduce with the archived driver/Fitter/generator at recorded revision and fixed sources;run experiments/verify_second_tone_admission.py on this folder. Full parameters/hashes/results preserve unsuccessful and false claims. No discarded case or threshold retuning.
"""
    (out/"report.md").write_text(report,encoding="utf-8")
    (ROOT/"docs/SECOND_TONE_ADMISSION_FINDINGS_2026-11-28.md").write_text(report+"\n![Controls](../"+out.relative_to(ROOT).as_posix()+"/second_tone_controls.png)\n\n![Pairs](../"+out.relative_to(ROOT).as_posix()+"/second_tone_pair_results.png)\n",encoding="utf-8")
    print(json.dumps({k:summary[k] for k in ["controls","positive_outcomes","frequency_accurate_before_admission","nonconverged_starts","unavailable_records","total_seconds"]}))
if __name__=="__main__":main(Path(sys.argv[1]))
