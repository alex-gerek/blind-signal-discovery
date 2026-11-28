"""Summarize all three calibrations and paired evaluation without selecting a winner."""
import os
os.environ.update(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1")
import sys,json,gzip,csv,itertools,collections
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]
def save(p,x):p.write_text(json.dumps(x,indent=2,allow_nan=False)+"\n",encoding="utf-8")
def table(p,rows):
    if not rows:p.write_text("",encoding="utf-8");return
    with p.open("w",newline="",encoding="utf-8") as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def main(out):
    out=out.resolve();rows=json.loads(gzip.decompress((out/"records.json.gz").read_bytes()));frozen=json.loads((out/"frozen_thresholds.json").read_text(encoding="utf-8"));v=json.loads((out/"verification.json").read_text(encoding="utf-8"));manifest=json.loads((out/"manifest.json").read_text(encoding="utf-8"));old=json.loads((out/"historical_threshold.json").read_text(encoding="utf-8"))
    evaluation=[r for r in rows if r["partition"]=="evaluation"];pos=[r for r in evaluation if r["kind"]=="two"];D={r["id"]:r["decisions"] for r in json.loads((out/"decisions.json").read_text(encoding="utf-8"))};rules=["T0","R1","R2","R3"];repeats=rules[1:];T=frozen["thresholds"]
    per_rule={};factor=[];strata=[]
    for rep in rules:
        c=collections.Counter(D[r["id"]][rep]["outcome"] for r in pos)
        per_rule[rep]={"T":T[rep],"controls":v["controls"][rep],"positive_n":len(pos),**{k:c[k] for k in ["correct_pair","wrong_pair","no_claim","unavailable"]},"accurate_frequency_fit_before_admission":sum(bool(D[r["id"]][rep]["frequency_fit_accurate_before_admission"]) for r in pos)}
        for name in ["gap","ratio","phase","offset"]:
            for value in sorted({r["generation_parameters"][name] for r in pos}):
                a=[r for r in pos if r["generation_parameters"][name]==value];c=collections.Counter(D[r["id"]][rep]["outcome"] for r in a)
                factor.append({"rule":rep,"factor":name,"value":value,"n":len(a),**{k:c[k] for k in ["correct_pair","wrong_pair","no_claim","unavailable"]}})
        for gap,ratio,phase,offset in itertools.product([1.,2.,4.],[1.,.5,.25],[0.,float(np.pi/2),float(np.pi)],[0.,.5]):
            a=[r for r in pos if all(r["generation_parameters"][k]==value for k,value in [("gap",gap),("ratio",ratio),("phase",phase),("offset",offset)])];assert len(a)==2
            c=collections.Counter(D[r["id"]][rep]["outcome"] for r in a);strata.append({"rule":rep,"gap":gap,"ratio":ratio,"phase":phase,"offset":offset,"n":len(a),**{k:c[k] for k in ["correct_pair","wrong_pair","no_claim","unavailable"]}})
    paired={};vs0={};decision_rows=[];different=[]
    for kind in ["noise","one","two"]:
        a=[r for r in evaluation if r["kind"]==kind]
        paired[kind]={"n":len(a),"disagree_new_three":sum(len({D[r["id"]][rep]["claim"] for rep in repeats})>1 for r in a),"disagree_including_T0":sum(len({D[r["id"]][rep]["claim"] for rep in rules})>1 for r in a)}
        for rep in repeats:vs0[rep+"_vs_T0_"+kind]=sum(D[r["id"]][rep]["claim"]!=D[r["id"]]["T0"]["claim"] for r in a)
    for r in evaluation:
        fit=r.get("fit");meta=r["truth_metadata"];q={"id":r["id"],"kind":r["kind"],"score":fit["gain_Q1_minus_Q2"] if fit else None,"fitted_frequencies":json.dumps(fit["M2_frequencies"]) if fit else None,"true_f1":meta["f1"],"true_f2":meta["f2"],"available":r["available"]}
        for rep in rules:q[rep+"_claim"]=D[r["id"]][rep]["claim"];q[rep+"_outcome"]=D[r["id"]][rep]["outcome"]
        decision_rows.append(q)
        if len({D[r["id"]][rep]["claim"] for rep in rules})>1:different.append(q.copy())
    for name,a in [("factor_results.csv",factor),("full_stratum_results.csv",strata),("evaluation_decisions.csv",decision_rows),("paired_disagreements.csv",different)]:table(out/name,a)
    A=np.array([T[r] for r in repeats]);starts=[s for r in rows if "fit" in r for s in r["fit"]["starts"]]
    summary={"new_thresholds":{"min":float(A.min()),"median":float(np.median(A)),"max":float(A.max()),"mean":float(A.mean()),"sample_sd":float(A.std(ddof=1)),"range":float(np.ptp(A))},"per_rule":per_rule,"paired_disagreement_counts":paired,"disagreements_vs_T0":vs0,"shared_evaluation_n":len(evaluation),"new_records":len(rows),"optimizer_starts":len(starts),"nonconverged_starts":sum(not s["success"] for s in starts),"unreliable_start_conditions":sum(s["condition"]>1e8 for s in starts),"unavailable_records":sum(not r["available"] for r in rows),"runtime_wall_seconds":manifest["total_wall_seconds"],"worker_records":dict(collections.Counter(r["worker_pid"] for r in rows)),"factor_results":factor}
    save(out/"summary.json",summary)
    x=np.arange(4);noise=[old["class_thresholds"]["noise"]]+[frozen["class_thresholds"][r]["noise"] for r in repeats];one=[old["class_thresholds"]["one"]]+[frozen["class_thresholds"][r]["one"] for r in repeats]
    fig,axes=plt.subplots(1,2,figsize=(12,4.8),layout="constrained")
    axes[0].bar(x-.16,noise,.32,color="#999999",label="99 noise maximum");axes[0].bar(x+.16,one,.32,color="#0072b2",label="99 single-tone maximum");axes[0].plot(x,[T[r] for r in rules],"ko",label="Final=max of both")
    for i,r in enumerate(rules):axes[0].text(i,T[r]+.35,f"{T[r]:.3f}",ha="center",fontsize=9)
    axes[0].set_xticks(x,["T0 historical","R1 new","R2 new","R3 new"]);axes[0].set_ylim(0,max(T.values())*1.30);axes[0].set_ylabel("Gain cutoff (weighted energy)");axes[0].set_title("Independent calibration samples");axes[0].legend(fontsize=8)
    bottom=np.zeros(4)
    for key,label,color in [("correct_pair","Correct pair","#0072b2"),("wrong_pair","Wrong pair","#d55e00"),("no_claim","No claim","#cccccc"),("unavailable","Unavailable","#cc79a7")]:
        ys=[per_rule[r][key] for r in rules];axes[1].bar(x,ys,bottom=bottom,label=label,color=color)
        for i,n in enumerate(ys):
            if n:axes[1].text(i,bottom[i]+n/2,str(n),ha="center",va="center",color="white" if key=="correct_pair" else "black")
        bottom+=ys
    axes[1].set_xticks(x,rules);axes[1].set_ylim(0,125);axes[1].set_ylabel("Outcomes /108 SAME fresh two-tone inputs");axes[1].set_title("Paired comparison:four rules,one evaluation");axes[1].legend(fontsize=8,loc="upper left",ncol=2)
    fig.suptitle("Threshold-sample variation;fixed fitting,PSD and known envelope/onset",fontsize=11);fig.savefig(out/"calibration_thresholds_and_recovery.png",dpi=165);plt.close(fig)
    fig,axes=plt.subplots(1,2,figsize=(11.5,4.6),layout="constrained")
    for ax,kind in zip(axes,["noise","one"]):
        for i,rep in enumerate(rules):
            q=v["controls"][rep][kind];n=q["available"];rate=q["false"]/n;lo,hi=q["exact95_CI_available"];ax.errorbar(i,100*rate,yerr=[[100*(rate-lo)],[100*(hi-rate)]],fmt="o",color="#0072b2",capsize=5);ax.text(i,100*hi+.15,f'{q["false"]}/{n}',ha="center",fontsize=9)
        ax.axhline(1,color="#d55e00",ls="--",label="Nominal marginal rank budget1%");ax.set_xticks(x,rules);ax.set_ylim(0,max(8,100*max(v["controls"][r][kind]["exact95_CI_available"][1] for r in rules)+1));ax.set_ylabel("False two-tone claims (%) /exact95%CI");ax.set_title("SAME80fresh "+("noise" if kind=="noise" else "single-tone")+" records");ax.legend(fontsize=8)
    fig.suptitle("Repeated use of controls is NOT n320;no realized1%risk certification",fontsize=11);fig.savefig(out/"shared_control_false_claims.png",dpi=165);plt.close(fig)
    md="| Rule | Noise max | Single max | Final T | Noise false/80 | Single false/80 | Correct/108 | Wrong | No claim |\n|---|---:|---:|---:|---:|---:|---:|---:|---:|\n"
    for i,rep in enumerate(rules):
        q=per_rule[rep];md+=f'| {rep} | {noise[i]:.6f} | {one[i]:.6f} | {T[rep]:.6f} | {q["controls"]["noise"]["false"]} | {q["controls"]["one"]["false"]} | {q["correct_pair"]} | {q["wrong_pair"]} | {q["no_claim"]} |\n'
    intervals="| Rule | Control | False/available | Exact95%CI | Unavailable |\n|---|---|---:|---|---:|\n"
    for rep in rules:
        for kind,q in v["controls"][rep].items():
            lo,hi=q["exact95_CI_available"];intervals+=f'| {rep} | {kind} | {q["false"]}/{q["available"]} | {100*lo:.3f}%..{100*hi:.3f}% | {q["unavailable"]} |\n'
    factor_md="| Factor | Value | n per rule | T0 correct | R1 correct | R2 correct | R3 correct |\n|---|---:|---:|---:|---:|---:|---:|\n"
    for a in [r for r in factor if r["rule"]=="T0"]:
        m=[next(r for r in factor if r["rule"]==rep and r["factor"]==a["factor"] and r["value"]==a["value"]) for rep in rules];factor_md+="| "+" | ".join(str(z) for z in [a["factor"],a["value"],a["n"],*[r["correct_pair"] for r in m]])+" |\n"
    report=f"""# Three independent second-tone calibrations —28 November2026

## Question and fixed scope

BSD-28 had one calibration. This study measures calibration SAMPLE variation with the EXACT Fitter,availability rule,PSD,search,known onset/envelope and root-energy SNR18 held fixed. Frequencies are unknown to fitting. Three new independent sets each contain99noise+99single-tone records. This is conditional on one fixed284-record PSD and one pink-noise law,not a test of PSD uncertainty,noise drift,real sensors or unknown envelopes.

All three new cutoffs were frozen before generating one COMMON fresh evaluation:80noise+80single+108two. Each waveform was fit ONCE,then four thresholds were applied:three new ones and historical T0. Results are paired,not independent evaluation replications. No best repeat or combined cutoff was selected.

## Thresholds and shared evaluation

{md}
Among THREE NEW cutoffs:min={A.min():.6f},median={np.median(A):.6f},max={A.max():.6f},range={np.ptp(A):.6f},sample SD={A.std(ddof=1):.6f}. Only three samples cannot characterize long-run stability or tails. T0 here uses NEW evaluation;do not confuse its row with historical81/108 on different inputs.

A correct claim requires strict gain>T and BOTH DISTINCT estimates within0.5Hz inclusive one-to-one. Wrong pairs,refusals and unavailability remain visible. The frequency estimates themselves do not change across thresholds. Full parameter strata are saved.

{factor_md}
Marginal rows overlap. Full gap/ratio/phase/grid groups have only two records each;descriptive,not precise sensitivity estimates. A refusal does not establish absence of a second tone.

## False claims and paired disagreements

{intervals}
The maximum99 rank argument gives a nominal marginal1%budget under the exact exchangeable null law. It is NOT a guarantee conditional on a realized cutoff. These n80controls cannot certify a1%upper bound. Applying four thresholds to the SAME records does NOT create n320exposure or independent pooled intervals. No threshold was chosen by its held-out outcome.

Paired disagreements among the three new cutoffs (full CSV includes T0 comparison):

{json.dumps(paired,indent=2)}

paired_disagreements.csv lists changing decisions,scores,frequencies and truths. summary.json records differences versus T0. Higher-threshold claims were verified to be subsets of lower-threshold claims. Differences on these shared records are caused by the thresholds,not refitting.

## Checks and runtime

Independent verification regenerated862new waveforms and284PSD backgrounds,checked{v['selected_model_objective_checks']}selected model objectives/normal equations,{v['paired_decision_checks']}paired decisions,all cutoffs,split chronology and disjointness from{v['prior_input_hashes_checked']}prior input hashes. Maximum relative normal-equation residual={v['max_relative_normal_equation_residual']:.3g}. Two smoke preflight inputs reproduced archived fits. Predecessor and production hashes unchanged. Numerical checks do not prove global optimization or scientific validity.

All{len(starts)}optimizer starts retained;{summary['nonconverged_starts']}nonconverged,{summary['unreliable_start_conditions']}condition>1e8;selected unavailable records={summary['unavailable_records']}. No case replacement or outcome-driven retry. Wall runtime={manifest['total_wall_seconds']:.2f}s,two worker processes with one numerical thread each. Actual records by PID:{summary['worker_records']}. Per-model times and worker preparation are preserved;not a speed benchmark against serial history. Timing error is not estimated because onset/envelope are given.

The report-writer creation initially failed due to nested Python quote delimiters BEFORE writing/running any report script. Logged in report_writer_error.txt;corrected without touching scientific computation. Final plots require visual inspection,recorded separately.

## Limits and next decision

Three recalibrations and one shared evaluation expose sample dependence,not a calibrated population risk or robustness to other data laws. PSD uncertainty,envelope mismatch,unknown timing,real-data transfer and source recovery remain open. Do not tune a lower threshold on these misses or select a favorable repeat. Preserve all outcomes;any follow-up requires a new protocol and fresh evaluation. No production adoption,stem separation,O3,commit/push,main merge,release or Zenodo action. Results local for review.

Run:`{out.relative_to(ROOT).as_posix()}`. Archive contains exact protocol/driver/dependencies,streams/parameters,all costs/coefficients/starts,input hashes and timestamps. Regenerate numerical checks with experiments/verify_second_tone_calibration_replication.py and this run path. Intentional new scientific repeats need fresh run folders and records.
"""
    (out/"report.md").write_text(report,encoding="utf-8")
    (ROOT/"docs/SECOND_TONE_CALIBRATION_REPLICATION_FINDINGS_2026-11-28.md").write_text(report+"\n![Thresholds](../"+out.relative_to(ROOT).as_posix()+"/calibration_thresholds_and_recovery.png)\n\n![Controls](../"+out.relative_to(ROOT).as_posix()+"/shared_control_false_claims.png)\n",encoding="utf-8")
    print(json.dumps({"new_thresholds":summary["new_thresholds"],"per_rule":per_rule,"paired_disagreements":paired,"nonconverged_starts":summary["nonconverged_starts"],"unavailable":summary["unavailable_records"]}))
if __name__=="__main__":main(Path(sys.argv[1]))
