"""Independent provenance, numerical and paired-decision verification."""
import os
os.environ.update(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1")
import sys,json,gzip,hashlib,importlib.util,itertools,collections
from pathlib import Path
from datetime import datetime
import numpy as np
from scipy import signal,stats
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/"src"));sys.dont_write_bytecode=True
PREV=ROOT/"results/second_tone_admission/20261128T174633Z_b1a16460"
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def key(x):return hashlib.sha256(np.asarray(x,dtype="<f8").tobytes()).hexdigest()
def save(p,x):p.write_text(json.dumps(x,indent=2,allow_nan=False)+"\n",encoding="utf-8")
def ci(k,n):return None if n==0 else [0. if k==0 else float(stats.beta.ppf(.025,k,n-k+1)),1. if k==n else float(stats.beta.ppf(.975,k+1,n-k))]
def readgz(p):return json.loads(gzip.decompress(p.read_bytes()))

def main(out):
    out=out.resolve();rows=readgz(out/"records.json.gz");log=[json.loads(s) for s in (out/"records.jsonl").read_text(encoding="utf-8").splitlines()];assert rows==log and len(rows)==862
    cal=readgz(out/"calibration.json.gz");assert rows[:594]==cal
    frozen=json.loads((out/"frozen_thresholds.json").read_text(encoding="utf-8"));assert sha(out/"calibration.json.gz")==frozen["calibration_sha256"] and frozen["evaluation_records_generated_at_freeze"]==0
    expected={}
    for rep,base in [("R1",461100),("R2",461200),("R3",461300)]:
        for kind,d in [("noise",1),("one",2)]:
            for i in range(99):expected[f"{rep}_{kind}_{i:03d}"]=("calibration",rep,kind,base+d,i,{"onset":1.25,"snr":18.})
    for kind,stream in [("noise",462001),("one",462002)]:
        for i in range(80):expected[f"evaluation_{kind}_{i:03d}"]=("evaluation",None,kind,stream,i,{"onset":1.25,"snr":18.})
    for i,(gap,ratio,phase,offset,replicate) in enumerate(itertools.product([1.,2.,4.],[1.,.5,.25],[0.,float(np.pi/2),float(np.pi)],[0.,.5],[0,1])):
        expected[f"evaluation_two_{i:03d}"]=("evaluation",None,"two",462003,i,{"onset":1.25,"snr":18.,"gap":gap,"ratio":ratio,"phase":phase,"offset":offset})
    assert set(expected)==set(r["id"] for r in rows)
    spec=importlib.util.spec_from_file_location("independent_frozen_generator",out/"generator_dependency.py");old=importlib.util.module_from_spec(spec);spec.loader.exec_module(old)
    assert sha(out/"fitter_dependency.py")==sha(PREV/"fitter_dependency.py")==frozen["fitter_sha256"]
    assert sha(out/"generator_dependency.py")==sha(PREV/"generator_dependency.py")
    with np.load(out/"background_weights.npz") as z:w=z["weights"].copy();stored=z["mean_welch_psd"].copy()
    assert sha(out/"background_weights.npz")==sha(PREV/"background_weights.npz")==frozen["weights_sha256"]
    bg=json.loads((out/"background_hashes.json").read_text(encoding="utf-8"));assert len(bg)==284;psds=[]
    for r in bg:
        x,_=old.make(40101,r["index"],"noise");assert key(x)==r["hash"]
        f,p=signal.welch(x,fs=1024,window="hann",nperseg=1024,noverlap=512,detrend="constant",scaling="density");psds.append(p)
    psd=np.mean(psds,axis=0);np.testing.assert_array_equal(psd,stored);med=np.median(psd[psd>0]);np.testing.assert_array_equal(w,np.sqrt(med/np.maximum(np.interp(np.fft.rfftfreq(4096,1/1024),f,psd),1e-6*med)))
    for path,h in json.loads((out/"source_sha256.json").read_text(encoding="utf-8")).items():assert sha(ROOT/path)==h,path
    prior=set(json.loads((out/"prior_input_hashes.json").read_text(encoding="utf-8")));actual_prior={r["input_hash"] for r in readgz(PREV/"records.json.gz")}
    smoke=ROOT/"results/waveform_model_smoke/20261128T153849Z_f9604231"
    actual_prior.update(r["input_hash"] for r in json.loads((smoke/"results.json").read_text(encoding="utf-8")));actual_prior.update(r["hash"] for r in bg);assert actual_prior==prior
    seen=set();models=0;maxnormal=0.;starts=0;frozen_time=datetime.fromisoformat(frozen["frozen_utc"])
    t=np.arange(4096)/1024;env=np.zeros(4096);env[1280:2304]=signal.windows.tukey(1024,.15)
    def whiten(a):return np.fft.irfft(np.fft.rfft(a-np.mean(a,axis=0),axis=0)*(w[:,None] if a.ndim==2 else w),n=4096,axis=0)
    available={}
    for row in rows:
        part,rep,kind,seed,i,params=expected[row["id"]]
        assert (row["partition"],row.get("repeat"),row["kind"],row["stream"],row["index"],row["generation_parameters"])==(part,rep,kind,seed,i,params)
        x,meta=old.make(seed,i,kind,params);h=key(x);assert meta==row["truth_metadata"] and h==row["input_hash"] and h not in seen and h not in prior;seen.add(h)
        if part=="calibration":assert datetime.fromisoformat(row["finished_utc"])<=frozen_time
        else:assert datetime.fromisoformat(row["generated_utc"])>=frozen_time
        if "error" in row:
            assert not row["available"];available[row["id"]]=False;continue
        fit=row["fit"];y=whiten(x);np.testing.assert_allclose(y@y,fit["Q0"],rtol=1e-10)
        for m in ["M1","M2"]:
            b=np.column_stack([v for f0 in fit[m+"_frequencies"] for v in [env*np.cos(2*np.pi*f0*t),env*np.sin(2*np.pi*f0*t)]])
            a=whiten(b);beta=np.asarray(fit[m+"_coefficients_cos_sin"]);prediction=b@beta+fit[m+"_offset"];r=whiten(x-prediction)
            np.testing.assert_allclose(r@r,fit["Q"+m[-1]],rtol=1e-9);np.testing.assert_allclose(np.mean(x-prediction),0,atol=1e-10)
            normal=float(np.linalg.norm(a.T@r)/(np.linalg.norm(a)*np.linalg.norm(y)));assert normal<1e-8;maxnormal=max(maxnormal,normal)
            np.testing.assert_allclose(np.linalg.cond(a),fit[m+"_condition"],rtol=1e-8);models+=1
        np.testing.assert_allclose(fit["Q1"]-fit["Q2"],fit["gain_Q1_minus_Q2"],atol=1e-10)
        assert fit["Q2"]==min(s["Q"] for s in fit["starts"]);starts+=len(fit["starts"])
        av=bool(fit["selected_success"] and fit["M2_condition"]<=1e8 and fit["nested_loss_check"] and np.isfinite([fit["Q0"],fit["Q1"],fit["Q2"],*fit["M2_frequencies"],*fit["M2_coefficients_cos_sin"]]).all() and fit["M2_frequencies"][0]!=fit["M2_frequencies"][1]);assert av==row["available"];available[row["id"]]=av
        assert fit["nested_loss_check"]==(fit["Q2"]<=fit["Q1"]+1e-8*max(1,fit["Q1"]))
    thresholds=frozen["thresholds"]
    for rep in ["R1","R2","R3"]:
        maxima={}
        for kind in ["noise","one"]:
            a=[r for r in cal if r["repeat"]==rep and r["kind"]==kind];assert len(a)==99 and all(r["available"] for r in a)
            maxima[kind]=max(r["fit"]["gain_Q1_minus_Q2"] for r in a)
        assert maxima==frozen["class_thresholds"][rep] and thresholds[rep]==max(maxima.values())
    assert thresholds["T0"]==json.loads((PREV/"frozen_threshold.json").read_text(encoding="utf-8"))["T"]
    decisions={r["id"]:r for r in json.loads((out/"decisions.json").read_text(encoding="utf-8"))};evaluation=[r for r in rows if r["partition"]=="evaluation"];assert len(decisions)==len(evaluation)==268
    decision_checks=0
    for row in evaluation:
        truth=row["truth_metadata"];fit=row.get("fit");errors=abs(np.sort(fit["M2_frequencies"])-np.sort([truth["f1"],truth["f2"]])) if fit and row["kind"]=="two" else None
        accurate=bool(errors is not None and max(errors)<=.5 and fit["M2_frequencies"][0]!=fit["M2_frequencies"][1])
        claim_flags=[]
        for rep,T in sorted(thresholds.items(),key=lambda pair:pair[1]):
            d=decisions[row["id"]]["decisions"][rep];claim=bool(available[row["id"]] and fit["Q1"]-fit["Q2"]>T);assert claim==d["claim"];claim_flags.append(claim)
            assert d["false_claim"]==(claim and row["kind"]!="two")
            expected_outcome="unavailable" if not row["available"] else ("correct_pair" if claim and accurate else "wrong_pair" if claim else "no_claim") if row["kind"]=="two" else "false_pair" if claim else "no_claim"
            assert d["outcome"]==expected_outcome
            if errors is not None:np.testing.assert_allclose(errors,d["frequency_errors_hz"]);assert accurate==d["frequency_fit_accurate_before_admission"]
            decision_checks+=1
        assert claim_flags==sorted(claim_flags,reverse=True),"Higher thresholds must admit a subset."
    controls={}
    for rep in thresholds:
        controls[rep]={}
        for kind in ["noise","one"]:
            a=[r for r in evaluation if r["kind"]==kind];n=sum(r["available"] for r in a);k=sum(decisions[r["id"]]["decisions"][rep]["false_claim"] for r in a)
            controls[rep][kind]={"false":k,"available":n,"total":len(a),"unavailable":len(a)-n,"exact95_CI_available":ci(k,n),"worst_case_false_including_unavailable":k+len(a)-n}
    predecessor={}
    for folder in ["second_tone_admission","waveform_model_smoke","temporal_peak_persistence","temporal_spectrum_comparisons"]:
        for index in (ROOT/"results"/folder).rglob("artifact_sha256.json"):
            a=json.loads(index.read_text(encoding="utf-8"))["files"]
            for p,h in a.items():assert sha(ROOT/p)==h,p
            predecessor[index.relative_to(ROOT).as_posix()]=len(a)
    manifest=json.loads((out/"manifest.json").read_text(encoding="utf-8"));assert manifest["status"]=="COMPLETE"
    for p,h in manifest["production_hashes"].items():assert sha(ROOT/p)==h
    pre=json.loads((out/"preflight.json").read_text(encoding="utf-8"));oldsmoke={r["id"]:r for r in json.loads((smoke/"results.json").read_text(encoding="utf-8"))};assert len(pre)==2
    for r in pre:
        for k in ["Q0","Q1","Q2","gain_Q1_minus_Q2","M1_frequencies","M2_frequencies","M1_coefficients_cos_sin","M2_coefficients_cos_sin"]:np.testing.assert_allclose(r["fit"][k],oldsmoke[r["id"]][k],rtol=1e-9,atol=1e-8)
    report={"status":"PASS","new_records_regenerated":len(rows),"unique_and_disjoint_inputs":len(seen),"prior_input_hashes_checked":len(prior),"independent_PSD_records":len(bg),"selected_model_objective_checks":models,"max_relative_normal_equation_residual":maxnormal,"optimizer_start_records_retained":starts,"thresholds_and_split_chronology_checked":True,"paired_decision_checks":decision_checks,"nested_threshold_decision_sets":True,"preflight_old_inputs":len(pre),"controls":controls,"predecessor_hash_checks":predecessor,"production_sources_unchanged":len(manifest["production_hashes"]),"scope":"Numerical/provenance/decision verification only;not global optimization,scientific validity,PSD uncertainty or population risk certification. Shared evaluation not independent across thresholds."}
    save(out/"verification.json",report);print(json.dumps(report))
if __name__=="__main__":main(Path(sys.argv[1]))
