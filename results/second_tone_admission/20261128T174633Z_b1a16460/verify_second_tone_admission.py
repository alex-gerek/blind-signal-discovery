"""Numerical and split-provenance verification; no optimization tuning."""
import os
os.environ.update(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1")
import sys,json,gzip,hashlib,importlib.util,itertools
from pathlib import Path
import numpy as np
from scipy import signal,stats
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/"src"));sys.dont_write_bytecode=True
SMOKE=ROOT/"results/waveform_model_smoke/20261128T153849Z_f9604231"
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def key(x):return hashlib.sha256(np.asarray(x,dtype="<f8").tobytes()).hexdigest()
def save(p,x):p.write_text(json.dumps(x,indent=2,allow_nan=False)+"\n",encoding="utf-8")
def interval(k,n):return [0. if k==0 else float(stats.beta.ppf(.025,k,n-k+1)),1. if k==n else float(stats.beta.ppf(.975,k+1,n-k))] if n else None

def main(out):
    out=out.resolve();rows=json.loads(gzip.decompress((out/"records.json.gz").read_bytes()));incremental=[json.loads(line) for line in (out/"records.jsonl").read_text(encoding="utf-8").splitlines()];assert rows==incremental and len(rows)==466
    cal=json.loads(gzip.decompress((out/"calibration.json.gz").read_bytes()));assert rows[:198]==cal
    threshold=json.loads((out/"frozen_threshold.json").read_text(encoding="utf-8"));assert threshold["evaluation_records_generated_at_freeze"]==0 and sha(out/"calibration.json.gz")==threshold["calibration_sha256"]
    from datetime import datetime
    for r in rows[198:]:assert datetime.fromisoformat(r["started_utc"])>=datetime.fromisoformat(threshold["frozen_utc"])
    for kind in ["noise","one"]:
        a=[r for r in cal if r["kind"]==kind];assert len(a)==99 and all(r["available"] for r in a)
        assert threshold["class_thresholds"][kind]==sorted(r["fit"]["gain_Q1_minus_Q2"] for r in a)[98]
    assert threshold["T"]==max(threshold["class_thresholds"].values())
    spec=importlib.util.spec_from_file_location("frozen_generate",out/"generator_dependency.py");old=importlib.util.module_from_spec(spec);spec.loader.exec_module(old)
    with np.load(out/"background_weights.npz") as z:w=z["weights"].copy();stored_psd=z["mean_welch_psd"].copy()
    background=json.loads((out/"background_hashes.json").read_text(encoding="utf-8"));assert len(background)==284
    psds=[]
    for record in background:
        x,_=old.make(40101,record["index"],"noise");assert key(x)==record["hash"]
        f,psd=signal.welch(x,fs=1024,window="hann",nperseg=1024,noverlap=512,detrend="constant",scaling="density");psds.append(psd)
    psd=np.mean(psds,axis=0);np.testing.assert_array_equal(psd,stored_psd);med=np.median(psd[psd>0]);np.testing.assert_array_equal(w,np.sqrt(med/np.maximum(np.interp(np.fft.rfftfreq(4096,1/1024),f,psd),1e-6*med)))
    assert sha(out/"background_weights.npz")==sha(SMOKE/"background_weights.npz")==threshold["weights_sha256"]
    assert sha(out/"fitter_dependency.py")==sha(SMOKE/"driver.py")==threshold["fitter_sha256"]
    for path,h in json.loads((out/"source_sha256.json").read_text(encoding="utf-8")).items():assert sha(ROOT/path)==h,path
    t=np.arange(4096)/1024;env=np.zeros(4096);env[1280:2304]=signal.windows.tukey(1024,.15)
    def whiten(a):return np.fft.irfft(np.fft.rfft(a-np.mean(a,axis=0),axis=0)*(w[:,None] if a.ndim==2 else w),n=4096,axis=0)
    seen=set();max_normal=0.;counts={};streams={};eval_controls={};models=0;start_count=0
    for row in rows:
        x,meta=old.make(row["stream"],row["index"],row["kind"],row["generation_parameters"]);assert meta==row["truth_metadata"] and key(x)==row["input_hash"] and key(x) not in seen;seen.add(key(x))
        label=row["partition"]+"_"+row["kind"];counts[label]=counts.get(label,0)+1;streams.setdefault(label,set()).add(row["stream"])
        fit=row["fit"];y=whiten(x);np.testing.assert_allclose(y@y,fit["Q0"],rtol=1e-10)
        for name in ["M1","M2"]:
            b=np.column_stack([v for f0 in fit[name+"_frequencies"] for v in [env*np.cos(2*np.pi*f0*t),env*np.sin(2*np.pi*f0*t)]])
            a=whiten(b);beta=np.asarray(fit[name+"_coefficients_cos_sin"]);pred=b@beta+fit[name+"_offset"];r=whiten(x-pred)
            np.testing.assert_allclose(r@r,fit["Q"+name[-1]],rtol=1e-9);np.testing.assert_allclose(np.mean(x-pred),0,atol=1e-10)
            rel=float(np.linalg.norm(a.T@r)/(np.linalg.norm(a)*np.linalg.norm(y)));assert rel<1e-8;max_normal=max(max_normal,rel);models+=1
            np.testing.assert_allclose(np.linalg.cond(a),fit[name+"_condition"],rtol=1e-8)
        assert fit["Q2"]<=fit["Q1"]+1e-8*max(1,fit["Q1"])
        np.testing.assert_allclose(fit["Q1"]-fit["Q2"],fit["gain_Q1_minus_Q2"],atol=1e-10)
        assert fit["Q2"]==min(s["Q"] for s in fit["starts"]);start_count+=len(fit["starts"])
        available=bool(fit["selected_success"] and fit["M2_condition"]<=1e8 and fit["nested_loss_check"] and np.isfinite([fit["Q0"],fit["Q1"],fit["Q2"],*fit["M2_frequencies"],*fit["M2_coefficients_cos_sin"]]).all() and fit["M2_frequencies"][0]!=fit["M2_frequencies"][1]);assert available==row["available"]
        if row["partition"]=="evaluation":
            ev=row["evaluation"];claim=available and fit["Q1"]-fit["Q2"]>threshold["T"];assert claim==ev["two_tone_claim"]
            if row["kind"]=="two":
                errors=abs(np.sort(fit["M2_frequencies"])-np.sort([meta["f1"],meta["f2"]]));np.testing.assert_allclose(errors,ev["errors_hz"])
                correct=bool(max(errors)<=.5 and fit["M2_frequencies"][0]!=fit["M2_frequencies"][1]);assert correct==ev["frequency_fit_accurate_before_admission"]
                expected="unavailable" if not available else "correct_pair" if claim and correct else "wrong_pair" if claim else "no_claim"
            else:
                assert ev["false_claim"]==claim
                expected="unavailable" if not available else "false_pair" if claim else "no_claim"
            assert expected==ev["outcome"]
    expected_counts={"calibration_noise":99,"calibration_one":99,"evaluation_noise":80,"evaluation_one":80,"evaluation_two":108};assert counts==expected_counts
    assert len(set(next(iter(s)) for s in streams.values()))==5
    expected_matrix=list(itertools.product([1.,2.,4.],[1.,.5,.25],[0.,float(np.pi/2),float(np.pi)],[0.,.5],[0,1]))
    for row,(gap,ratio,phase,offset,rep) in zip([r for r in rows if r["kind"]=="two"],expected_matrix):
        p=row["generation_parameters"];assert (p["gap"],p["ratio"],p["phase"],p["offset"])==(gap,ratio,phase,offset)
    for kind in ["noise","one"]:
        a=[r for r in rows if r["partition"]=="evaluation" and r["kind"]==kind];n=sum(r["available"] for r in a);k=sum(r["evaluation"]["false_claim"] for r in a)
        eval_controls[kind]={"false":k,"available":n,"total":len(a),"unavailable":len(a)-n,"false_rate_available":k/n if n else None,"exact95_CI_available":interval(k,n),"worst_case_false_including_unavailable":k+len(a)-n}
    parent_checks={}
    for folder in ["temporal_peak_persistence","temporal_spectrum_comparisons","waveform_model_smoke"]:
        for index in (ROOT/"results"/folder).rglob("artifact_sha256.json"):
            a=json.loads(index.read_text(encoding="utf-8"))["files"]
            for p,h in a.items():assert sha(ROOT/p)==h,p
            parent_checks[str(index.relative_to(ROOT))]=len(a)
    manifest=json.loads((out/"manifest.json").read_text(encoding="utf-8"));assert manifest["status"]=="COMPLETE"
    for p,h in manifest["production_hashes"].items():assert sha(ROOT/p)==h,p
    report={"status":"PASS","records_regenerated":len(rows),"unique_inputs":len(seen),"background_records":len(background),"model_objectives_and_normal_equations":models,"optimizer_start_records_retained":start_count,"max_relative_normal_equation_residual":max_normal,"counts":counts,"split_and_threshold_order_verified":True,"controls":eval_controls,"predecessor_hash_checks":parent_checks,"production_sources_unchanged":len(manifest["production_hashes"]),"scope":"Numerical/provenance/decision checks;not global optimum or scientific validity,real-data validity or independently replicated calibration risk."}
    save(out/"verification.json",report);print(json.dumps(report))
if __name__=="__main__":main(Path(sys.argv[1]))
