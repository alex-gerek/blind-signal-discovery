"""Frozen conditional second-tone admission experiment. Research only."""
import os
os.environ.update(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1")
import sys,json,gzip,hashlib,time,uuid,platform,subprocess,importlib.util,traceback,itertools,zipfile
from pathlib import Path
from datetime import datetime,timezone
import numpy as np
import scipy
ROOT=Path(__file__).resolve().parents[1];sys.dont_write_bytecode=True;sys.path.insert(0,str(ROOT/"src"))
SMOKE=ROOT/"results/waveform_model_smoke/20261128T153849Z_f9604231"
PROTOCOL=ROOT/"docs/second_tone_admission_protocol_2026-11-28.md"
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def key(x):return hashlib.sha256(np.asarray(x,dtype="<f8").tobytes()).hexdigest()
def save(p,x):p.write_text(json.dumps(x,indent=2,allow_nan=False)+"\n",encoding="utf-8")
def now():return datetime.now(timezone.utc).isoformat()
def load(name,p):
    spec=importlib.util.spec_from_file_location(name,p);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m

def available(r):
    return bool(r["selected_success"] and not r["unreliable_condition"] and r["nested_loss_check"] and np.all(np.isfinite([r["Q0"],r["Q1"],r["Q2"],*r["M2_frequencies"],*r["M2_coefficients_cos_sin"]])) and r["M2_frequencies"][0]!=r["M2_frequencies"][1])

def main():
    out=ROOT/"results/second_tone_admission"/(datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")+"_"+uuid.uuid4().hex[:8]);out.mkdir(parents=True,exist_ok=False)
    print("RUN_DIRECTORY",out,flush=True)
    t0=time.perf_counter()
    manifest={"status":"RUNNING","started_utc":now(),"source_commit":subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip(),"dirty":subprocess.check_output(["git","status","--short"],cwd=ROOT,text=True),"python":platform.python_version(),"numpy":np.__version__,"scipy":scipy.__version__,"platform":platform.platform(),"threads":{k:os.environ[k] for k in ["OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"]},"production_hashes":{p.relative_to(ROOT).as_posix():sha(p) for p in (ROOT/"src/bsd").glob("*.py")},"protocol_sha256":sha(PROTOCOL),"driver_sha256":sha(Path(__file__))}
    save(out/"manifest.json",manifest)
    (out/"protocol.md").write_bytes(PROTOCOL.read_bytes());(out/"driver.py").write_bytes(Path(__file__).read_bytes())
    for source,dest in [(ROOT/"experiments/run_waveform_model_smoke.py","fitter_dependency.py"),(ROOT/"experiments/run_blind_two_tone_exploratory.py","generator_dependency.py"),(SMOKE/"background_weights.npz","background_weights.npz"),(SMOKE/"background_hashes.json","background_hashes.json")]:
        if dest=="fitter_dependency.py":assert sha(source)==sha(SMOKE/"driver.py")
        if dest=="generator_dependency.py":assert sha(source)==sha(SMOKE/"blind_generator_dependency.py.txt")
        (out/dest).write_bytes(source.read_bytes())
    with zipfile.ZipFile(out/"production_source_snapshot.zip","w",compression=zipfile.ZIP_DEFLATED) as z:
        for p in (ROOT/"src/bsd").glob("*.py"):z.write(p,p.relative_to(ROOT).as_posix())
    source={p.relative_to(ROOT).as_posix():sha(p) for p in [PROTOCOL,Path(__file__),ROOT/"experiments/run_waveform_model_smoke.py",ROOT/"experiments/run_blind_two_tone_exploratory.py",SMOKE/"background_weights.npz",SMOKE/"background_hashes.json"]};save(out/"source_sha256.json",source)
    fitter_module=load("waveform_frozen",out/"fitter_dependency.py");old=load("blind_frozen",out/"generator_dependency.py")
    with np.load(out/"background_weights.npz") as z:weights=z["weights"].copy()
    t=time.perf_counter();fitter=fitter_module.Fitter(weights);manifest["precompute_seconds"]=time.perf_counter()-t;save(out/"fixtures.json",fitter_module.fixtures(fitter))
    seen=set();records=[];log=out/"records.jsonl";params={"onset":1.25,"snr":18.}
    def process(part,kind,seed,index,extra=None):
        generation={**params,**(extra or {})}
        x,meta=old.make(seed,index,kind,generation);assert key(x)==meta["hash"] and key(x) not in seen;seen.add(key(x))
        began=now();fit,p1,p2=fitter.solve(x);avail=available(fit)
        row={"id":f"{part}_{kind}_{index:03d}","partition":part,"kind":kind,"stream":seed,"index":index,"generation_parameters":generation,"truth_metadata":meta,"input_hash":key(x),"started_utc":began,"finished_utc":now(),"available":avail,"fit":fit}
        # Ground truth is NOT an input to fitter.solve(x).
        if part=="evaluation":
            threshold=json.loads((out/"frozen_threshold.json").read_text(encoding="utf-8"));claim=avail and fit["gain_Q1_minus_Q2"]>threshold["T"]
            truth=sorted([meta[k] for k in ["f1","f2"] if meta[k] is not None]);errors=[abs(a-b) for a,b in zip(fit["M2_frequencies"],truth)] if kind=="two" else None
            accurate=bool(errors is not None and max(errors)<=.5 and fit["M2_frequencies"][0]!=fit["M2_frequencies"][1])
            row["evaluation"]={"two_tone_claim":bool(claim),"false_claim":bool(claim and kind!="two"),"errors_hz":errors,"frequency_fit_accurate_before_admission":accurate if kind=="two" else None,"outcome":"unavailable" if not avail else ("correct_pair" if claim and accurate else "wrong_pair" if claim else "no_claim") if kind=="two" else "false_pair" if claim else "no_claim"}
        records.append(row)
        with log.open("a",encoding="utf-8") as f:f.write(json.dumps(row,allow_nan=False)+"\n")
        if len(records)%10==0:print("PROGRESS",len(records),"/466",part,kind,"elapsed_s",round(time.perf_counter()-t0,1),flush=True)
        return row
    try:
        for kind,seed in [("noise",44101),("one",44102)]:
            for i in range(99):
                row=process("calibration",kind,seed,i)
                assert row["available"],"Calibration unavailable; STOP without replacement or evaluation."
        calpath=out/"calibration.json.gz";calpath.write_bytes(gzip.compress(json.dumps(records,allow_nan=False).encode()))
        cutoffs={kind:max(r["fit"]["gain_Q1_minus_Q2"] for r in records if r["kind"]==kind) for kind in ["noise","one"]}
        threshold={"frozen_utc":now(),"alpha":.01,"n_per_class":99,"rank_k":99,"class_thresholds":cutoffs,"T":max(cutoffs.values()),"comparison":"available AND S>T (strict)","calibration_sha256":sha(calpath),"protocol_sha256":sha(PROTOCOL),"fitter_sha256":sha(out/"fitter_dependency.py"),"generator_sha256":sha(out/"generator_dependency.py"),"weights_sha256":sha(out/"background_weights.npz"),"evaluation_records_generated_at_freeze":0}
        save(out/"frozen_threshold.json",threshold);print("THRESHOLD_FROZEN",threshold["T"],flush=True)
        manifest["threshold_frozen_utc"]=threshold["frozen_utc"];save(out/"manifest.json",manifest)
        for kind,seed in [("noise",44201),("one",44202)]:
            for i in range(80):process("evaluation",kind,seed,i)
        matrix=list(itertools.product([1.,2.,4.],[1.,.5,.25],[0.,float(np.pi/2),float(np.pi)],[0.,.5],[0,1]));assert len(matrix)==108
        for i,(gap,ratio,phase,offset,replicate) in enumerate(matrix):process("evaluation","two",44203,i,{"gap":gap,"ratio":ratio,"phase":phase,"offset":offset})
        assert len(records)==466 and len(seen)==466
        (out/"records.json.gz").write_bytes(gzip.compress(json.dumps(records,allow_nan=False).encode()))
        assert all(sha(ROOT/p)==h for p,h in manifest["production_hashes"].items())
        manifest.update(status="COMPLETE",finished_utc=now(),total_seconds=time.perf_counter()-t0,records=len(records),unique_hashes=len(seen));save(out/"manifest.json",manifest)
        print("COMPLETE",out,"seconds",round(manifest["total_seconds"],1),flush=True)
    except BaseException as error:
        manifest.update(status="FAILED",error=repr(error),traceback=traceback.format_exc(),finished_utc=now(),completed_records=len(records));save(out/"manifest.json",manifest);raise
if __name__=="__main__":main()
