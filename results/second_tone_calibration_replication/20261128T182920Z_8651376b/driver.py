"""Three independent calibrations, one fresh paired evaluation; research only."""
import os
os.environ.update(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1")
import sys,json,gzip,hashlib,time,uuid,platform,subprocess,importlib.util,traceback,itertools
from concurrent.futures import ProcessPoolExecutor,as_completed
from pathlib import Path
from datetime import datetime,timezone
import numpy as np
import scipy
ROOT=Path(__file__).resolve().parents[1];sys.dont_write_bytecode=True;sys.path.insert(0,str(ROOT/"src"))
PREV=ROOT/"results/second_tone_admission/20261128T174633Z_b1a16460"
SMOKE=ROOT/"results/waveform_model_smoke/20261128T153849Z_f9604231"
PROTOCOL=ROOT/"docs/second_tone_calibration_replication_protocol_2026-11-28.md"
def now():return datetime.now(timezone.utc).isoformat()
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def key(x):return hashlib.sha256(np.asarray(x,dtype="<f8").tobytes()).hexdigest()
def save(p,x):p.write_text(json.dumps(x,indent=2,allow_nan=False)+"\n",encoding="utf-8")
def load(name,p):
    spec=importlib.util.spec_from_file_location(name,p);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m

def init_worker(rootstr,outstr):
    global WF,WG,WA,WINFO,WOUT
    root=Path(rootstr);out=Path(outstr);sys.path.insert(0,str(root/"src"));WOUT=out
    fm=load("frozen_fitter",out/"fitter_dependency.py");WG=load("frozen_generator",out/"generator_dependency.py");WA=load("frozen_admission",out/"admission_dependency.py")
    with np.load(out/"background_weights.npz") as z:weights=z["weights"].copy()
    t=time.perf_counter();WF=fm.Fitter(weights)
    WINFO={"pid":os.getpid(),"precompute_seconds":time.perf_counter()-t,"fixtures":fm.fixtures(WF),"threads":{k:os.environ[k] for k in ["OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"]}}
    save(out/("worker_"+str(os.getpid())+".json"),WINFO)

def fit_task(job):
    generated=now();row={**job,"generated_utc":generated,"worker_pid":os.getpid()}
    try:
        if job["partition"]=="preflight":
            with np.load(Path(job["smoke_path"])) as z:x=z["waveform"].copy()
            meta=None
        else:x,meta=WG.make(job["stream"],job["index"],job["kind"],job["generation_parameters"])
        row.update(input_hash=key(x),truth_metadata=meta,started_utc=now())
        # ONLY raw x enters fitting. No true frequencies, phases or gaps.
        result,p1,p2=WF.solve(x)
        row.update(fit=result,available=WA.available(result),finished_utc=now())
    except BaseException as error:row.update(available=False,error=repr(error),traceback=traceback.format_exc(),finished_utc=now())
    return row

def decision(row,T):
    fit=row.get("fit");claim=bool(row["available"] and fit["gain_Q1_minus_Q2"]>T)
    truth=row["truth_metadata"];kind=row["kind"]
    errors=[abs(a-b) for a,b in zip(sorted(fit["M2_frequencies"]),sorted([truth["f1"],truth["f2"]]))] if fit and kind=="two" else None
    accurate=bool(errors is not None and max(errors)<=.5 and fit["M2_frequencies"][0]!=fit["M2_frequencies"][1])
    outcome="unavailable" if not row["available"] else ("correct_pair" if claim and accurate else "wrong_pair" if claim else "no_claim") if kind=="two" else "false_pair" if claim else "no_claim"
    return {"claim":claim,"false_claim":claim and kind!="two","outcome":outcome,"frequency_errors_hz":errors,"frequency_fit_accurate_before_admission":accurate if kind=="two" else None}

def main():
    out=ROOT/"results/second_tone_calibration_replication"/(datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")+"_"+uuid.uuid4().hex[:8]);out.mkdir(parents=True,exist_ok=False)
    print("RUN_DIRECTORY",out,flush=True);began=time.perf_counter()
    manifest={"status":"RUNNING","started_utc":now(),"source_commit":subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip(),"dirty":subprocess.check_output(["git","status","--short"],cwd=ROOT,text=True),"python":platform.python_version(),"numpy":np.__version__,"scipy":scipy.__version__,"platform":platform.platform(),"worker_processes":2,"numerical_threads_per_worker":1,"protocol_sha256":sha(PROTOCOL),"production_hashes":{p.relative_to(ROOT).as_posix():sha(p) for p in (ROOT/"src/bsd").glob("*.py")}}
    save(out/"manifest.json",manifest);records=[]
    try:
        (out/"driver.py").write_bytes(Path(__file__).read_bytes());(out/"protocol.md").write_bytes(PROTOCOL.read_bytes())
        for name,source in [("fitter_dependency.py",PREV/"fitter_dependency.py"),("generator_dependency.py",PREV/"generator_dependency.py"),("admission_dependency.py",PREV/"driver.py"),("background_weights.npz",PREV/"background_weights.npz"),("background_hashes.json",PREV/"background_hashes.json"),("historical_threshold.json",PREV/"frozen_threshold.json")]:
            (out/name).write_bytes(source.read_bytes())
        assert sha(out/"fitter_dependency.py")==sha(SMOKE/"driver.py")
        assert sha(out/"generator_dependency.py")==sha(SMOKE/"blind_generator_dependency.py.txt")
        sources=[PROTOCOL,Path(__file__),PREV/"fitter_dependency.py",PREV/"generator_dependency.py",PREV/"driver.py",PREV/"background_weights.npz",PREV/"frozen_threshold.json"]
        save(out/"source_sha256.json",{p.relative_to(ROOT).as_posix():sha(p) for p in sources})
        prior=json.loads(gzip.decompress((PREV/"records.json.gz").read_bytes()));prior_hashes=set(r["input_hash"] for r in prior)
        prior_hashes.update(r["input_hash"] for r in json.loads((SMOKE/"results.json").read_text(encoding="utf-8")))
        prior_hashes.update(r["hash"] for r in json.loads((out/"background_hashes.json").read_text(encoding="utf-8")))
        save(out/"prior_input_hashes.json",sorted(prior_hashes));seen=set()
        with ProcessPoolExecutor(max_workers=2,initializer=init_worker,initargs=(str(ROOT),str(out))) as pool:
            jobs=[{"partition":"preflight","id":ident,"smoke_path":str(SMOKE/(ident+".npz"))} for ident in ["b00_two_0_0_1","b09_noise_0_0_1"]]
            old={r["id"]:r for r in json.loads((SMOKE/"results.json").read_text(encoding="utf-8"))};checks=[]
            for future in as_completed([pool.submit(fit_task,j) for j in jobs]):
                r=future.result();checks.append(r);save(out/"preflight.json",checks)
                assert "error" not in r
                for k in ["Q0","Q1","Q2","gain_Q1_minus_Q2","M1_frequencies","M2_frequencies","M1_coefficients_cos_sin","M2_coefficients_cos_sin"]:np.testing.assert_allclose(r["fit"][k],old[r["id"]][k],rtol=1e-9,atol=1e-8)
            print("PREFLIGHT_PASS",len(checks),flush=True)
            def collect(jobs):
                for future in as_completed([pool.submit(fit_task,j) for j in jobs]):
                    r=future.result();h=r.get("input_hash")
                    if h:assert h not in seen and h not in prior_hashes;seen.add(h)
                    records.append(r)
                    with (out/"records.jsonl").open("a",encoding="utf-8") as f:f.write(json.dumps(r,allow_nan=False)+"\n")
                    if len(records)%20==0:print("PROGRESS",len(records),"/862",r["partition"],r.get("repeat","shared"),r["kind"],"elapsed_s",round(time.perf_counter()-began,1),flush=True)
            params={"onset":1.25,"snr":18.};jobs=[]
            for rep,base in [("R1",461100),("R2",461200),("R3",461300)]:
                for kind,delta in [("noise",1),("one",2)]:
                    for i in range(99):jobs.append({"partition":"calibration","repeat":rep,"kind":kind,"stream":base+delta,"index":i,"id":f"{rep}_{kind}_{i:03d}","generation_parameters":params.copy()})
            collect(jobs);assert len(records)==594
            (out/"calibration.json.gz").write_bytes(gzip.compress(json.dumps(records,allow_nan=False).encode()))
            assert all(r["available"] and "error" not in r for r in records),"Unavailable calibration result;STOP before thresholds/evaluation."
            thresholds={};class_cutoffs={}
            for rep in ["R1","R2","R3"]:
                class_cutoffs[rep]={}
                for kind in ["noise","one"]:
                    a=[r for r in records if r["repeat"]==rep and r["kind"]==kind];assert len(a)==99
                    class_cutoffs[rep][kind]=max(r["fit"]["gain_Q1_minus_Q2"] for r in a)
                thresholds[rep]=max(class_cutoffs[rep].values())
            thresholds["T0"]=json.loads((out/"historical_threshold.json").read_text(encoding="utf-8"))["T"]
            frozen={"frozen_utc":now(),"thresholds":thresholds,"class_thresholds":class_cutoffs,"alpha":.01,"n_per_class_per_repeat":99,"strict_comparison":"available AND S>T","calibration_sha256":sha(out/"calibration.json.gz"),"protocol_sha256":sha(PROTOCOL),"fitter_sha256":sha(out/"fitter_dependency.py"),"weights_sha256":sha(out/"background_weights.npz"),"evaluation_records_generated_at_freeze":0}
            save(out/"frozen_thresholds.json",frozen);print("ALL_THRESHOLDS_FROZEN",json.dumps(thresholds),flush=True)
            manifest["thresholds_frozen_utc"]=frozen["frozen_utc"];save(out/"manifest.json",manifest)
            jobs=[]
            for kind,stream in [("noise",462001),("one",462002)]:
                for i in range(80):jobs.append({"partition":"evaluation","kind":kind,"stream":stream,"index":i,"id":f"evaluation_{kind}_{i:03d}","generation_parameters":params.copy()})
            matrix=list(itertools.product([1.,2.,4.],[1.,.5,.25],[0.,float(np.pi/2),float(np.pi)],[0.,.5],[0,1]))
            for i,(gap,ratio,phase,offset,replicate) in enumerate(matrix):jobs.append({"partition":"evaluation","kind":"two","stream":462003,"index":i,"id":f"evaluation_two_{i:03d}","generation_parameters":{**params,"gap":gap,"ratio":ratio,"phase":phase,"offset":offset}})
            collect(jobs)
        assert len(records)==len(seen)==862
        evaluation=[r for r in records if r["partition"]=="evaluation"]
        save(out/"decisions.json",[{"id":r["id"],"kind":r["kind"],"decisions":{rep:decision(r,T) for rep,T in thresholds.items()}} for r in evaluation])
        (out/"records.json.gz").write_bytes(gzip.compress(json.dumps(records,allow_nan=False).encode()))
        assert all(sha(ROOT/p)==h for p,h in manifest["production_hashes"].items())
        manifest.update(status="COMPLETE",finished_utc=now(),records=len(records),unique_inputs=len(seen),total_wall_seconds=time.perf_counter()-began)
        save(out/"manifest.json",manifest);print("COMPLETE",out,"seconds",round(manifest["total_wall_seconds"],1),flush=True)
    except BaseException as error:
        manifest.update(status="FAILED",finished_utc=now(),completed_records=len(records),error=repr(error),traceback=traceback.format_exc());save(out/"manifest.json",manifest);raise
if __name__=="__main__":main()
