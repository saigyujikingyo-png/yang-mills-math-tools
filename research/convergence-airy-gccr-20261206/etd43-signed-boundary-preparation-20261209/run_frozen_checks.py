#!/usr/bin/env python3
"""Copy four finalized programs byte-for-byte, rerun and compare results."""
import concurrent.futures, hashlib, json, os, pathlib, shutil, subprocess, sys, tempfile, time
HERE=pathlib.Path(__file__).resolve().parent
RUNTIME=sys.executable
SPECS=[
("positive_bridge","root/check_positive_bridge.py","CHECKS.json",[],"root/CHECKS.json"),
("boundary_prepare","boundary_prepare/checks.py","results.json",[],"boundary_prepare/results.json"),
("signed_loss","signed_loss/check_signed_loss.py","RESULTS.json",[],"signed_loss/RESULTS.json"),
("physical_certificate","physical_certificate/checks.py","results.json",["--out","results.json"],"physical_certificate/results.json")
]
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def run(spec):
 name,rel,out,args,baseline=spec
 source=HERE/rel;original_sha=sha(source)
 work=pathlib.Path(tempfile.mkdtemp(prefix="etd43_"+name+"_",dir="/workspace/scratch/fa67c1eac6a3"))
 copy=work/source.name;shutil.copyfile(source,copy)
 start=time.monotonic()
 proc=subprocess.run([RUNTIME,copy.name,*args],cwd=work,capture_output=True,text=True,timeout=600)
 elapsed=time.monotonic()-start
 logs=HERE/"replay";logs.mkdir(exist_ok=True)
 (logs/(name+".stdout")).write_text(proc.stdout)
 (logs/(name+".stderr")).write_text(proc.stderr)
 actual=work/out;expected=HERE/baseline
 result={"name":name,"command":[RUNTIME,copy.name,*args],"fresh_directory":str(work),
         "source":rel,"source_sha256_before":original_sha,"copied_sha256":sha(copy),
         "source_sha256_after":sha(source),"exit_code":proc.returncode,
         "stderr_empty":not proc.stderr,"elapsed_seconds":elapsed,
         "expected_output":baseline,"expected_sha256":sha(expected),
         "actual_sha256":sha(actual) if actual.exists() else None,
         "byte_identical_result":actual.exists() and actual.read_bytes()==expected.read_bytes()}
 result["passed"]=proc.returncode==0 and not proc.stderr and result["byte_identical_result"] and original_sha==sha(source)==sha(copy)
 if actual.exists():shutil.copyfile(actual,logs/(name+"-results.json"))
 print(json.dumps({"name":name,"passed":result["passed"],"exit_code":proc.returncode,"seconds":round(elapsed,2)}),flush=True)
 return result
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
 rows=list(ex.map(run,SPECS))
manifest={"scope":"Root same-model byte-frozen replay; not external audit or interval spectral upgrade",
          "python":RUNTIME,"programs":rows,"all_passed":all(r["passed"] for r in rows)}
(HERE/"REPLAY.json").write_text(json.dumps(manifest,indent=2,ensure_ascii=False)+"\n")
assert manifest["all_passed"],"At least one frozen replay failed; inspect recorded evidence."
print("PASS: four unchanged programs, empty stderr, byte-identical numerical/exact outputs.",flush=True)

