"""Check extension evidence independently from the frozen core."""
from pathlib import Path
import argparse, hashlib, json, math, os, re, subprocess, sys

ROOT=Path(__file__).resolve().parents[1]
BASE=ROOT/"extensions"

def inputs(name):
    paths=[ROOT/"src"/"batch.h", BASE/(name+".cuh"), BASE/(name+"_test.cu")]
    if name=="surrogate":
        paths.extend(ROOT/"src"/p for p in ("controlled_bridge.cuh","network.cuh","fluid_loop.cuh","thermal.cuh"))
    return {str(p.relative_to(ROOT).as_posix()):hashlib.sha256(p.read_bytes()).hexdigest()
            for p in paths}

def check(yes,msg):
    if not yes: raise RuntimeError(msg)

def read_record(name):
    p=ROOT/"verification"/"extensions"/(name+".json")
    data=json.loads(p.read_text(encoding="utf-8"))
    check(data["module"]==name and data["source_sha256"]==inputs(name),name+" source drift")
    check((ROOT/"validation"/"pending"/(name+".md")).is_file(),"missing pending plan")
    for backend in ("cpu","cuda"):
        e=data.get(backend)
        if e is None:
            check(backend=="cuda","CPU verification missing")
            continue
        check(e["cases"]>0 and e["metrics"] and all(math.isfinite(x) for x in e["metrics"].values()),"metrics")
        if backend=="cuda":
            check(0<=e["max_normalized"]<2.e-7 and e["cases"]==data["cpu"]["cases"],"CUDA evidence")
    return data

def main():
    names=sorted(p.stem[:-5] for p in BASE.glob("*_test.cu"))
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--case",choices=names)
    cli.add_argument("--audit",action="store_true")
    cli.add_argument("--cuda",action="store_true",help="requires an authorized CUDA allocation")
    cli.add_argument("--arch",default="sm_89")
    cli.add_argument("--require",choices=["cpu","cuda"])
    a=cli.parse_args()
    check(names and re.fullmatch(r"sm_\d+[a-z]?",a.arch),"invalid case list or architecture")
    check(a.audit or not a.require,"--require applies only to --audit")
    todo=[]
    for name in ([a.case] if a.case else names):
        if a.audit:
            d=read_record(name)
            print(name,"CPU recorded","CUDA recorded" if d["cuda"] else "CUDA pending","scale/experiment pending")
            if a.require=="cuda" and d["cuda"] is None:todo.append(name)
            continue
        backend="cuda" if a.cuda else "cpu"
        compiler=os.environ.get("NVCC" if a.cuda else "CXX","nvcc" if a.cuda else "g++")
        flags=["-std=c++14"]+(["-O3","-arch="+a.arch] if a.cuda else ["-O2","-x","c++"])
        folder=ROOT/"build"/"extensions"/name/backend
        folder.mkdir(parents=True,exist_ok=True)
        exe=folder/("run.exe" if os.name=="nt" else "run")
        result=folder/"result.json"
        if result.exists():result.unlink()
        before=inputs(name)
        subprocess.run([compiler,*flags,str(BASE/(name+"_test.cu")),"-o",str(exe)],check=True,timeout=150)
        p=subprocess.run([str(exe)],cwd=folder,capture_output=True,text=True,timeout=90)
        check(p.returncode==0,p.stderr[-1000:] or p.stdout[-1000:] or "failed test")
        print(p.stdout,end="")
        m=re.search("^VERIFIED "+name+r" cases=(\d+)$",p.stdout,re.M)
        metrics=re.search(r"^METRICS (.*)$",p.stdout,re.M)
        check(m and metrics and before==inputs(name),"incomplete run")
        out={"cases":int(m[1]),"metrics":{k:float(v) for k,v in (x.split("=") for x in metrics[1].split())}}
        if a.cuda:
            out["max_normalized"]=float(re.search(r"CUDA comparison max_normalized=(\S+)",p.stdout)[1])
            check(0<=out["max_normalized"]<2.e-7,"CUDA mismatch")
        result.write_text(json.dumps({"module":name,"source_sha256":before,backend:out},allow_nan=False,indent=2))
    if todo:
        print("Pending CUDA",", ".join(todo));sys.exit(3)

if __name__=="__main__":
    main()
