"""Small numerical checks. Does not submit jobs or certify product performance."""
import argparse, hashlib, json, os, re, subprocess, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SRC = ROOT / "src"
# entry point, preprocessor options, success markers for CPU and CUDA
CASES = {
    "thermal": ("verify.cu", [], "halved dt:", "PASS GPU parity"),
    "loop": ("plant_test.cu", [], "Half dt:", "PASS CUDA 64 runs"),
    "network": ("network_test.cu", [], "VERIFIED", "VERIFIED"),
    "control": ("lab05.cu", ["-DLAB=1"], "CHECKED CPU lab=1", "CHECKED CUDA lab=1"),
    "vapor": ("lab05.cu", ["-DLAB=2"], "CHECKED CPU lab=2", "CHECKED CUDA lab=2"),
    "elastic": ("lab05.cu", ["-DLAB=3"], "CHECKED CPU lab=3", "CHECKED CUDA lab=3"),
    "electrothermal": ("electrothermal_test.cu", [], "VERIFIED electrothermal", "VERIFIED electrothermal"),
    "laser": ("laser_test.cu", [], "VERIFIED laser", "VERIFIED laser"),
    "surge": ("surge_test.cu", [], "VERIFIED surge", "VERIFIED surge"),
}

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def sources():
    return {p.name: digest(p) for p in sorted(SRC.iterdir())
            if p.suffix in (".cu", ".cuh", ".h")}

def require(value, detail):
    if not value:
        raise RuntimeError(detail)

def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--cuda", action="store_true", help="compile CUDA checks and compare with host")
    cli.add_argument("--arch", default="sm_89")
    cli.add_argument("--case", choices=CASES, action="append")
    cli.add_argument("--out", type=Path, default=ROOT / "build")
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument("--build-only", action="store_true")
    mode.add_argument("--run-only", action="store_true")
    mode.add_argument("--audit", action="store_true", help="check committed evidence only")
    args = cli.parse_args()
    if args.audit:
        evidence = json.loads((ROOT/"verification"/"small.json").read_text(encoding="utf-8"))
        require(evidence["source_sha256"] == sources(), "source drift, repeat numerical checks")
        require(evidence["runner_sha256"] == digest(Path(__file__)), "runner changed")
        require(evidence["scope"] == "small_numerical_only", "bad scope")
        for backend in ("cpu", "cuda"):
            require(set(evidence[backend]) == set(CASES), "missing case in "+backend)
            for name, data in evidence[backend].items():
                require(CASES[name][2+(backend=="cuda")] in data, "missing success marker "+name)
        print("Evidence aligned with current sources. Scale and physical validation remain separate.")
        return
    require(re.fullmatch(r"sm_\d+[a-z]?", args.arch), "invalid CUDA architecture")
    backend = "cuda" if args.cuda else "cpu"
    out = args.out.resolve() / backend
    compiler = os.environ.get("NVCC" if args.cuda else "CXX", "nvcc" if args.cuda else "g++")
    flags = ["-std=c++14"] + (["-O3","-arch="+args.arch] if args.cuda else ["-O2","-x","c++"])
    original = sources()
    stamp = {"source_sha256": original, "runner_sha256": digest(Path(__file__)), "backend": backend}
    summary = {}
    if (out/'summary.json').exists():
        (out/'summary.json').unlink()
    for name in dict.fromkeys(args.case or CASES):
        unit, options, cpu, gpu = CASES[name]
        folder = out / name
        folder.mkdir(parents=True, exist_ok=True)
        exe = folder / ("verify.exe" if os.name=="nt" else "verify")
        record = folder / "build.json"
        output = folder / "status.json"
        if output.exists():
            output.unlink()
        if not args.run_only:
            subprocess.run([compiler,*flags,*options,str(SRC/unit),"-o",str(exe)],check=True,timeout=180)
            record.write_text(json.dumps(dict(stamp, executable=digest(exe))))
        require(json.loads(record.read_text()) == dict(stamp, executable=digest(exe)), "stale build "+name)
        if args.build_only:
            print("built",name,flush=True)
            continue
        cmd = [str(exe)] + (["gpu"] if args.cuda and name in ("thermal","loop") else [])
        r = subprocess.run(cmd,cwd=folder,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,timeout=70)
        (folder/"test.log").write_text(r.stdout,encoding="utf-8")
        marker = gpu if args.cuda else cpu
        require(r.returncode==0 and marker in r.stdout and not re.search(
            r"\b(?:nan|inf|infinity)\b",r.stdout,re.I),name+" stopped\n"+r.stdout[-600:])
        summary[name] = next(line for line in r.stdout.splitlines() if marker in line)
        output.write_text(json.dumps(dict(stamp,result=summary[name])))
        print(backend,name,summary[name],flush=True)
    require(original==sources(), "source changed during run")
    if not args.build_only and not args.case:
        (out/"summary.json").write_text(json.dumps(dict(stamp,results=summary),indent=2))
        print("COMPLETE", backend, len(summary),flush=True)

if __name__ == "__main__":
    main()
