"""Prepare evidence for review. Never auto-promote scale or experiment records."""
import json, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import check

if len(sys.argv)!=3:
    raise SystemExit("usage: python tools/record.py build candidate.json")
build=Path(sys.argv[1])
data=dict(scope="small_numerical_only",source_sha256=check.sources(),
          runner_sha256=check.digest(Path(check.__file__)),notes={})
for backend in ("cpu","cuda"):
    root=build/backend
    result=json.loads((root/"summary.json").read_text())
    check.require(set(result["results"])==set(check.CASES),"missing cases")
    for field in ("runner_sha256","source_sha256"):
        check.require(data[field]==result[field],"stale "+field)
    check.require(result["backend"]==backend,"wrong backend")
    for name,marker in result["results"].items():
        status=json.loads((root/name/"status.json").read_text())
        check.require(status["source_sha256"]==data["source_sha256"] and
                      status["runner_sha256"]==data["runner_sha256"] and
                      status["backend"]==backend and status["result"]==marker,"stale result")
        lines=(root/name/"test.log").read_text().splitlines()
        check.require(marker in lines and check.CASES[name][2+(backend=="cuda")] in marker,"marker")
        if backend=="cuda" and name in ("electrothermal","laser","surge"):
            data["notes"][name]=lines
    data[backend]=result["results"]
with Path(sys.argv[2]).open("x",encoding="utf-8",newline="\n") as f:
    f.write(json.dumps(data,indent=2,sort_keys=True)+"\n")
print("Review the summary and the test logs before committing.")
