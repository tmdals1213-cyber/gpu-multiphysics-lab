"""List scoped evidence. An empty or stale record never satisfies a release gate."""
import argparse
import json
import subprocess
import sys
import extension
from pathlib import Path

root = Path(__file__).resolve().parents[1]
base = root/"validation"
index = json.loads((base/"status.json").read_text(encoding="utf-8"))
ev = json.loads((root/"verification"/"small.json").read_text(encoding="utf-8"))
parser = argparse.ArgumentParser()
parser.add_argument("--require", choices=("small","scale","experiment"))
parser.add_argument("--case", choices=tuple(index))
args = parser.parse_args()
if subprocess.run([sys.executable,str(root/"check.py"),"--audit"]).returncode:
    sys.exit("Small evidence is stale. Re-run both backends before citing results.")
extra = {p.stem[:-5] for p in extension.BASE.glob("*_test.cu")}
if set(ev["cpu"]) & extra or (set(ev["cpu"]) | extra) != set(index):
    sys.exit("Verification and validation inventories disagree")

def accepted(item, kind, link, fingerprint):
    if link is None:
        return False
    path=(base/link).resolve()
    if path.parent!=(base/"reviewed").resolve() or not path.is_file():
        return False
    data=json.loads(path.read_text(encoding="utf-8"))
    fields=("scope","reviewer","date","reference","observable","criterion","measured_error","limitations")
    return (data.get("case")==item and data.get("kind")==kind and
            data.get("source_sha256")==fingerprint and
            data.get("decision")=="accepted" and
            all(str(data.get(k,"")).strip() and data.get(k) is not None for k in fields))

missing=[]
for item, record in index.items():
    if args.case and args.case!=item:
        continue
    if not (base/record["plan"]).is_file():
        sys.exit("Missing plan for "+item)
    proof=extension.read_record(item) if item in extra else ev
    state={"small":bool(proof.get("cpu") and proof.get("cuda"))}
    for kind in ("scale","experiment"):
        state[kind]=state["small"] and accepted(item,kind,record[kind],proof["source_sha256"])
    print(item," ".join(k+"="+("recorded" if v else "pending") for k,v in state.items()))
    if args.require and not state[args.require]:
        missing.append(item)
if missing:
    print("Pending",args.require,", ".join(missing))
    sys.exit(3)
