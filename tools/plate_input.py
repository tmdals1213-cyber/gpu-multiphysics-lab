"""Extract a *new* FEM fixture without overwriting the tracked reference."""
import csv,math,sys
from pathlib import Path

if len(sys.argv)!=3:
    raise SystemExit("usage: python tools/plate_input.py trace.csv generated.h")
with Path(sys.argv[1]).open(newline="") as f:
    data=[r for r in csv.DictReader(f) if float(r["t"]) in (70.,130.)]
if [(int(r["mode"]),float(r["t"])) for r in data]!=[(0,70),(0,130),(1,70),(1,130)]:
    raise ValueError("Expected ordered fixed and controlled observations at 70 and 130 seconds")
lines=["// Temperature fixture in kelvin.",
       "FN inline void loadBC(int i,double &a,double &b,double &c){"]
for j,r in enumerate(data):
    a,b,c=(float(r[k])+273.15 for k in ("plateA_C","plateB_C","return_C"))
    if not all(math.isfinite(t) and t>0 for t in (a,b,c)):
        raise ValueError("Invalid absolute temperature")
    lines.append(f" if(i=={j}){{a={a:.9f};b={b:.9f};c={c:.9f};}}")
with Path(sys.argv[2]).open("x",encoding="utf8",newline="\n") as output:
    output.write("\n".join(lines+["}",""]))
