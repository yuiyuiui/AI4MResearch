"""Check the component ranges of the trace estimates at m=6,...,199."""
import re
from pathlib import Path
import sys
def parse(name,first,last):
    f=Path(name).read_text()
    out={}
    for line in f.splitlines():
        if not line.startswith('OK '):raise ValueError(line)
        v={k:int(val) for k,val in re.findall(r'(\w+)=(\d+)',line)}
        if v['m'] in out or v['N']!=4096:raise ValueError(v)
        out[v['m']]=v
    if set(out)!=set(range(first,last+1)):raise ValueError(set(range(first,last+1))-set(out))
    return out
warp=parse(sys.argv[1],6,199)
near=parse(sys.argv[2],6,39)
for m,d in warp.items():
    if not (d["flow"]<=d["tangent"]<d["end"] and (d["start"]==near[m]["end"] and d["flow"]==0 if m<40 else d["start"]==d["flow"])):raise ValueError(d)
print("All comparison intervals match, m=6 to 199")
