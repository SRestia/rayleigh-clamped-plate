"""Verify record coverage and compare with the two earlier runs."""
import re
from pathlib import Path
base=Path(__file__).resolve().parents[1]/"logs"
def read(path):
    lines=(base/path).read_text(encoding="utf-8-sig").splitlines()
    assert re.fullmatch(r"Elapsed [0-9.]+s",lines[-1])
    return lines[:-1]
a=read("all.txt")
assert len(a)==1500
for i,line in enumerate(a,1):
    m=re.fullmatch(r"n=(\d+) N=(\d+) bits=(\d+) k=(\d+\.\d+) error-ratio<(1/3|2\^\(-(\d+)\)) PASS",line)
    assert m and tuple(map(int,m.groups()[:3]))==(i,3*i//4+72,9*i//4+256)
    assert m[5]=="1/3" if i<=2 else int(m[6])>=208
assert a==read("low.txt")+read("finite.txt")
print("PASS 1..1500, all records match the two earlier runs.")

