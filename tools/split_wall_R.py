"""Different deposit resistance on the front and rear part of the boiler walls (patch 'walls').
Front = wall faces with x < x_split (vertical duct bottom, turn, left hopper, ceiling before the evaporator).
Needs 0/C with face centres (foamPostProcess -func writeCellCentres -time 0). Edits h of the externalTemperature
BC in 0/T (h = 1/(1/800 + R), as in make_case_of14.py).
    python tools/split_wall_R.py <case> <x_split> <R_front> <R_rear>"""
import re, sys
from pathlib import Path
case, xs, rf, rr = Path(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4])
ctxt = (case / "0/C").read_text()
blk = ctxt[ctxt.index("boundaryField"):]
w = blk[re.search(r"\n\s+walls\s*\n\s*\{", blk).start():]
m = re.search(r"value\s+nonuniform\s+List<vector>\s*(\d+)\s*\(", w)
n = int(m.group(1))
xc = [float(v.split()[0]) for v in re.findall(r"\(([^()]+)\)", w[m.end():])[:n]]
h = lambda R: 1 / (1 / 800 + R)
vals = [h(rf) if x < xs else h(rr) for x in xc]
nf = sum(x < xs for x in xc)
T = (case / "0/T").read_text()
i = T.index("boundaryField"); j = re.search(r"\n\s+walls\s*\n\s*\{", T[i:]).start() + i
k = T.index("}", j)
seg = T[j:k]
seg2, cnt = re.subn(r"h\s+uniform\s+[0-9.eE+-]+;", "h nonuniform List<scalar> %d\n(\n%s\n);" % (n, "\n".join(f"{v:.6g}" for v in vals)), seg)
assert cnt == 1, "h uniform not found in walls"
(case / "0/T").write_text(T[:j] + seg2 + T[k:])
(case / "case_info.txt").open("a").write(f"wall_R_split x<{xs}: front {rf} ({nf} faces), rear {rr} ({n - nf} faces)\n")
print(f"walls: {nf} front faces (R {rf}), {n - nf} rear faces (R {rr})")
