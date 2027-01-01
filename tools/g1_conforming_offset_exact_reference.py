"""Exact binary64 Fraction proof of actual native cubic G1 edge incidence.
Run alongside the unchanged OCCT same-original-support offset comparator.
"""
import csv,json,pathlib,sys,struct
from fractions import Fraction as F
from collections import defaultdict
def q(x):
    return F.from_float(struct.unpack(">d",struct.pack(">Q",int(x)))[0])
root=pathlib.Path(sys.argv[1])
sheets={}
for row in csv.DictReader((root/"sheet.csv").open()):
    d=row["d"]
    sheets[d]=dict(V=int(row["V"]),E=int(row["E"]),F=int(row["F"]),quantum=q(row["quantum_bits"]))
    assert sheets[d]["V"]+sheets[d]["F"]==sheets[d]["E"]+1
    assert 0<float(row["bound"])<=.01 and float(row["margin"])>0
groups=defaultdict(list)
for row in csv.DictReader((root/"g1-edge-controls.csv").open()):
    d,face,edge,rev=row["d"],int(row["face"]),int(row["edge"]),row["reversed"]
    p=tuple(q(row[k]) for k in ("ex","ey","ez"));inside=tuple(q(row[k]) for k in ("ix","iy","iz"))
    quantum=sheets[d]["quantum"]
    assert quantum>0 and all((x/quantum).denominator==1 for x in p+inside)
    # Exact inward oriented normalized derivative control displacement.
    shift=tuple(a-b for a,b in zip(inside,p))
    groups[d,edge,face,rev].append((int(row["slot"]),p,shift))
edges=defaultdict(list)
for (d,e,face,rev),rows in groups.items():
    assert sorted(r[0] for r in rows)==list(range(4))
    ordered=sorted(rows)
    if rev=="true":ordered.reverse()
    else:assert rev=="false"
    edges[d,e].append((face,rev,tuple(r[1] for r in ordered),tuple(r[2] for r in ordered)))
result={}
for d,s in sheets.items():
    interior=0;boundary=0;face_uses=defaultdict(int)
    for e in range(s["E"]):
        uses=edges[d,e]
        for face,_,_,_ in uses:face_uses[face]+=1
        if len(uses)==1:boundary+=1;continue
        assert len(uses)==2
        a,b=uses
        assert a[0]!=b[0] and a[1]!=b[1] and a[2]==b[2]
        assert all(all(x==-y for x,y in zip(p,q)) for p,q in zip(a[3],b[3]))
        interior+=1
    assert len(face_uses)==s["F"] and all(n==4 for n in face_uses.values())
    assert interior>0
    result[d]=dict(exact_shared_edge_controls=4*interior,exact_normalized_transverse_control_identities=4*interior,interior_edges=interior,boundary_edges=boundary)
(root/"exact-g1-report.json").write_text(json.dumps(result,indent=2)+"\n")
print(json.dumps(result,indent=2))
