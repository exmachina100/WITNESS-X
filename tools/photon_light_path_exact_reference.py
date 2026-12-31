"""Independent exact Fraction line/plane/trim oracle for PHOTON-020."""
from fractions import Fraction as F
import json

def hit(z0, end_x, plate_z):
    t = (F(plate_z) - F(z0)) / (F(2) - F(z0))
    if not 0 < t < 1:
        return {"contact": False}
    x = F(end_x) * t
    u, v = x - F(1, 2), F(1, 2)
    if not 0 < u < 1:
        return {"contact": False}
    sign = (4*u - 2)**2 + (4*v - 2)**2 - 1
    return {"contact": True, "fraction": str(t), "uv": [str(u),str(v)],
            "implicit_sign": (sign>0)-(sign<0)}

r={"mirror_primary_plate_x": "-1", "mirror_secondary_plate_x":"1",
   "screen":hit(0,2,1),"aperture":hit(0,2,1),"beyond":hit(0,2,3),
   "edge_inside":hit(0,F("2.5")-F("0.0000000002"),1),
   "edge_outside":hit(0,F("2.5")+F("0.0000000002"),1),
   "edge_exact":hit(0,F("2.5"),1),"changed":hit(F(1,2),2,1)}
assert r["screen"]["fraction"]=="1/2" and r["screen"]["uv"]==["1/2","1/2"]
assert r["edge_inside"]["implicit_sign"]==-1 and r["edge_outside"]["implicit_sign"]==1
assert r["edge_exact"]["implicit_sign"]==0 and r["changed"]["implicit_sign"]==1
assert not r["beyond"]["contact"]
print(json.dumps(r,indent=2))
