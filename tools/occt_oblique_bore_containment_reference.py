"""Independent actual OCCT classification plus exact rational transform inverse.

Original synthetic 100x80x25 stock and radius10 through bore, common rigid
3-4-5 rotation. This is not application body87 or a generic Boolean claim.
"""
from fractions import Fraction as F
import json
import math
import re
import sys
from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut
from OCP.BRepBuilderAPI import BRepBuilderAPI_Transform
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepClass3d import BRepClass3d_SolidClassifier
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCylinder
from OCP.TopAbs import TopAbs_IN, TopAbs_OUT, TopAbs_SOLID
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS
from OCP.gp import gp_Ax1, gp_Ax2, gp_Dir, gp_Pnt, gp_Trsf

d = 1 / 1024
cases = [
    ([60+d, 40+d, 12.5], True),
    ([60-d, 40+d, 12.5], False),
    ([50, 40, 12.5], False),
    ([10, 10, 12.5], True),
]
box=BRepPrimAPI_MakeBox(100,80,25).Shape()
cyl=BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(50,40,-5),gp_Dir(0,0,1)),10,40).Shape()
cut=BRepAlgoAPI_Cut(box,cyl)
assert cut.IsDone()
tr=gp_Trsf()
tr.SetRotation(gp_Ax1(gp_Pnt(0,0,0),gp_Dir(0,1,0)), math.atan2(0.6,0.8))
rotated=BRepBuilderAPI_Transform(cut.Shape(),tr,True).Shape()
assert BRepCheck_Analyzer(rotated).IsValid()
e=TopExp_Explorer(rotated,TopAbs_SOLID)
assert e.More()
solid=TopoDS.Solid_s(e.Current())
e.Next()
assert not e.More()
rows=[]
for local,expected in cases:
    p=[0.8*local[0]+0.6*local[2],local[1],-0.6*local[0]+0.8*local[2]]
    # Recover local coordinates with exact rational arithmetic in the
    # actual binary64 transform, not a rounded orthogonality assumption.
    a,b=F(0.8),F(0.6)
    x,y,z=map(F,p)
    scale=a*a+b*b
    x0,z0=(a*x-b*z)/scale,(b*x+a*z)/scale
    r2=(x0-50)**2+(y-40)**2
    # Strict squared radial separation from bore; exact comparison.
    assert abs(r2-100)>F(1,100)
    assert 0<x0<100 and 0<y<80 and 0<z0<25
    material=r2>100
    assert material==expected
    c=BRepClass3d_SolidClassifier(solid,gp_Pnt(*p),1e-6)
    state=c.State()
    assert state==(TopAbs_IN if expected else TopAbs_OUT)
    rows.append({"point_mm":p,"expected_material":expected,"occt_material":state==TopAbs_IN,"exact_radial_squared_margin_mm2":float(abs(r2-100))})
if len(sys.argv)!=2:
    raise SystemExit("usage: script NATIVE_LOG")
native=re.findall(r'OBLIQUE_CONTAINMENT (\[[^\]]+\]) expected=(true|false) actual=Some\((true|false)\)',open(sys.argv[1]).read())
assert len(native)==len(rows)
for (p,expected,actual),r in zip(native,rows):
    assert json.loads(p)==r["point_mm"]
    assert (expected=="true")==r["expected_material"]==(actual=="true")
    r["native_material"]=actual=="true"
print(json.dumps({"provider":"OCCT actual solid classification","valid_one_solid":True,"cases":rows,"scope":"independent original synthetic transform only"},indent=2))
