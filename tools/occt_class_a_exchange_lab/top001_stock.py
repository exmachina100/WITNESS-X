"""Actual stock OCCT classification of unchanged frozen TOP-001 UV input.
No timing comparison: native exact gate measured on different hardware.
"""
import json,math
from fractions import Fraction as F
from pathlib import Path
from panel_stock import c2,surf,sig,ssig,wire,make_face,elements,coords,valid,UV,version
from OCP.BRepAdaptor import BRepAdaptor_Curve2d,BRepAdaptor_Surface
from OCP.BRepClass import BRepClass_FaceClassifier
from OCP.TopAbs import TopAbs_IN,TopAbs_OUT,TopAbs_ON,TopAbs_FACE,TopAbs_EDGE,TopAbs_VERTEX,TopAbs_WIRE
from OCP.TopoDS import TopoDS
from OCP.gp import gp_Pnt2d
OUTER=[(.125,.125),(.875,.125),(.875,.875),(.625,.875),(.625,.375),(.375,.375),(.375,.875),(.125,.875)]
CENTER=(.25,.5625);R=.0625
D=[(1.,0.),(0.,1.),(-1.,0.),(0.,-1.)]
DOMAIN=(0.,1.)
def expected(x,y):
 x,y=F.from_float(x),F.from_float(y)
 outer=F(1,8)<=x<F(7,8) and F(1,8)<=y<F(7,8)
 notch=F(3,8)<=x<F(5,8) and y>F(3,8)
 hole=(x-F(1,4))**2+(y-F(9,16))**2<F(1,16)**2
 return TopAbs_IN if outer and not notch and not hole else TopAbs_OUT
def fixture():
 # Actual original exact UV controls, not tessellated or replaced by
 # analytic circle primitive. Planar affine unit support only embeds UV.
 s=surf([[(0.,0.,0.),(1.,0.,0.)],[(0.,1.,0.),(1.,1.,0.)]],[[1.,1.],[1.,1.]],(1,1),((0.,1.),(0.,1.)))
 outer=[c2([a,b],[1.,1.],DOMAIN,1) for a,b in zip(OUTER,OUTER[1:]+OUTER[:1])]
 def p(d):return (CENTER[0]+R*d[0],CENTER[1]+R*d[1])
 hole=[c2([p(a),p((a[0]+b[0],a[1]+b[1])),p(b)],[1.,math.sqrt(.5),1.],DOMAIN,2) for a,b in zip(D,D[1:]+D[:1])]
 original=[sig(c) for c in outer+hole];orig=ssig(s)
 f,raw=make_face(s,wire(s,outer,DOMAIN),wire(s,hole,DOMAIN))
 assert raw["validated_BRepCheck"] and raw["validated_BRepCheck_exact"] and raw["BuildCurves3d"]
 assert ssig(s)==orig and [sig(c) for c in outer+hole]==original
 assert ssig(BRepAdaptor_Surface(f,False).BSpline())==orig
 actual=[sig(BRepAdaptor_Curve2d(TopoDS.Edge_s(e),f).BSpline()) for e in elements(f,TopAbs_EDGE)]
 assert sorted(map(str,actual))==sorted(map(str,original))
 inv={n:len(elements(f,k)) for n,k in [("faces",TopAbs_FACE),("wires",TopAbs_WIRE),("edges",TopAbs_EDGE),("vertices",TopAbs_VERTEX)]}
 assert inv=={"faces":1,"wires":2,"edges":12,"vertices":12}
 return f,dict(raw=raw,inventory=inv,original_pcurves=original,actual_original_pcurves_retained=len(actual),support=orig)
def main():
 points=[((i%64)/64+1/128,(i//64)/64+1/128) for i in range(4096)]
 expected_states=[expected(*p) for p in points]
 assert sum(s==TopAbs_IN for s in expected_states)==1740
 cardinal=[(CENTER[0]+R*x,CENTER[1]+R*y) for x,y in D]
 trials=[];first=None
 for trial in range(13):
  f,proof=fixture();states=[BRepClass_FaceClassifier(f,gp_Pnt2d(*p),UV).State() for p in points]
  mismatch=[i for i,(a,b) in enumerate(zip(states,expected_states)) if a!=b]
  on=[BRepClass_FaceClassifier(f,gp_Pnt2d(*p),UV).State() for p in cardinal]
  assert not mismatch and on==[TopAbs_ON]*4
  if first is None:first=proof
  else:assert proof==first
  trials.append(dict(trial=trial,warmup=trial<3,inside=sum(x==TopAbs_IN for x in states),outside=sum(x==TopAbs_OUT for x in states),mismatches=len(mismatch),cardinal=[x.name for x in on]))
 r=dict(fixture="WX-K100-TOP-001",ocp_version=version,scope="actual same original UV rational classifier; no timing or RSS comparison, no broad CAD parity",trials=trials,points_per_trial=4096,grid_classifications=4096*13,cardinal=4*13,expected_inside=1740,mismatches=0,proof=first)
 Path(__file__).with_name("top001-stock-actual.json").write_text(json.dumps(r,indent=2)+"\n")
 print(json.dumps({k:v for k,v in r.items() if k not in ("trials","proof")},indent=2))
if __name__=="__main__":main()
