"""Actual independent OCCT sections of the exact dyadic graph fixtures."""
import json,sys
import OCP
from OCP.BRepAlgoAPI import BRepAlgoAPI_Section
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
from OCP.BRepAdaptor import BRepAdaptor_Curve
from OCP.Geom import Geom_BezierSurface
from OCP.TColgp import TColgp_Array2OfPnt
from OCP.TopAbs import TopAbs_EDGE,TopAbs_VERTEX
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS
from OCP.gp import gp_Pnt
def face(c,s,reversed_swap,rotate=False):
 p=TColgp_Array2OfPnt(1,3,1,3)
 for j in range(3):
  for i in range(3):
   iu,iv=(2-j,i) if reversed_swap else (i,j)
   u,v=iu/2,iv/2
   q=c[0]*(iu==2)+c[1]*u*v+c[2]*(iv==2)+c[3]*u+c[4]*v+c[5]
   xyz=[s*(1+2*u+.5*v),s*(-2-.25*u+3*v),s*(.125*u-.25*v+q)]
   if rotate:xyz=[xyz[2],xyz[0],xyz[1]]
   p.SetValue(i+1,j+1,gp_Pnt(*xyz))
 return BRepBuilderAPI_MakeFace(Geom_BezierSurface(p),1e-9).Face()
def count(shape,kind):
 e=TopExp_Explorer(shape,kind);n=0
 while e.More():n+=1;e.Next()
 return n
def audit():
 assert OCP.__version__=="7.8.1.1"
 eps=2**-40
 cases=[("tiny-loop",[1,0,1,-1,-1,.5-eps],1,True,False,"closed_ellipse"),
        ("isolated-tangency",[1,0,1,-1,-1,.5],1,True,False,"isolated_tangency"),
        ("tiny-miss",[1,0,1,-1,-1,.5+eps],1,True,False,"disjoint"),
        ("tilted-ellipse",[2,1,1.5,-2.125,-2.25,.28125+.234375+.5859375-.015625],16,True,False,"closed_ellipse"),
        ("tilted-swapped",[2,1,1.5,-2.125,-2.25,.28125+.234375+.5859375-.015625],16,True,True,"closed_ellipse"),
        ("rational-center-tangency",[9,0,1,-6,-1,1.25],1,False,False,"isolated_tangency"),
        ("outside-center",[1,0,1,-3,-1,2.5-.015625],1,False,False,"disjoint"),
        ("boundary-touch",[1,0,1,-1,-1,.25],1,False,False,"bounded_refusal"),
        ("ordinary-circle",[1,0,1,-1,-1,.5-.015625],1,True,False,"closed_ellipse"),
        ("coordinate-permuted",[1,0,1,-1,-1,.5-.015625],1,True,False,"closed_ellipse")]
 rows=[]
 for name,c,s,rev,swap,truth in cases:
  rotate=name=="coordinate-permuted"
  a,b=face(c,s,False,rotate),face([0]*6,s,rev,rotate)
  if swap:a,b=b,a
  sec=BRepAlgoAPI_Section(a,b,False);sec.Approximation(True);sec.Build()
  if not sec.IsDone():
   rows.append(dict(case=name,analytic_truth=truth,done=False));continue
  shape=sec.Shape();e=TopExp_Explorer(shape,TopAbs_EDGE);res=0.;stations=0;closed_edges=0;max_end_gap=0.
  while e.More():
   curve=BRepAdaptor_Curve(TopoDS.Edge_s(e.Current()));lo,hi=curve.FirstParameter(),curve.LastParameter()
   gap=curve.Value(lo).Distance(curve.Value(hi));max_end_gap=max(max_end_gap,gap)
   if gap<=1e-7:closed_edges+=1
   for i in range(101):
    p=curve.Value(lo+(hi-lo)*i/100)
    xyz=[p.X(),p.Y(),p.Z()]
    if rotate:xyz=[xyz[1],xyz[2],xyz[0]]
    x,y=xyz[0]/s-1,xyz[1]/s+2
    u,v=(3*x-.5*y)/6.125,(.25*x+2*y)/6.125
    q=c[0]*u*u+c[1]*u*v+c[2]*v*v+c[3]*u+c[4]*v+c[5]
    res=max(res,abs(q)*s,abs(xyz[2]-s*(.125*u-.25*v)));stations+=1
   e.Next()
  row=dict(case=name,analytic_truth=truth,done=True,edges=count(shape,TopAbs_EDGE),vertices=count(shape,TopAbs_VERTEX),stations=stations,max_analytic_residual_mm=res,closed_edges_by_endpoint_gap=closed_edges,max_edge_endpoint_gap_mm=max_end_gap)
  if name in {"tilted-ellipse","tilted-swapped","ordinary-circle","coordinate-permuted"}:
   assert row["edges"]==1 and closed_edges==1 and stations==101 and res<=1e-7,row
  elif truth=="disjoint":
   assert row["edges"]==0 and row["vertices"]==0,row
  print(row);rows.append(row)
 with open(sys.argv[1],"w") as f:json.dump(dict(occt_version=OCP.__version__,rows=rows,formal_score=None),f,indent=2)
if __name__=="__main__":audit()
