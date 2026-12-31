"""Independent OCCT section of the exact affine test box inputs."""
import json, math, sys
import OCP
from OCP.BRepAlgoAPI import BRepAlgoAPI_Section
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
from OCP.BRepAdaptor import BRepAdaptor_Curve
from OCP.Geom import Geom_BezierSurface
from OCP.TColgp import TColgp_Array2OfPnt
from OCP.TopAbs import TopAbs_EDGE
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS
from OCP.gp import gp_Pnt
def face(p,u,v,box):
    poles=TColgp_Array2OfPnt(1,2,1,2)
    for i in range(2):
        for j in range(2):
            poles.SetValue(i+1,j+1,gp_Pnt(*[p[k]+i*u[k]+j*v[k] for k in range(3)]))
    surf=Geom_BezierSurface(poles)
    return BRepBuilderAPI_MakeFace(surf,*box[0],*box[1],1e-9).Face()
def section(a,b):
    result=BRepAlgoAPI_Section(a,b,False);result.Approximation(True);result.Build()
    if not result.IsDone():raise RuntimeError("section not done")
    e=TopExp_Explorer(result.Shape(),TopAbs_EDGE);out=[]
    while e.More():
        c=BRepAdaptor_Curve(TopoDS.Edge_s(e.Current()));points=[]
        for t in [c.FirstParameter(),c.LastParameter()]:
            p=c.Value(t); points.append([p.X(),p.Y(),p.Z()])
        out.append(points);e.Next()
    return out
def main():
    a=face([0,0,0],[1,0,0],[0,1,0],[[.25,.75],[.25,.75]])
    b=face([0,.5,-.5],[1,0,0],[0,0,1],[[.125,.875],[.25,.75]])
    c=face([0,0,0],[2,0,2],[0,2,0],[[.25,.75],[.25,.75]])
    d=face([0,1,-1],[2,0,2],[0,0,4],[[.125,.875],[.125,.375]])
    rows=[]
    for name,x,y,expected in [("orthogonal",a,b,[[.25,.5,0],[.75,.5,0]]),("swapped",b,a,[[.25,.5,0],[.75,.5,0]]),("skew",c,d,[[.5,1,.5],[1.5,1,1.5]])]:
        e=section(x,y);assert len(e)==1
        gap=min(max(math.dist(e[0][i],expected[(i+j)%2]) for i in range(2)) for j in range(2))
        assert gap<=1e-8
        rows.append(dict(case=name,matched=True,edges=len(e),world_endpoint_gap_mm=gap))
    p=face([0,0,0],[1,0,0],[0,1,0],[[0,1],[0,1]])
    q=face([0,0,2**-40],[1,0,0],[0,1,0],[[0,1],[0,1]])
    rows.append(dict(case="sub-tolerance-parallel",analytically_disjoint=True,occt_edges=len(section(p,q)),comparison_not_scored=True))
    with open(sys.argv[1],"w") as f:json.dump(dict(occt_version=OCP.__version__,rows=rows,formal_score=None),f,indent=2)
    print(rows)
if __name__=="__main__":main()
