"""Independent OCCT validation of actual native world-size fillet STEP exchange."""
import sys, pathlib, math
from collections import Counter
from OCP.BRepAdaptor import BRepAdaptor_Curve, BRepAdaptor_Curve2d, BRepAdaptor_Surface
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
from OCP.IFSelect import IFSelect_RetDone
from OCP.STEPControl import STEPControl_Reader
from OCP.TopAbs import TopAbs_FACE,TopAbs_EDGE,TopAbs_VERTEX,TopAbs_SOLID
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS

def parts(shape,k,cast):
    it=TopExp_Explorer(shape,k)
    found=[]
    while it.More():
        v=cast(it.Current())
        if not any(v.IsSame(o) for o in found):
            found.append(v)
        it.Next()
    return found

def main(path, converged=False):
    reader=STEPControl_Reader()
    assert reader.ReadFile(str(pathlib.Path(path))) == IFSelect_RetDone
    assert reader.TransferRoots() > 0
    shape=reader.OneShape()
    solids=parts(shape,TopAbs_SOLID,TopoDS.Solid_s)
    assert len(solids)==1
    solid=solids[0]
    assert BRepCheck_Analyzer(solid,True).IsValid()
    faces=parts(solid,TopAbs_FACE,TopoDS.Face_s)
    edges=parts(solid,TopAbs_EDGE,TopoDS.Edge_s)
    vertices=parts(solid,TopAbs_VERTEX,TopoDS.Vertex_s)
    counts=(len(faces),len(edges),len(vertices))
    print("actual world box imported STEP topology",counts)
    assert counts==(26,56,32)
    edge_profiles=Counter()
    for e in edges:
        c=BRepAdaptor_Curve(e).BSpline()
        edge_profiles[(c.Degree(),c.IsRational(),c.NbPoles())]+=1
    assert edge_profiles=={(2,True,3):16,(3,False,4):24,(3,False,49):16}
    print("actual imported 3D curve profiles",sorted(edge_profiles.items()))
    surface_profiles=Counter()
    landmark_count=rational_count=0
    worst=rational_worst=0.
    for f in faces:
        s=BRepAdaptor_Surface(f)
        bs=s.BSpline()
        surface_profiles[(bs.UDegree(),bs.VDegree())]+=1
        it=TopExp_Explorer(f,TopAbs_EDGE)
        while it.More():
            e=TopoDS.Edge_s(it.Current())
            c=BRepAdaptor_Curve(e)
            p=BRepAdaptor_Curve2d(e,f)
            lo,hi=c.FirstParameter(),c.LastParameter()
            assert (lo,hi)==(p.FirstParameter(),p.LastParameter())
            for i in range(33):
                t=lo+(hi-lo)*i/32
                uv=p.Value(t)
                gap=c.Value(t).Distance(s.Value(uv.X(),uv.Y()))
                assert math.isfinite(gap)
                worst=max(worst,gap)
                landmark_count+=1
                if c.BSpline().Degree()==2:
                    rational_worst=max(rational_worst,gap)
                    rational_count+=1
            it.Next()
    assert surface_profiles=={(1,1):6,(2,1):12,(2,2):8}
    assert landmark_count==3696 and rational_count==1056
    assert worst<=1e-6 and rational_worst<=1e-6
    print("actual imported surface profiles",sorted(surface_profiles.items()))
    print("actual imported edge/pcurve landmarks",landmark_count,worst,"exact rational subset",rational_count,rational_worst)
    exact_v=9534383.46126325
    exact_a=338495.5712731289
    a=GProp_GProps()
    area_est=BRepGProp.SurfaceProperties_s(solid,a,1e-12)
    ae=abs(a.Mass()-exact_a)
    assert ae<1e-4
    # Always retain original ordinary adaptive comparator and its complete
    # convergence series. This is not a replacement frozen comparator:
    # the default strict raw lane still fails at the original tolerance.
    tolerances=(1e-6,1e-8,1e-10,1e-12,1e-13,1e-14,1e-15)
    gauss=[]
    for eps in tolerances:
        v=GProp_GProps()
        estimate=BRepGProp.VolumeProperties_s(solid,v,eps,False,False)
        error=abs(v.Mass()-exact_v)
        gauss.append((eps,estimate,v.Mass(),error))
        print("actual imported ordinary adaptive",eps,estimate,v.Mass(),error)
    raw=next(row for row in gauss if row[0]==1e-12)
    raw_pass=raw[3]<1e-5
    print("ordinary adaptive strict comparator", "GREEN" if raw_pass else "RED",
          "abs target 1e-5", "actual residual",raw[3],"area",a.Mass(),ae,area_est)
    if not converged:
        assert raw_pass
        return
    # Independent, explicit same-shape numerical method; retain exactly
    # the same absolute tolerances. Span and no-span estimates must agree.
    values=[]
    for eps in tolerances:
        for span in (False,True):
            q=GProp_GProps()
            estimate=BRepGProp.VolumePropertiesGK_s(solid,q,eps,False,span,False,False,False)
            error=abs(q.Mass()-exact_v)
            assert math.isfinite(estimate) and estimate>=0. and error<1e-5
            print("actual imported Gauss-Kronrod",eps,span,estimate,q.Mass(),error)
            values.append(q.Mass())
    assert max(values)-min(values)<1e-5
    print("actual world box OCCT imported STEP valid one solid; independent GK converged",values[-1],a.Mass(),abs(values[-1]-exact_v),ae)
    print("ordinary adaptive raw comparator remains", "GREEN" if raw_pass else "RED", "not changed by independent convergence evidence")


if __name__=="__main__":
    main(sys.argv[1],len(sys.argv)>2 and sys.argv[2]=="--converged")
