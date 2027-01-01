"""Independent OCCT strict native edited-shell readback, public two-scale fixture."""
import itertools,json,math,pathlib,re,sys
from OCP.BRepAlgoAPI import BRepAlgoAPI_Fuse,BRepAlgoAPI_Cut,BRepAlgoAPI_Common
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepClass3d import BRepClass3d_SolidClassifier
from OCP.BRepGProp import BRepGProp
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox,BRepPrimAPI_MakeCylinder
from OCP.BRepBndLib import BRepBndLib
from OCP.Bnd import Bnd_Box
from OCP.GProp import GProp_GProps
from OCP.TopAbs import TopAbs_SOLID,TopAbs_SHELL,TopAbs_FACE,TopAbs_EDGE,TopAbs_VERTEX,TopAbs_WIRE,TopAbs_IN,TopAbs_OUT,TopAbs_ON
from OCP.TopExp import TopExp,TopExp_Explorer
from OCP.TopoDS import TopoDS
from OCP.TopTools import TopTools_IndexedMapOfShape
from OCP.STEPControl import STEPControl_Reader
from OCP.IFSelect import IFSelect_RetDone
from OCP.gp import gp_Ax2,gp_Pnt,gp_Dir

if len(sys.argv)!=3:raise SystemExit("usage: script STEP_DIRECTORY NATIVE_LOG")
directory=pathlib.Path(sys.argv[1]);tol=1e-6
native=re.findall(r'STRICT_LOW_DEGREE_STEP (\S+) bound=([-+0-9.eE]+) readback=([-+0-9.eE]+) rational_edges=(\d+)',open(sys.argv[2]).read())
assert len(native)==8 and {x[0] for x in native}=={f"{o}-{f}" for f in [1,4] for o in ["tool","Union","Difference","Intersection"]}

def one_solid(shape):
    x=TopExp_Explorer(shape,TopAbs_SOLID);assert x.More()
    s=TopoDS.Solid_s(x.Current());x.Next();assert not x.More()
    assert BRepCheck_Analyzer(s).IsValid()
    return s

def measure(s,eps=1e-14):
    v=GProp_GProps();a=GProp_GProps()
    ev=BRepGProp.VolumeProperties_s(s,v,eps,True,False)
    ea=BRepGProp.SurfaceProperties_s(s,a,eps)
    p=v.CentreOfMass()
    assert v.Mass()>0
    return dict(volume_mm3=v.Mass(),area_mm2=a.Mass(),centroid_mm=[p.X(),p.Y(),p.Z()],volume_integration_estimate=ev,area_integration_estimate=ea)

def count(s,k):
    m=TopTools_IndexedMapOfShape();TopExp.MapShapes_s(s,k,m);return m.Extent()
def topology(s):
    F=count(s,TopAbs_FACE);E=count(s,TopAbs_EDGE);V=count(s,TopAbs_VERTEX)
    it=TopExp_Explorer(s,TopAbs_FACE);h=0
    while it.More():h+=count(it.Current(),TopAbs_WIRE)-1;it.Next()
    e=V-E+F-h
    return dict(faces=F,edges=E,vertices=V,inner_rings=h,euler=e,genus=(2-e)//2,shells=count(s,TopAbs_SHELL))

def membership(ref,read):
    a=BRepClass3d_SolidClassifier(ref);b=BRepClass3d_SolidClassifier(read)
    box=Bnd_Box();BRepBndLib.Add_s(ref,box,False);bounds=box.Get()
    lo=bounds[:3];hi=bounds[3:];d=[max(hi[i]-lo[i],1.) for i in range(3)]
    matched=inside=outside=skipped=0
    for ijk in itertools.product(range(7),repeat=3):
        p=gp_Pnt(*(lo[i]-0.05*d[i]+ijk[i]/6*(hi[i]-lo[i]+0.1*d[i]) for i in range(3)))
        a.Perform(p,tol);b.Perform(p,tol)
        x,y=a.State(),b.State()
        if x==TopAbs_ON or y==TopAbs_ON: skipped+=1;continue
        assert x in (TopAbs_IN,TopAbs_OUT) and y==x
        matched+=1;inside+=x==TopAbs_IN;outside+=x==TopAbs_OUT
    assert matched and inside and outside
    return dict(matched=matched,inside=inside,outside=outside,boundary_skipped=skipped,mismatched=0)

ops={"Union":BRepAlgoAPI_Fuse,"Difference":BRepAlgoAPI_Cut,"Intersection":BRepAlgoAPI_Common}
rows=[]
for tag,bound,readbound,rational in native:
    name,f=tag.split("-");f=int(f)
    assert float(bound)<=tol and float(readbound)<=tol and int(rational)>0
    tool=BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(70*f,50*f,-90*f),gp_Dir(2,3,6)),50*f,250*f).Shape()
    if name=="tool":ref=one_solid(tool)
    else:
        box=BRepPrimAPI_MakeBox(174*f,250*f,60*f).Shape()
        q=ops[name](box,tool);assert q.IsDone();ref=one_solid(q.Shape())
    r=STEPControl_Reader();assert r.ReadFile(str(directory/f"{tag}.stp"))==IFSelect_RetDone
    assert r.TransferRoots()>0
    read=one_solid(r.OneShape())
    # These are integration accuracy requests, not geometric tolerance
    # changes. Rational NURBS readback at part size needs finer numerical
    # integration to satisfy the same fixed absolute comparison gate.
    a,b=measure(ref),measure(read)
    af,bf=measure(ref,1e-15),measure(read,1e-15)
    for coarse,fine in [(a,af),(b,bf)]:
        assert abs(coarse["volume_mm3"]-fine["volume_mm3"])<1e-4
        assert abs(coarse["area_mm2"]-fine["area_mm2"])<1e-4
        assert math.dist(coarse["centroid_mm"],fine["centroid_mm"])<=tol
    va=174*250*60*f**3;vb=math.pi*50**2*250*f**3;shared=math.pi*50**2*70*f**3
    exact_volume={"tool":vb,"Union":va+vb-shared,"Difference":va-shared,"Intersection":shared}[name]
    assert abs(a["volume_mm3"]-exact_volume)<1e-4 and abs(b["volume_mm3"]-exact_volume)<1e-4
    vd=abs(a["volume_mm3"]-b["volume_mm3"]);ad=abs(a["area_mm2"]-b["area_mm2"]);cd=math.dist(a["centroid_mm"],b["centroid_mm"])
    assert vd<1e-4 and ad<1e-4 and cd<=tol
    ta,tb=topology(ref),topology(read)
    assert ta["genus"]==tb["genus"] and ta["shells"]==tb["shells"]==1
    rows.append(dict(tag=tag,actual_occt_valid_one_solid=True,source_owner_rational_edges=int(rational),native_edge_bound_mm=float(bound),native_readback_seam_mm=float(readbound),reference=a,step_readback=b,analytic_volume_mm3=exact_volume,quadrature_refined_reference=af,quadrature_refined_readback=bf,volume_gap_mm3=vd,area_gap_mm2=ad,centroid_gap_mm=cd,reference_topology=ta,step_topology=tb,sampled_membership=membership(ref,read)))
print(json.dumps(dict(scope="public strict native edited-shell quadratic edge two-scale readback",cases=rows),indent=2))
