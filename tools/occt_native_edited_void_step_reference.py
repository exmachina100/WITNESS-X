"""Independent closed curved void material STEP validation, public synthetic inputs."""
import itertools,json,math,pathlib,re,sys
from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepClass3d import BRepClass3d_SolidClassifier
from OCP.BRepGProp import BRepGProp
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox,BRepPrimAPI_MakeCylinder
from OCP.GProp import GProp_GProps
from OCP.TopAbs import TopAbs_SOLID,TopAbs_SHELL,TopAbs_IN,TopAbs_OUT
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS
from OCP.STEPControl import STEPControl_Reader
from OCP.IFSelect import IFSelect_RetDone
from OCP.gp import gp_Ax2,gp_Pnt,gp_Dir

TOL=1e-6
if len(sys.argv)!=3: raise SystemExit('usage: script STEP_DIRECTORY NATIVE_LOG')
root=pathlib.Path(sys.argv[1]); native={int(n):[float(x) for x in row] for n,*row in re.findall(r'NATIVE_VOID_STEP count=(\d+) volume=([-+0-9.eE]+) area=([-+0-9.eE]+) centroid=([-+0-9.eE]+),([-+0-9.eE]+),([-+0-9.eE]+) bound=([-+0-9.eE]+)',open(sys.argv[2]).read())}
assert set(native)=={1,2}
shapes=[((96.,94.,70.),(1.,2.,3.),24.,80.),((210.,160.,60.),(1.,-1.,2.),16.,65.)]

def solid(shape):
    e=TopExp_Explorer(shape,TopAbs_SOLID);assert e.More();s=TopoDS.Solid_s(e.Current());e.Next();assert not e.More()
    assert BRepCheck_Analyzer(s).IsValid();return s

def measure(s,eps=1e-14):
    v=GProp_GProps();a=GProp_GProps();BRepGProp.VolumeProperties_s(s,v,eps,True,False);BRepGProp.SurfaceProperties_s(s,a,eps)
    p=v.CentreOfMass();return [v.Mass(),a.Mass(),p.X(),p.Y(),p.Z()]

def shell_signs(s):
    e=TopExp_Explorer(s,TopAbs_SHELL);v=[]
    while e.More():
        q=GProp_GProps();BRepGProp.VolumeProperties_s(TopoDS.Shell_s(e.Current()),q,1e-14,True,False);v.append(q.Mass());e.Next()
    return sorted(v)

def close(a,b):
    assert abs(a[0]-b[0])<1e-4 and abs(a[1]-b[1])<1e-4 and math.dist(a[2:5],b[2:5])<=TOL,(a,b)

def center(p,d,r,h):
    l=math.hypot(*d);return tuple(p[i]+h/2*d[i]/l for i in range(3))

rows=[]
ref=solid(BRepPrimAPI_MakeBox(320,260,240).Shape())
for n,(p,d,r,h) in enumerate(shapes,1):
    tool=BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(*p),gp_Dir(*d)),r,h).Shape();b=BRepAlgoAPI_Cut(ref,tool);assert b.IsDone();ref=solid(b.Shape())
    reader=STEPControl_Reader();assert reader.ReadFile(str(root/f'void-{n}.stp'))==IFSelect_RetDone;assert reader.TransferRoots()>0;read=solid(reader.OneShape())
    a,b=measure(ref),measure(read);close(a,measure(ref,1e-15));close(b,measure(read,1e-15));close(a,b);close(b,native[n][:5]);assert native[n][-1]<=TOL
    stock_v=320*260*240;stock_a=2*(320*260+260*240+320*240)
    cv=[math.pi*z[2]**2*z[3] for z in shapes[:n]];ca=[2*math.pi*z[2]*(z[2]+z[3]) for z in shapes[:n]]
    exact_v=stock_v-sum(cv);exact_a=stock_a+sum(ca);exact_c=[(stock_v*v-sum(w*center(*z)[i] for w,z in zip(cv,shapes[:n])))/exact_v for i,v in enumerate((160,130,120))]
    close(a,[exact_v,exact_a,*exact_c]);close(b,[exact_v,exact_a,*exact_c])
    signs_a,signs_b=shell_signs(ref),shell_signs(read)
    expected=sorted([-x for x in cv]+[stock_v]);assert len(signs_a)==len(signs_b)==n+1
    assert max(abs(x-y) for x,y in zip(signs_a,expected))<1e-4 and max(abs(x-y) for x,y in zip(signs_b,expected))<1e-4
    cl,cr=BRepClass3d_SolidClassifier(ref),BRepClass3d_SolidClassifier(read)
    def check(pt,expected=None):
        point=gp_Pnt(*pt);cl.Perform(point,TOL);cr.Perform(point,TOL);x,y=cl.State(),cr.State();assert x in (TopAbs_IN,TopAbs_OUT) and y==x,(pt,x,y)
        if expected is not None:assert x==expected,(pt,x,expected)
        return x==TopAbs_IN
    inside=outside=0
    for i,j,k in itertools.product(range(7),repeat=3):
        # Deliberately avoid sampling on the stock boundary.
        pt=(-11+i*57.1,-13+j*47.3,-17+k*44.9);v=check(pt);inside+=v;outside+=not v
    check((10,10,10),TopAbs_IN);check((-5,-5,-5),TopAbs_OUT)
    for i,z in enumerate(shapes):check(center(*z),TopAbs_OUT if i<n else TopAbs_IN)
    assert inside and outside
    rows.append(dict(cavities=n,valid_one_material_solid=True,signed_shell_volume_reference=signs_a,signed_shell_volume_readback=signs_b,reference=a,readback=b,analytic=[exact_v,exact_a,*exact_c],native=native[n],membership=dict(inside=inside,outside=outside,explicit_cavity_material_outside_witnesses=4,mismatches=0)))
print(json.dumps(dict(scope='public synthetic closed oblique cylindrical cavities in one material BREP_WITH_VOIDS',cases=rows),indent=2))
