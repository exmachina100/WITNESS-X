from pathlib import Path
import hashlib,json,math,sys
import OCP
from OCP.gp import gp_Pnt,gp_Dir,gp_Ax2
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox,BRepPrimAPI_MakeCylinder,BRepPrimAPI_MakeCone
from OCP.STEPControl import STEPControl_Controller, STEPControl_Writer,STEPControl_AsIs,STEPControl_Reader
from OCP.Interface import Interface_Static
from OCP.IFSelect import IFSelect_RetDone
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.GProp import GProp_GProps
from OCP.BRepGProp import BRepGProp
from OCP.TopAbs import TopAbs_SOLID,TopAbs_FACE,TopAbs_EDGE,TopAbs_VERTEX,TopAbs_SHELL
from OCP.TopExp import TopExp
from OCP.TopTools import TopTools_IndexedMapOfShape
from OCP.BRep import BRep_Tool
from OCP.BRepAdaptor import BRepAdaptor_Surface
from OCP.TopoDS import TopoDS

def metric(s):
 v,a=GProp_GProps(),GProp_GProps()
 BRepGProp.VolumeProperties_s(s,v,1e-12); BRepGProp.SurfaceProperties_s(s,a,1e-12)
 p=v.CentreOfMass()
 counts=[]
 maps=[]
 for k in [TopAbs_SOLID,TopAbs_FACE,TopAbs_EDGE,TopAbs_VERTEX]:
  m=TopTools_IndexedMapOfShape(); TopExp.MapShapes_s(s,k,m); counts.append(m.Extent());maps.append(m)
 degenerate=sum(1 for i in range(1,maps[2].Extent()+1) if BRep_Tool.Degenerated_s(TopoDS.Edge_s(maps[2].FindKey(i))))
 kinds=[int(BRepAdaptor_Surface(TopoDS.Face_s(maps[1].FindKey(i))).GetType()) for i in range(1,maps[1].Extent()+1)]
 return dict(valid=BRepCheck_Analyzer(s).IsValid(),topology=counts,degenerate_edges=degenerate,face_kinds=kinds,volume_mm3=v.Mass(),area_mm2=a.Mass(),centroid_mm=[p.X(),p.Y(),p.Z()])
def read_shape(p):
 r=STEPControl_Reader();assert r.ReadFile(str(p))==IFSelect_RetDone
 assert r.TransferRoots()>0
 return r.OneShape()
def read(p):
 return metric(read_shape(p))
def gen(out):
 out.mkdir(parents=True,exist_ok=True)
 ax=gp_Ax2(gp_Pnt(25,-15,10),gp_Dir(.2,.4,.8),gp_Dir(.8,-.5,.05))
 shapes={
 'box_ap214_mm':(BRepPrimAPI_MakeBox(ax,120.,80.,50.).Shape(),'AP214IS','MM'),
 # OCCT writer's numeric source coordinates are in the chosen file unit;
 # independent STEPControl_Reader evaluates the true physical mm geometry.
 'box_ap214_inch':(BRepPrimAPI_MakeBox(gp_Ax2(gp_Pnt(1.,-.5,.4),gp_Dir(.2,.4,.8),gp_Dir(.8,-.5,.05)),4.,3.,2.).Shape(),'AP214IS','INCH'),
 'box_ap242_inch':(BRepPrimAPI_MakeBox(gp_Ax2(gp_Pnt(1.,-.5,.4),gp_Dir(.2,.4,.8),gp_Dir(.8,-.5,.05)),4.,3.,2.).Shape(),'AP242DIS','INCH'),
 'cylinder_ap214_mm':(BRepPrimAPI_MakeCylinder(ax,35.,90.).Shape(),'AP214IS','MM'),
 'cone_frustum_ap214_mm':(BRepPrimAPI_MakeCone(ax,15.,40.,75.).Shape(),'AP214IS','MM'),
 'cone_apex_ap214_mm':(BRepPrimAPI_MakeCone(ax,0.,30.,60.).Shape(),'AP214IS','MM'),
 'cone_decreasing_ap214_mm':(BRepPrimAPI_MakeCone(ax,40.,15.,75.).Shape(),'AP214IS','MM'),
 'cone_apex_decreasing_ap214_mm':(BRepPrimAPI_MakeCone(ax,30.,0.,60.).Shape(),'AP214IS','MM'),
 }
 rows={}
 for name,(s,schema,unit) in shapes.items():
  STEPControl_Controller.Init_s()
  assert Interface_Static.SetCVal_s('write.step.schema',schema)
  assert Interface_Static.SetCVal_s('write.step.unit',unit)
  w=STEPControl_Writer(); assert w.Transfer(s,STEPControl_AsIs)==IFSelect_RetDone
  p=out/(name+'.step');assert w.Write(str(p))==IFSelect_RetDone
  rows[name]=dict(source=metric(s),read=read(p),schema=schema,unit=unit)
 (out/'manifest.json').write_text(json.dumps(rows,indent=2))
 print(json.dumps(rows,indent=2))

def surface_adaptors(shape):
 m=TopTools_IndexedMapOfShape();TopExp.MapShapes_s(shape,TopAbs_FACE,m)
 return [BRepAdaptor_Surface(TopoDS.Face_s(m.FindKey(i))) for i in range(1,m.Extent()+1)]
def xyz(p): return [p.X(),p.Y(),p.Z()]
def dot(a,b): return sum(x*y for x,y in zip(a,b))
def sub(a,b): return [a[i]-b[i] for i in range(3)]
def support_distance(s,p):
 k=int(s.GetType())
 if k==0:
  plane=s.Plane()
  return abs(dot(sub(p,xyz(plane.Location())),xyz(plane.Axis().Direction())))
 shape=s.Cylinder() if k==1 else s.Cone()
 o=xyz(shape.Location());n=xyz(shape.Axis().Direction())
 d=sub(p,o);z=dot(d,n)
 radial=math.sqrt(sum((d[i]-z*n[i])**2 for i in range(3)))
 if k==1: return abs(radial-shape.Radius())
 assert k==2
 alpha=shape.SemiAngle()
 return abs(radial-(shape.RefRadius()+z*math.tan(alpha)))*abs(math.cos(alpha))
def sampled_support_gap(source,target):
 # Independent 7x7 positions on each actual face's OCCT bounded native
 # domain, compared to candidate analytic support of matching kind.
 a=surface_adaptors(source);b=surface_adaptors(target);gaps=[]
 for s in a:
  pts=[xyz(s.Value(s.FirstUParameter()+(s.LastUParameter()-s.FirstUParameter())*i/6,
                   s.FirstVParameter()+(s.LastVParameter()-s.FirstVParameter())*j/6))
       for i in range(7) for j in range(7)]
  q=min(max(support_distance(t,p) for p in pts) for t in b if t.GetType()==s.GetType())
  gaps.append(q)
 return max(gaps)
def verify(actual_dir,output_dir):
 paths={
  "box":"box_ap214_mm.step","inch":"box_ap214_inch.step","cylinder":"cylinder_ap214_mm.step",
  "frustum":"cone_frustum_ap214_mm.step","frustum_dec":"cone_decreasing_ap214_mm.step",
  "apex":"cone_apex_ap214_mm.step","apex_dec":"cone_apex_decreasing_ap214_mm.step",
  "xde":"xde_box_ap214.step",
 }
 rows={}
 for name,filename in paths.items():
  a=read_shape(actual_dir/filename);b=read_shape(output_dir/(name+".step"))
  x,y=metric(a),metric(b)
  assert x["valid"] and y["valid"] and x["topology"]==y["topology"],(name,x,y)
  assert sorted(x["face_kinds"])==sorted(y["face_kinds"]),name
  assert x["degenerate_edges"]==y["degenerate_edges"],name
  vg=abs(x["volume_mm3"]-y["volume_mm3"]);ag=abs(x["area_mm2"]-y["area_mm2"])
  cg=math.sqrt(sum((a-b)**2 for a,b in zip(x["centroid_mm"],y["centroid_mm"])))
  sg=max(sampled_support_gap(a,b),sampled_support_gap(b,a))
  assert x["volume_mm3"]>0 and y["volume_mm3"]>0
  assert vg<=1e-5 and ag<=1e-4 and cg<=1e-5 and sg<=1e-6,(name,vg,ag,cg,sg)
  rows[name]=dict(original=x,reexport=y,original_sha256=hashlib.sha256((actual_dir/filename).read_bytes()).hexdigest(),reexport_sha256=hashlib.sha256((output_dir/(name+".step")).read_bytes()).hexdigest(),volume_gap_mm3=vg,area_gap_mm2=ag,centroid_gap_mm=cg,sampled_support_gap_mm=sg)
 return dict(occt_version=OCP.__version__,method="actual original and native re-export STEPControl_Reader; BRepCheck; exact-geometry adaptive mass and bidirectional 7x7 analytic support residual",results=rows)
if __name__=='__main__':
 if sys.argv[1]=='gen':gen(Path(sys.argv[2]))
 elif sys.argv[1]=='verify': print(json.dumps(verify(Path(sys.argv[2]),Path(sys.argv[3])),indent=2))
 else:
  for p in sys.argv[2:]: print(p,json.dumps(read(p)))
