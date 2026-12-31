import OCP, math, sys
from pathlib import Path
from OCP.XCAFDoc import XCAFDoc_DocumentTool, XCAFDoc_Dimension,XCAFDoc_GeomTolerance
import OCP.XCAFDimTolObjects as X
from OCP.STEPCAFControl import STEPCAFControl_Writer,STEPCAFControl_Reader,STEPCAFControl_Controller
from OCP.StepData import StepData_ConfParameters
from OCP.TDocStd import TDocStd_Document
from OCP.TCollection import TCollection_ExtendedString,TCollection_HAsciiString
from OCP.TDF import TDF_LabelSequence
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox,BRepPrimAPI_MakeCylinder
from OCP.TopAbs import TopAbs_FACE,TopAbs_EDGE
from OCP.TopExp import TopExp_Explorer,TopExp
from OCP.TopTools import TopTools_IndexedMapOfShape
from OCP.BRepAdaptor import BRepAdaptor_Surface
from OCP.GeomAbs import GeomAbs_Cylinder
from OCP.Interface import Interface_Static
from OCP.IFSelect import IFSelect_RetDone
from OCP.TopoDS import TopoDS
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
from OCP.BRepCheck import BRepCheck_Analyzer
import json

def doc():
 d=TDocStd_Document(TCollection_ExtendedString('XmlXCAF'))
 return d,XCAFDoc_DocumentTool.ShapeTool_s(d.Main()),XCAFDoc_DocumentTool.DimTolTool_s(d.Main())
def shapes(s,t):
 m=TopTools_IndexedMapOfShape();TopExp.MapShapes_s(s,t,m)
 return [m.FindKey(i) for i in range(1,m.Extent()+1)]
def measure(s, surface=False):
 g=GProp_GProps()
 if surface:BRepGProp.SurfaceProperties_s(s,g)
 else:BRepGProp.VolumeProperties_s(s,g)
 p=g.CentreOfMass()
 return g.Mass(),[p.X(),p.Y(),p.Z()]
def dim(dt,labels,kind,value,tol=None):
 l=dt.AddDimension()
 obj=X.XCAFDimTolObjects_DimensionObject()
 obj.SetType(kind);obj.SetValue(value)
 if tol:
  assert obj.SetLowerTolValue(tol[0]);assert obj.SetUpperTolValue(tol[1])
 XCAFDoc_Dimension.Set_s(l).SetObject(obj)
 dt.SetDimension(*labels,l)
def gt(dt,label,kind,v):
 l=dt.AddGeomTolerance();o=X.XCAFDimTolObjects_GeomToleranceObject();o.SetType(kind);o.SetValue(v)
 XCAFDoc_GeomTolerance.Set_s(l).SetObject(o);dt.SetGeomTolerance(label,l)
def gen(path,cyl=False):
 d,st,dt=doc();s=BRepPrimAPI_MakeCylinder(8.,20.).Shape() if cyl else BRepPrimAPI_MakeBox(120.,80.,20.).Shape(); root=st.AddShape(s,False)
 fs=shapes(s,TopAbs_FACE)
 if cyl:
  wall=next(f for f in fs if BRepAdaptor_Surface(TopoDS.Face_s(f)).GetType()==GeomAbs_Cylinder)
  w=st.AddSubShape(root,wall)
  dim(dt,[w],X.XCAFDimTolObjects_DimensionType_Size_Diameter,16.,(-.05,.10))
  gt(dt,w,X.XCAFDimTolObjects_GeomToleranceType_Cylindricity,.03)
 else:
  bottom,top=sorted(fs,key=lambda f:measure(f,True)[1][2])[::len(fs)-1]
  side=next(f for f in fs if abs(measure(f,True)[1][0])<1e-7)
  b,t,si=[st.AddSubShape(root,f) for f in (bottom,top,side)]
  dim(dt,[b,t],X.XCAFDimTolObjects_DimensionType_Location_LinearDistance,20.,(-.05,.10))
  dim(dt,[t,si],X.XCAFDimTolObjects_DimensionType_Location_Angular,math.pi/2,(-.001,.002))
  gt(dt,t,X.XCAFDimTolObjects_GeomToleranceType_Flatness,.02)
 STEPCAFControl_Controller.Init_s();assert Interface_Static.SetCVal_s('write.step.schema','AP242DIS')
 w=STEPCAFControl_Writer();w.SetDimTolMode(True)
 p=StepData_ConfParameters();p.InitFromStatic()
 assert w.Transfer(d,p);assert w.Write(str(path))==IFSelect_RetDone
def read(path):
 d,st,dt=doc();r=STEPCAFControl_Reader();r.SetGDTMode(True)
 assert r.ReadFile(str(path))==IFSelect_RetDone;assert r.Transfer(d)
 def refs(l):
  a,b=TDF_LabelSequence(),TDF_LabelSequence();assert dt.GetRefShapeLabel_s(l,a,b)
  def side(seq):
   out=[]
   for i in range(1,seq.Length()+1):
    s=st.GetShape_s(seq.Value(i));out.append(dict(kind=str(s.ShapeType()),area_center=measure(s,True)))
   return out
  return [side(a),side(b)]
 ds,gs=TDF_LabelSequence(),TDF_LabelSequence();dt.GetDimensionLabels(ds);dt.GetGeomToleranceLabels(gs)
 dims=[];gts=[]
 for i in range(1,ds.Length()+1):
  l=ds.Value(i);o=XCAFDoc_Dimension.Set_s(l).GetObject()
  dims.append(dict(type=str(o.GetType()),value=o.GetValue(),lower=o.GetLowerTolValue(),upper=o.GetUpperTolValue(),references=refs(l)))
 for i in range(1,gs.Length()+1):
  l=gs.Value(i);o=XCAFDoc_GeomTolerance.Set_s(l).GetObject()
  gts.append(dict(type=str(o.GetType()),value=o.GetValue(),references=refs(l)))
 free=TDF_LabelSequence();st.GetFreeShapes(free)
 solids=[]
 for i in range(1,free.Length()+1):
  s=st.GetShape_s(free.Value(i));solids.append(dict(valid=BRepCheck_Analyzer(s).IsValid(),volume_center=measure(s),area_center=measure(s,True),faces=len(shapes(s,TopAbs_FACE)),edges=len(shapes(s,TopAbs_EDGE))))
 return dict(dimensions=dims,tolerances=gts,solids=solids)
def near(a,b,tol=2e-6):
 if isinstance(a,(tuple,list)):
  assert len(a)==len(b)
  for x,y in zip(a,b):near(x,y,tol)
 else:assert abs(a-b)<tol,(a,b)
def verify_box(data):
 assert len(data['solids'])==1 and len(data['dimensions'])==2 and len(data['tolerances'])==1
 solid=data['solids'][0];assert solid['valid'] and (solid['faces'],solid['edges'])==(6,12)
 near(solid['volume_center'],[192000,[60,40,10]])
 near(solid['area_center'],[27200,[60,40,10]])
 l,a=data['dimensions']
 assert l['type'].endswith('Location_LinearDistance') and a['type'].endswith('Location_Angular')
 near([l['value'],l['lower'],l['upper']],[20,.05,.10])
 near([a['value'],a['lower'],a['upper']],[90,.001,.002])
 for d,refs in [(l,[[9600,[60,40,0]],[9600,[60,40,20]]]),(a,[[9600,[60,40,20]],[1600,[0,40,10]]])]:
  for r,wanted in zip(d['references'],refs):
   assert len(r)==1 and r[0]['kind'].endswith('TopAbs_FACE')
   near(r[0]['area_center'],wanted)
 g=data['tolerances'][0];assert g['type'].endswith('Flatness')
 near(g['value'],.02)
 near(g['references'][0][0]['area_center'],[9600,[60,40,20]])
 assert not g['references'][1]
def verify_cylinder(data):
 assert len(data['solids'])==1 and len(data['dimensions'])==1 and len(data['tolerances'])==1
 s=data['solids'][0];assert s['valid'] and (s['faces'],s['edges'])==(3,3)
 near(s['volume_center'],[1280*math.pi,[0,0,10]])
 near(s['area_center'],[448*math.pi,[0,0,10]])
 d=data['dimensions'][0];g=data['tolerances'][0]
 assert d['type'].endswith('Size_Diameter') and g['type'].endswith('Cylindricity')
 near([d['value'],d['lower'],d['upper']],[16,.05,.10]);near(g['value'],.03)
 for r in [d,g]:
  assert len(r['references'][0])==1 and not r['references'][1]
  assert r['references'][0][0]['kind'].endswith('TopAbs_FACE')
  near(r['references'][0][0]['area_center'],[320*math.pi,[0,0,10]])
def verify(base,native,native_cylinder=None):
 box=read(base/'box.step');cyl=read(base/'cylinder.step');export=read(native)
 verify_box(box);verify_cylinder(cyl);verify_box(export)
 # Native geometry-only file has no product root; native test proves exact
 # entity/solid preservation, and independent analytic box is the geometric oracle.
 result=dict(occt=OCP.__version__,genuine_box=box,genuine_cylinder=cyl,native_box=export)
 if native_cylinder is not None:
  ce=read(native_cylinder);verify_cylinder(ce);result['native_pmi_on_genuine_cylinder']=ce
 return result
if __name__=='__main__':
 if sys.argv[1]=='gen':
  for name,cyl in [('box',False),('cylinder',True)]:
   p=Path(sys.argv[2])/f'{name}.step';gen(p,cyl);print(name,json.dumps(read(p),indent=2))
 elif sys.argv[1]=='verify':print(json.dumps(verify(*(Path(p) for p in sys.argv[2:])),indent=2))
 else:print(json.dumps(read(Path(sys.argv[2])),indent=2))
