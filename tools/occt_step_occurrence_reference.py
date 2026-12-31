"""Independent STEPCAFControl occurrence presentation checks; OCP is not a kernel dependency."""
import sys,json,math
from pathlib import Path
import OCP
from OCP.XCAFDoc import XCAFDoc_DocumentTool,XCAFDoc_ColorSurf,XCAFDoc_ColorGen,XCAFDoc_ShapeTool
from OCP.STEPCAFControl import STEPCAFControl_Writer,STEPCAFControl_Reader,STEPCAFControl_Controller
from OCP.StepData import StepData_ConfParameters
from OCP.TDocStd import TDocStd_Document
from OCP.TCollection import TCollection_ExtendedString
from OCP.TDF import TDF_Label,TDF_LabelSequence
from OCP.TDataStd import TDataStd_Name
from OCP.Quantity import Quantity_Color,Quantity_TOC_sRGB
from OCP.gp import gp_Trsf,gp_Ax1,gp_Pnt,gp_Dir,gp_Vec
from OCP.TopLoc import TopLoc_Location
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox
from OCP.TopAbs import TopAbs_FACE,TopAbs_SOLID,TopAbs_EDGE,TopAbs_VERTEX
from OCP.TopExp import TopExp_Explorer, TopExp
from OCP.TopTools import TopTools_IndexedMapOfShape
from OCP.XCAFPrs import XCAFPrs, XCAFPrs_IndexedDataMapOfShapeStyle
from OCP.Interface import Interface_Static
from OCP.IFSelect import IFSelect_RetDone
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps

def new_doc():
 d=TDocStd_Document(TCollection_ExtendedString("XmlXCAF"))
 return d,XCAFDoc_DocumentTool.ShapeTool_s(d.Main()),XCAFDoc_DocumentTool.ColorTool_s(d.Main())

def naming(label,n): TDataStd_Name.Set_s(label,TCollection_ExtendedString(n))
def color(rgb): return Quantity_Color(*rgb,Quantity_TOC_sRGB)
def loc(x,y,z,angle):
 t=gp_Trsf()
 t.SetRotation(gp_Ax1(gp_Pnt(0,0,0),gp_Dir(0,0,1)),angle)
 t.SetTranslationPart(gp_Vec(x,y,z))
 return TopLoc_Location(t)

def gen(path,schema,depth3=False):
 d,st,ct=new_doc()
 shape=BRepPrimAPI_MakeBox(20.,12.,7.).Shape()
 part=st.AddShape(shape,False);naming(part,"PART")
 ct.SetColor(part,color([.72,.74,.78]),XCAFDoc_ColorSurf)
 e=TopExp_Explorer(shape,TopAbs_FACE);f0=st.AddSubShape(part,e.Current())
 ct.SetColor(f0,color([.18,.20,.24]),XCAFDoc_ColorSurf)
 sub=st.NewShape();naming(sub,"MODULE")
 a=st.AddComponent(sub,part,loc(0,0,0,0));naming(a,"A")
 b=st.AddComponent(sub,part,loc(30,0,0,math.pi/2));naming(b,"B")
 root=st.NewShape();naming(root,"ROOT")
 middle=st.NewShape() if depth3 else root
 if depth3:naming(middle,"MID")
 l=st.AddComponent(middle,sub,loc(100,0,0,0));naming(l,"L")
 r=st.AddComponent(middle,sub,loc(0,100,0,math.pi));naming(r,"R")
 if depth3:
  m=st.AddComponent(root,middle,loc(10,0,0,0));naming(m,"MID_A")
 else:
  direct=st.AddComponent(root,part,loc(0,0,30,0));naming(direct,"DIRECT")
  ct.SetColor(direct,color([.1,.2,.9]),XCAFDoc_ColorSurf)
 st.UpdateAssemblies()
 # Assign one occurrence color using actual SHUO API on composed world location.
 a_world=st.GetShape_s(a).Moved(st.GetLocation_s(l))
 b_world=st.GetShape_s(b).Moved(st.GetLocation_s(r))
 if depth3:
  a_world=a_world.Moved(st.GetLocation_s(m));b_world=b_world.Moved(st.GetLocation_s(m))
 assert ct.SetInstanceColor(a_world,XCAFDoc_ColorSurf,color([.85,.12,.15]),True)
 assert ct.SetInstanceColor(b_world,XCAFDoc_ColorSurf,color([.15,.85,.12]),True)
 # Component label color inherited for both B under different parent paths.
 # Use SHUO only so two exact leaf paths differ independently.
 STEPCAFControl_Controller.Init_s()
 assert Interface_Static.SetCVal_s("write.step.schema",schema)
 w=STEPCAFControl_Writer();w.SetColorMode(True);w.SetSHUOMode(True)
 p=StepData_ConfParameters();p.InitFromStatic()
 assert w.Transfer(d,p);assert w.Write(str(path))==IFSelect_RetDone

def rgb(ct,sh,instance=False):
 for t in [XCAFDoc_ColorSurf,XCAFDoc_ColorGen]:
  q=Quantity_Color()
  flag=ct.GetInstanceColor(sh,t,q) if instance else ct.GetColor(sh,t,q)
  if flag:return list(q.Values(Quantity_TOC_sRGB))
 return None
def measure(s):
 v,a=GProp_GProps(),GProp_GProps();BRepGProp.VolumeProperties_s(s,v,1e-10);BRepGProp.SurfaceProperties_s(s,a,1e-10)
 p=v.CentreOfMass();return {'volume':v.Mass(),'area':a.Mass(),'center':[p.X(),p.Y(),p.Z()]}
def read(path):
 d,st,ct=new_doc()
 re=STEPCAFControl_Reader();re.SetColorMode(True);re.SetSHUOMode(True)
 assert re.ReadFile(str(path))==IFSelect_RetDone;assert re.Transfer(d)
 seq=TDF_LabelSequence();st.GetFreeShapes(seq)
 out=[]
 settings=XCAFPrs_IndexedDataMapOfShapeStyle()
 for i in range(1,seq.Length()+1):
  XCAFPrs.CollectStyleSettings_s(seq.Value(i),TopLoc_Location(),settings)
 def face_styles(shape):
  result=[]
  e=TopExp_Explorer(shape,TopAbs_FACE)
  while e.More():
   face=e.Current()
   for i in range(1,settings.Extent()+1):
    if settings.FindKey(i).IsSame(face):
     stl=settings.FindFromIndex(i)
     if stl.IsSetColorSurf():result.append(list(stl.GetColorSurf().Values(Quantity_TOC_sRGB)))
     break
   e.Next()
  return result
 def topology(shape):
  counts=[]
  for kind in (TopAbs_SOLID,TopAbs_FACE,TopAbs_EDGE,TopAbs_VERTEX):
   m=TopTools_IndexedMapOfShape();TopExp.MapShapes_s(shape,kind,m);counts.append(m.Extent())
  return counts
 def walk(label,world,path):
  if st.IsReference_s(label):
   local=st.GetLocation_s(label);world=world.Multiplied(local)
   ref=TDF_Label();assert st.GetReferredShape_s(label,ref)
   seq2=TDF_LabelSequence()
   if st.GetComponents_s(ref,seq2):
    for i in range(1,seq2.Length()+1):walk(seq2.Value(i),world,path+[i])
   else:
    base=st.GetShape_s(ref);shape=base.Moved(world)
    component=st.GetShape_s(label)
    vals=measure(shape)
    vals.update(path=path,valid=BRepCheck_Analyzer(shape).IsValid(),definition_rgb=rgb(ct,base),component_rgb=rgb(ct,component),world_rgb=rgb(ct,shape,True),topology=topology(shape),face_colors=face_styles(shape))
    out.append(vals)
  else:
   seq2=TDF_LabelSequence()
   if st.GetComponents_s(label,seq2):
    for i in range(1,seq2.Length()+1):walk(seq2.Value(i),world,path+[i])
   else:
    raise AssertionError("root must be assembly")
 for i in range(1,seq.Length()+1):walk(seq.Value(i),TopLoc_Location(),[])
 return out
def near(a,b,tol=2e-6):
 assert a is not None and len(a)==len(b) and all(abs(x-y)<tol for x,y in zip(a,b)),(a,b)
def verify(base,styled,plain):
 result={'occt':OCP.__version__,'external':{},'native':{}}
 for depth in (False,True):
  for schema in ('ap214','ap242'):
   file=base/f"xde_{'depth3' if depth else 'nested'}_{schema}.step"
   rows=read(file);result['external'][file.name]=rows
   centers=([[120,6,3.5],[134,10,3.5],[0,94,3.5],[-14,90,3.5]] if depth else [[110,6,3.5],[124,10,3.5],[-10,94,3.5],[-24,90,3.5],[10,6,33.5]])
   colors=[[.85,.12,.15],[.72,.74,.78],[.72,.74,.78],[.15,.85,.12]]+([] if depth else [[.1,.2,.9]])
   assert len(rows)==len(centers)
   for row,c,rgbval in zip(rows,centers,colors):
    assert row['valid'] and row['topology']==[1,6,12,8]
    assert abs(row['volume']-1680)<1e-6 and abs(row['area']-928)<1e-6
    near(row['center'],c);near(row['world_rgb'],rgbval)
    assert any(all(abs(x-y)<2e-6 for x,y in zip(fc,[.18,.20,.24])) for fc in row['face_colors']),row
 native=read(styled);unstyled=read(plain)
 assert len(native)==len(unstyled)==5
 for a,b in zip(native,unstyled):
  assert a['path']==b['path'] and a['valid'] and b['valid'] and a['topology']==b['topology']
  near(a['center'],b['center']);near([a['volume'],a['area']],[b['volume'],b['area']])
 expected=[[.88,.12,.14],[.72,.74,.78],[.72,.74,.78],[.72,.74,.78],[.30,.30,.32]]
 for r,c in zip(native,expected):near(r['world_rgb'],c)
 for row in native[:4]:
  assert any(all(abs(x-y)<2e-6 for x,y in zip(fc,[.20,.22,.25])) for fc in row['face_colors']),row
  assert not any(all(abs(x-y)<2e-6 for x,y in zip(fc,[.10,.35,.90])) for fc in row['face_colors']),row
 # The face-only explicit path must not become an instance solid color in XDE.
 result['native']={'styled':native,'unstyled':unstyled}
 print(json.dumps(result,indent=2))
if __name__=='__main__':
 if sys.argv[1]=='gen':
  for depth in (False,True):
   for schema,label in [('AP214IS','ap214'),('AP242DIS','ap242')]:
    gen(Path(sys.argv[2])/f"xde_{'depth3' if depth else 'nested'}_{label}.step",schema,depth)
 else:verify(*(Path(p) for p in sys.argv[2:]))
