"""Actual STEPControl_Writer/Reader external editable bridge oracle.
No synthetic STEP text and no kernel mass self-comparison is the oracle."""
from pathlib import Path
import argparse, hashlib, json, math
import OCP
from OCP.gp import gp_Pnt,gp_Dir,gp_Ax2
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox,BRepPrimAPI_MakeCylinder,BRepPrimAPI_MakeCone
from OCP.STEPControl import STEPControl_Controller, STEPControl_Writer,STEPControl_AsIs
from OCP.Interface import Interface_Static
from OCP.IFSelect import IFSelect_RetDone
from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut
from OCP.BRepExtrema import BRepExtrema_DistShapeShape
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
from OCP.BRepClass import BRepClass_FaceClassifier
from OCP.gp import gp_Pnt2d
from OCP.TopAbs import TopAbs_IN,TopAbs_ON
from occt_external_analytic_actual_reference import metric, read_shape

def gen(out):
    out.mkdir(parents=True,exist_ok=True)
    frame=gp_Ax2(gp_Pnt(25,-15,10),gp_Dir(.2,.4,.8),gp_Dir(.8,-.5,.05))
    other=gp_Ax2(gp_Pnt(-12,23,4),gp_Dir(-.3,.7,.51),gp_Dir(.2,.4,-.7))
    inch_other=gp_Ax2(gp_Pnt(-12/25.4,23/25.4,4/25.4),gp_Dir(-.3,.7,.51),gp_Dir(.2,.4,-.7))
    inputs={
      'box_ap214_mm':(BRepPrimAPI_MakeBox(frame,120.,80.,50.).Shape(),'AP214IS','MM'),
      'box_ap242_inch':(BRepPrimAPI_MakeBox(inch_other,4.,3.,2.).Shape(),'AP242DIS','INCH'),
      'cylinder_ap214_mm':(BRepPrimAPI_MakeCylinder(frame,35.,90.).Shape(),'AP214IS','MM'),
      'cylinder_ap242_inch':(BRepPrimAPI_MakeCylinder(inch_other,1.2,3.5).Shape(),'AP242DIS','INCH'),
      'frustum_ap214_mm':(BRepPrimAPI_MakeCone(frame,18.,37.,70.).Shape(),'AP214IS','MM'),
      'frustum_ap242_inch':(BRepPrimAPI_MakeCone(inch_other,1.2,.6,3.).Shape(),'AP242DIS','INCH'),
      'frustum_decreasing_ap214_mm':(BRepPrimAPI_MakeCone(other,42.,16.,76.).Shape(),'AP214IS','MM'),
      'cone_apex_decreasing_ap214_mm':(BRepPrimAPI_MakeCone(frame,30.,0.,60.).Shape(),'AP214IS','MM'),
      'cone_frustum_ap242_mm':(BRepPrimAPI_MakeCone(frame,15.,40.,75.).Shape(),'AP242DIS','MM'),
      'cone_apex_ap242_mm':(BRepPrimAPI_MakeCone(other,0.,30.,60.).Shape(),'AP242DIS','MM'),
    }
    for name,(shape,schema,unit) in inputs.items():
        STEPControl_Controller.Init_s()
        assert Interface_Static.SetCVal_s('write.step.schema',schema)
        assert Interface_Static.SetCVal_s('write.step.unit',unit)
        writer=STEPControl_Writer();assert writer.Transfer(shape,STEPControl_AsIs)==IFSelect_RetDone
        path=out/(name+'.step');assert writer.Write(str(path))==IFSelect_RetDone
        print(name,metric(read_shape(path)))

def boundary_gap(a,b):
    """OCCT independent trimmed-world sample to actual opposing B-rep.
    Not a continuous certificate: native paired whole-edge proof is separate."""
    maxgap=0.;stations=0
    from OCP.TopAbs import TopAbs_FACE,TopAbs_SHELL
    from OCP.TopExp import TopExp
    from OCP.TopTools import TopTools_IndexedMapOfShape
    from OCP.TopoDS import TopoDS
    from OCP.BRepAdaptor import BRepAdaptor_Surface
    faces=TopTools_IndexedMapOfShape();TopExp.MapShapes_s(a,TopAbs_FACE,faces)
    target_shells=TopTools_IndexedMapOfShape();TopExp.MapShapes_s(b,TopAbs_SHELL,target_shells)
    assert target_shells.Extent()>0
    for i in range(1,faces.Extent()+1):
        face=TopoDS.Face_s(faces.FindKey(i));s=BRepAdaptor_Surface(face)
        for u in range(9):
            for v in range(9):
                U=s.FirstUParameter()+(s.LastUParameter()-s.FirstUParameter())*u/8
                V=s.FirstVParameter()+(s.LastVParameter()-s.FirstVParameter())*v/8
                if BRepClass_FaceClassifier(face,gp_Pnt2d(U,V),1e-8).State() not in (TopAbs_IN,TopAbs_ON):continue
                p=s.Value(U,V);q=BRepBuilderAPI_MakeVertex(p).Vertex()
                gaps=[]
                for si in range(1,target_shells.Extent()+1):
                    d=BRepExtrema_DistShapeShape(q,target_shells.FindKey(si));assert d.IsDone();gaps.append(d.Value())
                maxgap=max(maxgap,min(gaps));stations+=1
    assert stations>0
    return maxgap,stations

def boundary_topology(shape):
    # Face Euler contribution is 2-number_of_wires, not simply +1:
    # two through-bore cap faces each contain an inner ring. Extra chart
    # subdivision edges are allowed but closed topological genus must agree.
    from OCP.TopAbs import TopAbs_FACE,TopAbs_SHELL,TopAbs_EDGE,TopAbs_VERTEX,TopAbs_WIRE
    from OCP.TopExp import TopExp
    from OCP.TopTools import TopTools_IndexedMapOfShape
    def mapped(kind,body):
        m=TopTools_IndexedMapOfShape();TopExp.MapShapes_s(body,kind,m);return m
    faces=mapped(TopAbs_FACE,shape);shells=mapped(TopAbs_SHELL,shape)
    chi=mapped(TopAbs_VERTEX,shape).Extent()-mapped(TopAbs_EDGE,shape).Extent()
    chi+=sum(2-mapped(TopAbs_WIRE,faces.FindKey(i)).Extent() for i in range(1,faces.Extent()+1))
    assert shells.Extent()==1 and (2-chi)%2==0
    return dict(shells=shells.Extent(),euler=chi,genus=(2-chi)//2)

def compare(a,b,label):
    x,y=metric(a),metric(b)
    assert x['valid'] and y['valid'] and x['topology'][0]==y['topology'][0]==1,(label,x,y)
    topology=boundary_topology(a);assert topology==boundary_topology(b),(label,topology,boundary_topology(b))
    assert topology['genus']==(1 if label.endswith(' cut') else 0),topology
    vg=abs(x['volume_mm3']-y['volume_mm3']);ag=abs(x['area_mm2']-y['area_mm2'])
    cg=math.dist(x['centroid_mm'],y['centroid_mm'])
    g1,n1=boundary_gap(a,b);g2,n2=boundary_gap(b,a)
    assert vg<=1e-5 and ag<=1e-4 and cg<=1e-5 and max(g1,g2)<=1e-6,(label,vg,ag,cg,g1,g2)
    return dict(reference=x,native=y,boundary_topology=topology,volume_gap_mm3=vg,area_gap_mm2=ag,centroid_gap_mm=cg,sampled_trimmed_world_gap_mm=max(g1,g2),stations=n1+n2)

def verify(inputs,outputs,report):
    rows={}
    for name in ['box_ap214_mm','box_ap242_inch','cylinder_ap214_mm','cylinder_ap242_inch','frustum_ap214_mm','frustum_ap242_inch','frustum_decreasing_ap214_mm','cone_frustum_ap242_mm']:
        p=inputs/(name+'.step');a=read_shape(p)
        b=read_shape(outputs/(name+'-bridge.step'));tool=read_shape(outputs/(name+'-tool.step'))
        cut=BRepAlgoAPI_Cut(a,tool);assert cut.IsDone();c=cut.Shape()
        out=read_shape(outputs/(name+'-cut.step'))
        rows[name]=dict(source_sha256=hashlib.sha256(p.read_bytes()).hexdigest(),bridge=compare(a,b,name+' bridge'),cut=compare(c,out,name+' cut'))
    report.write_text(json.dumps(dict(occt_version=OCP.__version__,results=rows),indent=2)+'\n')

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('mode',choices=['gen','verify']);parser.add_argument('inputs',type=Path)
    parser.add_argument('outputs',type=Path,nargs='?');parser.add_argument('report',type=Path,nargs='?')
    args=parser.parse_args()
    if args.mode=='gen':gen(args.inputs)
    else:verify(args.inputs,args.outputs,args.report)
