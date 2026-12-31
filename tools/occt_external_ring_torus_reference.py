"""Independent actual STEPControl writer/reader torus and real notch oracle."""
from pathlib import Path
import argparse,hashlib,json,math,re
from decimal import Decimal
import OCP
from OCP.gp import gp_Pnt,gp_Dir,gp_Ax2
from OCP.BRepPrimAPI import BRepPrimAPI_MakeTorus
from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut
from OCP.STEPControl import STEPControl_Controller,STEPControl_Writer,STEPControl_AsIs
from OCP.Interface import Interface_Static
from OCP.IFSelect import IFSelect_RetDone
from occt_external_analytic_actual_reference import metric,read_shape
from occt_external_editable_bridge_reference import boundary_gap,boundary_topology
from occt_torus_notch_interval import certify as certify_notch_volume

def gen(out):
    out.mkdir(parents=True,exist_ok=True)
    a=gp_Ax2(gp_Pnt(18,-14,22),gp_Dir(.35,-.45,.82),gp_Dir(.9,.25,-.1))
    b=gp_Ax2(gp_Pnt(.5,1.25,-.75),gp_Dir(-.2,.7,.68),gp_Dir(.8,.1,.4))
    shapes={
      'torus_ap214_mm':(BRepPrimAPI_MakeTorus(a,40.,12.).Shape(),'AP214IS','MM'),
      'torus_ap242_inch':(BRepPrimAPI_MakeTorus(b,1.5,.45).Shape(),'AP242DIS','INCH'),
      # Real large source only for physical seam drift, plane tilt, horn
      # and spindle adversaries. No bridge/Boolean performance assertion.
      'torus_large_ap242_mm':(BRepPrimAPI_MakeTorus(a,400.,100.).Shape(),'AP242DIS','MM'),
    }
    for name,(shape,schema,unit) in shapes.items():
        STEPControl_Controller.Init_s()
        assert Interface_Static.SetCVal_s('write.step.schema',schema)
        assert Interface_Static.SetCVal_s('write.step.unit',unit)
        writer=STEPControl_Writer();assert writer.Transfer(shape,STEPControl_AsIs)==IFSelect_RetDone
        p=out/(name+'.step');assert writer.Write(str(p))==IFSelect_RetDone
        print(name,metric(read_shape(p)))

def compare(a,b,label):
    x,y=metric(a),metric(b)
    topo=boundary_topology(a);other=boundary_topology(b)
    assert x['valid'] and y['valid'] and x['topology'][0]==y['topology'][0]==1,(label,x,y)
    assert topo==other=={'shells':1,'euler':0,'genus':1},(label,topo,other)
    vg=abs(x['volume_mm3']-y['volume_mm3']);ag=abs(x['area_mm2']-y['area_mm2'])
    cg=math.dist(x['centroid_mm'],y['centroid_mm'])
    g1,n1=boundary_gap(a,b);g2,n2=boundary_gap(b,a)
    checks=dict(volume=vg<=1e-5,area=ag<=1e-4,centroid=cg<=1e-5,boundary=max(g1,g2)<=1e-6)
    return dict(reference=x,native=y,boundary_topology=topo,volume_gap_mm3=vg,area_gap_mm2=ag,centroid_gap_mm=cg,sampled_trimmed_world_gap_mm=max(g1,g2),stations=n1+n2,strict_occt_checks=checks,strict_occt_pass=all(checks.values()))

def provider_tolerance(shape):
    from OCP.BRep import BRep_Tool
    from OCP.TopAbs import TopAbs_VERTEX,TopAbs_EDGE,TopAbs_FACE
    from OCP.TopExp import TopExp
    from OCP.TopTools import TopTools_IndexedMapOfShape
    from OCP.TopoDS import TopoDS
    result={}
    for k,fn,label in [(TopAbs_VERTEX,TopoDS.Vertex_s,'vertex'),(TopAbs_EDGE,TopoDS.Edge_s,'edge'),(TopAbs_FACE,TopoDS.Face_s,'face')]:
        m=TopTools_IndexedMapOfShape();TopExp.MapShapes_s(shape,k,m)
        result[label]=max(BRep_Tool.Tolerance_s(fn(m.FindKey(i))) for i in range(1,m.Extent()+1))
    return result

def declared_uncertainty(path):
    text=path.read_text()
    q=re.search(r"UNCERTAINTY_MEASURE_WITH_UNIT\(LENGTH_MEASURE\(([^)]+)\)",text)
    assert q,path
    value=Decimal(q.group(1))
    if "CONVERSION_BASED_UNIT('INCH'" in text:
        m=re.search(r"LENGTH_MEASURE_WITH_UNIT\(([^,]+),#",text);assert m and Decimal(m.group(1))==Decimal('25.4')
        scale=Decimal(m.group(1))
    else:scale=Decimal(1)
    return dict(file_units=str(value),mm=str(value*scale),length_scale_mm=str(scale))

def volume_convergence(a,b):
    from OCP.GProp import GProp_GProps
    from OCP.BRepGProp import BRepGProp
    result=[]
    for eps in [1e-8,1e-10,1e-12,1e-14]:
        row={'integration_eps':eps}
        for label,s in [('occt_own_cut',a),('native_export_occt_read',b)]:
            v=GProp_GProps();estimated=BRepGProp.VolumeProperties_s(s,v,eps)
            row[label+'_volume_mm3']=v.Mass();row[label+'_estimated_error']=estimated
        result.append(row)
    return result

def verify(inputs,outputs,report,native_log,scope='all'):
    rows={};failures=[]
    for name in ['torus_ap214_mm','torus_ap242_inch']:
        p=inputs/(name+'.step');a=read_shape(p)
        analytic=read_shape(outputs/(name+'-analytic.step'));native=read_shape(outputs/(name+'-bridge.step'))
        row=dict(source_sha256=hashlib.sha256(p.read_bytes()).hexdigest(),
            analytic=compare(a,analytic,name+' analytic'),bridge=compare(a,native,name+' bridge'))
        if scope!='source':
            toolpath=outputs/(name+'-tool.step');tool=read_shape(toolpath)
            tool_metrics=metric(tool)
            assert tool_metrics['valid'] and tool_metrics['volume_mm3']>0 and boundary_topology(tool)=={'shells':1,'euler':2,'genus':0}
            row['actual_tool_geometry']=tool_metrics
            cut=BRepAlgoAPI_Cut(a,tool);assert cut.IsDone();c=cut.Shape()
            row['occt_provider_context']=dict(fuzzy_value_mm=cut.FuzzyValue(),source_declared_uncertainty=declared_uncertainty(p),tool_declared_uncertainty=declared_uncertainty(toolpath),source_read_max_tolerance_mm=provider_tolerance(a),
                tool_read_max_tolerance_mm=provider_tolerance(tool),occt_cut_max_tolerance_mm=provider_tolerance(c))
            cutpath=outputs/(name+'-cut.step')
            if cutpath.exists():
                exported=read_shape(cutpath)
                row['cut']=compare(c,exported,name+' cut')
                m=re.search(r'actual '+re.escape(name)+r' bridge/notch volume (\S+) (\S+)',native_log.read_text())
                assert m,'missing original native measure log'
                row['native_internal_cut_volume_mm3']=m.group(2)
                row['cut']['independent_interval_notch_volume']=certify_notch_volume(p,toolpath,m.group(2),row['cut']['reference']['volume_mm3'],row['cut']['native']['volume_mm3'])
                row['cut']['occt_volume_convergence']=volume_convergence(c,exported)
            else:
                lines=(outputs/(name+'-cut-native.txt')).read_text().splitlines()
                values=list(map(float,lines[0].split()))
                m=metric(c);assert m['valid'] and boundary_topology(c)['genus']==1
                vg=abs(values[0]-m['volume_mm3']);ag=abs(values[1]-m['area_mm2']);cg=math.dist(values[2:5],m['centroid_mm'])
                row['cut']=dict(reference=m,native_measured=values,volume_gap_mm3=vg,area_gap_mm2=ag,centroid_gap_mm=cg,
                    edited_export_refusal=lines[1],sampled_trimmed_world_gap_mm=None,strict_occt_pass=False)
        for operation in ['analytic','bridge']+(['cut'] if scope!='source' else []):
            if not row[operation]['strict_occt_pass']:failures.append(name+' '+operation)
        rows[name]=row
    source_pass=all(r[op]['strict_occt_pass'] for r in rows.values() for op in ['analytic','bridge'])
    raw_notch_pass=None if scope=='source' else all(r['cut']['strict_occt_pass'] for r in rows.values())
    bounded_pass=source_pass
    exploratory=None
    if scope!='source':
        mm=rows['torus_ap214_mm']['cut'];inch=rows['torus_ap242_inch']['cut']
        proof=inch.get('independent_interval_notch_volume')
        def within(key):
            return proof is not None and max(abs(Decimal(v)) for v in proof[key])<=Decimal('1e-5')
        native_internal=within('native_minus_certified_volume_mm3')
        native_export=within('native_export_occt_read_minus_certified_volume_mm3')
        occt_own=within('occt_own_cut_minus_certified_volume_mm3')
        other_checks=all(inch.get('strict_occt_checks',{}).get(k,False) for k in ['area','centroid','boundary'])
        exploratory=dict(raw_occt_strict_pass=inch['strict_occt_pass'],
            native_internal_independent_interval_pass=native_internal,
            native_export_independent_interval_pass=native_export,
            occt_own_cut_independent_interval_pass=occt_own,
            other_raw_occt_checks_pass=other_checks,
            qualified_for_strict_occt_notch_parity=inch['strict_occt_pass'])
        bounded_pass=source_pass and mm['strict_occt_pass'] and native_internal and native_export and other_checks
    data=dict(occt_version=OCP.__version__,scope=scope,
        strict_limits=dict(abs_volume_mm3=1e-5,abs_area_mm2=1e-4,centroid_mm=1e-5,trimmed_boundary_mm=1e-6),
        strict_source_oracle_pass=source_pass,strict_notch_occt_oracle_pass=raw_notch_pass,
        bounded_source_and_ap214_notch_gate_pass=bounded_pass,
        exploratory_inch_notch=exploratory,strict_failed_comparisons=failures,results=rows)
    report.write_text(json.dumps(data,indent=2)+'\n')
    if scope=='bounded':
        if not bounded_pass:
            raise SystemExit('Bounded source/AP214 strict notch scope RED; see retained raw and interval evidence.')
        if failures:
            print('Bounded source/AP214 strict notch scope PASS; exploratory raw OCCT comparison remains RED: '+', '.join(failures))
    elif failures:
        raise SystemExit('Strict independent OCCT comparison RED: '+', '.join(failures)+'. Full evidence retained; interval result is separate.')

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('mode',choices=['gen','verify']);p.add_argument('inputs',type=Path);p.add_argument('outputs',type=Path,nargs='?');p.add_argument('report',type=Path,nargs='?');p.add_argument('--native-log',type=Path);p.add_argument('--scope',choices=['all','source','bounded'],default='all');a=p.parse_args()
    if a.mode=='gen':gen(a.inputs)
    else:
        if a.scope!='source':assert a.native_log is not None
        verify(a.inputs,a.outputs,a.report,a.native_log,a.scope)
