"""Independent genuine original-source decimal threshold replay.
No lexical rounding of the floor-gap expectation: decimal and stored binary
interpretations are independently reported. All six source solids are valid;
only the strictly larger 1.2-micron material webs may be admitted by this lane.
"""
import hashlib
import json
import math
import re
import sys
import subprocess
from fractions import Fraction
from pathlib import Path
from OCP.BRepClass3d import BRepClass3d_SolidClassifier
from OCP.TopAbs import TopAbs_IN, TopAbs_OUT, TopAbs_SOLID
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS
from OCP.gp import gp_Pnt
from occt_stepped_pocket_plate_verify import (
    dist, metric, read_step, run_cli, sampled_nurbs_to_analytic_gap,
    sampled_support_gap_analytic,
)


def floor_gap(path, shift):
    # Genuine exporter creates explicitly axis-aligned source planes. Resolve
    # placement references and original decimal coordinate spelling, not a
    # rounded inferred dimension or native parser report.
    entities = {int(i): (k, a) for i, k, a in re.findall(
        r'^#(\d+)\s*=\s*([A-Z0-9_]+)\(([^;]*)\);',path.read_text(),re.M)}
    def refs(i): return list(map(int,re.findall(r'#(\d+)',entities[i][1])))
    def xyz(i): return tuple(re.findall(r'[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?',entities[i][1].split("''",1)[1]))
    floors=[]
    for i,(k,_) in entities.items():
        if k!='PLANE': continue
        origin,normal,_=refs(refs(i)[0]);n=tuple(map(Fraction,xyz(normal)));q=xyz(origin);z=Fraction(q[2])
        if n[:2]==(0,0) and Fraction(shift)+1<z<Fraction(shift)+19: floors.append((i,origin,q[2]))
    assert len(floors)==2
    floors.sort(key=lambda x:Fraction(x[2]));lo,hi=floors
    return floors,Fraction(hi[2])-Fraction(lo[2]),Fraction(float(hi[2]))-Fraction(float(lo[2]))


def witnesses(shape,shift):
    it=TopExp_Explorer(shape,TopAbs_SOLID);assert it.More();c=BRepClass3d_SolidClassifier(TopoDS.Solid_s(it.Current()));it.Next();assert not it.More()
    # Independently verify material web and both voids, even for a source
    # whose finite positive web is too narrow for the kernel's strict gate.
    for p,want in [((50,30,10),TopAbs_IN),((50,30,3),TopAbs_OUT),((50,30,17),TopAbs_OUT),((5,5,5),TopAbs_IN)]:
        c.Perform(gp_Pnt(*(shift+x for x in p)),1e-7);assert c.State()==want,(p,c.State())


def main():
    assert len(sys.argv)==4,'usage: NATIVE_CLI FIXTURE_DIR OUTPUT_DIR'
    cli,fixtures,out=map(Path,sys.argv[1:]);out.mkdir(parents=True,exist_ok=True);rows=[]
    for i in range(6):
        p=fixtures/f'genuine-{i}.step';shift=0 if i<3 else 900000
        floors,decimal,binary=floor_gap(p,shift);above=decimal>Fraction('0.000001');assert above==(i%3==2)
        src=read_step(p);sm=metric(src);assert sm['valid'] and sm['topology'][0]==1;witnesses(src,shift)
        an=out/f'analytic-{i}.step';ed=out/f'edited-{i}.step'
        if i==5:
            # Existing verified predecessor refuses the editable bridge at
            # this large world translation; the CLI prints a quoted Debug
            # error, not valid JSON. Do not hide or relax that physical gate.
            proc=subprocess.run([str(cli),str(p),'--reexport-analytic',str(an),'--reexport-edited',str(ed)],capture_output=True,text=True,check=False)
            msg=proc.stdout.strip();assert proc.returncode!=0 and 'bridge:Sewing' in msg and 'edge_id: 39' in msg,msg
            gaps=re.search(r'lift_gap_bound_mm: ([0-9.eE+-]+), max_sample_gap_mm: ([0-9.eE+-]+), target_mm: ([0-9.eE+-]+)',msg);assert gaps,msg
            lift,sampled,target=map(float,gaps.groups());assert target==1e-6 and lift>target and sampled<target,msg
            assert an.exists() and not ed.exists()
            a=read_step(an);am=metric(a);assert am['valid'] and am['topology']==sm['topology'] and am['face_kinds']==sm['face_kinds'];witnesses(a,shift)
            av=abs(am['volume_mm3']-sm['volume_mm3']);aa=abs(am['area_mm2']-sm['area_mm2']);ac=dist(am['centroid_mm'],sm['centroid_mm']);ag=max(sampled_support_gap_analytic(src,a),sampled_support_gap_analytic(a,src))
            assert av<=1e-5 and aa<=1e-4 and ac<=1e-5 and ag<=1e-6,(av,aa,ac,ag)
            rows.append(dict(case=i,source_sha256=hashlib.sha256(p.read_bytes()).hexdigest(),source=sm,floor_entities=floors,exact_decimal_gap=str(decimal),exact_binary_gap=str(binary),analytic_admitted=True,edited_admitted=False,edited_refusal=msg,analytic_gaps=[av,aa,ac,ag],analytic=am,predecessor_same_refusal=True))
            continue
        rc,n=run_cli(cli,p,an,ed)
        row=dict(case=i,source_sha256=hashlib.sha256(p.read_bytes()).hexdigest(),source=sm,floor_entities=floors,exact_decimal_gap=str(decimal),exact_binary_gap=str(binary),accepted=n.get('admitted'),native=n)
        if not above:
            assert rc!=0 and not n.get('admitted') and n['error'].startswith('admit:'),n
        else:
            assert rc==0 and n['admitted'] and n['native_genus']==n['reread_edited_genus']==0,n
            assert n['native_max_support_deviation_mm']<=1e-6
            a,e=read_step(an),read_step(ed);am,em=metric(a),metric(e);assert am['valid'] and em['valid'];assert am['topology']==sm['topology'] and am['face_kinds']==sm['face_kinds']
            def gaps(m):return [abs(m['volume_mm3']-sm['volume_mm3']),abs(m['area_mm2']-sm['area_mm2']),dist(m['centroid_mm'],sm['centroid_mm'])]
            av,aa,ac=gaps(am);ev,ea,ec=gaps(em)
            ag=max(sampled_support_gap_analytic(src,a),sampled_support_gap_analytic(a,src));eg=sampled_nurbs_to_analytic_gap(e,src)
            assert av<=1e-5 and aa<=1e-4 and ac<=1e-5 and ag<=1e-6,(av,aa,ac,ag)
            assert ev<=1e-4 and ea<=1e-3 and ec<=1e-5 and eg<=1e-6,(ev,ea,ec,eg)
            witnesses(a,shift);witnesses(e,shift)
            row.update(analytic_gaps=[av,aa,ac,ag],edited_gaps=[ev,ea,ec,eg],analytic=am,edited=em)
        rows.append(row)
    print(json.dumps(dict(scope='six genuine unchanged OCCT/XDE opposed blind pockets at decimal threshold, no physical collision claim',cases=rows),indent=2))

if __name__=='__main__':main()
