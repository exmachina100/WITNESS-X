"""Exact original public held counterbore: verify its newly admitted family.
Reuse unchanged stepped-pocket independent numerical gates; retain both readbacks.
"""
import hashlib
import itertools
import json
import sys
from pathlib import Path
from OCP.BRepClass3d import BRepClass3d_SolidClassifier
from OCP.gp import gp_Pnt
from OCP.TopAbs import TopAbs_IN, TopAbs_OUT, TopAbs_SOLID
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS
from occt_stepped_pocket_plate_verify import (
    dist, metric, read_step, run_cli, sampled_nurbs_to_analytic_gap,
    sampled_support_gap_analytic,
)


def one_solid(shape):
    it = TopExp_Explorer(shape, TopAbs_SOLID)
    assert it.More()
    solid = TopoDS.Solid_s(it.Current())
    it.Next()
    assert not it.More()
    return solid


def check(source_path, cli_bin, out):
    out.mkdir(parents=True, exist_ok=True)
    analytic = out / 'analytic.step'
    edited = out / 'edited.step'
    code, native = run_cli(cli_bin, source_path, analytic, edited)
    assert code == 0 and native['admitted'] and native['kind'] == 'PlanarSteppedPocketPrism', native
    assert native['native_genus'] == native['reread_edited_genus'] == 1
    assert native['native_max_support_deviation_mm'] <= 1e-6
    src, an, ed = map(read_step, (source_path, analytic, edited))
    sm, am, em = map(metric, (src, an, ed))
    assert sm['valid'] and am['valid'] and em['valid']
    assert sm['topology'] == am['topology'] and sm['face_kinds'] == am['face_kinds']
    assert sm['topology'][0] == am['topology'][0] == em['topology'][0] == 1
    def gaps(m):
        return [abs(m['volume_mm3']-sm['volume_mm3']), abs(m['area_mm2']-sm['area_mm2']), dist(m['centroid_mm'],sm['centroid_mm'])]
    av,aa,ac=gaps(am);ev,ea,ec=gaps(em)
    ag=max(sampled_support_gap_analytic(src,an),sampled_support_gap_analytic(an,src))
    eg=sampled_nurbs_to_analytic_gap(ed,src)
    assert av<=1e-5 and aa<=1e-4 and ac<=1e-5 and ag<=1e-6, (av,aa,ac,ag)
    assert ev<=1e-4 and ea<=1e-3 and ec<=1e-5 and eg<=1e-6, (ev,ea,ec,eg)
    assert abs(native['volume_mm3']-sm['volume_mm3'])<=1e-5*max(sm['volume_mm3'],1.)
    assert abs(native['area_mm2']-sm['area_mm2'])<=1e-5*max(sm['area_mm2'],1.)
    assert dist(native['centroid_mm'],sm['centroid_mm'])<=1e-5
    assert abs(native['native_volume_mm3']-sm['volume_mm3'])<=1e-5*max(sm['volume_mm3'],1.)
    assert abs(native['native_area_mm2']-sm['area_mm2'])<=1e-5*max(sm['area_mm2'],1.)
    assert dist(native['native_centroid_mm'],sm['centroid_mm'])<=1e-5
    classifiers=[BRepClass3d_SolidClassifier(one_solid(s)) for s in (src,an,ed)]
    def witness(p,expected=None):
        for c in classifiers: c.Perform(gp_Pnt(*p),1e-6)
        states=[c.State() for c in classifiers]
        assert states[0] in (TopAbs_IN,TopAbs_OUT) and states[0]==states[1]==states[2], (p,states)
        if expected is not None: assert states[0]==expected,(p,states)
    for p,state in [((40.,25.,5.),TopAbs_OUT),((47.,25.,17.),TopAbs_OUT),((47.,25.,5.),TopAbs_IN),((5.,5.,5.),TopAbs_IN),((-5.,-5.,-5.),TopAbs_OUT)]: witness(p,state)
    for i,j,k in itertools.product(range(7),repeat=3): witness((-3.3+14.5*i,-3.7+9.6*j,-4.2+4.7*k))
    return dict(source_sha256=hashlib.sha256(source_path.read_bytes()).hexdigest(),native=native,source=sm,analytic=am,edited=em,analytic_gaps=[av,aa,ac,ag],edited_gaps=[ev,ea,ec,eg],membership_grid=343,explicit_membership=5,mismatches=0)

if __name__=='__main__':
    assert len(sys.argv)==4, 'usage: CLI INPUT_STEP OUTPUT_DIR'
    print(json.dumps(check(Path(sys.argv[2]),Path(sys.argv[1]),Path(sys.argv[3])),indent=2))
