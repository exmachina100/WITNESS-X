#!/usr/bin/env python3
"""Original selected trihedral box edges: actual independent OCCT operators.

The native output is never used to construct the independent operand.
Only actual native sampled landmarks and mass are read after building.
"""
import json,math,re,sys
from decimal import Decimal as D,localcontext
import OCP
from OCP.BRepAdaptor import BRepAdaptor_Curve
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepExtrema import BRepExtrema_DistShapeShape
from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet
from OCP.BRepGProp import BRepGProp
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox
from OCP.GProp import GProp_GProps
from OCP.TopAbs import TopAbs_EDGE,TopAbs_SOLID,TopAbs_SHELL
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS
from OCP.gp import gp_Pnt

PI=D('3.141592653589793238462643383279502884197169399375105820974944592307816406286')

def finite(value):
    x=float(value);assert math.isfinite(x);return x

def parse(path):
    cases={};points={}
    for line in open(path):
        c=re.search(r'TRI_CASE (\d+) (\d+) (\[.*?\]) (\[.*?\]) (.*)',line)
        if 'TRI_CASE ' in line:
            assert c
            i,corner,lo,hi,tail=c.groups();i=int(i);assert i not in cases
            a,b=map(lambda s:list(map(finite,json.loads(s))),(lo,hi))
            r,v,area,nface,nedge,nvertex,whole,gap,angle,radial,normal=map(finite,tail.split())
            assert (nface,nedge,nvertex)==(10,23,15) and r>0
            assert 0<=whole<=1e-7 and 0<=gap<=1e-7 and 0<=angle<=.1 and 0<=radial<1e-10 and 0<=normal<=.1
            assert len(a)==len(b)==3 and all(y>x for x,y in zip(a,b))
            assert int(corner)==i and r==3 and a==([17.25,-11.5,5.75] if i%2==0 else [0.,0.,0.]) and b==[a[k]+[40.,30.,20.][k] for k in range(3)]
            cases[i]=(int(corner),a,b,r,v,area,whole,gap,angle,radial,normal)
        p=re.search(r'TRI_POINT (\d+) (\d+) (\d+) (\d+) (\S+) (\S+) (\S+)',line)
        if 'TRI_POINT ' in line:
            assert p
            i,f,u,v,*coords=p.groups();key=(int(f),int(u),int(v));m=points.setdefault(int(i),{});assert key not in m;m[key]=tuple(map(finite,coords))
    assert set(cases)==set(points)==set(range(8))
    corners={c[0] for c in cases.values()};assert corners==set(range(8))
    keys={(f,i,j) for f in [7,8,9,10] for i in range(9) for j in range(9) if f!=10 or i*i+j*j<=64}
    assert all(set(ps)==keys for ps in points.values())
    return cases,points

def analytic(lo,hi,r):
    with localcontext() as ctx:
        ctx.prec=65
        a,b,c=(D.from_float(y)-D.from_float(x) for x,y in zip(lo,hi));r=D.from_float(r)
        ell=a+b+c-3*r
        volume=a*b*c-(1-PI/4)*r*r*ell-(1-PI/6)*r**3
        area=(a-r)*(b-r)+(a-r)*(c-r)+(b-r)*(c-r)+a*b+a*c+b*c-3*r*r*(1-PI/4)+PI*r*ell/2+PI*r*r/2
        return volume,area

def provider(case,pts):
    corner,lo,hi,r,native_volume,native_area,whole,gap,angle,radial,normal=case
    selected_corner=tuple(hi[k] if corner&(1<<k) else lo[k] for k in range(3))
    original=BRepPrimAPI_MakeBox(gp_Pnt(*lo),gp_Pnt(*hi)).Shape()
    op=BRepFilletAPI_MakeFillet(original);ex=TopExp_Explorer(original,TopAbs_EDGE);seen=[];selected=[]
    while ex.More():
        e=TopoDS.Edge_s(ex.Current())
        if not any(e.IsSame(old) for old in seen):
            seen.append(e)
            c=BRepAdaptor_Curve(e)
            ends=[c.Value(c.FirstParameter()),c.Value(c.LastParameter())]
            endpoints=[(p.X(),p.Y(),p.Z()) for p in ends]
            if selected_corner in endpoints:
                other=endpoints[1] if endpoints[0]==selected_corner else endpoints[0]
                axis=[i for i in range(3) if other[i]!=selected_corner[i]]
                assert len(axis)==1 and other[axis[0]]==(lo[axis[0]] if corner&(1<<axis[0]) else hi[axis[0]])
                op.Add(r,e);selected.append(axis[0])
        ex.Next()
    assert sorted(selected)==[0,1,2] and len(seen)==12
    op.Build();assert op.IsDone()
    solids=TopExp_Explorer(op.Shape(),TopAbs_SOLID);assert solids.More()
    solid=solids.Current();solids.Next();assert not solids.More() and BRepCheck_Analyzer(solid).IsValid()
    shells=TopExp_Explorer(solid,TopAbs_SHELL);assert shells.More()
    shell=shells.Current();shells.Next();assert not shells.More()
    v,a=GProp_GProps(),GProp_GProps()
    BRepGProp.VolumeProperties_s(solid,v,1e-10)
    BRepGProp.SurfaceProperties_s(solid,a,1e-10)
    exactv,exacta=analytic(lo,hi,r);vr,ar=float(exactv),float(exacta)
    assert all(abs(x-vr)<=1e-6 for x in (native_volume,v.Mass()))
    assert all(abs(x-ar)<=1e-6 for x in (native_area,a.Mass()))
    worst=0.;station_gap=0.
    center=[selected_corner[k]+(-r if corner&(1<<k) else r) for k in range(3)]
    signs=[1 if corner&(1<<k) else -1 for k in range(3)]
    for (f,iu,iv),p in sorted(pts.items()):
        t=iu/8.;w=iv/8.;expected=center.copy()
        if f==10:
            d=1+t*t+w*w
            radial=[2*t/d,2*w/d,(1-t*t-w*w)/d]
            expected=[center[k]+r*signs[k]*radial[k] for k in range(3)]
        else:
            axial=f-7
            n0,n1=(0,1) if axial==2 else (2,1-axial)
            if axial==2:
                q=2*math.sqrt(.5)*t*(1-t);d=(1-t)**2+q+t*t
                c,s=((1-t)**2+q)/d,(q+t*t)/d
            else:
                d=1+t*t;c,s=(1-t*t)/d,2*t/d
            expected[n0]+=r*signs[n0]*c;expected[n1]+=r*signs[n1]*s
            start,end=(lo[axial],center[axial]) if signs[axial]>0 else (center[axial],hi[axial])
            expected[axial]=(1-w)*start+w*end
        err=math.dist(p,expected);assert err<1e-10;station_gap=max(station_gap,err)
        vertex=BRepBuilderAPI_MakeVertex(gp_Pnt(*p)).Vertex()
        d=BRepExtrema_DistShapeShape(vertex,shell);assert d.IsDone()
        val=d.Value();assert math.isfinite(val) and 0<=val<=1e-7
        worst=max(worst,val)
    return {'selected_corner_bits':corner,'source_min_mm':lo,'source_max_mm':hi,'radius_mm':r,'selected_axes':selected,'actual_occt_valid_one_solid':True,'native_landmarks':len(pts),'native_topology':[10,23,15,2,0],'analytic_volume_mm3':str(exactv),'analytic_area_mm2':str(exacta),'native_volume_mm3':native_volume,'native_area_mm2':native_area,'occt_volume_mm3':v.Mass(),'occt_area_mm2':a.Mass(),'native_volume_gap_mm3':abs(native_volume-vr),'native_area_gap_mm2':abs(native_area-ar),'occt_volume_gap_mm3':abs(v.Mass()-vr),'occt_area_gap_mm2':abs(a.Mass()-ar),'max_native_to_occt_surface_gap_mm':worst,'max_independent_analytic_station_gap_mm':station_gap,'native_whole_paired_lift_bound_mm':whole,'native_sampled_seam_gap_mm':gap,'native_signed_g1_seam_angle_deg':angle,'native_radius_gap_mm':radial,'native_outward_normal_angle_deg':normal}
def main(path):
    cases,points=parse(path)
    rows=[provider(cases[i],points[i]) for i in sorted(cases)]
    return {'provider_version':getattr(OCP,'__version__','unknown'),'scope':'same original 3 selected incident box edges and constant equal circular radius; true spherical corner and opposite plane terminations; not arbitrary or variable radius fillets','actual_matched_operator_cases':len(rows),'rows':rows}
if __name__=='__main__':print(json.dumps(main(sys.argv[1]),indent=2))
