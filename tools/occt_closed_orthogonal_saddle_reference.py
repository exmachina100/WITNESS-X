"""Independent physical divergence integral and actual OCCT fitted closed saddle.

Native accepts only the symmetric finite equal-radius profile here. The
provider's approximate surface is an actual same-input diagnostic, not
an assertion of an identical exact parametric law.
"""
import math
import pathlib
import sys
import numpy as np
from scipy.integrate import dblquad
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
from OCP.BRepExtrema import BRepExtrema_DistShapeShape
from OCP.TopAbs import TopAbs_FACE
from OCP.TopoDS import TopoDS
from OCP.gp import gp_Pnt
from occt_orthogonal_saddle_patch_reference import crossed, explore


def independent(r=3., rho=.25, height=7.):
    offset = r + rho

    def area_volume(v, theta):
        c, s = math.cos(theta), math.sin(theta)
        d, dt = s*s, 2*s*c
        center = offset*np.array([c, s, c])
        center_t = offset*np.array([-s, c, -s])
        n1, n2 = np.array([c,s,0.]), np.array([0.,s,c])
        n1t, n2t = np.array([-s,c,0.]), np.array([0.,c,-s])
        g = 1+d+v*v*(1-d)
        gt, gv = dt*(1-v*v), 2*v*(1-d)
        a = 1+d-2*v*d-v*v*(1-d)
        at, av = dt*(1-v)**2, -2*d-2*v*(1-d)
        h = a*n1+2*v*n2
        ht, hv = at*n1+a*n1t+2*v*n2t, av*n1+2*n2
        normal = h/g
        nt, nv = (ht*g-h*gt)/(g*g), (hv*g-h*gv)/(g*g)
        point = center-rho*normal
        tangent_t, tangent_v = center_t-rho*nt, -rho*nv
        normal_area = np.cross(tangent_t,tangent_v)
        if np.dot(normal_area,normal)<0:
            normal_area=-normal_area
        return np.linalg.norm(normal_area), np.dot(point,normal_area)/3.

    # Eight equal half-branches; untouched original caps and 16
    # original-support trimmed lateral quarter faces.
    ribbon_a, ribbon_v = [
        dblquad(lambda v,t: area_volume(v,t)[i],0.,math.pi/2,0.,1.,
                epsabs=1e-11,epsrel=1e-11)[0] for i in range(2)
    ]
    side = 16*r*(height*math.pi/2-offset)
    cap = 4*math.pi*r*r
    return side*r/3 + cap*height/3 + 8*ribbon_v, side+cap+8*ribbon_a


def main(closed_log, branch_log):
    native = [l.split() for l in pathlib.Path(closed_log).read_text().splitlines()
              if l.startswith("NATIVE_CLOSED_SADDLE ")]
    assert len(native)==1
    volume, area, lift = map(float,native[0][1:4])
    assert tuple(map(int,native[0][4:])) == (60,148,90)
    assert lift <= 1e-7
    expected_v, expected_a = independent()
    print("Independent analytic closed saddle", expected_v, expected_a,
          "native", volume, area,"residual",abs(volume-expected_v),abs(area-expected_a))
    assert abs(volume-expected_v)<1e-5 and abs(area-expected_a)<1e-5
    rounded = crossed(3.,3.)
    props = GProp_GProps()
    BRepGProp.VolumeProperties_s(rounded,props,1e-12)
    occt_v=props.Mass()
    BRepGProp.SurfaceProperties_s(rounded,props,1e-12)
    occt_a=props.Mass()
    print("Actual OCCT closed saddle fitted law volume/area",occt_v,occt_a,
          "independent exact-law difference",abs(occt_v-expected_v),abs(occt_a-expected_a))
    points=[tuple(map(float,l.split()[1:])) for l in pathlib.Path(branch_log).read_text().splitlines()
            if l.startswith("BRANCH_P ")]
    assert len(points)==96
    closed_points=[tuple(map(float,l.split()[1:])) for l in pathlib.Path(closed_log).read_text().splitlines()
                   if l.startswith("CLOSED_SADDLE_P ")]
    assert len(closed_points)==40
    points.extend(closed_points)
    faces=explore(rounded,TopAbs_FACE,TopoDS.Face_s)
    maximum=0.
    for p in points:
        vert=BRepBuilderAPI_MakeVertex(gp_Pnt(*p)).Vertex()
        distances=[]
        for face in faces:
            e=BRepExtrema_DistShapeShape(vert,face)
            e.Perform()
            if e.IsDone():distances.append(e.Value())
        assert distances
        maximum=max(maximum,min(distances))
    print("Actual complete-branch middle landmarks",len(points),"provider boundary max gap mm",maximum)
    assert math.isfinite(maximum) and maximum<1e-4


if __name__=="__main__":
    main(sys.argv[1],sys.argv[2])
