"""Independent exact rational Bernstein support displacement oracle."""
from fractions import Fraction as F
from pathlib import Path
import argparse
import json
import re

def oracle():
    w = [F(1), F(1, 2), F(1)]

    def row(t):
        b = [(1-t)**2, 2*t*(1-t), t*t]
        den = sum(x*y for x,y in zip(b,w))
        return [x*y/den for x,y in zip(b,w)]

    gap, bulge = F(1,8192), F(1,512)
    grid=[F(i,20) for i in range(21)]
    interior=max(bulge*row(u)[1]*row(v)[1] for u in grid for v in grid)
    seam=max(gap*row(u)[1]*row(v)[0] for u in grid for v in grid)
    assert interior == F(1,4608) and seam == F(1,24576)
    return interior,seam,bulge

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--native-log",type=Path)
    a=p.parse_args()
    interior,seam,bound=oracle()
    data={"independent_exact_interior_peak_mm":str(interior),
          "independent_exact_seam_peak_mm":str(seam),
          "independent_whole_coefficient_bound_mm":str(bound),
          "independent_post_curvature_per_mm":0,
          "source_grid_stations":2646,"paired_pcurve_stations":300,
          "native_values_observed":False}
    if a.native_log:
        t=a.native_log.read_text()
        m=re.search(r"mixed 2646 original stations max displacement=([0-9.eE+\-]+), 300 paired stations gap=([0-9.eE+\-]+), measurements=RepairMeasurements \{([^\n]+)",t)
        if not m:
            raise RuntimeError("actual mixed native measurement line missing")
        measured,paired=map(float,m.groups()[:2])
        mid=re.search(r"mixed independent stages: source seam gap=([0-9.eE+\-]+), seam bound=([0-9.eE+\-]+), planar bound=([0-9.eE+\-]+), composed per-face bound=([0-9.eE+\-]+), intermediate sewn=true",t)
        if not mid:
            raise RuntimeError("independent intermediate stage measurement line missing")
        source_gap,seam_bound,planar_bound,composed=map(float,mid.groups())
        assert abs(source_gap-float(seam))<=1e-12
        assert seam_bound>=float(F(1,8192)) and planar_bound>=float(bound)
        assert composed==max(seam_bound,planar_bound)
        fields=m.group(3)
        def field(name):
            match=re.search(r"\b"+name+r": ([0-9.eE+\-]+)",fields)
            if not match:
                raise RuntimeError("missing actual native field "+name)
            return float(match.group(1))
        certified=field("whole_support_displacement_upper_mm")
        assert abs(measured-float(interior)) <= 1e-12
        assert paired<=1e-7 and float(bound)<=certified<=.003
        assert certified==composed
        assert field("max_sampled_support_displacement_mm")<=certified+1e-12
        assert field("max_protected_face_sample_move_mm")==0
        assert field("max_protected_hardpoint_move_mm")<=1e-12
        assert field("max_paired_lift_bound_mm")<=1e-7
        assert field("independent_source_stations")==2646
        assert field("changed_poles")==3 and field("exact_insertions")==0
        assert field("min_projected_normal_lower_bound")>0
        certs=re.findall(r"certified_planar_curvature_per_mm: ([0-9.eE+\-]+)", fields)
        assert len(certs)==2 and all(float(v)==0 for v in certs)
        data.update(native_values_observed=True, actual_sample_peak_mm=measured,
                    actual_before_seam_gap_mm=source_gap,
                    actual_first_seam_bound_mm=seam_bound,
                    actual_second_planar_bound_mm=planar_bound,
                    actual_composed_per_face_mm=composed, intermediate_sewn=True,
                    actual_paired_peak_mm=paired,actual_whole_support_bound_mm=certified,
                    actual_changed_poles=3,actual_planar_certificates=2,
                    comparison="independent Fraction oracle agrees")
    print(json.dumps(data,indent=2))
if __name__=="__main__":
    main()
