"""Exact independent analytic audit of the frozen new mapped fan trim input."""
from fractions import Fraction as F
import json
def bezier(p,t):
 return sum(x*b for x,b in zip(p,((1-t)**2,2*(1-t)*t,t*t)))
P=[[F(0),F(3,2),F(4)],[F(8),F(13,2),F(4)]]
phi_controls=[F(0),F(3,8),F(1)]
assert P[0]==[4*x for x in phi_controls]
assert P[1]==[8-4*x for x in phi_controls]
rows=[]
for i in range(129):
 f=F(i,128)
 phi=F(3,4)*f+F(1,4)*f*f
 for h,p in enumerate(P):
  candidate=bezier(p,f)
  t=phi/2 if h==0 else 1-phi/2
  original=8*t
  legacy=4*f if h==0 else 8-4*f
  assert candidate==original
  rows.append(dict(half=h,f=str(f),candidate_x=str(candidate),mapped_original_x=str(original),legacy_affine_error_mm=str(abs(candidate-legacy))))
assert max(F(r['legacy_affine_error_mm']) for r in rows)==F(1,4)
print(json.dumps(dict(scope='exact original input fixture algebra and source correspondence; not certificate of actual native returned surface',count=len(rows),whole_input_map_identity_from_exact_Bernstein_coefficients=True,legacy_affine_gap_max_mm=.25,derivative_min=0.75,records=rows),indent=2))
