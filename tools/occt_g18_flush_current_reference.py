"""Actual generic flush same-input comparison; no transfer of specialized interval."""
import importlib.util,pathlib,json,math,hashlib,sys,csv
from fractions import Fraction as F
from collections import defaultdict
from math import comb
import OCP
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
p=pathlib.Path(__file__).resolve().parent/'occt_prism_cylinder_difference_reference.py'
spec=importlib.util.spec_from_file_location('original_g46_reference',p);o=importlib.util.module_from_spec(spec);spec.loader.exec_module(o)
root=pathlib.Path(sys.argv[1]);assert OCP.__version__=='7.8.1.1'
r,=o.rows(root,'cases.csv')
assert r['id']=='G18-offset-refused' and r['operation']=='difference' and o.vals(r,('cx','cy','outer','inner','zlo','zhi'))==(0.,0.,2.,1.,0.,3.)
assert r['native_volume_min_mm3']==r['native_volume_max_mm3']=='' # no borrowed specialized interval
assert o.GAP==1e-8 and o.REL_VOL==1e-9 and o.CLASS_TOL==1e-7
shape,a,b=o.difference(r);sf=o.rows(root,'surface.csv');bd=o.rows(root,'boundary.csv');cl=o.rows(root,'classification.csv');nm,=o.rows(root,'native-metrics.csv')
stages={}
for name,solid in [('target',a),('tool',b),('result',shape)]:
 _,report=o.compare_stage(r,name,solid,[x for x in sf if x['stage']==name],[x for x in bd if x['stage']==name]);stages[name]=report
solid,_,_,_=o.inspect(shape,1);classes=o.classify(solid,cl)
vol=o.actual_cap_boundary_volume(shape,(0.,0.,1.));exact=9*math.pi
assert abs(vol['volume_mm3']-exact)/exact<=o.REL_VOL
sg=GProp_GProps();ae=BRepGProp.SurfaceProperties_s(shape,sg,1e-11,False);area=sg.Mass()
vg=GProp_GProps();ve=BRepGProp.VolumeProperties_s(shape,vg,1e-11,True,False);centroid=o.xyz(vg.CentreOfMass())
nv,na,nx,ny,nz,estimated,whole=o.vals(nm,('volume','area','cx','cy','cz','estimated_volume_error','whole_edge_bound'))
assert abs(nv-exact)/exact<=o.REL_VOL and whole<=1e-7
assert abs(area-24*math.pi)/(24*math.pi)<=o.REL_VOL and abs(na-24*math.pi)/(24*math.pi)<=o.REL_VOL
assert math.dist(centroid,(-1/6,0,1.5))<=o.GAP and math.dist((nx,ny,nz),(-1/6,0,1.5))<=o.GAP
# Full-domain rational curve equivalence bound, with exact represented binary64 inputs.
# Bernstein product directly computes exact degree-(m+n) homogeneous cross-product coefficients.
def prod(a,b):
 m=len(a)-1;n=len(b)-1
 return [sum(F(comb(m,i)*comb(n,k-i),comb(m+n,k))*a[i]*b[k-i] for i in range(max(0,k-n),min(m,k)+1)) for k in range(m+n+1)]
pairs=defaultdict(lambda:defaultdict(list))
for q in o.rows(root,'cap-pcurve-pairs.csv'):pairs[(int(q['face']),int(q['arc']))][q['kind']].append(q)
assert set(pairs)=={(f,i) for f in [5,6] for i in range(4)}
bound=[]
for (face,arc),ss in sorted(pairs.items()):
 assert set(ss)=={'general','specialized'}
 def read(k,d):
  q=sorted(ss[k],key=lambda x:int(x['index']));assert len(q)==d+1 and [int(v['index']) for v in q]==list(range(d+1)) and all(int(v['degree'])==d for v in q)
  poles=[[F.from_float(float(v[w])) for w in ('u','v')]for v in q];w=[F.from_float(float(v['weight']))for v in q];assert min(w)>0
  return poles,w
 A,wa=read('general',3);B,wb=read('specialized',2);assert A[0]==B[0] and A[-1]==B[-1]
 den=min(wa)*min(wb);c=[]
 for z in range(2):
  p=prod([x[z]*w for x,w in zip(A,wa)],wb);q=prod([x[z]*w for x,w in zip(B,wb)],wa)
  c.append(max(abs(x-y)for x,y in zip(p,q))/den)
 square=sum(v*v for v in c)
 # exact rational comparison; printed float is descriptive, not threshold proof.
 assert square<=F.from_float(o.GAP)**2
 bound.append({'face':face,'arc':arc,'coordinate_bounds_fraction':[str(v)for v in c],'euclidean_bound_squared_fraction':str(square),'euclidean_bound_mm_display':math.sqrt(float(square)),'denominator_lower_bound_fraction':str(den),'shared_oriented_endpoints':True})
report={'schema':'WX-G18-offset-general-flush-current-evidence-v1','actual_source':sys.argv[2],'occt_version':OCP.__version__,'original_case_id':r['id'],'native_operator':'boolean_shells_flush','native_tolerance_mm':1e-7,'same_original_geometry':True,'actual_native_one_shell_topology':{'faces':10,'edges':24,'vertices':16,'euler':0,'genus':1,'whole_edge_cert_mm':whole,'eight_wall_regions_original_exact':True,'two_cap_supports_and_outer_rings_original_exact':True},'actual_occt_stages':stages,'actual_occt_cap_volume':vol,'native_volume_quadrature_mm3':nv,'native_volume_estimated_error_mm3':estimated,'native_volume_interval':'unavailable for this generic output; no borrowed specialized interval; specialized exact operator separately meets frozen native interval requirement','native_volume_relative_error':abs(nv-exact)/exact,'actual_cap_volume_relative_error':abs(vol['volume_mm3']-exact)/exact,'occt_builtin_volume_mm3':vg.Mass(),'occt_builtin_error_estimate':ve,'native_area_mm2':na,'actual_occt_area_mm2':area,'area_gap_mm2':abs(na-area),'actual_occt_area_error_estimate':ae,'native_centroid_mm':[nx,ny,nz],'actual_occt_centroid_mm':centroid,'classifications':classes,'whole_domain_cap_hole_pair_bounds':bound,'max_cap_hole_pair_bound_mm_display':max(x['euclidean_bound_mm_display']for x in bound),'frozen_gap_mm':o.GAP,'frozen_volume_rel':o.REL_VOL,'same_input_physical_comparison_pass':True,'scope':'Generic flush current evidence passes actual physical, topology, measured mass and cap trim comparison; specialized bounded native exact interval is the selected canonical current matched case, not a fabricated general interval. Original frozen v2 unchanged. Regularized route evidence is separate (original a70 refusal; bounded successor has its own native/OCCT proof gate), not an additional matched case. No formal score/rank.'}
(root/'g18-general-flush-current-report.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n');print(json.dumps(report,indent=2,allow_nan=False))
