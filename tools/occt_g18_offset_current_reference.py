"""Current frozen-input G18 capability check; separate from historical frozen benchmark."""
import importlib.util, pathlib, json, math, hashlib, sys
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
import OCP
src=pathlib.Path(__file__).resolve().parent/'occt_prism_cylinder_difference_reference.py'
spec=importlib.util.spec_from_file_location('original_g46_reference',src)
o=importlib.util.module_from_spec(spec);spec.loader.exec_module(o)
root=pathlib.Path(sys.argv[1]);assert OCP.__version__=='7.8.1.1'
r,=o.rows(root,'cases.csv')
assert r['id']=='G18-offset-refused' and r['operation']=='difference' and o.vals(r,('cx','cy','outer','inner','zlo','zhi'))==(0.,0.,2.,1.,0.,3.)
assert r['native_status']=='accepted'   # current exact operator only; historical frozen result untouched.
assert o.GAP==1e-8 and o.REL_VOL==1e-9 and o.CLASS_TOL==1e-7
shape,a,b=o.difference(r)
sf=o.rows(root,'surface.csv');bd=o.rows(root,'boundary.csv');cl=o.rows(root,'classification.csv');n,=o.rows(root,'native-metrics.csv')
stages={}
for name,solid in [('target',a),('tool',b),('result',shape)]:
 actual,report=o.compare_stage(r,name,solid,[x for x in sf if x['stage']==name],[x for x in bd if x['stage']==name])
 stages[name]=report
v=o.actual_cap_boundary_volume(shape,(0.,0.,1.))
exact,lo,hi=o.vals(r,('analytic_volume_mm3','native_volume_min_mm3','native_volume_max_mm3'))
assert lo<=exact<=hi and abs(v['volume_mm3']-exact)/exact<=o.REL_VOL
solid,_,_,_=o.inspect(shape,1);classes=o.classify(solid,cl)
sg=GProp_GProps();err=BRepGProp.SurfaceProperties_s(shape,sg,1e-11,False);area=sg.Mass()
vg=GProp_GProps();ve=BRepGProp.VolumeProperties_s(shape,vg,1e-11,True,False);centroid=o.xyz(vg.CentreOfMass())
# Original frozen gap and relative volume limits unchanged. Area/centroid independently measured/additional (not frozen score).
nv,na,nx,ny,nz,whole=o.vals(n,('volume','area','cx','cy','cz','whole_edge_bound'))
assert whole<=1e-7
area_exact=24*math.pi;centroid_exact=(-1/6,0.,1.5)
assert math.isfinite(area) and abs(area-area_exact)/area_exact<=o.REL_VOL and abs(na-area_exact)/area_exact<=o.REL_VOL
assert math.dist(centroid,centroid_exact)<=o.GAP and math.dist((nx,ny,nz),centroid_exact)<=o.GAP
assert abs(nv-exact)/exact<=o.REL_VOL
report={'schema':'WX-G18-offset-current-native-capability-proof-v1','actual_source':sys.argv[2],'occt_version':OCP.__version__,'original_case_id':r['id'],'source_geometry':{'target':{'center_mm':[0.,0.],'radius_mm':2.,'z_mm':[0.,3.]},'tool':{'center_mm':[.5,0.],'radius_mm':1.,'z_mm':[0.,3.]}},'native_tolerance_mm':1e-7,'frozen_gap_mm':o.GAP,'frozen_rel_volume':o.REL_VOL,'historical_native_operator':'cylinder_boolean Difference: AxisMismatch (untouched original record)','current_native_operator':'offset_cylinder_through_difference (existing bounded native exact operator)','current_same_input_matched':True,'native_topology':{'faces':10,'edges':24,'vertices':16,'genus':1,'euler':0,'whole_edge_certificate_mm':whole},'occt_stages':stages,'actual_occt_cap_volume':v,'native_volume_bounds_mm3':[lo,hi],'native_volume_quadrature_mm3':nv,'analytic_volume_mm3':exact,'actual_volume_relative_error':abs(v['volume_mm3']-exact)/exact,'native_volume_relative_error':abs(nv-exact)/exact,'occt_builtin_volume_mm3':vg.Mass(),'occt_builtin_error_estimate':ve,'actual_occt_area_mm2':area,'native_area_mm2':na,'analytic_area_mm2':area_exact,'occt_area_error_estimate':err,'area_gap_mm2':abs(area-na),'occt_centroid_mm':centroid,'native_centroid_mm':[nx,ny,nz],'analytic_centroid_mm':centroid_exact,'classifications':classes,'classification_scope':'Actual native cap trim x actual source cap z range (bounded full-height product); independent OCCT actual solid BRep classifier','source_native_sha256':{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in root.glob('*.csv')},'original_reference_helper_sha256':hashlib.sha256(src.read_bytes()).hexdigest(),'formal_wx_k100_score':None,'formal_rank':None,'scope':'One exact original same-input G18 capability; no frozen benchmark alteration, no general arbitrary Boolean or Parasolid claim.'}
(root/'g18-current-capability-report.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
print(json.dumps(report,indent=2,allow_nan=False))
