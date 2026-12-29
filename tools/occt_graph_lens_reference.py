"""Optional independent OCCT benchmark; never a Witness X runtime dependency.

Generate the synthetic input through the Rust fixture before invoking this
script. Requires a separately installed OCP (tested with 7.8.1.1).
"""
from pathlib import Path
import csv,json,sys,math,time,itertools
from collections import defaultdict
from OCP.BRepAdaptor import BRepAdaptor_Surface
from OCP.STEPControl import STEPControl_Reader
from OCP.IFSelect import IFSelect_RetDone
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
from OCP.TopExp import TopExp
from OCP.TopTools import TopTools_IndexedMapOfShape
from OCP.TopAbs import TopAbs_SOLID,TopAbs_SHELL,TopAbs_FACE,TopAbs_EDGE,TopAbs_VERTEX
from OCP.TopoDS import TopoDS
from OCP.BRep import BRep_Tool
import OCP
if len(sys.argv) not in (2, 3) or (len(sys.argv) == 3 and sys.argv[2] not in ('--higher-degree', '--height-edit')):
    raise SystemExit("usage: python tools/occt_graph_lens_reference.py OUTPUT_DIRECTORY [--higher-degree | --height-edit]")
root=Path(sys.argv[1])
mode = sys.argv[2] if len(sys.argv) == 3 else '--boolean'
expected_files = 112 if mode == '--boolean' else 40
fixture = {'--boolean': 'STEP-OCCT001', '--higher-degree': 'STEP-DEG-OCCT001', '--height-edit': 'SOLID-EDIT-OCCT001'}[mode]
expected_operation = {'--higher-degree': 'high-degree', '--height-edit': 'height-edit'}.get(mode)
results=[]
samples=defaultdict(lambda:defaultdict(list))
for row in csv.DictReader((root/'samples.csv').open()):
    samples[row['file']][row['face']].append(tuple(float(row[k]) for k in ['u','v','x','y','z']))
def surface_error(shape, filename):
    faces=maps(shape,TopAbs_FACE)
    imported=[BRepAdaptor_Surface(TopoDS.Face_s(faces.FindKey(i))) for i in range(1,faces.Extent()+1)]
    source=list(samples[filename].values())
    if len(source) != 2 or any(len(group) != 49 for group in source):
        raise ValueError('incomplete reference stations')
    if len(source)!=len(imported): raise ValueError('face sample group mismatch')
    def score(stations, face):
        err=0.
        for u,v,x,y,z in stations:
            if not (face.FirstUParameter()-1e-12<=u<=face.LastUParameter()+1e-12 and face.FirstVParameter()-1e-12<=v<=face.LastVParameter()+1e-12):
                return math.inf
            p=face.Value(u,v)
            distance=math.dist([x,y,z],[p.X(),p.Y(),p.Z()])
            if not math.isfinite(distance): raise ValueError("nonfinite surface distance")
            err=max(err,distance)
        return err
    scores=[[score(group,f) for f in imported] for group in source]
    err=min(max(scores[i][j] for i,j in enumerate(p)) for p in itertools.permutations(range(len(imported))))
    if not math.isfinite(err): raise ValueError('no source-to-import face parameter correspondence')
    return err,sum(map(len,source))

def maps(shape,kind):
    m=TopTools_IndexedMapOfShape()
    TopExp.MapShapes_s(shape,kind,m)
    return m
manifest = list(csv.DictReader((root/'manifest.csv').open()))
if len(manifest) != expected_files or len({r['file'] for r in manifest}) != expected_files or len({int(r['case']) for r in manifest}) != 40 or set(samples) != {r['file'] for r in manifest} or (expected_operation and any(r['operation'] != expected_operation for r in manifest)):
    raise SystemExit('incomplete 40-pair fixture manifest')
for row in manifest:
    t=time.monotonic()
    try:
        r=STEPControl_Reader()
        status=r.ReadFile(str(root/row['file']))
        if status!=IFSelect_RetDone: raise ValueError(f'ReadFile status={status}')
        if not r.TransferRoots(): raise ValueError('TransferRoots failed')
        shape=r.OneShape()
        if shape.IsNull(): raise ValueError('empty result')
        inventory=[maps(shape,k).Extent() for k in (TopAbs_SOLID,TopAbs_SHELL,TopAbs_FACE,TopAbs_EDGE,TopAbs_VERTEX)]
        valid=BRepCheck_Analyzer(shape).IsValid()
        shells=maps(shape,TopAbs_SHELL)
        closed=all(BRep_Tool.IsClosed_s(shells.FindKey(i)) for i in range(1,shells.Extent()+1))
        p=GProp_GProps()
        err=BRepGProp.VolumeProperties_s(shape,p,1e-10,True,False)
        volume=p.Mass()
        if not math.isfinite(volume) or volume <= 0 or not math.isfinite(err):
            raise ValueError("nonfinite or nonpositive volume")
        lo,hi=float(row['volume_min_mm3']),float(row['volume_max_mm3'])
        vol_err=max(lo-volume,volume-hi,0.)
        gap,n=surface_error(shape,row["file"])
        results.append(dict(file=row['file'],surface_gap_mm=gap,surface_stations=n,inventory=inventory,valid=valid,closed=closed,volume=volume,vol_err=vol_err,volume_relative_error=vol_err/(0.5*(lo+hi)),integration_error=err,ms=(time.monotonic()-t)*1000))
    except Exception as exc:
        results.append(dict(file=row['file'],error=str(exc)))
summary={'version':OCP.__version__,'files':len(results),'read_ok':sum('error' not in r for r in results),'valid':sum(r.get('valid',False) for r in results),'closed':sum(r.get('closed',False) for r in results),'exact_inventory':sum(r.get('inventory')==[1,1,2,4,4] for r in results),'surface_samples':sum(r.get('surface_stations',0) for r in results),'max_surface_gap_mm':max((r.get('surface_gap_mm',0) for r in results),default=0),'max_absolute_volume_error_mm3':max((r.get('vol_err',0) for r in results),default=0),'max_relative_volume_error':max((r.get('volume_relative_error',0) for r in results),default=0)}
print(json.dumps(summary,indent=2))
print('failures',json.dumps([r for r in results if not r.get('valid') or not r.get('closed') or r.get('inventory')!=[1,1,2,4,4]][:6],indent=2))
(root/'occt-results.json').write_text(json.dumps({'summary':summary,'cases':results},indent=2))

passed = (summary['files'] == summary['read_ok'] == summary['valid'] ==
          summary['closed'] == summary['exact_inventory'] == expected_files and
          summary['surface_samples'] == expected_files * 98 and
          summary['max_surface_gap_mm'] <= 0.001 and
          summary['max_relative_volume_error'] <= 1e-9)
if not passed:
    raise SystemExit(f'{fixture} acceptance failed')
print(f'{fixture} PASS: 40 fixture cases, {expected_files} external CAD solid reads')
