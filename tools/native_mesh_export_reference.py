"""Independent stdlib decode of actual native example's STL/OBJ/3MF exports."""
import json
import math
import struct
import sys
import xml.etree.ElementTree as ET
import zipfile
from collections import defaultdict
from pathlib import Path

def orient_edges(tris, n):
    edges=defaultdict(list)
    vertices=set()
    for tri in tris:
        assert len(set(tri))==3 and all(0<=v<n for v in tri)
        vertices.update(tri)
        for a,b in zip(tri,tri[1:]+tri[:1]):
            edges[tuple(sorted((a,b)))].append(a<b)
    assert len(vertices)==n
    assert all(sorted(uses)==[False,True] for uses in edges.values())
    return n-len(edges)+len(tris)
def signed_volume(vertices,tris):
    o=vertices[0]
    def sub(p):return tuple(a-b for a,b in zip(p,o))
    def cross(a,b):return(a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
    return math.fsum(sum(x*y for x,y in zip(sub(vertices[a]),cross(sub(vertices[b]),sub(vertices[c]))))/6 for a,b,c in tris)
def run(directory, profile=None):
    # The new exact fixture's analytic topology and volume are derived
    # independently of the native reference JSON and export evidence.
    expected_euler = 2
    analytic_volume = None
    if profile == "blind-two":
        analytic_volume = math.pi * (5.**2 * 4. - 1.**2 * 3. - .75**2 * 1.)
    elif profile == "through-two":
        expected_euler = -2
        analytic_volume = math.pi * (5.**2 - 1.**2 - .75**2) * 4.
    elif profile == "mixed-cavity":
        expected_euler = 0
        analytic_volume = math.pi * (5.**2 * 4. - 1.**2 * 4. - .75**2 * 1.)
    elif profile == "multi-mixed-cavity":
        expected_euler = -2
        analytic_volume = math.pi * (8.**2 * 4. - 1.**2 * 4. - .75**2 * 4. - 1.25**2 * 3. - .5**2 * 1.)
    else:
        assert profile is None
    src=json.loads((directory/"native-reference.json").read_text())
    p=[tuple(v) for v in src["vertices"]]
    triangles=[t[1] for t in src["triangles"]]
    assert orient_edges(triangles,len(p))==expected_euler
    volume=signed_volume(p,triangles)
    assert volume>0
    if analytic_volume is not None:
        assert abs(volume/analytic_volume-1.) < .005
    # OBJ: independently parse indices, original face groups and edge polylines.
    obj=(directory/"native.obj").read_text().splitlines()
    vertices=[];normals=[];faces=[];lines=[];group=None
    for line in obj:
        items=line.split()
        if not items:continue
        if items[0]=="v":vertices.append(tuple(map(float,items[1:])))
        if items[0]=="vn":normals.append(tuple(map(float,items[1:])))
        if items[0]=="g":group=items[1]
        if items[0]=="f":
            parsed=[tuple(int(v)-1 for v in item.split("//")) for item in items[1:]]
            assert all(0<=n<len(normals) for _,n in parsed)
            faces.append([int(group.removeprefix("native_face_")),[v for v,_ in parsed]])
        if items[0]=="l":lines.append([int(group.removeprefix("native_edge_")),[int(v)-1 for v in items[1:]]])
    assert vertices==p and faces==src["triangles"] and lines==src["edges"]
    assert len(normals)==3*len(triangles) and all(abs(math.hypot(*n)-1.)<1e-10 for n in normals)
    if profile in ("mixed-cavity", "multi-mixed-cavity"):
        # Independent known analytic supports from the actual emitted OBJ,
        # not just topology/reference JSON equality. Original IDs distinguish
        # target, through side, recessed blind side/floor and section rings.
        if profile == "mixed-cavity":
            expected_faces = set(range(1,7)) | set(range(1001,1005)) | set(range(2001,2006))
            supports = {0:(0.,0.,5.,0.,4.), 1000:(1.5,0.,1.,0.,4.), 2000:(-2.,1.,.75,3.,4.)}
        else:
            expected_faces = (set(range(1,7)) | set(range(1001,1005)) | set(range(2001,2005))
                              | set(range(3001,3006)) | set(range(4001,4006)))
            supports = {0:(0.,0.,8.,0.,4.), 1000:(-3.,-2.,1.,0.,4.), 2000:(3.,-2.,.75,0.,4.),
                        3000:(-3.,2.,1.25,1.,4.), 4000:(3.,2.,.5,3.,4.)}
        assert {face for face,_ in faces} == expected_faces
        max_radius_gap = 0.
        max_plane_gap = 0.
        for face,tri in faces:
            operand = (face//1000)*1000
            local = face-operand
            cx,cy,radius,lo,hi = supports[operand]
            for idx in tri:
                x,y,z = vertices[idx]
                r = math.hypot(x-cx,y-cy)
                if local <= 4:
                    max_radius_gap = max(max_radius_gap,abs(r-radius))
                    assert lo-1e-10 <= z <= hi+1e-10
                else:
                    max_plane_gap = max(max_plane_gap,abs(z-(lo if local==5 else hi)))
                    assert r <= radius+1e-10
        assert {edge for edge,_ in lines} == {off+base+j for off in supports for base in (10,20,30) for j in range(4)}
        for edge,line in lines:
            offset = (edge//1000)*1000
            local = edge-offset
            cx,cy,radius,lo,hi = supports[offset]
            for idx in line:
                x,y,z = vertices[idx]
                max_radius_gap = max(max_radius_gap,abs(math.hypot(x-cx,y-cy)-radius))
                if local<20:
                    max_plane_gap = max(max_plane_gap,abs(z-lo))
                elif local<30:
                    max_plane_gap = max(max_plane_gap,abs(z-hi))
                else:
                    assert lo-1e-10 <= z <= hi+1e-10
        assert max_radius_gap<1e-10 and max_plane_gap<1e-10
        print(f"Independent original analytic OBJ mixed sources: {len(expected_faces)} faces/{len(lines)} edges, radius_gap_mm={max_radius_gap:.12e} plane_gap_mm={max_plane_gap:.12e}")
    # 3MF: standard ZIP independently verifies CRC and XML relationship.
    with zipfile.ZipFile(directory/"native.3mf") as z:
        assert z.testzip() is None
        assert set(z.namelist())=={"[Content_Types].xml","_rels/.rels","3D/3dmodel.model"}
        rel=ET.fromstring(z.read("_rels/.rels"))
        assert rel[0].get("Target")=="/3D/3dmodel.model" and rel[0].get("Type")=="http://schemas.microsoft.com/3dmanufacturing/2013/01/3dmodel"
        ct=ET.fromstring(z.read("[Content_Types].xml"))
        assert any(a.get("Extension")=="model" and a.get("ContentType")=="application/vnd.ms-package.3dmanufacturing-3dmodel+xml" for a in ct)
        model=ET.fromstring(z.read("3D/3dmodel.model"))
        ns={"m":"http://schemas.microsoft.com/3dmanufacturing/core/2015/02"}
        assert model.get("unit")=="millimeter"
        assert model.find("m:build/m:item",ns).get("objectid")=="1"
        assert model.find("m:resources/m:object",ns).get("type")=="model"
        vertices=[tuple(float(v.get(d)) for d in "xyz") for v in model.findall(".//m:vertices/m:vertex",ns)]
        tris=[[int(t.get(d)) for d in ("v1","v2","v3")] for t in model.findall(".//m:triangles/m:triangle",ns)]
        assert vertices==p and tris==triangles and orient_edges(tris,len(vertices))==expected_euler
    # STL: explicitly recover exact binary32 vertex coincidences without tolerance welding.
    data=(directory/"native.stl").read_bytes()
    n=struct.unpack_from("<I",data,80)[0]
    assert n==len(triangles) and len(data)==84+50*n
    f32=lambda v:struct.unpack("<fff",struct.pack("<fff",*v))
    rounded=[f32(v) for v in p];mapping={v:i for i,v in enumerate(rounded)}
    assert len(mapping)==len(p)
    max_gap=max(math.dist(a,b) for a,b in zip(p,rounded))
    assert max_gap<=1e-5
    decoded=[]
    for k in range(n):
        row=struct.unpack_from("<12fH",data,84+k*50)
        assert row[-1]==0 and abs(math.hypot(*row[:3])-1)<1e-6
        decoded.append([mapping[tuple(row[3+3*j:6+3*j])] for j in range(3)])
    assert decoded==triangles and orient_edges(decoded,len(rounded))==expected_euler
    stl_volume=signed_volume(rounded,decoded)
    assert abs(stl_volume-volume)<1e-4
    print(f"Independent OBJ, 3MF and STL: vertices={len(p)} triangles={n} Euler={expected_euler} native_volume={volume:.12e} STL_volume={stl_volume:.12e} max_STL_quantization_mm={max_gap:.12e} source_edges={len(lines)}")

if __name__=="__main__":
    run(Path(sys.argv[1]), sys.argv[2] if len(sys.argv) == 3 else None)
