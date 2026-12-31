"""Independent high-order Green integration of actual native stored box nets.

No idealized box reconstruction. The optional STEP file is the same
native closed output, independently read and measured by OCCT.
"""
import json
import math
import pathlib
import sys
import numpy as np


def basis(n,t):
    t=np.asarray(t,dtype=float)
    return np.stack([math.comb(n,i)*t**i*(1-t)**(n-i) for i in range(n+1)],axis=-1)


def derivative(n,t):
    if n==0:
        return np.zeros((len(t),1))
    b=basis(n-1,t)
    z=np.zeros((len(t),1))
    return n*(np.concatenate([z,b],axis=1)-np.concatenate([b,z],axis=1))


def rational_curve(c,t):
    p=np.asarray(c['poles'])
    w=np.asarray(c['weights'])
    h=np.concatenate([p*w[:,None],w[:,None]],axis=1)
    n=len(w)-1
    a=basis(n,t)@h
    dt=derivative(n,t)@h
    uv=a[:,:2]/a[:,2,None]
    d=(dt[:,:2]-uv*dt[:,2,None])/a[:,2,None]
    return uv,d


def rational_surface(f,u,v):
    p,q=f['degrees']
    poles=np.asarray(f['poles']).reshape((q+1,p+1,3))
    w=np.asarray(f['weights']).reshape((q+1,p+1))
    h=np.concatenate([poles*w[:,:,None],w[:,:,None]],axis=2)
    bu,bv=basis(p,u),basis(q,v)
    du,dv=derivative(p,u),derivative(q,v)
    a=np.einsum('ni,nj,jik->nk',bu,bv,h)
    au=np.einsum('ni,nj,jik->nk',du,bv,h)
    av=np.einsum('ni,nj,jik->nk',bu,dv,h)
    xyz=a[:,:3]/a[:,3,None]
    xu=(au[:,:3]-xyz*au[:,3,None])/a[:,3,None]
    xv=(av[:,:3]-xyz*av[:,3,None])/a[:,3,None]
    return xyz,np.cross(xu,xv)


def integrate(data,order,parts):
    nodes,weights=np.polynomial.legendre.leggauss(order)
    origin=np.asarray(data['faces'][0]['poles'][0])
    volume=[];area=[]
    for f in data['faces']:
        sign=-1 if f['reversed'] else 1
        for ring in f['rings']:
            # All admitted original box fillet region outer rings are CCW.
            for c in ring:
                for i in range(parts):
                    t=(i+0.5+0.5*nodes)/parts
                    uv,d=rational_curve(c,t)
                    for (u,v),(_,dv),outer_w in zip(uv,d,weights):
                        if dv==0 or u<=0:
                            continue
                        uu=0.5*u*(nodes+1.)
                        vv=np.full_like(uu,v)
                        xyz,n=rational_surface(f,uu,vv)
                        mul=outer_w/(2*parts)*dv*weights*u/2
                        volume.extend(mul*np.sum((xyz-origin)*n,axis=1)*sign/3)
                        area.extend(mul*np.linalg.norm(n,axis=1))
    return math.fsum(volume),math.fsum(area)


def main(path):
    data=json.loads(pathlib.Path(path).read_text())
    expected=[9534383.46126325,338495.5712731289]
    for order,parts in [(6,1),(9,2),(12,2),(16,2),(20,3)]:
        m=integrate(data,order,parts)
        print("actual stored native controls",order,parts,m,"analytic residual",[x-y for x,y in zip(m,expected)])
    step=pathlib.Path(path+".stp")
    if step.exists():
        from OCP.STEPControl import STEPControl_Reader
        from OCP.IFSelect import IFSelect_RetDone
        from OCP.BRepGProp import BRepGProp
        from OCP.GProp import GProp_GProps
        from OCP.BRepCheck import BRepCheck_Analyzer
        from OCP.TopExp import TopExp_Explorer
        from OCP.TopAbs import TopAbs_SOLID
        reader=STEPControl_Reader();assert reader.ReadFile(str(step))==IFSelect_RetDone
        assert reader.TransferRoots()>0
        shape=reader.OneShape();it=TopExp_Explorer(shape,TopAbs_SOLID)
        assert it.More();solid=it.Current();it.Next();assert not it.More()
        assert BRepCheck_Analyzer(solid).IsValid()
        for eps in (1e-10,1e-12,1e-14):
            v,a=GProp_GProps(),GProp_GProps()
            BRepGProp.VolumeProperties_s(solid,v,eps);BRepGProp.SurfaceProperties_s(solid,a,eps)
            print("actual native STEP provider",eps,v.Mass(),a.Mass(),"analytic residual",v.Mass()-expected[0],a.Mass()-expected[1])


if __name__=="__main__":
    main(sys.argv[1])
