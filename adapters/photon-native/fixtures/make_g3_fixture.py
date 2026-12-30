"""Independent documented fixture generator; CLI itself never constructs sources.
Only standard Python and integer/dyadic Bernstein conversion; no kernel import.
"""
import json, math
from collections import defaultdict
from pathlib import Path
def prod(*polys):
    v={(0,0):1}
    for p in polys:
        out=defaultdict(int)
        for (a,b),c in v.items():
            for (i,j),d in p.items():out[a+i,b+j]+=c*d
        v=dict(out)
    return v
def add(*terms):
    out=defaultdict(int)
    for p,k in terms:
        for a,c in p.items():out[a]+=c*k
    return dict(out)
q={(2,0):16,(1,0):-16,(0,2):16,(0,1):-16,(0,0):7}
Q={(0,2):16,(0,1):-16,(0,0):7}
t={(0,0):1,(1,0):-1}
v={(0,2):1,(0,3):-2,(0,4):1}
K=add((prod(Q,Q),1),(prod(Q,Q,t),2),(prod(Q,t),32),(prod(Q,Q,t,t),1),(prod(Q,t,t),48),(prod(t,t),256),(prod(t,t,t),-512))
common=prod({(2,0):1},q,q,v,K)
interior=prod({(2,0):1},t,t,t,t,q,q,v)
def coeff(p,scale):
    return [sum(c*(2520//math.comb(10,a))*(27720//math.comb(12,b))*math.comb(i,a)*math.comb(j,b) for (a,b),c in p.items() if a<=i and b<=j)/scale for j in range(13) for i in range(11)]
m=[coeff(common,2**32),coeff(interior,2**22)]
def axis(d):return dict(degree=d,knots=[0.]*(d+1)+[1.]*(d+1))
def arc(p,w):return dict(axis=axis(len(p)-1),poles=p,weights=w)
corners=[[0.,0.],[1.,0.],[1.,1.],[0.,1.]]
outer=[arc([corners[i],corners[(i+1)%4]],[1.,1.]) for i in range(4)]
quadrants=[[1.,0.],[0.,1.],[-1.,0.],[0.,-1.]]
def xy(p):return [0.5+0.25*x for x in p]
hole=[]
for a,b in zip(quadrants,quadrants[1:]+quadrants[:1]):
    hole.append(arc([xy(a),xy([a[0]+b[0],a[1]+b[1]]),xy(b)],[.5,.5,1.]))
ids=["native-left","native-right","fixed-support"]
panels=[]
for k,name in enumerate(ids):
    poles=[]
    for j in range(13):
        for i in range(11):
            x=2.*i if k==2 else 10.*k+i
            idx=j*11+(10-i if k==1 else i)
            z=0.
            if k!=2:
                x0=10.*k
                z=x/8.+(9.*x0*x0+18.*x0*i+20.*i*(i-1.)/2.)/16384.+m[0][idx]+[2.,-1.][k]*m[1][idx]
            poles.append([x,j*.25,z])
    panels.append(dict(source_id=name,u=axis(10),v=axis(12),poles_mm=poles,weights=[1.]*143,outer=outer,holes=[] if k==2 else [hole]))
def seam(a,b,ea,eb,order,widths):
    return dict(a=dict(source_id=ids[a],edge=ea),b=dict(source_id=ids[b],edge=eb),reverse=False,order=order,widths_mm=widths)
document=dict(profile=dict(kind="g3_moving_seam",editable_source_ids=ids[:2]),panels=panels,seams=[seam(0,1,"u_max","u_min",3,[10.,10.]),seam(0,2,"u_min","u_min",0,[10.,20.])])
def unit(p):
    n=math.sqrt(sum(x*x for x in p));return [x/n for x in p]
views=[]
for id,y in [("drawn central studio stroke",1.5),("drawn upper studio stroke",.625)]:
    samples=[]
    for x in [.9,1.5,2.1,3.7,5.,6.4,7.9,8.4,9.,9.4,10.9,11.5,12.1,13.7,15.,16.4,17.9,18.4,19.,19.4]:
        local=x-10. if x>=10. else x
        front=y!=1.5 or not 2.5<=local<7.5
        p=[x,y,x/8.+9.*x*x/16384. if front else 0.]
        n=unit([-.125-18.*x/16384.,0.,1.]) if front else [0.,0.,1.]
        incident=unit([p[0],0.,p[2]-1600.]);dot=sum(a*b for a,b in zip(incident,n))
        d=[a-2.*dot*b for a,b in zip(incident,n)];t=(1600.-p[2])/d[2]
        samples.append(dict(pixel=[500.+8000.*p[0]/(1600.-p[2]),400.],desired_bar_fraction=(p[0]+t*d[0]+10000.)/20000.,weight=1.))
    views.append(dict(view_id=id,view_weight=1.,camera=dict(origin_mm=[0.,y,1600.],right=[1.,0.,0.],up=[0.,1.,0.],forward=[0.,0.,-1.],focal_px=[8000.,8000.],principal_px=[500.,400.],viewport_px=[1000,800],depth_range_mm=[1.,3200.]),bar_endpoints_mm=[[-10000.,y,1600.],[10000.,y,1600.]],gap_scale_mm=8.,samples=samples,max_material_drift_px=.2,min_screen_rms_reduction=.95))
edit=dict(views=views,controls=dict(kind="two_panel",sources=[dict(source_id=ids[0],max_amplitude_mm=32.,hardpoints=[[0.,.5],[.25,.5]]),dict(source_id=ids[1],max_amplitude_mm=32.,hardpoints=[[1.,.5],[.75,.5]])],max_seam_amplitude_mm=8.))
for name,obj in [("g3_document.json",document),("g3_edit.json",edit)]:
    Path(__file__).with_name(name).write_text(json.dumps(obj,separators=(",",":"),allow_nan=False)+"\n")
