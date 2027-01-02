#!/usr/bin/env python3
"""Independent material-section oracle, not kernel/provider execution."""
import mpmath as m
m.mp.dps=65
A,B,H=map(m.mpf,(40,30,20))
def ref(r):
    r=list(map(m.mpf,r))
    def d(rad,z):
        if not rad or z<=H-rad:return m.mpf(0)
        t=z-H+rad
        return t*t/(rad+m.sqrt(max(m.mpf(0),rad*rad-t*t)))
    def length(k,z):return (A if k%2==0 else B)-d(r[(k+1)%4],z)-d(r[(k+3)%4],z)
    def quad(f,lo,hi,cuts):return m.quad(f,sorted(set([lo,hi]+[t for t in cuts if lo<t<hi])))
    cuts=[H-rad for rad in r]
    v=quad(lambda z:length(0,z)*length(1,z),0,H,cuts);area=A*B+length(0,H)*length(1,H)
    for k,rad in enumerate(r):
        area+=quad(lambda z:length(k,z),0,H-rad,cuts)
        if rad:
            ac=[m.asin((rad-adj)/rad) for adj in (r[(k+1)%4],r[(k+3)%4]) if 0<adj<rad]
            area+=rad*quad(lambda t:length(k,H-rad+rad*m.sin(t)),0,m.pi/2,ac)
    return v,area
if __name__=='__main__':
    for r in [(2,3,4,1),(4,1,3,2),(2,3,4,0),(2,2,2,2),(2,3,0,0)]:print(r,*(m.nstr(x,45) for x in ref(r)))
