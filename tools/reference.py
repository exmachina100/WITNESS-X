"""Independent exact-arithmetic reference; no dependency on the Rust implementation."""
from fractions import Fraction as F
from math import comb


def crown(s, v, delta):
    return 110 + 300*v*(1-v) + 100*s*(1-s) + 32*s*v + 16*delta*s*(1-s)*v*(1-v)


def poles(i, delta):
    a, h = F(i,5), F(1,5)
    q = [a-a*a, h*(1-2*a), -h*h]
    c = [[F(0) for _ in range(4)] for _ in range(4)]
    c[0][0] = 110
    c[1][0] = 300+32*a
    c[2][0] = -300
    c[1][1] = 32*h
    for k in range(3):
        c[0][k] += 100*q[k]
        c[1][k] += 16*delta*q[k]
        c[2][k] -= 16*delta*q[k]
    return [[sum(c[b][a]*F(comb(u,a),comb(3,a))*F(comb(v,b),comb(3,b))
                 for a in range(u+1) for b in range(v+1)) for u in range(4)] for v in range(4)]


def curve(points, t):
    while len(points)>1:
        points = [(1-t)*p+t*q for p,q in zip(points,points[1:])]
    return points[0]


def evaluate(p, u, v):
    return curve([curve(row, u) for row in p],v)


def jet(p, u, v, a, b):
    for _ in range(a):
        p = [[(len(row)-1)*(q-r) for r,q in zip(row,row[1:])] for row in p]
    for _ in range(b):
        p = [[(len(p)-1)*(q-r) for r,q in zip(row,next_row)] for row,next_row in zip(p,p[1:])]
    return evaluate(p,u,v)
