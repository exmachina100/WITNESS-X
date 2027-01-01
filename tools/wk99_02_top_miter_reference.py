#!/usr/bin/env python3
"""Independent physical slice integral, not a provider or kernel benchmark."""
import mpmath as m

m.mp.dps = 65
A, B, H = map(m.mpf, (40, 30, 20))


def reference(s, e):
    s, e = m.mpf(s), m.mpf(e)

    def d(r, z):
        if z <= H - r:
            return m.mpf(0)
        t = z - H + r
        return t*t / (r + m.sqrt(max(m.mpf(0), r*r-t*t)))

    def integral(f, a, b, cuts):
        return m.quad(f, sorted(set([a, b] + [v for v in cuts if a < v < b])))

    cuts = [H-s, H-e]
    volume = integral(lambda z: (A-d(e,z))*(B-d(s,z)), 0, H, cuts)
    area = A*B + (A-e)*(B-s)
    # Four retained planar side faces: selected south/east plus west/north.
    area += integral(lambda z: A-d(e,z), 0, H-s, cuts)
    area += integral(lambda z: B-d(s,z), 0, H-e, cuts)
    area += integral(lambda z: A-d(e,z), 0, H, cuts)
    area += integral(lambda z: B-d(s,z), 0, H, cuts)
    # Original circular support area, dA=r*dtheta*remaining axial length.
    for r, other, length in [(s,e,A),(e,s,B)]:
        cuts_angle = [m.asin((r-other)/r)] if r > other else []
        area += r * integral(
            lambda t: length-d(other,H-r+r*m.sin(t)), 0, m.pi/2, cuts_angle
        )
    return volume, area


if __name__ == "__main__":
    for s, e in [(2,3),(3,2),(2,2)]:
        volume, area = reference(s,e)
        print(s,e,m.nstr(volume,45),m.nstr(area,45))
