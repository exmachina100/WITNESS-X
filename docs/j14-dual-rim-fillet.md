# J14: simultaneous two-rim solid fillet

`CylinderRimSolid::fillet_rims(bottom, top)` rounds both circular edges of
the original cylinder with independent positive radii in mm. It retains
all six original supports and trims the side to
`[bottom/H, 1-top/H]` in the original axial chart. Both cap trims shrink
to their corresponding exact circular contact radius. The eight inserted
rational torus patches are built with opposite meridian shapes and common
positive axial orientation. Original vertical seam edge IDs survive as
trimmed segments; the original sharp circular rim edges and vertices are
retired. All new seam edges and vertices are distinct and the existing
native closed shell sewing validates whole pcurve lift at 1e-7 mm.

The admission condition requires each radius below R and a strictly positive
middle band, H-bottom-top > 1e-4 mm. For the admitted circular family the
radial meridian is positive and monotone in Z and the two toroidal bands
cannot intersect. This is an actual simultaneous multi-rim solid result,
not a sequential application to a synthetic replacement cylinder. Arbitrary
edge networks, shared corner treatment, arbitrary rotated axes and
continuous variable-radius solids are still outside this admitted family.

For each end with fillet r and a=R-r, analytic volume contribution is
pi*(a²r+a*pi*r²/2+2r³/3) and end area pi*(a²+2r*(a*pi/2+r)).
Middle cylinder volume and area use height H-bottom-top.
Native measured volume AND area must agree at 1e-7 relative, positive
volume is required and invalid or interfering proposals leave the source
unchanged. This supplements, not changes, prior criteria.

## Independent matched operator

`WX_FILLET_OPERATOR=/tmp/rim.txt cargo test --test native_dual_rim_fillet -- --nocapture`
writes native mass properties and actual fillet surface landmarks, in mm.
`python tools/occt_rim_fillet_operator.py /tmp/rim.txt` independently creates
the same original cylinders in OCCT 7.8.1.1, selecting circular edges by
geometry rather than numbering, then actually runs its fillet operator.
It validates one solid and compares independent analytic volume and area
to each result and native landmarks against the OCCT boundary shell.
The separate edited-solid STEP readback workflow is unchanged. Neither
different UV charts nor different topological face subdivisions are
considered discrepancies for this comparison. No score change or
unrestricted commercial parity claim.

## Verified local evidence (Rust 1.101.0; OCCT 7.8.1.1)

Red-first regression failed (E0599) without the dual-rim API; after
implementation all three new and all three retained top-rim tests passed.
The dual-rim fixture R=3, H=2.6, bottom=.21, top=.35 has 14 faces,
28 paired edges, 16 vertices, genus 0, Euler 2. Native volume
72.85504882744335 mm³, area 100.95283783738665 mm² and whole paired
edge lift 7.235017750604363e-10 mm. Original faces, supports and
source snapshot preserved; overlapping, zero, nonfinite and negative
requests refused. Native test checked all 400 actual rational landmarks,
and three independent OCCT fillet operations succeeded as valid single
solids, with maximum native-to-OCCT shell landmark distance
2.0350724194510405e-15 mm. Native/OCCT volume differences were at most
2.0e-11 mm³ and area differences at most 2.1e-11 mm². This is independent
operation evidence for these three analytic fixtures, not a general
kernel ranking.
