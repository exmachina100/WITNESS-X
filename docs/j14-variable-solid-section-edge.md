# J14 / AT03: exact variable circular section on a native solid edge

The native rolling sheet operators support variable-radius open
surfaces; the existing closed box fillet operations use constant
radius per edge. This additive closed-solid operation admits one
actual selected south/top edge of a native orthogonal box. It uses
physical section radii at normalized axial stations 0, 1/2, 1,
and interpolates an exact quadratic Bernstein law with controls
(r0, 2*rmid−(r0+r1)/2, r1). The entire positive radius control hull
must stay strictly below both adjacent face widths. This admission
is conservative and explicitly rejects unknown edge IDs and invalid,
collapsed or interfering laws.

For physical dimensions L by W by H, and local axial t, circular
section angle θ in [0,π/2], construct:

S(t,θ) = (X0+L*t, Y0+r(t)*(1−cos θ),
          Z1−r(t)+r(t)*sin θ).

The surface is exactly a biquadratic rational tensor with constant
weights in the axial direction and quarter-circle angular weights
(1,sqrt(1/2),1). The original two incident affine supports have
their precise variable quadratic contact pcurves. Original end
supports retain exact rational quarter-circle trims at r0 and r1.
Opposite wall and bottom are unchanged. All original six support
surfaces and original face IDs remain; unchanged edge identities
are retained. Only selected/shortened edges receive new identities.

The axial coordinate is strictly monotone, independent of θ; each
section is an embedded positive-radius quarter circle. Adjacent
clearance and the exact original end planes ensure the bounded
construction cannot intersect an opposite wall or floor. At θ=0,
S_t and S_θ span the original south support tangent plane; at θ=π/2
they span the original top support tangent plane. This gives full
G1 contact for every axial t, not just at test stations. The complete
closed manifold is sewn at the existing 1e-7 mm solid-fillet seam
threshold. No change to the generic enclosure_verified contract.

**Important distinction:** r(t) is the exact *perpendicular circular
section* radius. For nonconstant r, this is not automatically the
moving-sphere envelope. Actual centres at each station have radius-r
contact to the original two planes, but an arbitrary point of the
section does not satisfy the sphere envelope axial tangency
condition (p−c)·c′+r*r′=0 when r′≠0. The API is explicitly named
variable south top edge and documents this limitation; no generic
rolling-ball, branching edge law, chamfer, Boolean-result or
interacting-variable-junction capability is claimed.

## Independent physical reference

Native actual 40×30×20 box, selected south/top longitudinal edge,
radius stations x=0,20,40 mm: 1,4,2 mm. Thus
r(t)=1+11t−10t², exact positive Bernstein controls (1,6.5,2),
maximum actual radius 4.025 mm and hull bounded below both 20
and 30 mm extents.

Native volume is checked against
L*W*H − (1−π/4)*L*∫₀¹ r(t)² dt, integral 32/3.
Independent band area uses physical angular integration:
L*∫₀¹∫₀^(π/2) r(t) sqrt(1+(r′(t)/L)²
*(sin θ+cos θ−1)²) dθ dt.
Subtract 2*L*∫r(t)dt and (1−π/4)*(r0²+r1²) from
the box boundary area, then add the band area.

Pinned Rust1.101:
`cargo test --release --test native_variable_solid_edge -- --nocapture`.
The test independently checks every source face support, protected
edge IDs, source immutability, positive sewn topology, station law,
actual dense radius/contact/G1 stations, and independent high-order
physical-area quadrature.

`python tools/variable_section_solid_reference.py /path/to/log`
computes independent SciPy adaptive physical integrals and validates
the measured native volume/area. It also executes the genuine
OCCT variable rolling fillet using the same three station values.
This is a diagnostic of a distinct construction, not an assertion
that the interpolation law or moving-sphere envelope equals the
native exact sectional geometry.

No previous public APIs, frozen tolerances, score criteria,
Boolean transactions, app pins or production artifacts changed.

Final verified pinned native release: **16/16** across nine target
suites, all-target strict Clippy and rustfmt exit zero. Actual closed
variable section solid 7F/15E/10V, genus zero, seven untouched original
edge IDs retained. Native volume 23908.436549716280 mm³,
area 5144.708227150138 mm². Independent SciPy adaptive integral
volume23908.436549716243 mm³ and area5144.708227150132 mm²,
absolute residuals 3.638e-11 mm³ and about 5.5e-12 mm².
Actual sampled radius residual 7.105e-15 mm, paired original
contact residual7.994e-15 mm, G1 direction residual2.557e-15,
maximum whole-interval seam lift5.077e-9 mm.
Genuine distinct OCCT variable rolling-law result valid at the same
three stations: volume23920.87394098484 mm³ and
area5149.167258839603 mm². These are not equivalent geometry or
a parity comparison; a general moving-sphere envelope remains open.

A later independent exact true rolling-sphere successor is available
for the bounded *linear* centre-station law, see
[j14-linear-rolling-envelope-solid.md](j14-linear-rolling-envelope-solid.md).
The original nonlinear perpendicular-section API remains unchanged.
