# J14 / AT03: exact nonlinear rational rolling envelope candidate

This is a deliberately narrow analytic family, not the earlier
perpendicular circular-section law and not the exact linear true
rolling envelope. No sewn solid is admitted by the current native
paired-seam degree profile.

For normalized station t∈[0,1], choose 0<λ≤1/4,
q(t)=λ t(1−t), k=L/(1−λ²/30), x′=k(1−q²), r′=2kq.
The centre-station radius slope relative to physical centre x is
a=2q/(1−q²) and sqrt(1+a²)=(1+q²)/(1−q²).
The circle on the unit sphere n·(1,a,−a)=−a has endpoints
(0,−1,0), (0,0,1), tangent intersection (a,−1,1) and
middle weight w=(1−q²)/(sqrt(2)*(1+q²)).
Its homogeneous middle x coordinate w*a=√2*q/(1+q²).
Multiplication by (1+q²) clears every station denominator exactly
in real arithmetic. The native tensor is degree9 axial × degree2
angular, constructed from polynomial homogeneous coefficients
converted to Bernstein controls; all stored weights positive.
Original source contact pcurves are degree5 with unit weights.
The original end planes have q=0 and therefore exact constant
station end coordinates and rational quarter-circle cap pcurves.
No fit, mesh or circular-section substitute is used.

## Entire-domain regularity argument

Let B=2v(1−v), A=(1−v)², C=v² and
D=(1+q²)(A+C)+(1−q²)B/√2.
Then n_x=√2 q B/D, Y/r=(1+q²)C/D,
depth/r=(1+q²)A/D. The ratio Y/depth=(v/(1−v))²
identifies the angular parameter independently of t in the
interior (the endpoints are distinguishable by the zero coordinate).
D≥1/2, q≤λ/4≤1/16 and B≤1/2. Consequently
|∂n_x/∂q|≤sqrt(2)+4sqrt(2)qmax²<1.5.
Since q≥0, n_x≥0, r′≥0, the actual envelope world-X derivative
has conservative lower bound k(1−qmax²)−1.5*r_end*λ.
The API rejects nonpositive/near-zero bound or insufficient
radius clearance, subtracting a finite arithmetic allowance.
At each fixed v, world X strictly increases from the original
first end plane to the original last end plane. Combined with
the ratio, the bounded mathematical surface is globally injective
and regular (the endpoint transverse derivatives are nonzero).
The candidate reaches both original contact planes tangentially.
This is a proof about the admitted analytic envelope, not a
generic shell enclosure certificate.

## Current native blocker and interface

The actual original 40×30×20 box, selected south/top X edge,
r0=1 mm and λ=.25, gives r_end=4.340292275574113 mm.
The candidate has seven actual native faces (not an accepted shell):
six original preserved supports with constructed exact trim
boundaries and the new rational band, and seven unchanged original
edge identities. The API
`build_nonlinear_rational_rolling_south_top_envelope` returns
inspectable immutable candidate faces, original source matching,
analytic physical integrals and positive world-X derivative bound.
`verify_sewing` calls the **existing unchanged** strict native
sewer and exposes the actual typed failure:
`Seam { edge_id: 100101, source: UnsupportedDegree }`.
The existing pullback admission permits pcurve degrees 1–3 and
support degree ≤6; this exact law needs degree5 and degree9.
The separate `fillet_nonlinear_rational_rolling_south_top_edge`
and `into_closed` methods therefore return typed Sewing instead
of a false closed body. No silent threshold or degree-gate
relaxation; no generic enclosure flag changed.

Observed initial exact pinned native build reproduced this strict
Sewing refusal; the subsequent preview refactor was verified by
a lightweight directly linked native harness (final official
in-crate pinned release/strict still pending resource availability).
Actual native candidate evaluation in that harness:
sphere radius8.438e-15 mm, envelope equation1.822e-14 mm,
surface normal direction1.236e-14, original source contact
9.589e-15 mm, original end plane1.421e-14 mm; observed minimum
world-X derivative39.184603344 mm, conservative analytic
bound38.299321503 mm. Actual native tensor-derived physical
candidate integrals V23927.342333287641 mm³ and A5150.027658720254
mm². Independent SymPy differentiated/SciPy adaptive physical
integrals V23927.34233330008/A5150.027658713595, residual
1.244e-8 mm³ and 6.659e-9 mm². These are candidate integrals,
not an accepted sewn B-rep mass. Genuine current sewing error
was separately observed directly, including original edge ID.

Reproduction (pending final official local gate):
`cargo +1.101.0 test --release --test native_nonlinear_rational_rolling -- --nocapture`.
The independent `python tools/nonlinear_rational_rolling_reference.py /path/to/log`
checks actual candidate surface integrals. No OCCT parity assertion,
as the exact nonlinear centre-station law differs from arbitrary
station-radius interpolation.

The next meaningful task is a separately justified and independently
verified high-degree paired-lift admission (or exact homogeneous
seam certificate) at the existing 1e-7 mm seam target. Until then
the bounded envelope is an actual native surface/trim preview, not
a production closed solid. General nonlinear 1→4→2 and arbitrary
interacting or corner laws remain outside this profile. Previous
linear/section APIs and all frozen criteria remain unchanged.

The subsequent source-specific whole-seam proof and reviewed private
sewing profile now admit this precise original-law family, see
[j14-nonlinear-source-specific-sewing.md](j14-nonlinear-source-specific-sewing.md).
The generic public sewing degree guard still refuses the same
preview; no arbitrary high-degree admission was added.
