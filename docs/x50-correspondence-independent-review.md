# Independent X50 correspondence review (source-only; integration HOLD)

Reviewed candidate `claude/x50-curved-trim-g1-transition` at
`1702646a3e9c7883e98314f1e8e9f68c313a0215`, direct child (+1/-0) of
`ff0d494dbe8807750a2d7b5638f5ec73d0a592c8`. Comparison against integration
`51636f5b098104b521420ffc6b49c9048553fde9`: +7/-32, 23 files; this is not
a fast-forward. At the inspection snapshot Frozen Panel Stability was green
and Geometry workflow 53008917192 was still in progress (1/2).
No independent build or binary replay was performed. HOLD is a verification
and composition gate, **not a reproduced geometry failure**. No score change.

## What is actually implemented

* `src/boundary/corresponded_trim.rs` introduces explicit caller-supplied
  strictly increasing rational Bernstein maps f -> phi(f), degree 1..6,
  positive weights [0.001,1000], endpoint ordinates 0/1, minimum ordinate
  difference 1e-6. These are not automatically inferred correspondences.
* Restrict original arc to selected native span, reverse if requested, and
  compose into a solver pcurve. Solver coefficient rounding is not authority.
  `certify_corresponded_continuity` and
  `match_certified_corresponded_trims` use the original arc and support.
* `src/boundary/segmented_proof.rs` composes original homogeneous arc terms
  with positive rational map in outward interval arithmetic, preserves
  previous exact native-knot fraction coverage/retained-side admissibility,
  and tests denominator and derivative/normal regularity. Monotone map onto
  [0,1] covers the same selected geometric image, including endpoints.
  No concrete new accepted false proof found on source inspection.
* `tests/boundary_curved_cylinder_transition.rs` constructs closed-form
  radius-50/radius-60 coaxial cylinder transition; lower compatible G2,
  upper compatible G1, upper incompatible G2 refusal. Side planes are G0,
  not a false common tangent at corners. Mixed order and reversed arcs
  are covered, along with unequal neighbor knots.
* Existing independent reference JSON records 8 edges x101 stations:
  position certificate <=8.21e-12 mm, normal <=5.61e-5 degrees,
  G2 shape gap <=1.90e-10/mm; incompatible upper G2 residual >0.01/mm.
  G1 curvature mismatch up to 19.6/mm is explicitly not G2. Those are
  candidate evidence, not independent rerun or whole-market parity.

## Required adversarial additions (test plan, not implemented)

1. **Weighted nonlinear map**. Use exact rational Bernstein degree 2
   ordinates [0, 3/8, 1], weights [1,2,1], so
   N(f)=3/2 f(1-f)+f², D(f)=(1-f)²+4f(1-f)+f².
   The derivative numerator is strictly positive throughout. On an affine
   planar support S(u,v)=(100u,100v,0), original trim u=t, v=1/4,
   construct a rational candidate edge (100N/D,25,0) directly from
   homogeneous control points, extrude into the plane with a positive
   transverse derivative; G1 and G2 independent residual zero. First use
   standalone proof and then matching against a perturbed interior seed
   with edges locked. Also test the original constructor-only [0,.3,1],
   [1,2,1] map using exact binary-rational values, not rounded 3/10.
   Deliberately substitute identity or wrong middle weight; must type-refuse
   position gap, not accept a solver-produced approximation. Extend closed
   form cylinder fixture (existing Map.pull) to degree-2 rational N,D and
   independent analytic jets: current along() rational detection checks only
   d[1], but degree should be actual polynomial degree, not this shortcut.
2. **Partial native arc and reversal**. Rebuild original linear pcurve with
   native domain [4,12], restrict [6,10] (dyadic fractions 1/4..3/4).
   Target normalized u=1/4+phi/2 for forward or u=3/4-phi/2 for reverse.
   On the same planar fixture, compare physical positions and derivatives
   against exact fractions at endpoints and all stations. Repeat on curved
   cylinder with restricted quadratic derived by exact de Casteljau, then
   compare source original at t=6+4phi or 10-4phi, not a recomposed copy.
   Offset candidate native along-edge domain [16,24]. Preserve original
   source geometry and four locked edges bit-for-bit where representable.
3. **Knot-touch and coverage**. Insert source U knot 1/2 at corresponding
   interior physical transition, V knot at retained trim level 1/4; run
   both directions with inward offset into retained side. In the weighted
   planar map above phi(1/2)=5/12, so use source U knot 5/12 (exact
   stored binary rational) and separately degree-2 symmetric map
   ordinates [0,1/2,1], weights [1,2,1], whose phi(1/2)=1/2 exactly.
   Insert candidate native knot 20 on [16,24]. Include just-below/at/above
   representable neighboring values, source knot multiplicity 1 versus
   full relevant continuity order, retained side and both endpoints.
   A corresponding source plane with knot refinement must prove; a source
   with narrow interior displacement or tangent discontinuity at the knot
   must either prove actual gates or refuse, not omit the sliver. Use a
   constructive exact fraction witness of mismatch > gate for negative
   fixture. Include noncollapsed native offset [1e16,1e16+8] and native
   breaks +2,+4,+6 from existing ff0d coverage regression. Ensure refusal
   if mapped partition cannot be proven exactly. Do not change thresholds.
4. **Map degree extremes and denominator conditioning**. Exercise degrees
   3..6 with monotone dyadic ordinates and all positive admissible weights;
   test endpoint concentrated [1e-3,...,1e3] and inverse, minimum gap,
   reversal and repeated subdivisions. Accepted results must enclose
   exact rational witnesses; budget/degree/denominator refusals are valid.
   Negative constructors: repeated/decreasing ordinates, NaN/infinity,
   zero/negative weights, degree 7, nonendpoint maps. No false success.
5. **Degree guard before allocation/composition**. The existing solver
   caps d_arc*d_phi <=12; direct proof does not preflight before
   corresponded(arc_net(...),phi) in piece and cell cover. Let a=d_arc,
   r=d_phi (1 for identity), p,q source cell degrees, m candidate edge
   coefficient degree. Homogeneous composition yields degree at most ar
   by induction on de Casteljau: each of a steps multiplies degree-r terms.
   Surface homogeneous tensor composition multiplies p+q factors, hence
   degree n=ar(p+q). Existing piece rejects m+n>52 *after* composition.
   Compute checked_mul/checked_add for ar, p+q, n, m+n and refuse the same
   unsupported/unproved typed result before creating arc coefficients in
   both cell coverage and piece paths. No loosening of approved limit.
   Audit every subsequent Bernstein product/derivative degree separately;
   a base-degree cap does not prove all later product degrees fit 52.
   Build binomial coefficients as checked exact integer (e.g. u128 when
   bounded), then outward interval-convert integer into f64; for larger
   terms typed refusal or certified interval recurrence. Even integer
   coefficients that fit 53 bits do not imply floating multiply/divide
   recurrence intermediate exactness. Verify at boundary degree 51/52/53,
   worst permitted arc/map, and overflow before allocations.
6. **Independent angle correction**. The Python report currently records
   sin(theta)*180/pi as actual_angle_deg. This is strictly smaller than
   theta for 0<theta<=pi/2; it is not an angle upper bound. For exact
   rational normal vectors a,b, take C=(a cross b)·(a cross b) and
   D=a·b (exact Fractions). For same oriented normal require D>0, else
   handle orthogonal/opposed explicitly or refuse. For orientation-free
   tangent plane use |D|, disclose that choice. Then theta=atan(sqrt(C)/D)
   <=sqrt(C)/D radians (strict for positive theta); upper degrees =
   180 sqrt(C)/(D*pi_lower). Use exact rational comparison to avoid
   rounded underestimation, or directed upward Decimal sqrt, division,
   multiply (sqrt can be nearest: use exact rational integer-square-root
   upper enclosure or next_plus verified against exact squared C). Take
   pi_lower=3.14159265358979323846264338327950288. Validate upper^2 >= C
   exactly; D exact positive, convert intervals with outward denominator
   ends. At zero dot the acute unoriented angle is 90°; for negative
   oriented dot the angle >90°, never treat it as tiny. For existing tiny
   sine values this correction is numerically negligible vs gate but is
   required for a rigorous independent upper bound. Test (1,0,0) against
   (1,1,0), orthogonal, antiparallel, near parallel, and near 0.1° gate.
   The independent station audit remains sampled, not a whole-edge proof;
   corrected station upper should be <= kernel's certified bound, allowing
   documented rigorous arithmetic uncertainty, not an arbitrary epsilon.

## Release owner handoff

Keep Claude's branch unchanged. Recheck exact CI, compose on current
integration with a clean worktree, run retained ff0d adversaries and all
new targeted originals, strict formatting/lints/native Windows/Linux
tests. Compare all positive and negative independent numerical evidence.
Only promote with review of actual composition and unchanged frozen gates.
No new dependency, benchmark criteria, score, or unsupported capability
claim. This research branch contains this note only.
