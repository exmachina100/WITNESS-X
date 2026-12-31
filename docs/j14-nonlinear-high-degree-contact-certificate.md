# Source-specific high-degree rolling boundary coincidence

The exact nonlinear rational envelope preview from 241af40 has a
degree9×2 native tensor, two degree5 original plane pcurves, and
two degree2 original end-plane conics. The existing generic paired
pcurve pullback admits curve degree1–3 and surface degree≤6; actual
sewing refuses edge100101 UnsupportedDegree. This successor adds a
**source-specific mathematical boundary certificate**, not a generic
degree increase or a closed-shell claim.

## Complete-interval constructive proof

For each of the four actual full rectangular native band boundaries,
extract the actual stored tensor control row/column directly. Require
one clamped unit Bezier support degree9×2 and a complete linear native
rectangle boundary, with no sampled or partial interior edge.
The adjacent actual original support must be an exact single affine
coordinate plane (degree1×1, unit weights, each world coordinate
constant or dependent on only one native parameter). Its actual
degree5 or degree2 rational pcurve is lifted by affine homogeneous
control transformation. The original support and face/edge/vertex
ownership must match exactly. Reverse the actual curve controls only
when the original vertex identity order is reversed.

For the two resulting rational Bezier spatial curves, of degrees
(9,5) or (2,2), let homogeneous weighted positions H_A, H_B
and positive denominators W_A,W_B denote their actual stored
control rows. Their separation is the rational vector
(H_A W_B−H_B W_A)/(W_A W_B). Form every Bernstein coefficient
of both products using exact small integer binomial coefficients
and explicitly outward-rounded interval arithmetic for every
addition, subtraction, multiplication and positive division.
All input binary64 coefficients are treated as exact stored values.
No roundoff cancellation is presumed; a finite relative origin
only improves numerical conditioning. Refuse nonfinite operations
or nonpositive denominator lower limits.

For each coefficient, sum the outward upper absolute numerator
component bounds and divide by the positive outward denominator
lower bound. The maximum over coefficients bounds the physical
L1 difference over the complete normalized interval; hence also
bounds Euclidean difference, with no station sampling assumption.
This certificate deliberately uses the existing 1e-7 mm solid
seam target. A near seam within that target is not called symbolic
identity; the bound proves tolerance coincidence for actual stored
native data.

Native lightweight direct linked harness of the actual source
preview and final proof, independent from the generic sewing gate:

| actual native edge ID | whole lift upper bound mm | positive denominator lower bound |
|---|---:|---:|
|100101|7.497706159635e-14|0.9950641658440|
|101201|3.659594673155e-14|0.6633761105627|
|200201|7.216046858059e-14|0.9950641658440|
|100200|2.990156623188e-14|0.6633761105627|

The actual band boundary pole displaced by 0.001 mm refuses
edge100101 with conservative whole lift bound
0.0004198267645434353 mm. A partial tensor boundary explicitly refuses;
a perturbed nonaffine original plane explicitly refuses. Actual generic
sewing still returns UnsupportedDegree. The proof API
NonlinearRollingEnvelope::certify_high_degree_contacts returns
only these four per-edge evidence results, not a shell or a new
generic allowance. Official in-crate pinned release/strict gate
remains pending resource availability; the lightweight direct linked
harness is actual geometry evidence but not asserted as that final
gate. No score, frozen criteria, public previous API or app change.

## Separate reviewed successor plan: source-specific strict sewing

1. Keep ordinary sew_closed_native_region_shell and its original
   generic degree gate unchanged. Add a **crate-private**, narrowly
   typed source-specific path restricted to the immutable admitted
   nonlinear preview and its exact original source. Never expose a
   public arbitrary caller-provided seam override, distance value,
   or unverified certificate.
2. Revalidate the actual immutable nonlinear preview against its
   original box and exact source law (private construction or
   deterministic recomputation of the candidate support, trim and
   ownership data). This prevents an interior surface perturbation
   with unchanged boundaries from accidentally being treated as the
   analytically certified envelope. Recompute the four actual
   high-degree proofs on the same exact face snapshot and match
   face IDs, arc indexes and endpoint orientation before using them.
3. Reuse the full ordinary native sewing engine: actual face region
   checks, unique IDs, edge incidence, orientation, endpoint physical
   consistency, singular boundary, vertex links, connectedness,
   Euler/genus, and all original seam checks. Only the four exact
   proved boundary/affine pairs may use this source-specific rigorous
   whole-interval result at the identical 1e-7 mm target. Every other
   seam must use the ordinary existing generic verifier. Missing,
   duplicate, stale, unsupported or over-tolerance proofs refuse.
   If converting to the existing PcurveEvidence structure, retain
   the conservative interval bound and actual denominator evidence,
   calculate actual sampled diagnostic gap/station count separately,
   and record meaningful finite-arithmetic allowance without
   inventing or mislabeling evidence. No use of the proof simply to
   suppress an UnsupportedDegree error.
4. Confirm actual native resulting topology on the original 40×30×20
   source, all six original supports, protected original edge IDs,
   unchanged source, positive signed volume, genus zero, and full
   regularity and original support tangent contacts. Independently
   compare native measure_shell with both analytic physical
   integrals (and external symbolic/adaptive numerical reference),
   at the unchanged solid fillet thresholds. Do not mark the generic
   shell enclosure flag; any specialized result certificate must
   be limited to the proved family.
5. Test actual source plus at least one independently sized member;
   reject a perturbed boundary beyond the existing seam target,
   partial/nonaffine unsupported boundary, mismatched original
   topology, and interior perturbation inconsistent with the law.
   Also retain the generic public sewer refusal on these high-degree
   pairs, all old linear/circular fillet cases, and existing source
   tests. Only after official pinned strict+release and independent
   evidence may the source-specific closed solid be called supported.

This plan is a separate implementation/review gate, not a statement
that nonlinear closed solids already pass, nor a blanket degree
relaxation for other pcurve or support profiles.

The separate verified source-specific profile described above is now
implemented for this exact family in
[j14-nonlinear-source-specific-sewing.md](j14-nonlinear-source-specific-sewing.md).
It does not modify the generic paired-pcurve composition degree gate.
