# Proof-only refinement of paired lift certificates
This is a bounded, explicitly retried successor to the original outward-rounded single-cell
Bezier lift certificate, not a change to the physical tolerance,
native trim capacity, source surfaces, or score criteria.

## Observed synthetic failure
Four standalone synthetic oblique cylinder/frustum-box fixtures produced
invalid-face arrangements with outer rings 340, 257–271, 432 and 342
arcs versus the existing limit of 256. These are valid analytic
geometries tested at physical millimetres, and their independent
OCCT reference representations are retained. The objective is to
tighten the existing entire-curve proof without changing a source
surface, physical tolerance or arrangement capacity.

## Mathematical change
For a positive rational Bernstein difference representation with interval
enclosures of numerator coefficients N_i and denominator W_i, the norm of
the rational curve is bounded by the largest coefficient-ratio norm
because normalized positive Bernstein weights form a convex combination.
The previous outward L1 hull bound is preserved exactly whenever it
suffices. Only its refusal in the scoped refined retry triggers the stronger proof.
The public default validator and all original trace/clip/compound paths
retain the legacy certificate.

The outer native flush operator first executes the original strict
transverse/contact operation and its original analytic fallback, returning
any successful original result verbatim. Only after that complete
original call returns the typed Arrangement InvalidFace / InvalidInput
does it run a single alternative attempt with the explicit crate-private
`LiftProof::Refined` mode. The mode is a request-local Copy value carried
through the existing continuation, multicell, trim clipping and contact
call graph. No thread-local/global configuration, public option change,
or relaxed physical budget is introduced. If the retry fails, return the
original typed error. All existing arrangement/classification/sewing
and volume checks remain active. General public Boolean and compound
classification continue using the original proof mode.

The retry-mode segregation is intentional: a stronger proof must never
replace a successful original operation. The original 21 selected
native result records are reproduced exactly; the independent OCCT
comparison below checks newly admitted synthetic operations.

For each coordinate interval, compute an outward upper absolute value.
Square and sum with directed outward binary64 rounding; the square-root
estimate itself is accepted only when its downward-rounded square covers
the rounded-up sum. If the square calculation cannot establish the bound,
fall back to an outward L1 bound. Exact zero coordinates require no
rounding inflation. No unsupported sqrt assumption can change acceptance.

If the upper hull still exceeds the requested target, apply outward
interval de Casteljau at t=1/2 to numerator and denominator coefficients.
For at most 32 proof-only subintervals, take the maximum certified norm,
minimum positive denominator and maximum enclosure width. No output curve
split, refit, modification, tolerance relaxation, region arc-cap increase
or sampled-only acceptance takes place. If any proof subinterval fails,
refuse. The existing independent original-surface station guard remains.
The original geometric domains are unchanged (single original clamped
Bezier support degree <=3, rational path <=3, positive weights).

## Validation and limits
Nine newly admitted native U/D/I operations on three standalone
synthetic oblique fixtures independently match actual OCCT 7.8.1.1
volume, area, centroid and shell/Euler/genus with unchanged physical
1e-6 mm seam target, retained original supports and volume identities.
The fourth fixture remains a typed Arrangement refusal for all three
operations. Original 21 true-scale cases and negative physical gap
test remain green, with identical selected native records.

An exact quadratic Bernstein error example with coefficient hull 2
and actual maximum 1 proves the subdivision is useful; a target below
1 refuses. Independent 3-4-5 norm and nonpositive denominator controls
exercise the bounded proof and failure path. Pinned Rust1.101 retained
release tests 339/339 across39 targets, proof unit1/1, targeted4/4, root
and locked adapter strict all-target Clippy, and both fmt checks passed.

Independent targeted reference:
[evidence](evidence/c43-raw-scale-refined-occt-v1.json),
[verified comparison](evidence/c43-raw-scale-refined-verified-v1.json)
and [native records](evidence/c43-raw-scale-refined-native-v1.txt).
The original 21-row OCCT reference check is retained, adding a separate
nine-row OCCT check. No broader parity or project score claim.
