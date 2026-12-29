# Constraint-aware native quad-layout alternatives

`boundary::rank_quad_layouts` is an opt-in, native Rust operation, separate
from `close_boundary_loop` and existing adapter `quad_sided`. It enumerates
multiple actually constructed quad patch decompositions of an admitted
3–16 sided simple projected polygon (at most 256 source control poles in total, degree at most six). Each source edge may be rational and
nonplanar, provided its projected control net is monotonically ordered on
the original straight chord. General projected-curved and closed-curve
outlines are outside this profile.

The operation retains the verified base fan/ear closure when it meets the
options and explores up to eight cyclic ear orders with two merge
preferences. Adjacent ears can merge only when their union is a convex
four-sided region and a real native Coons patch passes its existing
regularity guard. Unpaired triangles are constructed as three genuine
native quad patches. All reported patch counts are actual support
surfaces, not triangulation cells or estimated polygon counts.

Before any candidate is admitted, every original source curve receives
ordered native interval-to-output-patch-side mappings; every shared
diagonal receives both sides, and every internal corner fan spoke is
checked. Original edge and diagonal checks include source/output knots
and both endpoints, plus uniform stations. Source curve geometry is
unchanged. The original hard G0 gap is at most 1e-8 mm (or the caller's
tighter distance target). Each patch retains its native projected-normal
regularity certificate. A separate sampled normalized projected Jacobian
is the derivative cross product projected on the supplied normal, after
normalizing each native domain and dividing by maximum patch corner
chord squared; 9x9 stations per patch. It is a sampled quality indicator,
not a global distortion/continuity certificate.

Hard options include patch-count budget, distance target, and minimum
sampled normalized Jacobian. Only G0 continuity is admitted; requested
G1/G2 returns a typed refusal rather than silently lowering constraints.
Feasible candidates rank first by actual patch count, then descending
worst sampled normalized Jacobian, then sampled gap. This bounded search
is not a globally optimal quad decomposition. No production app behavior
or compilation pin is modified.

Run `cargo test --test quad_alternatives` for the independent rational
nonplanar concave U fixture and hard-option refusal tests.
