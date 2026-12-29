# G43 native interval mass properties

New pure-Rust native entry points `mass_properties::graph_slab_mass_properties`
and `orthogonal_mass_properties` return interval-enclosed volume, total surface
area, world centroid and full central inertia tensor for **unit density**
(mm³, mm², mm, mm⁵). They do not use a triangulated display mesh or fit
representative boxes to curved sources.

The admitted polynomial graph slab has strictly monotone separable projected
coordinates and strictly positive original upper-lower height coefficients.
Original Bernstein products integrate height, first moments and second moments:
for a vertical column between l and u, integrate 1, z and z² using
u-l, (u-l)(u+l)/2, and (u-l)(u²+ul+l²)/3. Multiplication by the exact
projected derivative Jacobian and the original projected coordinate
polynomials supplies all cross moments. Bernstein products and coefficient
means integrate exactly in real arithmetic. Every binary64 coefficient
operation is outward interval arithmetic and the independent native
positive-volume enclosure must overlap the result.

For surface area the original six polynomial supports provide derivative
cross-product Bernstein nets. Jensen gives a lower bound from the norm of
the mean vector; convex-combination and coefficient norm means give an upper
bound. Exact dyadic subdivision of those original nets tightens the area
interval with outward arithmetic. Requested allowable interval width and
subdivision cap are explicit; unmet tolerance refuses, not an estimate
presented as a bound. Arbitrary rational trimmed area is not implied.

Orthogonal solids integrate actual oriented original rectangular boundaries
as signed origin-centered tetrahedral moments, including inward cavity
shells and disconnected material bodies. Existing independent grid volume
and area must lie within the resulting intervals. Nonfinite/empty/invalid
numeric range and nonpositive inertia refuse. Both methods use a local
origin to reduce cancellation and return centered world-axis inertia via the
parallel-axis theorem. These are bounded native mass-property profiles, not
arbitrary commercial solid bodies, material-density tables, or a revised
benchmark criterion.

```sh
cargo +1.101.0 test --test native_mass_properties -- --nocapture
```

The tests compare actual curved native graph slabs (normal and shifted,
axis-swapped and reversed native chart) with analytic parabolic-prism
volume, centroid and full inertia and analytic square-root surface area.
A centered orthogonal cavity and two separated regular material bodies
exercise independent analytic volume, area, centroid and inertia.
