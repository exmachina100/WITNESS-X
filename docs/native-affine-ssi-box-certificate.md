# Bounded affine SSI existence certificate

This additive source is based directly on C41, not the held Carbon curved
SSI candidate. It changes no existing intersection operator, threshold or
benchmark.

`intersection::affine_certificate::certify_affine_ssi_box` admits original
degree-(1,1), one-span open clamped native charts with exactly four poles,
all equal positive weights, verified exact affine parallelogram identity,
and interval-proven rank-two derivative. Exact pole sum identity is
checked by IEEE nearest error-free TwoSum components; nonaffine profiles
and arithmetic overflow fail closed. No sampled plane fitting, no
normalization of original native coordinates.

The caller gives a closed 4D native parameter box (AU,AV,BU,BV) with
positive-width ranges and one independent gauge axis. Coordinate interval
separation of the original affine difference F proves a positive lower
bound on Euclidean world gap. Otherwise the 3x3 free-coordinate Jacobian
is preconditioned by a floating matrix A; numerical inversion itself does
not establish anything. Outward interval evaluation of
R=I−A·J gives an upper infinity norm rho. For every gauge value t in the
closed interval, calculate the parameter-wise Krawczyk enclosure

    K(t,Y) = y0 − A F(t,y0) + R (Y−y0).

Only if rho<1 and the enclosure for the *entire gauge interval* lies
strictly inside Y is a unique exact root certified for every t
(Banach contraction with real affine map). Since F is affine, the exact
root set in this requested box is one affine segment; outward endpoint
parameter enclosures are computed again with the two singleton gauge
endpoints. This certifies actual root existence as well as uniqueness,
with no reliance on approximate pcurve residuals. Wrong gauge, boundary-
only root, coincidence and unresolved conditioning return Unresolved.

This is a **local affine box** proof. It does not claim arbitrary curved
NURBS SSI, global discovery, curved trim intersection, generic singularity
classification, or proof outside the caller's requested box.

Independent OCCT 7.8.1.1 sections of the same analytic rectangle box
inputs matched orthogonal, swapped and skew lines with exact expected
world endpoint gaps at most 2.7755575615628914e−17 mm. At positive
parallel-plane gap 2^-40 mm, OCCT reports four coincident-style edges,
while analytic truth is strict separation. This comparison is reported
honestly, not scored. See [actual OCCT report](evidence/native-affine-ssi-certificate-occt.json).

Pinned Rust1.101.0 test-first baseline red (API absent). Initial valid
orthogonal result and reversed parameter/equal weight fixtures passed;
skew remained honestly unresolved because evaluating A·F after separately
boxing world components lost gauge-coordinate correlation. Applying A to
constant and derivative coefficients *before* varying the gauge closes this
without loosening any bound. Actual final four focused debug tests and
17 retained native trace/seed/knot-cell tests passed (21/21). Orthogonal
gauge contraction upper 8.88178419700126e-16; all exact analytic endpoint
native values enclosed with maximum interval width below 1.5e-14;
101 independent actual original support evaluations give max paired lift
4.440892098500626e-16 mm. The independent workflow is defined but not run
remotely. No benchmark denominator or criteria changed.
