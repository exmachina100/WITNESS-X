# X0.4e — intrinsic differential quality

Given a regular surface jet S(u,v) through total derivative order three, form the unit normal n=Su×Sv/||Su×Sv|| and locally orthonormal tangent frame e,f. Transform all partial derivatives by the constant linear parameter map at the evaluation point whose first derivatives are e and f. This is a pointwise change of coordinates, not a global reparameterization.

The symmetric second fundamental form h_ij=n·S_ij in this frame represents the shape operator. Its two eigenvalues are the signed principal curvatures (1/mm); half the trace is mean curvature and the determinant is Gaussian curvature (1/mm²). To measure third-order variation, compute the covariant derivative:

    C_ijk = n·S_ijk - Σ_l (Γ^l_ij h_kl + Γ^l_ik h_jl + Γ^l_jk h_il)
    Γ^l_ij = e_l·S_ij

The connection correction removes changes caused solely by the parameterization. Embed h and C in the world Cartesian frame by multiplying by the orthonormal tangent vectors. The Frobenius norm of C is the geometric curvature-variation measure (1/mm²). Explicit normal reversal flips both tensors; Gaussian curvature is invariant. Normal angle uses atan2 of cross magnitude and dot product, avoiding loss of precision near zero.

Compare corresponding surface jets with explicit Same/Opposite normal alignment. Report position gap in mm, normal angle in degrees, shape-operator tensor gap in 1/mm, and curvature-gradient tensor gap in 1/mm². Equal scalar principal curvatures alone are not sufficient when principal directions differ. The third-order measure detects differences even when positions, normals and second-order tensors coincide. These are pointwise differential diagnostics, not a certified full-edge G1/G2/G3 solver. Caller must establish parameter correspondence, regularity and correct normal orientation. A tangent-direction sine below 1e-10 or nonfinite output is rejected. The method works with any evaluated Jet, including nonuniform rational NURBS and their one-sided knot limits.

Acceptance fixtures: plane, analytic saddle, affine skewed parameterization, exact radius-50 mm rational cylinder, swapped curvature directions, third-order mismatch, flipped normal and singular input, five-patch curved panel seam. Quality preview now stores immutable stiffness and fairness settings, and commit reruns precisely the requested solver before mutation; stale and undo checks remain mandatory.

Next: rotated/cyclic graph fixtures, objective quadrature for physically measured curvature energy, feasible descent preserving the exact hard-row space, independent nonlinear optimization and general rational knot/trim compatibility. The existing quadratic pole-bending proxy remains separate. No global Class-A certification, nonlinear solver completion, production integration or live UI claim.
