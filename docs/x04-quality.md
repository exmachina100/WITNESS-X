# X0.4d — constrained quadratic quality

With P0 as the current control net and P as the proposed net, solve the convex quadratic problem

    minimize Σ_i k_i ||P_i-P0_i||² + Σ_j λ_j ||B_j P - b_j||²
    subject to A P = a.

Every soft row B_j and its target are normalized by the row Euclidean norm. Stiffness k_i and soft weight λ_j are finite in [1e-6,1e6]. A hard equality remains a hard equality; a larger fairness weight must never relax a lock or a design handle.

Let z_i=sqrt(k_i)(P_i-P0_i) and y_j=sqrt(λ_j)(B_j P-b_j). Add the linear equality B_j diag(1/sqrt(k)) z - y_j/sqrt(λ_j)=b_j-B_j P0. Solve the augmented minimum Euclidean norm problem for z and y using the existing equality solver. Recover P; independently recheck original hard residuals and evaluated geometry. Hard-rank reporting subtracts the count of independent auxiliary slack rows. No mutation of the original graph.

Network::propose_with_quality takes one stiffness per pole in row-major patch order, and a fairness weight (zero disables fairness). The network constructs 16 control-net second-difference soft rows per bicubic patch (eight per direction). Their squared norm is a useful parameter-dependent bending proxy, **not geometric curvature or Class-A certification**. Nonuniform parameterizations and rational weights can change its physical interpretation. No change to default Network::propose or existing transaction contract. The 256-variable limit includes auxiliary points, so positive fairness is currently restricted to at most eight bicubic patches. Hard residuals, seam and edit validation, and regularity sampling are unchanged.

Acceptance tests: analytic inverse-stiffness displacement, analytic quadratic minimizer with fixed endpoints, typed invalid/contradictory requests, and reduced control-net bending energy at an unchanged surface handle. Further work: integrate quality into revision-safe transactions, curvature/normal differential metrics, characteristic-line protection, rotated/cyclic fixtures, arbitrary rational seam parameterization, sparse and nonlinear optimization.
