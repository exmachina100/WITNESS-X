# X0.4ac — exact rational UV curves and surface lift

UvCurve uses a native clamped Axis, positive normalized weights and two-dimensional poles. Evaluate rational jets through order three by the homogeneous quotient recurrence, retaining native knot-side conventions. lifted_jet composes the UV derivatives with the original exact NURBS surface via the complete first/second/third-order chain rule. No refit or tessellation. Point evaluation rejects outside native surface domains; this does not certify an entire curve or a curved loop's topology.

Tests check an exact rational quarter circle and differentiated circle identity through third order on a nonunit domain, plus independent analytic XYZ composition of a quadratic UV curve on a bilinear graph. Next: straight-trim segment correspondence and boundary diagnostics. Curved-loop classification remains outstanding.
