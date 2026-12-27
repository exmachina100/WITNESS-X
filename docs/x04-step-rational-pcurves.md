# X0.4lg–mt — forty rational STEP pcurve and trimmed NURBS face slices
1 2D polynomial spline parsing; 2 rational UV weights; 3 unequal native domain;
4 UV not scaled as physical length; 5 malformed point dimension; 6 malformed weights;
7 bounded degree; 8 reject unsupported closure; 9 native UV derivatives; 10 reject invalid parameters.
11 explicit PCURVE/definitional context; 12 support identity; 13 original edge identity;
14 reject wrong context; 15 reject UV outside support; 16 homogeneous Bernstein composition;
17 polynomial curved world edge; 18 rational curved world edge; 19 differing edge degree;
20 bounded whole-curve positional residual; 21 reject interior mismatch despite endpoints;
22 reverse pcurve map; 23 reversed edge sense; 24 third-order independently lifted jets;
25 reject unsupported multispan; 26 SURFACE_CURVE spline association; 27 reject invalid wrapper;
28 duplicate surface association; 29 preserve original NURBS support;
30 exact oriented trim loop; 31 curved UV boundary classification; 32 restricted native derivatives;
33 holes; 34 wrong winding; 35 disconnected topology; 36 missing pcurve;
37 reject outside/touching holes; 38 support regularity/injectivity admission;
39 boundary identity and oriented normal; 40 deterministic analytic benchmark.
Scope: exact nonperiodic single-span rational pcurves degree <=3, single-span rational
support degrees <=3, composition degree <=18, independent 3D Bezier degree <=12 or line.
Native UV is dimensionless/unchanged (not rescaled by file length); explicit 2D context
without unit overrides. Surface admitted by ProjectedGraph rectangular XY sufficient
regularity and injectivity check. Whole-curve rational positional bound from positive
Bernstein denominators and cross-multiplied numerator hull, floating-point not formal
interval certification. Evaluate actual native lift and compare derivatives through
requested order with fixed 1e-8; no fitting, no healing. MonotoneTrimRegion for loop
simplicity and holes; winding determined via separated leftmost horizontal ray crossing.
Separate nurbs_face API; no curved shell or solid claim. Existing planar paths retained.
No external CAD or competitor score. Public STEP schema references:
https://www.steptools.com/stds/stp_aim/html/t_pcurve.html
https://www.steptools.com/stds/stp_aim/html/t_surface_curve.html
