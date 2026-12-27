# X0.4im–jp — 30 planar STEP face and orthogonal solid slices
Continue approved STEP slices 10–16 and 17 in a bounded profile.
1 planar UV inversion; 2 off-plane rejection; 3 native projected edge segment;
4 explicit 2D LINE pcurve; 5 definitional representation context;
6 pcurve parameter inversion; 7 original surface ID association;
8 SURFACE_CURVE wrapper with CURVE_3D master only;
9 full affine edge/pcurve correspondence; 10 reject unsupported pcurves.
11 FACE_OUTER_BOUND; 12 FACE_BOUND holes; 13 bound orientation;
14 original ADVANCED_FACE plane and same_sense; 15 normalized polygon admission;
16 reject crossing loops; 17 reject holes outside/touching;
18 bounded face classification; 19 trimmed ordered jets; 20 area and oriented normal.
21 OPEN_SHELL identity; 22 CLOSED_SHELL exact paired edge incidence;
23 opposite shared edge directions; 24 connected faces; 25 unique face IDs;
26 reject pinched vertex fans; 27 box manifold admission (six rectangular
faces, eight exact corner IDs, twelve edges, all outward);
28 native OrthogonalSolid reconstruction with independent area/volume;
29 reject non-box solids, inward orientation or missing coverage;
30 deterministic native box STEP export/import.
No curved faces, partial splines, arbitrary manifold embedding, proximity sewing,
silent healing or external CAD conformance. Closed shell check is combinatorial;
only validated axis-aligned rectangular boxes are admitted as solids.
Plane UV in mm, normalized 2D line representation positions in file length units.
2D context must be explicitly dimension 2 without separate unit override.
Endpoint/world residual fixed 1e-8 mm. Original topology IDs preserved on import;
export deterministic new IDs, not persistent identity across exchange.
Public schema references: https://www.steptools.com/stds/stp_aim/html/t_pcurve.html
https://www.steptools.com/docs/stp_aim/html/t_surface_curve.html
https://www.steptools.com/docs/stp_aim/html/t_advanced_face.html
https://www.steptools.com/docs/stp_aim/html/t_manifold_solid_brep.html
