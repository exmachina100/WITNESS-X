# Native AP242 independent mapped curved products

The previous B34 legacy importer admitted only a direct AP203/AP214
product-linked orthogonal solid. This **separate** AP242 profile
writes and reads two to eight distinct independently native curved graph
slab products, each with its own explicit original product identity,
formation/revision, product definition, product-definition shape,
shape-definition representation link, unit context, actual B-rep shell,
mapping source/origin and rigid target operator. No names are used to infer
geometry.

Each product's original local ADVANCED_BREP_SHAPE_REPRESENTATION
contains the original native solid and an explicit identity
AXIS2_PLACEMENT_3D mapping origin. The product's linked advanced shape
representation contains an actual MAPPED_ITEM referencing that
REPRESENTATION_MAP and an explicit eight-field
CARTESIAN_TRANSFORMATION_OPERATOR_3D. The mapping is one level deep,
right-handed quarter turns around +Z and exact mm translation, scale 1.
The emitted definition uses the explicit AP242 first-edition protocol
and application context. This standard representation pattern follows
the STEP EXPRESS entity definitions:
[ADVANCED_BREP_SHAPE_REPRESENTATION](https://www.steptools.com/docs/stp_aim/html/t_advanced_brep_shape_representation.html),
[REPRESENTATION_MAP](https://www.steptools.com/docs/stp_aim/html/t_representation_map.html),
[CARTESIAN_TRANSFORMATION_OPERATOR_3D](https://www.steptools.com/docs/stp_aim/html/t_cartesian_transformation_operator_3d.html).
This is a specific exchange profile, not a certification of the complete
AP242 schema.

The local source is the existing independently validated actual STEP
native six-face slab export, with every source geometry dependency copied
without modifying numeric coefficients. Parsed references are explicitly
remapped into unique product scopes; metadata strings are escaped, not
textually renumbered. The mapped origin is a real item in its source
representation. Each product explicitly declares its own 3D global unit
and uncertainty context, identical for mapped and local representation.
The admitted scope is millimetres, declared uncertainty 1e-8 mm. Unit
context identity, original solid/source face/edge/vertex/pcurve maps,
and all original product and mapping identities are preserved.

The importer verifies the actual direct shape/product links and their
original application protocol, validates original source shell
geometry/incidence, and uses the existing exact full-rectangle source
matcher. It reconstructs the actual positive placed native solid by
transforming each original support's poles via exact signed coordinate
permutation plus error-free binary64 addition. Inexact translated poles
refuse rather than rounding. The independent native slab constructor
rebuilds the enclosure, and every transformed original face, parametric
trim, orientation, edge/vertex identity and positive volume enclosure
is compared against the placed native output. The local and placed
native volume intervals must overlap, as the rigid map preserves volume.

Products are independent; there is no assembly relationship inference,
group Boolean, automatic collision check, combined volume, arbitrary
placement or scale claim. Distinct unique link/product/representation/
mapping/origin/context/geometry dependency scopes are required.
Unsupported additional/unlinked records, shared or crossed product
contexts, ambiguous identifiers or transforms, non-mm/mixed units,
nonidentity mapping origin, reflections/nonorthogonal rotations,
nonunit scaling and inexact coordinate addition are refused. The
legacy AP203/AP214 direct import remains unchanged.

## Native measured verification

Two actual independently native six-face curved graph products were
round-tripped as a single AP242 exchange with distinct product/shape
identities and names, revisions, independent length-unit contexts,
original solid IDs and explicit mapped-item operators. The first uses
identity rotation plus translation [10,-4,2] mm; the second a +90°
Z rotation plus translation [-8,7,-1] mm. Their separately reconstructed
actual placed shells each preserve 6 faces, 12 edges, 8 vertices and
24 original pcurve uses. Independent analytic volumes 8.5 and 12.5 mm³
are enclosed by both local and placed native volume intervals. An
independent 108 off-grid original source/world-placement comparison
measured maximum 3.6687789788066426e-15 mm. Original local geometry
round-trips exactly, and every actual transformed face preserves native
UVs, edge uses and orientation.

Eight distinct invalid inputs are refused: crossed mapping context,
mixed unit, duplicate product identifier, scaled target operator,
reflected axis, nonidentity mapping origin, inexact binary translated
pole and unsupported quarter-turn count. Genuine escaped apostrophe
and hash characters in original product metadata round-trip unchanged.
