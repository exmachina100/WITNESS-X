# Bounded AP203 / AP214 product-linked STEP import (B34)

Prior parsing recognized legacy schema names and generic geometry, but did not
interpret the product-to-native-solid chain. The canonical converter also
required a flattened conversion measure; a normal complex entity
`(LENGTH_MEASURE_WITH_UNIT() MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#unit))`
was rejected.

`StepFile::legacy_product_brep(link_id)` independently resolves a direct
`SHAPE_DEFINITION_REPRESENTATION` to its actual `PRODUCT_DEFINITION_SHAPE`,
`PRODUCT_DEFINITION`, formation (including specified MADE/BOUGHT/NOT_KNOWN),
product, mechanical/product context, and application protocol definition.
The AP203 design context subtype and AP214 product definition context are
recognized. Exact original entity IDs, revision, product identifiers, source
enumeration, selected representation context and length unit, original
face/edge/vertex IDs and native orthogonal solid are returned. A selected
ADVANCED_BREP_SHAPE_REPRESENTATION must name its actual three-dimensional
unit context and one explicit native MANIFOLD_SOLID_BREP; a standalone
axis placement item is validated but does not transform coordinates.
The existing native kernel independently validates the closed original topology
and reconstructs its enclosed orthogonal solid; no solid is inferred from
product strings. The length unit scale must agree with the canonical
single-scale file profile. The selected context's declared uncertainty is
reported, not used to increase admission tolerances.

Accepted protocol definitions are CONFIG_CONTROL_DESIGN 1994 and
AUTOMOTIVE_DESIGN 2000/2003. This is direct part exchange only, not AP
conformance or an assembly/PMI/color/configuration-control importer.
Unsupported entity relationships, ambiguous protocols, multi-solid or
transformed/mapped representations, nonorthogonal solids, incompatible units,
and invalid dimensional exponents are refused. AP203 edition 2 and additional
protocol definitions require a separate profile.

The synthetic test uses an actual closed 6-face/12-edge/8-vertex rectangular
shell, original product chain and inch conversion measure. Independent
expected physical bounds are 25.4 x 50.8 x 76.2 mm, analytic volume
6 * 25.4^3 mm^3. The test asserts source entity identities, revision and
formation source, exactly selected representation context and original
inch unit, declared uncertainty 0.000254 mm, and positive native one-body
enclosure. Malformed protocol, ambiguous protocol, forged product
relationship, wrong geometric context dimension, malformed complex
conversion measure, conversion cycle and invalid dimensional exponents
must refuse. The existing canonical AP242 conversion path is unchanged.
