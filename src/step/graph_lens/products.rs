//! Bounded AP242 independent mapped curved product instances.
//! Actual native positive solids, scoped original geometry and rigid placement;
//! explicitly not general assembly/occurrence, mixed-unit or scaling support.
use super::super::{integer, length_measure, list, number, xyz, Entity, Schema, Value};
use super::fused::match_native_shell;
use super::*;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GraphProductPlacement {
    pub translation_mm: Point,
    /// Right-handed positive-Z quarter turns, exactly 0..=3.
    pub quarter_turns: u8,
}
impl GraphProductPlacement {
    fn axes(self) -> Result<[Point; 3], StepError> {
        let [x, y] = match self.quarter_turns {
            0 => [[1., 0., 0.], [0., 1., 0.]],
            1 => [[0., 1., 0.], [-1., 0., 0.]],
            2 => [[-1., 0., 0.], [0., -1., 0.]],
            3 => [[0., -1., 0.], [1., 0., 0.]],
            _ => return Err(Error::InvalidInput.into()),
        };
        if self.translation_mm.iter().any(|q| !q.is_finite()) {
            return Err(Error::InvalidInput.into());
        }
        Ok([x, y, [0., 0., 1.]])
    }
    /// Exact signed coordinate permutation followed by error-free binary
    /// addition. Inexact translated poles are refused, never rounded or
    /// healed silently into different source geometry.
    pub fn transform_point(self, p: Point) -> Result<Point, StepError> {
        let axes = self.axes()?;
        if p.iter().any(|q| !q.is_finite()) {
            return Err(Error::InvalidInput.into());
        }
        let mut out = [0.; 3];
        for (j, q) in out.iter_mut().enumerate() {
            let k = (0..3)
                .find(|&k| axes[k][j] != 0.)
                .ok_or(Error::ConstraintViolation)?;
            let a = p[k] * axes[k][j];
            let b = self.translation_mm[j];
            let sum = a + b;
            let back = sum - a;
            let error = (a - (sum - back)) + (b - back);
            if !sum.is_finite() || error != 0. {
                return Err(Error::ConstraintViolation.into());
            }
            *q = sum;
        }
        Ok(out)
    }
    fn transform_surface(self, s: &Surface) -> Result<Surface, StepError> {
        Ok(Surface::new(
            s.axes().0.clone(),
            s.axes().1.clone(),
            s.poles()
                .iter()
                .map(|&p| self.transform_point(p))
                .collect::<Result<Vec<_>, _>>()?,
            s.weights().to_vec(),
        )?)
    }
    /// Actual native placed graph slab, not a display-only transform.
    /// Verify independent enclosure and exact transformed support of
    /// every original face, including unchanged UVs and topology.
    pub fn place(self, local: &EmbeddedGraphSlab) -> Result<EmbeddedGraphSlab, StepError> {
        if local.projection_axes() != [0, 1, 2] {
            return Err(Error::InvalidInput.into());
        }
        self.axes()?;
        let axis = if self.quarter_turns % 2 == 0 {
            [0, 1, 2]
        } else {
            [1, 0, 2]
        };
        let faces = local.shell().faces();
        let find = |id| {
            faces
                .iter()
                .find(|f| f.id == id)
                .ok_or(Error::ConstraintViolation)
        };
        let lower = self.transform_surface(find(1)?.region.surface())?;
        let upper = self.transform_surface(find(2)?.region.surface())?;
        let output =
            build_graph_slab(&lower, &upper, axis, 1e-8).map_err(|_| Error::ConstraintViolation)?;
        for f in faces {
            let target = output
                .shell()
                .faces()
                .iter()
                .find(|g| g.id == f.id)
                .ok_or(Error::ConstraintViolation)?;
            if target.region.surface() != &self.transform_surface(f.region.surface())?
                || target.region.loops() != f.region.loops()
                || target.arcs != f.arcs
                || target.reversed != f.reversed
            {
                return Err(Error::ConstraintViolation.into());
            }
        }
        let [a, b] = local.volume_bounds_mm3();
        let [c, d] = output.volume_bounds_mm3();
        if a > d || c > b {
            return Err(Error::ConstraintViolation.into());
        }
        Ok(output)
    }
}
pub struct MappedGraphProductSpec<'a> {
    pub identifier: &'a str,
    pub name: &'a str,
    pub revision: &'a str,
    pub solid: &'a EmbeddedGraphSlab,
    pub placement: GraphProductPlacement,
}
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct MappedGraphProductIdentity {
    pub product_id: u64,
    pub formation_id: u64,
    pub definition_id: u64,
    pub definition_shape_id: u64,
    pub link_id: u64,
    pub representation_id: u64,
    pub mapped_item_id: u64,
    pub mapping_id: u64,
    pub mapping_origin_id: u64,
    pub target_operator_id: u64,
    pub local_representation_id: u64,
    pub local_solid_id: u64,
    pub context_id: u64,
    pub length_unit_id: u64,
    pub application_context_id: u64,
    pub protocol_id: u64,
    pub faces: BTreeMap<u64, u64>,
    pub edges: BTreeMap<u64, u64>,
    pub vertices: BTreeMap<u64, u64>,
    pub pcurves: BTreeMap<(u64, u64), u64>,
}
#[derive(Clone, Debug, PartialEq)]
pub struct MappedGraphProduct {
    pub identifier: String,
    pub name: String,
    pub revision: String,
    pub placement: GraphProductPlacement,
    pub identity: MappedGraphProductIdentity,
    pub local: EmbeddedGraphSlab,
    pub placed: EmbeddedGraphSlab,
    pub length_scale_mm: f64,
    pub uncertainty_mm: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct MappedGraphProductExport {
    pub text: String,
    pub products: Vec<MappedGraphProductIdentity>,
}

fn string(v: &Value, id: u64) -> Result<String, StepError> {
    let Value::Text(s) = v else {
        return Err(invalid(id));
    };
    if s.len() > 256 || s.is_empty() || !s.is_ascii() || s.chars().any(char::is_control) {
        return Err(invalid(id));
    }
    Ok(s.clone())
}
fn quote(s: &str) -> String {
    format!("'{}'", s.replace('\'', "''"))
}
fn direction(file: &StepFile, id: u64) -> Result<Point, StepError> {
    let a = file.entity(id)?.simple("DIRECTION", 2)?;
    name(&a[0], id)?;
    xyz(&a[1], id)
}
fn exact_origin(file: &StepFile, id: u64) -> Result<(), StepError> {
    let a = file.entity(id)?.simple("AXIS2_PLACEMENT_3D", 4)?;
    name(&a[0], id)?;
    if file.point(reference(&a[1], id)?)? != [0.; 3]
        || direction(file, reference(&a[2], id)?)? != [0., 0., 1.]
        || direction(file, reference(&a[3], id)?)? != [1., 0., 0.]
    {
        return Err(invalid(id));
    }
    Ok(())
}
fn explicit_placement(file: &StepFile, id: u64) -> Result<GraphProductPlacement, StepError> {
    // The simple form's inherited representation/functionally-defined
    // transformation names and description are all explicit, followed by
    // axis1, axis2, local origin, scale and axis3.
    let a = file
        .entity(id)?
        .simple("CARTESIAN_TRANSFORMATION_OPERATOR_3D", 8)?;
    for x in &a[..3] {
        name(x, id)?;
    }
    let x = direction(file, reference(&a[3], id)?)?;
    let y = direction(file, reference(&a[4], id)?)?;
    let origin = file.point(reference(&a[5], id)?)?;
    if number(&a[6], id)? != 1. || direction(file, reference(&a[7], id)?)? != [0., 0., 1.] {
        return Err(invalid(id));
    }
    for k in 0..4 {
        let p = GraphProductPlacement {
            translation_mm: origin,
            quarter_turns: k,
        };
        let axes = p.axes()?;
        if axes[0] == x && axes[1] == y {
            return Ok(p);
        }
    }
    Err(invalid(id))
}
fn context(file: &StepFile, id: u64) -> Result<(u64, f64), StepError> {
    let e = file.entity(id)?;
    if e.components.len() != 4
        || e.component("GEOMETRIC_REPRESENTATION_CONTEXT") != Some(&[Value::Integer(3)])
    {
        return Err(invalid(id));
    }
    let [a, b] = e.component("REPRESENTATION_CONTEXT").ok_or(invalid(id))? else {
        return Err(invalid(id));
    };
    name(a, id)?;
    name(b, id)?;
    let [units] = e
        .component("GLOBAL_UNIT_ASSIGNED_CONTEXT")
        .ok_or(invalid(id))?
    else {
        return Err(invalid(id));
    };
    let mut found = None;
    for u in list(units, id)? {
        let u = reference(u, id)?;
        if file.entity(u)?.component("LENGTH_UNIT").is_some() && found.replace(u).is_some() {
            return Err(StepError::AmbiguousUnits);
        }
    }
    let unit = found.ok_or(StepError::AmbiguousUnits)?;
    if file.unit_scale(unit, &mut BTreeSet::new())? != 1. || file.length_scale_mm()? != 1. {
        return Err(StepError::AmbiguousUnits);
    }
    let [measures] = e
        .component("GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT")
        .ok_or(invalid(id))?
    else {
        return Err(invalid(id));
    };
    let [measure] = list(measures, id)? else {
        return Err(invalid(id));
    };
    let m = reference(measure, id)?;
    let a = file.entity(m)?.simple("UNCERTAINTY_MEASURE_WITH_UNIT", 4)?;
    let uncertainty = length_measure(&a[0], m)?;
    if reference(&a[1], m)? != unit || uncertainty != 1e-8 {
        return Err(invalid(m));
    }
    name(&a[2], m)?;
    name(&a[3], m)?;
    Ok((unit, uncertainty))
}

impl StepFile {
    /// Read the exact direct independent mapped-product profile. Each
    /// product has a unique scoped explicit representation, mapping,
    /// original local solid, and unit context. Unused/cross-linked
    /// records and general assembly relationships are not admitted.
    pub fn mapped_graph_products(&self) -> Result<Vec<MappedGraphProduct>, StepError> {
        if self.schema() != Schema::Ap242 {
            return Err(StepError::UnsupportedSchema);
        }
        let links = self
            .entities
            .values()
            .filter(|e| e.component("SHAPE_DEFINITION_REPRESENTATION").is_some())
            .map(|e| e.id)
            .collect::<Vec<_>>();
        if !(2..=8).contains(&links.len()) {
            return Err(Error::InvalidInput.into());
        }
        let mut used = BTreeSet::new();
        let mut identifiers = BTreeSet::new();
        let mut products: Vec<MappedGraphProduct> = Vec::new();
        for id in links {
            let (p, scope) = self.mapped_graph_product(id)?;
            if !identifiers.insert(p.identifier.clone())
                || products.iter().any(|q| q.placement == p.placement)
                || scope.iter().any(|id| used.contains(id))
            {
                return Err(invalid(id));
            }
            used.extend(scope);
            products.push(p);
        }
        // Refuse additional unlinked definitions, mappings or assembly
        // relationships, rather than silently hiding product geometry.
        if used.len() != self.entities.len() {
            return Err(Error::ConstraintViolation.into());
        }
        Ok(products)
    }
    fn mapped_graph_product(
        &self,
        id: u64,
    ) -> Result<(MappedGraphProduct, BTreeSet<u64>), StepError> {
        let mut scope = BTreeSet::new();
        self.collect_dependencies(id, &mut BTreeSet::new(), &mut scope)?;
        let link = self
            .entity(id)?
            .simple("SHAPE_DEFINITION_REPRESENTATION", 2)?;
        let ds = reference(&link[0], id)?;
        let rep = reference(&link[1], id)?;
        let a = self.entity(ds)?.simple("PRODUCT_DEFINITION_SHAPE", 3)?;
        name(&a[0], ds)?;
        name(&a[1], ds)?;
        let pd = reference(&a[2], ds)?;
        let a = self.entity(pd)?.simple("PRODUCT_DEFINITION", 4)?;
        name(&a[0], pd)?;
        name(&a[1], pd)?;
        let formation = reference(&a[2], pd)?;
        let pdc = reference(&a[3], pd)?;
        let a = self.entity(pdc)?.simple("PRODUCT_DEFINITION_CONTEXT", 3)?;
        name(&a[0], pdc)?;
        name(&a[2], pdc)?;
        let app = reference(&a[1], pdc)?;
        name(&self.entity(app)?.simple("APPLICATION_CONTEXT", 1)?[0], app)?;
        let a = self
            .entity(formation)?
            .simple("PRODUCT_DEFINITION_FORMATION", 3)?;
        let revision = string(&a[0], formation)?;
        name(&a[1], formation)?;
        let product = reference(&a[2], formation)?;
        let a = self.entity(product)?.simple("PRODUCT", 4)?;
        let identifier = string(&a[0], product)?;
        let product_name = string(&a[1], product)?;
        name(&a[2], product)?;
        let [pc] = list(&a[3], product)? else {
            return Err(invalid(product));
        };
        let pc = reference(pc, product)?;
        let a = self.entity(pc)?.simple("PRODUCT_CONTEXT", 3)?;
        name(&a[0], pc)?;
        name(&a[2], pc)?;
        if reference(&a[1], pc)? != app {
            return Err(invalid(pc));
        }
        let mut protocol = None;
        for e in self
            .entities
            .values()
            .filter(|e| e.component("APPLICATION_PROTOCOL_DEFINITION").is_some())
        {
            let a = e.simple("APPLICATION_PROTOCOL_DEFINITION", 4)?;
            if reference(&a[3], e.id)? == app {
                if string(&a[0], e.id)? != "international standard"
                    || string(&a[1], e.id)? != "ap242_managed_model_based_3d_engineering"
                    || integer(&a[2], e.id)? != 2014
                    || protocol.replace(e.id).is_some()
                {
                    return Err(invalid(e.id));
                }
            }
        }
        let protocol = protocol.ok_or(invalid(app))?;
        self.collect_dependencies(protocol, &mut BTreeSet::new(), &mut scope)?;
        let a = self
            .entity(rep)?
            .simple("ADVANCED_BREP_SHAPE_REPRESENTATION", 3)?;
        name(&a[0], rep)?;
        let [mi] = list(&a[1], rep)? else {
            return Err(invalid(rep));
        };
        let mi = reference(mi, rep)?;
        let ctx = reference(&a[2], rep)?;
        let (unit, uncertainty) = context(self, ctx)?;
        let a = self.entity(mi)?.simple("MAPPED_ITEM", 3)?;
        name(&a[0], mi)?;
        let map = reference(&a[1], mi)?;
        let operator = reference(&a[2], mi)?;
        let a = self.entity(map)?.simple("REPRESENTATION_MAP", 2)?;
        let origin = reference(&a[0], map)?;
        let local_rep = reference(&a[1], map)?;
        exact_origin(self, origin)?;
        let placement = explicit_placement(self, operator)?;
        let a = self
            .entity(local_rep)?
            .simple("ADVANCED_BREP_SHAPE_REPRESENTATION", 3)?;
        name(&a[0], local_rep)?;
        if reference(&a[2], local_rep)? != ctx {
            return Err(invalid(local_rep));
        }
        let [a, b] = list(&a[1], local_rep)? else {
            return Err(invalid(local_rep));
        };
        let a = reference(a, local_rep)?;
        let b = reference(b, local_rep)?;
        let solid = if a == origin && b != origin {
            b
        } else if b == origin && a != origin {
            a
        } else {
            return Err(invalid(local_rep));
        };
        let args = self.entity(solid)?.simple("MANIFOLD_SOLID_BREP", 2)?;
        let shell = self.topological_shell(reference(&args[1], solid)?)?;
        let local = self.graph_slab_solid(solid, [0, 1, 2])?;
        let maps = match_native_shell(self, solid, &shell, local.shell())?;
        let placed = placement.place(&local)?;
        Ok((
            MappedGraphProduct {
                identifier,
                name: product_name,
                revision,
                placement,
                local,
                placed,
                length_scale_mm: 1.,
                uncertainty_mm: uncertainty,
                identity: MappedGraphProductIdentity {
                    product_id: product,
                    formation_id: formation,
                    definition_id: pd,
                    definition_shape_id: ds,
                    link_id: id,
                    representation_id: rep,
                    mapped_item_id: mi,
                    mapping_id: map,
                    mapping_origin_id: origin,
                    target_operator_id: operator,
                    local_representation_id: local_rep,
                    local_solid_id: solid,
                    context_id: ctx,
                    length_unit_id: unit,
                    application_context_id: app,
                    protocol_id: protocol,
                    faces: maps.faces,
                    edges: maps.edges,
                    vertices: maps.vertices,
                    pcurves: maps.pcurves,
                },
            },
            scope,
        ))
    }
}

// Serialize only original generated native representation dependencies,
// remapping all parsed references while leaving strings and exact numeric
// coefficients intact. The source graph exporter is independently tested;
// no generic external renumbering or unknown entity interpretation.
fn value(v: &Value, offset: u64) -> String {
    match v {
        Value::Integer(n) => n.to_string(),
        Value::Real(x) => real(*x),
        Value::Text(s) => quote(s),
        Value::Enum(s) => format!(".{s}."),
        Value::Ref(id) => format!("#{}", id + offset),
        Value::Omitted => "$".into(),
        Value::Derived => "*".into(),
        Value::List(a) => format!(
            "({})",
            a.iter()
                .map(|v| value(v, offset))
                .collect::<Vec<_>>()
                .join(",")
        ),
        Value::Typed(s, a) => format!(
            "{s}({})",
            a.iter()
                .map(|v| value(v, offset))
                .collect::<Vec<_>>()
                .join(",")
        ),
    }
}
fn write_entity(w: &mut Writer, e: &Entity, offset: u64) {
    let items = e
        .components
        .iter()
        .map(|c| {
            format!(
                "{}({})",
                c.name,
                c.args
                    .iter()
                    .map(|v| value(v, offset))
                    .collect::<Vec<_>>()
                    .join(",")
            )
        })
        .collect::<Vec<_>>();
    let rhs = if items.len() == 1 {
        items[0].clone()
    } else {
        format!("({})", items.join(" "))
    };
    writeln!(w.text, "#{}={rhs};", e.id + offset).expect("string writer");
}
fn write_direction(w: &mut Writer, p: Point) -> u64 {
    w.add(format!(
        "DIRECTION('',({}))",
        p.into_iter().map(real).collect::<Vec<_>>().join(",")
    ))
}
fn write_product(w: &mut Writer, input: &MappedGraphProductSpec<'_>) -> Result<(), StepError> {
    input.placement.place(input.solid)?;
    for s in [input.identifier, input.name, input.revision] {
        if s.is_empty() || s.len() > 256 || !s.is_ascii() || s.chars().any(char::is_control) {
            return Err(Error::InvalidInput.into());
        }
    }
    let exported = export_graph_slab(input.solid)?;
    let source = StepFile::parse(&exported.text)?;
    let local = source
        .entities
        .values()
        .filter(|e| e.component("ADVANCED_BREP_SHAPE_REPRESENTATION").is_some())
        .collect::<Vec<_>>();
    let [rep] = local.as_slice() else {
        return Err(Error::ConstraintViolation.into());
    };
    let args = rep.simple("ADVANCED_BREP_SHAPE_REPRESENTATION", 3)?;
    let ctx = reference(&args[2], rep.id)?;
    let mut deps = BTreeSet::new();
    source.collect_dependencies(rep.id, &mut BTreeSet::new(), &mut deps)?;
    let offset = w.next;
    for id in deps.iter().filter(|&&id| id != rep.id) {
        write_entity(w, source.entity(*id)?, offset);
    }
    w.next = offset + deps.last().copied().ok_or(Error::ConstraintViolation)?;
    let ctx = ctx + offset;
    let local_solid = exported.solid_id + offset;
    let origin_point = w.point([0.; 3]);
    let global_z = write_direction(w, [0., 0., 1.]);
    let global_x = write_direction(w, [1., 0., 0.]);
    let mapping_origin = w.add(format!(
        "AXIS2_PLACEMENT_3D('',#{origin_point},#{global_z},#{global_x})"
    ));
    let local_rep = w.add(format!(
        "ADVANCED_BREP_SHAPE_REPRESENTATION('',(#{mapping_origin},#{local_solid}),#{ctx})"
    ));
    let map = w.add(format!(
        "REPRESENTATION_MAP(#{mapping_origin},#{local_rep})"
    ));
    let axes = input.placement.axes()?;
    let x = write_direction(w, axes[0]);
    let y = write_direction(w, axes[1]);
    let z = write_direction(w, axes[2]);
    let t = w.point(input.placement.translation_mm);
    let scale = real(1.);
    let operator = w.add(format!(
        "CARTESIAN_TRANSFORMATION_OPERATOR_3D('','','',#{x},#{y},#{t},{scale},#{z})"
    ));
    let mi = w.add(format!("MAPPED_ITEM('',#{map},#{operator})"));
    let outer = w.add(format!(
        "ADVANCED_BREP_SHAPE_REPRESENTATION('',(#{mi}),#{ctx})"
    ));
    let app = w.add("APPLICATION_CONTEXT('managed model based 3d engineering')".into());
    w.add(format!("APPLICATION_PROTOCOL_DEFINITION('international standard','ap242_managed_model_based_3d_engineering',2014,#{app})"));
    let pc = w.add(format!("PRODUCT_CONTEXT('part',#{app},'mechanical')"));
    let p = w.add(format!(
        "PRODUCT({},{},'',(#{pc}))",
        quote(input.identifier),
        quote(input.name)
    ));
    let formation = w.add(format!(
        "PRODUCT_DEFINITION_FORMATION({},'',#{p})",
        quote(input.revision)
    ));
    let dc = w.add(format!(
        "PRODUCT_DEFINITION_CONTEXT('part definition',#{app},'design')"
    ));
    let pd = w.add(format!(
        "PRODUCT_DEFINITION('design','',#{formation},#{dc})"
    ));
    let ds = w.add(format!("PRODUCT_DEFINITION_SHAPE('','',#{pd})"));
    w.add(format!("SHAPE_DEFINITION_REPRESENTATION(#{ds},#{outer})"));
    Ok(())
}

/// Export two to eight independent placed products with explicit AP242
/// MAPPED_ITEM/REPRESENTATION_MAP, canonical identity mapping origin and
/// exact Cartesian rigid operator. No product assembly relationships,
/// shared/mixed contexts or combined-solid volume claims.
pub fn export_mapped_graph_products(
    input: &[MappedGraphProductSpec<'_>],
) -> Result<MappedGraphProductExport, StepError> {
    if !(2..=8).contains(&input.len()) {
        return Err(Error::InvalidInput.into());
    }
    let mut w=Writer{text:"ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('Witness X independent mapped curved graph products'),'2;1');\nFILE_NAME('mapped-graph-products.stp','1970-01-01T00:00:00',(''),(''),'Witness X','Witness X','');\nFILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF { 1 0 10303 442 1 1 4 }'));\nENDSEC;\nDATA;\n".into(),next:0};
    for p in input {
        write_product(&mut w, p)?;
    }
    w.text.push_str("ENDSEC;\nEND-ISO-10303-21;\n");
    let f = StepFile::parse(&w.text)?;
    let imported = f.mapped_graph_products()?;
    if imported.len() != input.len() {
        return Err(Error::ConstraintViolation.into());
    }
    for (p, q) in input.iter().zip(&imported) {
        if p.identifier != q.identifier
            || p.name != q.name
            || p.revision != q.revision
            || p.placement != q.placement
            || p.solid != &q.local
            || p.placement.place(p.solid)? != q.placed
        {
            return Err(Error::ConstraintViolation.into());
        }
    }
    Ok(MappedGraphProductExport {
        text: w.text,
        products: imported.into_iter().map(|p| p.identity).collect(),
    })
}
