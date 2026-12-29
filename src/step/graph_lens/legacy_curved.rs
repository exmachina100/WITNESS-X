//! Actual direct legacy AP203/AP214 curved NURBS graph-slab product
//! import. Reuses the original legacy product-chain scope, then certifies
//! the original exact native surfaces, trims and enclosing geometry.
use super::super::{LegacyProductIdentity, Placement};
use super::fused::match_native_shell;
use super::*;

#[derive(Clone, Debug, PartialEq)]
pub struct LegacyCurvedGraphProductBrep {
    pub identity: LegacyProductIdentity,
    /// Native mm world geometry in the original selected direct product
    /// representation. Standalone identity placement is not a transform.
    pub solid: EmbeddedGraphSlab,
    pub faces: BTreeMap<u64, u64>,
    pub edges: BTreeMap<u64, u64>,
    pub vertices: BTreeMap<u64, u64>,
    pub pcurves: BTreeMap<(u64, u64), u64>,
}

impl StepFile {
    /// Bounded actual legacy NURBS manifold product geometry: two original
    /// full-domain curved polynomial graph faces, four original ruled
    /// walls, native UV pcurves and exact 3D edge coefficients. Import
    /// retains the original explicitly selected application protocol,
    /// product/revision/formation, representation and length unit context.
    /// Explicit direct identity placement is admitted; mapped/assembly
    /// transforms, competing links and arbitrary curved solids refuse.
    pub fn legacy_curved_graph_product(
        &self,
        link_id: u64,
        axes: [usize; 3],
    ) -> Result<LegacyCurvedGraphProductBrep, StepError> {
        let (id, shell) = self.resolve_legacy_product(link_id)?;
        // Unlike the existing explicitly selected B34 orthogonal importer,
        // this new bounded curved profile rejects competing reverse links
        // to the selected product definition shape or representation.
        for record in self.entities.values() {
            if record.id != link_id
                && record
                    .component("SHAPE_DEFINITION_REPRESENTATION")
                    .is_some()
            {
                let a = record.simple("SHAPE_DEFINITION_REPRESENTATION", 2)?;
                if reference(&a[0], record.id)? == id.product_definition_shape_id
                    || reference(&a[1], record.id)? == id.representation_id
                {
                    return Err(invalid(record.id));
                }
            }
            if record.id != id.product_definition_shape_id
                && record.component("PRODUCT_DEFINITION_SHAPE").is_some()
            {
                let a = record.simple("PRODUCT_DEFINITION_SHAPE", 3)?;
                if reference(&a[2], record.id)? == id.product_definition_id {
                    return Err(invalid(record.id));
                }
            }
        }
        if id.placement_ids.len() > 1 {
            return Err(invalid(id.representation_id));
        }
        if let Some(&placement) = id.placement_ids.first() {
            let p = self.placement(placement)?;
            if p != (Placement {
                origin: [0.; 3],
                x: [1., 0., 0.],
                y: [0., 1., 0.],
                z: [0., 0., 1.],
            }) {
                return Err(invalid(placement));
            }
        }
        if (
            shell.faces().len(),
            shell.edges().len(),
            shell.vertices().len(),
            shell.euler_characteristic(),
            shell.genus(),
        ) != (6, 12, 8, 2, 0)
        {
            return Err(invalid(id.solid_id));
        }
        let mut graphs = Vec::new();
        for f in shell.faces() {
            let StepShellFace::Nurbs(n) = f else {
                return Err(invalid(f.id()));
            };
            if !full_rectangle(n) || n.surface().weights().iter().any(|&w| w != 1.) {
                return Err(invalid(f.id()));
            }
            let d = [n.surface().axes().0.degree(), n.surface().axes().1.degree()];
            if d.iter().all(|k| (2..=6).contains(k)) {
                graphs.push(n.surface());
            }
        }
        let [a, b] = graphs.as_slice() else {
            return Err(invalid(id.solid_id));
        };
        let solid = build_graph_slab(a, b, axes, 1e-8)
            .or_else(|_| build_graph_slab(b, a, axes, 1e-8))
            .map_err(|_| invalid(id.solid_id))?;
        let maps = match_native_shell(self, id.solid_id, &shell, solid.shell())?;
        Ok(LegacyCurvedGraphProductBrep {
            identity: id,
            solid,
            faces: maps.faces,
            edges: maps.edges,
            vertices: maps.vertices,
            pcurves: maps.pcurves,
        })
    }
}
