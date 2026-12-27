//! Imported STEP pcurves and restricted full-domain NURBS face admission.
use super::{
    axis, enum_is, list, num, reference, validate_components, StepCurve, StepError, StepFile,
    Value, R,
};
use super::{TrimAudit, TrimIssue, TrimTrace};
use crate::nurbs::Surface;
use crate::refine::Direction;
use crate::trim::{TrimDomain, TrimLocation, UvCurve};
use crate::Point;
use std::collections::{BTreeMap, BTreeSet};

use super::curved::MATCH_MM;

#[derive(Clone, Debug)]
pub struct ImportedPcurve {
    support_id: u64,
    curve_id: u64,
    curve: UvCurve,
}

impl ImportedPcurve {
    pub fn support_id(&self) -> u64 {
        self.support_id
    }
    pub fn curve_id(&self) -> u64 {
        self.curve_id
    }
    pub fn curve(&self) -> &UvCurve {
        &self.curve
    }
}

#[derive(Clone, Debug)]
pub struct ImportedSurfaceCurve {
    curve_id: u64,
    pcurve_ids: Vec<u64>,
    curve: StepCurve,
}

impl ImportedSurfaceCurve {
    pub fn curve_id(&self) -> u64 {
        self.curve_id
    }
    pub fn pcurve_ids(&self) -> &[u64] {
        &self.pcurve_ids
    }
    pub fn point(&self, t: f64) -> R<Point> {
        Ok(self.curve.jet(t)?[0])
    }
}

#[derive(Clone, Debug)]
pub struct NurbsFace {
    support_id: u64,
    surface: Surface,
    domain: TrimDomain,
    edges: BTreeMap<u64, [[f64; 2]; 2]>,
}

impl NurbsFace {
    pub fn support_id(&self) -> u64 {
        self.support_id
    }
    pub fn domain(&self) -> &TrimDomain {
        &self.domain
    }
    pub fn surface(&self) -> &Surface {
        &self.surface
    }
    pub fn point(&self, u: f64, v: f64) -> R<Point> {
        if self.domain.classify([u, v])? == TrimLocation::Outside {
            return Err(StepError::Malformed);
        }
        Ok(self.surface.jet(u, v)?[0][0])
    }
    pub fn boundary_uv(&self, edge: u64, t: f64) -> R<[f64; 2]> {
        if !(0.0..=1.0).contains(&t) {
            return Err(StepError::Malformed);
        }
        let [a, b] = self
            .edges
            .get(&edge)
            .ok_or(StepError::MissingReference(edge))?;
        if t == 1.0 {
            return Ok(*b);
        }
        Ok(std::array::from_fn(|i| a[i] + t * (b[i] - a[i])))
    }
}

fn bool_flag(v: &Value) -> R<bool> {
    if enum_is(v, "T") {
        Ok(true)
    } else if enum_is(v, "F") {
        Ok(false)
    } else {
        Err(StepError::Malformed)
    }
}

fn gap(a: Point, b: Point) -> f64 {
    (a[0] - b[0]).hypot(a[1] - b[1]).hypot(a[2] - b[2])
}

impl StepFile {
    fn uv_curve(&self, id: u64) -> R<UvCurve> {
        let e = self.get(id)?;
        let k = e
            .args("B_SPLINE_CURVE_WITH_KNOTS")
            .ok_or(StepError::UnsupportedEntity(id))?;
        let (b, k) = if e.components.len() == 1 && k.len() == 9 {
            (&k[1..6], &k[6..])
        } else {
            validate_components(
                e,
                &[
                    "BOUNDED_CURVE",
                    "B_SPLINE_CURVE",
                    "B_SPLINE_CURVE_WITH_KNOTS",
                    "CURVE",
                    "GEOMETRIC_REPRESENTATION_ITEM",
                    "RATIONAL_B_SPLINE_CURVE",
                    "REPRESENTATION_ITEM",
                ],
                id,
            )?;
            (e.args("B_SPLINE_CURVE").ok_or(StepError::Malformed)?, k)
        };
        if b.len() != 5 || k.len() != 3 || !enum_is(&b[3], "F") || !enum_is(&b[4], "F") {
            return Err(StepError::UnsupportedEntity(id));
        }
        let axis = axis(&b[0], &k[0], &k[1])?;
        let mut poles = Vec::new();
        for v in list(&b[1])? {
            let p = self.simple(reference(v)?, "CARTESIAN_POINT", 2)?;
            let coords = list(&p[1])?;
            if coords.len() != 2 {
                return Err(StepError::Malformed);
            }
            poles.push([num(&coords[0])?, num(&coords[1])?]);
        }
        let weights = if let Some(a) = e.args("RATIONAL_B_SPLINE_CURVE") {
            if a.len() != 1 {
                return Err(StepError::Malformed);
            }
            list(&a[0])?.iter().map(num).collect::<R<Vec<_>>>()?
        } else {
            vec![1.; poles.len()]
        };
        Ok(UvCurve::new(axis, poles, weights)?)
    }

    /// Native UV coordinates of a NURBS support, not model length coordinates.
    pub fn pcurve(&self, id: u64) -> R<ImportedPcurve> {
        let a = self.simple(id, "PCURVE", 3)?;
        let support_id = reference(&a[1])?;
        self.surface(support_id)?;
        let representation = self.simple(reference(&a[2])?, "DEFINITIONAL_REPRESENTATION", 3)?;
        let items = list(&representation[1])?;
        if items.len() != 1 {
            return Err(StepError::UnsupportedEntity(id));
        }
        let context = self.get(reference(&representation[2])?)?;
        if context.components.len() != 2
            || context.args("GEOMETRIC_REPRESENTATION_CONTEXT") != Some(&[Value::Integer(2)][..])
            || context.args("REPRESENTATION_CONTEXT").is_none()
        {
            return Err(StepError::UnsupportedEntity(id));
        }
        let curve_id = reference(&items[0])?;
        let curve = self.uv_curve(curve_id)?;
        Ok(ImportedPcurve {
            support_id,
            curve_id,
            curve,
        })
    }

    // Certify an affine identity map along one full native support axis.
    // The equal basis and weights make control hull displacement a sufficient
    // pointwise bound. No sampled equivalence, refit, or implicit reversal.
    fn check_iso(&self, p: &ImportedPcurve, c: &StepCurve) -> R<()> {
        let s = self.surface(p.support_id)?;
        let (u, v) = s.axes();
        let pc = &p.curve;
        if pc.axis().degree() != 1 || pc.poles().len() != 2 || pc.weights() != [1., 1.] {
            return Err(StepError::UnsupportedEntity(p.curve_id));
        }
        let a = pc.poles()[0];
        let b = pc.poles()[1];
        let (direction, fixed, interval) = if a[1] == b[1] && [a[0], b[0]] == u.domain() {
            (Direction::U, a[1], u.domain())
        } else if a[0] == b[0] && [a[1], b[1]] == v.domain() {
            (Direction::V, a[0], v.domain())
        } else {
            return Err(StepError::UnsupportedEntity(p.curve_id));
        };
        if pc.axis().domain() != interval {
            return Err(StepError::Malformed);
        }
        let iso = s.iso_curve(direction, fixed)?;
        let n = c.axis().pole_count();
        if c.axis() != iso.axis() || &c.surface.weights()[..n] != iso.weights() {
            return Err(StepError::Malformed);
        }
        let poles = &c.surface.poles()[..n];
        if poles
            .iter()
            .flatten()
            .chain(iso.poles().iter().flatten())
            .any(|x| x.abs() > 1e6)
        {
            return Err(StepError::Limit);
        }
        if poles
            .iter()
            .zip(iso.poles())
            .any(|(&a, &b)| gap(a, b) > MATCH_MM)
        {
            return Err(StepError::Malformed);
        }
        Ok(())
    }

    /// Admit only source 3D-master curves with certified matching UV maps.
    pub fn surface_curve(&self, id: u64) -> R<ImportedSurfaceCurve> {
        self.validate_surface_curve(id, None)
    }

    /// Inspect the SURFACE_CURVE referenced by an EDGE_CURVE without admitting topology.
    pub fn trim_audit(&self, edge_id: u64) -> R<TrimAudit> {
        let id = reference(&self.simple(edge_id, "EDGE_CURVE", 5)?[3])?;
        let world_id = reference(&self.simple(id, "SURFACE_CURVE", 4)?[1])?;
        let mut trims = Vec::new();
        let result = self
            .validate_surface_curve(id, Some(&mut trims))
            .map(|_| ());
        Ok(TrimAudit {
            edge_id,
            surface_curve_id: id,
            world_id,
            trims,
            result,
        })
    }

    fn validate_surface_curve(
        &self,
        id: u64,
        mut traces: Option<&mut Vec<TrimTrace>>,
    ) -> R<ImportedSurfaceCurve> {
        let a = self.simple(id, "SURFACE_CURVE", 4)?;
        if !enum_is(&a[3], "CURVE_3D") {
            return Err(StepError::UnsupportedEntity(id));
        }
        let curve_id = reference(&a[1])?;
        let curve = self.curve(curve_id)?;
        let items = list(&a[2])?;
        if !(1..=2).contains(&items.len()) {
            return Err(StepError::UnsupportedEntity(id));
        }
        let mut ids = Vec::new();
        let mut supports = BTreeSet::new();
        for item in items {
            let pid = reference(item)?;
            let p = self.pcurve(pid)?;
            if ids.contains(&pid) || !supports.insert(p.support_id) {
                return Err(StepError::Malformed);
            }
            let mut trace = TrimTrace {
                pcurve_id: pid,
                support_id: p.support_id(),
                uv_curve_id: p.curve_id(),
                ..Default::default()
            };
            let result = if self.check_iso(&p, &curve).is_ok() {
                Ok(())
            } else {
                super::curved::check_bezier_composition(
                    &self.surface(p.support_id())?,
                    &p,
                    &curve,
                    &mut trace,
                )
            };
            if result.is_err() {
                trace.failure.get_or_insert(TrimIssue::Composition);
            }
            if let Some(out) = traces.as_mut() {
                out.push(trace);
            }
            result?;
            ids.push(pid);
        }
        Ok(ImportedSurfaceCurve {
            curve_id,
            pcurve_ids: ids,
            curve,
        })
    }

    pub(super) fn edge_support_id(&self, id: u64) -> R<u64> {
        if self.get(id)?.args("SURFACE_CURVE").is_some() {
            Ok(self.surface_curve(id)?.curve_id())
        } else {
            Ok(id)
        }
    }

    /// Admit an explicit four-sided full-domain rectangular NURBS face.
    /// Keep the original surface; no geometric conversion or refit.
    pub fn nurbs_face(&self, id: u64) -> R<NurbsFace> {
        let a = self.simple(id, "ADVANCED_FACE", 4)?;
        let support_id = reference(&a[2])?;
        let surface = self.surface(support_id)?;
        let same_sense = bool_flag(&a[3])?;
        let bounds = list(&a[1])?;
        if bounds.len() != 1 {
            return Err(StepError::UnsupportedEntity(id));
        }
        let b = self.simple(reference(&bounds[0])?, "FACE_OUTER_BOUND", 3)?;
        let mut loop_edges = self.edge_loop(reference(&b[1])?)?;
        if loop_edges.len() != 4 {
            return Err(StepError::UnsupportedEntity(id));
        }
        if !bool_flag(&b[2])? {
            loop_edges.reverse();
            for e in &mut loop_edges {
                std::mem::swap(&mut e.start, &mut e.end);
                e.orientation = !e.orientation;
            }
        }
        let (u, v) = surface.axes();
        let domains = [u.domain(), v.domain()];
        let mut edges = BTreeMap::new();
        let mut polygon = Vec::new();
        for e in loop_edges {
            let edge = self.edge(e.edge)?;
            let sc = self.surface_curve(edge.geometry)?;
            let mut matched = None;
            for &pid in sc.pcurve_ids() {
                let p = self.pcurve(pid)?;
                if p.support_id() == support_id {
                    matched = Some(p);
                }
            }
            let p = matched.ok_or(StepError::UnsupportedEntity(edge.geometry))?;
            // The legacy rectangular API must not silently flatten new curves.
            self.check_iso(&p, &sc.curve)?;
            let [a, b] = [p.curve().poles()[0], p.curve().poles()[1]];
            let (a, b) = if edge.same_sense == e.orientation {
                (a, b)
            } else {
                (b, a)
            };
            for point in [a, b] {
                if !domains
                    .iter()
                    .zip(point)
                    .all(|(d, x)| x == d[0] || x == d[1])
                {
                    return Err(StepError::UnsupportedEntity(id));
                }
            }
            if edges.insert(e.edge, [a, b]).is_some() {
                return Err(StepError::Malformed);
            }
            polygon.push([a, b]);
        }
        if polygon
            .iter()
            .zip(polygon.iter().cycle().skip(1))
            .any(|(a, b)| a[1] != b[0])
        {
            return Err(StepError::Malformed);
        }
        let mut outer: Vec<_> = polygon.into_iter().map(|p| p[0]).collect();
        if !same_sense {
            outer.reverse();
        }
        let domain = TrimDomain::new(domains, outer, Vec::new())?;
        Ok(NurbsFace {
            support_id,
            surface,
            domain,
            edges,
        })
    }
}
