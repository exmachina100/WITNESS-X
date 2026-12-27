//! Guarded polynomial Bézier trim composition and monotone curved regions.
use super::{enum_is, list, reference, ImportedPcurve, StepCurve, StepError, StepFile, Value, R};
use crate::nurbs::Surface;
use crate::trim::{MonotoneTrimLoop, MonotoneTrimRegion, TrimLocation, UvCurve};
use crate::{Jet, Point};
use std::collections::BTreeMap;

const MATCH_MM: f64 = 1e-9;
const MAX_COORD: f64 = 1e6;

fn choose(n: usize, k: usize) -> f64 {
    if k > n {
        return 0.0;
    }
    (0..k).fold(1.0, |v, i| v * (n - i) as f64 / (i + 1) as f64)
}

fn polynomial_arc(c: &UvCurve) -> bool {
    let n = c.axis().degree();
    (1..=3).contains(&n) && c.poles().len() == n + 1 && c.weights().iter().all(|&w| w == 1.0)
}

/// Full Bernstein coefficient comparison of S(u(t),v(t)) on a
/// polynomial bilinear patch. This is a sufficient pointwise bound
/// for identical degree/domain, not a sampling-based match.
pub(super) fn check_bilinear(s: &Surface, p: &ImportedPcurve, c: &StepCurve) -> R<()> {
    let (u,v) = s.axes();
    let pc = p.curve();
    let n = pc.axis().degree();
    let unsupported = StepError::UnsupportedEntity(p.curve_id());
    if u.degree() != 1 || v.degree() != 1 || u.pole_count() != 2 || v.pole_count() != 2
        || s.weights() != [1.0;4] || !polynomial_arc(pc) {
        return Err(unsupported);
    }
    if c.axis().degree() != 2*n || c.axis().pole_count() != 2*n+1
        || c.axis().domain() != pc.axis().domain()
        || c.surface.weights().iter().any(|&w|w != 1.0) {
        return Err(unsupported);
    }
    let domains = [u.domain(),v.domain()];
    let mut uv = Vec::new();
    for &point in pc.poles() {
        if !point.iter().zip(domains).all(|(&x,d)|x>=d[0]&&x<=d[1]) {
            return Err(StepError::Malformed);
        }
        uv.push(std::array::from_fn::<_,2,_>(|i|(point[i]-domains[i][0])/(domains[i][1]-domains[i][0])));
    }
    let p = s.poles();
    let world = &c.surface.poles()[..2*n+1];
    if p.iter().chain(world).flatten().any(|x|x.abs()>MAX_COORD) {
        return Err(StepError::Limit);
    }
    let origin=p[0];
    let a:Point=std::array::from_fn(|i|p[1][i]-origin[i]);
    let b:Point=std::array::from_fn(|i|p[2][i]-origin[i]);
    let d:Point=std::array::from_fn(|i|(p[3][i]-p[2][i])-a[i]);
    for (k, &actual) in world.iter().enumerate() {
        let mut expected=origin;
        for i in k.saturating_sub(n)..=k.min(n) {
            let j=k-i;
            let w=choose(n,i)*choose(n,j)/choose(2*n,k);
            for l in 0..3 {
                expected[l]+=w*(a[l]*uv[i][0]+b[l]*uv[j][1]+d[l]*uv[i][0]*uv[j][1]);
            }
        }
        let gap=(actual[0]-expected[0]).hypot(actual[1]-expected[1]).hypot(actual[2]-expected[2]);
        if !gap.is_finite() || gap>MATCH_MM {
            return Err(StepError::Malformed);
        }
    }
    Ok(())
}

// Integral of x dy - y dx, in normalized native UV coordinates.
// Exact polynomial Bernstein product integral (floating point evaluation).
fn signed_area(arcs: &[UvCurve], domains: [[f64;2];2]) -> R<f64> {
    let mut area=0.0;
    for c in arcs {
        if !polynomial_arc(c) {return Err(StepError::Malformed);}
        let n=c.axis().degree();
        let q:Vec<[f64;2]>=c.poles().iter().map(|p|std::array::from_fn(|i|(p[i]-domains[i][0])/(domains[i][1]-domains[i][0]))).collect();
        for (i, &p) in q.iter().enumerate() {
            for (j,w) in q.windows(2).enumerate() {
                let du=w[1][0]-w[0][0];
                let dv=w[1][1]-w[0][1];
                let factor=choose(n,i)*choose(n-1,j)/choose(2*n-1,i+j)*0.25;
                area+=factor*(p[0]*dv-p[1]*du);
            }
        }
    }
    if !area.is_finite() || area.abs()<=1e-10 {return Err(StepError::Malformed);}
    Ok(area)
}

fn flag(v: &Value) -> R<bool> {
    if enum_is(v,"T"){Ok(true)}else if enum_is(v,"F"){Ok(false)}else{Err(StepError::Malformed)}
}

#[derive(Clone, Debug)]
pub struct CurvedNurbsFace {
    id:u64,
    support_id:u64,
    same_sense:bool,
    surface:Surface,
    domain:MonotoneTrimRegion,
    edges:BTreeMap<u64,UvCurve>,
}
impl CurvedNurbsFace {
    pub fn id(&self)->u64{self.id}
    pub fn support_id(&self)->u64{self.support_id}
    pub fn same_sense(&self)->bool{self.same_sense}
    pub fn surface(&self)->&Surface{&self.surface}
    pub fn domain(&self)->&MonotoneTrimRegion{&self.domain}
    pub fn jet(&self,u:f64,v:f64)->R<Jet>{
        if self.domain.classify([u,v])?==TrimLocation::Outside{return Err(StepError::Malformed);}
        Ok(self.surface.jet(u,v)?)
    }
    pub fn point(&self,u:f64,v:f64)->R<Point>{Ok(self.jet(u,v)?[0][0])}
    /// Lift the original pcurve with derivatives in normalized face traversal.
    pub fn boundary_jet(&self,edge:u64,t:f64)->R<[Point;4]>{
        if !(0.0..=1.0).contains(&t){return Err(StepError::Malformed);}
        let c=self.edges.get(&edge).ok_or(StepError::MissingReference(edge))?;
        let [a,b]=c.axis().domain();
        let h=b-a;
        let u=if t==1.0{b}else{a+t*h};
        let mut j=c.lifted_jet(&self.surface,u)?;
        for (k,p) in j.iter_mut().enumerate().skip(1){
            for x in p { *x*=h.powi(k as i32); }
        }
        if !j.iter().flatten().all(|x|x.is_finite()){return Err(StepError::Malformed);}
        Ok(j)
    }
}

impl StepFile {
    /// Exact original NURBS support with monotone polynomial trim arcs.
    /// Explicit face orientation and separated holes; no refitting or healing.
    pub fn curved_nurbs_face(&self,id:u64)->R<CurvedNurbsFace>{
        let a=self.simple(id,"ADVANCED_FACE",4)?;
        let support_id=reference(&a[2])?;
        let surface=self.surface(support_id)?;
        let same_sense=flag(&a[3])?;
        let bounds=list(&a[1])?;
        if !(1..=17).contains(&bounds.len()){return Err(StepError::Limit);}
        let (u,v)=surface.axes();
        let domains=[u.domain(),v.domain()];
        let mut outer=None;
        let mut holes=Vec::new();
        let mut edges=BTreeMap::new();
        for bound in bounds {
            let bid=reference(bound)?;
            let is_outer=self.get(bid)?.args("FACE_OUTER_BOUND").is_some();
            let b=self.simple(bid,if is_outer{"FACE_OUTER_BOUND"}else{"FACE_BOUND"},3)?;
            let mut oriented=self.edge_loop(reference(&b[1])?)?;
            if !(3..=64).contains(&oriented.len()){return Err(StepError::Limit);}
            if !flag(&b[2])?{
                oriented.reverse();
                for e in &mut oriented{e.orientation = !e.orientation;}
            }
            let mut arcs=Vec::new();
            for e in oriented{
                if edges.len()>=256{return Err(StepError::Limit);}
                let edge=self.edge(e.edge)?;
                let sc=self.surface_curve(edge.geometry)?;
                let mut pc=None;
                for &pid in sc.pcurve_ids(){
                    let p=self.pcurve(pid)?;
                    if p.support_id()==support_id{pc=Some(p);}
                }
                let p=pc.ok_or(StepError::UnsupportedEntity(edge.geometry))?;
                let c=p.curve();
                if !polynomial_arc(c){return Err(StepError::UnsupportedEntity(p.curve_id()));}
                let c=if edge.same_sense==e.orientation{c.clone()}else{c.reversed_bezier()?};
                if edges.insert(e.edge,c.clone()).is_some(){return Err(StepError::Malformed);}
                arcs.push(c);
            }
            let sign=signed_area(&arcs,domains)?;
            if (sign>0.0)!=(is_outer==same_sense){return Err(StepError::Malformed);}
            let loop_=MonotoneTrimLoop::new(domains,arcs)?;
            if is_outer{
                if outer.replace(loop_).is_some(){return Err(StepError::Malformed);}
            }else{
                holes.push(loop_);
            }
        }
        let domain=MonotoneTrimRegion::new(outer.ok_or(StepError::Malformed)?,holes)?;
        Ok(CurvedNurbsFace{id,support_id,same_sense,surface,domain,edges})
    }
}
