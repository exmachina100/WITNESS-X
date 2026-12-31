use witness_x::{graph_lens::{build_graph_slab,graph_slab_boolean,EmbeddedGraphSlab,GraphLensBooleanOp},nurbs::{Axis,Surface},sewing::sew_closed_native_region_shell,shell_boolean::{boolean_shells,boolean_shells_flush,boolean_shells_regularized,ShellBooleanOptions,measure_shell},brep_boolean::NativeBooleanOperation,step::export_edited_shell_with_tolerance,trim::TrimLocation};
use std::{fmt::Write,path::Path};
fn pair(axis: usize, axes: [usize; 3]) -> (EmbeddedGraphSlab, EmbeddedGraphSlab) {
    let k = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
    let x = [0., 1., 2.];
    let sq = [0., 0., 4.];
    let make = |h: f64, dir: f64| {
        Surface::new(
            k.clone(),
            k.clone(),
            (0..3)
                .flat_map(|j| {
                    (0..3).map(move |i| {
                        let mut p = [0.; 3];
                        p[axes[0]] = x[i];
                        p[axes[1]] = x[j];
                        p[axes[2]] = h + if axis == 0 {
                            sq[j] / 8. + dir * 0.5 * (x[i] - 1.)
                        } else {
                            sq[i] / 8. + dir * 0.5 * (x[j] - 1.)
                        };
                        p
                    })
                })
                .collect(),
            vec![1.; 9],
        )
        .unwrap()
    };
    let l = make(0., 0.);
    (
        build_graph_slab(&l, &make(2., 1.), axes, 1e-8).unwrap(),
        build_graph_slab(&l, &make(2., -1.), axes, 1e-8).unwrap(),
    )
}
fn main(){
 let args:Vec<_>=std::env::args().collect();
 let axis:usize=args[1].parse().unwrap();let name=&args[2];let route=&args[3];let dir=Path::new(&args[4]);
 let axes=if axis==0{[0,1,2]}else{[2,0,1]};
 let (a,b)=pair(axis,axes);let (op,gop,v)=match name.as_str(){"union"=>(NativeBooleanOperation::Union,GraphLensBooleanOp::Union,9.),"intersection"=>(NativeBooleanOperation::Intersection,GraphLensBooleanOp::Intersection,7.),"difference"=>(NativeBooleanOperation::Difference,GraphLensBooleanOp::Difference,1.),_=>panic!()};
 const TOL:f64=1e-8;
 if route=="graph"{let r=graph_slab_boolean(&a,&b,gop,TOL);match r{Ok(res)=>println!("GRAPH_CANDIDATE axis={axis} op={name} parts={} volume={:?}",res.components.len(),res.volume_bounds_mm3),Err(e)=>println!("REFUSED axis={axis} op={name} route=graph {e:?}")};return;}
 let a1=sew_closed_native_region_shell(a.shell().faces(),TOL).unwrap();
 let b1=sew_closed_native_region_shell(b.shell().faces(),TOL).unwrap();
 assert_eq!(a1.faces(),a.shell().faces());assert_eq!(b1.faces(),b.shell().faces());
 assert_eq!(a1.edges(),a.shell().edges());assert_eq!(b1.edges(),b.shell().edges());
 let before=(a1.clone(),b1.clone());
 let (va,vb)=(measure_shell(&a1).unwrap().volume_mm3,measure_shell(&b1).unwrap().volume_mm3);
 assert!((va-8.).abs()<8e-9&&(vb-8.).abs()<8e-9);
 let mut options=ShellBooleanOptions::default();options.tolerance_mm=TOL;options.intersection.trace.curves.tolerance_mm=TOL;
 println!("INPUT axis={axis} op={name} route={route} exact original 6F/12E/8V; volume_a={va:.17e} volume_b={vb:.17e} tol_mm={TOL} curves_mm={} no crossing hint",options.intersection.trace.curves.tolerance_mm);
 let result=match route.as_str(){"flush"=>boolean_shells_flush(&a1,&b1,op,options),"strict"=>boolean_shells(&a1,&b1,op,options),"regularized"=>boolean_shells_regularized(&a1,&b1,op,options),_=>panic!()};
 assert_eq!(before,(a1,b1));
 match result{
 Err(e)=>{let s=format!("{e:?}");println!("REFUSED axis={axis} op={name} route={route} {}",s.chars().take(1800).collect::<String>());std::fs::write(dir.join(format!("axis{axis}-{name}-{route}-refusal.txt")),s).unwrap();},
 Ok(r)=>{
 let vm=r.measure().volume_mm3;
 println!("RETURNED axis={axis} op={name} route={route} shells={} volume_mm3={vm:.17e} exact={v:.17e}",r.shells().len());
 assert_eq!(r.shells().len(),1,"must be one closed positive body");assert!((vm-v).abs()<=v*1e-9,"analytic volume gate failed");
 let shell=&r.shells()[0];assert_eq!((shell.genus(),shell.euler_characteristic()),(0,2));
 let maxlift=shell.edges().iter().map(|e|e.evidence.lift_gap_bound_mm).fold(0f64,f64::max);assert!(maxlift<=TOL);
 println!("SHELL {}F/{}E/{}V max_lift_bound={maxlift:.17e}",shell.faces().len(),shell.edges().len(),shell.vertex_count());
 let output=export_edited_shell_with_tolerance(shell,TOL);
 match output{Err(e)=>println!("EXPORT_REFUSED axis={axis} op={name} route={route} {e:?}"),Ok(ex)=>{
 let file=format!("axis{axis}-{name}.stp");std::fs::write(dir.join(&file),ex.text).unwrap();
 let mut data=String::from("file,face,station,x,y,z\n");
 for f in shell.faces(){
 let face=f.region.surface();let [u0,u1]=face.axes().0.domain();let [v0,v1]=face.axes().1.domain();let mut count=0;
 for i in 0..7{for j in 0..7{let uv=[u0+(u1-u0)*(i as f64+0.37)/7.,v0+(v1-v0)*(j as f64+0.61)/7.];if f.region.classify(uv).unwrap()!=TrimLocation::Inside{continue;}let p=f.region.jet(uv).unwrap()[0][0];writeln!(data,"{file},{},{count},{:.17e},{:.17e},{:.17e}",f.id,p[0],p[1],p[2]).unwrap();count+=1;}}
 assert!(count>=8,"too few original native face stations");
 }
 std::fs::write(dir.join(format!("axis{axis}-{name}-samples.csv")),data).unwrap();
 println!("AWAIT_INDEPENDENT_PHYSICAL_VALIDATION {file}");
 }}
 }
 }
}
