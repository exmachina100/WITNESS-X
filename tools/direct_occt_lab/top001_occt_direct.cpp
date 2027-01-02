// Public frozen TOP-001 exact original rational UV pcurves.
// Compare actual stock rational-intersection classifier; do not use the
// polygon-discretizing FClass2d alternative. Setup builds a real OCCT face
// and is reported separately as a non-matched B-rep admission diagnostic.
#include <Geom2d_BSplineCurve.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Standard_Failure.hxx>
#include <Standard_Version.hxx>
#include <TColgp_Array1OfPnt2d.hxx>
#include <TColgp_Array2OfPnt.hxx>
#include <TColStd_Array1OfReal.hxx>
#include <TColStd_Array1OfInteger.hxx>
#include <TColStd_Array2OfReal.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepLib.hxx>
#include <BRepAdaptor_Curve2d.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepClass_FaceClassifier.hxx>
#include <BRepClass_FaceExplorer.hxx>
#include <TopExp.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Wire.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Edge.hxx>
#include <gp_Pnt2d.hxx>
#include <array>
#include <vector>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>

static constexpr double cx=.25,cy=.5625,r=.0625,w=0x1.6a09e667f3bcdp-1,uv_tol=1e-10,gap=1e-7;
static constexpr int samples=4096,trials=10,warm=3;
using XY=std::array<double,2>;
static const XY outer[8]={{.125,.125},{.875,.125},{.875,.875},{.625,.875},{.625,.375},{.375,.375},{.375,.875},{.125,.875}};
static const XY dirs[4]={{1.,0.},{0.,1.},{-1.,0.},{0.,-1.}};
[[noreturn]] static void fail(const char*why){std::fprintf(stderr,"FAIL: %s\n",why);std::exit(2);}
static void require(bool v,const char*why){if(!v)fail(why);}
static XY circle(const XY&d){return{cx+r*d[0],cy+r*d[1]};}
static Handle(Geom2d_BSplineCurve) curve(const std::vector<XY>&p,const std::vector<double>&ws,int degree){
    const int n=int(p.size());TColgp_Array1OfPnt2d poles(1,n);TColStd_Array1OfReal weights(1,n),knots(1,2);TColStd_Array1OfInteger mult(1,2);
    for(int i=1;i<=n;++i){poles.SetValue(i,gp_Pnt2d(p[i-1][0],p[i-1][1]));weights.SetValue(i,ws[i-1]);}
    for(int i=1;i<=2;++i){knots.SetValue(i,double(i-1));mult.SetValue(i,degree+1);}
    return new Geom2d_BSplineCurve(poles,weights,knots,mult,degree,false);
}
static std::vector<double> signature(const Handle(Geom2d_BSplineCurve)&c){
    require(!c.IsNull(),"actual native pcurve");
    std::vector<double> v={double(c->Degree()),double(c->NbPoles()),double(c->NbKnots()),double(c->IsPeriodic())};
    for(int i=1;i<=c->NbPoles();++i){const gp_Pnt2d p=c->Pole(i);v.insert(v.end(),{p.X(),p.Y(),c->Weight(i)});}
    for(int i=1;i<=c->NbKnots();++i)v.insert(v.end(),{c->Knot(i),double(c->Multiplicity(i))});
    return v;
}
static Handle(Geom_BSplineSurface) support(){
    TColgp_Array2OfPnt p(1,2,1,2);TColStd_Array2OfReal weights(1,2,1,2);
    for(int v=1;v<=2;++v)for(int u=1;u<=2;++u){p.SetValue(u,v,gp_Pnt(u-1,v-1,0.));weights.SetValue(u,v,1.);}
    TColStd_Array1OfReal knots(1,2);TColStd_Array1OfInteger mult(1,2);for(int i=1;i<=2;++i){knots.SetValue(i,i-1);mult.SetValue(i,2);}
    return new Geom_BSplineSurface(p,weights,knots,knots,mult,mult,1,1,false,false);
}
static void check_support(const Handle(Geom_BSplineSurface)&s){
    require(!s.IsNull()&&s->UDegree()==1&&s->VDegree()==1&&s->NbUPoles()==2&&s->NbVPoles()==2&&s->NbUKnots()==2&&s->NbVKnots()==2,"exact affine support profile");
    for(int v=1;v<=2;++v)for(int u=1;u<=2;++u){auto p=s->Pole(u,v);require(p.X()==u-1&&p.Y()==v-1&&p.Z()==0.&&s->Weight(u,v)==1.,"exact affine support poles");}
    for(int i=1;i<=2;++i)require(s->UKnot(i)==i-1&&s->VKnot(i)==i-1&&s->UMultiplicity(i)==2&&s->VMultiplicity(i)==2,"exact support knots");
}
static TopoDS_Wire wire(const Handle(Geom_BSplineSurface)&s,const std::vector<Handle(Geom2d_BSplineCurve)>&curves){
    BRepBuilderAPI_MakeWire builder;
    for(const auto&c:curves){BRepBuilderAPI_MakeEdge edge(c,s,0.,1.);require(edge.IsDone(),"pcurve edge");builder.Add(edge.Edge());}
    require(builder.IsDone(),"wire");return builder.Wire();
}
static TopoDS_Face fixture(){
    const auto s=support();check_support(s);
    std::vector<Handle(Geom2d_BSplineCurve)> o,h;
    for(int i=0;i<8;++i)o.push_back(curve({outer[i],outer[(i+1)%8]},{1.,1.},1));
    for(int i=0;i<4;++i){auto a=dirs[i],b=dirs[(i+1)%4];h.push_back(curve({circle(a),circle({a[0]+b[0],a[1]+b[1]}),circle(b)},{1.,w,1.},2));}
    std::vector<std::vector<double>> original,actual;
    for(const auto&c:o)original.push_back(signature(c));for(const auto&c:h)original.push_back(signature(c));
    const auto exterior=wire(s,o),hole=wire(s,h);
    BRepBuilderAPI_MakeFace mf(s,exterior,true);require(mf.IsDone(),"outer face");
    mf.Add(TopoDS::Wire(hole.Reversed()));require(mf.IsDone(),"face hole");
    auto f=mf.Face();require(!f.IsNull(),"face exists");
    require(BRepLib::BuildCurves3d(f,gap),"actual 3d curve conversion");
    BRepLib::SameParameter(f,gap,false);
    require(BRepCheck_Analyzer(f,true,false,false).IsValid()&&BRepCheck_Analyzer(f,true,false,true).IsValid(),"stock normal/exact BRepCheck");
    check_support(BRepAdaptor_Surface(f,false).BSpline());
    TopTools_IndexedMapOfShape edges,faces,wires,vertices;
    TopExp::MapShapes(f,TopAbs_EDGE,edges);TopExp::MapShapes(f,TopAbs_FACE,faces);TopExp::MapShapes(f,TopAbs_WIRE,wires);TopExp::MapShapes(f,TopAbs_VERTEX,vertices);
    require(faces.Extent()==1&&wires.Extent()==2&&edges.Extent()==12&&vertices.Extent()==12,"actual topology 1F2W12E12V");
    for(int i=1;i<=edges.Extent();++i)actual.push_back(signature(BRepAdaptor_Curve2d(TopoDS::Edge(edges.FindKey(i)),f).BSpline()));
    std::sort(original.begin(),original.end());std::sort(actual.begin(),actual.end());
    require(original==actual,"all original twelve rational/polynomial pcurve signatures exactly retained");
    return f;
}
static TopAbs_State expected(const XY&p){
    const double x=p[0],y=p[1];
    const bool inside=x>=.125&&x<.875&&y>=.125&&y<.875;
    const bool notch=x>=.375&&x<.625&&y>.375;
    const bool hole=std::hypot(x-cx,y-cy)<r;
    return inside&&!notch&&!hole?TopAbs_IN:TopAbs_OUT;
}
static TopAbs_State classification(BRepClass_FaceExplorer&explorer,const XY&p){
    const BRepClass_FaceClassifier classifier(explorer,gp_Pnt2d(p[0],p[1]),uv_tol);
    return classifier.State();
}
int main(int argc,char**argv){
    try{
        const bool verify=argc==2&&std::strcmp(argv[1],"--verify-stock-route-parity")==0;
        require(argc==1||verify,"unknown input");
        const int n=verify?1:warm+trials;
        std::array<double,trials> setup{},query{};
        int inside=0;
        for(int trial=0;trial<n;++trial){
            auto begin=std::chrono::steady_clock::now();
            const auto f=fixture();
            BRepClass_FaceExplorer explorer(f);explorer.SetMaxTolerance(.1);explorer.SetUseBndBox(true);
            const double admission=std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-begin).count();
            begin=std::chrono::steady_clock::now();inside=0;
            for(int i=0;i<samples;++i){
                const XY p={(i%64)/64.+1./128.,(i/64)/64.+1./128.};
                const auto actual=classification(explorer,p);
                require(actual==expected(p),"original grid classifier");
                inside+=actual==TopAbs_IN;
                if(verify){const BRepClass_FaceClassifier baseline(f,gp_Pnt2d(p[0],p[1]),uv_tol);require(actual==baseline.State(),"prepared route matches original stock constructor");}
            }
            const double elapsed=std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-begin).count();
            require(inside==1740,"exact inside count");
            for(const auto&d:dirs){const auto p=circle(d);require(classification(explorer,p)==TopAbs_ON,"exact circle cardinal boundary");if(verify){const BRepClass_FaceClassifier baseline(f,gp_Pnt2d(p[0],p[1]),uv_tol);require(baseline.State()==TopAbs_ON,"stock constructor cardinal");}}
            if(!verify&&trial>=warm){setup[trial-warm]=admission;query[trial-warm]=elapsed;}
        }
        if(verify){std::printf("verification=exact_prepared_box_stock_vs_default_classifier grid=%d inside=%d cardinal=4 pcurves=12 faces=1 wires=2 vertices=12 mismatches=0\n",samples,inside);return 0;}
        std::sort(setup.begin(),setup.end());std::sort(query.begin(),query.end());
        std::printf("fixture=WX-K100-TOP-001 status=pass samples_per_trial=%d inside=%d warmups=%d trials=%d\n",samples,inside,warm,trials);
        std::printf("admission_median_ms=%.6f admission_p95_ms=%.6f\n",(setup[4]+setup[5])*.5,setup[9]);
        std::printf("classification_median_ms=%.6f classification_p95_ms=%.6f\n",(query[4]+query[5])*.5,query[9]);
        std::printf("mismatches=0 provider=OCCT-%s-direct setup_scope=full_brep_not_uv_admission prepared_exact_box_broadphase=true\n",OCC_VERSION_COMPLETE);
    }catch(const Standard_Failure&f){std::fprintf(stderr,"OCCT_FAIL: %s\n",f.GetMessageString());return 2;}
}
