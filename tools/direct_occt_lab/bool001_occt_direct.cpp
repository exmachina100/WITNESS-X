// Source draft only: stock OCCT 7.8.1 public API; frozen BOOL-001.
// No kernel dependencies or vendor code. This source has NOT been compiled/run.
#include <BRepAdaptor_Curve.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepAlgoAPI_Common.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepAlgoAPI_Fuse.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepClass3d_SolidClassifier.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepTools_WireExplorer.hxx>
#include <BRep_Tool.hxx>
#include <GeomAbs_CurveType.hxx>
#include <GeomAbs_SurfaceType.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopTools_ListOfShape.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shell.hxx>
#include <TopoDS_Solid.hxx>
#include <TopoDS_Vertex.hxx>
#include <TopoDS_Wire.hxx>
#include <gp_Pnt.hxx>
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>
#include <vector>

namespace {
using I=long long;
using Point=std::array<I,3>;
using Edge=std::pair<Point,Point>;
struct Use {int face; bool forward; int edge_id;};
using Adjacency=std::map<int,std::vector<int>>;
void check(bool b,const char* why) {
    if(!b) throw std::runtime_error(why);
}
Point lattice(const TopoDS_Vertex& v) {
    const gp_Pnt p=BRep_Tool::Pnt(v);
    Point a{}; const double xyz[3]={p.X(),p.Y(),p.Z()};
    for(int k=0;k<3;++k) {
        // This exact fixed fixture lies in [0,255] mm; bound every integer
        // before conversion and all subsequent exact integer arithmetic.
        check(std::isfinite(xyz[k])&&xyz[k]>=0&&xyz[k]<=255&&std::floor(xyz[k])==xyz[k],
              "vertex not on exact original integer lattice");
        a[k]=static_cast<I>(xyz[k]);
    }
    return a;
}
std::vector<TopoDS_Shape> shapes(const TopoDS_Shape& parent, TopAbs_ShapeEnum kind) {
    std::vector<TopoDS_Shape> out;
    for(TopExp_Explorer e(parent,kind);e.More();e.Next()) out.push_back(e.Current());
    return out;
}
bool connected(const Adjacency& graph) {
    if(graph.empty()) return false;
    std::set<int> seen;
    std::vector<int> todo{graph.begin()->first};
    while(!todo.empty()) {
        int f=todo.back();todo.pop_back();
        if(seen.insert(f).second) {
            auto it=graph.find(f);check(it!=graph.end(),"unregistered graph face");
            todo.insert(todo.end(),it->second.begin(),it->second.end());
        }
    }
    return seen.size()==graph.size();
}
struct Measure {I area2=0,volume2=0;};
Measure inspect_shell(const TopoDS_Shell& shell) {
    check(BRep_Tool::IsClosed(shell),"open shell");
    TopTools_IndexedMapOfShape edge_ids,vertex_ids;
    TopExp::MapShapes(shell,TopAbs_EDGE,edge_ids);
    TopExp::MapShapes(shell,TopAbs_VERTEX,vertex_ids);
    std::map<Edge,std::vector<Use>> uses;
    std::map<Point,int> vertex_identity;
    Adjacency faces;
    Measure m;
    int number=0;
    for(const auto& rawface:shapes(shell,TopAbs_FACE)) {
        const auto face=TopoDS::Face(rawface);
        check(BRepAdaptor_Surface(face).GetType()==GeomAbs_Plane,"non-planar face");
        check(face.Orientation()==TopAbs_FORWARD||face.Orientation()==TopAbs_REVERSED,"invalid face orientation");
        const int id=++number; faces[id];
        std::vector<Point> face_points;
        Point oriented_area2{};
        for(const auto& rawwire:shapes(face,TopAbs_WIRE)) {
            const auto wire=TopoDS::Wire(rawwire);
            check(BRep_Tool::IsClosed(wire),"open face wire");
            std::vector<Point> points; std::vector<int> edgeids;
            for(BRepTools_WireExplorer walk(wire,face);walk.More();walk.Next()) {
                const auto edge=walk.Current();
                check(BRepAdaptor_Curve(edge).GetType()==GeomAbs_Line,"nonlinear edge");
                Point a=lattice(walk.CurrentVertex());
                const int vi=vertex_ids.FindIndex(walk.CurrentVertex());
                const int ei=edge_ids.FindIndex(edge);
                check(vi>0&&ei>0,"missing indexed edge/vertex");
                auto v=vertex_identity.emplace(a,vi);
                check(v.second||v.first->second==vi,"coincident distinct topological vertices");
                points.push_back(a);edgeids.push_back(ei);
            }
            check(points.size()==shapes(wire,TopAbs_EDGE).size()&&points.size()>=3,
                  "wire walk failed to cover all edges");
            face_points.insert(face_points.end(),points.begin(),points.end());
            for(std::size_t i=0;i<points.size();++i) {
                Point a=points[i],b=points[(i+1)%points.size()];
                check(int(a[0]!=b[0])+int(a[1]!=b[1])+int(a[2]!=b[2])==1,"not a nonzero axial edge");
                const bool fw=a<b;
                uses[fw?Edge{a,b}:Edge{b,a}].push_back({id,fw,edgeids[i]});
                oriented_area2[0]+=a[1]*b[2]-a[2]*b[1];
                oriented_area2[1]+=a[2]*b[0]-a[0]*b[2];
                oriented_area2[2]+=a[0]*b[1]-a[1]*b[0];
            }
        }
        check(!face_points.empty(),"empty face");
        int axis=-1;
        for(int k=0;k<3;++k) if(oriented_area2[k]!=0) {
            check(axis==-1,"non-axial oriented area"); axis=k;
        }
        check(axis>=0,"zero-area face");
        const I c=face_points.front()[axis];
        for(Point p:face_points) check(p[axis]==c,"vertices not planar");
        m.area2+=std::llabs(oriented_area2[axis]);
        // Exact divergence with F=(x,0,0), using oriented polygon area.
        if(axis==0) m.volume2+=c*oriented_area2[0];
    }
    std::map<Point,Adjacency> links;
    std::set<int> actual_edge_ids;
    for(const auto& item:uses) {
        const Edge& e=item.first;const auto& u=item.second;
        check(u.size()==2&&u[0].forward!=u[1].forward&&u[0].face!=u[1].face&&u[0].edge_id==u[1].edge_id,
              "nonmanifold, duplicate, or inconsistent directed edge");
        check(actual_edge_ids.insert(u[0].edge_id).second,"one edge ID has multiple geometric supports");
        faces[u[0].face].push_back(u[1].face);faces[u[1].face].push_back(u[0].face);
        for(Point p:{e.first,e.second}) {
            links[p][u[0].face].push_back(u[1].face);
            links[p][u[1].face].push_back(u[0].face);
        }
    }
    check(actual_edge_ids.size()==std::size_t(edge_ids.Extent())&&vertex_identity.size()==std::size_t(vertex_ids.Extent()),
          "incomplete boundary inventory");
    check(connected(faces),"disconnected shell");
    for(const auto& item:links) {
        const Adjacency& star=item.second;
        for(const auto& f:star) check(f.second.size()==2,"vertex link not cyclic");
        check(connected(star),"vertex link disconnected");
    }
    check(m.volume2!=0,"zero signed shell volume");
    return m;
}
void inspect(const TopoDS_Shape& shape,int volume,int area,int shell_count,
             int shift,bool classify,TopAbs_State expected) {
    check(!shape.IsNull()&&BRepCheck_Analyzer(shape,true).IsValid(),"invalid stock B-rep");
    const auto solids=shapes(shape,TopAbs_SOLID);
    check(solids.size()==1,"expected one material body");
    const auto solid=TopoDS::Solid(solids.front());
    const auto shells=shapes(solid,TopAbs_SHELL);
    check(shells.size()==std::size_t(shell_count),"shell count mismatch");
    I vol2=0,area2=0;int positive=0,negative=0;
    for(const auto& raw:shells) {
        const Measure m=inspect_shell(TopoDS::Shell(raw));
        vol2+=m.volume2;area2+=m.area2;positive+=m.volume2>0;negative+=m.volume2<0;
        if(shell_count==2) check(m.volume2==54||m.volume2==-2,"incorrect cavity signed shell volume");
    }
    check(positive==1&&negative==shell_count-1,"incorrect outward/cavity orientation");
    check(vol2==2*volume&&area2==2*area,"exact volume or area mismatch");
    if(classify) {
        BRepClass3d_SolidClassifier c(solid,gp_Pnt(shift+1.5,1.5,1.5),1e-9);
        check(c.State()==expected,"point classification mismatch");
    }
}
TopoDS_Shape box(int shift,int lo,int hi) {
    BRepPrimAPI_MakeBox mk(gp_Pnt(shift+lo,lo,lo),gp_Pnt(shift+hi,hi,hi));
    TopoDS_Shape s=mk.Shape();
    const int d=hi-lo;
    // Native construction also builds and validates input cell boundaries.
    // No extra classification of operands beyond original workload.
    inspect(s,d*d*d,6*d*d,1,shift,false,TopAbs_UNKNOWN);
    return s;
}
template<class Operation>
TopoDS_Shape boolean_once(const TopoDS_Shape& a,const TopoDS_Shape& b) {
    // Avoid constructing with both operands and subsequently Build() a
    // second time. One build, no fuzzy tolerance increase or parallel.
    Operation op;TopTools_ListOfShape aa,bb;aa.Append(a);bb.Append(b);
    op.SetArguments(aa);op.SetTools(bb);
    op.SetRunParallel(false);op.SetNonDestructive(true);op.Build();
    check(op.IsDone()&&!op.HasErrors(),"stock Boolean failed");
    return op.Shape();
}
}
int main() {
    try {
        std::vector<double> times; std::array<int,4> counts{};
        for(int trial=0;trial<13;++trial) {
            const auto start=std::chrono::steady_clock::now();
            for(int i=0;i<64;++i) {
                const int shift=4*i;
                const auto a=box(shift,0,2),b=box(shift,1,3);
                inspect(boolean_once<BRepAlgoAPI_Fuse>(a,b),15,42,1,shift,true,TopAbs_IN);++counts[0];
                inspect(boolean_once<BRepAlgoAPI_Common>(a,b),1,6,1,shift,true,TopAbs_IN);++counts[1];
                inspect(boolean_once<BRepAlgoAPI_Cut>(a,b),7,24,1,shift,true,TopAbs_OUT);++counts[2];
                const auto outer=box(shift,0,3),hole=box(shift,1,2);
                inspect(boolean_once<BRepAlgoAPI_Cut>(outer,hole),26,60,2,shift,true,TopAbs_OUT);++counts[3];
            }
            double ms=std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-start).count();
            if(trial>=3) times.push_back(ms);
        }
        check(counts==std::array<int,4>{832,832,832,832},"incomplete original workload");
        check(times.size()==10,"wrong trial count");
        std::sort(times.begin(),times.end());
        std::cout<<"fixture=WX-K100-BOOL-001 status=pass boolean_operations=256 warmups=3 trials=10\n"
                 <<"volume_area_mismatches=0 topology_mismatches=0\n"
                 <<"median_ms="<<std::fixed<<std::setprecision(6)<<(times[4]+times[5])*0.5
                 <<" p95_ms="<<times.back()<<" provider=OCCT-7.8.1-direct\n"
                 <<"union_checked=832 intersection_checked=832 difference_checked=832 cavity_checked=832 classification_mismatches=0\n"
                 <<"timed_scope=boxes_boolean_exact_oriented_boundary_manifold_and_reference_checks\n";
        return 0;
    } catch (const Standard_Failure& e) {
        std::cerr<<"OCCT failure: "<<e.GetMessageString()<<"\n";return 1;
    } catch (const std::exception& e) {
        std::cerr<<"verification failure: "<<e.what()<<"\n";return 1;
    }
}
