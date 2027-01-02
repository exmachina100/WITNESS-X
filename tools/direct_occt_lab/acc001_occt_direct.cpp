// Independent comparison harness for the public fixed ACC-001 fixture.
// Stock OCCT 7.8.1 supplies the actual D3 rational surface jet. The full
// differential below evaluates the same mathematical result in the native
// parameter chart using metric inverses and covariant tensor transforms.
// No Witness X implementation code or OCCT implementation source copied.
#include <Geom_BSplineSurface.hxx>
#include <Standard_Version.hxx>
#include <Standard_Failure.hxx>
#include <TColgp_Array2OfPnt.hxx>
#include <TColStd_Array2OfReal.hxx>
#include <TColStd_Array1OfReal.hxx>
#include <TColStd_Array1OfInteger.hxx>
#include <gp_Pnt.hxx>
#include <gp_Vec.hxx>
#include <array>
#include <algorithm>
#include <cmath>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>

using Vec=std::array<double,3>;
static constexpr double radius=100.0,length=200.0,weight=0x1.6a09e667f3bcdp-1;
static constexpr int samples=1024,warmups=3,trials=10;
[[noreturn]] static void fail(const char* reason) {std::fprintf(stderr,"FAIL: %s\n",reason);std::exit(2);}
static void require(bool condition,const char* reason){if(!condition)fail(reason);}
static Vec vector(const gp_Vec& v){return {v.X(),v.Y(),v.Z()};}
static Vec point(const gp_Pnt& v){return {v.X(),v.Y(),v.Z()};}
static double dot(const Vec&a,const Vec&b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
static Vec cross(const Vec&a,const Vec&b){return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};}
static double norm(const Vec&a){return std::hypot(std::hypot(a[0],a[1]),a[2]);}
static bool finite(const Vec&a){return std::isfinite(a[0])&&std::isfinite(a[1])&&std::isfinite(a[2]);}
struct Jet{
    Vec p;
    Vec first[2];
    Vec second[2][2];
    Vec third[2][2][2];
};
struct Diff{
    Vec normal;
    double principal[2],mean,gaussian,gradient_norm;
    double shape[3][3],gradient[3][3][3];
};
static Handle(Geom_BSplineSurface) fixture(){
    TColgp_Array2OfPnt poles(1,3,1,2);
    TColStd_Array2OfReal weights(1,3,1,2);
    const double xy[3][2]={{radius,0.0},{radius,radius},{0.0,radius}};
    for(int v=1;v<=2;++v)for(int u=1;u<=3;++u){
        poles.SetValue(u,v,gp_Pnt(xy[u-1][0],xy[u-1][1],length*(v-1)));
        weights.SetValue(u,v,u==2?weight:1.0);
    }
    TColStd_Array1OfReal uk(1,2),vk(1,2);
    TColStd_Array1OfInteger um(1,2),vm(1,2);
    for(int i=1;i<=2;++i){uk.SetValue(i,double(i-1));vk.SetValue(i,double(i-1));um.SetValue(i,3);vm.SetValue(i,2);}
    Handle(Geom_BSplineSurface) s=new Geom_BSplineSurface(poles,weights,uk,vk,um,vm,2,1,false,false);
    require(s->UDegree()==2&&s->VDegree()==1&&s->NbUPoles()==3&&s->NbVPoles()==2,"basis");
    double u0,u1,v0,v1;s->Bounds(u0,u1,v0,v1);
    require(u0==0.0&&u1==1.0&&v0==0.0&&v1==1.0,"native domain");
    for(int v=1;v<=2;++v)for(int u=1;u<=3;++u){
        const gp_Pnt p=s->Pole(u,v);
        require(p.X()==xy[u-1][0]&&p.Y()==xy[u-1][1]&&p.Z()==length*(v-1)&&s->Weight(u,v)==(u==2?weight:1.0),"exact poles/weights");
    }
    for(int i=1;i<=2;++i)require(s->UKnot(i)==double(i-1)&&s->VKnot(i)==double(i-1)&&s->UMultiplicity(i)==3&&s->VMultiplicity(i)==2,"exact knots/multiplicity");
    return s;
}
static Jet jet(const Handle(Geom_BSplineSurface)&s,double u,double v){
    gp_Pnt p;
    gp_Vec du,dv,duu,dvv,duv,duuu,dvvv,duuv,duvv;
    s->D3(u,v,p,du,dv,duu,dvv,duv,duuu,dvvv,duuv,duvv);
    const Vec d3[4]={vector(duuu),vector(duuv),vector(duvv),vector(dvvv)};
    Jet j{};
    j.p=point(p);j.first[0]=vector(du);j.first[1]=vector(dv);
    j.second[0][0]=vector(duu);j.second[0][1]=j.second[1][0]=vector(duv);j.second[1][1]=vector(dvv);
    for(int i=0;i<2;++i)for(int k=0;k<2;++k)for(int m=0;m<2;++m)j.third[i][k][m]=d3[i+k+m];
    require(finite(j.p)&&finite(j.first[0])&&finite(j.first[1])&&finite(j.second[0][0])&&finite(j.second[0][1])&&finite(j.second[1][1]),"finite D0-2");
    for(const Vec& a:d3)require(finite(a),"finite D3");
    return j;
}
static Diff differential(const Jet& j){
    // Coordinate-chart formulation: first metric, second fundamental form,
    // Christoffel connection, covariant derivative of second fundamental
    // form, then transform into physical orthonormal ambient coordinates.
    const double E=dot(j.first[0],j.first[0]),F=dot(j.first[0],j.first[1]),G=dot(j.first[1],j.first[1]);
    const Vec n0=cross(j.first[0],j.first[1]);
    const double area=norm(n0),det=area*area;
    require(std::isfinite(area)&&area>0.0&&area/(std::sqrt(E)*std::sqrt(G))>=1e-10,"regularity");
    const double inverse[2][2]={{G/det,-F/det},{-F/det,E/det}};
    Diff d{};
    for(int k=0;k<3;++k)d.normal[k]=n0[k]/area;
    double b[2][2]={},gamma[2][2][2]={},cov[2][2][2]={};
    Vec dual[2]={};
    for(int i=0;i<2;++i){
        for(int a=0;a<3;++a)for(int j0=0;j0<2;++j0)dual[i][a]+=inverse[i][j0]*j.first[j0][a];
        for(int k=0;k<2;++k)b[i][k]=dot(d.normal,j.second[i][k]);
    }
    for(int i=0;i<2;++i)for(int k=0;k<2;++k)for(int l=0;l<2;++l)gamma[i][k][l]=dot(dual[l],j.second[i][k]);
    for(int i=0;i<2;++i)for(int k=0;k<2;++k)for(int m=0;m<2;++m){
        double value=dot(d.normal,j.third[i][k][m]);
        for(int l=0;l<2;++l)value-=gamma[i][k][l]*b[l][m]+gamma[i][m][l]*b[k][l]+gamma[k][m][l]*b[i][l];
        cov[i][k][m]=value;
    }
    for(int a=0;a<3;++a)for(int c=0;c<3;++c){
        for(int i=0;i<2;++i)for(int k=0;k<2;++k)d.shape[a][c]+=b[i][k]*dual[i][a]*dual[k][c];
        for(int e=0;e<3;++e){
            for(int i=0;i<2;++i)for(int k=0;k<2;++k)for(int m=0;m<2;++m)d.gradient[a][c][e]+=cov[i][k][m]*dual[i][a]*dual[k][c]*dual[m][e];
            d.gradient_norm=std::hypot(d.gradient_norm,d.gradient[a][c][e]);
            require(std::isfinite(d.gradient[a][c][e]),"finite covariant tensor");
        }
        require(std::isfinite(d.shape[a][c]),"finite shape operator");
    }
    d.mean=0.5*(inverse[0][0]*b[0][0]+inverse[0][1]*b[1][0]+inverse[1][0]*b[0][1]+inverse[1][1]*b[1][1]);
    d.gaussian=(b[0][0]*b[1][1]-b[0][1]*b[1][0])/det;
    const double spread=d.mean*d.mean-d.gaussian;
    require(spread>=0.0&&std::isfinite(spread),"principal discriminant");
    const double root=std::sqrt(spread);d.principal[0]=d.mean-root;d.principal[1]=d.mean+root;
    require(std::isfinite(d.principal[0])&&std::isfinite(d.principal[1])&&std::isfinite(d.mean)&&std::isfinite(d.gaussian)&&std::isfinite(d.gradient_norm),"finite differential");
    return d;
}
static void escape(const Diff&d){asm volatile("" : : "g"(&d) : "memory");}
int main(int argc,char**argv){
    try{
        const bool proof=argc==2&&std::strcmp(argv[1],"--verify-full-differential")==0;
        require(argc==1||proof,"unknown args");
        const auto s=fixture();
        double radial=0.0,axial=0.0,tangent=0.0,curvature=0.0;
        double normal_error=0.0,shape_error=0.0,gradient_error=0.0,mean_error=0.0,gaussian_error=0.0;
        std::array<double,trials> times{};
        const int count=proof?1:trials+warmups;
        for(int trial=0;trial<count;++trial){
            const auto start=std::chrono::steady_clock::now();
            for(int i=0;i<samples;++i){
                const double u=(i%32)/31.0,v=(i/32)/31.0;
                const Jet j=jet(s,u,v);
                radial=std::max(radial,std::abs(std::hypot(j.p[0],j.p[1])-radius));
                axial=std::max(axial,std::abs(j.p[2]-length*v));
                tangent=std::max(tangent,std::abs(j.p[0]*j.first[0][0]+j.p[1]*j.first[0][1]));
                const Diff d=differential(j);
                const double k0=std::abs(d.principal[0]),k1=std::abs(d.principal[1]);
                curvature=std::max(curvature,std::min(k0,k1));
                curvature=std::max(curvature,std::abs(std::max(k0,k1)-1.0/radius));
                if(proof){
                    const Vec expected_normal={j.p[0]/radius,j.p[1]/radius,0.0};
                    const Vec angular={-j.p[1]/radius,j.p[0]/radius,0.0};
                    for(int a=0;a<3;++a){
                        normal_error=std::max(normal_error,std::abs(d.normal[a]-expected_normal[a]));
                        for(int b0=0;b0<3;++b0)shape_error=std::max(shape_error,std::abs(d.shape[a][b0]+angular[a]*angular[b0]/radius));
                    }
                    gradient_error=std::max(gradient_error,d.gradient_norm);
                    mean_error=std::max(mean_error,std::abs(d.mean+0.5/radius));
                    gaussian_error=std::max(gaussian_error,std::abs(d.gaussian));
                }
                escape(d);
            }
            if(!proof&&trial>=warmups)times[trial-warmups]=std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-start).count();
        }
        require(radial<=1e-8&&axial<=1e-8&&tangent<=1e-8&&curvature<=1e-8,"fixed ACC correctness");
        if(proof){
            require(normal_error<=1e-8&&shape_error<=1e-8&&gradient_error<=1e-8&&mean_error<=1e-8&&gaussian_error<=1e-8,"full differential analytic correctness");
            std::printf("verification=full_D3_differential_analytic count=%d normal_error=%.12e shape_error=%.12e gradient_error=%.12e mean_error=%.12e gaussian_error=%.12e\n",samples,normal_error,shape_error,gradient_error,mean_error,gaussian_error);
            return 0;
        }
        std::sort(times.begin(),times.end());
        std::printf("fixture=WX-K100-ACC-001 radius_mm=100 length_mm=200\n");
        std::printf("kernel=OCCT-%s-direct status=pass samples_per_trial=%d warmups=%d trials=%d\n",OCC_VERSION_COMPLETE,samples,warmups,trials);
        std::printf("radial_mm=%.12e axial_mm=%.12e tangency_mm2=%.12e curvature_inv_mm=%.12e\n",radial,axial,tangent,curvature);
        std::printf("median_ms=%.6f p95_ms=%.6f min_ms=%.6f max_ms=%.6f\n",(times[4]+times[5])*0.5,times[9],times[0],times[9]);
        std::printf("timed_operation=jet_plus_differential_plus_validation direct_occt_D3=true independently_derived_full_differential=true\n");
    }catch(const Standard_Failure&f){std::fprintf(stderr,"OCCT_FAILURE: %s\n",f.GetMessageString());return 2;}
}
