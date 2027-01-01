#include <array>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include "Model.h"
#include "Elements/Elements.h"
#include "FELinearStaticOp.h"

namespace {
void expect(bool ok, const char* what) { if (!ok) throw std::runtime_error(what); }
void near(double a, double b,const char* what) {
    if (std::abs(a-b) <= 1e-8*(1+std::abs(b))) return;
    std::cerr << what << ": got " << a << ", expected " << b << '\n';
    throw std::runtime_error(what);
}
using Field=std::array<Displacement,4>;
Field field(double ex,double ey,double gamma,double kx,double ky,double kxy) {
    Field f; int i=0;
    for(auto xy:std::array<std::array<double,2>,4>{{{0,0},{1000,0},{1000,1000},{0,1000}}}){
        const double x=xy[0],y=xy[1];
        f[i++]=Displacement(ex*x+gamma*y,ey*y,-(kx*x*x+ky*y*y+kxy*x*y)/2,
                            -ky*y-kxy*x/2,kx*x+kxy*y/2,0);
    }
    return f;
}
template<class T> auto recover(T& e,const Field& u) {
    if constexpr(std::is_same_v<T,TriPlaneElement>) return e.stress(u[0],u[1],u[2]);
    else if constexpr(std::is_same_v<T,QuadPlaneElement>) return e.stress(u[0],u[1],u[2],u[3],0,0);
    else if constexpr(std::is_same_v<T,TriPlateElement>) return e.stress(u[0],u[1],u[2],.3,.3);
    else return e.stress(u[0],u[1],u[2],u[3],0,0);
}
template<class T> void patch(T e) {
    constexpr bool plate=std::is_same_v<T,TriPlateElement>||std::is_same_v<T,QuadPlateElement>;
    auto f=e.GetStiffnessFactors(); const auto k=e.StiffnessMatrix();
    auto identity=e; identity.SetStiffnessFactors(f);
    expect((identity.StiffnessMatrix()-k).isZero(0),"all-one K");
    for(auto x:{0.,-1.,std::numeric_limits<double>::infinity(),std::numeric_limits<double>::quiet_NaN()}) {
        f.Fxy=x;
        try { e.SetStiffnessFactors(f); } catch(const std::invalid_argument&) {continue;}
        throw std::runtime_error("invalid factor accepted");
    }
    f.Fxx=.25; f.Fyy=.64; f.Fxy=.36;
    if constexpr(plate) { f.Mxx=.49; f.Myy=.81; f.Mxy=.16; }
    auto scaled=e; scaled.SetStiffnessFactors(f);
    expect(e.GetStiffnessFactors().Fxx==1,"copy isolation");
    if constexpr(plate) {
        auto bad=f; bad.Fxx=.5; bad.Mxy=0;
        bool rejected=false;
        try { scaled.SetStiffnessFactors(bad); } catch(const std::invalid_argument&) {rejected=true;}
        expect(rejected && scaled.GetStiffnessFactors().Fxx==f.Fxx &&
               scaled.GetStiffnessFactors().Mxy==f.Mxy,"failed plate update is atomic");
    }
    const auto ks=scaled.StiffnessMatrix();
    expect(ks.isApprox(ks.transpose(),1e-12),"symmetry");
    expect(scaled.NodeLumpedMass().isApprox(e.NodeLumpedMass(),0),"mass unchanged");
    auto s=recover(scaled,field(.001,.002,.003,1e-5,2e-5,3e-5));
    constexpr double A=30000./.96,G=30000./2.4,D=A*1000/12.;
    const double sx=A*(.25*.001+.2*.4*.002), sy=A*(.2*.4*.001+.64*.002), txy=G*.36*.003;
    if constexpr(plate){
        near(s.Nx,sx*10,"Nx");near(s.Ny,sy*10,"Ny");near(s.Qxy,txy*10,"Nxy");
        near(s.Mx,D*(.49*1e-5+.2*.63*2e-5),"Mx");
        near(s.My,D*(.2*.63*1e-5+.81*2e-5),"My");
        near(s.Mxy,G*1000/12.*.16*3e-5,"Mxy");
        near(s.Qx,0,"Qx constant curvature");near(s.Qy,0,"Qy constant curvature");
        for (double r : {.25, 1e-6}) {
            const auto reduced = [&] {
                auto c = e;
                c.SetStiffnessFactors({r, r, r, r, r, r});
                return c.StiffnessMatrix();
            }();
            for (int i = 5; i < k.rows(); i += 6) {
                expect(k(i,i) > 0, "baseline drilling is positive");
                near(reduced(i,i) / k(i,i), r, "drilling follows uniformly scaled stiffness");
            }
        }
        // Drilling follows the in-plane shear factor only.
        auto shear = e, others = e;
        shear.SetStiffnessFactors({1, 1, .36, 1, 1, 1});
        others.SetStiffnessFactors({.25, .64, 1, .49, .81, .16});
        const auto kShear = shear.StiffnessMatrix(), kOthers = others.StiffnessMatrix();
        for (int i = 5; i < k.rows(); i += 6) {
            near(kShear(i,i) / k(i,i), .36, "drilling follows Fxy");
            near(kOthers(i,i) / k(i,i), 1, "drilling is independent of the other factors");
        }
        for(double r:{1.,.25}){
            auto g=e.GetStiffnessFactors();g.Fxx=g.Mxx=r;
            auto c=e; c.SetStiffnessFactors(g);
            auto z=recover(c,field(.001,0,0,1e-5,0,0));
            near(z.Nx,312.5*r,"patch Nx");near(z.Ny,62.5*std::sqrt(r),"patch Ny");
            near(z.Mx,D*1e-5*r,"patch Mx");near(z.My,D*.2e-5*std::sqrt(r),"patch My");
            std::cout<<(e.NodeNum()==3?"DKT":"DKQ")<<" r="<<r<<" Nx,Ny="<<z.Nx<<','<<z.Ny<<" Mx,My="<<z.Mx<<','<<z.My<<'\n';
        }
    } else {near(s.sigx,sx,"sigx");near(s.sigy,sy,"sigy");near(s.sigxy,txy,"sigxy");}
}
void solve(double r) {
    auto m=std::make_shared<FEModel>();
    for(auto p:std::array<std::array<double,2>,4>{{{0,0},{1000,0},{1000,1000},{0,1000}}})
        m->Nodes.emplace_back((int)m->Nodes.size(),p[0],p[1],0);
    auto& n=m->Nodes; for(auto& node:n)node.Fix.FixAll();
    for(int i:{1,2})n[i].Fix.BoundaryTypes[0]=ConstraintType::Free;
    Material mat(30000,.2);mat.id=0;m->Materials.push_back(mat);
    QuadPlateElement e(0,&n[0],&n[1],&n[2],&n[3],10,mat);
    auto f=e.GetStiffnessFactors();f.Fxx=r;e.SetStiffnessFactors(f);m->add_element(e);
    e.SetStiffnessFactors({}); // The model must retain its configured copy.
    std::vector<std::shared_ptr<LoadBase>> loads;
    for(int i:{1,2})loads.push_back(std::make_shared<NodeLoad>(i,156250,0,0));
    FELinearStaticOp op(m,loads);op.Compute();auto u=op.GetDisplacements();
    near(u[1].Dx(),1/r,"loaded right-edge ux");near(u[2].Dx(),1/r,"loaded right-edge ux");
    const std::string fn=r==1?"factors_v3.tmp":"factors_v4.tmp";
    m->Save(fn);std::ifstream in(fn);std::string header;std::getline(in,header);
    expect(header==(r==1?"FEMNET_MODEL_TEXT_V3":"FEMNET_MODEL_TEXT_V4"),"wire version");in.close();
    auto reloaded=std::make_shared<FEModel>();reloaded->Load(fn);std::remove(fn.c_str());
    expect(std::dynamic_pointer_cast<QuadPlateElement>(reloaded->Elements[0])->GetStiffnessFactors().Fxx==r,"stored factor");
    FELinearStaticOp op2(reloaded,loads);op2.Compute();near(op2.GetDisplacements()[1].Dx(),1/r,"round-trip loaded response");
    std::cout<<"F=312500 N; Fxx="<<r<<" -> ux="<<u[1].Dx()<<" mm\n";
}
void solveMixedDrilling() {
    constexpr double r = 1e-6; // Intentionally much softer than its neighbor.
    auto m = std::make_shared<FEModel>();
    for (double y : {0., 1000.})
        for (double x : {0., 1000., 2000.})
            m->Nodes.emplace_back(static_cast<int>(m->Nodes.size()), x, y, 0.);
    auto& n = m->Nodes;
    for (auto& node : n) node.Fix.FixAll();
    for (int i : {1, 2, 4, 5})
        n[i].Fix.BoundaryTypes[0] = ConstraintType::Free;
    for (auto& node : n)
        node.Fix.BoundaryTypes[5] = ConstraintType::Free;
    Material mat(30000, .2);
    mat.id = 0;
    m->Materials.push_back(mat);
    m->add_element(QuadPlateElement(0, &n[0], &n[1], &n[4], &n[3], 10, mat));
    QuadPlateElement soft(1, &n[1], &n[2], &n[5], &n[4], 10, mat);
    soft.SetStiffnessFactors({r, r, r, r, r, r});
    m->add_element(soft);
    std::vector<std::shared_ptr<LoadBase>> loads;
    for (int i : {2, 5}) loads.push_back(std::make_shared<NodeLoad>(i, 156250, 0, 0));
    FELinearStaticOp op(m, loads);
    op.Compute();
    expect(op.Computed(), "mixed stiffness with free drilling solves");
    const auto u = op.GetDisplacements();
    for (int i : {1, 4}) near(u[i].Dx(), 1, "mixed interface displacement");
    for (int i : {2, 5}) near(u[i].Dx(), 1 + 1/r, "mixed loaded edge displacement");
}
}
int main() {
    try {
        Node a(0,0,0,0),b(1,1000,0,0),c(2,1000,1000,0),d(3,0,1000,0);Material m(30000,.2,2.5e-9);
        patch(TriPlaneElement(&a,&b,&c,10,m));patch(QuadPlaneElement(&a,&b,&c,&d,10,m));
        patch(TriPlateElement(&a,&b,&c,10,m));patch(QuadPlateElement(&a,&b,&c,&d,10,m));
        solve(1);solve(.25);solveMixedDrilling();std::cout<<"PASS: stiffness factor tests\n";return 0;
    } catch(const std::exception& e) {std::cerr<<"FAIL: "<<e.what()<<'\n';return 1;}
}
