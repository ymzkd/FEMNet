// 形状感度(src/sensitivity、実験的機能)の検証テスト
//   1) 要素: ひずみエネルギー・慣性力・面荷重の勾配を、要素の剛性行列と節点荷重の差分と比較する
//      (三角形、平らな四角形、反った四角形。座標軸の回転 β と、膜・曲げ・重量で異なる厚さを含む)
//   2) モデル: 曲面シェル(三角形・四角形、自重+圧力+面荷重+節点荷重、支点ばね)の全節点XYZの感度を、
//      再解析による差分と比較する
//   3) 対応しない要素・荷重・剛床を含むモデルで例外になる
// ドリリング剛性 k_θ は定数とみなして微分しない仕様なので、差分側から k_θ の変化の分を除いて比較する。
#include <cmath>
#include <functional>
#include <iostream>
#include <memory>
#include <random>
#include <string>
#include <vector>

#include "Model.h"
#include "Elements/Elements.h"
#include "LoadComponent.h"
#include "FELinearStaticOp.h"
#include "PlateSensitivity.h"
#include "ShapeSensitivity.h"

namespace
{
int g_failed = 0;
std::mt19937 g_rng(20261229);

using Loads = std::vector<std::shared_ptr<LoadBase>>;

double Uniform(double a, double b) { return std::uniform_real_distribution<double>(a, b)(g_rng); }

void Check(bool cond, const std::string &what)
{
    std::cout << (cond ? "  [OK]   " : "  [FAIL] ") << what << std::endl;
    if (!cond)
        g_failed++;
}

void CheckError(double err, double tol, const std::string &what)
{
    std::cout << (err <= tol ? "  [OK]   " : "  [FAIL] ") << what << " : rel.err=" << err << std::endl;
    if (!(err <= tol))
        g_failed++;
}

template <class F>
bool Throws(F f)
{
    try
    {
        f();
    }
    catch (const std::exception &)
    {
        return true;
    }
    return false;
}

// 4次精度の中心差分
double Difference(const std::function<double(double)> &f, double h)
{
    return (8.0 * (f(h) - f(-h)) - (f(2 * h) - f(-2 * h))) / (12.0 * h);
}

// 要素の法線まわりの回転どうしの剛性 k_θ(現在の実装は全節点で共通の値)と、その回転の2乗和
double DrillStiffness(const Eigen::MatrixXd &K, const Plane &plane)
{
    const Eigen::Vector3d ez = plane.ez.toEigen();
    return ez.dot(K.block<3, 3>(3, 3) * ez);
}

double DrillSquare(const Eigen::VectorXd &u, const Plane &plane)
{
    const Eigen::Vector3d ez = plane.ez.toEigen();
    double sum = 0.0;
    for (int i = 0; i < u.size() / 6; i++)
        sum += std::pow(ez.dot(u.segment<3>(6 * i + 3)), 2);
    return sum;
}

double Work(const std::vector<NodeLoadData> &loads, const Eigen::VectorXd &u)
{
    double w = 0.0;
    for (const NodeLoadData &l : loads)
        for (int j = 0; j < 6; j++)
            w += l.loads[j] * u(6 * l.id + j);
    return w;
}

// ---- 要素 ----

template <int N>
struct ElementCase;

template <>
struct ElementCase<3>
{
    using Element = TriPlateElement;
    static Element Make(std::vector<Node> &n, Thickness t, Material mat, double beta)
    {
        return Element(&n[0], &n[1], &n[2], t, mat, beta);
    }
};

template <>
struct ElementCase<4>
{
    using Element = QuadPlateElement;
    static Element Make(std::vector<Node> &n, Thickness t, Material mat, double beta)
    {
        return Element(&n[0], &n[1], &n[2], &n[3], t, mat, beta);
    }
};

template <int N>
std::vector<Node> RandomNodes(double warp)
{
    const double base[4][2] = {{-1, -1}, {1, -1}, {1, 1}, {-1, 1}};
    const Eigen::Matrix3d R = Eigen::AngleAxisd(Uniform(-3, 3), Eigen::Vector3d(Uniform(-1, 1), Uniform(-1, 1), Uniform(0.1, 1)).normalized()).toRotationMatrix();
    const double sx = Uniform(0.5, 2), scale = Uniform(0.5, 2);
    std::vector<Node> nodes;
    for (int i = 0; i < N; i++)
    {
        Eigen::Vector3d p((base[i][0] + Uniform(-0.35, 0.35)) * sx, base[i][1] + Uniform(-0.35, 0.35), Uniform(-warp, warp));
        p = scale * (R * p) + Eigen::Vector3d(3, -2, 5);
        nodes.push_back(Node(i, p.x(), p.y(), p.z()));
    }
    return nodes;
}

template <int N>
void TestElement(const std::string &name, double warp)
{
    using C = ElementCase<N>;
    using Grad = Eigen::Matrix<double, 3, N>;
    using Disp = Eigen::Matrix<double, 6 * N, 1>;
    bool detected = true;
    double err_k = 0, err_inertia = 0, err_area = 0, err_normal = 0;

    for (int trial = 0; trial < 30; trial++)
    {
        std::vector<Node> nodes = RandomNodes<N>(warp);
        const Material mat(Uniform(1, 50), Uniform(0, 0.4), Uniform(0.5, 3));
        const Thickness t(Uniform(0.02, 0.5), Uniform(0.02, 0.5), Uniform(0.02, 0.5));
        const double beta = Uniform(-0.8, 0.8);
        const Disp u = Disp::NullaryExpr([] { return Uniform(-1, 1); });
        const Eigen::Vector3d accel(Uniform(-1, 1), Uniform(-1, 1), Uniform(-1, 1));
        std::vector<Vector> vecs, normals;
        std::vector<double> pressure;
        for (int i = 0; i < N; i++)
        {
            vecs.push_back(Vector(Uniform(-1, 1), Uniform(-1, 1), Uniform(-1, 1)));
            pressure.push_back(Uniform(0.2, 1));
        }
        const auto normal_loads = [&](const Plane &plane) {
            std::vector<Vector> p;
            for (int i = 0; i < N; i++)
                p.push_back(pressure[i] * plane.ez);
            return p;
        };

        auto el = C::Make(nodes, t, mat, beta);
        const Eigen::MatrixXd K = el.StiffnessMatrix();
        const double k0 = DrillStiffness(K, el.plane);
        const Grad gk = PlateSensitivity::StiffnessEnergyGradient(el, u);
        const Grad gi = PlateSensitivity::InertialLoadGradient(el, u, accel);
        const Grad ga = PlateSensitivity::AreaLoadGradient(el, u, vecs);
        const Grad gn = PlateSensitivity::AreaLoadGradient(el, u, normal_loads(el.plane), true);

        // 要素の剛性が感度の式と食い違うとき(膜の厚さだけを変えて模擬)は例外になる
        auto changed = el;
        changed.plane_element.thickness = Thickness(t.plane_thick * 1.001);
        detected = detected && Throws([&] { PlateSensitivity::StiffnessEnergyGradient(changed, u); });

        Grad dk, di, da, dn;
        for (int i = 0; i < N; i++)
            for (int a = 0; a < 3; a++)
            {
                const auto value = [&](const std::function<double(typename C::Element &)> &f) {
                    return Difference([&](double d) {
                        std::vector<Node> moved = nodes;
                        (a == 0 ? moved[i].Location.x : a == 1 ? moved[i].Location.y : moved[i].Location.z) += d;
                        auto e = C::Make(moved, t, mat, beta);
                        return f(e);
                    }, 2e-3);
                };
                dk(a, i) = value([&](typename C::Element &e) {
                    const Eigen::MatrixXd Ke = e.StiffnessMatrix();
                    return 0.5 * u.dot(Ke * u) - 0.5 * (DrillStiffness(Ke, e.plane) - k0) * DrillSquare(u, e.plane);
                });
                di(a, i) = value([&](typename C::Element &e) { return Work(e.InertialForceToNodeLoadData(accel), u); });
                da(a, i) = value([&](typename C::Element &e) { return Work(e.AreaForceToNodeLoadData(vecs), u); });
                dn(a, i) = value([&](typename C::Element &e) { return Work(e.AreaForceToNodeLoadData(normal_loads(e.plane)), u); });
            }
        const auto rel = [](const Grad &x, const Grad &ref) { return (x - ref).cwiseAbs().maxCoeff() / ref.cwiseAbs().maxCoeff(); };
        err_k = std::max(err_k, rel(gk, dk));
        err_inertia = std::max(err_inertia, rel(gi, di));
        err_area = std::max(err_area, rel(ga, da));
        err_normal = std::max(err_normal, rel(gn, dn));
    }
    Check(detected, name + " mismatch between element and sensitivity is detected");
    CheckError(err_k, 1e-6, name + " stiffness gradient");
    CheckError(err_inertia, 1e-6, name + " inertial load gradient");
    CheckError(err_area, 1e-6, name + " area load gradient (fixed direction)");
    CheckError(err_normal, 1e-6, name + " area load gradient (normal pressure)");
}

// ---- モデル ----

enum class Mesh { Tri, Quad, Mixed };

struct Shell
{
    std::shared_ptr<FEModel> model = std::make_shared<FEModel>();
    std::shared_ptr<FELinearStaticOp> op;
    std::vector<std::shared_ptr<PlateLoad>> pressures;
    size_t plate_num = 0;

    // 四隅で支えた 4×3 分割の曲面シェル。1隅は支点ばね
    explicit Shell(Mesh mesh)
    {
        FEModel &m = *model;
        const int nx = 4, ny = 3;
        for (int j = 0; j <= ny; j++)
            for (int i = 0; i <= nx; i++)
            {
                const double x = 2.0 * i + 0.3 * std::sin(1.7 * i + j), y = 2.0 * j + 0.3 * std::cos(i + 2.1 * j);
                m.Nodes.push_back(Node(j * (nx + 1) + i, x, y, 1.5 - 0.05 * (x - 4) * (x - 4) - 0.08 * (y - 3) * (y - 3) + 0.02 * x * y));
            }
        for (int k : {0, nx, ny * (nx + 1)})
            m.Nodes[k].Fix.PinFix();
        m.Materials.push_back(Material(2e7, 0.2, 2.4));
        int id = 0;
        for (int j = 0; j < ny; j++)
            for (int i = 0; i < nx; i++)
            {
                Node *n[4] = {&m.Nodes[j * (nx + 1) + i], &m.Nodes[j * (nx + 1) + i + 1],
                              &m.Nodes[(j + 1) * (nx + 1) + i + 1], &m.Nodes[(j + 1) * (nx + 1) + i]};
                const double beta = 0.2 * i;
                if (mesh == Mesh::Quad || (mesh == Mesh::Mixed && (i + j) % 2 == 0))
                {
                    m.add_element(QuadPlateElement(id++, n[0], n[1], n[2], n[3], 0.1, m.Materials[0], beta));
                }
                else
                {
                    m.add_element(TriPlateElement(id++, n[0], n[1], n[2], 0.1, m.Materials[0], beta));
                    m.add_element(TriPlateElement(id++, n[0], n[2], n[3], 0.1, m.Materials[0], beta));
                }
            }
        plate_num = id;
        m.add_element(SupportSpringElement(id, &m.Nodes[ny * (nx + 1) + nx], 5e3, 4e3, 6e3, 0, 0, 0));
    }

    // 板要素(支点ばねは含まない)
    PlaneElementBase *Plate(size_t i) { return dynamic_cast<PlaneElementBase *>(model->Elements[i].get()); }

    double Solve()
    {
        UpdatePlateElementPlanes(*model);
        Loads loads{std::make_shared<InertialForce>(0.5, 0, -9.8), std::make_shared<NodeLoad>(7, 1, -2, -5, 0.3, 0.2, 0)};
        pressures.clear();
        for (size_t i = 0; i < plate_num; i++)
        {
            if (i % 2 == 0)
            {
                pressures.push_back(std::make_shared<PlateLoad>(Plate(i), 0, 0, -1.5, true));
                loads.push_back(pressures.back());
            }
            else
            {
                loads.push_back(std::make_shared<PlateLoad>(Plate(i), 0.4, 0.2, -1.0));
            }
        }
        op = std::make_shared<FELinearStaticOp>(model, loads);
        op->Compute();
        const Eigen::VectorXd f = model->AssembleLoadVector(loads);
        double w = 0.0;
        for (size_t i = 0; i < op->displace.size(); i++)
            for (int j = 0; j < 6; j++)
                w += 0.5 * f(6 * i + j) * op->displace[i].displace[j];
        return w;
    }
};

void TestShell(const std::string &name, Mesh mesh)
{
    Shell shell(mesh);
    shell.Solve();
    ShapeSensitivity sens(shell.op);
    for (const auto &p : shell.pressures)
        sens.SetNormalPressure(p);
    sens.Compute();
    Eigen::VectorXd u(6 * shell.op->displace.size());
    for (int i = 0; i < u.size(); i++)
        u(i) = shell.op->displace[i / 6].displace[i % 6];
    const Eigen::VectorXd Ku = shell.model->AssembleStiffnessMatrix().selfadjointView<Eigen::Upper>() * u;
    CheckError(std::abs(sens.StrainEnergy() / (0.5 * u.dot(Ku)) - 1), 1e-9, name + " strain energy vs u^T K u / 2");

    const std::vector<Vector> g = sens.Gradient();
    const std::vector<Displacement> disp = shell.op->displace;
    FEModel &m = *shell.model;

    // k_θ の変化の分: -½ Σ_e k_θ' Σ_i θ_zi² (変位は固定)。k_θ は節点の移動で変わるが、θ_z は元の形状の値
    std::vector<double> drill_sq;
    for (size_t e = 0; e < shell.plate_num; e++)
    {
        PlaneElementBase *plate = shell.Plate(e);
        Eigen::VectorXd ue(6 * plate->NodeNum());
        int p = 0;
        for (Node *n : plate->NodesList())
            for (int j = 0; j < 6; j++)
                ue(p++) = disp[n->id].displace[j];
        drill_sq.push_back(DrillSquare(ue, plate->plane));
    }

    double err = 0, scale = 0, drill = 0, sum[3] = {0, 0, 0};
    for (size_t i = 0; i < m.Nodes.size(); i++)
        for (int a = 0; a < 3; a++)
        {
            Point &loc = m.Nodes[i].Location;
            double &x = a == 0 ? loc.x : a == 1 ? loc.y : loc.z;
            const double x0 = x;
            const double du = Difference([&](double d) {
                x = x0 + d;
                const double v = shell.Solve();
                x = x0;
                return v;
            }, 4e-3);
            const double dk = Difference([&](double d) {
                x = x0 + d;
                UpdatePlateElementPlanes(m);
                double v = 0;
                for (size_t e = 0; e < shell.plate_num; e++)
                    v -= 0.5 * drill_sq[e] * DrillStiffness(m.Elements[e]->StiffnessMatrix(), shell.Plate(e)->plane);
                x = x0;
                return v;
            }, 4e-3);
            const double gi = a == 0 ? g[i].x : a == 1 ? g[i].y : g[i].z;
            err = std::max(err, std::abs(gi - (du - dk)));
            scale = std::max(scale, std::abs(gi));
            drill = std::max(drill, std::abs(dk));
            sum[a] += gi;
        }
    UpdatePlateElementPlanes(m);
    CheckError(err / scale, 1e-6, name + " gradient of all nodes vs re-analysis");
    CheckError(std::max({std::abs(sum[0]), std::abs(sum[1]), std::abs(sum[2])}) / scale, 1e-9, name + " gradient sum (translation of the whole model)");
    std::cout << "         (drilling stiffness term not differentiated: " << drill / scale << " of the largest gradient)" << std::endl;
}

void TestUnsupported()
{
    {
        Shell s(Mesh::Quad);
        Check(Throws([&] { ShapeSensitivity(std::make_shared<FELinearStaticOp>(s.model, Loads{})).Compute(); }), "analysis not computed");
        s.Solve();
        ShapeSensitivity sens(s.op);
        Check(Throws([&] { sens.Gradient(); }), "gradient before Compute()");
        sens.SetNormalPressure(std::make_shared<PlateLoad>(s.Plate(0), 0, 0, 1, true));
        Check(Throws([&] { sens.Compute(); }), "normal pressure that is not a load of the analysis");
    }
    {
        Shell s(Mesh::Quad);
        const auto load = std::make_shared<PlateLoad>(s.Plate(0), 1, 0, -1);
        const auto op = std::make_shared<FELinearStaticOp>(s.model, Loads{load});
        op->Compute();
        ShapeSensitivity sens(op);
        sens.SetNormalPressure(load);
        Check(Throws([&] { sens.Compute(); }), "normal pressure that is not normal to the element");
    }
    {
        Shell s(Mesh::Quad);
        s.model->Sections.push_back(Section(0.01, 1e-5, 1e-5, 1e-5));
        s.model->add_element(BeamElement(99, &s.model->Nodes[0], &s.model->Nodes[6], &s.model->Sections[0], s.model->Materials[0], 0));
        s.op = std::make_shared<FELinearStaticOp>(s.model, Loads{std::make_shared<NodeLoad>(7, 0, 0, -1)});
        s.op->Compute();
        Check(Throws([&] { ShapeSensitivity(s.op).Compute(); }), "beam element");
    }
    {
        Shell s(Mesh::Quad);
        s.op = std::make_shared<FELinearStaticOp>(s.model, Loads{std::make_shared<NodeBodyForce>(&s.model->Nodes[7], 0, 0, -1)});
        s.op->Compute();
        Check(Throws([&] { ShapeSensitivity(s.op).Compute(); }), "NodeBodyForce");
    }
    {
        Shell s(Mesh::Quad);
        RigidLink link(true, true, false, false, false, true);
        link.Master = s.model->Nodes[7];
        link.Slaves = {s.model->Nodes[8]};
        s.model->RigidLinkData = std::make_shared<RigidLinks>(std::vector<RigidLink>{link});
        s.Solve();
        Check(Throws([&] { ShapeSensitivity(s.op).Compute(); }), "rigid link");
    }
}
} // namespace

int main()
{
    std::cout << "Shape sensitivity test" << std::endl;
    TestElement<3>("DKT", 0.35);
    TestElement<4>("DKQ flat", 0.0);
    TestElement<4>("DKQ warped", 0.35);
    TestShell("tri shell", Mesh::Tri);
    TestShell("quad shell", Mesh::Quad);
    TestShell("mixed shell", Mesh::Mixed);
    TestUnsupported();
    if (g_failed == 0)
        std::cout << "\nRESULT: PASS (all checks)" << std::endl;
    else
        std::cout << "\nRESULT: FAIL (" << g_failed << " checks)" << std::endl;
    return g_failed == 0 ? 0 : 1;
}
