// 板要素のドリリング剛性(法線まわりの回転 θz の剛性)の検証テスト (#13)
//   1) 三角形要素の零モードが剛体変位の6つだけである(剛体回転に抵抗せず、空回りを残さない)
//   2) 平板だけのモデルで θz を拘束しなくても解ける(膜厚 0 の場合を含む)
//   3) ねじれた薄い鋼板で、変形を小さく評価せず、単位系(N-mm, kN-m)によって結果が変わらない
#include <algorithm>
#include <cmath>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

#include "Model.h"
#include "Elements/Elements.h"
#include "LoadComponent.h"
#include "FELinearStaticOp.h"

namespace
{
using Vec3 = Eigen::Vector3d;
using Loads = std::vector<std::shared_ptr<LoadBase>>;
const auto X = ConstraintType::Fix, O = ConstraintType::Free;
int g_failed = 0;

void CheckError(double err, double tol, const std::string &what)
{
    const bool ok = err <= tol; // NaN は失敗
    std::cout << (ok ? "  [OK]   " : "  [FAIL] ") << what << " : err=" << err << " tol=" << tol << std::endl;
    if (!ok)
        g_failed++;
}

void AddCell(FEModel &m, int a, int b, int c, int d, Thickness t, Material mat, bool tri)
{
    Node *n = m.Nodes.data();
    if (tri)
    {
        m.add_element(TriPlateElement((int)m.Elements.size(), n + a, n + b, n + c, t, mat));
        m.add_element(TriPlateElement((int)m.Elements.size(), n + a, n + c, n + d, t, mat));
    }
    else
        m.add_element(QuadPlateElement((int)m.Elements.size(), n + a, n + b, n + c, n + d, t, mat));
}

void TestTriZeroModes()
{
    Node n0(0, 0, 0, 0), n1(1, 2, 0.3, 0.2), n2(2, 0.4, 1.5, 0.7);
    TriPlateElement el(&n0, &n1, &n2, 0.1, Material(1e7, 0.3, 1.0));
    const Eigen::MatrixXd K = el.StiffnessMatrix();
    const Eigen::VectorXd ev = Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd>(K).eigenvalues();
    CheckError(ev.head(6).cwiseAbs().maxCoeff() / ev(17), 1e-13, "三角形 剛体変位6つの固有値");
    CheckError(1e-10 / (ev(6) / ev(17)), 1, "三角形 7番目の固有値が0でない");
}

// 一辺 1 の正方形板。周辺の w だけを単純支持し、θz は全節点で自由。中央に集中荷重 1
void TestFlatPlate(Thickness t, bool tri, bool fix_uv, const std::string &name)
{
    const int n = 16;
    const double E = 1e7, nu = 0.3;
    auto m = std::make_shared<FEModel>();
    for (int j = 0; j <= n; j++)
        for (int i = 0; i <= n; i++)
        {
            Node nd(j * (n + 1) + i, double(i) / n, double(j) / n, 0);
            const auto uv = fix_uv ? X : O;
            const auto w = i == 0 || i == n || j == 0 || j == n ? X : O;
            nd.Fix = Support(uv, uv, w, O, O, O);
            if (i == 0 && j == 0)
                nd.Fix = Support(X, X, X, O, O, O);
            if (i == n && j == 0)
                nd.Fix = Support(uv, X, X, O, O, O);
            m->Nodes.push_back(nd);
        }
    Material mat(E, nu);
    m->Materials.push_back(mat);
    for (int j = 0; j < n; j++)
        for (int i = 0; i < n; i++)
        {
            const int a = j * (n + 1) + i;
            AddCell(*m, a, a + 1, a + n + 2, a + n + 1, t, mat, tri);
        }
    const int c = (n / 2) * (n + 2);
    FELinearStaticOp op(m, Loads{std::make_shared<NodeLoad>(c, 0, 0, -1.0)});
    op.Compute();
    const double D = E * std::pow(t.plate_thick, 3) / (12 * (1 - nu * nu));
    CheckError(std::abs(-op.displace[c].Dz() / (0.0116 / D) - 1), 0.02, name + " 中央たわみ(理論値 0.0116PL²/D との差)");
}

// 幅 1m、長さ 4m、厚さ 12mm、全体で 60°ねじれた鋼板の片持ち。L, F は長さと力の単位換算係数
double TwistedStrip(bool tri, double L, double F)
{
    const int nx = 4, ny = 16;
    const double pi = std::acos(-1.0), t = 0.012 * L, q = 1000 * F; // 先端の荷重 1000N
    auto m = std::make_shared<FEModel>();
    for (int j = 0; j <= ny; j++)
        for (int i = 0; i <= nx; i++)
        {
            const double a = pi / 3 * j / ny, x = (double(i) / nx - 0.5) * L;
            Node nd(j * (nx + 1) + i, x * std::cos(a), x * std::sin(a), 4 * L * j / ny);
            nd.Fix = j == 0 ? Support(X, X, X, X, X, X) : Support(O, O, O, O, O, O);
            m->Nodes.push_back(nd);
        }
    Material mat(2.05e11 * F / (L * L), 0.3);
    m->Materials.push_back(mat);
    for (int j = 0; j < ny; j++)
        for (int i = 0; i < nx; i++)
        {
            const int a = j * (nx + 1) + i;
            AddCell(*m, a, a + 1, a + nx + 2, a + nx + 1, t, mat, tri);
        }
    Loads loads;
    for (int i = 0; i <= nx; i++)
        loads.push_back(std::make_shared<NodeLoad>(ny * (nx + 1) + i, 0, q * (i == 0 || i == nx ? 0.5 : 1.0) / nx, 0));
    FELinearStaticOp op(m, loads);
    op.Compute();
    double d = 0;
    for (auto &u : op.displace)
        d = std::max(d, Vec3(u.Dx(), u.Dy(), u.Dz()).norm() / L);
    return d;
}
} // namespace

int main()
{
    std::cout << "1) 要素の零モード" << std::endl;
    TestTriZeroModes();

    std::cout << "2) θz を拘束しない平板" << std::endl;
    for (bool tri : {false, true})
    {
        const std::string e = tri ? "三角形" : "四角形";
        TestFlatPlate(Thickness(0.01), tri, false, e);
        TestFlatPlate(Thickness(0.0, 0.01), tri, true, e + " 膜厚0");
    }

    std::cout << "3) ねじれた薄い鋼板" << std::endl;
    double d[2];
    for (int k = 0; k < 2; k++)
    {
        const std::string e = k ? "三角形" : "四角形";
        d[k] = TwistedStrip(k, 1000, 1); // N-mm
        std::cout << "         " << e << " 最大変位 " << d[k] * 1000 << " mm" << std::endl;
        CheckError(std::abs(TwistedStrip(k, 1, 1e-3) / d[k] - 1), 1e-6, e + " N-mm と kN-m の差");
    }
    CheckError(std::abs(d[1] / d[0] - 1), 0.02, "四角形と三角形の差");

    std::cout << (g_failed == 0 ? "RESULT: PASS (all checks)" : "RESULT: FAIL (" + std::to_string(g_failed) + ")") << std::endl;
    return g_failed == 0 ? 0 : 1;
}
