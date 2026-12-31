// QuadPlateElement の座標変換(反り補正の有無)の検証テスト (#23)
//   1) 慣性力の等価節点荷重: 合力と全体のモーメントが、要素面に分布する ρtA·a と一致する
//      (平らな要素・反った要素、節点の始点の違い)
//   2) 鉛直な壁柱: 自重で横に動かず、面内座屈荷重がオイラー荷重に収束する
//   3) 要素剛性の節点力: 反った要素でも合力と、要素の法線まわりのモーメントがつり合う
//   4) 要素座標軸の回転角 Beta を変えても、等方性材料の要素剛性は変わらない
//   5) 整合質量: 平らな要素を面内の軸まわりに剛体回転させたときの慣性モーメントが閉形式と一致する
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
#include "FEBucklingAnalysis.h"

namespace
{
using Vec3 = Eigen::Vector3d;
using Quad = std::vector<Vec3>;
int g_failed = 0;

void CheckError(double err, double tol, const std::string &what)
{
    const bool ok = err <= tol; // NaN は失敗
    std::cout << (ok ? "  [OK]   " : "  [FAIL] ") << what << " : err=" << err << " tol=" << tol << std::endl;
    if (!ok)
        g_failed++;
}

std::vector<Node> MakeNodes(const Quad &p)
{
    std::vector<Node> nodes;
    for (int i = 0; i < 4; i++)
        nodes.push_back(Node(i, p[i].x(), p[i].y(), p[i].z()));
    return nodes;
}

// 平均平面の単位法線(対角線の外積の向き)
Vec3 Normal(const Quad &p) { return (p[2] - p[0]).cross(p[3] - p[1]).normalized(); }

void TestInertialForce(const Quad &p, const std::string &name)
{
    const double t = 0.1, rho = 10.0;
    std::vector<Node> n = MakeNodes(p);
    QuadPlateElement el(&n[0], &n[1], &n[2], &n[3], t, Material(1e7, 0.3, rho));
    for (const Vec3 &a : {Vec3(1, 0, 0), Vec3(0, 1, 0), Vec3(0, 0, -1), Vec3(0.3, -0.5, 0.8)})
    {
        // 期待値: 双一次の要素面上で ρt·a を積分する(面積は平均平面への投影)
        Vec3 F0 = Vec3::Zero(), M0 = Vec3::Zero();
        const double g[3] = {-std::sqrt(0.6), 0, std::sqrt(0.6)}, w[3] = {5.0 / 9, 8.0 / 9, 5.0 / 9};
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++)
            {
                const double x = g[i], y = g[j];
                const Vec3 r = ((1 - x) * (1 - y) * p[0] + (1 + x) * (1 - y) * p[1] + (1 + x) * (1 + y) * p[2] + (1 - x) * (1 + y) * p[3]) / 4;
                const Vec3 rx = ((1 - y) * (p[1] - p[0]) + (1 + y) * (p[2] - p[3])) / 4;
                const Vec3 ry = ((1 - x) * (p[3] - p[0]) + (1 + x) * (p[2] - p[1])) / 4;
                const Vec3 f = rho * t * w[i] * w[j] * rx.cross(ry).dot(Normal(p)) * a;
                F0 += f;
                M0 += r.cross(f);
            }
        Vec3 F = Vec3::Zero(), M = Vec3::Zero();
        for (auto &l : el.InertialForceToNodeLoadData(a))
        {
            const Vec3 f(l.Px(), l.Py(), l.Pz());
            F += f;
            M += p[l.id].cross(f) + Vec3(l.Mx(), l.My(), l.Mz());
        }
        CheckError((F - F0).norm() / F0.norm(), 1e-12, name + " 合力");
        CheckError((M - M0).norm() / F0.norm(), 1e-12, name + " モーメント");
    }
}

// 要素剛性の節点力のつり合い。仮想ばね(法線まわりの回転に対する対角剛性)はつり合いを
// 満たさないので、法線まわりの回転が 0 の変位で確認する。
void TestStiffnessEquilibrium(const Quad &p, const std::string &name)
{
    std::vector<Node> n = MakeNodes(p);
    QuadPlateElement el(&n[0], &n[1], &n[2], &n[3], 0.1, Material(1e7, 0.3, 1.0));
    const Eigen::MatrixXd K = el.StiffnessMatrix();
    const Vec3 ez = Normal(p);
    double errF = 0, errM = 0;
    for (int c = 0; c < 24; c++)
    {
        Eigen::VectorXd u = Eigen::VectorXd::Unit(24, c);
        if (c % 6 >= 3)
        {
            const Vec3 th = u.segment<3>(c / 6 * 6 + 3);
            u.segment<3>(c / 6 * 6 + 3) = th - ez * ez.dot(th);
        }
        const Eigen::VectorXd f = K * u;
        Vec3 F = Vec3::Zero(), M = Vec3::Zero();
        for (int i = 0; i < 4; i++)
        {
            F += f.segment<3>(6 * i);
            M += p[i].cross(Vec3(f.segment<3>(6 * i))) + f.segment<3>(6 * i + 3);
        }
        errF = std::max(errF, F.norm());
        errM = std::max(errM, std::abs(M.dot(ez)));
    }
    const double k = K.cwiseAbs().maxCoeff();
    CheckError(errF / k, 1e-12, name + " 節点力の合力");
    CheckError(errM / k, 1e-12, name + " 法線まわりのモーメント");
}

// Beta を変えたときの要素剛性の比較。仮想ばねの大きさは Beta でわずかに変わるので、
// 法線まわりの回転を除いて比較する。
void TestStiffnessBeta(const Quad &p, const std::string &name)
{
    std::vector<Node> n = MakeNodes(p);
    const Material mat(1e7, 0.3, 1.0);
    const Vec3 ez = Normal(p);
    Eigen::MatrixXd P = Eigen::MatrixXd::Identity(24, 24);
    for (int i = 0; i < 4; i++)
        P.block<3, 3>(6 * i + 3, 6 * i + 3) -= ez * ez.transpose();
    const Eigen::MatrixXd K0 = P * QuadPlateElement(&n[0], &n[1], &n[2], &n[3], 0.1, mat, 0).StiffnessMatrix() * P;
    for (int deg : {30, 45, 90, 135, 180, 270, -90})
    {
        const double beta = deg * std::acos(-1.0) / 180;
        const Eigen::MatrixXd K = P * QuadPlateElement(&n[0], &n[1], &n[2], &n[3], 0.1, mat, beta).StiffnessMatrix() * P;
        CheckError((K - K0).cwiseAbs().maxCoeff() / K0.cwiseAbs().maxCoeff(), 1e-12, name + " Beta=" + std::to_string(deg));
    }
}

// 1x1 の平らな要素(xz 面内)を、原点を通る x 軸まわりに回転させる。
// 慣性モーメント = 並進 ρt∫z²dA + 回転慣性 ρt³/12・A = ρt/3 + ρt³/12
void TestConsistentMass(const Quad &flat)
{
    const double t = 0.5, rho = 10.0;
    std::vector<Node> n = MakeNodes(flat);
    QuadPlateElement el(&n[0], &n[1], &n[2], &n[3], t, Material(1e7, 0.3, rho));
    Eigen::VectorXd u(24);
    for (int i = 0; i < 4; i++)
    {
        u.segment<3>(6 * i) = Vec3::UnitX().cross(flat[i]);
        u.segment<3>(6 * i + 3) = Vec3::UnitX();
    }
    const double expected = rho * t / 3 + rho * t * t * t / 12;
    CheckError(std::abs(u.dot(el.NodeConsistentMass() * u) / expected - 1), 1e-12, "平ら 面内軸まわりの慣性モーメント");
}

// xz 面内の片持ちの壁柱(高さ10, 幅1, 厚さ0.1, 下端固定, 面外は拘束)。幅を n 分割する
void TestWallColumn(int n, double tol)
{
    using Loads = std::vector<std::shared_ptr<LoadBase>>;
    const auto X = ConstraintType::Fix, O = ConstraintType::Free;
    const double E = 1e7, H = 10, t = 0.1;
    const int nz = 10 * n;
    auto m = std::make_shared<FEModel>();
    for (int j = 0; j <= nz; j++)
        for (int i = 0; i <= n; i++)
        {
            Node nd(j * (n + 1) + i, double(i) / n, 0, H * j / nz);
            nd.Fix = j == 0 ? Support(X, X, X, X, X, X) : Support(O, X, O, X, O, X);
            m->Nodes.push_back(nd);
        }
    Material mat(E, 0.0, 1.0);
    m->Materials.push_back(mat);
    for (int j = 0, e = 0; j < nz; j++)
        for (int i = 0; i < n; i++)
        {
            const int a = j * (n + 1) + i, b = a + n + 1;
            m->add_element(QuadPlateElement(e++, &m->Nodes[a], &m->Nodes[a + 1], &m->Nodes[b + 1], &m->Nodes[b], t, mat));
        }
    const std::string name = "壁柱 " + std::to_string(n) + "x" + std::to_string(nz);
    const int top = nz * (n + 1);

    // 自重による頂部の水平変位(軸変形の理論値 ρgH²/2E との比)
    FELinearStaticOp self(m, Loads{std::make_shared<InertialForce>(0, 0, -1.0)});
    self.Compute();
    CheckError(std::abs(self.displace[top].Dx()) / (H * H / (2 * E)), 1e-6, name + " 自重による水平変位");

    // 頂部に合計 1 の圧縮力 → 座屈荷重係数 = 座屈荷重
    Loads loads;
    for (int i = 0; i <= n; i++)
        loads.push_back(std::make_shared<NodeLoad>(top + i, 0, 0, -(i == 0 || i == n ? 0.5 : 1.0) / n));
    auto op = std::make_shared<FELinearStaticOp>(m, loads);
    op->Compute();
    FEBucklingAnalysis buckling(op);
    buckling.SolveBuckling();
    const double pi = std::acos(-1.0), Pe = pi * pi * E * (t / 12) / (4 * H * H);
    const double ratio = buckling.eigs.size() > 0 ? buckling.eigs[0] / Pe : std::nan("");
    std::cout << "         Pcr/Pe = " << ratio << std::endl;
    CheckError(std::abs(ratio - 1), tol, name + " 面内座屈荷重");
}
} // namespace

int main()
{
    const Quad flat = {{0, 0, 0}, {1, 0, 0}, {1, 0, 1}, {0, 0, 1}};
    const Quad flat_shifted = {flat[1], flat[2], flat[3], flat[0]}; // 節点の始点だけを変える
    const Quad warped = {{0, 0, 0.05}, {1.2, 0, -0.05}, {1, 1, 0.05}, {0, 0.9, -0.05}};
    const Quad warped_tilted = {{0, 0, 0}, {2, 0.3, 0.2}, {2.2, 1.5, 1.3}, {-0.1, 0.8, 1.4}};

    std::cout << "1) 慣性力の等価節点荷重" << std::endl;
    TestInertialForce(flat, "平ら");
    TestInertialForce(flat_shifted, "平ら(始点違い)");
    TestInertialForce(warped, "反り");
    TestInertialForce(warped_tilted, "反り(傾斜)");

    std::cout << "2) 壁柱の自重と面内座屈" << std::endl;
    // 粗い分割で大きめになるのは、4節点平面応力要素の面内曲げが硬いため
    TestWallColumn(2, 0.15);
    TestWallColumn(4, 0.04);
    TestWallColumn(8, 0.01);

    std::cout << "3) 要素剛性の節点力のつり合い" << std::endl;
    TestStiffnessEquilibrium(flat, "平ら");
    TestStiffnessEquilibrium(warped, "反り");
    TestStiffnessEquilibrium(warped_tilted, "反り(傾斜)");

    std::cout << "4) Beta による要素剛性の不変性" << std::endl;
    TestStiffnessBeta(flat, "平ら");
    TestStiffnessBeta(warped, "反り");
    TestStiffnessBeta(warped_tilted, "反り(傾斜)");

    std::cout << "5) 整合質量" << std::endl;
    TestConsistentMass(flat);

    std::cout << (g_failed == 0 ? "RESULT: PASS (all checks)" : "RESULT: FAIL (" + std::to_string(g_failed) + ")") << std::endl;
    return g_failed == 0 ? 0 : 1;
}
