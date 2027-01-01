#include "PlateSensitivity.h"
#include "PlateSensitivityCommon.h"

namespace PlateSensitivity
{
using namespace detail;

namespace
{
const int Edge[3][2] = {{1, 2}, {2, 0}, {0, 1}};               // 中間節点 4,5,6 がのる辺
const double Gauss[3][2] = {{0.5, 0.0}, {0.5, 0.5}, {0.0, 0.5}}; // 積分点の面積座標 (L2, L3)

Eigen::Matrix3d NodeCoords(TriPlateElement &el)
{
    Eigen::Matrix3d r;
    for (int i = 0; i < 3; i++)
        r.col(i) << el.Nodes[i]->Location.x, el.Nodes[i]->Location.y, el.Nodes[i]->Location.z;
    return r;
}

// 面積ベクトル n = (r2-r1)×(r3-r1) について、c·n の節点座標に関する勾配
TriGradient AreaVectorGradient(const Eigen::Matrix3d &r, const Eigen::Vector3d &c)
{
    TriGradient g;
    for (int i = 0; i < 3; i++)
    {
        const Eigen::Vector3d opposite = r.col((i + 2) % 3) - r.col((i + 1) % 3);
        g.col(i) = c.cross(opposite);
    }
    return g;
}
} // namespace

TriGradient StiffnessEnergyGradient(TriPlateElement &el, const TriDisp &u, double *energy)
{
    RequireUnitStiffnessFactors(el.GetStiffnessFactors(), "TriPlateElement");
    const double E = el.Mat.Young, nu = el.Mat.Poisson;
    const double tp = el.thickness.plane_thick;
    const double Ib = std::pow(el.thickness.plate_thick, 3) / 12.0;

    const Eigen::Matrix3d r = NodeCoords(el);
    const Eigen::Matrix3d L = trans_matrix3(el.plane); // 行が要素座標軸
    const Eigen::Matrix<double, 2, 3> x = L.topRows<2>() * (r.colwise() - r.col(0));

    // 面積座標の微分 gl(β,i) = L_i,β
    Eigen::Vector3d b, c;
    for (int i = 0; i < 3; i++)
    {
        const int j = (i + 1) % 3, k = (i + 2) % 3;
        b(i) = x(1, j) - x(1, k);
        c(i) = x(0, k) - x(0, j);
    }
    const double area = (b(0) * c(1) - b(1) * c(0)) / 2.0;
    Eigen::Matrix<double, 2, 3> gl;
    gl.row(0) = b.transpose() / (2.0 * area);
    gl.row(1) = c.transpose() / (2.0 * area);

    // 要素座標系の変位: 並進 v、回転 th
    Eigen::Matrix3d v, th;
    for (int i = 0; i < 3; i++)
    {
        v.col(i) = L * u.segment<3>(6 * i);
        th.col(i) = L * u.segment<3>(6 * i + 3);
    }

    const Eigen::Matrix2d I2 = Eigen::Matrix2d::Identity();
    Eigen::Matrix<double, 2, 3> g = Eigen::Matrix<double, 2, 3>::Zero(); // 要素の面内の勾配
    double w_local = 0.0;

    // 膜とドリリング剛性
    {
        const Eigen::Matrix2d H = v.topRows<2>() * gl.transpose();
        const Eigen::Matrix2d S = Stress(H, E, nu);
        const double w = 0.5 * S.cwiseProduct(H).sum();
        g += tp * area * (w * I2 - H.transpose() * S) * gl;
        w_local += tp * area * w;

        // ドリリング剛性(辺の中点の3点積分)。積分点ごとに変わるのは θz だけ
        const double gamma = el.DrillingFactor * el.Mat.G() * tp;
        for (int k = 0; k < 3; k++)
        {
            const double e = (th(2, Edge[k][0]) + th(2, Edge[k][1])) / 2 - (H(1, 0) - H(0, 1)) / 2;
            const double wd = gamma / 2 * e * e;
            g += area / 3 * (wd * I2 - H.transpose() * DrillingStress(gamma, e)) * gl;
            w_local += area / 3 * wd;
        }
    }

    // 辺の係数と、中間節点の回転 (β_x, β_y)
    Eigen::Matrix<double, 2, 6> beta;
    for (int i = 0; i < 3; i++)
        beta.col(i) << th(1, i), -th(0, i);
    double X[3], Y[3], dw[3], sx[3], sy[3];
    for (int k = 0; k < 3; k++)
    {
        const int i = Edge[k][0], j = Edge[k][1];
        X[k] = x(0, i) - x(0, j);
        Y[k] = x(1, i) - x(1, j);
        dw[k] = v(2, i) - v(2, j);
        sx[k] = th(0, i) + th(0, j);
        sy[k] = th(1, i) + th(1, j);
        const double l2 = X[k] * X[k] + Y[k] * Y[k];
        const double P = 1.5 * X[k] / l2, T = -1.5 * Y[k] / l2, Q = -0.75 * X[k] * Y[k] / l2;
        const double R = (2 * Y[k] * Y[k] - X[k] * X[k]) / (4 * l2), S = (Y[k] * Y[k] - 2 * X[k] * X[k]) / (4 * l2);
        beta(0, 3 + k) = -P * dw[k] - Q * sx[k] + R * sy[k];
        beta(1, 3 + k) = T * dw[k] + S * sx[k] + Q * sy[k];
    }

    // 曲げ
    Eigen::Matrix<double, 2, 3> rk = Eigen::Matrix<double, 2, 3>::Zero(); // 中間節点の回転に対する節点力
    for (const auto &gp : Gauss)
    {
        const double L1 = 1.0 - gp[0] - gp[1], L2 = gp[0], L3 = gp[1];
        Eigen::Matrix<double, 2, 6> dn;
        dn.col(0) = gl.col(0) * (4 * L1 - 1);
        dn.col(1) = gl.col(1) * (4 * L2 - 1);
        dn.col(2) = gl.col(2) * (4 * L3 - 1);
        dn.col(3) = 4 * (gl.col(1) * L3 + gl.col(2) * L2);
        dn.col(4) = 4 * (gl.col(2) * L1 + gl.col(0) * L3);
        dn.col(5) = 4 * (gl.col(0) * L2 + gl.col(1) * L1);
        const Eigen::Matrix2d H = beta * dn.transpose();
        const Eigen::Matrix2d M = Ib * Stress(H, E, nu);
        const double w = 0.5 * M.cwiseProduct(H).sum();
        g += area / 3.0 * (w * I2 - H.transpose() * M) * gl;
        rk += area / 3.0 * M * dn.rightCols<3>();
        w_local += area / 3.0 * w;
    }

    // 辺の係数 P,T,Q,R,S の微分による分
    for (int k = 0; k < 3; k++)
    {
        const double x2 = X[k] * X[k], y2 = Y[k] * Y[k], xy = X[k] * Y[k];
        const double l4 = (x2 + y2) * (x2 + y2), e = y2 - x2;
        const Eigen::Vector2d dP = 1.5 / l4 * Eigen::Vector2d(e, -2 * xy);
        const Eigen::Vector2d dT = 1.5 / l4 * Eigen::Vector2d(2 * xy, e);
        const Eigen::Vector2d dQ = -0.75 / l4 * Eigen::Vector2d(Y[k] * e, -X[k] * e);
        const Eigen::Vector2d dR = -1.5 / l4 * Eigen::Vector2d(X[k] * y2, -x2 * Y[k]); // dS と同じ
        const Eigen::Vector2d q = rk(0, k) * (-dP * dw[k] - dQ * sx[k] + dR * sy[k]) +
                                  rk(1, k) * (dT * dw[k] + dR * sx[k] + dQ * sy[k]);
        g.col(Edge[k][0]) += q;
        g.col(Edge[k][1]) -= q;
    }

    const Eigen::MatrixXd K = el.StiffnessMatrix();
    const double w_elem = CheckedEnergy<18>(K, u, w_local, "TriPlateElement");
    if (energy != nullptr)
        *energy = w_elem;

    // 面外方向: 要素座標軸の傾きによる分。節点力がつくるモーメント m とつり合う
    const TriDisp f = K * u;
    Eigen::Vector3d m = Eigen::Vector3d::Zero();
    for (int i = 0; i < 6; i++)
        m += u.segment<3>(3 * i).cross(f.segment<3>(3 * i));
    m = L * m;

    Eigen::Matrix3d gl3;
    gl3.topRows<2>() = g;
    gl3.row(2) = -(c * m.x() - b * m.y()).transpose() / (2.0 * area);
    return L.transpose() * gl3;
}

TriGradient InertialLoadGradient(TriPlateElement &el, const TriDisp &u, const Eigen::Vector3d &accel)
{
    // f_i = ρ t A/3 a
    const Eigen::Vector3d q = el.Mat.dense * el.thickness.WeightThickness() * accel;
    const Eigen::Matrix3d r = NodeCoords(el);
    const Eigen::Vector3d n = (r.col(1) - r.col(0)).cross(r.col(2) - r.col(0));
    const Eigen::Vector3d sum = u.segment<3>(0) + u.segment<3>(6) + u.segment<3>(12);
    return AreaVectorGradient(r, 0.5 * n.normalized()) * (sum.dot(q) / 3.0);
}

TriGradient AreaLoadGradient(TriPlateElement &el, const TriDisp &u, const std::vector<Vector> &load_vecs, bool follow_normal)
{
    if (load_vecs.size() != 3)
        throw std::invalid_argument("PlateSensitivity: TriPlateElement needs 3 area load vectors");
    const Eigen::Matrix3d r = NodeCoords(el);
    const Eigen::Vector3d ez = (r.col(1) - r.col(0)).cross(r.col(2) - r.col(0)).normalized();

    // f_i = A Σ_j m_ij p_j,  m_ij = 1/6 (i=j), 1/12 (i≠j)
    double work = 0.0;                                 // 単位面積あたりの仕事
    Eigen::Vector3d uc = Eigen::Vector3d::Zero();      // Σ m_ij c_j u_i (p_j = c_j ez)
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
        {
            const double m = i == j ? 1.0 / 6.0 : 1.0 / 12.0;
            if (follow_normal)
                uc += m * NormalComponent(load_vecs[j], ez) * u.segment<3>(6 * i);
            else
                work += m * load_vecs[j].toEigen().dot(u.segment<3>(6 * i));
        }

    // 圧力では A ez = n/2 なので、仕事は n に比例する
    return AreaVectorGradient(r, follow_normal ? Eigen::Vector3d(0.5 * uc) : Eigen::Vector3d(0.5 * work * ez));
}
} // namespace PlateSensitivity
