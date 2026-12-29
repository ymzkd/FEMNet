#include "PlateSensitivity.h"
#include "PlateSensitivityCommon.h"

// 要素側の既知の問題を直すときに、合わせて変える箇所:
//  - #23 慣性力に反り補正を掛けない → InertialLoadGradient を AreaLoadGradient(向き固定、p = ρ t a) と同じにする
//  - #24 辺長を面内の長さにする     → EdgeHeightFactor を 0 にする
//  - #24 M_z の行を加える           → StiffnessEnergyGradient の omega を節点ごとの値 (omega - th_z) にし、
//                                      節点力の C_z に -h M·μ̂ を加える

namespace PlateSensitivity
{
using namespace detail;
using Vec2 = Eigen::Vector2d;
using Vec3 = Eigen::Vector3d;
using Mat2 = Eigen::Matrix2d;
using Mat24 = Eigen::Matrix<double, 2, 4>;
using Mat28 = Eigen::Matrix<double, 2, 8>;
using Mat34 = Eigen::Matrix<double, 3, 4>;

namespace
{
// HVecs の辺長は節点の高さの差を含む3次元の長さ
const double EdgeHeightFactor = 1.0;

const double Sg[4] = {1, -1, 1, -1};                             // 節点の高さ z_i = σ_i h
const double Rdir[4][2] = {{1, -1}, {1, 1}, {-1, 1}, {-1, -1}};  // 面内のつり合い力 R の向き g_i
const double DeltaC[4][2] = {{1, 1}, {-1, 1}, {-1, -1}, {1, -1}}; // Δ_R = Σ ε_i·x_i

int Prev(int i) { return (i + 3) % 4; }
int Next(int i) { return (i + 1) % 4; }
Vec2 RdirVec(int i) { return Vec2(Rdir[i][0], Rdir[i][1]); }
Vec2 DeltaVec(int i) { return Vec2(DeltaC[i][0], DeltaC[i][1]); }

// 形状関数の自然座標微分(行が ξ,η)
Mat24 DShape4(double x, double e)
{
    Mat24 d;
    d << -(1 - e), 1 - e, 1 + e, -(1 + e),
        -(1 - x), -(1 + x), 1 + x, 1 - x;
    return d / 4;
}

Mat28 DShape8(double x, double e)
{
    Mat28 d;
    d << (1 - e) * (2 * x + e) / 4, (1 - e) * (2 * x - e) / 4, (1 + e) * (2 * x + e) / 4, (1 + e) * (2 * x - e) / 4,
        -x * (1 - e), (1 - e * e) / 2, -x * (1 + e), -(1 - e * e) / 2,
        (1 - x) * (2 * e + x) / 4, (1 + x) * (2 * e - x) / 4, (1 + x) * (2 * e + x) / 4, (1 - x) * (2 * e - x) / 4,
        -(1 - x * x) / 2, -e * (1 + x), (1 - x * x) / 2, -e * (1 - x);
    return d;
}

Mat34 NodeCoords(QuadPlateElement &el)
{
    Mat34 r;
    for (int i = 0; i < 4; i++)
        r.col(i) << el.Nodes[i]->Location.x, el.Nodes[i]->Location.y, el.Nodes[i]->Location.z;
    return r;
}

// 要素座標系の幾何と変位
struct Local
{
    Eigen::Matrix3d L;  // 行が要素座標軸
    Mat34 X, v, th;     // 節点座標、並進、回転
    double h;           // 節点1の高さ
    Mat2 ai;            // [x3-x1, x4-x2] の逆行列
    Vec2 s;             // 反り補正(法線方向の力)に対応する平均平面の傾き
    Mat24 ub;           // 反り補正後の面内変位 u + σ h s
    double delta;       // Δ_R
    double omega;       // 反り補正(面内の力 R)に対応する面内回転

    Local(QuadPlateElement &el, const QuadDisp &u)
    {
        const Mat34 r = NodeCoords(el);
        L = trans_matrix3(el.plane);
        const Vec3 origin = (r.col(0) + r.col(3)) / 2;
        X = L * (r.colwise() - origin);
        for (int i = 0; i < 4; i++)
        {
            v.col(i) = L * u.segment<3>(6 * i);
            th.col(i) = L * u.segment<3>(6 * i + 3);
        }
        h = X(2, 0);
        Mat2 a;
        a << x(2) - x(0), x(3) - x(1);
        ai = a.inverse();
        s = ai.transpose() * Vec2(v(2, 2) - v(2, 0), v(2, 3) - v(2, 1));
        delta = 0;
        omega = 0;
        for (int i = 0; i < 4; i++)
        {
            ub.col(i) = v.col(i).head<2>() + Sg[i] * h * s;
            delta += DeltaVec(i).dot(x(i));
            omega -= RdirVec(i).dot(ub.col(i));
        }
        omega /= delta;
    }
    Vec2 x(int i) const { return X.col(i).head<2>(); }
    double nz(int i) const { return Cross2(x(i) - x(Prev(i)), x(Next(i)) - x(i)); } // 節点の法線(z成分)
};

// c n_zi の面内座標に関する勾配を加える
void AddNodeNormalGradient(const Local &lc, int i, double c, Mat24 &g)
{
    const int m = Prev(i), p = Next(i);
    g.col(i) += c * Perp(lc.x(p) - lc.x(m));
    g.col(p) += c * Perp(lc.x(m) - lc.x(i));
    g.col(m) += c * Perp(lc.x(i) - lc.x(p));
}

// 平均平面の傾き s の微分による分を加える。c は s に対する共役な量
void AddSlopeGradient(const Local &lc, const Vec2 &gamma, Mat24 &g)
{
    g.col(2) -= gamma(0) * lc.s;
    g.col(0) += gamma(0) * lc.s;
    g.col(3) -= gamma(1) * lc.s;
    g.col(1) += gamma(1) * lc.s;
}

// 要素座標系での勾配(面内 g、高さ h)と、座標軸の回転に対するモーメント m0 (変位・力の分)から、全体座標の勾配を作る
QuadGradient ToGlobal(const Local &lc, const Mat24 &g, double gh, const Vec3 &m0)
{
    Mat34 G;
    G.topRows<2>() = g;
    for (int i = 0; i < 4; i++)
        G(2, i) = Sg[i] * gh / 4;
    // 要素座標の原点(節点4-1の中点)の移動。反り補正の R の式は原点の位置によるので、慣性力では 0 にならない
    const Vec2 total = g.rowwise().sum();
    G.col(0).head<2>() -= total / 2;
    G.col(3).head<2>() -= total / 2;
    Vec3 m = m0;
    for (int i = 0; i < 4; i++)
        m += lc.X.col(i).cross(Vec3(G.col(i)));

    // 法線の傾き(対角線の外積で決まる)
    const Vec2 lambda = lc.ai * Vec2(m.y(), -m.x());
    G.row(2) += Eigen::RowVector4d(-lambda(0), -lambda(1), lambda(0), lambda(1));

    // 面内の回転(x軸は辺4-1の中点から辺2-3の中点へ向かう)
    const Vec2 e = (lc.x(1) + lc.x(2) - lc.x(0) - lc.x(3)) / 2;
    const Vec2 p = Vec2(-e.y(), e.x()) / (2 * e.squaredNorm());
    G.col(1).head<2>() -= m.z() * p;
    G.col(2).head<2>() -= m.z() * p;
    G.col(0).head<2>() += m.z() * p;
    G.col(3).head<2>() += m.z() * p;
    return lc.L.transpose() * G;
}
} // namespace

QuadGradient StiffnessEnergyGradient(QuadPlateElement &el, const QuadDisp &u, double *energy)
{
    const double E = el.Mat.Young, nu = el.Mat.Poisson;
    const double tp = el.thickness.plane_thick;
    const double Ib = std::pow(el.thickness.plate_thick, 3) / 12.0;
    const Mat2 I2 = Mat2::Identity();

    const Local lc(el, u);
    const double h = lc.h, omega = lc.omega;
    const Mat24 x = lc.X.topRows<2>();

    // 節点の法線の傾き μ̂_i (法線の面内成分は h に比例) と、反り補正後の回転
    Mat24 mu, tb;
    double nz[4];
    for (int i = 0; i < 4; i++)
    {
        const Vec2 d = x.col(Next(i)) - x.col(Prev(i));
        nz[i] = lc.nz(i);
        mu.col(i) = 2 * Sg[i] / nz[i] * Vec2(-d.y(), d.x());
        tb.col(i) = lc.th.col(i).head<2>() + omega * h * mu.col(i);
    }

    // 辺の係数 (P,T,Q,R,S) と、その (X,Y,Z) に関する微分、中間節点の回転
    Mat28 beta;
    for (int i = 0; i < 4; i++)
        beta.col(i) << tb(1, i), -tb(0, i);
    double dw[4], P[4], T[4], Q[4], R[4], S[4];
    Vec2 st[4];
    Eigen::Matrix<double, 5, 3> dc[4];
    for (int k = 0; k < 4; k++)
    {
        const int i = k, j = Next(k);
        const double X = x(0, i) - x(0, j), Y = x(1, i) - x(1, j), Z = 2 * h * Sg[i];
        const double l2 = X * X + Y * Y + EdgeHeightFactor * Z * Z;
        Eigen::Matrix<double, 5, 1> co;
        co << 1.5 * X, -1.5 * Y, -0.75 * X * Y, Y * Y / 2 - X * X / 4, Y * Y / 4 - X * X / 2;
        co /= l2;
        dc[k] << 1.5, 0, 0,
            0, -1.5, 0,
            -0.75 * Y, -0.75 * X, 0,
            -X / 2, Y, 0,
            -X, Y / 2, 0;
        dc[k] = ((dc[k] - 2 * co * Eigen::RowVector3d(X, Y, EdgeHeightFactor * Z)) / l2).eval();
        P[k] = co(0);
        T[k] = co(1);
        Q[k] = co(2);
        R[k] = co(3);
        S[k] = co(4);
        dw[k] = lc.v(2, i) - lc.v(2, j);
        st[k] = tb.col(i) + tb.col(j);
        beta(0, 4 + k) = -P[k] * dw[k] - Q[k] * st[k].x() + R[k] * st[k].y();
        beta(1, 4 + k) = T[k] * dw[k] + S[k] * st[k].x() + Q[k] * st[k].y();
    }

    // 積分点の和
    Mat24 g = Mat24::Zero();   // 面内座標の勾配
    Mat24 fm = Mat24::Zero();  // 膜の節点力
    Mat28 rb = Mat28::Zero();  // 回転 β (8節点)に対する節点力
    double w_local = 0.0;
    const double gp = 1.0 / std::sqrt(3.0);
    const double Gauss[4][2] = {{-gp, -gp}, {gp, -gp}, {gp, gp}, {-gp, gp}};
    for (const auto &q : Gauss)
    {
        const Mat24 dl = DShape4(q[0], q[1]);
        const Mat2 J = dl * x.transpose();
        const double detJ = J.determinant();
        const Mat2 ji = J.inverse();
        const Mat24 gl = ji * dl;
        {
            const Mat2 H = lc.ub * gl.transpose();
            const Mat2 N = tp * Stress(H, E, nu);
            const double w = 0.5 * N.cwiseProduct(H).sum();
            fm += detJ * N * gl;
            g += detJ * (w * I2 - H.transpose() * N) * gl;
            w_local += detJ * w;
        }
        {
            const Mat28 dn = ji * DShape8(q[0], q[1]);
            const Mat2 H = beta * dn.transpose();
            const Mat2 M = Ib * Stress(H, E, nu);
            const double w = 0.5 * M.cwiseProduct(H).sum();
            rb += detJ * M * dn;
            g += detJ * (w * I2 - H.transpose() * M) * gl;
            w_local += detJ * w;
        }
    }

    // 曲げの節点力(w, θx, θy)と、辺の係数の微分による分
    Eigen::Vector4d fz = Eigen::Vector4d::Zero();
    Mat24 mb;
    for (int i = 0; i < 4; i++)
        mb.col(i) << -rb(1, i), rb(0, i);
    double gh = 0.0; // h に関する勾配
    for (int k = 0; k < 4; k++)
    {
        const int i = k, j = Next(k);
        const double r0 = rb(0, 4 + k), r1 = rb(1, 4 + k);
        const double fw = -P[k] * r0 + T[k] * r1;
        fz(i) += fw;
        fz(j) -= fw;
        const Vec2 mk(-Q[k] * r0 + S[k] * r1, R[k] * r0 + Q[k] * r1);
        mb.col(i) += mk;
        mb.col(j) += mk;

        const Eigen::RowVector3d q =
            r0 * (-dc[k].row(0) * dw[k] - dc[k].row(2) * st[k].x() + dc[k].row(3) * st[k].y()) +
            r1 * (dc[k].row(1) * dw[k] + dc[k].row(4) * st[k].x() + dc[k].row(2) * st[k].y());
        g.col(i) += q.head<2>().transpose();
        g.col(j) -= q.head<2>().transpose();
        gh += 2 * Sg[i] * q(2);
    }

    // 反り補正(面内の力 R)
    const double phi = mb.cwiseProduct(mu).sum();
    const double hr = h * phi / lc.delta;
    Mat24 fh;
    Vec2 lam = Vec2::Zero();
    for (int i = 0; i < 4; i++)
    {
        fh.col(i) = fm.col(i) - hr * RdirVec(i);
        lam += Sg[i] * fh.col(i);
        g.col(i) -= omega * hr * DeltaVec(i);
    }
    // 反り補正(法線方向の力)
    const Vec2 gamma = h * (lc.ai * lam);
    AddSlopeGradient(lc, gamma, g);
    // 節点の法線の傾き μ̂
    for (int i = 0; i < 4; i++)
    {
        const Vec2 d = 2 * omega * h * Sg[i] / nz[i] * Vec2(mb(1, i), -mb(0, i));
        g.col(Next(i)) += d;
        g.col(Prev(i)) -= d;
        AddNodeNormalGradient(lc, i, -omega * h * mb.col(i).dot(mu.col(i)) / nz[i], g);
    }
    gh += lam.dot(lc.s) + omega * phi;

    // 要素の剛性行列との照合
    const Eigen::MatrixXd K = el.StiffnessMatrix();
    const Eigen::Matrix4d Kdrill = DrillingStiffness<4>(K, lc.L.row(2).transpose());
    const Eigen::RowVector4d mz = lc.th.row(2) * Kdrill;
    w_local += 0.5 * mz.dot(lc.th.row(2));
    const double w_elem = CheckedEnergy<24>(K, u, w_local, "QuadPlateElement");
    if (energy != nullptr)
        *energy = w_elem;

    // 変位と節点力がつくるモーメント
    const Eigen::Vector4d gz(-gamma(0), -gamma(1), gamma(0), gamma(1));
    Vec3 m = Vec3::Zero();
    for (int i = 0; i < 4; i++)
    {
        const Vec3 F(fh(0, i), fh(1, i), fz(i) + gz(i));
        const Vec3 C(mb(0, i), mb(1, i), mz(i));
        m += lc.v.col(i).cross(F) + lc.th.col(i).cross(C);
    }
    return ToGlobal(lc, g, gh, m);
}

// 要素の慣性力は Tᵀ(一様な分布荷重の等価節点力) で、T は反り補正を含む(#23)。
// 仕事は、補正後の変位 ū_i + ω(-y_i, x_i) と補正前の節点力 A_i q の積の和になる。
QuadGradient InertialLoadGradient(QuadPlateElement &el, const QuadDisp &u, const Eigen::Vector3d &accel)
{
    const Local lc(el, u);
    const Vec3 q = lc.L * (el.Mat.dense * el.thickness.WeightThickness() * accel);
    const Vec2 qt = q.head<2>();
    const Vec2 d13 = lc.x(2) - lc.x(0), d24 = lc.x(3) - lc.x(1);
    const double twice_area = Cross2(d13, d24);

    double area[4], b[4], sum_b = 0, mo = 0; // 節点の負担面積 ∫N_i dA、節点の仕事/面積、面内回転に対するモーメント
    Vec2 sum_sa = Vec2::Zero();
    Vec3 fq = Vec3::Zero();
    Mat34 ut;
    for (int i = 0; i < 4; i++)
    {
        area[i] = (twice_area + lc.nz(i)) / 12;
        const Vec2 spin(-lc.X(1, i), lc.X(0, i));
        ut.col(i) << lc.ub.col(i) + lc.omega * spin, lc.v(2, i);
        b[i] = ut.col(i).dot(q);
        sum_b += b[i];
        mo += area[i] * qt.dot(spin);
        sum_sa += Sg[i] * area[i] * qt;
        fq += area[i] * ut.col(i);
    }

    Mat24 g = Mat24::Zero();
    g.col(2) += sum_b / 12 * Perp(d24);
    g.col(0) -= sum_b / 12 * Perp(d24);
    g.col(3) -= sum_b / 12 * Perp(d13);
    g.col(1) += sum_b / 12 * Perp(d13);
    for (int i = 0; i < 4; i++)
    {
        AddNodeNormalGradient(lc, i, b[i] / 12, g);
        g.col(i) += lc.omega * area[i] * Vec2(qt.y(), -qt.x()); // ω(-dy_i, dx_i)
        g.col(i) -= mo * lc.omega / lc.delta * DeltaVec(i);     // dω (Σσ_i g_i = 0 なので s は ω に影響しない)
    }
    const Vec2 gamma = lc.h * (lc.ai * sum_sa);
    AddSlopeGradient(lc, gamma, g);

    const Eigen::Vector4d gz(-gamma(0), -gamma(1), gamma(0), gamma(1));
    Vec3 m = q.cross(fq);
    for (int i = 0; i < 4; i++)
    {
        const Vec2 ft = area[i] * qt - mo / lc.delta * RdirVec(i);
        m += lc.v.col(i).cross(Vec3(ft.x(), ft.y(), area[i] * q.z() + gz(i)));
    }
    return ToGlobal(lc, g, sum_sa.dot(lc.s), m);
}

QuadGradient AreaLoadGradient(QuadPlateElement &el, const QuadDisp &u, const std::vector<Vector> &load_vecs, bool follow_normal)
{
    if (load_vecs.size() != 4)
        throw std::invalid_argument("PlateSensitivity: QuadPlateElement needs 4 area load vectors");
    const Mat34 r = NodeCoords(el);
    const Vec3 d13 = r.col(2) - r.col(0), d24 = r.col(3) - r.col(1);
    const Vec3 n = d13.cross(d24);
    const Vec3 ez = n.normalized();

    Mat34 p, ut;
    Eigen::Vector4d pn = Eigen::Vector4d::Zero();
    for (int i = 0; i < 4; i++)
    {
        p.col(i) = load_vecs[i].toEigen();
        ut.col(i) = u.segment<3>(6 * i);
        if (follow_normal)
            pn(i) = NormalComponent(load_vecs[i], ez);
    }

    // 仕事 W = ez·V, V = Σ_gp w (u·p) (∂r/∂ξ × ∂r/∂η)。detJ は要素平面への射影の面積比
    const double gp3 = std::sqrt(3.0 / 5.0);
    const double pts[3] = {-gp3, 0, gp3}, wts[3] = {5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0};
    QuadGradient g = QuadGradient::Zero();
    Vec3 dez = Vec3::Zero(); // ez に関する勾配
    for (int a = 0; a < 3; a++)
        for (int b = 0; b < 3; b++)
        {
            const Eigen::Vector4d N = ShapeFunction4(pts[a], pts[b]);
            const Mat24 dl = DShape4(pts[a], pts[b]);
            const Vec3 rx = r * dl.row(0).transpose(), re = r * dl.row(1).transpose();
            const Vec3 nr = rx.cross(re), up = ut * N;
            const double w = wts[a] * wts[b], c = w * up.dot(p * N);
            const Vec3 gx = c * re.cross(ez), ge = c * ez.cross(rx);
            g += gx * dl.row(0) + ge * dl.row(1);
            dez += c * nr;
            if (follow_normal)
                dez += w * nr.dot(ez) * N.dot(pn) * up;
        }
    const Vec3 t = (dez - ez.dot(dez) * ez) / n.norm();
    g.col(2) += d24.cross(t);
    g.col(0) -= d24.cross(t);
    g.col(3) += t.cross(d13);
    g.col(1) -= t.cross(d13);
    return g;
}
} // namespace PlateSensitivity
