#ifndef _PLATE_SENSITIVITY_COMMON_
#define _PLATE_SENSITIVITY_COMMON_

// TriPlateSensitivity.cpp と QuadPlateSensitivity.cpp だけで使う共通の小さな関数

#include <cmath>
#include <stdexcept>
#include <string>

#include <Eigen/Dense>

#include "Elements/Elements.h"

namespace PlateSensitivity
{
namespace detail
{
// 等方の平面応力の構成則を対称テンソル(2×2)に掛ける: 変位勾配 H(u_α,β) → 応力
inline Eigen::Matrix2d Stress(const Eigen::Matrix2d &H, double E, double nu)
{
    const double c = E / (1.0 - nu * nu);
    const double shear = c * (1.0 - nu) / 2.0 * (H(0, 1) + H(1, 0));
    Eigen::Matrix2d S;
    S << c * (H(0, 0) + nu * H(1, 1)), shear,
        shear, c * (nu * H(0, 0) + H(1, 1));
    return S;
}

// 外積の z 成分と、その第1引数に関する勾配 ∂cross2(a,b)/∂a (第2引数に関する勾配は -Perp(a))
inline double Cross2(const Eigen::Vector2d &a, const Eigen::Vector2d &b) { return a.x() * b.y() - a.y() * b.x(); }
inline Eigen::Vector2d Perp(const Eigen::Vector2d &b) { return Eigen::Vector2d(b.y(), -b.x()); }

// 要素剛性行列(全体座標)から、法線まわりの回転どうしの剛性(ドリリング剛性) N×N を取り出す
template <int N>
Eigen::Matrix<double, N, N> DrillingStiffness(const Eigen::MatrixXd &K, const Eigen::Vector3d &ez)
{
    Eigen::Matrix<double, N, N> k;
    for (int i = 0; i < N; i++)
        for (int j = 0; j < N; j++)
            k(i, j) = ez.dot(K.block<3, 3>(6 * i + 3, 6 * j + 3) * ez);
    return k;
}

// 感度の式が持つひずみエネルギーと、要素の剛性行列によるひずみエネルギーを照合する。
// 要素側の定式化(剛性係数、反り補正など)が変わり、感度の式と合わなくなったことを検出する。
template <int M>
double CheckedEnergy(const Eigen::MatrixXd &K, const Eigen::Matrix<double, M, 1> &u, double energy, const char *name)
{
    const double expected = 0.5 * u.dot(K * u);
    const double scale = 0.5 * u.cwiseAbs().dot(K.cwiseAbs() * u.cwiseAbs());
    if (!(std::abs(expected - energy) <= 1e-9 * scale))
        throw std::runtime_error(std::string("PlateSensitivity: ") + name +
                                 " stiffness does not match the formulation differentiated here");
    return expected;
}

// 法線方向の荷重の大きさ(符号付き)。法線方向でなければ例外
inline double NormalComponent(const Vector &load, const Eigen::Vector3d &ez)
{
    const Eigen::Vector3d p = load.toEigen();
    const double c = p.dot(ez);
    if ((p - c * ez).norm() > 1e-6 * p.norm())
        throw std::invalid_argument("PlateSensitivity: follow_normal requires a load normal to the element");
    return c;
}
} // namespace detail
} // namespace PlateSensitivity

#endif
