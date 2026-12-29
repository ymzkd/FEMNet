#ifndef _PLATE_SENSITIVITY_
#define _PLATE_SENSITIVITY_

// 【実験的機能】板要素(DKT/DKQ)の形状感度。
// 節点座標 r に対する次の量の勾配を、式を展開した解析的な微分で求める。
//   剛性:  ∂(½ uᵀ K_e u)/∂r
//   荷重:  ∂(uᵀ f_e)/∂r
// いずれも節点変位 u を固定した偏微分で、戻り値は 3×節点数(列が節点、行が全体座標のXYZ)。
//
// 前提:
//  - 等方材料。要素の面内回転の剛性(ドリリング剛性) k_θ は数値安定のための値なので、定数とみなして微分しない。
//  - 四角形要素は、StiffnessMatrix() と InertialForceToNodeLoadData() の現在の式をそのまま微分する。
//    要素側の式が変わったときは、対応する箇所(QuadPlateSensitivity.cpp に明記)も直す必要がある。
//    式が食い違ったまま使わないように、ひずみエネルギーを要素の剛性行列と照合し、合わなければ例外を投げる。

#include <vector>

#include <Eigen/Dense>

#include "Elements/Elements.h"

namespace PlateSensitivity
{
using TriGradient = Eigen::Matrix3d;               // 3×3
using QuadGradient = Eigen::Matrix<double, 3, 4>;  // 3×4
using TriDisp = Eigen::Matrix<double, 18, 1>;      // 全体座標の節点変位
using QuadDisp = Eigen::Matrix<double, 24, 1>;

// ひずみエネルギー ½ uᵀ K_e u の勾配。energy が null でなければ値も返す
TriGradient StiffnessEnergyGradient(TriPlateElement &el, const TriDisp &u, double *energy = nullptr);
QuadGradient StiffnessEnergyGradient(QuadPlateElement &el, const QuadDisp &u, double *energy = nullptr);

// 慣性力(InertialForceToNodeLoadData)の仕事 uᵀ f_e の勾配。加速度 accel は全体座標で一定
TriGradient InertialLoadGradient(TriPlateElement &el, const TriDisp &u, const Eigen::Vector3d &accel);
QuadGradient InertialLoadGradient(QuadPlateElement &el, const QuadDisp &u, const Eigen::Vector3d &accel);

// 面荷重(AreaForceToNodeLoadData)の仕事 uᵀ f_e の勾配。load_vecs は節点ごとの単位面積あたりの力(全体座標)。
// follow_normal=false: 荷重の向きは全体座標で固定(形が変わっても load_vecs は一定)
// follow_normal=true : 荷重は面の法線方向で、向きが面に追従する(圧力)。load_vecs は法線方向でなければならない
TriGradient AreaLoadGradient(TriPlateElement &el, const TriDisp &u, const std::vector<Vector> &load_vecs, bool follow_normal = false);
QuadGradient AreaLoadGradient(QuadPlateElement &el, const QuadDisp &u, const std::vector<Vector> &load_vecs, bool follow_normal = false);
} // namespace PlateSensitivity

#endif
