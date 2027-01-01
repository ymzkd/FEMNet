#ifndef _SHAPE_SENSITIVITY_
#define _SHAPE_SENSITIVITY_

// 【実験的機能】線形静的解析のひずみエネルギーの形状感度。
// CMake オプション FEMNET_EXPERIMENTAL_SENSITIVITY=ON のときだけビルドされる。
//
//   U  = ½ uᵀ K u,  K u = f
//   U' = Σ_e ( u_eᵀ f_e' − ½ u_eᵀ K_e' u_e )
//
// 随伴解析が要らず、解析済みの変位だけから全節点の座標(XYZ)に関する感度が一度に求まる。
//
// 対応する範囲:
//  - 要素: TriPlateElement(DKT)、QuadPlateElement(DKQ)。剛性係数を設定していないもの
//  - 荷重: NodeLoad(形状によらず一定)、InertialForce、PlateLoad
//  - 支点: 固定(変位0)、支点ばね(SupportSpringElement、形状によらず一定)
// 上記以外の要素・荷重と剛床(RigidLink)を含むモデルは、感度が誤った値になるので例外を投げる。

#include <memory>
#include <vector>

#include "FELinearStaticOp.h"

class ShapeSensitivity
{
private:
    std::shared_ptr<FELinearStaticOp> m_op;
    std::vector<std::shared_ptr<PlateLoad>> m_normal_loads;
    bool m_computed = false;
    double m_strain_energy = 0.0;
    std::vector<Vector> m_gradient;

public:
    // op は Compute() 済みであること
    explicit ShapeSensitivity(std::shared_ptr<FELinearStaticOp> op) : m_op(op) {};

    // 荷重 load を、向きが面の法線に追従する圧力として扱う。
    // 指定しない PlateLoad は、向きと大きさ(単位面積あたり)が全体座標で一定の荷重とする
    // (PlateLoad は local=true で作っても、作成時に全体座標の向きに変換されるため区別できない)
    void SetNormalPressure(std::shared_ptr<PlateLoad> load) { m_normal_loads.push_back(load); }

    void Compute();

    double StrainEnergy() const;                 // ½ uᵀ K u (支点ばねの分を含む)
    const std::vector<Vector> &Gradient() const; // dU/d(x,y,z)。FEModel::Nodes と同じ並び
};

// 節点の座標を変えたあと、板要素の要素座標系を作り直す(要素座標系は要素の作成時にだけ計算されるため)。
void UpdatePlateElementPlanes(FEModel &model);

#endif
