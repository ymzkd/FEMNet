#ifndef _FELINEARSTATICOP_
#define _FELINEARSTATICOP_

#ifndef SWIG
#include <unordered_map>
#endif

#include "FEAnalysis.h"

struct LinearStaticDeformFactor;
class ReducedSystem;

// Static Solver Package
class FELinearStaticOp : public FEDeformOperator
{
private:
    bool m_computed = false;

    // 状態依存要素(非抗圧トラス等)の解析状態。要素内の可変状態ではなく
    // Operatorが唯一の保存場所として所有する。Compute()の反復で更新され、
    // 別ケースの解析後もこのケースの応力を正しく復元できる。
    ElementStates m_states;

    // 梁要素に効く荷重の索引。部材内の応力・変位を求めるときに、全荷重を走査せずに引く。
    // 解析のときに loads から作るので、解析後に loads を変えても、解き直すまで反映されない
    std::unordered_map<int, std::vector<std::shared_ptr<BeamLoadBase>>> m_beam_loads; // 要素Id → 部材荷重
    std::vector<std::shared_ptr<InertialForce>> m_inertial_loads;                     // 全ての梁に効く荷重

    void IndexBeamLoads();

    // 梁要素に効く荷重を順に f へ渡す(慣性力は等分布の部材荷重にする)
    template <class F>
    void ForEachBeamLoad(BeamElement *beam, F &&f) const;

    // Compute() と ComputeAll() の共通処理。ops は同じモデルを参照し、空でないこと
    static void SolveAll(const std::vector<FELinearStaticOp *> &ops);

    // このケースを解く。initial_solver / initial_mij は全要素が機能する状態の剛性の分解
    void Solve(const ReducedSystem &rs, ISparseSolver &initial_solver,
               const Eigen::SparseMatrix<double> &initial_mij);

public:
    std::vector<std::shared_ptr<LoadBase>> loads;
    std::vector<Displacement> displace;
    std::vector<NodeLoad> react_force;

    // 直近のCompute()における状態依存要素の反復回数
    int Iterations = 0;
    // 状態依存要素の反復が収束したか(最大反復数到達でfalse)
    bool Converged = true;

    FELinearStaticOp(
        std::shared_ptr<FEModel> model,
        std::vector<std::shared_ptr<LoadBase>> loads)
        : FEDeformOperator(model), loads(loads) {
          };

    // 荷重組み合わせ(ケースOp+係数のリスト)を、係数倍した荷重を連結した
    // 単一の静的荷重ケースとして構築する。
    // 状態依存要素(引張専用トラス等)を含むモデルでは、結果の重ね合わせ
    // (LinearStaticCombinationOperator)の代わりにこちらを使用する。
    static std::shared_ptr<FELinearStaticOp> FromCombination(
        std::shared_ptr<FEModel> model,
        const std::vector<LinearStaticDeformFactor>& cases);

    bool Computed() { return m_computed; }

    // 状態依存要素の反復解法による線形静的解析。
    // 要素状態(m_states)はOperatorが所有し、組立時にFEModelへ明示的に渡す。
    // 結果は、この時点の loads に対するもの。後から loads を変えたときは解き直すこと
    void Compute();

    // 同じモデルの複数の荷重ケースをまとめて解く。結果は各ケースで Compute() を呼んだ場合と同じ。
    // 剛性行列の組立と分解を全ケースで1回にする(状態依存要素の状態が変わったケースの
    // 2回目以降の反復だけは、ケースごとに組み直す)。計算済みのケースも解き直す
    static void ComputeAll(const std::vector<std::shared_ptr<FELinearStaticOp>> &ops);

    // 状態依存要素の収束時状態を返す(未登録・非状態依存要素はtrue)
    bool GetElementState(int eid) const { return m_states.Get(eid); }

    BeamStressData GetBeamStress(int eid, double p) override;

    // 要素に効く荷重を引くのを点ごとに繰り返さず、1回で全点の応力を求める
    std::vector<BeamStressData> GetBeamStresses(int eid, const std::vector<double>& ps) override;

    /// <summary>
    /// Obtain stress data for plate elements
    /// </summary>
    /// <param name="eid">element index</param>
    /// <param name="xi">
    /// xi for square isoparametric elements and L1 for triangular element
    /// area coordinate system in the first parameter.
    /// </param>
    /// <param name="eta">
    /// eta for square isoparametric elements and L2 for triangular element
    /// area coordinate system in the second parameter.
    /// </param>
    /// <returns>Plate element stress data</returns>
    PlateStressData GetPlateStressData(int eid, double xi, double eta) override;

    std::vector<NodeLoadData> GetPlateNodalForces(int eid, bool local) override;

    Displacement GetBeamDisplace(int eid, double p) override;

    // FEDeformCase を介して継承されました
    std::vector<Displacement> GetDisplacements() override;

    std::vector<NodeLoad> GetReactForces() override;
}; // FELinearStaticOp

struct LinearStaticDeformFactor
{
public:
    std::shared_ptr<FELinearStaticOp> op;
    double factor;
    LinearStaticDeformFactor() : op(nullptr), factor(0.0) {};
    LinearStaticDeformFactor(std::shared_ptr<FELinearStaticOp> op, double factor)
        : op(op), factor(factor) {
          };
};

class LinearStaticCombinationOperator : public FEDeformOperator
{
public:
    std::vector<LinearStaticDeformFactor> cases;
    LinearStaticCombinationOperator() {};

    LinearStaticCombinationOperator(
        std::shared_ptr<FEModel> model,
        std::vector<LinearStaticDeformFactor> cases)
        : FEDeformOperator(model), cases(cases) {
          };

    // FEDeformCase を介して継承されました
    BeamStressData GetBeamStress(int eid, double p) override;

    std::vector<BeamStressData> GetBeamStresses(int eid, const std::vector<double>& ps) override;

    // 各LinearStaticDeformFactorのインデックスに対応する応力を返す
    std::vector<BeamStressData> GetBeamStressComponents(int eid, double p);

    // GetBeamStressComponents の複数点版。戻り値は [点(psの並び)][LinearStaticDeformFactorのインデックス]
    std::vector<std::vector<BeamStressData>> GetBeamStressesComponents(int eid, const std::vector<double>& ps);

    PlateStressData GetPlateStressData(int eid, double xi, double eta) override;

    // 各LinearStaticDeformFactorのインデックスに対応する応力を返す
    std::vector<PlateStressData> GetPlateStressDataComponents(int eid, double xi, double eta);

    std::vector<NodeLoadData> GetPlateNodalForces(int eid, bool local) override;

    Displacement GetBeamDisplace(int eid, double p) override;

    std::vector<Displacement> GetDisplacements() override;

    std::vector<NodeLoad> GetReactForces() override;

}; // StaticCombinationOperator

#endif
