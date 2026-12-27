#include "FELinearStaticOp.h"
#include "ReducedSystem.h"

namespace
{
// 全体剛性行列を縮約して分解し、分解済みのソルバーを返す。
// mij: 縮約空間×固定ブロック(反力計算用)
std::unique_ptr<ISparseSolver> Factorize(const Eigen::SparseMatrix<double> &full_stiffmat,
                                         const ReducedSystem &rs, FEModel &model,
                                         Eigen::SparseMatrix<double> &mij)
{
    Eigen::SparseMatrix<double> mii;
    rs.Reduce(full_stiffmat, mii, &mij);

    // MKL Pardisoは剛性が全く付かない自由度(構造的にゼロの行)を含む行列を渡すと
    // 戻り値を返さずにアクセス違反で落ちるため、分解前に対角を検査する。
    // (トラスのみが接続する節点の回転、どの要素にも接続していない節点など)
    Eigen::VectorXd kdiag = mii.diagonal();
    for (Eigen::Index i = 0; i < kdiag.size(); i++)
    {
        if (kdiag(i) > 0.0)
            continue;
        throw std::runtime_error(
            "FELinearStaticOp::Compute: DOF(s) with no stiffness (" + DescribeReducedDOF(rs, (int)i, model) +
            "). Check its supports and connected elements.");
    }

    // 分解に失敗した状態でsolve()を呼ぶと不正メモリアクセスでプロセスごと
    // 落ちるため、必ず成否を確認してから解く。
    auto solver = createSolver();
    if (!solver->compute(mii))
        throw std::runtime_error(
            "FELinearStaticOp::Compute: stiffness factorization failed (singular or not positive definite).");
    return solver;
}
} // namespace

void FELinearStaticOp::Compute()
{
    SolveAll({this});
}

void FELinearStaticOp::ComputeAll(const std::vector<std::shared_ptr<FELinearStaticOp>> &ops)
{
    std::vector<FELinearStaticOp *> targets;
    for (const auto &op : ops)
    {
        if (op == nullptr)
            throw std::invalid_argument("ComputeAll: operator is null");
        if (op->model != ops[0]->model)
            throw std::invalid_argument("ComputeAll: all operators must share the same model");
        targets.push_back(op.get());
    }
    if (!targets.empty())
        SolveAll(targets);
}

// 剛性行列は荷重によらず、どのケースも全要素が規定剛性で機能する状態から始まるので、
// 最初の組立・縮約・分解を全ケースで共有する。
void FELinearStaticOp::SolveAll(const std::vector<FELinearStaticOp *> &ops)
{
    FEModel &m = *ops[0]->model;
    const ElementStates initial_states;
    const Eigen::SparseMatrix<double> full_stiffmat = m.AssembleStiffnessMatrix(&initial_states);

    // 自由度の分類は剛性行列を用いるため、組立後に構築する
    const ReducedSystem rs(m, full_stiffmat);

    Eigen::SparseMatrix<double> mij;
    const std::unique_ptr<ISparseSolver> solver = Factorize(full_stiffmat, rs, m, mij);

    for (FELinearStaticOp *op : ops)
        op->Solve(rs, *solver, mij);
}

// 状態依存要素(引張専用トラス等)を考慮した反復解法による線形静的解析。
// 要素状態はOperator(m_states)が所有し、剛性組立時にFEModelへ明示的に渡す。
// 1回目の反復は渡された分解を使い、要素の状態が変わったときだけ剛性を組み直して分解する。
// 収束時は Iterations に反復回数が入り Converged=true、
// 最大反復数に達した場合は Converged=false となる。
void FELinearStaticOp::Solve(const ReducedSystem &rs, ISparseSolver &initial_solver,
                             const Eigen::SparseMatrix<double> &initial_mij)
{
    const int max_iter = 100;
    FEModel &m = *model;
    const int full_size = (int)m.Nodes.size() * 6;

    Eigen::VectorXd force_vec = m.AssembleLoadVector(loads);
    Eigen::VectorXd residual_vec = force_vec;
    Eigen::VectorXd disp_vec = Eigen::VectorXd::Zero(full_size);

    // 状態依存要素の状態を初期化 (規定剛性で機能する状態へ)
    m_states.Clear();

    // この反復で使う分解。2回目以降は、このケースの状態で組み直したもの(updated_*)に替わる
    ISparseSolver *solver = &initial_solver;
    const Eigen::SparseMatrix<double> *mij = &initial_mij;
    Eigen::SparseMatrix<double> updated_stiffmat, updated_mij;
    std::unique_ptr<ISparseSolver> updated_solver;

    int iter_result = -max_iter;
    for (int iter = 0; iter < max_iter; iter++)
    {
        if (iter > 0)
        {
            updated_solver = Factorize(updated_stiffmat, rs, m, updated_mij);
            solver = updated_solver.get();
            mij = &updated_mij;
        }

        Eigen::VectorXd f_input, f_fix;
        rs.ReduceVector(residual_vec, f_input, f_fix);

        // Solve
        Eigen::VectorXd d_result = solver->solve(f_input);
        Eigen::VectorXd r_fix = mij->transpose() * d_result - f_fix;

        // 変形データ整理
        disp_vec += rs.ExpandVector(d_result, full_size);
        displace.clear();
        for (size_t i = 0; i < m.Nodes.size(); i++)
        {
            int pos = i * 6;
            displace.push_back(Displacement(disp_vec[pos], disp_vec[pos + 1], disp_vec[pos + 2], disp_vec[pos + 3], disp_vec[pos + 4], disp_vec[pos + 5]));
        }

        // 反力データ整理(ばね反力は全体変位から求めるため変形の整理後に行う)
        // 出力するのはユーザーが支点指定した自由度(固定・ばね)のみ。剛性が付かないために
        // 自動拘束された回転自由度は支点ではないため反力に含めない。
        Eigen::VectorXd r = Eigen::VectorXd::Zero(full_size);
        for (size_t i = 0; i < rs.fixed_indices.size(); i++)
            r(rs.fixed_indices[i]) = r_fix(i);
        m.AddSpringReactions(disp_vec, r);
        react_force = m.CollectReactions(r);

        // 判定と更新
        // 状態依存要素の次状態を判定し、状態変化があれば剛性を再構築する
        bool any_change = false;
        for (size_t i = 0; i < m.Elements.size(); i++)
        {
            if (auto sde = std::dynamic_pointer_cast<IStateDependentElement>(m.Elements[i]))
            {
                bool current = m_states.Get((int)i);
                bool next = sde->NextState(displace, current);
                if (next != current)
                {
                    m_states.Set((int)i, next);
                    any_change = true;
                }
            }
        }

        if (!any_change)
        {
            iter_result = iter + 1; // 収束判定: 状態変化なしなら終了
            break;
        }
        updated_stiffmat = m.AssembleStiffnessMatrix(&m_states); // 状態変化あり: 剛性行列を再構築
        residual_vec = force_vec - updated_stiffmat.selfadjointView<Eigen::Upper>() * disp_vec; // 内力を再計算
    }

    Converged = iter_result > 0;
    Iterations = iter_result > 0 ? iter_result : -iter_result;
    m_computed = true;
}

std::shared_ptr<FELinearStaticOp> FELinearStaticOp::FromCombination(
    std::shared_ptr<FEModel> model,
    const std::vector<LinearStaticDeformFactor>& cases)
{
    std::vector<std::shared_ptr<LoadBase>> merged;
    for (const auto& c : cases)
    {
        if (c.op == nullptr)
            throw std::invalid_argument("FromCombination: case operator is null");
        for (const auto& load : c.op->loads)
            merged.push_back(load->scaled(c.factor));
    }
    return std::make_shared<FELinearStaticOp>(model, merged);
}

BeamStressData FELinearStaticOp::GetBeamStress(int eid, double p)
{
    return GetBeamStresses(eid, {p})[0];
}

std::vector<BeamStressData> FELinearStaticOp::GetBeamStresses(int eid, const std::vector<double>& ps)
{
    if (!m_computed)
        throw std::runtime_error("FELinearStaticOP: need to call compute()");

    BarElementBase *be = dynamic_cast<BarElementBase *>(model->Elements[eid].get());

    if (auto sde = std::dynamic_pointer_cast<IStateDependentElement>(model->Elements[eid]))
    {
        // Operatorが所有するこのケースの収束時状態で応力を復元する
        BeamStress b_strs = sde->tangent_stress(
            displace[be->Nodes[0]->id], displace[be->Nodes[1]->id], m_states.Get(eid));
        std::vector<BeamStressData> strs;
        strs.reserve(ps.size());
        for (double p : ps)
            strs.push_back(b_strs.Interpolate(p));
        return strs;
    }

    // BeamElement* elm = GetBeamElement(eid);
    BeamStress b_strs = be->stress(displace[be->Nodes[0]->id], displace[be->Nodes[1]->id]);
    std::vector<BeamStressData> strs;
    strs.reserve(ps.size());
    for (double p : ps)
        strs.push_back(b_strs.Interpolate(p));

    // Add beam stresses due to beam loads
    BeamElement *beamElement = dynamic_cast<BeamElement *>(be);
    if (beamElement != nullptr)
    {
        for (const auto &l : loads)
        {
            // 慣性力は、この要素の等分布の部材荷重として足す
            if (auto inertial = std::dynamic_pointer_cast<InertialForce>(l))
            {
                for (const auto &bl : inertial->ToBeamLoads(beamElement))
                    for (size_t i = 0; i < ps.size(); i++)
                        strs[i] += bl->GetBeamStress(ps[i]);
                continue;
            }

            // BeamLoadBase* bpl = dynamic_cast<BeamLoadBase*>(l);
            std::shared_ptr<BeamLoadBase> bpl = std::dynamic_pointer_cast<BeamLoadBase>(l);
            if (bpl == NULL)
                continue;
            if (bpl->element->id != beamElement->id)
                continue;
            for (size_t i = 0; i < ps.size(); i++)
                strs[i] += bpl->GetBeamStress(ps[i]);
        }
    }
    return strs;
}

PlateStressData FELinearStaticOp::GetPlateStressData(int eid, double xi, double eta)
{
    if (!m_computed)
        throw std::runtime_error("FELinearStaticOP: need to call compute()");

    PlateStressData data;
    if (model->Elements[eid]->Type() == ElementType::DKT)
    {
        TriPlateElement *el = dynamic_cast<TriPlateElement *>(model->Elements[eid].get());
        data = el->stress(displace[el->Nodes[0]->id], displace[el->Nodes[1]->id],
                          displace[el->Nodes[2]->id], xi, eta);
    }
    else if (model->Elements[eid]->Type() == ElementType::DKQ)
    {
        QuadPlateElement *el = dynamic_cast<QuadPlateElement *>(model->Elements[eid].get());
        data = el->stress(displace[el->Nodes[0]->id], displace[el->Nodes[1]->id],
                          displace[el->Nodes[2]->id], displace[el->Nodes[3]->id], xi, eta);
    }
    return data;
}

std::vector<NodeLoadData> FELinearStaticOp::GetPlateNodalForces(int eid, bool local)
{
    if (!m_computed)
        throw std::runtime_error("FELinearStaticOP: need to call compute()");

    if (model->Elements[eid]->Type() == ElementType::DKT)
    {
        TriPlateElement *el = dynamic_cast<TriPlateElement *>(model->Elements[eid].get());
        return el->NodalForces(displace[el->Nodes[0]->id], displace[el->Nodes[1]->id],
                               displace[el->Nodes[2]->id], local);
    }
    else if (model->Elements[eid]->Type() == ElementType::DKQ)
    {
        QuadPlateElement *el = dynamic_cast<QuadPlateElement *>(model->Elements[eid].get());
        return el->NodalForces(displace[el->Nodes[0]->id], displace[el->Nodes[1]->id],
                               displace[el->Nodes[2]->id], displace[el->Nodes[3]->id], local);
    }
    return std::vector<NodeLoadData>();
}

Displacement FELinearStaticOp::GetBeamDisplace(int eid, double p)
{
    if (!m_computed)
        throw std::runtime_error("FELinearStaticOP: need to call compute()");

    BeamElement *elm = model->GetBeamElement(eid);
    Displacement disp = elm->DisplaceAt(
        displace[elm->Nodes[0]->id], displace[elm->Nodes[1]->id], p);

    // BeamStressData strs = b_strs.Interpolate(p);
    for (const auto &l : loads)
    {
        // 慣性力は、この要素の等分布の部材荷重として足す(軸方向は部材荷重と同じく未対応)
        if (auto inertial = std::dynamic_pointer_cast<InertialForce>(l))
        {
            for (const auto &bl : inertial->ToBeamLoads(elm))
                if (bl->axis != BeamLoadAxis::XAxis)
                    disp += bl->GetDisplacement(p);
            continue;
        }

        std::shared_ptr<BeamLoadBase> bpl = std::dynamic_pointer_cast<BeamLoadBase>(l);
        if (bpl == NULL)
            continue;
        if (bpl->element->id != elm->id)
            continue;

        // Not Implemented
        if (bpl->axis == BeamLoadAxis::XAxis)
            continue;

        Displacement disp_i = bpl->GetDisplacement(p);
        disp = Displacement(
            disp.Dx() + disp_i.Dx(),
            disp.Dy() + disp_i.Dy(),
            disp.Dz() + disp_i.Dz(),
            disp.Rx() + disp_i.Rx(),
            disp.Ry() + disp_i.Ry(),
            disp.Rz() + disp_i.Rz());
    }
    return disp;
}

std::vector<Displacement> FELinearStaticOp::GetDisplacements()
{
    if (!m_computed)
        throw std::runtime_error("FELinearStaticOP: need to call compute()");

    return this->displace;
}

std::vector<NodeLoad> FELinearStaticOp::GetReactForces()
{
    if (!m_computed)
        throw std::runtime_error("FELinearStaticOP: need to call compute()");

    return this->react_force;
}

BeamStressData LinearStaticCombinationOperator::GetBeamStress(int eid, double p)
{
    return GetBeamStresses(eid, {p})[0];
}

std::vector<BeamStressData> LinearStaticCombinationOperator::GetBeamStresses(int eid, const std::vector<double>& ps)
{
    std::vector<BeamStressData> data(ps.size());
    for (LinearStaticDeformFactor op : this->cases)
    {
        if (!op.op->Computed())
            throw std::runtime_error("FELinearStaticOP: need to call compute()");

        std::vector<BeamStressData> s = op.op->GetBeamStresses(eid, ps);
        for (size_t i = 0; i < ps.size(); i++)
            data[i] += op.factor * s[i];
    }
    return data;
}

std::vector<BeamStressData> LinearStaticCombinationOperator::GetBeamStressComponents(int eid, double p)
{
    return GetBeamStressesComponents(eid, {p})[0];
}

std::vector<std::vector<BeamStressData>> LinearStaticCombinationOperator::GetBeamStressesComponents(
    int eid, const std::vector<double>& ps)
{
    std::vector<std::vector<BeamStressData>> results(ps.size());
    for (auto &c : cases)
    {
        std::vector<BeamStressData> s = c.op->GetBeamStresses(eid, ps);
        for (size_t i = 0; i < ps.size(); i++)
        {
            s[i] *= c.factor; // 係数を適用
            results[i].push_back(s[i]);
        }
    }
    return results;
}

PlateStressData LinearStaticCombinationOperator::GetPlateStressData(int eid, double xi, double eta)
{
    PlateStressData data;
    for (LinearStaticDeformFactor op : this->cases)
    {
        if (!op.op->Computed())
            throw std::runtime_error("FELinearStaticOP: need to call compute()");

        data += op.factor * op.op->GetPlateStressData(eid, xi, eta);
    }

    return data;
}

std::vector<PlateStressData> LinearStaticCombinationOperator::GetPlateStressDataComponents(int eid, double xi, double eta)
{
    std::vector<PlateStressData> results;
    for (auto &c : cases)
    {
        PlateStressData s = c.op->GetPlateStressData(eid, xi, eta);
        s *= c.factor; // 演算子オーバーロード
        results.push_back(s);
    }
    return results;
}

std::vector<NodeLoadData> LinearStaticCombinationOperator::GetPlateNodalForces(int eid, bool local)
{
    // 合成節点変位 u_combined から f = K_e * u_combined を計算（f は u に線形なので厳密）
    std::vector<Displacement> disp = GetDisplacements();

    if (model->Elements[eid]->Type() == ElementType::DKT)
    {
        TriPlateElement *el = dynamic_cast<TriPlateElement *>(model->Elements[eid].get());
        return el->NodalForces(disp[el->Nodes[0]->id], disp[el->Nodes[1]->id],
                               disp[el->Nodes[2]->id], local);
    }
    else if (model->Elements[eid]->Type() == ElementType::DKQ)
    {
        QuadPlateElement *el = dynamic_cast<QuadPlateElement *>(model->Elements[eid].get());
        return el->NodalForces(disp[el->Nodes[0]->id], disp[el->Nodes[1]->id],
                               disp[el->Nodes[2]->id], disp[el->Nodes[3]->id], local);
    }
    return std::vector<NodeLoadData>();
}

Displacement LinearStaticCombinationOperator::GetBeamDisplace(int eid, double p)
{
    Displacement disp;
    for (LinearStaticDeformFactor op : this->cases)
    {
        if (!op.op->Computed())
            throw std::runtime_error("FELinearStaticOP: need to call compute()");

        disp += op.factor * op.op->GetBeamDisplace(eid, p);
    }
    return disp;
}

std::vector<Displacement> LinearStaticCombinationOperator::GetDisplacements()
{
    std::vector<Displacement> disp(model->NodeNum());
    for (LinearStaticDeformFactor op : this->cases)
    {
        if (!op.op->Computed())
            throw std::runtime_error("FELinearStaticOP: need to call compute()");

        std::vector<Displacement> d = op.op->GetDisplacements();
        for (size_t i = 0; i < d.size(); i++)
            disp[i] += d[i] * op.factor;
    }
    return disp;
}

std::vector<NodeLoad> LinearStaticCombinationOperator::GetReactForces()
{
    std::vector<NodeLoad> combined_react;
    for (const auto &case_factor : cases)
    {
        if (!case_factor.op->Computed())
            throw std::runtime_error("FELinearStaticOP: need to call compute()");

        auto react = case_factor.op->GetReactForces();
        for (size_t i = 0; i < react.size(); i++)
        {
            // インデックスが一致する場合の高速パス
            if (i < combined_react.size() && combined_react[i].id == react[i].id)
            {
                combined_react[i].data += (case_factor.factor * react[i].data);
                continue;
            }

            // 全検索で既存ノードを探す
            bool found = false;
            for (auto &cr : combined_react)
            {
                if (cr.id == react[i].id)
                {
                    cr.data += (case_factor.factor * react[i].data);
                    found = true;
                    break;
                }
            }

            // 見つからなければ新規追加（係数を適用）
            if (!found)
            {
                NodeLoad nl = react[i];
                nl.data = case_factor.factor * react[i].data;
                combined_react.push_back(nl);
            }
        }
    }
    return combined_react;
}