// FELinearStaticOp::ComputeAll(複数ケースで剛性の組立・分解を共有する解析)の検証テスト
//   1) 線形モデル(剛床・支点ばねあり): 各ケースで Compute() を呼んだ結果と一致する
//   2) 引張専用ブレースのあるモデル: ケースごとに要素の状態・反復回数が変わっても、
//      Compute() の結果と一致し、並び順にもよらない
//   3) 緩んだブレースを、残留剛性だけの線形のトラスに置き換えたモデルの結果と一致する
//   4) 空のリスト、null、異なるモデルの混在、不安定なモデル
// MKLの並列計算は実行ごとに丸め誤差程度ばらつくため、値の比較には許容差を設ける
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
int g_failed = 0;
const double Tol = 1e-10;

using Loads = std::vector<std::shared_ptr<LoadBase>>;
using Ops = std::vector<std::shared_ptr<FELinearStaticOp>>;

void Check(bool cond, const std::string &what)
{
    std::cout << (cond ? "  [OK]   " : "  [FAIL] ") << what << std::endl;
    if (!cond)
        g_failed++;
}

// 値の組どうしを、期待値の組の最大絶対値を基準にした誤差で比較する(有限でない値、すべて0の期待値は失敗)
void CheckClose(const std::vector<double> &actual, const std::vector<double> &expected, const std::string &what)
{
    double scale = 0.0, err = 0.0;
    bool finite = true;
    for (size_t i = 0; i < expected.size() && i < actual.size(); i++)
    {
        finite = finite && std::isfinite(actual[i]) && std::isfinite(expected[i]);
        scale = std::max(scale, std::abs(expected[i]));
        err = std::max(err, std::abs(actual[i] - expected[i]));
    }
    const bool ok = actual.size() == expected.size() && finite && scale > 0.0 && err <= Tol * scale;
    std::cout << (ok ? "  [OK]   " : "  [FAIL] ") << what << " : rel.err=" << (scale > 0.0 ? err / scale : err) << std::endl;
    if (!ok)
        g_failed++;
}

template <class F>
bool Throws(F f)
{
    try
    {
        f();
    }
    catch (const std::exception &e)
    {
        std::cout << "         " << e.what() << std::endl;
        return true;
    }
    return false;
}

// 1層1スパンの立体骨組。節点: 0-3 柱脚 / 4-7 柱頭。要素: 0-3 柱 / 4-7 梁 / 8 支点ばね、
// 9 番から X方向の構面 y=0 と y=4000 のX形ブレース4本(引張専用、または braces に与えた断面番号の線形のトラス)。
// 柱脚は固定(節点3の鉛直だけばね)、柱頭は剛床。
const int BraceNodes[4][2] = {{0, 5}, {1, 4}, {2, 7}, {3, 6}};
const int BraceSection = 2, SlackSection = 3;
const int TensionOnly = -1;

std::shared_ptr<FEModel> BuildFrame(const std::vector<int> &braces)
{
    auto m = std::make_shared<FEModel>();
    for (int i = 0; i < 8; i++)
        m->Nodes.push_back(Node(i, (i % 2) * 6000.0, (i / 2 % 2) * 4000.0, (i / 4) * 3500.0));
    for (int i = 0; i < 4; i++)
        m->Nodes[i].Fix.FixAll();
    m->Nodes[3].Fix.BoundaryTypes[2] = ConstraintType::Free;

    m->Materials.push_back(Material(205000.0, 0.3, 7.85e-9));
    m->Sections.push_back(Section(1.2e4, 3.0e8, 2.0e8, 5.0e7)); // 柱
    m->Sections.push_back(Section(8000.0, 4.0e7, 2.5e8, 1.0e6)); // 梁
    m->Sections.push_back(Section(500.0, 1.0, 1.0, 1.0));        // ブレース
    m->Sections.push_back(Section(500.0 * 1.0e-4, 1.0, 1.0, 1.0)); // 緩んだブレース(ReductionFactor 倍)

    for (int i = 0; i < 4; i++)
        m->add_beam_element(i, i, i + 4, 0, 0, 0.0);
    const int beams[4][2] = {{4, 5}, {6, 7}, {4, 6}, {5, 7}};
    for (int i = 0; i < 4; i++)
        m->add_beam_element(4 + i, beams[i][0], beams[i][1], 1, 0, 0.0);
    m->add_element(SupportSpringElement(8, &m->Nodes[3], 0.0, 0.0, 2.0e7, 0.0, 0.0, 0.0));
    for (int b = 0; b < (int)braces.size(); b++)
    {
        const int n0 = BraceNodes[b][0], n1 = BraceNodes[b][1];
        if (braces[b] == TensionOnly)
            m->add_element(TensionTrussElement(9 + b, &m->Nodes[n0], &m->Nodes[n1],
                                               &m->Sections[BraceSection], m->Materials[0]));
        else
            m->add_truss_element(9 + b, n0, n1, braces[b], 0);
    }

    RigidLink floor(true, true, false, false, false, true);
    floor.Master = Node(8, 3000.0, 2000.0, 3500.0);
    for (int i = 4; i < 8; i++)
        floor.Slaves.push_back(m->Nodes[i]);
    m->RigidLinkData = std::make_shared<RigidLinks>(std::vector<RigidLink>{floor});
    return m;
}

const std::vector<int> TensionOnlyBraces(4, TensionOnly);

// 荷重ケース: 自重 / 柱頭の引き上げ(全ブレースが引張のまま) / 水平 +X / 水平 -X / 偏った水平 +Y / 自重 + 水平 +X
std::vector<Loads> BuildLoads()
{
    auto gravity = std::make_shared<InertialForce>(0.0, 0.0, -9806.65);
    auto push_x = std::make_shared<NodeLoad>(4, 1.0e5, 0.0, 0.0);
    Loads lift;
    for (int i = 4; i < 8; i++)
        lift.push_back(std::make_shared<NodeLoad>(i, 0.0, 0.0, 5.0e5));
    return {
        {gravity},
        lift,
        {push_x},
        {std::make_shared<NodeLoad>(4, -1.0e5, 0.0, 0.0)},
        {std::make_shared<NodeLoad>(5, 0.0, 8.0e4, 0.0)},
        {gravity, push_x},
    };
}

Ops BuildOps(const std::shared_ptr<FEModel> &m)
{
    Ops ops;
    for (const Loads &l : BuildLoads())
        ops.push_back(std::make_shared<FELinearStaticOp>(m, l));
    return ops;
}

std::vector<double> Displacements(FELinearStaticOp &op)
{
    std::vector<double> v;
    for (Displacement &d : op.GetDisplacements())
        v.insert(v.end(), {d.Dx(), d.Dy(), d.Dz(), d.Rx() * 1000.0, d.Ry() * 1000.0, d.Rz() * 1000.0});
    return v;
}

std::vector<double> Reactions(FELinearStaticOp &op)
{
    std::vector<double> v;
    for (NodeLoad &r : op.GetReactForces())
        v.insert(v.end(), {(double)r.id, r.Px(), r.Py(), r.Pz(), r.Mx() / 1000.0, r.My() / 1000.0, r.Mz() / 1000.0});
    return v;
}

std::vector<double> Stresses(FELinearStaticOp &op, int element_num)
{
    std::vector<double> v;
    for (int eid = 0; eid < element_num; eid++)
    {
        if (eid == 8) // 支点ばね
            continue;
        for (const BeamStressData &s : op.GetBeamStresses(eid, {0.0, 0.3, 1.0}))
            v.insert(v.end(), {s.Nx, s.Qy, s.Qz, s.Mx / 1000.0, s.My / 1000.0, s.Mz / 1000.0});
    }
    return v;
}

void CheckSame(FELinearStaticOp &actual, FELinearStaticOp &expected, const std::string &name)
{
    const int element_num = (int)expected.model->Elements.size();
    bool states = actual.Computed() && actual.Converged == expected.Converged && actual.Iterations == expected.Iterations;
    for (int eid = 0; eid < element_num; eid++)
        states = states && actual.GetElementState(eid) == expected.GetElementState(eid);
    Check(states, name + " 反復回数(" + std::to_string(expected.Iterations) + ")・収束・要素の状態");
    CheckClose(Displacements(actual), Displacements(expected), name + " 変位");
    CheckClose(Reactions(actual), Reactions(expected), name + " 反力");
    CheckClose(Stresses(actual, element_num), Stresses(expected, element_num), name + " 応力");
}

void TestSameAsCompute(const std::vector<int> &braces)
{
    auto m = BuildFrame(braces);
    Ops expected = BuildOps(m), all = BuildOps(m), reversed = BuildOps(m);
    for (auto &op : expected)
        op->Compute();
    FELinearStaticOp::ComputeAll(all);
    std::reverse(reversed.begin(), reversed.end());
    FELinearStaticOp::ComputeAll(reversed);
    std::reverse(reversed.begin(), reversed.end());

    int changed = 0;
    for (size_t i = 0; i < expected.size(); i++)
    {
        const std::string name = "ケース" + std::to_string(i);
        CheckSame(*all[i], *expected[i], name);
        CheckSame(*reversed[i], *expected[i], name + "(逆順)");
        changed += expected[i]->Iterations > 1 ? 1 : 0;
    }
    if (braces.empty())
        Check(changed == 0, "線形モデル: どのケースも1回で解ける");
    else
        Check(changed > 0 && changed < (int)expected.size(), "状態が変わるケースと変わらないケースの両方を含む");
}

void TestLinear()
{
    std::cout << "[1] 線形モデル" << std::endl;
    TestSameAsCompute({});
}

void TestTensionOnly()
{
    std::cout << "[2] 引張専用ブレースのあるモデル" << std::endl;
    TestSameAsCompute(TensionOnlyBraces);
}

void TestSlackBraceRemoved()
{
    std::cout << "[3] 緩んだブレースを残留剛性のトラスに置き換えたモデルとの比較" << std::endl;
    Ops ops = BuildOps(BuildFrame(TensionOnlyBraces));
    FELinearStaticOp::ComputeAll(ops);
    for (int i : {2, 3}) // 水平 +X / 水平 -X
    {
        std::vector<int> sections;
        for (int b = 0; b < 4; b++)
            sections.push_back(ops[i]->GetElementState(9 + b) ? BraceSection : SlackSection);
        const std::string name = "ケース" + std::to_string(i);
        const int a = BraceSection, s = SlackSection;
        Check(sections == (i == 2 ? std::vector<int>{a, s, a, s} : std::vector<int>{s, a, s, a}), name + " 引張側のブレースだけが効く");

        FELinearStaticOp linear(BuildFrame(sections), BuildLoads()[i]);
        linear.Compute();
        CheckClose(Displacements(*ops[i]), Displacements(linear), name + " 変位");
        CheckClose(Reactions(*ops[i]), Reactions(linear), name + " 反力");
    }
}

void TestInvalidInput()
{
    std::cout << "[4] 空のリストと不正な入力" << std::endl;
    Check(!Throws([] { FELinearStaticOp::ComputeAll({}); }), "空のリストは何もしない");

    Ops ops = BuildOps(BuildFrame({}));
    Check(Throws([&] { FELinearStaticOp::ComputeAll({ops[0], nullptr}); }), "null は例外");
    Check(Throws([&] { FELinearStaticOp::ComputeAll({ops[0], BuildOps(BuildFrame({}))[1]}); }), "異なるモデルの混在は例外");
    Check(!ops[0]->Computed(), "例外のときは解かない");

    auto unstable = BuildFrame({});
    unstable->Nodes.push_back(Node(8, 0.0, 0.0, 9000.0)); // どの要素にも接続しない節点
    Ops bad = BuildOps(unstable);
    Check(Throws([&] { FELinearStaticOp::ComputeAll(bad); }), "不安定なモデルは例外");
    Check(!bad[0]->Computed(), "不安定なモデルは計算済みにならない");
}
} // namespace

int main()
{
    TestLinear();
    TestTensionOnly();
    TestSlackBraceRemoved();
    TestInvalidInput();
    std::cout << (g_failed == 0 ? "RESULT: PASS (all checks)" : "RESULT: FAIL (" + std::to_string(g_failed) + ")") << std::endl;
    return g_failed == 0 ? 0 : 1;
}
