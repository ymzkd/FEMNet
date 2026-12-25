#ifndef _FEANALYSIS_
#define _FEANALYSIS_

#ifndef SWIG
#include <memory>
#endif

#include "Model.h"
#include "Elements/Elements.h"

// 変形ケースを表す基底クラス
class FEDeformOperator
{
public:
    std::shared_ptr<FEModel> model;

    FEDeformOperator() {};
    FEDeformOperator(std::shared_ptr<FEModel> model) : model(model) {};

    virtual BeamStressData GetBeamStress(int eid, double p) = 0;

    // 1つの梁要素の複数点(ps: 材長に対する位置 0～1)の応力をまとめて返す。戻り値は ps と同じ並び。
    // 既定の実装は GetBeamStress を点ごとに呼ぶ
    virtual std::vector<BeamStressData> GetBeamStresses(int eid, const std::vector<double>& ps)
    {
        std::vector<BeamStressData> results;
        results.reserve(ps.size());
        for (double p : ps)
            results.push_back(GetBeamStress(eid, p));
        return results;
    };

    virtual PlateStressData GetPlateStressData(int eid, double xi, double eta) = 0;
    virtual Displacement GetBeamDisplace(int eid, double p) = 0;

    // 板要素の整合節点力 f = K_e * u_e を返す（GetPlateStressData と対の API）。
    // local=true で各節点6成分を要素plane軸へ回転。未対応のオペレータは空を返す。
    virtual std::vector<NodeLoadData> GetPlateNodalForces(int eid, bool local)
    {
        return std::vector<NodeLoadData>();
    };

    virtual std::vector<Displacement> GetDisplacements() = 0;
    virtual std::vector<Displacement> GetVelocities(){return std::vector<Displacement>();};
    virtual std::vector<Displacement> GetAccelerations(){return std::vector<Displacement>();};

    virtual std::vector<NodeLoad> GetReactForces()
    {
        return std::vector<NodeLoad>();
    };
};

class FEModeOperator
{
public:
    std::shared_ptr<FEModel> model;
    FEModeOperator() {};
    FEModeOperator(std::shared_ptr<FEModel> model) : model(model) {};

    virtual const std::vector<std::vector<Displacement>>& ModeVectors() = 0;
    virtual std::vector<double> EigenValues() const = 0;
    virtual int ModeNum() = 0;

    Displacement GetBeamDeform(int eid, int mode_id, double p);

};

#endif