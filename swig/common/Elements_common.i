// Elements_common.i - Common Elements module definitions (language independent)

// Element Pointer definitions
%shared_ptr(ElementBase);
%shared_ptr(BarElementBase);
%shared_ptr(TrussElement);
%shared_ptr(TensionTrussElement);
%shared_ptr(BeamElement);
%shared_ptr(ComplexBeamElement);
%shared_ptr(PlaneElementBase);
%shared_ptr(TriPlateElement);
%shared_ptr(QuadPlateElement);
%shared_ptr(TriPlaneElement);
%shared_ptr(QuadPlaneElement);
%shared_ptr(SupportSpringElement);

%{
    #include "Elements/Elements.h"
%}

// Ignore shape functions
%ignore ShapeFunction4(double xi, double eta);
%ignore ShapeFunctionTriangle6(double xi, double eta);
%ignore ShapeFunctionSerendipity8(double xi, double eta);

// 節点参照の生配列メンバ(Node*[N])は Node** の不透明ポインタにしかならないため公開しない。
// 節点へのアクセスは NodesList() または %extend の getNodes(index) を使う。
%ignore BarElementBase::Nodes;
%ignore TriPlaneElement::Nodes;
%ignore QuadPlaneElement::Nodes;
%ignore TriPlateElement::Nodes;
%ignore QuadPlateElement::Nodes;
%ignore SupportSpringElement::Nodes;

// 幾何剛性行列(Eigen::MatrixXd)を返すため公開しない。
// 座屈解析は Operator側(FEBucklingAnalysis)から利用する。
%ignore TriPlateElement::GeometricStiffnessMatrix;
%ignore QuadPlateElement::GeometricStiffnessMatrix;
%ignore PlaneElementBase::DrillingFactor;

// Ignore Element methods that use Eigen matrices
%ignore BeamElement::StiffnessMatrix();
%ignore BeamElement::AssembleMassMatrix(Eigen::SparseMatrix<double>& mat);
%ignore BeamElement::NodeLumpedMass();
%ignore BeamElement::GetStiffnessTriplets;
%ignore BeamElement::GetGeometricStiffnessTriplets;
// 部材荷重の縮小計算は Eigen 型をやり取りする内部API
%ignore BeamBendingEnds::ReduceBeamLoad;

%ignore TrussElement::StiffnessMatrix();
%ignore TrussElement::AssembleMassMatrix(Eigen::SparseMatrix<double>& mat);
%ignore TrussElement::NodeLumpedMass();
%ignore TrussElement::GetStiffnessTriplets;
%ignore TrussElement::GetGeometricStiffnessTriplets;

// IStateDependentElement は C++ 側の多重継承用の純粋インターフェース。
// C# は単一継承のため SWIG で公開しない。
// 要素状態(有効フラグ)は解析Operator側が所有する(FELinearStaticOp::GetElementState)。
%ignore IStateDependentElement;
%ignore TensionTrussElement::GetTangentStiffnessTriplets;
%ignore TensionTrussElement::TangentStiffnessMatrix;
%ignore TensionTrussElement::NextState;

%ignore TriPlaneElement::StiffnessMatrix();
%ignore TriPlaneElement::AssembleMassMatrix(Eigen::SparseMatrix<double>& mat);
%ignore TriPlaneElement::NodeLumpedMass();
%ignore TriPlaneElement::GetStiffnessTriplets;
%ignore TriPlaneElement::GetGeometricStiffnessTriplets;

%ignore TriPlateElement::StiffnessMatrix();
%ignore TriPlateElement::AssembleMassMatrix(Eigen::SparseMatrix<double>& mat);
%ignore TriPlateElement::NodeLumpedMass();
%ignore TriPlateElement::GetStiffnessTriplets;
%ignore TriPlateElement::GetGeometricStiffnessTriplets;

%ignore QuadPlaneElement::StiffnessMatrix();
%ignore QuadPlaneElement::AssembleMassMatrix(Eigen::SparseMatrix<double>& mat);
%ignore QuadPlaneElement::NodeLumpedMass();
%ignore QuadPlaneElement::GetStiffnessTriplets;
%ignore QuadPlaneElement::GetGeometricStiffnessTriplets;

%ignore QuadPlateElement::StiffnessMatrix();
%ignore QuadPlateElement::AssembleMassMatrix(Eigen::SparseMatrix<double>& mat);
%ignore QuadPlateElement::NodeLumpedMass();
%ignore QuadPlateElement::GetStiffnessTriplets;
%ignore QuadPlateElement::GetGeometricStiffnessTriplets;

%ignore SupportSpringElement::StiffnessMatrix();
%ignore SupportSpringElement::AssembleMassMatrix(Eigen::SparseMatrix<double>& mat);
%ignore SupportSpringElement::NodeLumpedMass();
%ignore SupportSpringElement::NodeConsistentMass();
%ignore SupportSpringElement::InertialForceToNodeLoadData;
%ignore SupportSpringElement::GetStiffnessTriplets;
%ignore SupportSpringElement::GetGeometricStiffnessTriplets;
// 反力の加算は Eigen 型を直接やり取りする内部API(解析Operatorが使う)
%ignore SupportSpringElement::AddReaction;

%ignore ElementBase::StiffnessMatrix();
%ignore ElementBase::AssembleMassMatrix(Eigen::SparseMatrix<double>& mat);
%ignore ElementBase::NodeLumpedMass();
%ignore ElementBase::GetStiffnessTriplets;
%ignore ElementBase::GetGeometricStiffnessTriplets;

%ignore BarElementBase::StiffnessMatrix();
%ignore BarElementBase::AssembleMassMatrix(Eigen::SparseMatrix<double>& mat);
%ignore BarElementBase::NodeLumpedMass();
%ignore BarElementBase::stress;
%ignore BarElementBase::GetStiffnessTriplets;
%ignore BarElementBase::GetGeometricStiffnessTriplets;

%ignore ComplexBeamElement::StiffnessMatrix();
%ignore ComplexBeamElement::AssembleMassMatrix(Eigen::SparseMatrix<double>& mat);
%ignore ComplexBeamElement::NodeLumpedMass();
%ignore ComplexBeamElement::GetStiffnessTriplets;
%ignore ComplexBeamElement::GetGeometricStiffnessTriplets;

%ignore PlaneElementBase::StiffnessMatrix();
%ignore PlaneElementBase::AssembleMassMatrix(Eigen::SparseMatrix<double>& mat);
%ignore PlaneElementBase::NodeLumpedMass();
%ignore PlaneElementBase::GetStiffnessTriplets;
%ignore PlaneElementBase::GetGeometricStiffnessTriplets;

// Explicitly include individual element headers for proper SWIG parsing
// IMPORTANT: These must come AFTER %ignore directives
%include "Elements/ElementBase.h"
%include "Elements/BarElement.h"
%include "Elements/TrussElement.h"
%include "Elements/TensionTrussElement.h"
%include "Elements/BeamElement.h"
%include "Elements/ComplexBeamElement.h"
%include "Elements/PlaneElement.h"
%include "Elements/TriPlaneElement.h"
%include "Elements/QuadPlaneElement.h"
%include "Elements/TriPlateElement.h"
%include "Elements/QuadPlateElement.h"
%include "Elements/SupportSpringElement.h"

// STL templates for Elements
namespace std {
    // ElementBase::NodesList() の戻り値(未定義だと不透明ポインタになる)
    %template(VectorNodePtr) std::vector<Node*>;
    %template(VectorElement) std::vector<std::shared_ptr<ElementBase>>;
    %template(VectorElem) std::vector<ElementBase*>;
    %template(VectorBars) std::vector<BarElementBase*>;
    %template(VectorBeams) std::vector<BeamElement*>;
    %template(VectorPlanes) std::vector<PlaneElementBase*>;
}

// Element extensions for accessing nodes (after includes)
%extend BarElementBase {
    Node* getNodes(int index) {
        return $self->Nodes[index];
    }
}

%extend BeamElement {
    Node* getNodes(int index) {
        return $self->Nodes[index];
    }
}

%extend TrussElement {
    Node* getNodes(int index) {
        return $self->Nodes[index];
    }
}

%extend TensionTrussElement {
    Node* getNodes(int index) {
        return $self->Nodes[index];
    }
}

%extend PlaneElementBase {
    Node* getNodes(int index) {
        return $self->NodesList()[index];
    }
}

%extend SupportSpringElement {
    Node* getNodes(int index) {
        return $self->Nodes[index];
    }
}
