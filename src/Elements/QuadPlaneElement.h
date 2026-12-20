#ifndef _QUAD_PLANE_ELEMENT_
#define _QUAD_PLANE_ELEMENT_

#include "PlaneElement.h"
#include "StiffnessFactors.h"

class QuadPlaneElement : public PlaneElementBase
{
    friend class QuadPlateElement;

private:
    static constexpr int node_num = 4;
    static constexpr int node_dof_local = 2;
    static constexpr int node_dof = 3;
    static constexpr int total_dof = node_num * node_dof;
    static constexpr int total_dof_local = node_num * node_dof_local;

    static constexpr ElementType type = ElementType::QuadMembrane;
    Eigen::Matrix2d JMatrix(double xi, double eta);
    Eigen::MatrixXd BMatrix(double xi, double eta);
    femnet_detail::ConstitutiveScale::Handle membraneScale_;
    Eigen::Matrix3d DMatrix(bool unmodified = false);
    Eigen::MatrixXd localStiffnessMatrix(bool unmodified = false);
    Eigen::MatrixXd geometric_local_stiffness_matrix(const std::vector<Displacement> &disp) override;

    Eigen::MatrixXd trans_matrix();

public:
    Node *Nodes[4];
    std::vector<Node *> NodesList() override { return std::vector<Node *>{Nodes[0], Nodes[1], Nodes[2], Nodes[3]}; }
    // Plane plane;
    // Thickness thickness;

    // Returns a configured copy; apply before adding the element to a model.
    QuadPlaneElement WithStiffnessFactors(const MembraneStiffnessFactors& factors) const;
    MembraneStiffnessFactors GetStiffnessFactors() const;

    QuadPlaneElement() {};
    QuadPlaneElement(Node *n0, Node *n1, Node *n2, Node *n3, double t, Material mat, double beta = 0.0);
    QuadPlaneElement(Node *n0, Node *n1, Node *n2, Node *n3, Thickness t, Material mat, double beta = 0.0);
    QuadPlaneElement(int _id, Node *n0, Node *n1, Node *n2, Node *n3, double t, Material mat, double beta = 0.0) 
        : QuadPlaneElement(n0, n1, n2, n3, t, mat, beta)
    {
        id = _id;
    };
    QuadPlaneElement(int _id, Node *n0, Node *n1, Node *n2, Node *n3, Thickness t, Material mat, double beta = 0.0) 
        : QuadPlaneElement(n0, n1, n2, n3, t, mat, beta)
    {
        id = _id;
    };

    Eigen::VectorXd NodeLumpedMass()
    {
        return Eigen::VectorXd::Constant(node_num, Area() * thickness.WeightThickness() * Mat.dense / node_num);
    }

    Eigen::MatrixXd NodeConsistentMass();

    std::vector<NodeLoadData> InertialForceToNodeLoadData(Eigen::Vector3d accel_vec);
    std::vector<NodeLoadData> AreaForceToNodeLoadData(std::vector<Vector> load_vecs) override;

    double Area();
    ElementType Type() { return type; }
    int NodeNum() override { return node_num; }
    int TotalDof() { return total_dof; }
    Eigen::MatrixXd StiffnessMatrix();

    void AssembleMassMatrix(Eigen::SparseMatrix<double> &mat);

    // Triplet方式での行列組立
    void GetStiffnessTriplets(std::vector<Eigen::Triplet<double>>& triplets) override;
    void GetGeometricStiffnessTriplets(const std::vector<Displacement>& disp,
                                        std::vector<Eigen::Triplet<double>>& triplets) override;

    MembraneStressData stress(Displacement d0, Displacement d1,
                              Displacement d2, Displacement d3, double xi, double eta);
};

#endif