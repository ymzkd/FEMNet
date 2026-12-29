#include "ShapeSensitivity.h"

#include <algorithm>
#include <stdexcept>
#include <string>

#include "PlateSensitivity.h"

namespace
{
using GradientMatrix = Eigen::Matrix<double, 3, Eigen::Dynamic>;

template <int N, class Element>
Eigen::Matrix<double, 6 * N, 1> ElementDisplacement(const Element &el, const std::vector<Displacement> &disp)
{
    Eigen::Matrix<double, 6 * N, 1> u;
    for (int i = 0; i < N; i++)
        for (int j = 0; j < 6; j++)
            u(6 * i + j) = disp[el.Nodes[i]->id].displace[j];
    return u;
}

template <int N, class Element>
void Scatter(const Element &el, const Eigen::Matrix<double, 3, N> &g, double factor, GradientMatrix &total)
{
    for (int i = 0; i < N; i++)
        total.col(el.Nodes[i]->id) += factor * g.col(i);
}

template <int N, class Element>
void AddElement(Element &el, const std::vector<Displacement> &disp, const std::vector<Eigen::Vector3d> &accels, GradientMatrix &total)
{
    const Eigen::Matrix<double, 6 * N, 1> u = ElementDisplacement<N>(el, disp);
    Scatter<N>(el, PlateSensitivity::StiffnessEnergyGradient(el, u), -1.0, total);
    for (const Eigen::Vector3d &a : accels)
        Scatter<N>(el, PlateSensitivity::InertialLoadGradient(el, u, a), 1.0, total);
}

template <int N, class Element>
void AddAreaLoad(Element &el, const PlateLoad &load, bool normal, const std::vector<Displacement> &disp, GradientMatrix &total)
{
    const Eigen::Matrix<double, 6 * N, 1> u = ElementDisplacement<N>(el, disp);
    Scatter<N>(el, PlateSensitivity::AreaLoadGradient(el, u, load.load_vecs, normal), 1.0, total);
}
} // namespace

void ShapeSensitivity::Compute()
{
    if (m_op == nullptr || !m_op->Computed())
        throw std::runtime_error("ShapeSensitivity: the static analysis must be computed first");
    FEModel &model = *m_op->model;
    if (model.RigidLinkData != nullptr && !model.RigidLinkData->links.empty())
        throw std::invalid_argument("ShapeSensitivity: rigid links are not supported");

    for (const auto &load : m_normal_loads)
        if (std::find(m_op->loads.begin(), m_op->loads.end(), std::shared_ptr<LoadBase>(load)) == m_op->loads.end())
            throw std::invalid_argument("ShapeSensitivity: the normal pressure is not a load of the analysis");

    const std::vector<Displacement> &disp = m_op->displace;
    GradientMatrix g = GradientMatrix::Zero(3, model.Nodes.size());

    std::vector<Eigen::Vector3d> accels;
    for (const auto &load : m_op->loads)
    {
        if (const auto inertial = std::dynamic_pointer_cast<InertialForce>(load))
        {
            accels.push_back(inertial->accels.toEigen());
        }
        else if (const auto area = std::dynamic_pointer_cast<PlateLoad>(load))
        {
            const bool normal = std::find(m_normal_loads.begin(), m_normal_loads.end(), area) != m_normal_loads.end();
            if (auto tri = dynamic_cast<TriPlateElement *>(area->element))
                AddAreaLoad<3>(*tri, *area, normal, disp, g);
            else if (auto quad = dynamic_cast<QuadPlateElement *>(area->element))
                AddAreaLoad<4>(*quad, *area, normal, disp, g);
            else
                throw std::invalid_argument("ShapeSensitivity: PlateLoad on an unsupported element");
        }
        else if (std::dynamic_pointer_cast<NodeLoad>(load) == nullptr)
        {
            throw std::invalid_argument("ShapeSensitivity: unsupported load type");
        }
    }

    for (const auto &element : model.Elements)
    {
        if (auto tri = dynamic_cast<TriPlateElement *>(element.get()))
            AddElement<3>(*tri, disp, accels, g);
        else if (auto quad = dynamic_cast<QuadPlateElement *>(element.get()))
            AddElement<4>(*quad, disp, accels, g);
        else if (element->Type() == ElementType::SupportSpring)
            continue; // ばね定数は全体座標系で一定なので、形状の影響を受けない
        else
            throw std::invalid_argument("ShapeSensitivity: unsupported element type (element " + std::to_string(element->id) + ")");
    }

    // 支点の変位は 0 なので、½ fᵀu は支点ばねも含めた全体のひずみエネルギーに等しい
    const Eigen::VectorXd f = model.AssembleLoadVector(m_op->loads);
    m_strain_energy = 0.0;
    for (size_t i = 0; i < disp.size(); i++)
        for (int j = 0; j < 6; j++)
            m_strain_energy += 0.5 * f(6 * i + j) * disp[i].displace[j];

    m_gradient.clear();
    m_gradient.reserve(model.Nodes.size());
    for (int i = 0; i < g.cols(); i++)
        m_gradient.push_back(Vector(g(0, i), g(1, i), g(2, i)));
    m_computed = true;
}

double ShapeSensitivity::StrainEnergy() const
{
    if (!m_computed)
        throw std::runtime_error("ShapeSensitivity: need to call Compute()");
    return m_strain_energy;
}

const std::vector<Vector> &ShapeSensitivity::Gradient() const
{
    if (!m_computed)
        throw std::runtime_error("ShapeSensitivity: need to call Compute()");
    return m_gradient;
}

void UpdatePlateElementPlanes(FEModel &model)
{
    // 座標系の決め方は要素のコンストラクタにまとまっているので、同じ節点で作った要素から写す
    for (const auto &element : model.Elements)
    {
        if (auto tri = dynamic_cast<TriPlateElement *>(element.get()))
        {
            const TriPlateElement e(tri->Nodes[0], tri->Nodes[1], tri->Nodes[2], tri->thickness, tri->Mat, tri->Beta);
            tri->plane = e.plane;
            tri->plane_element.plane = e.plane_element.plane;
        }
        else if (auto quad = dynamic_cast<QuadPlateElement *>(element.get()))
        {
            const QuadPlateElement e(quad->Nodes[0], quad->Nodes[1], quad->Nodes[2], quad->Nodes[3], quad->thickness, quad->Mat, quad->Beta);
            quad->plane = e.plane;
            quad->plane_element.plane = e.plane_element.plane;
        }
    }
}
