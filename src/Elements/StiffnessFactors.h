#pragma once

// Multipliers in the element's existing local axes. Values are checked when
// applied; an all-one set is the original, unmodified element.
struct MembraneStiffnessFactors {
    double Fxx = 1, Fyy = 1, Fxy = 1;
};

struct PlateStiffnessFactors {
    double Fxx = 1, Fyy = 1, Fxy = 1;
    double Mxx = 1, Myy = 1, Mxy = 1;
};

#ifndef SWIG
#include <cmath>
#include <stdexcept>
#include <Eigen/Core>

namespace femnet_detail {
inline bool IsIdentity(double x, double y, double xy)
{
    return x == 1 && y == 1 && xy == 1;
}

inline void CheckFactors(double x, double y, double xy)
{
    if (!(x > 0 && y > 0 && xy > 0 &&
          std::isfinite(x) && std::isfinite(y) && std::isfinite(xy)))
        throw std::invalid_argument("Stiffness factors must be finite and strictly positive");
}

inline Eigen::Matrix3d ScaleConstitutive(const Eigen::Matrix3d& d, double x, double y, double xy)
{
    const Eigen::Vector3d roots(std::sqrt(x), std::sqrt(y), std::sqrt(xy));
    return roots.asDiagonal() * d * roots.asDiagonal();
}
}
#endif
