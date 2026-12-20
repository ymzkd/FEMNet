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
#include <memory>
#include <stdexcept>
#include <Eigen/Core>

namespace femnet_detail {
// A null handle means identity (no allocation or square roots on that path).
// Copies share only immutable coefficients. Keep the input values for exact IO.
struct ConstitutiveScale {
    const Eigen::Vector3d factors;
    const Eigen::Vector3d roots;
    explicit ConstitutiveScale(const Eigen::Vector3d& r)
        : factors(r), roots(r.cwiseSqrt()) {}

    using Handle = std::shared_ptr<const ConstitutiveScale>;
    static Handle Make(double x, double y, double xy) {
        if (x == 1 && y == 1 && xy == 1) return {};
        if (!(x > 0 && y > 0 && xy > 0 &&
              std::isfinite(x) && std::isfinite(y) && std::isfinite(xy)))
            throw std::invalid_argument("Stiffness factors must be finite and strictly positive");
        return std::make_shared<const ConstitutiveScale>(Eigen::Vector3d(x, y, xy));
    }

    Eigen::Matrix3d apply(const Eigen::Matrix3d& d) const {
        return roots.asDiagonal() * d * roots.asDiagonal();
    }
};
}
#endif
