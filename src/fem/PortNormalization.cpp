#include "bpfem/fem/PortModeSolver.hpp"

#include "bpfem/core/Constants.hpp"
#include "bpfem/core/Math.hpp"

#include <cmath>

namespace fem {

double PortMode::effectiveCutoffWavenumberSquared() const {
    return cutoffWavenumberSquared / (relativePermittivity * relativePermeability);
}

double PortMode::cutoffFrequencyHz() const {
    return c0 * std::sqrt(effectiveCutoffWavenumberSquared()) / (2.0 * pi);
}

double PortMode::boundaryAdmittanceScale() const {
    if (lumpedResistanceOhm) return mu0 * c0 / *lumpedResistanceOhm;
    return std::sqrt(relativePermittivity) / std::sqrt(relativePermeability);
}

double poyntingPowerIntegral(const PortMode& mode, double frequencyHz) {
    const double omega = 2.0 * pi * frequencyHz;
    const double k0 = omega / c0;
    const double betaSq = k0 * k0 - mode.effectiveCutoffWavenumberSquared();
    if (betaSq <= 0.0 || mode.quadrature.empty()) {
        return 0.0;
    }
    // For a transverse electric mode, H_t = (beta / (omega * mu)) n x E_t.
    const double hScale = mode.boundaryAdmittanceScale() * std::sqrt(betaSq) / (omega * mu0);
    double power = 0.0;
    for (const auto& qp : mode.quadrature) {
        const Vec3 E = qp.modeFieldValue;
        const Vec3 H = hScale * cross(qp.normal, E);
        power += 0.5 * qp.weight * dot(cross(E, H), qp.normal);
    }
    return power;
}

double powerNormalizationFactor(const PortMode& mode, double frequencyHz) {
    if (mode.lumpedResistanceOhm) return std::sqrt(2.0 * *mode.lumpedResistanceOhm);
    const double power = poyntingPowerIntegral(mode, frequencyHz);
    if (power <= 0.0) {
        return 0.0;
    }
    return 1.0 / std::sqrt(power);
}

}  // namespace fem
