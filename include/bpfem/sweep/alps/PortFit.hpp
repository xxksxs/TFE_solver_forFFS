#pragma once

#include "bpfem/core/AlpsAdaptivity.hpp"
#include <functional>

namespace fem::sweep::alps {
// Homogeneous TE guides have constant transverse modes U. Fit M=U diag(s)
// columnwise, without forming a dense matrix for every sampled frequency.
class PortFit {
public:
    using Scales = std::vector<double>;
    using Sampler = std::function<Scales(double)>;
    static double condition(double low, double high, int degree);
    void build(double low, double high, const AlpsAdaptivity& options, const Sampler& sample);
    Scales evaluate(double f) const;
    AlpsPortReport report;
private:
    double center_ = 0., half_ = 0.;
};
}
