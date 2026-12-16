#pragma once

#include "bpfem/fem/EdgeTopology.hpp"
#include "bpfem/fem/ElementIndex.hpp"

#include <complex>
#include <cstddef>
#include <memory>
#include <unordered_set>
#include <vector>

namespace fem {

// Frequency-independent integrals K_e = int curl N_a . curl N_b and
// M_e = int N_a . N_b. Each matrix family uses one packed upper-triangle
// array for the entire mesh, with a fixed stride for the chosen basis.
class ElementData {
public:
    struct MaterialFactors {
        std::complex<double> invMu;
        std::complex<double> epsR;
        double conductivity;
    };

    // References and slices are valid while the owning ElementData is held.
    struct View {
        const MaterialFactors& material;
        int dof;
        const double* curlCurlGeo;
        const double* massGeo;
    };

    ElementData(const Mesh& mesh, const ProjectDefinition& project, const EdgeTopology& topology);
    bool lossless() const { return lossless_; }
    std::size_t size() const { return materials_.size(); }
    View operator[](std::size_t e) const {
        return {materials_[e], dof_, curlCurlGeo_.data() + e * stride_, massGeo_.data() + e * stride_};
    }

private:
    int dof_;
    std::size_t stride_;
    bool lossless_ = true;
    std::vector<MaterialFactors> materials_;
    std::vector<double> curlCurlGeo_;
    std::vector<double> massGeo_;
};

// Topology and PEC indices borrow the model's lifetime. The local matrices
// remain alive independently of whether the assembler still caches them.
struct ElementAssemblyView {
    const EdgeTopology& topology;
    const std::unordered_set<int>& constrainedDofs;
    std::shared_ptr<const ElementData> elements;
};

}  // namespace fem
