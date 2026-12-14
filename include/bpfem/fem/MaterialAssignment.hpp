#pragma once

#include "bpfem/core/Types.hpp"

namespace fem {

[[nodiscard]] Material resolveBodyMaterial(const Mesh& mesh, const ProjectDefinition& project, int bodyId);
void verifyBodyMaterialAssignments(const Mesh& mesh, const ProjectDefinition& project);

// Passive scalar permeability under the solver's exp(+j omega t) convention.
[[nodiscard]] std::complex<double> complexRelativePermeability(const Material& material);

}  // namespace fem
