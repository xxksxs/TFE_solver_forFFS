#include "bpfem/fem/MaterialAssignment.hpp"

#include <cmath>
#include <limits>
#include <set>
#include <stdexcept>

namespace fem {

Material resolveBodyMaterial(const Mesh& mesh, const ProjectDefinition& project, int bodyId) {
    const auto body = mesh.bodies.find(bodyId);
    if (body != mesh.bodies.end()) {
        const auto& bodyName = body->second.name;
        const auto assignment = project.bodyMaterials.find(bodyName);
        if (assignment != project.bodyMaterials.end()) {
            const auto material = project.materials.find(assignment->second);
            if (material != project.materials.end()) return material->second;
            if (assignment->second == "vacuum") return Material{"vacuum"};
            throw std::runtime_error("AEDT material '" + assignment->second + "' is missing for mesh body '"
                                     + bodyName + "' (ID=" + std::to_string(bodyId) + ')');
        }
        if (project.hasScopedBodyAssignments) {
            throw std::runtime_error("Mesh body '" + bodyName + "' (ID=" + std::to_string(bodyId)
                                     + ") has no material assignment in the selected AEDT design");
        }
        // Compact legacy inputs also allow a material with the same name as the mesh body.
        const auto material = project.materials.find(bodyName);
        if (material != project.materials.end()) return material->second;
    } else if (project.hasScopedBodyAssignments) {
        throw std::runtime_error("Active NGMesh body ID " + std::to_string(bodyId) + " is missing from its body table");
    }
    const auto background = project.materials.find(project.backgroundMaterial);
    if (background != project.materials.end()) return background->second;
    if (project.backgroundMaterial == "vacuum") return Material{"vacuum"};
    throw std::runtime_error("Default material '" + project.backgroundMaterial + "' is undefined");
}

void verifyBodyMaterialAssignments(const Mesh& mesh, const ProjectDefinition& project) {
    std::set<int> activeBodyIds;
    for (const auto& tet : mesh.tetrahedra) activeBodyIds.insert(tet.bodyId);
    std::set<std::string> names;
    for (const int bodyId : activeBodyIds) {
        (void)complexRelativePermeability(resolveBodyMaterial(mesh, project, bodyId));
        if (project.hasScopedBodyAssignments) {
            const auto& name = mesh.bodies.at(bodyId).name;
            if (!names.insert(name).second) {
                throw std::runtime_error("Duplicate active mesh body name '" + name + "' in selected AEDT design");
            }
        }
    }
}

std::complex<double> complexRelativePermeability(const Material& material) {
    const double real = material.relativePermeability;
    const double imag = -real * material.magneticLossTangent;
    // Both the curl-curl block and H-field recovery divide by this value.
    // A floor would silently change the physical material in both paths.
    if (!(real > 0.) || !std::isfinite(real) || !std::isfinite(imag)) {
        throw std::invalid_argument("Material '" + material.name
            + "' requires finite positive relative permeability and finite magnetic loss");
    }
    const std::complex<double> mu{real, imag};
    // For normal positive real parts, |1/mu| <= 1/real is representable.
    // Check subnormals separately without imposing an artificial floor.
    if (real < std::numeric_limits<double>::min()) {
        const auto inverse = 1. / mu;
        if (!std::isfinite(inverse.real()) || !std::isfinite(inverse.imag())) {
            throw std::invalid_argument("Material '" + material.name
                + "' has unrepresentable inverse relative permeability");
        }
    }
    return mu;
}

}  // namespace fem
