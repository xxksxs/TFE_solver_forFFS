#include "bpfem/fem/MaterialAssignment.hpp"

#include <algorithm>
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
        (void)resolveBodyMaterial(mesh, project, bodyId);
        if (project.hasScopedBodyAssignments) {
            const auto& name = mesh.bodies.at(bodyId).name;
            if (!names.insert(name).second) {
                throw std::runtime_error("Duplicate active mesh body name '" + name + "' in selected AEDT design");
            }
        }
    }
}

std::complex<double> complexRelativePermeability(const Material& material) {
    const double real = std::max(material.relativePermeability, 1.0e-30);
    return {real, -real * material.magneticLossTangent};
}

}  // namespace fem
