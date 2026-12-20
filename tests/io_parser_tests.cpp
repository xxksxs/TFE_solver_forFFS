#include "bpfem/io/AEDTParser.hpp"
#include "bpfem/io/NGMeshParser.hpp"
#include "bpfem/io/PortFaceResolver.hpp"
#include "bpfem/fem/FEMAssembler.hpp"
#include "bpfem/fem/MaterialAssignment.hpp"
#include "bpfem/bc/WavePortBC.hpp"
#include "bpfem/core/Constants.hpp"
#include "bpfem/core/Math.hpp"
#include "bpfem/core/Utilities.hpp"
#include "bpfem/fastsweep/LinearAlgebra.hpp"
#include "bpfem/fastsweep/PolynomialPortMomentBuilder.hpp"
#include "bpfem/post/OutputWriter.hpp"
#include "bpfem/post/ResultExtractor.hpp"
#include "bpfem/tfe/TransfiniteElementBuilder.hpp"

#include <algorithm>
#include <array>
#include "TestWorkspace.hpp"
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <limits>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string_view>

namespace {

using bpfem_test::fixtureRoot;

// 条件不满足时让测试立即失败并给出简短原因。
void require(bool condition, const char* message) {
    if (!condition) {
        throw std::runtime_error(message);
    }
}

template<class Operation>
void requireRejected(Operation operation, std::string_view diagnostic, const char* message) {
    try {
        operation();
    } catch (const std::runtime_error& error) {
        require(std::string_view(error.what()).find(diagnostic) != std::string_view::npos,
                "Rejection didn't identify the input problem");
        return;
    }
    throw std::runtime_error(message);
}

// 在临时目录写入最小 AEDT/NGMesh 文本，用来覆盖 Objects(...) 端口路径。
void writeFixtures(const std::filesystem::path& aedtPath,
                   const std::filesystem::path& meshPath) {
    {
        std::ofstream out(aedtPath);
        out << "$begin '1'\n"
            << "ID=0\n"
            << "BoundType='Wave Port'\n"
            << "Objects(42)\n"
            << "NumModes=1\n"
            << "$end '1'\n"
            << "Frequency='95GHz'\n"
            << "RangeStart='90GHz'\n"
            << "RangeEnd='100GHz'\n"
            << "RangeCount=101\n"
            << "SourceEntry(ID=0, Index=0, Terminal=false, Terminated=false, "
               "Magnitude='1W', Phase='0deg')\n";
    }
    {
        std::ofstream out(meshPath);
        out << "user_unit_name mm\n"
            << "user_units_per_one_meter 1000\n"
            << "body_id 42 body_name PortSheet nvelems_on_body 0\n"
            << "face_ids 99\n"
            << "bbox_xmin 0\n"
            << "bbox_ymin 0\n"
            << "bbox_zmin 0\n"
            << "bbox_xmax 1\n"
            << "bbox_ymax 1\n"
            << "bbox_zmax 0\n"
            << "pid 1 coords 0 0 0\n"
            << "pid 2 coords 1 0 0\n"
            << "pid 3 coords 0 1 0\n"
            << "pid 4 coords 0 0 1\n"
            << "facet_id 5 face_ids 7\n"
            << "seid 1 facet_id 5 vert_ids 1 2 3\n"
            << "veid 1 body_id 6 vert_ids 1 2 3 4\n";
    }
}

// 验证 AEDT objectId、NGMesh body 包围盒和几何面解析能够串联工作。
void testObjectPortResolution() {
    const auto tempDir = fixtureRoot() / "bpfem_io_parser_tests";
    std::filesystem::create_directories(tempDir);
    const auto aedtPath = tempDir / "fixture.aedt";
    const auto meshPath = tempDir / "fixture.ngmesh";
    writeFixtures(aedtPath, meshPath);

    fem::ProjectDefinition project = fem::AEDTParser{}.parse(aedtPath);
    const fem::Mesh mesh = fem::NGMeshParser{}.parse(meshPath);
    require(project.ports.size() == 1, "AEDT object port count mismatch");
    require(project.ports[0].objectId == 42, "AEDT objectId mismatch");
    require(project.ports[0].faceId == -1, "Object port should be unresolved before mesh matching");
    require(project.ports[0].excited, "AEDT source excitation mismatch");
    require(mesh.bodies.at(42).hasBounds, "NGMesh body bounds were not parsed");
    require(mesh.bodies.at(42).faceIds.size() == 1, "NGMesh standalone face_ids were not parsed");

    fem::PortFaceResolver::resolve(project, mesh);
    require(project.ports[0].faceId == 7, "Object port resolved to the wrong mesh face");

    std::filesystem::remove_all(tempDir);
}

void testUnsupportedRadiationBoundary() {
    const auto path = fixtureRoot() / "bpfem_radiation_guard.aedt";
    const auto write = [&](std::string_view text) {
        std::ofstream out(path, std::ios::binary);
        out << text;
        require(out.good(), "Unable to write the AEDT radiation test input");
    };
    const auto parse = [&] { return fem::AEDTParser{}.parse(path); };

    write("$begin '3'\nID=42\nBoundType='Radiation'\nFaces(3, 4)\n$end '3'\n");
    requireRejected(parse, "Radiation", "An AEDT Radiation face assignment was accepted");

    write("$begin 'BoundarySetup'\r\n  $begin 'Boundaries'\r\n"
          "    $begin 'Air opening'\r\n      ID=42\r\n      BoundType = 'Radiation'\r\n"
          "      Objects(1058)\r\n    $end 'Air opening'\r\n"
          "  $end 'Boundaries'\r\n$end 'BoundarySetup'\r\n");
    requireRejected(parse, "Air opening", "An AEDT Radiation object assignment was accepted");

    write("$begin '3'\nID=42\nBoundType='Radiation'\nName='Open air'\nFaces(3)\n$end '3'\n");
    requireRejected(parse, "Open air", "An AEDT Radiation assignment with a Name field was accepted");

    write("$begin 'Report'\n  BoundType='Radiation'\n$end 'Report'\n"
          "$begin '1'\nID=1\nName='Radiation'\nBoundType='Wave Port'\nFaces(1)\n$end '1'\n"
          "$begin 'BoundarySetup'\n  $begin 'Boundaries'\n    $begin 'Radiation'\n"
          "      BoundType='Perfect E'\n      Faces(3)\n    $end 'Radiation'\n"
          "  $end 'Boundaries'\n$end 'BoundarySetup'\n");
    require(parse().ports.size() == 1, "A supported boundary with a Radiation label was rejected");
    std::filesystem::remove(path);
}

class BoundaryFixture {
public:
    BoundaryFixture() {
        mesh.pointsById = {{1, {0.0, 0.0, 0.0}}, {2, {1.0, 0.0, 0.0}}, {3, {0.0, 1.0, 0.0}},
                           {4, {0.0, 0.0, 1.0}}, {5, {0.0, 0.0, -1.0}}};
        mesh.tetrahedra = {{1, 6, {1, 2, 3, 4}}};
        mesh.facets[1].faceId = 7;
        mesh.facets[2].faceId = 8;
        mesh.facets[3].faceId = 9;
        mesh.facets[4].faceId = 10;
        mesh.surfaceTriangles = {{1, 1, {1, 2, 3}}, {2, 2, {1, 2, 4}},
                                 {3, 3, {1, 3, 4}}, {4, 4, {2, 3, 4}}};
    }

    ~BoundaryFixture() {
        std::error_code cleanupError;
        std::filesystem::remove(path_, cleanupError);
    }

    fem::ProjectDefinition parse(std::string_view text) const {
        {
            std::ofstream out(path_, std::ios::binary);
            out << text;
            require(out.good(), "Unable to write the AEDT wall fixture");
        }
        return fem::AEDTParser{}.parse(path_);
    }

    fem::FEMAssembler::AffineSystem assemble(fem::ProjectDefinition project, int order) const {
        fem::PortFaceResolver::resolve(project, mesh);
        const fem::EdgeTopology topology(mesh, order);
        const fem::PortModeSolver modes(mesh, topology);
        const fem::FEMAssembler assembler(mesh, project, topology, modes);
        return assembler.buildAffineSystem();
    }

    fem::Mesh mesh;

private:
    const std::filesystem::path path_ = fixtureRoot() / "bpfem_wall_fixture.aedt";
};

void testPortIdentifiersAndModeCounts() {
    const BoundaryFixture fixture;
    const auto port = [](std::string id, std::string modes) {
        return "$begin '1'\nID=" + id + "\nBoundType='Wave Port'\nFaces(7)\nNumModes = " + modes + "\n$end '1'\n";
    };
    require(fixture.parse(port("0", "2")).ports.at(0).modes == 2, "Spaced NumModes defaulted to one");
    for (const auto& count : {"0", "1.5", "-1", "2147483648", "2broken"}) {
        requireRejected([&] { fixture.parse(port("0", count)); }, "NumModes", "Invalid NumModes defaulted to one");
    }
    requireRejected([&] { fixture.parse(port("1broken", "1")); }, "ID", "Malformed port ID accepted");
    requireRejected([&] { fixture.parse(port("1", "1") + port("1", "1")); }, "ID", "Duplicate port ID accepted");
}

void testBoundaryIdentity() {
    const BoundaryFixture fixture;
    const std::string first = "$begin '1'\nID=1\nBoundType='Wave Port'\nFaces(7)\n$end '1'\n";
    const auto read = [&](const std::string& fields) {
        return fixture.parse(first + "$begin '2'\nID=2\n" + fields + "\n$end '2'\n");
    };
    requireRejected([&] { read("BoundType=Wave Port\nFaces(8)"); }, "BoundType",
                    "Malformed second port silently changed the number of channels");
    requireRejected([&] { read("Faces(8)\nNumModes=1"); }, "BoundType",
                    "An untyped face assignment disappeared");
    const std::string wave = "BoundType='Wave Port'\nFaces(8)\nNumModes=1\n";
    for (const auto& [extra, key] : std::vector<std::pair<std::string, std::string>>{
             {"BoundType='Radiation'", "BoundType"}, {"ID=3", "ID"}, {"NumModes=2", "NumModes"},
             {"Faces(7)", "Faces"}, {"Objects(773)", "Objects"}, {"Faces(8)bad", "Faces"}}) {
        requireRejected([&] { read(wave + extra); }, key, "Conflicting AEDT boundary fields accepted");
    }
    const auto valid = read(wave + "Faces( 8 )\nObjects()\nNumModes=1\n"
        "$begin 'Nested'\nFaces(7)\nNumModes=2\nBoundType='Other'\n$end 'Nested'");
    require(valid.ports.size() == 2 && valid.ports.back().faceId == 8 && valid.ports.back().modes == 1,
            "Repeated identical fields or nested metadata changed the active port");
    const auto pmc = read("BoundType='Perfect H'\nFaces(8,\r\n 9, 10)");
    require(pmc.perfectHBoundaries.at(0).faceIds == std::vector<int>({8, 9, 10}), "Lost multiline wall list");
}

void testExplicitMaterialValue() {
    const BoundaryFixture fixture;
    const auto read = [&](const std::string& value) {
        return fixture.parse("$begin 'HFSSModel'\nName='Device'\n$begin 'Attributes'\nName='volume'\n" +
                             value + "\n$end 'Attributes'\n$end 'HFSSModel'\n");
    };
    for (const auto* value : {"dielectric", "'\"dielectric'", "'dielectric'bad", "'dielectric'\nMaterialValue='pec'"}) {
        requireRejected([&] { read(std::string("MaterialValue=") + value); }, "MaterialValue",
                        "A malformed material assignment silently reverted to vacuum");
    }
    require(!read("MaterialValue='\"\"'\nSurfaceMaterialValue='\"paint\"'").hasScopedBodyAssignments,
            "An empty sheet material introduced a volume assignment");
    require(!read("Note='sample MaterialValue=annotation'\nMaterialValue='\"\"'").hasScopedBodyAssignments,
            "Quoted property text was mistaken for a material assignment");
    requireRejected([&] { read("Name='other'\nMaterialValue='ceramic'"); }, "Name",
                    "A conflicting object name sent the material to the wrong body");
    const auto parsed = read("MaterialValue='\"ceramic\"'\nMaterialValue='ceramic'\n"
                             "$begin 'Nested'\nMaterialValue='other'\n$end 'Nested'");
    require(parsed.hasScopedBodyAssignments && parsed.bodyMaterials.at("volume") == "ceramic",
            "Equivalent or nested material assignments changed the selected body");
}

void testSourceIdentity() {
    const BoundaryFixture fixture;
    const auto read = [&](const std::string& source) {
        return fixture.parse("$begin '1'\nID=1\nBoundType='Wave Port'\nFaces(7)\n$end '1'\n"
                             "$begin '2'\nID=2\nBoundType='Wave Port'\nFaces(8)\n$end '2'\n"
                             "SourceEntry(ID=1, Magnitude='1W', Phase='0deg')\n" + source);
    };
    const auto two = read("SourceEntry(Index=0, ID=2, Magnitude='1W', Phase='0deg')");
    requireRejected([&] { fem::ResultExtractor::validatePortExcitation(two); }, "both excited",
                    "Reordered second excitation silently disappeared");
    const auto adjacent = read("SourceEntry(ID=2, Index=1, Magnitude='0W', Phase='0deg') "
                               "SourceEntry(ID=2, Index=0, Magnitude='1W', Phase='30deg')");
    require(adjacent.ports.at(1).excited && adjacent.ports[1].phaseDeg == 30., "Lost adjacent source entry");
    const auto rejected = [&](const std::string& fields, std::string_view diagnostic) {
        requireRejected([&] { read("SourceEntry(" + fields + ")"); }, diagnostic,
                        "An invalid source was silently ignored");
    };
    rejected("ID=2, Magnitude='(1W)', Phase='0deg'", "Magnitude");
    rejected("ID=2, Magnitude='0W', Magnitude='1W', Phase='0deg'", "Magnitude");
    rejected("ID=2, Magnitude='1W'bad, Phase='0deg'", "Magnitude");
    rejected("ID=2, Magnitude='1W', Phase='0deg', Phase='90deg'", "Phase");
    rejected("ID=2, Index=0, Index=1, Magnitude='1W', Phase='0deg'", "Index");
    rejected("ID=2, ID=1, Magnitude='1W', Phase='0deg'", "ID");
    rejected("ID=774, Magnitude='1W', Phase='0deg'", "774");
    rejected("Index=0, Magnitude='1W', Phase='0deg'", "ID");
    requireRejected([&] { read("SourceEntry(ID=2, Magnitude='1W', Phase='0deg'"); }, "SourceEntry",
                    "Truncated source was silently ignored");
    const std::string other = "$begin 'Report'\nSourceEntry(ID=2, Magnitude='2W', Phase='0deg')\n$end 'Report'\n";
    const auto valid = read(other + std::string("\0\xff", 2) + "SourceEntry(ID=2, Magnitude='3W', Phase='0deg')\n"
        "$begin 'Solutions'\nSourceEntry( Index=0,\r\nID=2, Note='a,b', Note='other', Magnitude='0W',\n"
        "Phase='15deg')\n$end 'Solutions'\n");
    require(!valid.ports.at(1).excited && valid.ports[1].phaseDeg == 15., "Lost or mis-scoped source metadata");
}

void testPortCalibrationFields() {
    const BoundaryFixture fixture;
    const auto read = [&](const std::string& body) {
        return fixture.parse("$begin '1'\nID=0\nBoundType='Wave Port'\nFaces(7)\n"
                             + body + "\n$end '1'\n").ports.at(0).parameters;
    };
    const std::string shift = "DoDeembed = true\r\nDeembedDist = '-1.25mm'\r\n";
    const std::string target = "DoRenorm=true\nRenormValue='43ohm'\n";
    const auto both = read(shift + target);
    require(both.deembedDistanceMeters == -0.00125 && both.targetReferenceOhm == 43.,
            "Signed plane shift or target impedance lost");
    const auto disabled = read("DoDeembed=false\nDeembedDist='2mm'\nDoRenorm=false\nRenormValue='43ohm'");
    require(disabled.deembedDistanceMeters == 0. && !disabled.targetReferenceOhm,
            "A saved parameter activated a disabled transform");
    requireRejected([&] { read("DoDeembed=typo"); }, "DoDeembed", "Malformed shift switch treated as absent");
    requireRejected([&] { read("DoRenorm=true-ish\nRenormValue='43ohm'"); }, "DoRenorm",
                    "Prefix of a malformed switch enabled renormalization");
    requireRejected([&] { read("DoDeembed=false\n" + shift); }, "DoDeembed", "Conflicting shifts accepted");
    requireRejected([&] { read(shift + "DeembedDist='2mm'"); }, "DeembedDist", "Conflicting distances accepted");
    requireRejected([&] { read(target + "RenormValue='50ohm'"); }, "RenormValue", "Conflicting targets accepted");
    requireRejected([&] { read("DoDeembed=true\nDeembedDist='2mm'broken"); }, "DeembedDist",
                    "Malformed distance silently truncated");
    requireRejected([&] { read("DoRenorm=true\nRenormValue='43ohm'broken"); }, "RenormValue",
                    "Malformed impedance silently truncated");
}

void testPortCalibrationScope() {
    const BoundaryFixture fixture;
    const auto read = [&](const std::string& body) {
        return fixture.parse("$begin '1'\nID=0\nBoundType='Wave Port'\nFaces(7)\nDoRenorm=true\n"
                             + body + "$end '1'\n").ports.at(0).parameters;
    };
    const auto mode = [](const std::string& value) {
        return "$begin 'Modes'\n$begin 'Mode1'\n" + value + "\n$end 'Mode1'\n$end 'Modes'\n";
    };
    const auto other = "$begin 'Archived'\n" + mode("RenormImp='75ohm'") + "$end 'Archived'\n";
    requireRejected([&] { read(other); }, "impedance", "Non-port mode supplied an inactive target");
    const auto selected = read(other + mode("UseIntLine=false\nCharImp='Zpv'\nRenormImp='43ohm'"));
    require(selected.targetReferenceOhm == 43. && selected.characteristicImpedance == "Zpv",
            "Nested mode metadata shadowed the active mode");
    requireRejected([&] { read(mode("UseIntLine=false\nUseIntLine=true\nRenormImp='43ohm'")); },
                    "UseIntLine", "Conflicting polarity controls accepted");
}

void testIntegrationEdgeIdentifiers() {
    const BoundaryFixture fixture;
    const auto read = [&](const std::string& id) {
        return fixture.parse("$begin '1'\nID=0\nBoundType='Wave Port'\nFaces(7)\n"
            "$begin 'Modes'\n$begin 'Mode1'\nUseIntLine=true\n$begin 'IntLine'\n"
            "$begin 'GeometryPosition'\nIsAttachedToEntity=true\nPositionType='EdgeCenter'\nEntityID=" + id +
            "\n$end 'GeometryPosition'\n$begin 'GeometryPosition'\nIsAttachedToEntity=true\n"
            "PositionType='EdgeCenter'\nEntityID=1060\n$end 'GeometryPosition'\n"
            "$end 'IntLine'\n$end 'Mode1'\n$end 'Modes'\n$end '1'\n").ports.at(0).parameters;
    };
    require(read("1062").integrationEdgeIds == std::array<int, 2>{1062, 1060},
            "Order of integration line edge IDs changed");
    for (const std::string id : {"1062.5", "1062\nEntityID=1060", "2147483648"}) {
        requireRejected([&] { read(id); }, "EntityID", "Invalid or conflicting integration edge accepted");
    }
}

void testMaterialScalars() {
    const BoundaryFixture fixture;
    const auto input = [](const std::string& parameter) {
        return "$begin 'Materials'\n$begin 'ceramic'\n" + parameter + "\n$end 'ceramic'\n$end 'Materials'\n";
    };
    const auto project = fixture.parse(input("permittivity = '4.25'\npermeability = '2'\nconductivity = '0.01'"));
    require(project.materials.count("ceramic") == 1, "Material with spaces turned into vacuum");
    const auto& m = project.materials.at("ceramic");
    require(m.relativePermittivity == 4.25 && m.relativePermeability == 2. && m.conductivity == 0.01,
            "Material scalar changed during parsing");
    for (const std::string key : {"permittivity", "permeability", "conductivity"}) {
        requireRejected([&] { fixture.parse(input(key + "=''")); }, key, "Missing material scalar accepted");
        requireRejected([&] { fixture.parse(input("$begin '" + key + "'\nx='1'\n$end '" + key + "'")); },
                        key, "Tensor material silently treated as isotropic");
    }
}

void testFrequencyGridContract() {
    const fem::SweepDefinition band{8.e9, 9.e9, 10.e9, 11};
    require(fem::buildFrequencies(band, 1) == std::vector<double>{8.e9}, "Setup single frequency changed");
    require(fem::buildFrequencies(band, 101, 1) == std::vector<double>{9.5e9}, "Midpoint selection changed");
    require(fem::buildFrequencies(band, 3) == std::vector<double>{9.e9, 9.5e9, 10.e9}, "Endpoint grid changed");
    const fem::SweepDefinition narrow{1., 1., std::nextafter(1., 2.), 3};
    requireRejected([&] { fem::buildFrequencies(narrow, 3); }, "distinct", "Repeated implicit frequency accepted");
    requireRejected([&] { fem::buildFrequencies(narrow, 3, 3); }, "distinct", "Repeated explicit frequency accepted");
    requireRejected([&] { fem::buildFrequencies({0., 2., 1., 3}, 0); }, "band", "Inverted frequency grid accepted");
    requireRejected([&] { fem::buildFrequencies({0., 1., 2., 0}, 0); }, "count", "Missing point count accepted");
}

void testPerfectHNaturalBoundary() {
    const BoundaryFixture fixture;
    const auto pmc = fixture.parse(
        "$begin 'BoundarySetup'\r\n  $begin 'Boundaries'\r\n"
        "    $begin 'Magnetic wall'\r\n      ID=42\r\n      BoundType = 'Perfect H'\r\n"
        "      Faces(7, 8, 9, 10)\r\n    $end 'Magnetic wall'\r\n"
        "  $end 'Boundaries'\r\n$end 'BoundarySetup'\r\n");
    for (const int order : {0, 1}) {
        require(fixture.assemble(pmc, order).constrainedDofs.empty(),
                "Perfect H exterior faces must be natural boundaries");
    }
    const auto mixed = fixture.parse("$begin '3'\nBoundType='Perfect H'\nFaces(7)\n$end '3'\n");
    const auto affine = fixture.assemble(mixed, 1);
    const fem::EdgeTopology topology(fixture.mesh, 1);
    for (const int dof : topology.faceFirstDofsForNodes(1, 2, 3)) {
        require(dof >= 0 && !affine.constrainedDofs.count(dof),
                "An order-one Perfect H face trace remained PEC");
    }
    require(affine.constrainedDofs.count(topology.edgeZeroDofForNodes(1, 2)) == 1,
            "A Perfect H face released an edge shared with a PEC wall");
}

void testUnsupportedAndInvalidWalls() {
    BoundaryFixture fixture;
    const auto impedance = [] {
        return "$begin 'BoundarySetup'\n$begin 'Boundaries'\n$begin 'Loaded wall'\n"
               "ID=17\nBoundType = 'Impedance'\nFaces(7)\n"
               "$end 'Loaded wall'\n$end 'Boundaries'\n$end 'BoundarySetup'\n";
    };
    requireRejected([&] { fixture.parse(impedance()); }, "Impedance",
                    "An unsupported AEDT Impedance assignment was accepted");
    requireRejected([&] { fixture.parse(impedance()); }, "Loaded wall",
                    "The unsupported boundary diagnostic omitted its name");
    requireRejected([&] { fixture.parse("$begin '1'\nBoundType='Perfect H'\n$end '1'\n"); },
                    "Faces", "A Perfect H boundary without a face assignment was accepted");
    const auto missing = fixture.parse(
        "$begin '1'\nName='Missing wall'\nBoundType='Perfect H'\nFaces(99)\n$end '1'\n");
    requireRejected([&] { fixture.assemble(missing, 0); }, "face 99",
                    "A Perfect H face missing from the mesh was accepted");

    const auto pmc = "$begin '1'\nBoundType='Perfect H'\nFaces(7)\n$end '1'\n";
    const auto rejectAssembly = [&](std::string_view assignment, std::string_view diagnostic, const char* message) {
        const auto project = fixture.parse(std::string(pmc) + std::string(assignment));
        requireRejected([&] { fixture.assemble(project, 0); }, diagnostic, message);
    };
    rejectAssembly("$begin '2'\nBoundType='Perfect E'\nFaces(7)\n$end '2'\n", "Perfect E",
                   "Overlapping Perfect H and Perfect E assignments were accepted");
    rejectAssembly("$begin '2'\nBoundType='Wave Port'\nFaces(7)\n$end '2'\n", "wave port",
                   "A Perfect H assignment on a wave port was accepted");
    rejectAssembly("$begin '2'\nBoundType='Wave Port'\nFaces(8)\n$end '2'\n", "shares an edge",
                   "A Perfect H face touching a wave port edge was accepted");

    const auto interior = fixture.parse(pmc);
    fixture.mesh.tetrahedra.push_back({2, 6, {1, 2, 3, 5}});
    requireRejected([&] { fixture.assemble(interior, 0); }, "exterior",
                    "An internal Perfect H assignment was accepted");
}

void testPerfectEAssignments() {
    BoundaryFixture fixture;
    const auto wall = "$begin '2'\nBoundType='Perfect E'\nFaces(7)\n$end '2'\n";
    auto project = fixture.parse(wall);
    project.explicitPecFaces.push_back(99);
    requireRejected([&] { fixture.assemble(project, 0); }, "face 99",
                    "A Perfect E face missing from the retained mesh was accepted");

    project = fixture.parse(std::string(wall) + "$begin '3'\nID=1\nBoundType='Wave Port'\nFaces(7)\n$end '3'\n");
    requireRejected([&] { fixture.assemble(project, 0); }, "Perfect E",
                    "A Perfect E assignment on a wave port was silently ignored");

    project.ports.front().faceId = 8;
    const auto adjacent = fixture.assemble(project, 1);
    const fem::EdgeTopology topology(fixture.mesh, 1);
    for (int dof : topology.faceFirstDofsForNodes(1, 2, 4)) {
        require(!adjacent.constrainedDofs.count(dof), "A shared PEC edge constrained the entire port");
    }
    fixture.mesh.surfaceTriangles.front().vertexIds = {4, 1, 2};
    requireRejected([&] { fixture.assemble(project, 0); }, "Perfect E",
                    "Two distinct face IDs concealed overlapping PEC and port triangles");

    fixture.mesh.surfaceTriangles.front().vertexIds = {1, 2, 5};
    requireRejected([&] { fixture.assemble(project, 0); }, "face 7",
                    "A Perfect E triangle with no adjacent volume element was accepted");
}

void testVolumeLossTangents() {
    BoundaryFixture fixture;
    fixture.mesh.bodies[6].name = "MagneticBlock";
    fixture.mesh.pointIds = {1, 2, 3, 4, 5};
    const std::string wall = "$begin '1'\nBoundType='Perfect H'\nFaces(7,8,9,10)\n$end '1'\n";
    const auto material = [&](const std::string& extra) {
        return fixture.parse(wall + "$begin 'Materials'\n$begin 'ferrite'\npermittivity='4'\npermeability='2'\n"
            + extra + "$end 'ferrite'\n$end 'Materials'\n"
                      "$begin 'Attributes'\nName='MagneticBlock'\nMaterialValue='ferrite'\n$end 'Attributes'\n");
    };
    const auto lossless = material("dielectric_loss_tangent='0'\nmagnetic_loss_tangent='0'\n");
    const auto dielectric = material("dielectric_loss_tangent='0.1'\n");
    const auto magnetic = material("magnetic_loss_tangent='0.2'\n");
    const auto lossy = material("dielectric_loss_tangent='0.1'\nmagnetic_loss_tangent='0.2'\n");
    const fem::EdgeTopology topology(fixture.mesh, 0);
    const fem::PortModeSolver modes(fixture.mesh, topology);
    const fem::FEMAssembler reference(fixture.mesh, lossless, topology, modes);
    const fem::FEMAssembler direct(fixture.mesh, lossy, topology, modes);
    const auto affine = reference.buildAffineSystem();
    require(affine.lossless, "Zero loss tangents changed the lossless material domain");
    require(!fem::FEMAssembler(fixture.mesh, dielectric, topology, modes).buildAffineSystem().lossless,
            "A nonzero dielectric loss tangent entered the lossless affine path");
    require(!fem::FEMAssembler(fixture.mesh, magnetic, topology, modes).buildAffineSystem().lossless,
            "A nonzero magnetic loss tangent entered the lossless affine path");

    constexpr double frequency = 200.0e6;
    const double k0 = 2 * fem::pi * frequency / fem::c0;
    std::vector<std::complex<double>> x(topology.edgeCount());
    x[static_cast<std::size_t>(topology.edgeZeroDofForNodes(1, 2))] = 1.0;
    const auto kx = affine.K.multiply(x);
    const auto mx = affine.M.multiply(x);
    std::vector<std::complex<double>> rhs;
    const auto actual = direct.assemble(frequency, rhs).multiply(x);
    for (std::size_t i = 0; i < actual.size(); ++i) {
        const auto expected = kx[i] / std::complex<double>(1, -0.2)
            - k0 * k0 * std::complex<double>(1, -0.1) * mx[i];
        require(std::abs(actual[i] - expected) <= 1.e-12 * (1.0 + std::abs(expected)),
                "The Direct operator does not use the expected complex scalar permeability and permittivity");
    }

    const auto fieldPath = fixtureRoot() / "bpfem_magnetic_material_field.vtu";
    const auto readMagneticField = [&](const fem::ProjectDefinition& project) {
        fem::OutputWriter::writeVTU(fieldPath, fixture.mesh, project, topology, x, frequency);
        const std::string text = fem::readTextFile(fieldPath);
        std::filesystem::remove(fieldPath);
        const auto samples = [&](const std::string& component) {
            const auto position = text.find("Name=\"H_" + component + "\"");
            require(position != std::string::npos, "VTU did not export the magnetic field");
            const auto begin = text.find('>', position) + 1;
            const auto end = text.find("</DataArray>", begin);
            std::istringstream values(text.substr(begin, end - begin));
            return std::vector<double>(std::istream_iterator<double>(values), std::istream_iterator<double>());
        };
        const auto real = samples("real");
        const auto imag = samples("imag");
        require(real.size() == imag.size() && !real.empty(), "VTU magnetic field sample count mismatch");
        std::vector<std::complex<double>> values;
        for (std::size_t i = 0; i < real.size(); ++i) values.emplace_back(real[i], imag[i]);
        return values;
    };
    const auto field = readMagneticField(lossy);
    const auto vacuum = readMagneticField(fixture.parse(wall));
    require(field.size() == vacuum.size(), "VTU materials changed the field geometry");
    for (std::size_t i = 0; i < field.size(); ++i) {
        const auto expected = vacuum[i] / std::complex<double>(2.0, -0.4);
        require(std::abs(field[i] - expected) <= 1.e-12 * (1.0 + std::abs(expected)),
                "VTU H field did not use the assigned body's complex permeability");
    }
}

void testInvalidLossTangentValues() {
    const BoundaryFixture fixture;
    const auto reject = [&](const std::string& assignment, std::string_view field) {
        requireRejected([&] {
            fixture.parse("$begin 'Materials'\n$begin 'ceramic'\npermittivity='2'\n" + assignment
                          + "$end 'ceramic'\n$end 'Materials'\n");
        }, field, "A material with an invalid loss tangent was accepted");
    };
    reject("dielectric_loss_tangent='-0.05'\n", "dielectric_loss_tangent");
    reject("magnetic_loss_tangent='1e999'\n", "magnetic_loss_tangent");
    reject("magnetic_loss_tangent='0.1W'\n", "magnetic_loss_tangent");
    reject("dielectric_loss_tangent='pwl(loss,Freq)'\n", "dielectric_loss_tangent");
}

void testScopedBodyMaterialAssignments() {
    BoundaryFixture fixture;
    fixture.mesh.bodies[6].name = "MismatchedMeshBody";
    const auto scoped = fixture.parse(
        "$begin 'HFSSModel'\nName='Driven'\n$begin 'Attributes'\n"
        "Name='AssignedBody'\nMaterialValue='vacuum'\n$end 'Attributes'\n$end 'HFSSModel'\n");
    requireRejected([&] { fixture.assemble(scoped, 0); }, "MismatchedMeshBody",
                    "A mesh body without an assignment in the AEDT model was treated as vacuum");
    fixture.mesh.bodies[6].name = "AssignedBody";
    require(fixture.assemble(scoped, 0).lossless, "An explicit vacuum assignment was rejected");
    fixture.mesh.bodies[7].name = "AssignedBody";
    fixture.mesh.tetrahedra.push_back({2, 7, {1, 2, 3, 5}});
    requireRejected([&] { fem::verifyBodyMaterialAssignments(fixture.mesh, scoped); }, "Duplicate active mesh body name",
                    "One assigned object matched two active mesh bodies");
    fixture.mesh.tetrahedra.pop_back();
    const auto conflicting = "$begin 'HFSSModel'\nName='Driven'\n"
        "$begin 'Attributes'\nName='AssignedBody'\nMaterialValue='vacuum'\n$end 'Attributes'\n"
        "$begin 'Attributes'\nName='AssignedBody'\nMaterialValue='ferrite'\n$end 'Attributes'\n$end 'HFSSModel'\n";
    requireRejected([&] { fixture.parse(conflicting); }, "AssignedBody",
                    "Conflicting materials assigned to one AEDT object were silently overwritten");
    const auto compact = fixture.parse("Frequency='1GHz'\n");
    require(fixture.assemble(compact, 0).lossless, "The compact fixture's vacuum default was rejected");
}

void testAedtDesignSelectionAndSweepRange() {
    const auto path = fixtureRoot() / "bpfem_design_selection.aedt";
    {
        std::ofstream out(path);
        out << "$begin 'AnsoftProject'\n$begin 'Materials'\n$begin 'ceramic'\n"
               "permittivity='4'\n$end 'ceramic'\n$end 'Materials'\n"
               "$begin 'HFSSModel'\nName='OldDesign'\n"
               "$begin 'Attributes'\nName='Active'\nMaterialValue='vacuum'\n$end 'Attributes'\n"
               "$begin 'BoundarySetup'\n$begin 'Boundaries'\n$begin 'Old Wall'\n"
               "BoundType='Radiation'\nFaces(1)\n$end 'Old Wall'\n$end 'Boundaries'\n$end 'BoundarySetup'\n"
               "$end 'HFSSModel'\n"
               "$begin 'HFSSModel'\nName='SelectedDesign'\n"
               "$begin 'Attributes'\nName='Active'\nMaterialValue='ceramic'\n$end 'Attributes'\n"
               "$begin 'AnalysisSetup'\n$begin 'SolveSetups'\n"
               "$begin 'FirstSetup'\nFrequency='80GHz'\n$end 'FirstSetup'\n"
               "$begin 'SelectedSetup'\nFrequency='95GHz'\n$begin 'Sweeps'\n"
               "$begin 'OldBand'\nRangeStart='80GHz'\nRangeEnd='85GHz'\n$end 'OldBand'\n"
               "$begin 'SelectedBand'\nRangeStart='90GHz'\nRangeEnd='100GHz'\n$end 'SelectedBand'\n"
               "$end 'Sweeps'\n$end 'SelectedSetup'\n$end 'SolveSetups'\n$end 'AnalysisSetup'\n"
               "$end 'HFSSModel'\n$end 'AnsoftProject'\n";
    }
    const fem::AEDTParser parser;
    requireRejected([&] { parser.parse(path); }, "explicit design", "An ambiguous design was selected implicitly");
    requireRejected([&] { parser.parse(path, "MissingDesign"); }, "MissingDesign", "An absent AEDT design was accepted");
    const auto project = parser.parse(path, "SelectedDesign");
    require(project.bodyMaterials.at("Active") == "ceramic" && project.materials.at("ceramic").relativePermittivity == 4.0,
            "Selecting an AEDT design failed to scope its objects or preserve its material library");
    const auto range = parser.readSweepRange(path, "SelectedDesign", "SelectedSetup", "SelectedBand");
    require(range && range->setupFrequencyHz == 95.e9 && range->startHz == 90.e9 && range->endHz == 100.e9,
            "Paired sweep metadata did not select the requested AEDT design, setup and sweep");
    requireRejected([&] { parser.readSweepRange(path, "SelectedDesign", "SelectedSetup", "MissingBand"); },
                    "MissingBand", "A pairing request for a nonexistent sweep was accepted");
    {
        std::ofstream compact(path);
        compact << "Frequency='95GHz'\nRangeStart='90GHz'\nRangeEnd='100GHz'\n";
    }
    require(!parser.readSweepRange(path, "SelectedDesign", "SelectedSetup", "SelectedBand"),
            "A compact input falsely supplied a verified design scope");
    std::filesystem::remove(path);
}

void testDuplicateMeshBodyIds() {
    const auto path = fixtureRoot() / "bpfem_invalid_body_ids.ngmesh";
    {
        std::ofstream out(path);
        out << "body_id 6 body_name First\nbody_id 6 body_name Second\n";
    }
    requireRejected([&] { fem::NGMeshParser{}.parse(path); }, "Duplicate NGMesh body ID 6",
                    "Two NGMesh objects with the same body ID were silently merged");
    std::filesystem::remove(path);
}

fem::Mesh parseMeshFixture(std::string_view extra) {
    const auto path = fixtureRoot() / "bpfem_element_check.ngmesh";
    std::ofstream out(path);
    out << "body_id 6 body_name vacuum\n"
           "pid 1 coords 0 0 0\npid 2 coords 1e-7 0 0\n"
           "pid 3 coords 0 1e-7 0\npid 4 coords 0 0 1e-7\n"
           "veid 1 body_id 6 nv 4 vert_ids 1 2 3 4 locked 0\n" << extra;
    out.close();
    require(out.good(), "Unable to write mesh validation fixture");
    struct Cleanup {
        std::filesystem::path path;
        ~Cleanup() {
            std::error_code ec;
            std::filesystem::remove(path, ec);
        }
    } cleanup{path};
    return fem::NGMeshParser{}.parse(path);
}

void testMalformedMeshPoints() {
    requireRejected([] { parseMeshFixture("veid 56 body_id 6tail nv 4 vert_ids 1 2 3 4\n"); },
                    "tetrahedron 56", "Invalid body suffix accepted");
    requireRejected([] { parseMeshFixture("facet_id 50 face_ids BAD\n"); },
                    "facet 50", "Missing facet face_id accepted");
    requireRejected([] { parseMeshFixture("veid 57 body_id 6 nv 4 vert_ids 1 2 3 4 5\n"); },
                    "tetrahedron 57", "Numerical data exceeding declared element size accepted");
    const auto extra = parseMeshFixture("   pid +5 coords +1.0e-7\t+2.5E-7 0  tag 2\n");
    require(extra.pointsById.at(5).y == 2.5e-7, "Valid signed or tab-delimited coordinates changed");
    requireRejected([] { parseMeshFixture("user_units_per_one_meter 1bad\n"); }, "user_units_per_one_meter",
                    "Numeric prefix accepted as user units");
    requireRejected([] { parseMeshFixture("pid 5 coords 0 0 3.5.1\n"); }, "point ID 5",
                    "Invalid coordinate suffix was ignored");
    requireRejected([] { parseMeshFixture("veid 51 body_id 6 nv 4 vert_ids 1 2 3 4bad\n"); },
                    "tetrahedron 51", "Numeric prefix accepted as a vertex ID");
    requireRejected([] { parseMeshFixture("user_units_per_one_meter 0\n"); }, "user_units_per_one_meter",
                    "Zero scale accepted for user units");
    requireRejected([] { parseMeshFixture("facet_id 8 face_ids 10\nfacet_id 8 face_ids 11\n"); },
                    "Duplicate NGMesh facet ID 8", "Repeated facet replaced a surface mapping");
    requireRejected([] { parseMeshFixture("facet_id 9 face_ids 1\nseid 2 facet_id 10 vert_ids 1 2 3\n"); },
                    "facet 10", "A triangle silently created an unknown facet");
    requireRejected([] { parseMeshFixture("body_id 10 body_name copper nvelems_on_body junk\n"); },
                    "nvelems_on_body", "An invalid element count was treated as an empty excluded body");
    requireRejected([] { parseMeshFixture("veid 5 body_id 6 nv 10 vert_ids 1 2 3 4 5 6 7 8 9 10\n"); },
                    "tetrahedron 5", "A higher-order cell was silently truncated to four vertices");
    requireRejected([] { parseMeshFixture("pid 3 coords 0 2e-7 0\n"); }, "point ID 3",
                    "A second coordinate record silently replaced a point");
    requireRejected([] { parseMeshFixture("pid 5 coords 1 2\n"); }, "point ID 5",
                    "A truncated coordinate was accepted as zero");
    requireRejected([] { parseMeshFixture("pid 5 coords 0 0 1e400\n"); }, "point ID 5",
                    "An overflowing coordinate was accepted");
}

void testUniqueVolumeCells() {
    const auto path = fixtureRoot() / "active-cells.ngmesh";
    const auto read = [&](const char* extra) {
        std::ofstream file;
        file.exceptions(std::ios::badbit | std::ios::failbit);
        file.open(path);
        file << "body_id 1 body_name first\nbody_id 2 body_name second\nbody_id 3 body_name background\n"
                "pid 1 coords 0 0 0\npid 2 coords 1 0 0\npid 3 coords 0 1 0\n"
                "pid 4 coords 0 0 1\npid 5 coords 0 0 -1\n"
                "veid 31 body_id 1 vert_ids 3 2 1 4\nveid 11 body_id 2 vert_ids 1 2 3 5\n"
             << extra;
        file.close();
        return fem::NGMeshParser{}.parse(path);
    };
    // Two neighbours may share a face. Background cells are not integrated.
    const auto valid = read("veid 71 body_id 3 vert_ids 1 2 3 4\n");
    require(valid.tetrahedra.size() == 2 && valid.tetrahedra.front().id == 31 &&
            valid.tetrahedra.front().vertexIds == std::array<int, 4>{3, 2, 1, 4} &&
            valid.tetrahedra.back().id == 11, "Cell validation changed the active mesh or its orientation");
    for (const auto* extra : {"veid 71 body_id 1 vert_ids 3 2 1 4\n",
                              "veid 71 body_id 2 vert_ids 4 1 2 3\n"}) {
        try {
            (void)read(extra);
            require(false, "A second copy of an active tetrahedron reached integration");
        } catch (const std::runtime_error& error) {
            const std::string diagnostic = error.what();
            if (diagnostic.find("Duplicate") == std::string::npos ||
                diagnostic.find("tetrahedron") == std::string::npos) throw;
        }
    }
}

void testInvalidRetainedElements() {
    requireRejected([] { parseMeshFixture("veid 17 body_id 6 vert_ids 1 2 3 99\n"); },
                    "tetrahedron 17", "A missing vertex reference was accepted");
    requireRejected([] { parseMeshFixture("veid 18 body_id 6 vert_ids 1 2 3\n"); },
                    "tetrahedron 18", "A truncated vertex list was accepted");
    requireRejected([] { parseMeshFixture("veid 19 body_id 6 vert_ids 1 2 3 1\n"); },
                    "tetrahedron 19", "A tetrahedron with repeated vertices was accepted");
    requireRejected([] { parseMeshFixture("pid 5 coords 1e-7 1e-7 0\nveid 20 body_id 6 vert_ids 1 2 3 5\n"); },
                    "tetrahedron 20", "A coplanar tetrahedron was accepted");
    requireRejected([] { parseMeshFixture("facet_id 1 face_ids 1\nseid 32 facet_id 1 vert_ids 1 2 98\n"); },
                    "triangle 32", "A surface triangle with a missing vertex was accepted");
    requireRejected([] { parseMeshFixture("facet_id 1 face_ids 1\nseid 33 facet_id 1 vert_ids 1 2 1\n"); },
                    "triangle 33", "A surface triangle with repeated vertices was accepted");
}

void testBackgroundRemovedBeforeValidation() {
    const auto mesh = parseMeshFixture("body_id 9 body_name background face_ids 88\n"
        "facet_id 2 face_ids 88\nseid 6 facet_id 2 vert_ids 1 2 99\n"
        "veid 7 body_id 9 vert_ids 1 2 3 3\n");
    require(mesh.tetrahedra.size() == 1 && mesh.tetrahedra.front().id == 1
            && mesh.surfaceTriangles.empty() && mesh.pointsById.size() == 4,
            "Background removal invalidated a small but valid retained tetrahedron");
}

void testNoTraceOnlyDofs() {
    auto mesh = parseMeshFixture("pid 5 coords 0 0 -1\nfacet_id 2 face_ids 7 88\n"
                                 "seid 6 facet_id 2 vert_ids 1 2 5\n");
    for (int order : {0, 1}) {
        requireRejected([&] { fem::EdgeTopology topology(mesh, order); }, "face 7",
                        "Surface-only edges were allocated as unconstrained volume DOFs");
    }
    // Every edge exists individually, but no active element has this triangular face.
    mesh.pointsById[6] = {2, 0, 0};
    mesh.tetrahedra.push_back({2, 6, {1, 3, 5, 6}});
    mesh.tetrahedra.push_back({3, 6, {2, 3, 5, 6}});
    for (int order : {0, 1}) {
        requireRejected([&] { fem::EdgeTopology topology(mesh, order); }, "face 7",
                        "A triangle with three separate volume edges was mistaken for a volume face");
    }
}

void testExcludedPecTrace() {
    const BoundaryFixture fixture;
    auto project = fixture.parse("$begin 'Attributes'\nName='rod'\nMaterialValue='\"pec\"'\n"
                                 "SolveInside=false\n$end 'Attributes'\n");
    auto mesh = parseMeshFixture("body_id 8 body_name rod nvelems_on_body 0 face_ids 88\n"
                                 "body_id 9 body_name background face_ids 99\n"
                                 "pid 5 coords 0 0 -1\npid 6 coords 0 1 -1\n"
                                 "veid 2 body_id 9 vert_ids 1 2 5 6\n"
                                 "facet_id 2 face_ids 7 88\n"
                                 "seid 6 facet_id 2 vert_ids 5 1 2\n"
                                 "seid 7 facet_id 2 vert_ids 3 2 1\n");
    requireRejected([&] { fem::NGMeshParser::retainVolumeSurfaces(mesh, {}); }, "triangle 6",
                    "An unknown orphan was discarded");
    const auto reject = [&](fem::ProjectDefinition protectedProject) {
        requireRejected([&] { fem::NGMeshParser::retainVolumeSurfaces(mesh, protectedProject); },
                        "triangle 6", "An assigned boundary was silently removed");
    };
    auto wall = project;
    wall.explicitPecFaces = {7};
    reject(wall);
    wall = project;
    wall.perfectHBoundaries.push_back({"wall", "2", {88}});
    reject(wall);
    wall = project;
    wall.ports = {{0, 88}};
    reject(wall);
    auto unknown = mesh;
    unknown.surfaceTriangles[0].touchedBackground = false;
    requireRejected([&] { fem::NGMeshParser::retainVolumeSurfaces(unknown, project); }, "triangle 6",
                    "An orphan with no background evidence was discarded");
    require(fem::NGMeshParser::retainVolumeSurfaces(mesh, project) == 1
            && mesh.surfaceTriangles.size() == 1 && mesh.surfaceTriangles.front().id == 7
            && mesh.facets.at(2).surfaceTriangleIds == std::vector<int>{7},
            "An inactive PEC trace was retained or a volume trace was removed");
    for (int order : {0, 1}) {
        const fem::EdgeTopology topology(mesh, order);
        require(topology.edgeCount() == (order == 0 ? 6 : 20) && topology.geometricEdgeCount() == 6,
                "Inactive PEC traces created unsupported DOFs");
    }
}

void testTranslatedTetraGradients() {
    using fem::Vec3;
    // All errors below are dimensionless. Both shapes are well conditioned.
    constexpr double tolerance = 128.0 * std::numeric_limits<double>::epsilon();
    for (double h : {1.0e-6, 1.0e-3, 1.0}) {
        for (double s : {0.0, 1.0, 10.0, 100.0}) {
            const std::array<Vec3, 4> right{{{s, s, s}, {s+h, s, s}, {s, s+h, s}, {s, s, s+h}}};
            const std::array<Vec3, 4> skew{{{s, -s, s}, {s+h, -s+0.1*h, s-0.25*h},
                                            {s+0.35*h, -s+h, s}, {s, -s+0.25*h, s+1.4*h}}};
            // At a large offset the represented edge length can differ from h.
            const double inv = 1.0 / (right[1].x - right[0].x);
            const std::array<Vec3, 4> exact{{{-inv, -inv, -inv}, {inv, 0, 0}, {0, inv, 0}, {0, 0, inv}}};
            for (const auto* shape : {&right, &skew}) {
                std::array<int, 4> order{0, 1, 2, 3};
                do {
                    std::array<Vec3, 4> p{};
                    for (int i = 0; i < 4; ++i) p[i] = (*shape)[order[i]];
                    const auto g = fem::tetraGradients(p);
                    Vec3 sum{};
                    for (int i = 0; i < 4; ++i) {
                        sum = sum + g[i];
                        if (shape == &right) {
                            require(fem::norm(g[i] - exact[order[i]]) <= tolerance * inv,
                                    "Translated right tetrahedron lost its analytic gradient");
                        }
                        // Each linear shape function takes value one at its own vertex and zero elsewhere.
                        for (int j = 0; j < 4; ++j) {
                            for (int k = 0; k < j; ++k) {
                                const double expected = (i == j) - (i == k);
                                require(std::abs(fem::dot(g[i], p[j] - p[k]) - expected) <= tolerance,
                                        "Tetrahedron gradient does not reproduce vertex differences");
                            }
                        }
                    }
                    require(h * fem::norm(sum) <= tolerance, "Tetrahedron gradients do not sum to zero");
                } while (std::next_permutation(order.begin(), order.end()));
            }
        }
    }
}

void testTetraGradientDegeneracyThreshold() {
    for (double height : {0.0, 0.5e-30, 1.0e-30, 2.0e-30, -2.0e-30}) {
        const std::array<fem::Vec3, 4> p{{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, height}}};
        const auto g = fem::tetraGradients(p);
        if (std::abs(height) < 1.0e-30) {
            for (const auto& row : g) require(fem::norm(row) == 0.0, "Degenerate gradient was nonzero");
        } else {
            require(std::abs(g[3].z * height - 1.0) <= 128.0 * std::numeric_limits<double>::epsilon(),
                    "Signed volume or tetrahedron gradient threshold changed");
        }
    }
}

void testInvalidInMemoryMesh() {
    BoundaryFixture fixture;
    fixture.mesh.tetrahedra.front().id = 40;
    fixture.mesh.pointsById[4] = {1, 1, 0};
    requireRejected([&] { fixture.assemble({}, 0); }, "tetrahedron 40",
                    "Assembly silently skipped a degenerate in-memory element");
    // EdgeTopology reads the points too. Isolate the assembler's own cache validation.
    const fem::ProjectDefinition project;
    const fem::EdgeTopology topology(fixture.mesh, 0);
    const fem::PortModeSolver modes(fixture.mesh, topology);
    fixture.mesh.pointsById.erase(4);
    requireRejected([&] { fem::FEMAssembler(fixture.mesh, project, topology, modes).buildAffineSystem(); }, "tetrahedron 40",
                    "Assembly silently skipped an in-memory element with a missing node");
}

void testDuplicatePortFaces() {
    fem::Mesh mesh;
    mesh.pointsById = {{1, {0.0, 0.0, 0.0}}, {2, {1.0, 0.0, 0.0}}, {3, {0.0, 1.0, 0.0}}};
    mesh.facets[1].faceId = 7;
    mesh.surfaceTriangles = {{1, 1, {1, 2, 3}}};
    mesh.bodies[42].hasBounds = true;
    mesh.bodies[42].boundsMax = {1.0, 1.0, 0.0};
    mesh.bodies[43] = mesh.bodies[42];

    fem::ProjectDefinition project;
    project.ports = {{1, 7}, {2, 7}};
    requireRejected([&] { fem::PortFaceResolver::resolve(project, mesh); }, "face 7",
                    "Duplicate direct-face ports were accepted");

    project.ports[1].faceId = -1;
    project.ports[1].objectId = 42;
    requireRejected([&] { fem::PortFaceResolver::resolve(project, mesh); }, "face 7",
                    "A sheet port was allowed to alias a direct-face port");

    project.ports[0].faceId = -1;
    project.ports[0].objectId = 43;
    project.ports[1].faceId = -1;
    requireRejected([&] { fem::PortFaceResolver::resolve(project, mesh); }, "face 7",
                    "Two sheet objects were allowed to resolve to the same face");
}

void testNamedAndNumberedPortOrdering() {
    const auto path = fixtureRoot() / "bpfem_port_names.aedt";
    {
        std::ofstream out(path);
        out << "$begin '1'\nID=7\nBoundType='Wave Port'\nFaces(1)\n$end '1'\n"
               "$begin 'BoundarySetup'\n  $begin 'Boundaries'\n"
               "    $begin 'Input A'\n      ID=2\n      BoundType='Wave Port'\n      Faces(2)\n"
               "    $end 'Input A'\n  $end 'Boundaries'\n$end 'BoundarySetup'\n";
    }
    const auto project = fem::AEDTParser{}.parse(path);
    std::filesystem::remove(path);
    require(project.ports.size() == 2, "Named or compact port was omitted");
    require(project.ports[0].id == 2 && project.ports[0].name == "Input A", "Named port mapping was lost");
    require(project.ports[1].id == 7 && project.ports[1].name == "1", "Compact port mapping was lost");
}

void testSourceEntries() {
    const auto path = fixtureRoot() / "source-modes.aedt";
    const auto read = [&](const char* sources) {
        {
            std::ofstream out(path);
            out << "$begin '1'\nID=1\nBoundType='Wave Port'\nFaces(7)\nNumModes=2\n$end '1'\n"
                << sources;
        }
        return fem::AEDTParser{}.parse(path);
    };
    const auto primary = read(
        "SourceEntry(ID=1, Index=0, Magnitude='2W', Phase='90deg')\n"
        "SourceEntry(ID=1, Index=1, Magnitude='0W', Phase='0deg')\n");
    require(primary.ports.size() == 1 && primary.ports[0].modes == 2, "Missing two-mode fixture");
    require(primary.ports[0].excited &&
            primary.ports[0].magnitudeW == 2. && primary.ports[0].phaseDeg == 90.,
            "Inactive auxiliary mode overwrote the primary source");
    const auto reverse = read(
        "SourceEntry(ID=1, Index=1, Magnitude='0W', Phase='90deg')\n"
        "SourceEntry(ID=1, Magnitude='2W', Phase='90deg')\n"
        "SourceEntry(ID=1, Phase='90deg', Index=0, Magnitude='2W')\n");
    require(reverse.ports.at(0).excited && reverse.ports[0].magnitudeW == 2. &&
            reverse.ports[0].phaseDeg == 90., "Repeated identical primary source changed the drive");
    requireRejected([&] { read("SourceEntry(ID=1, Index=0, Magnitude='1W')"); },
                    "Phase", "Incomplete source silently ignored");
    requireRejected([&] { read("SourceEntry(ID=1, Index=1, Magnitude='1W', Phase='0deg')"); },
                    "mode index", "Higher mode drive was silently assigned to the primary mode");
    requireRejected([&] { read("SourceEntry(ID=1, Index=0, Magnitude='-1W', Phase='0deg')"); },
                    "negative", "Negative source power was silently disabled");
    requireRejected([&] { read("SourceEntry(ID=1, Index=0, Magnitude='1W', Phase='0deg')\n"
                               "SourceEntry(ID=1, Index=0, Magnitude='1W', Phase='180deg')"); },
                    "Conflicting", "Conflicting source definitions used the last one");
    std::filesystem::remove(path);
}

void testSingleColumnExcitation() {
    fem::ProjectDefinition project;
    const auto validate = [&] { fem::ResultExtractor::validatePortExcitation(project); };
    requireRejected(validate, "first port", "A project without ports was accepted for S11/S21");

    project.ports = {{1, 7}, {2, 8}};
    requireRejected(validate, "first port", "A project without excitation was accepted");

    project.ports[0].excited = true;
    requireRejected(validate, "positive", "A zero-power excitation was accepted");

    project.ports[0].excited = false;
    project.ports[1].excited = true;
    project.ports[1].magnitudeW = 1.0;
    requireRejected(validate, "first port", "Exciting only the second port was accepted");

    project.ports[0].excited = true;
    project.ports[0].magnitudeW = 2.0;
    requireRejected(validate, "positive", "Multiple positive-power excitations were accepted");

    project.ports[1].excited = false;
    project.ports[1].magnitudeW = 0.0;
    project.ports[0].phaseDeg = 90.0;
    validate();
    project.ports[1].excited = true;
    project.ports[1].magnitudeW = std::numeric_limits<double>::quiet_NaN();
    requireRejected(validate, "power", "NaN secondary excitation was silently accepted");
    project.ports[1].magnitudeW = -1.0;
    requireRejected(validate, "power", "Negative secondary excitation was silently accepted");
    project.ports[1].magnitudeW = 0.0;
    project.ports[1].phaseDeg = std::numeric_limits<double>::infinity();
    requireRejected(validate, "phase", "Non-finite secondary phase was silently accepted");
    project.ports[1].phaseDeg = 0.;
    project.ports[1].excited = false;

    project.ports[0].phaseDeg = std::numeric_limits<double>::infinity();
    requireRejected(validate, "phase", "A non-finite excitation phase was accepted");

    project.ports[0].phaseDeg = 0.0;
    project.ports[0].magnitudeW = std::numeric_limits<double>::infinity();
    requireRejected(validate, "positive", "A non-finite excitation power was accepted");
}

void testDielectricInterfaceAssembly() {
    const auto path = fixtureRoot() / "bpfem_dielectric_interface.aedt";
    {
        std::ofstream out(path);
        out << "$begin 'Materials'\n$begin 'ceramic'\npermittivity='4'\n"
            << "thermal_conductivity='25'\n$end 'ceramic'\n$end 'Materials'\n"
            << "$begin 'Attributes'\nName='Window_1'\nMaterialValue='\"ceramic\"'\n$end 'Attributes'\n"
            << "$begin '5'\nBoundType='Perfect E'\nFaces(10, 13)\n$end '5'\n";
    }
    auto project = fem::AEDTParser{}.parse(path);
    std::filesystem::remove(path);
    require(project.bodyMaterials.at("Window_1") == "ceramic", "AEDT object material mapping lost");
    require(project.materials.at("ceramic").conductivity == 0.0,
            "Thermal conductivity was used as electrical conductivity");
    require(project.explicitPecFaces == std::vector<int>({10, 13}), "AEDT Perfect E faces were lost");
    auto pec = project;
    project.explicitPecFaces.clear();

    fem::Mesh mesh;
    mesh.pointsById = {{1, {0.0, 0.0, 0.0}}, {2, {1.0, 0.0, 0.0}}, {3, {0.0, 1.0, 0.0}},
                       {4, {0.0, 0.0, 1.0}}, {5, {0.0, 0.0, -1.0}}};
    mesh.bodies[6].name = "vacuum";
    mesh.bodies[40].name = "Window_1";
    mesh.tetrahedra = {{1, 6, {1, 2, 3, 4}}, {2, 40, {1, 2, 3, 5}}};
    mesh.facets[1].faceId = 10;
    mesh.facets[2].faceId = 13;
    mesh.surfaceTriangles = {{1, 1, {1, 2, 3}}, {2, 2, {1, 2, 4}}};
    for (int order : {0, 1}) {
        fem::EdgeTopology topology(mesh, order);
        fem::PortModeSolver modes(mesh, topology);
        fem::FEMAssembler mixed(mesh, project, topology, modes);
        const auto affine = mixed.buildAffineSystem();
        require(affine.lossless, "Zero electrical conductivity was rejected by the affine assembly");
        for (const double conductivity : {0.1, -0.1}) {
            auto conductive = project;
            conductive.materials.at("ceramic").conductivity = conductivity;
            const fem::FEMAssembler assembler(mesh, conductive, topology, modes);
            require(!assembler.buildAffineSystem().lossless,
                    "Nonzero electrical conductivity was accepted by the lossless affine assembly");
        }
        const int interior = topology.edgeZeroDofForNodes(1, 3);
        const int exterior = topology.edgeZeroDofForNodes(1, 2);
        require(!affine.constrainedDofs.count(interior), "Material interface was treated as PEC");
        require(affine.constrainedDofs.count(exterior) == 1, "Exterior PEC edge became unconstrained");
        if (order == 1) {
            for (const int dof : topology.faceFirstDofsForNodes(1, 2, 3)) {
                require(!affine.constrainedDofs.count(dof), "High-order interface trace was treated as PEC");
            }
        }
        auto homogeneous = project;
        homogeneous.bodyMaterials.clear();
        const auto vacuum = fem::FEMAssembler(mesh, homogeneous, topology, modes).buildAffineSystem();
        std::vector<std::complex<double>> x(affine.M.size());
        x[interior] = 1.0;
        const auto mixedMass = affine.M.multiply(x)[interior];
        const auto vacuumMass = vacuum.M.multiply(x)[interior];
        require(std::abs(mixedMass - 2.5 * vacuumMass) <= 1e-12 * std::abs(vacuumMass),
                "Dielectric was not applied to its body mass contribution");
        const auto internalWall = fem::FEMAssembler(mesh, pec, topology, modes).buildAffineSystem();
        require(internalWall.constrainedDofs.count(interior) == 1, "Explicit internal PEC lost its constraint");
    }
}

// 对用户指定的真实工程执行纯解析检查，不建立拓扑也不启动 FEM 求解。
void inspectRealInputs(const std::filesystem::path& aedtPath,
                       const std::filesystem::path& meshPath) {
    fem::ProjectDefinition project = fem::AEDTParser{}.parse(aedtPath);
    auto mesh = fem::NGMeshParser{}.parse(meshPath);
    fem::verifyBodyMaterialAssignments(mesh, project);
    fem::PortFaceResolver::resolve(project, mesh);
    fem::NGMeshParser::retainVolumeSurfaces(mesh, project);

    std::cout << "points=" << mesh.pointsById.size()
              << " surface_triangles=" << mesh.surfaceTriangles.size()
              << " tetrahedra=" << mesh.tetrahedra.size() << '\n';
    for (const auto& port : project.ports) {
        std::cout << "port=" << port.id
                  << " object=" << port.objectId
                  << " face=" << port.faceId
                  << " modes=" << port.modes
                  << " excited=" << (port.excited ? "true" : "false") << '\n';
    }
}

// Compare the affine model with its own full assembly on the Direct fixture.
// Keep this opt-in so the small no-argument CTest needs no external cases.
void inspectPortBaseline(const std::filesystem::path& aedtPath,
                         const std::filesystem::path& meshPath, int modesPerPort) {
    using Builder = fem::fastsweep::PolynomialPortMomentBuilder;
    using Complex = Builder::Complex;
    using Vector = std::vector<Complex>;
    using fem::fastsweep::bilinear;
    using fem::fastsweep::norm2;
    constexpr double tolerance = 1e-11;
    auto project = fem::AEDTParser{}.parse(aedtPath);
    auto mesh = fem::NGMeshParser{}.parse(meshPath);
    fem::PortFaceResolver::resolve(project, mesh);
    fem::NGMeshParser::retainVolumeSurfaces(mesh, project);
    require(project.ports.size() == 2, "The port baseline requires two physical ports");
    fem::EdgeTopology topology(mesh, 0);
    fem::PortModeSolver modes(mesh, topology);
    if (modesPerPort == 2) {
        fem::tfe::TfeOptions options;
        options.modesPerPort = modesPerPort;
        const fem::tfe::TransfiniteElementBuilder builder(mesh, topology, modes, options);
        for (const auto& port : project.ports) modes.setMultiMode(port.faceId, builder.build(port.faceId));
    }

    fem::FEMAssembler assembler(mesh, project, topology, modes);
    // Match the affine sweep convention. Direct/VF use outgoing higher modes,
    // whose evanescent branch is intentionally unavailable to affineContributions.
    const auto wavePort = std::make_shared<fem::bc::WavePortBC>(std::vector<fem::PortMode>{}, false);
    assembler.setBoundaryConditions({wavePort});
    const auto affine = assembler.buildAffineSystem();
    const auto ports = Builder::buildPortVectors(affine, affine.K.size());
    require(affine.lossless, "The baseline requires a lossless assembled device");
    require(ports.size() == project.ports.size() * static_cast<std::size_t>(modesPerPort),
            "Wrong number of virtual ports");
    require(std::count(affine.isExcitationMode.begin(), affine.isExcitationMode.end(), true) == 1,
            "Wrong number of input modes");
    require(affine.isExcitationMode.front(), "Expected to excite only the first physical port, first mode");
    const auto frequencies = fem::buildFrequencies(project.sweep, project.sweep.count);
    require(!frequencies.empty(), "Empty baseline frequency list");

    Vector x(affine.K.size());
    for (std::size_t i = 0; i < x.size(); ++i) {
        x[i] = {std::sin(0.77 * i), std::cos(0.49 * i)};
    }
    std::cout << std::setprecision(17) << "{\"matrix_tolerance\":" << tolerance
              << ",\"pec_dofs\":" << affine.constrainedDofs.size() << ",\"channels\":[";
    for (std::size_t v = 0; v < ports.size(); ++v) {
        if (v != 0) std::cout << ',';
        const auto portIndex = static_cast<std::size_t>(affine.projectPortIndex.at(v));
        const auto modeIndex = v % static_cast<std::size_t>(modesPerPort);
        const auto& port = project.ports.at(portIndex);
        const auto* multi = modes.multiMode(port.faceId);
        const auto& mode = multi ? multi->modes.at(modeIndex) : modes.solve(port.faceId);
        std::vector<std::pair<int, double>> trace;
        for (const auto& entry : mode.couplingWeights) {
            if (!affine.constrainedDofs.count(entry.first)) trace.push_back(entry);
        }
        require(!trace.empty() && trace == affine.portCoupling.at(v), "Missing or misrouted modal trace");
        require(mode.cutoffWavenumberSquared == affine.portCutoffSquared.at(v), "Wrong modal cutoff mapping");
        const double cutoffHz = fem::c0 * std::sqrt(mode.cutoffWavenumberSquared) / (2.0 * fem::pi);
        std::cout << "{\"port_id\":" << port.id << ",\"mode\":" << modeIndex + 1
                  << ",\"cutoff_hz\":" << cutoffHz << ",\"trace_entries\":" << trace.size()
                  << ",\"excited\":" << (affine.isExcitationMode[v] ? "true" : "false") << '}';
    }

    const auto relativeDifference = [](Vector a, const Vector& b) {
        for (std::size_t i = 0; i < a.size(); ++i) a[i] -= b[i];
        const double expectedNorm = norm2(b);
        return expectedNorm > 0.0 ? norm2(a) / expectedNorm : norm2(a);
    };
    std::cout << "],\"samples\":[";
    bool first = true;
    for (const auto f : frequencies) {
        const auto series = Builder::buildTaylorSeries(project, modes, affine, f, 3,
                                                       Builder::Variable::WavenumberShift);
        Vector directRhs;
        const auto direct = assembler.assemble(f, directRhs);
        const auto a0 = Builder::applyMatrixCoefficient(affine, series, ports, 0, x);
        const auto b0 = Builder::rhsCoefficient(series, ports, x.size(), 0);
        const double matrixError = relativeDifference(a0, direct.multiply(x));
        const double rhsError = relativeDifference(b0, directRhs);
        require(matrixError <= tolerance && rhsError <= tolerance && norm2(directRhs) > 0.0,
                "Direct and Taylor zero-order systems differ");

        // Compare the actual boundary block separately, so stiffness scaling
        // cannot hide a bad mode contribution in the full-system residual.
        fem::SparseMatrix boundary(x.size());
        Vector boundaryRhs(x.size()), expectedBoundary(x.size());
        wavePort->apply(boundary, boundaryRhs, {f, mesh, project, topology, modes, affine.constrainedDofs});
        for (std::size_t v = 0; v < ports.size(); ++v) {
            const auto factor = Complex(0.0, series.admittance[v][0]) * bilinear(ports[v], x);
            for (const auto& [dof, weight] : affine.portCoupling[v]) expectedBoundary[dof] += factor * weight;
            if (!affine.isExcitationMode[v]) {
                require(series.excitation[v][0] == Complex{}, "Passive mode received an incident RHS");
            }
        }
        const double boundaryError = relativeDifference(expectedBoundary, boundary.multiply(x));
        const double boundaryRhsError = relativeDifference(b0, boundaryRhs);
        require(boundaryError <= tolerance && boundaryRhsError <= tolerance, "Wrong assembled wave-port block");
        const auto a1 = Builder::applyMatrixCoefficient(affine, series, ports, 1, x);
        const auto b1 = Builder::rhsCoefficient(series, ports, x.size(), 1);
        for (const int dof : affine.constrainedDofs) {
            require(a0[dof] == x[dof] && a1[dof] == Complex{} && b0[dof] == Complex{} && b1[dof] == Complex{},
                    "PEC row leaked into Taylor derivatives or excitation");
        }
        if (!first) std::cout << ',';
        first = false;
        std::cout << "{\"frequency_hz\":" << f << ",\"a0_relative_error\":" << matrixError
                  << ",\"b0_relative_error\":" << rhsError << ",\"boundary_relative_error\":" << boundaryError
                  << ",\"boundary_rhs_relative_error\":" << boundaryRhsError << '}';
    }
    std::cout << "]}\n";
}

}  // namespace

// 无参数时运行 CTest；给定 AEDT 和 NGMesh 时执行真实输入的轻量映射检查。
int main(int argc, char** argv) {
    try {
        if (argc == 5 && std::string_view(argv[1]) == "--port-baseline") {
            const std::string_view mode(argv[4]);
            require(mode == "numerical" || mode == "tfe", "Expected numerical or tfe");
            inspectPortBaseline(argv[2], argv[3], mode == "tfe" ? 2 : 1);
            return 0;
        }
        if (argc == 3) {
            inspectRealInputs(argv[1], argv[2]);
            return 0;
        }
        require(argc == 1, "Expected no arguments, AEDT MESH or --port-baseline AEDT MESH METHOD");
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
    bool passed = true;
    for (const auto test : {testObjectPortResolution, testUnsupportedRadiationBoundary,
                            testDuplicatePortFaces, testNamedAndNumberedPortOrdering,
                            testSingleColumnExcitation, testSourceEntries, testDielectricInterfaceAssembly,
                            testPortIdentifiersAndModeCounts, testBoundaryIdentity, testExplicitMaterialValue,
                            testSourceIdentity, testPortCalibrationFields, testPortCalibrationScope,
                            testIntegrationEdgeIdentifiers, testMaterialScalars, testFrequencyGridContract,
                            testPerfectHNaturalBoundary, testUnsupportedAndInvalidWalls, testPerfectEAssignments,
                            testVolumeLossTangents, testInvalidLossTangentValues, testScopedBodyMaterialAssignments,
                            testAedtDesignSelectionAndSweepRange, testDuplicateMeshBodyIds,
                            testMalformedMeshPoints, testInvalidRetainedElements, testUniqueVolumeCells,
                            testBackgroundRemovedBeforeValidation, testInvalidInMemoryMesh, testNoTraceOnlyDofs,
                            testExcludedPecTrace,
                            testTranslatedTetraGradients, testTetraGradientDegeneracyThreshold}) {
        try {
            test();
        } catch (const std::exception& error) {
            std::cerr << error.what() << '\n';
            passed = false;
        }
    }
    return passed ? 0 : 1;
}
