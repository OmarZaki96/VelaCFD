// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// The adjointOptimisation pre-processing utilities of OpenFOAM v1912.
//
// writeMorpherCPs: builds every morphing box of constant/dynamicMeshDict
// (volumetricBSplinesMotionSolverCoeffs, boxes in keyword order) without
// mapping the mesh points, which writes each box's control points at the
// start time: optimisation/controlPoints/<box>cpsBsplines<time>.csv and
// constant/controlPoints/<box>cpsBsplines<time>.
//
// writeActiveDesignVariables: keeps system/optimisationDict as
// optimisationDict.org (comments are lost on rewrite), builds the
// optimisation/meshMovement parameterisation (volumetricBSplines only), which
// writes the control points as above and the parametric coordinates
// <time>/parametricCoordinates<box> (read back from that file when present
// and readStoredData), lists the active design variables over all boxes (3
// per control point, boxes in order) and writes them as
// optimisation/updateMethod/<method>/activeDesignVariables, the coefficient
// dictionary added at the end when missing and the entry replaced in place
// when present. The dictionary is rewritten uncompressed ASCII, as OpenFOAM
// writes a dictionary (the layout of `vela foamDictionary`).
//
// Refused: -region, -parallel, other meshMovement types, update methods
// v1912 does not have.
#include "vela/utilities/adjoint_preprocessing.hpp"

#include <filesystem>
#include <iostream>
#include <sstream>
#include <stdexcept>

#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/solvers/adjoint_parameterisation.hpp"
#include "vela/utilities/foam_dictionary.hpp"

namespace vela::utilities {

namespace {

namespace fs = std::filesystem;
using solvers::adjoint::VolBSplinesBox;

const char* const kMethods[] = {"steepestDescent",     "conjugateGradient", "BFGS", "DBFGS", "LBFGS", "SR1", "SQP",
                                "constraintProjection"};

}  // namespace

int runAdjointPreProcessing(const std::string& tool, const std::vector<std::string>& argv) {
    std::string caseDir = ".";
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-region" || s == "-parallel") {
                io::refuse(tool, s);
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela " << tool << " [-case <dir>]\n";
                return 0;
            } else {
                throw std::runtime_error(tool + ": unknown argument " + s);
            }
        }
        const bool activeDV = tool == "writeActiveDesignVariables";

        io::Case c(caseDir);
        const io::TimeDir start = io::startTimeDir(caseDir, c.control());
        const io::WriteOptions wo = c.control().writeOptions();
        const int prec = std::max(1, c.control().writePrecision);
        const auto num = [prec](double x) {
            char buf[64];
            std::snprintf(buf, sizeof(buf), "%.*g", prec, x);
            return std::string(buf);
        };
        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(io::polyMeshDir(caseDir), &extras);
        std::cout << "Create time\n\nCreate mesh for time = " << start.name << "\n\n";

        // optimisationDict: back-up, then the mesh movement.
        const std::string optFile = caseDir + "/system/optimisationDict";
        io::Dictionary opt;
        std::string updateType;
        if (activeDV) {
            if (!fs::is_regular_file(optFile)) throw std::runtime_error("Cannot open " + optFile);
            opt = io::readDictionary(optFile, c.parseOptions());
            fs::copy_file(optFile, optFile + ".org", fs::copy_options::overwrite_existing);
            const io::Dictionary& mm = opt.subDict("optimisation").subDict("meshMovement");
            const std::string type = mm.get<std::string>("type");
            if (type != "volumetricBSplines") io::refuse(tool, "meshMovement " + type + " (only volumetricBSplines)");
            std::cout << "optMeshMovement type : " << type << "\n";
            updateType = opt.subDict("optimisation").subDict("updateMethod").get<std::string>("method");
            bool known = false;
            for (const char* m : kMethods) known = known || updateType == m;
            if (!known) throw std::runtime_error("Unknown updateMethod type " + updateType);
        }

        const io::Dictionary dm = io::readDictionary(caseDir + "/constant/dynamicMeshDict", c.parseOptions());
        const io::Dictionary& coeffs = dm.subDict("volumetricBSplinesMotionSolverCoeffs");
        const std::string cpsDir = caseDir + "/constant/controlPoints";
        std::vector<VolBSplinesBox> boxes;
        std::ostringstream log;
        for (const std::string& k : coeffs.keys()) {
            if (!coeffs.isDict(k)) continue;
            const io::Dictionary& bd = coeffs.subDict(k);
            std::cout << "NURBS3DVolume type : " << bd.get<std::string>("type") << "\n";
            VolBSplinesBox box(k, bd, cpsDir, start.name);
            std::cout << "Writing control point positions to file\n";
            solvers::adjoint::writeControlPoints(caseDir, box, start.name, num, wo);
            if (activeDV) {
                const std::string stored = caseDir + "/" + start.name + "/parametricCoordinates" + k;
                const bool readStored =
                    bd.getOrDefault<bool>("readStoredData", true) && (fs::exists(stored) || fs::exists(stored + ".gz"));
                std::vector<Vec3> storedValues;
                if (readStored) {
                    const io::FieldData fd = io::readField(fs::exists(stored) ? stored : stored + ".gz");
                    const std::vector<double> v = fd.internalValues(static_cast<std::size_t>(mesh.nPoints()));
                    storedValues.resize(static_cast<std::size_t>(mesh.nPoints()));
                    for (std::size_t i = 0; i < storedValues.size(); ++i)
                        storedValues[i] = Vec3(static_cast<scalar>(v[3 * i]), static_cast<scalar>(v[3 * i + 1]),
                                               static_cast<scalar>(v[3 * i + 2]));
                }
                box.computeParametricCoordinates(mesh.points, readStored ? &storedValues : nullptr, std::cout, num);
            }
            boxes.push_back(std::move(box));
        }

        if (activeDV) {
            if (boxes.empty())
                throw std::runtime_error("dynamicMeshDict: no morphing box in volumetricBSplinesMotionSolverCoeffs");
            std::vector<std::pair<std::string, std::string>> patches;
            for (const Patch& p : mesh.patches) patches.emplace_back(p.name, p.type);
            for (const VolBSplinesBox& box : boxes) {
                std::vector<double> v;
                v.reserve(3 * box.parametricCoordinates().size());
                for (const Vec3& x : box.parametricCoordinates()) {
                    v.push_back(x.x);
                    v.push_back(x.y);
                    v.push_back(x.z);
                }
                solvers::adjoint::writePointField(caseDir + "/" + start.name, start.name,
                                                  "parametricCoordinates" + box.name(), v, 3, patches, wo);
            }
            // Active design variables: 3 per control point, boxes in order.
            std::string list;
            std::size_t n = 0, offset = 0;
            for (const VolBSplinesBox& box : boxes) {
                const std::vector<char>& a = box.activeDesignVariables();
                for (std::size_t i = 0; i < a.size(); ++i)
                    if (a[i]) {
                        list += " " + std::to_string(offset + i);
                        ++n;
                    }
                offset += a.size();
            }
            std::cout << "updateMethod type : " << updateType << "\n";
            fs::create_directories(caseDir + "/optimisation/correction");
            io::Dictionary& um = opt.subDict("optimisation").subDict("updateMethod");
            um.subDictOrAdd(updateType).setText("activeDesignVariables", std::to_string(n) + " (" + list + " )");
            io::WriteOptions ascii = wo;
            ascii.binary = false;
            ascii.compress = false;
            std::string out = io::fileHeader("dictionary", "system", "optimisationDict", ascii);
            out += openfoamDictionaryText(opt, prec) + io::fileFooter();
            io::writeFileContents(optFile, out, false);
        }
        std::cout << "End\n\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela " << tool << "):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
}

}  // namespace vela::utilities
