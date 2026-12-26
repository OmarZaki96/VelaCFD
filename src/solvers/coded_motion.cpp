// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0

#include "coded_motion.hpp"

#include <iostream>
#include <stdexcept>

#include "../fv/coded/coded_library.hpp"
#include "vela/fv/mesh_motion.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"

namespace vela::solvers {
namespace {

class CodedMotion final : public LaplacianMotion {
public:
    CodedMotion(const std::vector<Vec3>& points0, const io::Case& c, const fv::MeshMotion& motion)
        : points0_(points0.size() * 3) {
        using fv::coded::codeEntry;
        const io::Dictionary& d = motion.coeffs();
        fv::coded::Source src;
        src.kind = fv::coded::Source::Kind::motionSolver;
        src.name = d.get<std::string>("name");
        src.code = codeEntry(d, "code");
        src.codeInclude = codeEntry(d, "codeInclude");
        src.localCode = codeEntry(d, "localCode");
        src.where = "constant/dynamicMeshDict";
        src.caseDir = c.dir();
        io::notices().ignored(d, "codeOptions",
                              "VelaCFD compiles the code against its own interface header; compiler options for "
                              "OpenFOAM libraries do not apply");
        io::notices().ignored(d, "codeLibs", "VelaCFD does not link OpenFOAM libraries into coded motion solvers");
        if (src.code.find_first_not_of(" \t\r\n") == std::string::npos)
            throw std::runtime_error("constant/dynamicMeshDict: motionSolver coded needs a code entry");
        name_ = src.name;
        entry_ = fv::coded::load(src, std::cout);
        for (std::size_t i = 0; i < points0.size(); ++i) {
            points0_[3 * i] = points0[i].x;
            points0_[3 * i + 1] = points0[i].y;
            points0_[3 * i + 2] = points0[i].z;
        }
    }

    std::vector<Vec3> newPoints(const PolyMesh& mesh, double t, double deltaT, const fv::FvSchemes&, bool,
                                const MotionSolveServices&) override {
        const std::size_t n = mesh.points.size();
        if (n * 3 != points0_.size()) throw std::runtime_error("motionSolver coded: the mesh changed size");
        std::vector<double> cur(3 * n), out(3 * n);
        for (std::size_t i = 0; i < n; ++i) {
            cur[3 * i] = mesh.points[i].x;
            cur[3 * i + 1] = mesh.points[i].y;
            cur[3 * i + 2] = mesh.points[i].z;
        }
        VelaCodedContext ctx{};
        ctx.kind = VELA_CODED_MOTION;
        ctx.nComponents = 3;
        ctx.nPoints = static_cast<long>(n);
        ctx.points0 = points0_.data();
        ctx.points = cur.data();
        ctx.newPoints = out.data();
        ctx.patchName = name_.c_str();
        fv::coded::run(entry_, ctx, "coded motion solver " + name_, t, deltaT, deltaT, 0, io::timeName(t));
        std::vector<Vec3> p(n);
        for (std::size_t i = 0; i < n; ++i)
            p[i] = Vec3{static_cast<scalar>(out[3 * i]), static_cast<scalar>(out[3 * i + 1]),
                        static_cast<scalar>(out[3 * i + 2])};
        return p;
    }
    std::vector<io::FieldData> writeData() const override { return {}; }
    std::string description() const override { return "coded (" + name_ + ")"; }

private:
    std::vector<double> points0_;
    std::string name_;
    fv::coded::EntryFunction entry_ = nullptr;
};

}  // namespace

std::unique_ptr<LaplacianMotion> newCodedMotion(const PolyMesh&, const std::vector<Vec3>& points0, const io::Case& c,
                                                const fv::MeshMotion& motion) {
    return std::make_unique<CodedMotion>(points0, c, motion);
}

}  // namespace vela::solvers
