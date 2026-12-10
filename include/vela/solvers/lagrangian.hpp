// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Lagrangian particle solvers:
//   IcoUncoupledKinematicParcelSolver  icoUncoupledKinematicParcelFoam:
//     one kinematic cloud moved through a given (frozen) velocity field.

#include <memory>
#include <string>
#include <vector>

#include "vela/lagrangian/kinematic_cloud.hpp"
#include "vela/lagrangian/point_interpolation.hpp"
#include "vela/lagrangian/track_mesh.hpp"
#include "vela/solvers/incompressible.hpp"

namespace vela::solvers {

class IcoUncoupledKinematicParcelSolver : public IncompressibleSolver {
public:
    // -cloud <name> (set by the app before construction).
    static std::string& cloudName();

    IcoUncoupledKinematicParcelSolver(const std::string& caseDir, std::ostream& log);
    ~IcoUncoupledKinematicParcelSolver() override;
    int run() override;

protected:
    const fv::volScalarField* findExtraScalarField(const std::string& name) const override;
    std::vector<const lagrangian::KinematicCloud*> lagrangianClouds() const override {
        if (cloud_) return {cloud_.get()};
        return {};
    }
    void extraWriteData(std::vector<io::FieldData>& data) const override;
    void writeExtraFiles(const std::string& timeDir) const override;

private:
    MeshGeometry polyGeometry_;
    std::unique_ptr<lagrangian::TrackMesh> trackMesh_;
    std::unique_ptr<lagrangian::PointInterpolation> pointInterp_;
    std::unique_ptr<lagrangian::KinematicCloud> cloud_;
    std::unique_ptr<fv::volScalarField> rho_, mu_;
    Array<scalar> rhoP_, muP_;
    Array<Vec3> UP_;
};

}  // namespace vela::solvers
