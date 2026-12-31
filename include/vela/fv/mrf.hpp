// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Multiple reference frames (OpenFOAM MRFZoneList, constant/MRFProperties).
//
// Each zone is a cellZone rotating with angular velocity Omega = omega(t)*axis
// about `origin`. The momentum equation of the absolute velocity gets the
// Coriolis term Omega x U in the zone cells, the face flux in the zone is
// made relative to the rotating frame (phi -= (Omega x r).Sf), and wall
// patches inside the zone rotate with it (U = Omega x r) unless listed in
// nonRotatingPatches. Face classification as OpenFOAM:
//   internal faces with a zone cell on either side     relative flux
//   boundary faces of zone cells on rotating patches   flux 0, U = Omega x r
//   boundary faces on nonRotatingPatches / coupled     relative flux

#include <memory>
#include <string>
#include <vector>

#include "vela/fv/function1.hpp"
#include "vela/fv/fv_options.hpp"

namespace vela::fv {

class MRFZoneList {
public:
    // Reads constant/MRFProperties; empty when there is none, or when read
    // is false (solvers without MRF support, such as rhoCentralFoam).
    explicit MRFZoneList(const OptionsHost& host, bool read = true);
    ~MRFZoneList();
    bool empty() const { return zones_.empty(); }
    // True if a zone has rotating-wall boundary faces.
    bool hasRotatingWalls() const;
    // The FvMesh's patch starts moved (a non-conformal couple stitched
    // again): renumbers the zones' boundary faces.
    void patchStartsChanged();

    // Rotating-wall velocity on the zone's moving boundary faces.
    void correctBoundaryVelocity(volVectorField& U);
    // UEqn += Omega x U (the source term of DDt(U)) in the zone cells.
    void addCoriolis(fvVectorMatrix& UEqn) const;
    // Compressible form MRF.DDt(rho, U): rho*(Omega x U) in the zone cells.
    void addCoriolis(const volScalarField& rho, fvVectorMatrix& UEqn) const;
    // Face flux relative to the rotating frames.
    void makeRelative(surfaceScalarField& phi) const;
    // Mass-flux form MRF.makeRelative(rhof, phi): the frame flux is weighted
    // by the face density rhof.
    void makeRelative(const surfaceScalarField& rhof, surfaceScalarField& phi) const;
    // Same for boundary-face values only (array of nBoundaryFaces).
    void makeRelativeBoundary(Array<scalar>& phiB) const;
    // Zeroes the flux on every face of the zones (MRF.zeroFilter).
    void zeroFilter(surfaceScalarField& phi) const;
    // Face flux of every face (internal, then boundary), relative to the
    // rotating frames, and back (MRF.makeAbsolute: the rotating-wall faces
    // get the frame flux added rather than their value restored).
    void makeRelative(Array<scalar>& phi) const;
    void makeAbsolute(surfaceScalarField& phi) const;
    void makeAbsolute(Array<scalar>& phi) const;
    // ddtU += Omega x U in the zone cells (MRF.addAcceleration(U, ddtU)).
    void addAcceleration(const volVectorField& U, Array<Vec3>& ddtU) const;
    // OpenFOAM 13 MRFPatchField::MRFzone: the angular velocity of the zone
    // named `name`, or of the only zone when name is empty. False when there
    // is no such zone.
    bool zoneOmega(const std::string& name, double t, Vec3& Omega) const;
    // Each active zone's cells (host copy), origin and angular velocity at
    // time t, in MRFProperties order.
    struct Frame {
        std::string name;
        std::vector<label> cells;
        Vec3 origin, Omega;
    };
    std::vector<Frame> frames(double t) const;
    // The same zone's angular velocity and origin.
    bool zoneFrame(const std::string& name, double t, Vec3& Omega, Vec3& origin) const;

    struct Zone;

private:
    OptionsHost host_;
    io::Dictionary dict_;
    std::vector<std::unique_ptr<Zone>> zones_;
    // OpenFOAM 13 (MRFZone::makeRelative): the rotating walls' boundary
    // flux is made relative like any other (phi - Omega x r . Sf); v1912
    // zeroes it. They agree for a flux of U; they differ for phiHbyA where
    // HbyA is extrapolated (fixedFluxExtrapolatedPressure).
    bool subtractOnWalls_ = false;
};

// The MRF zones of the running solver (the last constructed list that has
// zones), for boundary conditions that rotate with a zone; null otherwise.
const MRFZoneList* activeMrfZones();

}  // namespace vela::fv
