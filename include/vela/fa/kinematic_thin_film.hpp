// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM v2412's kinematicThinFilm (regionFaModels liquidFilm): a thin
// liquid film on a finite-area mesh made of wall faces of the gas mesh,
// evolved once per gas time step by the velocityFilmShell velocity
// condition. Fields hf_<region> (thickness), Uf_<region> (depth-averaged
// velocity), pf_<region> (film pressure), fluxes phif_<region> and
// phi2s_<region>; liquid properties from a liquidProperties species at the
// film temperature (T0) and pRef. Each step runs nOuterCorr PIMPLE loops of
//   ddt(h, Uf) + div(phi2s, Uf) == gs h + Su(Uf) + forces
//   (momentum predictor with -grad(pf h)/rho + pf grad(h)/rho),
//   nCorr corrections of Uf = H/A, the flux phif, nFilmCorr thickness
//   equations ddt(h) + div(phif, h) == 0, h = max(h, h0), the film
//   pressure pf = rho gn h - sigma laplacian(h) and the Uf correction,
// then recomputes the liquid properties and pf. Gas coupling (laminar
// shearStress simple): Su = Cf (Up - Uf) with Up = tangential(-snGrad(U) h)
// from the gas wall faces, plus a wall friction Cw (Uw - Uf) from
// quadraticProfile, linearProfile, DarcyWeisbach or ManningStrickler.
// Forces: contactAngle/dynamicContactAngle (Ccf, hCrit, Ttheta/Utheta and a
// sampled distribution, OpenFOAM's Random(0) sequence). Cloud coupling
// (liquidFilmBase::addSources, liquidFilmModel): the parcels' mass,
// tangential momentum and impingement pressure per face become rhoSp, USp
// and pnSp (per area and time step, divided by rho) in the h equation, the
// momentum equation and pf; after each step the filmSeparation injection
// (OwenRyley) turns the available mass (h - h0) rho S into cloudMassTrans
// and cloudDiameterTrans for the cloud. faOptions: limitHeight. Host-side,
// double precision, operation for operation as v2412. Refused: injection
// models other than filmSeparation OwenRyley, turbulence other than
// laminar, shearStress wallFunction, the gas pressure coupling (`p`),
// faOptions other than limitHeight, decomposed runs.
#pragma once

#include <memory>
#include <string>
#include <vector>

#include "vela/fa/fa_mesh.hpp"
#include "vela/io/dictionary.hpp"

namespace vela::fa {

class KinematicThinFilm {
public:
    // `dataDir`: the case (decomposed: the processor's) data directory;
    // `startTime`: the start time's name; `dict`: the velocityFilmShell
    // entry; `where`: for messages; `caseDir`: the case root with system
    // and constant (empty: dataDir).
    KinematicThinFilm(const std::string& dataDir, const std::string& startTime, const io::Dictionary& dict,
                      const std::string& where, std::string caseDir = "");
    ~KinematicThinFilm();
    // liquidFilmBase::CourantNumber: max over the edges of
    // deltaCoeffs |phif| / |Le| times deltaT.
    double courantNumber(double deltaT) const;
    // The films that exist now (Time::cobjects<regionFaModel>()), in the
    // order they were made.
    static const std::vector<const KinematicThinFilm*>& instances();
    // Leaves instances() (a film whose registration OpenFOAM refuses: a
    // second film of the same region).
    void unlist();
    KinematicThinFilm(const KinematicThinFilm&) = delete;
    KinematicThinFilm& operator=(const KinematicThinFilm&) = delete;

    const FaMesh& mesh() const;
    // One film time step of `deltaT`; `minusSnGradU`: -snGrad(U) of the gas
    // on the area faces (volSurfaceMapping::mapToSurface).
    // `time`: the time the step ends at (the immersed bodies' motion).
    void evolve(const std::vector<P3>& minusSnGradU, double deltaT, double time = 0);
    // The film surface velocity the gas sees: sqrt(2) Uf (quadratic profile).
    std::vector<P3> Us() const;
    // liquidFilmBase::addSources (a cloud's parcels on area face `face`):
    // mass, momentum and impingement pressure, summed until the next step.
    void addSources(std::size_t face, double mass, const P3& momentum, double pressure);
    // What SurfaceFilmModel::cacheFilmFields reads, per area face, as the
    // last step left it.
    const std::vector<double>& cloudMassTrans() const;
    const std::vector<double>& cloudDiameterTrans() const;
    const std::vector<double>& h() const;
    const std::vector<P3>& Uf() const;
    const std::vector<double>& rho() const;
    // The film temperature (T0) and liquid heat capacity at pRef, per face
    // (liquidFilmModel Tf() and Cp(): ThermoSurfaceFilm's ejected parcels).
    std::vector<double> Tf() const;
    std::vector<double> Cp() const;
    // Writes the film fields into <timeDir>/finite-area.
    void write(const std::string& timeDir, const std::string& timeName, int precision) const;

    struct Impl;

private:
    std::unique_ptr<Impl> d_;
};

}  // namespace vela::fa
