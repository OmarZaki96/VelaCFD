// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Incompressible momentum transport (OpenFOAM incompressible::
// momentumTransportModel / turbulenceModel): supplies the effective
// viscosity and the viscous/Reynolds stress term of the momentum equation,
// and solves its own transport equations (RAS models) after each pressure
// correction.

#include <iosfwd>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "vela/fv/fv_dicts.hpp"
#include "vela/fv/fv_matrix.hpp"
#include "vela/io/case.hpp"

namespace vela::models {

// What a model needs from the solver that runs it: linear solvers cached
// by fvSolution name, logging, and the time-step state.
class TransportServices {
public:
    virtual ~TransportServices() = default;
    virtual linalg::LinearSolver& linearSolver(const std::string& name) = 0;
    // Logs solver lines and records initial residuals for residualControl.
    virtual void logSolve(const std::vector<linalg::SolverPerformance>& perf) = 0;
    virtual std::ostream& log() = 0;
    // Number formatting of the log (controlDict writePrecision).
    virtual std::string num(double x) const = 0;
    virtual const io::Dictionary& fvSolution() const = 0;
    virtual bool transient() const = 0;
    virtual double deltaT() const = 0;
    virtual double deltaT0() const = 0;
    // Time-step index (OpenFOAM Time::timeIndex()).
    virtual long long timeIndex() const { return 0; }
    // fvOptions of the model equations (OpenFOAM fvOptions(k), constrain,
    // correct): sources before relaxation, constraints after it, and the
    // correction of the solved field.
    virtual void addSources(fv::fvScalarMatrix& /*eqn*/) {}
    virtual void constrain(fv::fvScalarMatrix& /*eqn*/) {}
    virtual void correctField(fv::volScalarField& /*psi*/) {}
    // The same for the symmetric-tensor equations (R, sigma).
    virtual void addSources(fv::FvMatrix<SymmTensor>& /*eqn*/) {}
    virtual void constrain(fv::FvMatrix<SymmTensor>& /*eqn*/) {}
    virtual void correctField(fv::VolField<SymmTensor>& /*psi*/) {}
    // Compressible solvers (OpenFOAM compressible::momentumTransportModel):
    // the density and the laminar dynamic viscosity (null when
    // incompressible), and fvm::ddt(rho, psi) with the solver's density
    // levels and psi's old-time levels, added to eqn.
    virtual const fv::volScalarField* rho() const { return nullptr; }
    virtual const fv::volScalarField* mu() const { return nullptr; }
    virtual void addRhoDdt(fv::fvScalarMatrix& /*eqn*/, const fv::volScalarField& /*psi*/) {}
    // The same for the Reynolds-stress equations (fvm::ddt(rho, R)).
    virtual void addRhoDdt(fv::FvMatrix<SymmTensor>& /*eqn*/, const fv::VolField<SymmTensor>& /*psi*/) {}
    // Two-phase (interFoam) solvers: the mixture's laminar kinematic
    // viscosity field, which the (incompressible) model uses as its nu.
    virtual const fv::volScalarField* laminarNu() const { return nullptr; }
    // Gravity (constant/g of the p_rgh solvers; zero when not read), for
    // buoyantKEpsilon.
    virtual Vec3 gravity() const { return Vec3{}; }
    // Euler-Euler phases (OpenFOAM PhaseCompressibleTurbulenceModel): rho()
    // is the phase's alpha*rho and the model's flux alphaRhoPhi; this is the
    // phase's volumetric flux, whose divergence is the models' div(U)
    // (null otherwise: phi, or phi/interpolate(rho) when compressible).
    virtual const fv::surfaceScalarField* volumetricFlux() const { return nullptr; }
    // Moving meshes: the mesh flux (device, one value per face), which makes
    // the relative flux phi absolute (OpenFOAM fvc::absolute); null for a
    // static mesh.
    virtual const scalar* meshPhi() const { return nullptr; }
    // Moving meshes: the mesh flux that makes volumetricFlux() absolute for
    // div(U) (OpenFOAM 13 phase models: fvc::div(fvc::absolute(phi, U)));
    // null where volumetricFlux() is taken as it is.
    virtual const scalar* volumetricMeshPhi() const { return nullptr; }
};

struct ModelContext {
    fv::volVectorField& U;
    const fv::surfaceScalarField& phi;
    scalar nu;
    const fv::FvSchemes& schemes;
    TransportServices& services;
    const io::Case& caseRef;
    std::string startTime;  // time directory the fields are read from
    const PolyMesh& polyMesh;
    // constant/transportProperties (for generalised-Newtonian viscosity).
    const io::TransportProperties* transport = nullptr;
    // Euler-Euler phases: the phase name, appended to the model's field
    // files (k.air, epsilon.air, nut.air), as OpenFOAM's IOobject::groupName.
    std::string group{};
    std::string fieldName(const std::string& base) const { return group.empty() ? base : base + "." + group; }
    // adjointOptimisationFoam primal solvers with useSolverNameForFields:
    // the model's fields are named <field><solverSuffix> and read from that
    // file when it exists, else from the base file (OpenFOAM v1912's
    // variablesSet::renameTurbulenceField).
    std::string solverSuffix{};
};

class ViscosityModel;

// Registry name of the model's effective viscosity (read by
// fixedShearStress).
inline constexpr const char* kNuEffRegistryName = "turbulence:nuEff";
inline constexpr const char* kNutRegistryName = "turbulence:nut";

class IncompressibleMomentumTransport {
public:
    explicit IncompressibleMomentumTransport(const ModelContext& mc);
    virtual ~IncompressibleMomentumTransport();

    virtual std::string type() const = 0;
    // Effective viscosity nu + nut, with boundary values.
    virtual const fv::volScalarField& nuEff() const = 0;
    // OpenFOAM 13 laminar generalisedNewtonian: nu from the strain rate.
    void setViscosityModel(std::unique_ptr<ViscosityModel> model);
    // Called once after construction (OpenFOAM turbulence->validate()).
    virtual void validate() {}
    // validate() for a model rebuilt on a refined mesh from mapped fields:
    // OpenFOAM validates once, on the starting mesh, and maps nut after.
    virtual void validateMapped() { validate(); }
    // OpenFOAM 13's constructor bounds (kOmegaSST's boundOmega), for
    // solvers that never call validate() (multiphaseEuler's phase models).
    virtual void constructionBounds() {}
    // Update the model (solve transport equations) after the pressure
    // corrector, as OpenFOAM turbulence->correct(). `finalIter` selects the
    // "<field>Final" solver and relaxation settings in PIMPLE.
    virtual void correct(bool /*finalIter*/) {}
    // RAS `turbulence off` in an OpenFOAM Foundation case: the model's
    // fields are not solved, nut keeps the value of validate() (OpenFOAM's
    // correct() returns at once). Solvers skip correct() then.
    bool frozen() const { return frozen_; }
    void setFrozen(bool f) { frozen_ = f; }
    // Start of a new time step: store old-time levels.
    virtual void storeOldTimes() {}
    // Moving meshes: whether the model follows mesh motion, and the update
    // of its mesh-dependent data (wall distances) after the points moved.
    virtual bool supportsMeshMotion() const { return false; }
    virtual void meshMoved() {}
    // The cyclicACMI masks changed on a static mesh (v2412 `scale`): the
    // wall-function weights of the nonOverlapPatch faces follow them (the
    // wall distance, as OpenFOAM's wallDist, does not).
    virtual void acmiAreasChanged() {}
    // The wall distance computed again from scratch (as at construction,
    // no warm start), its equation's sources now set up.
    virtual void recomputeWallDistance() { meshMoved(); }
    // v1912's turbulenceModel keeps its nearWallDist (the wall functions'
    // y) until a correct() while the mesh is changing recomputes it. The
    // design updates of adjointOptimisationFoam move the mesh without that,
    // so its wall functions keep the start mesh's distances: with
    // deferNearWallDistance, meshMoved leaves them to an explicit
    // updateNearWallDistance().
    void deferNearWallDistance(bool d) { deferNearWall_ = d; }
    virtual void updateNearWallDistance() {}
    // Moving meshes: the moved points (the model's PolyMesh keeps the
    // initial ones). OpenFOAM 13's wall distances (nearWallDist, wallDist
    // wall-face correction) measure to the moved wall faces.
    void setMovedPolyMesh(const PolyMesh* m) { movedPolyMesh_ = m; }
    const PolyMesh* movedPolyMesh() const { return movedPolyMesh_; }
    // The mass leaving a surface film into the gas in its last step, per
    // boundary face (device, boundary-face numbering; null: none), for the
    // nutkFilmWallFunction patches.
    virtual void setWallMassTransfer(const scalar* /*perBoundaryFace*/) {}
    // Fields written at output times (nut, k, epsilon, ...).
    virtual std::vector<io::FieldData> writeData() const { return {}; }
    // DES models: writes 1 to out[c] (device, nCells) in the cells of the
    // LES region and 0 elsewhere, as OpenFOAM's LESRegion(); false for
    // other models.
    virtual bool lesRegion(scalar* /*out*/) const { return false; }
    // Its boundary values (device, nBoundaryFaces) where the model computes
    // them; false: 0 on walls and 1 elsewhere (the Spalart-Allmaras models).
    virtual bool lesRegionBoundary(scalar* /*boundary*/) const { return false; }
    // DES models (OpenFOAM v2412 DESModel::fd(), the turbulenceFields field
    // fd): writes the shielding function to out[c] (device, nCells) and
    // its boundary value to *boundary; false for other models. Models
    // without a delayed form give 0, as v2412.
    virtual bool desFd(scalar* /*out*/, scalar* /*boundary*/) const { return false; }
    // fd on every uncoupled boundary face (boundary, device), where it is
    // not one value; false when desFd's single value holds.
    virtual bool desFdBoundary(scalar* /*boundary*/) const { return false; }
    // An LES delta (cell values) by OpenFOAM field name ("delta", and
    // "hmax" of IDDESDelta), or null (read by the DEShybrid scheme).
    virtual const Array<scalar>* lesDeltaField(const std::string& /*name*/) const { return nullptr; }
    // False for a findField field OpenFOAM computes on demand and does not
    // keep in its object registry (Smagorinsky's and WALE's k), which a
    // function object's result of the same name then hides.
    virtual bool registersField(const std::string& /*name*/) const { return true; }
    // A model field by name (nut, k, epsilon, omega, nuEff), or null.
    virtual const fv::volScalarField* findField(const std::string& name) const {
        if (name == "nu" && nuField_) return nuField_.get();
        return name == "nuEff" ? &nuEff() : nullptr;
    }

    // OpenFOAM's k() and epsilon() for the models without an epsilon
    // equation (the omega and LES models), from the fields as they are now;
    // cell values, read by the combustion models. False: not available.
    virtual bool derivesEpsilon() const { return false; }
    virtual void deriveEpsilon(scalar* /*k*/, scalar* /*epsilon*/) {}

    // Generalised-Newtonian viscosity (transportModel CrossPowerLaw, ...):
    // updates the nu field from the current velocity (OpenFOAM
    // laminarTransport.correct(), which the solvers call just before
    // turbulence->correct()). Nothing for a Newtonian fluid.
    // Compressible: nu = mu/rho from the current density and viscosity
    // (OpenFOAM compressible nu()); rhoNu, when given, is the density of
    // that ratio (OpenFOAM 13/14: the thermo's, not the solver's). Two-phase:
    // nu is the mixture's.
    void correctViscosity(const fv::volScalarField* rhoNu = nullptr);
    // correctViscosity plus whatever the model derives from nu (nuEff), for
    // stress terms built between turbulence corrections: OpenFOAM's nu() and
    // nuEff() are always the current thermo's.
    virtual void refreshViscosity(const fv::volScalarField* rhoNu) { correctViscosity(rhoNu); }
    bool compressible() const { return svc_.rho() != nullptr; }
    // The laminar viscosity field, or null for a constant nu().
    const fv::volScalarField* nuField() const { return nuField_.get(); }
    // The generalised-Newtonian nu that OpenFOAM writes at write times
    // (constant/transportProperties model other than Newtonian), else null.
    const fv::volScalarField* writtenNu() const;
    // The solver's own laminar viscosity field when it has one (the
    // two-phase mixture's, current after each mixture update), else
    // nuField(); null for a constant nu().
    const fv::volScalarField* laminarNuSource() const {
        const fv::volScalarField* s = svc_.laminarNu();
        return s ? s : nuField_.get();
    }
    // Device pointers to its cell and boundary-face values (null for a
    // constant nu), for the model kernels: nu = p ? p[i] : nu().
    const scalar* nuCells() const;
    const scalar* nuFaces() const;

    // - div(nuEff*dev2(T(grad(U)))) - laplacian(nuEff, U)
    // (OpenFOAM linearViscousStress::divDevReff / Stokes::divDevReff).
    // Reynolds-stress models override it.
    virtual fv::fvVectorMatrix divDevReff(fv::volVectorField& U) const;
    // True when divDevReff is not the eddy-viscosity form (Reynolds-stress
    // models): compressible solvers then take the rho-weighted momentum
    // stress (OpenFOAM divDevRhoReff) from the model's divDevReff.
    virtual bool modelStress() const { return false; }

    scalar nu() const { return nu_; }
    // Set by makeMomentumTransport when nuEff() is in the field registry.
    bool nuEffRegistered_ = false;

private:
    bool frozen_ = false;
    const PolyMesh* movedPolyMesh_ = nullptr;

protected:
    bool deferNearWall_ = false;
    fv::volVectorField& U_;
    const fv::surfaceScalarField& phi_;
    scalar nu_;
    const fv::FvSchemes& schemes_;
    // Incompressible OpenFOAM 13 case (Foundation dialect): its
    // linearViscousStress form and RAS model forms.
    bool foundation_ = false;
    // OpenFOAM 13 RAS nutMaxCoeff (RAS dict, default 1e5): the epsilon and
    // omega bounds keep nut below nutMaxCoeff nu.
    scalar nutMaxCoeff13_ = 1e5;
    TransportServices& svc_;
    std::unique_ptr<ViscosityModel> viscosity_;
    std::unique_ptr<fv::volScalarField> nuField_;
};

// Cell values of a model's k and epsilon: its fields, or OpenFOAM's k() and
// epsilon() where it solves no epsilon equation (deriveEpsilon).
struct KAndEpsilon {
    KAndEpsilon() = default;
    explicit KAndEpsilon(IncompressibleMomentumTransport& m) {
        const fv::volScalarField* kF = m.findField("k");
        const fv::volScalarField* eF = m.findField("epsilon");
        if (kF && eF) {
            k = kF->internal().data();
            epsilon = eF->internal().data();
        } else if (m.derivesEpsilon()) {
            const label nc = m.nuEff().context().nCells();
            kStore = Array<scalar>(nc);
            epsilonStore = Array<scalar>(nc);
            m.deriveEpsilon(kStore.data(), epsilonStore.data());
            k = kStore.data();
            epsilon = epsilonStore.data();
        }
    }
    Array<scalar> kStore, epsilonStore;
    const scalar *k = nullptr, *epsilon = nullptr;
};

// simulationType laminar (laminarModel Stokes): nuEff = nu (the nu field
// of a generalised-Newtonian fluid).
class LaminarStokes : public IncompressibleMomentumTransport {
public:
    explicit LaminarStokes(const ModelContext& mc);
    std::string type() const override { return "Stokes"; }
    bool supportsMeshMotion() const override { return true; }
    const fv::volScalarField& nuEff() const override { return nuField_ ? *nuField_ : nuEff_; }

private:
    fv::volScalarField nuEff_;
};

// simulationType laminar, laminar model generalizedNewtonian (OpenFOAM
// v2412): nuEff = viscosityModel(nu, sqrt(2)|symm(grad(U))|), written as
// generalizedNewtonian:nu (powerLaw viscosity model).
class LaminarGeneralizedNewtonian : public LaminarStokes {
public:
    LaminarGeneralizedNewtonian(const ModelContext& mc, const io::Dictionary& coeffs);
    std::string type() const override { return "generalizedNewtonian"; }
    bool supportsMeshMotion() const override { return false; }
    const fv::volScalarField& nuEff() const override { return gnNu_; }
    void correct(bool finalIter) override;
    std::vector<io::FieldData> writeData() const override;
    const fv::volScalarField* findField(const std::string& name) const override {
        if (name == "generalizedNewtonian:nu") {
            used_ = true;
            return &gnNu_;
        }
        return LaminarStokes::findField(name);
    }
    fv::fvVectorMatrix divDevReff(fv::volVectorField& U) const override {
        used_ = true;
        return LaminarStokes::divDevReff(U);
    }

    // Public: nvcc needs an extended __device__ lambda's enclosing function to be.
    void update();

private:
    fv::volScalarField gnNu_;
    scalar n_ = 1, nuMin_ = 0, nuMax_ = 0;
    // Set when a momentum equation takes the model's viscosity (divDevReff,
    // or a solver that looks up generalizedNewtonian:nu). correct() refuses
    // a solver that never does, which would run with the fluid viscosity.
    mutable bool used_ = false;
};

// simulationType laminar, laminarModel Maxwell (OpenFOAM v1912
// laminarModels::Maxwell): upper-convected Maxwell viscoelastic stress sigma
// (read from <time>/sigma), transported by
//   ddt(sigma) + div(phi, sigma) + sigma/lambda
//     = twoSymm(sigma & grad(U)) - (nuM/lambda) twoSymm(grad(U)),
// with the momentum stress
//   div(nuM grad(U)) + div(sigma) - div(nu dev2(T(grad(U))))
//     - laplacian(nu + nuM, U).
class LaminarMaxwell : public LaminarStokes {
public:
    LaminarMaxwell(const ModelContext& mc, const io::Dictionary& coeffs);
    ~LaminarMaxwell() override;
    std::string type() const override { return "Maxwell"; }
    bool supportsMeshMotion() const override { return false; }
    void correct(bool finalIter) override;
    void storeOldTimes() override;
    std::vector<io::FieldData> writeData() const override;
    fv::fvVectorMatrix divDevReff(fv::volVectorField& U) const override;

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

// Creates the model named in constant/momentumTransport (or
// turbulenceProperties). Throws for models that are not implemented.
std::unique_ptr<IncompressibleMomentumTransport> makeMomentumTransport(const io::TurbulenceProperties& props,
                                                                       const ModelContext& mc);

// Names of implemented models, for diagnostics.
std::vector<std::string> availableMomentumTransportModels();

}  // namespace vela::models
