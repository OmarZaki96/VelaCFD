// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// LES eddy-viscosity models (OpenFOAM incompressible LESModels) and the LES
// filter width (LESdelta).

#include <functional>
#include <memory>
#include <string>

#include "vela/io/case.hpp"
#include "vela/models/ras.hpp"

namespace vela::models {

// LES filter width of the cells (OpenFOAM LESdelta, `delta` and
// `<delta>Coeffs` of the LES dictionary): cubeRootVol, maxDeltaxyz and
// Prandtl (with a geometric delta of the first two) and IDDESDelta. Other
// deltas are refused. Boundary values of OpenFOAM's delta field are 0.
std::vector<scalar> lesDelta(const ModelContext& mc, const io::Dictionary& lesDict, const std::string& model);

// IDDESDelta (Shur et al. 2008): min(max(Cw y, Cw hmax, the largest
// wall-normal face-to-face distance of the cell), hmax), with hmax a
// geometric delta (maxDeltaxyz by default). hmax is also used by the IDDES
// models.
struct IDDESDeltaFields {
    std::vector<scalar> delta, hmax;  // [nCells]
};
IDDESDeltaFields iddesDelta(const ModelContext& mc, const io::Dictionary& lesDict, const std::string& model);

// smooth: the geometric delta raised so that neighbouring cells differ by at
// most maxDeltaRatio (OpenFOAM smoothDelta's face-cell wave).
std::vector<scalar> smoothDelta(const PolyMesh& mesh, bool coupled, const std::vector<scalar>& geometric,
                                scalar maxDeltaRatio, const std::string& model);

// vanDriest (OpenFOAM vanDriestDelta): min(geometric delta, kappa/Cdelta
// (1 - exp(-y/(y* Aplus))) y), with y and the nearest wall's y* = nu/u_tau
// from a wall-distance wave cut off at y+ = 500. It depends on the flow, so
// it is recomputed on the host every calcInterval time steps.
class VanDriestDelta {
public:
    VanDriestDelta(const ModelContext& mc, const io::Dictionary& lesDict, const std::string& model);
    std::vector<scalar> compute(const fv::volVectorField& U, const fv::volScalarField& nut, scalar nu,
                                const fv::volScalarField* nuField = nullptr) const;
    label calcInterval() const { return calcInterval_; }

private:
    const PolyMesh& polyMesh_;
    const FvMesh& fvMesh_;
    MeshGeometry geom_;  // PolyMesh face numbering
    std::vector<scalar> geometric_;
    scalar kappa_ = 0.41, Aplus_ = 26, Cdelta_ = 0.158;
    label calcInterval_ = 1;
};

// The geometric deltas on their own (host, per cell).
std::vector<scalar> cubeRootVolDelta(const PolyMesh& mesh, const MeshGeometry& geom, scalar deltaCoeff);
std::vector<scalar> maxDeltaxyzDelta(const PolyMesh& mesh, const MeshGeometry& geom, scalar deltaCoeff);

// Base of the LES eddy-viscosity models: the filter width and Ce.
class LESEddyViscosity : public EddyViscosity {
public:
    LESEddyViscosity(const ModelContext& mc, const io::TurbulenceProperties& props, const std::string& model);
    ~LESEddyViscosity() override;
    void validate() override { correctNut(); }
    // Start of correct() (OpenFOAM LESModel::correct, delta().correct()):
    // recomputes a flow-dependent filter width (vanDriest).
    void correctDelta();
    // nut from the model, then the nut wall functions; updates nuEff.
    virtual void correctNut() = 0;
    const Array<scalar>& delta() const { return delta_; }

    // Public for nvcc. Sets nut = 0 (or the given values) on active
    // boundary faces (OpenFOAM's delta is 0 there), applies the wall
    // functions with `k` and evaluates the remaining nut boundary
    // conditions.
    void finishNut(const fv::volScalarField& k, const Array<scalar>* boundaryValues = nullptr);

protected:
    std::string model_;
    scalar Ce_ = 1.048;
    scalar kMin_ = sizeof(scalar) == 4 ? scalar(1e-6) : scalar(1e-15);
    Array<scalar> delta_;  // [nCells]
    std::unique_ptr<VanDriestDelta> vanDriest_;
};

// Smagorinsky (OpenFOAM Smagorinsky): k from the local equilibrium of the
// k equation, nut = Ck delta sqrt(k).
class Smagorinsky : public LESEddyViscosity {
public:
    Smagorinsky(const ModelContext& mc, const io::TurbulenceProperties& props);
    std::string type() const override { return "Smagorinsky"; }
    void correct(bool) override {
        correctDelta();
        correctNut();
    }
    void correctNut() override;
    const fv::volScalarField* findField(const std::string& name) const override {
        return name == "k" ? &k_ : LESEddyViscosity::findField(name);
    }
    std::vector<io::FieldData> writeData() const override;

protected:
    scalar Ck_ = 0.094;
    fv::volScalarField k_;  // subgrid k (cells), for wall functions
};

// SmagorinskyZhang (twoPhaseEulerFoam's liquid, OpenFOAM SmagorinskyZhang):
// Smagorinsky plus the bubble-induced viscosity Cmub d_gas alpha_gas |Ur|,
// which the solver supplies.
class SmagorinskyZhang : public Smagorinsky {
public:
    SmagorinskyZhang(const ModelContext& mc, const io::TurbulenceProperties& props);
    std::string type() const override { return "SmagorinskyZhang"; }
    scalar Cmub() const { return Cmub_; }
    void correctNut() override;
    std::function<void(fv::volScalarField& extra)> nutExtra;

private:
    scalar Cmub_ = 0.6;
};

// WALE (Nicoud & Ducros 1999), OpenFOAM WALE.
class WALE : public LESEddyViscosity {
public:
    WALE(const ModelContext& mc, const io::TurbulenceProperties& props);
    std::string type() const override { return "WALE"; }
    void correct(bool) override {
        correctDelta();
        correctNut();
    }
    void correctNut() override;
    const fv::volScalarField* findField(const std::string& name) const override {
        return name == "k" ? &k_ : LESEddyViscosity::findField(name);
    }
    std::vector<io::FieldData> writeData() const override;

private:
    scalar Ck_ = 0.094, Cw_ = 0.325;
    fv::volScalarField k_;
};

// One-equation subgrid k model (Yoshizawa), OpenFOAM kEqn.
class KEqn : public LESEddyViscosity {
public:
    KEqn(const ModelContext& mc, const io::TurbulenceProperties& props);
    std::string type() const override { return "kEqn"; }
    void correct(bool finalIter) override;
    void correctNut() override;
    void storeOldTimes() override { k_.storeOldTime(); }
    const fv::volScalarField* findField(const std::string& name) const override {
        return name == "k" ? &k_ : LESEddyViscosity::findField(name);
    }
    std::vector<io::FieldData> writeData() const override;
    scalar Ck() const { return Ck_; }
    scalar Ce() const { return Ce_; }
    fv::volScalarField& kRef() { return k_; }

protected:
    // Model-specific terms of the k equation (OpenFOAM's kSource()).
    virtual void addKSource(fv::fvScalarMatrix&) {}

    scalar Ck_ = 0.094;
    io::FieldData kData_;
    fv::volScalarField k_;
};

// The kEqn variants of twoPhaseEulerFoam's phases (OpenFOAM
// continuousGasKEqn and NicenoKEqn): k moves towards the other phase's
// where this phase's fraction is below alphaInversion, with the rate
// max(alphaInversion - alpha, 0) rho min(Ce sqrt(k_other)/delta, 1/deltaT); Niceno
// (the liquid) adds the bubble-induced source alpha rho Cp |Ur|^2 K/rho and
// the viscosity Cmub d_gas alpha_gas |Ur|. The solver supplies the coupling
// to the other phase.
class PhaseKEqn : public KEqn {
public:
    PhaseKEqn(const ModelContext& mc, const io::TurbulenceProperties& props, std::string type);
    std::string type() const override { return type_; }
    bool niceno() const { return type_ == "NicenoKEqn"; }
    scalar alphaInversion() const { return alphaInversion_; }
    scalar Cp() const { return Cp_; }
    scalar Cmub() const { return Cmub_; }
    void correctNut() override;

    // The explicit source su and implicit coefficient sp (- Sp(sp) k) of
    // the k equation, per cell.
    std::function<void(Array<scalar>& su, Array<scalar>& sp)> kSource;
    // Niceno's added viscosity on cells and boundary faces.
    std::function<void(fv::volScalarField& extra)> nutExtra;

protected:
    void addKSource(fv::fvScalarMatrix& eqn) override;

private:
    std::string type_;
    scalar alphaInversion_ = 0, Cp_ = 0, Cmub_ = 0.6;
};

}  // namespace vela::models
