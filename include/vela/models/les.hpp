// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// LES eddy-viscosity models (OpenFOAM incompressible LESModels) and the LES
// filter width (LESdelta).

#include <functional>
#include <memory>
#include <string>

#include "vela/io/case.hpp"
#include "vela/models/les_filter.hpp"
#include "vela/models/ras.hpp"
#include "vela/parallel/processor_patches.hpp"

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
std::vector<scalar> smoothDelta(const PolyMesh& mesh, const Couplings* couplings, const std::vector<scalar>& geometric,
                                scalar maxDeltaRatio, const std::string& model);

// vanDriest (OpenFOAM vanDriestDelta): min(geometric delta, kappa/Cdelta
// (1 - exp(-y/(y* Aplus))) y), with y and the nearest wall's y* = nu/u_tau
// from a wall-distance wave cut off at y+ = 500. It depends on the flow, so
// it is recomputed on the host every calcInterval time steps.
// The v2412 vorticity-based deltas (OpenFOAM v2412 DeltaOmegaTilde and
// SLADelta): deltaCoeff times the largest 2 |nVort x (face centre - cell
// centre)| over the cell's faces, nVort the unit vorticity; SLADelta scales
// it by FKH, a ramp of the neighbour-averaged vortex tilting measure, held
// at 1 where its own DDES shielding function shields the cell. Both depend
// on the flow and are recomputed at the start of every correct(), on the
// device. DeltaOmegaTilde is also computed at construction; SLADelta keeps
// its initial SMALL until the first correct(). SLADelta's neighbour
// average takes cyclic neighbours (after the internal faces, as OpenFOAM);
// other coupled patches are refused.
class VorticityDelta {
public:
    VorticityDelta(const ModelContext& mc, const io::Dictionary& lesDict, const std::string& model);
    static bool handles(const std::string& type) { return type == "DeltaOmegaTilde" || type == "SLADelta"; }
    bool computedAtConstruction() const { return !sla_; }
    // gradCurl: grad(U) of the curl ("curl(U)" scheme); gradU: grad(U).
    // nut, nu (nuCells or the constant nu0) and y are cell values.
    void compute(const fv::volTensorField& gradCurl, const fv::volTensorField& gradU, const scalar* nut, scalar nu0,
                 const scalar* nuCells, const scalar* y, Array<scalar>& delta) const;

private:
    bool sla_ = false;
    label nCells_ = 0;
    scalar deltaCoeff_ = 1.035, FKHmin_ = 0.1, FKHmax_ = 1, a1_ = 0.15, a2_ = 0.3, epsilon_ = 0.01, kappa_ = 0.41,
           Cd1_ = 20, Cd2_ = 3;
    bool shielding_ = true;
    Array<label> faceOff_;  // [nCells + 1] into rel_
    Array<Vec3> rel_;       // face centre - cell centre, per cell face
    Array<label> nbrOff_;   // [nCells + 1] into nbr_ (SLADelta)
    Array<label> nbr_;      // neighbour cells in face order (SLADelta)
};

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
    // The wall faces (in patch order) with their boundary slots and owner
    // cells: only their values come to the host, gathered on the device.
    std::vector<label> wallFaces_;
    Array<label> wallBoundary_, wallCells_;
    mutable Array<Vec3> gatherU_, gatherUb_;
    mutable Array<scalar> gatherNut_, gatherNu_;
    scalar yPlusCutOff_ = 500;          // OpenFOAM 13/14
    scalar minWallFaceFraction_ = 0.1;  // OpenFOAM 13/14 (read only)
};

// The geometric deltas on their own (host, per cell).
std::vector<scalar> cubeRootVolDelta(const PolyMesh& mesh, const MeshGeometry& geom, scalar deltaCoeff);
std::vector<scalar> maxDeltaxyzDelta(const PolyMesh& mesh, const MeshGeometry& geom, scalar deltaCoeff);

// Base of the LES eddy-viscosity models: the filter width and Ce.
class LESEddyViscosity : public EddyViscosity {
public:
    LESEddyViscosity(const ModelContext& mc, const io::TurbulenceProperties& props, const std::string& model);
    ~LESEddyViscosity() override;
    bool supportsMeshMotion() const override { return true; }
    // The filter width follows the mesh (OpenFOAM's LESdelta on a changing
    // mesh), with the wall distances of the wall functions and van Driest.
    void meshMoved() override;
    void validate() override { correctNut(); }
    // Start of correct() (OpenFOAM LESModel::correct, delta().correct()):
    // recomputes a flow-dependent filter width (vanDriest).
    void correctDelta();
    // nut from the model, then the nut wall functions; updates nuEff.
    virtual void correctNut() = 0;
    const Array<scalar>& delta() const { return delta_; }
    scalar epsilonCe() const { return Ce_; }  // epsilon() = Ce k^1.5/delta
    const Array<scalar>* lesDeltaField(const std::string& name) const override {
        return name == "delta" ? &delta_ : nullptr;
    }

    // epsilon() = Ce k^1.5/delta; k is the k equation's, or the algebraic
    // models' from the velocity as it is now (kNow).
    bool derivesEpsilon() const override { return hasK_; }
    void deriveEpsilon(scalar* k, scalar* epsilon) override;
    virtual void kNow(scalar* k) const;

    // Public for nvcc. Sets nut = 0 (or the given values) on active
    // boundary faces (OpenFOAM's delta is 0 there), applies the wall
    // functions with `k` and evaluates the remaining nut boundary
    // conditions.
    void finishNut(const fv::volScalarField& k, const Array<scalar>* boundaryValues = nullptr);

protected:
    std::string model_;
    io::Dictionary les_;  // the LES dictionary (delta entries)
    scalar Ce_ = 1.048;
    bool hasK_ = false;  // kNow() is available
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
    void kNow(scalar* k) const override;
    const fv::volScalarField* findField(const std::string& name) const override {
        return name == "k" ? &k_ : LESEddyViscosity::findField(name);
    }
    bool registersField(const std::string& name) const override { return name != "k"; }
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
    void kNow(scalar* k) const override;
    const fv::volScalarField* findField(const std::string& name) const override {
        return name == "k" ? &k_ : LESEddyViscosity::findField(name);
    }
    bool registersField(const std::string& name) const override { return name != "k"; }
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
    // OpenFOAM kEqn::epsilon(): Ce k^1.5/delta, cells and boundary faces.
    // delta keeps OpenFOAM's construction value SMALL on uncoupled patches
    // (its calculated boundary is never set) and is interpolated on coupled
    // ones.
    fv::volScalarField epsilon() const;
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

// Dynamic one-equation subgrid k model (Kim & Menon), OpenFOAM dynamicKEqn:
// the kEqn model with Ck and Ce computed locally from the resolved field by
// a test filter (`filter`, simple only) and the simple filter.
class DynamicKEqn : public LESEddyViscosity {
public:
    DynamicKEqn(const ModelContext& mc, const io::TurbulenceProperties& props);
    std::string type() const override { return "dynamicKEqn"; }
    void meshMoved() override {
        LESEddyViscosity::meshMoved();
        simpleFilter_.meshMoved();
        filter_.meshMoved();
    }
    void correct(bool finalIter) override;
    // nut with the dynamic Ck from symm(grad U) (no dev) and KK without its
    // lower bound, as OpenFOAM's correctNut().
    void correctNut() override;
    void storeOldTimes() override { k_.storeOldTime(); }
    // epsilon() with the dynamic Ce of the velocity as it is now.
    void deriveEpsilon(scalar* k, scalar* epsilon) override;
    const fv::volScalarField* findField(const std::string& name) const override {
        return name == "k" ? &k_ : LESEddyViscosity::findField(name);
    }
    std::vector<io::FieldData> writeData() const override;

    // Public for nvcc. The test-filtered resolved fields shared by Ck and Ce.
    struct Resolved {
        CellBoundary<SymmTensor> D;   // the strain tensor and its boundary values
        CellBoundary<Vec3> fU;        // filter(U)
        CellBoundary<SymmTensor> fD;  // filter(D)
        CellBoundary<scalar> KK;      // 0.5 (filter(|U|^2) - |filter(U)|^2)
        std::string DName;            // OpenFOAM's name of D (scheme lookups)
    };
    Resolved resolve(const fv::volTensorField& gradU, bool devD, bool boundKK) const;
    Array<scalar> Ck(const Resolved& r) const;
    Array<scalar> Ce(const Resolved& r) const;
    void correctNut(const Resolved& r);

private:
    io::FieldData kData_;
    fv::volScalarField k_;
    SimpleFilter simpleFilter_;
    LESFilter filter_;
};

// Lagrangian-averaged dynamic Smagorinsky model (Meneveau, Lund & Cabot
// 1996), OpenFOAM dynamicLagrangian: flm and fmm, the Lagrangian averages of
// L && M and M && M, are transported with the flow and relax over the time
// scale theta delta (flm fmm)^(-1/8); nut = flm/fmm delta^2 |dev(symm(grad U))|.
class DynamicLagrangian : public LESEddyViscosity {
public:
    DynamicLagrangian(const ModelContext& mc, const io::TurbulenceProperties& props);
    std::string type() const override { return "dynamicLagrangian"; }
    void meshMoved() override {
        LESEddyViscosity::meshMoved();
        filter_.meshMoved();
    }
    void correct(bool finalIter) override;
    void correctNut() override;
    void storeOldTimes() override {
        flm_.storeOldTime();
        fmm_.storeOldTime();
    }
    const fv::volScalarField* findField(const std::string& name) const override {
        if (name == "flm") return &flm_;
        if (name == "fmm") return &fmm_;
        if (name == "k") return &k_;
        return LESEddyViscosity::findField(name);
    }
    std::vector<io::FieldData> writeData() const override;

    // Public for nvcc. nut (and the subgrid k of the wall functions) from
    // flm, fmm and grad(U).
    void correctNut(const fv::volTensorField& gradU);
    // ddt(psi) + div(phi, psi) == invT src - invT psi, relaxed and solved.
    void solveAveraged(fv::volScalarField& psi, const Array<scalar>& invT, const Array<scalar>& src, bool finalIter);

private:
    scalar theta_ = 1.5;
    io::FieldData flmData_, fmmData_;
    fv::volScalarField flm_, fmm_;
    fv::volScalarField k_;  // subgrid k (cells), for wall functions
    LESFilter filter_;
};

// DeardorffDiffStress (OpenFOAM v1912): the subgrid stress R from its own
// transport equation (Deardorff 1973) with k = tr(R)/2, epsilon = Ce
// k^1.5/delta, diffusivity nu I + Cs (k/epsilon) R, return to isotropy Cm
// sqrt(k)/delta and production P + 4/5 k D; nut = Ck sqrt(k) delta.
class DeardorffDiffStress : public ReynoldsStress {
public:
    DeardorffDiffStress(const ModelContext& mc, const io::TurbulenceProperties& props);
    ~DeardorffDiffStress() override;
    std::string type() const override { return "DeardorffDiffStress"; }
    bool supportsMeshMotion() const override { return true; }
    // The filter width follows the mesh.
    void meshMoved() override;
    void validate() override { correctNut(); }
    void correct(bool finalIter) override;
    void storeOldTimes() override { R_.storeOldTime(); }
    std::vector<io::FieldData> writeData() const override;

    // Public for nvcc. nut = Ck sqrt(k) delta, then the nut boundary
    // conditions; updates nuEff.
    void correctNut();
    // epsilon = Ce k^1.5/delta on cells and boundary faces (OpenFOAM's delta
    // is SMALL on boundary faces).
    void updateEpsilon();
    // Implicit coefficient and explicit source of the R equation.
    void stressSources(const Array<Tensor>& gradU, Array<scalar>& sp, Array<SymmTensor>& su) const;

private:
    scalar Ck_ = 0.094, Cm_ = 4.13, Ce_ = 1.05, Cs_ = 0.25;
    scalar CeEpsilon_ = 1.05;  // epsilon()'s Ce
    io::Dictionary les_;  // the LES dictionary (delta entries)
    Array<scalar> delta_;
    std::unique_ptr<VanDriestDelta> vanDriest_;
    fv::volScalarField eps_;  // Ce k^1.5/delta (not solved)
};

}  // namespace vela::models
