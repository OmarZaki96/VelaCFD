// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/models/momentum_transport.hpp"

#include <cstdlib>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "vela/core/case_local.hpp"
#include "vela/core/exec.hpp"
#include "vela/core/memory.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/fv/overset.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/models/des.hpp"
#include "vela/models/les.hpp"
#include "vela/models/ras.hpp"
#include "vela/models/viscosity.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::models {

namespace {

// DES variant from the model name (SpalartAllmarasIDDES, kOmegaSSTDDES, ...).
DesMode desMode(const std::string& model) {
    if (model.size() >= 5 && model.compare(model.size() - 5, 5, "IDDES") == 0) return DesMode::IDDES;
    if (model.size() >= 4 && model.compare(model.size() - 4, 4, "DDES") == 0) return DesMode::DDES;
    return DesMode::DES;
}

// nuEff * dev2(T(gradU)), dev2(A) = A - (2/3) tr(A) I, on cells and faces.
VELA_HD inline Tensor nuDev2T(scalar nu, const Tensor& g) {
    Tensor t = transpose(g);
    const scalar d = scalar(2) / scalar(3) * tr(t);
    t.xx -= d;
    t.yy -= d;
    t.zz -= d;
    return nu * t;
}

// RAS nutMaxCoeff of the model being made (makeMomentumTransport sets it
// before construction, so the constructors' bounds see it).
CaseLocal<scalar> pendingNutMaxCoeffValue(1e5);  // per case (vela ensemble)
scalar& pendingNutMaxCoeff() { return pendingNutMaxCoeffValue.get(); }

}  // namespace

IncompressibleMomentumTransport::IncompressibleMomentumTransport(const ModelContext& mc)
    : U_(mc.U), phi_(mc.phi), nu_(mc.nu), schemes_(mc.schemes), svc_(mc.services) {
    // OpenFOAM 13 forms in Foundation cases (compressible ones unless
    // VELA_V1912_FORMS asks for v1912's, see io::foundationCompressibleForms).
    // Legacy incompressible applications on OpenFOAM 13 cases run on the
    // same OpenFOAM 13 momentum transport library.
    // (So do OpenFOAM 14's legacy applications, compressible ones included.)
    foundation_ = (io::foundationDialect() && (svc_.rho() == nullptr || io::foundationCompressibleForms())) ||
                  io::foundationLegacy() || io::foundationLibraryOnly();
    nutMaxCoeff13_ = pendingNutMaxCoeff();
    if (mc.transport && ViscosityModel::isGeneralisedNewtonian(mc.transport->model)) {
        viscosity_ = std::make_unique<ViscosityModel>(*mc.transport);
        nuField_ = std::make_unique<fv::volScalarField>(mc.U.context(), "nu", mc.nu, "calculated");
        viscosity_->correct(U_, schemes_, *nuField_, false);
    } else if (svc_.rho() || svc_.laminarNu()) {
        nuField_ = std::make_unique<fv::volScalarField>(mc.U.context(), "nu", scalar(0), "calculated");
        correctViscosity();
    }
}

void IncompressibleMomentumTransport::setViscosityModel(std::unique_ptr<ViscosityModel> model) {
    viscosity_ = std::move(model);
    // OpenFOAM 13 writes it as <viscosityModel>:nu.
    nuField_ = std::make_unique<fv::volScalarField>(U_.context(), viscosity_->type() + ":nu", nu_, "calculated");
    viscosity_->correct(U_, schemes_, *nuField_, false);
}

IncompressibleMomentumTransport::~IncompressibleMomentumTransport() {
    if (nuEffRegistered_) {
        U_.context().registry().remove(kNuEffRegistryName);
        U_.context().registry().remove(kNutRegistryName);
        U_.context().registry().clearTurbulenceNu();
        U_.context().registry().setLesDelta(nullptr);
    }
}

const fv::volScalarField* IncompressibleMomentumTransport::writtenNu() const {
    return viscosity_ && viscosity_->writesNu() ? nuField_.get() : nullptr;
}

void IncompressibleMomentumTransport::correctViscosity(const fv::volScalarField* rhoNu) {
    if (viscosity_) viscosity_->correct(U_, schemes_, *nuField_);
    if (const fv::volScalarField* nu = svc_.laminarNu()) {
        nuField_->internal() = nu->internal().clone();
        nuField_->boundary() = nu->boundary().clone();
        nuField_->updateGhosts();
        return;
    }
    if (const fv::volScalarField* rho = svc_.rho()) {
        const fv::volScalarField& mu = *svc_.mu();
        const fv::volScalarField& rn = rhoNu ? *rhoNu : *rho;
        const scalar* rc = rn.internal().data();
        const scalar* rb = rn.boundary().data();
        const scalar* mc = mu.internal().data();
        const scalar* mb = mu.boundary().data();
        scalar* nc = nuField_->internal().data();
        scalar* nb = nuField_->boundary().data();
        parallel_for(nuField_->internal().size(), VELA_LAMBDA(label c) { nc[c] = mc[c] / rc[c]; });
        parallel_for(
            nuField_->boundary().size(), VELA_LAMBDA(label b) {
                // Empty-patch faces have no density (0).
                nb[b] = rb[b] != 0 ? mb[b] / rb[b] : scalar(0);
            });
        nuField_->updateGhosts();
    }
}

const scalar* IncompressibleMomentumTransport::nuCells() const {
    return nuField_ ? nuField_->internal().data() : nullptr;
}

const scalar* IncompressibleMomentumTransport::nuFaces() const {
    return nuField_ ? nuField_->boundary().data() : nullptr;
}

fv::fvVectorMatrix IncompressibleMomentumTransport::divDevReff(fv::volVectorField& U) const {
    const fv::volScalarField& nuEff = this->nuEff();
    const auto gradUp = fv::fvc::gradShared(U, schemes_.grad("grad(" + U.name() + ")"));
    const fv::volTensorField& gradU = *gradUp;

    // Stress tensor field nuEff*dev2(T(grad(U))) with boundary values.
    // Every value is set below (empty-patch faces are never read).
    // (Freed once div(tau) is formed, before the Laplacian is assembled.)
    auto tauField = std::make_unique<fv::volTensorField>(U.context(), "(nuEff*dev2(T(grad(U))))",
                                                         fv::volTensorField::Unset{}, "calculated");
    fv::volTensorField& tau = *tauField;
    {
        const label nc = U.context().nCells(), nb = U.context().view().nActiveBoundaryFaces;
        const scalar* nui = nuEff.internal().data();
        const scalar* nub = nuEff.boundary().data();
        const Tensor* gi = gradU.internal().data();
        const Tensor* gb = gradU.boundary().data();
        // OpenFOAM v2412 overset: each field result on the way to the stress
        // is interpolated at the acceptors. Matched on rotatingSquare's first
        // step: fvc::grad's own pass, two more on grad(U) here, one on tau
        // below. The count matters where an acceptor's donor is itself an
        // acceptor.
        Array<Tensor> gPassed;
        const fv::Overset* ov0 = U.context().overset();
        if (io::esiSince(2312) && ov0 && !ov0->solving()) {
            gPassed = gradU.internal().clone();
            for (int pass = 0; pass < 2; ++pass) ov0->interpolate(gPassed.data());
            gi = gPassed.data();
        }
        Tensor* ti = tau.internal().data();
        Tensor* tb = tau.boundary().data();
        // OpenFOAM 13 (Foundation cases): div(interpolate(nuEff) (Sf &
        // interpolate(dev2(T(grad(U)))))), nuEff interpolated on its own
        // (v1912 interpolates the product).
        const bool split = foundation_;
        parallel_for(nc, VELA_LAMBDA(label c) { ti[c] = nuDev2T(split ? scalar(1) : nui[c], gi[c]); });
        parallel_for(nb, VELA_LAMBDA(label b) { tb[b] = nuDev2T(split ? scalar(1) : nub[b], gb[b]); });
    }
    // OpenFOAM v2412 overset: the stress field takes donor values in the
    // interpolated cells (v1912 keeps the product of the interpolated
    // nuEff and grad(U) there).
    // Decomposed: T(), dev2() and the product evaluate only their local
    // boundary values (processor patches are computed patch by patch), so
    // the stress's processor values are those of the neighbours' grad(U)
    // after fvc::grad's own pass, not after the later passes.
    const fv::FvContext& uctx = U.context();
    static const bool freshProcessor = [] {
        const char* e = std::getenv("VELA_OVERSET_PROCESSOR_FRESH");  // control: neighbours' final values
        return e && std::string(e) == "1";
    }();
    const bool pinTau = io::esiSince(2312) && parallel::active() && uctx.overset() && !uctx.overset()->solving() &&
                        uctx.nProcessorGhosts() > 0 && !freshProcessor;
    if (pinTau) {
        const label nc = uctx.nCells(), np = uctx.nProcessorGhosts();
        const label first = nc + uctx.processorGhostStart();
        Array<Tensor> g = gradU.internal().clone();
        Array<scalar> nu = nuEff.internal().clone();
        uctx.fillGhosts(g.data());
        uctx.fillGhosts(nu.data());
        std::vector<Tensor> gh(static_cast<std::size_t>(np));
        std::vector<scalar> nh(static_cast<std::size_t>(np));
        mem::copyBackendToHost(gh.data(), g.data() + first, gh.size() * sizeof(Tensor));
        mem::copyBackendToHost(nh.data(), nu.data() + first, nh.size() * sizeof(scalar));
        for (std::size_t i = 0; i < gh.size(); ++i) gh[i] = nuDev2T(foundation_ ? scalar(1) : nh[i], gh[i]);
        uctx.pinGhosts(tau.internal().data(), uctx.processorGhostStart(), gh);
    }
    if (io::esiSince(2312)) {
        const fv::Overset* ov = U.context().overset();
        if (ov && !ov->solving()) {
            ov->interpolate(tau.internal().data());
            // The stress's overset patch value is its (interpolated) cell value.
            const fv::FvView v = U.context().view();
            const Tensor* ti = tau.internal().data();
            Tensor* tb = tau.boundary().data();
            for (label i = 0; i < U.nPatches(); ++i) {
                const auto& pf = U.patchField(i);
                if (pf.size() == 0 || pf.type() != "overset") continue;
                const label start = pf.start();
                parallel_for(
                    pf.size(), VELA_LAMBDA(label j) {
                        const label f = start + j;
                        tb[f - v.m.nInternalFaces] = ti[v.m.owner[f]];
                    });
            }
        }
    }
    // div((nuEff*dev2(T(grad(U))))) is always Gauss linear (the only
    // scheme OpenFOAM cases use for it); a missing entry, as in icoFoam
    // cases, is accepted.
    auto divTau = foundation_ ? fv::fvc::div(nuEff, tau) : fv::fvc::div(tau);
    if (pinTau) uctx.unpinGhosts(tau.internal().data());
    tauField.reset();
    // v2412 overset: div(tau) is a field result too (one more pass).
    if (io::esiSince(2312)) {
        const fv::Overset* ov = U.context().overset();
        if (ov && !ov->solving()) ov->interpolate(divTau.internal().data());
    }

    const fv::GradScheme lapGrad = schemes_.grad("grad(" + U.name() + ")");
    fv::fvVectorMatrix M = -fv::fvm::laplacian(nuEff, U, schemes_.viscousLaplacian("nuEff", U.name()), lapGrad);
    // - fvc::div(tau): moves div(tau) to the right-hand side.
    M.addSource(divTau.internal(), 1);
    return M;
}

LaminarStokes::LaminarStokes(const ModelContext& mc)
    : IncompressibleMomentumTransport(mc), nuEff_(mc.U.context(), "nuEff", mc.nu, "calculated") {}

namespace {

std::unique_ptr<IncompressibleMomentumTransport> createModel(const io::TurbulenceProperties& props,
                                                             const ModelContext& mc) {
    if (props.simulationType == "twoPhaseTransport")
        io::refuse("simulationType", props.file +
                                         ": simulationType twoPhaseTransport is only available in "
                                         "compressibleInterFoam cases (as in OpenFOAM v1912)");
    if (props.simulationType == "laminar" && props.model == "Maxwell") {
        if (mc.services.rho())
            io::refuse("laminarModel",
                       props.file + ": laminar model Maxwell is implemented for incompressible flow only");
        return std::make_unique<LaminarMaxwell>(mc, props.coeffs);
    }
    if (props.simulationType == "laminar" && props.model == "generalizedNewtonian")
        return std::make_unique<LaminarGeneralizedNewtonian>(mc, props.coeffs);
    if (props.simulationType == "laminar" && props.model == "generalisedNewtonian" && io::foundationDialect()) {
        if (mc.services.rho())
            io::refuse("laminarModel",
                       props.file + ": laminar model generalisedNewtonian is implemented for incompressible flow only");
        const io::Dictionary* lam = props.dict.findDict("laminar");
        auto m = std::make_unique<LaminarStokes>(mc);
        m->setViscosityModel(std::make_unique<ViscosityModel>(lam ? *lam : props.dict, mc.nu, props.file));
        return m;
    }
    if (props.simulationType == "laminar" && !props.model.empty() && props.model != "Stokes") {
        throw std::runtime_error("momentum transport: laminar model '" + props.model + "' is not implemented");
    }
    {
        // Cmu of the model's coefficient dictionary, after OpenFOAM's
        // lookupOrAddToDict defaults (turbulentMixingLength* inlets).
        double Cmu = props.model == "RNGkEpsilon"                             ? 0.0845
                     : props.model == "v2f" || props.model == "kEpsilonPhitF" ? 0.22
                                                                              : 0.09;
        Cmu = props.coeffs.getOrDefault<double>("Cmu", Cmu);
        mc.U.context().registry().setTurbulenceCmu(Cmu);
    }
    // OpenFOAM (v1912 and Foundation) keeps a RAS model with `turbulence
    // off`: validate() still sets nut from the initial fields, correct()
    // returns at once, and nuEff = nu + that frozen nut.
    const bool frozen = !props.turbulence && props.simulationType == "RAS";
    if (props.simulationType == "laminar" || (!props.turbulence && !frozen)) {
        return std::make_unique<LaminarStokes>(mc);
    }
    if (mc.services.rho()) {
        static const char* const ok[] = {"kEpsilon",
                                         "PDRkEpsilon",
                                         "buoyantKEpsilon",
                                         "kOmegaSST",
                                         "kOmegaSSTSato",
                                         "RNGkEpsilon",
                                         "kOmega",
                                         "kOmega2006",
                                         "realizableKE",
                                         "LaunderSharmaKE",
                                         "SpalartAllmaras",
                                         "kOmegaSSTSAS",
                                         "v2f",
                                         "kEpsilonPhitF",
                                         "kOmegaSSTLM",
                                         "mixtureKEpsilon",
                                         "phasePressure",
                                         "kineticTheory",
                                         "LRR",
                                         "SSG",
                                         "LaheyKEpsilon",
                                         "continuousGasKEpsilon"};
        bool found = false;
        for (const char* m : ok) found = found || props.model == m;
        static const char* const les[] = {"Smagorinsky",
                                          "WALE",
                                          "kEqn",
                                          "SpalartAllmarasDES",
                                          "SpalartAllmarasDDES",
                                          "SpalartAllmarasIDDES",
                                          "kOmegaSSTDES",
                                          "kOmegaSSTDDES",
                                          "kOmegaSSTIDDES",
                                          "continuousGasKEqn",
                                          "NicenoKEqn",
                                          "SmagorinskyZhang",
                                          "dynamicKEqn",
                                          "dynamicLagrangian"};
        bool foundLes = false;
        for (const char* m : les) foundLes = foundLes || props.model == m;
        // OpenFOAM v1912 lists DeardorffDiffStress in its compressible library, but
        // its R equation (laplacian without rho) fails the dimension check and aborts.
        if (props.simulationType == "LES" && props.model == "DeardorffDiffStress")
            io::refuse("compressibleTurbulence",
                       props.file +
                           ": LES model DeardorffDiffStress with compressible flow is not available "
                           "(OpenFOAM v1912's compressible DeardorffDiffStress stops with incompatible "
                           "dimensions in its R equation)");
        if (!(props.simulationType == "RAS" && found) && !(props.simulationType == "LES" && foundLes))
            io::refuse("compressibleTurbulence",
                       props.file + ": " + props.simulationType + " model " + props.model +
                           " is in OpenFOAM v1912's incompressible library only and is not available with "
                           "compressible flow (every model of its compressible library that runs is)");
    }
    if (mc.transport && mc.transport->model != "Newtonian" && props.model == "kOmegaSSTLM") {
        io::refuse("transportModel", "transport model " + mc.transport->model +
                                         " with kOmegaSSTLM is not implemented (generalised-Newtonian viscosity "
                                         "works with the other RAS and LES models)");
    }
    if (props.simulationType == "RAS" && props.model == "kEpsilon") {
        return std::make_unique<KEpsilon>(mc, props.coeffs);
    }
    if (props.simulationType == "RAS" && props.model == "phasePressure") {
        return std::make_unique<PhasePressure>(mc, props.coeffs);
    }
    if (props.simulationType == "RAS" && props.model == "kineticTheory") {
        return std::make_unique<KineticTheory>(mc, props.coeffs);
    }
    if (props.simulationType == "RAS" && (props.model == "LaheyKEpsilon" || props.model == "continuousGasKEpsilon")) {
        return std::make_unique<PhaseKEpsilon>(mc, props.coeffs, props.model);
    }
    if (props.simulationType == "RAS" && props.model == "mixtureKEpsilon") {
        return std::make_unique<MixtureKEpsilon>(mc, props.coeffs);
    }
    if (props.simulationType == "RAS" && props.model == "PDRkEpsilon") {
        return std::make_unique<PDRkEpsilon>(mc, props.coeffs);
    }
    if (props.simulationType == "RAS" && props.model == "buoyantKEpsilon") {
        if (!mc.services.rho())
            io::refuse("buoyantKEpsilon", props.file +
                                              ": buoyantKEpsilon is a compressible model (OpenFOAM offers it "
                                              "to the density-based and drift-flux solvers only)");
        return std::make_unique<BuoyantKEpsilon>(mc, props.coeffs);
    }
    if (props.simulationType == "RAS" && props.model == "RNGkEpsilon") {
        return std::make_unique<RNGkEpsilon>(mc, props.coeffs);
    }
    if (props.simulationType == "RAS" && props.model == "kOmega") {
        return std::make_unique<KOmega>(mc, props.coeffs);
    }
    if (props.simulationType == "RAS" && props.model == "kOmega2006") {
        return std::make_unique<KOmega2006>(mc, props.coeffs);
    }
    if (props.simulationType == "RAS" && props.model == "kOmegaSST") {
        return std::make_unique<KOmegaSST>(mc, props.coeffs);
    }
    if (props.simulationType == "RAS" && props.model == "kOmegaSSTSato") {
        if (!mc.services.rho())
            io::refuse("kOmegaSSTSato", props.file +
                                            ": kOmegaSSTSato is a two-phase Euler model (OpenFOAM offers it to "
                                            "twoPhaseEulerFoam and reactingTwoPhaseEulerFoam only)");
        return std::make_unique<KOmegaSSTSato>(mc, props.coeffs);
    }
    if (props.simulationType == "RAS" && props.model == "kOmegaSSTSAS") {
        return std::make_unique<KOmegaSSTSAS>(mc, props.coeffs);
    }
    if (props.simulationType == "RAS" && props.model == "kOmegaSSTLM") {
        return std::make_unique<KOmegaSSTLM>(mc, props.coeffs);
    }
    if (props.simulationType == "RAS" && props.model == "kEpsilonPhitF") {
        return std::make_unique<KEpsilonPhitF>(mc, props.coeffs);
    }
    if (props.simulationType == "RAS" && props.model == "v2f") {
        return std::make_unique<V2f>(mc, props.coeffs);
    }
    if (props.simulationType == "RAS" && props.model == "LaunderSharmaKE") {
        return std::make_unique<LaunderSharmaKE>(mc, props.coeffs);
    }
    if (props.simulationType == "RAS" && props.model == "LamBremhorstKE") {
        return std::make_unique<LowReKEpsilon>(mc, props.coeffs, LowReKEpsilon::Kind::LamBremhorst);
    }
    if (props.simulationType == "RAS" && props.model == "LienLeschziner") {
        return std::make_unique<LowReKEpsilon>(mc, props.coeffs, LowReKEpsilon::Kind::LienLeschziner);
    }
    if (props.simulationType == "RAS" && props.model == "ShihQuadraticKE") {
        return std::make_unique<NonlinearKEpsilon>(mc, props.coeffs, NonlinearKEpsilon::Kind::ShihQuadratic);
    }
    if (props.simulationType == "RAS" && props.model == "LienCubicKE") {
        return std::make_unique<NonlinearKEpsilon>(mc, props.coeffs, NonlinearKEpsilon::Kind::LienCubic);
    }
    if (props.simulationType == "RAS" && props.model == "qZeta") {
        return std::make_unique<QZeta>(mc, props.coeffs);
    }
    if (props.simulationType == "RAS" && props.model == "kkLOmega") {
        return std::make_unique<KkLOmega>(mc, props.coeffs);
    }
    if (props.simulationType == "RAS" && props.model == "realizableKE") {
        return std::make_unique<RealizableKE>(mc, props.coeffs);
    }
    if (props.simulationType == "RAS" && props.model == "kL" && io::esiSince(2112)) {
        return std::make_unique<KL>(mc, props.coeffs);
    }
    if (props.simulationType == "RAS" && props.model == "SpalartAllmaras") {
        return std::make_unique<SpalartAllmaras>(mc, props.coeffs);
    }
    if (props.simulationType == "RAS" && props.model == "LRR") {
        return std::make_unique<LRR>(mc, props.coeffs);
    }
    if (props.simulationType == "RAS" && props.model == "SSG") {
        return std::make_unique<SSG>(mc, props.coeffs);
    }
    if (props.simulationType == "LES" && props.model == "Smagorinsky") {
        return std::make_unique<Smagorinsky>(mc, props);
    }
    if (props.simulationType == "LES" && props.model == "WALE") {
        return std::make_unique<WALE>(mc, props);
    }
    if (props.simulationType == "LES" && props.model == "kEqn") {
        return std::make_unique<KEqn>(mc, props);
    }
    if (props.simulationType == "LES" && props.model == "SmagorinskyZhang") {
        return std::make_unique<SmagorinskyZhang>(mc, props);
    }
    if (props.simulationType == "LES" && (props.model == "continuousGasKEqn" || props.model == "NicenoKEqn")) {
        return std::make_unique<PhaseKEqn>(mc, props, props.model);
    }
    if (props.simulationType == "LES" && props.model == "dynamicKEqn") {
        return std::make_unique<DynamicKEqn>(mc, props);
    }
    if (props.simulationType == "LES" && props.model == "DeardorffDiffStress") {
        return std::make_unique<DeardorffDiffStress>(mc, props);
    }
    if (props.simulationType == "LES" && props.model == "dynamicLagrangian") {
        return std::make_unique<DynamicLagrangian>(mc, props);
    }
    if (props.simulationType == "LES" && (props.model == "SpalartAllmarasDES" || props.model == "SpalartAllmarasDDES" ||
                                          props.model == "SpalartAllmarasIDDES")) {
        return std::make_unique<SpalartAllmarasDES>(mc, props, desMode(props.model));
    }
    if (props.simulationType == "LES" &&
        (props.model == "kOmegaSSTDES" || props.model == "kOmegaSSTDDES" || props.model == "kOmegaSSTIDDES")) {
        return std::make_unique<KOmegaSSTDES>(mc, props, desMode(props.model));
    }
    // The models of the same simulationType, and the closest names first.
    std::vector<std::string> same;
    for (const auto& m : availableMomentumTransportModels())
        if (m.rfind(props.simulationType + " ", 0) == 0) same.push_back(m.substr(props.simulationType.size() + 1));
    const std::string near = io::closestNames(props.model, same);
    std::string list;
    for (const auto& m : same) list += (list.empty() ? "" : ", ") + m;
    throw std::runtime_error(props.file + ": " + props.simulationType + " model '" + props.model +
                             "' is not implemented" + (near.empty() ? std::string() : "; did you mean " + near + "?") +
                             " (" + props.simulationType + " models: " + (list.empty() ? "none" : list) + ")");
}

}  // namespace

std::unique_ptr<IncompressibleMomentumTransport> makeMomentumTransport(const io::TurbulenceProperties& props,
                                                                       const ModelContext& mc) {
    pendingNutMaxCoeff() = 1e5;
    if ((io::foundationDialect() || io::foundationLegacy()) && props.simulationType == "RAS")
        if (const io::Dictionary* ras = props.dict.findDict("RAS"))
            pendingNutMaxCoeff() = ras->getOrDefault<double>("nutMaxCoeff", 1e5);
    auto m = createModel(props, mc);
    if (!props.turbulence && props.simulationType == "RAS") m->setFrozen(true);
    pendingNutMaxCoeff() = 1e5;
    // The effective viscosity, for boundary conditions that read it
    // (fixedShearStress: OpenFOAM's turbulenceModel::nuEff(patchi)).
    if (mc.group.empty()) {
        mc.U.context().registry().add(kNuEffRegistryName, m->nuEff());
        // The model's nut (v2412 DEShybrid's GAM limiter).
        if (const fv::volScalarField* nut = m->findField("nut")) mc.U.context().registry().add(kNutRegistryName, *nut);
        // The laminar viscosity (porousBafflePressure's turbulence nu).
        mc.U.context().registry().setTurbulenceNu(m->laminarNuSource(), static_cast<double>(m->nu()));
        // The LES deltas (DEShybrid's delta field).
        const IncompressibleMomentumTransport* model = m.get();
        mc.U.context().registry().setLesDelta([model](const std::string& n) { return model->lesDeltaField(n); });
        m->nuEffRegistered_ = true;
    }
    return m;
}

std::vector<std::string> availableMomentumTransportModels() {
    return {"laminar Stokes",
            "laminar Maxwell",
            "RAS kEpsilon",
            "RAS phasePressure",
            "RAS kineticTheory",
            "RAS RNGkEpsilon",
            "RAS kOmega",
            "RAS kOmegaSST",
            "RAS kOmegaSSTLM",
            "RAS kOmegaSSTSAS",
            "RAS realizableKE",
            "RAS LaunderSharmaKE",
            "RAS LamBremhorstKE",
            "RAS LienLeschziner",
            "RAS ShihQuadraticKE",
            "RAS LienCubicKE",
            "RAS qZeta",
            "RAS kkLOmega",
            "RAS v2f",
            "RAS kEpsilonPhitF",
            "RAS LaheyKEpsilon",
            "RAS continuousGasKEpsilon",
            "RAS SpalartAllmaras",
            "RAS LRR",
            "RAS SSG",
            "LES Smagorinsky",
            "LES WALE",
            "LES kEqn",
            "LES continuousGasKEqn",
            "LES NicenoKEqn",
            "LES SmagorinskyZhang",
            "LES dynamicKEqn",
            "LES dynamicLagrangian",
            "LES DeardorffDiffStress",
            "LES SpalartAllmarasDES",
            "LES SpalartAllmarasDDES",
            "LES SpalartAllmarasIDDES",
            "LES kOmegaSSTDES",
            "LES kOmegaSSTDDES",
            "LES kOmegaSSTIDDES"};
}

}  // namespace vela::models
