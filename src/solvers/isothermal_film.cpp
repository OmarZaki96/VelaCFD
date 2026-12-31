// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM 13's isothermalFilm solver module (see isothermal_film.hpp).
#include "vela/solvers/isothermal_film.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <ostream>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/core/fill.hpp"
#include "vela/fv/fv_dicts.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::solvers {

namespace {

constexpr scalar kPi = scalar(3.14159265358979323846);
// OpenFOAM's rootVSmall (1e-150 in double precision, 1e-18 in single).
constexpr scalar kRootVSmall = sizeof(scalar) == 8 ? scalar(1e-150) : scalar(1e-18);

VELA_HD inline scalar maxS(scalar a, scalar b) { return a > b ? a : b; }
VELA_HD inline scalar minS(scalar a, scalar b) { return a < b ? a : b; }
VELA_HD inline scalar magV(const Vec3& v) { return std::sqrt(v.x * v.x + v.y * v.y + v.z * v.z); }
VELA_HD inline scalar dotV(const Vec3& a, const Vec3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
// dev2(A) = A - (2/3) tr(A) I
VELA_HD inline Tensor dev2(const Tensor& a) {
    Tensor r = a;
    const scalar t = (scalar(2) / scalar(3)) * tr(a);
    r.xx -= t;
    r.yy -= t;
    r.zz -= t;
    return r;
}
VELA_HD inline scalar dotNG(const Vec3& n, const Vec3& g) { return n.x * g.x + n.y * g.y + n.z * g.z; }
VELA_HD inline Vec3 dotNG(const Vec3& n, const Tensor& g) { return dot(n, g); }
template <class T>
VELA_HD inline T zeroOf() {
    return FieldTraits<T>::uniform(0);
}

// The value 1/(delta/2 + 1e-8) of filmWall faces (OpenFOAM 13 filmFvPatch);
// OpenFOAM 14 uses 1/(max(delta, 1e-8)/2).
void filmDeltaCoeffsKernel(label n, const scalar* deltaB, scalar* out, bool of14) {
    if (of14) {
        parallel_for(
            n, VELA_LAMBDA(label i) {
                const scalar d = deltaB[i] > scalar(1e-8) ? deltaB[i] : scalar(1e-8);
                out[i] = scalar(1) / (scalar(0.5) * d);
            });
        return;
    }
    parallel_for(n, VELA_LAMBDA(label i) { out[i] = scalar(1) / (scalar(0.5) * deltaB[i] + scalar(1e-8)); });
}

// Linear face values of a field (internal faces from the weights, boundary
// faces the given boundary values).
template <class T>
void faceValuesKernel(const FvMeshView m, label nFaces, const T* cells, const T* boundary, T* out) {
    parallel_for(
        nFaces, VELA_LAMBDA(label f) {
            if (f < m.nInternalFaces) {
                const scalar w = m.weights[f];
                out[f] = w * (cells[m.owner[f]] - cells[m.neighbour[f]]) + cells[m.neighbour[f]];
            } else {
                out[f] = boundary[f - m.nInternalFaces];
            }
        });
}

// sum over each cell's faces of Sf*value (filmGauss: film patch faces
// contribute V*dc/2 (Sf/|Sf|) value), divided by V. Cell-wise gather so no
// atomics are needed.
template <class T>
void filmGaussKernel(const FvMeshView m, const scalar* active, const scalar* film, label nCells, const T* faceValue,
                     GradType<T>* out) {
    parallel_for(
        nCells, VELA_LAMBDA(label c) {
            GradType<T> g = zeroOf<GradType<T>>();
            for (label k = m.cellFaceOffsets[c]; k < m.cellFaceOffsets[c + 1]; ++k) {
                const label f = m.cellFaces[k];
                if (f >= m.nInternalFaces) {
                    const label b = f - m.nInternalFaces;
                    if (active[b] == scalar(0)) continue;
                    if (film[b] != scalar(0)) {
                        const Vec3 nf = m.Sf[f] / m.magSf[f];
                        g += outerProduct(nf * (scalar(0.5) * m.V[c] * m.deltaCoeffs[f]), faceValue[f]);
                    } else {
                        g += outerProduct(m.Sf[f], faceValue[f]);
                    }
                } else {
                    const scalar s = m.faceSign(c, f);
                    g += s * outerProduct(m.Sf[f], faceValue[f]);
                }
            }
            out[c] = g / m.V[c];
        });
}

// Boundary gradient: the cell's, with the normal component from the
// patch's snGrad (gaussGrad::correctBoundaryConditions).
template <class T>
void gradBoundaryKernel(const FvMeshView m, label nb, const scalar* active, const GradType<T>* gc, const T* snGrad,
                        GradType<T>* gb) {
    parallel_for(
        nb, VELA_LAMBDA(label b) {
            const label f = m.nInternalFaces + b;
            const GradType<T> g = gc[m.owner[f]];
            if (active[b] == scalar(0)) {
                gb[b] = g;
                return;
            }
            const Vec3 n = m.Sf[f] / m.magSf[f];
            gb[b] = g + outerProduct(n, snGrad[b] - dotNG(n, g));
        });
}

// alpha*rho*U, cells and boundary faces (a free function: nvcc refuses
// device lambdas in constructors).
void alphaRhoU(fv::volVectorField& out, const fv::volScalarField& alpha, const fv::volScalarField& rho,
               const fv::volVectorField& U) {
    const scalar* ai = alpha.internal().data();
    const scalar* ab = alpha.boundary().data();
    const scalar* ri = rho.internal().data();
    const scalar* rb = rho.boundary().data();
    const Vec3* ui = U.internal().data();
    const Vec3* ub = U.boundary().data();
    Vec3* oi = out.internal().data();
    Vec3* ob = out.boundary().data();
    parallel_for(out.internal().size(), VELA_LAMBDA(label c) { oi[c] = ui[c] * (ai[c] * ri[c]); });
    parallel_for(out.boundary().size(), VELA_LAMBDA(label b) { ob[b] = ub[b] * (ab[b] * rb[b]); });
}

// The contact-line force of the cells that own a contact-angle face
// (IsothermalFilmSolver::contactForce on the device). contact: the cell has
// an internal face across which delta crosses deltaWet.
void contactForceKernel(const FvMeshView m, label nc, const scalar* d, const Vec3* gb, scalar dw, scalar sigma, Vec3 gv,
                        const label* cellFace, const label* face, const scalar* coeffs, const label* eo,
                        const Vec3* edges, Vec3* force) {
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            force[c] = Vec3{};
            const label j = cellFace[c];
            if (j < 0) return;
            bool contact = false;
            for (label k = m.cellFaceOffsets[c]; k < m.cellFaceOffsets[c + 1]; ++k) {
                const label f = m.cellFaces[k];
                if (f >= m.nInternalFaces) continue;
                const label o = m.owner[f], n = m.neighbour[f];
                if (c == o ? (d[o] > dw && d[n] < dw) : (d[o] < dw && d[n] > dw)) contact = true;
            }
            if (!contact) return;
            const Vec3 g = gb[face[j] - m.nInternalFaces];
            const Vec3 n = g / (magV(g) + kRootVSmall);
            const scalar* cf = coeffs + 4 * j;
            const scalar uCoeff = std::tanh(dotV(n, gv) / cf[3]);
            const scalar cosTheta =
                std::cos(cf[0] + (cf[1] - cf[0]) * maxS(uCoeff, scalar(0)) - (cf[2] - cf[0]) * minS(uCoeff, scalar(0)));
            scalar clen = 0;
            for (label e = eo[j]; e < eo[j + 1]; ++e) clen += magV(cross(n, edges[e]));
            clen /= 2;
            force[c] = n * (sigma * (1 - cosTheta) * clen / m.V[c]);
        });
}

void hostFaceCells(const FvMeshView m, label nFaces, label nInt, std::vector<label>& owner,
                   std::vector<label>& neighbour) {
    Array<label> own(nFaces), nbr(nInt);
    label* o = own.data();
    label* n = nbr.data();
    parallel_for(nFaces, VELA_LAMBDA(label f) { o[f] = m.owner[f]; });
    parallel_for(nInt, VELA_LAMBDA(label f) { n[f] = m.neighbour[f]; });
    owner = own.toHost();
    neighbour = nbr.toHost();
}

}  // namespace

// ------------------------------------------------------------------------

IsothermalFilmSolver::IsothermalFilmSolver(const std::string& caseDir, std::ostream& log, const std::string& region,
                                           bool thermal)
    : IncompressibleSolver(caseDir, log, "PIMPLE",
                           [&region] {
                               Setup s{"p", false, true};
                               s.deferTurbulence = true;
                               s.region = region;
                               return s;
                           }()),
      thermal_(thermal) {
    const fv::FvContext& ctx = *ctx_;
    foundation14_ = io::foundationDialect() && io::foundationBannerVersion(caseDir) >= 14;
    if (!fvOptions_->empty())
        io::refuse("isothermalFilm", "fvModels/fvConstraints in isothermalFilm cases are not supported yet");
    {
        // filmCloudTransfer (the translation of fvModels leaves it out): the
        // film side of a cloud's film transfer.
        const std::string fm = case_.constantDir() + "/fvModels";
        if (io::fileExists(fm)) {
            const io::Dictionary d = io::readDictionary(fm, case_.parseOptions());
            for (const io::Entry* e : d.entries()) {
                if (e->isDict() && e->dict().getOrDefault<std::string>("type", "") == "filmVoFTransfer") {
                    if (region.empty())
                        io::refuse("filmVoFTransfer", "filmVoFTransfer outside a film region of a foamMultiRun case");
                    const io::Dictionary& vd = e->dict();
                    vd.findEntry("libs");
                    deltaFactorToVoF_ = vd.getOrDefault<double>("deltaFactorToVoF", 1.0);
                    alphaToVoF_ = vd.getOrDefault<double>("alphaToVoF", 0.5);
                    vofRateCoeff_ = vd.getOrDefault<double>("transferRateCoeff", 0.1);
                    vofTransfer_ = true;
                    continue;
                }
                if (!e->isDict() || e->dict().getOrDefault<std::string>("type", "") != "filmCloudTransfer") continue;
                if (!region.empty() && thermal_) {
                    cloudTransfer_ = true;
                    if (const io::Dictionary* ej = e->dict().findDict("ejection")) {
                        const std::string where = "constant/" + region + "/fvModels: " + e->keyword() + ": ejection";
                        const std::string model = ej->get<std::string>("model");
                        if (model != "dripping")
                            io::refuse("filmCloudTransfer",
                                       where + ": model " + model + " is not supported yet (dripping)");
                        // The other models' coefficients are only read when selected.
                        for (const io::Entry* x : ej->entries())
                            if (x->isDict() && x->keyword() != "drippingCoeffs") {
                                const std::function<void(const io::Entry&)> mark = [&](const io::Entry& y) {
                                    y.markUsed();
                                    if (y.isDict())
                                        for (const io::Entry* z : y.dict().entries()) mark(*z);
                                };
                                mark(*x);
                            }
                        const io::Dictionary* cd = ej->findDict("drippingCoeffs");
                        if (!cd) cd = ej;
                        deltaStable_ = cd->get<double>("deltaStable");
                        minParticlesPerParcel_ = cd->getOrDefault<label>("minParticlesPerParcel", 1);
                        // distribution::New(dimLength, dict, sampleQ 0, seed 0).
                        const io::Dictionary& pd = cd->subDict("parcelDistribution");
                        const std::string type = pd.get<std::string>("type");
                        dripDist_.rnd = lagrangian::Random13(0);
                        if (type == "RosinRammler") {
                            if (pd.get<double>("Q") != 0)
                                io::refuse("filmCloudTransfer", where + ": parcelDistribution Q other than 0");
                            dripDist_.setRosinRammler(pd.get<double>("min"), pd.get<double>("max"), pd.get<double>("d"),
                                                      pd.get<double>("n"));
                        } else if (type == "fixedValue") {
                            dripDist_.type = lagrangian::Distribution13::fixedValue;
                            dripDist_.value = pd.get<double>("value");
                            pd.findEntry("Q");
                        } else {
                            io::refuse("filmCloudTransfer", where + ": parcelDistribution " + type +
                                                                " is not supported yet (RosinRammler, fixedValue)");
                        }
                        ejection_ = true;
                    }
                } else {
                    io::refuse("filmCloudTransfer", "filmCloudTransfer outside a film region of a foamMultiRun case");
                }
            }
        }
    }
    if (vofTransfer_ && ejection_)
        io::refuse("filmVoFTransfer",
                   "a film with filmVoFTransfer and a filmCloudTransfer ejection model is not "
                   "supported yet");
    ctx_->registry().setMassFlux("alphaRhoPhi");
    // The film's equations are assembled with Euler time derivatives.
    for (const char* t : {"ddt(rho,alpha)", "ddt(alpha,rho,U)", "ddt(alpha,rho,he)"})
        if (schemes_.ddt(t).kind != fv::DdtScheme::Kind::Euler)
            io::refuse("ddtSchemes",
                       std::string("the film's ") + t + ": time schemes other than Euler are not supported yet");
    log_ << "Selecting thermodynamics package \n";
    thermo_ = std::make_unique<thermo::FluidThermo>(ctx, case_, startTimeName_, *p_);
    if (thermo_->psiThermo() || thermo_->multiComponent())
        io::refuse("isothermalFilm", "isothermalFilm needs a pure-mixture heRhoThermo");
    rho_ = std::make_unique<fv::volScalarField>(ctx, "rho", scalar(0), "calculated");
    thermo_->rho(*rho_);
    readFilmProperties();
    initFilmMesh();

    // delta and alpha = delta/(V/A).
    log_ << "Reading field delta\n\n";
    deltaData_ = case_.readField("delta", startTimeName_);
    delta_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, deltaData_));
    ctx_->registry().add(*delta_);
    updateFilmDeltaCoeffs();
    for (const label pi : wallPatches_) {
        const fv::PatchField<scalar>& pf = delta_->patchField(pi);
        if (pf.type() != "filmContactAngle") continue;
        const io::PatchFieldData& pd = deltaData_.patches[static_cast<std::size_t>(pi)];
        const io::Dictionary* cd = pd.dict.findDict("contactAngle");
        if (!cd)
            throw std::runtime_error("delta: patch " + pd.name + ": filmContactAngle needs a contactAngle dictionary");
        const std::string type = cd->get<std::string>("type");
        if (type != "gravitational" && type != "constant")
            io::refuse("isothermalFilm", "delta: patch " + pd.name + ": filmContactAngle contactAngle type " + type +
                                             " is not supported yet (constant, gravitational)");
        const scalar deg = kPi / scalar(180);
        ContactAngle ca;
        ca.patch = pi;
        ca.theta0 = deg * fv::options_detail::readDimensionedScalar(*cd, "theta0");
        if (type == "constant") {
            // cos(theta0) everywhere: no advancing or receding change.
            ca.thetaAdv = ca.thetaRec = ca.theta0;
            ca.gTheta = 1;
        } else {
            ca.thetaAdv = deg * fv::options_detail::readDimensionedScalar(*cd, "thetaAdv");
            ca.thetaRec = deg * fv::options_detail::readDimensionedScalar(*cd, "thetaRec");
            ca.gTheta = fv::options_detail::readDimensionedScalar(*cd, "gTheta");
        }
        contactAngles_.push_back(ca);
    }
    const label nc = ctx.nCells();
    {
        const auto& patches = ctx.patches();
        std::vector<fv::PatchFieldSpec<scalar>> specs(patches.size());
        const std::vector<scalar> dI = delta_->internal().toHost();
        const std::vector<scalar> dB = delta_->boundary().toHost();
        const std::vector<scalar> vI = VbyA_.toHost();
        const std::vector<scalar> vB = VbyAb_.toHost();
        const std::vector<scalar> film = filmFace_.toHost();
        std::vector<scalar> aI(static_cast<std::size_t>(nc));
        for (label c = 0; c < nc; ++c) aI[c] = dI[c] / vI[c];
        for (std::size_t i = 0; i < patches.size(); ++i) {
            const fv::PatchField<scalar>& pf = delta_->patchField(static_cast<label>(i));
            fv::PatchFieldSpec<scalar>& s = specs[i];
            s.fieldName = "alpha";
            const label b0 = patches[i].start - ctx.nInternalFaces();
            const bool filmPatch = patches[i].size > 0 && film[static_cast<std::size_t>(b0)] != 0;
            if (fv::isConstraintPatchType(patches[i].type))
                s.type = patches[i].type;
            else if (filmPatch)
                s.type = "alphaOne";
            else if (!pf.assignable())
                s.type = "fixedValue";
            else
                s.type = pf.type() == "zeroGradient" ? "zeroGradient" : "calculated";
            for (label k = 0; k < patches[i].size; ++k) {
                const auto bk = static_cast<std::size_t>(b0 + k);
                s.value.push_back(filmPatch ? scalar(1) : (vB[bk] != 0 ? dB[bk] / vB[bk] : scalar(0)));
            }
        }
        alpha_ = std::make_unique<fv::volScalarField>(ctx, "alpha", aI, specs);
    }
    ctx_->registry().add(*alpha_);
    contErr_ = Array<scalar>(nc);
    fillArray(contErr_, nc, scalar(0));

    // alphaRhoPhi = flux(alpha rho U) unless written.
    if (case_.hasField("alphaRhoPhi", startTimeName_)) {
        alphaRhoPhi_ = std::make_unique<fv::surfaceScalarField>(
            makeSurfaceField(ctx, case_.readField("alphaRhoPhi", startTimeName_)));
    } else {
        fv::volVectorField aRU(ctx, "alphaRhoU", Vec3{}, "calculated");
        alphaRhoU(aRU, *alpha_, *rho_, *U_);
        alphaRhoPhi_ = std::make_unique<fv::surfaceScalarField>(fv::fvc::flux(aRU));
    }
    alphaRhoPhi_->setName("alphaRhoPhi");
    ctx_->registry().add(*alphaRhoPhi_);
    alphaRhoNu_ = std::make_unique<fv::volScalarField>(ctx, "alphaRhoNuEff", scalar(0), "calculated");

    // constant/momentumTransport: laminar Stokes only.
    {
        const io::TurbulenceProperties& tp = *turbulenceProps_;
        if (tp.simulationType != "laminar" || (!tp.model.empty() && tp.model != "Stokes"))
            io::refuse("isothermalFilm", "film momentum transport " + tp.simulationType +
                                             (tp.model.empty() ? "" : " " + tp.model) +
                                             " is not supported yet (laminar Stokes)");
    }
    // The film module's thermophysical transport: laminar unityLewisFourier
    // (the default without constant/thermophysicalTransport).
    if (thermal_) {
        const std::string file = case_.constantDir() + "/thermophysicalTransport";
        if (io::fileExists(file)) {
            static thread_local io::Dictionary td;
            td = io::readDictionary(file, case_.parseOptions());
            io::notices().watch(td, file, {});
            const io::Dictionary* lam = td.findDict("laminar");
            const std::string model =
                lam ? lam->getOrDefault<std::string>("model", "unityLewisFourier") : std::string("unityLewisFourier");
            if (!lam || model != "unityLewisFourier")
                io::refuse("film", file +
                                       ": film thermophysical transport other than laminar unityLewisFourier is "
                                       "not supported yet");
        }
        if (thermo_->settings().dict.findDict("thermoType")) {
            const std::string energy = thermo_->settings().dict.findDict("thermoType")->get<std::string>("energy");
            if (energy != "sensibleInternalEnergy" && energy != "sensibleEnthalpy")
                io::refuse("film", "film energy " + energy + " (sensibleInternalEnergy or sensibleEnthalpy)");
        }
        log_ << "Selecting thermophysical transport type laminar\n"
             << "Selecting default laminar thermophysical transport model unityLewisFourier\n";
    }
    // (the solver applies the Stokes stress itself; the model object is the
    // base solver's laminar placeholder)
    createTurbulence(nullptr, false);
    reportNotices(false);
}

IsothermalFilmSolver::~IsothermalFilmSolver() = default;

void IsothermalFilmSolver::readFilmProperties() {
    const thermo::ThermoSettings& s = thermo_->settings();
    const io::Dictionary& d = s.dict;
    const io::Dictionary* st = d.findDict("sigma");
    if (!st) throw std::runtime_error(s.file + ": sigma not found");
    const std::string type = st->getOrDefault<std::string>("type", "constant");
    if (type != "constant")
        io::refuse("isothermalFilm", s.file + ": surface tension model " + type + " is not supported yet (constant)");
    sigma_ = fv::options_detail::readDimensionedScalar(*st, "sigma");
    log_ << "Selecting surfaceTensionModel constant\n";
    deltaWet_ = fv::options_detail::readDimensionedScalar(d, "deltaWet");
    // constant/g
    const std::string gFile = case_.constantDir() + "/g";
    if (!io::fileExists(gFile)) throw std::runtime_error(gFile + " not found");
    static thread_local io::Dictionary gd;
    gd = io::readDictionary(gFile, case_.parseOptions());
    io::notices().watch(gd, gFile, {});
    if (const io::Entry* e = gd.findEntry("dimensions")) e->markUsed();
    const auto gv = gd.get<std::vector<double>>("value");
    if (gv.size() != 3) throw std::runtime_error(gFile + ": value must be a vector");
    g_ = Vec3{static_cast<scalar>(gv[0]), static_cast<scalar>(gv[1]), static_cast<scalar>(gv[2])};
    const io::Dictionary& cd = case_.control().dict;
    adjustTimeStep_ = cd.getOrDefault<bool>("adjustTimeStep", false);
    maxCo_ = static_cast<scalar>(cd.getOrDefault<double>("maxCo", 1e300));
    maxDeltaT_ = cd.getOrDefault<double>("maxDeltaT", 1e300);
}

void IsothermalFilmSolver::initFilmMesh() {
    const fv::FvContext& ctx = *ctx_;
    const MeshGeometry& geo = ctx.mesh().hostGeometry();
    const auto& patches = ctx.patches();
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces(), nInt = ctx.nInternalFaces();
    std::vector<scalar> film(static_cast<std::size_t>(nb), scalar(0));
    std::vector<Vec3> nHat(static_cast<std::size_t>(nc), Vec3{});
    std::vector<scalar> magSf(static_cast<std::size_t>(nc), scalar(0));
    label nWall = 0;
    const MeshGeometry& g = geo;
    // Owners and neighbours in this (FvMesh) face numbering: with coupled
    // patches the faces are numbered differently from the PolyMesh's
    // (coupled faces become internal faces to ghosts).
    hostFaceCells(ctx.mesh().view(), ctx.nFaces(), nInt, hostOwner_, hostNeighbour_);
    const std::vector<label>& owner = hostOwner_;
    for (std::size_t i = 0; i < patches.size(); ++i) {
        const Patch& p = patches[i];
        const bool wall = p.type == "filmWall" || p.type == "mappedFilmWall";
        if (!wall && p.type != "filmSurface" && p.type != "mappedFilmSurface") continue;
        if (wall) {
            wallPatches_.push_back(static_cast<label>(i));
            nWall += p.size;
        } else {
            if (surfacePatch_ >= 0)
                throw std::runtime_error("More than one filmSurface patch defined: " + patches[surfacePatch_].name +
                                         " and " + p.name);
            surfacePatch_ = static_cast<label>(i);
        }
        for (label k = 0; k < p.size; ++k) {
            const label f = p.start + k;
            film[static_cast<std::size_t>(f - nInt)] = 1;
            if (!wall) continue;
            const label c = owner[static_cast<std::size_t>(f)];
            const Vec3 s = g.faceAreas[static_cast<std::size_t>(f)];
            const scalar ms = magV(s);
            nHat[static_cast<std::size_t>(c)] = s / ms;
            magSf[static_cast<std::size_t>(c)] = ms;
        }
    }
    if (nWall != nc)
        throw std::runtime_error("The number of film wall faces in the mesh " + std::to_string(nWall) +
                                 " is not equal to the number of cells " + std::to_string(nc));
    if (surfacePatch_ < 0) log_ << "The filmSurface patch is not defined\n";
    magSfH_.assign(magSf.begin(), magSf.end());
    std::vector<scalar> vbya(static_cast<std::size_t>(nc));
    for (label c = 0; c < nc; ++c) vbya[c] = g.cellVolumes[static_cast<std::size_t>(c)] / magSf[c];
    std::vector<scalar> vbyaB(static_cast<std::size_t>(nb), scalar(0));
    for (label b = 0; b < nb; ++b) vbyaB[b] = vbya[owner[static_cast<std::size_t>(nInt + b)]];
    nHat_.assign(nHat);
    magSfWall_.assign(magSf);
    VbyA_.assign(vbya);
    VbyAb_.assign(vbyaB);
    filmFace_.assign(film);
}

// filmWall/filmSurface faces: 1/(delta_b/2 + 1e-8) wherever the mesh delta
// coefficients are used (laplacians, snGrad, the wall conditions).
void IsothermalFilmSolver::updateFilmDeltaCoeffs() {
    const fv::FvContext& ctx = *ctx_;
    const auto& patches = ctx.patches();
    auto& mesh = const_cast<FvMesh&>(ctx.mesh());
    std::vector<label> pl = wallPatches_;
    if (surfacePatch_ >= 0) pl.push_back(surfacePatch_);
    for (const label pi : pl) {
        const Patch& p = patches[static_cast<std::size_t>(pi)];
        if (p.size == 0) continue;
        Array<scalar> dc(p.size);
        filmDeltaCoeffsKernel(p.size, delta_->boundary().data() + (p.start - ctx.nInternalFaces()), dc.data(),
                              foundation14_);
        mesh.setFaceDeltaCoeffs(p.start, dc);
    }
}

void IsothermalFilmSolver::constrainFaces(Array<scalar>& faceValues) const {
    const label nInt = ctx_->nInternalFaces();
    const scalar* film = filmFace_.data();
    scalar* v = faceValues.data();
    parallel_for(
        ctx_->nBoundaryFaces(), VELA_LAMBDA(label b) {
            if (film[b] != scalar(0)) v[nInt + b] = 0;
        });
}

template <class T>
fv::VolField<GradType<T>> IsothermalFilmSolver::filmGrad(const fv::VolField<T>& vf,
                                                         const Array<T>& boundaryValues) const {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nf = ctx.nFaces(), nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    // OpenFOAM 13 takes the gradient of the field itself, or of
    // constrainedField(field) ("constrained(<name>)", the film patches'
    // values zeroed) when the boundary values are not the field's.
    const bool own = &boundaryValues == &vf.boundary();
    const std::string gname = own ? "grad(" + vf.name() + ")" : "grad(constrained(" + vf.name() + "))";
    // filmGauss (the film patches contribute V*deltaCoeffs/2 along their
    // normals) where the case selects it; any other scheme as for any field.
    const std::string sch = schemes_.entry("gradSchemes", gname);
    const bool filmGauss = sch.compare(0, 9, "filmGauss") == 0;
    fv::VolField<GradType<T>> g(ctx, gname, typename fv::VolField<GradType<T>>::Unset{}, "calculated");
    const fv::GradScheme gs0 = filmGauss ? fv::GradScheme{} : schemes_.grad(gname);
    const bool plainGauss = gs0.kind == fv::GradScheme::Kind::gaussLinear && !gs0.cellLimited && !gs0.faceLimited &&
                            !gs0.pointLinear && gs0.iterations == 0;
    if (filmGauss || plainGauss) {
        // filmGauss, and plain Gauss with its face values from these
        // boundary values.
        Array<T> fvals(nf);
        vf.updateGhosts();  // coupled faces interpolate to the ghosts
        faceValuesKernel<T>(v.m, nf, vf.internal().data(), boundaryValues.data(), fvals.data());
        const Array<scalar> noFilm(std::vector<scalar>(static_cast<std::size_t>(filmGauss ? 0 : nb), scalar(0)));
        filmGaussKernel<T>(v.m, v.boundaryActive, filmGauss ? filmFace_.data() : noFilm.data(), nc, fvals.data(),
                           g.internal().data());
    } else {
        // Any other scheme as for any field, of a copy carrying these
        // boundary values.
        fv::VolField<T> cf(ctx, gname.substr(5, gname.size() - 6), typename fv::VolField<T>::Unset{}, "calculated");
        mem::copyBackendToBackend(cf.internal().data(), vf.internal().data(), sizeof(T) * static_cast<std::size_t>(nc));
        mem::copyBackendToBackend(cf.boundary().data(), boundaryValues.data(),
                                  sizeof(T) * static_cast<std::size_t>(nb));
        cf.updateGhosts();
        const fv::VolField<GradType<T>> gs = fv::fvc::grad(cf, gs0);
        mem::copyBackendToBackend(g.internal().data(), gs.internal().data(),
                                  sizeof(GradType<T>) * static_cast<std::size_t>(nc));
    }
    // snGrad of the field's patches from their coefficients.
    Array<T> gic(nb), gbc(nb), sn(nb);
    vf.gradientInternalCoeffs(gic);
    vf.gradientBoundaryCoeffs(gbc);
    {
        const T* a = gic.data();
        const T* bc = gbc.data();
        const T* ci = vf.internal().data();
        const label* own = v.m.owner;
        const label nInt = v.m.nInternalFaces;
        T* s = sn.data();
        parallel_for(nb, VELA_LAMBDA(label b) { s[b] = cmptMultiply(a[b], ci[own[nInt + b]]) + bc[b]; });
    }
    gradBoundaryKernel<T>(v.m, nb, v.boundaryActive, g.internal().data(), sn.data(), g.boundary().data());
    // Constraint patches (symmetry, wedge): OpenFOAM's gradient field takes
    // the patch's constraint type, so its boundary value starts from that
    // patch field's transformed value, not the cell's, before the normal
    // component is set to the snGrad (gaussGrad::correctBoundaryConditions).
    for (label i = 0; i < g.nPatches(); ++i) {
        const fv::PatchField<GradType<T>>& gp = g.patchField(i);
        const std::string t = gp.type();
        if (gp.size() == 0 || !(t == "symmetryPlane" || t == "symmetry" || t == "wedge")) continue;
        gp.evaluate(g.internal().data(), g.boundary().data());
        const FvMeshView mm = v.m;
        const label start = gp.start(), nInt = mm.nInternalFaces;
        const T* s = sn.data();
        GradType<T>* gb = g.boundary().data();
        parallel_for(
            gp.size(), VELA_LAMBDA(label k) {
                const label f = start + k;
                const label b = f - nInt;
                const Vec3 n = mm.Sf[f] / mm.magSf[f];
                const GradType<T> base = gb[b];
                gb[b] = base + outerProduct(n, s[b] - dotNG(n, base));
            });
    }
    g.updateGhosts();
    return g;
}

// -fvc::div(alphaRhoNuEff_f (Sf & dev2(T(grad U)))_f) - fvm::laplacian(alphaRhoNuEff_f, U), as
// OpenFOAM 13's linearViscousStress::divDevTau for the film's alpha*rho*nu.
fv::fvVectorMatrix IsothermalFilmSolver::divDevTau() {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces(), nf = ctx.nFaces();
    fv::volVectorField& U = *U_;
    // alpha*rho*nu with nu = mu/rho (thermo rho).
    {
        const scalar* ai = alpha_->internal().data();
        const scalar* ab = alpha_->boundary().data();
        const fv::volScalarField& tr = *thermo_->rhoField();
        const scalar* ri = tr.internal().data();
        const scalar* rb = tr.boundary().data();
        const scalar* mi = thermo_->mu().internal().data();
        const scalar* mb = thermo_->mu().boundary().data();
        scalar* oi = alphaRhoNu_->internal().data();
        scalar* ob = alphaRhoNu_->boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { oi[c] = ai[c] * ri[c] * (mi[c] / ri[c]); });
        parallel_for(nb, VELA_LAMBDA(label b) { ob[b] = ab[b] * rb[b] * (mb[b] / rb[b]); });
    }
    const fv::surfaceScalarField gammaf = fv::fvc::interpolate(*alphaRhoNu_);
    const fv::volTensorField gradU = filmGrad<Vec3>(U, U.boundary());
    // Face flux of the explicit part.
    Array<Vec3> corr(nf);
    {
        const Tensor* gi = gradU.internal().data();
        const Tensor* gb = gradU.boundary().data();
        const scalar* gam = gammaf.values().data();
        const scalar* act = v.boundaryActive;
        const FvMeshView m = v.m;
        Vec3* out = corr.data();
        parallel_for(
            nf, VELA_LAMBDA(label f) {
                Tensor t;
                if (f < m.nInternalFaces) {
                    const scalar w = m.weights[f];
                    const Tensor tn = dev2(transpose(gi[m.neighbour[f]]));
                    t = w * (dev2(transpose(gi[m.owner[f]])) - tn) + tn;
                } else {
                    const label b = f - m.nInternalFaces;
                    if (act[b] == scalar(0)) {
                        out[f] = Vec3{};
                        return;
                    }
                    t = dev2(transpose(gb[b]));
                }
                out[f] = dot(m.Sf[f], t) * (-gam[f]);
            });
    }
    fv::fvVectorMatrix M = fv::fvm::laplacian(gammaf, U, schemes_.laplacian("laplacian(alphaRhoNuEff,U)"));
    M.negate();
    // fvm::divc(flux): source -= sum over the cell's faces of the flux.
    {
        const FvMeshView m = v.m;
        const scalar* act = v.boundaryActive;
        const Vec3* fl = corr.data();
        Vec3* src = M.source().data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                Vec3 s{};
                for (label k = m.cellFaceOffsets[c]; k < m.cellFaceOffsets[c + 1]; ++k) {
                    const label f = m.cellFaces[k];
                    if (f >= m.nInternalFaces) {
                        if (act[f - m.nInternalFaces] == scalar(0)) continue;
                        s += fl[f];
                    } else {
                        s += fl[f] * m.faceSign(c, f);
                    }
                }
                src[c] -= s;
            });
    }
    return M;
}

// Cells at the edge of the wetted film on filmContactAngle walls get the
// contact-line force n sigma (1 - cos(theta)) L / V.
Array<Vec3> IsothermalFilmSolver::contactForce() const {
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    if (contactAngles_.empty()) {
        Array<Vec3> zero(nc);
        Vec3* z = zero.data();
        parallel_for(nc, VELA_LAMBDA(label c) { z[c] = Vec3{}; });
        return zero;
    }
    // grad of delta with zero film-patch values.
    Array<scalar> dB = delta_->boundary().clone();
    {
        const scalar* film = filmFace_.data();
        scalar* db = dB.data();
        parallel_for(
            nb, VELA_LAMBDA(label b) {
                if (film[b] != scalar(0)) db[b] = 0;
            });
    }
    const fv::volVectorField gd = filmGrad<scalar>(*delta_, dB);
    ContactData& cd = contact_;
    if (cd.nCells != nc) {
        // A cell's force is its last contact-angle face's (patch order, then
        // face order), as the serial loop overwrote it.
        const PolyMesh& pm = polyMeshRef();
        const std::vector<label>& polyFace = ctx.mesh().polyFaces();
        std::vector<label> cellFace(static_cast<std::size_t>(nc), -1), faces, eo{0};
        std::vector<scalar> coeffs;
        std::vector<Vec3> edges;
        for (const ContactAngle& ca : contactAngles_) {
            const Patch& p = ctx.patches()[static_cast<std::size_t>(ca.patch)];
            for (label k = 0; k < p.size; ++k) {
                // FvMesh face f; the PolyMesh face for its owner and points.
                const label f = p.start + k;
                const label pf = polyFace[static_cast<std::size_t>(f)];
                cellFace[static_cast<std::size_t>(pm.owner[static_cast<std::size_t>(pf)])] =
                    static_cast<label>(faces.size());
                faces.push_back(f);
                coeffs.insert(coeffs.end(), {ca.theta0, ca.thetaRec, ca.thetaAdv, ca.gTheta});
                const label* fp = pm.face(pf);
                const label fs = pm.faceSize(pf);
                for (label i = 0; i < fs; ++i)
                    edges.push_back(pm.points[static_cast<std::size_t>(fp[(i + 1) % fs])] -
                                    pm.points[static_cast<std::size_t>(fp[i])]);
                eo.push_back(static_cast<label>(edges.size()));
            }
        }
        cd.cellFace = Array<label>(cellFace);
        cd.face = Array<label>(faces);
        cd.coeffs = Array<scalar>(coeffs);
        cd.edgeOffsets = Array<label>(eo);
        cd.edges = Array<Vec3>(edges);
        cd.nCells = nc;
    }
    Array<Vec3> force(nc);
    // A coupled face's neighbour is a ghost: its thickness is the processor
    // neighbour's (OpenFOAM 13's patchNeighbourField).
    delta_->updateGhosts();
    contactForceKernel(ctx.view().m, nc, delta_->internal().data(), gd.boundary().data(), deltaWet_, sigma_, g_,
                       cd.cellFace.data(), cd.face.data(), cd.coeffs.data(), cd.edgeOffsets.data(), cd.edges.data(),
                       force.data());
    return force;
}

const fv::volScalarField* IsothermalFilmSolver::findExtraScalarField(const std::string& name) const {
    if (name == "delta") return delta_.get();
    if (name == "alpha") return alpha_.get();
    return nullptr;
}

void IsothermalFilmSolver::extraWriteData(std::vector<io::FieldData>& data) const {
    data.push_back(toFieldData(*delta_, deltaData_));
    io::FieldData a = toFieldData(*alpha_, io::DimensionSet{}, "calculated");
    const std::vector<scalar> b = alpha_->boundary().toHost();
    const auto& patches = ctx_->patches();
    const label nInt = ctx_->nInternalFaces();
    for (std::size_t i = 0; i < patches.size(); ++i) {
        io::PatchFieldData& pd = a.patches[i];
        pd.type = alpha_->patchField(static_cast<label>(i)).type();
        pd.hasValue = pd.type != "zeroGradient" && !fv::isConstraintPatchType(pd.type);
        pd.value.clear();
        if (pd.hasValue)
            for (label k = 0; k < patches[i].size; ++k)
                pd.value.push_back(b[static_cast<std::size_t>(patches[i].start - nInt + k)]);
    }
    data.push_back(std::move(a));
    data.push_back(toFieldData(*alphaRhoPhi_, dimensions(1, 0, -1)));
    data.push_back(toFieldData(thermo_->T(), thermo_->Tdata()));
}

// ------------------------------------------------------------------------
// Time loop (OpenFOAM 13 foamRun with the isothermalFilm module).

void IsothermalFilmSolver::courantNumber(scalar& mean, scalar& max) const {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const FvMeshView m = v.m;
    const label nc = ctx.nCells();
    const scalar* phi = phi_->values().data();
    const scalar* act = v.boundaryActive;
    Array<scalar> sum(nc);
    scalar* s = sum.data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            scalar t = 0;
            for (label k = m.cellFaceOffsets[c]; k < m.cellFaceOffsets[c + 1]; ++k) {
                const label f = m.cellFaces[k];
                if (f >= m.nInternalFaces && act[f - m.nInternalFaces] == scalar(0)) continue;
                t += std::abs(phi[f]);
            }
            s[c] = t;
        });
    const scalar mx =
        parallel::max(parallel_max<scalar>(nc, VELA_LAMBDA(label c) { return s[c] / m.V[c]; }, scalar(0)));
    const scalar sumS = parallel::sum(parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return s[c]; }));
    const scalar sumV = parallel::sum(parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return m.V[c]; }));
    const scalar dt = static_cast<scalar>(time_->deltaT());
    max = scalar(0.5) * mx * dt;
    mean = scalar(0.5) * (sumS / sumV) * dt;
}

// foamRun setDeltaT/adjustDeltaT: min(maxDeltaT, maxCo/Co deltaT), capped
// by the current step before the first step and 1.2 times it afterwards.
void IsothermalFilmSolver::setDeltaTFilm(bool initial, scalar co) {
    if (!adjustTimeStep_) return;
    const double dt = time_->deltaT();
    double lim = maxDeltaT_;
    if (!initial && co > std::numeric_limits<scalar>::epsilon()) lim = std::min(lim, double(maxCo_) / co * dt);
    if (lim >= 1e300) return;
    time_->setDeltaT(std::min(initial ? dt : 1.2 * dt, lim));
    if (!initial) log_ << "deltaT = " << num(time_->deltaT()) << "\n";
}

void IsothermalFilmSolver::correctDelta() {
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    const scalar* ai = alpha_->internal().data();
    const scalar* ab = alpha_->boundary().data();
    const scalar* vi = VbyA_.data();
    const scalar* vb = VbyAb_.data();
    scalar* di = delta_->internal().data();
    scalar* db = delta_->boundary().data();
    parallel_for(nc, VELA_LAMBDA(label c) { di[c] = ai[c] * vi[c]; });
    parallel_for(nb, VELA_LAMBDA(label b) { db[b] = ab[b] * vb[b]; });
    delta_->touch();
    delta_->correctBoundaryConditions();
    updateFilmDeltaCoeffs();
}

// contErr = fvc::ddt(rho, alpha) + fvc::div(alphaRhoPhi)
void IsothermalFilmSolver::correctContinuityError() {
    const fv::FvContext& ctx = *ctx_;
    const FvMeshView m = ctx.view().m;
    const scalar* act = ctx.view().boundaryActive;
    const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());
    const scalar* r = rho_->internal().data();
    const scalar* r0 = rho0_.data();
    const scalar* a = alpha_->internal().data();
    const scalar* a0 = alpha0_.data();
    const scalar* arp = alphaRhoPhi_->values().data();
    const scalar* cs = cloudTransferred_ ? cloudAlpha_.data() : nullptr;
    const scalar dtC = cloudDt();
    const scalar* er = ejRate_.size() ? ejRate_.data() : nullptr;
    scalar* ce = contErr_.data();
    parallel_for(
        ctx.nCells(), VELA_LAMBDA(label c) {
            scalar d = 0;
            for (label k = m.cellFaceOffsets[c]; k < m.cellFaceOffsets[c + 1]; ++k) {
                const label f = m.cellFaces[k];
                if (f >= m.nInternalFaces) {
                    if (act[f - m.nInternalFaces] == scalar(0)) continue;
                    d += arp[f];
                } else {
                    d += arp[f] * m.faceSign(c, f);
                }
            }
            ce[c] = rDt * (r[c] * a[c] - r0[c] * a0[c]) + d / m.V[c];
            // - (fvModels.source(rho, alpha) & alpha)
            if (cs) ce[c] -= cs[c] / dtC - (er ? er[c] * r[c] * a[c] : scalar(0));
        });
}

void IsothermalFilmSolver::continuityPredictor() {
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    delta_->correctBoundaryConditions();
    // alpha's boundary = delta/VbyA on every patch but the film's (alphaOne).
    {
        const scalar* db = delta_->boundary().data();
        const scalar* vb = VbyAb_.data();
        const scalar* film = filmFace_.data();
        scalar* ab = alpha_->boundary().data();
        parallel_for(
            nb, VELA_LAMBDA(label b) {
                if (film[b] == scalar(0) && vb[b] != scalar(0)) ab[b] = db[b] / vb[b];
            });
        // OpenFOAM 13's `==`: fixed-value patches take the new values too
        // (a turbulentInlet delta changes every step).
        for (label i = 0; i < alpha_->nPatches(); ++i) {
            auto* mp = dynamic_cast<fv::MixedPatchField<scalar>*>(&alpha_->patchField(i));
            if (!mp || mp->kind() != fv::MixedPatchField<scalar>::Kind::fixedValue) continue;
            const label n = mp->size(), b0 = mp->boundaryStart();
            if (n == 0) continue;
            scalar* rv = mp->refValue().data();
            parallel_for(n, VELA_LAMBDA(label k) { rv[k] = ab[b0 + k]; });
        }
    }
    // fvm::ddt(rho, alpha) + fvc::div(alphaRhoPhi) == 0: a diagonal equation.
    {
        const FvMeshView m = ctx.view().m;
        const scalar* act = ctx.view().boundaryActive;
        const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());
        const scalar* r = rho_->internal().data();
        const scalar* r0 = rho0_.data();
        const scalar* a0 = alpha0_.data();
        const scalar* arp = alphaRhoPhi_->values().data();
        const scalar* cs = cloudTransferred_ ? cloudAlpha_.data() : nullptr;
        const scalar* er = ejRate_.size() ? ejRate_.data() : nullptr;
        const scalar dtS = cloudDt();
        scalar* a = alpha_->internal().data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar V = m.V[c];
                scalar d = 0;
                for (label k = m.cellFaceOffsets[c]; k < m.cellFaceOffsets[c + 1]; ++k) {
                    const label f = m.cellFaces[k];
                    if (f >= m.nInternalFaces) {
                        if (act[f - m.nInternalFaces] == scalar(0)) continue;
                        d += arp[f];
                    } else {
                        d += arp[f] * m.faceSign(c, f);
                    }
                }
                scalar src = rDt * r0[c] * a0[c] * V - (d / V) * V;
                if (cs) src += (cs[c] / dtS) * V;
                // - fvm::Sp(rate rho, alpha) of the ejection
                const scalar D = er ? rDt * r[c] * V + er[c] * r[c] * V : rDt * r[c] * V;
                a[c] = src / D;
            });
    }
    log_ << "diagonal:  Solving for alpha, Initial residual = 0, Final residual = 0, No Iterations 0\n";
    alpha_->touch();
    alpha_->correctBoundaryConditions();
    // alpha.max(0) (cells and boundary)
    {
        scalar* a = alpha_->internal().data();
        scalar* ab = alpha_->boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { a[c] = maxS(a[c], scalar(0)); });
        parallel_for(nb, VELA_LAMBDA(label b) { ab[b] = maxS(ab[b], scalar(0)); });
    }
    correctContinuityError();
    correctDelta();
}

void IsothermalFilmSolver::momentumPredictor(bool final) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const FvMeshView m = v.m;
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces(), nf = ctx.nFaces();
    fv::volVectorField& U = *U_;
    U.updateCoeffs();
    const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());

    // fvm::ddt(alpha, rho, U) + fvm::div(alphaRhoPhi, U) - fvm::Sp(contErr, U)
    //   + divDevTau(U) == contactForce
    auto eqn = std::make_unique<fv::fvVectorMatrix>(divDevTau());
    {
        fv::fvVectorMatrix conv = fv::fvm::div(*alphaRhoPhi_, U, schemes_.div("div(alphaRhoPhi,U)"));
        *eqn += conv;
    }
    {
        const scalar* a = alpha_->internal().data();
        const scalar* a0 = alpha0_.data();
        const scalar* r = rho_->internal().data();
        const scalar* r0 = rho0_.data();
        const Vec3* u0 = U0_.data();
        const scalar* ce = contErr_.data();
        scalar* D = eqn->ldu().diag().data();
        Vec3* S = eqn->source().data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar V = m.V[c];
                D[c] += rDt * a[c] * r[c] * V;
                S[c] += (u0[c] * (rDt * a0[c] * r0[c])) * V;
                D[c] -= ce[c] * V;
            });
    }
    if (!contactAngles_.empty()) {
        const Array<Vec3> F = contactForce();
        eqn->addSource(F, 1);
    }
    if (ejRate_.size()) {
        // - fvm::Sp(alpha rho rate, U) of the ejection
        const scalar* er = ejRate_.data();
        const scalar* a = alpha_->internal().data();
        const scalar* r = rho_->internal().data();
        scalar* D = eqn->ldu().diag().data();
        parallel_for(nc, VELA_LAMBDA(label c) { D[c] += a[c] * r[c] * er[c] * m.V[c]; });
    }
    if (cloudTransferred_) {
        // + the cloud's momentum source without its film-normal part.
        const Vec3* cu = cloudU_.data();
        const Vec3* n = nHat_.data();
        const scalar dtC = cloudDt();
        Vec3* S = eqn->source().data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                Vec3 s = (cu[c] / dtC) * m.V[c];
                s = s - n[c] * dotV(n[c], s);
                S[c] += s;
            });
    }
    const double rf = fv::relaxFactor(case_.fvSolution(), "equations", U.name(), final);
    if (rf > 0) eqn->relax(static_cast<scalar>(rf));

    const io::Dictionary* pd = case_.fvSolution().findDict("PIMPLE");
    const bool predictor = pd ? pd->getOrDefault<bool>("momentumPredictor", true) : true;
    if (predictor) {
        // reconstruct(constrained(alphaf (rhof (g & Sf)
        //   - (snGrad(pe + pc) + pbByAlphaGradRhof alphaf + pbByAlphaf snGrad(alpha)) |Sf|)))
        const fv::surfaceScalarField ff = faceForce(true);
        const fv::volVectorField rhs = fv::fvc::reconstruct(ff, false, false);
        logSolve(eqn->solve(linearSolver(final ? U.name() + "Final" : U.name()), rhs.internal()));
        removeNormal();
    }
    (void)nb;
    (void)nf;
    UEqn_ = std::move(eqn);
}

// Face values shared by the momentum predictor and the alpha corrector.
struct IsothermalFilmSolver::FaceTerms {
    Array<scalar> rhof, gSf, snGradP, pbRhof, snGradRho, snGradAlpha, alphaf;
};

IsothermalFilmSolver::FaceTerms IsothermalFilmSolver::faceTerms() {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const FvMeshView m = v.m;
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces(), nf = ctx.nFaces();
    FaceTerms t;
    t.rhof = Array<scalar>(nf);
    t.gSf = Array<scalar>(nf);
    t.snGradP = Array<scalar>(nf);
    t.pbRhof = Array<scalar>(nf);
    t.snGradRho = Array<scalar>(nf);
    t.snGradAlpha = Array<scalar>(nf);
    t.alphaf = Array<scalar>(nf);
    // pe = p (no film momentum sources); pc = -laplacian(sigma, delta).
    // p.correctBoundaryConditions() evaluates the patches in order; a
    // mappedFilmPressure patch (last: extrudeToRegionMesh's surface) then
    // writes the fluid's pressure into its face cells, i.e. into every film
    // cell, after the other patches took their (previous) cell values.
    // Decomposed: correctBoundaryConditions sends each processor's cell
    // values (initEvaluate) before the mappedFilmPressure patch rewrites
    // them, so pe()'s processor values are the neighbours' p as it was
    // before this call (OpenFOAM 13/14 alike).
    Array<scalar> pStale;
    if (parallel::active()) {
        pStale = Array<scalar>(nc);
        const scalar* p0 = p_->internal().data();
        scalar* ps = pStale.data();
        parallel_for(nc, VELA_LAMBDA(label c) { ps[c] = p0[c]; });
    }
    p_->correctBoundaryConditions();
    if (beforePe_) beforePe_();
    addCloudPressure();
    fv::volScalarField sig(ctx, "sigma", sigma_, "calculated");
    fv::volScalarField lap = fv::fvc::laplacian(sig, *delta_, schemes_.laplacian("laplacian(sigma,delta)"));
    Array<scalar> q(ctx.nCellsWithGhosts()), xs(ctx.nCellsWithGhosts());
    {
        const scalar* l = lap.internal().data();
        const scalar* p = p_->internal().data();
        const Vec3* n = nHat_.data();
        const scalar* vb = VbyA_.data();
        const Vec3 g = g_;
        scalar* qq = q.data();
        scalar* x = xs.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                x[c] = p[c] + (-l[c]);
                qq[c] = maxS(dotV(n[c], g), scalar(0)) * vb[c];
            });
        ctx.fillGhosts(q.data());
        ctx.fillGhosts(xs.data());
        if (pStale.size() > 0) {
            // (pe + pc) across a processor face: the neighbour's stale p plus
            // its current pc.
            Array<scalar> ys(ctx.nCellsWithGhosts());
            const scalar* ps = pStale.data();
            scalar* y = ys.data();
            parallel_for(nc, VELA_LAMBDA(label c) { y[c] = ps[c] + (-l[c]); });
            ctx.fillGhosts(ys.data());
            scalar* x = xs.data();
            parallel_for(ctx.nCellsWithGhosts() - nc, VELA_LAMBDA(label g) { x[nc + g] = y[nc + g]; });
        }
    }
    rho_->updateGhosts();
    alpha_->updateGhosts();
    // alpha patches: zero snGrad for zeroGradient ones (1). On symmetry
    // planes (2) every scalar's snGrad is zero (basicSymmetry::snGrad), for
    // the stored boundary values of p (taken before the mappedFilmPressure
    // patch updated the cells) too.
    if (alphaSnGradMask_.size() != nb) {
        std::vector<scalar> zg(static_cast<std::size_t>(nb), scalar(0));
        for (label i = 0; i < alpha_->nPatches(); ++i) {
            const fv::PatchField<scalar>& pf = alpha_->patchField(i);
            if (pf.type() != "zeroGradient") continue;
            for (label k = 0; k < pf.size(); ++k)
                zg[static_cast<std::size_t>(pf.start() - ctx.nInternalFaces() + k)] = 1;
        }
        for (const Patch& pt : ctx.patches()) {
            if (pt.type != "symmetry" && pt.type != "symmetryPlane") continue;
            for (label k = 0; k < pt.size; ++k) zg[static_cast<std::size_t>(pt.start - ctx.nInternalFaces() + k)] = 2;
        }
        alphaSnGradMask_ = Array<scalar>(zg);
    }
    const Array<scalar>& zgA = alphaSnGradMask_;
    const scalar* x = xs.data();
    const scalar* pc = lap.internal().data();
    const scalar* pi = p_->internal().data();
    const scalar* pb = p_->boundary().data();
    const scalar* ri = rho_->internal().data();
    const scalar* rb = rho_->boundary().data();
    const scalar* ai = alpha_->internal().data();
    const scalar* ab = alpha_->boundary().data();
    const scalar* qq = q.data();
    const scalar* act = v.boundaryActive;
    const scalar* zga = zgA.data();
    const Vec3 g = g_;
    scalar *rf = t.rhof.data(), *gs = t.gSf.data(), *sp = t.snGradP.data(), *pr = t.pbRhof.data(),
           *sr = t.snGradRho.data(), *sa = t.snGradAlpha.data(), *af = t.alphaf.data();
    parallel_for(
        nf, VELA_LAMBDA(label f) {
            // OpenFOAM's uncorrected snGrad: nonOrthDeltaCoeffs inside
            // (1/max(n.d, 0.05|d|): differs from 1/|d| where the film bends).
            const scalar dc = f < m.nInternalFaces ? m.nonOrthDeltaCoeffs[f] : m.deltaCoeffs[f];
            gs[f] = dotV(g, m.Sf[f]);
            if (f < m.nInternalFaces) {
                const label o = m.owner[f], n = m.neighbour[f];
                const scalar w = m.weights[f];
                rf[f] = w * (ri[o] - ri[n]) + ri[n];
                pr[f] = w * (qq[o] - qq[n]) + qq[n];
                af[f] = w * (ai[o] - ai[n]) + ai[n];
                sp[f] = dc * (x[n] - x[o]);
                sr[f] = dc * (ri[n] - ri[o]);
                sa[f] = dc * (ai[n] - ai[o]);
                return;
            }
            const label b = f - m.nInternalFaces;
            const label o = m.owner[f];
            if (act[b] == scalar(0)) {
                rf[f] = pr[f] = af[f] = sp[f] = sr[f] = sa[f] = 0;
                return;
            }
            rf[f] = rb[b];
            pr[f] = qq[o];
            af[f] = ab[b];
            if (zga[b] == scalar(2)) {
                sp[f] = sr[f] = sa[f] = 0;
                return;
            }
            // (pe + pc) on the boundary: p's value plus the cell's pc.
            sp[f] = dc * ((pb[b] + (-pc[o])) - x[o]);  // pc = -lap
            sr[f] = dc * (rb[b] - ri[o]);
            sa[f] = zga[b] != scalar(0) ? scalar(0) : dc * (ab[b] - ai[o]);
        });
    (void)pi;
    return t;
}

// The explicit face force of the momentum predictor (per |Sf|, times alphaf).
fv::surfaceScalarField IsothermalFilmSolver::faceForce(bool /*momentum*/) {
    const fv::FvContext& ctx = *ctx_;
    const FvMeshView m = ctx.view().m;
    const label nf = ctx.nFaces();
    FaceTerms t = faceTerms();
    fv::surfaceScalarField out(ctx, "faceForce");
    out.values() = Array<scalar>(nf);
    const scalar *rf = t.rhof.data(), *gs = t.gSf.data(), *sp = t.snGradP.data(), *pr = t.pbRhof.data(),
                 *sr = t.snGradRho.data(), *sa = t.snGradAlpha.data(), *af = t.alphaf.data();
    scalar* o = out.values().data();
    parallel_for(
        nf, VELA_LAMBDA(label f) {
            const scalar pbByAlphaGradRhof = pr[f] * sr[f];
            const scalar pbByAlphaf = rf[f] * pr[f];
            o[f] = af[f] * (rf[f] * gs[f] - (sp[f] + pbByAlphaGradRhof * af[f] + pbByAlphaf * sa[f]) * m.magSf[f]);
        });
    constrainFaces(out.values());
    return out;
}

// U -= nHat (nHat & U), then the boundary conditions.
void IsothermalFilmSolver::removeNormal() {
    const Vec3* n = nHat_.data();
    Vec3* u = U_->internal().data();
    parallel_for(ctx_->nCells(), VELA_LAMBDA(label c) { u[c] = u[c] - n[c] * dotV(n[c], u[c]); });
    U_->touch();
    U_->correctBoundaryConditions();
}

void IsothermalFilmSolver::correctAlpha(bool final, label nCorr) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const FvMeshView m = v.m;
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces(), nf = ctx.nFaces();
    fv::fvVectorMatrix& UEqn = *UEqn_;
    fv::volVectorField& U = *U_;
    fv::volScalarField& alpha = *alpha_;
    FaceTerms t = faceTerms();
    // phip = snGrad(pe + pc) |Sf| - rhof (g & Sf); pbByAlphaGradRhof |Sf|
    Array<scalar> phip(nf), pbGrad(nf), pbByAlphaf(nf);
    {
        const scalar *rf = t.rhof.data(), *gs = t.gSf.data(), *sp = t.snGradP.data(), *pr = t.pbRhof.data(),
                     *sr = t.snGradRho.data();
        scalar *pp = phip.data(), *pg = pbGrad.data(), *pa = pbByAlphaf.data();
        parallel_for(
            nf, VELA_LAMBDA(label f) {
                pp[f] = sp[f] * m.magSf[f] - rf[f] * gs[f];
                pg[f] = pr[f] * sr[f] * m.magSf[f];
                pa[f] = rf[f] * pr[f];
            });
        constrainFaces(phip);
        constrainFaces(pbGrad);
    }
    // OpenFOAM 14 constrainFixedFlux: no pressure-driven flux through the
    // patches where U is not assignable (fixed-value inlets, walls).
    if (foundation14_) {
        if (nonAssignableU_.size() != nb) {
            std::vector<scalar> mask(static_cast<std::size_t>(nb), scalar(0));
            for (label i = 0; i < U.nPatches(); ++i) {
                const fv::PatchField<Vec3>& pf = U.patchField(i);
                if (pf.assignable()) continue;
                for (label k = 0; k < pf.size(); ++k)
                    mask[static_cast<std::size_t>(pf.start() - ctx.nInternalFaces() + k)] = 1;
            }
            nonAssignableU_ = Array<scalar>(mask);
        }
        const scalar* mk = nonAssignableU_.data();
        const label nInt = ctx.nInternalFaces();
        scalar *pp = phip.data(), *pg = pbGrad.data(), *pa = pbByAlphaf.data();
        parallel_for(
            nb, VELA_LAMBDA(label b) {
                if (mk[b] == scalar(0)) return;
                pp[nInt + b] = 0;
                pg[nInt + b] = 0;
                pa[nInt + b] = 0;
            });
    }
    const io::Dictionary* pd = case_.fvSolution().findDict("PIMPLE");
    const label nNonOrth = pd ? pd->getOrDefault<label>("nNonOrthogonalCorrectors", 0) : 0;
    for (label corr = 1; corr <= nCorr; ++corr) {
        const bool finalCorr = final && corr == nCorr;
        // rAU, HbyA (non-assignable U patches keep U's values).
        const Array<scalar> A = UEqn.A();
        const Array<Vec3> H = UEqn.H();
        Array<scalar> rAU(ctx.nCellsWithGhosts());
        fv::volVectorField HbyA(ctx, "HbyA", Vec3{}, "calculated");
        {
            const scalar* a = A.data();
            const Vec3* h = H.data();
            scalar* r = rAU.data();
            Vec3* hb = HbyA.internal().data();
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    r[c] = scalar(1) / a[c];
                    hb[c] = r[c] * h[c];
                });
            ctx.fillGhosts(rAU.data());
            HbyA.updateGhosts();
            // 1: U's value (not assignable); 2: a symmetry plane, where
            // rAU*H() takes the constraint (its normal part removed).
            if (fixedUMask_.size() != nb) {
                std::vector<scalar> fixedU(static_cast<std::size_t>(nb), scalar(0));
                for (label i = 0; i < U.nPatches(); ++i) {
                    const fv::PatchField<Vec3>& pf = U.patchField(i);
                    const bool sym = pf.type() == "symmetry" || pf.type() == "symmetryPlane";
                    if (pf.assignable() && !sym) continue;
                    for (label k = 0; k < pf.size(); ++k)
                        fixedU[static_cast<std::size_t>(pf.start() - ctx.nInternalFaces() + k)] =
                            pf.assignable() ? scalar(2) : scalar(1);
                }
                fixedUMask_ = Array<scalar>(fixedU);
            }
            const Array<scalar>& fx = fixedUMask_;
            const scalar* fxp = fx.data();
            const Vec3* ub = U.boundary().data();
            Vec3* hbb = HbyA.boundary().data();
            const label nInt = m.nInternalFaces;
            parallel_for(
                nb, VELA_LAMBDA(label b) {
                    const label f = nInt + b;
                    const Vec3 hc = hb[m.owner[f]];
                    if (fxp[b] == scalar(1)) {
                        hbb[b] = ub[b];
                    } else if (fxp[b] == scalar(2)) {
                        const Vec3 n = m.Sf[f] / m.magSf[f];
                        hbb[b] = hc - n * dotV(n, hc);
                    } else {
                        hbb[b] = hc;
                    }
                });
        }
        // alphaf, alpharAUf (constrained), phig, phi. OpenFOAM 13
        // interpolates alpha again in every corrector.
        Array<scalar> alphaf = t.alphaf.clone();
        if (corr > 1) {
            alpha.updateGhosts();
            const scalar* ai = alpha.internal().data();
            const scalar* ab = alpha.boundary().data();
            const scalar* act = v.boundaryActive;
            scalar* af = alphaf.data();
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (f < m.nInternalFaces) {
                        const label o = m.owner[f], n = m.neighbour[f];
                        const scalar w = m.weights[f];
                        af[f] = w * (ai[o] - ai[n]) + ai[n];
                    } else {
                        const label b = f - m.nInternalFaces;
                        af[f] = act[b] == scalar(0) ? scalar(0) : ab[b];
                    }
                });
        }
        constrainFaces(alphaf);
        Array<scalar> alpharAUf(nf), phig(nf);
        {
            alpha.updateGhosts();
            const scalar* ai = alpha.internal().data();
            const scalar* ab = alpha.boundary().data();
            const scalar* r = rAU.data();
            const scalar* act = v.boundaryActive;
            scalar* o = alpharAUf.data();
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (f < m.nInternalFaces) {
                        const label ow = m.owner[f], n = m.neighbour[f];
                        const scalar w = m.weights[f];
                        const scalar xo = ai[ow] * r[ow], xn = ai[n] * r[n];
                        o[f] = w * (xo - xn) + xn;
                    } else {
                        const label b = f - m.nInternalFaces;
                        o[f] = act[b] == scalar(0) ? scalar(0) : ab[b] * r[m.owner[f]];
                    }
                });
            constrainFaces(alpharAUf);
        }
        {
            const scalar *pp = phip.data(), *pg = pbGrad.data(), *af = alphaf.data(), *ar = alpharAUf.data();
            const Vec3* hi = HbyA.internal().data();
            const Vec3* hb = HbyA.boundary().data();
            const scalar* act = v.boundaryActive;
            scalar* ph = phig.data();
            scalar* phi = phi_->values().data();
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    ph[f] = pp[f] + pg[f] * af[f];
                    Vec3 hf;
                    if (f < m.nInternalFaces) {
                        const scalar w = m.weights[f];
                        hf = w * (hi[m.owner[f]] - hi[m.neighbour[f]]) + hi[m.neighbour[f]];
                    } else {
                        const label b = f - m.nInternalFaces;
                        if (act[b] == scalar(0)) {
                            phi[f] = 0;
                            return;
                        }
                        hf = hb[b];
                    }
                    phi[f] = dotV(m.Sf[f], hf) - ar[f] * ph[f];
                });
            constrainFaces(phi_->values());
        }
        // fvm::ddt(rho, alpha) + fvm::div(rhof phi, alpha) - fvm::laplacian(rAUf, alpha) == 0
        fv::surfaceScalarField phid(ctx, "phid");
        phid.values() = Array<scalar>(nf);
        fv::surfaceScalarField rAUf(ctx, "rAUf");
        rAUf.values() = Array<scalar>(nf);
        {
            const scalar *rf = t.rhof.data(), *phi = phi_->values().data(), *af = alphaf.data(), *ar = alpharAUf.data(),
                         *pa = pbByAlphaf.data();
            scalar* pd2 = phid.values().data();
            scalar* ra = rAUf.values().data();
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    pd2[f] = rf[f] * phi[f];
                    ra[f] = af[f] * rf[f] * ar[f] * pa[f];
                });
        }
        for (label no = 0; no <= nNonOrth; ++no) {
            fv::fvScalarMatrix eqn = fv::fvm::div(phid, alpha, schemes_.div("div(phid,alpha)"));
            {
                fv::fvScalarMatrix lap = fv::fvm::laplacian(rAUf, alpha, schemes_.laplacian("laplacian(rAUf,alpha)"));
                eqn -= lap;
            }
            {
                const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());
                const scalar* r = rho_->internal().data();
                const scalar* r0 = rho0_.data();
                const scalar* a0 = alpha0_.data();
                const scalar* cs = cloudTransferred_ ? cloudAlpha_.data() : nullptr;
                const scalar* er = ejRate_.size() ? ejRate_.data() : nullptr;
                const scalar dtC = cloudDt();
                scalar* D = eqn.ldu().diag().data();
                scalar* S = eqn.source().data();
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        D[c] += rDt * r[c] * m.V[c];
                        S[c] += rDt * r0[c] * a0[c] * m.V[c];
                        if (cs) S[c] += (cs[c] / dtC) * m.V[c];
                        if (er) D[c] += er[c] * r[c] * m.V[c];
                    });
            }
            const bool finalIter = finalCorr && no == nNonOrth;
            logSolve(eqn.solve(linearSolver(final ? alpha.name() + "Final" : alpha.name())));
            if (no == nNonOrth) {
                fv::surfaceScalarField fl = eqn.flux();
                alphaRhoPhi_->values() = fl.values().clone();
            }
            (void)finalIter;
        }
        // phiGradAlpha = constrained(pbByAlphaf snGrad(alpha) |Sf|)
        Array<scalar> phiGradAlpha(nf);
        {
            FaceTerms t2 = faceTerms();
            const scalar *pa = pbByAlphaf.data(), *sa = t2.snGradAlpha.data();
            scalar* o = phiGradAlpha.data();
            parallel_for(nf, VELA_LAMBDA(label f) { o[f] = pa[f] * sa[f] * m.magSf[f]; });
            constrainFaces(phiGradAlpha);
        }
        // phi -= alpharAUf phiGradAlpha; U = HbyA - rAU reconstruct(alphaf (phig + phiGradAlpha))
        fv::surfaceScalarField rec(ctx, "rec");
        rec.values() = Array<scalar>(nf);
        {
            const scalar *ar = alpharAUf.data(), *pg = phiGradAlpha.data(), *af = alphaf.data(), *ph = phig.data();
            scalar* phi = phi_->values().data();
            scalar* o = rec.values().data();
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    phi[f] -= ar[f] * pg[f];
                    o[f] = af[f] * (ph[f] + pg[f]);
                });
        }
        const fv::volVectorField R = fv::fvc::reconstruct(rec, false, false);
        {
            const Vec3* h = HbyA.internal().data();
            const scalar* r = rAU.data();
            const Vec3* rc = R.internal().data();
            Vec3* u = U.internal().data();
            parallel_for(nc, VELA_LAMBDA(label c) { u[c] = h[c] - r[c] * rc[c]; });
        }
        removeNormal();
        continuityErrors(finalCorr);
    }
    correctDelta();
    UEqn_.reset();
}

void IsothermalFilmSolver::continuityErrors(bool finalIter) {
    const fv::FvContext& ctx = *ctx_;
    const FvMeshView m = ctx.view().m;
    const label nc = ctx.nCells();
    const scalar* r = rho_->internal().data();
    const scalar* d = delta_->internal().data();
    const scalar* ms = magSfWall_.data();
    const scalar mass =
        parallel::sum(parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return r[c] * d[c] * ms[c] * m.V[c]; }));
    correctContinuityError();
    if (!(mass > std::numeric_limits<scalar>::epsilon())) return;
    const scalar dt = static_cast<scalar>(time_->deltaT());
    const scalar* ce = contErr_.data();
    const scalar sumLocal = parallel::sum(parallel_sum<scalar>(
                                nc, VELA_LAMBDA(label c) { return std::abs(dt * ms[c] * ce[c]) * m.V[c]; })) /
                            mass;
    const scalar global =
        parallel::sum(parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return (dt * ms[c] * ce[c]) * m.V[c]; })) / mass;
    log_ << "time step continuity errors : sum local = " << num(sumLocal) << ", global = " << num(global);
    if (finalIter) {
        cumulativeContErr_ += global;
        log_ << ", cumulative = " << num(cumulativeContErr_);
    }
    log_ << "\n";
}

void IsothermalFilmSolver::beginStep() {
    clearSolverRecords();
    U_->storeOldTime();
    alpha0_ = alpha_->internal().clone();
    rho0_ = rho_->internal().clone();
    U0_ = U_->internal().clone();
    if (thermal_) he0_ = thermo_->he().internal().clone();
}

void IsothermalFilmSolver::prePredictor() { continuityPredictor(); }

void IsothermalFilmSolver::thermophysicalPredictor(bool final) {
    if (thermal_) solveEnergy(final);
    thermo_->correct();
    thermo_->rho(*rho_);
    if (afterThermo_) afterThermo_();
}

void IsothermalFilmSolver::pressureCorrector(bool final) {
    const io::Dictionary* pd = case_.fvSolution().findDict("PIMPLE");
    const label nCorr = pd ? std::max<label>(0, pd->getOrDefault<label>("nCorrectors", 1)) : 1;
    correctAlpha(final, nCorr);
}

void IsothermalFilmSolver::step() {
    beginStep();
    const io::Dictionary* pd = case_.fvSolution().findDict("PIMPLE");
    const label nOuter = pd ? std::max<label>(1, pd->getOrDefault<label>("nOuterCorrectors", 1)) : 1;
    for (label outer = 1; outer <= nOuter; ++outer) {
        const bool final = outer == nOuter;
        log_ << "PIMPLE: Iteration " << outer << "\n";
        prePredictor();
        momentumPredictor(final);
        thermophysicalPredictor(final);
        pressureCorrector(final);
    }
}

// fvm::ddt(alpha, rho, he) + fvm::div(alphaRhoPhi, he) - fvm::Sp(contErr, he)
//   - fvm::laplacian(alpha kappa/Cpv, he) == 0
void IsothermalFilmSolver::solveEnergy(bool final) {
    const fv::FvContext& ctx = *ctx_;
    const FvMeshView m = ctx.view().m;
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    if (beforeEnergy_) beforeEnergy_();
    thermo_->updateEnergyBoundaries();
    fv::volScalarField& he = thermo_->he();
    fv::volScalarField gamma = thermo_->alphahe();
    {
        const scalar* ai = alpha_->internal().data();
        const scalar* ab = alpha_->boundary().data();
        scalar* gi = gamma.internal().data();
        scalar* gb = gamma.boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { gi[c] = ai[c] * gi[c]; });
        parallel_for(nb, VELA_LAMBDA(label b) { gb[b] = ab[b] * gb[b]; });
    }
    const std::string hn = he.name();
    fv::fvScalarMatrix eqn = fv::fvm::div(*alphaRhoPhi_, he, schemes_.div("div(alphaRhoPhi," + hn + ")"));
    eqn -= fv::fvm::laplacian(gamma, he, schemes_.laplacian("laplacian(alphahe," + hn + ")"));
    {
        const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());
        const scalar* a = alpha_->internal().data();
        const scalar* a0 = alpha0_.data();
        const scalar* r = rho_->internal().data();
        const scalar* r0 = rho0_.data();
        const scalar* h0 = he0_.data();
        const scalar* ce = contErr_.data();
        const scalar* cs = cloudTransferred_ ? cloudHe_.data() : nullptr;
        const scalar* er = ejRate_.size() ? ejRate_.data() : nullptr;
        const scalar dtC = cloudDt();
        scalar* D = eqn.ldu().diag().data();
        scalar* S = eqn.source().data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar V = m.V[c];
                D[c] += rDt * a[c] * r[c] * V;
                S[c] += rDt * a0[c] * r0[c] * h0[c] * V;
                D[c] -= ce[c] * V;
                if (cs) S[c] += (cs[c] / dtC) * V;
                if (er) D[c] += a[c] * r[c] * er[c] * V;
            });
    }
    const double rf = fv::relaxFactor(case_.fvSolution(), "equations", hn, final);
    if (rf > 0) eqn.relax(static_cast<scalar>(rf));
    logSolve(eqn.solve(linearSolver(final ? hn + "Final" : hn)));
}

void IsothermalFilmSolver::setCloudTransfer(const std::vector<scalar>& massByArea,
                                            const std::vector<Vec3>& momentumByArea,
                                            const std::vector<scalar>& energyByArea) {
    // filmCloudTransfer::CloudToFilmTransferRate: the face values in the
    // surface faces' cells, over VbyA (deltaT when used).
    const label nc = ctx_->nCells();
    const Patch& sp = ctx_->patches()[static_cast<std::size_t>(surfacePatch_)];
    if (static_cast<label>(massByArea.size()) != sp.size || static_cast<label>(momentumByArea.size()) != sp.size ||
        static_cast<label>(energyByArea.size()) != sp.size)
        throw std::logic_error("setCloudTransfer: wrong surface patch size");
    const std::vector<label>& owner = hostOwner_;
    const std::vector<scalar> vbya = VbyA_.toHost();
    std::vector<scalar> a(static_cast<std::size_t>(nc), scalar(0)), e(a);
    std::vector<Vec3> u(static_cast<std::size_t>(nc), Vec3{});
    for (label k = 0; k < sp.size; ++k) {
        const auto c = static_cast<std::size_t>(owner[static_cast<std::size_t>(sp.start + k)]);
        const auto j = static_cast<std::size_t>(k);
        a[c] = massByArea[j] / vbya[c];
        u[c] = momentumByArea[j] / vbya[c];
        e[c] = energyByArea[j] / vbya[c];
    }
    correctEjection_ = true;
    if (vofTransfer_) {
        cloudPartA_ = std::move(a);
        cloudPartE_ = std::move(e);
        cloudPartU_ = std::move(u);
        assignTransferSources();
        return;
    }
    cloudAlpha_.assign(a);
    cloudU_.assign(u);
    cloudHe_.assign(e);
    cloudTransferred_ = true;
}

void IsothermalFilmSolver::assignTransferSources() {
    // filmCloudTransfer's sources over deltaT plus filmVoFTransfer's rates.
    const auto nc = static_cast<std::size_t>(ctx_->nCells());
    std::vector<scalar> a(nc, scalar(0)), e(a);
    std::vector<Vec3> u(nc, Vec3{});
    const auto dt = static_cast<scalar>(time_->deltaT());
    const bool c = cloudPartA_.size() == nc, v = vofPartA_.size() == nc;
    for (std::size_t i = 0; i < nc; ++i) {
        if (c) {
            a[i] = cloudPartA_[i] / dt;
            e[i] = cloudPartE_[i] / dt;
            u[i] = cloudPartU_[i] / dt;
        }
        if (v) {
            a[i] += vofPartA_[i];
            e[i] += vofPartE_[i];
            u[i] = u[i] + vofPartU_[i];
        }
    }
    cloudAlpha_.assign(a);
    cloudU_.assign(u);
    cloudHe_.assign(e);
    cloudTransferred_ = true;
    if (ejRate_.size() == 0) ejRate_.assign(std::vector<scalar>(nc, scalar(0)));
}

void IsothermalFilmSolver::correctEjection() {
    // dripping::correct: where the film hangs under its wall (nHat & -g >
    // small) thicker than deltaStable, a parcel diameter from the
    // distribution, and the rate (delta - deltaStable)/(deltaT delta) if
    // the dripping mass beats minParticlesPerParcel parcels.
    if (!ejection_ || !correctEjection_) return;
    correctEjection_ = false;
    const label nc = ctx_->nCells();
    const std::vector<scalar> delta = delta_->internal().toHost();
    const std::vector<scalar> rho = rho_->internal().toHost();
    const std::vector<Vec3> nHat = nHat_.toHost();
    const double deltaT = time_->deltaT();
    const double piBy6 = 3.14159265358979323846 / 6;
    const Vec3 mg = Vec3{} - g_;
    std::vector<scalar> rate(static_cast<std::size_t>(nc), scalar(0));
    ejDiameter_.assign(static_cast<std::size_t>(nc), 0.0);
    for (label c = 0; c < nc; ++c) {
        const auto k = static_cast<std::size_t>(c);
        const double gnHat = double(dotV(nHat[k], mg));
        if (gnHat > 1e-15 && double(delta[k]) > deltaStable_) {
            const double ddelta = double(delta[k]) - deltaStable_;
            const double massDrip = ddelta * double(rho[k]) * double(magSfH_[k]);
            const double d = dripDist_.sample();
            ejDiameter_[k] = d;
            const double minMass = double(minParticlesPerParcel_) * double(rho[k]) * piBy6 * (d * d * d);
            if (massDrip > minMass) rate[k] = static_cast<scalar>(ddelta / (deltaT * double(delta[k])));
        }
    }
    ejRate_.assign(rate);
}

void IsothermalFilmSolver::correctVoFTransfer(const std::vector<scalar>& alphaVoF,
                                              const std::vector<scalar>& deltaCoeffsVoF) {
    const label nc = ctx_->nCells();
    const Patch& sp = ctx_->patches()[static_cast<std::size_t>(surfacePatch_)];
    if (static_cast<label>(alphaVoF.size()) != sp.size || static_cast<label>(deltaCoeffsVoF.size()) != sp.size)
        throw std::logic_error("correctVoFTransfer: wrong surface patch size");
    const std::vector<label>& owner = hostOwner_;
    const std::vector<scalar> delta = delta_->internal().toHost();
    const double deltaT = time_->deltaT();
    std::vector<scalar> rate(static_cast<std::size_t>(nc), scalar(0));
    for (label k = 0; k < sp.size; ++k) {
        const auto c = static_cast<std::size_t>(owner[static_cast<std::size_t>(sp.start + k)]);
        const auto j = static_cast<std::size_t>(k);
        if (double(delta[c]) > 2 * deltaFactorToVoF_ / double(deltaCoeffsVoF[j]) || double(alphaVoF[j]) > alphaToVoF_)
            rate[c] = static_cast<scalar>(vofRateCoeff_ / deltaT);
    }
    ejRate_.assign(rate);
}

void IsothermalFilmSolver::setVoFTransferRates(const std::vector<scalar>& mass, const std::vector<scalar>& energy,
                                               const std::vector<Vec3>& momentum) {
    // VoFToFilmTransferRate: the face rates in the surface faces' cells,
    // over the cells' volumes.
    const label nc = ctx_->nCells();
    const Patch& sp = ctx_->patches()[static_cast<std::size_t>(surfacePatch_)];
    if (static_cast<label>(mass.size()) != sp.size || static_cast<label>(energy.size()) != sp.size ||
        static_cast<label>(momentum.size()) != sp.size)
        throw std::logic_error("setVoFTransferRates: wrong surface patch size");
    const std::vector<label>& owner = hostOwner_;
    const MeshGeometry& g = ctx_->mesh().hostGeometry();
    std::vector<scalar> a(static_cast<std::size_t>(nc), scalar(0)), e(a);
    std::vector<Vec3> u(static_cast<std::size_t>(nc), Vec3{});
    for (label k = 0; k < sp.size; ++k) {
        const auto c = static_cast<std::size_t>(owner[static_cast<std::size_t>(sp.start + k)]);
        const auto j = static_cast<std::size_t>(k);
        const scalar V = g.cellVolumes[c];
        a[c] = mass[j] / V;
        e[c] = energy[j] / V;
        u[c] = momentum[j] / V;
    }
    vofPartA_ = std::move(a);
    vofPartE_ = std::move(e);
    vofPartU_ = std::move(u);
    assignTransferSources();
}

void IsothermalFilmSolver::vofTransferRates(std::vector<scalar>& mass, std::vector<scalar>& energy,
                                            std::vector<Vec3>& momentum) const {
    const Patch& sp = ctx_->patches()[static_cast<std::size_t>(surfacePatch_)];
    const std::vector<label>& owner = hostOwner_;
    const MeshGeometry& g = ctx_->mesh().hostGeometry();
    const std::vector<scalar> a = alpha_->internal().toHost();
    const std::vector<scalar> r = rho_->internal().toHost();
    const std::vector<scalar> h = thermo_->he().internal().toHost();
    const std::vector<Vec3> U = U_->internal().toHost();
    const std::vector<scalar> rate = ejRate_.size() ? ejRate_.toHost() : std::vector<scalar>(a.size(), scalar(0));
    mass.assign(static_cast<std::size_t>(sp.size), scalar(0));
    energy.assign(mass.size(), scalar(0));
    momentum.assign(mass.size(), Vec3{});
    for (label k = 0; k < sp.size; ++k) {
        const auto c = static_cast<std::size_t>(owner[static_cast<std::size_t>(sp.start + k)]);
        const auto j = static_cast<std::size_t>(k);
        const scalar w = (a[c] * rate[c]) * g.cellVolumes[c];
        mass[j] = w * r[c];
        energy[j] = w * (r[c] * h[c]);
        momentum[j] = (r[c] * U[c]) * w;
    }
}

IsothermalFilmSolver::Ejected IsothermalFilmSolver::ejectedToCloud() const {
    // filmCloudTransfer::ejectedMassToCloud etc.: the surface faces' cell
    // values (V deltaT alpha rho rate; diameter, U, rho, T, Cp).
    Ejected out;
    const Patch& sp = ctx_->patches()[static_cast<std::size_t>(surfacePatch_)];
    const std::vector<label>& owner = hostOwner_;
    const MeshGeometry& g = ctx_->mesh().hostGeometry();
    const std::vector<scalar> a = alpha_->internal().toHost();
    const std::vector<scalar> r = rho_->internal().toHost();
    const std::vector<scalar> T = thermo_->T().internal().toHost();
    const std::vector<scalar> pc = p_->internal().toHost();
    const std::vector<Vec3> U = U_->internal().toHost();
    const std::vector<scalar> rate = ejRate_.size() ? ejRate_.toHost() : std::vector<scalar>(a.size(), scalar(0));
    const double dt = time_->deltaT();
    const thermo::ThermoProperties& tp = thermo_->properties();
    for (label k = 0; k < sp.size; ++k) {
        const auto c = static_cast<std::size_t>(owner[static_cast<std::size_t>(sp.start + k)]);
        out.mass.push_back(double(g.cellVolumes[c]) * dt * double(a[c]) * double(r[c]) * double(rate[c]));
        out.d.push_back(ejDiameter_.empty() ? 0.0 : ejDiameter_[c]);
        out.U.push_back(U[c]);
        out.rho.push_back(double(r[c]));
        out.T.push_back(double(T[c]));
        out.Cp.push_back(double(tp.Cp(pc[c], T[c])));
    }
    return out;
}

void IsothermalFilmSolver::addCloudPressure() {
    // pe(): p.internalField() += VbyA (nHat & fvModels.source(alpha, rho, U) & U);
    // OpenFOAM 14 takes the explicit part only (not the ejection's) and no
    // negative pressure.
    if (!cloudTransferred_) return;
    const scalar dt = cloudDt();
    const Vec3* cu = cloudU_.data();
    const Vec3* n = nHat_.data();
    const scalar* vb = VbyA_.data();
    // (source & U) with the ejection: Su - alpha rho rate U.
    const bool of14 = io::foundation14Case();
    const scalar* er = !of14 && ejRate_.size() ? ejRate_.data() : nullptr;
    const scalar* a = alpha_->internal().data();
    const scalar* r = rho_->internal().data();
    const Vec3* U = U_->internal().data();
    scalar* p = p_->internal().data();
    parallel_for(
        ctx_->nCells(), VELA_LAMBDA(label c) {
            Vec3 s = cu[c] / dt;
            if (er) s = s - U[c] * (a[c] * r[c] * er[c]);
            const scalar pn = vb[c] * dotV(n[c], s);
            p[c] += of14 ? maxS(pn, scalar(0)) : pn;
        });
    p_->touch();
}

double IsothermalFilmSolver::maxDeltaT(scalar co) const {
    if (!adjustTimeStep_) return 1e300;
    double lim = maxDeltaT_;
    if (co > std::numeric_limits<scalar>::epsilon()) lim = std::min(lim, double(maxCo_) / co * time_->deltaT());
    return lim;
}

int IsothermalFilmSolver::run() {
    setDeltaTFilm(true, 0);
    log_ << "\nStarting time loop\n\n" << std::flush;
    startFunctionObjects();
    while (time_->running()) {
        scalar mean = 0, co = 0;
        courantNumber(mean, co);
        log_ << "Courant Number mean: " << num(mean) << " max: " << num(co) << "\n";
        setDeltaTFilm(false, co);
        time_->increment();
        ctx_->registry().setTime(time_->value());
        ctx_->registry().setTimeStep(time_->deltaT(), time_->deltaT0(), time_->timeIndex(), time_->timeName());
        log_ << "Time = " << time_->timeName() << "s\n\n";
        mem::orderFreeBlocks();
        step();
        ++nIterations_;
        if (time_->writeTime()) writeFields();
        logExecutionTime();
        executeFunctionObjects();
        if (stopAfterFunctionObjects(false, [this] { writeFields(); })) break;
        if (nIterations_ == 1) reportNotices(true);
    }
    endFunctionObjects();
    reportNotices(true);
    logTimingSummary();
    io::notices().printSummary(log_);
    log_ << "End\n\n" << std::flush;
    return 0;
}

}  // namespace vela::solvers
