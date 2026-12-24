// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/fv/jump_cyclic.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <type_traits>

#include "vela/core/exec.hpp"
#include "vela/core/fill.hpp"
#include "vela/core/memory.hpp"
#include "vela/fv/derived_patch_fields.hpp"
#include "vela/fv/fv_dicts.hpp"
#include "vela/fv/vol_field.hpp"
#include "vela/io/dictionary.hpp"
#include "vela/io/notices.hpp"
#include "vela/linalg/ldu_matrix.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::fv {

namespace {

const char* kindName(JumpCyclicPatchField::Kind k) {
    switch (k) {
        case JumpCyclicPatchField::Kind::fixedJump:
            return "fixedJump";
        case JumpCyclicPatchField::Kind::uniformJump:
            return "uniformJump";
        case JumpCyclicPatchField::Kind::fan:
            return "fan";
        case JumpCyclicPatchField::Kind::porousBafflePressure:
            return "porousBafflePressure";
        case JumpCyclicPatchField::Kind::energyJump:
            return "energyJump";
        case JumpCyclicPatchField::Kind::fanPressureJump:
            return "fanPressureJump";
        case JumpCyclicPatchField::Kind::prghCyclicPressure:
            return "prghCyclicPressure";
    }
    return "";
}

template <class V>
std::vector<V> deviceRange(const V* p, label n) {
    std::vector<V> h(static_cast<std::size_t>(n));
    if (n > 0) mem::copyBackendToHost(h.data(), p, sizeof(V) * static_cast<std::size_t>(n));
    return h;
}

void markTreeUsed(const io::Entry& e) {
    e.markUsed();
    if (e.isDict())
        for (const io::Entry* c : e.dict().entries()) markTreeUsed(*c);
}

}  // namespace

JumpCyclicPatchField::JumpCyclicPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<scalar>& spec,
                                           Kind kind, bool ami)
    : CoupledPatchField<scalar>(ctx, patchi, std::string(kindName(kind)) + (ami ? "AMI" : "")), kind_(kind), ami_(ami) {
    const Patch& p = ctx.patches()[patchi];
    fieldName_ = spec.fieldName;
    const std::string tname = std::string(kindName(kind)) + (ami ? "AMI" : "");
    const std::string where = "patch " + p.name + " (" + tname + ")";
    const char* need = ami ? "cyclicAMI" : "cyclic";
    if (p.type != need) {
        io::refuse("jumpCyclic", where + ": this condition needs a " + need + " patch, not " + p.type);
    }
    if (parallel::active()) {
        io::refuse("parallel",
                   where + ": jump cyclics are not supported in decomposed runs yet; run the case serially");
    }
    const auto& patches = ctx.patches();
    for (label i = 0; i < static_cast<label>(patches.size()); ++i) {
        if (patches[i].name == p.coupling.neighbourPatch) nbrPatch_ = i;
    }
    if (nbrPatch_ < 0)
        throw std::runtime_error(where + ": neighbour patch " + p.coupling.neighbourPatch + " not found");
    if (!ami && ctx.patches()[nbrPatch_].size != p.size)
        throw std::runtime_error(where + ": the cyclic halves differ in size");
    // A scalar needs no transform: rotational pairs are fine.
    owner_ = patchi < nbrPatch_;
    nbrSize_ = ctx.patches()[nbrPatch_].size;
    nbrCstart_ = nbrSize_ > 0 ? ctx.mesh().coupledFace(nbrPatch_, 0) : 0;
    fillArray(jump_, size_, scalar(0));
    fillArray(jumpNbr_, nbrSize_, scalar(0));
    if (ami && owner_ && nbrSize_ > 0) {
        // The neighbour faces' ghost donors carry the owner faces they
        // interpolate (polyMesh face; -1 below lowWeightCorrection, where
        // OpenFOAM's interpolate gives the default, zero).
        const FvMesh& mesh = ctx.mesh();
        const Couplings& cp = mesh.couplings();
        const label polyStart = size_ > 0 ? mesh.polyFaces()[static_cast<std::size_t>(mesh.coupledFace(patchi, 0))] : 0;
        const label g0 = cp.patchGhostStart.at(static_cast<std::size_t>(nbrPatch_));
        nbrOffsets_.assign(1, 0);
        for (label k = 0; k < nbrSize_; ++k) {
            const label g = g0 + k;
            for (label d = cp.donorOffsets[g]; d < cp.donorOffsets[g + 1]; ++d) {
                const label f = cp.donorFaces[d];
                if (f < 0) continue;
                const label i = f - polyStart;
                if (i < 0 || i >= size_) throw std::runtime_error(where + ": AMI donor outside the owner patch");
                nbrFaces_.push_back(i);
                nbrWeights_.push_back(cp.donorWeights[d]);
            }
            nbrOffsets_.push_back(static_cast<label>(nbrFaces_.size()));
        }
    }
    if (kind == Kind::energyJump) return;  // set by the thermo
    if (!spec.dict) throw std::runtime_error(where + " needs its dictionary entries");
    const io::Dictionary& d = *spec.dict;
    if (d.found("patchType")) d.lookupStream("patchType");
    if (d.found("value")) d.lookupStream("value");
    switch (kind) {
        case Kind::fixedJump:
            // Only the owner reads its jump (OpenFOAM).
            if (owner_) {
                std::vector<scalar> j = readPatchValues<scalar>(d, "jump", size_);
                if (j.size() == 1) j.assign(static_cast<std::size_t>(size_), j[0]);
                jump_.assign(j);
                updateNeighbourJump();
            } else if (d.found("jump")) {
                d.lookupStream("jump");
            }
            break;
        case Kind::uniformJump:
        case Kind::fan:
            if (d.found("jump")) d.lookupStream("jump");  // written by OpenFOAM, not read
            if (owner_) table_ = Function1<scalar>::New("jumpTable", d);
            if (kind == Kind::fan) {
                phiName_ = d.getOrDefault<std::string>("phi", "phi");
                rhoName_ = d.getOrDefault<std::string>("rho", "rho");
                uniformJump_ = d.getOrDefault<bool>("uniformJump", false);
                nonDimensional_ = d.getOrDefault<bool>("nonDimensional", false);
                if (nonDimensional_) {
                    rpm_ = d.get<double>("rpm");
                    dm_ = d.get<double>("dm");
                }
            }
            break;
        case Kind::fanPressureJump:
            if (d.found("jump")) d.lookupStream("jump");
            if (owner_) {
                phiName_ = d.getOrDefault<std::string>("phi", "phi");
                rhoName_ = d.getOrDefault<std::string>("rho", "rho");
                // jumpTable is the backwards-compatible form, used only
                // without a fanCurve.
                fanCurve_ = d.found("fanCurve") || !d.found("jumpTable");
                table_ = Function1<scalar>::New(fanCurve_ ? "fanCurve" : "jumpTable", d);
            } else {
                // The neighbour side reads none of the owner's settings.
                for (const char* k : {"phi", "rho", "fanCurve", "jumpTable"})
                    if (const io::Entry* e = d.findEntry(k)) markTreeUsed(*e);
            }
            reverse_ = d.getOrDefault<bool>("reverse", false);
            break;
        case Kind::porousBafflePressure:
            if (d.found("jump")) d.lookupStream("jump");
            phiName_ = d.getOrDefault<std::string>("phi", "phi");
            rhoName_ = d.getOrDefault<std::string>("rho", "rho");
            D_ = Function1<scalar>::New("D", d);
            I_ = Function1<scalar>::New("I", d);
            length_ = d.get<double>("length");
            uniformJump_ = d.getOrDefault<bool>("uniformJump", false);
            break;
        case Kind::prghCyclicPressure: {
            // Only the owner reads rho and rhoInf; each side may carry the
            // jump it last had (a restart), the owner's held as the ghost
            // shift -jump.
            if (owner_) {
                rhoName_ = d.getOrDefault<std::string>("rho", "rho");
                rhoInf_ = d.get<double>("rhoInf");
            }
            std::vector<scalar> j(static_cast<std::size_t>(size_), scalar(0));
            if (d.found("jump")) {
                j = readPatchValues<scalar>(d, "jump", size_);
                if (j.size() == 1) j.assign(static_cast<std::size_t>(size_), j[0]);
            }
            if (owner_) {
                for (scalar& x : j) x = -x;
                jump_.assign(j);
            } else {
                fileJump_ = std::move(j);
            }
            break;
        }
        case Kind::energyJump:
            break;
    }
}

void JumpCyclicPatchField::adoptNeighbourJump(const JumpCyclicPatchField& nbr) {
    if (!owner_ || kind_ != Kind::prghCyclicPressure || nbr.fileJump_.empty()) return;
    jumpNbr_.assign(nbr.fileJump_);
}

void JumpCyclicPatchField::updatePrghJump() {
    // The fields of the pressure solution exist while the p_rgh equation is
    // built; elsewhere the jump stays as last computed.
    const FieldRegistry& reg = ctx_.registry();
    const SurfaceField<scalar>* phiHbyA = reg.surfaceScalar("phiHbyA");
    const SurfaceField<scalar>* rAUf = reg.surfaceScalar("rAUf");
    const SurfaceField<scalar>* ghf = reg.surfaceScalar("ghf");
    if (!phiHbyA || !rAUf || !ghf) return;
    const VolField<scalar>* rho = reg.scalarField(rhoName_);
    if (!rho) {
        throw std::runtime_error("patch " + ctx_.patches()[patchi_].name + " (prghCyclicPressure): field '" + rhoName_ +
                                 "' is not available");
    }
    if (size_ == 0) return;
    // OpenFOAM's snGrad scheme delta coefficients: nonOrthDeltaCoeffs
    // except for `orthogonal`.
    bool orthogonal = false;
    if (const FvSchemes* sc = reg.schemes()) orthogonal = sc->snGrad(fieldName_).kind == SnGradScheme::Kind::orthogonal;
    const FvMeshView m = ctx_.mesh().view();
    const label cs = coupledStart(), ncs = nbrCstart_;
    const label b0 = bstart_, nb0 = rho->patchField(nbrPatch_).boundaryStart();
    const auto get = [](const scalar* p, label s, label n) { return deviceRange(p + s, n); };
    const std::vector<scalar> ph0 = get(phiHbyA->values().data(), cs, size_),
                              ph1 = get(phiHbyA->values().data(), ncs, size_),
                              ra0 = get(rAUf->values().data(), cs, size_), ra1 = get(rAUf->values().data(), ncs, size_),
                              g0 = get(ghf->values().data(), cs, size_), g1 = get(ghf->values().data(), ncs, size_),
                              a0 = get(m.magSf, cs, size_), a1 = get(m.magSf, ncs, size_),
                              w0 = get(m.weights, cs, size_), w1 = get(m.weights, ncs, size_),
                              d0 = get(orthogonal ? m.deltaCoeffs : m.nonOrthDeltaCoeffs, cs, size_),
                              d1 = get(orthogonal ? m.deltaCoeffs : m.nonOrthDeltaCoeffs, ncs, size_),
                              r0 = get(rho->boundary().data(), b0, size_), r1 = get(rho->boundary().data(), nb0, size_);
    std::vector<scalar> j0(static_cast<std::size_t>(size_)), j1(static_cast<std::size_t>(size_));
    const scalar rInf = static_cast<scalar>(rhoInf_);
    for (std::size_t i = 0; i < j0.size(); ++i) {
        const scalar u = ph0[i] / ra0[i] / a0[i] + ph1[i] / ra1[i] / a1[i];
        // Ghost shifts: the owner side holds -jump.
        j0[i] = -((r0[i] - rInf) * (g1[i] - g0[i]) + u * w0[i] / d0[i]);
        j1[i] = (r1[i] - rInf) * (g0[i] - g1[i]) + u * w1[i] / d1[i];
    }
    jump_.assign(j0);
    jumpNbr_.assign(j1);
}

std::vector<double> JumpCyclicPatchField::faceVelocity(const PatchUpdateArgs&, bool& massFlux) const {
    const SurfaceField<scalar>* phi = ctx_.registry().surfaceScalar(phiName_);
    if (!phi) {
        throw std::runtime_error("patch " + ctx_.patches()[patchi_].name + " (" + type() + "): flux field '" +
                                 phiName_ + "' is not available");
    }
    const label cs = coupledStart();
    const std::vector<scalar> f = deviceRange(phi->values().data() + cs, size_);
    const std::vector<scalar> a = deviceRange(ctx_.mesh().view().magSf + cs, size_);
    std::vector<double> un(static_cast<std::size_t>(size_));
    for (std::size_t i = 0; i < un.size(); ++i) un[i] = static_cast<double>(f[i] / a[i]);
    massFlux = ctx_.registry().massFlux(phiName_);
    return un;
}

void JumpCyclicPatchField::setJump(const std::vector<double>& j) {
    std::vector<scalar> s(j.size());
    for (std::size_t i = 0; i < j.size(); ++i) s[i] = static_cast<scalar>(j[i]);
    jump_.assign(s);
    updateNeighbourJump();
}

void JumpCyclicPatchField::updateNeighbourJump() {
    if (!owner_) return;
    if (!ami_) return;  // a cyclic's neighbour faces take jump_ itself
    const std::vector<scalar> j = deviceRange(jump_.data(), size_);
    std::vector<scalar> jn(static_cast<std::size_t>(nbrSize_), scalar(0));
    for (label k = 0; k < nbrSize_; ++k) {
        scalar v = 0;
        for (label d = nbrOffsets_[k]; d < nbrOffsets_[k + 1]; ++d) v += nbrWeights_[d] * j[nbrFaces_[d]];
        jn[static_cast<std::size_t>(k)] = v;
    }
    jumpNbr_.assign(jn);
}

void JumpCyclicPatchField::updateCoeffs(const PatchUpdateArgs& args) {
    if (size_ == 0 || !owner_) return;
    const double pi = 3.14159265358979323846;
    switch (kind_) {
        case Kind::fixedJump:
        case Kind::energyJump:
            return;
        case Kind::prghCyclicPressure:
            updatePrghJump();
            return;
        case Kind::uniformJump:
            fillArray(jump_, size_, table_->value(ctx_.registry().time()));
            updateNeighbourJump();
            return;
        case Kind::fan: {
            bool mass = false;
            std::vector<double> un = faceVelocity(args, mass);
            for (double& u : un) u = std::max(u, 0.0);
            if (uniformJump_) {
                const label cs = coupledStart();
                const std::vector<scalar> a = deviceRange(ctx_.mesh().view().magSf + cs, size_);
                double area = 0, s = 0;
                for (std::size_t i = 0; i < un.size(); ++i) area += a[i];
                for (std::size_t i = 0; i < un.size(); ++i) s += un[i] * a[i];
                double u = s / area;
                if (nonDimensional_) u = 120.0 * u / (pi * pi * pi) / dm_ / rpm_;
                for (double& x : un) x = u;
            }
            if (mass) {
                const std::vector<scalar> rho = deviceRange(patchValues(rhoName_), size_);
                for (std::size_t i = 0; i < un.size(); ++i) un[i] /= rho[i];
            }
            std::vector<double> j(un.size());
            for (std::size_t i = 0; i < un.size(); ++i) {
                j[i] = table_->value(un[i]);
                if (nonDimensional_) j[i] = j[i] * (pi * pi * pi * pi) * (dm_ * rpm_) * (dm_ * rpm_) / 1800.0;
            }
            setJump(j);
            return;
        }
        case Kind::fanPressureJump: {
            bool mass = false;
            std::vector<double> un = faceVelocity(args, mass);
            const double sign = reverse_ ? -1 : 1;
            std::vector<double> rho;
            if (mass) {
                const std::vector<scalar> r = deviceRange(patchValues(rhoName_), size_);
                rho.assign(r.begin(), r.end());
            }
            std::vector<double> j(un.size());
            if (fanCurve_) {
                // The total volumetric flow rate through the patch.
                const label cs = coupledStart();
                const std::vector<scalar> a = deviceRange(ctx_.mesh().view().magSf + cs, size_);
                double q = 0;
                for (std::size_t i = 0; i < un.size(); ++i) q += un[i] * a[i] / (mass ? rho[i] : 1.0);
                const double v = sign * std::max(static_cast<double>(table_->value(std::max(sign * q, 0.0))), 0.0);
                j.assign(un.size(), v);
            } else {
                for (std::size_t i = 0; i < un.size(); ++i) {
                    double u = std::max(sign * un[i], 0.0);
                    if (mass) u /= rho[i];
                    j[i] = sign * std::max(static_cast<double>(table_->value(u)), 0.0);
                }
            }
            setJump(j);
            return;
        }
        case Kind::porousBafflePressure: {
            bool mass = false;
            std::vector<double> un = faceVelocity(args, mass);
            if (mass) {
                const std::vector<scalar> rho = deviceRange(patchValues(rhoName_), size_);
                for (std::size_t i = 0; i < un.size(); ++i) un[i] /= rho[i];
            }
            if (uniformJump_) {
                double s = 0;
                for (double u : un) s += u;
                const double avg = s / static_cast<double>(un.size());
                for (double& u : un) u = avg;
            }
            const FieldRegistry& reg = ctx_.registry();
            if (!reg.hasTurbulenceNu()) {
                throw std::runtime_error("patch " + ctx_.patches()[patchi_].name +
                                         " (porousBafflePressure): needs a momentum transport model");
            }
            std::vector<scalar> nu;
            if (const VolField<scalar>* nf = reg.turbulenceNuField())
                nu = deviceRange(nf->boundary().data() + bstart_, size_);
            const double t = reg.time();
            const double D = D_->value(t), I = I_->value(t);
            // A pressure in Pa (the solver registers the density): times rho.
            const VolField<scalar>* rhoF = reg.scalarField(rhoName_);
            std::vector<scalar> rho;
            if (rhoF) rho = deviceRange(rhoF->boundary().data() + bstart_, size_);
            std::vector<double> j(un.size());
            for (std::size_t i = 0; i < un.size(); ++i) {
                const double u = un[i], mag = std::abs(u);
                const double sgn = u >= 0 ? 1.0 : -1.0;
                const double nui = nu.empty() ? reg.turbulenceNu() : static_cast<double>(nu[i]);
                j[i] = -sgn * (D * nui + I * 0.5 * mag) * mag * length_;
                if (rhoF) j[i] *= rho[i];
            }
            setJump(j);
            return;
        }
    }
}

void JumpCyclicPatchField::applyToGhosts(scalar* internal) const {
    if (!owner_) return;
    const FvMeshView m = ctx_.mesh().view();
    const label cs = size_ > 0 ? coupledStart() : 0, ncs = nbrCstart_;
    const scalar* j = jump_.data();
    if (!perSide()) {
        if (size_ == 0) return;
        parallel_for(
            size_, VELA_LAMBDA(label i) {
                internal[m.neighbour[cs + i]] -= j[i];
                internal[m.neighbour[ncs + i]] += j[i];
            });
        return;
    }
    // AMI: each side's faces with their own jump.
    if (size_ > 0) parallel_for(size_, VELA_LAMBDA(label i) { internal[m.neighbour[cs + i]] -= j[i]; });
    const scalar* jn = jumpNbr_.data();
    if (nbrSize_ > 0) parallel_for(nbrSize_, VELA_LAMBDA(label k) { internal[m.neighbour[ncs + k]] += jn[k]; });
}

void JumpCyclicPatchField::addJumpSource(const linalg::LduMatrix& A, scalar* b, scalar* shift) const {
    if (!owner_) return;
    const FvMeshView m = ctx_.mesh().view();
    const label cs = size_ > 0 ? coupledStart() : 0, ncs = nbrCstart_;
    const scalar* j = jump_.data();
    // Coupled faces: the row of the patch cell (owner) holds the face's
    // upper coefficient (coefficient index = face index).
    const scalar* up = A.upper().data();
    if (perSide()) {
        // As the cyclic case, each side with its own jump.
        if (size_ > 0) {
            parallel_for(
                size_, VELA_LAMBDA(label i) {
                    const label f0 = cs + i;
                    const scalar a0 = up[f0] * j[i];
                    b[m.owner[f0]] += a0;
                    shift[m.owner[f0]] -= a0;
                });
        }
        const scalar* jn = jumpNbr_.data();
        if (nbrSize_ > 0) {
            parallel_for(
                nbrSize_, VELA_LAMBDA(label k) {
                    const label f1 = ncs + k;
                    const scalar a1 = up[f1] * jn[k];
                    b[m.owner[f1]] -= a1;
                    shift[m.owner[f1]] += a1;
                });
        }
        return;
    }
    if (size_ == 0) return;
    parallel_for(
        size_, VELA_LAMBDA(label i) {
            // Owner side: ghost = donor - jump; neighbour side: donor + jump.
            const label f0 = cs + i, f1 = ncs + i;
            const scalar a0 = up[f0] * j[i], a1 = up[f1] * j[i];
            b[m.owner[f0]] += a0;
            shift[m.owner[f0]] -= a0;
            b[m.owner[f1]] -= a1;
            shift[m.owner[f1]] += a1;
        });
}

// ======================================================= vector jump cyclics
namespace {
const char* vectorKindName(JumpCyclicVectorPatchField::Kind k) {
    switch (k) {
        case JumpCyclicVectorPatchField::Kind::fixedJump:
            return "fixedJump";
        case JumpCyclicVectorPatchField::Kind::uniformJump:
            return "uniformJump";
        case JumpCyclicVectorPatchField::Kind::swirlFan:
            return "swirlFanVelocity";
    }
    return "";
}
}  // namespace

JumpCyclicVectorPatchField::JumpCyclicVectorPatchField(const FvContext& ctx, label patchi,
                                                       const PatchFieldSpec<Vec3>& spec, Kind kind)
    : CoupledPatchField<Vec3>(ctx, patchi, vectorKindName(kind)), kind_(kind) {
    const Patch& p = ctx.patches()[patchi];
    const std::string where = "patch " + p.name + " (" + vectorKindName(kind) + ")";
    if (p.type != "cyclic")
        io::refuse("jumpCyclic", where + ": jump conditions are implemented on cyclic patches only, not " + p.type);
    if (parallel::active())
        io::refuse("parallel",
                   where + ": jump cyclics are not supported in decomposed runs yet; run the case serially");
    const auto& patches = ctx.patches();
    for (label i = 0; i < static_cast<label>(patches.size()); ++i)
        if (patches[i].name == p.coupling.neighbourPatch) nbrPatch_ = i;
    if (nbrPatch_ < 0)
        throw std::runtime_error(where + ": neighbour patch " + p.coupling.neighbourPatch + " not found");
    if (patches[nbrPatch_].size != p.size) throw std::runtime_error(where + ": the cyclic halves differ in size");
    if (p.coupling.transform == "rotational")
        io::refuse("cyclicRotational", where + ": jump conditions on rotational cyclics are not implemented");
    owner_ = patchi < nbrPatch_;
    nbrCstart_ = ctx.mesh().coupledFace(nbrPatch_, 0);
    fillArray(jump_, size_, Vec3{});
    if (!spec.dict) throw std::runtime_error(where + " needs its dictionary entries");
    const io::Dictionary& d = *spec.dict;
    if (d.found("patchType")) d.lookupStream("patchType");
    if (d.found("value")) d.lookupStream("value");
    if (kind == Kind::uniformJump) {
        if (d.found("jump")) d.lookupStream("jump");  // written by OpenFOAM, not read
        if (owner_) table_ = Function1<Vec3>::New("jumpTable", d);
        return;
    }
    // fixedJump (and swirlFanVelocity, a fixedJump): only the owner reads
    // its jump, which it must have.
    if (owner_) {
        std::vector<Vec3> j = readPatchValues<Vec3>(d, "jump", size_);
        if (j.size() == 1) j.assign(static_cast<std::size_t>(size_), j[0]);
        jump_.assign(j);
    } else if (d.found("jump")) {
        d.lookupStream("jump");
    }
    if (kind == Kind::swirlFan) {
        phiName_ = d.getOrDefault<std::string>("phi", "phi");
        pName_ = d.getOrDefault<std::string>("p", "p");
        rhoName_ = d.getOrDefault<std::string>("rho", "rho");
        if (d.found("origin")) {
            origin_ = d.get<Vec3>("origin");
        } else if (size_ > 0) {
            // The area-weighted patch centre.
            const label cs = coupledStart();
            const FvMeshView m = ctx.mesh().view();
            const std::vector<Vec3> cf = deviceRange(m.Cf + cs, size_);
            const std::vector<scalar> a = deviceRange(m.magSf + cs, size_);
            Vec3 s{};
            double area = 0;
            for (std::size_t i = 0; i < a.size(); ++i) {
                s = s + cf[i] * a[i];
                area += a[i];
            }
            origin_ = s / static_cast<scalar>(area);
        }
        if (owner_) rpm_ = Function1<scalar>::New("rpm", d);
        rEff_ = d.getOrDefault<double>("rEff", 0);
        fanEff_ = d.getOrDefault<double>("fanEff", 1);
        rInner_ = d.getOrDefault<double>("rInner", 0);
        rOuter_ = d.getOrDefault<double>("rOuter", 0);
        useRealRadius_ = d.getOrDefault<bool>("useRealRadius", false);
    }
}

void JumpCyclicVectorPatchField::updateCoeffs(const PatchUpdateArgs&) {
    if (size_ == 0 || !owner_) return;
    if (kind_ == Kind::uniformJump) {
        fillArray(jump_, size_, table_->value(ctx_.registry().time()));
    } else if (kind_ == Kind::swirlFan) {
        calcSwirlFanJump();
    }
}

void JumpCyclicVectorPatchField::calcSwirlFanJump() {
    const std::string where = "patch " + ctx_.patches()[patchi_].name + " (swirlFanVelocity)";
    const FieldRegistry& reg = ctx_.registry();
    const SurfaceField<scalar>* phi = reg.surfaceScalar(phiName_);
    const VolField<scalar>* p = reg.scalarField(pName_);
    // Before the solver has registered them (construction): keep the jump.
    if (!phi || !p) return;
    const double pi = 3.14159265358979323846;
    const double rpm = rpm_->value(reg.time());
    const double omega = rpm * pi / 30.0;
    const label nb0 = ctx_.patches()[nbrPatch_].start - ctx_.nInternalFaces();
    const std::vector<scalar> pOwn = deviceRange(p->boundary().data() + bstart_, size_);
    const std::vector<scalar> pNbr = deviceRange(p->boundary().data() + nb0, size_);
    std::vector<double> dp(static_cast<std::size_t>(size_));
    for (std::size_t i = 0; i < dp.size(); ++i) dp[i] = std::abs(static_cast<double>(pOwn[i] - pNbr[i]));
    if (reg.massFlux(phiName_)) {
        const VolField<scalar>* rho = reg.scalarField(rhoName_);
        if (!rho) throw std::runtime_error(where + ": no density field " + rhoName_);
        const std::vector<scalar> r = deviceRange(rho->boundary().data() + bstart_, size_);
        for (std::size_t i = 0; i < dp.size(); ++i) dp[i] /= r[i];
    }
    const label cs = coupledStart();
    const FvMeshView m = ctx_.mesh().view();
    const std::vector<Vec3> cf = deviceRange(m.Cf + cs, size_);
    const std::vector<Vec3> sf = deviceRange(m.Sf + cs, size_);
    const std::vector<scalar> a = deviceRange(m.magSf + cs, size_);
    // The axis: the area-weighted mean of the face normals.
    Vec3 ns{};
    double area = 0;
    for (std::size_t i = 0; i < a.size(); ++i) {
        ns = ns + (sf[i] / a[i]) * a[i];
        area += a[i];
    }
    const Vec3 axisHat = ns / static_cast<scalar>(area);
    const scalar small = sizeof(scalar) == 4 ? scalar(1e-6) : scalar(1e-15);
    if (!useRealRadius_ && rEff_ <= 0)
        throw std::runtime_error(where + ": the effective radius rEff should be specified");
    std::vector<Vec3> j(static_cast<std::size_t>(size_));
    for (std::size_t i = 0; i < j.size(); ++i) {
        Vec3 t = cross(axisHat, cf[i] - origin_);
        t = t / (mag(t) + small);
        double u = 0;
        if (useRealRadius_) {
            const double r = mag(cf[i] - origin_);
            if (r > rInner_ && r < rOuter_) u = dp[i] / r / fanEff_ / omega;
        } else {
            u = dp[i] / rEff_ / fanEff_ / omega;
        }
        j[i] = t * static_cast<scalar>(u);
    }
    jump_.assign(j);
}

void JumpCyclicVectorPatchField::applyToGhosts(Vec3* internal) const {
    if (!owner_ || size_ == 0) return;
    const FvMeshView m = ctx_.mesh().view();
    const label cs = coupledStart(), ncs = nbrCstart_;
    const Vec3* j = jump_.data();
    parallel_for(
        size_, VELA_LAMBDA(label i) {
            internal[m.neighbour[cs + i]] = internal[m.neighbour[cs + i]] - j[i];
            internal[m.neighbour[ncs + i]] = internal[m.neighbour[ncs + i]] + j[i];
        });
}

void JumpCyclicVectorPatchField::addJumpSource(const linalg::LduMatrix& A, int cmpt, scalar* b) const {
    if (!owner_ || size_ == 0) return;
    const FvMeshView m = ctx_.mesh().view();
    const label cs = coupledStart(), ncs = nbrCstart_;
    const Vec3* j = jump_.data();
    const scalar* up = A.upper().data();
    parallel_for(
        size_, VELA_LAMBDA(label i) {
            const label f0 = cs + i, f1 = ncs + i;
            const scalar ji = FieldTraits<Vec3>::cmpt(j[i], cmpt);
            b[m.owner[f0]] += up[f0] * ji;
            b[m.owner[f1]] -= up[f1] * ji;
        });
}

template <class T>
std::vector<label> jumpCyclicOwners(const std::vector<std::unique_ptr<PatchField<T>>>& patches, bool validate) {
    std::vector<label> out;
    if constexpr (std::is_same_v<T, scalar>) {
        for (label i = 0; i < static_cast<label>(patches.size()); ++i) {
            const auto* j = dynamic_cast<const JumpCyclicPatchField*>(patches[i].get());
            if (!j) continue;
            const label n = j->neighbourPatch();
            const auto* o = dynamic_cast<const JumpCyclicPatchField*>(patches.at(n).get());
            if (validate && (!o || o->kind() != j->kind())) {
                throw std::runtime_error("patch " + j->context().patches()[i].name + ": " + j->type() +
                                         " needs the same condition on its neighbour patch " +
                                         j->context().patches()[n].name + " (found " + patches.at(n)->type() + ")");
            }
            if (validate && o && j->owner()) const_cast<JumpCyclicPatchField*>(j)->adoptNeighbourJump(*o);
            if (j->owner()) out.push_back(i);
        }
    } else if constexpr (std::is_same_v<T, Vec3>) {
        for (label i = 0; i < static_cast<label>(patches.size()); ++i) {
            const auto* j = dynamic_cast<const JumpCyclicVectorPatchField*>(patches[i].get());
            if (!j) continue;
            const label n = j->neighbourPatch();
            const auto* o = dynamic_cast<const JumpCyclicVectorPatchField*>(patches.at(n).get());
            if (validate && (!o || o->kind() != j->kind())) {
                throw std::runtime_error("patch " + j->context().patches()[i].name + ": " + j->type() +
                                         " needs the same condition on its neighbour patch " +
                                         j->context().patches()[n].name + " (found " + patches.at(n)->type() + ")");
            }
            if (j->owner()) out.push_back(i);
        }
    } else {
        // Jumps on other ranks are not implemented: the factory refuses them.
        (void)patches;
        (void)validate;
    }
    return out;
}

template std::vector<label> jumpCyclicOwners(const std::vector<std::unique_ptr<PatchField<scalar>>>&, bool);
template std::vector<label> jumpCyclicOwners(const std::vector<std::unique_ptr<PatchField<Vec3>>>&, bool);
template std::vector<label> jumpCyclicOwners(const std::vector<std::unique_ptr<PatchField<Tensor>>>&, bool);
template std::vector<label> jumpCyclicOwners(const std::vector<std::unique_ptr<PatchField<SymmTensor>>>&, bool);
template std::vector<label> jumpCyclicOwners(const std::vector<std::unique_ptr<PatchField<SymmTensorGrad>>>&, bool);

}  // namespace vela::fv
