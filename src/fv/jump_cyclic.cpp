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
    }
    return "";
}

template <class V>
std::vector<V> deviceRange(const V* p, label n) {
    std::vector<V> h(static_cast<std::size_t>(n));
    if (n > 0) mem::copyBackendToHost(h.data(), p, sizeof(V) * static_cast<std::size_t>(n));
    return h;
}

}  // namespace

JumpCyclicPatchField::JumpCyclicPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<scalar>& spec,
                                           Kind kind)
    : CoupledPatchField<scalar>(ctx, patchi, kindName(kind)), kind_(kind) {
    const Patch& p = ctx.patches()[patchi];
    const std::string where = "patch " + p.name + " (" + kindName(kind) + ")";
    if (p.type != "cyclic") {
        io::refuse("jumpCyclic", where + ": jump conditions are implemented on cyclic patches only, not " + p.type);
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
    if (ctx.patches()[nbrPatch_].size != p.size) throw std::runtime_error(where + ": the cyclic halves differ in size");
    if (p.coupling.transform == "rotational")
        io::refuse("cyclicRotational", where + ": jump conditions on rotational cyclics are not implemented");
    owner_ = patchi < nbrPatch_;
    nbrCstart_ = ctx.mesh().coupledFace(nbrPatch_, 0);
    fillArray(jump_, size_, scalar(0));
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
        case Kind::porousBafflePressure:
            if (d.found("jump")) d.lookupStream("jump");
            phiName_ = d.getOrDefault<std::string>("phi", "phi");
            rhoName_ = d.getOrDefault<std::string>("rho", "rho");
            D_ = Function1<scalar>::New("D", d);
            I_ = Function1<scalar>::New("I", d);
            length_ = d.get<double>("length");
            uniformJump_ = d.getOrDefault<bool>("uniformJump", false);
            break;
    }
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
}

void JumpCyclicPatchField::updateCoeffs(const PatchUpdateArgs& args) {
    if (size_ == 0 || !owner_) return;
    const double pi = 3.14159265358979323846;
    switch (kind_) {
        case Kind::fixedJump:
            return;
        case Kind::uniformJump:
            fillArray(jump_, size_, table_->value(ctx_.registry().time()));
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
    if (!owner_ || size_ == 0) return;
    const FvMeshView m = ctx_.mesh().view();
    const label cs = coupledStart(), ncs = nbrCstart_;
    const scalar* j = jump_.data();
    parallel_for(
        size_, VELA_LAMBDA(label i) {
            internal[m.neighbour[cs + i]] -= j[i];
            internal[m.neighbour[ncs + i]] += j[i];
        });
}

void JumpCyclicPatchField::addJumpSource(const linalg::LduMatrix& A, scalar* b, scalar* shift) const {
    if (!owner_ || size_ == 0) return;
    const FvMeshView m = ctx_.mesh().view();
    const label cs = coupledStart(), ncs = nbrCstart_;
    const scalar* j = jump_.data();
    // Coupled faces: the row of the patch cell (owner) holds the face's
    // upper coefficient (coefficient index = face index).
    const scalar* up = A.upper().data();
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
            if (j->owner()) out.push_back(i);
        }
    } else {
        // Vector jumps are not implemented: the factory refuses them.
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
