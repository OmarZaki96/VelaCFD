// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/fv/jump_cyclic.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <type_traits>

#include "vela/core/exec.hpp"
#include "vela/core/fill.hpp"
#include "vela/core/memory.hpp"
#include "vela/fv/derived_patch_fields.hpp"
#include "vela/fv/fv_dicts.hpp"
#include "vela/fv/vol_field.hpp"
#include "vela/io/case.hpp"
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

// Groups faces fstart + i (i < n) by their owner cell: cells, CSR offsets
// and the face indices i in increasing order.
void groupByCell(const FvMesh& mesh, label fstart, label n, Array<label>& cells, Array<label>& off, Array<label>& idx) {
    std::vector<label> c, o{0}, ix;
    if (n > 0) {
        const std::vector<label> own = deviceRange(mesh.view().owner + fstart, n);
        std::vector<label> order(static_cast<std::size_t>(n));
        for (label i = 0; i < n; ++i) order[static_cast<std::size_t>(i)] = i;
        std::stable_sort(order.begin(), order.end(), [&](label a, label b) {
            return own[static_cast<std::size_t>(a)] < own[static_cast<std::size_t>(b)];
        });
        for (std::size_t k = 0; k < order.size(); ++k) {
            const label i = order[k];
            if (k == 0 || own[static_cast<std::size_t>(i)] != own[static_cast<std::size_t>(order[k - 1])]) {
                if (k > 0) o.push_back(static_cast<label>(ix.size()));
                c.push_back(own[static_cast<std::size_t>(i)]);
            }
            ix.push_back(i);
        }
        o.push_back(static_cast<label>(ix.size()));
    }
    cells.assign(c);
    off.assign(o);
    idx.assign(ix);
}

// b[c] += sign sum_f a_f j_f and shift[c] -= the same, per cell over its
// faces in order (faces fstart + idx).
void addGroupedJump(const Array<label>& cellsA, const Array<label>& offA, const Array<label>& idxA, label fstart,
                    const scalar* up, const scalar* j, scalar sign, scalar* b, scalar* shift) {
    const label* cells = cellsA.data();
    const label* off = offA.data();
    const label* idx = idxA.data();
    parallel_for(
        cellsA.size(), VELA_LAMBDA(label k) {
            const label c = cells[k];
            scalar s = b[c], t = shift[c];
            for (label q = off[k]; q < off[k + 1]; ++q) {
                const label i = idx[q];
                const scalar a = up[fstart + i] * j[i];
                if (sign > 0) {
                    s += a;
                    t -= a;
                } else {
                    s -= a;
                    t += a;
                }
            }
            b[c] = s;
            shift[c] = t;
        });
}

// b[c] += sign sum_f a_f j_f (component cmpt), per cell over its faces in
// order (faces fstart + idx).
void addGroupedJumpCmpt(const Array<label>& cellsA, const Array<label>& offA, const Array<label>& idxA, label fstart,
                        const scalar* up, const Vec3* j, int cmpt, scalar sign, scalar* b) {
    const label* cells = cellsA.data();
    const label* off = offA.data();
    const label* idx = idxA.data();
    parallel_for(
        cellsA.size(), VELA_LAMBDA(label k) {
            const label c = cells[k];
            scalar s = b[c];
            for (label q = off[k]; q < off[k + 1]; ++q) {
                const label i = idx[q];
                const scalar a = up[fstart + i] * FieldTraits<Vec3>::cmpt(j[i], cmpt);
                if (sign > 0)
                    s += a;
                else
                    s -= a;
            }
            b[c] = s;
        });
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
    // OpenFOAM 13's nonConformalCyclic: a cyclic of the stitched faces.
    const bool ncc = !ami && p.type == "nonConformalCyclic";
    if (p.type != need && !ncc) {
        io::refuse("jumpCyclic", where + ": this condition needs a " + need + " patch, not " + p.type);
    }
    const auto& patches = ctx.patches();
    for (label i = 0; i < static_cast<label>(patches.size()); ++i) {
        if (patches[i].name == p.coupling.neighbourPatch) nbrPatch_ = i;
    }
    // Decomposed runs: a cyclic whose two halves stay whole on their
    // processes (decomposePar keeps them as cyclics, empty elsewhere) runs
    // as in serial, with the patch sums taken over all processes; a cyclic
    // split into processorCyclic patches, or an AMI, is not supported.
    if (parallel::active()) {
        bool split = ami;
        for (const Patch& q : patches)
            if (q.type == "processorCyclic" &&
                (q.coupling.referPatch == p.name || q.coupling.referPatch == p.coupling.neighbourPatch))
                split = true;
        if (parallel::any(split))
            io::refuse("parallel", where +
                                       ": jump cyclics split across processors (processorCyclic) or on AMI patches "
                                       "are not supported in decomposed runs yet; keep the patch on one processor "
                                       "or run the case serially");
    }
    if (nbrPatch_ < 0)
        throw std::runtime_error(where + ": neighbour patch " + p.coupling.neighbourPatch + " not found");
    nFaces_ = ctx.mesh().writtenPatchSize(patchi);
    if (!ami && ctx.mesh().writtenPatchSize(nbrPatch_) != nFaces_)
        throw std::runtime_error(where + ": the cyclic halves differ in size");
    // A scalar needs no transform: rotational pairs are fine.
    owner_ = patchi < nbrPatch_;
    nbrSize_ = ctx.mesh().writtenPatchSize(nbrPatch_);
    nbrCstart_ = nbrSize_ > 0 ? ctx.mesh().coupledFace(nbrPatch_, 0) : 0;
    fillArray(jump_, nFaces_, scalar(0));
    if (owner_) {
        groupByCell(ctx.mesh(), nFaces_ > 0 ? ctx.mesh().coupledFace(patchi, 0) : 0, nFaces_, cellsA_, offA_, idxA_);
        groupByCell(ctx.mesh(), nbrCstart_, nbrSize_, cellsB_, offB_, idxB_);
    }
    fillArray(jumpNbr_, nbrSize_, scalar(0));
    if (ami && owner_ && nbrSize_ > 0) {
        // The neighbour faces' ghost donors carry the owner faces they
        // interpolate (polyMesh face; -1 below lowWeightCorrection, where
        // OpenFOAM's interpolate gives the default, zero).
        const FvMesh& mesh = ctx.mesh();
        const Couplings& cp = mesh.couplings();
        const label polyStart =
            nFaces_ > 0 ? mesh.polyFaces()[static_cast<std::size_t>(mesh.coupledFace(patchi, 0))] : 0;
        const label g0 = cp.patchGhostStart.at(static_cast<std::size_t>(nbrPatch_));
        nbrOffsets_.assign(1, 0);
        for (label k = 0; k < nbrSize_; ++k) {
            const label g = g0 + k;
            for (label d = cp.donorOffsets[g]; d < cp.donorOffsets[g + 1]; ++d) {
                const label f = cp.donorFaces[d];
                if (f < 0) continue;
                const label i = f - polyStart;
                if (i < 0 || i >= nFaces_) throw std::runtime_error(where + ": AMI donor outside the owner patch");
                nbrFaces_.push_back(i);
                nbrWeights_.push_back(cp.donorWeights[d]);
            }
            nbrOffsets_.push_back(static_cast<label>(nbrFaces_.size()));
        }
    }
    if (ncc && (kind == Kind::energyJump || kind == Kind::porousBafflePressure))
        io::refuse("jumpCyclic", where + ": not implemented on nonConformalCyclic patches");
    // OpenFOAM v2412 (not v1912 or OpenFOAM 13/14): every fixedJump reads
    // minJump (setJump clamps the jump to at least it) and relax (fan and
    // porousBafflePressure relax their jump towards the step's first one).
    const bool v2412 = io::v2412Dialect() && !io::foundationDialect();
    if (v2412 && spec.dict) {
        const io::Dictionary& d = *spec.dict;
        if (d.found("minJump")) {
            if (kind == Kind::energyJump)
                io::refuse("jumpCyclic", where + ": minJump on an energyJump is not supported");
            minJump_ = d.get<double>("minJump");
        }
        relax_ = d.getOrDefault<double>("relax", -1.0);
        if (owner_ && relax_ > 0 && d.found("jump0")) {
            std::vector<scalar> j0 = readPatchValues<scalar>(d, "jump0", nFaces_);
            if (j0.size() == 1) j0.assign(static_cast<std::size_t>(nFaces_), j0[0]);
            jump0_.assign(j0.begin(), j0.end());
        } else if (d.found("jump0")) {
            d.lookupStream("jump0");
        }
        if (jump0_.empty()) jump0_.assign(static_cast<std::size_t>(nFaces_), 0.0);
        relaxTime_ = ctx.registry().time();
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
                std::vector<scalar> j = readPatchValues<scalar>(d, "jump", nFaces_);
                if (j.size() == 1) j.assign(static_cast<std::size_t>(nFaces_), j[0]);
                jump_.assign(j);
                updateNeighbourJump();
            } else if (d.found("jump")) {
                d.lookupStream("jump");
            }
            break;
        case Kind::uniformJump:
        case Kind::fan:
            if (d.found("jump")) d.lookupStream("jump");  // written by OpenFOAM, not read
            if (owner_) {
                const Function1ArgumentUnit si(1);  // (of the velocity)
                table_ = Function1<scalar>::New("jumpTable", d);
            }
            if (kind == Kind::fan && v2412) {
                // OpenFOAM v2412: an operating mode, the old switches only
                // with mode velocity; rpm and dm are functions of time.
                phiName_ = d.getOrDefault<std::string>("phi", "phi");
                rhoName_ = d.getOrDefault<std::string>("rho", "rho");
                const std::string mode = d.getOrDefault<std::string>("mode", "velocity");
                if (mode == "velocity") fanMode_ = FanMode::velocity;
                else if (mode == "uniformVelocity") fanMode_ = FanMode::uniformVelocity;
                else if (mode == "volumeFlowRate") fanMode_ = FanMode::volumeFlowRate;
                else if (mode == "nonDimensional") fanMode_ = FanMode::nonDimensional;
                else
                    throw std::runtime_error(where + ": unknown mode " + mode +
                                             " (velocity, uniformVelocity, volumeFlowRate or nonDimensional)");
                if (fanMode_ == FanMode::velocity) {
                    if (d.getOrDefault<bool>("nonDimensional", false)) fanMode_ = FanMode::nonDimensional;
                    if (d.getOrDefault<bool>("uniformJump", false)) fanMode_ = FanMode::uniformVelocity;
                }
                if (fanMode_ == FanMode::nonDimensional) {
                    rpmFn_ = Function1<scalar>::New("rpm", d);
                    dmFn_ = Function1<scalar>::New("dm", d);
                }
            } else if (kind == Kind::fan) {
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
            // OpenFOAM 13/14 (fixedJump with jumpRequired): the owner reads
            // the jump it wrote, which the first step of a restart uses
            // until the fan curve updates it.
            if (owner_ && d.found("jump")) {
                std::vector<scalar> j = readPatchValues<scalar>(d, "jump", nFaces_);
                if (j.size() == 1) j.assign(static_cast<std::size_t>(nFaces_), j[0]);
                jump_.assign(j);
                updateNeighbourJump();
            } else if (d.found("jump")) {
                d.lookupStream("jump");
            }
            if (owner_) {
                phiName_ = d.getOrDefault<std::string>("phi", "phi");
                rhoName_ = d.getOrDefault<std::string>("rho", "rho");
                // jumpTable is the backwards-compatible form, used only
                // without a fanCurve.
                fanCurve_ = d.found("fanCurve") || !d.found("jumpTable");
                const Function1ArgumentUnit si(1);  // (of the flow rate)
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
    const std::vector<scalar> f = deviceRange(phi->values().data() + cs, nFaces_);
    const std::vector<scalar> a = deviceRange(ctx_.mesh().view().magSf + cs, nFaces_);
    std::vector<double> un(static_cast<std::size_t>(nFaces_));
    for (std::size_t i = 0; i < un.size(); ++i) un[i] = static_cast<double>(f[i] / a[i]);
    massFlux = ctx_.registry().massFlux(phiName_);
    if (massFlux && nFaces_ != size_)
        io::refuse("jumpCyclic", "patch " + ctx_.patches()[patchi_].name + " (" + type() +
                                     "): mass fluxes are not implemented on nonConformalCyclic patches");
    return un;
}

void JumpCyclicPatchField::setJump(const std::vector<double>& j, bool clamp) {
    std::vector<scalar> s(j.size());
    for (std::size_t i = 0; i < j.size(); ++i) s[i] = static_cast<scalar>(clamp ? std::max(j[i], minJump_) : j[i]);
    jump_.assign(s);
    updateNeighbourJump();
}

void JumpCyclicPatchField::updateV2412Fan(const PatchUpdateArgs& args) {
    // OpenFOAM v2412 fan: the face flow rate max(phi, 0) (over rho for a
    // mass flux), per face over the area (velocity), its area average
    // (uniformVelocity), its sum (volumeFlowRate), or the sum made
    // non-dimensional with rpm and dm (nonDimensional).
    const double pi = 3.14159265358979323846;
    bool mass = false;
    (void)faceVelocity(args, mass);  // (checks the flux and its kind)
    const label cs = coupledStart();
    const std::vector<scalar> a = deviceRange(ctx_.mesh().view().magSf + cs, nFaces_);
    const std::vector<scalar> f = deviceRange(ctx_.registry().surfaceScalar(phiName_)->values().data() + cs, nFaces_);
    std::vector<double> q(f.begin(), f.end());
    std::vector<scalar> rho;
    if (mass) rho = deviceRange(patchValues(rhoName_), size_);
    for (std::size_t i = 0; i < q.size(); ++i) {
        q[i] = std::max(q[i], 0.0);
        if (mass) q[i] /= rho[i];
    }
    std::vector<double> j(q.size());
    auto gsum = [](double v) { return parallel::active() ? static_cast<double>(parallel::sum(static_cast<scalar>(v))) : v; };
    switch (fanMode_) {
        case FanMode::velocity:
            for (std::size_t i = 0; i < q.size(); ++i) j[i] = table_->value(q[i] / a[i]);
            break;
        case FanMode::uniformVelocity: {
            double area = 0, s = 0;
            for (std::size_t i = 0; i < q.size(); ++i) area += a[i];
            for (std::size_t i = 0; i < q.size(); ++i) s += (q[i] / a[i]) * a[i];
            const double v = table_->value(gsum(s) / gsum(area));
            j.assign(q.size(), v);
            break;
        }
        case FanMode::volumeFlowRate: {
            double s = 0;
            for (double x : q) s += x;
            j.assign(q.size(), table_->value(gsum(s)));
            break;
        }
        case FanMode::nonDimensional: {
            double s = 0;
            for (double x : q) s += x;
            s = gsum(s);
            const double t = ctx_.registry().time();
            const double rpm = rpmFn_->value(t), dm = dmFn_->value(t);
            double den = std::pow(pi * dm, 3) * rpm;
            den = den >= 0 ? den + 1e-300 : den - 1e-300;  // (stabilise VSMALL)
            s *= 120.0 / den;
            const double pd = table_->value(s) * (pi * pi * pi * pi) * (dm * rpm) * (dm * rpm) / 1800.0;
            j.assign(q.size(), pd);
            break;
        }
        case FanMode::v1912:
            break;
    }
    setJump(j, !relaxJump(j));
}

bool JumpCyclicPatchField::relaxJump(std::vector<double>& j) {
    // OpenFOAM v2412 fixedJump::relax: after setJump (so j clamped first),
    // jump = lerp(jump0, jump, relax); jump0 takes the result at the first
    // relaxation of each time step.
    if (relax_ < 0) return false;
    for (double& x : j) x = std::max(x, minJump_);
    for (std::size_t i = 0; i < j.size(); ++i) j[i] = (1 - relax_) * jump0_[i] + relax_ * j[i];
    if (relaxTime_ != ctx_.registry().time()) {
        jump0_ = j;
        relaxTime_ = ctx_.registry().time();
    }
    return true;
}

namespace {
std::string listText(const std::vector<double>& v) {
    char buf[64];
    bool same = true;
    for (std::size_t k = 1; k < v.size(); ++k) same = same && v[k] == v[0];
    if (v.empty() || same) {
        std::snprintf(buf, sizeof(buf), "uniform %.17g", v.empty() ? 0.0 : v[0]);
        return buf;
    }
    std::string text = "nonuniform List<scalar> " + std::to_string(v.size()) + "(";
    for (std::size_t k = 0; k < v.size(); ++k) {
        std::snprintf(buf, sizeof(buf), k ? " %.17g" : "%.17g", v[k]);
        text += buf;
    }
    return text + ")";
}
}  // namespace

// OpenFOAM 13/14 fanPressureJump and OpenFOAM v2412 with relax: the owner's
// written state (jump, and jump0 with relax), which a restart reads back.
std::vector<std::pair<std::string, std::string>> JumpCyclicPatchField::relaxOrFanState() const {
    if (owner_ && kind_ == Kind::fanPressureJump) {
        const std::vector<scalar> j = deviceRange(jump_.data(), nFaces_);
        return {{"jump", listText(std::vector<double>(j.begin(), j.end()))}};
    }
    if (!owner_ || relax_ <= 0) return {};
    const std::vector<scalar> j = deviceRange(jump_.data(), nFaces_);
    return {{"jump", listText(std::vector<double>(j.begin(), j.end()))}, {"jump0", listText(jump0_)}};
}

void JumpCyclicPatchField::updateNeighbourJump() {
    if (!owner_) return;
    if (!ami_) return;  // a cyclic's neighbour faces take jump_ itself
    const std::vector<scalar> j = deviceRange(jump_.data(), nFaces_);
    std::vector<scalar> jn(static_cast<std::size_t>(nbrSize_), scalar(0));
    for (label k = 0; k < nbrSize_; ++k) {
        scalar v = 0;
        for (label d = nbrOffsets_[k]; d < nbrOffsets_[k + 1]; ++d) v += nbrWeights_[d] * j[nbrFaces_[d]];
        jn[static_cast<std::size_t>(k)] = v;
    }
    jumpNbr_.assign(jn);
}

void JumpCyclicPatchField::updateCoeffs(const PatchUpdateArgs& args) {
    // Decomposed runs: the processes without faces still take part in the
    // patch sums below.
    if (!owner_ || (nFaces_ == 0 && !parallel::active())) return;
    const double pi = 3.14159265358979323846;
    switch (kind_) {
        case Kind::fixedJump:
        case Kind::energyJump:
            return;
        case Kind::prghCyclicPressure:
            updatePrghJump();
            return;
        case Kind::uniformJump:
            fillArray(jump_, nFaces_, static_cast<scalar>(std::max(static_cast<double>(table_->value(ctx_.registry().time())), static_cast<double>(minJump_))));
            updateNeighbourJump();
            return;
        case Kind::fan: {
            if (fanMode_ != FanMode::v1912) {
                updateV2412Fan(args);
                return;
            }
            bool mass = false;
            std::vector<double> un = faceVelocity(args, mass);
            for (double& u : un) u = std::max(u, 0.0);
            if (uniformJump_) {
                const label cs = coupledStart();
                const std::vector<scalar> a = deviceRange(ctx_.mesh().view().magSf + cs, nFaces_);
                double area = 0, s = 0;
                for (std::size_t i = 0; i < un.size(); ++i) area += a[i];
                for (std::size_t i = 0; i < un.size(); ++i) s += un[i] * a[i];
                if (parallel::active()) {
                    area = parallel::sum(static_cast<scalar>(area));
                    s = parallel::sum(static_cast<scalar>(s));
                }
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
            setJump(j, !relaxJump(j));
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
                const std::vector<scalar> a = deviceRange(ctx_.mesh().view().magSf + cs, nFaces_);
                double q = 0;
                for (std::size_t i = 0; i < un.size(); ++i) q += un[i] * a[i] / (mass ? rho[i] : 1.0);
                if (parallel::active()) q = parallel::sum(static_cast<scalar>(q));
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
                double s = 0, n = static_cast<double>(un.size());
                for (double u : un) s += u;
                if (parallel::active()) {
                    s = parallel::sum(static_cast<scalar>(s));
                    n = static_cast<double>(parallel::sum(static_cast<long long>(un.size())));
                }
                const double avg = s / n;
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
                // (OpenFOAM v2412 clamps to minJump before and after the
                // density.)
                if (rhoF) j[i] = std::max(j[i], minJump_) * rho[i];
            }
            setJump(j, !relaxJump(j));
            return;
        }
    }
}

namespace {
bool writesOwnJump(JumpCyclicPatchField::Kind k, bool ami) {
    using K = JumpCyclicPatchField::Kind;
    return !ami && (k == K::fixedJump || k == K::uniformJump || k == K::fan || k == K::porousBafflePressure);
}
}  // namespace

std::vector<std::pair<std::string, std::string>> JumpCyclicPatchField::stateEntries() const {
    if (owner_ && (kind_ == Kind::fanPressureJump || relax_ > 0)) return relaxOrFanState();
    if (!owner_ || !writesOwnJump(kind_, ami_) || size_ == 0) return {};
    const std::vector<scalar> j = jump_.toHost();
    if (j.size() != static_cast<std::size_t>(size_)) return {};
    char buf[64];
    bool same = true;
    for (scalar v : j) same = same && v == j[0];
    std::string text;
    if (same) {
        std::snprintf(buf, sizeof(buf), "uniform %.17g", static_cast<double>(j[0]));
        text = buf;
    } else {
        text = "nonuniform List<scalar> " + std::to_string(j.size()) + "(";
        for (std::size_t k = 0; k < j.size(); ++k) {
            std::snprintf(buf, sizeof(buf), k ? " %.17g" : "%.17g", static_cast<double>(j[k]));
            text += buf;
        }
        text += ")";
    }
    return {{"jump", text}};
}

std::vector<std::string> JumpCyclicPatchField::droppedEntries() const {
    if (owner_ || !writesOwnJump(kind_, ami_)) return {};
    return {"jump"};
}

void JumpCyclicPatchField::applyToGhosts(scalar* internal) const {
    if (!owner_) return;
    const FvMeshView m = ctx_.mesh().view();
    const label cs = nFaces_ > 0 ? coupledStart() : 0, ncs = nbrCstart_;
    const scalar* j = jump_.data();
    if (!perSide()) {
        if (nFaces_ == 0) return;
        parallel_for(
            nFaces_, VELA_LAMBDA(label i) {
                internal[m.neighbour[cs + i]] -= j[i];
                internal[m.neighbour[ncs + i]] += j[i];
            });
        return;
    }
    // AMI: each side's faces with their own jump.
    if (nFaces_ > 0) parallel_for(nFaces_, VELA_LAMBDA(label i) { internal[m.neighbour[cs + i]] -= j[i]; });
    const scalar* jn = jumpNbr_.data();
    if (nbrSize_ > 0) parallel_for(nbrSize_, VELA_LAMBDA(label k) { internal[m.neighbour[ncs + k]] += jn[k]; });
}

void JumpCyclicPatchField::addJumpSource(const linalg::LduMatrix& A, scalar* b, scalar* shift) const {
    if (!owner_) return;
    // Coupled faces: the row of the patch cell (owner) holds the face's
    // upper coefficient (coefficient index = face index). Owner side:
    // ghost = donor - jump; neighbour side: donor + jump (AMI: each side
    // with its own jump).
    const scalar* up = A.upper().data();
    const label cs = nFaces_ > 0 ? coupledStart() : 0;
    if (nFaces_ > 0) addGroupedJump(cellsA_, offA_, idxA_, cs, up, jump_.data(), scalar(1), b, shift);
    if (nbrSize_ > 0)
        addGroupedJump(cellsB_, offB_, idxB_, nbrCstart_, up, perSide() ? jumpNbr_.data() : jump_.data(), scalar(-1), b,
                       shift);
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
    if (owner_ && size_ > 0) {
        groupByCell(ctx.mesh(), ctx.mesh().coupledFace(patchi, 0), size_, cellsA_, offA_, idxA_);
        groupByCell(ctx.mesh(), nbrCstart_, size_, cellsB_, offB_, idxB_);
    }
    fillArray(jump_, size_, Vec3{});
    if (!spec.dict) throw std::runtime_error(where + " needs its dictionary entries");
    const io::Dictionary& d = *spec.dict;
    if (io::v2412Dialect() && !io::foundationDialect()) {
        // OpenFOAM v2412's fixedJump keys; no vector jump condition relaxes.
        if (d.found("minJump"))
            io::refuse("jumpCyclic", where + ": minJump on a vector jump condition is not supported");
        for (const char* k : {"relax", "jump0"})
            if (d.found(k)) d.lookupStream(k);
    }
    if (d.found("patchType")) d.lookupStream("patchType");
    if (d.found("value")) d.lookupStream("value");
    if (kind == Kind::uniformJump) {
        if (d.found("jump")) d.lookupStream("jump");  // written by OpenFOAM, not read
        if (owner_) {
            const Function1ArgumentUnit si(1);  // (of the velocity)
            table_ = Function1<Vec3>::New("jumpTable", d);
        }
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
    // Grouped by cell: a cell with several jump faces must not have them
    // add to its row at the same time.
    const scalar* up = A.upper().data();
    addGroupedJumpCmpt(cellsA_, offA_, idxA_, coupledStart(), up, jump_.data(), cmpt, 1, b);
    addGroupedJumpCmpt(cellsB_, offB_, idxB_, nbrCstart_, up, jump_.data(), cmpt, -1, b);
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

namespace {
const JumpCyclicPatchField* scalarJumpPatch(const PatchField<scalar>& pf) {
    const auto* jp = dynamic_cast<const JumpCyclicPatchField*>(&pf);
    return jp && !jp->perSide() && jp->size() > 0 ? jp : nullptr;
}
}  // namespace

std::vector<scalar> saveJumpCyclicValues(const VolField<scalar>& f) {
    std::vector<scalar> out;
    const std::vector<scalar> b = f.boundary().toHost();
    for (label i = 0; i < f.nPatches(); ++i) {
        const JumpCyclicPatchField* jp = scalarJumpPatch(f.patchField(i));
        if (!jp) continue;
        out.insert(out.end(), b.begin() + jp->boundaryStart(), b.begin() + jp->boundaryStart() + jp->size());
    }
    return out;
}

void restoreJumpCyclicValues(VolField<scalar>& f, const std::vector<scalar>& saved, bool plain) {
    if (saved.empty()) return;
    if (plain) {
        const FvMeshView m = f.context().mesh().view();
        scalar* bd = f.boundary().data();
        for (label i = 0; i < f.nPatches(); ++i) {
            const JumpCyclicPatchField* jp = scalarJumpPatch(f.patchField(i));
            if (!jp) continue;
            // Seen from the owner the neighbour value was psi_nbr - jump,
            // from the other side psi_nbr + jump (jump: the owner's).
            const auto& own =
                jp->owner() ? *jp : static_cast<const JumpCyclicPatchField&>(f.patchField(jp->neighbourPatch()));
            const scalar* jd = own.jump().data();
            const scalar sign = jp->owner() ? 1 : -1;
            const label bs = jp->boundaryStart(), cs = jp->coupledStart();
            parallel_for(
                jp->size(), VELA_LAMBDA(label q) { bd[bs + q] += (scalar(1) - m.weights[cs + q]) * sign * jd[q]; });
        }
        return;
    }
    std::vector<scalar> b = f.boundary().toHost();
    std::size_t k = 0;
    for (label i = 0; i < f.nPatches(); ++i) {
        const JumpCyclicPatchField* jp = scalarJumpPatch(f.patchField(i));
        if (!jp) continue;
        for (label q = 0; q < jp->size(); ++q)
            b[static_cast<std::size_t>(jp->boundaryStart() + q)] = saved[k + static_cast<std::size_t>(q)];
        k += static_cast<std::size_t>(jp->size());
    }
    f.boundary().assign(b);
}
template std::vector<label> jumpCyclicOwners(const std::vector<std::unique_ptr<PatchField<Tensor>>>&, bool);
template std::vector<label> jumpCyclicOwners(const std::vector<std::unique_ptr<PatchField<SymmTensor>>>&, bool);
template std::vector<label> jumpCyclicOwners(const std::vector<std::unique_ptr<PatchField<SymmTensorGrad>>>&, bool);

}  // namespace vela::fv
