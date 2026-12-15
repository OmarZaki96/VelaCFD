// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
// externalCoupled in single-region solvers (see types.hpp).
#include <algorithm>
#include <stdexcept>
#include <vector>

#include "types.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/patch_fields.hpp"
#include "vela/fv/vol_field.hpp"
#include "vela/io/case.hpp"
#include "vela/thermo/fluid_thermo.hpp"

namespace vela::functionObjects {

namespace {

// alphaEff snGrad(he) on one patch, v1912's turbulence alphaEff(patch)*
// he.snGrad(): a mixed energy condition (mixedEnergy) from its coefficients
// with the current cell values (its value may have been evaluated with
// older ones), a gradient one from its gradient, others from the value.
void heatFluxPatch(const fv::FvView v, label start, label b0, label n, int mode, const scalar* heI, const scalar* heB,
                   const scalar* rv, const scalar* rg, const scalar* vf, const scalar* alphaEffB, scalar* out) {
    parallel_for(
        n, VELA_LAMBDA(label k) {
            const label f = start + k;
            const label b = b0 + k;
            const scalar hc = heI[v.m.owner[f]];
            const scalar dc = v.m.deltaCoeffs[f];
            const scalar sg = mode == 1   ? vf[k] * (rv[k] - hc) * dc + (1 - vf[k]) * rg[k]
                              : mode == 2 ? rg[k]
                                          : (heB[b] - hc) * dc;
            out[k] = alphaEffB[b] * sg;
        });
}

}  // namespace

ExternalCoupledFunctionObject::ExternalCoupledFunctionObject(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    solvers::ExternalCoupled::RegionAccess a;
    a.name = "region0";
    a.ctx = &host.context();
    a.polyMeshDir = host.caseRef().meshDir();
    a.owner = &host_;
    a.field = [](void* owner, const std::string& n) -> fv::volScalarField* {
        // The solver's own field: the coupling sets its boundary
        // coefficients, as OpenFOAM's function object does through the
        // registry.
        return const_cast<fv::volScalarField*>(static_cast<Host*>(owner)->findScalarField(n));
    };
    if (host.thermo()) {
        a.heatFlux = [](void* owner, label patchi, std::vector<scalar>& q) {
            Host& h = *static_cast<Host*>(owner);
            const fv::FvContext& ctx = h.context();
            const Patch& p = ctx.patches()[static_cast<std::size_t>(patchi)];
            const thermo::FluidThermo& th = *h.thermo();
            const fv::volScalarField* alphat = h.findScalarField("alphat");
            const fv::volScalarField alphaEff = alphat ? th.alphaEff(*alphat) : th.alphahe();
            Array<scalar> out(p.size);
            const label nInt = ctx.nInternalFaces();
            const fv::PatchField<scalar>& hp = th.he().patchField(patchi);
            const auto* mp = dynamic_cast<const fv::MixedPatchField<scalar>*>(&hp);
            using K = fv::MixedPatchField<scalar>::Kind;
            const int mode = !mp ? 0 : mp->kind() == K::mixed ? 1 : mp->kind() == K::fixedGradient ? 2 : 0;
            heatFluxPatch(ctx.view(), p.start, p.start - nInt, p.size, mode, th.he().internal().data(),
                          th.he().boundary().data(), mode ? mp->refValue().data() : nullptr,
                          mode ? mp->refGrad().data() : nullptr, mode ? mp->valueFraction().data() : nullptr,
                          alphaEff.boundary().data(), out.data());
            q = out.toHost();
        };
    }
    coupled_ = std::make_unique<solvers::ExternalCoupled>(
        host.caseRef(), name_, dict, std::vector<solvers::ExternalCoupled::RegionAccess>{a}, host.log(),
        std::max(1, host.caseRef().control().writePrecision), true);
}

ExternalCoupledFunctionObject::~ExternalCoupledFunctionObject() = default;

void ExternalCoupledFunctionObject::execute() {
    coupled_->execute();
    using S = solvers::ExternalCoupled::Stop;
    switch (coupled_->stopRequest()) {
        case S::writeNow:
            host_.requestStop(Host::StopAt::writeNow);
            break;
        case S::noWriteNow:
            host_.requestStop(Host::StopAt::noWriteNow);
            break;
        case S::nextWrite:
            host_.requestStop(Host::StopAt::nextWrite);
            break;
        case S::none:
            break;
    }
}

void ExternalCoupledFunctionObject::end() { coupled_->end(); }

}  // namespace vela::functionObjects
