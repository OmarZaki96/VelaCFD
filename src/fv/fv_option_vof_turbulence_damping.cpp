// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM 13's VoFTurbulenceDamping fvModel (incompressibleVoF; translated
// to type foundationVoFTurbulenceDamping): turbulence damping at the
// interface (Egorov's model), an explicit source in the epsilon or omega
// equation (whichever the turbulence model solves):
//   epsilon: A C2 nu2a k/delta^4,  omega: A beta nu2a/(betaStar^2 delta^4)
// with nu2a = alpha1 nu1^2 + alpha2 nu2^2 and A the interface fraction
// (OpenFOAM 13's twoPhaseMixture::interfaceFraction): with n the unit
// gradient of alpha1 in the cell and alpha1_f its linear face values,
//   A = 2 |sum_f |n.Sf| (alpha1_f - alpha1)| / sum_f |n.Sf|
// over the cell's faces (0 where the sum of |n.Sf| is below SMALL).
// compressibleVoF (OpenFOAM 13 compressible::VoFTurbulenceDamping) damps the
// density-weighted equations with alpha1 rho1 nu1^2 + alpha2 rho2 nu2^2 in
// place of nu2a, nu_i = mu_i/rho_i of the phases' thermo.

#include <memory>
#include <string>

#include "vela/core/exec.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"

namespace vela::fv {

// Public free function: it holds device lambdas. src[c] += V_c A_c s_c with
// s = coeff * nu2a (* k when k is given).
void addVoFTurbulenceDamping(fvScalarMatrix& eqn, const volScalarField& alpha1, const volScalarField* alpha2,
                             scalar nu1, scalar nu2, const scalar* k, scalar coeff, const SurfaceField<scalar>& alphaf,
                             const volVectorField& gradAlpha, const scalar* rho1, const scalar* rho2, const scalar* mu1,
                             const scalar* mu2) {
    const FvMeshView m = eqn.context().mesh().view();
    const label nc = m.nCells;
    const scalar* a1 = alpha1.internal().data();
    const scalar* a2 = alpha2 ? alpha2->internal().data() : nullptr;
    const scalar* af = alphaf.values().data();
    const Vec3* ga = gradAlpha.internal().data();
    scalar* src = eqn.source().data();
    // OpenFOAM SMALL for the scalar type.
    const scalar small = sizeof(scalar) == 4 ? scalar(1e-6) : scalar(1e-15);
    const scalar nu1s = nu1 * nu1, nu2s = nu2 * nu2;
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const Vec3 g = ga[c];
            const Vec3 n = g / (mag(g) + small);
            scalar A = 0, sumnSf = 0;
            for (label j = m.cellFaceOffsets[c]; j < m.cellFaceOffsets[c + 1]; ++j) {
                const label f = m.cellFaces[j];
                const scalar nSf = std::abs(dot(n, m.Sf[f]));
                A += nSf * (af[f] - a1[c]);
                sumnSf += nSf;
            }
            const scalar frac = sumnSf > small ? 2 * std::abs(A) / sumnSf : scalar(0);
            const scalar alpha2c = a2 ? a2[c] : 1 - a1[c];
            scalar nu2a = a1[c] * nu1s + alpha2c * nu2s;
            if (rho1) {
                const scalar n1 = mu1[c] / rho1[c], n2 = mu2[c] / rho2[c];
                nu2a = a1[c] * rho1[c] * (n1 * n1) + alpha2c * rho2[c] * (n2 * n2);
            }
            scalar s = frac * coeff * nu2a;
            if (k) s *= k[c];
            src[c] += m.V[c] * s;
        });
}

namespace {

class FoundationVoFTurbulenceDamping final : public FvOption {
public:
    FoundationVoFTurbulenceDamping(std::string name, std::string type, const io::Dictionary& dict,
                                   const OptionsHost& host)
        : FvOption(std::move(name), std::move(type), dict, host) {
        const io::Dictionary& c = coeffs();
        if (!c.getOrDefault<std::string>("phase", "").empty())
            io::refuse("fvModels", name_ +
                                       ": VoFTurbulenceDamping with a phase (per-phase turbulence) is not "
                                       "supported");
        delta_ = static_cast<scalar>(c.get<double>("delta"));
        C2_ = static_cast<scalar>(c.getOrDefault<double>("C2", 1.92));
        betaStar_ = static_cast<scalar>(c.getOrDefault<double>("betaStar", 0.09));
        beta_ = static_cast<scalar>(c.getOrDefault<double>("beta", 0.072));
        setFieldNames({"epsilon", "omega"});
    }

    // The incompressible VoF solvers pass the mixture density too; the
    // mixture says which form applies (phase densities: compressibleVoF).
    void addSup(fvScalarMatrix& eqn, label) override { add(eqn); }
    void addSup(const volScalarField& /*rho*/, fvScalarMatrix& eqn, label) override { add(eqn); }

private:
    void add(fvScalarMatrix& eqn) {
        const std::string& f = eqn.psi().name();
        // The solver sets vofMixture after creating its options.
        if (!host_.vofMixture)
            io::refuse("fvModels", name_ +
                                       ": VoFTurbulenceDamping is only supported in two-phase VoF solvers "
                                       "(incompressibleVoF)");
        const OptionsHost::VoFMixture mix = host_.vofMixture();
        if (!mix.alpha1) return;
        const scalar d4 = delta_ * delta_ * delta_ * delta_;
        const scalar* k = nullptr;
        scalar coeff = 0;
        if (f == "epsilon") {
            const volScalarField* kf = host_.ctx.registry().scalarField("k");
            if (!kf) io::refuse("fvModels", name_ + ": VoFTurbulenceDamping needs the k field");
            k = kf->internal().data();
            coeff = C2_ / d4;
        } else if (f == "omega") {
            coeff = beta_ / (betaStar_ * betaStar_ * d4);
        } else {
            return;
        }
        // interfaceFraction: fvc::interpolate(alpha1) (linear) and
        // fvc::grad(alpha1) with the case's grad(alpha1) scheme.
        const volScalarField& a1 = *mix.alpha1;
        const SurfaceField<scalar> af = fvc::interpolate(a1);
        const volVectorField ga =
            host_.schemes ? fvc::grad(a1, host_.schemes->grad("grad(" + a1.name() + ")")) : fvc::grad(a1);
        auto data = [](const volScalarField* f) { return f ? f->internal().data() : nullptr; };
        addVoFTurbulenceDamping(eqn, a1, mix.alpha2, mix.nu1, mix.nu2, k, coeff, af, ga, data(mix.rho1), data(mix.rho2),
                                data(mix.mu1), data(mix.mu2));
    }

    scalar delta_ = 0, C2_ = 1.92, betaStar_ = 0.09, beta_ = 0.072;
};

}  // namespace

std::unique_ptr<FvOption> makeVoFTurbulenceDampingOption(const std::string& name, const std::string& type,
                                                         const io::Dictionary& dict, const OptionsHost& host) {
    if (type != "foundationVoFTurbulenceDamping") return nullptr;
    return std::make_unique<FoundationVoFTurbulenceDamping>(name, type, dict, host);
}

}  // namespace vela::fv
