// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/solvers/thermal_baffle.hpp"

#include <limits>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/fv/patch_fields.hpp"
#include "vela/io/notices.hpp"
#include "vela/mesh/fv_mesh.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::solvers {

namespace {

const char* const kType = "compressible::thermalBaffle1D<hConstSolidThermoPhysics>";

// Marks every entry of a dictionary (and its sub-dictionaries) as read.
void markAllUsed(const io::Dictionary& d) {
    for (const io::Entry* e : d.entries()) {
        e->markUsed();
        if (e->isDict()) markAllUsed(e->dict());
    }
}

// Mixed coefficients of one baffle side and its face temperatures:
// refValue = Tw(other side) + qs/(2 KDs), refGrad = 0,
// valueFraction = KDs/(KDs + kappaEff deltaCoeffs),
// Tw = vf refValue + (1 - vf) Tc.
void baffleSideKernel(label n, label start, const FvMeshView m, thermo::ThermoProperties tp, const scalar* pB,
                      const scalar* alphatB, const scalar* TC, scalar* TB, const label* nbrFace, const scalar* KDs,
                      const scalar* halfQs, scalar* refValue, scalar* refGrad, scalar* valueFraction) {
    parallel_for(
        n, VELA_LAMBDA(label k) {
            const label f = start + k;
            const label b = f - m.nInternalFaces;
            scalar kappa = tp.kappa(pB[b], TB[b]);
            if (alphatB) kappa += tp.Cp(pB[b], TB[b]) * alphatB[b];
            const scalar KDelta = kappa * m.deltaCoeffs[f];
            const scalar Tnbr = TB[nbrFace[k] - m.nInternalFaces];
            const scalar rv = Tnbr + halfQs[k];
            const scalar vf = KDs[k] / (KDs[k] + KDelta);
            refValue[k] = rv;
            refGrad[k] = scalar(0);
            valueFraction[k] = vf;
            TB[b] = vf * rv + (scalar(1) - vf) * TC[m.owner[f]];
        });
}

}  // namespace

bool ThermalBaffles1D::isBaffleType(const std::string& type) {
    return type.rfind("compressible::thermalBaffle1D", 0) == 0;
}

std::unique_ptr<ThermalBaffles1D> ThermalBaffles1D::New(const fv::FvContext& ctx, const io::Case& c,
                                                        thermo::FluidThermo& thermo, std::ostream& /*log*/) {
    const fv::volScalarField& T = thermo.T();
    for (label i = 0; i < T.nPatches(); ++i)
        if (isBaffleType(T.patchField(i).type())) return std::make_unique<ThermalBaffles1D>(ctx, c, thermo);
    return nullptr;
}

ThermalBaffles1D::ThermalBaffles1D(const fv::FvContext& ctx, const io::Case& c, thermo::FluidThermo& thermo)
    : ctx_(ctx), thermo_(thermo) {
    fv::volScalarField& T = thermo.T();
    const io::FieldData& Td = thermo.Tdata();
    const auto& patches = ctx.patches();
    const auto& extras = c.meshExtras().patches;
    if (parallel::active())
        io::refuse("parallel", "T: thermalBaffle1D is not supported in decomposed runs yet; run the case serially");
    const auto& Cf = ctx.mesh().hostGeometry().faceCentres;
    struct Read {
        std::vector<scalar> thickness, qs;
        scalar kappa = 0;
        bool hasSolid = false;
    };
    std::vector<Read> reads(static_cast<std::size_t>(T.nPatches()));
    for (label i = 0; i < T.nPatches(); ++i) {
        const std::string t = T.patchField(i).type();
        if (!isBaffleType(t)) continue;
        const std::string& pname = patches[static_cast<std::size_t>(i)].name;
        const std::string where = "T, patch " + pname + ": ";
        if (t != kType)
            io::refuse("thermalBaffle1D", where + t + " (thermalBaffle1D<hConstSolidThermoPhysics> is supported)");
        const io::Dictionary& d = Td.patches[static_cast<std::size_t>(i)].dict;
        for (const char* k : {"refValue", "refGradient", "valueFraction", "sampleMode", "sampleRegion", "samplePatch",
                              "coupleGroup", "qrPrevious", "qrRelaxation"})
            if (const io::Entry* e = d.findEntry(k)) e->markUsed();
        const std::string mode = d.getOrDefault<std::string>("sampleMode", "nearestPatchFace");
        if (mode != "nearestPatchFace")
            io::refuse("thermalBaffle1D", where + "sampleMode " + mode + " (nearestPatchFace is supported)");
        if (d.found("sampleRegion") && d.get<std::string>("sampleRegion") != "region0" &&
            d.get<std::string>("sampleRegion") != c.region())
            io::refuse("thermalBaffle1D", where + "a baffle between regions (sampleRegion " +
                                              d.get<std::string>("sampleRegion") + ") is not supported");
        const std::string qr = d.getOrDefault<std::string>("qr", "none");
        if (qr != "none")
            io::refuse("thermalBaffle1D", where + "qr " + qr + ": radiative flux on 1D baffles is not supported yet");
        if (d.found("offset") || d.found("offsetMode") || d.found("distance"))
            io::refuse("thermalBaffle1D", where + "mapping offsets are not supported");

        Side s;
        s.patch = i;
        // The other side: samplePatch, or the other patch of coupleGroup.
        std::string other;
        if (d.found("samplePatch")) {
            other = d.get<std::string>("samplePatch");
        } else if (d.found("coupleGroup")) {
            const std::string g = d.get<std::string>("coupleGroup");
            for (std::size_t k = 0; k < extras.size(); ++k) {
                if (static_cast<label>(k) == i) continue;
                for (const std::string& gg : extras[k].groups)
                    if (gg == g) other = extras[k].name;
            }
        }
        if (other.empty())
            throw std::runtime_error(where + "thermalBaffle1D needs samplePatch or coupleGroup to find the other side");
        for (std::size_t k = 0; k < patches.size(); ++k)
            if (patches[k].name == other) s.nbrPatch = static_cast<label>(k);
        if (s.nbrPatch < 0) throw std::runtime_error(where + "other side " + other + " is not a patch of the mesh");
        if (!isBaffleType(T.patchField(s.nbrPatch).type()))
            throw std::runtime_error(where + "other side " + other + " is not a thermalBaffle1D patch");
        const auto& p = patches[static_cast<std::size_t>(i)];
        const auto& q = patches[static_cast<std::size_t>(s.nbrPatch)];
        if (p.size != q.size) throw std::runtime_error(where + "the two sides of the baffle differ in size");
        std::vector<label> map(static_cast<std::size_t>(p.size));
        for (label k = 0; k < p.size; ++k) {
            const Vec3 x = Cf[static_cast<std::size_t>(p.start + k)];
            scalar best = std::numeric_limits<scalar>::max();
            label arg = -1;
            for (label j = 0; j < q.size; ++j) {
                const scalar dd = magSqr(Cf[static_cast<std::size_t>(q.start + j)] - x);
                if (dd < best) {
                    best = dd;
                    arg = j;
                }
            }
            map[static_cast<std::size_t>(k)] = q.start + arg;
        }
        s.nbrFace.assign(map);

        Read& r = reads[static_cast<std::size_t>(i)];
        if (d.found("thickness")) {
            const auto th = io::readPatchEntry(d, "thickness", 1, static_cast<std::size_t>(p.size));
            const auto qs = io::readPatchEntry(d, "qs", 1, static_cast<std::size_t>(p.size));
            r.thickness.assign(th.begin(), th.end());
            r.qs.assign(qs.begin(), qs.end());
            for (const char* k : {"specie", "equationOfState", "thermodynamics"})
                if (const io::Entry* e = d.findEntry(k)) {
                    e->markUsed();
                    if (e->isDict()) markAllUsed(e->dict());
                }
            const io::Dictionary& tr = d.subDict("transport");
            r.kappa = static_cast<scalar>(tr.get<double>("kappa"));
            markAllUsed(tr);
            r.hasSolid = true;
        }
        sides_.push_back(std::move(s));
    }
    // Thickness, qs and the solid of a side come from the side that has
    // them (the master side; the slave samples it).
    for (Side& s : sides_) {
        const Read& own = reads[static_cast<std::size_t>(s.patch)];
        const Read& nbr = reads[static_cast<std::size_t>(s.nbrPatch)];
        const std::string& pname = patches[static_cast<std::size_t>(s.patch)].name;
        if (!own.hasSolid && !nbr.hasSolid)
            throw std::runtime_error("T, patch " + pname +
                                     ": neither side of the thermalBaffle1D gives thickness, qs and the solid");
        const label n = patches[static_cast<std::size_t>(s.patch)].size;
        std::vector<scalar> KDs(static_cast<std::size_t>(n)), half(static_cast<std::size_t>(n));
        const std::vector<label> nf = s.nbrFace.toHost();
        const label q0 = patches[static_cast<std::size_t>(s.nbrPatch)].start;
        for (label k = 0; k < n; ++k) {
            const std::size_t kk = static_cast<std::size_t>(k);
            // Own values, or the other side's at the sampled face.
            const Read& r = own.hasSolid ? own : nbr;
            const std::size_t j = own.hasSolid ? kk : static_cast<std::size_t>(nf[kk] - q0);
            KDs[kk] = r.kappa / r.thickness[j];
            half[kk] = r.qs[j] / (scalar(2) * KDs[kk]);
        }
        s.KDs.assign(KDs);
        s.halfQs.assign(half);
    }
    kappaB_.resize(ctx.nBoundaryFaces());
}

void ThermalBaffles1D::update(const fv::volScalarField* alphat) {
    fv::volScalarField& T = thermo_.T();
    const FvMeshView m = ctx_.mesh().view();
    for (Side& s : sides_) {
        auto& mp = dynamic_cast<fv::MixedPatchField<scalar>&>(T.patchField(s.patch));
        if (mp.size() == 0) continue;
        baffleSideKernel(mp.size(), mp.start(), m, thermo_.properties(), thermo_.p().boundary().data(),
                         alphat ? alphat->boundary().data() : nullptr, T.internal().data(), T.boundary().data(),
                         s.nbrFace.data(), s.KDs.data(), s.halfQs.data(), mp.refValue().data(), mp.refGrad().data(),
                         mp.valueFraction().data());
    }
}

}  // namespace vela::solvers
