// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/solvers/thermal_baffle.hpp"

#include <cmath>
#include <cstdio>
#include <limits>
#include <map>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/fv/fv_dicts.hpp"
#include "vela/fv/fv_matrix.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/fv/patch_fields.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/linalg/solver.hpp"
#include "vela/mesh/fv_mesh.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::solvers {

namespace {

const char* const kType = "compressible::thermalBaffle1D<hConstSolidThermoPhysics>";
// exponentialSolidTransport: kappa = kappa0 (T/Tref)^n0.
const char* const kTypePower = "compressible::thermalBaffle1D<hPowerSolidThermoPhysics>";
// OpenFOAM 13's names of the same two solids (internal energy based; the
// baffle uses only the solid's kappa).
const char* const kTypeE = "compressible::thermalBaffle1D<eConstSolidThermoPhysics>";
const char* const kTypePowerE = "compressible::thermalBaffle1D<ePowerSolidThermoPhysics>";

bool isPowerType(const std::string& t) { return t == kTypePower || t == kTypePowerE; }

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
// kappaEff is kappa(p, Tw) + Cp(p, Tw) alphat, or, with the thermo's stored
// fields (OpenFOAM 13: alphaB = kappa/Cp and CpB of the last thermo
// correct), CpB (alphaB + alphat).
// Constant solid kappa: KDs and halfQs = qs/(2 KDs) as given. Exponential
// (power) solid: KDs holds kappa0/thickness and halfQs qs/2; the solid's
// kappa is taken at the mean of the two face temperatures,
// KDs (Tmean/Tref)^n0.
void baffleSideKernel(label n, label start, const FvMeshView m, thermo::ThermoProperties tp, const scalar* pB,
                      const scalar* alphatB, const scalar* alphaB, const scalar* CpB, const scalar* TC, scalar* TB,
                      const label* nbrFace, const scalar* TnbrV, const scalar* KDs, const scalar* halfQs, bool power,
                      scalar n0, scalar Tref, scalar* refValue, scalar* refGrad, scalar* valueFraction) {
    parallel_for(
        n, VELA_LAMBDA(label k) {
            const label f = start + k;
            const label b = f - m.nInternalFaces;
            scalar kappa;
            if (CpB) {
                kappa = CpB[b] * alphaB[b] + (alphatB ? CpB[b] * alphatB[b] : scalar(0));
            } else {
                kappa = tp.kappa(pB[b], TB[b]);
                if (alphatB) kappa += tp.Cp(pB[b], TB[b]) * alphatB[b];
            }
            const scalar KDelta = kappa * m.deltaCoeffs[f];
            const scalar Tnbr = TnbrV ? TnbrV[k] : TB[nbrFace[k] - m.nInternalFaces];
            scalar KD = KDs[k];
            scalar rv = Tnbr + halfQs[k];
            if (power) {
                KD = KDs[k] * std::pow(scalar(0.5) * (TB[b] + Tnbr) / Tref, n0);
                rv = Tnbr + halfQs[k] / KD;
            }
            const scalar vf = KD / (KD + KDelta);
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
    // Decomposed runs: the two sides of a face can be on different
    // processors, so the other side's faces are gathered from every
    // processor (nearestPatchFace over the whole patch, as OpenFOAM's
    // mapping does).
    const bool global = parallel::active();
    const auto& Cf = ctx.mesh().hostGeometry().faceCentres;
    struct Read {
        std::vector<scalar> thickness, qs;
        scalar kappa = 0;  // constant kappa, or kappa0 of the power solid
        scalar n0 = 0, Tref = 1;
        bool hasSolid = false;
    };
    std::vector<Read> reads(static_cast<std::size_t>(T.nPatches()));
    for (label i = 0; i < T.nPatches(); ++i) {
        const std::string t = T.patchField(i).type();
        if (!isBaffleType(t)) continue;
        const std::string& pname = patches[static_cast<std::size_t>(i)].name;
        const std::string where = "T, patch " + pname + ": ";
        if (t != kType && t != kTypePower && t != kTypeE && t != kTypePowerE)
            io::refuse("thermalBaffle1D", where + t +
                                              " (thermalBaffle1D<hConstSolidThermoPhysics>, "
                                              "<hPowerSolidThermoPhysics> and OpenFOAM 13's eConst/ePower forms "
                                              "are supported)");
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
        if (!d.getOrDefault<bool>("baffleActivated", true))
            io::refuse("thermalBaffle1D", where + "baffleActivated false is not supported");
        const std::string qr = d.getOrDefault<std::string>("qr", "none");
        if (qr != "none")
            io::refuse("thermalBaffle1D", where + "qr " + qr + ": radiative flux on 1D baffles is not supported yet");
        if (d.found("offset") || d.found("offsetMode") || d.found("distance"))
            io::refuse("thermalBaffle1D", where + "mapping offsets are not supported");

        Side s;
        s.patch = i;
        s.power = isPowerType(t);
        // The other side: samplePatch, or the other patch of coupleGroup,
        // or (OpenFOAM 13) the mapped patch's own neighbourPatch.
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
        } else {
            const io::Dictionary& pd = extras[static_cast<std::size_t>(i)].dict;
            const std::string region = pd.getOrDefault<std::string>(
                "neighbourRegion", pd.getOrDefault<std::string>("sampleRegion", c.region()));
            if (region != c.region() && region != "region0")
                io::refuse("thermalBaffle1D", where + "a baffle between regions (" + region + ") is not supported");
            other = pd.getOrDefault<std::string>("neighbourPatch", pd.getOrDefault<std::string>("samplePatch", ""));
        }
        if (other.empty())
            throw std::runtime_error(where + "thermalBaffle1D needs samplePatch or coupleGroup to find the other side");
        for (std::size_t k = 0; k < patches.size(); ++k)
            if (patches[k].name == other) s.nbrPatch = static_cast<label>(k);
        if (s.nbrPatch < 0) throw std::runtime_error(where + "other side " + other + " is not a patch of the mesh");
        if (!isBaffleType(T.patchField(s.nbrPatch).type()))
            throw std::runtime_error(where + "other side " + other + " is not a thermalBaffle1D patch");
        // OpenFOAM takes the solid of the other side by its own type.
        if (T.patchField(s.nbrPatch).type() != t)
            throw std::runtime_error(where + "the other side " + other + " is a " + T.patchField(s.nbrPatch).type());
        const auto& p = patches[static_cast<std::size_t>(i)];
        const auto& q = patches[static_cast<std::size_t>(s.nbrPatch)];
        std::vector<scalar> qCf;  // the other side's face centres (all processors)
        if (global) {
            std::vector<scalar> local;
            for (label j = 0; j < q.size; ++j) {
                const Vec3 y = Cf[static_cast<std::size_t>(q.start + j)];
                local.insert(local.end(), {y.x, y.y, y.z});
            }
            qCf = parallel::allGatherv(local);
            std::vector<scalar> np{static_cast<scalar>(p.size)};
            scalar nAll = 0;
            for (scalar v : parallel::allGatherv(np)) nAll += v;
            if (static_cast<std::size_t>(nAll + scalar(0.5)) * 3 != qCf.size())
                throw std::runtime_error(where + "the two sides of the baffle differ in size");
            s.globalNbr.resize(static_cast<std::size_t>(p.size));
            for (label k = 0; k < p.size; ++k) {
                const Vec3 x = Cf[static_cast<std::size_t>(p.start + k)];
                scalar best = std::numeric_limits<scalar>::max();
                label arg = -1;
                for (std::size_t j = 0; 3 * j < qCf.size(); ++j) {
                    const Vec3 y{static_cast<scalar>(qCf[3 * j]), static_cast<scalar>(qCf[3 * j + 1]),
                                 static_cast<scalar>(qCf[3 * j + 2])};
                    const scalar dd = magSqr(y - x);
                    if (dd < best) {
                        best = dd;
                        arg = static_cast<label>(j);
                    }
                }
                s.globalNbr[static_cast<std::size_t>(k)] = arg;
            }
            // (nbrFace is not used in decomposed runs.)
            s.nbrFace.assign(std::vector<label>(static_cast<std::size_t>(p.size), q.start));
        }
        if (!global && p.size != q.size) throw std::runtime_error(where + "the two sides of the baffle differ in size");
        std::vector<label> map(static_cast<std::size_t>(global ? 0 : p.size));
        for (label k = 0; k < (global ? 0 : p.size); ++k) {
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
        if (!global) s.nbrFace.assign(map);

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
            if (isPowerType(t)) {
                r.kappa = static_cast<scalar>(tr.get<double>("kappa0"));
                r.n0 = static_cast<scalar>(tr.get<double>("n0"));
                r.Tref = static_cast<scalar>(tr.get<double>("Tref"));
            } else {
                r.kappa = static_cast<scalar>(tr.get<double>("kappa"));
            }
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
        // Decomposed: the other side's thickness and qs from every processor.
        std::vector<scalar> nbrTh, nbrQs;
        if (global) {
            nbrTh = parallel::allGatherv(nbr.thickness);
            nbrQs = parallel::allGatherv(nbr.qs);
        }
        for (label k = 0; k < n; ++k) {
            const std::size_t kk = static_cast<std::size_t>(k);
            // Own values, or the other side's at the sampled face.
            const Read& r = own.hasSolid ? own : nbr;
            scalar th, qs;
            if (own.hasSolid) {
                th = r.thickness[kk];
                qs = r.qs[kk];
            } else if (global) {
                const std::size_t j = static_cast<std::size_t>(s.globalNbr[kk]);
                th = static_cast<scalar>(nbrTh[j]);
                qs = static_cast<scalar>(nbrQs[j]);
            } else {
                const std::size_t j = static_cast<std::size_t>(nf[kk] - q0);
                th = r.thickness[j];
                qs = r.qs[j];
            }
            KDs[kk] = r.kappa / th;
            half[kk] = s.power ? qs / scalar(2) : qs / (scalar(2) * KDs[kk]);
        }
        const Read& r = own.hasSolid ? own : nbr;
        s.n0 = r.n0;
        s.Tref = r.Tref;
        s.KDs.assign(KDs);
        s.halfQs.assign(half);
    }
    kappaB_.resize(ctx.nBoundaryFaces());
}

void ThermalBaffles1D::update(const fv::volScalarField* alphat, const Array<scalar>* storedCpB) {
    fv::volScalarField& T = thermo_.T();
    const FvMeshView m = ctx_.mesh().view();
    for (Side& s : sides_) {
        auto& mp = dynamic_cast<fv::MixedPatchField<scalar>&>(T.patchField(s.patch));
        if (!s.globalNbr.empty() || parallel::active()) {
            // (Collective: every processor gathers, faces or not; after the
            // sides before it were updated, as in a serial run.)
            const auto& q = ctx_.patches()[static_cast<std::size_t>(s.nbrPatch)];
            std::vector<scalar> local(static_cast<std::size_t>(q.size));
            if (q.size > 0)
                mem::copyBackendToHost(local.data(), T.boundary().data() + (q.start - ctx_.nInternalFaces()),
                                       sizeof(scalar) * local.size());
            const std::vector<scalar> all = parallel::allGatherv(local);
            std::vector<scalar> pick(s.globalNbr.size());
            for (std::size_t k = 0; k < pick.size(); ++k)
                pick[k] = static_cast<scalar>(all[static_cast<std::size_t>(s.globalNbr[k])]);
            s.Tnbr.assign(pick);
        }
        if (mp.size() == 0) continue;
        baffleSideKernel(mp.size(), mp.start(), m, thermo_.properties(), thermo_.p().boundary().data(),
                         alphat ? alphat->boundary().data() : nullptr,
                         storedCpB ? thermo_.alpha().boundary().data() : nullptr,
                         storedCpB ? storedCpB->data() : nullptr, T.internal().data(), T.boundary().data(),
                         s.nbrFace.data(), s.Tnbr.empty() ? nullptr : s.Tnbr.data(), s.KDs.data(), s.halfQs.data(),
                         s.power, s.n0, s.Tref, mp.refValue().data(), mp.refGrad().data(), mp.valueFraction().data());
    }
}

// ===================================================== thermalBaffle region

namespace {

// The coupled condition on one side of the region/fluid interface:
// refValue = the other side's face-cell temperature, refGradient = 0,
// valueFraction = KDnbr/(KDnbr + KDown), KD = kappa*deltaCoeffs with the
// fluid's kappa + Cp alphat. `own` is the side being set.
void baffleRegionCouplingKernel(label n, label start, const FvMeshView own, const FvMeshView nbr,
                                thermo::ThermoProperties tpOwn, thermo::ThermoProperties tpNbr, const scalar* pOwnB,
                                const scalar* TOwnB, const scalar* alphatOwnB, const scalar* pNbrB, const scalar* TNbrB,
                                const scalar* alphatNbrB, const scalar* TNbrC, const label* nbrFace, scalar* refValue,
                                scalar* refGrad, scalar* valueFraction) {
    parallel_for(
        n, VELA_LAMBDA(label k) {
            const label f = start + k;
            const label b = f - own.nInternalFaces;
            const label g = nbrFace[k];
            const label gb = g - nbr.nInternalFaces;
            scalar kOwn = tpOwn.kappa(pOwnB[b], TOwnB[b]);
            if (alphatOwnB) kOwn += tpOwn.Cp(pOwnB[b], TOwnB[b]) * alphatOwnB[b];
            scalar kNbr = tpNbr.kappa(pNbrB[gb], TNbrB[gb]);
            if (alphatNbrB) kNbr += tpNbr.Cp(pNbrB[gb], TNbrB[gb]) * alphatNbrB[gb];
            const scalar KD = kOwn * own.deltaCoeffs[f];
            const scalar KDn = kNbr * nbr.deltaCoeffs[g];
            refValue[k] = TNbrC[nbr.owner[g]];
            refGrad[k] = scalar(0);
            valueFraction[k] = KDn / (KDn + KD);
        });
}

// ddt(rho, h), Euler: rho V/dt on the diagonal, rho V h0/dt in the source.
void baffleDdtKernel(const FvMeshView m, scalar rDt, const scalar* rho, const scalar* h0, scalar* diag, scalar* src) {
    parallel_for(
        m.nCells, VELA_LAMBDA(label c) {
            const scalar a = rDt * rho[c] * m.V[c];
            diag[c] += a;
            src[c] += a * h0[c];
        });
}

// The heat source Q [W/m^3] on the right-hand side.
void baffleSourceKernel(const FvMeshView m, const scalar* Q, scalar* src) {
    parallel_for(m.nCells, VELA_LAMBDA(label c) { src[c] += Q[c] * m.V[c]; });
}

}  // namespace

// The region mesh made by OpenFOAM's linearNormal extrusion of the master
// patch (as v1912's extrudePatchMesh, cell for cell and face for face):
// the patch's points (in order of first use by its faces), then each
// point's layers; cells column by column (face i, layer l: i*nLayers + l);
// internal faces in upper-triangular order; patches bottom (the patch
// faces reversed), top (the last layer) and side (the patch's boundary
// edges, each through all layers).
PolyMesh extrudeBaffleMesh(const PolyMesh& fm, const Patch& master, label nLayers, scalar thickness, bool internal) {
    std::map<label, label> local;
    std::vector<label> meshPoint;
    std::vector<std::vector<label>> base(static_cast<std::size_t>(master.size));
    for (label i = 0; i < master.size; ++i) {
        const label f = master.start + i;
        const label* v = fm.face(f);
        for (label j = 0; j < fm.faceSize(f); ++j) {
            auto it = local.find(v[j]);
            if (it == local.end()) {
                it = local.emplace(v[j], static_cast<label>(meshPoint.size())).first;
                meshPoint.push_back(v[j]);
            }
            base[static_cast<std::size_t>(i)].push_back(it->second);
        }
    }
    const label nb = static_cast<label>(meshPoint.size());
    // Point normals: the normalised sum of the unit normals of the faces
    // using the point (outward of the fluid at the master patch).
    std::vector<Vec3> pn(static_cast<std::size_t>(nb), Vec3{});
    for (label i = 0; i < master.size; ++i) {
        const auto& f = base[static_cast<std::size_t>(i)];
        Vec3 c{}, a{};
        for (label v : f) c = c + fm.points[static_cast<std::size_t>(meshPoint[static_cast<std::size_t>(v)])];
        c = c / static_cast<scalar>(f.size());
        for (std::size_t j = 0; j < f.size(); ++j) {
            const Vec3& p0 = fm.points[static_cast<std::size_t>(meshPoint[static_cast<std::size_t>(f[j])])];
            const Vec3& p1 =
                fm.points[static_cast<std::size_t>(meshPoint[static_cast<std::size_t>(f[(j + 1) % f.size()])])];
            a = a + cross(p0 - c, p1 - c);
        }
        const Vec3 nf = a / mag(a);
        for (label v : f) pn[static_cast<std::size_t>(v)] = pn[static_cast<std::size_t>(v)] + nf;
    }
    PolyMesh m;
    m.points.resize(static_cast<std::size_t>(nb * (nLayers + 1)));
    const auto P = [&](label p, label l) { return l == 0 ? p : nb + p * nLayers + (l - 1); };
    for (label p = 0; p < nb; ++p) {
        const Vec3 x0 = fm.points[static_cast<std::size_t>(meshPoint[static_cast<std::size_t>(p)])];
        const Vec3 n = pn[static_cast<std::size_t>(p)] / mag(pn[static_cast<std::size_t>(p)]);
        m.points[static_cast<std::size_t>(p)] = x0;
        for (label l = 1; l <= nLayers; ++l)
            m.points[static_cast<std::size_t>(P(p, l))] =
                x0 + (thickness * static_cast<scalar>(l) / static_cast<scalar>(nLayers)) * n;
    }
    // Edges of the patch and the faces using them.
    std::map<std::pair<label, label>, std::vector<label>> edgeFaces;
    for (label i = 0; i < master.size; ++i) {
        const auto& f = base[static_cast<std::size_t>(i)];
        for (std::size_t j = 0; j < f.size(); ++j) {
            const label a = f[j], b = f[(j + 1) % f.size()];
            edgeFaces[{std::min(a, b), std::max(a, b)}].push_back(i);
        }
    }
    m.faceOffsets.push_back(0);
    const auto addFace = [&](const std::vector<label>& v, label own, label nei) {
        m.faceVertices.insert(m.faceVertices.end(), v.begin(), v.end());
        m.faceOffsets.push_back(static_cast<label>(m.faceVertices.size()));
        m.owner.push_back(own);
        if (nei >= 0) m.neighbour.push_back(nei);
    };
    for (label i = 0; i < master.size; ++i) {
        const auto& f = base[static_cast<std::size_t>(i)];
        for (label l = 0; l < nLayers; ++l) {
            const label c = i * nLayers + l;
            std::vector<std::pair<label, std::vector<label>>> faces;
            if (l + 1 < nLayers) {
                std::vector<label> v;
                for (label p : f) v.push_back(P(p, l + 1));
                faces.emplace_back(c + 1, v);
            }
            for (std::size_t j = 0; j < f.size(); ++j) {
                const label a = f[j], b = f[(j + 1) % f.size()];
                const auto& ef = edgeFaces[{std::min(a, b), std::max(a, b)}];
                if (ef.size() != 2) continue;
                const label other = ef[0] == i ? ef[1] : ef[0];
                if (other <= i) continue;
                faces.emplace_back(other * nLayers + l, std::vector<label>{P(a, l), P(b, l), P(b, l + 1), P(a, l + 1)});
            }
            std::stable_sort(faces.begin(), faces.end(),
                             [](const auto& x, const auto& y) { return x.first < y.first; });
            for (const auto& [nei, v] : faces) addFace(v, c, nei);
        }
    }
    const auto addPatch = [&](const std::string& name, const std::string& type, label start) {
        Patch p;
        p.name = name;
        p.type = type;
        p.start = start;
        p.size = m.nFaces() - start;
        m.patches.push_back(p);
    };
    label start = m.nFaces();
    for (label i = 0; i < master.size; ++i) {
        const auto& f = base[static_cast<std::size_t>(i)];
        std::vector<label> v{f[0]};
        for (std::size_t j = f.size() - 1; j >= 1; --j) v.push_back(f[j]);
        addFace(v, i * nLayers, -1);
    }
    addPatch("bottom", "mappedWall", start);
    start = m.nFaces();
    for (label i = 0; i < master.size; ++i) {
        std::vector<label> v;
        for (label p : base[static_cast<std::size_t>(i)]) v.push_back(P(p, nLayers));
        addFace(v, i * nLayers + nLayers - 1, -1);
    }
    addPatch("top", internal ? "mappedWall" : "patch", start);
    start = m.nFaces();
    for (label i = 0; i < master.size; ++i) {
        const auto& f = base[static_cast<std::size_t>(i)];
        for (std::size_t j = 0; j < f.size(); ++j) {
            const label a = f[j], b = f[(j + 1) % f.size()];
            if (edgeFaces[{std::min(a, b), std::max(a, b)}].size() != 1) continue;
            for (label l = 0; l < nLayers; ++l)
                addFace({P(a, l), P(b, l), P(b, l + 1), P(a, l + 1)}, i * nLayers + l, -1);
        }
    }
    addPatch("side", "patch", start);
    m.nCells = master.size * nLayers;
    return m;
}

std::string offsetsText(const std::vector<Vec3>& v, int precision) {
    auto vec = [&](const Vec3& a) {
        std::string t = "(";
        const double c[3] = {static_cast<double>(a.x), static_cast<double>(a.y), static_cast<double>(a.z)};
        for (int k = 0; k < 3; ++k) {
            if (k) t += ' ';
            io::appendScalar(t, c[k], precision);
        }
        return t + ")";
    };
    bool uniform = !v.empty();
    for (const Vec3& a : v)
        if (a.x != v[0].x || a.y != v[0].y || a.z != v[0].z) uniform = false;
    if (uniform) return "uniform " + vec(v[0]);
    std::string t = "nonuniform List<vector> ";
    if (v.size() <= 10) {
        t += std::to_string(v.size()) + "(";
        for (std::size_t i = 0; i < v.size(); ++i) t += (i ? " " : "") + vec(v[i]);
        return t + ")";
    }
    t += "\n" + std::to_string(v.size()) + "\n(\n";
    for (const Vec3& a : v) t += vec(a) + "\n";
    return t + ")\n";
}

void writeBaffleRegionMesh(const PolyMesh& fm, label master, const std::string& masterName,
                           const std::string& coupleGroup, const std::string& caseDir, const std::string& region,
                           label nLayers, scalar thickness, bool internal, int precision,
                           std::vector<Vec3>* topOffsets) {
    // The region mesh as v2412's thermalBaffle writes it (sampleRegion and
    // top offsets: thermalBaffleFvPatchScalarField, v2412 only).
    const bool v2412 = io::esiSince(2412);
    PolyMesh rm = extrudeBaffleMesh(fm, fm.patches[static_cast<std::size_t>(master)], nLayers, thickness, internal);
    const std::string slaveGroup = coupleGroup.substr(0, coupleGroup.find('_')) + "_slave";
    std::vector<Vec3> offsets;
    io::MeshExtras ex;
    for (const Patch& p : rm.patches) {
        io::PatchInfo info;
        info.name = p.name;
        info.type = p.type;
        info.constructed = true;
        if (p.type == "mappedWall") {
            const std::string g = p.name == "bottom" ? coupleGroup : slaveGroup;
            info.groups = {g, "wall", "mappedPatch"};
            info.dict.setText("inGroups",
                              (io::foundationDialect() ? "List<word> 3(" : "3(") + g + " wall mappedPatch)");
            info.dict.setText("sampleMode", "nearestPatchFace");
            if (v2412 && p.name == "bottom") {
                info.dict.setText("sampleRegion", "region0");
                info.dict.setText("samplePatch", masterName);
            }
            info.dict.setText("coupleGroup", g);
            if (v2412 && p.name == "top") {
                info.dict.setText("offsetMode", "nonuniform");
                info.dict.setText("offsets", "@@VELA_BAFFLE_OFFSETS@@");
            }
        }
        ex.patches.push_back(std::move(info));
    }
    if (v2412 && internal) {
        const MeshGeometry g = computePolyGeometry(rm);
        const Patch& bottom = rm.patches[0];
        const Patch& top = rm.patches[1];
        for (label i = 0; i < top.size; ++i)
            offsets.push_back(g.faceCentres[static_cast<std::size_t>(bottom.start + i)] -
                              g.faceCentres[static_cast<std::size_t>(top.start + i)]);
    }
    const std::string rdir = io::polyMeshDir(caseDir, region);
    const std::string location = "constant/" + region + "/polyMesh";
    io::WriteOptions wo;
    wo.precision = precision > 0 ? precision : 6;  // (points: at least 10 digits)
    io::writePolyMesh(rm, rdir, wo, &ex, location);
    io::writeZones({}, rdir + "/cellZones", "regIOobject", "cellLabels", wo, location);
    io::writeZones({}, rdir + "/faceZones", "regIOobject", "faceLabels", wo, location);
    io::writeZones({}, rdir + "/pointZones", "regIOobject", "pointLabels", wo, location);
    if (!offsets.empty()) {
        const std::string b = rdir + "/boundary";
        std::string text = io::readFileContents(b);
        const std::string key = "@@VELA_BAFFLE_OFFSETS@@";
        const auto at = text.find(key);
        if (at != std::string::npos) text.replace(at, key.size(), offsetsText(offsets, wo.precision));
        io::writeFileContents(b, text, false);
    }
    if (topOffsets) *topOffsets = offsets;
}

namespace {

// Face k of patch `a` (of mesh ma) -> global index of the face of patch b
// (of mesh mb) with the nearest centre.
std::vector<label> nearestFaces(const std::vector<Vec3>& Ca, const Patch& a, const std::vector<Vec3>& Cb,
                                const Patch& b) {
    std::vector<label> out(static_cast<std::size_t>(a.size), -1);
    for (label k = 0; k < a.size; ++k) {
        const Vec3 x = Ca[static_cast<std::size_t>(a.start + k)];
        scalar best = std::numeric_limits<scalar>::max();
        for (label j = 0; j < b.size; ++j) {
            const scalar d = magSqr(Cb[static_cast<std::size_t>(b.start + j)] - x);
            if (d < best) {
                best = d;
                out[static_cast<std::size_t>(k)] = b.start + j;
            }
        }
    }
    return out;
}

}  // namespace

struct ThermalBaffleRegion::Impl {
    const fv::FvContext& ctx;
    thermo::FluidThermo& thermo;
    std::ostream& log;
    bool transient = false;
    std::string region;
    std::unique_ptr<io::Case> rc;
    std::unique_ptr<FvMesh> rmesh;
    std::unique_ptr<fv::FvContext> rctx;
    io::FieldData pdata, Qdata;
    std::unique_ptr<fv::volScalarField> rp;
    std::unique_ptr<thermo::FluidThermo> rth;
    std::unique_ptr<fv::volScalarField> Q, rho;
    std::unique_ptr<fv::FvSchemes> schemes;
    std::unique_ptr<linalg::LinearSolver> solver;
    label nNonOrthCorr = 0;
    bool internal = true;  // v2412: false = one-sided, top is an ordinary patch
    label master = -1, slave = -1, bottom = -1, top = -1;
    Array<label> bottomNbr, topNbr, masterNbr, slaveNbr;  // global faces of the other mesh
    Array<scalar> h0;
    long long lastIndex = std::numeric_limits<long long>::min();

    Impl(const fv::FvContext& c, thermo::FluidThermo& t, std::ostream& l) : ctx(c), thermo(t), log(l) {}
};

std::unique_ptr<ThermalBaffleRegion> ThermalBaffleRegion::New(const fv::FvContext& ctx, const io::Case& c,
                                                              const PolyMesh& mesh, thermo::FluidThermo& thermo,
                                                              bool transient, const std::string& startTime,
                                                              std::ostream& log) {
    const fv::volScalarField& T = thermo.T();
    for (label i = 0; i < T.nPatches(); ++i)
        if (isBaffleType(T.patchField(i).type()))
            return std::make_unique<ThermalBaffleRegion>(ctx, c, mesh, thermo, transient, startTime, log);
    return nullptr;
}

ThermalBaffleRegion::~ThermalBaffleRegion() = default;

ThermalBaffleRegion::ThermalBaffleRegion(const fv::FvContext& ctx, const io::Case& c, const PolyMesh& fm,
                                         thermo::FluidThermo& thermo, bool transient, const std::string& startTime,
                                         std::ostream& log)
    : impl_(std::make_unique<Impl>(ctx, thermo, log)) {
    Impl& im = *impl_;
    im.transient = transient;
    if (parallel::active())
        io::refuse("parallel", "T: the thermalBaffle region model is not supported in decomposed runs yet");
    const fv::volScalarField& T = thermo.T();
    const io::FieldData& Td = thermo.Tdata();
    const auto& patches = ctx.patches();
    const auto& extras = c.meshExtras().patches;
    std::vector<label> baffles;
    for (label i = 0; i < T.nPatches(); ++i) {
        if (!isBaffleType(T.patchField(i).type())) continue;
        baffles.push_back(i);
        const io::Dictionary& d = Td.patches[static_cast<std::size_t>(i)].dict;
        markAllUsed(d);
        if (d.found("region")) {
            if (im.master >= 0)
                io::refuse("thermalBaffle", "T: more than one thermalBaffle region (patches " +
                                                patches[static_cast<std::size_t>(im.master)].name + " and " +
                                                patches[static_cast<std::size_t>(i)].name + ")");
            im.master = i;
        }
    }
    if (im.master < 0)
        throw std::runtime_error(
            "T: compressible::thermalBaffle patches but none gives the region (region, "
            "extrudeModel and the solid on the master side)");
    const io::Dictionary& md = Td.patches[static_cast<std::size_t>(im.master)].dict;
    // OpenFOAM v2412 `internal false`: a one-sided baffle extruded from an
    // outside wall; the region's top is an ordinary patch.
    im.internal = md.getOrDefault<bool>("internal", true);
    if (baffles.size() != (im.internal ? 2u : 1u))
        io::refuse("thermalBaffle", "T: " + std::to_string(baffles.size()) + " compressible::thermalBaffle patches (" +
                                        (im.internal ? "one master/slave pair" : "one master with internal false") +
                                        " is supported)");
    if (im.internal) im.slave = baffles[0] == im.master ? baffles[1] : baffles[0];
    const Patch& mp = patches[static_cast<std::size_t>(im.master)];
    const Patch& sp = patches[static_cast<std::size_t>(im.internal ? im.slave : im.master)];
    const std::string where = "T, patch " + mp.name + ": ";
    im.region = md.get<std::string>("region");
    if (!md.getOrDefault<bool>("active", true))
        io::refuse("thermalBaffle", where + "active false (an inactive thermalBaffle) is not supported");
    for (const auto& [k, v] : std::vector<std::pair<const char*, const char*>>{{"qr", "none"}, {"qrNbr", "none"}}) {
        const std::string q = md.getOrDefault<std::string>(k, v);
        if (q != "none")
            io::refuse("thermalBaffle", where + k + " " + q + " (radiation on the baffle) is not supported");
    }
    if (md.getOrDefault<bool>("thermalInertia", false))
        io::refuse("thermalBaffle", where + "thermalInertia true is not supported");
    if (md.found("thicknessLayers")) {
        std::vector<double> layers;
        try {
            layers = md.get<std::vector<double>>("thicknessLayers");
        } catch (const std::exception&) {
            layers.assign(1, 0.0);
        }
        if (!layers.empty())
            io::refuse("thermalBaffle", where + "thicknessLayers (contact resistance) is not supported");
    }
    if (md.getOrDefault<bool>("oneD", false))
        io::refuse("thermalBaffle", where + "oneD true (use thermalBaffle1D) is not supported");
    const std::string kMethod = md.getOrDefault<std::string>("kappaMethod", "fluidThermo");
    if (kMethod != "fluidThermo")
        io::refuse("thermalBaffle", where + "kappaMethod " + kMethod + " on the fluid side (fluidThermo is supported)");

    // The region mesh: read, or extruded from the master patch and written
    // (as OpenFOAM does on the first run).
    const std::string rdir = io::polyMeshDir(c.dir(), im.region);
    if (!io::fileExists(rdir + "/faces")) {
        const std::string em = md.get<std::string>("extrudeModel");
        if (em != "linearNormal")
            io::refuse("thermalBaffle", where + "extrudeModel " + em + " (linearNormal is supported)");
        const label nLayers = md.get<label>("nLayers");
        if (md.getOrDefault<double>("expansionRatio", 1.0) != 1.0)
            io::refuse("thermalBaffle", where + "expansionRatio other than 1 is not supported");
        if (md.getOrDefault<bool>("columnCells", false))
            io::refuse("thermalBaffle", where + "columnCells true is not supported");
        const scalar thickness = static_cast<scalar>(md.subDict("linearNormalCoeffs").get<double>("thickness"));
        if (nLayers < 1 || !(thickness > 0)) throw std::runtime_error(where + "nLayers and thickness must be positive");
        log << "Creating the mesh of region " << im.region << " (" << nLayers << " layers, thickness " << thickness
            << ")\n";
        const std::string g =
            extras[static_cast<std::size_t>(im.master)].dict.getOrDefault<std::string>("coupleGroup", "");
        writeBaffleRegionMesh(fm, im.master, mp.name, g, c.dir(), im.region, nLayers, thickness, im.internal, 0);
    }
    im.rc = std::make_unique<io::Case>(c.dir(), im.region);
    const PolyMesh& rpm = im.rc->readMesh();
    for (std::size_t i = 0; i < rpm.patches.size(); ++i) {
        if (rpm.patches[i].name == "bottom") im.bottom = static_cast<label>(i);
        if (rpm.patches[i].name == "top") im.top = static_cast<label>(i);
    }
    if (im.bottom < 0 || im.top < 0)
        throw std::runtime_error("region " + im.region + ": the baffle mesh needs patches bottom and top");
    im.rmesh = std::make_unique<FvMesh>(rpm);
    im.rctx = std::make_unique<fv::FvContext>(*im.rmesh);
    im.rctx->registry().setTime(ctx.registry().time());
    im.schemes = std::make_unique<fv::FvSchemes>(im.rc->fvSchemes());
    im.pdata = im.rc->readField("p", startTime);
    im.rp = std::make_unique<fv::volScalarField>(makeVolField<scalar>(*im.rctx, im.pdata));
    thermo::ThermoSettings ts = thermo::parseThermoSettings(md, where.substr(0, where.size() - 2));
    if (ts.type != "heSolidThermo")
        io::refuse("thermalBaffle", where + "thermoType " + ts.type + " (heSolidThermo is supported)");
    if (ts.anisotropic) io::refuse("thermalBaffle", where + "constAnIso baffles are not supported");
    if (const io::Dictionary* rd = md.findDict("radiation")) {
        const std::string rm = rd->getOrDefault<std::string>("radiationModel", "none");
        if (rm != "none" && rm != "opaqueSolid")
            io::refuse("thermalBaffle", where + "radiation " + rm + " in the baffle (none or opaqueSolid)");
    }
    im.rth = std::make_unique<thermo::FluidThermo>(*im.rctx, std::move(ts), im.rc->readField("T", startTime), *im.rp);
    fv::volScalarField& rT = im.rth->T();
    for (label i = 0; i < rT.nPatches(); ++i) {
        const std::string t = rT.patchField(i).type();
        if ((i == im.bottom || (im.internal && i == im.top)) != isBaffleType(t))
            throw std::runtime_error("region " + im.region + ", T, patch " +
                                     rpm.patches[static_cast<std::size_t>(i)].name + ": " + t +
                                     (im.internal ? " (bottom and top must be compressible::thermalBaffle)"
                                                  : " (bottom, and only bottom, must be compressible::thermalBaffle)"));
        if (isBaffleType(t)) {
            const io::Dictionary& d = im.rth->Tdata().patches[static_cast<std::size_t>(i)].dict;
            const std::string km = d.getOrDefault<std::string>("kappaMethod", "solidThermo");
            if (km != "solidThermo")
                io::refuse("thermalBaffle", "region " + im.region + ", T: kappaMethod " + km +
                                                " (solidThermo is supported in the baffle)");
            markAllUsed(d);
        }
    }
    // Q: READ_IF_PRESENT (from v2006 also AUTO_WRITE, see write), so a
    // restart from v2006 on reads it from the start time (without it the baffle
    // restarted with no heat source: T 0.28 relative off).
    if (im.rc->hasField("Q", startTime)) {
        im.Qdata = im.rc->readField("Q", startTime);
        im.Q = std::make_unique<fv::volScalarField>(makeVolField<scalar>(*im.rctx, im.Qdata));
    } else {
        im.Q = std::make_unique<fv::volScalarField>(*im.rctx, "Q", scalar(0), "calculated");
    }
    im.rho = std::make_unique<fv::volScalarField>(*im.rctx, "rho", scalar(0), "calculated");
    im.solver = linalg::makeSolver(fv::solverControls(io::solverDict(im.rc->fvSolution(), "h")));
    im.nNonOrthCorr = im.rc->fvSolution().getOrDefault<label>("nNonOrthCorr", 0);
    if (transient) {
        if (im.schemes->ddt("ddt(rho,h)").kind != fv::DdtScheme::Kind::Euler)
            io::refuse("ddtSchemes", "region " + im.region + ": only the Euler time scheme is supported");
    }

    // Face pairs (nearestPatchFace): bottom <-> master side, top <-> slave.
    const auto& Cf = ctx.mesh().hostGeometry().faceCentres;
    const auto& Cr = im.rmesh->hostGeometry().faceCentres;
    const Patch& rb = rpm.patches[static_cast<std::size_t>(im.bottom)];
    const Patch& rt = rpm.patches[static_cast<std::size_t>(im.top)];
    im.bottomNbr.assign(nearestFaces(Cr, rb, Cf, mp));
    im.masterNbr.assign(nearestFaces(Cf, mp, Cr, rb));
    if (im.internal) {
        im.topNbr.assign(nearestFaces(Cr, rt, Cf, sp));
        im.slaveNbr.assign(nearestFaces(Cf, sp, Cr, rt));
    }
    im.h0.resize(im.rctx->nCells());
}

void ThermalBaffleRegion::evolve(const fv::volScalarField* alphat, double deltaT, long long timeIndex, int precision) {
    Impl& im = *impl_;
    thermo::FluidThermo& rth = *im.rth;
    fv::volScalarField& h = rth.he();
    fv::volScalarField& rT = rth.T();
    fv::volScalarField& T = im.thermo.T();
    const FvMeshView fm = im.ctx.mesh().view();
    const FvMeshView rm = im.rctx->mesh().view();
    const auto coupleRegion = [&](label patch, const Array<label>& nbr) {
        auto& mp = dynamic_cast<fv::MixedPatchField<scalar>&>(rT.patchField(patch));
        if (mp.size() == 0) return;
        baffleRegionCouplingKernel(mp.size(), mp.start(), rm, fm, rth.properties(), im.thermo.properties(),
                                   im.rp->boundary().data(), rT.boundary().data(), nullptr,
                                   im.thermo.p().boundary().data(), T.boundary().data(),
                                   alphat ? alphat->boundary().data() : nullptr, T.internal().data(), nbr.data(),
                                   mp.refValue().data(), mp.refGrad().data(), mp.valueFraction().data());
    };
    if (timeIndex != im.lastIndex) {
        im.log << "\nEvolving thermalBaffle for region " << im.region << "\n";
        if (im.transient) {
            mem::copyBackendToBackend(im.h0.data(), h.internal().data(), im.h0.size() * sizeof(scalar));
            rth.rho(*im.rho);
        }
        for (label nonOrth = 0; nonOrth <= im.nNonOrthCorr; ++nonOrth) {
            coupleRegion(im.bottom, im.bottomNbr);
            if (im.internal) coupleRegion(im.top, im.topNbr);
            rth.updateEnergyBoundaries();
            fv::fvScalarMatrix E = fv::fvm::laplacian(rth.alpha(), h, im.schemes->laplacian("laplacian(alpha,h)"),
                                                      im.schemes->grad("grad(h)"));
            E.negate();
            if (im.transient)
                baffleDdtKernel(rm, scalar(1) / static_cast<scalar>(deltaT), im.rho->internal().data(), im.h0.data(),
                                E.ldu().diag().data(), E.source().data());
            baffleSourceKernel(rm, im.Q->internal().data(), E.source().data());
            const double a = fv::relaxFactor(im.rc->fvSolution(), "equations", h.name(), false);
            if (a > 0) E.relax(static_cast<scalar>(a));
            for (const auto& perf : E.solve(*im.solver)) im.log << perf.str(std::max(1, precision)) << "\n";
        }
        rth.correct();
        im.lastIndex = timeIndex;
    }
    // The fluid's two baffle patches take the region's temperatures.
    const auto coupleFluid = [&](label patch, const Array<label>& nbr) {
        auto& mp = dynamic_cast<fv::MixedPatchField<scalar>&>(T.patchField(patch));
        if (mp.size() == 0) return;
        baffleRegionCouplingKernel(mp.size(), mp.start(), fm, rm, im.thermo.properties(), rth.properties(),
                                   im.thermo.p().boundary().data(), T.boundary().data(),
                                   alphat ? alphat->boundary().data() : nullptr, im.rp->boundary().data(),
                                   rT.boundary().data(), nullptr, rT.internal().data(), nbr.data(),
                                   mp.refValue().data(), mp.refGrad().data(), mp.valueFraction().data());
    };
    coupleFluid(im.master, im.masterNbr);
    if (im.internal) coupleFluid(im.slave, im.slaveNbr);
}

void ThermalBaffleRegion::write(double time, long long timeIndex, double deltaT) {
    Impl& im = *impl_;
    const io::FieldData Td = im.rth->TwriteData();
    const io::FieldData pd = toFieldData(*im.rp, im.pdata);
    // Q is AUTO_WRITE from v2006 (v1912: NO_WRITE, so its restarts lose it).
    if (!io::esiSince(2006)) {
        im.rc->writeTime(time, {&Td, &pd}, timeIndex, deltaT);
        return;
    }
    io::DimensionSet qDims;
    qDims.exponents = {1, -1, -3, 0, 0, 0, 0};  // dimEnergy/dimVolume/dimTime
    const io::FieldData qd =
        im.Qdata.name.empty() ? toFieldData(*im.Q, qDims, "calculated") : toFieldData(*im.Q, im.Qdata);
    im.rc->writeTime(time, {&Td, &pd, &qd}, timeIndex, deltaT);
}

}  // namespace vela::solvers
