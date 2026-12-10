// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Function objects of reacting mixtures: psi/rhoReactionThermoMoleFractions
// psi/rhoSpecieReactionRates and XiReactionRate.

#include <numeric>
#include <ostream>
#include <stdexcept>

#include "types.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/io/notices.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/thermo/chemistry.hpp"
#include "vela/thermo/fluid_thermo.hpp"

namespace vela::functionObjects {

namespace {

// X = W Y / W_k at n cells (boundary false) or boundary faces.
void moleFraction(label n, const thermo::FluidThermo::MixtureView& mv, bool boundary, const scalar* Y, scalar Wk,
                  scalar* X) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const scalar W = boundary ? mv.face(i).W : mv.cell(i).W;
            X[i] = W * Y[i] / Wk;
        });
}

// St = Xi Su and wdot = St |G| at n cells or boundary faces.
void xiRates(label n, const scalar* Xi, const scalar* Su, const Vec3* G, scalar* St, scalar* wdot) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const scalar s = Xi[i] * Su[i];
            St[i] = s;
            wdot[i] = s * mag(G[i]);
        });
}

}  // namespace

// ============================================================== moleFractions

MoleFractions::MoleFractions(Host& host, std::string name, const io::Dictionary& dict, bool rho)
    : FunctionObject(host, std::move(name), dict), rho_(rho) {
    const thermo::FluidThermo* th = host.thermo();
    const bool ok = th && th->multiComponent() && !th->unburnt() && (rho ? !th->psiThermo() : th->psiThermo());
    if (!ok) {
        throw std::runtime_error(dict.path() + ": Cannot find thermodynamics model of type " +
                                 (rho ? "rhoReactionThermo" : "psiReactionThermo"));
    }
    const fv::FvContext& ctx = host.context();
    for (label i = 0; i < th->nSpecies(); ++i) {
        X_.push_back(std::make_unique<fv::volScalarField>(ctx, "X_" + th->Y(i).name(), scalar(0), "calculated"));
        publish(*X_.back(), &dims_);
    }
    // OpenFOAM computes the fractions here and in execute(), and its fields
    // are written with the solver's: a write shows the fractions of the
    // previous time step (execute() runs at the start of the next step).
    calculate();
}

void MoleFractions::calculate() {
    const thermo::FluidThermo& th = *host_.thermo();
    const thermo::FluidThermo::MixtureView mv = th.mixtureView();
    for (label i = 0; i < th.nSpecies(); ++i) {
        const scalar Wk = th.settings().speciesProps[static_cast<std::size_t>(i)].W;
        fv::volScalarField& X = *X_[static_cast<std::size_t>(i)];
        const fv::volScalarField& Y = th.Y(i);
        moleFraction(X.internal().size(), mv, false, Y.internal().data(), Wk, X.internal().data());
        moleFraction(X.boundary().size(), mv, true, Y.boundary().data(), Wk, X.boundary().data());
    }
}

void MoleFractions::execute() { calculate(); }

std::vector<io::FieldData> MoleFractions::writeData() const {
    std::vector<io::FieldData> out;
    for (const auto& X : X_) out.push_back(solvers::toFieldData(*X, dims_, "calculated"));
    return out;
}

// ============================================================== specieReactionRates

SpecieReactionRates::SpecieReactionRates(Host& host, std::string name, const io::Dictionary& dict, bool rho)
    : FunctionObject(host, std::move(name), dict), rho_(rho) {
    const thermo::FluidThermo* th = host.thermo();
    const bool ok = th && th->multiComponent() && !th->unburnt() && (rho ? !th->psiThermo() : th->psiThermo());
    if (!ok) {
        throw std::runtime_error(dict.path() + ": cannot find the chemistry model of a " +
                                 (rho ? "rhoReactionThermo" : "psiReactionThermo"));
    }
    if (!host.chemistry()) {
        io::refuse("functionObjects", dict.path() + ": " + type() + " needs the chemistry switched on");
    }
    const std::string regionType = dict.getOrDefault<std::string>("regionType", "all");
    const label nc = host.context().mesh().nCells();
    if (regionType == "all") {
        region_ = "all region0";
        cells_.resize(static_cast<std::size_t>(nc));
        std::iota(cells_.begin(), cells_.end(), 0);
    } else if (regionType == "cellZone") {
        all_ = false;
        const std::string zn = dict.get<std::string>("name");
        region_ = "cellZone " + zn;
        const io::Zone* zone = nullptr;
        for (const auto& z : host.caseRef().meshExtras().cellZones)
            if (z.name == zn) zone = &z;
        if (!zone) throw std::runtime_error(dict.path() + ": cannot find cellZone " + zn);
        cells_ = zone->labels;
    } else {
        throw std::runtime_error(dict.path() + ": regionType " + regionType + " is not supported (all, cellZone)");
    }
    const auto& V = host.context().mesh().hostGeometry().cellVolumes;
    nCells_ = parallel::sum(static_cast<long long>(cells_.size()));
    double v = 0;
    for (label c : cells_) v += V[static_cast<std::size_t>(c)];
    volume_ = parallel::sum(static_cast<scalar>(v));
}

void SpecieReactionRates::write() {
    const thermo::FluidThermo& th = *host_.thermo();
    const thermo::Chemistry& chem = *host_.chemistry();
    const label nSpecie = th.nSpecies();
    const label nReaction = chem.nReactions();
    DatFile& file = this->file(type());
    if (file.os().tellp() == 0) {
        file.header("Specie reaction rates");
        file.headerValue("Region", region_);
        file.headerValue("Cells", std::to_string(nCells_));
        file.headerValue("Volume", file.fmt(volume_));
        file.headerValue("nSpecie", std::to_string(nSpecie));
        file.headerValue("nReaction", std::to_string(nReaction));
        std::vector<std::string> cols{"Reaction"};
        for (label k = 0; k < nSpecie; ++k) cols.push_back(th.Y(k).name());
        file.columns(cols);
    }
    const auto& V = host_.context().mesh().hostGeometry().cellVolumes;
    const label nc = host_.context().mesh().nCells();
    Array<scalar> omega(nc);
    for (label r = 0; r < nReaction; ++r) {
        chem.reactionRate(r, omega.data());
        const std::vector<scalar> w = omega.toHost();
        file.time(host_.timeName());
        file.os() << "\t" << r;
        for (label k = 0; k < nSpecie; ++k) {
            const double Wk = th.settings().speciesProps[static_cast<std::size_t>(k)].W;
            double sum = 0;
            for (label c : cells_) {
                const auto i = static_cast<std::size_t>(c);
                sum += V[i] * (w[i] * Wk);
            }
            file << parallel::sum(static_cast<scalar>(sum)) / volume_;
        }
        file.endRow();
    }
    file.os() << "\n\n" << std::flush;
}

// ============================================================== XiReactionRate

XiReactionRate::XiReactionRate(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    for (const char* f : {"b", "Su", "Xi"}) {
        if (!scalarField(f))
            throw std::runtime_error(dict.path() + ": XiReactionRate needs the field " + f + " (XiFoam)");
    }
    const fv::FvContext& ctx = host.context();
    St_ = std::make_unique<fv::volScalarField>(ctx, "St", scalar(0), "calculated");
    wdot_ = std::make_unique<fv::volScalarField>(ctx, "wdot", scalar(0), "calculated");
}

void XiReactionRate::write() {
    const fv::volScalarField& b = *scalarField("b");
    const fv::volScalarField& Su = *scalarField("Su");
    const fv::volScalarField& Xi = *scalarField("Xi");
    const auto G = fv::fvc::grad(b, host_.schemes().grad("grad(b)"));
    xiRates(St_->internal().size(), Xi.internal().data(), Su.internal().data(), G.internal().data(),
            St_->internal().data(), wdot_->internal().data());
    xiRates(St_->boundary().size(), Xi.boundary().data(), Su.boundary().data(), G.boundary().data(),
            St_->boundary().data(), wdot_->boundary().data());
    if (log_) host_.log() << "    Writing turbulent flame-speed field St to " << host_.timeName() << "\n";
    writeField(solvers::toFieldData(*St_, dimsSt_, "calculated"));
    if (log_) host_.log() << "    Writing reaction-rate field wdot to " << host_.timeName() << "\n";
    writeField(solvers::toFieldData(*wdot_, dimsW_, "calculated"));
}

}  // namespace vela::functionObjects
