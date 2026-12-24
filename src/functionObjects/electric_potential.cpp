// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// electricPotential (OpenFOAM v2412 solverFunctionObjects).
#include <ostream>
#include <stdexcept>

#include "types.hpp"
#include "vela/fv/electrostatic_deposition_patch_field.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::functionObjects {

namespace {

constexpr scalar kSmall = scalar(1e-15);
constexpr double kEpsilon0 = 8.8541878128e-12;  // vacuum permittivity (CODATA)

scalar checkedPositive(const io::Dictionary& d, const std::string& key, scalar def, bool required) {
    const scalar v = required ? d.get<scalar>(key) : d.getOrDefault<scalar>(key, def);
    if (v < kSmall) throw std::runtime_error(d.path() + "/" + key + ": must be at least SMALL");
    return v;
}

}  // namespace

ElectricPotential::ElectricPotential(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    sigma_ = checkedPositive(dict, "sigma", 1, false);
    epsilonr_ = checkedPositive(dict, "epsilonr", 1, false);
    Vname_ = dict.getOrDefault<std::string>("V", "electricPotential:V");
    Ename_ = dict.getOrDefault<std::string>("E", "electricPotential:E");
    dict.readIfPresent("nCorr", nCorr_);
    dict.readIfPresent("tolerance", tol_);
    dict.readIfPresent("writeDerivedFields", writeDerived_);
    dict.readIfPresent("electricField", electricField_);
    if (dict.findEntry("fvOptions")) io::refuse("functionObjects", dict.path() + ": electricPotential fvOptions");
    if (dict.isDict("phases")) {
        const io::Dictionary& pd = dict.subDict("phases");
        for (const std::string& k : pd.keys()) {
            if (!pd.isDict(k)) throw std::runtime_error(pd.path() + ": entry " + k + " is not a dictionary");
            const io::Dictionary& s = pd.subDict(k);
            phases_.push_back(k);
            sigmas_.push_back(checkedPositive(s, "sigma", 1, true));
            // epsilonr is read only for the derived fields (as v2412).
            epsilonrs_.push_back(writeDerived_ ? checkedPositive(s, "epsilonr", 1, true) : scalar(1));
            if (!host.findScalarField(k))
                throw std::runtime_error("function object " + name_ + ": no phase-fraction field " + k);
        }
    }
    const io::Case& c = host.caseRef();
    if (!c.hasField(Vname_, host.startTimeName()))
        throw std::runtime_error("function object " + name_ + ": cannot find field file " + host.startTimeName() + "/" +
                                 Vname_);
    data_ = c.readField(Vname_, host.startTimeName());
    V_ = std::make_unique<fv::volScalarField>(solvers::makeVolField<scalar>(host.context(), data_));
    publish(*V_);
    fv::FieldRegistry& r = const_cast<fv::FvContext&>(host.context()).registry();
    if (!r.scalarField(V_->name())) {
        r.add(*V_);
        registered_ = true;
    }
    // The phase fractions the conditions look up by name (v2412's object
    // registry holds every phase; a solver may keep some to itself).
    std::vector<std::string> names = phases_;
    for (label i = 0; i < V_->nPatches(); ++i)
        if (const auto* ed = dynamic_cast<const fv::ElectrostaticDepositionPatchField*>(&V_->patchField(i)))
            names.insert(names.end(), ed->phases().begin(), ed->phases().end());
    for (const std::string& n : names) {
        if (r.scalarField(n)) continue;
        const fv::volScalarField* a = host.findScalarField(n);
        if (!a) throw std::runtime_error("function object " + name_ + ": no phase-fraction field " + n);
        r.add(*a);
        registeredPhases_.push_back(n);
    }
    // As v2412: the boundary conditions are evaluated once at construction.
    V_->correctBoundaryConditions();
}

ElectricPotential::~ElectricPotential() {
    fv::FieldRegistry& r = const_cast<fv::FvContext&>(host_.context()).registry();
    if (registered_) r.remove(V_->name());
    for (const std::string& n : registeredPhases_) r.remove(n);
}

fv::volScalarField ElectricPotential::mixture(const std::vector<scalar>& values, scalar single,
                                              const std::string& name) const {
    const fv::FvContext& ctx = host_.context();
    fv::volScalarField f(ctx, name, single, "calculated");
    if (phases_.empty()) return f;
    std::vector<scalar> ci(static_cast<std::size_t>(ctx.nCells()), 0),
        cb(static_cast<std::size_t>(ctx.nBoundaryFaces()), 0);
    for (std::size_t k = 0; k < phases_.size(); ++k) {
        const fv::volScalarField& a = *host_.findScalarField(phases_[k]);
        std::vector<scalar> ai = a.internalToHost(), ab = a.boundaryToHost();
        for (std::size_t i = 0; i < ci.size(); ++i) ci[i] = k ? ci[i] + ai[i] * values[k] : ai[i] * values[k];
        for (std::size_t i = 0; i < cb.size(); ++i) cb[i] = k ? cb[i] + ab[i] * values[k] : ab[i] * values[k];
    }
    f.setInternal(ci);
    f.boundary().assign(cb);
    return f;
}

void ElectricPotential::execute() {
    if (log_) host_.log() << "electricPotential execute: " << name_ << "\n";
    const fv::FvSchemes& schemes = host_.schemes();
    const fv::volScalarField sigma = mixture(sigmas_, sigma_, "electricPotential:sigma");
    fv::volScalarField& V = *V_;
    const double relax = fv::relaxFactor(host_.caseRef().fvSolution(), "equations", Vname_, false);
    bool converged = false;
    label iter = 0;
    for (label i = 1; i <= nCorr_; ++i) {
        fv::fvScalarMatrix M =
            fv::fvm::laplacian(sigma, V, schemes.laplacian("laplacian(" + sigma.name() + "," + Vname_ + ")"),
                               schemes.grad("grad(" + Vname_ + ")"));
        M.negate();
        if (relax > 0) M.relax(static_cast<scalar>(relax));
        ++iter;
        const auto perf = M.solve(host_.linearSolver(Vname_));
        host_.logSolve(perf);
        converged = !perf.empty() && perf.front().initialResidual < tol_;
        if (converged) break;
    }
    if (converged && log_)
        host_.log() << "electricPotential: " << name_ << ": " << Vname_ << " is converged.\n"
                    << "\tinitial-residual tolerance: " << host_.num(tol_) << "\n\touter iteration: " << iter << "\n";
    if (log_) host_.log() << "\n";
    // v2412 writes its fields itself, after executing (the solver's fields
    // are written before).
    if (host_.writeTime())
        for (const io::FieldData& d : writeData()) writeField(d);
}

std::vector<io::FieldData> ElectricPotential::writeData() const {
    std::vector<io::FieldData> out;
    const fv::FvContext& ctx = host_.context();
    const fv::FvSchemes& schemes = host_.schemes();
    const std::size_t nc = static_cast<std::size_t>(ctx.nCells()), nb = static_cast<std::size_t>(ctx.nBoundaryFaces());
    if (electricField_ || writeDerived_) {
        const fv::volVectorField g = fv::fvc::grad(*V_, schemes.grad("grad(" + Vname_ + ")"));
        std::vector<Vec3> gi = g.internalToHost(), gb = g.boundaryToHost();
        gi.resize(nc);
        auto vec = [&](const std::string& n, const std::vector<Vec3>& ci, const std::vector<Vec3>& cb,
                       const io::DimensionSet& d) {
            fv::volVectorField f(ctx, n, Vec3{}, "calculated");
            f.setInternal(ci);
            f.boundary().assign(cb);
            out.push_back(solvers::toFieldData(f, d, "calculated"));
        };
        if (electricField_) {
            std::vector<Vec3> ei(nc), eb(nb);
            for (std::size_t i = 0; i < nc; ++i) ei[i] = scalar(-1) * gi[i];
            for (std::size_t i = 0; i < nb; ++i) eb[i] = scalar(-1) * gb[i];
            vec(Ename_, ei, eb, io::DimensionSet{{1, 1, -3, 0, 0, -1, 0}});
        }
        if (writeDerived_) {
            const fv::volScalarField sigma = mixture(sigmas_, sigma_, "electricPotential:sigma");
            const fv::volScalarField epsr = mixture(epsilonrs_, epsilonr_, "electricPotential:epsilonr");
            std::vector<scalar> si = sigma.internalToHost(), sb = sigma.boundaryToHost();
            std::vector<scalar> ei = epsr.internalToHost(), eb = epsr.boundaryToHost();
            std::vector<Vec3> ji(nc), jb(nb), di(nc), dbv(nb);
            for (std::size_t i = 0; i < nc; ++i) {
                ji[i] = (-si[i]) * gi[i];
                di[i] = (scalar(kEpsilon0) * ei[i]) * (scalar(-1) * gi[i]);
            }
            for (std::size_t i = 0; i < nb; ++i) {
                jb[i] = (-sb[i]) * gb[i];
                dbv[i] = (scalar(kEpsilon0) * eb[i]) * (scalar(-1) * gb[i]);
            }
            vec("electricPotential:J", ji, jb, io::DimensionSet{{0, -2, 0, 0, 0, 1, 0}});
            // rho = div(D): Gauss linear, boundary values = the cells'.
            fv::volVectorField D(ctx, "D", Vec3{}, "calculated");
            D.setInternal(di);
            D.boundary().assign(dbv);
            const fv::volScalarField rho = fv::fvc::div(fv::fvc::interpolate(D));
            std::vector<scalar> ri = rho.internalToHost();
            ri.resize(nc);
            std::vector<scalar> rb(nb);
            const auto& patches = ctx.patches();
            const PolyMesh& pm = host_.polyMesh();
            const label nInt = ctx.nInternalFaces();
            for (const auto& p : patches)
                for (label f = 0; f < p.size; ++f)
                    rb[static_cast<std::size_t>(p.start - nInt + f)] =
                        ri[static_cast<std::size_t>(pm.owner[static_cast<std::size_t>(p.start + f)])];
            fv::volScalarField R(ctx, "electricPotential:rho", scalar(0), "calculated");
            R.setInternal(ri);
            R.boundary().assign(rb);
            out.push_back(solvers::toFieldData(R, io::DimensionSet{{0, -3, 1, 0, 0, 1, 0}}, "calculated"));
        }
    }
    // electrostaticDeposition walls: their coating thickness (zero
    // elsewhere), written by v2412's condition at write times.
    std::vector<scalar> hb(nb, scalar(0));
    bool any = false;
    for (label i = 0; i < V_->nPatches(); ++i) {
        const auto* ed = dynamic_cast<const fv::ElectrostaticDepositionPatchField*>(&V_->patchField(i));
        if (!ed) continue;
        any = true;
        for (std::size_t k = 0; k < ed->thickness().size(); ++k)
            hb[static_cast<std::size_t>(ed->boundaryStart()) + k] = scalar(ed->thickness()[k]);
    }
    if (any) {
        fv::volScalarField h(ctx, "electrostaticDeposition:h", scalar(0), "calculated");
        h.boundary().assign(hb);
        out.push_back(solvers::toFieldData(h, io::DimensionSet{{0, 1, 0, 0, 0, 0, 0}}, "calculated"));
    }
    out.push_back(solvers::toFieldData(*V_, data_));
    return out;
}

}  // namespace vela::functionObjects
