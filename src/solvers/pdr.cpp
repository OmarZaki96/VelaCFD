// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// PDRFoam (see vela/solvers/pdr.hpp). The equations follow OpenFOAM v1912's
// PDRFoam (rhoEqn.H, UEqn.H, bEqn.H, ftEqn.H, EauEqn.H, EaEqn.H, pEqn.H,
// StCourantNo.H, setDeltaT.H), its basic drag model, the transport XiModel
// with the instability, basicSubGrid, SCOPEBlend, Gulder and SCOPEXiEq XiEq
// models and the instabilityG, basicSubGridG and KTS XiG models, and the
// SCOPE laminar flame speed.
#include "vela/solvers/pdr.hpp"

#include <cmath>
#include <cstdio>
#include <limits>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/models/ras.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/solvers/incompressible.hpp"

namespace vela::solvers {

namespace {

constexpr scalar kSmall = scalar(1e-15);  // OpenFOAM SMALL (double)

// OpenFOAM's scalar min/max (the first argument when the comparison fails).
VELA_HD inline scalar minF(scalar a, scalar b) { return a < b ? a : b; }
VELA_HD inline scalar maxF(scalar a, scalar b) { return a > b ? a : b; }

fv::volScalarField calcField(const fv::FvContext& ctx, const std::string& name) {
    return fv::volScalarField(ctx, name, scalar(0), "calculated");
}

// Value of a plain or dimensioned entry: "x 1;", "x [dims] 1;" or "x x [dims] 1;".
scalar dimensioned(const io::Dictionary& d, const std::string& key) {
    const io::Entry* e = d.findEntry(key);
    if (!e || !e->isStream()) throw std::runtime_error(d.sourceName() + ": " + key + " not found");
    const io::TokenList& t = e->stream();
    for (auto it = t.rbegin(); it != t.rend(); ++it) {
        if (it->isNumber()) return static_cast<scalar>(it->number());
        if (it->isPunct(']')) break;
    }
    throw std::runtime_error(d.sourceName() + ": cannot read a value for " + key);
}

// inv of a symmetric tensor in OpenFOAM's operation order (adjugate over
// the determinant).
VELA_HD inline SymmTensor invSymm(const SymmTensor& s) {
    const scalar d = s.xx * s.yy * s.zz + s.xy * s.yz * s.xz + s.xz * s.xy * s.yz - s.xx * s.yz * s.yz -
                     s.xy * s.xy * s.zz - s.xz * s.yy * s.xz;
    return SymmTensor{s.yy * s.zz - s.yz * s.yz, s.xz * s.yz - s.xy * s.zz, s.xy * s.yz - s.xz * s.yy,
                      s.xx * s.zz - s.xz * s.xz, s.xy * s.xz - s.xx * s.yz, s.xx * s.yy - s.xy * s.xy} /
           d;
}

VELA_HD inline scalar uTu(const Vec3& u, const SymmTensor& t) { return dot(dot(u, t), u); }

// SCOPE polynomial a0 (1 + x (a1 + x (a2 + ... ))) with x = phi - 1.
VELA_HD inline scalar polyPhi(scalar phi, const PDRSolver::ScopePoly& a) {
    const scalar x = phi - scalar(1);
    return a.a[0] * (scalar(1) + x * (a.a[1] + x * (a.a[2] + x * (a.a[3] + x * (a.a[4] + x * (a.a[5] + x * a.a[6]))))));
}

VELA_HD inline scalar scopeSuRef(const PDRSolver::Scope& s, scalar phi) {
    if (phi < s.LFL || phi > s.UFL) return 0;
    if (phi < s.SuL.ll) return s.SuL.llv * (phi - s.LFL) / (s.SuL.ll - s.LFL);
    if (phi > s.SuU.ul) return s.SuU.ulv * (s.UFL - phi) / (s.UFL - s.SuU.ul);
    if (phi < s.SuL.lu) return polyPhi(phi, s.SuL);
    if (phi > s.SuU.lu) return polyPhi(phi, s.SuU);
    return std::numeric_limits<scalar>::quiet_NaN();  // OpenFOAM: fatal error
}

VELA_HD inline scalar scopeMaOf(const PDRSolver::Scope& s, scalar phi) {
    if (phi < s.MaL.ll) return s.MaL.llv;
    if (phi > s.MaU.ul) return s.MaU.ulv;
    if (phi < s.SuL.lu) return polyPhi(phi, s.MaL);
    if (phi > s.SuU.lu) return polyPhi(phi, s.MaU);
    return std::numeric_limits<scalar>::quiet_NaN();  // OpenFOAM: fatal error
}

PDRSolver::ScopePoly readPoly(const io::Dictionary& d) {
    PDRSolver::ScopePoly p;
    const auto c = d.get<std::vector<double>>("coefficients");
    if (c.size() != 7) throw std::runtime_error(d.sourceName() + ": SCOPE coefficients need 7 values");
    for (int i = 0; i < 7; ++i) p.a[i] = static_cast<scalar>(c[i]);
    p.ll = static_cast<scalar>(d.get<double>("lowerLimit"));
    p.ul = static_cast<scalar>(d.get<double>("upperLimit"));
    p.llv = polyPhi(p.ll, p);
    p.ulv = polyPhi(p.ul, p);
    p.lu = 0;
    return p;
}

// XiEq model tree: "XiEqModel <type>;" with "<type>Coeffs { ... }" in d.
std::unique_ptr<PDRSolver::ModelNode> readXiEq(const io::Dictionary& d) {
    auto n = std::make_unique<PDRSolver::ModelNode>();
    n->type = d.get<std::string>("XiEqModel");
    const io::Dictionary& c = d.subDict(n->type + "Coeffs");
    if (n->type == "instability") {
        n->c1 = dimensioned(c, "XiEqIn");
        n->sub.push_back(readXiEq(c));
    } else if (n->type == "basicSubGrid") {
        n->sub.push_back(readXiEq(c));
    } else if (n->type == "SCOPEBlend") {
        n->sub.push_back(readXiEq(c.subDict("XiEqModelL")));
        n->sub.push_back(readXiEq(c.subDict("XiEqModelH")));
    } else if (n->type == "Gulder") {
        n->c1 = dimensioned(c, "XiEqCoef");
        n->c2 = dimensioned(c, "uPrimeCoef");
        n->schelkin = c.get<bool>("subGridSchelkin");
    } else if (n->type == "SCOPEXiEq") {
        n->c1 = dimensioned(c, "XiEqCoef");
        n->c2 = dimensioned(c, "XiEqExp");
        n->c3 = dimensioned(c, "lCoef");
        n->c4 = dimensioned(c, "uPrimeCoef");
        n->schelkin = c.get<bool>("subGridSchelkin");
    } else {
        io::refuse("PDRProperties",
                   "XiEqModel " + n->type + " (instability, basicSubGrid, SCOPEBlend, Gulder, SCOPEXiEq)");
    }
    return n;
}

// XiG model tree: "XiGModel <type>;" with "<type>Coeffs { ... }" in d.
std::unique_ptr<PDRSolver::ModelNode> readXiG(const io::Dictionary& d) {
    auto n = std::make_unique<PDRSolver::ModelNode>();
    n->type = d.get<std::string>("XiGModel");
    const io::Dictionary& c = d.subDict(n->type + "Coeffs");
    if (n->type == "instabilityG") {
        n->c1 = dimensioned(c, "GIn");
        n->c2 = dimensioned(c, "lambdaIn");
        n->sub.push_back(readXiG(c));
    } else if (n->type == "basicSubGridG") {
        n->c1 = dimensioned(c, "k1");
        n->sub.push_back(readXiG(c));
    } else if (n->type == "KTS") {
        n->c1 = dimensioned(c, "GEtaCoef");
    } else {
        io::refuse("PDRProperties", "XiGModel " + n->type + " (instabilityG, basicSubGridG, KTS)");
    }
    return n;
}

// Constraint patches (coupled, symmetry, wedge) take the new cell values
// after a diagonal solve; the others keep theirs.
void evaluateConstraintPatches(fv::volScalarField& f) {
    f.evaluateCoupled();
    for (label i = 0; i < f.nPatches(); ++i) {
        const fv::PatchField<scalar>& pf = f.patchField(i);
        const std::string t = pf.type();
        if (pf.size() > 0 && (t == "symmetryPlane" || t == "symmetry" || t == "wedge"))
            pf.evaluate(f.internal().data(), f.boundary().data());
    }
    f.updateGhosts();
}

// Pointers to the cell (pass 0) or boundary (pass 1) values of a field.
template <class T>
const T* side(const fv::VolField<T>& f, bool cells) {
    return cells ? f.internal().data() : f.boundary().data();
}
template <class T>
T* sideW(fv::VolField<T>& f, bool cells) {
    return cells ? f.internal().data() : f.boundary().data();
}

}  // namespace

template <class T>
std::unique_ptr<fv::VolField<T>> PDRSolver::readObstacleField(const std::string& name) {
    // OpenFOAM reads them from the mesh's faces instance: constant/ when the
    // mesh is there, else the start time.
    log_ << "Reading field " << name << "\n\n";
    const std::string dir = case_.hasField(name, "constant") ? "constant" : time_->timeName();
    const io::FieldData d = case_.readField(name, dir);
    return std::make_unique<fv::VolField<T>>(makeVolField<T>(*ctx_, d));
}

PDRSolver::PDRSolver(const std::string& caseDir, std::ostream& log) : XiSolver(caseDir, log, false, false, true) {
    if (!dynamic_cast<models::PDRkEpsilon*>(turbulence_.get()))
        io::refuse("momentumTransport", "PDRFoam needs the RAS model PDRkEpsilon");
    if (!mrf_->empty()) io::refuse("MRFProperties", "PDRFoam: MRF is not supported yet");
    if (!fvOptions_->options().empty()) io::refuse("fvOptions", "PDRFoam: fvOptions are not supported yet");
    if (thermo_->he().name() != "ha" && thermo_->he().name() != "h")
        io::refuse("thermophysicalProperties", "PDRFoam: only the absolute enthalpy (ha) is supported yet");
    if (flameSpeedModel_ != "SCOPE")
        io::refuse("combustionProperties",
                   "PDRFoam: laminarFlameSpeedCorrelation " + flameSpeedModel_ + " (only SCOPE is supported yet)");
    for (const std::string term : {"ddt(rho)", "ddt(rho,U)", "ddt(psi,p)", "ddt(rho,K)", "ddt(p)"}) {
        const DdtCoeffs k = ddtCoeffs(term);
        if (k.backward || k.rDtCells || crankNicolson(term))
            io::refuse("ddtSchemes", "PDRFoam: only the Euler scheme is supported yet (" + term + ")");
    }
    mvXi_ = true;
    readGravity();

    betav_ = readObstacleField<scalar>("betav");
    Lobs_ = readObstacleField<scalar>("Lobs");
    CT_ = readObstacleField<SymmTensor>("CT");
    Nv_ = readObstacleField<scalar>("Nv");
    nsv_ = readObstacleField<SymmTensor>("nsv");

    // constant/PDRProperties.
    io::ParseOptions po = case_.parseOptions();
    const std::string file = case_.constantDir() + "/PDRProperties";
    thread_local io::Dictionary pdrDict;
    pdrDict = io::readDictionary(file, po);
    const io::Dictionary& pd = pdrDict;
    const std::string dragModel = pd.get<std::string>("PDRDragModel");
    if (dragModel != "basic") io::refuse("PDRProperties", "PDRDragModel " + dragModel + " (basic)");
    {
        const io::Dictionary& c = pd.subDict("basicCoeffs");
        drag_ = c.get<bool>("drag");
        Csu_ = dimensioned(c, "Csu");
        Csk_ = dimensioned(c, "Csk");
        Aw_ = readObstacleField<scalar>("Aw");
        CR_ = readObstacleField<SymmTensor>("CR");
    }
    const std::string xiModel = pd.get<std::string>("XiModel");
    if (xiModel != "transport") io::refuse("PDRProperties", "XiModel " + xiModel + " (transport)");
    XiShapeCoef_ = dimensioned(pd.subDict("transportCoeffs"), "XiShapeCoef");
    XiEqModel_ = readXiEq(pd);
    XiGModel_ = readXiG(pd);
    // basicSubGrid reads B.
    std::function<bool(const ModelNode&)> hasSubGrid = [&](const ModelNode& n) {
        if (n.type == "basicSubGrid") return true;
        for (const auto& s : n.sub)
            if (hasSubGrid(*s)) return true;
        return false;
    };
    if (hasSubGrid(*XiEqModel_)) B_ = readObstacleField<SymmTensor>("B");

    // activePressureForceBaffleVelocity walls (a zero fixedValue for U; the
    // face areas are handled here). The initial areas are the mesh's.
    {
        const FvMesh& fm = *mesh_;
        const std::vector<Vec3>& Sf = fm.hostGeometry().faceAreas;
        const auto patchIndex = [&](const std::string& name) {
            for (std::size_t i = 0; i < fm.patches().size(); ++i)
                if (fm.patches()[i].name == name) return static_cast<label>(i);
            throw std::runtime_error("activePressureForceBaffleVelocity: no patch " + name);
        };
        const auto slice = [&](label patchi) {
            const Patch& pt = fm.patches()[patchi];
            return std::vector<Vec3>(Sf.begin() + pt.start, Sf.begin() + pt.start + pt.size);
        };
        for (std::size_t i = 0; i < Udata_.patches.size(); ++i) {
            const io::PatchFieldData& pf = Udata_.patches[i];
            if (pf.type != "activePressureForceBaffleVelocity") continue;
            const io::Dictionary& d = pf.dict;
            ActiveBaffle b;
            b.wall = static_cast<label>(i);
            b.pName = d.getOrDefault<std::string>("p", "p");
            b.cyc = patchIndex(d.get<std::string>("cyclicPatch"));
            if (fm.patches()[b.cyc].type != "cyclic")
                io::refuse("activePressureForceBaffleVelocity",
                           "patch " + pf.name + ": cyclicPatch " + fm.patches()[b.cyc].name + " is not a cyclic patch");
            b.nbr = patchIndex(fm.patches()[b.cyc].coupling.neighbourPatch);
            if (b.pName != p_->name())
                io::refuse("activePressureForceBaffleVelocity",
                           "patch " + pf.name + ": p " + b.pName + " (only the solved pressure is supported)");
            b.openFraction = static_cast<scalar>(d.get<double>("openFraction"));
            b.openingTime = static_cast<scalar>(d.get<double>("openingTime"));
            b.maxOpenFractionDelta = static_cast<scalar>(d.get<double>("maxOpenFractionDelta"));
            b.minThresholdValue = static_cast<scalar>(d.get<double>("minThresholdValue"));
            b.forceBased = d.get<bool>("forceBased");
            b.opening = d.get<bool>("opening");
            if (fm.patches()[b.wall].size > 0) {
                b.initWallSf = slice(b.wall);
                b.initCyclicSf = slice(b.cyc);
                b.nbrCyclicSf = slice(b.nbr);
            }
            baffles_.push_back(std::move(b));
        }
    }

    // SCOPE: the fuel file (relative to the case) holds SCOPECoeffs.
    {
        std::string fuelFile = combustionDict_.get<std::string>("fuelFile");
        if (!fuelFile.empty() && fuelFile[0] != '/') fuelFile = case_.dir() + "/" + fuelFile;
        thread_local io::Dictionary fuelDict;
        fuelDict = io::readDictionary(fuelFile, po);
        const io::Dictionary* sc = fuelDict.findDict("SCOPECoeffs");
        const io::Dictionary& c = sc ? *sc : fuelDict;
        Scope& s = scope_;
        s.LFL = static_cast<scalar>(c.found("lowerFlammabilityLimit") ? c.get<double>("lowerFlammabilityLimit")
                                                                      : c.get<double>("lowerFlamabilityLimit"));
        s.UFL = static_cast<scalar>(c.found("upperFlammabilityLimit") ? c.get<double>("upperFlammabilityLimit")
                                                                      : c.get<double>("upperFlamabilityLimit"));
        s.SuL = readPoly(c.subDict("lowerSuPolynomial"));
        s.SuU = readPoly(c.subDict("upperSuPolynomial"));
        s.Texp = static_cast<scalar>(c.get<double>("Texp"));
        s.pexp = static_cast<scalar>(c.get<double>("pexp"));
        s.MaL = readPoly(c.subDict("lowerMaPolynomial"));
        s.MaU = readPoly(c.subDict("upperMaPolynomial"));
        s.SuL.ll = std::max(s.SuL.ll, s.LFL) + kSmall;
        s.SuU.ul = std::min(s.SuU.ul, s.UFL) - kSmall;
        s.SuL.lu = scalar(0.5) * (s.SuL.ul + s.SuU.ll);
        s.SuU.lu = s.SuL.lu - kSmall;
        s.MaL.lu = scalar(0.5) * (s.MaL.ul + s.MaU.ll);
        s.MaU.lu = s.MaL.lu - kSmall;
    }

    // Patch-local index of each boundary face.
    {
        std::vector<label> loc(ctx_->nBoundaryFaces(), 0);
        for (label i = 0; i < U_->nPatches(); ++i) {
            const fv::PatchField<Vec3>& pf = U_->patchField(i);
            for (label k = 0; k < pf.size(); ++k) loc[pf.boundaryStart() + k] = k;
        }
        bLocal_.assign(loc);
    }

    Db_ = std::make_unique<fv::volScalarField>(muEff());
    mgb_ = std::make_unique<fv::volScalarField>(calcField(*ctx_, "mgb"));
    invA_ = std::make_unique<fv::VolField<SymmTensor>>(*ctx_, "invA", SymmTensor{}, "calculated");

    auto* ke = dynamic_cast<models::PDRkEpsilon*>(turbulence_.get());
    models::PDRkEpsilon::PDRInputs in;
    in.betav = betav_.get();
    in.Lobs = Lobs_.get();
    in.Gk = [this] { return dragGk(); };
    ke->setPDRInputs(std::move(in));
}

PDRSolver::~PDRSolver() = default;

// ------------------------------------------------------------------ models

Array<scalar> PDRSolver::dragGk() const {
    // basic: (0.5 rho) |U| (U & CT & U) + Csk betav muEff Aw^2 |U|^2.
    const label nc = ctx_->nCells();
    Array<scalar> out(nc);
    scalar* o = out.data();
    if (!drag_) {
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = 0; });
        return out;
    }
    const fv::volScalarField mu = muEff();
    const scalar* r = rho_->internal().data();
    const Vec3* u = U_->internal().data();
    const SymmTensor* ct = CT_->internal().data();
    const scalar* bv = betav_->internal().data();
    const scalar* me = mu.internal().data();
    const scalar* aw = Aw_->internal().data();
    const scalar Csk = Csk_;
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar mU = mag(u[c]);
            o[c] = ((scalar(0.5) * r[c]) * mU) * uTu(u[c], ct[c]) +
                   (((Csk * bv[c]) * me[c]) * (aw[c] * aw[c])) * dot(u[c], u[c]);
        });
    return out;
}

void PDRSolver::scopeFlameSpeed(fv::volScalarField& Su0) const {
    // Su0 = SuRef(phi) (Tu/300)^Texp (p/1.013e5)^pexp, phi = stoic ft/(1 - ft).
    const Scope s = scope_;
    const bool hasFt = ftIndex_ >= 0;
    const scalar stoic = thermo_->settings().stoicRatio, phi0 = equivalenceRatio_;
    for (int pass = 0; pass < 2; ++pass) {
        const bool cells = pass == 0;
        const scalar* p = side(thermoPressure(), cells);
        const scalar* Tu = side(thermo_->Tu(), cells);
        const scalar* ft = hasFt ? side(thermo_->Y(ftIndex_), cells) : nullptr;
        scalar* o = sideW(Su0, cells);
        parallel_for(
            cells ? ctx_->nCells() : ctx_->nBoundaryFaces(), VELA_LAMBDA(label i) {
                const scalar phi = ft ? stoic * ft[i] / (scalar(1) - ft[i]) : phi0;
                o[i] = scopeSuRef(s, phi) * std::pow(Tu[i] / scalar(300), s.Texp) *
                       std::pow(p[i] / scalar(1.013e5), s.pexp);
            });
    }
}

void PDRSolver::scopeMa(Array<scalar>& c, Array<scalar>& b) const {
    const Scope s = scope_;
    const bool hasFt = ftIndex_ >= 0;
    const scalar stoic = thermo_->settings().stoicRatio, phi0 = equivalenceRatio_;
    c = Array<scalar>(ctx_->nCells());
    b = Array<scalar>(ctx_->nBoundaryFaces());
    for (int pass = 0; pass < 2; ++pass) {
        const bool cells = pass == 0;
        const scalar* ft = hasFt ? side(thermo_->Y(ftIndex_), cells) : nullptr;
        scalar* o = cells ? c.data() : b.data();
        parallel_for(
            cells ? ctx_->nCells() : ctx_->nBoundaryFaces(),
            VELA_LAMBDA(label i) { o[i] = scopeMaOf(s, ft ? stoic * ft[i] / (scalar(1) - ft[i]) : phi0); });
    }
}

void PDRSolver::xiEq(const ModelNode& m, Array<scalar>& outC, Array<scalar>& outB) const {
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    const FvMeshView mv = ctx.mesh().view();
    const fv::volScalarField& kF = *turbulence_->findField("k");
    const fv::volScalarField& eF = *turbulence_->findField("epsilon");
    outC = Array<scalar>(nc);
    outB = Array<scalar>(nb);
    if (m.type == "instability" || m.type == "basicSubGrid" || m.type == "SCOPEBlend") {
        Array<scalar> c0, b0, c1, b1;
        xiEq(*m.sub[0], c0, b0);
        if (m.type == "SCOPEBlend") xiEq(*m.sub[1], c1, b1);
        for (int pass = 0; pass < 2; ++pass) {
            const bool cells = pass == 0;
            const scalar* t = cells ? c0.data() : b0.data();
            const scalar* h = m.type == "SCOPEBlend" ? (cells ? c1.data() : b1.data()) : nullptr;
            const scalar* k = side(kF, cells);
            const Vec3* U = side(*U_, cells);
            const SymmTensor* B = B_ ? side(*B_, cells) : nullptr;
            const scalar* Nv = cells ? Nv_->internal().data() : nullptr;
            const SymmTensor* nsv = cells ? nsv_->internal().data() : nullptr;
            scalar* o = cells ? outC.data() : outB.data();
            const scalar in = m.c1;
            const int kind = m.type == "instability" ? 0 : m.type == "basicSubGrid" ? 1 : 2;
            parallel_for(
                cells ? nc : nb, VELA_LAMBDA(label i) {
                    if (kind == 0) {
                        o[i] = in / t[i] + t[i];
                    } else if (kind == 2) {
                        const scalar l = scalar(1) / t[i], hh = scalar(1) / h[i];
                        o[i] = std::pow((l * l) * (l * l) + (hh * hh) * (hh * hh), scalar(-0.25));
                    } else {
                        // basicSubGrid: N and ns are zero on the boundary.
                        const scalar magU = mag(U[i]);
                        const Vec3 Uhat = U[i] / (mag(U[i]) + scalar(1e-4));
                        scalar N = 0, nsU = 0;
                        if (Nv) {
                            const scalar Cw = std::pow(mv.V[i], scalar(2.0 / 3.0));
                            N = Nv[i] * Cw;
                            nsU = uTu(Uhat, nsv[i] * Cw);
                        }
                        const scalar n = maxF(N - nsU, scalar(1e-4));
                        const scalar bb = uTu(Uhat, B[i]) / std::sqrt(n);
                        const scalar up = std::sqrt((scalar(2.0) / scalar(3.0)) * k[i]);
                        const scalar XiSubEq =
                            scalar(1) + maxF(scalar(2.2) * std::sqrt(bb),
                                             minF(scalar(0.34) * magU / up * std::sqrt(bb), scalar(1.6))) *
                                            minF(n, scalar(1));
                        o[i] = XiSubEq * t[i];
                    }
                });
        }
        return;
    }
    // Gulder and SCOPEXiEq: the sub-grid Schelkin effect adds to u' in the
    // cells.
    const bool scopeXi = m.type == "SCOPEXiEq";
    const scalar uPrimeCoef = scopeXi ? m.c4 : m.c2;
    Array<scalar> dUp;
    if (m.schelkin) {
        dUp = Array<scalar>(nc);
        scalar* o = dUp.data();
        const Vec3* U = U_->internal().data();
        const SymmTensor* CT = CT_->internal().data();
        const scalar* Nv = Nv_->internal().data();
        const SymmTensor* nsv = nsv_->internal().data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar Cw = std::pow(mv.V[c], scalar(2.0 / 3.0));
                const Vec3 Uhat = U[c] / (mag(U[c]) + scalar(1e-4));
                const scalar nr = std::sqrt(maxF(Nv[c] * Cw - uTu(Uhat, nsv[c] * Cw), scalar(1e-4)));
                const scalar cellWidth = std::pow(mv.V[c], scalar(1.0 / 3.0));
                const scalar upLocal = uPrimeCoef * std::sqrt(uTu(U[c], CT[c]) * cellWidth);
                o[c] = upLocal * (maxF(scalar(1), std::pow(nr, scalar(0.5))) - scalar(1));
            });
    }
    const fv::volScalarField muu = thermo_->muu();
    const fv::volScalarField rhou = thermo_->rhou();
    Array<scalar> MaC, MaB;
    if (scopeXi) scopeMa(MaC, MaB);
    const scalar SuMin = SuMin_;
    const scalar c1 = m.c1, c2 = m.c2, c3 = m.c3;
    const scalar lc = c3 * std::sqrt(scalar(3.0) / scalar(2.0));
    for (int pass = 0; pass < 2; ++pass) {
        const bool cells = pass == 0;
        const scalar* k = side(kF, cells);
        const scalar* e = side(eF, cells);
        const scalar* mu = side(muu, cells);
        const scalar* ru = side(rhou, cells);
        const scalar* su = side(*Su_, cells);
        const scalar* du = cells && m.schelkin ? dUp.data() : nullptr;
        const scalar* ma = scopeXi ? (cells ? MaC.data() : MaB.data()) : nullptr;
        const scalar* maCells = scopeXi ? MaC.data() : nullptr;
        const label* loc = bLocal_.data();
        scalar* o = cells ? outC.data() : outB.data();
        parallel_for(
            cells ? nc : nb, VELA_LAMBDA(label i) {
                scalar up = std::sqrt((scalar(2.0) / scalar(3.0)) * k[i]);
                if (du) up += du[i];
                if (!scopeXi) {
                    // Gulder
                    const scalar tauEta = std::sqrt(std::abs(mu[i] / (ru[i] * e[i])));
                    const scalar Reta = up / (std::sqrt(e[i] * tauEta) + scalar(1e-8));
                    o[i] = scalar(1) + c1 * std::sqrt(up / (su[i] + SuMin)) * Reta;
                    return;
                }
                // SCOPEXiEq
                const scalar l = ((lc * up) * k[i]) / e[i];
                const scalar Rl = ((up * l) * ru[i]) / mu[i];
                const scalar upBySu = up / (su[i] + SuMin);
                const scalar K = scalar(0.157) * upBySu / std::sqrt(Rl);
                // v1912 tests the boundary faces with the CELL value at the
                // patch-local face index.
                const scalar test = cells ? ma[i] : maCells[loc[i]];
                o[i] = test > scalar(0.01) ? c1 * std::pow(K * ma[i], -c2) * upBySu : scalar(0);
            });
    }
}

void PDRSolver::xiG(const ModelNode& m, Array<scalar>& outC, Array<scalar>& outB) const {
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    const FvMeshView mv = ctx.mesh().view();
    if (m.type == "KTS") {
        outC = Array<scalar>(nc);
        outB = Array<scalar>(nb);
        const fv::volScalarField& eF = *turbulence_->findField("epsilon");
        const fv::volScalarField muu = thermo_->muu();
        const fv::volScalarField rhou = thermo_->rhou();
        const scalar G = m.c1;
        for (int pass = 0; pass < 2; ++pass) {
            const bool cells = pass == 0;
            const scalar* e = side(eF, cells);
            const scalar* mu = side(muu, cells);
            const scalar* ru = side(rhou, cells);
            scalar* o = cells ? outC.data() : outB.data();
            parallel_for(
                cells ? nc : nb, VELA_LAMBDA(label i) { o[i] = G / std::sqrt(std::abs(mu[i] / (ru[i] * e[i]))); });
        }
        return;
    }
    xiG(*m.sub[0], outC, outB);
    if (m.type == "basicSubGridG") {
        scalar* o = outC.data();
        const Vec3* U = U_->internal().data();
        const scalar* Nv = Nv_->internal().data();
        const scalar* L = Lobs_->internal().data();
        const scalar k1 = m.c1;
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                if (Nv[c] * std::pow(mv.V[c], scalar(2.0 / 3.0)) > scalar(1e-3)) o[c] += k1 * mag(U[c]) / L[c];
            });
        return;
    }
    // instabilityG
    const scalar GIn = m.c1;
    for (int pass = 0; pass < 2; ++pass) {
        scalar* o = pass == 0 ? outC.data() : outB.data();
        parallel_for(pass == 0 ? nc : nb, VELA_LAMBDA(label i) { o[i] = GIn * GIn / (GIn + o[i]) + o[i]; });
    }
}

void PDRSolver::xiGDb(const ModelNode& m, Array<scalar>& outC, Array<scalar>& outB) const {
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    if (m.type == "KTS") {
        const fv::volScalarField mu = muEff();
        outC = mu.internal().clone();
        outB = mu.boundary().clone();
        return;
    }
    xiGDb(*m.sub[0], outC, outB);
    const bool subGrid = m.type == "basicSubGridG";
    const scalar lambdaIn = m.c2;
    for (int pass = 0; pass < 2; ++pass) {
        const bool cells = pass == 0;
        const scalar* r = side(*rho_, cells);
        const scalar* su = side(*Su_, cells);
        const scalar* xi = side(*Xi_, cells);
        const scalar* mg = side(*mgb_, cells);
        const scalar* L = side(*Lobs_, cells);
        scalar* o = cells ? outC.data() : outB.data();
        parallel_for(
            cells ? nc : nb, VELA_LAMBDA(label i) {
                const scalar a = ((r[i] * su[i]) * (xi[i] - scalar(1))) * mg[i];
                if (subGrid) {
                    o[i] = o[i] + ((a * (scalar(0.5) * L[i])) * L[i]) / (mg[i] * L[i] + scalar(1));
                } else {
                    o[i] = o[i] + (a * (scalar(0.5) * lambdaIn)) / (mg[i] + scalar(1) / lambdaIn);
                }
            });
    }
}

// ------------------------------------------------------------------ ddt

void PDRSolver::addRhoDdt(fv::fvScalarMatrix& eqn, const fv::volScalarField& psi) {
    // betav*fvm::ddt(rho, psi): every transported scalar of PDRFoam (and
    // PDRkEpsilon's k and epsilon) carries the porosity.
    fv::fvScalarMatrix t(const_cast<fv::volScalarField&>(psi));
    XiSolver::addRhoDdt(t, psi);
    const scalar* bv = betav_->internal().data();
    const scalar* td = t.ldu().diag().data();
    const scalar* ts = t.source().data();
    scalar* D = eqn.ldu().diag().data();
    scalar* S = eqn.source().data();
    parallel_for(
        ctx_->nCells(), VELA_LAMBDA(label c) {
            D[c] += td[c] * bv[c];
            S[c] += ts[c] * bv[c];
        });
}

void PDRSolver::solveContinuityPDR() {
    // OpenFOAM's diagonal solver reads the controls of solvers/rho(Final)
    // without using them.
    if (const io::Dictionary* sv = case_.fvSolution().findDict("solvers"))
        for (const char* n : {"rho", "rhoFinal"})
            if (const io::Entry* e = sv->findEntry(n); e && e->isDict())
                for (const io::Entry* x : e->dict().entries()) x->markUsed();
    // rhoEqn.H: betav*fvm::ddt(rho) + fvc::div(phi) = 0 (Euler).
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells();
    const FvMeshView m = ctx.mesh().view();
    rho0_.ensure0(rho_->internal(), rho_->boundary());
    const DdtCoeffs k = ddtCoeffs("ddt(rho)");
    const fv::volScalarField divPhi = fv::fvc::div(*phi_);
    const scalar* dp = divPhi.internal().data();
    const scalar* r0 = rho0_.c0.data();
    const scalar* bv = betav_->internal().data();
    scalar* r = rho_->internal().data();
    const scalar rDt = k.rDt;
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar V = m.V[c];
            const scalar D = (rDt * V) * bv[c];
            scalar S = ((rDt * r0[c]) * m.V0[c]) * bv[c];
            S -= V * dp[c];
            r[c] = S / D;
        });
    evaluateConstraintPatches(*rho_);
    linalg::SolverPerformance perf;
    perf.solverName = "diagonal";
    perf.fieldName = rho_->name();
    perf.converged = true;
    logSolve({perf});
}

// ------------------------------------------------------------------ momentum

void PDRSolver::updateActiveBaffles() {
    const long long ti = time_->timeIndex();
    FvMesh& fm = *mesh_;
    std::vector<scalar> pc;
    for (ActiveBaffle& b : baffles_) {
        if (b.curTimeIndex == ti) continue;
        if (pc.empty()) pc = p_->internal().toHost();
        const std::vector<Patch>& pp = polyMesh_->patches;
        const std::vector<label>& own = polyMesh_->owner;
        const Patch& cp = pp[b.cyc];
        const Patch& np = pp[b.nbr];
        scalar valueDiff = 0;
        // This side (p*area), then the other side, both with this side's
        // initial areas.
        for (label f = 0; f < static_cast<label>(b.initCyclicSf.size()); ++f)
            valueDiff += pc[own[cp.start + f]] * mag(b.initCyclicSf[f]);
        for (label f = 0; f < np.size; ++f) valueDiff -= pc[own[np.start + f]] * mag(b.initCyclicSf[f]);
        const Patch& wp = fm.patches()[b.wall];
        const std::vector<Vec3>& Sf = fm.hostGeometry().faceAreas;
        if (!b.forceBased) {
            scalar sumMagSf = 0;
            for (label f = 0; f < wp.size; ++f) sumMagSf += mag(Sf[wp.start + f]);
            valueDiff = valueDiff / sumMagSf;
        }
        log_ << (b.forceBased ? "Force difference = " : "Area-averaged pressure difference = ") << num(valueDiff)
             << "\n";
        if (std::abs(valueDiff) > std::abs(b.minThresholdValue) || b.activated) {
            b.openFraction =
                std::max(std::min(b.openFraction + std::min(static_cast<scalar>(time_->deltaT()) / b.openingTime,
                                                            b.maxOpenFractionDelta),
                                  scalar(1) - scalar(1e-6)),
                         scalar(1e-6));
            b.activated = true;
        } else {
            b.openFraction = std::max(std::min(scalar(1) - scalar(1e-6), b.openFraction), scalar(1e-6));
        }
        log_ << "Open fraction = " << num(b.openFraction) << "\n";
        const scalar af = b.opening ? b.openFraction : 1 - b.openFraction;
        std::vector<std::pair<label, Vec3>> faces;
        for (label f = 0; f < wp.size; ++f) faces.emplace_back(wp.start + f, (1 - af) * b.initWallSf[f]);
        // Both cyclic halves: the coupled (internal) faces and their
        // boundary copies.
        const auto scaleHalf = [&](label patchi, const std::vector<Vec3>& init) {
            const Patch& h = fm.patches()[patchi];
            for (label f = 0; f < h.size; ++f) {
                const Vec3 s = af * init[f];
                faces.emplace_back(fm.coupledFace(patchi, f), s);
                faces.emplace_back(h.start + f, s);
            }
        };
        scaleHalf(b.cyc, b.initCyclicSf);
        scaleHalf(b.nbr, b.nbrCyclicSf);
        fm.setFaceAreas(faces);
        b.curTimeIndex = ti;
        // Written with U (restarts read it back).
        char buf[32];
        std::snprintf(buf, sizeof(buf), "%.17g", static_cast<double>(b.openFraction));
        Udata_.patches[static_cast<std::size_t>(b.wall)].dict.setText("openFraction", buf);
    }
}

std::unique_ptr<fv::fvVectorMatrix> PDRSolver::assembleMomentumPDR(bool /*finalIter*/) {
    updateActiveBaffles();
    // betav*fvm::ddt(rho, U) + fvm::div(phi, U) + divDevRhoReff(U) == betav*rho*g
    fv::volVectorField& U = *U_;
    const fv::FvContext& ctx = *ctx_;
    const fv::DivScheme ds = schemes_.div("div(phi," + U.name() + ")");
    const fv::GradScheme dg = schemes_.grad(ds.interp.gradName.empty() ? "grad(" + U.name() + ")" : ds.interp.gradName);
    std::unique_ptr<fv::fvVectorMatrix> M;
    {
        const fv::fvc::GradReuse reuse({&U});
        M = std::make_unique<fv::fvVectorMatrix>(fv::fvm::div(*phi_, U, ds, dg));
        U0_.ensure0(U.internal(), U.boundary());
        rho0_.ensure0(rho_->internal(), rho_->boundary());
        const DdtCoeffs k = ddtCoeffs("ddt(rho,U)");
        const FvMeshView m = ctx.mesh().view();
        const scalar* r = rho_->internal().data();
        const scalar* r0 = rho0_.c0.data();
        const Vec3* u0 = U0_.c0.data();
        const scalar* bv = betav_->internal().data();
        scalar* D = M->ldu().diag().data();
        Vec3* S = M->source().data();
        const scalar rDt = k.rDt;
        const Vec3 g = g_;
        parallel_for(
            ctx.nCells(), VELA_LAMBDA(label c) {
                D[c] += ((rDt * r[c]) * m.V[c]) * bv[c];
                S[c] += (((rDt * r0[c]) * u0[c]) * m.V0[c]) * bv[c];
            });
        *M += divDevRhoReff();
        parallel_for(ctx.nCells(), VELA_LAMBDA(label c) { S[c] += m.V[c] * ((bv[c] * r[c]) * g); });
    }
    return M;
}

void PDRSolver::computeInvA(fv::fvVectorMatrix& UEqn) {
    // invA = inv(I*A + drag.Dcu()), Dcu = (0.5 rho) CR |U| + (Csu I) betav muEff Aw^2;
    // on the boundary with the extrapolated A.
    const fv::FvContext& ctx = *ctx_;
    const FvMeshView mv = ctx.mesh().view();
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    const Array<scalar> A = UEqn.A();
    const fv::volScalarField mu = muEff();
    const bool drag = drag_;
    const scalar Csu = Csu_;
    for (int pass = 0; pass < 2; ++pass) {
        const bool cells = pass == 0;
        const scalar* a = A.data();
        const scalar* r = side(*rho_, cells);
        const SymmTensor* cr = side(*CR_, cells);
        const Vec3* u = side(*U_, cells);
        const scalar* bv = side(*betav_, cells);
        const scalar* me = side(mu, cells);
        const scalar* aw = side(*Aw_, cells);
        SymmTensor* o = sideW(*invA_, cells);
        const label nInt = mv.nInternalFaces;
        parallel_for(
            cells ? nc : nb, VELA_LAMBDA(label i) {
                const scalar Ai = cells ? a[i] : a[mv.owner[nInt + i]];
                SymmTensor t{Ai, 0, 0, Ai, 0, Ai};
                if (drag) {
                    const SymmTensor Dcu = ((scalar(0.5) * r[i]) * cr[i]) * mag(u[i]) +
                                           (SymmTensor{Csu, 0, 0, Csu, 0, Csu} * bv[i]) * me[i] * (aw[i] * aw[i]);
                    t = t + Dcu;
                }
                o[i] = invSymm(t);
            });
    }
    invA_->updateGhosts();
}

void PDRSolver::predictVelocity(fv::fvVectorMatrix& UEqn) {
    // U = invA & (UEqn.H() - betav*fvc::grad(p)) (the v1912 tmp aliasing
    // of `invA & tmp` reproduced on request, see tensorDotV1912).
    const label nc = ctx_->nCells();
    const Array<Vec3> H = UEqn.H();
    const auto gp = fv::fvc::grad(*p_, schemes_.grad("grad(" + p_->name() + ")"));
    const bool aliased = emulateV1912Aliasing();
    const Vec3* h = H.data();
    const Vec3* g = gp.internal().data();
    const scalar* bv = betav_->internal().data();
    const SymmTensor* ia = invA_->internal().data();
    Vec3* u = U_->internal().data();
    parallel_for(
        nc, VELA_LAMBDA(label c) { u[c] = tensorDotV1912(ia[c], h[c] - bv[c] * g[c], aliased && c % 2 == 1); });
    U_->correctBoundaryConditions();
    updateK();
}

// ------------------------------------------------------------------ b, Xi

void PDRSolver::solveBPDR(bool finalIter) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const FvMeshView m = v.m;
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces(), nFaces = ctx.nFaces();
    fv::volScalarField& b = thermo_->Y(bIndex_);
    const fv::GradScheme gradB = schemes_.grad("grad(b)");

    // Su = unstrainedLaminarFlameSpeed()()
    {
        fv::volScalarField Su0 = calcField(ctx, "Su0");
        scopeFlameSpeed(Su0);
        fv::volScalarField& Su = *Su_;
        mem::copyBackendToBackend(Su.internal().data(), Su0.internal().data(), nc * sizeof(scalar));
        mem::copyBackendToBackend(Su.boundary().data(), Su0.boundary().data(), nb * sizeof(scalar));
        Su.updateGhosts();
    }
    const fv::volScalarField rhou = thermo_->rhou();

    // n = reconstruct(snGrad(b)*magSf), mgb = |n| + dMgb.
    const fv::surfaceScalarField snB = fv::fvc::snGrad(b, schemes_.snGrad("snGrad(b)"), gradB);
    fv::volVectorField n = [&] {
        fv::surfaceScalarField q(ctx, "(snGrad(b)*magSf)", scalar(0));
        const scalar* s = snB.values().data();
        scalar* o = q.values().data();
        parallel_for(nFaces, VELA_LAMBDA(label f) { o[f] = v.active(f) ? s[f] * m.magSf[f] : scalar(0); });
        return fv::fvc::reconstruct(q);
    }();
    fv::volScalarField& mgb = *mgb_;
    {
        const Vec3* nc_ = n.internal().data();
        const Vec3* nb_ = n.boundary().data();
        scalar* mc = mgb.internal().data();
        scalar* mb = mgb.boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { mc[c] = mag(nc_[c]); });
        parallel_for(nb, VELA_LAMBDA(label i) { mb[i] = mag(nb_[i]); });
    }
    scalar dMgb;
    {
        const scalar* bc = b.internal().data();
        const scalar* mc = mgb.internal().data();
        scalar sums[3];
        sums[0] = parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return m.V[c] * (bc[c] * (1 - bc[c]) * mc[c]); });
        sums[1] = parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return m.V[c] * (bc[c] * (1 - bc[c])); });
        sums[2] = parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return m.V[c]; });
        parallel::sum(sums, 3);
        dMgb = scalar(1e-3) * (sums[0] / sums[2]) / ((sums[1] / sums[2]) + kSmall) + kSmall;
    }
    {
        scalar* mc = mgb.internal().data();
        scalar* mb = mgb.boundary().data();
        const scalar d = dMgb;
        parallel_for(nc, VELA_LAMBDA(label c) { mc[c] += d; });
        parallel_for(nb, VELA_LAMBDA(label i) { mb[i] += d; });
        mgb.updateGhosts();
    }
    // nfVec = interpolate(n) with its normal component replaced by
    // snGrad(b), normalised; nf = Sf & nfVec.
    fv::surfaceScalarField nf(ctx, "nf", scalar(0));
    {
        const fv::surfaceVectorField nfI = fv::fvc::interpolate(n);
        const Vec3* pi = nfI.values().data();
        const scalar* ps = snB.values().data();
        scalar* o = nf.values().data();
        const scalar d = dMgb;
        parallel_for(
            nFaces, VELA_LAMBDA(label f) {
                if (v.active(f) == 0) {
                    o[f] = 0;
                    return;
                }
                const Vec3 Sh = m.Sf[f] / m.magSf[f];
                Vec3 w = pi[f];
                w = w + Sh * (ps[f] - dot(Sh, w));
                w = w / (mag(w) + d);
                o[f] = dot(m.Sf[f], w);
            });
    }
    {
        Vec3* pc = n.internal().data();
        Vec3* pb = n.boundary().data();
        const scalar* mc = mgb.internal().data();
        const scalar* mb = mgb.boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { pc[c] = pc[c] / mc[c]; });
        parallel_for(nb, VELA_LAMBDA(label i) { pb[i] = pb[i] / mb[i]; });
        n.updateGhosts();
    }

    const fv::DivScheme stScheme = schemes_.div("div(phiSt,b)");
    const scalar StCorr = stCorrection(b, nf, dMgb, stScheme, gradB);

    // phiSt = interpolate(rhou*StCorr*St)*nf
    fv::surfaceScalarField phiSt(ctx, "phiSt", scalar(0));
    {
        fv::volScalarField F = calcField(ctx, "((rhou*StCorr)*St)");
        const scalar k = StCorr;
        for (int pass = 0; pass < 2; ++pass) {
            const bool cells = pass == 0;
            const scalar* r = side(rhou, cells);
            const scalar* st = side(*St_, cells);
            scalar* o = sideW(F, cells);
            parallel_for(cells ? nc : nb, VELA_LAMBDA(label i) { o[i] = (r[i] * k) * st[i]; });
        }
        F.updateGhosts();
        const fv::surfaceScalarField Fi = fv::fvc::interpolate(F);
        const scalar* pf = Fi.values().data();
        const scalar* pn = nf.values().data();
        scalar* o = phiSt.values().data();
        parallel_for(nFaces, VELA_LAMBDA(label f) { o[f] = v.active(f) ? pf[f] * pn[f] : scalar(0); });
    }
    // StCourantNo.H: sumPhi = surfaceSum(|phiSt|)/rho.
    {
        const scalar* ps = phiSt.values().data();
        const scalar* r = rho_->internal().data();
        Array<scalar> sumPhi(nc);
        scalar* sp = sumPhi.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                scalar s = 0;
                for (label k = m.cellFaceOffsets[c]; k < m.cellFaceOffsets[c + 1]; ++k) {
                    const label f = m.cellFaces[k];
                    if (v.active(f) == 0) continue;
                    s += std::abs(ps[f]);
                }
                sp[c] = s / r[c];
            });
        const scalar mx = parallel::max(parallel_max<scalar>(
            nc, VELA_LAMBDA(label c) { return sp[c] / m.V[c]; }, -std::numeric_limits<scalar>::max()));
        scalar sums[2];
        sums[0] = parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return sp[c]; });
        sums[1] = parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return m.V[c]; });
        parallel::sum(sums, 2);
        const scalar dt = static_cast<scalar>(time_->deltaT());
        StCoNum_ = scalar(0.5) * mx * dt;
        const scalar mean = scalar(0.5) * (sums[0] / sums[1]) * dt;
        log_ << "St courant Number mean: " << num(mean) << " max: " << num(StCoNum_) << "\n";
    }

    // Db = flameWrinkling->Db()
    {
        Array<scalar> c, bb;
        xiGDb(*XiGModel_, c, bb);
        mem::copyBackendToBackend(Db_->internal().data(), c.data(), nc * sizeof(scalar));
        mem::copyBackendToBackend(Db_->boundary().data(), bb.data(), nb * sizeof(scalar));
        Db_->updateGhosts();
    }

    // bEqn: betav ddt(rho, b) + mvConvection(phi, b) + div(phiSt, b)
    //   - Sp(div(phiSt), b) - laplacian(Db, b)
    {
        fv::fvScalarMatrix eqn = fv::fvm::div(*phi_, b, mvWeights_);
        addRhoDdt(eqn, b);
        eqn += fv::fvm::div(phiSt, b, stScheme, gradB);
        const fv::volScalarField dSt = fv::fvc::div(phiSt);
        eqn -= fv::fvm::Sp(dSt.internal(), b);
        eqn -= fv::fvm::laplacian(*Db_, b, schemes_.laplacian("laplacian(Db,b)"), gradB);
        addIgnition(eqn, b, rhou);
        const double a = fv::relaxFactor(case_.fvSolution(), "equations", "b", finalIter);
        if (a > 0) eqn.relax(static_cast<scalar>(a));
        logSolve(eqn.solve(linearSolver(finalIter ? "bFinal" : "b")));
    }
    {
        const scalar* bc = b.internal().data();
        const scalar mn = -parallel::max(
            parallel_max<scalar>(nc, VELA_LAMBDA(label c) { return -bc[c]; }, -std::numeric_limits<scalar>::max()));
        log_ << "min(b) = " << num(mn) << "\n";
        // Combustion progress: (1 - b) weighted by V ft (or V).
        const scalar* ft = ftIndex_ >= 0 ? thermo_->Y(ftIndex_).internal().data() : nullptr;
        scalar s[2];
        s[0] = parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return (ft ? m.V[c] * ft[c] : m.V[c]) * (1 - bc[c]); });
        s[1] = parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return ft ? m.V[c] * ft[c] : m.V[c]; });
        parallel::sum(s, 2);
        log_ << "Combustion progress = " << num(100 * (s[0] / s[1])) << "%\n";
    }
    flameWrinkling(phiSt, nf);
    // St = Xi*Su
    {
        for (int pass = 0; pass < 2; ++pass) {
            const bool cells = pass == 0;
            const scalar* xi = side(*Xi_, cells);
            const scalar* su = side(*Su_, cells);
            scalar* o = sideW(*St_, cells);
            parallel_for(cells ? nc : nb, VELA_LAMBDA(label i) { o[i] = xi[i] * su[i]; });
        }
        St_->updateGhosts();
    }
    profileMark("b equation");
}

void PDRSolver::flameWrinkling(const fv::surfaceScalarField& phiSt, const fv::surfaceScalarField& nf) {
    // XiModels::transport::correct.
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces(), nFaces = ctx.nFaces();
    const fv::volScalarField& b = thermo_->Y(bIndex_);
    fv::volScalarField& Xi = *Xi_;
    Array<scalar> eqC, eqB, gC, gB;
    xiEq(*XiEqModel_, eqC, eqB);
    xiG(*XiGModel_, gC, gB);
    // R = GEta XiEqEta/(XiEqEta - 0.999), XiEqStar = R/(R - GEta),
    // XiEq = 1 + (1 + 2 XiShapeCoef (0.5 - b))(XiEqStar - 1),
    // G = R (XiEq - 1)/XiEq; eq* becomes XiEq, g* the (R, G) sources.
    Array<scalar> RC(nc), RB(nb);
    const scalar sh = XiShapeCoef_;
    for (int pass = 0; pass < 2; ++pass) {
        const bool cells = pass == 0;
        scalar* e = cells ? eqC.data() : eqB.data();
        scalar* g = cells ? gC.data() : gB.data();
        scalar* rr = cells ? RC.data() : RB.data();
        const scalar* bb = side(b, cells);
        parallel_for(
            cells ? nc : nb, VELA_LAMBDA(label i) {
                const scalar R = g[i] * e[i] / (e[i] - scalar(0.999));
                const scalar XiEqStar = R / (R - g[i]);
                const scalar XiEq = scalar(1) + (scalar(1) + (2 * sh) * (scalar(0.5) - bb[i])) * (XiEqStar - scalar(1));
                rr[i] = R;
                g[i] = R * (XiEq - scalar(1)) / XiEq;
                e[i] = XiEq;
            });
    }

    // phiXi = phiSt + (-interpolate(laplacian(Db, b)/mgb)*nf
    //                  + interpolate(rho)*interpolate(Su*(1/Xi - Xi))*nf)
    fv::surfaceScalarField phiXi(ctx, "phiXi", scalar(0));
    {
        const fv::GradScheme gradB = schemes_.grad("grad(b)");
        const fv::volScalarField lap = fv::fvc::laplacian(*Db_, b, schemes_.laplacian("laplacian(Db,b)"), gradB);
        fv::volScalarField q = calcField(ctx, "lapByMgb"), w = calcField(ctx, "SuXiTerm");
        for (int pass = 0; pass < 2; ++pass) {
            const bool cells = pass == 0;
            const scalar* l = side(lap, cells);
            const scalar* mg = side(*mgb_, cells);
            const scalar* su = side(*Su_, cells);
            const scalar* xi = side(Xi, cells);
            scalar* qo = sideW(q, cells);
            scalar* wo = sideW(w, cells);
            parallel_for(
                cells ? nc : nb, VELA_LAMBDA(label i) {
                    qo[i] = l[i] / mg[i];
                    wo[i] = su[i] * (scalar(1) / xi[i] - xi[i]);
                });
        }
        q.updateGhosts();
        w.updateGhosts();
        const fv::surfaceScalarField qi = fv::fvc::interpolate(q);
        const fv::surfaceScalarField wi = fv::fvc::interpolate(w);
        const fv::surfaceScalarField ri = fv::fvc::interpolate(*rho_);
        const scalar* pq = qi.values().data();
        const scalar* pw = wi.values().data();
        const scalar* pr = ri.values().data();
        const scalar* ps = phiSt.values().data();
        const scalar* pn = nf.values().data();
        scalar* o = phiXi.values().data();
        parallel_for(
            nFaces, VELA_LAMBDA(label f) {
                o[f] = v.active(f) ? ps[f] + (-(pq[f] * pn[f]) + (pr[f] * pw[f]) * pn[f]) : scalar(0);
            });
    }
    // betav ddt(rho, Xi) + mvConvection(phi, Xi) + div(phiXi, Xi) - Sp(div(phiXi), Xi)
    //   == betav rho R - Sp(betav rho (R - G), Xi)
    {
        Array<scalar> src(nc), sp(nc);
        const scalar* bv = betav_->internal().data();
        const scalar* r = rho_->internal().data();
        const scalar* R = RC.data();
        const scalar* G = gC.data();
        scalar* s = src.data();
        scalar* p = sp.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                s[c] = (bv[c] * r[c]) * R[c];
                p[c] = (bv[c] * r[c]) * (R[c] - G[c]);
            });
        fv::fvScalarMatrix eqn = fv::fvm::div(*phi_, Xi, mvWeights_);
        addRhoDdt(eqn, Xi);
        eqn += fv::fvm::div(phiXi, Xi, schemes_.div("div(phiXi,Xi)"), schemes_.grad("grad(Xi)"));
        const fv::volScalarField dXi = fv::fvc::div(phiXi);
        eqn -= fv::fvm::Sp(dXi.internal(), Xi);
        eqn.addSource(src, 1);
        eqn += fv::fvm::Sp(sp, Xi);
        logSolve(eqn.solve(linearSolver(finalXi_ ? "XiFinal" : "Xi")));
    }
    // Xi.max(1); Xi = min(Xi, 2 XiEq) (cells and boundary values).
    for (int pass = 0; pass < 2; ++pass) {
        const bool cells = pass == 0;
        scalar* xi = sideW(Xi, cells);
        const scalar* e = cells ? eqC.data() : eqB.data();
        parallel_for(
            cells ? nc : nb, VELA_LAMBDA(label i) {
                const scalar x = maxF(xi[i], scalar(1));
                xi[i] = minF(x, scalar(2) * e[i]);
            });
    }
    Xi.updateGhosts();
}

// ------------------------------------------------------------------ ft, energy

void PDRSolver::solveFtPDR(bool finalIter) {
    // betav ddt(rho, ft) + mvConvection(phi, ft) - laplacian(Db, ft)
    fv::volScalarField& ft = thermo_->Y(ftIndex_);
    fv::fvScalarMatrix eqn = fv::fvm::div(*phi_, ft, mvWeights_);
    addRhoDdt(eqn, ft);
    eqn -= fv::fvm::laplacian(*Db_, ft, schemes_.laplacian("laplacian(Db,ft)"), schemes_.grad("grad(ft)"));
    logSolve(eqn.solve(linearSolver(finalIter ? "ftFinal" : "ft")));
}

void PDRSolver::solveUnburntEnergyPDR(bool finalIter) {
    // betav ddt(rho, hau) + mvConvection(phi, hau)
    //   + (betav fvc::ddt(rho, K) + fvc::div(phi, K)) rho/rhou
    //   - betav dpdt rho/rhou - laplacian(Db, hau)
    const label nc = ctx_->nCells();
    thermo_->updateUnburntBoundaries();
    fv::volScalarField& heu = thermo_->heu();
    const std::string hn = heu.name();
    fv::fvScalarMatrix E = fv::fvm::div(*phi_, heu, mvWeights_);
    addRhoDdt(E, heu);
    const fv::volScalarField rhou = thermo_->rhou();
    const Array<scalar> ddtK = ddtRhoK();
    const fv::DivScheme ks = schemes_.div("div(phi,K)");
    const fv::volScalarField divK =
        fv::fvc::div(*phi_, *K_, ks, schemes_.grad(ks.interp.gradName.empty() ? "grad(K)" : ks.interp.gradName));
    Array<scalar> a(nc), bterm(nc);
    {
        const scalar* dk = ddtK.data();
        const scalar* vk = divK.internal().data();
        const scalar* r = rho_->internal().data();
        const scalar* ru = rhou.internal().data();
        const scalar* bv = betav_->internal().data();
        const scalar* dp = dpdt_ ? dpdt_->internal().data() : nullptr;
        scalar* pa = a.data();
        scalar* pb = bterm.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                pa[c] = ((bv[c] * dk[c] + vk[c]) * r[c]) / ru[c];
                pb[c] = dp ? ((-bv[c] * dp[c]) * r[c]) / ru[c] : scalar(0);
            });
    }
    E.addSource(a, -1);
    E.addSource(bterm, -1);
    E -= fv::fvm::laplacian(*Db_, heu, schemes_.laplacian("laplacian(Db," + hn + ")"),
                            schemes_.grad("grad(" + hn + ")"));
    logSolve(E.solve(linearSolver(finalIter ? hn + "Final" : hn)));
}

void PDRSolver::solveEnergyPDR(bool finalIter) {
    // betav ddt(rho, ha) + mvConvection(phi, ha) + betav fvc::ddt(rho, K)
    //   + fvc::div(phi, K) - betav dpdt - laplacian(Db, ha)
    const label nc = ctx_->nCells();
    thermo_->updateEnergyBoundaries();
    fv::volScalarField& he = thermo_->he();
    const std::string hn = he.name();
    fv::fvScalarMatrix E = fv::fvm::div(*phi_, he, mvWeights_);
    addRhoDdt(E, he);
    const Array<scalar> ddtK = ddtRhoK();
    const fv::DivScheme ks = schemes_.div("div(phi,K)");
    const fv::volScalarField divK =
        fv::fvc::div(*phi_, *K_, ks, schemes_.grad(ks.interp.gradName.empty() ? "grad(K)" : ks.interp.gradName));
    Array<scalar> t1(nc), t2(nc);
    {
        const scalar* dk = ddtK.data();
        const scalar* bv = betav_->internal().data();
        const scalar* dp = dpdt_ ? dpdt_->internal().data() : nullptr;
        scalar* p1 = t1.data();
        scalar* p2 = t2.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                p1[c] = bv[c] * dk[c];
                p2[c] = dp ? -(bv[c] * dp[c]) : scalar(0);
            });
    }
    E.addSource(t1, -1);
    E.addSource(divK.internal(), -1);
    E.addSource(t2, -1);
    E -=
        fv::fvm::laplacian(*Db_, he, schemes_.laplacian("laplacian(Db," + hn + ")"), schemes_.grad("grad(" + hn + ")"));
    const double a = fv::relaxFactor(case_.fvSolution(), "equations", hn, finalIter);
    if (a > 0) E.relax(static_cast<scalar>(a));
    logSolve(E.solve(linearSolver(finalIter ? hn + "Final" : hn)));
    thermo_->correct();
}

// ------------------------------------------------------------------ pressure

void PDRSolver::correctPressurePDR(fv::fvVectorMatrix& UEqn, bool finalInner) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const FvMeshView& mv = v.m;
    const label nc = ctx.nCells(), nf = ctx.nFaces(), nb = ctx.nBoundaryFaces();
    fv::volVectorField& U = *U_;
    fv::volScalarField& p = *p_;
    const std::string pName = p.name();
    const fv::GradScheme gradP = schemes_.grad("grad(" + pName + ")");
    const bool aliased = emulateV1912Aliasing();

    rhoFromThermo();  // rho = thermo.rho()

    // rAU = 1/A, extrapolated to the boundary.
    fv::volScalarField rAU(ctx, "(1|A(U))", scalar(0), "zeroGradient");
    {
        const Array<scalar> A = UEqn.A();
        const scalar* pa = A.data();
        scalar* r = rAU.internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { r[c] = scalar(1) / pa[c]; });
        rAU.correctBoundaryConditions();
    }
    // HbyA = constrainHbyA(invA & H, U, p); on the boundary invA's own
    // values with the extrapolated H.
    fv::volVectorField HbyA(ctx, "HbyA", Vec3{}, "calculated");
    {
        const Array<Vec3> H = UEqn.H();
        const Vec3* ph = H.data();
        const SymmTensor* ti = invA_->internal().data();
        const SymmTensor* tb = invA_->boundary().data();
        Vec3* hb = HbyA.internal().data();
        Vec3* hbb = HbyA.boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { hb[c] = tensorDotV1912(ti[c], ph[c], aliased && c % 2 == 1); });
        parallel_for(
            nb, VELA_LAMBDA(label b) { hbb[b] = tensorDotV1912(tb[b], ph[mv.owner[mv.nInternalFaces + b]], false); });
        const Vec3* ub = U.boundary().data();
        for (label i = 0; i < U.nPatches(); ++i) {
            const fv::PatchField<Vec3>& pf = U.patchField(i);
            if (pf.assignable() || pf.isEmpty() || fv::extrapolatesHbyA(*p_, i)) continue;
            const label b0 = pf.boundaryStart();
            parallel_for(pf.size(), VELA_LAMBDA(label k) { hbb[b0 + k] = ub[b0 + k]; });
        }
        HbyA.updateGhosts();
    }
    // phiHbyA = flux(rho*HbyA) + interpolate(rho*rAU)*ddtCorr(rho, U, phi)
    fv::surfaceScalarField phiHbyA(ctx, "phiHbyA", scalar(0));
    {
        fv::volVectorField rhoHbyA(ctx, "(rho*HbyA)", Vec3{}, "calculated");
        for (int pass = 0; pass < 2; ++pass) {
            const bool cells = pass == 0;
            const scalar* r = side(*rho_, cells);
            const Vec3* h = side(HbyA, cells);
            Vec3* o = sideW(rhoHbyA, cells);
            parallel_for(cells ? nc : nb, VELA_LAMBDA(label i) { o[i] = r[i] * h[i]; });
        }
        rhoHbyA.updateGhosts();
        const fv::surfaceScalarField fl = fv::fvc::flux(rhoHbyA);
        const scalar* a = fl.values().data();
        scalar* ph = phiHbyA.values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { ph[f] = v.active(f) > 0 ? a[f] : scalar(0); });
    }
    {
        fv::volScalarField rhorAU = calcField(ctx, "(rho*rAU)");
        for (int pass = 0; pass < 2; ++pass) {
            const bool cells = pass == 0;
            const scalar* r = side(*rho_, cells);
            const scalar* a = side(rAU, cells);
            scalar* o = sideW(rhorAU, cells);
            parallel_for(cells ? nc : nb, VELA_LAMBDA(label i) { o[i] = r[i] * a[i]; });
        }
        rhorAU.updateGhosts();
        const fv::surfaceScalarField rhorAUf = fv::fvc::interpolate(rhorAU);
        addRhoDdtCorr(rhorAUf, phiHbyA);
    }
    // rho*invA
    fv::VolField<SymmTensor> rhoInvA(ctx, "(rho*invA)", SymmTensor{}, "calculated");
    for (int pass = 0; pass < 2; ++pass) {
        const bool cells = pass == 0;
        const scalar* r = side(*rho_, cells);
        const SymmTensor* t = side(*invA_, cells);
        SymmTensor* o = sideW(rhoInvA, cells);
        parallel_for(cells ? nc : nb, VELA_LAMBDA(label i) { o[i] = r[i] * t[i]; });
    }
    rhoInvA.updateGhosts();

    // betav*fvm::ddt(psi, p) + fvc::div(phiHbyA) - fvm::laplacian(rho*invA, p)
    Array<scalar> ddtRho, corrDiag, corrSource;
    legacyPressureDdt(ddtRho, corrDiag, corrSource);
    const fv::volScalarField divPhiHbyA = fv::fvc::div(phiHbyA);
    const fv::LaplacianScheme lapS = schemes_.laplacian("laplacian((rho*invA)," + pName + ")");
    const label nNonOrth = algorithmDict().getOrDefault<label>("nNonOrthogonalCorrectors", 0);
    for (label nonOrth = 0; nonOrth <= nNonOrth; ++nonOrth) {
        const bool finalNonOrth = nonOrth == nNonOrth;
        fv::fvScalarMatrix pEqn(p);
        {
            scalar* D = pEqn.ldu().diag().data();
            scalar* S = pEqn.source().data();
            const scalar* cd = corrDiag.data();
            const scalar* cs = corrSource.data();
            const scalar* dv = divPhiHbyA.internal().data();
            const scalar* bv = betav_->internal().data();
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    D[c] = cd[c] * bv[c];
                    S[c] = cs[c] * bv[c] - mv.V[c] * dv[c];
                });
        }
        pEqn -= fv::fvm::laplacian(rhoInvA, p, lapS, gradP);
        profileMark("pressure assembly");
        logSolve(pEqn.solve(linearSolver(finalInner && finalNonOrth ? pName + "Final" : pName)));
        profileMark("pressure solve");
        if (finalNonOrth) {
            const auto fl = pEqn.flux();
            const scalar* a = phiHbyA.values().data();
            const scalar* b = fl.values().data();
            scalar* out = phi_->values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { out[f] = v.active(f) > 0 ? a[f] + b[f] : scalar(0); });
        }
    }

    solveContinuityPDR();
    // continuityErrs.H (incompressible form, on the mass flux).
    {
        const auto contErr = fv::fvc::div(*phi_);
        const scalar* ce = contErr.internal().data();
        const SumsMaxes<3> q = parallel_sum<SumsMaxes<3>>(
            nc, VELA_LAMBDA(label c) {
                SumsMaxes<3> e;
                e.v[0] = mv.V[c];
                e.v[1] = mv.V[c] * std::abs(ce[c]);
                e.v[2] = mv.V[c] * ce[c];
                return e;
            });
        scalar sums[3] = {q.v[0], q.v[1], q.v[2]};
        parallel::sum(sums, 3);
        const scalar dt = static_cast<scalar>(time_->deltaT());
        const scalar sl = dt * sums[1] / sums[0], gl = dt * sums[2] / sums[0];
        cumulativeContErr_ += gl;
        log_ << "time step continuity errors : sum local = " << num(sl) << ", global = " << num(gl)
             << ", cumulative = " << num(cumulativeContErr_) << "\n";
    }
    // U = HbyA - (invA & (betav*grad(p)))
    {
        const auto gp = fv::fvc::grad(p, gradP);
        const Vec3* g = gp.internal().data();
        const Vec3* hb = HbyA.internal().data();
        const SymmTensor* ti = invA_->internal().data();
        const scalar* bv = betav_->internal().data();
        Vec3* u = U.internal().data();
        parallel_for(
            nc, VELA_LAMBDA(label c) { u[c] = hb[c] - tensorDotV1912(ti[c], bv[c] * g[c], aliased && c % 2 == 1); });
        U.correctBoundaryConditions();
    }
    updateK();
    updateDpdt();
}

// ------------------------------------------------------------------ step, run

void PDRSolver::addWriteData(std::vector<io::FieldData>& data) const { XiSolver::addWriteData(data); }

void PDRSolver::step() {
    clearSolverRecords();
    storeOldTimesRho();
    for (label i = 0; i < thermo_->nSpecies(); ++i) thermo_->Y(i).storeOldTime();
    Xi_->storeOldTime();
    thermo_->he().storeOldTime();
    thermo_->heu().storeOldTime();
    const io::Dictionary& d = algorithmDict();
    const label nOuter = std::max<label>(1, d.getOrDefault<label>("nOuterCorrectors", 1));
    const label nCorr = d.getOrDefault<label>("nCorrectors", 1);
    const bool momentumPredictor = d.getOrDefault<bool>("momentumPredictor", true);
    const bool turbFinalOnly = d.getOrDefault<bool>("turbOnFinalIterOnly", true);
    solveContinuityPDR();
    const bool ign = ignited();
    for (label outer = 1; outer <= nOuter; ++outer) {
        log_ << "PIMPLE: iteration " << outer << "\n";
        const bool final = outer == nOuter;
        finalXi_ = final;
        storePrevIterRho();
        auto UEqn = assembleMomentumPDR(final);
        computeInvA(*UEqn);
        if (momentumPredictor) predictVelocity(*UEqn);
        profileMark("momentum");
        for (label corr = 1; corr <= nCorr; ++corr) {
            computeMultivariateWeights();
            // Db = muEff unless the flame wrinkling model sets it.
            {
                const fv::volScalarField mu = muEff();
                mem::copyBackendToBackend(Db_->internal().data(), mu.internal().data(),
                                          ctx_->nCells() * sizeof(scalar));
                mem::copyBackendToBackend(Db_->boundary().data(), mu.boundary().data(),
                                          ctx_->nBoundaryFaces() * sizeof(scalar));
                Db_->updateGhosts();
            }
            if (ign) solveBPDR(final);
            if (ftIndex_ >= 0) solveFtPDR(final);
            if (ign) solveUnburntEnergyPDR(final);
            solveEnergyPDR(final);
            if (!ign) thermo_->setUnburntToEnergy();
            correctPressurePDR(*UEqn, final && corr == nCorr);
            profileMark("pressure correction");
        }
        if (!turbFinalOnly || final) {
            // PDRkEpsilon::correct updates nut only: alphat keeps the value
            // the model's validate gave it at the start (OpenFOAM v1912;
            // PDRFoam's equations diffuse with Db, not alphat).
            turbulence_->correctViscosity();
            turbulence_->correct(final);
        }
        profileMark("turbulence");
    }
}

int PDRSolver::run() {
    scalar mean = 0, co = 0;
    courantNumberRho(mean, co);
    log_ << "Courant Number mean: " << num(mean) << " max: " << num(co) << "\n";
    adjustDeltaT(true, co);
    log_ << "\nStarting time loop\n\n" << std::flush;
    startFunctionObjects();
    const io::ControlDict& c = case_.control();
    while (time_->running()) {
        courantNumberRho(mean, co);
        log_ << "Courant Number mean: " << num(mean) << " max: " << num(co) << "\n";
        // setDeltaT.H: the St-Courant number of the last b equation counts.
        if (c.dict.getOrDefault<bool>("adjustTimeStep", false)) {
            const double maxCo = c.dict.getOrDefault<double>("maxCo", 1.0);
            const double maxDeltaT = c.dict.found("maxDeltaT") ? time_->control().maxDeltaT : 1e300;
            const double maxFact = maxCo / (double(co) + double(StCoNum_) + 1e-15);
            const double fact = std::min(std::min(maxFact, 1.0 + 0.1 * maxFact), 1.2);
            time_->setDeltaT(std::min(fact * time_->deltaT(), maxDeltaT));
            log_ << "deltaT = " << num(time_->deltaT()) << "\n";
        }
        time_->increment();
        ctx_->registry().setTime(time_->value());
        ctx_->registry().setTimeStep(time_->deltaT(), time_->deltaT0(), time_->timeIndex(), time_->timeName());
        log_ << "\n\nTime = " << time_->timeName() << "\n";
        profileMark("other (logging, time control)");
        mem::orderFreeBlocks();
        step();
        ++nIterations_;
        if (time_->writeTime()) writeFieldsRho();
        logExecutionTime();
        executeFunctionObjects();
        if (stopAfterFunctionObjects(false, [this] { writeFieldsRho(); })) break;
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
