// OpenFOAM 14 wallCondensation in multiphaseEuler cases: one specie of the
// first phase (the vapour) condenses onto the walls where both phases'
// alphat use alphatPhaseChangeWallFunction. Per wall face, with x the mole
// fraction of the specie (the cell's next to the wall, the saturated one at
// the wall temperature on the wall):
//   DEff  = D(Y, patch) + (Prt/Sct) alphatConv,vapour
//   mDot  = max(-alpha_v A/V W_i/W DEff deltaCoeff ln(max(1 - x_c, 1e-3)/max(1 - x_w, 1e-3)), 0)
//   alphat,vapour = alphatConv,vapour + q/(Cp gradT max(alpha_v, rootSmall)),
//   q = mDot L V/A, gradT = deltaCoeff min(T_w - T_c, -rootSmall T_c),
//   alphat,liquid = alphatConv,liquid,
// alphatConv the Jayatilleke wall function's value with the model's Prt.
// The face rates are summed into the wall cells. All the latent heat goes to
// the vapour (Lfraction 0).
#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "euler_jayatilleke.hpp"
#include "euler_kernels.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/fv_dicts.hpp"
#include "vela/fv/patch_fields.hpp"
#include "vela/io/notices.hpp"
#include "vela/models/ras.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/solvers/two_phase_euler.hpp"

namespace vela::solvers {
using namespace euler;

namespace {

inline scalar condRootSmall() { return std::sqrt(std::numeric_limits<scalar>::epsilon()); }

// ArdenBuck saturation pressure [Pa] of water at T [K].
VELA_HD inline scalar ardenBuckPSat(scalar T) {
    const scalar TC = T - scalar(273.15);
    return scalar(611.21) * std::exp(TC * (scalar(18.678) - TC / scalar(234.5)) / (scalar(257.14) + TC));
}

std::string condListText(const std::vector<scalar>& v) {
    bool uniform = !v.empty();
    for (std::size_t k = 1; k < v.size() && uniform; ++k) uniform = v[k] == v[0];
    std::ostringstream os;
    os.precision(std::numeric_limits<double>::max_digits10);
    if (uniform) {
        os << "uniform " << static_cast<double>(v[0]);
        return os.str();
    }
    os << "nonuniform List<scalar> " << v.size() << "(";
    for (std::size_t k = 0; k < v.size(); ++k) os << (k ? " " : "") << static_cast<double>(v[k]);
    os << ")";
    return os.str();
}

}  // namespace

void TwoPhaseEulerSolver::of14ReadWallCondensation(Of13PhaseChange& pc, const io::Dictionary& d,
                                                   const std::string& src) {
    if (io::foundationVersion() < 14) io::refuse("fvModel", src + ": wallCondensation is an OpenFOAM 14 model");
    // phases (vapour liquid): the first is the condensing one.
    Phase& V = phases_[static_cast<std::size_t>(pc.p1)];
    Phase& L = phases_[static_cast<std::size_t>(pc.p2)];
    if (!V.multiComponent) throw std::runtime_error(src + ": phase " + V.name + " must be multi-component");
    const std::string specie = d.get<std::string>("specie");
    pc.species = {specie};
    auto wb = std::make_unique<Of13WallBoiling>();
    wb->specie = of13PhaseChangeSpecie(pc, 0, specie);
    if (L.multiComponent)
        io::refuse("fvModel", src + ": wallCondensation into a multi-component liquid is not implemented");
    wb->Prt = static_cast<scalar>(d.getOrDefault<double>("Prt", 0.85));
    wb->Sct = static_cast<scalar>(d.getOrDefault<double>("Sct", 0.7));
    if (d.getOrDefault<bool>("specieSemiImplicit", false))
        io::refuse("fvModel", src + ": specieSemiImplicit yes is not implemented");
    const io::Dictionary& ps = d.subDict("saturationPressure");
    const std::string satType = ps.get<std::string>("type");
    if (satType != "ArdenBuck")
        io::refuse("fvModel", src + ": saturationPressure " + satType + " is not implemented (ArdenBuck)");
    for (Phase* ph : {&V, &L})
        if (!ph->alphat || !ph->turbulence || !ph->turbulence->findField("k"))
            io::refuse("fvModel", src + ": phase " + ph->name +
                                      " needs a RAS turbulence model with k and an alphat field (nut wall functions)");
    if (V.fickDm.empty())
        io::refuse("fvModel", src + ": phase " + V.name + " needs FickianEddyDiffusivity (mass diffusivity D)");
    of13ReadNutWalls(pc.p1);
    of13ReadNutWalls(pc.p2);
    const auto& patches = ctx_->patches();
    const label nInt = ctx_->nInternalFaces();
    io::FieldData state;
    const bool haveState = case_.hasField(pc.name + ":mDot", startTimeName_);
    if (haveState) state = case_.readField(pc.name + ":mDot", startTimeName_);
    const FvMeshView mvw = ctx_->mesh().view();
    for (label p = 0; p < static_cast<label>(patches.size()); ++p) {
        const bool vb = fv::isWallBoilingAlphatType(V.alphatData.patches[static_cast<std::size_t>(p)].type);
        const bool lb = fv::isWallBoilingAlphatType(L.alphatData.patches[static_cast<std::size_t>(p)].type);
        if (!vb && !lb) continue;
        const Patch& pt = patches[static_cast<std::size_t>(p)];
        if (vb != lb)
            io::refuse("fvModel", src + ": patch " + pt.name +
                                      ": alphatPhaseChangeWallFunction on one phase only is not implemented");
        if (L.of13NutWall[static_cast<std::size_t>(p)][0] <= 0 || V.of13NutWall[static_cast<std::size_t>(p)][0] <= 0)
            throw std::runtime_error(src + ": patch " + pt.name + ": nut of both phases needs a wall function");
        Of13WallBoiling::WallPatch w;
        w.patch = p;
        w.start = pt.start;
        w.boundaryStart = pt.start - nInt;
        w.size = pt.size;
        const std::size_t n = static_cast<std::size_t>(pt.size);
        std::vector<label> cells(n), sc, so{0}, sf;
        {
            Array<label> fc(pt.size);
            label* o = fc.data();
            const label s0 = pt.start;
            parallel_for(pt.size, VELA_LAMBDA(label k) { o[k] = mvw.owner[s0 + k]; });
            cells = fc.toHost();
        }
        {
            std::vector<label> order(n);
            for (std::size_t k = 0; k < n; ++k) order[k] = static_cast<label>(k);
            std::stable_sort(order.begin(), order.end(), [&](label a, label b) {
                return cells[static_cast<std::size_t>(a)] < cells[static_cast<std::size_t>(b)];
            });
            for (std::size_t q = 0; q < n;) {
                const label c = cells[static_cast<std::size_t>(order[q])];
                sc.push_back(c);
                while (q < n && cells[static_cast<std::size_t>(order[q])] == c) sf.push_back(order[q++]);
                so.push_back(static_cast<label>(sf.size()));
            }
        }
        w.cells = Array<label>(cells);
        w.sumCells = Array<label>(sc);
        w.sumOffsets = Array<label>(so);
        w.sumFaces = Array<label>(sf);
        w.nSumCells = static_cast<label>(sc.size());
        const auto entry = [&](const char* key) {
            std::vector<double> v(n, 0.0);
            if (haveState) {
                const io::PatchFieldData& pd = state.patches[static_cast<std::size_t>(p)];
                if (std::string(key) == "value") {
                    if (pd.hasValue) v = state.patchValues(static_cast<std::size_t>(p), n);
                } else if (pd.dict.found(key)) {
                    v = io::readPatchEntry(pd.dict, key, 1, n);
                }
            }
            return Array<scalar>(std::vector<scalar>(v.begin(), v.end()));
        };
        w.wet = entry("condensing");
        w.atL = entry("alphatLiquid");
        w.atV = entry("alphatVapour");
        w.mDot = entry("value");
        wb->patches.push_back(std::move(w));
    }
    of13NeedsBoundaryCp_ = true;
    for (int i = 0; i < nPhases(); ++i) of13StoreBoundaryCpKappa(i);
    pc.wb = std::move(wb);
}

void TwoPhaseEulerSolver::of14CorrectWallCondensation(Of13PhaseChange& pc) {
    log_ << "wallCondensation: " << pc.name << "\n";
    Phase& V = phases_[static_cast<std::size_t>(pc.p1)];
    Phase& L = phases_[static_cast<std::size_t>(pc.p2)];
    scalar* m = pc.mDot.data();
    for (Of13WallBoiling::WallPatch& w : pc.wb->patches) {
        const label* cells = w.cells.data();
        parallel_for(w.size, VELA_LAMBDA(label k) { m[cells[k]] = 0; });
    }
    if (pc.wb->patches.empty()) return;
    // The Jayatilleke alphat of both phases with the model's Prt: the
    // wall functions' y+ from the thermo's current mu/rho.
    const label nb = ctx_->nBoundaryFaces();
    Array<scalar> ypV(nb), ypL(nb);
    for (int side = 0; side < 2; ++side) {
        const int i = side == 0 ? pc.p1 : pc.p2;
        Phase& ph = phases_[static_cast<std::size_t>(i)];
        auto* ev = dynamic_cast<models::EddyViscosity*>(ph.turbulence.get());
        if (!ev) io::refuse("fvModel", pc.name + ": phase " + ph.name + " needs an eddy-viscosity turbulence model");
        if (ph.nu) phaseNu(i, *ph.nu);
        ev->correctViscosity();
        of13StoreBoundaryCpKappa(i);
        for (const Of13WallBoiling::WallPatch& w : pc.wb->patches)
            if (!ev->wallFunctionYPlus(w.patch, (side == 0 ? ypV : ypL).data()))
                io::refuse("fvModel", pc.name + ": patch " + ctx_->patches()[w.patch].name + ": phase " + ph.name +
                                          " needs a nut wall function there");
    }
    if (!V.fickDmValid) of14FickianDm(pc.p1);
    const thermo::FluidThermo& tV = *V.thermo;
    const thermo::FluidThermo& tL = *L.thermo;
    const thermo::FluidThermo::MixtureView mvV = tV.mixtureView();
    const thermo::FluidThermo::MixtureView mvL = tL.mixtureView();
    const label sp = pc.wb->specie;
    const thermo::ThermoProperties spV = tV.settings().speciesProps[static_cast<std::size_t>(sp)];
    const scalar Wi = spV.W;
    const FvMeshView mv = ctx_->mesh().view();
    const scalar* aV = V.alpha->boundary().data();
    const scalar* rVb = tV.rhoField()->boundary().data();
    const scalar* muVb = tV.mu().boundary().data();
    const scalar* rLb = tL.rhoField()->boundary().data();
    const scalar* muLb = tL.mu().boundary().data();
    const scalar* cpV = V.of13CpB.data();
    const scalar* kV = V.of13KappaB.data();
    const scalar* cpL = L.of13CpB.data();
    const scalar* kL = L.of13KappaB.data();
    const scalar* dmb = V.fickDm[static_cast<std::size_t>(sp)]->boundary().data();
    const scalar* Yc = tV.Y(sp).internal().data();
    const scalar* TVc = tV.T().internal().data();
    const scalar* TVb = tV.T().boundary().data();
    const scalar* pb = tV.p().boundary().data();
    const scalar* yv = ypV.data();
    const scalar* yl = ypL.data();
    const scalar prt = pc.wb->Prt, prtBySct = pc.wb->Prt / pc.wb->Sct;
    const scalar rs = condRootSmall();
    for (Of13WallBoiling::WallPatch& w : pc.wb->patches) {
        const auto& nwV = V.of13NutWall[static_cast<std::size_t>(w.patch)];
        const auto& nwL = L.of13NutWall[static_cast<std::size_t>(w.patch)];
        const scalar kapV = nwV[1], EV = nwV[2], kapL = nwL[1], EL = nwL[2];
        const label s0 = w.start, b0 = w.boundaryStart;
        scalar* md = w.mDot.data();
        scalar* cond = w.wet.data();
        scalar* atVo = w.atV.data();
        scalar* atLo = w.atL.data();
        parallel_for(
            w.size, VELA_LAMBDA(label k) {
                const label f = s0 + k;
                const label b = b0 + k;
                const label c = mv.owner[f];
                const scalar atConvV = jayAlphatYPlus13(EV, kapV, prt, rVb[b], muVb[b] / rVb[b], kV[b], cpV[b], yv[b]);
                const scalar atConvL = jayAlphatYPlus13(EL, kapL, prt, rLb[b], muLb[b] / rLb[b], kL[b], cpL[b], yl[b]);
                const scalar DEff = rVb[b] * dmb[b] + prtBySct * atConvV;
                const scalar Wb = mvV.face(b).W;
                const scalar xc = Yc[c] / Wi * Wb;
                const scalar Tw = TVb[b];
                const scalar xw = ardenBuckPSat(Tw) / pb[b];
                const scalar AbyV = mv.magSf[f] / mv.V[c];
                const scalar delta = mv.deltaCoeffs[f];
                const scalar r1 = maxS(1 - xc, scalar(0.001)), r2 = maxS(1 - xw, scalar(0.001));
                scalar mDot = -aV[b] * AbyV * Wi / Wb * DEff * delta * std::log(r1 / r2);
                cond[k] = mDot >= 0 ? scalar(1) : scalar(0);
                mDot = maxS(mDot, scalar(0));
                const scalar gradT = delta * minS(Tw - TVc[c], -rs * TVc[c]);
                const scalar Lh = mvL.face(b).Ha(pb[b], Tw) - spV.Ha(pb[b], Tw);
                const scalar q = mDot * Lh / AbyV;
                md[k] = mDot;
                atVo[k] = atConvV + q / cpV[b] / gradT / maxS(aV[b], rs);
                atLo[k] = atConvL;
            });
        const label* sc = w.sumCells.data();
        const label* so = w.sumOffsets.data();
        const label* sf = w.sumFaces.data();
        const scalar* mr = w.mDot.data();
        parallel_for(
            w.nSumCells, VELA_LAMBDA(label q) {
                scalar acc = m[sc[q]];
                for (label j = so[q]; j < so[q + 1]; ++j) acc += mr[sf[j]];
                m[sc[q]] = acc;
            });
    }
}

void TwoPhaseEulerSolver::of14WallCondensationWrite(const Of13PhaseChange& pc, std::vector<io::FieldData>& data) const {
    // <name>:mDot: zeroFixedValue patches, wallCondensationPhaseChangeRate
    // (value, condensing, alphatLiquid, alphatVapour) on the walls.
    {
        fv::volScalarField f = calculated(*ctx_, pc.name + ":mDot");
        f.setInternal(pc.mDot);
        io::FieldData d = toFieldData(f, io::DimensionSet{{1, -3, -1, 0, 0, 0, 0}}, "zeroFixedValue");
        for (std::size_t p = 0; p < d.patches.size(); ++p) {
            io::PatchFieldData& pd = d.patches[p];
            if (pd.type != "zeroFixedValue") continue;
            pd.hasValue = false;
            pd.value.clear();
            for (const Of13WallBoiling::WallPatch& w : pc.wb->patches) {
                if (w.patch != static_cast<label>(p)) continue;
                pd.type = "wallCondensationPhaseChangeRate";
                pd.hasValue = true;
                pd.valueUniform = false;
                for (const scalar x : w.mDot.toHost()) pd.value.push_back(static_cast<double>(x));
                pd.trailing.setText("condensing", condListText(w.wet.toHost()));
                pd.trailing.setText("alphatLiquid", condListText(w.atL.toHost()));
                pd.trailing.setText("alphatVapour", condListText(w.atV.toHost()));
            }
        }
        data.push_back(std::move(d));
    }
    // <name>:mDotDy (zero without specieSemiImplicit), calculated patches.
    {
        fv::volScalarField f = calculated(*ctx_, pc.name + ":mDotDy");
        scalar* o = f.internal().data();
        parallel_for(ctx_->nCells(), VELA_LAMBDA(label c) { o[c] = 0; });
        scalar* ob = f.boundary().data();
        if (ctx_->nBoundaryFaces() > 0) parallel_for(ctx_->nBoundaryFaces(), VELA_LAMBDA(label b) { ob[b] = 0; });
        data.push_back(toFieldData(f, io::DimensionSet{{1, -3, -1, 0, 0, 0, 0}}, "calculated"));
    }
}

// --------------------------------------------- phaseSurfaceCondensation
// Condensation of one specie of the first phase (vapour) on the surface of
// a stationary solid phase, per cell, at the surface temperature
// Ts = (Hs Ts + Hv Tv + q)/max(Hs + Hv, rootVSmall):
//   mDot = max((1 - f) mDot - f alpha_v/(1 - alpha_s) W_i/W K D
//              ln(max(1 - x, 1e-3)/max(1 - x_sat(Ts), 1e-3)), 0),
//   q = mDot L(Ts),
// K the vapour side's diffusive mass transfer coefficient of the
// (vapour, solid) interface, D = rho Dm of the specie, f the field
// relaxation factor of <name>:mDot. The vapour's energy gains q and the
// solid's loses it; the phase change itself takes all the latent heat from
// the vapour (Lfraction 0).
void TwoPhaseEulerSolver::of14ReadSurfaceCondensation(Of13PhaseChange& pc, const io::Dictionary& d,
                                                      const std::string& src) {
    if (io::foundationVersion() < 14) io::refuse("fvModel", src + ": phaseSurfaceCondensation is an OpenFOAM 14 model");
    const auto phaseOf = [&](const std::string& n) {
        for (int i = 0; i < nPhases(); ++i)
            if (phases_[static_cast<std::size_t>(i)].name == n) return i;
        throw std::runtime_error(src + ": unknown phase " + n);
    };
    Phase& V = phases_[static_cast<std::size_t>(pc.p1)];
    Phase& L = phases_[static_cast<std::size_t>(pc.p2)];
    if (!V.multiComponent) throw std::runtime_error(src + ": phase " + V.name + " must be multi-component");
    if (L.multiComponent)
        io::refuse("fvModel", src + ": phaseSurfaceCondensation into a multi-component liquid is not implemented");
    auto wb = std::make_unique<Of13WallBoiling>();
    wb->solid = phaseOf(d.get<std::string>("phase"));
    if (wb->solid == pc.p1 || wb->solid == pc.p2)
        throw std::runtime_error(src + ": phase " + d.get<std::string>("phase") +
                                 " is one of the phase change's phases");
    const std::string specie = d.get<std::string>("specie");
    pc.species = {specie};
    wb->specie = of13PhaseChangeSpecie(pc, 0, specie);
    if (d.getOrDefault<bool>("specieSemiImplicit", false))
        io::refuse("fvModel", src + ": specieSemiImplicit yes is not implemented");
    const io::Dictionary& ps = d.subDict("saturationPressure");
    const std::string satType = ps.get<std::string>("type");
    if (satType != "ArdenBuck")
        io::refuse("fvModel", src + ": saturationPressure " + satType + " is not implemented (ArdenBuck)");
    if (V.fickDm.empty())
        io::refuse("fvModel", src + ": phase " + V.name + " needs FickianEddyDiffusivity (mass diffusivity D)");
    // The (vapour, solid) interface: its heat transfer (Hs) and diffusive
    // mass transfer.
    for (std::size_t q = 0; q < mpairs_.size(); ++q) {
        const MPair& pr = mpairs_[q];
        if ((pr.a == pc.p1 && pr.b == wb->solid) || (pr.a == wb->solid && pr.b == pc.p1))
            wb->lsPair = static_cast<int>(q);
    }
    if (wb->lsPair < 0 || !mpairs_[static_cast<std::size_t>(wb->lsPair)].htSided)
        throw std::runtime_error(src +
                                 ": no two-resistance heat transfer models found that provide a heat transfer "
                                 "coefficient between phases " +
                                 V.name + " and " + phases_[static_cast<std::size_t>(wb->solid)].name);
    pc.dmPair = wb->lsPair;
    const MPair& pr = mpairs_[static_cast<std::size_t>(pc.dmPair)];
    const io::Dictionary& dm = d.subDict("diffusiveMassTransfer");
    bool any = false;
    for (const io::Entry* e : dm.entries()) {
        if (!e->isDict()) continue;
        const std::string& key = e->keyword();
        const std::size_t at = key.find("_dispersedIn_"), in = key.rfind("_inThe_");
        if (at == std::string::npos || in == std::string::npos || in < at)
            io::refuse("diffusiveMassTransferModel", src + ": diffusiveMassTransfer: " + key +
                                                         " is not implemented (<a>_dispersedIn_<b>_inThe_<c> entries)");
        const int disp = phaseOf(key.substr(0, at));
        const int cont = phaseOf(key.substr(at + 13, in - at - 13));
        const int inThe = phaseOf(key.substr(in + 7));
        if (!((disp == pr.a && cont == pr.b) || (disp == pr.b && cont == pr.a)))
            throw std::runtime_error(src + ": " + key + " is not an interface of phases " + V.name + " and " +
                                     phases_[static_cast<std::size_t>(wb->solid)].name);
        if (inThe != pc.p1)
            io::refuse("diffusiveMassTransferModel",
                       src + ": diffusiveMassTransfer: " + key + ": only the " + V.name + " side is implemented");
        e->markUsed();
        const io::Dictionary& m = e->dict();
        const std::string type = m.get<std::string>("type");
        const int k = disp == pr.a ? 0 : 1;
        Of13PhaseChange::Side& sd = pc.side[0];
        if (type == "spherical") {
            sd.dmt[k] = 1;
        } else if (type == "Frossling") {
            sd.dmt[k] = 2;
            sd.dmtLe[k] = static_cast<scalar>(m.get<double>("Le"));
        } else {
            io::refuse("diffusiveMassTransferModel", src + ": diffusiveMassTransfer: model " + type + " for " + key +
                                                         " is not implemented (spherical, Frossling)");
        }
        any = true;
    }
    if (!any) throw std::runtime_error(src + ": no diffusive mass transfer model for the " + V.name + " side");
    {
        const io::Dictionary raw = io::readDictionary(case_.constantDir() + "/phaseProperties", case_.parseOptions());
        const io::Dictionary* bd = raw.findDict("blending");
        if (!bd) throw std::runtime_error(src + ": phaseProperties: blending not found");
        const io::Dictionary* b = nullptr;
        if (const io::Entry* be = dm.findEntry("blending")) {
            b = be->isDict() ? &be->dict() : bd->findDict(dm.get<std::string>("blending"));
            if (!b) throw std::runtime_error(src + ": blending " + dm.get<std::string>("blending") + " not found");
        } else {
            b = bd->findDict("default");
            if (!b) throw std::runtime_error(src + ": phaseProperties: no default blending");
        }
        const std::string type = b->get<std::string>("type");
        MBlending bl;
        if (type == "none") {
            bl.none = true;
            bl.continuous = phaseOf(b->get<std::string>("continuousPhase"));
        } else if (type == "linear") {
            // A "none" limit: the phase is never continuous (f = 0 with
            // both limits 1).
            const auto value = [&](const std::string& k) {
                const io::Entry* e = b->findEntry(k);
                if (!e || !e->isStream()) throw std::runtime_error(b->sourceName() + ": " + k + " not found");
                for (const auto& t : e->stream())
                    if (t.isWord("none")) return scalar(1);
                return static_cast<scalar>(b->get<double>(k));
            };
            for (const Phase& ph : phases_) {
                bl.full.push_back(value("minFullyContinuousAlpha." + ph.name));
                bl.part.push_back(value("minPartlyContinuousAlpha." + ph.name));
            }
        } else {
            io::refuse("blendingMethod", src + ": blending type " + type + " is not implemented (linear, none)");
        }
        pc.blending = bl;
    }
    const double rf = fv::relaxFactor(case_.fvSolution(), "fields", pc.name + ":mDot", false);
    if (rf <= 0)
        throw std::runtime_error(case_.fvSolution().sourceName() + ": cannot find the field relaxation factor for '" +
                                 pc.name + ":mDot' (relaxationFactors/fields)");
    pc.relax = static_cast<scalar>(rf);
    zeroedArrayS(wb->cQe, ctx_->nCells());  // q, not read
    pc.wb = std::move(wb);
}

void TwoPhaseEulerSolver::of14CorrectSurfaceCondensation(Of13PhaseChange& pc) {
    log_ << "phaseSurfaceCondensation: " << pc.name << "\n";
    Of13WallBoiling& wb = *pc.wb;
    const label nc = ctx_->nCells();
    Phase& V = phases_[static_cast<std::size_t>(pc.p1)];
    const Phase& L = phases_[static_cast<std::size_t>(pc.p2)];
    const Phase& S = phases_[static_cast<std::size_t>(wb.solid)];
    const MPair& vs = mpairs_[static_cast<std::size_t>(wb.lsPair)];
    Array<scalar> HV, HS, K;
    of13SideHeatTransfer(vs, pc.p1, scalar(-1), HV);
    of13SideHeatTransfer(vs, wb.solid, scalar(-1), HS);
    of13MassDiffusionK(pc, 0, K);
    if (!V.fickDmValid) of14FickianDm(pc.p1);
    const thermo::FluidThermo& tV = *V.thermo;
    const thermo::FluidThermo::MixtureView mvV = tV.mixtureView();
    const thermo::FluidThermo::MixtureView mvL = L.thermo->mixtureView();
    const label sp = wb.specie;
    const thermo::ThermoProperties spV = tV.settings().speciesProps[static_cast<std::size_t>(sp)];
    const scalar Wi = spV.W;
    const scalar* p = tV.p().internal().data();
    const scalar* TV = tV.T().internal().data();
    const scalar* TS = S.thermo->T().internal().data();
    const scalar* aV = V.alpha->internal().data();
    const scalar* aS = S.alpha->internal().data();
    const scalar* rV = tV.rhoField()->internal().data();
    const scalar* dmV = V.fickDm[static_cast<std::size_t>(sp)]->internal().data();
    const scalar* Y = tV.Y(sp).internal().data();
    const scalar* hv = HV.data();
    const scalar* hs = HS.data();
    const scalar* kk = K.data();
    scalar* md = pc.mDot.data();
    scalar* q = wb.cQe.data();
    const scalar f = pc.relax;
    const scalar rootVSmall = std::sqrt(std::numeric_limits<scalar>::min());
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar Tsurf = (hs[c] * TS[c] + hv[c] * TV[c] + q[c]) / maxS(hs[c] + hv[c], rootVSmall);
            const scalar xw = ardenBuckPSat(Tsurf) / p[c];
            const scalar Lh = mvL.cell(c).Ha(p[c], Tsurf) - spV.Ha(p[c], Tsurf);
            const scalar freeSurf = aV[c] / (1 - aS[c]);
            const scalar W = mvV.cell(c).W;
            const scalar xc = Y[c] / Wi * W;
            const scalar D = rV[c] * dmV[c];
            const scalar r1 = maxS(1 - xc, scalar(0.001)), r2 = maxS(1 - xw, scalar(0.001));
            const scalar m = (1 - f) * md[c] - f * freeSurf * Wi / W * kk[c] * D * std::log(r1 / r2);
            md[c] = maxS(m, scalar(0));
            q[c] = md[c] * Lh;
        });
}

}  // namespace vela::solvers
