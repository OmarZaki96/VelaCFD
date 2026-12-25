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

}  // namespace vela::solvers
