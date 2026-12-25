// SPDX-License-Identifier: LicenseRef-VelaCFD
//
// adjointOptimisationFoam: porosity-based topology optimisation as OpenFOAM
// v2412 runs it (designVariables type topO, sensitivityType topO, the
// nullSpace update method). The design is one porosity value alpha per
// cell; a Helmholtz filter smooths it into alphaTilda and a projection
// sharpens that into beta, the indicator of the Brinkman sink (fvOptions
// topOSource) in the primal and adjoint momentum equations.

#include "vela/solvers/adjoint_topology.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <functional>
#include <limits>
#include <map>
#include <ostream>
#include <sstream>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/mesh/poly_mesh.hpp"
#include "vela/models/ras.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::solvers {

namespace {

using Subsets = std::array<std::vector<label>, 3>;

scalar sumOf(const std::vector<scalar>& v) {
    scalar s = 0;
    for (scalar x : v) s += x;
    return parallel::sum(s);
}

// OpenFOAM's Field<scalar> output in a log line: N(a b c).
std::string listText(const std::vector<scalar>& v, const std::function<std::string(double)>& num) {
    std::string s = std::to_string(v.size()) + "(";
    for (std::size_t i = 0; i < v.size(); ++i) s += (i ? " " : "") + num(v[i]);
    return s + ")";
}

// OpenFOAM polyMesh::geometricD: -1 for the directions of the empty
// patches' normals, and the bounding box span of the points.
struct MeshDirections {
    int gd[3] = {1, 1, 1};
    int nGeometricD = 3;
    Vec3 span{};
};
MeshDirections meshDirections(const fv::FvContext& ctx, const std::vector<Vec3>& points) {
    MeshDirections d;
    const FvMeshView m = ctx.view().m;
    Vec3 e{};
    for (const auto& p : ctx.patches())
        if (p.type == "empty")
            for (label i = 0; i < p.size; ++i) {
                const Vec3 sf = m.Sf[p.start + i];
                e = e + Vec3{std::abs(sf.x), std::abs(sf.y), std::abs(sf.z)};
            }
    e = Vec3{parallel::sum(e.x), parallel::sum(e.y), parallel::sum(e.z)};
    const scalar me = mag(e);
    if (me > 0) {
        e = e / me;
        const scalar c[3] = {e.x, e.y, e.z};
        for (int k = 0; k < 3; ++k)
            if (c[k] > scalar(1e-6)) {
                d.gd[k] = -1;
                --d.nGeometricD;
            }
    }
    const scalar big = std::numeric_limits<scalar>::max();
    Vec3 lo{big, big, big}, hi{-big, -big, -big};
    for (const Vec3& p : points) {
        lo = Vec3{std::min(lo.x, p.x), std::min(lo.y, p.y), std::min(lo.z, p.z)};
        hi = Vec3{std::max(hi.x, p.x), std::max(hi.y, p.y), std::max(hi.z, p.z)};
    }
    d.span = Vec3{parallel::max(hi.x) - parallel::min(lo.x), parallel::max(hi.y) - parallel::min(lo.y),
                  parallel::max(hi.z) - parallel::min(lo.z)};
    return d;
}

// sigmoidalHeaviside (width dNB) and smoothHeaviside (steepness b(t), t
// the time, 1 at time 0): the fluid indicator of a signed distance.
scalar heavisideValue(bool sigmoidal, scalar dNB, const fv::Function1<scalar>* b, scalar arg, double time) {
    if (sigmoidal) {
        const scalar pi = scalar(3.14159265358979323846);
        const scalar r = scalar(0.5) * (scalar(1) + arg / dNB + std::sin(pi * arg / dNB) / pi);
        return std::max(std::min(scalar(1), r), scalar(0));
    }
    const scalar bv = b->value(time == 0 ? 1. : time);
    return scalar(0.5) * (scalar(1) + std::tanh(bv * arg));
}

scalar heavisideDerivative(bool sigmoidal, scalar dNB, const fv::Function1<scalar>* b, scalar arg, double time) {
    if (sigmoidal) {
        const scalar pi = scalar(3.14159265358979323846);
        const scalar lim = std::max(std::min(dNB, arg), -dNB);
        return scalar(0.5) * (scalar(1) + std::cos(pi * lim / dNB)) / dNB;
    }
    const scalar bv = b->value(time == 0 ? 1. : time);
    const scalar th = std::tanh(bv * arg);
    return scalar(0.5) * bv * (scalar(1) - th * th);
}

scalar comp(const Vec3& v, int k) { return k == 0 ? v.x : (k == 1 ? v.y : v.z); }

}  // namespace

// ---- design variables --------------------------------------------------------------------

void AdjointOptimisationSolver::readTopO(const io::Dictionary& dv) {
    const fv::FvContext& ctx = *ctx_;
    const FvMeshView m = ctx.view().m;
    const label nc = ctx.nCells();
    const auto& patches = ctx.patches();
    topO_ = std::make_unique<TopO>();
    TopO& t = *topO_;
    t.levelSet = dv.getOrDefault<std::string>("type", "topO") == "levelSet";
    log_ << "designVariables type : " << (t.levelSet ? "levelSet" : "topO") << "\n";
    if (t.levelSet && parallel::nRanks() > 1)
        io::refuse("levelSet decomposed", "a level-set topology optimisation of a decomposed case");
    // sensitivityTopO: includeDistance defaults to the adjoint turbulence
    // model's (true for adjointSpalartAllmaras); adjointEikonalSolver's
    // epsilon defaults to the wall distance's advectionDiffusion one.
    t.includeDistance = dv.getOrDefault<bool>("includeDistance", sa_ != nullptr);
    if (t.includeDistance && !sa_)
        io::refuse("includeDistance", "distance sensitivities without an adjoint turbulence model that uses them");
    includeDistance_ = includeDistance_ || t.includeDistance;
    {
        scalar eps = 0.1;
        if (const io::Dictionary* wd = case_.fvSchemes().findDict("wallDist"))
            if (const io::Dictionary* ad = wd->findDict("advectionDiffusionCoeffs"))
                eps = ad->getOrDefault<scalar>("epsilon", scalar(0.1));
        if (const io::Dictionary* ed = dv.findDict("adjointEikonalSolver")) {
            t.eikonalIters = ed->getOrDefault<label>("iters", 1000);
            t.eikonalTolerance = ed->getOrDefault<scalar>("tolerance", scalar(1e-6));
            eps = ed->getOrDefault<scalar>("epsilon", eps);
        }
        t.eikonalEpsilon = eps;
    }

    // topOZones.
    const auto zoneCells = [&](const std::string& key) {
        std::vector<std::vector<label>> out;
        std::vector<std::string> names;
        if (dv.findEntry(key)) names = dv.get<std::vector<std::string>>(key);
        for (const std::string& n : names) {
            const io::Zone* found = nullptr;
            for (const io::Zone& z : case_.meshExtras().cellZones)
                if (z.name == n) found = &z;
            if (!found) throw std::runtime_error("optimisationDict: " + key + ": no cellZone " + n);
            out.push_back(found->labels);
        }
        return out;
    };
    t.fixedPorous = zoneCells("fixedPorousZones");
    t.fixedPorousValues = dv.findEntry("fixedPorousValues") ? dv.get<std::vector<scalar>>("fixedPorousValues")
                                                            : std::vector<scalar>(t.fixedPorous.size(), 1);
    if (t.fixedPorousValues.size() != t.fixedPorous.size())
        throw std::runtime_error("Number of fixedPorousValues and fixedPorousZones don't agree!");
    t.fixedZero = zoneCells("fixedZeroPorousZones");
    t.adjointPorous = zoneCells("adjointPorousZones");

    // betaMax.
    const std::string bmType = dv.getOrDefault<std::string>("betaMaxType", "value");
    log_ << "betaMax type " << bmType << "\n";
    t.betaMax = dv.getOrDefault<scalar>("betaMax", 0);
    if (bmType == "Darcy" || bmType == "ReynoldsDarcy") {
        const io::Dictionary& c = dv.subDict(bmType + "Coeffs");
        scalar length = 0;
        if (c.findEntry("length")) {
            length = c.get<scalar>("length");
        } else {
            const auto inlets = c.get<std::vector<std::string>>("inletPatches");
            std::vector<label> ids;
            for (label pi = 0; pi < static_cast<label>(patches.size()); ++pi)
                for (const std::string& n : inlets)
                    if (patches[pi].name == n) ids.push_back(pi);
            const MeshDirections md = meshDirections(ctx, polyMesh_->points);
            if (md.nGeometricD != 3) {
                for (label pi : ids) {
                    scalar a = 0;
                    for (label i = 0; i < patches[pi].size; ++i) a += mag(m.Sf[patches[pi].start + i]);
                    length += parallel::sum(a);
                }
                for (int d = 0; d < 3; ++d)
                    if (md.gd[d] == -1) length /= comp(md.span, d);
            } else {
                // The inlets' hydraulic diameter 4 A / P, P the length of the
                // patch boundary edges (used by one face of the patch).
                if (parallel::nRanks() > 1)
                    io::refuse("betaMax " + bmType,
                               "betaMax " + bmType + " computed from the inlets of a decomposed 3-D mesh");
                const PolyMesh& pm = *polyMesh_;
                scalar perimeter = 0, area = 0;
                for (label pi : ids) {
                    std::map<std::pair<label, label>, label> uses;
                    std::vector<std::pair<label, label>> order;
                    const label start = pm.patches[static_cast<std::size_t>(pi)].start;
                    const label size = pm.patches[static_cast<std::size_t>(pi)].size;
                    for (label f = start; f < start + size; ++f) {
                        const label n = pm.faceSize(f);
                        for (label k = 0; k < n; ++k) {
                            const label a = pm.face(f)[k], b = pm.face(f)[(k + 1) % n];
                            const auto e = std::minmax(a, b);
                            if (uses[{e.first, e.second}]++ == 0) order.push_back({e.first, e.second});
                        }
                    }
                    for (label i = 0; i < patches[pi].size; ++i) area += mag(m.Sf[patches[pi].start + i]);
                    for (const auto& e : order)
                        if (uses[e] == 1) perimeter += mag(pm.points[e.second] - pm.points[e.first]);
                }
                length = scalar(4) * area / perimeter;
            }
        }
        if (bmType == "Darcy") {
            const scalar Da = c.getOrDefault<scalar>("Da", scalar(1e-5));
            t.betaMax = nu_ / Da / length / length;
        } else {
            const scalar ReDa = c.getOrDefault<scalar>("ReDa", scalar(1e-5));
            t.betaMax = c.get<scalar>("Uref") / ReDa / length;
        }
        log_ << "Computed a betaMax value of " << num(t.betaMax) << " based on a length of " << num(length) << "\n\n";
    } else if (bmType != "value") {
        io::refuse("betaMaxType " + bmType, "betaMaxType " + bmType + " (value, Darcy and ReynoldsDarcy)");
    }

    // IOcells: the cells next to patches of type patch.
    for (const auto& p : patches)
        if (p.type == "patch")
            for (label i = 0; i < p.size; ++i) t.ioCells.push_back(m.owner[p.start + i]);

    // fieldRegularisation.
    const io::Dictionary& rd = dv.subDict("regularisation");
    t.regularise = rd.getOrDefault<bool>("regularise", false) || t.levelSet;
    t.project = !t.levelSet && rd.getOrDefault<bool>("project", t.regularise);
    t.growFromWalls = rd.getOrDefault<bool>("growFromWalls", false);
    const std::string radiusType = rd.getOrDefault<std::string>("type", "isotropic");
    log_ << "regularisationRadius type " << radiusType << "\n";
    if (radiusType != "isotropic")
        io::refuse("regularisationRadius " + radiusType,
                   "regularisationRadius type " + radiusType + " (only isotropic)");
    {
        // isotropic::computeRadius: (mean cell volume, per unit depth of
        // the empty directions)^(1/nGeometricD) times meanRadiusMult.
        scalar sumV = 0;
        for (label c = 0; c < nc; ++c) sumV += m.V[c];
        scalar avgV = parallel::sum(sumV) / parallel::sum(static_cast<scalar>(nc));
        const MeshDirections md = meshDirections(ctx, polyMesh_->points);
        for (int d = 0; d < 3; ++d)
            if (md.gd[d] == -1) avgV /= comp(md.span, d);
        const scalar r = std::pow(avgV, scalar(1) / scalar(md.nGeometricD));
        const scalar mult = rd.getOrDefault<scalar>("meanRadiusMult", 10);
        if (!rd.findEntry("radius"))
            log_ << "Computed a mean radius of " << num(r) << " and multiplying with " << num(mult) << "\n";
        t.radius = rd.getOrDefault<scalar>("radius", mult * r) / (scalar(2) * std::sqrt(scalar(3)));
        log_ << "Using radius radius [0 1 0 0 0 0 0] " << num(t.radius) << "\n";
    }
    if (t.project) {
        t.interp = fv::TopOInterpolationFunction::read(rd, "regularisation");
        log_ << "topOInterpolationFunction type : " << t.interp.name() << "\n";
    }
    const std::string pde = rd.getOrDefault<std::string>("regularisationPDE", "Helmholtz");
    log_ << "regularisationPDE type " << pde << "\n";
    if (pde != "Helmholtz") io::refuse("regularisationPDE " + pde, "regularisationPDE " + pde + " (only Helmholtz)");
    t.iters = rd.getOrDefault<label>("iters", 500);
    t.tolerance = rd.getOrDefault<scalar>("tolerance", scalar(1e-6));
    t.wallValue = rd.getOrDefault<scalar>("wallValue", 1);
    (void)rd.getOrDefault<bool>("solveOnActiveCells", false);
    log_ << "Regularise " << (t.regularise ? "true" : "false") << "\nProject " << (t.project ? "true" : "false")
         << "\n";
    if (dv.getOrDefault<bool>("writeAllFields", false) || dv.getOrDefault<bool>("writeAllAlphaFields", false))
        io::refuse("writeAllFields", "topO writeAllFields (alpha and topOSens fields)");
    if (dv.getOrDefault<bool>("addFvOptions", false))
        io::refuse("addFvOptions", "topO addFvOptions (Brinkman sinks added by the design variables)");
    if (dv.findEntry("maxInitChange")) {
        t.maxInitChange = dv.get<scalar>("maxInitChange");
        t.maxInitChangeSet = true;
    }

    // The fields: alphaTilda (fixedValue 0 patches) and beta (zeroGradient).
    const std::string start = case_.dataDir() + "/" + startTimeName_;
    for (const char* f : {"alphaTilda", "beta", "uniform/topOVars", "uniform/topOVars.gz", "alphaTilda.gz", "beta.gz"})
        if (std::filesystem::exists(start + "/" + f))
            io::refuse("topO restart", std::string("a topology optimisation starting from ") + startTimeName_ + "/" +
                                           f + " (initial or restart design fields)");
    if (t.levelSet) {
        readLevelSet(dv);
        return;
    }
    if (t.regularise) t.alphaTilda = std::make_unique<fv::volScalarField>(ctx, "alphaTilda", scalar(0), "fixedValue");
    t.beta = std::make_unique<fv::volScalarField>(ctx, "beta", scalar(0), "zeroGradient");

    // topODesignVariables::initialize: the start time's alpha field, when
    // there is one, is the initial design.
    t.alpha.assign(static_cast<std::size_t>(nc), 0);
    for (const std::string& f : {start + "/alpha", start + "/alpha.gz"}) {
        if (!std::filesystem::exists(f)) continue;
        log_ << "Setting design variables based on the alpha field \n\n";
        const std::vector<double> v = io::readField(f).internalValues(static_cast<std::size_t>(nc));
        for (label c = 0; c < nc; ++c) t.alpha[c] = static_cast<scalar>(v[static_cast<std::size_t>(c)]);
        break;
    }
    std::vector<char> isActive(static_cast<std::size_t>(nc), 1);
    if (!t.adjointPorous.empty()) {
        for (const auto& z : t.adjointPorous) t.active.insert(t.active.end(), z.begin(), z.end());
    } else {
        for (const auto& z : t.fixedPorous)
            for (label c : z) isActive[c] = 0;
        for (const auto& z : t.fixedZero)
            for (label c : z) isActive[c] = 0;
        for (label c : t.ioCells) isActive[c] = 0;
        for (label c = 0; c < nc; ++c)
            if (isActive[c]) t.active.push_back(c);
    }
    if (t.growFromWalls)
        for (const auto& p : patches)
            if (isWallPatchType(p.type))
                for (label i = 0; i < p.size; ++i) t.alpha[m.owner[p.start + i]] = 1;
    // The Brinkman sinks read beta (bound first: the wall distance
    // recomputed by the update below carries them, as in v2412).
    fv::TopOBinding b;
    b.beta = [this]() { return static_cast<const scalar*>(topO_->beta->internal().data()); };
    b.betaMax = t.betaMax;
    for (const auto& o : fvOptions_->options()) fv::bindTopOSource(*o, b);
    topOUpdate(std::vector<scalar>(static_cast<std::size_t>(nc), 0));
}

void AdjointOptimisationSolver::topOUpdate(const std::vector<scalar>& correction) {
    TopO& t = *topO_;
    if (t.levelSet) {
        levelSetUpdate(correction);
        return;
    }
    const label nc = ctx_->nCells();
    // updateField: bounded to [0, 1] (adjointPorousZones only, when given).
    const auto bounded = [&](label c) {
        t.alpha[c] += std::min(std::max(t.alpha[c] + correction[c], scalar(0)), scalar(1.)) - t.alpha[c];
    };
    if (t.adjointPorous.empty()) {
        for (label c = 0; c < nc; ++c) bounded(c);
    } else {
        for (const auto& z : t.adjointPorous)
            for (label c : z) bounded(c);
    }
    // applyFixedValues.
    for (label c : t.ioCells) t.alpha[c] = 0;
    for (std::size_t z = 0; z < t.fixedPorous.size(); ++z)
        for (label c : t.fixedPorous[z]) t.alpha[c] = t.fixedPorousValues[z];
    for (const auto& z : t.fixedZero)
        for (label c : z) t.alpha[c] = 0;
    // fieldRegularisation::updateBeta.
    std::vector<scalar> arg = t.alpha;
    if (t.regularise) {
        topORegularise(t.alpha, arg, true);
        mem::synchronize();
        for (label c = 0; c < nc; ++c) t.alphaTilda->internal().data()[c] = arg[c];
    }
    mem::synchronize();
    scalar* beta = t.beta->internal().data();
    if (t.project) {
        const scalar bv = t.interp.bValue(time_->value());
        for (label c = 0; c < nc; ++c) beta[c] = t.interp.value(arg[c], bv);
    } else {
        for (label c = 0; c < nc; ++c) beta[c] = arg[c];
    }
    t.beta->correctBoundaryConditions();
    // wallDist::try_movePoints: the wall distance is recomputed, as its
    // equation may carry the topOSource term (v2412 advectionDiffusion).
    const label active = activePrimal_;
    for (label k = 0; k < nPrimalSolvers(); ++k) {
        activatePrimal(k);
        turbulence_->meshMoved();
    }
    activatePrimal(active);
    writeTopOIsoSurface();
}

// levelSetDesignVariables: the level-set values start as the wall distance
// (initialisation: a patchDistMethod, meshWave), bounded by plus or minus
// their maximum (plus SMALL); the first, zero, update gives aTilda, the
// signed distances and beta.
void AdjointOptimisationSolver::readLevelSet(const io::Dictionary& dv) {
    TopO& t = *topO_;
    const fv::FvContext& ctx = *ctx_;
    const FvMeshView m = ctx.view().m;
    const label nc = ctx.nCells();
    constexpr scalar small = sizeof(scalar) == 4 ? scalar(1e-6) : scalar(1e-15);
    // interpolation: the Heaviside function of the signed distances.
    const io::Dictionary& id = dv.subDict("interpolation");
    const std::string fn = id.get<std::string>("function");
    log_ << "topOInterpolationFunction type : " << fn << "\n";
    if (fn == "sigmoidalHeaviside") {
        t.sigmoidal = true;
        if (id.findEntry("d")) {
            t.dNB = id.get<scalar>("d");
        } else {
            // computeNearBandWidth: the mean cell volume per unit depth of
            // the first empty direction, to the 1/nGeometricD, times
            // meanRadiusMult (2).
            scalar sumV = 0;
            for (label c = 0; c < nc; ++c) sumV += m.V[c];
            scalar avgV = parallel::sum(sumV) / parallel::sum(static_cast<scalar>(nc));
            const MeshDirections md = meshDirections(ctx, polyMesh_->points);
            for (int d = 0; d < 3; ++d)
                if (md.gd[d] == -1) {
                    avgV /= comp(md.span, d);
                    break;
                }
            const scalar width = std::pow(avgV, scalar(1) / scalar(md.nGeometricD));
            const scalar mult =
                id.findEntry("meanRadiusMult") ? id.get<scalar>("meanRadiusMult") : id.getOrDefault<scalar>("scale", 2);
            t.dNB = mult * width;
        }
    } else if (fn == "smoothHeaviside") {
        t.sigmoidal = false;
        t.heavisideB = std::shared_ptr<fv::Function1<scalar>>(fv::Function1<scalar>::New("b", id));
    } else {
        io::refuse("levelSet interpolation " + fn,
                   "level-set interpolation function " + fn + " (sigmoidalHeaviside and smoothHeaviside)");
    }
    t.fixATildaValues = dv.getOrDefault<bool>("fixATildaValues", true);
    if (dv.getOrDefault<bool>("writeAllDistanceFields", false))
        io::refuse("writeAllDistanceFields", "levelSet writeAllDistanceFields (every intermediate field)");
    const std::string start = case_.dataDir() + "/" + startTimeName_;
    for (const char* f : {"aTilda", "aTilda.gz", "signedDistances", "signedDistances.gz", "alpha", "alpha.gz"})
        if (std::filesystem::exists(start + "/" + f))
            io::refuse("levelSet restart",
                       std::string("a level-set topology optimisation starting from ") + startTimeName_ + "/" + f);
    t.aTilda = std::make_unique<fv::volScalarField>(ctx, "aTilda", scalar(0), "zeroGradient");
    t.signedDistances = std::make_unique<fv::volScalarField>(ctx, "signedDistances", scalar(0), "zeroGradient");
    t.beta = std::make_unique<fv::volScalarField>(ctx, "beta", scalar(0), "calculated");

    // readField: the wall distance.
    const io::Dictionary& init = dv.subDict("initialisation");
    const std::string method = init.getOrDefault<std::string>("method", "meshWave");
    if (method != "meshWave")
        io::refuse("levelSet initialisation " + method,
                   "level-set initialisation method " + method + " (only meshWave)");
    const bool correctWalls = init.getOrDefault<bool>("correctWalls", true);
    const MeshGeometry geo = computeGeometry(*polyMesh_);
    const models::WallDistance wd = models::meshWaveWallDistance(*polyMesh_, geo, correctWalls);
    t.alpha.assign(wd.cells.begin(), wd.cells.end());
    scalar maxDist = -std::numeric_limits<scalar>::max();
    for (scalar v : t.alpha) maxDist = std::max(maxDist, v);
    maxDist = parallel::max(maxDist);
    t.lowerBound = -maxDist - small;
    t.upperBound = maxDist + small;

    // setActiveDesignVariables (the IO cells are not design variables).
    std::vector<char> isActive(static_cast<std::size_t>(nc), 1);
    if (!t.adjointPorous.empty()) {
        for (const auto& z : t.adjointPorous) t.active.insert(t.active.end(), z.begin(), z.end());
    } else {
        for (const auto& z : t.fixedZero)
            for (label c : z) isActive[c] = 0;
        for (const auto& z : t.fixedPorous)
            for (label c : z) isActive[c] = 0;
        for (label c : t.ioCells) isActive[c] = 0;
        for (label c = 0; c < nc; ++c)
            if (isActive[c]) t.active.push_back(c);
    }
    fv::TopOBinding b;
    b.beta = [this]() { return static_cast<const scalar*>(topO_->beta->internal().data()); };
    b.betaMax = t.betaMax;
    for (const auto& o : fvOptions_->options()) fv::bindTopOSource(*o, b);
    // v2412 builds the level set before the turbulence models: their first
    // wall distance (meshWave predictor, then the sourced equation) already
    // sees this design.
    levelSetUpdate(std::vector<scalar>(static_cast<std::size_t>(nc), 0), true);
}

// levelSetDesignVariables::update: alpha += correction; aTilda: alpha
// filtered (the IO and fixed-zero cells held at the upper bound); the
// signed distances from aTilda's zero iso-surface (a FaceCellWave from the
// cut faces and the fluid walls); beta = 1 - H(distance) with the fixed
// cells reset; the wall distance follows.
void AdjointOptimisationSolver::levelSetUpdate(const std::vector<scalar>& correction, bool initial) {
    TopO& t = *topO_;
    const label nc = ctx_->nCells();
    for (label c = 0; c < nc; ++c) t.alpha[c] += correction[c];
    std::vector<scalar> at;
    topORegularise(t.alpha, at, true, t.upperBound, t.fixATildaValues);
    mem::synchronize();
    for (label c = 0; c < nc; ++c) t.aTilda->internal().data()[c] = at[c];
    t.aTilda->correctBoundaryConditions();
    log_ << "Re-initilising the level-set distance field\n\n";
    std::vector<TopOSeed> seeds;
    writeTopOIsoSurface(&seeds);
    const std::vector<scalar> d2 = topOSeedWave(seeds);
    mem::synchronize();
    scalar* sd = t.signedDistances->internal().data();
    for (label c = 0; c < nc; ++c)
        if (d2[c] >= 0) sd[c] = (at[c] >= 0 ? scalar(1) : scalar(-1)) * std::sqrt(d2[c]);
    t.signedDistances->correctBoundaryConditions();
    // updateBeta, applyFixedPorosityValues.
    mem::synchronize();
    scalar* beta = t.beta->internal().data();
    const double time = time_->value();
    for (label c = 0; c < nc; ++c)
        beta[c] = scalar(1) - heavisideValue(t.sigmoidal, t.dNB, t.heavisideB.get(), sd[c], time);
    for (label c : t.ioCells) beta[c] = 0;
    for (const auto& z : t.fixedZero)
        for (label c : z) beta[c] = 0;
    for (std::size_t z = 0; z < t.fixedPorous.size(); ++z)
        for (label c : t.fixedPorous[z]) beta[c] = t.fixedPorousValues[z] >= 0 ? scalar(0) : scalar(1);
    t.beta->correctBoundaryConditions();
    const label active = activePrimal_;
    for (label k = 0; k < nPrimalSolvers(); ++k) {
        activatePrimal(k);
        if (initial)
            turbulence_->recomputeWallDistance();
        else
            turbulence_->meshMoved();
    }
    activatePrimal(active);
}

// Helmholtz::regularise: (1 - r^2 laplacian) result = source, iterated
// until the initial residual drops below the tolerance, with the fixed
// cells (IOcells, fixed zones) set. On a topology field with growFromWalls
// the walls hold wallValue.
void AdjointOptimisationSolver::topORegularise(const std::vector<scalar>& source, std::vector<scalar>& result,
                                               bool isTopoField, scalar minSetValue, bool fixValues) {
    const TopO& t = *topO_;
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells();
    std::vector<fv::PatchFieldSpec<scalar>> specs;
    for (const auto& p : ctx.patches()) {
        fv::PatchFieldSpec<scalar> s;
        const bool constraint = p.type == "empty" || ctx.coupledPatch(&p - &ctx.patches()[0]) || p.type == "symmetry" ||
                                p.type == "symmetryPlane" || p.type == "wedge";
        s.type = constraint ? p.type : (t.growFromWalls ? "fixedValue" : "zeroGradient");
        const scalar v = isTopoField && t.growFromWalls && isWallPatchType(p.type) ? t.wallValue : scalar(0);
        s.value.assign(static_cast<std::size_t>(p.size), v);
        specs.push_back(std::move(s));
    }
    fv::volScalarField bTilda(ctx, "bTilda", std::vector<scalar>(static_cast<std::size_t>(nc), 0), specs);
    // setValues: IOcells, fixedPorousZones, fixedZeroPorousZones (in order).
    std::vector<scalar> maskH(static_cast<std::size_t>(nc), 0), valH(static_cast<std::size_t>(nc), 0);
    for (label c : t.ioCells) {
        maskH[c] = 1;
        valH[c] = minSetValue;
    }
    for (std::size_t z = 0; z < t.fixedPorous.size(); ++z)
        for (label c : t.fixedPorous[z]) {
            maskH[c] = 1;
            valH[c] = isTopoField ? t.fixedPorousValues[z] : scalar(0);
        }
    for (const auto& z : t.fixedZero)
        for (label c : z) {
            maskH[c] = 1;
            valH[c] = minSetValue;
        }
    const Array<scalar> mask(maskH), vals(valH), src(source);
    const fv::LaplacianScheme ls = schemes_.laplacian("laplacian(sqr(radius),bTilda)");
    const fv::GradScheme gs = schemes_.grad("grad(bTilda)");
    for (label iter = 0; iter < t.iters; ++iter) {
        fv::fvScalarMatrix M = fv::fvm::Sp(scalar(1), bTilda);
        M.addSource(src, 1);
        M -= fv::fvm::laplacian(t.radius * t.radius, bTilda, ls, gs);
        if (fixValues) M.setValues(mask, vals);
        const auto perf = M.solve(linearSolver("bTilda"));
        logSolve(perf, false);
        const scalar residual = perf.empty() ? 0 : std::abs(perf[0].initialResidual);
        logExecutionTime();
        if (residual < t.tolerance) {
            log_ << "\n***Reached regularisation equation convergence limit, iteration " << iter << "***\n\n";
            break;
        }
    }
    mem::synchronize();
    result.assign(bTilda.internal().data(), bTilda.internal().data() + nc);
}

// ---- objectives --------------------------------------------------------------------------

// objectiveTopOVolume: (1 - sum(beta V)/sum(V) - p)/p; topOSolidVolume:
// (sum(beta V)/sum(V) - p)/p (without the division unless percentInDenom).
void AdjointOptimisationSolver::topOVolumeObjective(Objective& o, bool updateDerivatives) {
    o.J = 0;
    if (!topO_) return;
    const FvMeshView m = ctx_->view().m;
    const label nc = ctx_->nCells();
    mem::synchronize();
    const scalar* beta = topO_->beta->internal().data();
    scalar bv = 0, v = 0;
    for (label c = 0; c < nc; ++c) {
        bv += beta[c] * m.V[c];
        v += m.V[c];
    }
    bv = parallel::sum(bv);
    v = parallel::sum(v);
    const scalar p = o.percentage->value(time_->value());
    const bool fluid = o.type == "topOVolume";
    o.J = fluid ? scalar(1) - bv / v - p : bv / v - p;
    if (o.percentInDenom) o.J /= p;
    if (!updateDerivatives) return;
    o.dJdb = (fluid ? -scalar(1) : scalar(1)) / v;
    if (o.percentInDenom) o.dJdb /= p;
}

// ---- sensitivities -----------------------------------------------------------------------

// sensitivityTopO: the Brinkman term (U & Ua) through the topOSource
// options, the objectives' dJ/dbeta, zero in the fixed cells; then
// fieldRegularisation::postProcessSens (projection derivative, Helmholtz
// filter, times the cell volumes).
void AdjointOptimisationSolver::topOSensitivities() {
    TopO& t = *topO_;
    const label nc = ctx_->nCells();
    const FvMeshView m = ctx_->view().m;
    std::vector<scalar> sens(static_cast<std::size_t>(nc), 0);
    mem::synchronize();
    const scalar* beta = t.beta->internal().data();
    if (!isNullAdjoint_) {
        const Vec3* U = U_->internal().data();
        const Vec3* Ua = Ua_->internal().data();
        std::vector<scalar> mom(static_cast<std::size_t>(nc));
        for (label c = 0; c < nc; ++c) mom[c] = dot(U[c], Ua[c]);
        bool applied = false;
        for (const auto& o : fvOptions_->options())
            applied = fv::topOSourceSensitivities(*o, primalName(U_->name()), beta, nc, mom.data()) || applied;
        if (applied)
            for (label c = 0; c < nc; ++c) sens[c] += mom[c];
        // adjointSpalartAllmaras::topologySensitivities: nuTilda nuaTilda
        // through the options on nuTilda.
        if (sa_) {
            const std::vector<scalar> nt = saNuTilda();
            const scalar* nua = nuaTilda_->internal().data();
            std::vector<scalar> tm(static_cast<std::size_t>(nc));
            for (label c = 0; c < nc; ++c) tm[c] = nt[c] * nua[c];
            bool turb = false;
            for (const auto& o : fvOptions_->options())
                turb = fv::topOSourceSensitivities(*o, primalName("nuTilda"), beta, nc, tm.data()) || turb;
            if (turb)
                for (label c = 0; c < nc; ++c) sens[c] += tm[c];
        }
    }
    for (const Objective& o : objectives_)
        if (o.percentage)
            for (label c = 0; c < nc; ++c) sens[c] += o.weight * o.dJdb;
    // assembleSensitivities: the adjoint eikonal equation, then d da through
    // the options on the wall distance (yWall).
    if (!isNullAdjoint_ && sa_ && t.includeDistance) {
        eikonalIters_ = t.eikonalIters;
        eikonalTolerance_ = t.eikonalTolerance;
        eikonalEpsilon_ = t.eikonalEpsilon;
        solveAdjointEikonal(saDistanceSensitivities());
        daWritten_ = true;
        const std::vector<scalar> d = saY();
        mem::synchronize();
        const scalar* da = da_->internal().data();
        std::vector<scalar> ds(static_cast<std::size_t>(nc));
        for (label c = 0; c < nc; ++c) ds[c] = d[c] * da[c];
        bool dist = false;
        for (const auto& o : fvOptions_->options())
            dist = fv::topOSourceSensitivities(*o, "yWall", beta, nc, ds.data()) || dist;
        if (dist)
            for (label c = 0; c < nc; ++c) sens[c] += ds[c];
    }
    // zeroSensInFixedPorousZones.
    if (t.adjointPorous.empty()) {
        for (const auto& z : t.fixedPorous)
            for (label c : z) sens[c] = 0;
        for (const auto& z : t.fixedZero)
            for (label c : z) sens[c] = 0;
        for (label c : t.ioCells) sens[c] = 0;
    } else {
        std::vector<scalar> mask(static_cast<std::size_t>(nc), 0);
        for (const auto& z : t.adjointPorous)
            for (label c : z) mask[c] = 1;
        for (label c = 0; c < nc; ++c) sens[c] *= mask[c];
    }
    if (t.levelSet) {
        // levelSetDesignVariables::assembleSensitivities: times
        // -dH/d(distance), filtered, times the cell volumes.
        mem::synchronize();
        const scalar* sd = t.signedDistances->internal().data();
        for (label c = 0; c < nc; ++c)
            sens[c] *= -heavisideDerivative(t.sigmoidal, t.dNB, t.heavisideB.get(), sd[c], time_->value());
        topORegularise(sens, sens, false);
        for (label c = 0; c < nc; ++c) sens[c] *= m.V[c];
    } else if (t.project && !t.interp.isLinear()) {
        const std::vector<scalar> arg =
            t.regularise ? std::vector<scalar>(t.alphaTilda->internal().data(), t.alphaTilda->internal().data() + nc)
                         : t.alpha;
        const scalar bv = t.interp.bDerivative(time_->value());
        for (label c = 0; c < nc; ++c) sens[c] *= t.interp.derivative(arg[c], bv);
    }
    if (!t.levelSet) {
        if (t.regularise) topORegularise(sens, sens, false);
        for (label c = 0; c < nc; ++c) sens[c] *= m.V[c];
    }

    if (activeAdjoint_ < static_cast<label>(v2412Derivatives_.size())) {
        v2412Derivatives_[static_cast<std::size_t>(activeAdjoint_)] = sens;
        v2412DerivativesSet_[static_cast<std::size_t>(activeAdjoint_)] = 1;
    }
    solverSens_.assign(static_cast<std::size_t>(nc), 0);
    for (label c = 0; c < nc; ++c) solverSens_[c] = operatingPointWeight_ * sens[c];
}

// ---- nullSpace ---------------------------------------------------------------------------

void AdjointOptimisationSolver::readTopOLoop(const io::Dictionary& opt) {
    TopO& t = *topO_;
    const io::Dictionary& um = opt.subDict("updateMethod");
    updateMethod_ = um.get<std::string>("method");
    log_ << "updateMethod type : " << updateMethod_ << "\n";
    if (t.levelSet ? updateMethod_ != "MMA" : updateMethod_ != "nullSpace" && updateMethod_ != "ISQP")
        io::refuse("updateMethod " + updateMethod_, std::string(t.levelSet ? "level-set" : "porosity") +
                                                        " topology optimisation with updateMethod " + updateMethod_ +
                                                        (t.levelSet ? " (only MMA)" : " (nullSpace or ISQP)"));
    if (um.findEntry("eta")) {
        eta_ = um.get<scalar>("eta");
        etaSet_ = true;
    }
    if (opt.findDict("lineSearch") || um.findDict("lineSearch"))
        io::refuse("v2412 line search", "a line search in a topology optimisation");
    const std::string umd = case_.dataDir() + "/" + startTimeName_ + "/uniform/updateMethodDict";
    if (io::fileExists(umd)) io::refuse("updateMethodDict", "restarting a topology optimisation");
    const label nc = ctx_->nCells();
    t.correction.assign(static_cast<std::size_t>(nc), 0);
    if (updateMethod_ == "MMA") {
        if (!t.maxInitChangeSet && !etaSet_)
            throw std::runtime_error("Neither eta (updateMethod) or maxInitChange (designVariables) is set.");
        const io::Dictionary* cd = um.findDict("MMA");
        const std::size_t nv = t.alpha.size();
        const std::vector<scalar> lower(nv, t.lowerBound), upper(nv, t.upperBound);
        Mma::Inputs in;
        in.x = &t.alpha;
        in.active = &t.active;
        in.lowerBounds = &lower;
        in.upperBounds = &upper;
        t.mma = std::make_shared<Mma>();
        t.mma->read(cd ? *cd : um, in, static_cast<std::size_t>(nConstraintValues()), true);
        log_ << "lineSearch type : none\nNo line search method specified. Proceeding with constant step\n";
        return;
    }
    if (updateMethod_ == "ISQP") {
        if (!t.maxInitChangeSet && !etaSet_)
            throw std::runtime_error("Neither eta (updateMethod) or maxInitChange (designVariables) is set.");
        const io::Dictionary* cd = um.findDict("ISQP");
        const auto nConstraints = static_cast<std::size_t>(nConstraintValues());
        t.isqp = std::make_shared<Isqp>();
        // topODesignVariables: bounds 0 and 1.
        t.isqp->read(cd ? *cd : um, static_cast<std::size_t>(nc), t.active.size(), nConstraints, true, log_);
        log_ << "lineSearch type : none\nNo line search method specified. Proceeding with constant step\n";
        return;
    }
    // updateMethod::coeffsDict: the nullSpace subdictionary, or else the
    // updateMethod dictionary itself (optionalSubDict).
    const io::Dictionary* cd = um.findDict("nullSpace");
    const io::Dictionary& c = cd ? *cd : um;
    t.solveDual = c.getOrDefault<bool>("solveDualProblem", true);
    t.maxNewtonIters = c.getOrDefault<label>("maxIters", 6000);
    t.maxLineSearchIters = c.getOrDefault<label>("maxLineSearchIters", 10);
    (void)c.getOrDefault<label>("maxCGIters", t.maxNewtonIters);
    t.dualTolerance = c.getOrDefault<scalar>("dualTolerance", scalar(1e-12));
    t.epsConstr = c.getOrDefault<scalar>("violatedConstraintsThreshold", scalar(1e-3));
    t.epsPerturb = c.getOrDefault<scalar>("perturbation", scalar(1e-2));
    t.aJ = c.getOrDefault<scalar>("aJ", 1);
    t.aC = c.getOrDefault<scalar>("aC", 1);
    t.adaptiveStep = c.getOrDefault<bool>("adaptiveStep", true);
    t.lastAcceleratedCycle = c.getOrDefault<label>("lastAcceleratedCycle", 20);
    t.strictMaxDVChange = c.getOrDefault<bool>("strictMaxDVChange", false);
    t.targetConstraintReduction = c.getOrDefault<scalar>("targetConstraintReduction", scalar(0.5));
    t.bcMult = c.getOrDefault<scalar>("boundConstraintsMult", scalar(0.5));
    if (c.findEntry("maxDVChange")) {
        t.maxDVChange = c.get<scalar>("maxDVChange");
        t.maxDVChangeSet = true;
    } else if (t.maxInitChangeSet) {
        t.maxDVChange = t.maxInitChange;
        t.maxDVChangeSet = true;
    } else if (t.adaptiveStep) {
        throw std::runtime_error(
            "nullSpace: either maxInitChange or maxDVChange has to be setup when using an "
            "adaptive step");
    }

    // All design variables on their bounds: perturbed by
    // perturbation*(upper - lower) towards the inside.
    bool nonBound = false;
    for (label a : t.active)
        nonBound =
            nonBound || (std::abs(t.alpha[a]) >= scalar(1e-15) && std::abs(t.alpha[a] - scalar(1)) >= scalar(1e-15));
    if (parallel::max(nonBound ? scalar(1) : scalar(0)) == 0) {
        log_ << "--> FOAM Warning : \n    All design variables lay on their bound values.\n\tThis will lead to "
                "singular matrices in nullSpace\n\tPerturbing the design variables by "
             << num(t.epsPerturb) << "*(upperBound - lowerBounds)\n\n";
        std::vector<scalar> update(static_cast<std::size_t>(nc), 0);
        for (label a : t.active) {
            if (std::abs(t.alpha[a]) < scalar(1e-15)) update[a] = t.epsPerturb;
            if (std::abs(t.alpha[a] - scalar(1)) < scalar(1e-15)) update[a] = -t.epsPerturb;
        }
        topOUpdate(update);
    }
    log_ << "lineSearch type : none\nNo line search method specified. Proceeding with constant step\n";
}

std::vector<scalar> AdjointOptimisationSolver::nullSpaceCorrection() {
    TopO& t = *topO_;
    const std::vector<label>& act = t.active;
    const std::size_t na = act.size();
    const std::vector<std::vector<scalar>>& cAll = constraintSens_;
    // Constraint derivatives over the active variables.
    std::vector<std::vector<scalar>> cd(cAll.size(), std::vector<scalar>(na));
    for (std::size_t i = 0; i < cAll.size(); ++i)
        for (std::size_t k = 0; k < na; ++k) cd[i][k] = cAll[i][act[k]];
    std::vector<scalar> obj(na);
    for (std::size_t k = 0; k < na; ++k) obj[k] = objectiveSens_[act[k]];
    const auto gsum = [](const std::vector<scalar>& v) { return sumOf(v); };
    const auto x = [&](label k) { return t.alpha[act[k]]; };

    // updateViolatedConstraintsSubsets.
    const auto violated = [&](int i, const std::vector<scalar>& c) {
        t.iTilda[i].clear();
        for (std::size_t k = 0; k < c.size(); ++k)
            if (c[k] >= 0) t.iTilda[i].push_back(static_cast<label>(k));
        t.iTildaEps[i] = t.iTilda[i];
        for (std::size_t k = 0; k < c.size(); ++k)
            if (c[k] >= -t.epsConstr && c[k] < 0) t.iTildaEps[i].push_back(static_cast<label>(k));
    };
    violated(0, constraintValues_);
    {
        std::vector<scalar> lo(na), up(na);
        for (std::size_t k = 0; k < na; ++k) {
            lo[k] = scalar(0) - x(k);
            up[k] = x(k) - scalar(1);
        }
        violated(1, lo);
        violated(2, up);
    }
    // initialise.
    t.eps = 1;
    const std::size_t m = t.iTildaEps[0].size(), nl = t.iTildaEps[1].size(), nu = t.iTildaEps[2].size();
    t.mu.assign(m, 1);
    t.dualMu.assign(m, 1);
    t.l.assign(nl, 1);
    t.dualL.assign(nl, 1);
    t.u.assign(nu, 1);
    t.dualU.assign(nu, 1);
    t.dMu.assign(m, 0);
    t.dDualMu.assign(m, 0);
    t.dL.assign(nl, 0);
    t.dDualL.assign(nl, 0);
    t.dU.assign(nu, 0);
    t.dDualU.assign(nu, 0);
    const std::vector<label>& iFlow = t.iTildaEps[0];
    const std::vector<label>& iLower = t.iTildaEps[1];
    const std::vector<label>& iUpper = t.iTildaEps[2];
    const auto sub = [](const std::vector<scalar>& v, const std::vector<label>& idx) {
        std::vector<scalar> r(idx.size());
        for (std::size_t k = 0; k < idx.size(); ++k) r[k] = v[idx[k]];
        return r;
    };

    const auto residuals = [&]() {
        std::vector<scalar> res(2 * (m + nl + nu), 0);
        std::size_t ir = 0;
        std::vector<scalar> dLdx = obj;
        for (std::size_t i = 0; i < m; ++i)
            for (std::size_t k = 0; k < na; ++k) dLdx[k] += t.mu[i] * cd[iFlow[i]][k];
        for (std::size_t i = 0; i < nl; ++i) dLdx[iLower[i]] -= t.l[i];
        for (std::size_t i = 0; i < nu; ++i) dLdx[iUpper[i]] += t.u[i];
        for (std::size_t i = 0; i < m; ++i) {
            std::vector<scalar> pr(na);
            for (std::size_t k = 0; k < na; ++k) pr[k] = dLdx[k] * cd[iFlow[i]][k];
            res[ir++] = 2 * gsum(pr) - t.dualMu[i];
        }
        for (std::size_t i = 0; i < m; ++i) res[ir++] = t.mu[i] * t.dualMu[i] - t.eps;
        for (std::size_t i = 0; i < nl; ++i) res[ir++] = -t.dualL[i] - 2 * dLdx[iLower[i]];
        for (std::size_t i = 0; i < nu; ++i) res[ir++] = -t.dualU[i] + 2 * dLdx[iUpper[i]];
        for (std::size_t i = 0; i < nl; ++i) res[ir++] = t.l[i] * t.dualL[i] - t.eps;
        for (std::size_t i = 0; i < nu; ++i) res[ir++] = t.u[i] * t.dualU[i] - t.eps;
        return res;
    };
    const auto maxMag = [](const std::vector<scalar>& v) {
        scalar r = -std::numeric_limits<scalar>::max();
        for (scalar a : v) r = std::max(r, std::abs(a));
        return parallel::max(r);
    };
    const auto norm = [&](const std::vector<scalar>& v) {
        std::vector<scalar> s(v.size());
        for (std::size_t k = 0; k < v.size(); ++k) s[k] = v[k] * v[k];
        return std::sqrt(gsum(s));
    };

    const auto newtonDirection = [&]() {
        std::fill(t.dMu.begin(), t.dMu.end(), 0);
        std::fill(t.dDualMu.begin(), t.dDualMu.end(), 0);
        std::fill(t.dL.begin(), t.dL.end(), 0);
        std::fill(t.dDualL.begin(), t.dDualL.end(), 0);
        std::fill(t.dU.begin(), t.dU.end(), 0);
        std::fill(t.dDualU.begin(), t.dDualU.end(), 0);
        const std::vector<scalar> res = residuals();
        std::vector<scalar> diagKsi(nl, 0), rhsKsi(nl, 0), diagEta(nu, 0), rhsEta(nu, 0);
        for (std::size_t j = 0; j < nl; ++j) {
            diagKsi[j] = scalar(1) / (2 + t.dualL[j] / t.l[j]);
            rhsKsi[j] = -(res[2 * m + j] + res[2 * m + nl + nu + j] / t.l[j]) * diagKsi[j];
        }
        for (std::size_t j = 0; j < nu; ++j) {
            diagEta[j] = scalar(1) / (2 + t.dualU[j] / t.u[j]);
            rhsEta[j] = -(res[2 * m + nl + j] + res[2 * m + 2 * nl + nu + j] / t.u[j]) * diagEta[j];
        }
        std::vector<scalar> lhs(m * m, 0), rhs(m, 0);
        const auto weighted = [&](const std::vector<scalar>& a, const std::vector<scalar>& b,
                                  const std::vector<scalar>& w) {
            std::vector<scalar> s(a.size());
            for (std::size_t k = 0; k < a.size(); ++k) s[k] = a[k] * b[k] * w[k];
            return gsum(s);
        };
        const auto inner = [&](const std::vector<scalar>& a, const std::vector<scalar>& b) {
            std::vector<scalar> s(a.size());
            for (std::size_t k = 0; k < a.size(); ++k) s[k] = a[k] * b[k];
            return gsum(s);
        };
        for (std::size_t i = 0; i < m; ++i) {
            const std::vector<scalar>& dci = cd[iFlow[i]];
            lhs[i * m + i] += 2 * inner(dci, dci) + t.dualMu[i] / t.mu[i];
            rhs[i] -= res[i] + res[m + i] / t.mu[i];
            const std::vector<scalar> dciKsi = sub(dci, iLower), dciEta = sub(dci, iUpper);
            lhs[i * m + i] -= 4 * weighted(dciKsi, dciKsi, diagKsi) + 4 * weighted(dciEta, dciEta, diagEta);
            rhs[i] += 2 * inner(dciKsi, rhsKsi) - 2 * inner(dciEta, rhsEta);
            for (std::size_t j = i + 1; j < m; ++j) {
                const std::vector<scalar>& dcj = cd[iFlow[j]];
                const scalar ij = 2 * inner(dci, dcj);
                lhs[i * m + j] += ij;
                lhs[j * m + i] += ij;
                const std::vector<scalar> dcjKsi = sub(dcj, iLower), dcjEta = sub(dcj, iUpper);
                const scalar ksi = 4 * weighted(dciKsi, dcjKsi, diagKsi);
                const scalar eta = 4 * weighted(dciEta, dcjEta, diagEta);
                lhs[i * m + j] -= ksi + eta;
                lhs[j * m + i] -= ksi + eta;
            }
        }
        if (m) {
            t.dMu = luSolve(lhs, rhs);
            for (std::size_t i = 0; i < m; ++i) t.dDualMu[i] = -(t.dMu[i] * t.dualMu[i] + res[m + i]) / t.mu[i];
        }
        std::fill(t.dL.begin(), t.dL.end(), 0);
        std::fill(t.dU.begin(), t.dU.end(), 0);
        for (std::size_t i = 0; i < m; ++i) {
            const std::vector<scalar>& dci = cd[iFlow[i]];
            for (std::size_t j = 0; j < nl; ++j) t.dL[j] += dci[iLower[j]] * t.dMu[i];
            for (std::size_t j = 0; j < nu; ++j) t.dU[j] -= dci[iUpper[j]] * t.dMu[i];
        }
        for (std::size_t j = 0; j < nl; ++j) {
            t.dL[j] *= 2 * diagKsi[j];
            t.dL[j] += rhsKsi[j];
        }
        for (std::size_t j = 0; j < nu; ++j) {
            t.dU[j] *= 2 * diagEta[j];
            t.dU[j] += rhsEta[j];
        }
        for (std::size_t j = 0; j < nl; ++j) t.dDualL[j] = -(t.dualL[j] * t.dL[j] + res[2 * m + nl + nu + j]) / t.l[j];
        for (std::size_t j = 0; j < nu; ++j)
            t.dDualU[j] = -(t.dualU[j] * t.dU[j] + res[2 * m + 2 * nl + nu + j]) / t.u[j];
    };
    const auto updateSolution = [&](scalar step) {
        for (std::size_t i = 0; i < m; ++i) {
            t.mu[i] += step * t.dMu[i];
            t.dualMu[i] += step * t.dDualMu[i];
        }
        for (std::size_t i = 0; i < nl; ++i) {
            t.l[i] += step * t.dL[i];
            t.dualL[i] += step * t.dDualL[i];
        }
        for (std::size_t i = 0; i < nu; ++i) {
            t.u[i] += step * t.dU[i];
            t.dualU[i] += step * t.dDualU[i];
        }
    };
    const auto lineSearch = [&]() {
        scalar step = 1;
        const auto adjust = [&](scalar value, scalar update) {
            if (scalar(0.99) * value + step * update < scalar(0)) step = -scalar(0.99) * value / update;
        };
        for (std::size_t i = 0; i < m; ++i) {
            adjust(t.mu[i], t.dMu[i]);
            adjust(t.dualMu[i], t.dDualMu[i]);
        }
        for (std::size_t i = 0; i < nl; ++i) {
            adjust(t.l[i], t.dL[i]);
            adjust(t.dualL[i], t.dDualL[i]);
        }
        for (std::size_t i = 0; i < nu; ++i) {
            adjust(t.u[i], t.dU[i]);
            adjust(t.dualU[i], t.dDualU[i]);
        }
        step = parallel::min(step);
        const scalar normOld = norm(residuals());
        scalar maxRes = std::numeric_limits<scalar>::max();
        for (label i = 0; i < t.maxLineSearchIters; ++i) {
            updateSolution(step);
            const std::vector<scalar> resNew = residuals();
            const scalar normNew = norm(resNew);
            maxRes = maxMag(resNew);
            if (normNew < normOld) break;
            updateSolution(-step);
            step *= scalar(0.5);
            if (i == t.maxLineSearchIters - 1) {
                t.eps *= scalar(1.5);
                log_ << "Line search could not find a step that reduced residuals while satisfying the constraints\n"
                     << "Increasing eps to " << num(t.eps) << "\n";
            }
        }
        return maxRes;
    };

    // solveDualProblem.
    if (m + nl + nu && t.solveDual) {
        scalar resMax = maxMag(residuals());
        label iter = 0;
        do {
            if (resMax < scalar(0.9) * t.eps) t.eps *= scalar(0.1);
            newtonDirection();
            resMax = lineSearch();
            logExecutionTime();
        } while (iter++ < t.maxNewtonIters && (t.eps > t.dualTolerance || resMax > scalar(0.9) * t.eps));
        log_ << "Solved the dual Newton problem in " << iter << " iterations \n\n";
        log_ << "fluid related Lagrange mults " << listText(t.mu, [this](double v) { return num(v); }) << "\n";
    }

    // updateNullAndRangeSpaceSubsets.
    if (t.solveDual) {
        const auto correctionIndices = [&](int i, const std::vector<scalar>& lm, const std::vector<scalar>& dual) {
            const std::vector<label>& first = t.iTildaEps[i];
            t.iHat[i].clear();
            for (std::size_t j = 0; j < t.iTilda[i].size(); ++j)
                if (lm[j] > dual[j]) t.iHat[i].push_back(first[j]);
            t.iRange[i] = t.iTilda[i];
            for (std::size_t j = t.iTilda[i].size(); j < t.iTildaEps[i].size(); ++j)
                if (lm[j] > dual[j]) {
                    t.iHat[i].push_back(first[j]);
                    t.iRange[i].push_back(first[j]);
                }
        };
        correctionIndices(0, t.mu, t.dualMu);
        correctionIndices(1, t.l, t.dualL);
        correctionIndices(2, t.u, t.dualU);
    } else {
        t.iHat = t.iTildaEps;
        t.iRange = t.iTildaEps;
    }

    // correction.
    const auto Av = [&](const std::vector<scalar>& v, const Subsets& s) {
        const std::size_t sm = s[0].size(), snl = s[1].size(), snu = s[2].size();
        std::vector<scalar> r(sm + snl + snu, 0);
        for (std::size_t ic = 0; ic < sm; ++ic) {
            std::vector<scalar> p(na);
            for (std::size_t k = 0; k < na; ++k) p[k] = cd[s[0][ic]][k] * v[k];
            r[ic] += gsum(p);
        }
        for (std::size_t il = 0; il < snl; ++il) r[sm + il] = -v[s[1][il]];
        for (std::size_t iu = 0; iu < snu; ++iu) r[sm + snl + iu] = v[s[2][iu]];
        return r;
    };
    const auto ATv = [&](const std::vector<scalar>& v, const Subsets& s) {
        const std::size_t sm = s[0].size(), snl = s[1].size();
        std::vector<scalar> r(na, 0);
        for (std::size_t ic = 0; ic < sm; ++ic)
            for (std::size_t k = 0; k < na; ++k) r[k] += cd[s[0][ic]][k] * v[ic];
        for (std::size_t il = 0; il < snl; ++il) r[s[1][il]] -= v[sm + il];
        for (std::size_t iu = 0; iu < s[2].size(); ++iu) r[s[2][iu]] += v[sm + snl + iu];
        return r;
    };
    const auto activeConstraints = [&](const Subsets& s) {
        std::vector<scalar> r;
        for (label i : s[0]) r.push_back(constraintValues_[i]);
        for (label i : s[1]) r.push_back(t.bcMult * (scalar(0) - x(i)));
        for (label i : s[2]) r.push_back(t.bcMult * (x(i) - scalar(1)));
        return r;
    };
    const auto constraintRelatedUpdate = [&](const std::vector<scalar>& rhs, const Subsets& s) {
        const std::size_t sm = s[0].size(), snl = s[1].size(), snu = s[2].size();
        std::vector<scalar> res(rhs.size(), 0), lhs(sm * sm, 0), r(sm, 0);
        const auto inner = [&](const std::vector<scalar>& a, const std::vector<scalar>& b) {
            std::vector<scalar> p(na);
            for (std::size_t k = 0; k < na; ++k) p[k] = a[k] * b[k];
            return gsum(p);
        };
        for (std::size_t i = 0; i < sm; ++i) {
            const std::vector<scalar>& dci = cd[s[0][i]];
            lhs[i * sm + i] += inner(dci, dci);
            scalar lo = 0, up = 0;
            for (label il : s[1]) lo -= dci[il] * dci[il];
            for (label iu : s[2]) up -= dci[iu] * dci[iu];
            lo = parallel::sum(lo);
            up = parallel::sum(up);
            lhs[i * sm + i] += lo + up;
            for (std::size_t j = i + 1; j < sm; ++j) {
                const std::vector<scalar>& dcj = cd[s[0][j]];
                const scalar ij = inner(dci, dcj);
                lhs[i * sm + j] += ij;
                lhs[j * sm + i] += ij;
                lo = 0;
                for (label il : s[1]) lo -= dci[il] * dcj[il];
                up = 0;
                for (label iu : s[2]) up -= dci[iu] * dcj[iu];
                lo = parallel::sum(lo);
                up = parallel::sum(up);
                lhs[i * sm + j] += lo + up;
                lhs[j * sm + i] += lo + up;
            }
            r[i] = rhs[i];
            lo = 0;
            for (std::size_t il = 0; il < snl; ++il) lo += dci[s[1][il]] * rhs[sm + il];
            up = 0;
            for (std::size_t iu = 0; iu < snu; ++iu) up -= dci[s[2][iu]] * rhs[sm + snl + iu];
            lo = parallel::sum(lo);
            up = parallel::sum(up);
            r[i] += lo + up;
        }
        for (std::size_t k = 0; k < snl; ++k) res[sm + k] = rhs[sm + k];
        for (std::size_t k = 0; k < snu; ++k) res[sm + snl + k] = rhs[sm + snl + k];
        if (sm) {
            const std::vector<scalar> solF = luSolve(lhs, r);
            for (std::size_t i = 0; i < sm; ++i) res[i] = solF[i];
            for (std::size_t i = 0; i < sm; ++i) {
                const std::vector<scalar>& dci = cd[s[0][i]];
                for (std::size_t il = 0; il < snl; ++il) res[sm + il] += dci[s[1][il]] * solF[i];
                for (std::size_t iu = 0; iu < snu; ++iu) res[sm + snl + iu] -= dci[s[2][iu]] * solF[i];
            }
        }
        return res;
    };
    const std::vector<scalar> rJ = Av(obj, t.iHat);
    const std::vector<scalar> lamdaJ = constraintRelatedUpdate(rJ, t.iHat);
    std::vector<scalar> ksiJ = ATv(lamdaJ, t.iHat);
    for (std::size_t k = 0; k < na; ++k) ksiJ[k] = obj[k] - ksiJ[k];
    const std::vector<scalar> g = activeConstraints(t.iRange);
    const std::vector<scalar> lamdaC = constraintRelatedUpdate(g, t.iRange);
    const std::vector<scalar> ksiC = ATv(lamdaC, t.iRange);
    const scalar maxKsiJ = maxMag(ksiJ);
    if (t.adaptiveStep && maxKsiJ > scalar(1e-300)) {
        if (t.counter < t.lastAcceleratedCycle)
            t.aJ = t.maxDVChange / eta_ / maxKsiJ;
        else if (t.strictMaxDVChange)
            t.aJ = std::min(t.aJ, t.maxDVChange / eta_ / maxKsiJ);
    }
    const scalar maxKsiC = maxMag(ksiC);
    if (t.adaptiveStep && maxKsiC > scalar(1e-300))
        t.aC = std::min(t.targetConstraintReduction / eta_, t.maxDVChange / eta_ / maxKsiC);
    for (std::size_t k = 0; k < na; ++k) t.correction[act[k]] = -eta_ * (t.aJ * ksiJ[k] + t.aC * ksiC[k]);
    ++t.counter;
    return t.correction;
}

// designVariablesUpdate::update with a fixed step: nullSpace correction,
// the first step scaled to maxInitChange, the design update.
void AdjointOptimisationSolver::topOUpdateDesign() {
    TopO& t = *topO_;
    objectiveAndConstraintValues();
    std::vector<scalar> correction;
    if (t.isqp) {
        const std::size_t nv = t.alpha.size();
        const std::vector<scalar> lower(nv, 0), upper(nv, 1);
        Isqp::Inputs in;
        in.x = &t.alpha;
        in.active = &t.active;
        in.objectiveDerivatives = &objectiveSens_;
        in.constraintDerivatives = &constraintSens_;
        in.constraintValues = &constraintValues_;
        in.lowerBounds = &lower;
        in.upperBounds = &upper;
        in.time = time_->value();
        correction = t.isqp->computeCorrection(in, eta_, log_);
    } else if (t.mma) {
        const std::size_t nv = t.alpha.size();
        const std::vector<scalar> lower(nv, t.lowerBound), upper(nv, t.upperBound);
        Mma::Inputs in;
        in.x = &t.alpha;
        in.active = &t.active;
        in.objectiveValue = objectiveValue_;
        in.objectiveDerivatives = &objectiveSens_;
        in.constraintValues = &constraintValues_;
        in.constraintDerivatives = &constraintSens_;
        in.lowerBounds = &lower;
        in.upperBounds = &upper;
        in.time = time_->value();
        correction = t.mma->computeCorrection(in, log_);
    } else {
        correction = nullSpaceCorrection();
    }
    if (!etaSet_) {
        // topODesignVariables::computeEta.
        scalar mx = 0;
        for (scalar c : correction) mx = std::max(mx, std::abs(c));
        mx = parallel::max(mx);
        log_ << "maxInitChange/maxChange \t" << num(t.maxInitChange) << "/" << num(mx) << "\n";
        const scalar eta = t.maxInitChange / mx;
        log_ << "Setting eta value to " << num(eta) << "\n";
        for (scalar& c : correction) c *= eta;
        eta_ *= eta;
        etaSet_ = true;
    }
    if (t.isqp) {
        // designVariablesUpdate::postUpdate: updateOldCorrection, then the
        // merit function file (SQPBase; mu stays 0 without a line search).
        t.isqp->setCorrection(correction);
        lamdas_ = t.isqp->lamdas();
        mu_ = 0;
        writeMeritFunction(static_cast<double>(t.isqp->counter()));
    }
    t.correction = correction;
    topOUpdate(correction);
    if (t.levelSet) t.alphaWriteIndex = time_->timeIndex();
    if (v2412Layout_) writeCpuCostRow(1, false);
}

// ---- output ------------------------------------------------------------------------------

void AdjointOptimisationSolver::writeTopOFields(std::vector<io::FieldData>& data) const {
    const TopO& t = *topO_;
    if (t.alphaTilda) data.push_back(toFieldData(*t.alphaTilda, dimensions(0, 0, -1)));
    // v2412 writes the zeroGradient design fields as zeroGradient (no value).
    const std::string zg = v2412Layout_ ? "zeroGradient" : "calculated";
    if (t.aTilda) data.push_back(toFieldData(*t.aTilda, dimensions(0, 0, 0), zg));
    if (t.signedDistances) data.push_back(toFieldData(*t.signedDistances, dimensions(0, 0, 0), zg));
    if (t.levelSet && t.alphaWriteIndex == time_->timeIndex()) {
        fv::volScalarField alpha(*ctx_, "alpha", scalar(0), "calculated");
        mem::synchronize();
        for (label c = 0; c < ctx_->nCells(); ++c) alpha.internal().data()[c] = t.alpha[c];
        data.push_back(toFieldData(alpha, dimensions(0, 1, 0)));
    }
    data.push_back(toFieldData(*t.beta, dimensions(0, 0, 0), t.levelSet ? std::string("calculated") : zg));
}

// <time>/uniform/topOVars (the design variables) and, in an optimisation,
// <time>/uniform/updateMethodDict (nullSpace::writeData).
void AdjointOptimisationSolver::writeTopOUniform() const {
    if (!parallel::master()) return;
    const TopO& t = *topO_;
    const std::string tn = time_->timeName();
    io::WriteOptions o = case_.control().writeOptions();
    const std::string base = case_.dataDir() + "/" + tn + "/uniform";
    std::filesystem::create_directories(base);
    const auto entry = [](const std::string& key) {
        std::string k = key;
        k.resize(std::max<std::size_t>(16, key.size() + 1), ' ');
        return k;
    };
    const auto scalarList = [&](const std::vector<scalar>& v) { return v2412ScalarList(v, o); };
    // levelSetDesignVariables::writeData: the bounds, then alpha.
    const std::string bounds =
        t.levelSet ? entry("lowerBound") + num(t.lowerBound) + ";\n" + entry("upperBound") + num(t.upperBound) + ";\n"
                   : std::string();
    io::writeFileContents(base + "/topOVars",
                          io::fileHeader(t.levelSet ? "levelSet" : "topO", tn + "/uniform", "topOVars", o) + bounds +
                              entry("alpha") + scalarList(t.alpha) + ";\n" + io::fileFooter(),
                          o.compress);
    if (!steadyOpt_) return;
    if (t.mma) {
        const std::string um = t.mma->writeData(etaSet_, eta_, scalarList, [this](scalar v) { return num(v); });
        io::writeFileContents(
            base + "/updateMethodDict",
            io::fileHeader(updateMethod_, tn + "/uniform", "updateMethodDict", o) + um + io::fileFooter(), o.compress);
        return;
    }
    if (t.isqp) {
        const std::string um = t.isqp->writeData(etaSet_, eta_, scalarList, [this](scalar v) { return num(v); });
        io::writeFileContents(
            base + "/updateMethodDict",
            io::fileHeader(updateMethod_, tn + "/uniform", "updateMethodDict", o) + um + io::fileFooter(), o.compress);
        return;
    }
    std::string um = entry("aJ") + num(t.aJ) + ";\n";
    if (etaSet_) um += entry("eta") + num(eta_) + ";\n";
    um += entry("counter") + std::to_string(t.counter) + ";\n";
    um += entry("correction") + scalarList(t.correction) + ";\n";
    io::writeFileContents(base + "/updateMethodDict",
                          io::fileHeader(updateMethod_, tn + "/uniform", "updateMethodDict", o) + um + io::fileFooter(),
                          o.compress);
}

}  // namespace vela::solvers
