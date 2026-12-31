// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Direct simulation Monte Carlo cloud (see dsmc_cloud.hpp). The arithmetic
// follows OpenFOAM's operation order (vector operations component by
// component, sums left to right) so that the same random numbers give the
// same parcels.
#include "vela/lagrangian/dsmc_cloud.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <limits>
#include <numeric>
#include <sstream>
#include <stdexcept>

#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/lagrangian/cloud_files.hpp"
#include "vela/mesh/coupling.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::lagrangian {

namespace {

// OpenFOAM v1912 constants (etc/controlDict DimensionedConstants, SI).
constexpr double kBoltzmann = 1.38065e-23;
constexpr double kPi = 3.14159265358979323846;
constexpr double kSmall = 1e-15;
constexpr double kRootVSmall = 1e-150;

// Double-precision vector with OpenFOAM's component-wise operations.
struct D3 {
    double x = 0, y = 0, z = 0;
};
D3 d3(const Vec3& v) { return {double(v.x), double(v.y), double(v.z)}; }
Vec3 v3(const D3& v) { return Vec3{static_cast<scalar>(v.x), static_cast<scalar>(v.y), static_cast<scalar>(v.z)}; }
D3 operator+(const D3& a, const D3& b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
D3 operator-(const D3& a, const D3& b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
D3 operator*(double s, const D3& a) { return {s * a.x, s * a.y, s * a.z}; }
D3 operator*(const D3& a, double s) { return {a.x * s, a.y * s, a.z * s}; }
D3 operator/(const D3& a, double s) { return {a.x / s, a.y / s, a.z / s}; }
double dot(const D3& a, const D3& b) {
    double s = a.x * b.x;
    s += a.y * b.y;
    s += a.z * b.z;
    return s;
}
D3 cross(const D3& a, const D3& b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
double mag(const D3& a) { return std::sqrt(dot(a, a)); }
// Foam::normalised
D3 normalised(const D3& a) {
    const double s = mag(a);
    return s < kRootVSmall ? D3{} : a / s;
}
// (I - 2 n n) & U, with the tensor formed first (particle::hitSymmetryPatch).
D3 reflect(const D3& n, const D3& U) {
    const D3 n2 = 2.0 * n;
    const double xx = 1 - n2.x * n.x, xy = 0 - n2.x * n.y, xz = 0 - n2.x * n.z;
    const double yx = 0 - n2.y * n.x, yy = 1 - n2.y * n.y, yz = 0 - n2.y * n.z;
    const double zx = 0 - n2.z * n.x, zy = 0 - n2.z * n.y, zz = 1 - n2.z * n.z;
    return {xx * U.x + xy * U.y + xz * U.z, yx * U.x + yy * U.y + yz * U.z, zx * U.x + zy * U.y + zz * U.z};
}

// reduce(sumOp) over OpenFOAM's tree communication: process p takes the
// sums of p + 2^j (2^j below p's lowest set bit), in order. n values each.
std::vector<double> treeSum(const std::vector<double>& mine) {
    if (!parallel::active()) return mine;
    const std::size_t n = mine.size();
    std::vector<double> all = parallel::allGathervOf(mine);
    const std::size_t np = n ? all.size() / n : 0;
    for (std::size_t step = 1; step < np; step *= 2)
        for (std::size_t q = 0; q + step < np; q += 2 * step)
            for (std::size_t j = 0; j < n; ++j) all[q * n + j] = all[q * n + j] + all[(q + step) * n + j];
    return std::vector<double>(all.begin(), all.begin() + static_cast<std::ptrdiff_t>(n));
}

long long globalCount(long long n) { return parallel::active() ? parallel::sum(n) : n; }

bool writesValue(const std::string& type) {
    return type == "calculated" || type == "fixedValue" || type == "processor";
}

// fvPatchField types whose assignment operators are no-ops in v1912.
bool assignmentIgnored(const std::string& type) { return type == "fixedValue"; }

}  // namespace

// ------------------------------------------------------------ construction

DsmcCloud::DsmcCloud(const std::string& name, const io::Case& c, const TrackMesh& mesh, const std::string& startTime,
                     std::ostream& log, bool initialise)
    : name_(name),
      case_(c),
      mesh_(mesh),
      view_(mesh.hostView()),
      v2412_(io::esiSince(2006)),  // ESI since v2006: barycentric draws in order
      log_(log),
      startTime_(startTime),
      initialiseOnly_(initialise) {
    of13_ = io::foundationDialect();
    // Decomposed runs: v1912 and v2412 seed each processor's generator with
    // its number (rndGen_(Pstream::myProcNo())); OpenFOAM 13's non-global
    // randomGenerator offsets each processor's seed (Random13::setProcessor).
    if (parallel::active()) {
        rnd_.reset(static_cast<std::uint32_t>(parallel::myRank()));
        procPatches_ = parallel::processorPatches(mesh.mesh(), c.meshExtras());
        for (const parallel::ProcessorPatch& pp : procPatches_)
            if (pp.referPatch >= 0)
                io::refuse("dsmc processorCyclic",
                           "processorCyclic patches are not supported yet by the DSMC cloud (parcels would have to "
                           "be transferred across them)");
    }
    if (of13_) {
        if (parallel::active()) Random13::setProcessor(parallel::myRank(), parallel::nRanks());
        rnd13_ = Random13(initialise ? 971501 : 149382906);
        normal13_ = rnd13_.generator();
    }
    const PolyMesh& pm = mesh_.mesh();
    V_.assign(mesh_.geometry().cellVolumes.begin(), mesh_.geometry().cellVolumes.end());
    faceAreas_ = mesh_.geometry().faceAreas;
    for (const auto& p : pm.patches) {
        if (p.type == "cyclicAMI" || p.type == "cyclicACMI" || p.type == "cyclicSlip" || p.type == "processorCyclic")
            io::refuse("dsmc " + p.type, "patch " + p.name + ": " + p.type +
                                             " patches are not supported yet by the DSMC cloud (parcels would have to "
                                             "be transferred across it)");
        if (p.type == "wedge")
            io::refuse("dsmc wedge", "patch " + p.name + ": wedge meshes are not supported by the DSMC cloud");
    }
    // cyclic patches: parcels cross to the neighbour patch's matching face;
    // on a rotational cyclic their velocity turns with the patch.
    cyclicNbr_.assign(pm.patches.size(), -1);
    cyclicForwardT_.assign(pm.patches.size(), Tensor(1, 0, 0, 0, 1, 0, 0, 0, 1));
    cyclicRotational_.assign(pm.patches.size(), 0);
    for (std::size_t i = 0; i < pm.patches.size(); ++i) {
        const auto& p = pm.patches[i];
        if (p.type != "cyclic") continue;
        label nbr = -1;
        for (std::size_t j = 0; j < pm.patches.size(); ++j)
            if (pm.patches[j].name == p.coupling.neighbourPatch) nbr = static_cast<label>(j);
        if (nbr < 0 || pm.patches[static_cast<std::size_t>(nbr)].size != p.size)
            throw std::runtime_error("patch " + p.name + ": cyclic neighbour patch '" + p.coupling.neighbourPatch +
                                     "' not found or of another size");
        bool identity = true;
        cyclicForwardT_[i] =
            cyclicForwardTransform(pm, mesh_.geometry(), p, pm.patches[static_cast<std::size_t>(nbr)], identity);
        cyclicRotational_[i] = identity ? 0 : 1;
        cyclicNbr_[i] = nbr;
    }
    // solutionD: -1 in the directions normal to empty patches.
    for (const auto& p : pm.patches) {
        if (p.type != "empty" || p.size == 0) continue;
        const Vec3 a = faceAreas_[static_cast<std::size_t>(p.start)];
        const double ax = std::abs(double(a.x)), ay = std::abs(double(a.y)), az = std::abs(double(a.z));
        const double m = std::max(ax, std::max(ay, az));
        if (ax == m) solutionD_[0] = -1;
        if (ay == m) solutionD_[1] = -1;
        if (az == m) solutionD_[2] = -1;
    }
    if (parallel::active()) {
        // (mesh.solutionD() is that of the whole mesh.)
        scalar d[3] = {scalar(-solutionD_[0]), scalar(-solutionD_[1]), scalar(-solutionD_[2])};
        parallel::max(d, 3);
        for (int k = 0; k < 3; ++k) solutionD_[k] = d[k] > 0 ? -1 : solutionD_[k];
    }

    precision_ = case_.control().writePrecision;
    propsFile_ = case_.constantDir() + "/" + name_ + "Properties";
    if (!io::fileExists(propsFile_)) throw std::runtime_error(propsFile_ + " not found");
    io::ParseOptions po;
    po.caseDir = case_.dir();
    static thread_local io::Dictionary props;
    props = io::readDictionary(propsFile_, po);
    io::notices().watch(props, propsFile_, {});
    typeIdList_ = props.get<std::vector<std::string>>("typeIdList");
    nParticle_ = props.get<double>("nEquivalentParticles");
    log_ << "\nConstructing constant properties for\n";
    const io::Dictionary& molDicts = props.subDict("moleculeProperties");
    for (const std::string& id : typeIdList_) {
        log_ << "    " << id << "\n";
        const io::Dictionary& d = molDicts.subDict(id);
        DsmcConstProps cp;
        cp.name = id;
        cp.mass = d.get<double>("mass");
        cp.d = d.get<double>("diameter");
        cp.iDof = d.get<int>("internalDegreesOfFreedom");
        cp.omega = d.get<double>("omega");
        if (cp.iDof < 0 || cp.iDof > 255)
            throw std::runtime_error(propsFile_ + ": internalDegreesOfFreedom of " + id + " out of range");
        constProps_.push_back(cp);
    }

    const std::size_t nc = static_cast<std::size_t>(pm.nCells);
    if (initialise) {
        // dsmcInitialise builds the cloud without its models: their entries
        // are not read (and not errors) in that run.
        for (const io::Entry* e : props.entries()) {
            const std::string& k = e->keyword();
            if (k.find("Model") != std::string::npos || (k.size() > 6 && k.compare(k.size() - 6, 6, "Coeffs") == 0))
                markEntryTreeUsed(*e);
        }
        io::DimensionSet d;
        d.exponents = {0, 3, -1, 0, 0, 0, 0};
        sigmaTcRMax_ = makeField(name_ + "SigmaTcRMax", 1, d, 0, "zeroGradient");
        return;
    }

    // Models (DSMCCloud's constructor order: fields, then the models).
    sigmaTcRMax_ = readField(name_ + "SigmaTcRMax", 1);
    remainder_.assign(nc, 0);
    q_ = readField("q", 1);
    fD_ = readField("fD", 3);
    rhoN_ = readField("rhoN", 1);
    rhoM_ = readField("rhoM", 1);
    dsmcRhoN_ = readField("dsmcRhoN", 1);
    linearKE_ = readField("linearKE", 1);
    internalE_ = readField("internalE", 1);
    iDof_ = readField("iDof", 1);
    momentum_ = readField("momentum", 3);
    boundaryT_ = readField("boundaryT", 1);
    boundaryU_ = readField("boundaryU", 3);

    const std::string bc = props.get<std::string>("BinaryCollisionModel");
    if (bc == "none") {
        collisionModel_ = 0;
    } else if (bc == "VariableHardSphere" || bc == "LarsenBorgnakkeVariableHardSphere") {
        const io::Dictionary& cd = props.subDict(bc + "Coeffs");
        Tref_ = cd.get<double>("Tref");
        collisionModel_ = bc == "VariableHardSphere" ? 1 : 2;
        if (collisionModel_ == 2) relaxationCollisionNumber_ = cd.get<double>("relaxationCollisionNumber");
    } else {
        io::refuse("BinaryCollisionModel", propsFile_ + ": BinaryCollisionModel " + bc +
                                               " (none, VariableHardSphere, LarsenBorgnakkeVariableHardSphere)");
    }
    const std::string wm = props.get<std::string>("WallInteractionModel");
    if (wm == "SpecularReflection") {
        wallModel_ = 0;
    } else if (wm == "MaxwellianThermal") {
        wallModel_ = 1;
    } else if (wm == "MixedDiffuseSpecular") {
        wallModel_ = 2;
        diffuseFraction_ = props.subDict("MixedDiffuseSpecularCoeffs").get<double>("diffuseFraction");
    } else {
        io::refuse("WallInteractionModel", propsFile_ + ": WallInteractionModel " + wm +
                                               " (SpecularReflection, MaxwellianThermal, MixedDiffuseSpecular)");
    }
    const std::string im = props.get<std::string>("InflowBoundaryModel");
    if (im == "FreeStream") {
        freeStream_ = true;
        // Every patch of the plain polyPatch type ("patch").
        for (std::size_t p = 0; p < pm.patches.size(); ++p)
            if (pm.patches[p].type == "patch") inflow_.patches.push_back(static_cast<label>(p));
        const io::Dictionary& nd = props.subDict("FreeStreamCoeffs").subDict("numberDensities");
        for (const std::string& mol : nd.keys()) {
            const auto it = std::find(typeIdList_.begin(), typeIdList_.end(), mol);
            if (it == typeIdList_.end()) throw std::runtime_error(propsFile_ + ": typeId " + mol + " not defined");
            inflow_.typeIds.push_back(static_cast<label>(it - typeIdList_.begin()));
            inflow_.numberDensities.push_back(nd.get<double>(mol) / nParticle_);
        }
        for (const label p : inflow_.patches)
            inflow_.accumulators.emplace_back(
                inflow_.typeIds.size(),
                std::vector<double>(static_cast<std::size_t>(pm.patches[static_cast<std::size_t>(p)].size), 0.0));
    } else if (im != "none") {
        io::refuse("InflowBoundaryModel", propsFile_ + ": InflowBoundaryModel " + im + " (none, FreeStream)");
    }

    // The parcels' positions come first (Cloud), then the remainder draws,
    // then the parcels' fields.
    readParcels(case_.dataDir() + "/" + startTime);
    for (std::size_t c2 = 0; c2 < nc; ++c2) remainder_[c2] = u01();
}

// ------------------------------------------------------------------ fields

DsmcField DsmcCloud::readField(const std::string& field, int nc) const {
    const PolyMesh& pm = mesh_.mesh();
    DsmcField f;
    f.data = case_.readField(field, startTime_);
    if (f.data.nComponents != nc)
        throw std::runtime_error(field + ": expected a " + std::string(nc == 1 ? "scalar" : "vector") + " field");
    f.nc = nc;
    f.cells = f.data.internalValues(static_cast<std::size_t>(pm.nCells));
    f.patches.resize(pm.patches.size());
    for (std::size_t i = 0; i < pm.patches.size(); ++i) {
        const auto& p = pm.patches[i];
        if (p.type == "empty") continue;
        const std::string& t = f.data.patches[i].type;
        auto v = f.data.patchValues(i, static_cast<std::size_t>(p.size));
        if (v.empty() || t == "zeroGradient") {
            // Patch fields without a value start from the cell values.
            v.assign(static_cast<std::size_t>(p.size) * static_cast<std::size_t>(nc), 0.0);
            for (label k = 0; k < p.size; ++k) {
                const auto c = static_cast<std::size_t>(pm.owner[static_cast<std::size_t>(p.start + k)]);
                for (int j = 0; j < nc; ++j)
                    v[static_cast<std::size_t>(k) * static_cast<std::size_t>(nc) + static_cast<std::size_t>(j)] =
                        f.cells[c * static_cast<std::size_t>(nc) + static_cast<std::size_t>(j)];
            }
        }
        f.patches[i] = std::move(v);
    }
    // (Read processor patches keep their values: only correctBoundaryConditions
    // takes the neighbour's cells.)
    evaluateBoundaries(f, false);
    return f;
}

DsmcField DsmcCloud::makeField(const std::string& field, int nc, const io::DimensionSet& dims, double value,
                               const std::string& patchType) const {
    const PolyMesh& pm = mesh_.mesh();
    DsmcField f;
    f.nc = nc;
    f.data.name = field;
    f.data.className = nc == 1 ? "volScalarField" : "volVectorField";
    f.data.nComponents = nc;
    f.data.dimensions = dims;
    f.cells.assign(static_cast<std::size_t>(pm.nCells) * static_cast<std::size_t>(nc), value);
    f.patches.resize(pm.patches.size());
    for (std::size_t i = 0; i < pm.patches.size(); ++i) {
        const auto& p = pm.patches[i];
        io::PatchFieldData pd;
        pd.name = p.name;
        pd.type = p.type == "empty" || p.type == "symmetryPlane" || p.type == "symmetry" || p.type == "cyclic" ||
                          p.type == "processor"
                      ? p.type
                      : patchType;
        f.data.patches.push_back(pd);
        if (p.type != "empty")
            f.patches[i].assign(static_cast<std::size_t>(p.size) * static_cast<std::size_t>(nc), value);
    }
    return f;
}

// GeometricField::correctBoundaryConditions for the patch types of the DSMC
// fields: zeroGradient and symmetry take the cell values (a vector's
// symmetry value is the mean of the cell value and its mirror image), the
// others keep their values.
void DsmcCloud::evaluateBoundaries(DsmcField& f, bool coupled) const {
    const PolyMesh& pm = mesh_.mesh();
    const auto nc = static_cast<std::size_t>(f.nc);
    if (coupled && !procPatches_.empty()) {
        // processorFvPatchField::evaluate: the neighbouring processor's cells
        // next to the patch, in the patch's face order.
        std::vector<std::vector<double>> out(procPatches_.size());
        parallel::Exchange ex;
        for (std::size_t q = 0; q < procPatches_.size(); ++q) {
            const parallel::ProcessorPatch& pp = procPatches_[q];
            auto& in = f.patches[static_cast<std::size_t>(pp.patchi)];
            in.resize(static_cast<std::size_t>(pp.size) * nc);
            if (pp.size > 0) ex.receive(pp.neighbProcNo, 7451, in.data(), in.size() * sizeof(double));
        }
        for (std::size_t q = 0; q < procPatches_.size(); ++q) {
            const parallel::ProcessorPatch& pp = procPatches_[q];
            auto& o = out[q];
            o.resize(static_cast<std::size_t>(pp.size) * nc);
            for (label k = 0; k < pp.size; ++k) {
                const auto c = static_cast<std::size_t>(pm.owner[static_cast<std::size_t>(pp.start + k)]);
                for (std::size_t j = 0; j < nc; ++j) o[static_cast<std::size_t>(k) * nc + j] = f.cells[c * nc + j];
            }
            if (pp.size > 0) ex.send(pp.neighbProcNo, 7451, o.data(), o.size() * sizeof(double));
        }
        ex.waitAll();
    }
    for (std::size_t i = 0; i < pm.patches.size(); ++i) {
        const auto& p = pm.patches[i];
        const std::string& t = f.data.patches[i].type;
        if (p.type == "empty") continue;
        const bool sym = t == "symmetryPlane" || t == "symmetry";
        if (t != "zeroGradient" && !sym) continue;
        for (label k = 0; k < p.size; ++k) {
            const auto face = static_cast<std::size_t>(p.start + k);
            const auto c = static_cast<std::size_t>(pm.owner[face]);
            double* out = f.patches[i].data() + static_cast<std::size_t>(k) * nc;
            const double* in = f.cells.data() + c * nc;
            if (nc == 1 || !sym) {
                for (std::size_t j = 0; j < nc; ++j) out[j] = in[j];
                continue;
            }
            // (iF + transform(I - 2 sqr(nHat), iF))/2 with nHat = Sf/magSf
            const D3 Sf = d3(faceAreas_[face]);
            const D3 n = Sf / mag(Sf);
            const double xx = 1 - 2.0 * (n.x * n.x), xy = 0 - 2.0 * (n.x * n.y), xz = 0 - 2.0 * (n.x * n.z);
            const double yy = 1 - 2.0 * (n.y * n.y), yz = 0 - 2.0 * (n.y * n.z), zz = 1 - 2.0 * (n.z * n.z);
            const D3 v{in[0], in[1], in[2]};
            const D3 r{xx * v.x + xy * v.y + xz * v.z, xy * v.x + yy * v.y + yz * v.z, xz * v.x + yz * v.y + zz * v.z};
            const D3 m = (v + r) / 2.0;
            out[0] = m.x;
            out[1] = m.y;
            out[2] = m.z;
        }
    }
}

io::FieldData DsmcCloud::toFieldData(const DsmcField& f) const {
    const PolyMesh& pm = mesh_.mesh();
    io::FieldData out = f.data;
    out.internalUniform = false;
    out.internal = f.cells;
    for (std::size_t i = 0; i < pm.patches.size() && i < out.patches.size(); ++i) {
        io::PatchFieldData& pd = out.patches[i];
        pd.hasValue = writesValue(pd.type) || (pd.hasValue && pm.patches[i].type != "empty");
        pd.valueUniform = false;
        pd.value = pd.hasValue ? f.patches[i] : std::vector<double>{};
    }
    return out;
}

std::vector<io::FieldData> DsmcCloud::fieldData() const {
    if (initialiseOnly_) return {toFieldData(sigmaTcRMax_)};
    std::vector<io::FieldData> out;
    for (const DsmcField* f : {&sigmaTcRMax_, &q_, &fD_, &rhoN_, &rhoM_, &dsmcRhoN_, &linearKE_, &internalE_, &iDof_,
                               &momentum_, &boundaryT_, &boundaryU_})
        out.push_back(toFieldData(*f));
    return out;
}

// --------------------------------------------------------- random numbers

// Foam::Random::GaussNormal<scalar>: Marsaglia's polar method, the second
// value cached for the next call.
double DsmcCloud::gaussNormal() {
    // OpenFOAM 13: distributions::standardNormal on its own generator.
    if (of13_) return standardNormal13(normal13_);
    if (hasGauss_) {
        hasGauss_ = false;
        return gauss_;
    }
    double rsq, v1, v2;
    do {
        v1 = 2 * u01() - 1;
        v2 = 2 * u01() - 1;
        rsq = v1 * v1 + v2 * v2;
    } while (rsq >= 1 || rsq == 0);
    const double fac = std::sqrt(-2 * std::log(rsq) / rsq);
    gauss_ = v1 * fac;
    hasGauss_ = true;
    return v2 * fac;
}

// Random::position<label>(start, end)
label DsmcCloud::randomIndex(label start, label end) {
    // OpenFOAM 13: randomGenerator::sampleAB<label>(start, end + 1).
    if (of13_) return start + static_cast<label>(rnd13_.sample() % static_cast<std::uint64_t>(end - start + 1));
    const label v = start + static_cast<label>(u01() * double(end - start + 1));
    return std::min(v, end);
}

Vec3 DsmcCloud::equipartitionLinearVelocity(double T, double mass) {
    const double s = std::sqrt(kBoltzmann * T / mass);
    D3 g;
    g.x = gaussNormal();
    g.y = gaussNormal();
    g.z = gaussNormal();
    return v3(s * g);
}

double DsmcCloud::equipartitionInternalEnergy(double T, int iDof) {
    if (iDof == 0) return 0;
    if (iDof == 2) return -std::log(u01()) * kBoltzmann * T;
    const double a = 0.5 * iDof - 1;
    double energyRatio = 0, P = -1;
    do {
        energyRatio = 10 * u01();
        P = std::pow(energyRatio / a, a) * std::exp(a - energyRatio);
    } while (P < u01());
    return energyRatio * kBoltzmann * T;
}

// ------------------------------------------------------- parcel placement

Vec3 DsmcCloud::position(const TrackState& s) const { return lagrangian::position(view_, s); }

TrackState DsmcCloud::locate(const Vec3& pos, label cell) const {
    try {
        if (of13_) {
            // OpenFOAM 13's tracking::locate (a boundary hit is only counted
            // and reported there).
            bool onBoundary = false;
            return locate13(mesh_, view_, pos, cell, onBoundary);
        }
        return locateFromCellCentre(mesh_, view_, pos, cell);
    } catch (const std::runtime_error&) {
        throw std::runtime_error("cloud " + name_ + ": a parcel could not be located (broken mesh topology)");
    }
}

void DsmcCloud::addNewParcel(const Vec3& pos, label cell, const Vec3& U, double Ei, label typeId) {
    DsmcParcel p;
    p.s = locate(pos, cell);
    p.U = U;
    p.Ei = static_cast<scalar>(Ei);
    p.typeId = typeId;
    p.origProc = parallel::active() ? static_cast<label>(parallel::myRank()) : 0;
    p.origId = nextOrigId_++;
    parcels_.push_back(p);
}

// ------------------------------------------------------------- initialise

void DsmcCloud::initialise(const io::Dictionary& dict) {
    log_ << "\nInitialising particles\n";
    const double temperature = dict.get<double>("temperature");
    const Vec3 velocity = dict.get<Vec3>("velocity");
    const io::Dictionary& nd = dict.subDict("numberDensities");
    const std::vector<std::string> molecules = nd.keys();
    std::vector<double> numberDensities;
    for (const auto& m : molecules) numberDensities.push_back(nd.get<double>(m) / nParticle_);
    std::vector<label> typeIds;
    for (const auto& m : molecules) {
        const auto it = std::find(typeIdList_.begin(), typeIdList_.end(), m);
        if (it == typeIdList_.end()) throw std::runtime_error("dsmcInitialiseDict: typeId " + m + " not defined");
        typeIds.push_back(static_cast<label>(it - typeIdList_.begin()));
    }
    const PolyMesh& pm = mesh_.mesh();
    const auto& co = mesh_.cellOffsets();
    const auto& cf = mesh_.cellFaces();
    const auto& tb = mesh_.tetBasePtIs();
    const auto& C = mesh_.geometry().cellCentres;
    for (label celli = 0; celli < pm.nCells; ++celli) {
        for (label k = co[static_cast<std::size_t>(celli)]; k < co[static_cast<std::size_t>(celli) + 1]; ++k) {
            const label facei = cf[static_cast<std::size_t>(k)];
            const label* f = pm.face(facei);
            const label n = pm.faceSize(facei);
            for (label tetPt = 1; tetPt < n - 1; ++tetPt) {
                // tetIndices::tet: (cell centre, base, vertex1, vertex2)
                label base = tb[static_cast<std::size_t>(facei)];
                if (base < 0) base = 0;
                label fp = (tetPt + base) % n, op = fp == n - 1 ? 0 : fp + 1;
                if (pm.owner[static_cast<std::size_t>(facei)] != celli) std::swap(fp, op);
                const D3 A = d3(C[static_cast<std::size_t>(celli)]);
                const D3 B = d3(pm.points[static_cast<std::size_t>(f[base])]);
                const D3 Cc = d3(pm.points[static_cast<std::size_t>(f[fp])]);
                const D3 Dd = d3(pm.points[static_cast<std::size_t>(f[op])]);
                const double tetVolume = (1.0 / 6.0) * dot(cross(B - A, Cc - A), Dd - A);
                for (std::size_t i = 0; i < molecules.size(); ++i) {
                    const label typeId = typeIds[i];
                    const DsmcConstProps& cP = constProps_[static_cast<std::size_t>(typeId)];
                    const double particlesRequired = numberDensities[i] * tetVolume;
                    label nInsert = static_cast<label>(particlesRequired);
                    if (particlesRequired - double(nInsert) > u01()) ++nInsert;
                    for (label pI = 0; pI < nInsert; ++pI) {
                        // barycentric01(s, t, u): v1912 draws the arguments
                        // right to left (GCC); v2412 and OpenFOAM 13 draw s, t, u in order.
                        double s = 0, t = 0, u = 0;
                        if (v2412_ || of13_) {
                            s = u01();
                            t = u01();
                            u = u01();
                        } else {
                            u = u01();
                            t = u01();
                            s = u01();
                        }
                        if (s + t > 1) {
                            s = 1 - s;
                            t = 1 - t;
                        }
                        if (s + t + u > 1) {
                            const double temp = u;
                            if (t + u > 1) {
                                u = 1 - s - t;
                                t = 1 - temp;
                            } else {
                                u = s + t + u - 1;
                                s = 1 - t - temp;
                            }
                        }
                        const double b0 = 1 - s - t - u;
                        const D3 p = ((b0 * A + s * B) + t * Cc) + u * Dd;
                        const Vec3 U0 = equipartitionLinearVelocity(temperature, cP.mass);
                        const double Ei = equipartitionInternalEnergy(temperature, cP.iDof);
                        const Vec3 U = v3(d3(U0) + d3(velocity));
                        addNewParcel(v3(p), celli, U, Ei, typeId);
                    }
                }
            }
        }
    }
    // sigmaTcRMax: cross section of the most abundant species times its
    // most probable thermal speed.
    std::size_t mostAbundant = 0;
    for (std::size_t i = 1; i < numberDensities.size(); ++i)
        if (numberDensities[i] > numberDensities[mostAbundant]) mostAbundant = i;
    const DsmcConstProps& cP = constProps_[static_cast<std::size_t>(typeIds[mostAbundant])];
    const double value = (kPi * cP.d * cP.d) * std::sqrt(2.0 * kBoltzmann * temperature / cP.mass);
    std::fill(sigmaTcRMax_.cells.begin(), sigmaTcRMax_.cells.end(), value);
    evaluateBoundaries(sigmaTcRMax_);
}

// ------------------------------------------------------------------ evolve

void DsmcCloud::evolve(double deltaT) {
    resetFields();
    if (freeStream_) inflow(deltaT);
    move(deltaT);
    collisions(deltaT);
    calculateFields();
}

void DsmcCloud::resetFields() {
    auto reset = [](DsmcField& f, double v) {
        std::fill(f.cells.begin(), f.cells.end(), v);
        for (std::size_t i = 0; i < f.patches.size(); ++i)
            if (!assignmentIgnored(f.data.patches[i].type)) std::fill(f.patches[i].begin(), f.patches[i].end(), v);
    };
    reset(q_, 0);
    reset(fD_, 0);
    reset(rhoN_, vSmall());
    reset(rhoM_, vSmall());
    reset(dsmcRhoN_, 0);
    reset(linearKE_, 0);
    reset(internalE_, 0);
    reset(iDof_, vSmall());
    reset(momentum_, 0);
}

void DsmcCloud::inflow(double deltaT) {
    const PolyMesh& pm = mesh_.mesh();
    const auto& tb = mesh_.tetBasePtIs();
    const auto& Cf = mesh_.geometry().faceCentres;
    const double sqrtPi = std::sqrt(kPi);
    label inserted = 0;
    for (std::size_t pp = 0; pp < inflow_.patches.size(); ++pp) {
        const auto patchi = static_cast<std::size_t>(inflow_.patches[pp]);
        const Patch& patch = pm.patches[patchi];
        const auto& bT = boundaryT_.patches[patchi];
        const auto& bU = boundaryU_.patches[patchi];
        auto& pFA = inflow_.accumulators[pp];
        for (std::size_t i = 0; i < pFA.size(); ++i) {
            const double mass = constProps_[static_cast<std::size_t>(inflow_.typeIds[i])].mass;
            if (!bT.empty() && *std::min_element(bT.begin(), bT.end()) < kSmall)
                throw std::runtime_error("cloud " + name_ +
                                         ": zero boundary temperature detected, check the boundaryT condition");
            for (label k = 0; k < patch.size; ++k) {
                const auto ks = static_cast<std::size_t>(k);
                const D3 Sf = d3(faceAreas_[static_cast<std::size_t>(patch.start + k)]);
                const double magSf = mag(Sf);
                const double mps = std::sqrt(2.0 * kBoltzmann * bT[ks] / mass);
                // (boundaryU & -Sf/|Sf|)/mostProbableSpeed
                const D3 nn = D3{-Sf.x, -Sf.y, -Sf.z} / magSf;
                const D3 Ub{bU[3 * ks], bU[3 * ks + 1], bU[3 * ks + 2]};
                const double sCosTheta = dot(Ub, nn) / mps;
                pFA[i][ks] += magSf * inflow_.numberDensities[i] * deltaT * mps *
                              (std::exp(-(sCosTheta * sCosTheta)) + sqrtPi * sCosTheta * (1 + std::erf(sCosTheta))) /
                              (2.0 * sqrtPi);
            }
        }
        for (label k = 0; k < patch.size; ++k) {
            const auto ks = static_cast<std::size_t>(k);
            const label facei = patch.start + k;
            const label celli = pm.owner[static_cast<std::size_t>(facei)];
            const label* f = pm.face(facei);
            const label n = pm.faceSize(facei);
            const D3 fC = d3(Cf[static_cast<std::size_t>(facei)]);
            const D3 Sf = d3(faceAreas_[static_cast<std::size_t>(facei)]);
            const double fA = mag(Sf);
            label base = tb[static_cast<std::size_t>(facei)];
            if (base < 0) base = 0;
            // faceTetIndices: the face triangles (base, vertex1, vertex2),
            // cumulative area fractions.
            std::vector<D3> triA, triB, triC;
            std::vector<double> cTri;
            double prev = 0;
            for (label tetPt = 1; tetPt < n - 1; ++tetPt) {
                label fp = (tetPt + base) % n, op = fp == n - 1 ? 0 : fp + 1;
                if (pm.owner[static_cast<std::size_t>(facei)] != celli) std::swap(fp, op);
                const D3 a = d3(pm.points[static_cast<std::size_t>(f[base])]);
                const D3 b = d3(pm.points[static_cast<std::size_t>(f[fp])]);
                const D3 c = d3(pm.points[static_cast<std::size_t>(f[op])]);
                triA.push_back(a);
                triB.push_back(b);
                triC.push_back(c);
                const double area = mag(0.5 * cross(b - a, c - a));
                cTri.push_back(area / fA + prev);
                prev = cTri.back();
            }
            cTri.back() = 1.0;
            const D3 nIn = normalised(Sf);
            const D3 nrm = D3{-nIn.x, -nIn.y, -nIn.z};
            const D3 t1 = normalised(fC - d3(pm.points[static_cast<std::size_t>(f[0])]));
            const D3 t2 = normalised(cross(nrm, t1));
            const double faceT = boundaryT_.patches[patchi][ks];
            const auto& bUp = boundaryU_.patches[patchi];
            const D3 faceU{bUp[3 * ks], bUp[3 * ks + 1], bUp[3 * ks + 2]};
            for (std::size_t i = 0; i < inflow_.typeIds.size(); ++i) {
                double& acc = inflow_.accumulators[pp][i][ks];
                label nI = std::max(static_cast<label>(acc), label(0));
                if (acc - double(nI) > u01()) ++nI;
                acc -= double(nI);
                const label typeId = inflow_.typeIds[i];
                const DsmcConstProps& cP = constProps_[static_cast<std::size_t>(typeId)];
                for (label q = 0; q < nI; ++q) {
                    const double triSelection = u01();
                    std::size_t sel = 0;
                    for (std::size_t tr = 0; tr < cTri.size(); ++tr) {
                        sel = tr;
                        if (cTri[tr] >= triSelection) break;
                    }
                    // triangle::randomPoint: barycentric2D01(s, t), drawn
                    // right to left in v1912, s then t in v2412 and OpenFOAM 13.
                    double s = 0, t = 0;
                    if (v2412_ || of13_) {
                        s = u01();
                        t = u01();
                    } else {
                        t = u01();
                        s = u01();
                    }
                    if (s + t > 1) {
                        s = 1 - s;
                        t = 1 - t;
                    }
                    const D3 p = ((1 - s - t) * triA[sel] + s * triB[sel]) + t * triC[sel];
                    const double mps = std::sqrt(2.0 * kBoltzmann * faceT / cP.mass);
                    const double sCosTheta = dot(faceU, nrm) / mps;
                    const double coeffA = sCosTheta + std::sqrt(sCosTheta * sCosTheta + 2.0);
                    const double coeffB =
                        0.5 * (1.0 + sCosTheta * (sCosTheta - std::sqrt(sCosTheta * sCosTheta + 2.0)));
                    double randomScaling = 3.0;
                    if (sCosTheta < -3) randomScaling = std::abs(sCosTheta) + 1;
                    double P = -1, uNormal = 0, uNormalThermal = 0;
                    do {
                        uNormalThermal = randomScaling * (2.0 * u01() - 1);
                        uNormal = uNormalThermal + sCosTheta;
                        if (uNormal < 0.0)
                            P = -1;
                        else
                            P = 2.0 * uNormal / coeffA * std::exp(coeffB - uNormalThermal * uNormalThermal);
                    } while (P < u01());
                    // sqrt(kT/m)*(G1*t1 + G2*t2) + ...: GCC evaluates the
                    // second Gaussian draw first.
                    const double g2 = gaussNormal();
                    const double g1 = gaussNormal();
                    const D3 U =
                        ((std::sqrt(kBoltzmann * faceT / cP.mass) * (g1 * t1 + g2 * t2) + dot(t1, faceU) * t1) +
                         dot(t2, faceU) * t2) +
                        (mps * uNormal) * nrm;
                    const double Ei = equipartitionInternalEnergy(faceT, cP.iDof);
                    addNewParcel(v3(p), celli, v3(U), Ei, typeId);
                    ++inserted;
                }
            }
        }
    }
    log_ << "    Particles inserted              = " << globalCount(inserted) << "\n";
}

void DsmcCloud::move(double deltaT) {
    const PolyMesh& pm = mesh_.mesh();
    const Vec3 mid = mesh_.boundsMidpoint();
    const int* gD = mesh_.geometricD();
    const bool reduced = mesh_.nGeometricD() < 3;
    // DSMCParcel::move for one parcel: 0 deleted, 1 kept, 2 stopped on a
    // processor face (switchProcessor).
    auto track = [&](DsmcParcel& p) {
        bool ok = true;
        for (int iter = 0; p.s.stepFraction < 1 && iter < 1000000; ++iter) {
            // Tracking velocity constrained in the empty directions; the
            // deviation from the mesh centre of a reduced-D case.
            D3 Ut = d3(p.U);
            if (solutionD_[0] == -1) Ut.x = 0;
            if (solutionD_[1] == -1) Ut.y = 0;
            if (solutionD_[2] == -1) Ut.z = 0;
            D3 dev;
            if (reduced) {
                const D3 pos = d3(position(p.s));
                D3 posC = pos;
                if (gD[0] == -1) posC.x = double(mid.x);
                if (gD[1] == -1) posC.y = double(mid.y);
                if (gD[2] == -1) posC.z = double(mid.z);
                dev = pos - posC;
            }
            const double f = 1 - double(p.s.stepFraction);
            trackToFace(view_, p.s, v3(f * deltaT * Ut - dev), static_cast<scalar>(f), ok);
            if (!ok) break;
            // hitFace
            if (!onFace(p.s)) continue;
            if (onInternalFace(view_, p.s)) {
                changeCell(view_, p.s);
                continue;
            }
            const auto patchi = static_cast<std::size_t>(view_.facePatch[p.s.face - view_.nInternalFaces]);
            const std::string& type = pm.patches[patchi].type;
            if (type == "processor") return 2;
            if (type == "symmetryPlane" || type == "symmetry") {
                const D3 nf = d3(faceTriUnitNormal(view_, p.s));
                p.U = v3(reflect(nf, d3(p.U)));
            } else if (isWallPatchType(type)) {
                hitWallPatch(p, deltaT);
            } else if (type == "cyclic") {
                // particle::hitCyclicPatch: the matching face of the
                // neighbour patch, its owner cell, the tet point counted
                // from the other end (the face points run the other way),
                // reflected; a translation leaves the parcel unchanged.
                const label face = p.s.face;
                const auto& cp = pm.patches[patchi];
                const label nf = pm.patches[static_cast<std::size_t>(cyclicNbr_[patchi])].start + (face - cp.start);
                p.s.face = p.s.tetFace = nf;
                p.s.cell = view_.owner[nf];
                p.s.tetPt = view_.faceOffsets[nf + 1] - view_.faceOffsets[nf] - 1 - p.s.tetPt;
                reflect(p.s);
                // transformProperties(receiving patch's forwardT): U = T & U
                const auto recv = static_cast<std::size_t>(cyclicNbr_[patchi]);
                if (cyclicRotational_[recv]) {
                    const Tensor& T = cyclicForwardT_[recv];
                    const D3 u = d3(p.U);
                    p.U = v3(D3{double(T[0]) * u.x + double(T[1]) * u.y + double(T[2]) * u.z,
                                double(T[3]) * u.x + double(T[4]) * u.y + double(T[5]) * u.z,
                                double(T[6]) * u.x + double(T[7]) * u.y + double(T[8]) * u.z});
                }
            } else {
                return 0;
            }
        }
        if (!ok) throw std::runtime_error("cloud " + name_ + ": particle tracking failed (broken mesh topology)");
        return 1;
    };
    for (DsmcParcel& p : parcels_) p.s.stepFraction = 0;
    // Cloud::move: the kept parcels stay in order; the ones that stopped on
    // a processor face go to the neighbour (face index local to the patch),
    // which appends them in the order of its neighbour processors and moves
    // them on, until no parcel changes processor.
    std::vector<DsmcParcel> kept, pending;
    kept.reserve(parcels_.size());
    pending.swap(parcels_);
    for (int pass = 0;; ++pass) {
        if (pass > 100000) throw std::runtime_error("cloud " + name_ + ": parcels keep changing processor");
        std::vector<std::vector<DsmcParcel>> out(procPatches_.size());
        for (DsmcParcel& p : pending) {
            const int r = track(p);
            if (r == 1) kept.push_back(p);
            if (r != 2) continue;
            std::size_t q = 0;
            while (q < procPatches_.size() &&
                   !(p.s.face >= procPatches_[q].start && p.s.face < procPatches_[q].start + procPatches_[q].size))
                ++q;
            if (q == procPatches_.size())
                throw std::logic_error("cloud " + name_ + ": a parcel left through a face of no processor patch");
            p.s.face -= procPatches_[q].start;  // prepareForParallelTransfer
            out[q].push_back(p);
        }
        pending.clear();
        if (!parallel::active()) break;
        long long sent = 0;
        for (const auto& o : out) sent += static_cast<long long>(o.size());
        if (!parallel::any(sent > 0)) break;
        std::vector<long long> nOut(procPatches_.size()), nIn(procPatches_.size(), 0);
        for (std::size_t q = 0; q < out.size(); ++q) nOut[q] = static_cast<long long>(out[q].size());
        {
            parallel::Exchange ex;
            for (std::size_t q = 0; q < procPatches_.size(); ++q)
                ex.receive(procPatches_[q].neighbProcNo, 7452, &nIn[q], sizeof(long long));
            for (std::size_t q = 0; q < procPatches_.size(); ++q)
                ex.send(procPatches_[q].neighbProcNo, 7452, &nOut[q], sizeof(long long));
            ex.waitAll();
        }
        std::vector<std::vector<DsmcParcel>> in(procPatches_.size());
        {
            parallel::Exchange ex;
            for (std::size_t q = 0; q < procPatches_.size(); ++q) {
                in[q].resize(static_cast<std::size_t>(nIn[q]));
                if (nIn[q] > 0)
                    ex.receive(procPatches_[q].neighbProcNo, 7453, in[q].data(), in[q].size() * sizeof(DsmcParcel));
            }
            for (std::size_t q = 0; q < procPatches_.size(); ++q)
                if (nOut[q] > 0)
                    ex.send(procPatches_[q].neighbProcNo, 7453, out[q].data(), out[q].size() * sizeof(DsmcParcel));
            ex.waitAll();
        }
        // correctAfterParallelTransfer: the patch face, its cell, the tet
        // point counted from the other end of the (reversed) face, reflected.
        std::vector<std::size_t> order(procPatches_.size());
        std::iota(order.begin(), order.end(), std::size_t(0));
        std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
            return procPatches_[a].neighbProcNo < procPatches_[b].neighbProcNo;
        });
        for (std::size_t q : order)
            for (DsmcParcel& p : in[q]) {
                const label face = procPatches_[q].start + p.s.face;
                p.s.face = face;
                p.s.tetFace = face;
                p.s.cell = pm.owner[static_cast<std::size_t>(face)];
                p.s.tetPt = pm.faceSize(face) - 1 - p.s.tetPt;
                reflect(p.s);
                pending.push_back(p);
            }
    }
    parcels_.swap(kept);
}

void DsmcCloud::hitWallPatch(DsmcParcel& p, double deltaT) {
    const PolyMesh& pm = mesh_.mesh();
    const label face = p.s.face;
    const auto patchi = static_cast<std::size_t>(view_.facePatch[face - view_.nInternalFaces]);
    const auto lf = static_cast<std::size_t>(face - pm.patches[patchi].start);
    const D3 Sf = d3(faceAreas_[static_cast<std::size_t>(face)]);
    const double fA = mag(Sf);
    const DsmcConstProps& cP = constProps_[static_cast<std::size_t>(p.typeId)];
    const double m = cP.mass;
    const D3 nw = normalised(Sf);
    auto accumulate = [&]() {
        const D3 U = d3(p.U);
        const double Un = dot(U, nw);
        const D3 Ut = U - Un * nw;
        const double inv = 1 / std::max(std::abs(Un) * fA, vSmall());
        rhoN_.patches[patchi][lf] += inv;
        rhoM_.patches[patchi][lf] += m * inv;
        linearKE_.patches[patchi][lf] += 0.5 * m * dot(U, U) * inv;
        internalE_.patches[patchi][lf] += double(p.Ei) * inv;
        iDof_.patches[patchi][lf] += double(cP.iDof) * inv;
        const D3 mom = (m * Ut) * inv;
        momentum_.patches[patchi][3 * lf] += mom.x;
        momentum_.patches[patchi][3 * lf + 1] += mom.y;
        momentum_.patches[patchi][3 * lf + 2] += mom.z;
    };
    accumulate();
    const D3 U0 = d3(p.U);
    const double preIE = 0.5 * m * dot(U0, U0) + double(p.Ei);
    const D3 preIMom = m * U0;
    wallInteraction(p, static_cast<label>(patchi), static_cast<label>(lf));
    accumulate();
    const D3 U1 = d3(p.U);
    const double postIE = 0.5 * m * dot(U1, U1) + double(p.Ei);
    const D3 postIMom = m * U1;
    q_.patches[patchi][lf] += nParticle_ * (preIE - postIE) / (deltaT * fA);
    const D3 dFD = (nParticle_ * (preIMom - postIMom)) / (deltaT * fA);
    fD_.patches[patchi][3 * lf] += dFD.x;
    fD_.patches[patchi][3 * lf + 1] += dFD.y;
    fD_.patches[patchi][3 * lf + 2] += dFD.z;
}

void DsmcCloud::wallInteraction(DsmcParcel& p, label patch, label patchFace) {
    D3 U = d3(p.U);
    const D3 nw = d3(faceTriUnitNormal(view_, p.s));
    double Un = dot(U, nw);
    bool diffuse = wallModel_ == 1;
    if (wallModel_ == 2) diffuse = diffuseFraction_ > u01();
    if (!diffuse) {
        if (Un > 0.0) U = U - (2.0 * Un) * nw;
        p.U = v3(U);
        return;
    }
    D3 Ut = U - Un * nw;
    while (mag(Ut) < kSmall) {
        // vector(x*(..), y*(..), z*(..)): drawn right to left.
        const double rz = u01();
        const double ry = u01();
        const double rx = u01();
        U = D3{U.x * (0.8 + 0.2 * rx), U.y * (0.8 + 0.2 * ry), U.z * (0.8 + 0.2 * rz)};
        Un = dot(U, nw);
        Ut = U - Un * nw;
    }
    const D3 tw1 = Ut / mag(Ut);
    const D3 tw2 = cross(nw, tw1);
    const auto ps = static_cast<std::size_t>(patch);
    const auto fs = static_cast<std::size_t>(patchFace);
    const double T = boundaryT_.patches[ps][fs];
    const DsmcConstProps& cP = constProps_[static_cast<std::size_t>(p.typeId)];
    // sqrt(kT/m)*(G1*tw1 + G2*tw2 - sqrt(-2 log(max(1 - r, VSMALL)))*nw):
    // GCC evaluates the operands right to left.
    const double r = u01();
    const double g2 = gaussNormal();
    const double g1 = gaussNormal();
    U = std::sqrt(kBoltzmann * T / cP.mass) *
        ((g1 * tw1 + g2 * tw2) - std::sqrt(-2.0 * std::log(std::max(1 - r, vSmall()))) * nw);
    const auto& bU = boundaryU_.patches[ps];
    U = U + D3{bU[3 * fs], bU[3 * fs + 1], bU[3 * fs + 2]};
    p.U = v3(U);
    p.Ei = static_cast<scalar>(equipartitionInternalEnergy(T, cP.iDof));
}

// -------------------------------------------------------------- collisions

double DsmcCloud::sigmaTcR(const DsmcParcel& P, const DsmcParcel& Q) const {
    const DsmcConstProps& cp = constProps_[static_cast<std::size_t>(P.typeId)];
    const DsmcConstProps& cq = constProps_[static_cast<std::size_t>(Q.typeId)];
    const double dPQ = 0.5 * (cp.d + cq.d);
    const double omegaPQ = 0.5 * (cp.omega + cq.omega);
    const double cR = mag(d3(P.U) - d3(Q.U));
    if (cR < vSmall()) return 0;
    const double mP = cp.mass, mQ = cq.mass;
    const double mR = mP * mQ / (mP + mQ);
    const double sigmaTPQ = kPi * dPQ * dPQ * std::pow(2.0 * kBoltzmann * Tref_ / (mR * cR * cR), omegaPQ - 0.5) /
                            std::exp(std::lgamma(2.5 - omegaPQ));
    return sigmaTPQ * cR;
}

double DsmcCloud::energyRatio(double ChiA, double ChiB) {
    const double ChiAm1 = ChiA - 1, ChiBm1 = ChiB - 1;
    if (ChiAm1 < kSmall && ChiBm1 < kSmall) return u01();
    double ratio, P;
    do {
        P = 0;
        ratio = u01();
        if (ChiAm1 < kSmall)
            P = 1.0 - std::pow(ratio, ChiB);
        else if (ChiBm1 < kSmall)
            P = 1.0 - std::pow(ratio, ChiA);
        else
            P = std::pow((ChiAm1 + ChiBm1) * ratio / ChiAm1, ChiAm1) *
                std::pow((ChiAm1 + ChiBm1) * (1 - ratio) / ChiBm1, ChiBm1);
    } while (P < u01());
    return ratio;
}

void DsmcCloud::collide(DsmcParcel& P, DsmcParcel& Q) {
    const DsmcConstProps& cp = constProps_[static_cast<std::size_t>(P.typeId)];
    const DsmcConstProps& cq = constProps_[static_cast<std::size_t>(Q.typeId)];
    const double mP = cp.mass, mQ = cq.mass;
    D3 UP = d3(P.U), UQ = d3(Q.U);
    double cR;
    D3 Ucm;
    if (collisionModel_ == 1) {
        Ucm = (mP * UP + mQ * UQ) / (mP + mQ);
        cR = mag(UP - UQ);
    } else {
        // Larsen-Borgnakke internal energy redistribution (serial).
        const double inverseCollisionNumber = 1 / relaxationCollisionNumber_;
        const double preEiP = double(P.Ei), preEiQ = double(Q.Ei);
        double EiP = preEiP, EiQ = preEiQ;
        const double omegaPQ = 0.5 * (cp.omega + cq.omega);
        const double mR = mP * mQ / (mP + mQ);
        Ucm = (mP * UP + mQ * UQ) / (mP + mQ);
        const D3 dU = UP - UQ;
        const double cRsqr = dot(dU, dU);
        double availableEnergy = 0.5 * mR * cRsqr;
        const double ChiB = 2.5 - omegaPQ;
        if (cp.iDof > 0 && inverseCollisionNumber > u01()) {
            availableEnergy += preEiP;
            if (cp.iDof == 2)
                EiP = (1.0 - std::pow(u01(), 1.0 / ChiB)) * availableEnergy;
            else
                EiP = energyRatio(0.5 * cp.iDof, ChiB) * availableEnergy;
            availableEnergy -= EiP;
        }
        if (cq.iDof > 0 && inverseCollisionNumber > u01()) {
            availableEnergy += preEiQ;
            if (cq.iDof == 2)
                EiQ = (1.0 - std::pow(u01(), 1.0 / ChiB)) * availableEnergy;
            else
                EiQ = energyRatio(0.5 * cq.iDof, ChiB) * availableEnergy;
            availableEnergy -= EiQ;
        }
        P.Ei = static_cast<scalar>(EiP);
        Q.Ei = static_cast<scalar>(EiQ);
        cR = std::sqrt(2.0 * availableEnergy / mR);
    }
    const double cosTheta = 2.0 * u01() - 1.0;
    const double sinTheta = std::sqrt(1.0 - cosTheta * cosTheta);
    const double phi = 2.0 * kPi * u01();
    const D3 rel = cR * D3{cosTheta, sinTheta * std::cos(phi), sinTheta * std::sin(phi)};
    UP = Ucm + rel * mQ / (mP + mQ);
    UQ = Ucm - rel * mP / (mP + mQ);
    P.U = v3(UP);
    Q.U = v3(UQ);
}

void DsmcCloud::collisions(double deltaT) {
    if (collisionModel_ == 0) return;
    const PolyMesh& pm = mesh_.mesh();
    const auto& C = mesh_.geometry().cellCentres;
    // cellOccupancy in cloud order.
    std::vector<std::vector<std::size_t>> occ(static_cast<std::size_t>(pm.nCells));
    for (std::size_t k = 0; k < parcels_.size(); ++k) occ[static_cast<std::size_t>(parcels_[k].s.cell)].push_back(k);
    long long candidates = 0, collisions = 0;
    std::vector<std::vector<label>> subCells(8);
    for (label celli = 0; celli < pm.nCells; ++celli) {
        const auto cs = static_cast<std::size_t>(celli);
        const auto& cellParcels = occ[cs];
        const auto nC = static_cast<label>(cellParcels.size());
        if (nC <= 1) continue;
        for (auto& s : subCells) s.clear();
        std::vector<label> whichSubCell(cellParcels.size());
        const D3 cC = d3(C[cs]);
        for (std::size_t i = 0; i < cellParcels.size(); ++i) {
            const D3 rel = d3(position(parcels_[cellParcels[i]].s)) - cC;
            const int sc = (rel.x >= 0 ? 1 : 0) + 2 * (rel.y >= 0 ? 1 : 0) + 4 * (rel.z >= 0 ? 1 : 0);
            subCells[static_cast<std::size_t>(sc)].push_back(static_cast<label>(i));
            whichSubCell[i] = sc;
        }
        const double sigmaTcRMax = sigmaTcRMax_.cells[cs];
        const double selectedPairs =
            remainder_[cs] + 0.5 * double(nC) * double(nC - 1) * nParticle_ * sigmaTcRMax * deltaT / V_[cs];
        const auto nCandidates = static_cast<label>(selectedPairs);
        remainder_[cs] = selectedPairs - double(nCandidates);
        candidates += nCandidates;
        for (label c = 0; c < nCandidates; ++c) {
            const label candidateP = randomIndex(0, nC - 1);
            label candidateQ = -1;
            const std::vector<label> subCellPs =
                subCells[static_cast<std::size_t>(whichSubCell[static_cast<std::size_t>(candidateP)])];
            const auto nSC = static_cast<label>(subCellPs.size());
            if (nSC > 1) {
                do {
                    candidateQ = subCellPs[static_cast<std::size_t>(randomIndex(0, nSC - 1))];
                } while (candidateP == candidateQ);
            } else {
                do {
                    candidateQ = randomIndex(0, nC - 1);
                } while (candidateP == candidateQ);
            }
            DsmcParcel& P = parcels_[cellParcels[static_cast<std::size_t>(candidateP)]];
            DsmcParcel& Q = parcels_[cellParcels[static_cast<std::size_t>(candidateQ)]];
            const double s = sigmaTcR(P, Q);
            if (s > sigmaTcRMax_.cells[cs]) sigmaTcRMax_.cells[cs] = s;
            if (s / sigmaTcRMax > u01()) {
                collide(P, Q);
                ++collisions;
            }
        }
    }
    evaluateBoundaries(sigmaTcRMax_);
    collisions = globalCount(collisions);
    candidates = globalCount(candidates);
    if (candidates) {
        log_ << "    Collisions                      = " << collisions << "\n"
             << "    Acceptance rate                 = "
             << cloudNumber(double(collisions) / double(candidates), precision_) << "\n\n";
    } else {
        log_ << "    No collisions\n";
    }
}

void DsmcCloud::calculateFields() {
    for (const DsmcParcel& p : parcels_) {
        const auto c = static_cast<std::size_t>(p.s.cell);
        const DsmcConstProps& cP = constProps_[static_cast<std::size_t>(p.typeId)];
        const D3 U = d3(p.U);
        rhoN_.cells[c] += 1;
        rhoM_.cells[c] += cP.mass;
        dsmcRhoN_.cells[c] += 1;
        linearKE_.cells[c] += 0.5 * cP.mass * dot(U, U);
        internalE_.cells[c] += double(p.Ei);
        iDof_.cells[c] += double(cP.iDof);
        const D3 mom = cP.mass * U;
        momentum_.cells[3 * c] += mom.x;
        momentum_.cells[3 * c + 1] += mom.y;
        momentum_.cells[3 * c + 2] += mom.z;
    }
    // field *= nParticle/V (the factor first, then the product).
    auto scale = [this](DsmcField& f) {
        const auto nc = static_cast<std::size_t>(f.nc);
        for (std::size_t c = 0; c < V_.size(); ++c) {
            const double fac = nParticle_ / V_[c];
            for (std::size_t j = 0; j < nc; ++j) f.cells[c * nc + j] *= fac;
        }
        evaluateBoundaries(f);
    };
    scale(rhoN_);
    scale(rhoM_);
    evaluateBoundaries(dsmcRhoN_);
    scale(linearKE_);
    scale(internalE_);
    scale(iDof_);
    scale(momentum_);
}

void DsmcCloud::info() {
    D3 linearMomentum;
    double linearKE = 0, internalE = 0, mass = 0;
    for (const DsmcParcel& p : parcels_)
        linearMomentum = linearMomentum + constProps_[static_cast<std::size_t>(p.typeId)].mass * d3(p.U);
    linearMomentum = nParticle_ * linearMomentum;
    for (const DsmcParcel& p : parcels_) {
        const D3 U = d3(p.U);
        linearKE += 0.5 * constProps_[static_cast<std::size_t>(p.typeId)].mass * dot(U, U);
    }
    linearKE = nParticle_ * linearKE;
    for (const DsmcParcel& p : parcels_) internalE += double(p.Ei);
    internalE = nParticle_ * internalE;
    for (const DsmcParcel& p : parcels_) mass += constProps_[static_cast<std::size_t>(p.typeId)].mass;
    mass = nParticle_ * mass;
    const long long nParcels = globalCount(static_cast<long long>(parcels_.size()));
    if (parallel::active()) {
        // reduce(sumOp) of each, the counts first.
        const std::vector<double> t =
            treeSum({linearMomentum.x, linearMomentum.y, linearMomentum.z, linearKE, internalE, mass});
        linearMomentum = D3{t[0], t[1], t[2]};
        linearKE = t[3];
        internalE = t[4];
        mass = t[5];
    }
    const double nMolAll = double(nParcels) * nParticle_;
    const int pr = precision_;
    auto vec = [pr](const D3& v) {
        return "(" + cloudNumber(v.x, pr) + " " + cloudNumber(v.y, pr) + " " + cloudNumber(v.z, pr) + ")";
    };
    log_ << "Cloud name: " << name_ << "\n    Number of dsmc particles        = " << nParcels << "\n";
    if (nParcels > 0) {
        const double nMol = nMolAll;
        log_ << "    Number of molecules             = " << cloudNumber(nMol, pr) << "\n"
             << "    Mass in system                  = " << cloudNumber(mass, pr) << "\n"
             << "    Average linear momentum         = " << vec(linearMomentum / nMol) << "\n"
             << "   |Average linear momentum|        = " << cloudNumber(mag(linearMomentum) / nMol, pr) << "\n"
             << "    Average linear kinetic energy   = " << cloudNumber(linearKE / nMol, pr) << "\n"
             << "    Average internal energy         = " << cloudNumber(internalE / nMol, pr) << "\n"
             << "    Average total energy            = " << cloudNumber((internalE + linearKE) / nMol, pr) << "\n";
    }
}

// ---------------------------------------------------------------------- IO

void DsmcCloud::readParcels(const std::string& timeDir) {
    const std::string dir = timeDir + "/lagrangian/" + name_;
    parcels_.clear();
    nextOrigId_ = 0;
    // OpenFOAM 13 writes the barycentric coordinates as positions (class
    // IOPosition) and no coordinates file.
    std::string coordFile = dir + "/coordinates";
    if (!std::filesystem::exists(coordFile)) {
        if (!std::filesystem::exists(dir + "/positions")) return;
        if (!positionsAreBarycentric(dir + "/positions"))
            io::refuse("lagrangianPositions",
                       dir + ": a cloud in the pre-v1706 positions format (no coordinates file)");
        coordFile = dir + "/positions";
    }
    const auto tok = cloudListTokens(coordFile);
    const auto n = static_cast<std::size_t>(std::stoll(tok.at(0)));
    const auto co = readCloudNumbers(coordFile, n, 7);
    const auto U = readCloudNumbers(dir + "/U", n, 3);
    const auto Ei = readCloudNumbers(dir + "/Ei", n, 1);
    const auto tid = readCloudNumbers(dir + "/typeId", n, 1);
    std::vector<double> oid, opid;
    if (std::filesystem::exists(dir + "/origId")) oid = readCloudNumbers(dir + "/origId", n, 1);
    if (std::filesystem::exists(dir + "/origProcId")) opid = readCloudNumbers(dir + "/origProcId", n, 1);
    parcels_.resize(n);
    for (std::size_t k = 0; k < n; ++k) {
        DsmcParcel& p = parcels_[k];
        p.s.y = Bary{static_cast<scalar>(co[7 * k]), static_cast<scalar>(co[7 * k + 1]),
                     static_cast<scalar>(co[7 * k + 2]), static_cast<scalar>(co[7 * k + 3])};
        p.s.cell = static_cast<label>(co[7 * k + 4]);
        p.s.tetFace = static_cast<label>(co[7 * k + 5]);
        p.s.tetPt = static_cast<label>(co[7 * k + 6]);
        p.s.face = -1;
        p.s.stepFraction = 0;
        p.U = Vec3{static_cast<scalar>(U[3 * k]), static_cast<scalar>(U[3 * k + 1]), static_cast<scalar>(U[3 * k + 2])};
        p.Ei = static_cast<scalar>(Ei[k]);
        p.typeId = static_cast<label>(tid[k]);
        p.origId = oid.empty() ? 0 : static_cast<label>(oid[k]);
        p.origProc = opid.empty() ? 0 : static_cast<label>(opid[k]);
        if (p.typeId < 0 || p.typeId >= static_cast<label>(constProps_.size()))
            throw std::runtime_error(dir + "/typeId: typeId " + std::to_string(p.typeId) + " out of range");
    }
    // particleCount (the next origId) from uniform/lagrangian/<name>.
    nextOrigId_ = readParticleCount(case_.dir(), timeDir, name_);
}

void DsmcCloud::write(const std::string& timeDir, int prec) const {
    const std::string time = timeDir.substr(timeDir.find_last_of('/') + 1);
    const std::string loc = time + "/lagrangian/" + name_;
    const std::string out = timeDir + "/lagrangian/" + name_;
    std::filesystem::create_directories(out);
    const std::string cls = "Cloud<dsmcParcel>";
    auto vec = [prec](const Vec3& v) {
        return "(" + cloudNumber(double(v.x), prec) + " " + cloudNumber(double(v.y), prec) + " " +
               cloudNumber(double(v.z), prec) + ")";
    };
    std::vector<std::string> pos, co, U, Ei, tid, oid, opid;
    for (const DsmcParcel& p : parcels_) {
        pos.push_back(vec(position(p.s)) + " " + std::to_string(p.s.cell));
        co.push_back("(" + cloudNumber(double(p.s.y.a), prec) + " " + cloudNumber(double(p.s.y.b), prec) + " " +
                     cloudNumber(double(p.s.y.c), prec) + " " + cloudNumber(double(p.s.y.d), prec) + ") " +
                     std::to_string(p.s.cell) + " " + std::to_string(p.s.tetFace) + " " + std::to_string(p.s.tetPt));
        U.push_back(vec(p.U));
        Ei.push_back(cloudNumber(double(p.Ei), prec));
        tid.push_back(std::to_string(p.typeId));
        oid.push_back(std::to_string(p.origId));
        opid.push_back(std::to_string(p.origProc));
    }
    if (of13_) {
        // OpenFOAM 13: the barycentric coordinates are the positions.
        writeCloudList(out + "/positions", "IOPosition", loc, "positions", co);
    } else {
        writeCloudList(out + "/positions", cls, loc, "positions", pos);
        writeCloudList(out + "/coordinates", cls, loc, "coordinates", co);
    }
    writeCloudList(out + "/U", "vectorField", loc, "U", U);
    writeCloudList(out + "/Ei", "scalarField", loc, "Ei", Ei);
    writeCloudList(out + "/typeId", "labelField", loc, "typeId", tid);
    writeCloudList(out + "/origId", "labelField", loc, "origId", oid);
    writeCloudList(out + "/origProcId", "labelField", loc, "origProcId", opid);
    // Cloud::writeCloudUniformProperties: every processor's particleCount.
    std::vector<label> counts{nextOrigId_};
    if (parallel::active()) {
        counts.clear();
        for (long long v : parallel::allGather(static_cast<long long>(nextOrigId_)))
            counts.push_back(static_cast<label>(v));
    }
    writeCloudProperties(timeDir, name_, counts);
}

}  // namespace vela::lagrangian
