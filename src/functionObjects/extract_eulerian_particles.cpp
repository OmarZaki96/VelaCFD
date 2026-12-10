// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// extractEulerianParticles (OpenFOAM v1912): particles of a phase that
// cross a faceZone, collected into the injectedParticle cloud
// lagrangian/eulerianParticleCloud.
//
// At every execute:
//  - the faceZone faces where the linearly interpolated phase fraction
//    exceeds alphaThreshold are "blocked"; faces on non-coupled patches
//    take the patch value, faces on empty patches never block;
//  - the blocked faces split into regions connected through shared edges
//    (regionSplit2D), numbered in the order of their first face;
//  - regions are matched with those of the previous execute through faces
//    that belong to both (calculateAddressing, op for op, with its slot
//    numbering); an old region with no successor has left the zone: its
//    particle is collected (diameter cbrt(6V/pi) within minDiameter and
//    maxDiameter) at the volume-weighted face centre and velocity, with
//    the start-of-injection time soi = the current time and tag = the
//    coarse face (pairPatchAgglomeration into nLocations bins) of its first
//    face, or -1;
//  - every region accumulates |phi| deltaT (V), V Cf and V Uf of its faces.
//    On patch faces v1912 reads the patch values only when the patch index
//    is not 0 (patch 0 contributes zero): kept.
// At every write: the cloud (positions with cell -1, tag, soi, d, U, origId,
// origProcId; an empty cloud writes only tag, soi, d and U, as empty
// lists, so with several objects the later ones overwrite those files) and
// the counters in uniform/functionObjects/functionObjectProperties.
// particleCount and origId count the particles of all such objects
// (OpenFOAM's static particle counter).

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <map>
#include <stdexcept>

#include "../utilities/pair_patch_agglomeration.hpp"
#include "../utilities/primitive_patch.hpp"
#include "types.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::functionObjects {

namespace {

constexpr double kRootVSmall = 1e-150;
constexpr double kGreat = 1e15;
constexpr double kPi = 3.14159265358979323846;

template <class T>
void gather(label n, const label* idx, const T* src, T* dst) {
    parallel_for(n, VELA_LAMBDA(label i) { dst[i] = src[idx[i]]; });
}

template <class T>
std::vector<T> gatherHost(const Array<label>& idx, const T* src) {
    const label n = idx.size();
    if (n == 0) return {};
    Array<T> out(n);
    gather(n, idx.data(), src, out.data());
    return out.toHost();
}

// All objects of this type, in creation order: they share OpenFOAM's
// static particle counter and the functionObjectProperties file.
std::vector<const ExtractEulerianParticles*>& instances() {
    static std::vector<const ExtractEulerianParticles*> v;
    return v;
}
label& particleCounter() {
    static label n = 0;
    return n;
}

std::string num(double v) {
    std::string s;
    io::appendScalar(s, v, 0);
    return s;
}

}  // namespace

ExtractEulerianParticles::ExtractEulerianParticles(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    if (parallel::nRanks() > 1) io::refuse("functionObjects", dict.path() + ": extractEulerianParticles in decomposed runs");
    const PolyMesh& mesh = host.polyMesh();
    const auto& extras = host.caseRef().meshExtras();
    for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
        const std::string& t = mesh.patches[p].type;
        if (t == "empty" || t == "wedge")
            throw std::runtime_error(dict.path() + ": " + name_ + " function object only applicable to 3-D cases");
    }
    zoneName_ = dict.get<std::string>("faceZone");
    alphaName_ = dict.get<std::string>("alpha");
    dict.readIfPresent("alphaThreshold", alphaThreshold_);
    dict.readIfPresent("U", UName_);
    dict.readIfPresent("rho", rhoName_);
    dict.readIfPresent("phi", phiName_);
    dict.readIfPresent("nLocations", nLocations_);
    minDiameter_ = kRootVSmall;
    maxDiameter_ = kGreat;
    dict.readIfPresent("minDiameter", minDiameter_);
    dict.readIfPresent("maxDiameter", maxDiameter_);

    const io::Zone* zone = nullptr;
    for (const auto& z : extras.faceZones)
        if (z.name == zoneName_) zone = &z;
    if (!zone) {
        std::string names;
        for (const auto& z : extras.faceZones) names += " " + z.name;
        throw std::runtime_error(dict.path() + ": Unable to find faceZone " + zoneName_ +
                                 ". Available faceZones are: (" + names + " )");
    }
    const label nZ = static_cast<label>(zone->labels.size());
    if (nZ < nLocations_) {
        throw std::runtime_error(dict.path() + ": faceZone " + zoneName_ + ": Number of faceZone faces (" +
                                 std::to_string(nZ) + ") is less than the number of requested locations (" +
                                 std::to_string(nLocations_) + ").");
    }
    if (log_) {
        host.log() << "extractEulerianParticles " << name_ << " output:\n    faceZone : " << zoneName_
                   << "\n    faces    : " << nZ << "\n\n";
    }

    // Zone faces: FvMesh face (-1 on empty patches), patch, centre.
    const FvMesh& fm = host.context().mesh();
    const std::vector<label>& polyOf = fm.polyFaces();
    std::vector<label> fvOf(static_cast<std::size_t>(mesh.nFaces()), -1);
    for (std::size_t f = 0; f < polyOf.size(); ++f)
        if (polyOf[f] >= 0) fvOf[static_cast<std::size_t>(polyOf[f])] = static_cast<label>(f);
    const label nIntPoly = mesh.nInternalFaces();
    const label nInt = fm.nInternalFaces();
    const MeshGeometry geo = computeGeometry(mesh);
    std::vector<label> idx;
    std::vector<std::vector<label>> faces;
    for (label pf : zone->labels) {
        const label f = fvOf[static_cast<std::size_t>(pf)];
        label patchi = -1;
        if (pf >= nIntPoly) {
            for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
                const Patch& pp = mesh.patches[p];
                if (pf >= pp.start && pf < pp.start + pp.size) patchi = static_cast<label>(p);
            }
            if (f >= 0 && f < nInt) {
                io::refuse("functionObjects", dict.path() + ": extractEulerianParticles faceZone " + zoneName_ +
                                                  " with faces on coupled patches");
            }
        }
        zoneFv_.push_back(f);
        patchId_.push_back(f >= 0 ? patchi : -1);
        idx.push_back(f >= 0 ? f : 0);
        Cf_.push_back(geo.faceCentres[static_cast<std::size_t>(pf)]);
        const label* v = mesh.face(pf);
        faces.emplace_back(v, v + mesh.faceSize(pf));
    }
    zoneIdx_.assign(idx);
    utilities::PrimitivePatch patch(faces);
    edgeFaces_ = patch.edgeFaces;
    faceEdges_ = patch.faceEdges;
    if (nLocations_ > 0) {
        std::vector<utilities::PPoint> lp(patch.nPoints());
        for (std::size_t i = 0; i < lp.size(); ++i) {
            const Vec3& x = mesh.points[static_cast<std::size_t>(patch.meshPoints[i])];
            lp[i] = {static_cast<double>(x.x), static_cast<double>(x.y), static_cast<double>(x.z)};
        }
        fineToCoarse_ = utilities::agglomeratePatch(patch.localFaces, lp, nLocations_, 180.0, 10, zoneName_);
        label nCoarse = 0;
        for (label c : fineToCoarse_) nCoarse = std::max(nCoarse, c + 1);
        if (log_) host.log() << "Created " << nCoarse << " coarse faces\n";
    }
    regions0_.assign(static_cast<std::size_t>(nZ), -1);

    // Counters of a restart (functionObjectProperties of the start time).
    const std::string props =
        host.caseRef().dataDir() + "/" + host.startTimeName() + "/uniform/functionObjects/functionObjectProperties";
    if (std::filesystem::exists(props)) {
        const io::Dictionary d = io::readDictionary(props, host.caseRef().parseOptions());
        if (const io::Dictionary* s = d.findDict(name_)) {
            s->readIfPresent("nCollectedParticles", nCollected_);
            s->readIfPresent("collectedVolume", collectedVolume_);
            s->readIfPresent("nDiscardedParticles", nDiscarded_);
            s->readIfPresent("discardedVolume", discardedVolume_);
        }
    }
    const std::string cloudDir = host.caseRef().dataDir() + "/" + host.startTimeName() + "/lagrangian/eulerianParticleCloud";
    if (std::filesystem::exists(cloudDir + "/positions")) {
        io::refuse("functionObjects",
                   dict.path() + ": extractEulerianParticles restarted from a time with an eulerianParticleCloud");
    }
    instances().push_back(this);
}

ExtractEulerianParticles::~ExtractEulerianParticles() {
    auto& v = instances();
    v.erase(std::remove(v.begin(), v.end(), this), v.end());
}

void ExtractEulerianParticles::collect(double time, label region) {
    Particle p = particles_[static_cast<std::size_t>(regionToParticle_.at(region))];
    if (p.faceIHit != -1 && nLocations_) p.faceIHit = fineToCoarse_[static_cast<std::size_t>(p.faceIHit)];
    const double d = std::cbrt(6.0 * p.V / kPi);
    if (d > minDiameter_ && d < maxDiameter_) {
        Injected ip;
        ip.position = p.VC / (p.V + kRootVSmall);
        ip.U = p.VU / (p.V + kRootVSmall);
        ip.tag = nLocations_ ? p.faceIHit : -1;
        ip.soi = time;
        ip.d = std::cbrt(6 * p.V / kPi);
        ip.origId = particleCounter()++;
        cloud_.push_back(ip);
        collectedVolume_ += p.V;
        ++nCollected_;
    } else {
        ++nDiscarded_;
        discardedVolume_ += p.V;
    }
}

void ExtractEulerianParticles::execute() {
    if (log_) host_.log() << "extractEulerianParticles " << name_ << " output:\n";
    const fv::volScalarField* alpha = scalarField(alphaName_);
    if (!alpha) throw std::runtime_error("function object " + name_ + ": field " + alphaName_ + " not found");
    const fv::volVectorField* U = vectorField(UName_);
    if (!U) throw std::runtime_error("function object " + name_ + ": field " + UName_ + " not found");
    const std::size_t nZ = zoneFv_.size();
    const double time = host_.time();

    // Blocked faces.
    const auto alphaf = fv::fvc::interpolate(*alpha);
    const std::vector<scalar> af = gatherHost(zoneIdx_, alphaf.values().data());
    std::vector<char> blocked(nZ, 0);
    for (std::size_t i = 0; i < nZ; ++i)
        if (zoneFv_[i] >= 0 && static_cast<double>(af[i]) > alphaThreshold_) blocked[i] = 1;

    // regionSplit2D: blocked faces connected through edges, numbered in the
    // order of their first face.
    std::vector<label> region(nZ, -1);
    label nRegions = 0;
    for (std::size_t s = 0; s < nZ; ++s) {
        if (!blocked[s] || region[s] >= 0) continue;
        std::vector<std::size_t> stack{s};
        region[s] = nRegions;
        while (!stack.empty()) {
            const std::size_t f = stack.back();
            stack.pop_back();
            for (label e : faceEdges_[f]) {
                for (label g : edgeFaces_[static_cast<std::size_t>(e)]) {
                    const auto gi = static_cast<std::size_t>(g);
                    if (blocked[gi] && region[gi] < 0) {
                        region[gi] = nRegions;
                        stack.push_back(gi);
                    }
                }
            }
        }
        ++nRegions;
    }

    // calculateAddressing.
    {
        std::vector<label> oldToNew(particles_.size(), -1);
        std::vector<label> newToNew(static_cast<std::size_t>(nRegions));
        for (label i = 0; i < nRegions; ++i) newToNew[static_cast<std::size_t>(i)] = i;
        for (std::size_t f = 0; f < nZ; ++f) {
            const label nr = region[f], orr = regions0_[f];
            if (nr != -1 && orr != -1) {
                // (v1912 has no bounds check here; the list always covers
                // the old regions since particles_ has one slot per region)
                const auto o = static_cast<std::size_t>(orr);
                newToNew[static_cast<std::size_t>(nr)] = std::max(nr, oldToNew.at(o));
                oldToNew.at(o) = nr;
            }
        }
        label nParticle = -1;
        std::vector<char> seen(static_cast<std::size_t>(nRegions) + 1, 0);
        std::map<label, label> newMap;
        for (label r0 = 0; r0 < nRegions; ++r0) {
            const label r = newToNew[static_cast<std::size_t>(r0)];
            if (!seen[static_cast<std::size_t>(r)]) {
                seen[static_cast<std::size_t>(r)] = 1;
                ++nParticle;
            }
            newMap[r0] = nParticle;
        }
        std::vector<Particle> newParticles(newMap.size());
        for (std::size_t o = 0; o < oldToNew.size(); ++o) {
            const label nr = oldToNew[o];
            if (nr == -1) {
                collect(time, static_cast<label>(o));
            } else {
                const label np = newMap.at(nr);
                const label op = regionToParticle_.at(static_cast<label>(o));
                Particle& a = newParticles[static_cast<std::size_t>(np)];
                const Particle& b = particles_[static_cast<std::size_t>(op)];
                // sumParticleOp
                if (a.faceIHit != -1 && b.faceIHit == -1) {
                } else if (a.faceIHit == -1 && b.faceIHit != -1) {
                    a = b;
                } else if (a.faceIHit != -1 && b.faceIHit != -1) {
                    Particle s = a.V > b.V ? a : b;
                    s.V = a.V + b.V;
                    s.VC = a.VC + b.VC;
                    s.VU = a.VU + b.VU;
                    a = s;
                } else {
                    a = Particle{};
                }
            }
        }
        particles_ = std::move(newParticles);
        regionToParticle_ = std::move(newMap);
        regions0_ = region;
    }

    // accumulateParticleInfo.
    {
        const fv::surfaceScalarField* phiReg = host_.context().registry().surfaceScalar(phiName_);
        const fv::surfaceScalarField& phi = phiReg ? *phiReg : host_.phi();
        std::vector<scalar> ph = gatherHost(zoneIdx_, phi.values().data());
        if (host_.compressible()) {
            // a mass flux: phi/interpolate(rho)
            const fv::volScalarField* rho = scalarField(rhoName_);
            if (!rho) throw std::runtime_error("function object " + name_ + ": field " + rhoName_ + " not found");
            const auto rhof = fv::fvc::interpolate(*rho);
            const std::vector<scalar> rf = gatherHost(zoneIdx_, rhof.values().data());
            for (std::size_t i = 0; i < nZ; ++i) ph[i] /= rf[i];
        }
        const auto Uf = fv::fvc::interpolate(*U);
        const std::vector<Vec3> uf = gatherHost(zoneIdx_, Uf.values().data());
        const double deltaT = host_.deltaT();
        const label nInt = host_.context().mesh().nInternalFaces();
        for (std::size_t f = 0; f < nZ; ++f) {
            const label nr = region[f];
            if (nr == -1) continue;
            Particle& p = particles_[static_cast<std::size_t>(regionToParticle_.at(nr))];
            if (p.faceIHit < 0) {
                p.faceIHit = static_cast<label>(f);
                p.V = 0;
                p.VC = Vec3{};
                p.VU = Vec3{};
            }
            // faceValue: patch faces of patch 0 give zero (v1912).
            const bool zero = zoneFv_[f] >= nInt && patchId_[f] == 0;
            const double magPhi = zero ? 0.0 : std::abs(static_cast<double>(ph[f]));
            const Vec3 u = zero ? Vec3{} : uf[f];
            const double dV = magPhi * deltaT;
            p.V += dV;
            p.VC = p.VC + static_cast<scalar>(dV) * Cf_[f];
            p.VU = p.VU + static_cast<scalar>(dV) * u;
        }
    }
    if (log_) {
        host_.log() << "    Collected particles   : " << nCollected_ << "\n    Collected volume      : "
                    << host_.num(collectedVolume_) << "\n    Discarded particles   : " << nDiscarded_
                    << "\n    Discarded volume      : " << host_.num(discardedVolume_)
                    << "\n    Particles in progress : " << particles_.size() << "\n\n";
    }
}

void ExtractEulerianParticles::write() {
    const io::ControlDict& control = host_.caseRef().control();
    io::WriteOptions opts;
    opts.precision = std::max(1, control.writePrecision);
    const std::string tn = host_.timeName();
    const std::string dir = host_.caseRef().dataDir() + "/" + tn;
    const std::string loc = tn + "/lagrangian/eulerianParticleCloud";
    std::filesystem::create_directories(dir + "/lagrangian/eulerianParticleCloud");
    const auto sc = [&](double v) {
        std::string s;
        io::appendScalar(s, v, opts.precision);
        return s;
    };
    const auto vec = [&](const Vec3& v) { return "(" + sc(v.x) + " " + sc(v.y) + " " + sc(v.z) + ")"; };
    // UList::writeList: uniform lists of more than one entry as N{v}, up
    // to 10 entries on one line, else one per line.
    const auto list = [&](const std::string& cls, const std::string& obj, const std::vector<std::string>& v,
                          bool uniformCompare) {
        std::string s = io::fileHeader(cls, loc, obj, opts);
        bool uniform = uniformCompare && v.size() > 1;
        for (std::size_t k = 1; uniform && k < v.size(); ++k) uniform = v[k] == v[0];
        s += std::to_string(v.size());
        if (uniform) {
            s += "{" + v[0] + "}";
        } else if (v.size() <= 10) {
            s += "(";
            for (std::size_t k = 0; k < v.size(); ++k) s += (k ? " " : "") + v[k];
            s += ")";
        } else {
            s += "\n(\n";
            for (const auto& x : v) s += x + "\n";
            s += ")";
        }
        s += io::fileFooter();
        io::writeFileContents(dir + "/lagrangian/eulerianParticleCloud/" + obj, s, false);
    };
    // cloudProperties (all particles made so far, as v1912's counter).
    {
        std::string s = io::fileHeader("dictionary", tn + "/uniform/lagrangian/eulerianParticleCloud", "cloudProperties",
                                       opts);
        s += "geometry        positions;\n\nprocessor0\n{\n    particleCount   " + std::to_string(particleCounter()) +
             ";\n}\n" + io::fileFooter();
        std::filesystem::create_directories(dir + "/uniform/lagrangian/eulerianParticleCloud");
        io::writeFileContents(dir + "/uniform/lagrangian/eulerianParticleCloud/cloudProperties", s, false);
    }
    // (scalars compared as values for the uniform form, by their text here:
    // the text is the shortest form of the value at this precision)
    if (!cloud_.empty()) {
        std::string s = io::fileHeader("Cloud", loc, "positions", opts);
        s += std::to_string(cloud_.size()) + "\n(\n";
        for (const Injected& p : cloud_) s += vec(p.position) + " -1\n";
        s += ")\n" + io::fileFooter();
        io::writeFileContents(dir + "/lagrangian/eulerianParticleCloud/positions", s, false);
        std::vector<std::string> pid(cloud_.size(), "0"), oid;
        for (const Injected& p : cloud_) oid.push_back(std::to_string(p.origId));
        list("labelField", "origProcId", pid, true);
        list("labelField", "origId", oid, true);
    }
    std::vector<std::string> tag, soi, d, U;
    for (const Injected& p : cloud_) {
        tag.push_back(std::to_string(p.tag));
        soi.push_back(sc(p.soi));
        d.push_back(sc(p.d));
        U.push_back(vec(p.U));
    }
    list("labelField", "tag", tag, true);
    list("scalarField", "soi", soi, true);
    list("scalarField", "d", d, true);
    list("vectorField", "U", U, true);

    // functionObjectProperties: every extractEulerianParticles object.
    {
        std::string s = io::fileHeader("dictionary", tn + "/uniform/functionObjects", "functionObjectProperties", opts);
        for (const ExtractEulerianParticles* e : instances()) {
            s += e->name() + "\n{\n    nCollectedParticles " + std::to_string(e->nCollected_) +
                 ";\n    collectedVolume " + num(e->collectedVolume_) + ";\n    nDiscardedParticles " +
                 std::to_string(e->nDiscarded_) + ";\n    discardedVolume " + num(e->discardedVolume_) + ";\n}\n\n";
        }
        s.pop_back();
        s += io::fileFooter();
        std::filesystem::create_directories(dir + "/uniform/functionObjects");
        io::writeFileContents(dir + "/uniform/functionObjects/functionObjectProperties", s, false);
    }
}

}  // namespace vela::functionObjects
