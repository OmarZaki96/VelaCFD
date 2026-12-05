// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Kinematic particle cloud: the algorithm of OpenFOAM v1912's KinematicCloud
// and KinematicParcel, written from their documented behaviour.
#include "vela/lagrangian/kinematic_cloud.hpp"

#include <cctype>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <tuple>
#include <type_traits>

#include "vela/core/exec.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"

namespace vela::lagrangian {

namespace {

constexpr scalar kRootVSmallS = scalar(1e-150);
constexpr scalar kPi = scalar(3.14159265358979323846);

[[noreturn]] void refuse(const std::string& key, const std::string& msg) { io::refuse(key, msg); }

// Tokens of an OpenFOAM list file after its FoamFile header: numbers,
// words and the characters ( ) { }.
std::vector<std::string> listTokens(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot read " + path);
    std::stringstream ss;
    ss << in.rdbuf();
    std::string t = ss.str();
    std::string clean;
    for (std::size_t i = 0; i < t.size(); ++i) {
        if (t.compare(i, 2, "//") == 0) {
            while (i < t.size() && t[i] != '\n') ++i;
        } else if (t.compare(i, 2, "/*") == 0) {
            const std::size_t e = t.find("*/", i + 2);
            i = e == std::string::npos ? t.size() : e + 1;
        } else {
            clean += t[i];
        }
    }
    const std::size_t h = clean.find("FoamFile");
    if (h != std::string::npos) clean.erase(0, clean.find('}', h) + 1);
    std::vector<std::string> tok;
    std::string cur;
    for (char ch : clean) {
        if (std::isspace(static_cast<unsigned char>(ch)) || ch == '(' || ch == ')' || ch == '{' || ch == '}' ||
            ch == ';') {
            if (!cur.empty()) tok.push_back(cur), cur.clear();
            if (ch == '(' || ch == ')' || ch == '{' || ch == '}') tok.emplace_back(1, ch);
        } else {
            cur += ch;
        }
    }
    if (!cur.empty()) tok.push_back(cur);
    return tok;
}

// A list of n items of `width` numbers each (vectors in parentheses), as
// doubles; "N{item}" is expanded.
std::vector<double> readNumbers(const std::string& path, label n, int width) {
    const auto tok = listTokens(path);
    std::vector<double> out;
    std::size_t i = 0;
    const label size = std::stol(tok.at(i++));
    if (size != n)
        throw std::runtime_error(path + ": " + std::to_string(size) + " entries, expected " + std::to_string(n));
    const bool uniform = tok.at(i) == "{";
    ++i;
    std::vector<double> item;
    while (i < tok.size() && static_cast<label>(out.size()) < n * width) {
        const std::string& t = tok[i++];
        if (t == "(" || t == ")") continue;
        if (t == "}") break;
        item.push_back(std::stod(t));
        if (static_cast<int>(item.size()) == width) {
            if (uniform) {
                for (label k = 0; k < n; ++k) out.insert(out.end(), item.begin(), item.end());
                break;
            }
            out.insert(out.end(), item.begin(), item.end());
            item.clear();
        }
    }
    if (n > 0 && static_cast<label>(out.size()) != n * width) throw std::runtime_error(path + ": cannot read the list");
    return out;
}

// Reads an OpenFOAM vectorField / List<vector> file (manualInjection
// positions).
std::vector<Vec3> readVectorList(const std::string& path) {
    const auto tok = listTokens(path);
    std::vector<double> v;
    if (!tok.empty() && tok[0] != "(") {
        // "N ( ... )" or "N{(...)}"
        const label n = std::stol(tok[0]);
        v = readNumbers(path, n, 3);
    } else {
        // "( ... )" without a size
        for (const std::string& t : tok)
            if (t != "(" && t != ")") v.push_back(std::stod(t));
        if (v.size() % 3 != 0) throw std::runtime_error(path + ": cannot read the list of vectors");
    }
    std::vector<Vec3> out;
    for (std::size_t k = 0; k + 2 < v.size(); k += 3)
        out.push_back({static_cast<scalar>(v[k]), static_cast<scalar>(v[k + 1]), static_cast<scalar>(v[k + 2])});
    return out;
}

int interpolationKind(const io::Dictionary* d, const std::string& field, const std::string& file) {
    if (!d || !d->findEntry(field)) return 0;
    const std::string t = d->get<std::string>(field);
    if (t == "cell") return 0;
    if (t == "cellPoint") return 1;
    refuse("interpolationSchemes",
           file + ": interpolation " + t + " of " + field + " is not supported yet (cell, cellPoint)");
}

VELA_HD inline scalar CdReSphere(scalar Re) {
    if (Re > scalar(1000)) return scalar(0.424) * Re;
    return scalar(24) * (scalar(1) + scalar(1) / scalar(6) * std::pow(Re, scalar(2) / scalar(3)));
}

}  // namespace

KinematicCloud::KinematicCloud(const std::string& name, const io::Case& c, const TrackMesh& mesh, const Vec3& g,
                               std::ostream& log)
    : name_(name), case_(c), mesh_(mesh), g_(g), log_(log) {
    readProperties();
    failed_ = Array<label>(1);
}

KinematicCloud::~KinematicCloud() = default;

bool KinematicCloud::needsPointValues(const std::string& field) const {
    if (field == "rho") return interpRho_ == 1;
    if (field == "U") return interpU_ == 1;
    if (field == "mu") return interpMu_ == 1;
    return false;
}

void KinematicCloud::readProperties() {
    const std::string file = case_.constantDir() + "/" + name_ + "Properties";
    io::ParseOptions po;
    po.caseDir = case_.dir();
    const io::Dictionary dict = io::readDictionary(file, po);
    const std::string rel = "constant/" + name_ + "Properties";
    const io::Dictionary& sol = dict.subDict("solution");
    active_ = sol.getOrDefault<bool>("active", true);
    if (sol.getOrDefault<bool>("coupled", false))
        io::notices().ignored(rel, "solution/coupled",
                              "the carrier phase is not solved (uncoupled solver); the cloud sources are not kept");
    transient_ = sol.getOrDefault<bool>("transient", true);
    if (!transient_) refuse("transient", rel + ": steady-state clouds are not supported yet");
    if (sol.getOrDefault<bool>("cellValueSourceCorrection", false))
        refuse("cellValueSourceCorrection", rel + ": cellValueSourceCorrection is not supported yet");
    maxCo_ = static_cast<scalar>(sol.getOrDefault<double>("maxCo", 0.3));
    {
        const io::Dictionary* is = sol.findDict("interpolationSchemes");
        interpRho_ = interpolationKind(is, "rho", rel);
        interpU_ = interpolationKind(is, "U", rel);
        interpMu_ = interpolationKind(is, "mu", rel);
        const io::Dictionary* ig = sol.findDict("integrationSchemes");
        const std::string u = ig ? ig->getOrDefault<std::string>("U", "Euler") : "Euler";
        if (u == "Euler")
            integration_ = 0;
        else if (u == "analytical")
            integration_ = 1;
        else
            refuse("integrationSchemes", rel + ": integration scheme " + u + " (Euler, analytical)");
    }
    {
        const io::Dictionary& cp = dict.subDict("constantProperties");
        rho0_ = static_cast<scalar>(cp.get<double>("rho0"));
        rhoMin_ = static_cast<scalar>(cp.getOrDefault<double>("rhoMin", 1e-15));
        parcelTypeId_ = cp.getOrDefault<label>("parcelTypeId", -1);
        for (const char* k : {"youngsModulus", "poissonsRatio", "alphaMax", "minParcelMass"}) cp.findEntry(k);
    }
    const io::Dictionary& sm = dict.subDict("subModels");
    {
        // particleForces: a list of names or sub-dictionaries.
        const io::Dictionary& pf = sm.subDict("particleForces");
        for (const std::string& k : pf.keys()) {
            if (k == "sphereDrag")
                drag_ = true;
            else if (k == "gravity")
                gravity_ = true;
            else
                refuse("particleForces", rel + ": particle force " + k + " is not supported yet (sphereDrag, gravity)");
        }
    }
    auto noneModel = [&](const char* key) {
        const std::string v = sm.getOrDefault<std::string>(key, "none");
        if (v != "none") refuse(key, rel + ": " + key + " " + v + " is not supported yet (none)");
    };
    noneModel("dispersionModel");
    noneModel("surfaceFilmModel");
    noneModel("stochasticCollisionModel");
    noneModel("collisionModel");
    if (const io::Dictionary* cf = dict.findDict("cloudFunctions"); cf && !cf->keys().empty())
        refuse("cloudFunctions", rel + ": cloud functions are not supported yet");

    // Patch interaction.
    const PolyMesh& pm = mesh_.mesh();
    const std::size_t np = pm.patches.size();
    rulesHost_.assign(np, PatchRule{});
    patchNames_.clear();
    for (const Patch& p : pm.patches) patchNames_.push_back(p.name);
    stickMass_.assign(np, WriteSum{});
    escapeMass_.assign(np, WriteSum{});
    stickN_.assign(np, 0);
    escapeN_.assign(np, 0);
    const std::string pim = sm.get<std::string>("patchInteractionModel");
    for (std::size_t i = 0; i < np; ++i) {
        const std::string& t = pm.patches[i].type;
        rulesHost_[i].wall = t == "wall";
        if (t == "empty" || t == "processor") continue;
        if (t == "symmetry" || t == "symmetryPlane" || t == "wedge" || t.rfind("cyclic", 0) == 0) {
            // Constraint patches: not implemented yet; refused when hit.
            rulesHost_[i].kind = 4;
        }
    }
    if (pim == "standardWallInteraction") {
        wallInteraction_ = true;
        const io::Dictionary& cd = sm.subDict("standardWallInteractionCoeffs");
        const std::string type = cd.get<std::string>("type");
        int kind;
        scalar e = 1, mu = 0;
        if (type == "rebound") {
            kind = 2;
            e = static_cast<scalar>(cd.getOrDefault<double>("e", 1.0));
            mu = static_cast<scalar>(cd.getOrDefault<double>("mu", 0.0));
        } else if (type == "stick") {
            kind = 1;
        } else if (type == "escape") {
            kind = 0;
        } else if (type == "none") {
            kind = 3;
        } else {
            refuse("standardWallInteraction", rel + ": interaction type " + type + " (rebound, stick, escape, none)");
        }
        for (std::size_t i = 0; i < np; ++i) {
            if (!rulesHost_[i].wall) continue;
            rulesHost_[i].kind = kind;
            rulesHost_[i].e = e;
            rulesHost_[i].mu = mu;
        }
    } else if (pim == "none") {
        for (std::size_t i = 0; i < np; ++i)
            if (rulesHost_[i].wall) rulesHost_[i].kind = 3;
    } else {
        refuse("patchInteractionModel",
               rel + ": patch interaction model " + pim + " is not supported yet (standardWallInteraction, none)");
    }
    rules_.assign(rulesHost_);

    // Injection.
    const io::Dictionary& inj = sm.subDict("injectionModels");
    const std::vector<std::string> injectors = inj.keys();
    if (injectors.size() > 1) refuse("injectionModels", rel + ": more than one injector is not supported yet");
    for (const std::string& k : injectors) {
        const io::Dictionary& d = inj.subDict(k);
        const std::string type = d.get<std::string>("type");
        if (type != "manualInjection")
            refuse("injectionModels", rel + ": injection model " + type + " is not supported yet (manualInjection)");
        injectorName_ = k;
        SOI_ = d.get<double>("SOI");
        massTotal_ = d.getOrDefault<double>("massTotal", 0.0);
        const std::string basis = d.get<std::string>("parcelBasisType");
        if (basis == "mass")
            parcelBasis_ = 0;
        else if (basis == "number")
            parcelBasis_ = 1;
        else if (basis == "fixed") {
            parcelBasis_ = 2;
            nParticleFixed_ = static_cast<scalar>(d.get<double>("nParticle"));
        } else
            refuse("parcelBasisType", rel + ": parcelBasisType " + basis);
        injU0_ = d.get<Vec3>("U0");
        const std::string posFile = d.get<std::string>("positionsFile");
        injPositions_ = readVectorList(case_.constantDir() + "/" + posFile);
        const io::Dictionary& sd = d.subDict("sizeDistribution");
        const std::string st = sd.get<std::string>("type");
        if (st != "fixedValue")
            refuse("sizeDistribution", rel + ": size distribution " + st + " is not supported yet (fixedValue)");
        const scalar dia = static_cast<scalar>(sd.subDict("fixedValueDistribution").get<double>("value"));
        const bool ignoreOut = d.getOrDefault<bool>("ignoreOutOfBounds", false);
        // updateMesh: the cells of the positions.
        std::vector<Vec3> keptPos;
        for (Vec3 p : injPositions_) {
            label c = mesh_.findCell(p);
            if (c < 0) {
                const label n = mesh_.findNearestCell(p);
                if (n >= 0) {
                    p = p + scalar(1e-15) * (mesh_.geometry().cellCentres[static_cast<std::size_t>(n)] - p);
                    c = mesh_.findCell(p);
                    if (c == 0) c = -1;  // as OpenFOAM's `celli > 0` check
                }
            }
            if (c < 0) {
                if (!ignoreOut)
                    throw std::runtime_error(rel + ": cannot find parcel injection cell for position (" +
                                             std::to_string(p.x) + " " + std::to_string(p.y) + " " +
                                             std::to_string(p.z) + ")");
                continue;
            }
            keptPos.push_back(p);
            injCells_.push_back(c);
        }
        injPositions_ = keptPos;
        injDiameters_.assign(injPositions_.size(), dia);
        double v = 0;
        for (scalar x : injDiameters_) v += std::pow(static_cast<double>(x), 3);
        volumeTotal_ = v * 3.14159265358979323846 / 6.0;
    }
}

void KinematicCloud::move(ParcelArrays& P, scalar trackTime, bool /*injection*/) {
    const label n = P.size();
    if (n == 0) return;
    const TrackMeshView m = mesh_.view();
    TrackState* st = P.state.data();
    Vec3* U = P.U.data();
    const scalar* dP = P.d.data();
    const scalar* rhoPcl = P.rho.data();
    scalar* age = P.age.data();
    label* active = P.active.data();
    label* keep = P.keep.data();
    if (P.fate.size() != n) P.fate.resize(n);
    label* fate = P.fate.data();
    const scalar* L = mesh_.cellLengthScale().data();
    const PatchRule* rules = rules_.data();
    const scalar* rc = rho_->data();
    const Vec3* uc = U_->data();
    const scalar* mc = mu_->data();
    const scalar* rp = rhoP_ ? rhoP_->data() : nullptr;
    const Vec3* up = UP_ ? UP_->data() : nullptr;
    const scalar* mp = muP_ ? muP_->data() : nullptr;
    const int iR = interpRho_, iU = interpU_, iM = interpMu_, integ = integration_;
    const bool drag = drag_, grav = gravity_;
    const Vec3 g = g_;
    const scalar maxCo = maxCo_, rhoMin = rhoMin_;
    const int nGD = mesh_.nGeometricD();
    const int gd0 = mesh_.geometricD()[0], gd1 = mesh_.geometricD()[1], gd2 = mesh_.geometricD()[2];
    const Vec3 mid = mesh_.boundsMidpoint();
    label* failed = failed_.data();
    parallel_for(1, VELA_LAMBDA(label) { failed[0] = 0; });
    parallel_for(
        n, VELA_LAMBDA(label i) {
            fate[i] = 0;
            if (!keep[i]) return;
            TrackState s = st[i];
            Vec3 Up = U[i];
            const scalar d = dP[i], rhoP = rhoPcl[i];
            bool isActive = active[i] != 0;
            bool keepP = true;
            bool ok = true;
            for (int iter = 0; keepP && s.stepFraction < 1 && iter < 1000000; ++iter) {
                const scalar sfrac = s.stepFraction;
                const Vec3 sv = trackTime * Up;
                const scalar l = L[s.cell];
                // deviationFromMeshCentre: 2-D meshes
                Vec3 dev{};
                if (nGD <= 2) {
                    const Vec3 pos = position(m, s) - mid;
                    if (gd0 == -1) dev.x = pos.x;
                    if (gd1 == -1) dev.y = pos.y;
                    if (gd2 == -1) dev.z = pos.z;
                }
                scalar f = 1 - s.stepFraction;
                f = f < maxCo ? f : maxCo;
                {
                    const scalar ms = std::sqrt(dotOF(sv, sv));
                    const scalar den = kTrackSmall * l > ms ? kTrackSmall * l : ms;
                    const scalar lim = maxCo * l / den;
                    f = f < lim ? f : lim;
                }
                if (isActive)
                    trackToFace(m, s, f * sv - dev, f, ok);
                else
                    s.stepFraction += f;
                if (!ok) break;
                const scalar dt = (s.stepFraction - sfrac) * trackTime;
                if (dt > kRootVSmallS) {
                    // setCellValues
                    label tri[3];
                    faceTriIs(m, s.cell, s.tetFace, s.tetPt, tri);
                    const Bary& y = s.y;
                    scalar rhoc = iR == 0
                                      ? rc[s.cell]
                                      : ((rc[s.cell] * y.a + rp[tri[0]] * y.b) + rp[tri[1]] * y.c) + rp[tri[2]] * y.d;
                    if (rhoc < rhoMin) rhoc = rhoMin;
                    const Vec3 Uc = iU == 0
                                        ? uc[s.cell]
                                        : ((uc[s.cell] * y.a + up[tri[0]] * y.b) + up[tri[1]] * y.c) + up[tri[2]] * y.d;
                    const scalar muc =
                        iM == 0 ? mc[s.cell]
                                : ((mc[s.cell] * y.a + mp[tri[0]] * y.b) + mp[tri[1]] * y.c) + mp[tri[2]] * y.d;
                    // calc: calcVelocity
                    const scalar mass = rhoP * (kPi / scalar(6) * (d * d * d));
                    const Vec3 dU = Up - Uc;
                    const scalar Re = rhoc * std::sqrt(dotOF(dU, dU)) * d / (muc > kRootVSmallS ? muc : kRootVSmallS);
                    scalar Sp = 0;
                    if (drag) Sp = Sp + mass * scalar(0.75) * muc * CdReSphere(Re) / (rhoP * (d * d));
                    Vec3 Su{};
                    if (grav) Su = Su + (mass * g) * (scalar(1) - rhoc / rhoP);
                    const scalar massEff = mass;
                    const Vec3 acp = (Sp * Uc + Vec3{}) / massEff;
                    const Vec3 ancp = (Su + Vec3{}) / massEff;
                    const scalar bcp = Sp / massEff;
                    scalar dtEff;
                    if (integ == 0) {
                        dtEff = dt / (1 + bcp * dt);
                    } else {
                        const scalar bdt = bcp * dt;
                        dtEff = (bdt < 0 ? -bdt : bdt) > kTrackSmall ? (1 - std::exp(-bcp * dt)) / bcp : dt;
                    }
                    const Vec3 deltaU = ((acp + ancp) - bcp * Up) * dtEff;
                    Up = Up + deltaU;
                    // constrainDirection: empty directions
                    if (gd0 == -1 && nGD < 3) Up.x = 0;
                    if (gd1 == -1 && nGD < 3) Up.y = 0;
                    if (gd2 == -1 && nGD < 3) Up.z = 0;
                }
                age[i] += dt;
                if (isActive && onFace(s) && keepP) {
                    // hitFace
                    if (onInternalFace(m, s)) {
                        changeCell(m, s);
                    } else if (onBoundaryFace(m, s)) {
                        s.tetFace = s.face;
                        const label patch = m.facePatch[s.face - m.nInternalFaces];
                        const PatchRule r = rules[patch];
                        if (r.kind == 4) {
                            ok = false;  // constraint patch: not implemented
                            break;
                        }
                        if (!r.wall) {
                            // escapes (patch interaction returns false, not a wall)
                            keepP = false;
                            fate[i] = 1 + 3 * patch;
                        } else if (r.kind == 0) {
                            keepP = false;
                            isActive = false;
                            Up = Vec3{};
                            fate[i] = 1 + 3 * patch + 1;
                        } else if (r.kind == 1) {
                            isActive = false;
                            Up = Vec3{};
                            fate[i] = 1 + 3 * patch + 2;
                        } else if (r.kind == 2) {
                            const Vec3 nw = faceTriUnitNormal(m, s);
                            Vec3 Ut = Up;
                            const scalar Un = dotOF(Ut, nw);
                            const Vec3 Utan = Ut - Un * nw;
                            if (Un > 0) Ut = Ut - (scalar(1) + r.e) * Un * nw;
                            Ut = Ut - r.mu * Utan;
                            Up = Ut;
                        }
                    }
                }
            }
            if (!ok) failed[0] = 1;
            st[i] = s;
            U[i] = Up;
            active[i] = isActive ? 1 : 0;
            keep[i] = keepP ? 1 : 0;
        });
    if (failed_.toHost()[0])
        throw std::runtime_error("cloud " + name_ +
                                 ": particle tracking failed (a parcel reached a constraint patch, which is not "
                                 "supported yet, or the mesh topology is broken)");
    // Patch interaction statistics (PatchInteractionModel and
    // StandardWallInteraction counters).
    const auto fh = P.fate.toHost();
    bool anyFate = false;
    for (label f : fh) anyFate = anyFate || f != 0;
    if (anyFate) {
        const auto dh = P.d.toHost(), rh = P.rho.toHost(), nh = P.nParticle.toHost();
        for (std::size_t k = 0; k < fh.size(); ++k) {
            if (fh[k] == 0) continue;
            const label patch = (fh[k] - 1) / 3, kind = (fh[k] - 1) % 3;
            const double dm = double(nh[k]) * rh[k] * (kPi / 6 * double(dh[k]) * dh[k] * dh[k]);
            const auto pi = static_cast<std::size_t>(patch);
            if (kind == 0) {
                ++escapedParcels_;
                escapedMass_.cur += dm;
            } else if (kind == 1) {
                ++escapeN_[pi];
                escapeMass_[pi].cur += dm;
            } else {
                ++stickN_[pi];
                stickMass_[pi].cur += dm;
            }
        }
    }
}

void KinematicCloud::inject(double time, double deltaT) {
    if (injPositions_.empty()) return;
    // prepareForNextTimeStep
    label newParcels = 0;
    double newVolumeFraction = 0;
    bool valid = false;
    if (time < SOI_) {
        timeStep0_ = time;
    } else {
        const double t0 = timeStep0_ - SOI_, t1 = time - SOI_;
        newParcels = (0.0 >= t0 && 0.0 < t1) ? static_cast<label>(injPositions_.size()) : 0;
        newVolumeFraction = ((0.0 >= t0 && 0.0 < t1) ? volumeTotal_ : 0.0) / (volumeTotal_ + 1e-150);
    }
    if (time >= SOI_) {
        if (newVolumeFraction > 0) {
            if (newParcels > 0) {
                timeStep0_ = time;
                valid = true;
            }
        } else {
            timeStep0_ = time;
        }
    }
    label added = 0;
    double massAdded = 0;
    if (valid) {
        const double trackTime = deltaT;
        // ManualInjection::timeEnd() is ROOTVSMALL (an absolute time).
        const double dur = std::max(0.0, std::min(trackTime, std::min(time - SOI_, 1e-150 - time0_)));
        const double pad = std::max(0.0, SOI_ - time0_);
        ParcelArrays np;
        std::vector<TrackState> st;
        std::vector<Vec3> U;
        std::vector<scalar> d, rho, nP, age, sf0;
        std::vector<label> oid, tid, act, keep;
        std::vector<scalar> lagDt;
        // Placement: track from the cell centre to the position
        // (particle::locate), one host pass per parcel on the device below.
        for (label k = 0; k < newParcels; ++k) {
            const double timeInj = time0_ + pad + dur * k / newParcels;
            const double dt = time - timeInj;
            TrackState s;
            s.cell = injCells_[static_cast<std::size_t>(k)];
            s.y = Bary{scalar(1) - 3 * kTrackSmall, kTrackSmall, kTrackSmall, kTrackSmall};
            s.tetFace =
                mesh_.cellFaces()[static_cast<std::size_t>(mesh_.cellOffsets()[static_cast<std::size_t>(s.cell)])];
            s.tetPt = 1;
            s.face = -1;
            s.stepFraction = 0;
            st.push_back(s);
            U.push_back(injU0_);
            d.push_back(injDiameters_[static_cast<std::size_t>(k)]);
            rho.push_back(rho0_);
            scalar npart = nParticleFixed_;
            if (parcelBasis_ == 0) {
                const scalar vp = kPi / scalar(6) * (d.back() * d.back() * d.back());
                npart = static_cast<scalar>((newVolumeFraction * massTotal_ / rho0_) / (newParcels * vp));
            } else if (parcelBasis_ == 1) {
                npart = static_cast<scalar>(massTotal_ / (rho0_ * volumeTotal_));
            }
            nP.push_back(npart);
            age.push_back(0);
            oid.push_back(nextOrigId_++);
            tid.push_back(parcelTypeId_);
            act.push_back(1);
            keep.push_back(1);
            lagDt.push_back(static_cast<scalar>(dt));
            sf0.push_back(static_cast<scalar>((deltaT - dt) / deltaT));
        }
        // locate: track(position - position(), 0) from the cell centre.
        {
            Array<TrackState> S(st);
            std::vector<Vec3> pos(injPositions_.begin(), injPositions_.begin() + newParcels);
            Array<Vec3> X(pos);
            TrackState* ps = S.data();
            const Vec3* px = X.data();
            const TrackMeshView mv = mesh_.view();
            label* failed = failed_.data();
            parallel_for(1, VELA_LAMBDA(label) { failed[0] = 0; });
            parallel_for(
                newParcels, VELA_LAMBDA(label i) {
                    TrackState s = ps[i];
                    bool ok = true;
                    track(mv, s, px[i] - position(mv, s), 0, ok);
                    if (!ok || onFace(s)) failed[0] = 1;
                    ps[i] = s;
                });
            if (failed_.toHost()[0])
                throw std::runtime_error("cloud " + name_ +
                                         ": an injection position could not be reached from its cell centre "
                                         "(a position outside the mesh is not supported yet)");
            st = S.toHost();
        }
        // checkParcelProperties: stepFraction = (carrierDt - lagrangianDt)/carrierDt
        for (std::size_t k = 0; k < st.size(); ++k) st[k].stepFraction = sf0[k];
        np.state.assign(st);
        np.U.assign(U);
        np.d.assign(d);
        np.rho.assign(rho);
        np.nParticle.assign(nP);
        np.age.assign(age);
        np.origId.assign(oid);
        np.typeId.assign(tid);
        np.active.assign(act);
        np.keep.assign(keep);
        // Each parcel moves over its own Lagrangian time step (all equal for
        // manualInjection, whose parcels share the injection time).
        if (newParcels > 0) move(np, lagDt[0], true);
        // Append the kept ones (typeId = injector id, -1).
        const auto kp = np.keep.toHost();
        const auto st2 = np.state.toHost();
        const auto U2 = np.U.toHost();
        const auto age2 = np.age.toHost();
        const auto act2 = np.active.toHost();
        auto cst = parcels_.state.toHost();
        auto cU = parcels_.U.toHost();
        auto cd = parcels_.d.toHost();
        auto crho = parcels_.rho.toHost();
        auto cnP = parcels_.nParticle.toHost();
        auto cage = parcels_.age.toHost();
        auto coid = parcels_.origId.toHost();
        auto ctid = parcels_.typeId.toHost();
        auto cact = parcels_.active.toHost();
        for (std::size_t k = 0; k < kp.size(); ++k) {
            if (nP[k] < 0) continue;  // minParticlesPerParcel = 0
            ++added;
            massAdded += nP[k] * rho[k] * (kPi / 6 * d[k] * d[k] * d[k]);
            if (!kp[k]) continue;
            cst.push_back(st2[k]);
            cU.push_back(U2[k]);
            cd.push_back(d[k]);
            crho.push_back(rho[k]);
            cnP.push_back(nP[k]);
            cage.push_back(age2[k]);
            coid.push_back(oid[k]);
            ctid.push_back(-1);
            cact.push_back(act2[k]);
        }
        parcels_.state.assign(cst);
        parcels_.U.assign(cU);
        parcels_.d.assign(cd);
        parcels_.rho.assign(crho);
        parcels_.nParticle.assign(cnP);
        parcels_.age.assign(cage);
        parcels_.origId.assign(coid);
        parcels_.typeId.assign(ctid);
        parcels_.active.assign(cact);
        parcels_.keep.assign(std::vector<label>(cst.size(), 1));
    }
    if (added > 0)
        log_ << "\nCloud: " << name_ << " injector: " << injectorName_ << "\n    Added " << added << " new parcels\n\n";
    parcelsAddedTotal_ += added;
    massInjected_ += massAdded;
    time0_ = time;
    ++nInjections_;
}

void KinematicCloud::evolve(double time, double deltaT) {
    if (!active_) return;
    log_ << "\nSolving " << mesh_.nGeometricD() << "-D cloud " << name_ << "\n";
    inject(time, deltaT);
    // motion: Cloud::move from stepFraction 0 over the whole step.
    const label n = parcels_.size();
    if (n > 0) {
        TrackState* s = parcels_.state.data();
        parallel_for(n, VELA_LAMBDA(label i) { s[i].stepFraction = 0; });
        move(parcels_, static_cast<scalar>(deltaT), false);
        // Remove the deleted parcels, keeping the order.
        const auto keep = parcels_.keep.toHost();
        bool any = false;
        for (label k : keep) any = any || !k;
        if (any) {
            auto st = parcels_.state.toHost();
            auto U = parcels_.U.toHost();
            auto d = parcels_.d.toHost();
            auto rho = parcels_.rho.toHost();
            auto nP = parcels_.nParticle.toHost();
            auto age = parcels_.age.toHost();
            auto oid = parcels_.origId.toHost();
            auto tid = parcels_.typeId.toHost();
            auto act = parcels_.active.toHost();
            std::size_t w = 0;
            for (std::size_t k = 0; k < keep.size(); ++k) {
                if (!keep[k]) continue;
                st[w] = st[k];
                U[w] = U[k];
                d[w] = d[k];
                rho[w] = rho[k];
                nP[w] = nP[k];
                age[w] = age[k];
                oid[w] = oid[k];
                tid[w] = tid[k];
                act[w] = act[k];
                ++w;
            }
            for (auto* v : {&d, &rho, &nP, &age}) v->resize(w);
            st.resize(w);
            U.resize(w);
            oid.resize(w);
            tid.resize(w);
            act.resize(w);
            parcels_.state.assign(st);
            parcels_.U.assign(U);
            parcels_.d.assign(d);
            parcels_.rho.assign(rho);
            parcels_.nParticle.assign(nP);
            parcels_.age.assign(age);
            parcels_.origId.assign(oid);
            parcels_.typeId.assign(tid);
            parcels_.active.assign(act);
            parcels_.keep.assign(std::vector<label>(w, 1));
        }
    }
    info();
}

void KinematicCloud::info() const {
    const auto nP = parcels_.nParticle.toHost();
    const auto d = parcels_.d.toHost();
    const auto rho = parcels_.rho.toHost();
    const auto U = parcels_.U.toHost();
    double mass = 0, nSum = 0;
    Vec3 mom{};
    double ke = 0;
    for (std::size_t k = 0; k < nP.size(); ++k) {
        const double m = nP[k] * rho[k] * (kPi / 6 * d[k] * d[k] * d[k]);
        mass += m;
        nSum += nP[k];
        mom = mom + static_cast<scalar>(m) * U[k];
        ke += 0.5 * m * dotOF(U[k], U[k]);
    }
    const int p = case_.control().writePrecision;
    auto num = [p](double x) {
        std::ostringstream os;
        os.precision(p);
        os << x;
        return os.str();
    };
    auto vec = [&](const Vec3& v) { return "(" + num(v.x) + " " + num(v.y) + " " + num(v.z) + ")"; };
    const double magMom = std::sqrt(double(mom.x) * mom.x + double(mom.y) * mom.y + double(mom.z) * mom.z);
    log_ << "Cloud: " << name_ << "\n"
         << "    Current number of parcels       = " << nP.size() << "\n"
         << "    Current mass in system          = " << num(mass) << "\n"
         << "    Linear momentum                 = " << vec(mom) << "\n"
         << "   |Linear momentum|                = " << num(magMom) << "\n"
         << "    Linear kinetic energy           = " << num(ke) << "\n"
         << "    Average particle per parcel     = " << num(nP.empty() ? 0.0 : nSum / double(nP.size())) << "\n"
         << "    Injector " << injectorName_ << ":\n"
         << "      - parcels added               = " << parcelsAddedTotal_ << "\n"
         << "      - mass introduced             = " << num(massInjected_) << "\n"
         << "    Parcel fate: system (number, mass)\n"
         << "      - escape                      = " << escapedParcels_ << ", " << num(escapedMass_.total()) << "\n";
    if (wallInteraction_) {
        for (std::size_t i = 0; i < patchNames_.size(); ++i)
            log_ << "    Parcel fate: patch (number, mass) " << patchNames_[i] << "\n"
                 << "      - escape                      = " << escapeN_[i] << ", " << num(escapeMass_[i].total())
                 << "\n"
                 << "      - stick                       = " << stickN_[i] << ", " << num(stickMass_[i].total())
                 << "\n";
    }
    log_ << "    Rotational kinetic energy       = 0\n\n";
}

namespace {

std::string fmt(double x, int prec) {
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.*g", prec, x);
    return buf;
}

void header(std::ostream& os, const std::string& cls, const std::string& loc, const std::string& obj) {
    os << "/*--------------------------------*- C++ -*----------------------------------*\\\n"
          "  VelaCFD                                                                    \n"
          "\\*---------------------------------------------------------------------------*/\n"
          "FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       "
       << cls << ";\n    location    \"" << loc << "\";\n    object      " << obj
       << ";\n}\n// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //\n\n";
}

template <class T>
bool sameValue(const T& a, const T& b) {
    return a == b;
}
inline bool sameValue(const Vec3& a, const Vec3& b) { return a.x == b.x && a.y == b.y && a.z == b.z; }

template <class T, class F>
void writeList(const std::string& path, const std::string& cls, const std::string& loc, const std::string& obj,
               const std::vector<T>& v, F toStr, bool allowUniform = true) {
    std::ofstream os(path);
    header(os, cls, loc, obj);
    bool uniform = allowUniform && v.size() > 1;
    // List::uniform(): exactly equal values (not equal text).
    for (std::size_t k = 1; uniform && k < v.size(); ++k) uniform = sameValue(v[k], v[0]);
    if (uniform) {
        os << v.size() << "{" << toStr(v[0]) << "}\n";
    } else {
        os << "\n" << v.size() << "\n(\n";
        for (const T& x : v) os << toStr(x) << "\n";
        os << ")\n";
    }
    os << "\n\n// ************************************************************************* //\n";
}

}  // namespace

void KinematicCloud::write(const std::string& dir, int prec) const {
    const std::string loc = dir.substr(dir.find_last_of('/') + 1) + "/lagrangian/" + name_;
    const std::string out = dir + "/lagrangian/" + name_;
    std::filesystem::create_directories(out);
    const auto st = parcels_.state.toHost();
    const auto U = parcels_.U.toHost();
    const auto d = parcels_.d.toHost();
    const auto rho = parcels_.rho.toHost();
    const auto nP = parcels_.nParticle.toHost();
    const auto age = parcels_.age.toHost();
    const auto oid = parcels_.origId.toHost();
    const auto tid = parcels_.typeId.toHost();
    const auto act = parcels_.active.toHost();
    const TrackMesh& tm = mesh_;
    const std::string cls = "Cloud<basicKinematicCollidingParcel>";
    auto vec = [prec](const Vec3& v) {
        return "(" + fmt(v.x, prec) + " " + fmt(v.y, prec) + " " + fmt(v.z, prec) + ")";
    };
    auto sc = [prec](scalar x) { return fmt(x, prec); };
    auto lb = [](label x) { return std::to_string(x); };
    // positions (Cartesian, with the cell) and coordinates (barycentric).
    {
        // positions need the Cartesian position: computed on the host.
        std::vector<std::string> pos;
        const PolyMesh& pm = tm.mesh();
        for (const TrackState& s : st) {
            const label* f = pm.face(s.tetFace);
            const label nfv = pm.faceSize(s.tetFace);
            label base = tm.tetBasePtIs()[static_cast<std::size_t>(s.tetFace)];
            if (base < 0) base = 0;
            label fp = (s.tetPt + base) % nfv, op = fp == nfv - 1 ? 0 : fp + 1;
            if (pm.owner[static_cast<std::size_t>(s.tetFace)] != s.cell) std::swap(fp, op);
            const Vec3 c = tm.geometry().cellCentres[static_cast<std::size_t>(s.cell)];
            const Vec3 b = pm.points[static_cast<std::size_t>(f[base])],
                       v1 = pm.points[static_cast<std::size_t>(f[fp])], v2 = pm.points[static_cast<std::size_t>(f[op])];
            const Vec3 x{baryDot(c.x, b.x, v1.x, v2.x, s.y), baryDot(c.y, b.y, v1.y, v2.y, s.y),
                         baryDot(c.z, b.z, v1.z, v2.z, s.y)};
            pos.push_back(vec(x) + " " + std::to_string(s.cell));
        }
        writeList(out + "/positions", cls, loc, "positions", pos, [](const std::string& x) { return x; });
        std::vector<std::string> co;
        for (const TrackState& s : st)
            co.push_back("(" + fmt(s.y.a, prec) + " " + fmt(s.y.b, prec) + " " + fmt(s.y.c, prec) + " " +
                         fmt(s.y.d, prec) + ") " + std::to_string(s.cell) + " " + std::to_string(s.tetFace) + " " +
                         std::to_string(s.tetPt));
        writeList(out + "/coordinates", cls, loc, "coordinates", co, [](const std::string& x) { return x; });
    }
    writeList(out + "/U", "vectorField", loc, "U", U, vec);
    writeList(out + "/d", "scalarField", loc, "d", d, sc);
    writeList(out + "/dTarget", "scalarField", loc, "dTarget", std::vector<scalar>(d.size(), 0), sc);
    writeList(out + "/rho", "scalarField", loc, "rho", rho, sc);
    writeList(out + "/nParticle", "scalarField", loc, "nParticle", nP, sc);
    writeList(out + "/age", "scalarField", loc, "age", age, sc);
    writeList(out + "/tTurb", "scalarField", loc, "tTurb", std::vector<scalar>(d.size(), 0), sc);
    writeList(out + "/UTurb", "vectorField", loc, "UTurb", std::vector<Vec3>(d.size()), vec);
    writeList(out + "/origId", "labelField", loc, "origId", oid, lb);
    writeList(out + "/origProcId", "labelField", loc, "origProcId", std::vector<label>(d.size(), 0), lb);
    writeList(out + "/typeId", "labelField", loc, "typeId", tid, lb);
    writeList(out + "/active", "labelField", loc, "active", act, lb);
    // CollidingParcel fields (no collision model: zero, and empty records).
    writeList(out + "/f", "vectorField", loc, "f", std::vector<Vec3>(d.size()), vec);
    writeList(out + "/angularMomentum", "vectorField", loc, "angularMomentum", std::vector<Vec3>(d.size()), vec);
    writeList(out + "/torque", "vectorField", loc, "torque", std::vector<Vec3>(d.size()), vec);
    const std::vector<std::string> empty(d.size(), "0()");
    auto id = [](const std::string& x) { return x; };
    for (const char* n : {"collisionRecordsPairAccessed", "collisionRecordsPairOrigProcOfOther",
                          "collisionRecordsPairOrigIdOfOther", "collisionRecordsWallAccessed"})
        writeList(out + "/" + n, "labelFieldField", loc, n, empty, id, false);
    for (const char* n : {"collisionRecordsPairData", "collisionRecordsWallPRel", "collisionRecordsWallData"})
        writeList(out + "/" + n, "vectorFieldField", loc, n, empty, id, false);

    // uniform/lagrangian/<cloud>: particle count and sub-model state (read
    // back on restart).
    const std::string time = dir.substr(dir.find_last_of('/') + 1);
    const std::string uloc = time + "/uniform/lagrangian/" + name_;
    const std::string udir = dir + "/uniform/lagrangian/" + name_;
    std::filesystem::create_directories(udir);
    {
        std::ofstream os(udir + "/cloudProperties");
        header(os, "dictionary", uloc, "cloudProperties");
        os << "geometry        coordinates;\n\nprocessor0\n{\n    particleCount   " << nextOrigId_
           << ";\n}\n\n\n// ************************************************************************* //\n";
    }
    {
        std::ofstream os(udir + "/" + name_ + "OutputProperties");
        header(os, "dictionary", uloc, name_ + "OutputProperties");
        if (!injectorName_.empty())
            os << "injectionModel\n{\n    " << injectorName_ << "\n    {\n        volumeTotal     "
               << fmt(volumeTotal_, prec) << ";\n        massInjected    " << fmt(massInjected_, prec)
               << ";\n        nInjections     " << nInjections_ << ";\n        parcelsAddedTotal " << parcelsAddedTotal_
               << ";\n        timeStep0       " << fmt(timeStep0_, prec) << ";\n    }\n}\n\n";
        os << "patchInteractionModel\n{\n    escapedParcels  " << escapedParcels_ << ";\n    escapedMass     "
           << fmt(escapedMass_.total(), prec) << ";\n";
        if (wallInteraction_) {
            auto lists = [&](const char* key, auto get) {
                os << "        " << key;
                for (std::size_t k = std::string(key).size(); k < 16; ++k) os << ' ';
                os << patchNames_.size() << " (";
                for (std::size_t i = 0; i < patchNames_.size(); ++i) os << " 1 ( " << get(i) << " )";
                os << " );\n";
            };
            os << "    standardWallInteraction\n    {\n";
            lists("nEscape", [&](std::size_t i) { return std::to_string(escapeN_[i]); });
            lists("massEscape", [&](std::size_t i) { return fmt(escapeMass_[i].total(), prec); });
            lists("nStick", [&](std::size_t i) { return std::to_string(stickN_[i]); });
            lists("massStick", [&](std::size_t i) { return fmt(stickMass_[i].total(), prec); });
            os << "    }\n";
        }
        os << "}\n\n\n// ************************************************************************* //\n";
        escapedMass_.fold();
        for (auto& m : escapeMass_) m.fold();
        for (auto& m : stickMass_) m.fold();
    }
    // Momentum coupling sources (zero: the cloud is not coupled).
    for (const auto& [n, cls, dims, v] : {std::tuple<std::string, std::string, std::string, std::string>{
                                              "UCoeff", "volScalarField::Internal", "[1 0 0 0 0 0 0]", "0"},
                                          {"UTrans", "volVectorField::Internal", "[1 1 -1 0 0 0 0]", "(0 0 0)"}}) {
        std::ofstream os(dir + "/" + name_ + ":" + n);
        header(os, cls, time, name_ + ":" + n);
        os << "dimensions      " << dims << ";\n\n\nvalue           uniform " << v
           << ";\n\n\n// ************************************************************************* //\n";
    }
}

void KinematicCloud::readRestart(const std::string& timeDir) {
    const std::string dir = timeDir + "/lagrangian/" + name_;
    if (!std::filesystem::exists(dir + "/coordinates")) {
        if (std::filesystem::exists(dir + "/positions"))
            refuse("positions", dir +
                                    ": a cloud in the pre-v1706 positions format (no coordinates file) is not "
                                    "supported yet");
        return;
    }
    const auto tok = listTokens(dir + "/coordinates");
    const label n = tok.empty() ? 0 : std::stol(tok[0]);
    // coordinates: (a b c d) cell tetFace tetPt
    const auto co = readNumbers(dir + "/coordinates", n, 7);
    std::vector<TrackState> st(static_cast<std::size_t>(n));
    for (label k = 0; k < n; ++k) {
        const double* x = co.data() + 7 * k;
        TrackState& s = st[static_cast<std::size_t>(k)];
        s.y = Bary{scalar(x[0]), scalar(x[1]), scalar(x[2]), scalar(x[3])};
        s.cell = static_cast<label>(x[4]);
        s.tetFace = static_cast<label>(x[5]);
        s.tetPt = static_cast<label>(x[6]);
        s.face = -1;
        s.stepFraction = 0;
    }
    auto scalars = [&](const char* f) {
        const auto v = readNumbers(dir + "/" + f, n, 1);
        return std::vector<scalar>(v.begin(), v.end());
    };
    auto labels = [&](const char* f) {
        const auto v = readNumbers(dir + "/" + f, n, 1);
        std::vector<label> out;
        for (double x : v) out.push_back(static_cast<label>(x));
        return out;
    };
    const auto uv = readNumbers(dir + "/U", n, 3);
    std::vector<Vec3> U;
    for (label k = 0; k < n; ++k) U.push_back(Vec3{scalar(uv[3 * k]), scalar(uv[3 * k + 1]), scalar(uv[3 * k + 2])});
    parcels_.state.assign(st);
    parcels_.U.assign(U);
    parcels_.d.assign(scalars("d"));
    parcels_.rho.assign(scalars("rho"));
    parcels_.nParticle.assign(scalars("nParticle"));
    parcels_.age.assign(scalars("age"));
    parcels_.origId.assign(labels("origId"));
    parcels_.typeId.assign(labels("typeId"));
    parcels_.active.assign(labels("active"));
    parcels_.keep.assign(std::vector<label>(static_cast<std::size_t>(n), 1));
    log_ << "Read " << n << " parcels of cloud " << name_ << "\n";

    // Particle count and sub-model state.
    io::ParseOptions po;
    po.caseDir = case_.dir();
    const std::string udir = timeDir + "/uniform/lagrangian/" + name_;
    if (std::filesystem::exists(udir + "/cloudProperties")) {
        const io::Dictionary cp = io::readDictionary(udir + "/cloudProperties", po);
        if (const io::Dictionary* p0 = cp.findDict("processor0"))
            nextOrigId_ = p0->getOrDefault<label>("particleCount", nextOrigId_);
    }
    if (std::filesystem::exists(udir + "/" + name_ + "OutputProperties")) {
        const io::Dictionary op = io::readDictionary(udir + "/" + name_ + "OutputProperties", po);
        if (const io::Dictionary* im = op.findDict("injectionModel"))
            if (const io::Dictionary* m = im->findDict(injectorName_)) {
                volumeTotal_ = m->getOrDefault<double>("volumeTotal", volumeTotal_);
                massInjected_ = m->getOrDefault<double>("massInjected", 0.0);
                nInjections_ = static_cast<label>(m->getOrDefault<double>("nInjections", 0.0));
                parcelsAddedTotal_ = static_cast<label>(m->getOrDefault<double>("parcelsAddedTotal", 0.0));
                timeStep0_ = m->getOrDefault<double>("timeStep0", 0.0);
            }
        if (const io::Dictionary* pm = op.findDict("patchInteractionModel")) {
            escapedParcels_ = static_cast<label>(pm->getOrDefault<double>("escapedParcels", 0.0));
            escapedMass_ = WriteSum{pm->getOrDefault<double>("escapedMass", 0.0), 0.0};
            if (const io::Dictionary* sw = pm->findDict("standardWallInteraction"); sw && wallInteraction_) {
                // "N ( 1 ( v ) 1 ( v ) ... )": the values are every third
                // token after the size, one injector per patch.
                auto lists = [&](const char* key, auto& out) {
                    const io::Entry* e = sw->findEntry(key);
                    if (!e) return;
                    std::vector<double> v;
                    for (const io::Token& t : e->stream()) {
                        if (t.type == io::Token::Type::Label) v.push_back(static_cast<double>(t.labelValue));
                        if (t.type == io::Token::Type::Scalar) v.push_back(t.scalarValue);
                    }
                    // v = N, 1, v0, 1, v1, ...
                    for (std::size_t i = 0; i < out.size() && 2 + 2 * i < v.size(); ++i) {
                        if constexpr (std::is_same_v<std::decay_t<decltype(out[i])>, WriteSum>)
                            out[i] = WriteSum{v[2 + 2 * i], 0.0};
                        else
                            out[i] = static_cast<std::decay_t<decltype(out[i])>>(v[2 + 2 * i]);
                    }
                };
                lists("nEscape", escapeN_);
                lists("massEscape", escapeMass_);
                lists("nStick", stickN_);
                lists("massStick", stickMass_);
            }
        }
    }
}

}  // namespace vela::lagrangian
