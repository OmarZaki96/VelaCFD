// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// propellerInfo: Vela's implementation of the OpenFOAM v2412 function
// object of that name, written to give the same output.

#include <cmath>
#include <cstdio>
#include <filesystem>
#include <limits>

#include "types.hpp"
#include "vela/fv/vol_field.hpp"
#include "vela/io/case.hpp"
#include "vela/lagrangian/track_mesh.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/parallel/comm.hpp"
#include "vtp_surface.hpp"

namespace vela::functionObjects {

namespace fs = std::filesystem;

namespace {

constexpr scalar twoPi = scalar(6.28318530717958647692);
constexpr scalar rootVSmall = scalar(1e-150);

// Numbers in the function object files: scientific with the write
// precision.
std::string sci(double v, int p) {
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.*e", p, v);
    return buf;
}

std::string sciVec(const Vec3& v, int p) { return "(" + sci(v.x, p) + " " + sci(v.y, p) + " " + sci(v.z, p) + ")"; }

// Cylindrical components (r, theta, z) of Cartesian (x, y, z).
Vec3 fromCartesian(const Vec3& v) { return {std::hypot(v.x, v.y), std::atan2(v.y, v.x), v.z}; }

}  // namespace

PropellerInfo::PropellerInfo(Host& host, std::string name, const io::Dictionary& dict)
    : Forces(host, std::move(name), dict, false, false, "propellerInfo") {
    radius_ = dict.get<scalar>("radius");
    const std::string mode = dict.get<std::string>("rotationMode");
    if (mode == "MRF") {
        io::refuse("propellerInfo", "functions/" + name_ + ": rotationMode MRF is not supported (use specified)");
    } else if (mode != "specified") {
        throw std::runtime_error("functions/" + name_ + "/rotationMode: " + mode + " is not specified or MRF");
    }
    origin_ = dict.get<Vec3>("origin");
    e3_ = dict.get<Vec3>("axis");
    {
        const scalar m = mag(e3_);
        if (!(m > 0)) throw std::runtime_error("functions/" + name_ + "/axis: zero vector");
        e3_ = e3_ / m;
    }
    n_ = dict.get<scalar>("n");
    Vec3 alpha{};
    if (dict.found("alphaAxis")) {
        alpha = dict.get<Vec3>("alphaAxis");
    } else {
        // The unit direction least aligned with the axis (the first of
        // equals), crossed with the axis.
        const Vec3 dirs[3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
        Vec3 cand{};
        scalar minDot = std::numeric_limits<scalar>::max();
        for (const Vec3& d : dirs) {
            const scalar dp = std::fabs(dot(d, e3_));
            if (dp < minDot) minDot = dp, cand = d;
        }
        alpha = cross(e3_, cand);
    }
    // e1 the alpha axis without its axial part, e2 = e3 x e1.
    alpha = alpha - dot(alpha, e3_) * e3_;
    if (!(mag(alpha) > 0)) throw std::runtime_error("functions/" + name_ + "/alphaAxis: parallel to the axis");
    e1_ = alpha / mag(alpha);
    e2_ = cross(e3_, e1_);

    writeToFile_ = dict.getOrDefault<bool>("writeToFile", true);
    writePerformance_ = dict.get<bool>("writePropellerPerformance");
    writeWake_ = dict.get<bool>("writeWakeFields");
    if (writeWake_) {
        interpolation_ = dict.getOrDefault<std::string>("interpolationScheme", "cell");
        nanValue_ = dict.getOrDefault<scalar>("nanValue", nanValue_);
        if (interpolation_ != "cell" && interpolation_ != "cellPoint")
            io::refuse("propellerInfo",
                       "functions/" + name_ + ": interpolationScheme " + interpolation_ + " (cell or cellPoint)");
    }

    // URef: a Function1 of time, or this object's own result.
    const io::Entry* uref = dict.findEntry("URef");
    if (uref && dict.findDict("URef") == nullptr && !dict.lookupStream("URef").empty() &&
        dict.lookupStream("URef")[0].isWord() && dict.lookupStream("URef")[0].text == "functionObjectValue") {
        uref->markUsed();
        const io::Dictionary* coeffs = dict.findDict("URefCoeffs");
        const io::Dictionary& d = coeffs ? *coeffs : dict;
        const std::string fo = d.get<std::string>("functionObject");
        URefResult_ = d.get<std::string>("functionObjectResult");
        if (fo != name_ || URefResult_ != "UzMean")
            io::refuse("propellerInfo", "functions/" + name_ +
                                            ": URef functionObjectValue of another function object or result (only "
                                            "this object's UzMean is supported)");
        if (!writeWake_)
            throw std::runtime_error("functions/" + name_ +
                                     ": URef is this object's UzMean, which needs writeWakeFields yes");
        if (const io::Entry* e = d.findEntry("defaultValue")) e->markUsed();
    } else {
        URefFn_ = fv::Function1<scalar>::New("URef", dict);
    }

    if (writeWake_) {
        const io::Dictionary& sd = dict.subDict("sampleDisk");
        r1_ = sd.get<scalar>("r1");
        r2_ = sd.get<scalar>("r2");
        nTheta_ = sd.get<label>("nTheta");
        nRadial_ = sd.get<label>("nRadial");
        if (nTheta_ < 1 || nRadial_ < 1) throw std::runtime_error(sd.path() + ": nTheta and nRadial must be positive");
        errorOnNotFound_ = sd.getOrDefault<bool>("errorOnPointNotFound", false);
        // v2412 reads interpolationScheme from the object's dictionary
        // only: the one in sampleDisk (as in the propeller tutorial) is
        // not used.
        if (sd.found("surfaceWriter")) {
            surfaceWriter_ = sd.get<std::string>("surfaceWriter");
            if (surfaceWriter_ != "vtk")
                io::refuse("propellerInfo",
                           "functions/" + name_ + "/sampleDisk: surfaceWriter " + surfaceWriter_ + " (vtk only)");
            if (const io::Dictionary* wo = sd.findDict("writeOptions")) {
                if (const io::Dictionary* v = wo->findDict("vtk")) {
                    surfaceAscii_ = v->getOrDefault<std::string>("format", "binary") == "ascii";
                    if (v->getOrDefault<bool>("legacy", false))
                        io::refuse("propellerInfo", "functions/" + name_ + ": legacy vtk surface output");
                }
            }
        }
        setDisk();
    }
}

Vec3 PropellerInfo::global(const Vec3& v) const {
    return {e1_.x * v.x + e2_.x * v.y + e3_.x * v.z, e1_.y * v.x + e2_.y * v.y + e3_.y * v.z,
            e1_.z * v.x + e2_.z * v.y + e3_.z * v.z};
}

Vec3 PropellerInfo::local(const Vec3& v) const { return {dot(e1_, v), dot(e2_, v), dot(e3_, v)}; }

void PropellerInfo::setDisk() {
    // Rings r1 + i (r2 - r1)/nRadial, i = 0..nRadial, of nTheta points at
    // angles 2 pi j/nTheta (a single centre point when r1 is ~0); quads
    // between neighbouring rings (triangles around the centre).
    const bool centre = r1_ < scalar(1e-15);
    points_.clear();
    faces_.clear();
    for (label ri = 0; ri <= nRadial_; ++ri) {
        if (centre && ri == 0) {
            points_.push_back(origin_);
            continue;
        }
        const scalar r = r1_ + ri * (r2_ - r1_) / nRadial_;
        for (label i = 0; i < nTheta_; ++i) {
            const scalar th = (i / scalar(nTheta_)) * twoPi;
            points_.push_back(global(Vec3{r * std::cos(th), r * std::sin(th), 0}) + origin_);
        }
    }
    // The next index round the ring (OpenFOAM's fcIndex: i + 1, 0 after
    // the last; -1 gives 0).
    auto fc = [&](label i) { return i == nTheta_ - 1 ? label(0) : i + 1; };
    label pointOffset0 = 0, radiusOffset = 0;
    for (label ri = 0; ri < nRadial_; ++ri) {
        if (centre && ri == 0) {
            radiusOffset = 1;
            pointOffset0 = 1;
            for (label t = 1; t <= nTheta_; ++t) faces_.push_back({0, t, 1 + fc(t - 1)});
            continue;
        }
        for (label t = 0; t < nTheta_; ++t) {
            const label offset = pointOffset0 + (ri - radiusOffset) * nTheta_;
            faces_.push_back(
                {offset + fc(t - 1), offset + fc(t), offset + nTheta_ + fc(t), offset + nTheta_ + fc(t - 1)});
        }
    }
}

void PropellerInfo::findDiskCells() {
    // As v2412: the cells are found once, at the first execute, and kept
    // while the mesh moves. A point is in the lowest-numbered cell whose
    // tets hold it (the octree's findInside over the cells near the disk);
    // the highest processor holding it keeps it.
    if (cellsFound_) return;
    cellsFound_ = true;
    const PolyMesh& pm = host_.polyMesh();
    const MeshGeometry g = computeGeometry(pm);
    const lagrangian::TrackMesh tm(pm, g);
    cells_.assign(points_.size(), -1);
    std::vector<scalar> proc(points_.size(), -1);
    for (std::size_t k = 0; k < points_.size(); ++k) {
        cells_[k] = tm.findCell(points_[k], true);
        if (cells_[k] >= 0) proc[k] = parallel::myRank();
    }
    parallel::max(proc.data(), static_cast<int>(proc.size()));
    mask_.assign(points_.size(), 0);
    for (std::size_t k = 0; k < points_.size(); ++k) {
        mask_[k] = proc[k] >= 0;
        if (proc[k] != parallel::myRank()) cells_[k] = -1;
        if (!mask_[k] && errorOnNotFound_) {
            throw std::runtime_error("functions/" + name_ + ": sample disk position " + sciVec(points_[k], 6) +
                                     " not found in mesh");
        }
    }
    if (interpolation_ == "cellPoint") cellPoint_ = std::make_unique<CellPointInterpolation>(host_.polyMesh());
}

std::vector<Vec3> PropellerInfo::diskU() const {
    const fv::volVectorField& U = host_.U();
    if (UName_ != U.name()) throw std::runtime_error("function object " + name_ + ": no velocity field " + UName_);
    const std::vector<Vec3> cellsU = U.internal().toHost();
    const Vec3 nan{nanValue_, nanValue_, nanValue_};
    std::vector<Vec3> out(points_.size(), nan);
    std::vector<Vec3> pointU;
    if (cellPoint_) pointU = cellPoint_->pointValues(U);
    for (std::size_t k = 0; k < points_.size(); ++k) {
        const label c = cells_[k];
        if (c < 0) continue;
        if (cellPoint_) {
            out[k] = CellPointInterpolation::interpolate(cellPoint_->weights(points_[k], c), cellsU, pointU);
        } else {
            out[k] = cellsU[static_cast<std::size_t>(c)];
        }
    }
    // The processor holding the point gives its value (the maximum).
    if (parallel::nRanks() > 1) {
        std::vector<scalar> flat(3 * out.size());
        for (std::size_t k = 0; k < out.size(); ++k) {
            flat[3 * k] = out[k].x;
            flat[3 * k + 1] = out[k].y;
            flat[3 * k + 2] = out[k].z;
        }
        parallel::max(flat.data(), static_cast<int>(flat.size()));
        for (std::size_t k = 0; k < out.size(); ++k) out[k] = {flat[3 * k], flat[3 * k + 1], flat[3 * k + 2]};
    }
    return out;
}

scalar PropellerInfo::meanOverDisk(const std::vector<scalar>& v) const {
    // Area-weighted mean of the face averages, faces with a point outside
    // the mesh left out.
    scalar sumA = 0, sumVA = 0;
    for (const auto& f : faces_) {
        bool valid = true;
        scalar fv = 0;
        for (label p : f) {
            if (!mask_[static_cast<std::size_t>(p)]) {
                valid = false;
                break;
            }
            fv += v[static_cast<std::size_t>(p)];
        }
        if (!valid) continue;
        // Face area: the fan of triangles around the mean point.
        Vec3 c{};
        for (label p : f) c += points_[static_cast<std::size_t>(p)];
        c = c / scalar(f.size());
        Vec3 an{};
        for (std::size_t i = 0; i < f.size(); ++i) {
            const Vec3& a = points_[static_cast<std::size_t>(f[i])];
            const Vec3& b = points_[static_cast<std::size_t>(f[(i + 1) % f.size()])];
            an += scalar(0.5) * cross(b - a, c - a);
        }
        const scalar area = mag(an);
        sumA += area;
        sumVA += fv / scalar(f.size()) * area;
    }
    return sumVA / (sumA + rootVSmall);
}

scalar PropellerInfo::URef() const {
    if (URefFn_) return URefFn_->value(host_.timeToUserTime(host_.time()));
    const auto it = resultsByName_.find(URefResult_);
    if (it == resultsByName_.end())
        throw std::runtime_error("functions/" + name_ + ": URef: result " + URefResult_ + " not set yet");
    return it->second;
}

void PropellerInfo::execute() {
    calculate();
    if (writeWake_) {
        findDiskCells();
        const std::vector<Vec3> U = diskU();
        std::vector<scalar> uz(U.size());
        for (std::size_t k = 0; k < U.size(); ++k) uz[k] = fromCartesian(local(U[k])).z;
        resultsByName_["UzMean"] = meanOverDisk(uz);
    }
    writePerformance();
}

void PropellerInfo::writePerformance() {
    if (!writePerformance_) return;
    Vec3 F{}, M{};
    for (int k = 0; k < 3; ++k) {
        for (const Vec3& x : force_[k]) F += x;
        for (const Vec3& x : moment_[k]) M += x;
    }
    const scalar D = 2 * radius_;
    const scalar uRef = URef();
    const scalar J = -uRef / std::fabs(n_ + rootVSmall) / D;
    const scalar denom = rhoInf_ * n_ * n_ * D * D * D * D;
    const scalar KT = dot(F, e3_) / denom;
    const scalar sgn = n_ >= 0 ? scalar(1) : scalar(-1);
    const scalar KQ = -sgn * dot(M, e3_) / (denom * D);
    const scalar eta0 = KT * J / (KQ * twoPi + rootVSmall);
    resultsByName_["n"] = n_;
    resultsByName_["URef"] = uRef;
    resultsByName_["Kt"] = KT;
    resultsByName_["Kq"] = KQ;
    resultsByName_["J"] = J;
    resultsByName_["etaO"] = eta0;
    if (writeToFile_) {
        DatFile& f = file("propellerPerformance");
        if (f.os().tellp() == 0) {
            const int P = f.precision();
            f.header("Propeller performance");
            f.headerValue("CofR", sciVec(origin_, P));
            f.headerValue("Radius", sci(radius_, P));
            f.headerValue("Axis", sciVec(e3_, P));
            f.os() << "#\n";
            f.columns({"n", "URef", "J", "KT", "10*KQ", "eta0"});
        }
        f.time(host_.timeName());
        f << n_ << uRef << J << KT << 10 * KQ << eta0;
        f.endRow();
    }
    if (log_) {
        std::ostream& os = host_.log();
        os << type() << " " << name_ << " output:\n"
           << "    Revolutions per second, n : " << host_.num(n_) << "\n"
           << "    Reference velocity, URef  : " << host_.num(uRef) << "\n"
           << "    Advance coefficient, J    : " << host_.num(J) << "\n"
           << "    Thrust coefficient, Kt    : " << host_.num(KT) << "\n"
           << "    Torque coefficient, 10*Kq : " << host_.num(10 * KQ) << "\n"
           << "    Efficiency, etaO          : " << host_.num(eta0) << "\n\n";
    }
}

void PropellerInfo::write() {
    if (!writeWake_) return;
    scalar uRef = URef();
    if (std::fabs(uRef) < scalar(1e-15)) uRef = rootVSmall;  // v2412 warns and goes on
    findDiskCells();
    const std::vector<Vec3> U = diskU();
    std::vector<Vec3> Ur(U.size());
    for (std::size_t k = 0; k < U.size(); ++k) Ur[k] = fromCartesian(local(U[k]));
    writeWakeFiles(U, Ur, uRef);
}

void PropellerInfo::writeWakeFiles(const std::vector<Vec3>& U, const std::vector<Vec3>& Ur, scalar uRef) {
    if (!parallel::master()) return;
    // The disk surface: postProcessing/<name>/surfaces/<time>/disk.vtp.
    if (!surfaceWriter_.empty()) {
        std::vector<label> conn, offsets;
        for (const auto& f : faces_) {
            for (label p : f) conn.push_back(p);
            offsets.push_back(static_cast<label>(conn.size()));
        }
        auto arr = [&](const std::string& nm, const std::vector<Vec3>& v, scalar s) {
            VtpArray a{nm, 3, {}};
            for (const Vec3& x : v) {
                a.values.push_back(x.x / s);
                a.values.push_back(x.y / s);
                a.values.push_back(x.z / s);
            }
            return a;
        };
        const fs::path path = fs::path(host_.postProcessingDir()) / name_ / "surfaces" / host_.timeName() / "disk.vtp";
        fs::create_directories(path.parent_path());
        writeVtp(path, host_.timeName(), host_.time(), host_.caseRef().control().writePrecision, surfaceAscii_, points_,
                 conn, offsets, true,
                 {arr("U", U, 1), arr("Ur", Ur, 1), arr("UNorm", U, uRef), arr("UrNorm", Ur, uRef)}, 4, true);
    }
    if (!writeToFile_) return;
    // Local positions (r, theta, z) of the points.
    std::vector<Vec3> lp(points_.size());
    for (std::size_t k = 0; k < points_.size(); ++k) lp[k] = fromCartesian(local(points_[k] - origin_));
    const label offset = std::fabs(lp[1].x - lp[0].x) < scalar(1e-15) ? 0 : 1;
    const scalar rMax = lp.back().x;
    std::vector<scalar> uz(Ur.size());
    for (std::size_t k = 0; k < Ur.size(); ++k) uz[k] = Ur[k].z;
    const scalar UzMean = meanOverDisk(uz);
    // As v2412: row ri takes point ri nTheta + ti + offset. With a centre
    // point (offset 1) that is the next ring's point, and past the last
    // point for the last ring: those rows are left out of wake.dat and
    // "undefined" in axialWake.dat (v2412 reads past the end there).
    const label nPoints = static_cast<label>(points_.size());
    auto pointOf = [&](label ri, label ti) { return (ri == 0 && offset == 1) ? label(0) : ri * nTheta_ + ti + offset; };
    auto valid = [&](label pi) { return pi < nPoints && mask_[static_cast<std::size_t>(pi)]; };
    {
        DatFile& f = file("wake");
        const int P = f.precision();
        f.headerValue("Time", sci(host_.timeToUserTime(host_.time()), P));
        f.headerValue("Reference velocity", sci(uRef, P));
        f.headerValue("Direction", sciVec(e3_, P));
        f.headerValue("Wake", sci(1 - UzMean / uRef, P));
        std::ostream& os = f.os();
        os << "#\n";
        auto pad = [&](std::string t, int w) {
            if (static_cast<int>(t.size()) < w) t.resize(static_cast<std::size_t>(w), ' ');
            return t;
        };
        os << "# " << pad("r/R", f.width() - 2);
        for (const char* c : {"alpha", "(x y z)", "(Ur Utheta Uz)"}) os << "\t" << pad(c, f.width());
        os << "\n";
        for (label ti = 0; ti < nTheta_; ++ti) {
            const scalar deg = 360 * ti / scalar(nTheta_);
            for (label ri = 0; ri <= nRadial_; ++ri) {
                const label pi = pointOf(ri, ti);
                if (!valid(pi)) continue;
                const scalar rR = lp[static_cast<std::size_t>(ri * nTheta_)].x / rMax;
                os << sci(rR, P) << "\t" << sci(deg, P) << "\t" << sciVec(points_[static_cast<std::size_t>(pi)], P)
                   << "\t" << sciVec(Ur[static_cast<std::size_t>(pi)], P) << "\n";
            }
        }
        f.header("===");
        os << std::endl;
    }
    {
        DatFile& f = file("axialWake");
        const int P = f.precision();
        f.headerValue("Time", sci(host_.timeToUserTime(host_.time()), P));
        std::ostream& os = f.os();
        os << "# angle";
        for (label ri = 0; ri <= nRadial_; ++ri)
            os << "\tr/R=" << sci(lp[static_cast<std::size_t>(ri * nTheta_)].x / rMax, P);
        os << "\n";
        for (label ti = 0; ti < nTheta_; ++ti) {
            os << sci(360 * ti / scalar(nTheta_), P);
            for (label ri = 0; ri <= nRadial_; ++ri) {
                const label pi = pointOf(ri, ti);
                if (valid(pi)) {
                    os << "\t" << sci(1 - Ur[static_cast<std::size_t>(pi)].z / uRef, P);
                } else {
                    os << "\tundefined";
                }
            }
            os << "\n";
        }
        f.header("===");
        os << std::endl;
    }
}

}  // namespace vela::functionObjects
