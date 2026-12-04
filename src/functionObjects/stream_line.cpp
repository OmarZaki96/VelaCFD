// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// streamLine: particles carried along the (normalised) velocity from seed
// points, sampling fields with cellPoint interpolation, written as
// postProcessing/sets/<name>/<time>/track0_<fields>.{xy,vtk}.
//
// Tracking rule (matched against OpenFOAM v1912 by comparing tracks):
// a particle moves with the unit vector of the interpolated velocity, in
// straight steps, and is sampled at the start of every step. In each cell
// the first step is 1/nSubCycle of the distance to where the line leaves
// the cell, later steps keep that length, and step nSubCycle goes to the
// cell face (with trackLength: steps of that length, cut at faces). Every
// step uses one unit of lifeTime. A particle reaching a boundary face stops
// there and that point is sampled too.
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <limits>

#include "point_interpolation.hpp"
#include "types.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::functionObjects {

namespace fs = std::filesystem;

namespace {

std::string fmtG(double v, int precision) {
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.*g", precision, v);
    return buf;
}

}  // namespace

StreamLine::StreamLine(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    const std::string file = dict.sourceName();
    const std::string scope = "functions/" + name_;
    fields_ = dict.get<std::vector<std::string>>("fields");
    U_ = dict.getOrDefault<std::string>("U", "U");
    forward_ = dict.get<bool>("trackForward");
    lifeTime_ = dict.get<label>("lifeTime");
    const bool hasSub = dict.findEntry("nSubCycle") != nullptr;
    const bool hasLength = dict.findEntry("trackLength") != nullptr;
    if (hasSub && hasLength) {
        throw std::runtime_error(dict.path() +
                                 ": give either nSubCycle (steps per cell) or trackLength (fixed step), not both");
    }
    if (hasSub) {
        nSubCycle_ = std::max<label>(1, dict.get<label>("nSubCycle"));
    } else if (hasLength) {
        trackLength_ = dict.get<double>("trackLength");
        nSubCycle_ = 1;
    } else {
        throw std::runtime_error(dict.path() + ": nSubCycle or trackLength expected");
    }
    format_ = dict.get<std::string>("setFormat");
    if (format_ != "raw" && format_ != "vtk") {
        io::notices().ignored(
            file, scope + "/setFormat",
            "streamLine: setFormat " + format_ + " is not implemented (raw and vtk are) and nothing is written");
        disabled_ = true;
    }
    const std::string scheme = dict.getOrDefault<std::string>("interpolationScheme", "cellPoint");
    if (scheme != "cellPoint") {
        io::notices().approximated(file, scope + "/interpolationScheme",
                                   "streamLine: velocity and fields are interpolated with cellPoint, not " + scheme);
    }
    dict.findEntry("cloud");  // name of OpenFOAM's particle cloud: nothing to store
    io::notices().ignored(dict, "bounds", "streamLine: tracks are not clipped to bounds");
    if (parallel::nRanks() > 1) {
        io::notices().ignored(file, scope,
                              "streamLine: tracks are not followed across processors yet, so nothing is written "
                              "in parallel runs");
        disabled_ = true;
    }

    const io::Dictionary& seed = dict.subDict("seedSampleSet");
    const std::string type = seed.get<std::string>("type");
    axis_ = seed.get<std::string>("axis");
    static const char* axes[] = {"x", "y", "z", "xyz", "distance"};
    if (std::find(std::begin(axes), std::end(axes), axis_) == std::end(axes)) {
        throw std::runtime_error(seed.path() + ": axis " + axis_ + " (x, y, z, xyz or distance)");
    }
    std::vector<Vec3> pts;
    if (type == "uniform") {
        const Vec3 start = seed.get<Vec3>("start"), end = seed.get<Vec3>("end");
        const label n = seed.get<label>("nPoints");
        for (label k = 0; k < n; ++k) {
            const scalar s = n > 1 ? static_cast<scalar>(k) / static_cast<scalar>(n - 1) : scalar(0);
            pts.push_back(start + s * (end - start));
        }
    } else if (type == "cloud") {
        pts = seed.get<std::vector<Vec3>>("points");
    } else {
        io::notices().ignored(
            file, scope + "/seedSampleSet/type",
            "streamLine: seed set type " + type + " is not implemented (uniform and cloud are), so nothing is written");
        for (const io::Entry* x : seed.entries()) x->markUsed();
        disabled_ = true;
        return;
    }
    const std::vector<label> cells = findCells(host, pts);
    for (std::size_t k = 0; k < pts.size(); ++k) {
        if (cells[k] >= 0) {
            seeds_.push_back(pts[k]);
            seedCells_.push_back(cells[k]);
        }
    }
    cellPoint_ = std::make_unique<CellPointInterpolation>(host.polyMesh());
    for (const Patch& p : host.polyMesh().patches) {
        if (isCoupledPatchType(p.type) && p.type != "processor") {
            io::notices().approximated(file, scope,
                                       "streamLine: tracks stop at " + p.type + " patches instead of crossing them");
            break;
        }
    }
}

void StreamLine::write() {
    if (disabled_) return;
    const PolyMesh& mesh = host_.polyMesh();
    const MeshGeometry& geo = cellPoint_->geometry();
    const auto& cfo = cellPoint_->cellFaceOffsets();
    const auto& cfs = cellPoint_->cellFaces();
    const label nInt = mesh.nInternalFaces();

    // Host values of the velocity and of the sampled fields.
    const fv::volVectorField* Uf = vectorField(U_);
    if (!Uf) {
        io::notices().ignored(dict_.sourceName(), "functions/" + name_ + "/U",
                              "streamLine: velocity field " + U_ + " not found");
        return;
    }
    struct Sampled {
        std::string name;
        std::vector<scalar> sc, sp;  // scalar: cell and point values
        std::vector<Vec3> vc, vp;    // vector
        bool vector = false;
    };
    std::vector<Sampled> sampled;
    for (const auto& f : fields_) {
        Sampled s;
        s.name = f;
        if (const fv::volScalarField* sf = scalarField(f)) {
            s.sc = sf->internalToHost();
            s.sp = cellPoint_->pointValues(s.sc, sf->boundaryToHost());
        } else if (const fv::volVectorField* vf = vectorField(f)) {
            s.vector = true;
            s.vc = vf->internalToHost();
            s.vp = cellPoint_->pointValues(s.vc, vf->boundaryToHost());
        } else {
            io::notices().ignored(dict_.sourceName(), "functions/" + name_ + "/fields/" + f,
                                  "streamLine: field " + f + " not found");
            continue;
        }
        sampled.push_back(std::move(s));
    }
    const std::vector<Vec3> Uc = Uf->internalToHost();
    const std::vector<Vec3> Up = cellPoint_->pointValues(Uc, Uf->boundaryToHost());

    // Distance along unit direction d from x to where the line leaves cell
    // c, and that face.
    auto exitFace = [&](const Vec3& x, label c, const Vec3& d, label& face) {
        double best = std::numeric_limits<double>::max();
        face = -1;
        for (label i = cfo[static_cast<std::size_t>(c)]; i < cfo[static_cast<std::size_t>(c) + 1]; ++i) {
            const label f = cfs[static_cast<std::size_t>(i)];
            Vec3 n = geo.faceAreas[static_cast<std::size_t>(f)];
            if (mesh.owner[static_cast<std::size_t>(f)] != c) n = -n;
            const double dn = static_cast<double>(dot(d, n));
            if (dn <= 0) continue;
            const Vec3 p0 = mesh.points[static_cast<std::size_t>(mesh.face(f)[0])];
            const double t = static_cast<double>(dot(p0 - x, n)) / dn;
            if (t < best) {
                best = t;
                face = f;
            }
        }
        return best;
    };

    struct Track {
        std::vector<Vec3> x;
        std::vector<CellPointInterpolation::Weights> w;
    };
    std::vector<Track> tracks;
    for (std::size_t k = 0; k < seeds_.size(); ++k) {
        Track tr;
        Vec3 x = seeds_[k];
        label c = seedCells_[k];
        label life = lifeTime_;
        bool lost = false;
        while (life > 0 && !lost) {
            double dt = 0;
            for (label sub = 0; sub < nSubCycle_; ++sub) {
                --life;
                const CellPointInterpolation::Weights w = cellPoint_->weights(x, c);
                tr.x.push_back(x);
                tr.w.push_back(w);
                Vec3 U = CellPointInterpolation::interpolate(w, Uc, Up);
                if (!forward_) U = -U;
                const double m = static_cast<double>(mag(U));
                if (m < 1e-15) {
                    life = 0;
                    break;
                }
                const Vec3 d = U / static_cast<scalar>(m);
                label f = -1;
                const double t = exitFace(x, c, d, f);
                if (f < 0) {  // no face ahead: degenerate cell
                    life = 0;
                    break;
                }
                if (trackLength_ > 0) {
                    dt = trackLength_;
                } else if (sub == 0 && nSubCycle_ > 1) {
                    dt = t / static_cast<double>(nSubCycle_);
                } else if (sub == nSubCycle_ - 1) {
                    dt = std::numeric_limits<double>::max();
                }
                if (dt >= t) {
                    x = x + static_cast<scalar>(t) * d;
                    if (f < nInt) {
                        c = mesh.owner[static_cast<std::size_t>(f)] == c ? mesh.neighbour[static_cast<std::size_t>(f)]
                                                                         : mesh.owner[static_cast<std::size_t>(f)];
                    } else {
                        lost = true;
                    }
                    break;
                }
                x = x + static_cast<scalar>(dt) * d;
                if (life <= 0) break;
            }
        }
        if (lost) {
            tr.x.push_back(x);
            tr.w.push_back(cellPoint_->weights(x, c));
        }
        tracks.push_back(std::move(tr));
    }

    const int P = host_.caseRef().control().writePrecision;
    const fs::path dir = fs::path(host_.caseRef().dir()) / "postProcessing" / "sets" / name_ / host_.timeName();
    fs::create_directories(dir);
    std::size_t total = 0;
    for (const Track& t : tracks) total += t.x.size();
    if (log_) {
        host_.log() << "streamLine " << name_ << " write:\n    seeded " << seeds_.size()
                    << " particles\n    Tracks:" << tracks.size() << "\n    Total samples:" << total << "\n";
    }
    std::string sName = "track0", vName = "track0";
    std::vector<const Sampled*> sList, vList;
    for (const Sampled& s : sampled) {
        (s.vector ? vName : sName) += "_" + s.name;
        (s.vector ? vList : sList).push_back(&s);
    }
    auto value = [](const Sampled& s, const CellPointInterpolation::Weights& w, std::vector<double>& out) {
        if (s.vector) {
            const Vec3 v = CellPointInterpolation::interpolate(w, s.vc, s.vp);
            out.insert(out.end(), {static_cast<double>(v.x), static_cast<double>(v.y), static_cast<double>(v.z)});
        } else {
            out.push_back(static_cast<double>(CellPointInterpolation::interpolate(w, s.sc, s.sp)));
        }
    };

    if (format_ == "raw") {
        auto writeRaw = [&](const std::string& fn, const std::vector<const Sampled*>& list) {
            std::ofstream os(dir / (fn + ".xy"));
            for (const Track& t : tracks) {
                double run = 0;
                for (std::size_t i = 0; i < t.x.size(); ++i) {
                    const Vec3 x = t.x[i];
                    std::vector<double> cols;
                    if (axis_ == "x") {
                        cols.push_back(x.x);
                    } else if (axis_ == "y") {
                        cols.push_back(x.y);
                    } else if (axis_ == "z") {
                        cols.push_back(x.z);
                    } else if (axis_ == "xyz") {
                        cols.insert(cols.end(),
                                    {static_cast<double>(x.x), static_cast<double>(x.y), static_cast<double>(x.z)});
                    } else {
                        if (i > 0) run += static_cast<double>(mag(x - t.x[i - 1]));
                        cols.push_back(run);
                    }
                    for (const Sampled* s : list) value(*s, t.w[i], cols);
                    for (std::size_t c = 0; c < cols.size(); ++c) {
                        os << fmtG(cols[c], P) << (c + 1 < cols.size() ? " \t" : "\n");
                    }
                }
                os << "\n\n";
            }
            if (log_) host_.log() << "    Writing data to \"" << (dir / fn).string() << ".xy\"\n";
        };
        if (!sList.empty()) writeRaw(sName, sList);
        if (!vList.empty()) writeRaw(vName, vList);
    } else {
        auto writeVtk = [&](const std::string& fn, const std::vector<const Sampled*>& list) {
            std::ofstream os(dir / (fn + ".vtk"));
            os << "# vtk DataFile Version 2.0\ntrack0\nASCII\nDATASET POLYDATA\nPOINTS " << total << " double\n";
            for (const Track& t : tracks) {
                for (const Vec3& x : t.x) {
                    // Coordinates go through single precision, as in OpenFOAM
                    // v1912's writer.
                    os << fmtG(static_cast<float>(x.x), P) << " " << fmtG(static_cast<float>(x.y), P) << " "
                       << fmtG(static_cast<float>(x.z), P) << "\n";
                }
            }
            os << "LINES " << tracks.size() << " " << total + tracks.size() << "\n";
            std::size_t first = 0;
            for (const Track& t : tracks) {
                os << t.x.size();
                for (std::size_t i = 0; i < t.x.size(); ++i) os << " " << first + i;
                os << "\n";
                first += t.x.size();
            }
            os << "POINT_DATA " << total << "\n FIELD attributes " << list.size() << "\n";
            for (const Sampled* s : list) {
                os << s->name << " " << (s->vector ? 3 : 1) << " " << total << " float\n";
                for (const Track& t : tracks) {
                    for (std::size_t i = 0; i < t.x.size(); ++i) {
                        std::vector<double> v;
                        value(*s, t.w[i], v);
                        if (i > 0) os << " ";
                        for (std::size_t c = 0; c < v.size(); ++c) os << (c > 0 ? " \t" : "") << fmtG(v[c], P);
                    }
                    os << "\n";
                }
            }
            if (log_) host_.log() << "    Writing data to \"" << (dir / fn).string() << ".vtk\"\n";
        };
        if (!sList.empty()) writeVtk(sName, sList);
        if (!vList.empty()) writeVtk(vName, vList);
    }
    if (log_) host_.log() << "\n";
}

}  // namespace vela::functionObjects
