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
//
// Decomposed runs: a particle reaching a processor face moves to the
// neighbouring processor with its track so far and carries on there as if
// it had crossed an internal face. Particles move in rounds (every
// processor moves its particles, then hands over those that reached
// processor faces, which join the receiver's list in sender order) and a
// track is stored where its particle stops. The master writes the tracks
// of processor 0, then 1, ..., each in the order its particles stopped:
// OpenFOAM v1912 orders them the same way.
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <limits>

#include "point_interpolation.hpp"
#include "stream_tracks.hpp"
#include "types.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/parallel/processor_patches.hpp"
#include "vtk_xml.hpp"

namespace vela::functionObjects {

namespace fs = std::filesystem;

namespace {

std::string fmtG(double v, int precision) {
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.*g", precision, v);
    return buf;
}

}  // namespace

int streamLineDirection(const io::Dictionary& dict) {
    if (dict.findEntry("trackForward")) {
        if (dict.findEntry("direction")) {
            throw std::runtime_error(dict.path() + ": give either trackForward or direction, not both");
        }
        return dict.get<bool>("trackForward") ? 0 : 1;
    }
    if (!dict.findEntry("direction")) return 0;
    const std::string d = dict.get<std::string>("direction");
    if (d == "forward") return 0;
    if (d == "backward") return 1;
    if (d == "bidirectional") return 2;
    throw std::runtime_error(dict.path() + "/direction: unknown direction '" + d +
                             "' (forward, backward or bidirectional)");
}

StreamLine::StreamLine(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    const std::string file = dict.sourceName();
    const std::string scope = "functions/" + name_;
    fields_ = dict.get<std::vector<std::string>>("fields");
    U_ = dict.getOrDefault<std::string>("U", "U");
    direction_ = streamLineDirection(dict);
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
    if (io::esiVersion() >= 2412 && !io::foundationDialect() && lifeTime_ > 2) {
        io::notices().approximated(file, scope + "/lifeTime",
                                   "streamLine: tracks follow OpenFOAM v1912's cell-to-cell steps; OpenFOAM v2412's "
                                   "tracking can stop a track a few cells earlier, so long tracks may differ");
    }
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
            seedIds_.push_back(static_cast<label>(k));
        }
    }
    nSeeds_ = parallel::sum(static_cast<long long>(seeds_.size())) * (direction_ == 2 ? 2 : 1);
    cellPoint_ = std::make_unique<CellPointInterpolation>(host.polyMesh());
    if (parallel::nRanks() > 1) procPatches_ = parallel::processorPatches(host.polyMesh(), host.caseRef().meshExtras());
    for (const Patch& p : host.polyMesh().patches) {
        if (isCoupledPatchType(p.type) && p.type != "processor") {
            io::notices().approximated(file, scope,
                                       "streamLine: tracks stop at " + p.type + " patches instead of crossing them");
            break;
        }
    }
}

namespace {

// One particle in flight: its seed, where it is, the lifeTime left and the
// samples taken so far (x, y, z and the sampled field components per
// sample).
struct Particle {
    label id = 0;
    Vec3 x{};
    label cell = -1;
    label life = 0;
    bool forward = true;
    std::vector<double> samples;
};

// Collective: every processor's doubles, concatenated in rank order, on the
// master (empty elsewhere).
std::vector<double> gatherOnMaster(const std::vector<double>& local) {
    if (parallel::nRanks() == 1) return local;
    const std::vector<long long> counts = parallel::allGather(static_cast<long long>(local.size()));
    std::vector<double> all;
    parallel::Exchange ex;
    if (parallel::master()) {
        long long total = 0;
        for (long long c : counts) total += c;
        all.resize(static_cast<std::size_t>(total));
        std::size_t at = local.size();
        std::copy(local.begin(), local.end(), all.begin());
        for (int r = 1; r < parallel::nRanks(); ++r) {
            const std::size_t n = static_cast<std::size_t>(counts[static_cast<std::size_t>(r)]);
            if (n > 0) ex.receive(r, 7303, all.data() + at, n * sizeof(double));
            at += n;
        }
    } else if (!local.empty()) {
        ex.send(0, 7303, local.data(), local.size() * sizeof(double));
    }
    ex.waitAll();
    return all;
}

}  // namespace

void StreamLine::write() {
    if (disabled_) return;
    const PolyMesh& mesh = host_.polyMesh();
    const MeshGeometry& geo = cellPoint_->geometry();
    const auto& cfo = cellPoint_->cellFaceOffsets();
    const auto& cfs = cellPoint_->cellFaces();
    const label nInt = mesh.nInternalFaces();
    const auto sz = [](label i) { return static_cast<std::size_t>(i); };

    // Host values of the velocity and of the sampled fields (point values
    // are collective in decomposed runs: every processor gets here).
    const fv::volVectorField* Uf = vectorField(U_);
    if (!Uf) {
        io::notices().ignored(dict_.sourceName(), "functions/" + name_ + "/U",
                              "streamLine: velocity field " + U_ + " not found");
        return;
    }
    std::vector<TrackField> sampled;
    for (const auto& f : fields_) {
        TrackField s;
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

    // Columns of one sample: x, y, z, then the components of each field.
    std::size_t width = 3;
    std::vector<std::size_t> column;  // first column of each sampled field
    for (const TrackField& s : sampled) {
        column.push_back(width);
        width += s.vector ? 3 : 1;
    }
    // ESI streamLineParticle::interpolateFields stores a sample only when
    // the position differs from the last one (distSqr > SMALL^2), from v2212.
    const bool dedupe = io::esiSince(2212);
    auto sample = [&](Particle& p) {
        const CellPointInterpolation::Weights w = cellPoint_->weights(p.x, p.cell);
        if (dedupe && p.samples.size() >= width) {
            const double* last = p.samples.data() + p.samples.size() - width;
            const double dx = static_cast<double>(p.x.x) - last[0], dy = static_cast<double>(p.x.y) - last[1],
                         dz = static_cast<double>(p.x.z) - last[2];
            if (dx * dx + dy * dy + dz * dz <= 1e-30) return w;
        }
        p.samples.insert(p.samples.end(),
                         {static_cast<double>(p.x.x), static_cast<double>(p.x.y), static_cast<double>(p.x.z)});
        for (const TrackField& s : sampled) {
            if (s.vector) {
                const Vec3 v = CellPointInterpolation::interpolate(w, s.vc, s.vp);
                p.samples.insert(p.samples.end(),
                                 {static_cast<double>(v.x), static_cast<double>(v.y), static_cast<double>(v.z)});
            } else {
                p.samples.push_back(static_cast<double>(CellPointInterpolation::interpolate(w, s.sc, s.sp)));
            }
        }
        return w;
    };

    // Distance along unit direction d from x to where the line leaves cell
    // c, and that face.
    auto exitFace = [&](const Vec3& x, label c, const Vec3& d, label& face) {
        double best = std::numeric_limits<double>::max();
        face = -1;
        for (label i = cfo[sz(c)]; i < cfo[sz(c) + 1]; ++i) {
            const label f = cfs[sz(i)];
            Vec3 n = geo.faceAreas[sz(f)];
            if (mesh.owner[sz(f)] != c) n = -n;
            const double dn = static_cast<double>(dot(d, n));
            if (dn <= 0) continue;
            const Vec3 p0 = mesh.points[sz(mesh.face(f)[0])];
            const double t = static_cast<double>(dot(p0 - x, n)) / dn;
            if (t < best) {
                best = t;
                face = f;
            }
        }
        return best;
    };

    // Moves a particle until it stops (returns -1) or reaches a processor
    // face (returns that face).
    auto track = [&](Particle& p) -> label {
        while (p.life > 0) {
            double dt = 0;
            for (label sub = 0; sub < nSubCycle_; ++sub) {
                --p.life;
                const CellPointInterpolation::Weights w = sample(p);
                Vec3 U = CellPointInterpolation::interpolate(w, Uc, Up);
                if (!p.forward) U = -U;
                const double m = static_cast<double>(mag(U));
                if (m < 1e-15) return -1;
                const Vec3 d = U / static_cast<scalar>(m);
                label f = -1;
                const double t = exitFace(p.x, p.cell, d, f);
                if (f < 0) return -1;  // no face ahead: degenerate cell
                if (trackLength_ > 0) {
                    dt = trackLength_;
                } else if (sub == 0 && nSubCycle_ > 1) {
                    dt = t / static_cast<double>(nSubCycle_);
                } else if (sub == nSubCycle_ - 1) {
                    dt = std::numeric_limits<double>::max();
                }
                if (dt >= t) {
                    p.x = p.x + static_cast<scalar>(t) * d;
                    if (f < nInt) {
                        p.cell = mesh.owner[sz(f)] == p.cell ? mesh.neighbour[sz(f)] : mesh.owner[sz(f)];
                        break;
                    }
                    for (const parallel::ProcessorPatch& pp : procPatches_) {
                        if (f >= pp.start && f < pp.start + pp.size) return p.life > 0 ? f : -1;
                    }
                    sample(p);  // stopped by the boundary: sample that point too
                    return -1;
                }
                p.x = p.x + static_cast<scalar>(dt) * d;
                if (p.life <= 0) break;
            }
        }
        return -1;
    };

    std::vector<Particle> active;
    // Per seed: a backward particle first when bidirectional, as OpenFOAM
    // v2412 adds them; the halves are separate tracks.
    for (std::size_t k = 0; k < seeds_.size(); ++k) {
        for (int half = direction_ == 2 ? 0 : 1; half < 2; ++half) {
            Particle p;
            p.id = seedIds_[k];
            p.x = seeds_[k];
            p.cell = seedCells_[k];
            p.life = lifeTime_;
            p.forward = half == 0 ? false : direction_ != 1;
            active.push_back(std::move(p));
        }
    }
    std::vector<Track> tracks;  // in the order the particles stopped here
    for (;;) {
        // Outgoing particles per processor patch: id, x, y, z, life, face
        // within the patch, forward flag, number of sample values, sample values.
        std::vector<std::vector<double>> out(procPatches_.size());
        long long moved = 0;
        for (Particle& p : active) {
            const label f = track(p);
            if (f < 0) {
                tracks.push_back({p.id, std::move(p.samples)});
                continue;
            }
            for (std::size_t i = 0; i < procPatches_.size(); ++i) {
                const parallel::ProcessorPatch& pp = procPatches_[i];
                if (f < pp.start || f >= pp.start + pp.size) continue;
                std::vector<double>& b = out[i];
                b.insert(b.end(),
                         {static_cast<double>(p.id), static_cast<double>(p.x.x), static_cast<double>(p.x.y),
                          static_cast<double>(p.x.z), static_cast<double>(p.life), static_cast<double>(f - pp.start),
                          p.forward ? 1.0 : 0.0, static_cast<double>(p.samples.size())});
                b.insert(b.end(), p.samples.begin(), p.samples.end());
                ++moved;
                break;
            }
        }
        active.clear();
        if (parallel::nRanks() == 1 || parallel::sum(moved) == 0) break;

        // Hand over: sizes first, then the particles; received particles
        // join in the order of the sending processors.
        std::vector<long long> sendCount(procPatches_.size()), recvCount(procPatches_.size());
        {
            parallel::Exchange ex;
            for (std::size_t i = 0; i < procPatches_.size(); ++i) {
                sendCount[i] = static_cast<long long>(out[i].size());
                ex.receive(procPatches_[i].neighbProcNo, 7301, &recvCount[i], sizeof(long long));
                ex.send(procPatches_[i].neighbProcNo, 7301, &sendCount[i], sizeof(long long));
            }
            ex.waitAll();
        }
        std::vector<std::vector<double>> in(procPatches_.size());
        {
            parallel::Exchange ex;
            for (std::size_t i = 0; i < procPatches_.size(); ++i) {
                in[i].resize(static_cast<std::size_t>(recvCount[i]));
                if (recvCount[i] > 0) {
                    ex.receive(procPatches_[i].neighbProcNo, 7302, in[i].data(), in[i].size() * sizeof(double));
                }
                if (sendCount[i] > 0) {
                    ex.send(procPatches_[i].neighbProcNo, 7302, out[i].data(), out[i].size() * sizeof(double));
                }
            }
            ex.waitAll();
        }
        std::vector<std::size_t> order(procPatches_.size());
        for (std::size_t i = 0; i < order.size(); ++i) order[i] = i;
        std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
            return procPatches_[a].neighbProcNo < procPatches_[b].neighbProcNo;
        });
        for (std::size_t i : order) {
            const std::vector<double>& b = in[i];
            for (std::size_t at = 0; at < b.size();) {
                Particle p;
                p.id = static_cast<label>(b[at]);
                p.x = Vec3(static_cast<scalar>(b[at + 1]), static_cast<scalar>(b[at + 2]),
                           static_cast<scalar>(b[at + 3]));
                p.life = static_cast<label>(b[at + 4]);
                p.cell = mesh.owner[sz(procPatches_[i].start + static_cast<label>(b[at + 5]))];
                p.forward = b[at + 6] != 0;
                const std::size_t n = static_cast<std::size_t>(b[at + 7]);
                p.samples.assign(b.begin() + static_cast<std::ptrdiff_t>(at + 8),
                                 b.begin() + static_cast<std::ptrdiff_t>(at + 8 + n));
                at += 8 + n;
                active.push_back(std::move(p));
            }
        }
    }

    // All tracks on the master: processor 0's, then 1's, ...
    {
        std::vector<double> packed;
        for (const Track& t : tracks) {
            packed.insert(packed.end(), {static_cast<double>(t.id), static_cast<double>(t.samples.size())});
            packed.insert(packed.end(), t.samples.begin(), t.samples.end());
        }
        packed = gatherOnMaster(packed);
        tracks.clear();
        for (std::size_t at = 0; at < packed.size();) {
            Track t;
            t.id = static_cast<label>(packed[at]);
            const std::size_t n = static_cast<std::size_t>(packed[at + 1]);
            t.samples.assign(packed.begin() + static_cast<std::ptrdiff_t>(at + 2),
                             packed.begin() + static_cast<std::ptrdiff_t>(at + 2 + n));
            at += 2 + n;
            tracks.push_back(std::move(t));
        }
    }

    std::size_t total = 0;
    for (const Track& t : tracks) total += t.samples.size() / width;
    if (log_) {
        host_.log() << "streamLine " << name_ << " write:\n    seeded " << nSeeds_
                    << " particles\n    Tracks:" << tracks.size() << "\n    Total samples:" << total << "\n";
    }
    if (!parallel::master()) return;
    const fs::path dir = fs::path(host_.caseRef().dir()) / "postProcessing" / "sets" / name_ / host_.timeName();
    if (io::esiSince(2206) && format_ == "raw") {
        // ESI coordSetWriter raw (from v2206): one <field>_track0.raw per
        // field, all tracks in it, no log lines.
        writeTracksRaw(dir, axis_, host_.caseRef().control().writePrecision, sampled, width, column, tracks);
        return;
    }
    if (dedupe && format_ == "vtk") {
        // v2412's coordSetWriter vtk: one XML PolyData file, no log lines.
        writeTracksVtp(dir, host_.caseRef().control().writePrecision, sampled, width, column, tracks);
        return;
    }
    for (const std::string& f :
         writeTracks(dir, format_, axis_, host_.caseRef().control().writePrecision, sampled, width, column, tracks)) {
        if (log_) host_.log() << "    Writing data to \"" << f << "\"\n";
    }
    if (log_) host_.log() << "\n";
}

void writeTracksVtp(const fs::path& dir, int P, const std::vector<TrackField>& sampled, std::size_t width,
                    const std::vector<std::size_t>& column, const std::vector<Track>& tracks) {
    fs::create_directories(dir);
    std::size_t total = 0;
    for (const Track& t : tracks) total += t.samples.size() / width;
    std::ofstream os(dir / "track0.vtp");
    auto open = [&](const char* type, const std::string& name, std::size_t nc) {
        os << "        <DataArray type='" << type << "' Name='" << name << "'";
        if (nc > 1) os << " NumberOfComponents='" << nc << "'";
        os << " format='binary'>\n";
    };
    os << "<?xml version='1.0'?>\n<!-- track0 -->\n<VTKFile type='PolyData' version='0.1' byte_order='LittleEndian' "
          "header_type='UInt64'>\n  <PolyData>\n    <Piece NumberOfPoints='"
       << total << "' NumberOfLines='" << tracks.size() << "'>\n      <Points>\n";
    std::vector<float> xyz;
    xyz.reserve(3 * total);
    for (const Track& t : tracks)
        for (std::size_t i = 0; i < t.samples.size() / width; ++i)
            for (int c = 0; c < 3; ++c) xyz.push_back(static_cast<float>(t.samples[i * width + c]));
    open("Float32", "Points", 3);
    vtkxml::writeData(os, xyz, false, P);
    os << "        </DataArray>\n      </Points>\n      <Lines>\n";
    std::vector<std::int32_t> offsets, conn;
    std::int32_t at = 0;
    for (const Track& t : tracks) {
        for (std::size_t i = 0; i < t.samples.size() / width; ++i) conn.push_back(at++);
        offsets.push_back(at);
    }
    open("Int32", "offsets", 1);
    vtkxml::writeData(os, offsets, false, P);
    os << "        </DataArray>\n";
    open("Int32", "connectivity", 1);
    vtkxml::writeData(os, conn, false, P);
    os << "        </DataArray>\n      </Lines>\n      <PointData>\n";
    // Scalars first, then vectors, each in the listed order.
    for (int pass = 0; pass < 2; ++pass) {
        for (std::size_t s = 0; s < sampled.size(); ++s) {
            if (sampled[s].vector != (pass == 1)) continue;
            const std::size_t nc = sampled[s].vector ? 3 : 1;
            std::vector<float> v;
            v.reserve(nc * total);
            for (const Track& t : tracks)
                for (std::size_t i = 0; i < t.samples.size() / width; ++i)
                    for (std::size_t c = 0; c < nc; ++c)
                        v.push_back(static_cast<float>(t.samples[i * width + column[s] + c]));
            open("Float32", sampled[s].name, nc);
            vtkxml::writeData(os, v, false, P);
            os << "        </DataArray>\n";
        }
    }
    os << "      </PointData>\n    </Piece>\n  </PolyData>\n</VTKFile>\n";
}

void writeTracksRaw(const fs::path& dir, const std::string& axis, int P, const std::vector<TrackField>& sampled,
                    std::size_t width, const std::vector<std::size_t>& column, const std::vector<Track>& tracks) {
    if (tracks.empty() || sampled.empty()) return;
    fs::create_directories(dir);
    std::size_t total = 0;
    for (const Track& t : tracks) total += t.samples.size() / width;
    const bool xyz = axis == "xyz";
    std::string upper = axis;
    for (char& c : upper) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
    // Scalars first, then vectors (streamLineBase's order).
    std::vector<std::size_t> order;
    for (int pass = 0; pass < 2; ++pass)
        for (std::size_t i = 0; i < sampled.size(); ++i)
            if (sampled[i].vector == (pass == 1)) order.push_back(i);
    for (std::size_t f : order) {
        const TrackField& tf = sampled[f];
        std::ofstream os(dir / (tf.name + "_track0.raw"));
        os << "# " << tf.name << "  " << (xyz ? "POINT" : upper) << "_DATA " << total << "\n# "
           << (xyz ? "x y z" : axis) << " ";
        if (tf.vector)
            os << " " << tf.name << "_x " << tf.name << "_y " << tf.name << "_z";
        else
            os << " " << tf.name;
        os << "\n";
        for (const Track& t : tracks) {
            double run = 0;
            const std::size_t n = t.samples.size() / width;
            for (std::size_t i = 0; i < n; ++i) {
                const double* row = t.samples.data() + i * width;
                if (xyz) {
                    os << fmtG(row[0], P) << ' ' << fmtG(row[1], P) << ' ' << fmtG(row[2], P);
                } else if (axis == "x" || axis == "y" || axis == "z") {
                    os << fmtG(row[axis[0] - 'x'], P);
                } else {
                    if (i > 0) {
                        const double* prev = row - width;
                        run += std::sqrt((row[0] - prev[0]) * (row[0] - prev[0]) +
                                         (row[1] - prev[1]) * (row[1] - prev[1]) +
                                         (row[2] - prev[2]) * (row[2] - prev[2]));
                    }
                    os << fmtG(run, P);
                }
                const double* v = row + column[f];
                for (int c = 0; c < (tf.vector ? 3 : 1); ++c) os << ' ' << fmtG(v[c], P);
                os << '\n';
            }
        }
    }
}

std::vector<std::string> writeTracks(const fs::path& dir, const std::string& format_, const std::string& axis_, int P,
                                     const std::vector<TrackField>& sampled, std::size_t width,
                                     const std::vector<std::size_t>& column, const std::vector<Track>& tracks) {
    std::vector<std::string> written;
    std::size_t total = 0;
    for (const Track& t : tracks) total += t.samples.size() / width;
    fs::create_directories(dir);
    std::string sName = "track0", vName = "track0";
    std::vector<std::size_t> sList, vList;  // indices into sampled
    for (std::size_t i = 0; i < sampled.size(); ++i) {
        (sampled[i].vector ? vName : sName) += "_" + sampled[i].name;
        (sampled[i].vector ? vList : sList).push_back(i);
    }
    auto value = [&](std::size_t field, const double* row, std::vector<double>& outv) {
        const double* v = row + column[field];
        outv.insert(outv.end(), v, v + (sampled[field].vector ? 3 : 1));
    };

    if (format_ == "raw") {
        auto writeRaw = [&](const std::string& fn, const std::vector<std::size_t>& list) {
            std::ofstream os(dir / (fn + ".xy"));
            for (const Track& t : tracks) {
                double run = 0;
                const std::size_t n = t.samples.size() / width;
                for (std::size_t i = 0; i < n; ++i) {
                    const double* row = t.samples.data() + i * width;
                    std::vector<double> cols;
                    if (axis_ == "x") {
                        cols.push_back(row[0]);
                    } else if (axis_ == "y") {
                        cols.push_back(row[1]);
                    } else if (axis_ == "z") {
                        cols.push_back(row[2]);
                    } else if (axis_ == "xyz") {
                        cols.insert(cols.end(), row, row + 3);
                    } else {
                        if (i > 0) {
                            const double* prev = row - width;
                            const Vec3 d(static_cast<scalar>(row[0] - prev[0]), static_cast<scalar>(row[1] - prev[1]),
                                         static_cast<scalar>(row[2] - prev[2]));
                            run += static_cast<double>(mag(d));
                        }
                        cols.push_back(run);
                    }
                    for (std::size_t s : list) value(s, row, cols);
                    for (std::size_t c = 0; c < cols.size(); ++c) {
                        os << fmtG(cols[c], P) << (c + 1 < cols.size() ? " \t" : "\n");
                    }
                }
                os << "\n\n";
            }
            written.push_back((dir / fn).string() + ".xy");
        };
        if (!sList.empty()) writeRaw(sName, sList);
        if (!vList.empty()) writeRaw(vName, vList);
    } else {
        auto writeVtk = [&](const std::string& fn, const std::vector<std::size_t>& list) {
            std::ofstream os(dir / (fn + ".vtk"));
            os << "# vtk DataFile Version 2.0\ntrack0\nASCII\nDATASET POLYDATA\nPOINTS " << total << " double\n";
            for (const Track& t : tracks) {
                for (std::size_t i = 0; i < t.samples.size() / width; ++i) {
                    // Coordinates go through single precision, as in OpenFOAM
                    // v1912's writer.
                    const double* row = t.samples.data() + i * width;
                    os << fmtG(static_cast<float>(row[0]), P) << " " << fmtG(static_cast<float>(row[1]), P) << " "
                       << fmtG(static_cast<float>(row[2]), P) << "\n";
                }
            }
            os << "LINES " << tracks.size() << " " << total + tracks.size() << "\n";
            std::size_t first = 0;
            for (const Track& t : tracks) {
                const std::size_t n = t.samples.size() / width;
                os << n;
                for (std::size_t i = 0; i < n; ++i) os << " " << first + i;
                os << "\n";
                first += n;
            }
            os << "POINT_DATA " << total << "\n FIELD attributes " << list.size() << "\n";
            for (std::size_t s : list) {
                os << sampled[s].name << " " << (sampled[s].vector ? 3 : 1) << " " << total << " float\n";
                for (const Track& t : tracks) {
                    for (std::size_t i = 0; i < t.samples.size() / width; ++i) {
                        std::vector<double> v;
                        value(s, t.samples.data() + i * width, v);
                        if (i > 0) os << " ";
                        for (std::size_t c = 0; c < v.size(); ++c) os << (c > 0 ? " \t" : "") << fmtG(v[c], P);
                    }
                    os << "\n";
                }
            }
            written.push_back((dir / fn).string() + ".vtk");
        };
        if (!sList.empty()) writeVtk(sName, sList);
        if (!vList.empty()) writeVtk(vName, vList);
    }
    return written;
}

}  // namespace vela::functionObjects
